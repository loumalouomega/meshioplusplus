"""UGRID-conventions NetCDF meshes: the Python reference of ``formats/ugrid_nc.cpp``.

See that header (and ``doc/formats/ugrid_nc.md``) for the layout: one 1-D or 2-D
``mesh_topology``, faces grouped by node count (triangle, quad, then each larger
count), edges as a trailing ``line`` block, data by ``location``, a leading time
dimension as steps. Through ``netCDF4``.
"""

from __future__ import annotations

import re

import numpy as np

from .._common import warn
from .._exceptions import ReadError, WriteError
from .._facets import attach_side_of
from .._mesh import CellBlock, Mesh
from .._read_limits import open_netcdf
from .._units import CRS_KEY, mesh_crs

NAME_ATT = "meshioplusplus_name"
_FILL_INT = -2147483647
_FILL_INT64 = -9223372036854775806


def _netcdf4():
    try:
        import netCDF4
    except ImportError as exc:
        raise ImportError(
            "meshio++: ugrid_nc needs netCDF4 (pip install netCDF4)"
        ) from exc
    return netCDF4


def _att(var, name):
    value = getattr(var, name, None) if name in var.ncattrs() else None
    if isinstance(value, bytes):
        value = value.decode("utf-8", "replace")
    if isinstance(value, str):
        return value.rstrip("\x00 \t\r\n")
    return value


def _int_att(var, name, default=None):
    value = _att(var, name)
    if value is None:
        return default
    try:
        return int(np.asarray(value).reshape(-1)[0])
    except (TypeError, ValueError):
        return default


def _named_dims(name, var):
    """Refuse a variable on a dimension netCDF named itself (``phony_dim_<n>``): the
    library gives one to a dataset whose dimension scales are missing or corrupt and
    then dereferences NULL when the variable is read (fuzz; the core refuses it too)."""
    for dim in var.dimensions:
        if dim.startswith("phony_dim_"):
            raise ReadError(
                f"meshio++: ugrid_nc: variable '{name}' uses the dimension '{dim}', "
                "which the file does not define (netCDF invents such a name for a "
                "dataset whose dimension scales are missing or corrupt); refusing to "
                "read it"
            )
    return var


def _var(nc, name):
    if name not in nc.variables:
        raise ReadError(
            f"meshio++: ugrid_nc: the mesh names a variable '{name}' the file does not have"
        )
    return _named_dims(name, nc.variables[name])


def _connectivity(nc, name, along, num_nodes):
    var = _var(nc, name)
    if var.ndim != 2:
        raise ReadError(f"meshio++: ugrid_nc: '{name}' must be two-dimensional")
    var.set_auto_mask(False)
    raw = np.asarray(var[:], dtype=np.int64)
    if along is not None and var.dimensions[1] == along and var.dimensions[0] != along:
        raw = raw.T
    start = _int_att(var, "start_index", 0)
    fill = _int_att(var, "_FillValue")
    rows = []
    for r, row in enumerate(raw):
        keep = (row != _FILL_INT) & (row != _FILL_INT64) & (row >= start)
        if fill is not None:
            keep &= row != fill
        nodes = row[keep] - start
        if len(nodes) and nodes.max() >= num_nodes:
            raise ReadError(
                f"meshio++: ugrid_nc: '{name}' names node {nodes.max() + start} of "
                f"{num_nodes}"
            )
        rows.append(nodes)
    return rows


def _is_mesh_part(nc, topo, vname):
    """Whether a variable is the mesh's own coordinates (or their CF ``bounds``) or
    connectivity, not data.

    Delft3D-FM and MDAL give those ``mesh`` and ``location`` attributes too.
    """
    if _att(nc.variables[vname], "cf_role"):
        return True
    return any(
        coord == vname
        or (coord in nc.variables and _att(nc.variables[coord], "bounds") == vname)
        for what in ("node", "edge", "face", "volume")
        for coord in (_att(nc.variables[topo], f"{what}_coordinates") or "").split()
    )


def _select_topology(nc, piece, loud):
    """The topology to read: the ``piece``-th in the file's order, else the first of the
    highest dimension, with a warning when there are more and ``loud``."""
    names = [
        n for n, v in nc.variables.items() if _att(v, "cf_role") == "mesh_topology"
    ]
    if not names:
        return None
    if piece is not None:
        at = piece + len(names) if piece < 0 else piece
        if not 0 <= at < len(names):
            raise ReadError(
                f"meshio++: piece {piece} is out of range: this file has {len(names)} "
                f"piece{'' if len(names) == 1 else 's'}"
            )
        return names[at]
    best = max(
        names, key=lambda n: _int_att(nc.variables[n], "topology_dimension", 0) or 0
    )
    if loud and len(names) > 1:
        listed = ", ".join(f"'{n}'" for n in names)
        warn(
            f"ugrid_nc: the file has the meshes {listed}; only '{best}' is read; select "
            "a piece (its position, from 0) to read another."
        )
    return best


def _location(nc, topo, locations, vname):
    """The location of a data variable of the mesh ``topo``, None for any other. A
    variable that names no mesh, as MDAL's results do, is told by the dimension of its
    location being one of its first two."""
    var = nc.variables[vname]
    location, mesh = _att(var, "location"), _att(var, "mesh")
    if not location or (mesh and mesh != topo) or _is_mesh_part(nc, topo, vname):
        return None
    _named_dims(vname, var)
    if not mesh and locations.get(location) not in (None, *var.dimensions[:2]):
        return None
    return location if mesh or locations.get(location) is not None else None


def _blank_missing(var, data):
    """Values of a real array equal to ``_FillValue`` or ``missing_value`` become NaN."""
    if data.dtype.kind != "f":
        return data
    for name in ("_FillValue", "missing_value"):
        fill = _att(var, name)
        if isinstance(fill, (float, int, np.number)):
            data = np.where(
                data == data.dtype.type(fill), data.dtype.type(np.nan), data
            )
    return data


def _scan(nc, piece=None, loud=False):
    topo = _select_topology(nc, piece, loud)
    if topo is None:
        if "num_nodes" in nc.dimensions and "num_dim" in nc.dimensions:
            raise ReadError(
                "meshio++: ugrid_nc: this netCDF file is an Exodus mesh; read it with "
                "file_format='exodus'"
            )
        raise ReadError(
            'meshio++: ugrid_nc: no variable has cf_role = "mesh_topology"; this netCDF '
            "file is not a UGRID mesh"
        )
    tvar = nc.variables[topo]
    coords = (_att(tvar, "node_coordinates") or "").split()
    if len(coords) < 2:
        raise ReadError(
            f"meshio++: ugrid_nc: '{topo}' needs at least two node_coordinates"
        )
    node_dim = _var(nc, coords[0]).dimensions[0]
    vols = _att(tvar, "volume_node_connectivity")
    vol_dim = None
    if vols:
        vol_dim = _att(tvar, "volume_dimension") or _var(nc, vols).dimensions[0]
    faces = _att(tvar, "face_node_connectivity")
    face_dim = None
    if faces:
        face_dim = _att(tvar, "face_dimension") or _var(nc, faces).dimensions[0]
    edges = _att(tvar, "edge_node_connectivity")
    edge_dim = None
    if edges:
        edge_dim = _att(tvar, "edge_dimension") or _var(nc, edges).dimensions[0]
    time_dim = None
    locations = {
        "node": node_dim,
        "volume": vol_dim,
        "face": face_dim,
        "edge": edge_dim,
    }
    for vname, var in nc.variables.items():
        if _location(nc, topo, locations, vname) is None:
            continue
        dims = var.dimensions
        if len(dims) >= 2 and dims[0] not in (node_dim, vol_dim, face_dim, edge_dim):
            time_dim = dims[0]
            break
    times = []
    if time_dim is not None:
        n = len(nc.dimensions[time_dim])
        if time_dim in nc.variables and n:
            times = [
                float(t) for t in np.asarray(nc.variables[time_dim][:]).reshape(-1)
            ]
        else:
            times = [float(k) for k in range(n)]
    return topo, coords, node_dim, vol_dim, face_dim, edge_dim, time_dim, times


def _volume_cell_type(node_count, shape_code, row_index):
    if shape_code is not None:
        table = {
            0: ("tetra", 4),
            1: ("wedge", 6),
            2: ("hexahedron", 8),
            3: ("pyramid", 5),
        }
        if shape_code not in table:
            raise ReadError(
                f"meshio++: ugrid_nc: unsupported volume_shape_type {shape_code} at "
                f"volume {row_index}"
            )
        ctype, expected = table[shape_code]
        if node_count != expected:
            raise ReadError(
                f"meshio++: ugrid_nc: {ctype} volume {row_index} has {node_count} nodes"
            )
        return ctype
    by_count = {4: "tetra", 5: "pyramid", 6: "wedge", 8: "hexahedron"}
    if node_count not in by_count:
        raise ReadError(
            f"meshio++: ugrid_nc: volume {row_index} has {node_count} nodes "
            "(expected 4, 5, 6, or 8 for tetra/pyramid/wedge/hexahedron)"
        )
    return by_count[node_count]


def _grid_mapping_crs(nc, coord):
    """The CRS a CF ``grid_mapping`` variable states (roadmap 9.10.2): its
    ``crs_wkt``/``spatial_ref`` WKT, else ``epsg_code``/``EPSG_code`` text or an
    ``epsg`` integer as ``EPSG:<code>``, else ``""``."""
    name = _att(nc.variables[coord], "grid_mapping")
    if not name or name not in nc.variables:
        return ""
    gm = nc.variables[name]
    for key in ("crs_wkt", "spatial_ref", "epsg_code", "EPSG_code"):
        text = _att(gm, key)
        if isinstance(text, str) and text:
            return text
    code = _int_att(gm, "epsg")
    return f"EPSG:{code}" if code is not None and code > 0 else ""


def _resolve_step(times, time_step):
    n = len(times)
    if n == 0:
        if time_step in (0, -1):
            return 0
        raise ReadError(
            f"meshio++: time step {time_step} requested, but this file carries no time steps"
        )
    k = time_step + n if time_step < 0 else time_step
    if not 0 <= k < n:
        raise ReadError(
            f"meshio++: time step {time_step} is out of range: this file has {n} "
            f"step{'' if n == 1 else 's'}"
        )
    return k


def _pad(like, rows):
    like = np.asarray(like)
    out = np.empty((rows,) + like.shape[1:], dtype=like.dtype)
    out[...] = np.nan if like.dtype.kind == "f" else 0
    return out


def time_values(filename):
    _netcdf4()
    with open_netcdf(filename) as nc:
        return _scan(nc)[7]


def read(filename, time_step=0, piece=None):
    _netcdf4()
    try:
        nc = open_netcdf(filename)
    except OSError as exc:
        raise ReadError(
            f"meshio++: ugrid_nc: cannot open '{filename}': {exc}"
        ) from None
    with nc:
        topo, coords, node_dim, vol_dim, face_dim, edge_dim, time_dim, times = _scan(
            nc, piece, True
        )
        tvar = nc.variables[topo]
        nn = len(nc.dimensions[node_dim])
        points = np.zeros((nn, 3))
        for c, name in enumerate(coords[:3]):
            var = _var(nc, name)
            var.set_auto_mask(False)
            values = np.asarray(var[:], dtype=np.float64).reshape(-1)
            if len(values) != nn:
                raise ReadError(
                    f"meshio++: ugrid_nc: '{name}' holds {len(values)} values, the "
                    f"mesh needs {nn}"
                )
            points[:, c] = values
        cells, vol_blocks, face_blocks = [], [], []
        vols = _att(tvar, "volume_node_connectivity")
        if vols:
            vrows = _connectivity(nc, vols, vol_dim, nn)
            shape_var = _att(tvar, "volume_shape_type")
            shape_codes = None
            if shape_var and vrows:
                sv = _var(nc, shape_var)
                sv.set_auto_mask(False)
                shape_codes = np.asarray(sv[:], dtype=np.int64).reshape(-1)
                if len(shape_codes) != len(vrows):
                    raise ReadError(
                        f"meshio++: ugrid_nc: '{shape_var}' holds {len(shape_codes)} "
                        f"values, expected {len(vrows)}"
                    )
            by_type = {}
            for r, row in enumerate(vrows):
                code = int(shape_codes[r]) if shape_codes is not None else None
                ctype = _volume_cell_type(len(row), code, r)
                by_type.setdefault(ctype, []).append(r)
            for ctype in ("tetra", "pyramid", "wedge", "hexahedron"):
                idx = by_type.get(ctype)
                if not idx:
                    continue
                data = np.asarray([vrows[r] for r in idx], dtype=np.int64)
                cells.append(CellBlock(ctype, data))
                vol_blocks.append(np.asarray(idx, dtype=np.int64))
        faces = _att(tvar, "face_node_connectivity")
        rows = _connectivity(nc, faces, face_dim, nn) if faces else []
        by_count = {}
        for r, row in enumerate(rows):
            if len(row) < 3:
                raise ReadError(f"meshio++: ugrid_nc: face {r} has {len(row)} nodes")
            by_count.setdefault(len(row), []).append(r)
        for count in sorted(by_count):
            idx = by_count[count]
            data = np.asarray([rows[r] for r in idx], dtype=np.int64)
            kind = {3: "triangle", 4: "quad"}.get(count, "polygon")
            cells.append(CellBlock(kind, data))
            face_blocks.append(np.asarray(idx, dtype=np.int64))
        num_edges = 0
        edges = _att(tvar, "edge_node_connectivity")
        if edges:
            erows = _connectivity(nc, edges, edge_dim, nn)
            num_edges = len(erows)
            if num_edges:
                if any(len(r) != 2 for r in erows):
                    raise ReadError(
                        "meshio++: ugrid_nc: an edge does not have two nodes"
                    )
                cells.append(CellBlock("line", np.asarray(erows, dtype=np.int64)))
        step = _resolve_step(times, time_step)
        field_data = {}
        crs = _grid_mapping_crs(nc, coords[0]) if coords else ""
        if crs:
            field_data[CRS_KEY] = np.frombuffer(
                crs.encode("utf-8"), dtype=np.uint8
            ).copy()
        if times:
            field_data["meshio:time"] = np.array([times[step]])
        point_data, vol_data, face_data, edge_data = {}, {}, {}, {}
        locations = {
            "node": node_dim,
            "volume": vol_dim,
            "face": face_dim,
            "edge": edge_dim,
        }
        buckets = {
            "node": point_data,
            "volume": vol_data,
            "face": face_data,
            "edge": edge_data,
        }
        for vname, var in nc.variables.items():
            location = _location(nc, topo, locations, vname)
            loc_dim = locations.get(location)
            if loc_dim is None:
                continue
            name = _att(var, NAME_ATT) or vname
            dims = var.dimensions
            var.set_auto_mask(False)
            k = 1 if (dims and time_dim is not None and dims[0] == time_dim) else 0
            if k >= len(dims) or dims[k] != loc_dim:
                warn(
                    f"ugrid_nc: '{vname}' is not laid out as ([time,] {location}"
                    "[, components]); skipped"
                )
                continue
            data = _blank_missing(var, np.asarray(var[step] if k else var[:]))
            width = int(np.prod(data.shape[1:])) if data.ndim > 1 else 1
            data = (
                data.reshape(data.shape[0]) if width == 1 else data.reshape(-1, width)
            )
            buckets[location][name] = data
        cell_data = {}
        names = sorted(set(vol_data) | set(face_data) | set(edge_data))
        for name in names:
            like = (
                vol_data[name]
                if name in vol_data
                else face_data[name] if name in face_data else edge_data[name]
            )
            blocks = [
                vol_data[name][idx] if name in vol_data else _pad(like, len(idx))
                for idx in vol_blocks
            ]
            blocks += [
                face_data[name][idx] if name in face_data else _pad(like, len(idx))
                for idx in face_blocks
            ]
            if num_edges:
                blocks.append(
                    edge_data[name] if name in edge_data else _pad(like, num_edges)
                )
            if blocks:
                cell_data[name] = blocks
    mesh = Mesh(
        points, cells, point_data=point_data, cell_data=cell_data, field_data=field_data
    )
    # Data on the facets of the topology's cells (roadmap 8.4): faces of a
    # volume topology, edges of a face topology carry meshio:side_of.
    facet_blocks = set()
    if vol_blocks and face_data:
        facet_blocks.update(range(len(vol_blocks), len(vol_blocks) + len(face_blocks)))
    if not vol_blocks and face_blocks and edge_data and num_edges:
        facet_blocks.add(len(face_blocks))
    missing = attach_side_of(mesh, facet_blocks)
    if missing:
        warn(
            f"ugrid_nc: {missing} face(s) or edge(s) carrying data bound no cell; "
            "their meshio:side_of is (-1, -1)."
        )
    if times:
        # The full series, so `read_metadata` counts steps after a full read.
        mesh.time_values = np.asarray(times, dtype=np.float64)
    return mesh


def _sanitize(name):
    out = re.sub(r"[^A-Za-z0-9_.\-]", "_", name)
    if not out or not (out[0].isalpha() or out[0] == "_"):
        out = "_" + out
    return out


_VOLUME_SHAPE_CODES = {"tetra": 0, "wedge": 1, "hexahedron": 2, "pyramid": 3}


def _write_topology(nc, mesh):
    vol_blocks, face_blocks, line_blocks = [], [], []
    for b, block in enumerate(mesh.cells):
        if block.type in _VOLUME_SHAPE_CODES:
            vol_blocks.append(b)
        elif block.type in ("triangle", "quad", "polygon"):
            face_blocks.append(b)
        elif block.type == "line":
            line_blocks.append(b)
        else:
            raise WriteError(
                f"meshio++: ugrid_nc: a '{block.type}' block has no UGRID topology; "
                "write tetra/pyramid/wedge/hexahedron, triangles, quads, polygons and lines"
            )
    vol_rows, vol_shapes = [], []
    for b in vol_blocks:
        code = _VOLUME_SHAPE_CODES[mesh.cells[b].type]
        for r in mesh.cells[b].data:
            vol_rows.append(np.asarray(r, dtype=np.int64))
            vol_shapes.append(code)
    face_rows = []
    for b in face_blocks:
        data = mesh.cells[b].data
        face_rows += [np.asarray(r, dtype=np.int64) for r in data]
    edge_rows = [np.asarray(mesh.cells[b].data, dtype=np.int64) for b in line_blocks]
    points = np.asarray(mesh.points, dtype=np.float64)
    with_z = bool(vol_blocks) or (
        points.shape[1] > 2 and bool(np.any(points[:, 2] != 0.0))
    )
    nc.Conventions = "CF-1.8 UGRID-1.0"
    nc.createDimension("nmesh_node", len(points))
    topo = nc.createVariable("mesh", "i4")
    crs = mesh_crs(mesh)
    if crs:
        # The mesh's CRS as a CF grid_mapping variable (roadmap 9.10.2).
        gm = nc.createVariable("mesh_crs", "i4")
        if "[" in crs:
            gm.crs_wkt = crs
        else:
            gm.epsg_code = crs
            if crs.startswith("EPSG:") and crs[5:].isdigit():
                gm.epsg = np.int32(int(crs[5:]))
    topo.cf_role = "mesh_topology"
    topo.long_name = "Topology data of the mesh"
    topo.topology_dimension = np.int32(3 if vol_blocks else 2 if face_blocks else 1)
    topo.node_coordinates = (
        "mesh_node_x mesh_node_y mesh_node_z" if with_z else "mesh_node_x mesh_node_y"
    )
    for c, axis in enumerate("xyz"):
        if axis == "z" and not with_z:
            break
        v = nc.createVariable(f"mesh_node_{axis}", "f8", ("nmesh_node",))
        v.standard_name = f"projection_{axis}_coordinate"
        if crs:
            v.grid_mapping = "mesh_crs"
        v[:] = points[:, c] if c < points.shape[1] else 0.0
    if vol_blocks:
        max_vol = max(len(r) for r in vol_rows)
        nc.createDimension("nmesh_volume", len(vol_rows))
        nc.createDimension("nmesh_volume_max_nodes", max_vol)
        vv = nc.createVariable(
            "mesh_volume_nodes",
            "i4",
            ("nmesh_volume", "nmesh_volume_max_nodes"),
            fill_value=np.int32(-1),
        )
        vv.cf_role = "volume_node_connectivity"
        vv.start_index = np.int32(0)
        conn = np.full((len(vol_rows), max_vol), -1, dtype=np.int32)
        for r, row in enumerate(vol_rows):
            conn[r, : len(row)] = row
        vv[:] = conn
        sv = nc.createVariable("mesh_volume_shape_type", "i4", ("nmesh_volume",))
        sv.flag_values = np.array([0, 1, 2, 3], dtype=np.int32)
        sv.flag_meanings = "tetrahedron wedge hexahedron pyramid"
        sv[:] = np.asarray(vol_shapes, dtype=np.int32)
        topo.volume_node_connectivity = "mesh_volume_nodes"
        topo.volume_dimension = "nmesh_volume"
        topo.volume_shape_type = "mesh_volume_shape_type"
    if face_blocks:
        max_nodes = max(len(r) for r in face_rows)
        nc.createDimension("nmesh_face", len(face_rows))
        nc.createDimension("nmesh_face_max_nodes", max_nodes)
        fv = nc.createVariable(
            "mesh_face_nodes",
            "i4",
            ("nmesh_face", "nmesh_face_max_nodes"),
            fill_value=np.int32(-1),
        )
        fv.cf_role = "face_node_connectivity"
        fv.start_index = np.int32(0)
        conn = np.full((len(face_rows), max_nodes), -1, dtype=np.int32)
        for r, row in enumerate(face_rows):
            conn[r, : len(row)] = row
        fv[:] = conn
        topo.face_node_connectivity = "mesh_face_nodes"
        topo.face_dimension = "nmesh_face"
    if line_blocks:
        edges = np.concatenate(edge_rows)
        nc.createDimension("nmesh_edge", len(edges))
        nc.createDimension("Two", 2)
        ev = nc.createVariable("mesh_edge_nodes", "i4", ("nmesh_edge", "Two"))
        ev.cf_role = "edge_node_connectivity"
        ev.start_index = np.int32(0)
        ev[:] = edges.astype(np.int32)
        topo.edge_node_connectivity = "mesh_edge_nodes"
        topo.edge_dimension = "nmesh_edge"
    return vol_blocks, face_blocks, line_blocks


def write(filename, mesh):
    nc4 = _netcdf4()
    with nc4.Dataset(str(filename), "w", format="NETCDF4") as nc:
        vol_blocks, face_blocks, line_blocks = _write_topology(nc, mesh)

        def define(name, var_name, location, dim, array):
            array = np.asarray(array)
            dims = (dim,)
            if array.ndim > 1:
                width = int(np.prod(array.shape[1:]))
                array = array.reshape(len(array), width)
                if width != 1:
                    comp = f"n{var_name}_comp"
                    nc.createDimension(comp, width)
                    dims = (dim, comp)
                else:
                    array = array.reshape(-1)
            v = nc.createVariable(var_name, array.dtype, dims)
            v.mesh = "mesh"
            v.location = location
            if var_name != name:
                setattr(v, NAME_ATT, name)
            v[:] = array

        for name in sorted(mesh.point_data):
            define(name, _sanitize(name), "node", "nmesh_node", mesh.point_data[name])
        for name in sorted(mesh.cell_data):
            arrays = mesh.cell_data[name]
            if len(arrays) != len(mesh.cells):
                continue
            vparts = [np.asarray(arrays[b]) for b in vol_blocks]
            fparts = [np.asarray(arrays[b]) for b in face_blocks]
            eparts = [np.asarray(arrays[b]) for b in line_blocks]
            if vparts:
                define(
                    name,
                    _sanitize(name),
                    "volume",
                    "nmesh_volume",
                    np.concatenate(vparts),
                )
            if fparts:
                define(
                    name,
                    _sanitize(name) + ("_face" if vparts else ""),
                    "face",
                    "nmesh_face",
                    np.concatenate(fparts),
                )
            if eparts:
                define(
                    name,
                    _sanitize(name) + ("_edge" if (vparts or fparts) else ""),
                    "edge",
                    "nmesh_edge",
                    np.concatenate(eparts),
                )


class SeriesWriter:
    """Pure-Python netCDF4 time-series writer for UGRID NetCDF."""

    def __init__(self, filename):
        self._filename = str(filename)
        self._nc = None
        self._time_var = None
        self._step = 0
        self._vol_blocks = []
        self._face_blocks = []
        self._line_blocks = []
        self._num_blocks = 0
        self._vars = {}

    def __enter__(self):
        return self

    def __exit__(self, *_exc):
        self.close()

    def write_points_cells(self, mesh):
        if self._nc is not None:
            raise WriteError(
                "meshio++: ugrid_nc: write_points_cells has already been called"
            )
        nc4 = _netcdf4()
        self._nc = nc4.Dataset(self._filename, "w", format="NETCDF4")
        self._nc.createDimension("time", None)
        self._time_var = self._nc.createVariable("time", "f8", ("time",))
        self._time_var.standard_name = "time"
        self._vol_blocks, self._face_blocks, self._line_blocks = _write_topology(
            self._nc, mesh
        )
        self._num_blocks = len(mesh.cells)

    def _get_or_define(self, name, var_name, location, dim, array):
        array = np.asarray(array)
        if array.ndim > 1:
            width = int(np.prod(array.shape[1:]))
            array = array.reshape(len(array), width)
            if width == 1:
                array = array.reshape(-1)
        if var_name not in self._vars:
            dims = ("time", dim)
            if array.ndim > 1:
                comp = f"n{var_name}_comp"
                self._nc.createDimension(comp, array.shape[1])
                dims = ("time", dim, comp)
            v = self._nc.createVariable(var_name, array.dtype, dims)
            v.mesh = "mesh"
            v.location = location
            if var_name != name:
                setattr(v, NAME_ATT, name)
            self._vars[var_name] = v
        return self._vars[var_name], array

    def write_data(self, time, point_data=None, cell_data=None):
        if self._nc is None:
            raise WriteError(
                "meshio++: ugrid_nc: call write_points_cells before write_data"
            )
        step = self._step
        self._step += 1
        self._time_var[step] = float(time)
        if point_data:
            for name in sorted(point_data):
                v, arr = self._get_or_define(
                    name, _sanitize(name), "node", "nmesh_node", point_data[name]
                )
                v[step] = arr
        if cell_data:
            for name in sorted(cell_data):
                arrays = cell_data[name]
                if len(arrays) != self._num_blocks:
                    continue
                vparts = [np.asarray(arrays[b]) for b in self._vol_blocks]
                fparts = [np.asarray(arrays[b]) for b in self._face_blocks]
                eparts = [np.asarray(arrays[b]) for b in self._line_blocks]
                if vparts:
                    v, arr = self._get_or_define(
                        name,
                        _sanitize(name),
                        "volume",
                        "nmesh_volume",
                        np.concatenate(vparts),
                    )
                    v[step] = arr
                if fparts:
                    v, arr = self._get_or_define(
                        name,
                        _sanitize(name) + ("_face" if vparts else ""),
                        "face",
                        "nmesh_face",
                        np.concatenate(fparts),
                    )
                    v[step] = arr
                if eparts:
                    v, arr = self._get_or_define(
                        name,
                        _sanitize(name) + ("_edge" if (vparts or fparts) else ""),
                        "edge",
                        "nmesh_edge",
                        np.concatenate(eparts),
                    )
                    v[step] = arr

    def write_step(self, time, mesh):
        if self._nc is None:
            self.write_points_cells(mesh)
        self.write_data(time, point_data=mesh.point_data, cell_data=mesh.cell_data)

    def close(self):
        if self._nc is not None:
            self._nc.close()
            self._nc = None
