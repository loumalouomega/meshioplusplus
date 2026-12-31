"""
Ansys Fluent's HDF5 case and data files (``.cas.h5``, ``.msh.h5``, ``.dat.h5``: Fluent
calls them CFF, Common Fluids Format). The mesh is the face list of a legacy ``.cas``
in datasets, and the cells are rebuilt by the same code. See doc/formats/fluent_h5.md.
"""

import os
import re

import numpy as np

from .. import _provenance
from .._common import warn
from .._exceptions import ReadError, WriteError
from .._read_limits import open_hdf5
from ..ansys._ansys import (
    _add_fields,
    _case_of,
    _data_beside,
    _from_faces,
    _holds,
    _out_names,
    _out_report,
    _out_stale,
)

_THREAD = re.compile(rb"\(\s*(?:39|45)\s*\(\s*(\d+)\s+([^\s()]+)\s+([^\s()]+)")

# Names that are not the lower case of what follows "SV_": those of a legacy .dat.
_FIELDS = {
    "BF_V": "body_forces",
    "D": "ted",
    "FLUX": "mass_flux",
    "H": "enthalpy",
    "HEAT_FLUX": "boundary_heat_flux",
    "K": "tke",
    "MU_T": "mu_turb",
    "O": "sdr",
    "P": "pressure",
    "RAD_HEAT_FLUX": "boundary_rad_heat_flux",
    "T": "temperature",
    "U": "x_velocity",
    "V": "y_velocity",
    "W": "z_velocity",
    "WALL_V": "wall_velocity",
    "WALL_YPLUS": "yplus",
    "WALL_YPLUS_UTAU": "yplus_utau",
}


def _field_name(name):
    """``SV_P`` is ``pressure`` and ``SV_P_M1`` ``pressure_m1``; the lower case of a
    name this table does not have."""
    if not name.startswith("SV_"):
        return name
    base, suffix = name[3:], ""
    for s in ("_M1", "_M2", "_MEAN", "_RMS"):
        if base.endswith(s) and len(base) > len(s):
            base, suffix = base[: -len(s)], s.lower()
            break
    return _FIELDS.get(base, base.lower()) + suffix


def _open(path):
    try:
        return open_hdf5(path)
    except OSError as exc:
        raise ReadError(f"Fluent HDF5: could not open {path}: {exc}") from None


def _group(parent, name):
    import h5py

    g = parent.get(name)
    if not isinstance(g, h5py.Group):
        raise ReadError(f"Fluent HDF5: no group {parent.name.rstrip('/')}/{name}")
    return g


def _dataset(parent, name):
    import h5py

    d = parent.get(name)
    if not isinstance(d, h5py.Dataset):
        raise ReadError(f"Fluent HDF5: no dataset {parent.name.rstrip('/')}/{name}")
    return d


def _attr(obj, name):
    if name not in obj.attrs:
        raise ReadError(f"Fluent HDF5: {obj.name} has no attribute {name}")
    return int(np.ravel(obj.attrs[name])[0])


def _sections(group):
    """The numbered children of a group, in number order."""
    return [group[k] for k in sorted((k for k in group if k.isdigit()), key=int)]


def _range(obj, count):
    """The 1-based id range of a section, checked against ``count`` ids."""
    first, last = _attr(obj, "minId"), _attr(obj, "maxId")
    if first < 1 or last < first - 1 or last > count:
        raise ReadError(
            f"Fluent HDF5: {obj.name} has the ids {first} to {last} of {count}"
        )
    return first, last


def _count(mesh, attribute, held):
    """The declared count, which must not exceed the ``held`` rows the file stores."""
    n = _attr(mesh, attribute)
    if n < 0 or n > held:
        raise ReadError(
            f"Fluent HDF5: {mesh.name} declares {attribute} {n}, and holds {held}"
        )
    return n


def _zones(topology, default):
    """The rows of a ``zoneTopology`` group: id, first and last id and type, which a
    file may leave out."""
    columns = [
        _dataset(topology, k)[()].ravel().astype(np.int64)
        for k in ("id", "minId", "maxId")
    ]
    if "zoneType" in topology:
        columns.append(_dataset(topology, "zoneType")[()].ravel().astype(np.int64))
    else:
        columns.append(np.full(len(columns[0]), default, dtype=np.int64))
    if len({len(c) for c in columns}) != 1:
        raise ReadError(f"Fluent HDF5: the columns of {topology.name} differ in length")
    return list(zip(*(c.tolist() for c in columns)))


def _string(dataset):
    value = np.ravel(dataset[()])
    if not len(value):
        return b""
    value = value[0]
    value = value.encode() if isinstance(value, str) else bytes(value)
    return value.split(b"\0")[0]


def _names(f, cells, faces):
    """Zone names and types: of the "Thread Variables" settings, else the names the
    zone tables list."""
    names, types = {}, {}
    for topology in (cells, faces):
        if "name" in topology:
            listed = _string(_dataset(topology, "name")).decode("utf-8", "replace")
            ids = _dataset(topology, "id")[()].ravel().tolist()
            names.update((i, n) for i, n in zip(ids, listed.split(";")) if n)
    if "settings/Thread Variables" in f:
        text = _string(_dataset(f, "settings/Thread Variables"))
        for m in _THREAD.finditer(text):
            name = m.group(3).decode("utf-8", "replace")
            names[int(m.group(1))] = name
            types[name] = m.group(2).decode("utf-8", "replace")
    return names, types


def _owners(faces, name, count):
    """The cell on one side of every face, 0 where there is none."""
    out = np.zeros(count, dtype=np.int64)
    for s in _sections(_group(faces, name)) if name in faces else ():
        first, last = _range(s, count)
        if s.size != last - first + 1:
            raise ReadError(f"Fluent HDF5: {s.name} does not match its id range")
        out[first - 1 : last] = s[()].ravel()
    return out


def _tree(group, count):
    """``{refined id: the ids that replace it}`` of a ``tree`` group."""
    out = {}
    for s in _sections(group):
        first, last = _range(s, count)
        nkids = _dataset(s, "nkids")[()].ravel().astype(np.int64)
        kids = _dataset(s, "kids")[()].ravel().astype(np.int64)
        if len(nkids) != last - first + 1 or (nkids < 0).any():
            raise ReadError(f"Fluent HDF5: {s.name} does not match its id range")
        ends = np.cumsum(nkids)
        if len(ends) and ends[-1] > len(kids):
            raise ReadError(f"Fluent HDF5: {s.name} names more children than it holds")
        for k, (a, b) in enumerate(zip(ends - nkids, ends)):
            out[first + k] = kids[a:b].tolist()
    return out


def _mapped(faces):
    """The faces of a non-conformal interface: pieces of the two boundary zones that
    meet there, which the cells keep instead."""
    out = set()
    if "interface/nciTopology" in faces:
        rows = _dataset(faces, "interface/nciTopology")[()]
        if rows.ndim != 2 or rows.shape[1] < 3:
            raise ReadError("Fluent HDF5: a malformed nciTopology")
        for first, last in rows[:, 1:3].tolist():
            out.update(range(first, min(last, _attr(faces.parent, "faceCount")) + 1))
    return out


def _read_case(f):
    import h5py

    mesh = _group(f, "meshes/1")
    if "special/Overset_DCI" in f:
        warn(
            "Fluent HDF5: an overset case; the cells its overset connectivity cuts "
            "away or overlaps are all read"
        )
    dim = _attr(mesh, "dimension")
    if dim not in (2, 3):
        raise ReadError(f"Fluent HDF5: a mesh of dimension {dim}")
    coords = _sections(_group(mesh, "nodes/coords"))
    if not all(isinstance(s, h5py.Dataset) and s.ndim for s in coords):
        raise ReadError("Fluent HDF5: /meshes/1/nodes/coords holds no coordinates")
    npoints = _count(mesh, "nodeCount", sum(len(s) for s in coords))
    points = np.zeros((npoints, dim))
    for s in coords:
        first, last = _range(s, npoints)
        values = s[()]
        if values.shape != (last - first + 1, dim):
            raise ReadError(f"Fluent HDF5: {s.name} does not match its id range")
        points[first - 1 : last] = values

    faces = _group(mesh, "faces")
    sections = _sections(_group(faces, "nodes"))
    nfaces = _count(
        mesh, "faceCount", sum(_dataset(s, "nnodes").size for s in sections)
    )
    c0, c1 = _owners(faces, "c0", nfaces), _owners(faces, "c1", nfaces)
    nodes = [()] * nfaces
    for s in sections:
        first, last = _range(s, nfaces)
        nnodes = _dataset(s, "nnodes")[()].ravel().astype(np.int64)
        flat = _dataset(s, "nodes")[()].ravel().astype(np.int64)
        if (
            len(nnodes) != last - first + 1
            or (nnodes < 0).any()
            or nnodes.sum() != len(flat)
        ):
            raise ReadError(f"Fluent HDF5: {s.name} does not match its id range")
        if len(flat) and (flat.min() < 1 or flat.max() > npoints):
            raise ReadError("Fluent HDF5: a face names a node outside the mesh")
        ends = np.cumsum(nnodes)
        flat = flat.tolist()
        for k, (a, b) in enumerate(zip((ends - nnodes).tolist(), ends.tolist())):
            nodes[first - 1 + k] = flat[a:b]

    cells = _group(mesh, "cells")
    zones = _zones(_group(cells, "zoneTopology"), 1)
    ncells = _attr(mesh, "cellCount")
    # A cell has at least three faces, and a face two cells.
    if ncells < 0 or ncells > nfaces:
        raise ReadError(
            f"Fluent HDF5: a mesh of {nfaces} faces declares {ncells} cells"
        )
    polyhedra = set()
    for s in _sections(_group(cells, "ctype")) if "ctype" in cells else ():
        first, last = _range(s, ncells)
        if "cell-types" in s:
            types = _dataset(s, "cell-types")[()].ravel()
            if len(types) != last - first + 1:
                raise ReadError(f"Fluent HDF5: {s.name} does not match its id range")
            polyhedra.update((np.flatnonzero(types == 7) + first).tolist())
        elif _attr(s, "elementType") == 7:
            polyhedra.update(range(first, last + 1))

    skip = _mapped(faces)
    rows = []
    for zone, first, last, kind in _zones(_group(faces, "zoneTopology"), 0):
        if first < 1 or last > nfaces:
            raise ReadError("Fluent HDF5: a face zone outside the mesh")
        rows += [
            (zone, kind, nodes[i - 1], int(c0[i - 1]), int(c1[i - 1]), i)
            for i in range(first, last + 1)
            if nodes[i - 1] and i not in skip
        ]
    cell_zones = []
    for zone, first, last, kind in zones:
        if first < 1 or last > ncells:
            raise ReadError("Fluent HDF5: a cell zone outside the mesh")
        cell_zones.append((zone, first, last, kind, 0))

    names, types = _names(
        f, _group(cells, "zoneTopology"), _group(faces, "zoneTopology")
    )
    out = _from_faces(
        points,
        1,
        dim,
        rows,
        cell_zones,
        names,
        tree=_tree(faces["tree"], nfaces) if "tree" in faces else None,
        parents=set(_tree(cells["tree"], ncells)) if "tree" in cells else (),
        polyhedra=polyhedra,
    )
    for name in sorted(types):
        out.field_data[f"fluent:zone_type:{name}"] = np.frombuffer(
            types[name].encode(), dtype=np.uint8
        ).copy()
    return out


def _read_data(f):
    """``{name: {"width", "cell", "face"}}`` of a ``.dat.h5``, per id."""
    import h5py

    results = _group(f, "results/1")
    fields = {}
    for phase in sorted(k for k in results if re.fullmatch(r"phase-\d+", k)):
        prefix = "" if phase == "phase-1" else f"{phase}:"
        for side in ("cells", "faces"):
            group = results[phase].get(side)
            if not isinstance(group, h5py.Group):
                continue
            for key in sorted(group):
                if not isinstance(group[key], h5py.Group):
                    continue
                name = prefix + _field_name(key)
                for s in _sections(group[key]):
                    first, last = _attr(s, "minId"), _attr(s, "maxId")
                    n = last - first + 1
                    if s.ndim not in (1, 2) or s.dtype.kind not in "fiu":
                        continue
                    if n < 0 or len(s) != n:
                        raise ReadError(
                            f"Fluent HDF5: {s.name} does not match its id range"
                        )
                    width = 1 if s.ndim == 1 else s.shape[1]
                    if not width:
                        continue
                    d = fields.setdefault(
                        name, {"width": width, "cell": {}, "face": {}}
                    )
                    if d["width"] != width:
                        raise ReadError(
                            f"Fluent HDF5: {s.name} has {width} components, the rest "
                            f"of its field {d['width']}"
                        )
                    values = s[()].astype(float).reshape(n, width)
                    d[side[:-1]].update(zip(range(first, last + 1), values))
    return fields


def _sibling(path):
    """The ``.dat.h5`` beside a ``.cas.h5``, or None."""
    if path.endswith(".cas.h5") and os.path.isfile(path[: -len(".cas.h5")] + ".dat.h5"):
        return path[: -len(".cas.h5")] + ".dat.h5"
    return None


def read(filename, data=None, sibling_data=True):
    """Read a Fluent HDF5 case; ``data`` names a ``.dat.h5`` file (the one beside a
    ``.cas.h5`` by default) whose variables become cell data."""
    path = os.fspath(filename)
    if data is None and sibling_data:
        data = _sibling(path)
    try:
        with _open(path) as f:
            mesh = _read_case(f)
        if data is not None:
            with _open(os.fspath(data)) as f:
                _add_fields(mesh, _read_data(f))
    except (OSError, RuntimeError, KeyError, TypeError, ValueError) as exc:
        # h5py's own words for a damaged file.
        raise ReadError(f"Fluent HDF5: {exc}") from exc
    del mesh._fluent_ids
    return mesh


def _dataset_name(array):
    """``(phase, dataset)`` for an array: ``SV_P`` for ``pressure``, the array's own name
    when the reader would not find it again in one of Fluent's, ``""`` when a dataset
    cannot have the name."""
    m = re.fullmatch(r"(phase-\d{1,5}):(.*)", array, re.DOTALL)
    phase, name = m.groups() if m and m.group(1) != "phase-1" else ("phase-1", array)
    base, suffix = name.upper(), ""
    for s in ("_M1", "_M2", "_MEAN", "_RMS"):
        if base.endswith(s) and len(base) > len(s):
            base, suffix = base[: -len(s)], s
            break
    base = {v: k for k, v in _FIELDS.items()}.get(base.lower(), base)
    for r in (f"SV_{base}{suffix}", name):
        if r not in ("", ".", "fields") and not set("/;") & set(r):
            if _field_name(r) == name:
                return phase, r
    return phase, ""


def _put_attr(obj, name, value, dtype="<u8"):
    obj.attrs.create(name, np.array([value], dtype=dtype))


def _put_range(obj, first, last):
    _put_attr(obj, "minId", first)
    _put_attr(obj, "maxId", last)


def _put_string(group, name, text):
    raw = text.encode()
    group.create_dataset(name, data=np.array([raw], dtype=f"S{len(raw) + 1}"))


def _put(group, name, values, dtype):
    """A dataset with its ``chunkDim``, which Fluent stores beside each."""
    values = np.asarray(values, dtype=dtype)
    options = {"compression": "gzip", "compression_opts": 4} if values.size else {}
    out = group.create_dataset(name, data=values, **options)
    _put_attr(out, "chunkDim", len(values))
    return out


def _put_settings(f):
    settings = f.create_group("settings")
    line = _provenance.lines(_provenance.SlotTier.SINGLE_LINE)[0]
    _put_string(settings, "Origin", line)
    _put_string(settings, "Solver", "ANSYS_FLUENT")
    _put_string(settings, "Version", "20.2")  # the layout is that version's
    return settings


def _put_zones(parent, zones, dim, type_name, types):
    """The rows of a ``zoneTopology``, one dataset per column."""
    group = parent.create_group("zoneTopology")
    if max(z.id for z in zones) > np.iinfo(np.int32).max:
        raise WriteError("Fluent HDF5: a zone id does not fit 32 bits")
    none = [0] * len(zones)
    _put(group, "id", [z.id for z in zones], "<i4")
    _put(group, "dimension", [dim] * len(zones), "<u8")
    _put(group, "minId", [z.first for z in zones], "<u8")
    _put(group, "maxId", [z.last for z in zones], "<u8")
    _put(group, type_name, types, "<i4")
    _put(group, "zoneType", [z.code for z in zones], "<i4")
    _put(group, "childZoneId", none, "<i4")
    listed = "cellType;childZoneId;zoneType;name"
    if type_name == "faceType":
        _put(group, "shadowZoneId", none, "<i4")
        _put(group, "flags", none, "<i4")
        listed = "childZoneId;faceType;flags;shadowZoneId;zoneType;name"
    _put_string(group, "fields", listed)
    _put_string(group, "name", ";".join(z.name for z in zones))
    _put_attr(group, "nZones", len(zones))


def _put_case(f, case):
    npoints, nfaces = len(case.points), len(case.faces)
    mesh = f.create_group("meshes/1")
    _put_attr(mesh, "dimension", case.dim, "<i4")
    _put_attr(mesh, "version", 2, "<i4")
    for what, n in (("node", npoints), ("face", nfaces), ("cell", len(case.cells))):
        _put_attr(mesh, f"{what}Count", n)
        _put_attr(mesh, f"{what}Offset", 0)

    nodes = mesh.create_group("nodes")
    _put_range(
        _put(nodes.create_group("coords"), "1", case.points[:, : case.dim], "<f8"),
        1,
        npoints,
    )
    zones = nodes.create_group("zoneTopology")
    _put(zones, "id", [1], "<i4")
    for name, value in (("dimension", case.dim), ("minId", 1), ("maxId", npoints)):
        _put(zones, name, [value], "<u8")
    _put_attr(zones, "nZones", 1)

    faces = mesh.create_group("faces")
    sizes = [len(row) for row, _, _ in case.faces]
    if max(sizes) > np.iinfo(np.int16).max:
        raise WriteError("Fluent HDF5: a face with more than 32,767 nodes")
    section = faces.create_group("nodes/1")
    _put(section, "nnodes", sizes, "<i2")
    _put(section, "nodes", [n + 1 for row, _, _ in case.faces for n in row], "<u4")
    _put_range(section, 1, nfaces)
    _put_attr(faces["nodes"], "nSections", 1)
    c0 = faces.create_group("c0")
    _put_range(_put(c0, "1", [c for _, c, _ in case.faces], "<u4"), 1, nfaces)
    _put_attr(c0, "nSections", 1)
    # Only the interior faces have a cell on their other side.
    c1 = faces.create_group("c1")
    interior = [z for z in case.face_zones if z.type == "interior"]
    for k, z in enumerate(interior, 1):
        cells = [c for _, _, c in case.faces[z.first - 1 : z.last]]
        _put_range(_put(c1, str(k), cells, "<u4"), z.first, z.last)
    _put_attr(c1, "nSections", len(interior))
    types = [case.face_type(z) for z in case.face_zones]
    _put_zones(faces, case.face_zones, case.dim, "faceType", types)

    cells = mesh.create_group("cells")
    ctype = cells.create_group("ctype")
    types = [case.element_type(z) for z in case.cell_zones]
    for k, (z, kind) in enumerate(zip(case.cell_zones, types), 1):
        section = ctype.create_group(str(k))
        _put_attr(section, "elementType", kind, "<i2")
        _put_range(section, z.first, z.last)
        if kind == 0:
            _put(section, "cell-types", case.cell_types[z.first - 1 : z.last], "<i2")
    _put_attr(ctype, "nSections", len(types))
    _put_zones(cells, case.cell_zones, case.dim, "cellType", types)

    settings = _put_settings(f)
    _put_string(settings, "Cortex Variables", "(38 ())")
    _put_string(settings, "Domain Variables", "(64 ())")
    _put_string(settings, "Rampant Variables", "(37 ())")
    _put_string(settings, "TGrid Variables", "(60 ())")
    threads = "\n".join(
        f"(39 ({z.id} {z.type} {z.name} 1)(\n))"
        for z in case.cell_zones + case.face_zones
    )
    _put_string(settings, "Thread Variables", threads)


def _put_field(side, name, values, single, zones):
    """The values of one array on the zones that have any: a section for each run of
    zones whose ids follow one another."""
    runs = []
    for z in zones:
        if not _holds(values, z):
            continue
        if runs and runs[-1][1] + 1 == z.first:
            runs[-1][1] = z.last
        else:
            runs.append([z.first, z.last])
    if not runs:
        return
    group = side.create_group(name)
    for k, (first, last) in enumerate(runs, 1):
        rows = values[first - 1 : last]
        rows = rows[:, 0] if rows.shape[1] == 1 else rows
        _put_range(_put(group, str(k), rows, "<f4" if single else "<f8"), first, last)
    _put_attr(group, "nSections", len(runs))


def _put_data(f, case_name, mesh, case, names):
    settings = _put_settings(f)
    _put_string(settings, "Case File", os.path.basename(case_name))
    _put_string(settings, "Data Variables", "(37 ())")
    results = f.create_group("results")
    _put_attr(results, "version", 1, "<i4")
    run = results.create_group("1")
    _put_attr(run, "version", 2, "<i4")
    for phase in sorted(names):
        group = run.create_group(phase)
        _put_attr(group, "phaseId", int(phase[6:]), "<i2")
        cells, faces = group.create_group("cells"), group.create_group("faces")
        for name, array in sorted(names[phase].items()):
            _, single, on_cells, on_faces = case.field(mesh, array)
            _put_field(cells, name, on_cells, single, case.cell_zones)
            _put_field(faces, name, on_faces, single, case.face_zones)
        for side in (cells, faces):
            _put_string(side, "fields", "".join(f"{k};" for k in side))
            _put_attr(side, "version", 1, "<i4")


def write(filename, mesh):
    """Write a mesh as a Fluent HDF5 case and its cell data as the ``.dat.h5`` beside it:
    the twin of ``write_fluent_h5``, with the same datasets."""
    import h5py

    case = _case_of(mesh)
    if max(len(case.points), len(case.faces)) >= np.iinfo(np.uint32).max:
        raise WriteError("Fluent HDF5: an id does not fit 32 bits")
    path = os.fspath(filename)
    data = _data_beside(path, ".h5")
    names, unknown = {}, []
    for array in _out_names(mesh) if data else ():
        phase, name = _dataset_name(array)
        if not name or name in names.setdefault(phase, {}):
            unknown.append(array)
        else:
            names[phase][name] = array
    names = {phase: found for phase, found in names.items() if found}
    _out_report(
        mesh, bool(data), unknown, "a dataset cannot have the name of these arrays"
    )
    if not names:
        _out_stale(data)
    try:
        with h5py.File(path, "w") as f:
            _put_case(f, case)
        if names:
            with h5py.File(data, "w") as f:
                _put_data(f, path, mesh, case, names)
    except OSError as exc:
        raise WriteError(f"Fluent HDF5: could not write {path}: {exc}") from None
