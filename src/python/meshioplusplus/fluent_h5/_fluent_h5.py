"""
Ansys Fluent's HDF5 case and data files (``.cas.h5``, ``.msh.h5``, ``.dat.h5``: Fluent
calls them CFF, Common Fluids Format). The mesh is the face list of a legacy ``.cas``
in datasets, and the cells are rebuilt by the same code. See doc/formats/fluent_h5.md.
"""

import os
import re

import numpy as np

from .._common import warn
from .._exceptions import ReadError
from ..ansys._ansys import _add_fields, _from_faces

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
    import h5py

    try:
        return h5py.File(path, "r")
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
