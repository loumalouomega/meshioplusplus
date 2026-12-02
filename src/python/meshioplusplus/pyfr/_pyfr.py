"""Pure-Python h5py reference for PyFR HDF5 meshes (.pyfrm) and solutions (.pyfrs)."""

import re

import numpy as np

from .._exceptions import ReadError, WriteError
from .._mesh import CellBlock, Mesh
from .._regions import Region

_ETYPE_RANK = {"tri": 0, "quad": 1, "tet": 2, "pyr": 3, "pri": 4, "hex": 5}
_SPT_RE = re.compile(r"^spt_(tri|quad|tet|hex|pri|pyr)_p(\d+)$")
_BCON_RE = re.compile(r"^bcon_(.+)_p(\d+)$")


def _h5py():
    try:
        import h5py
    except ImportError as exc:
        raise ImportError(
            "meshio++: pyfr: reading or writing .pyfrm/.pyfrs without the C++ HDF5 "
            "core requires h5py"
        ) from exc
    return h5py


def _cell_type_from_spt(etype, n_spts):
    table = {
        ("tri", 3): "triangle",
        ("tri", 6): "triangle6",
        ("quad", 4): "quad",
        ("quad", 9): "quad9",
        ("tet", 4): "tetra",
        ("tet", 10): "tetra10",
        ("hex", 8): "hexahedron",
        ("hex", 27): "hexahedron27",
        ("pri", 6): "wedge",
        ("pri", 15): "wedge15",
        ("pri", 18): "wedge18",
        ("pyr", 5): "pyramid",
        ("pyr", 13): "pyramid13",
    }
    if (etype, n_spts) in table:
        return table[(etype, n_spts)]
    ho = {
        "tri": (3, "vtk_lagrange_triangle"),
        "quad": (4, "vtk_lagrange_quadrilateral"),
        "tet": (4, "vtk_lagrange_tetra"),
        "hex": (8, "vtk_lagrange_hexahedron"),
        "pri": (6, "vtk_lagrange_wedge"),
    }
    if etype in ho and n_spts > ho[etype][0]:
        return ho[etype][1]
    raise ReadError(
        f"meshio++: pyfr: unsupported element '{etype}' with {n_spts} shape points"
    )


def _etype_from_cell(cell_type):
    if cell_type in ("triangle", "triangle6", "vtk_lagrange_triangle"):
        return "tri"
    if cell_type in ("quad", "quad9", "vtk_lagrange_quadrilateral"):
        return "quad"
    if cell_type in ("tetra", "tetra10", "vtk_lagrange_tetra"):
        return "tet"
    if cell_type in ("pyramid", "pyramid13"):
        return "pyr"
    if cell_type in ("wedge", "wedge15", "wedge18", "vtk_lagrange_wedge"):
        return "pri"
    if cell_type in ("hexahedron", "hexahedron27", "vtk_lagrange_hexahedron"):
        return "hex"
    raise WriteError(
        f"meshio++: pyfr: unsupported cell type '{cell_type}' "
        "(expected triangle/quad/tetra/pyramid/wedge/hexahedron)"
    )


def _parse_stats(text):
    fields = []
    tcurr = None
    for raw in text.splitlines():
        line = raw.strip()
        if "=" not in line:
            continue
        key, val = (p.strip() for p in line.split("=", 1))
        if key == "fields":
            fields = [f.strip() for f in val.split(",") if f.strip()]
        elif key == "tcurr":
            try:
                tcurr = float(val)
            except ValueError:
                pass
    return fields, tcurr


def read(filename, solution=None):
    h5py = _h5py()
    try:
        f = h5py.File(str(filename), "r")
    except OSError as exc:
        raise ReadError(f"meshio++: pyfr: cannot open '{filename}': {exc}") from None
    with f:
        spts = []
        bcons = []
        for name in f.keys():
            m = _SPT_RE.match(name)
            if m:
                spts.append(
                    (_ETYPE_RANK[m.group(1)], int(m.group(2)), m.group(1), name)
                )
                continue
            mb = _BCON_RE.match(name)
            if mb:
                bcons.append((mb.group(1), int(mb.group(2)), name))
        if not spts:
            raise ReadError(
                f"meshio++: pyfr: no 'spt_<type>_p<n>' datasets found in '{filename}'"
            )
        spts.sort()
        bcons.sort()

        coords = []
        pt_map = {}

        def intern_point(x, y, z):
            key = (
                0.0 if x == 0.0 else float(x),
                0.0 if y == 0.0 else float(y),
                0.0 if z == 0.0 else float(z),
            )
            pid = pt_map.get(key)
            if pid is None:
                pid = len(coords)
                coords.append(key)
                pt_map[key] = pid
            return pid

        cells = []
        blocks = []
        lookup = {}
        global_cell = 0
        for _rank, part, etype, dname in spts:
            arr = np.asarray(f[dname][()], dtype=np.float64)
            if arr.ndim != 3 or arr.shape[2] not in (2, 3):
                raise ReadError(
                    f"meshio++: pyfr: dataset '{dname}' must have shape (n_spts, n_elems, 2|3)"
                )
            n_spts, n_elems, ndims = arr.shape
            ctype = _cell_type_from_spt(etype, n_spts)
            conn = np.empty((n_elems, n_spts), dtype=np.int64)
            for e in range(n_elems):
                for s in range(n_spts):
                    x = arr[s, e, 0]
                    y = arr[s, e, 1]
                    z = arr[s, e, 2] if ndims == 3 else 0.0
                    conn[e, s] = intern_point(x, y, z)
            cells.append(CellBlock(ctype, conn))
            blocks.append((etype, part, n_elems))
            lookup[(etype, part)] = (global_cell, n_elems)
            global_cell += n_elems

        bc_sides = {}
        for bc_name, part, dname in bcons:
            rows = f[dname][()]
            sides = bc_sides.setdefault(bc_name, [])
            for row in rows:
                et = row[0]
                if isinstance(et, (bytes, np.bytes_)):
                    et = et.decode("ascii", errors="ignore").rstrip("\x00")
                else:
                    et = str(et)
                eidx = int(row[1])
                fidx = int(row[2])
                info = lookup.get((et, part))
                if info is None or not (0 <= eidx < info[1]):
                    continue
                sides.append((info[0] + eidx, fidx))

        regions = []
        for bc_name in sorted(bc_sides):
            idx = np.asarray(bc_sides[bc_name], dtype=np.int64).reshape(-1, 2)
            regions.append(Region(bc_name, "side", idx))

    points = np.asarray(coords, dtype=np.float64).reshape(-1, 3)
    cell_data = {}
    field_data = {}

    if solution:
        try:
            sf = h5py.File(str(solution), "r")
        except OSError as exc:
            raise ReadError(
                f"meshio++: pyfr: cannot open solution '{solution}': {exc}"
            ) from None
        with sf:
            field_names = []
            tcurr = None
            if "stats" in sf:
                raw = sf["stats"][()]
                if isinstance(raw, (bytes, np.bytes_)):
                    raw = raw.decode("utf-8", errors="replace")
                field_names, tcurr = _parse_stats(str(raw))
            if tcurr is not None:
                field_data["meshio:time"] = np.array([tcurr], dtype=np.float64)
            solns = []
            n_vars_global = len(field_names)
            for etype, part, ne in blocks:
                sname = f"soln_{etype}_p{part}"
                if sname in sf:
                    s = np.asarray(sf[sname][()], dtype=np.float64)
                    if s.ndim != 3 or s.shape[2] != ne:
                        raise ReadError(
                            f"meshio++: pyfr: solution dataset '{sname}' shape does not "
                            "match mesh element count"
                        )
                    if n_vars_global == 0:
                        n_vars_global = s.shape[1]
                    solns.append(s)
                else:
                    solns.append(None)
            if not field_names:
                field_names = [f"field_{v}" for v in range(n_vars_global)]
            for v in range(min(n_vars_global, len(field_names))):
                per_block = []
                for (_et, _p, ne), s in zip(blocks, solns):
                    if s is None or v >= s.shape[1]:
                        per_block.append(np.full(ne, np.nan, dtype=np.float64))
                    else:
                        per_block.append(np.mean(s[:, v, :], axis=0))
                cell_data[field_names[v]] = per_block

    return Mesh(
        points, cells, cell_data=cell_data, field_data=field_data, regions=regions
    )


def write(filename, mesh):
    h5py = _h5py()
    pts = np.asarray(mesh.points, dtype=np.float64)
    is_3d = any(
        _etype_from_cell(cb.type) in ("tet", "pyr", "pri", "hex") for cb in mesh.cells
    ) or (pts.shape[1] > 2 and bool(np.any(pts[:, 2] != 0.0)))
    ndims = 3 if is_3d else 2

    with h5py.File(str(filename), "w") as f:
        f.create_dataset("mesh_uuid", data=np.bytes_(b"meshioplusplus-pyfr-mesh"))
        next_part = {}
        written = []
        global_cell = 0
        for cb in mesh.cells:
            etype = _etype_from_cell(cb.type)
            part = next_part.get(etype, 0)
            next_part[etype] = part + 1
            conn = np.asarray(cb.data, dtype=np.int64)
            ne, nspts = conn.shape
            spt = np.zeros((nspts, ne, ndims), dtype=np.float64)
            for c in range(ndims):
                if c < pts.shape[1]:
                    spt[:, :, c] = pts[conn.T, c]
            f.create_dataset(f"spt_{etype}_p{part}", data=spt)
            written.append((etype, part, global_cell, ne))
            global_cell += ne

        bcon_dt = np.dtype([("f0", "S4"), ("f1", "i4"), ("f2", "i1"), ("f3", "i2")])
        for reg in getattr(mesh, "regions", []):
            if reg.kind != "side":
                continue
            idx = np.asarray(reg.entries, dtype=np.int64).reshape(-1, 2)
            by_part = {}
            for gcid, fidx in idx:
                for etype, part, g0, ne in written:
                    if g0 <= gcid < g0 + ne:
                        by_part.setdefault(part, []).append(
                            (etype.encode("ascii"), int(gcid - g0), int(fidx), 0)
                        )
                        break
            for part, rows in by_part.items():
                f.create_dataset(
                    f"bcon_{reg.name}_p{part}", data=np.array(rows, dtype=bcon_dt)
                )
