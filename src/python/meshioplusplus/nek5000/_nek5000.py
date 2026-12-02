"""Pure-Python reference for Nek5000 / NekRS binary .re2 meshes and #std .fld files."""

import struct

import numpy as np

from .._exceptions import ReadError, WriteError
from .._lagrange import _tensor_index as vtk_tensor_index
from .._mesh import CellBlock, Mesh
from .._regions import Region


def _read_exact(f, n, what):
    data = f.read(n)
    if len(data) != n:
        raise ReadError(f"meshio++: nek5000: unexpected EOF reading {what}")
    return data


def _detect_endian(f):
    raw = _read_exact(f, 4, "endianness tag")
    le = struct.unpack("<f", raw)[0]
    if abs(le - 6.54321) < 1e-3:
        return "<"
    be = struct.unpack(">f", raw)[0]
    if abs(be - 6.54321) < 1e-3:
        return ">"
    raise ReadError("meshio++: nek5000: invalid endianness tag (expected 6.54321)")


def _read_reals(f, count, wdsizo, endian, what):
    dt = np.dtype(f"{endian}f{wdsizo}")
    raw = _read_exact(f, count * wdsizo, what)
    return np.frombuffer(raw, dtype=dt).astype(np.float64)


def _read_re2(f, header, is_v4):
    toks = header.replace("\x00", " ").split()
    if len(toks) < 4:
        raise ReadError("meshio++: nek5000: malformed .re2 header")
    ne = int(toks[1])
    ndim = int(toks[2])
    if ne < 0 or ndim not in (2, 3):
        raise ReadError("meshio++: nek5000: invalid .re2 element count or dimension")
    endian = _detect_endian(f)
    nverts = 4 if ndim == 2 else 8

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

    conn = np.empty((ne, nverts), dtype=np.int64)
    for e in range(ne):
        _read_exact(f, 4 if is_v4 else 8, "element group")
        xs = _read_reals(f, nverts, 8, endian, "element x")
        ys = _read_reals(f, nverts, 8, endian, "element y")
        zs = (
            _read_reals(f, nverts, 8, endian, "element z")
            if ndim == 3
            else np.zeros(nverts)
        )
        for v in range(nverts):
            conn[e, v] = intern_point(xs[v], ys[v], zs[v])

    field_data = {}
    ncurve = 0
    raw_nc = f.read(8)
    if len(raw_nc) == 8:
        ncurve = (
            struct.unpack(f"{endian}q", raw_nc)[0]
            if is_v4
            else int(round(struct.unpack(f"{endian}d", raw_nc)[0]))
        )
        if ncurve < 0:
            raise ReadError("meshio++: nek5000: negative curved-side count")
        rec_bytes = (4 + 4 + 40 + 8) if is_v4 else (8 + 8 + 40 + 8)
        if ncurve:
            _read_exact(f, ncurve * rec_bytes, "curved side records")
            field_data["nek5000:num_curved"] = np.array([ncurve], dtype=np.int64)

    bc_sides = {}
    raw_nbc = f.read(8)
    if len(raw_nbc) == 8:
        nbc = (
            struct.unpack(f"{endian}q", raw_nbc)[0]
            if is_v4
            else int(round(struct.unpack(f"{endian}d", raw_nbc)[0]))
        )
        if nbc < 0:
            raise ReadError("meshio++: nek5000: negative boundary condition count")
        for _ in range(nbc):
            if is_v4:
                e1, f1 = struct.unpack(f"{endian}ii", _read_exact(f, 8, "bc indices"))
            else:
                e1_d, f1_d = struct.unpack(
                    f"{endian}dd", _read_exact(f, 16, "bc indices")
                )
                e1, f1 = int(round(e1_d)), int(round(f1_d))
            _read_exact(f, 40, "bc params")
            tag = (
                _read_exact(f, 8, "bc type")
                .split(b"\x00", 1)[0]
                .decode("ascii", errors="ignore")
                .strip()
            )
            if tag and 1 <= e1 <= ne and f1 >= 1:
                bc_sides.setdefault(tag, []).append((e1 - 1, f1 - 1))

    regions = [
        Region(tag, "side", np.asarray(bc_sides[tag], dtype=np.int64).reshape(-1, 2))
        for tag in sorted(bc_sides)
    ]
    pts = np.asarray(coords, dtype=np.float64).reshape(-1, 3)
    ctype = "quad" if ndim == 2 else "hexahedron"
    return Mesh(pts, [CellBlock(ctype, conn)], field_data=field_data, regions=regions)


def _read_fld(f, header):
    toks = header.replace("\x00", " ").split()
    if len(toks) < 12:
        raise ReadError("meshio++: nek5000: malformed #std .fld header")
    wdsizo = int(toks[1])
    nx, ny, nz = int(toks[2]), int(toks[3]), int(toks[4])
    nel = int(toks[5])
    sim_time = float(toks[7])
    rdcode = toks[11]
    if nx < 2 or ny < 2 or nz < 1 or nel <= 0:
        raise ReadError("meshio++: nek5000: invalid #std dimensions or element count")
    ndim = 2 if nz == 1 else 3
    npts_el = nx * ny * nz
    if "X" not in rdcode:
        raise ReadError(
            "meshio++: nek5000: .fld file does not contain coordinates ('X' absent from rdcode)"
        )
    endian = _detect_endian(f)
    _read_exact(f, nel * 4, "element map")

    if nx == ny and (ndim == 2 or nx == nz):
        order = nx - 1
        lex_to_vtk = np.array(
            [vtk_tensor_index(idx, order, ndim) for idx in range(npts_el)],
            dtype=np.int64,
        )
    else:
        lex_to_vtk = np.arange(npts_el, dtype=np.int64)

    total_pts = nel * npts_el
    pts = np.zeros((total_pts, 3), dtype=np.float64)
    conn = np.arange(total_pts, dtype=np.int64).reshape(nel, npts_el)
    for e in range(nel):
        base = e * npts_el
        for c in range(ndim):
            vals = _read_reals(f, npts_el, wdsizo, endian, "fld coordinates")
            pts[base + lex_to_vtk, c] = vals

    ctype = (
        ("quad" if npts_el == 4 else f"quad{npts_el}")
        if ndim == 2
        else ("hexahedron" if npts_el == 8 else f"hexahedron{npts_el}")
    )
    point_data = {}
    if "U" in rdcode:
        vel = np.zeros((total_pts, 3), dtype=np.float64)
        for e in range(nel):
            base = e * npts_el
            for c in range(ndim):
                vals = _read_reals(f, npts_el, wdsizo, endian, "fld velocity")
                vel[base + lex_to_vtk, c] = vals
        point_data["velocity"] = vel
    if "P" in rdcode:
        pres = np.empty(total_pts, dtype=np.float64)
        for e in range(nel):
            base = e * npts_el
            pres[base + lex_to_vtk] = _read_reals(
                f, npts_el, wdsizo, endian, "fld pressure"
            )
        point_data["pressure"] = pres
    if "T" in rdcode:
        temp = np.empty(total_pts, dtype=np.float64)
        for e in range(nel):
            base = e * npts_el
            temp[base + lex_to_vtk] = _read_reals(
                f, npts_el, wdsizo, endian, "fld temperature"
            )
        point_data["temperature"] = temp
    spos = rdcode.find("S")
    if spos >= 0 and spos + 2 < len(rdcode) and rdcode[spos + 1 : spos + 3].isdigit():
        nsc = int(rdcode[spos + 1 : spos + 3])
        for s in range(nsc):
            sc = np.empty(total_pts, dtype=np.float64)
            for e in range(nel):
                base = e * npts_el
                sc[base + lex_to_vtk] = _read_reals(
                    f, npts_el, wdsizo, endian, "fld scalar"
                )
            point_data[f"scalar_{s}"] = sc

    return Mesh(
        pts,
        [CellBlock(ctype, conn)],
        point_data=point_data,
        field_data={"meshio:time": np.array([sim_time], dtype=np.float64)},
    )


def read(filename):
    with open(filename, "rb") as f:
        magic = _read_exact(f, 5, "header magic").decode("ascii", errors="replace")
        if magic in ("#v002", "#v004"):
            rest = _read_exact(f, 75, ".re2 header").decode("ascii", errors="replace")
            return _read_re2(f, magic + rest, magic == "#v004")
        if magic == "#std ":
            rest = _read_exact(f, 127, ".fld header").decode("ascii", errors="replace")
            return _read_fld(f, magic + rest)
    raise ReadError(
        f"meshio++: nek5000: unrecognized header magic '{magic}' "
        "(expected #v002, #v004, or #std)"
    )


def write(filename, mesh):
    ndim = 0
    blocks = []
    nel = 0
    for cb in mesh.cells:
        if cb.type == "quad":
            if ndim == 3:
                raise WriteError(
                    "meshio++: nek5000: cannot mix 2-D quad and 3-D hexahedron blocks"
                )
            ndim = 2
        elif cb.type == "hexahedron":
            if ndim == 2:
                raise WriteError(
                    "meshio++: nek5000: cannot mix 2-D quad and 3-D hexahedron blocks"
                )
            ndim = 3
        else:
            raise WriteError(
                f"meshio++: nek5000: unsupported cell type '{cb.type}' "
                "(write quad or hexahedron)"
            )
        blocks.append(cb)
        nel += len(cb.data)
    if ndim == 0:
        raise WriteError("meshio++: nek5000: mesh has no quad or hexahedron cells")

    pts = np.asarray(mesh.points, dtype=np.float64)
    nverts = 4 if ndim == 2 else 8
    with open(filename, "wb") as f:
        hdr = f"#v002 {nel} {ndim} {nel}".encode("ascii")[:80].ljust(80, b" ")
        f.write(hdr)
        f.write(struct.pack("<f", 6.54321))
        for cb in blocks:
            conn = np.asarray(cb.data, dtype=np.int64)
            for e in range(len(conn)):
                f.write(struct.pack("<d", 0.0))
                ids = conn[e, :nverts]
                f.write(pts[ids, 0].astype("<f8").tobytes())
                f.write(
                    (pts[ids, 1] if pts.shape[1] > 1 else np.zeros(nverts))
                    .astype("<f8")
                    .tobytes()
                )
                if ndim == 3:
                    f.write(
                        (pts[ids, 2] if pts.shape[1] > 2 else np.zeros(nverts))
                        .astype("<f8")
                        .tobytes()
                    )
        f.write(struct.pack("<d", 0.0))  # 0 curved sides
        bcs = []
        for reg in getattr(mesh, "regions", []):
            if reg.kind != "side":
                continue
            idx = np.asarray(reg.entries, dtype=np.int64).reshape(-1, 2)
            tag = reg.name.encode("ascii", errors="ignore")[:8].ljust(8, b" ")
            for gcid, fidx in idx:
                bcs.append((float(gcid + 1), float(fidx + 1), tag))
        f.write(struct.pack("<d", float(len(bcs))))
        zeros = struct.pack("<5d", 0.0, 0.0, 0.0, 0.0, 0.0)
        for e1, f1, tag in bcs:
            f.write(struct.pack("<dd", e1, f1))
            f.write(zeros)
            f.write(tag)
