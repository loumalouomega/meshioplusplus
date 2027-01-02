"""Pure-Python h5py reference for PyFR HDF5 meshes (.pyfrm) and solutions (.pyfrs)."""

import re
import zlib

import numpy as np

from .. import _lagrange
from .._common import warn
from .._exceptions import ReadError, WriteError
from .._facets import FacetIndex, facet_nodes
from .._mesh import CellBlock, Mesh
from .._read_limits import open_hdf5
from .._regions import Region

_FORMAT = "pyfr"
#: The PyFR release whose layout the writer follows.
_CREATOR = b"pyfr 3.1"
#: The boundary given to the sides no region names: PyFR runs no mesh with an
#: unnamed one.
_UNNAMED = "boundary"
_MAX_ORDER = 10

#: PyFR's element names in the order meshes list them.
_ETYPES = ("tri", "quad", "tet", "pyr", "pri", "hex")
_SHAPES = {
    "tri": "triangle",
    "quad": "quad",
    "tet": "tetra",
    "pyr": "pyramid",
    "pri": "wedge",
    "hex": "hexahedron",
}
_QUADRATIC = {
    "tri": "triangle6",
    "quad": "quad9",
    "tet": "tetra10",
    "pyr": "pyramid14",
    "pri": "wedge18",
    "hex": "hexahedron27",
}
_LAGRANGE = {
    "tri": "VTK_LAGRANGE_TRIANGLE",
    "quad": "VTK_LAGRANGE_QUADRILATERAL",
    "tet": "VTK_LAGRANGE_TETRAHEDRON",
    "pri": "VTK_LAGRANGE_WEDGE",
    "hex": "VTK_LAGRANGE_HEXAHEDRON",
}
#: The side of this package each PyFR face is (`doc/regions.md`).
_SIDES = {
    "tri": (0, 1, 2),
    "quad": (0, 1, 2, 3),
    "tet": (3, 0, 2, 1),
    "pyr": (0, 1, 2, 3, 4),
    "pri": (0, 1, 2, 3, 4),
    "hex": (4, 2, 1, 3, 0, 5),
}
_FLAT = ("tri", "quad")

_SPT_RE = re.compile(r"spt_(tri|quad|tet|hex|pri|pyr)_p([0-9]{1,9})")
_BCON_RE = re.compile(r"bcon_(.+)_p([0-9]{1,9})")
_PERIODIC_RE = re.compile(r"periodic_(.+)_l")


def _h5py():
    try:
        import h5py
    except ImportError as exc:
        raise ImportError(
            "meshio++: pyfr: reading or writing .pyfrm/.pyfrs without the C++ HDF5 "
            "core requires h5py"
        ) from exc
    return h5py


def _open(path, what):
    try:
        return open_hdf5(str(path))
    except OSError as exc:
        raise ReadError(f"meshio++: pyfr: cannot open {what}'{path}': {exc}") from None


# --- the elements ---------------------------------------------------------------------


def _num_nodes(etype, p):
    if etype == "pyr":
        return (p + 1) * (p + 2) * (2 * p + 3) // 6
    return _lagrange.num_nodes(_SHAPES[etype], p)


def _order(etype, n):
    """The order of an element of ``n`` nodes, or 0."""
    for p in range(1, _MAX_ORDER + 1):
        if _num_nodes(etype, p) == n:
            return p
    return 0


def _std_lattice(etype, p):
    """The nodes of an element in PyFR's order: x fastest, then y, then z.

    Each is ``(i, j, k)`` with ``x = i / p``, but a pyramid's, whose layer ``k`` starts
    ``k`` half steps in: ``x = i / 2p``."""
    r = range(p + 1)
    if etype == "tri":
        return [(i, j, 0) for j in r for i in range(p + 1 - j)]
    if etype == "quad":
        return [(i, j, 0) for j in r for i in r]
    if etype == "tet":
        return [
            (i, j, k) for k in r for j in range(p + 1 - k) for i in range(p + 1 - k - j)
        ]
    if etype == "pri":
        return [(i, j, k) for k in r for j in r for i in range(p + 1 - j)]
    if etype == "hex":
        return [(i, j, k) for k in r for j in r for i in r]
    return [
        (k + 2 * i, k + 2 * j, k)
        for k in r
        for j in range(p + 1 - k)
        for i in range(p + 1 - k)
    ]


def _pyramid_lattice(p):
    """The nodes of a ``pyramid`` or a ``pyramid14`` as :func:`_std_lattice` has them."""
    corners = [(0, 0, 0), (2 * p, 0, 0), (2 * p, 2 * p, 0), (0, 2 * p, 0), (p, p, p)]
    if p == 1:
        return corners
    edges = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]
    mid = [
        tuple((a + b) // 2 for a, b in zip(corners[i], corners[j])) for i, j in edges
    ]
    return corners + mid + [(2, 2, 0)]


def _cell_lattice(etype, p):
    """The nodes of the cell :func:`_cell_type` names, in its own order."""
    if etype == "pyr":
        return _pyramid_lattice(p)
    return [
        tuple(ijk) + (0,) * (3 - len(ijk))
        for ijk in _lagrange.vtk_lattice(_SHAPES[etype], p)
    ]


def _cell_type(etype, p):
    return (
        _SHAPES[etype] if p == 1 else _QUADRATIC[etype] if p == 2 else _LAGRANGE[etype]
    )


def _cell_order(etype, p):
    """``(type, order, perm)``: node ``j`` of the cell is PyFR's node ``perm[j]``.

    There is no type for a pyramid beyond the second order: its corners are read."""
    std = {ijk: n for n, ijk in enumerate(_std_lattice(etype, p))}
    if etype == "pyr" and p > 2:
        corners = [
            (0, 0, 0),
            (2 * p, 0, 0),
            (2 * p, 2 * p, 0),
            (0, 2 * p, 0),
            (p, p, p),
        ]
        return "pyramid", 1, np.array([std[c] for c in corners])
    return _cell_type(etype, p), p, np.array([std[c] for c in _cell_lattice(etype, p)])


def _from_cell(cell_type, n):
    """``(etype, order, lattice)`` of one of this package's cells, or ``None``."""
    for etype in _ETYPES:
        for p, name in ((1, _SHAPES[etype]), (2, _QUADRATIC[etype])):
            if cell_type == name:
                return etype, p, _cell_lattice(etype, p)
        if cell_type == _LAGRANGE.get(etype):
            p = _order(etype, n)
            if p == 0:
                raise WriteError(
                    f"meshio++: pyfr: a {cell_type} of {n} nodes has no order PyFR reads"
                )
            return etype, p, _cell_lattice(etype, p)
        if etype != "pyr" and re.fullmatch(_SHAPES[etype] + "[0-9]+", cell_type):
            p = _order(etype, n)
            if p >= 3:
                return etype, p, _lagrange.gmsh_lattice(_SHAPES[etype], p)
    return None


# --- the polynomials ------------------------------------------------------------------


def _basis(etype, p, x):
    """An orthogonal basis of the element's order ``p`` space, its first member 1, at a
    point of PyFR's reference element."""
    if etype != "pyr":
        unit = [(c + 1.0) / 2.0 for c in x] + [0.0] * (3 - len(x))
        return _lagrange._basis(_SHAPES[etype], p, unit)
    r = x[2]
    a, b = (2.0 * c / (1.0 - r) if abs(1.0 - r) > 1e-14 else 0.0 for c in x[:2])
    pa, pb = _lagrange._jacobi(p, 0.0, a), _lagrange._jacobi(p, 0.0, b)
    out = []
    for i in range(p + 1):
        for j in range(p + 1):
            pc = _lagrange._jacobi(p - max(i, j), 2.0 * (i + j + 1), r)
            f = ((1.0 - r) / 2.0) ** (i + j)
            out += [pa[i] * pb[j] * f * c for c in pc]
    return out


def _reference(etype, p, lattice):
    """Lattice nodes as points of PyFR's reference element."""
    out = np.array(lattice, dtype=np.float64) * 2.0 / p - 1.0
    if etype == "pyr":
        out[:, :2] = np.array(lattice, dtype=np.float64)[:, :2] / p - 1.0
    return out[:, :2] if etype in _FLAT else out


def _solve(etype, p, nodes, rhs):
    v = np.array([_basis(etype, p, x) for x in nodes])
    try:
        out = np.linalg.solve(v.T, rhs.T).T
    except np.linalg.LinAlgError:
        raise ReadError(
            f"meshio++: pyfr: the '{etype}' points do not determine a polynomial"
        ) from None
    out[np.abs(out) < 1e-14] = 0.0
    out[np.abs(out - 1.0) < 1e-14] = 1.0
    return out


def _interpolation(etype, p, nodes, targets):
    """``(targets, nodes)``: values at ``nodes`` to the polynomial's at ``targets``."""
    return _solve(etype, p, nodes, np.array([_basis(etype, p, x) for x in targets]))


def _mean_weights(etype, p, nodes):
    """The weights of the values at ``nodes`` in their polynomial's mean over the
    reference element: the basis is orthogonal and starts with 1."""
    rhs = np.zeros((1, _num_nodes(etype, p)))
    rhs[0, 0] = 1.0
    return _solve(etype, p, nodes, rhs)[0]


# --- reading --------------------------------------------------------------------------


class _Block:
    """The elements of one kind: node ids into the points, in PyFR's order."""

    def __init__(self, etype, part, nodes):
        self.etype = etype
        self.part = part
        self.nodes = nodes
        self.order = _order(etype, nodes.shape[1])
        if self.order == 0:
            raise ReadError(
                f"meshio++: pyfr: unsupported element '{etype}' with "
                f"{nodes.shape[1]} nodes"
            )
        self.first = 0

    def __len__(self):
        return len(self.nodes)


def _name(raw):
    """A name from the file: as it is when that is printable UTF-8."""
    if isinstance(raw, str):
        raw = raw.encode("utf-8", errors="surrogateescape")
    try:
        text = raw.decode("utf-8")
        if not re.search("[\x00-\x1f\x7f]", text):
            return text
    except UnicodeDecodeError:
        pass
    return re.sub("[^ -~]", "?", raw.decode("latin-1"))


def _text(f, name):
    if name not in f:
        return ""
    raw = f[name][()]
    if isinstance(raw, np.ndarray) and raw.size == 1:
        raw = raw.ravel()[0]
    if isinstance(raw, (bytes, np.bytes_)):
        raw = raw.partition(b"\0")[0].decode("utf-8", errors="surrogateescape")
    return raw if isinstance(raw, str) else ""


def _sides(block, faces):
    """Sides of this package: ``faces`` has rows of element and PyFR face."""
    faces = np.asarray(faces, dtype=np.int64).reshape(-1, 2)
    known = (faces >= 0).all(axis=1) & (faces[:, 0] < len(block))
    known &= faces[:, 1] < len(_SIDES[block.etype])
    faces = faces[known]
    table = np.array(_SIDES[block.etype])
    return np.column_stack([block.first + faces[:, 0], table[faces[:, 1]]])


def _place(blocks):
    first = 0
    for b in blocks:
        b.first = first
        first += len(b)


def _member(dset, name, path):
    """The type of a member of a compound dataset."""
    dtype = dset.dtype
    if dtype.names is None or name not in dtype.names or dset.ndim != 1:
        raise ReadError(f"meshio++: pyfr: '{path}' has no member '{name}'")
    return dtype[name]


def _read_v3(f, filename):
    """The layout of PyFR 3: nodes, and per element its nodes and neighbours."""
    location = _member(f["nodes"], "location", "nodes")
    if location.base.kind != "f" or location.shape not in ((2,), (3,)):
        raise ReadError("meshio++: pyfr: 'nodes' must hold 2 or 3 coordinates")
    raw = f["nodes"][()]["location"].astype(np.float64)
    points = np.zeros((len(raw), 3))
    points[:, : raw.shape[1]] = raw

    codec = []
    if "codec" in f and f["codec"].dtype.kind == "S":
        codec = [_name(c) for c in np.atleast_1d(f["codec"][()]).ravel().tolist()]
    if not codec:
        raise ReadError(f"meshio++: pyfr: no 'codec' in '{filename}'")

    blocks, faces = [], []
    for name in codec:
        etype = name[5:]
        if not name.startswith("eles/") or etype not in _ETYPES or name not in f:
            continue
        if any(b.etype == etype for b in blocks):
            continue
        dset = f[name]
        ntype, ftype = _member(dset, "nodes", name), _member(dset, "faces", name)
        if ntype.base.kind not in "iu" or len(ntype.shape) != 1:
            raise ReadError(f"meshio++: pyfr: '{name}' has no node numbers")
        inner = ftype.base
        if (
            ftype.shape != (len(_SIDES[etype]),)
            or inner.names is None
            or not {"cidx", "off"} <= set(inner.names)
            or inner["cidx"].kind not in "iu"
            or inner["off"].kind not in "iu"
        ):
            raise ReadError(
                f"meshio++: pyfr: '{name}' does not have its element's faces"
            )
        rows = dset[()]
        nodes = rows["nodes"].astype(np.int64)
        if nodes.size and not (0 <= nodes.min() and nodes.max() < len(points)):
            raise ReadError(f"meshio++: pyfr: '{name}' names a node past the last one")
        blocks.append(_Block(etype, 0, nodes))
        faces.append(rows["faces"]["cidx"].astype(np.int64))
    if not blocks:
        raise ReadError(f"meshio++: pyfr: no elements in '{filename}'")
    _place(blocks)

    sides = {name[3:]: [] for name in codec if name.startswith("bc/")}
    for b, cidx in zip(blocks, faces):
        if cidx.size and not (0 <= cidx.min() and cidx.max() < len(codec)):
            raise ReadError(
                f"meshio++: pyfr: a face of '{b.etype}' is not in the codec"
            )
        for c in np.unique(cidx):
            if codec[c].startswith("bc/"):
                sides[codec[c][3:]].append(_sides(b, np.argwhere(cidx == c)))
    if "periodic" in f:
        for name in sorted(f["periodic"]):
            dset = f["periodic"][name]
            if not hasattr(dset, "dtype") or dset.ndim != 2 or dset.shape[1] != 2:
                raise ReadError(
                    f"meshio++: pyfr: 'periodic/{name}' is not pairs of faces"
                )
            if not {"cidx", "off"} <= set(dset.dtype.names or ()):
                raise ReadError(
                    f"meshio++: pyfr: 'periodic/{name}' is not pairs of faces"
                )
            rows = dset[()]
            for k, end in enumerate("lr"):
                got = sides.setdefault(f"periodic_{_name(name)}_{end}", [])
                for b in blocks:
                    for face in range(len(_SIDES[b.etype])):
                        entry = f"eles/{b.etype}/{face}"
                        if entry in codec:
                            here = rows["cidx"][:, k] == codec.index(entry)
                            off = rows["off"][here, k].astype(np.int64)
                            got.append(
                                _sides(b, np.column_stack([off, 0 * off + face]))
                            )
    return points, blocks, sides


def _read_v1(f, filename):
    """The layout of PyFR 1 and 2: the coordinates of every element's nodes."""
    names, bcons = [], []
    for name in f:
        m = _SPT_RE.fullmatch(name)
        if m:
            names.append((_ETYPES.index(m[1]), int(m[2]), m[1], name))
        m = _BCON_RE.fullmatch(name)
        if m:
            bcons.append((m[1], int(m[2]), name))
    if not names:
        raise ReadError(
            f"meshio++: pyfr: neither 'eles' nor 'spt_<type>_p<n>' in '{filename}'"
        )
    coords, ids, blocks = [], {}, []
    for _, part, etype, name in sorted(names):
        arr = f[name]
        if (
            getattr(arr, "ndim", 0) != 3
            or arr.dtype.kind != "f"
            or arr.shape[2] not in (2, 3)
        ):
            raise ReadError(
                f"meshio++: pyfr: dataset '{name}' must have shape (n_spts, n_elems, 2|3)"
            )
        arr = arr[()].astype(np.float64)
        xyz = np.zeros((*arr.shape[:2], 3))
        xyz[:, :, : arr.shape[2]] = arr
        xyz = xyz.swapaxes(0, 1) + 0.0  # -0.0 is 0.0
        nodes = np.empty(xyz.shape[:2], dtype=np.int64)
        for e, element in enumerate(xyz.tolist()):
            for s, x in enumerate(element):
                x = tuple(x)
                if x not in ids:
                    ids[x] = len(coords)
                    coords.append(x)
                nodes[e, s] = ids[x]
        blocks.append(_Block(etype, part, nodes))
    _place(blocks)

    sides = {}
    for bc, part, name in sorted(bcons):
        got = sides.setdefault(_name(bc), [])
        rows = f[name][()]
        if rows.dtype.names is None or len(rows.dtype.names) < 3:
            continue
        kind, elem, face = (rows[n] for n in rows.dtype.names[:3])
        for b in blocks:
            here = [
                k.decode("ascii", errors="replace") == b.etype for k in kind.tolist()
            ]
            if b.part == part and any(here):
                got.append(_sides(b, np.column_stack([elem[here], face[here]])))
    if any(name.startswith("con_p") and len(f[name].attrs) for name in f):
        warn("meshio++: pyfr: the periodic faces of a PyFR 1 or 2 mesh are not read")
    return np.array(coords, dtype=np.float64).reshape(-1, 3), blocks, sides


def _parse_stats(text):
    """The entries of the ``stats`` of a solution, an INI file."""
    out = {}
    for raw in text.splitlines():
        key, eq, value = raw.partition("=")
        if eq:
            out.setdefault(key.strip(), value.strip())
    return out


class _Solution:
    """The values of one block: ``(elements, variables, points)``, the points on PyFR's
    reference element (PyFR 1 and 2 do not say) and the order of their polynomial."""

    def __init__(self, values, order=0, points=None):
        self.values = values
        self.order = order
        self.points = points


def _read_solution(path, mesh_uuid, blocks):
    """``(names, time, solutions)``."""
    with _open(path, "solution ") as f:
        uuid = _text(f, "mesh-uuid") or _text(f, "mesh_uuid")
        if uuid and mesh_uuid and uuid != mesh_uuid:
            raise ReadError(f"meshio++: pyfr: '{path}' is the solution of another mesh")
        stats = _parse_stats(_text(f, "stats"))
        names = [
            _name(n.strip()) for n in stats.get("fields", "").split(",") if n.strip()
        ]
        try:
            time = float(stats["tcurr"].replace("_", "x"))
        except (KeyError, ValueError):
            time = None
        prefix = stats.get("prefix") or "soln"
        old = any(name.startswith(prefix + "_") for name in f)
        out = []
        for b in blocks:
            out.append(
                _read_v1_soln(f, prefix, b) if old else _read_v3_soln(f, prefix, b)
            )
    if all(s is None for s in out):
        raise ReadError(
            f"meshio++: pyfr: no values of this mesh's elements in '{path}'"
        )
    if not names:
        n = max(s.values.shape[1] for s in out if s is not None)
        names = [f"field_{v}" for v in range(n)]
    return names, time, out


def _read_v1_soln(f, prefix, b):
    name = f"{prefix}_{b.etype}_p{b.part}"
    if name not in f:
        return None
    dset = f[name]
    if (
        getattr(dset, "ndim", 0) != 3
        or dset.dtype.kind != "f"
        or dset.shape[2] != len(b)
    ):
        raise ReadError(
            f"meshio++: pyfr: solution dataset '{name}' shape does not match mesh "
            "element count"
        )
    if dset.shape[0] == 0:
        return None
    return _Solution(dset[()].astype(np.float64).transpose(2, 1, 0))


def _read_v3_soln(f, prefix, b):
    group = f[prefix] if prefix in f else {}
    for p in range(_MAX_ORDER, 0, -1):
        name = f"p{p}-{b.etype}"
        if name not in group:
            continue
        dset = group[name]
        n = _num_nodes(b.etype, p)
        ndim = 2 if b.etype in _FLAT else 3
        if (
            getattr(dset, "ndim", 0) != 3
            or dset.dtype.kind != "f"
            or dset.shape[2] != n
        ):
            raise ReadError(
                f"meshio++: pyfr: '{prefix}/{name}' must have shape (n_elems, n_vars, {n})"
            )
        points = np.asarray(dset.attrs.get("pts", ()))
        known = points.dtype.kind == "f" and points.shape == (n, ndim)
        if not known or not np.all(np.abs(points) <= 1.0 + 1e-9):
            raise ReadError(f"meshio++: pyfr: '{prefix}/{name}' has no solution points")
        values = dset[()].astype(np.float64)
        if name + "-idxs" in group:  # the elements of a region
            idxs = group[name + "-idxs"]
            if (
                idxs.ndim != 1
                or idxs.dtype.kind not in "iu"
                or len(idxs) != len(values)
            ):
                raise ReadError(
                    f"meshio++: pyfr: '{prefix}/{name}-idxs' is not its elements"
                )
            idxs = idxs[()].astype(np.int64)
            if len(idxs) and not (0 <= idxs.min() and idxs.max() < len(b)):
                raise ReadError(
                    f"meshio++: pyfr: '{prefix}/{name}-idxs' is not its elements"
                )
            every = np.full((len(b), *values.shape[1:]), np.nan)
            every[idxs] = values
            values = every
        elif len(values) != len(b):
            raise ReadError(
                f"meshio++: pyfr: '{prefix}/{name}' does not have the mesh's elements"
            )
        return _Solution(values, p, points.astype(np.float64))
    return None


def read(filename, solution=None, discontinuous=False):
    try:
        return _read(filename, solution, discontinuous)
    except (
        AttributeError,
        KeyError,
        OSError,
        RuntimeError,
        TypeError,
        ValueError,
    ) as exc:
        # What h5py raises on the parts of a damaged file it cannot decode.
        raise ReadError(f"meshio++: pyfr: cannot read '{filename}': {exc}") from None


def _read(filename, solution, discontinuous):
    with _open(filename, "") as f:
        read_mesh = _read_v3 if "eles" in f and "nodes" in f else _read_v1
        points, blocks, sides = read_mesh(f, filename)
        uuid = _text(f, "mesh-uuid") or _text(f, "mesh_uuid")
    names, time, solutions = [], None, [None] * len(blocks)
    if solution:
        names, time, solutions = _read_solution(solution, uuid, blocks)

    cells, out_points, values = [], [], []
    base = 0
    for b, s in zip(blocks, solutions):
        ctype, order, perm = _cell_order(b.etype, b.order)
        if order != b.order:
            warn(
                f"meshio++: pyfr: pyramids of order {b.order} are read as the straight "
                "ones of their corners"
            )
        if s is not None:
            nvars = min(len(names), s.values.shape[1])
        if not discontinuous:
            cells.append(CellBlock(ctype, b.nodes[:, perm]))
            if s is not None:
                n = s.values.shape[2]
                if s.points is None:
                    w = np.full(n, 1.0 / max(n, 1))
                else:
                    w = _mean_weights(b.etype, s.order, s.points)
                values.append((s.values @ w, nvars))
            else:
                values.append(None)
            continue
        # Each element with nodes of its own, enough of them for its solution.
        if s is not None and s.points is None:
            raise ReadError(
                "meshio++: pyfr: a solution of PyFR 1 or 2 does not say where its values "
                "are, which discontinuous=True needs"
            )
        q = max(b.order, s.order if s is not None else 1)
        q = min(q, 2) if b.etype == "pyr" else q
        nodes = _reference(b.etype, q, _cell_lattice(b.etype, q))
        shape = _reference(b.etype, b.order, _std_lattice(b.etype, b.order))
        m = _interpolation(b.etype, b.order, shape, nodes)
        out_points.append((m @ points[b.nodes]).reshape(-1, 3))
        count = len(b) * len(nodes)
        ids = np.arange(base, base + count, dtype=np.int64).reshape(len(b), -1)
        base += count
        cells.append(CellBlock(_cell_type(b.etype, q), ids))
        if s is None:
            values.append(np.full((len(names), count), np.nan))
            continue
        m = _interpolation(b.etype, s.order, s.points, nodes)
        at = np.full((len(names), count), np.nan)
        at[:nvars] = (
            (s.values @ m.T).transpose(1, 0, 2).reshape(s.values.shape[1], -1)[:nvars]
        )
        values.append(at)

    cell_data, point_data = {}, {}
    for v, name in enumerate(names):
        if discontinuous:
            point_data[name] = np.concatenate([at[v] for at in values])
        else:
            cell_data[name] = [
                (
                    got[0][:, v]
                    if got is not None and v < got[1]
                    else np.full(len(b), np.nan)
                )
                for b, got in zip(blocks, values)
            ]
    regions = [
        Region(name, "side", np.concatenate([np.empty((0, 2), np.int64), *sides[name]]))
        for name in sorted(sides)
    ]
    return Mesh(
        np.concatenate(out_points) if discontinuous else points,
        cells,
        point_data=point_data,
        cell_data=cell_data,
        field_data={} if time is None else {"meshio:time": np.array([time])},
        regions=regions,
    )


# --- writing --------------------------------------------------------------------------


class _Eles:
    """The elements of one kind as they are written."""

    def __init__(self, etype, order):
        self.etype = etype
        self.order = order
        self.nodes = []
        self.first = 0

    def __len__(self):
        return len(self.nodes)


def _straight(etype, p, x):
    """Whether each element is the one of its corners; ``x`` is ``(elements, nodes, 3)``."""
    if p == 1:
        return np.ones(len(x), dtype=bool)
    std = _std_lattice(etype, p)
    if etype == "pyr":
        nodes = _reference(etype, p, std)
        corner = _reference(etype, 1, _std_lattice(etype, 1))
        m = _interpolation(etype, 1, corner, nodes)
    else:
        shape = _SHAPES[etype]
        cell = {c: n for n, c in enumerate(_std_lattice(etype, 1))}
        at = [cell[c] for c in _cell_lattice(etype, 1)]
        m = np.zeros((len(std), len(at)))
        for n, ijk in enumerate(std):
            for c, w in _lagrange.lattice_weights(shape, p, ijk):
                m[n, at[c]] = w / p**3
    ends = [tuple(c * p for c in v) for v in _std_lattice(etype, 1)]
    corners = x[:, [std.index(c) for c in ends]]
    off = np.abs(m @ corners - x).max(axis=(1, 2))
    size = (x.max(axis=1) - x.min(axis=1)).max(axis=1)
    return off <= 1e-10 * size


def _fuzzy_order(x, tol, idx=None, dim=0):
    """The rows of ``x`` by their coordinates, those within ``tol`` being equal."""
    idx = np.arange(len(x)) if idx is None else idx
    idx = idx[np.argsort(x[idx, dim], kind="stable")]
    if dim == 2:
        return idx
    cuts = np.flatnonzero(np.diff(x[idx, dim]) > tol) + 1
    return np.concatenate(
        [_fuzzy_order(x, tol, i, dim + 1) for i in np.split(idx, cuts)]
    )


def _pair(left, right):
    """The row of ``right`` that is each of ``left``'s moved by one translation."""
    if len(left) != len(right) or len(left) == 0:
        return None
    both = np.concatenate([left, right])
    tol = 1e-6 * (both.max(axis=0) - both.min(axis=0)).max()
    left = left + (right.mean(axis=0) - left.mean(axis=0))
    a, b = _fuzzy_order(left, tol), _fuzzy_order(right, tol)
    if np.abs(left[a] - right[b]).max() > tol:
        return None
    out = np.empty(len(a), dtype=np.int64)
    out[a] = b
    return out


def _collect(mesh):
    """``(eles, place)``: what is written, and where each cell of the mesh went, -1 for
    those of a lower dimension."""
    known = []
    for block in mesh.cells:
        n = 0 if isinstance(block.data, list) else np.shape(block.data)[1]
        got = _from_cell(block.type, n)
        if got is None and block.type != "vertex" and not block.type.startswith("line"):
            raise WriteError(
                f"meshio++: pyfr: unsupported cell type '{block.type}' (PyFR has complete "
                "triangles, quads, tetrahedra, pyramids, wedges and hexahedra)"
            )
        known.append(got)
    kinds = {k[0] for k in known if k is not None}
    if not kinds:
        raise WriteError("meshio++: pyfr: the mesh has no cells PyFR can hold")
    solid = any(k not in _FLAT for k in kinds)
    eles, place = {}, []
    for block, got in zip(mesh.cells, known):
        if got is None or solid == (got[0] in _FLAT):
            place.append(None)
            continue
        etype, order, lattice = got
        e = eles.setdefault(etype, _Eles(etype, order))
        if e.order != order:
            raise WriteError(
                f"meshio++: pyfr: the {_SHAPES[etype]} cells have orders {e.order} and "
                f"{order}, and PyFR's all have one"
            )
        std = {ijk: n for n, ijk in enumerate(_std_lattice(etype, order))}
        nodes = np.empty((len(block.data), len(std)), dtype=np.int64)
        nodes[:, [std[tuple(c)] for c in lattice]] = block.data
        place.append((e, sum(map(len, e.nodes))))
        e.nodes.append(nodes)
    first = 0
    for e in eles.values():
        e.nodes = np.concatenate(e.nodes)
        e.first = first
        first += len(e)
    where = []
    for block, at in zip(mesh.cells, place):
        n = len(block.data)
        where.append(
            np.full(n, -1) if at is None else at[0].first + at[1] + np.arange(n)
        )
    where = np.concatenate(where) if where else np.empty(0, dtype=np.int64)
    return list(eles.values()), where, solid


def write(filename, mesh):
    h5py = _h5py()
    eles, where, solid = _collect(mesh)
    ndim = 3 if solid else 2
    points = np.asarray(mesh.points, dtype=np.float64)
    if points.shape[1] < ndim:
        raise WriteError("meshio++: pyfr: solid cells need three coordinates")
    if ndim == 2 and points.shape[1] > 2 and np.any(points[:, 2] != 0.0):
        raise WriteError("meshio++: pyfr: a 2-D mesh must lie in the plane z = 0")
    xyz = np.zeros((len(points), 3))
    xyz[:, :ndim] = points[:, :ndim]

    # The elements by their corners, which is all their faces need.
    corners = []
    for e in eles:
        perm = _cell_order(e.etype, 1)[2]
        std = _std_lattice(e.etype, e.order)
        at = _std_lattice(e.etype, 1)
        at = np.array([std.index(tuple(c * e.order for c in v)) for v in at])[perm]
        corners.append((_SHAPES[e.etype], e.nodes[:, at]))
    skeleton = Mesh(xyz, corners)
    index = FacetIndex(skeleton)

    # Which boundary each side is of.
    codec, base = [], {}
    for e in eles:
        base[e.etype] = len(codec) + 1
        codec.append(f"eles/{e.etype}")
        codec += [f"eles/{e.etype}/{k}" for k in range(len(_SIDES[e.etype]))]
    claims, ignored, twice = {}, 0, 0
    named = {}

    def claim(name, side):
        nonlocal twice
        if side in claims:
            twice += claims[side] != name
            return
        claims[side] = name
        named[name].append(side)

    counts = {}
    for hit in index._map.values():
        if hit.count > 2:
            raise WriteError("meshio++: pyfr: more than two cells share a side")
        counts[hit.first] = (hit.count, hit.second)
        if hit.count == 2:
            counts[hit.second] = (2, hit.first)
    for reg in mesh.regions:
        if reg.kind != "side":
            continue
        named.setdefault(reg.name, [])
        for cell, side in (
            np.asarray(reg.entries, dtype=np.int64).reshape(-1, 2).tolist()
        ):
            at = int(where[cell]) if 0 <= cell < len(where) else -1
            if counts.get((at, side), (0,))[0] != 1:
                ignored += 1
                continue
            claim(reg.name, (at, side))
    rows = _corner_rows(mesh, where, solid)
    for reg in mesh.regions:
        if reg.kind != "cell":
            continue
        for cell in np.asarray(reg.entries, dtype=np.int64).ravel().tolist():
            hit = index.find(rows[cell]) if cell in rows else None
            if hit is not None and hit.count == 1:
                named.setdefault(reg.name, [])
                claim(reg.name, hit.first)
    if ignored:
        warn(f"meshio++: pyfr: {ignored} region sides are not on the boundary")
    if twice:
        warn(f"meshio++: pyfr: {twice} sides are in two regions, and stay in the first")
    unnamed = sorted(s for s, (n, _) in counts.items() if n == 1 and s not in claims)
    if unnamed:
        warn(
            f"meshio++: pyfr: {len(unnamed)} boundary sides are in no region: they are "
            f"the boundary '{_UNNAMED}'"
        )
        named[_UNNAMED] = named.get(_UNNAMED, []) + unnamed

    face_of = {t: np.argsort(_SIDES[t]) for t in _ETYPES}

    def entry(side):
        for e in reversed(eles):
            if side[0] >= e.first:
                return base[e.etype] + int(face_of[e.etype][side[1]]), side[0] - e.first

    periodic = {}
    for name in list(named):
        m = _PERIODIC_RE.fullmatch(name)
        other = name[:-1] + "r"
        if not m or other not in named:
            continue
        left, right = named[name], named[other]
        got = _pair(_centroids(skeleton, left), _centroids(skeleton, right))
        if got is None:
            warn(
                f"meshio++: pyfr: '{name}' and '{other}' are not one side moved: they are "
                "written as boundaries"
            )
            continue
        periodic[m[1]] = [(s, right[k]) for s, k in zip(left, got)]
        del named[name], named[other]
        for a, b in periodic[m[1]]:
            counts[a], counts[b] = (2, b), (2, a)
    bcs = {name: len(codec) + k for k, name in enumerate(named)}
    codec += [f"bc/{name}" for name in named]

    face = np.dtype([("cidx", "<i2"), ("off", "<i8")])
    tables = []
    for e in eles:
        nf = len(_SIDES[e.etype])
        table = np.zeros(
            len(e),
            dtype=[
                ("nodes", "<i8", (e.nodes.shape[1],)),
                ("curved", "?"),
                ("faces", face, (nf,)),
            ],
        )
        table["nodes"] = e.nodes
        table["curved"] = ~_straight(e.etype, e.order, xyz[e.nodes])
        for i in range(len(e)):
            for k in range(nf):
                side = (e.first + i, _SIDES[e.etype][k])
                n, other = counts[side]
                table["faces"][i, k] = (
                    entry(other) if n == 2 else (bcs[claims.get(side, _UNNAMED)], -1)
                )
        tables.append(table)

    nodes = np.zeros(len(xyz), dtype=[("location", "<f8", (ndim,)), ("valency", "<u2")])
    nodes["location"] = xyz[:, :ndim]
    for e in eles:
        np.add.at(nodes["valency"], e.nodes.ravel(), 1)

    # A mesh's own identifier, which PyFR copies into its solutions.
    crc = [zlib.crc32(nodes["location"].tobytes()), 0]
    for table in tables:
        crc[1] = zlib.crc32(table.tobytes(), crc[1])
    crc.append(zlib.crc32("\n".join(codec).encode("utf-8")))
    crc.append(zlib.crc32(np.array(crc, dtype="<u4").tobytes()))
    digits = "".join(f"{c:08x}" for c in crc)
    uuid = "-".join(
        digits[a:b] for a, b in ((0, 8), (8, 12), (12, 16), (16, 20), (20, 32))
    )

    with h5py.File(str(filename), "w") as f:
        f["codec"] = np.array([c.encode("utf-8") for c in codec], dtype="S")
        f["creator"] = np.bytes_(_CREATOR)
        f["mesh-uuid"] = np.bytes_(uuid.encode("ascii"))
        f["version"] = 1
        f["nodes"] = nodes
        parts, bounds = [], [0]
        for e, table in sorted(zip(eles, tables), key=lambda et: et[0].etype):
            dset = f.create_dataset(f"eles/{e.etype}", data=table)
            dset.attrs["pts"] = _reference(
                e.etype, e.order, _std_lattice(e.etype, e.order)
            )
            curved = table["curved"]
            parts += [np.flatnonzero(curved), np.flatnonzero(~curved)]
            bounds.append(bounds[-1] + len(e))
        for name, pairs in periodic.items():
            f[f"periodic/{name}"] = np.array(
                [[entry(a), entry(b)] for a, b in pairs], dtype=face
            )
        f["partitionings/1/eles"] = np.concatenate(parts).astype("<i8")
        f["partitionings/1/eles"].attrs["regions"] = np.array([bounds], dtype="<i8")


def _corner_rows(mesh, where, solid):
    """The corners of each cell that is not written but can be a side of one that is."""
    kinds = {"triangle": 3, "vtk_lagrange_tri": 3, "quad": 4, "vtk_lagrange_qua": 4}
    if not solid:
        kinds = {"line": 2, "vtk_lagrange_curve": 2}
    out, first = {}, 0
    for block in mesh.cells:
        n = len(block.data)
        corners = [c for k, c in kinds.items() if block.type.lower().startswith(k)]
        if corners and n and where[first] < 0:
            for i, row in enumerate(np.asarray(block.data)[:, : corners[0]].tolist()):
                out[first + i] = row
        first += n
    return out


def _centroids(mesh, sides):
    return np.array(
        [mesh.points[facet_nodes(mesh, *s)[1]].mean(axis=0) for s in sides]
    ).reshape(-1, 3)
