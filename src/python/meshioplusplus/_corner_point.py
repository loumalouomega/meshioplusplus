"""A corner-point grid between its file arrays and a mesh of hexahedra.

The Python twin of ``src/cpp/src/detail/corner_point.cpp``, which
:mod:`meshioplusplus.grdecl` and :mod:`meshioplusplus.egrid` share. See
``formats/eclipse.hpp`` for the conventions.
"""

from __future__ import annotations

import re

import numpy as np

from . import _provenance
from ._common import warn
from ._exceptions import ReadError, WriteError
from ._mesh import Mesh

#: The (a, b) of the four corners of a cell's top face, for each handedness.
_CORNERS = (((0, 0), (1, 0), (1, 1), (0, 1)), ((0, 0), (0, 1), (1, 1), (1, 0)))
_INT32 = np.iinfo(np.int32)
_KEYWORD = re.compile(r"[A-Z][A-Z0-9_+-]{0,7}\Z")


class CornerPointGrid:
    """The arrays of a corner-point file, in the file's order."""

    def __init__(self, dims):
        self.dims = tuple(int(n) for n in dims)
        self.coord = np.zeros(0)
        self.zcorn = np.zeros(0)
        self.actnum = None
        self.mapaxes = None
        self.nnc = np.zeros((0, 2), dtype=np.int64)
        self.nnc_trans = None
        self.properties = {}

    @property
    def num_cells(self):
        return self.dims[0] * self.dims[1] * self.dims[2]

    @property
    def num_pillars(self):
        return (self.dims[0] + 1) * (self.dims[1] + 1)

    def corners(self, hand=0):
        """For each cell's eight nodes: their pillar, and their place in ``ZCORN``."""
        nx, ny, nz = self.dims
        cell = np.arange(self.num_cells, dtype=np.int64)
        i, j, k = cell % nx, cell // nx % ny, cell // nx // ny
        pillar = np.empty((len(cell), 8), dtype=np.int64)
        place = np.empty((len(cell), 8), dtype=np.int64)
        for n in range(8):
            a, b = _CORNERS[hand][n % 4]
            pillar[:, n] = (j + b) * (nx + 1) + i + a
            place[:, n] = ((2 * k + n // 4) * 2 * ny + 2 * j + b) * 2 * nx + 2 * i + a
        return pillar, place


def is_integer_keyword(name):
    """Whether an Eclipse integer array has this name (``SATNUM``, ``FIPNUM``...)."""
    return len(name) > 3 and name.endswith("NUM")


def check_dims(dims, fmt):
    cells = 1
    for n in dims:
        if n < 1 or n >= _INT32.max or cells > ((1 << 63) - 1 >> 8) // n:
            raise ReadError(
                f"meshio++: {fmt}: a grid of {dims[0]} x {dims[1]} x {dims[2]} cells is "
                "out of range"
            )
        cells *= n


def _apply_mapaxes(coord, axes, fmt):
    x0, y0 = axes[2], axes[3]
    ux, uy = axes[4] - x0, axes[5] - y0
    vx, vy = axes[0] - x0, axes[1] - y0
    nu, nv = np.sqrt(ux * ux + uy * uy), np.sqrt(vx * vx + vy * vy)
    if not nu > 0 or not nv > 0:
        raise ReadError(f"meshio++: {fmt}: MAPAXES has an axis of zero length")
    ends = coord.reshape(-1, 3).copy()
    x, y = ends[:, 0].copy(), ends[:, 1].copy()
    ends[:, 0] = x0 + x * (ux / nu) + y * (vx / nv)
    ends[:, 1] = y0 + x * (uy / nu) + y * (vy / nv)
    return ends.reshape(-1)


def _on_pillar(lines, z):
    dz = lines[:, 5] - lines[:, 2]
    t = np.divide(z - lines[:, 2], dz, out=np.zeros(len(z)), where=dz != 0)
    return np.column_stack(
        [
            lines[:, 0] + t * (lines[:, 3] - lines[:, 0]),
            lines[:, 1] + t * (lines[:, 4] - lines[:, 1]),
            z,
        ]
    )


def _depths(pillar, z, tolerance):
    """The unique (pillar, depth) pairs in that order, and each corner's among them."""
    order = np.lexsort((z, pillar))
    p, d = pillar[order], z[order]
    new = np.ones(len(p), dtype=bool)
    new[1:] = p[1:] != p[:-1]
    if tolerance == 0:
        new[1:] |= d[1:] != d[:-1]
    else:
        first = None
        for n in range(len(p)):
            if new[n] or d[n] - first > tolerance:
                new[n] = True
                first = d[n]
    index = np.empty(len(p), dtype=np.int64)
    index[order] = np.cumsum(new) - 1
    return p[new], d[new], index


def _left_handed(points, conn):
    corners = points[conn]
    axes = []
    for signs in (
        (-1, 1, 1, -1, -1, 1, 1, -1),
        (-1, -1, 1, 1, -1, -1, 1, 1),
        (-1, -1, -1, -1, 1, 1, 1, 1),
    ):
        axes.append(np.einsum("cnd,n->cd", corners, np.array(signs, dtype=float)))
    return np.einsum("cd,cd->", axes[0], np.cross(axes[1], axes[2])) < 0


def grid_to_mesh(
    grid,
    fmt,
    pinch_tolerance=0.0,
    drop_inactive=False,
    mapaxes=False,
    points_only=False,
    arrays=None,
):
    """The mesh of a grid whose ``coord`` and ``zcorn`` are complete."""
    if not pinch_tolerance >= 0:
        raise ReadError(f"meshio++: {fmt}: the pinch tolerance must not be negative")
    if not (np.isfinite(grid.coord).all() and np.isfinite(grid.zcorn).all()):
        raise ReadError(
            f"meshio++: {fmt}: COORD or ZCORN has a value that is missing or not finite"
        )
    if mapaxes and grid.mapaxes is not None:
        grid.coord = _apply_mapaxes(grid.coord, grid.mapaxes, fmt)
        grid.mapaxes = None
    pillar, place = grid.corners()
    on, depth, index = _depths(
        pillar.reshape(-1), grid.zcorn[place.reshape(-1)] + 0.0, pinch_tolerance
    )
    points = _on_pillar(grid.coord.reshape(-1, 6)[on], depth)
    conn = index.reshape(-1, 8)
    kept = None
    if drop_inactive and grid.actnum is not None:
        kept = np.flatnonzero(grid.actnum != 0)
        conn = conn[kept]
    if _left_handed(points, conn):
        conn = conn[:, [0, 3, 2, 1, 4, 7, 6, 5]]
    if kept is not None:
        used = np.unique(conn)
        place = np.full(len(points), -1, dtype=np.int64)
        place[used] = np.arange(len(used))
        points, conn = points[used], place[conn]

    cell_data = {}

    def add(name, values):
        if points_only or (arrays is not None and name not in arrays) or not len(conn):
            return
        cell_data[name] = [values if kept is None else values[kept]]

    if grid.actnum is not None:
        add("eclipse:actnum", grid.actnum)
    for name, values in grid.properties.items():
        add(name, values)
    if kept is not None and len(conn):
        cell_data["eclipse:cell"] = [kept.astype(np.int64)]
    field_data = {
        "eclipse:dims": np.array(grid.dims, dtype=np.int64),
        "eclipse:coord": grid.coord.reshape(-1, 6),
    }
    if grid.mapaxes is not None:
        field_data["eclipse:mapaxes"] = grid.mapaxes
    if len(grid.nnc):
        field_data["eclipse:nnc"] = grid.nnc
        if grid.nnc_trans is not None and (grid.nnc_trans != 0).any():
            field_data["eclipse:nnc_trans"] = grid.nnc_trans
    cells = [("hexahedron", np.ascontiguousarray(conn))] if len(conn) else []
    return Mesh(points, cells, cell_data=cell_data, field_data=field_data)


def _write_dims(mesh, dims, fmt):
    if dims is not None:
        if len(dims) != 3:
            raise WriteError(f"meshio++: {fmt}: dims are three numbers of cells")
        return dims
    given = mesh.field_data.get("eclipse:dims")
    if given is not None and np.size(given) == 3:
        return np.asarray(given).reshape(-1)
    from ._grid import get_structured_dims

    given = get_structured_dims(mesh, 0)
    if given is not None:
        return [n - 1 for n in given]
    raise WriteError(
        f"meshio++: {fmt}: the mesh does not say how many cells it has along each axis; "
        'pass dims or set field_data["eclipse:dims"]'
    )


def _pillars(grid, points, conn, hand, given, tolerance):
    """The pillars of the cells read with one handedness, or ``None``."""
    pillar, _ = grid.corners(hand)
    pillar, on = pillar.reshape(-1), points[conn.reshape(-1)]

    def fits(lines):
        off = np.abs(_on_pillar(lines[pillar], on[:, 2]) - on)[:, :2]
        return bool((off <= tolerance).all())

    if given is not None and np.size(given) == 6 * grid.num_pillars:
        given = np.asarray(given, dtype=float).reshape(-1, 6)
        if fits(given):
            return given.copy()
    # The highest and the deepest point of each pillar, the first of equals.
    lines = np.empty((grid.num_pillars, 6))
    at = np.arange(len(pillar))
    for sign, columns in ((1.0, slice(0, 3)), (-1.0, slice(3, 6))):
        order = np.lexsort((at, sign * on[:, 2], pillar))
        first = np.searchsorted(pillar[order], np.arange(grid.num_pillars))
        lines[:, columns] = on[order[first]]
    if not fits(lines):
        return None
    lines[lines[:, 2] == lines[:, 5], 5] += 1.0  # one depth only: a vertical pillar
    return lines


def _joined(blocks):
    """The blocks of a cell array as one: int64, float32 or float64."""
    blocks = [np.asarray(b) for b in blocks]
    if all(b.dtype.kind in "iub" for b in blocks):
        kind = np.int64
    elif all(b.dtype == np.float32 for b in blocks):
        kind = np.float32
    else:
        kind = np.float64
    return np.concatenate([b.astype(kind) for b in blocks])


def _collect_cell_data(mesh, grid, fmt):
    dropped = []
    for name in sorted(mesh.cell_data):
        blocks = mesh.cell_data[name]
        scalar = len(blocks) > 0 and all(np.ndim(b) == 1 for b in blocks)
        if scalar and name == "eclipse:actnum":
            grid.actnum = _joined(blocks).astype(np.int32)
        elif scalar and _KEYWORD.match(name):
            grid.properties[name] = _joined(blocks)
        else:
            dropped.append(f"'{name}'")
    if dropped:
        names = ", ".join(dropped)
        _provenance.note(
            "data-dropped",
            f"{fmt} cell data needs one value per cell and an Eclipse keyword for a "
            f"name: {names}",
        )
        warn(
            f"{fmt}: cell data {names} not written: an array needs one value per cell "
            "and a name of up to 8 capitals and digits"
        )
    if mesh.point_data:
        _provenance.note("data-dropped", f"{fmt} has no values on the points of a grid")


def mesh_to_grid(mesh, dims, fmt):
    """The grid of a mesh: the inverse of :func:`grid_to_mesh`."""
    grid = CornerPointGrid(_write_dims(mesh, dims, fmt))
    if any(n < 1 or n >= _INT32.max for n in grid.dims):
        raise WriteError(
            f"meshio++: {fmt}: the grid needs at least one cell along each axis"
        )
    points = np.asarray(mesh.points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 3:
        raise WriteError(f"meshio++: {fmt}: the points need three coordinates")
    for block in mesh.cells:
        if block.type != "hexahedron":
            raise WriteError(
                f"meshio++: {fmt}: a '{block.type}' block; a corner-point grid holds "
                "hexahedra only"
            )
    count = sum(len(block) for block in mesh.cells)
    if count != grid.num_cells:
        raise WriteError(
            f"meshio++: {fmt}: the mesh has {count} hexahedra but its dimensions make "
            f"{grid.num_cells}"
        )
    conn = np.concatenate([np.asarray(b.data, dtype=np.int64) for b in mesh.cells])
    if not np.isfinite(points).all():
        raise WriteError(f"meshio++: {fmt}: a point is not finite")
    if conn.min() < 0 or conn.max() >= len(points):
        raise WriteError(
            f"meshio++: {fmt}: a cell names a point the mesh does not have"
        )
    extent = points.max(axis=0) - points.min(axis=0)
    tolerance = 1e-6 * max(extent[0], extent[1], 1e-300)
    given = mesh.field_data.get("eclipse:coord")
    for hand in (0, 1):
        coord = _pillars(grid, points, conn, hand, given, tolerance)
        if coord is not None:
            break
    else:
        raise WriteError(
            f"meshio++: {fmt}: the cells are not in the order of a corner-point grid (i "
            "fastest, then j, then k), or a pillar's points are not on one straight line"
        )
    grid.coord = coord.reshape(-1)
    grid.zcorn = np.empty(8 * grid.num_cells)
    grid.zcorn[grid.corners(hand)[1]] = points[conn, 2]
    _collect_cell_data(mesh, grid, fmt)
    nnc = mesh.field_data.get("eclipse:nnc")
    if nnc is not None and np.size(nnc):
        nnc = np.asarray(nnc, dtype=np.int64)
        if nnc.size % 2:
            raise WriteError(
                f"meshio++: {fmt}: field data 'eclipse:nnc' does not hold pairs of cells"
            )
        grid.nnc = nnc.reshape(-1, 2)
        bad = grid.nnc[(grid.nnc < 0) | (grid.nnc >= grid.num_cells)]
        if len(bad):
            raise WriteError(
                f"meshio++: {fmt}: field data 'eclipse:nnc' names cell {bad[0]}, which "
                "the grid does not have"
            )
        trans = mesh.field_data.get("eclipse:nnc_trans")
        if trans is not None and np.size(trans) == len(grid.nnc):
            grid.nnc_trans = np.asarray(trans, dtype=float).reshape(-1)
    axes = mesh.field_data.get("eclipse:mapaxes")
    if axes is not None and np.size(axes) == 6:
        grid.mapaxes = np.asarray(axes, dtype=float).reshape(-1)
    return grid
