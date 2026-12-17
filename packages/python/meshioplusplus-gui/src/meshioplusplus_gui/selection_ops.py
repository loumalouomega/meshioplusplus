"""Selection windows, growth and undo, independent of mesh undo (no Qt)."""

from __future__ import annotations

import numpy as np


def project(points, matrix, width, height):
    """Display coordinates (pixels, origin bottom left) of world points under a
    4x4 composite view-projection matrix; ``nan`` for points behind the eye."""
    p = np.asarray(points, float)
    if p.shape[1] < 3:
        p = np.hstack([p, np.zeros((len(p), 3 - p.shape[1]))])
    h = np.hstack([p, np.ones((len(p), 1))]) @ np.asarray(matrix, float).T
    w = h[:, 3]
    with np.errstate(divide="ignore", invalid="ignore"):
        ndc = h[:, :2] / w[:, None]
    ndc[w <= 0] = np.nan
    return np.column_stack([(ndc[:, 0] + 1) * width / 2, (ndc[:, 1] + 1) * height / 2])


def window_select(centers, rect, crossing=False, bounds=None):
    """IDs inside a screen rectangle ``(x0, y0, x1, y1)``.

    Left-to-right drags contain whole items; right-to-left (``crossing``) also
    takes items touched. ``centers`` is (n, 2); ``bounds`` is optional (n, 4)
    per-item boxes, needed for crossing and containment of extents."""
    x0, x1 = sorted((rect[0], rect[2]))
    y0, y1 = sorted((rect[1], rect[3]))
    c = np.asarray(centers, dtype=float)
    if bounds is None:
        return np.flatnonzero(
            (c[:, 0] >= x0) & (c[:, 0] <= x1) & (c[:, 1] >= y0) & (c[:, 1] <= y1)
        )
    b = np.asarray(bounds, dtype=float)
    if crossing:
        hit = (b[:, 0] <= x1) & (b[:, 2] >= x0) & (b[:, 1] <= y1) & (b[:, 3] >= y0)
    else:
        hit = (b[:, 0] >= x0) & (b[:, 2] <= x1) & (b[:, 1] >= y0) & (b[:, 3] <= y1)
    return np.flatnonzero(hit)


def lasso_select(centers, polygon):
    """IDs whose centre is inside a polygon (even-odd rule)."""
    p = np.asarray(polygon, dtype=float)
    c = np.asarray(centers, dtype=float)
    inside = np.zeros(len(c), bool)
    x, y = c[:, 0], c[:, 1]
    j = len(p) - 1
    for i in range(len(p)):
        xi, yi, xj, yj = p[i, 0], p[i, 1], p[j, 0], p[j, 1]
        with np.errstate(divide="ignore", invalid="ignore"):
            cross = ((yi > y) != (yj > y)) & (x < (xj - xi) * (y - yi) / (yj - yi) + xi)
        inside ^= cross
        j = i
    return np.flatnonzero(inside)


def brush_select(centers, centre, radius):
    d = np.linalg.norm(np.asarray(centers, float) - np.asarray(centre, float), axis=1)
    return np.flatnonzero(d <= radius)


def depth_candidates(depths, ids, tol=1e-9):
    """Coincident candidates ordered front to back (ties keep ID order)."""
    order = np.lexsort((np.asarray(ids), np.asarray(depths)))
    d = np.asarray(depths)[order]
    keep = d <= d[0] + tol if len(d) else d
    return [int(i) for i in np.asarray(ids)[order][keep]]


def adjacency(cells):
    """Cells sharing an edge (two nodes) are neighbours: {cell: set}."""
    edges = {}
    for ci, cell in enumerate(cells):
        n = len(cell)
        for k in range(n):
            e = tuple(sorted((int(cell[k]), int(cell[(k + 1) % n]))))
            edges.setdefault(e, []).append(ci)
    adj = {i: set() for i in range(len(cells))}
    for e, owners in edges.items():
        for a in owners:
            adj[a].update(o for o in owners if o != a)
    return adj, edges


def grow(selection, adj, stop=frozenset(), rings=None):
    """Grow by adjacency until nothing new (or ``rings``); cells in ``stop``
    (seams, material jumps, non-manifold) are never added."""
    sel = set(map(int, selection))
    front = set(sel)
    n = 0
    while front and (rings is None or n < rings):
        new = {j for i in front for j in adj[i]} - sel - set(stop)
        sel |= new
        front = new
        n += 1
    return sel


def shrink(selection, adj):
    """Remove one ring: cells with a neighbour outside the selection (a
    selection already covering its whole connected piece is unchanged)."""
    sel = set(map(int, selection))
    return {i for i in sel if adj[i] <= sel}


def grow_by_angle(selection, adj, normals, max_angle_deg):
    """Grow across neighbours whose normals differ by at most the angle."""
    nrm = np.asarray(normals, float)
    nrm = nrm / np.linalg.norm(nrm, axis=1, keepdims=True)
    cos = np.cos(np.radians(max_angle_deg))
    sel = set(map(int, selection))
    stack = list(sel)
    while stack:
        i = stack.pop()
        for j in adj[i]:
            if j not in sel and nrm[i] @ nrm[j] >= cos:
                sel.add(j)
                stack.append(j)
    return sel


def non_manifold_cells(edges):
    """Cells on an edge shared by more than two cells."""
    return {c for owners in edges.values() if len(owners) > 2 for c in owners}


class SelectionHistory:
    """Undo/redo of selections only; mesh edits never touch it."""

    def __init__(self, initial=()):
        self.current = frozenset(initial)
        self._undo, self._redo = [], []

    def set(self, ids):
        ids = frozenset(map(int, ids))
        if ids != self.current:
            self._undo.append(self.current)
            self._redo.clear()
            self.current = ids

    def invert(self, scope):
        self.set(set(scope) - self.current)

    def undo(self):
        if self._undo:
            self._redo.append(self.current)
            self.current = self._undo.pop()
        return self.current

    def redo(self):
        if self._redo:
            self._undo.append(self.current)
            self.current = self._redo.pop()
        return self.current


def filter_cell_types(cell_ids, blocks, allowed):
    """Keep the cells whose block has a type in ``allowed``.

    ``cell_ids`` are global (block-major) cell indices and ``blocks`` the
    ``(type, length)`` of each block in order; an empty ``allowed`` keeps
    everything. Returns the kept ids in the order given."""
    allowed = {str(t) for t in allowed or ()}
    if not allowed:
        return list(cell_ids)
    kind, start = [], 0
    for name, length in blocks:
        kind.append((start, start + int(length), name))
        start += int(length)
    keep = []
    for c in cell_ids:
        for lo, hi, name in kind:
            if lo <= c < hi:
                if name in allowed:
                    keep.append(c)
                break
    return keep


def filter_blocks(cell_ids, blocks, wanted):
    """Keep the cells of the blocks (parts) with the given indices.

    ``blocks`` is the ``(type, length)`` of each block in order and
    ``wanted`` the block indices; an empty ``wanted`` keeps everything.
    Raises ``ValueError`` for an index with no block."""
    wanted = {int(b) for b in wanted or ()}
    if not wanted:
        return list(cell_ids)
    bad = sorted(b for b in wanted if not 0 <= b < len(blocks))
    if bad:
        raise ValueError(f"block {bad[0]} does not exist ({len(blocks)} block(s))")
    spans, start = [], 0
    for k, (_, length) in enumerate(blocks):
        if k in wanted:
            spans.append((start, start + int(length)))
        start += int(length)
    return [c for c in cell_ids if any(lo <= c < hi for lo, hi in spans)]
