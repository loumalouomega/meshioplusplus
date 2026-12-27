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


def lasso_select(centers, polygon, crossing=False, bounds=None):
    """IDs inside a closed polygon (even-odd rule).

    When ``bounds`` (n, 4) is provided, ``crossing=False`` requires all four
    corners inside the polygon (containment), while ``crossing=True`` also
    selects items whose box touches the polygon (crossing).
    """
    p = np.asarray(polygon, dtype=float)

    def _inside_pts(pts):
        inside = np.zeros(len(pts), bool)
        x, y = pts[:, 0], pts[:, 1]
        j = len(p) - 1
        for i in range(len(p)):
            xi, yi, xj, yj = p[i, 0], p[i, 1], p[j, 0], p[j, 1]
            with np.errstate(divide="ignore", invalid="ignore"):
                cross = ((yi > y) != (yj > y)) & (
                    x < (xj - xi) * (y - yi) / (yj - yi) + xi
                )
            inside ^= cross
            j = i
        return inside

    if bounds is None:
        return np.flatnonzero(_inside_pts(np.asarray(centers, dtype=float)))

    b = np.asarray(bounds, dtype=float)
    c0 = _inside_pts(b[:, [0, 1]])
    c1 = _inside_pts(b[:, [2, 1]])
    c2 = _inside_pts(b[:, [2, 3]])
    c3 = _inside_pts(b[:, [0, 3]])
    if crossing:
        hit = c0 | c1 | c2 | c3 | _inside_pts(np.asarray(centers, dtype=float))
        # Also catch polygons fully inside a larger element box.
        if not np.all(hit) and len(p):
            px, py = p[:, 0], p[:, 1]
            poly_in_box = (
                (b[:, 0:1] <= px)
                & (px <= b[:, 2:3])
                & (b[:, 1:2] <= py)
                & (py <= b[:, 3:4])
            ).any(axis=1)
            hit |= poly_in_box
    else:
        hit = c0 & c1 & c2 & c3
    return np.flatnonzero(hit)


def brush_select(centers, centre, radius, crossing=False, bounds=None):
    """IDs within ``radius`` of ``centre``.

    When ``bounds`` (n, 4) is provided, ``crossing=False`` requires the whole
    box inside the brush circle, while ``crossing=True`` selects boxes touched
    by the brush circle.
    """
    ctr = np.asarray(centre, dtype=float)
    r = float(radius)
    if bounds is None:
        d = np.linalg.norm(np.asarray(centers, float) - ctr, axis=1)
        return np.flatnonzero(d <= r)
    b = np.asarray(bounds, dtype=float)
    if crossing:
        cx = np.clip(ctr[0], b[:, 0], b[:, 2])
        cy = np.clip(ctr[1], b[:, 1], b[:, 3])
        hit = (cx - ctr[0]) ** 2 + (cy - ctr[1]) ** 2 <= r * r
    else:
        fx = np.maximum(np.abs(b[:, 0] - ctr[0]), np.abs(b[:, 2] - ctr[0]))
        fy = np.maximum(np.abs(b[:, 1] - ctr[1]), np.abs(b[:, 3] - ctr[1]))
        hit = fx * fx + fy * fy <= r * r
    return np.flatnonzero(hit)


def lasso_crossing(outline) -> bool:
    """Whether a freehand outline was drawn clockwise (touching counts, like a
    right-to-left box) rather than anticlockwise (whole cells only)."""
    p = np.asarray(outline, float)
    x, y = p[:, 0], p[:, 1]
    return bool(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y) < 0)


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


_VALID_ENTITY_KINDS = (
    "node",
    "edge",
    "face",
    "element",
    "part",
    "cad_face",
    "cad_edge",
)


class SelectionFilter:
    """Unified filter specification and status-bar/pointer readout (20.10.1)."""

    def __init__(
        self,
        entity_kind: str = "element",
        *,
        cell_types: tuple[str, ...] = (),
        blocks: tuple[int, ...] = (),
        regions: tuple[str, ...] = (),
        cad_ids: tuple[int, ...] = (),
        through: bool = False,
        crossing: bool = False,
    ) -> None:
        if entity_kind not in _VALID_ENTITY_KINDS:
            raise ValueError(
                f"unknown entity_kind {entity_kind!r}; expected one of {_VALID_ENTITY_KINDS}"
            )
        self.entity_kind = entity_kind
        self.cell_types = tuple(str(t) for t in cell_types)
        self.blocks = tuple(int(b) for b in blocks)
        self.regions = tuple(str(r) for r in regions)
        self.cad_ids = tuple(int(i) for i in cad_ids)
        self.through = bool(through)
        self.crossing = bool(crossing)

    def readout(self) -> str:
        """Concise effective-filter readout for pointer tooltip and status bar."""
        parts = [self.entity_kind]
        parts.append("through" if self.through else "visible")
        if self.crossing:
            parts.append("crossing")
        if self.cell_types:
            parts.append("types=" + ",".join(self.cell_types))
        if self.blocks:
            parts.append("blocks=" + ",".join(str(b) for b in self.blocks))
        if self.regions:
            parts.append("regions=" + ",".join(self.regions))
        if self.cad_ids:
            parts.append("cad=" + ",".join(str(i) for i in self.cad_ids))
        return " · ".join(parts)

    def apply(self, cell_ids, blocks):
        """Apply cell-type and block filters to global ``cell_ids``."""
        out = filter_cell_types(cell_ids, blocks, self.cell_types)
        out = filter_blocks(out, blocks, self.blocks)
        return out


class PickCandidate:
    """One depth-ordered pick hit identifying document, block and original ID (20.10.3)."""

    def __init__(
        self, document: str, block: int, original_id: int, depth: float
    ) -> None:
        self.document = str(document)
        self.block = int(block)
        self.original_id = int(original_id)
        self.depth = float(depth)

    def label(self) -> str:
        return f"{self.document} · block {self.block} · id {self.original_id} (z={self.depth:.4g})"


def pick_visible_or_through(ids, depths, *, through: bool = False, tol: float = 1e-9):
    """Return either front-only (visible) or all (through) IDs ordered front-to-back (20.10.3)."""
    ids_arr = np.asarray(ids, dtype=np.int64)
    dep_arr = np.asarray(depths, dtype=float)
    if len(ids_arr) == 0:
        return []
    order = np.lexsort((ids_arr, dep_arr))
    if through:
        return [int(i) for i in ids_arr[order]]
    front = dep_arr[order][0]
    keep = dep_arr[order] <= front + tol
    return [int(i) for i in ids_arr[order][keep]]


class CandidateCycler:
    """Cycle through coincident/overlapping pick candidates front to back (20.10.3)."""

    def __init__(self, candidates: list[PickCandidate]) -> None:
        self.candidates = sorted(
            candidates,
            key=lambda c: (c.depth, c.document, c.block, c.original_id),
        )
        self._index = 0

    @property
    def current(self) -> PickCandidate | None:
        if not self.candidates:
            return None
        return self.candidates[self._index]

    def next(self) -> PickCandidate | None:
        if not self.candidates:
            return None
        self._index = (self._index + 1) % len(self.candidates)
        return self.candidates[self._index]

    def prev(self) -> PickCandidate | None:
        if not self.candidates:
            return None
        self._index = (self._index - 1) % len(self.candidates)
        return self.candidates[self._index]
