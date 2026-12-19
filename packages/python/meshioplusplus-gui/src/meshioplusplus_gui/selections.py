"""Reusable selection sets, mesh queries and remesh remapping (18.1.3).

Nothing here imports Qt or VTK. A :class:`SelectionSet` targets ``"node"``,
``"element"``, ``"side"``, ``"face"``, ``"edge"`` or ``"part"`` entities and
stores either fixed source IDs or a re-evaluable parametric query.
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass, field
from typing import Any, Optional

import numpy as np

from .layers import _region_cell_indices

ENTITY_TARGETS = ("node", "element", "side", "face", "edge", "part")


def _original_node_ids(mesh) -> np.ndarray:
    for key in ("original_id", "mdpa:id", "node_id", "id"):
        if key in mesh.point_data:
            return np.asarray(mesh.point_data[key], dtype=np.int64).reshape(-1)
    return np.arange(len(mesh.points), dtype=np.int64)


def _original_cell_ids(mesh) -> np.ndarray:
    n_cells = sum(len(b) for b in mesh.cells)
    for key in ("original_id", "mdpa:id", "element_id", "cell_id", "id"):
        if key in mesh.cell_data and len(mesh.cell_data[key]) == len(mesh.cells):
            return np.concatenate(
                [np.asarray(b, dtype=np.int64).reshape(-1) for b in mesh.cell_data[key]]
            )
    return np.arange(n_cells, dtype=np.int64)


def _cell_centroids(mesh) -> np.ndarray:
    pts = np.asarray(mesh.points, dtype=float)
    chunks = []
    for block in mesh.cells:
        data = np.asarray(block.data)
        if data.ndim == 2 and len(data):
            chunks.append(pts[data].mean(axis=1))
        else:
            chunks.append(
                np.array([pts[np.asarray(r)].mean(axis=0) for r in block.data])
                if len(block)
                else np.zeros((0, pts.shape[1]))
            )
    return np.vstack(chunks) if chunks else np.zeros((0, 3))


def _material_values(mesh, field="material_id"):
    """Scalar material labels in block order, shared by queries and growth."""
    for key in (field, "gmsh:physical", "property_id", "material", "block_id"):
        if key not in mesh.cell_data:
            continue
        blocks = mesh.cell_data[key]
        if len(blocks) != len(mesh.cells) or any(
            np.asarray(values).shape not in ((len(block),), (len(block), 1))
            for block, values in zip(mesh.cells, blocks)
        ):
            raise ValueError(f"{key} must contain one material ID per cell")
        return np.concatenate([np.asarray(values).reshape(-1) for values in blocks])
    return None


def _manifold_adjacency(mesh):
    """Only cross a complete facet with exactly two distinct owners.

    Node neighbours would bypass a branching edge at either endpoint. Count
    facets across blocks, using corner nodes even for higher-order cells.
    """
    from meshioplusplus._interfaces import _cell_facets

    owners = {}
    offset = 0
    for block in mesh.cells:
        for i in range(len(block)):
            if block.dim == 1:
                facets = [(int(node),) for node in block.data[i][:2]]
            else:
                facets = [tuple(sorted(nodes)) for nodes, _ in _cell_facets(block, i)]
            if block.dim and not facets:
                raise ValueError(f"Cannot identify facets of {block.type} cells")
            for facet in set(facets):
                owners.setdefault((block.dim, facet), []).append(offset + i)
        offset += len(block)
    adj = {i: set() for i in range(offset)}
    for cells in owners.values():
        if len(cells) == 2:
            a, b = cells
            adj[a].add(b)
            adj[b].add(a)
    return adj


def _cell_adjacency(mesh) -> dict[int, set[int]]:
    """Node-sharing cell adjacency map (global block-major indices)."""
    node_to_cells: dict[int, list[int]] = {}
    offset = 0
    for block in mesh.cells:
        data = np.asarray(block.data)
        for local_idx, row in enumerate(data):
            cid = offset + local_idx
            for nid in row:
                node_to_cells.setdefault(int(nid), []).append(cid)
        offset += len(block)
    adj: dict[int, set[int]] = {}
    for cells in node_to_cells.values():
        if len(cells) > 1:
            for c in cells:
                adj.setdefault(c, set()).update(cells)
    for c, nbrs in adj.items():
        nbrs.discard(c)
    return adj


def _surface_normals(mesh) -> np.ndarray:
    """Unit normal per cell for 2D cells (zero vector for non-2D cells)."""
    pts = np.asarray(mesh.points, dtype=float)
    if pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
    n_cells = sum(len(b) for b in mesh.cells)
    normals = np.zeros((n_cells, 3), dtype=float)
    offset = 0
    for block in mesh.cells:
        if block.dim == 2:
            data = np.asarray(block.data)
            if data.ndim == 2 and data.shape[1] >= 3 and len(data):
                v1 = pts[data[:, 1]] - pts[data[:, 0]]
                v2 = pts[data[:, 2]] - pts[data[:, 0]]
                nrm = np.cross(v1, v2)
                lens = np.linalg.norm(nrm, axis=1, keepdims=True)
                lens[lens == 0.0] = 1.0
                normals[offset : offset + len(data)] = nrm / lens
        offset += len(block)
    return normals


@dataclass
class SelectionSet:
    """A named selection: either fixed source IDs or a parametric query."""

    name: str
    target: str = "element"  # one of ENTITY_TARGETS
    mode: str = "fixed"  # "fixed" or "query"
    ids: set[int] = field(default_factory=set)
    source_ids: set[int] = field(default_factory=set)
    query: dict[str, Any] = field(default_factory=dict)
    document: Optional[str] = None

    def __post_init__(self):
        if self.target not in ENTITY_TARGETS:
            raise ValueError(
                f"target must be one of {ENTITY_TARGETS}, got {self.target!r}"
            )
        if self.mode not in ("fixed", "query"):
            raise ValueError("mode must be 'fixed' or 'query'")
        self.ids = {int(i) for i in self.ids}
        self.source_ids = {int(i) for i in self.source_ids}

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "target": self.target,
            "mode": self.mode,
            "ids": sorted(self.ids),
            "source_ids": sorted(self.source_ids),
            "query": dict(self.query),
            "document": self.document,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> SelectionSet:
        return cls(
            name=str(data["name"]),
            target=str(data.get("target", "element")),
            mode=str(data.get("mode", "fixed")),
            ids=set(data.get("ids") or ()),
            source_ids=set(data.get("source_ids") or ()),
            query=dict(data.get("query") or {}),
            document=data.get("document"),
        )


def evaluate_selection(mesh, sel: SelectionSet) -> np.ndarray:
    """Resolve ``sel`` against ``mesh``, returning sorted 0-based indices."""
    n_pts = len(mesh.points)
    n_cells = sum(len(b) for b in mesh.cells)

    if sel.mode == "fixed":
        if sel.source_ids:
            orig = (
                _original_node_ids(mesh)
                if sel.target == "node"
                else _original_cell_ids(mesh)
            )
            return np.flatnonzero(np.isin(orig, sorted(sel.source_ids)))
        limit = n_pts if sel.target == "node" else n_cells
        arr = np.array(sorted(sel.ids), dtype=np.int64)
        return arr[(arr >= 0) & (arr < limit)]

    q = sel.query
    kind = q.get("kind", "")

    if kind == "original_ids":
        wanted = [int(i) for i in q.get("ids", ())]
        orig = (
            _original_node_ids(mesh)
            if sel.target == "node"
            else _original_cell_ids(mesh)
        )
        return np.flatnonzero(np.isin(orig, wanted))

    if kind == "bbox":
        xmin, ymin, zmin, xmax, ymax, zmax = (float(v) for v in q["bbox"])
        coords = (
            np.asarray(mesh.points, dtype=float)
            if sel.target == "node"
            else _cell_centroids(mesh)
        )
        if coords.shape[1] < 3:
            coords = np.hstack([coords, np.zeros((len(coords), 3 - coords.shape[1]))])
        mask = (
            (coords[:, 0] >= xmin)
            & (coords[:, 0] <= xmax)
            & (coords[:, 1] >= ymin)
            & (coords[:, 1] <= ymax)
            & (coords[:, 2] >= zmin)
            & (coords[:, 2] <= zmax)
        )
        return np.flatnonzero(mask)

    if kind == "block":
        wanted_idx = q.get("index")
        wanted_type = q.get("cell_type")
        hits = []
        offset = 0
        for i, block in enumerate(mesh.cells):
            if (wanted_idx is not None and i == int(wanted_idx)) or (
                wanted_type is not None and block.type == str(wanted_type)
            ):
                hits.append(np.arange(offset, offset + len(block), dtype=np.int64))
            offset += len(block)
        return np.concatenate(hits) if hits else np.zeros(0, dtype=np.int64)

    if kind in ("region", "part"):
        return _region_cell_indices(mesh, str(q["name"]))

    if kind == "material":
        vals = _material_values(mesh, q.get("field", "material_id"))
        if vals is None:
            return np.zeros(0, dtype=np.int64)
        return np.flatnonzero(vals == q["material"])

    if kind == "threshold":
        from . import results_display as rd

        field = q["field"]
        mode, *limits = rd.field_filter_spec(field, q["interval"])
        if mode == "iso" or sel.target != "element":
            raise ValueError("A threshold needs an interval and an element target")
        assoc, values = rd.field_values(mesh, field, q.get("component"))
        inside = (values >= limits[0]) & (values <= limits[1])
        if assoc == "cell":
            return np.flatnonzero(inside)
        reduce_nodes = np.all if mode == "all" else np.any
        keep = np.zeros(n_cells, dtype=bool)
        offset = 0
        for block in mesh.cells:
            end = offset + len(block)
            if getattr(block.data, "ndim", None) == 2:
                keep[offset:end] = reduce_nodes(inside[block.data], axis=1)
            else:
                for i in range(offset, end):
                    keep[i] = reduce_nodes(inside[rd.cell_nodes(mesh, i)])
            offset = end
        return np.flatnonzero(keep)

    if kind == "field_range":
        field_name = str(q["field"])
        lo = float(q.get("lo", -np.inf))
        hi = float(q.get("hi", np.inf))
        if sel.target == "node":
            if field_name not in mesh.point_data:
                return np.zeros(0, dtype=np.int64)
            arr = np.asarray(mesh.point_data[field_name], dtype=float)
        else:
            if field_name not in mesh.cell_data:
                return np.zeros(0, dtype=np.int64)
            arr = np.concatenate(
                [np.asarray(b, dtype=float) for b in mesh.cell_data[field_name]]
            )
        vals = arr if arr.ndim == 1 else np.linalg.norm(arr, axis=1)
        return np.flatnonzero((vals >= lo) & (vals <= hi))

    if kind == "connected":
        seed = int(q["seed"])
        if not 0 <= seed < n_cells:
            return np.zeros(0, dtype=np.int64)
        adj = _cell_adjacency(mesh)
        visited = {seed}
        queue = deque([seed])
        while queue:
            cur = queue.popleft()
            for nxt in adj.get(cur, ()):
                if nxt not in visited:
                    visited.add(nxt)
                    queue.append(nxt)
        return np.array(sorted(visited), dtype=np.int64)

    if kind == "adjacent_ring":
        seeds = [int(s) for s in q.get("seeds", [q.get("seed", 0)])]
        rings = int(q.get("rings", 1))
        adj = _cell_adjacency(mesh)
        frontier = {s for s in seeds if 0 <= s < n_cells}
        visited = set(frontier)
        for _ in range(max(0, rings)):
            nxt_frontier = set()
            for cur in frontier:
                for nbr in adj.get(cur, ()):
                    if nbr not in visited:
                        visited.add(nbr)
                        nxt_frontier.add(nbr)
            frontier = nxt_frontier
        return np.array(sorted(visited), dtype=np.int64)

    if kind == "feature_angle":
        seed = int(q["seed"])
        max_angle_deg = float(q.get("angle_deg", 30.0))
        cos_thresh = float(np.cos(np.radians(max_angle_deg)))
        normals = _surface_normals(mesh)
        if not 0 <= seed < n_cells or np.linalg.norm(normals[seed]) == 0.0:
            return np.zeros(0, dtype=np.int64)
        adj = _cell_adjacency(mesh)
        visited = {seed}
        queue = deque([seed])
        while queue:
            cur = queue.popleft()
            for nxt in adj.get(cur, ()):
                if nxt not in visited and np.linalg.norm(normals[nxt]) > 0.0:
                    if float(np.dot(normals[cur], normals[nxt])) >= cos_thresh:
                        visited.add(nxt)
                        queue.append(nxt)
        return np.array(sorted(visited), dtype=np.int64)

    raise ValueError(f"unknown selection query kind {kind!r}")


def combine_selections(
    name: str,
    ids_a,
    ids_b=(),
    op: str = "union",
    *,
    universe_size: Optional[int] = None,
    target: str = "element",
    document: Optional[str] = None,
) -> SelectionSet:
    """Boolean combination of two ID collections: union, intersection, subtract, invert."""
    a = {int(i) for i in ids_a}
    b = {int(i) for i in ids_b}
    if op == "union":
        res = a | b
    elif op == "intersection":
        res = a & b
    elif op == "subtract":
        res = a - b
    elif op == "invert":
        if universe_size is None:
            raise ValueError("invert requires universe_size")
        res = set(range(int(universe_size))) - a
    else:
        raise ValueError(
            f"op must be 'union', 'intersection', 'subtract' or 'invert', got {op!r}"
        )
    return SelectionSet(
        name=name, target=target, mode="fixed", ids=res, document=document
    )


@dataclass
class RemapPreview:
    """Result of previewing how a selection maps onto a new/renumbered mesh."""

    name: str
    target: str
    old_count: int
    mapped_indices: list[int]
    unresolved_source_ids: list[int]
    ambiguous_source_ids: list[int]

    @property
    def valid(self) -> bool:
        return not self.unresolved_source_ids and not self.ambiguous_source_ids


def preview_selection_remap(old_mesh, new_mesh, sel: SelectionSet) -> RemapPreview:
    """Preview how ``sel`` transfers from ``old_mesh`` to ``new_mesh``.

    For fixed sets, maps by original IDs (``original_id`` / ``mdpa:id``) when
    available: unique matches are preserved, missing IDs are reported in
    ``unresolved_source_ids``, and duplicate target IDs are flagged in
    ``ambiguous_source_ids``. For query sets, re-evaluates the query on
    ``new_mesh``.
    """
    old_idx = evaluate_selection(old_mesh, sel)
    if sel.mode == "query":
        new_idx = evaluate_selection(new_mesh, sel)
        return RemapPreview(
            name=sel.name,
            target=sel.target,
            old_count=int(len(old_idx)),
            mapped_indices=[int(i) for i in new_idx],
            unresolved_source_ids=[],
            ambiguous_source_ids=[],
        )

    old_orig = (
        _original_node_ids(old_mesh)
        if sel.target == "node"
        else _original_cell_ids(old_mesh)
    )
    new_orig = (
        _original_node_ids(new_mesh)
        if sel.target == "node"
        else _original_cell_ids(new_mesh)
    )
    source_ids = (
        sorted(sel.source_ids)
        if sel.source_ids
        else sorted({int(old_orig[i]) for i in old_idx if 0 <= i < len(old_orig)})
    )

    new_lookup: dict[int, list[int]] = {}
    for pos, oid in enumerate(new_orig):
        new_lookup.setdefault(int(oid), []).append(pos)

    mapped: list[int] = []
    unresolved: list[int] = []
    ambiguous: list[int] = []
    for sid in source_ids:
        hits = new_lookup.get(sid, [])
        if len(hits) == 1:
            mapped.append(hits[0])
        elif len(hits) == 0:
            unresolved.append(sid)
        else:
            ambiguous.append(sid)

    return RemapPreview(
        name=sel.name,
        target=sel.target,
        old_count=int(len(old_idx)),
        mapped_indices=sorted(mapped),
        unresolved_source_ids=unresolved,
        ambiguous_source_ids=ambiguous,
    )
