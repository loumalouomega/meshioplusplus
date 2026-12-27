"""Model tree, independent view layers and display groups (18.1.2).

Nothing here imports Qt or VTK. Display groups and visibility presets control
only what is shown in the viewport; they never mutate ``mesh.regions``,
``mesh.cell_sets`` or solver IDs until the user invokes an explicit promotion
or subset-export command.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Optional

import numpy as np

import meshioplusplus as mio


@dataclass
class DisplayGroup:
    """An overlapping display group separate from model regions."""

    name: str
    document: str
    regions: list[str] = field(default_factory=list)
    blocks: list[int] = field(default_factory=list)
    cell_ids: list[int] = field(default_factory=list)
    visible: bool = True
    color: Optional[tuple[float, float, float]] = None
    opacity: Optional[float] = None
    show_edges: Optional[bool] = None
    locked: bool = False

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "document": self.document,
            "regions": list(self.regions),
            "blocks": [int(b) for b in self.blocks],
            "cell_ids": [int(c) for c in self.cell_ids],
            "visible": self.visible,
            "color": list(self.color) if self.color is not None else None,
            "opacity": self.opacity,
            "show_edges": self.show_edges,
            "locked": self.locked,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> DisplayGroup:
        return cls(
            name=str(data["name"]),
            document=str(data["document"]),
            regions=list(data.get("regions") or []),
            blocks=[int(b) for b in (data.get("blocks") or [])],
            cell_ids=[int(c) for c in (data.get("cell_ids") or [])],
            visible=bool(data.get("visible", True)),
            color=(
                tuple(float(v) for v in data["color"])
                if data.get("color") is not None
                else None
            ),
            opacity=float(data["opacity"]) if data.get("opacity") is not None else None,
            show_edges=(
                bool(data["show_edges"]) if data.get("show_edges") is not None else None
            ),
            locked=bool(data.get("locked", False)),
        )


@dataclass
class ModelTreeNode:
    """One node in the hierarchical model tree (Qt-free)."""

    key: str
    label: str
    kind: str  # "document", "blocks", "block", "regions", "region", "fields", "field", "series", "cad", "group", "condition"
    count: int = 0
    document: Optional[str] = None
    path: tuple[str, ...] = ()
    visible: Optional[bool] = None
    locked: bool = False
    children: list[ModelTreeNode] = field(default_factory=list)

    @property
    def breadcrumb(self) -> str:
        return " / ".join(self.path) if self.path else self.label


def _region_cell_indices(mesh, region_name: str) -> np.ndarray:
    """Return global (block-major) cell indices belonging to ``region_name``."""
    n_cells = sum(len(b) for b in mesh.cells)
    if n_cells == 0:
        return np.zeros(0, dtype=np.int64)
    # 1. Check mesh.regions (Region objects with kind Cell/Side or name prefix).
    regions = getattr(mesh, "regions", None) or []
    hits: list[np.ndarray] = []
    for reg in regions:
        if reg.name == region_name or reg.name.startswith(region_name + "/"):
            entries = np.asarray(reg.entries)
            if entries.ndim == 1 and len(entries):
                hits.append(entries.astype(np.int64))
            elif entries.ndim == 2 and entries.shape[1] >= 1 and len(entries):
                hits.append(entries[:, 0].astype(np.int64))
    if hits:
        idx = np.unique(np.concatenate(hits))
        return idx[(idx >= 0) & (idx < n_cells)]

    # 2. Fallback: mesh.cell_sets (block-local lists).
    cell_sets = getattr(mesh, "cell_sets", None) or {}
    for name, blocks in cell_sets.items():
        if name == region_name or name.startswith(region_name + "/"):
            offset = 0
            for b_idx, block in enumerate(mesh.cells):
                if b_idx < len(blocks) and blocks[b_idx] is not None:
                    local = np.asarray(blocks[b_idx], dtype=np.int64).reshape(-1)
                    if len(local):
                        hits.append(local + offset)
                offset += len(block)
    if hits:
        idx = np.unique(np.concatenate(hits))
        return idx[(idx >= 0) & (idx < n_cells)]
    return np.zeros(0, dtype=np.int64)


def group_cell_indices(mesh, group: DisplayGroup) -> np.ndarray:
    """Global cell indices selected by ``group`` on ``mesh``."""
    n_cells = sum(len(b) for b in mesh.cells)
    if n_cells == 0:
        return np.zeros(0, dtype=np.int64)
    parts: list[np.ndarray] = []
    if group.cell_ids:
        arr = np.asarray(group.cell_ids, dtype=np.int64)
        parts.append(arr[(arr >= 0) & (arr < n_cells)])
    if group.blocks:
        offset = 0
        for b_idx, block in enumerate(mesh.cells):
            if b_idx in group.blocks:
                parts.append(np.arange(offset, offset + len(block), dtype=np.int64))
            offset += len(block)
    for rname in group.regions:
        idx = _region_cell_indices(mesh, rname)
        if len(idx):
            parts.append(idx)
    if not parts:
        return np.zeros(0, dtype=np.int64)
    return np.unique(np.concatenate(parts))


def visible_cell_indices(session, document: Optional[str] = None) -> np.ndarray:
    """Return global cell indices currently visible for ``document``.

    If no display groups target ``document``, returns all cells when the
    document itself is visible, or an empty array when hidden. If display groups
    exist for ``document``, returns the union of visible groups (or all cells
    minus hidden groups when every group is hidden? No: union of visible groups
    when at least one group is soloed/active, or empty if all groups are hidden).
    """
    doc = session._require(document)
    n_cells = sum(len(b) for b in doc.mesh.cells)
    if not doc.view.visible or n_cells == 0:
        return np.zeros(0, dtype=np.int64)
    groups = [
        g
        for g in getattr(session, "display_groups", {}).values()
        if g.document == doc.name
    ]
    if not groups:
        return np.arange(n_cells, dtype=np.int64)
    visible_parts = [group_cell_indices(doc.mesh, g) for g in groups if g.visible]
    if not visible_parts:
        return np.zeros(0, dtype=np.int64)
    return np.unique(np.concatenate(visible_parts))


def preview_visible_subset(session, document: Optional[str] = None) -> dict[str, Any]:
    """Preview cell and point counts of the visible subset without modifying data."""
    doc = session._require(document)
    mesh = doc.mesh
    total_cells = sum(len(b) for b in mesh.cells)
    cells = visible_cell_indices(session, doc.name)
    if len(cells) == 0:
        return {
            "document": doc.name,
            "total_cells": total_cells,
            "visible_cells": 0,
            "visible_points": 0,
            "regions_preserved": [],
        }
    # Count unique points referenced by visible cells.
    used_pts: list[np.ndarray] = []
    offset = 0
    for block in mesh.cells:
        n = len(block)
        mask = (cells >= offset) & (cells < offset + n)
        if np.any(mask):
            local = cells[mask] - offset
            data = np.asarray(block.data)
            if data.ndim == 2:
                used_pts.append(data[local].reshape(-1))
        offset += n
    n_pts = int(len(np.unique(np.concatenate(used_pts)))) if used_pts else 0
    return {
        "document": doc.name,
        "total_cells": total_cells,
        "visible_cells": int(len(cells)),
        "visible_points": n_pts,
    }


def _extract_cells_submesh(mesh, cell_indices: np.ndarray):
    """Return a new ``Mesh`` containing only ``cell_indices`` (block-major)."""
    n_cells = sum(len(b) for b in mesh.cells)
    if len(cell_indices) == 0:
        raise ValueError("visible subset is empty")
    if len(cell_indices) == n_cells:
        return mio.Mesh(
            np.array(mesh.points, copy=True),
            [(b.type, np.array(b.data, copy=True)) for b in mesh.cells],
            point_data={k: np.array(v, copy=True) for k, v in mesh.point_data.items()},
            cell_data={
                k: [np.array(arr, copy=True) for arr in v]
                for k, v in mesh.cell_data.items()
            },
        )
    mask = np.zeros(n_cells, dtype=np.int32)
    mask[cell_indices] = 1
    sizes = [len(b) for b in mesh.cells]
    work = mio.Mesh(
        mesh.points,
        mesh.cells,
        point_data=dict(mesh.point_data),
        cell_data=dict(mesh.cell_data),
        regions=list(getattr(mesh, "regions", []) or []),
    )
    tag = "gui:__visible__"
    work.cell_data[tag] = np.split(mask, np.cumsum(sizes)[:-1])
    sub = mio.crop(work, where=(tag, "==", 1))
    sub.cell_data.pop(tag, None)
    return sub


def export_visible_subset(
    session, path: str, document: Optional[str] = None, **write_kwargs
) -> dict[str, Any]:
    """Export only the visible subset of ``document`` without modifying it."""
    doc = session._require(document)
    cells = visible_cell_indices(session, doc.name)
    sub = _extract_cells_submesh(doc.mesh, cells)
    mio.write(path, sub, **write_kwargs)
    return {
        "path": str(path),
        "document": doc.name,
        "exported_cells": int(len(cells)),
        "exported_points": int(len(sub.points)),
    }


def promote_group_to_region(
    session,
    group_name: str,
    region_name: Optional[str] = None,
) -> dict[str, Any]:
    """Explicitly promote a :class:`DisplayGroup` into a model ``cell_set`` / ``Region``."""
    groups = getattr(session, "display_groups", {})
    if group_name not in groups:
        raise KeyError(f"no display group named {group_name!r}")
    group = groups[group_name]
    doc = session._require(group.document)
    cells = group_cell_indices(doc.mesh, group)
    return promote_cells_to_region(session, doc.name, cells, region_name or group.name)


def promote_cells_to_region(
    session, document: str, cells, target_name: str
) -> dict[str, Any]:
    """Make global cell ids ``cells`` of ``document`` a model ``cell_set`` and
    ``Region`` named ``target_name`` (replacing one of that name), undoably."""
    doc = session._require(document)
    mesh = doc.mesh
    cells = np.unique(np.asarray(cells, dtype=np.int64))

    # Build a new Mesh copy so the edit is undoable and never mutates in-place.
    new_cell_sets = {
        k: [np.array(a, copy=True) for a in v]
        for k, v in (getattr(mesh, "cell_sets", None) or {}).items()
    }
    per_block = []
    offset = 0
    for block in mesh.cells:
        n = len(block)
        local = cells[(cells >= offset) & (cells < offset + n)] - offset
        per_block.append(local.astype(np.int64))
        offset += n
    new_cell_sets[target_name] = per_block

    new_mesh = mio.Mesh(
        np.array(mesh.points, copy=True),
        [(b.type, np.array(b.data, copy=True)) for b in mesh.cells],
        point_data={k: np.array(v, copy=True) for k, v in mesh.point_data.items()},
        cell_data={
            k: [np.array(a, copy=True) for a in v] for k, v in mesh.cell_data.items()
        },
        cell_sets=new_cell_sets,
        field_data=dict(getattr(mesh, "field_data", {}) or {}),
    )
    if hasattr(mio, "Region") and hasattr(mio, "RegionKind"):
        existing_regs = [
            r for r in (getattr(mesh, "regions", None) or []) if r.name != target_name
        ]
        dim = max((b.dim for b in mesh.cells), default=0)
        existing_regs.append(
            mio.Region(target_name, mio.RegionKind.Cell, dim, 0, cells.astype(np.int64))
        )
        new_mesh.regions = existing_regs

    session.set_mesh(new_mesh, doc.name)
    return {
        "document": doc.name,
        "region": target_name,
        "cell_count": int(len(cells)),
    }


def _build_region_hierarchy(
    doc_name: str, region_counts: dict[str, int]
) -> list[ModelTreeNode]:
    """Turn ``{'A': 4, 'A/B': 2}`` into nested :class:`ModelTreeNode` trees."""
    roots: dict[str, ModelTreeNode] = {}
    for full_name in sorted(region_counts):
        parts = [p for p in full_name.split("/") if p]
        if not parts:
            continue
        cur_map = roots
        prefix_parts: list[str] = []
        for idx, part in enumerate(parts):
            prefix_parts.append(part)
            joined = "/".join(prefix_parts)
            node = cur_map.get(part)
            if node is None:
                node = ModelTreeNode(
                    key=f"{doc_name}:region:{joined}",
                    label=part,
                    kind="region",
                    count=region_counts.get(joined, 0),
                    document=doc_name,
                    path=(doc_name, "Regions", *prefix_parts),
                )
                cur_map[part] = node
            if idx == len(parts) - 1:
                node.count = region_counts[full_name]
            # Map children by label for nested insertion.
            cur_map = {c.label: c for c in node.children}
            if idx < len(parts) - 1:
                nxt = parts[idx + 1]
                if nxt not in cur_map:
                    child = ModelTreeNode(
                        key=f"{doc_name}:region:{joined}/{nxt}",
                        label=nxt,
                        kind="region",
                        count=region_counts.get(f"{joined}/{nxt}", 0),
                        document=doc_name,
                        path=(doc_name, "Regions", *prefix_parts, nxt),
                    )
                    node.children.append(child)
                    cur_map[nxt] = child
    return list(roots.values())


def build_model_tree(session, search: str = "") -> list[ModelTreeNode]:
    """Build the full model tree for ``session``, optionally filtered by ``search``."""
    query = search.strip().casefold()
    roots: list[ModelTreeNode] = []

    for name, doc in session.documents.items():
        mesh = doc.mesh
        total_cells = sum(len(b) for b in mesh.cells)
        doc_node = ModelTreeNode(
            key=f"doc:{name}",
            label=name,
            kind="document",
            count=total_cells,
            document=name,
            path=(name,),
            visible=doc.view.visible,
            locked=bool(getattr(doc.view, "locked", False)),
        )

        # Element blocks
        blocks_node = ModelTreeNode(
            key=f"{name}:blocks",
            label="Blocks",
            kind="blocks",
            count=len(mesh.cells),
            document=name,
            path=(name, "Blocks"),
        )
        for i, block in enumerate(mesh.cells):
            blocks_node.children.append(
                ModelTreeNode(
                    key=f"{name}:block:{i}",
                    label=f"[{i}] {block.type}",
                    kind="block",
                    count=len(block),
                    document=name,
                    path=(name, "Blocks", f"[{i}] {block.type}"),
                )
            )
        doc_node.children.append(blocks_node)

        # Regions & cell_sets (nested by '/')
        region_counts: dict[str, int] = {}
        for reg in getattr(mesh, "regions", None) or []:
            region_counts[reg.name] = len(reg.entries)
        for cname, blocks in (getattr(mesh, "cell_sets", None) or {}).items():
            if cname not in region_counts:
                region_counts[cname] = sum(len(b) for b in blocks if b is not None)
        if region_counts:
            regs_node = ModelTreeNode(
                key=f"{name}:regions",
                label="Regions",
                kind="regions",
                count=len(region_counts),
                document=name,
                path=(name, "Regions"),
                children=_build_region_hierarchy(name, region_counts),
            )
            doc_node.children.append(regs_node)

        # Fields
        fields = doc.field_names()
        if fields:
            fields_node = ModelTreeNode(
                key=f"{name}:fields",
                label="Fields",
                kind="fields",
                count=len(fields),
                document=name,
                path=(name, "Fields"),
            )
            for fname in fields:
                fields_node.children.append(
                    ModelTreeNode(
                        key=f"{name}:field:{fname}",
                        label=fname,
                        kind="field",
                        count=1,
                        document=name,
                        path=(name, "Fields", fname),
                    )
                )
            doc_node.children.append(fields_node)

        # Time steps
        if doc.series is not None:
            doc_node.children.append(
                ModelTreeNode(
                    key=f"{name}:series",
                    label=f"Time steps (current {doc.step + 1}/{len(doc.series)})",
                    kind="series",
                    count=len(doc.series),
                    document=name,
                    path=(name, "Time steps"),
                )
            )

        # Display groups attached to this document
        doc_groups = [
            g
            for g in getattr(session, "display_groups", {}).values()
            if g.document == name
        ]
        if doc_groups:
            grp_root = ModelTreeNode(
                key=f"{name}:groups",
                label="Display groups",
                kind="groups",
                count=len(doc_groups),
                document=name,
                path=(name, "Display groups"),
            )
            for grp in doc_groups:
                grp_root.children.append(
                    ModelTreeNode(
                        key=f"{name}:group:{grp.name}",
                        label=grp.name,
                        kind="group",
                        count=int(len(group_cell_indices(mesh, grp))),
                        document=name,
                        path=(name, "Display groups", grp.name),
                        visible=grp.visible,
                        locked=grp.locked,
                    )
                )
            doc_node.children.append(grp_root)

        roots.append(doc_node)

    if not query:
        return roots

    def _filter(node: ModelTreeNode) -> Optional[ModelTreeNode]:
        kept_children = [
            c for c in (_filter(ch) for ch in node.children) if c is not None
        ]
        if (
            query in node.label.casefold()
            or query in node.breadcrumb.casefold()
            or kept_children
        ):
            return ModelTreeNode(
                key=node.key,
                label=node.label,
                kind=node.kind,
                count=node.count,
                document=node.document,
                path=node.path,
                visible=node.visible,
                locked=node.locked,
                children=kept_children,
            )
        return None

    return [n for n in (_filter(r) for r in roots) if n is not None]


_VALID_LAYER_KINDS = ("contour", "threshold", "slice", "glyph")


@dataclass
class ResultLayer:
    """One independent derived result layer (contour, threshold, slice, glyph) (20.6.1)."""

    name: str
    document: str
    kind: str  # "contour", "threshold", "slice", "glyph"
    source_field: str
    color_field: Optional[str] = None
    color_range: Optional[tuple[float, float]] = None
    cmap: str = "rainbow"
    opacity: float = 1.0
    clip_scope: str = "global"  # "global", "local", "none"
    params: dict[str, Any] = field(default_factory=dict)
    visible: bool = True
    locked: bool = False
    order: int = 0
    source_revision: Optional[str] = None
    missing_source: Optional[str] = None

    def __post_init__(self) -> None:
        if self.kind not in _VALID_LAYER_KINDS:
            raise ValueError(
                f"unsupported layer kind {self.kind!r}; expected one of {_VALID_LAYER_KINDS}"
            )
        if not (0.0 <= float(self.opacity) <= 1.0):
            raise ValueError(f"opacity must be in [0, 1], got {self.opacity}")
        if self.color_field is None:
            self.color_field = self.source_field

    def legend(self) -> dict[str, Any]:
        return {
            "layer": self.name,
            "kind": self.kind,
            "source_field": self.source_field,
            "color_field": self.color_field,
            "cmap": self.cmap,
            "range": list(self.color_range) if self.color_range is not None else None,
            "opacity": float(self.opacity),
            "source_revision": self.source_revision,
        }

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "document": self.document,
            "kind": self.kind,
            "source_field": self.source_field,
            "color_field": self.color_field,
            "color_range": (
                list(self.color_range) if self.color_range is not None else None
            ),
            "cmap": self.cmap,
            "opacity": float(self.opacity),
            "clip_scope": self.clip_scope,
            "params": dict(self.params),
            "visible": bool(self.visible),
            "locked": bool(self.locked),
            "order": int(self.order),
            "source_revision": self.source_revision,
            "missing_source": self.missing_source,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> ResultLayer:
        rng = data.get("color_range")
        return cls(
            name=str(data["name"]),
            document=str(data["document"]),
            kind=str(data["kind"]),
            source_field=str(data["source_field"]),
            color_field=data.get("color_field"),
            color_range=(float(rng[0]), float(rng[1])) if rng is not None else None,
            cmap=str(data.get("cmap", "rainbow")),
            opacity=float(data.get("opacity", 1.0)),
            clip_scope=str(data.get("clip_scope", "global")),
            params=dict(data.get("params") or {}),
            visible=bool(data.get("visible", True)),
            locked=bool(data.get("locked", False)),
            order=int(data.get("order", 0)),
            source_revision=data.get("source_revision"),
            missing_source=data.get("missing_source"),
        )


class LayerStack:
    """Ordered collection of independent derived result layers with shared grid refs (20.6)."""

    def __init__(self, layers: Optional[list[ResultLayer]] = None) -> None:
        self._layers: list[ResultLayer] = []
        self._solo: Optional[str] = None
        self._saved_visibility: dict[str, bool] = {}
        self._shared_grids: dict[str, Any] = {}
        self._derived_cache: dict[str, tuple[Any, int]] = {}
        for layer in layers or ():
            self.add(layer)

    @property
    def layers(self) -> list[ResultLayer]:
        return list(self._layers)

    @property
    def solo_layer(self) -> Optional[str]:
        return self._solo

    def _find(self, name: str) -> ResultLayer:
        for layer in self._layers:
            if layer.name == name:
                return layer
        raise KeyError(name)

    def add(self, layer: ResultLayer, *, grid: Any = None) -> ResultLayer:
        if any(existing.name == layer.name for existing in self._layers):
            raise ValueError(f"layer {layer.name!r} already exists")
        layer.order = len(self._layers)
        self._layers.append(layer)
        if grid is not None and layer.document not in self._shared_grids:
            self._shared_grids[layer.document] = grid
        return layer

    def remove(self, name: str) -> None:
        layer = self._find(name)
        if layer.locked:
            raise ValueError(f"layer {name!r} is locked")
        self._layers = [existing for existing in self._layers if existing.name != name]
        self._derived_cache.pop(name, None)
        if self._solo == name:
            self.unsolo()
        for idx, existing in enumerate(self._layers):
            existing.order = idx

    def set_visible(self, name: str, visible: bool) -> None:
        layer = self._find(name)
        layer.visible = bool(visible)

    def lock(self, name: str, locked: bool = True) -> None:
        self._find(name).locked = bool(locked)

    def duplicate(self, name: str, new_name: Optional[str] = None) -> ResultLayer:
        src = self._find(name)
        target = new_name or f"{name} (copy)"
        if new_name is None:
            n = 2
            while any(existing.name == target for existing in self._layers):
                target = f"{name} (copy {n})"
                n += 1
        data = src.to_dict()
        data["name"] = target
        data["locked"] = False
        return self.add(ResultLayer.from_dict(data))

    def reorder(self, ordered_names: list[str]) -> None:
        by_name = {layer.name: layer for layer in self._layers}
        if set(ordered_names) != set(by_name) or len(ordered_names) != len(by_name):
            raise ValueError("ordered_names must be a permutation of existing layers")
        self._layers = [by_name[name] for name in ordered_names]
        for idx, layer in enumerate(self._layers):
            layer.order = idx

    def solo(self, name: str) -> None:
        self._find(name)
        if self._solo is None:
            self._saved_visibility = {
                layer.name: layer.visible for layer in self._layers
            }
        self._solo = name
        for layer in self._layers:
            layer.visible = layer.name == name

    def unsolo(self) -> None:
        if self._solo is None:
            return
        for layer in self._layers:
            if layer.name in self._saved_visibility:
                layer.visible = self._saved_visibility[layer.name]
        self._solo = None
        self._saved_visibility.clear()

    def shared_grid(self, document: str) -> Any:
        return self._shared_grids.get(document)

    def cache_derived(self, name: str, data: Any, nbytes: int) -> None:
        self._find(name)
        self._derived_cache[name] = (data, int(nbytes))

    def evict_hidden(self) -> list[str]:
        """Evict cached derived data for hidden layers first."""
        evicted: list[str] = []
        for layer in self._layers:
            if not layer.visible and layer.name in self._derived_cache:
                del self._derived_cache[layer.name]
                evicted.append(layer.name)
        return evicted

    def memory_report(self) -> dict[str, Any]:
        per_layer = {name: nbytes for name, (_, nbytes) in self._derived_cache.items()}
        return {
            "total_bytes": sum(per_layer.values()),
            "per_layer_bytes": per_layer,
            "shared_grid_count": len(self._shared_grids),
            "cached_layers": sorted(per_layer),
            "hidden_cached_layers": sorted(
                layer.name
                for layer in self._layers
                if not layer.visible and layer.name in self._derived_cache
            ),
        }

    def validate_sources(
        self, available_fields_by_doc: dict[str, set[str]]
    ) -> list[tuple[str, str]]:
        """Flag layers whose source or colour field is missing; returns ``(layer, field)``."""
        missing: list[tuple[str, str]] = []
        for layer in self._layers:
            avail = available_fields_by_doc.get(layer.document, set())
            if layer.source_field not in avail:
                layer.missing_source = layer.source_field
                missing.append((layer.name, layer.source_field))
            elif layer.color_field and layer.color_field not in avail:
                layer.missing_source = layer.color_field
                missing.append((layer.name, layer.color_field))
            else:
                layer.missing_source = None
        return missing

    def legends(self) -> list[dict[str, Any]]:
        return [layer.legend() for layer in self._layers if layer.visible]

    def to_dict(self) -> dict[str, Any]:
        return {
            "layers": [layer.to_dict() for layer in self._layers],
            "solo_layer": self._solo,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> LayerStack:
        stack = cls([ResultLayer.from_dict(d) for d in (data.get("layers") or ())])
        if data.get("solo_layer"):
            stack.solo(str(data["solo_layer"]))
        return stack


def _split_field(spec: str) -> tuple[str, str]:
    assoc, sep, name = spec.partition(":")
    if not sep or assoc not in ("point", "cell"):
        raise ValueError(f"name a field as point:<name> or cell:<name>, not {spec!r}")
    return assoc, name


def available_fields(mesh) -> set[str]:
    """The ``point:<name>``/``cell:<name>`` fields a layer can read."""
    return {f"point:{n}" for n in mesh.point_data} | {
        f"cell:{n}" for n in mesh.cell_data
    }


def layer_geometry(mesh, layer: ResultLayer):
    """The mesh one layer draws, carrying its colour field (20.6.1).

    The source mesh is never modified.  ``contour`` cuts the source field at
    ``params["levels"]``; ``threshold`` keeps the cells whose source values lie
    in ``[low, high]`` (``mode`` ``"any"`` or ``"all"`` of a cell's points) and
    draws their skin; ``slice`` cuts a plane (``origin``, ``normal``);
    ``glyph`` draws ``scale`` times the source vector at every ``stride``-th
    point as a line.
    """
    import meshioplusplus as mio

    from .results_display import field_values

    assoc, name = _split_field(layer.source_field)
    params = layer.params
    if layer.kind == "contour":
        if assoc != "point":
            raise ValueError("a contour needs a point field")
        levels = [float(v) for v in params["levels"]]
        out = mio.isosurface(mesh, name, levels)
    elif layer.kind == "slice":
        out = mio.slice(
            mesh,
            tuple(params.get("origin", (0.0, 0.0, 0.0))),
            tuple(params.get("normal", (0.0, 0.0, 1.0))),
        )
    elif layer.kind == "threshold":
        _, values = field_values(mesh, layer.source_field, params.get("component"))
        values = np.asarray(values, float)
        low = float(params.get("low", -np.inf))
        high = float(params.get("high", np.inf))
        inside = (values >= low) & (values <= high)
        if assoc == "cell":
            cells = np.flatnonzero(inside)
        else:
            every = params.get("mode", "all") == "all"
            keep, offset = [], 0
            for block in mesh.cells:
                rows = inside[np.asarray(block.data, dtype=np.int64)]
                hit = rows.all(axis=1) if every else rows.any(axis=1)
                keep.extend(np.flatnonzero(hit) + offset)
                offset += len(block)
            cells = np.asarray(keep, dtype=np.int64)
        if not len(cells):
            raise ValueError(f"layer {layer.name!r}: no cell is inside the range")
        out = _extract_cells_submesh(mesh, cells)
        if any(getattr(b, "dim", 0) == 3 for b in out.cells):
            out = _skin_with_data(out)
    else:  # glyph
        _, raw = _field_array(mesh, layer.source_field)
        raw = np.asarray(raw, float)
        if assoc != "point" or raw.ndim != 2 or raw.shape[1] not in (2, 3):
            raise ValueError("glyphs need a 2-D or 3-D point vector field")
        stride = max(1, int(params.get("stride", 1)))
        points = np.asarray(mesh.points, float)
        if points.shape[1] < 3:
            points = np.pad(points, ((0, 0), (0, 3 - points.shape[1])))
        picked = np.arange(0, len(points), stride)
        tips = points[picked] + float(params.get("scale", 1.0)) * np.pad(
            raw[picked], ((0, 0), (0, 3 - raw.shape[1]))
        )
        n = len(picked)
        data = {}
        for key, value in mesh.point_data.items():
            arr = np.asarray(value)[picked]
            data[key] = np.concatenate([arr, arr])
        lines = np.stack([np.arange(n), np.arange(n) + n], axis=1)
        out = mio.Mesh(
            np.vstack([points[picked], tips]), [("line", lines)], point_data=data
        )
    if not any(len(block) for block in out.cells):
        raise ValueError(f"layer {layer.name!r} draws nothing with these settings")
    return out


def _field_array(mesh, spec: str):
    from .results_display import field_array

    return field_array(mesh, spec)


def _skin_with_data(mesh):
    """The skin of a volume mesh, keeping point data and the parent cells' data."""
    import meshioplusplus as mio

    skin = mio.extract_surface(mesh, record_parent_ids=True)
    parents = np.concatenate(
        [np.asarray(a, dtype=np.int64) for a in skin.cell_data["surface:parent_cell"]]
    )
    sizes = [len(b) for b in skin.cells]
    data = {}
    for name, blocks in mesh.cell_data.items():
        flat = np.concatenate([np.asarray(b) for b in blocks])[parents]
        data[name] = np.split(flat, np.cumsum(sizes)[:-1])
    return mio.Mesh(
        skin.points, skin.cells, point_data=dict(skin.point_data), cell_data=data
    )


def layer_bytes(mesh) -> int:
    """The memory a derived mesh holds (points, connectivity and data)."""
    total = np.asarray(mesh.points).nbytes
    total += sum(np.asarray(b.data).nbytes for b in mesh.cells)
    total += sum(np.asarray(v).nbytes for v in mesh.point_data.values())
    total += sum(np.asarray(b).nbytes for v in mesh.cell_data.values() for b in v)
    return int(total)
