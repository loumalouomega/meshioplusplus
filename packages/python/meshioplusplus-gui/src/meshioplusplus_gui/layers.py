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
