"""Preview, redo, checkpoints, branching and revision comparison (18.1.4).

Nothing here imports Qt or VTK. Each document maintains a revision DAG with
bounded in-memory snapshots (spilling older revisions to disk as ``.vtu``),
named checkpoints, branching, transactional multi-step edits, disposable
operation previews, and structural/attribute diffing that flags stale
assignments and results.
"""

from __future__ import annotations

import tempfile
import uuid
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Optional

import numpy as np

from . import solid


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _mesh_bbox(mesh) -> tuple[list[float], list[float]]:
    pts = np.asarray(mesh.points, dtype=float)
    if len(pts) == 0:
        return [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]
    if pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
    return pts.min(axis=0).tolist(), pts.max(axis=0).tolist()


def _mesh_bytes(mesh) -> int:
    total = np.asarray(mesh.points).nbytes
    for b in mesh.cells:
        total += np.asarray(b.data).nbytes
    for v in mesh.point_data.values():
        total += np.asarray(v).nbytes
    for blocks in mesh.cell_data.values():
        for b in blocks:
            total += np.asarray(b).nbytes
    return int(total)


def _region_names(mesh) -> set[str]:
    names = {r.name for r in (getattr(mesh, "regions", None) or [])}
    names.update((getattr(mesh, "cell_sets", None) or {}).keys())
    return names


def _field_names(mesh) -> set[str]:
    names = {f"point:{k}" for k in mesh.point_data}
    names.update(f"cell:{k}" for k in mesh.cell_data)
    return names


def _block_summary(mesh) -> list[tuple[str, int]]:
    return [(b.type, int(len(b))) for b in mesh.cells]


@dataclass
class RevisionDiff:
    """Geometry, topology, group and attribute differences between two meshes."""

    points_before: int
    points_after: int
    cells_before: int
    cells_after: int
    bbox_before: tuple[list[float], list[float]]
    bbox_after: tuple[list[float], list[float]]
    max_point_delta: Optional[float]
    blocks_before: list[tuple[str, int]]
    blocks_after: list[tuple[str, int]]
    added_regions: list[str]
    removed_regions: list[str]
    added_fields: list[str]
    removed_fields: list[str]
    changed_fields: list[str]

    @property
    def topology_changed(self) -> bool:
        return (
            self.points_before != self.points_after
            or self.cells_before != self.cells_after
            or self.blocks_before != self.blocks_after
        )

    @property
    def geometry_changed(self) -> bool:
        if self.points_before != self.points_after:
            return True
        return (self.max_point_delta or 0.0) > 0.0


def diff_meshes(before, after) -> RevisionDiff:
    """Compare two ``Mesh`` instances across geometry, topology, regions and fields."""
    pts_a = np.asarray(before.points, dtype=float)
    pts_b = np.asarray(after.points, dtype=float)
    max_delta: Optional[float] = None
    if pts_a.shape == pts_b.shape and len(pts_a):
        max_delta = float(np.linalg.norm(pts_b - pts_a, axis=1).max())
    elif len(pts_a) == 0 and len(pts_b) == 0:
        max_delta = 0.0

    regs_a, regs_b = _region_names(before), _region_names(after)
    flds_a, flds_b = _field_names(before), _field_names(after)

    changed_fields: list[str] = []
    for fname in sorted(flds_a & flds_b):
        where, key = fname.split(":", 1)
        if where == "point":
            a = np.asarray(before.point_data[key])
            b = np.asarray(after.point_data[key])
            if a.shape != b.shape or not np.array_equal(a, b):
                changed_fields.append(fname)
        else:
            la = before.cell_data[key]
            lb = after.cell_data[key]
            if len(la) != len(lb) or any(
                np.asarray(x).shape != np.asarray(y).shape
                or not np.array_equal(np.asarray(x), np.asarray(y))
                for x, y in zip(la, lb)
            ):
                changed_fields.append(fname)

    return RevisionDiff(
        points_before=int(len(pts_a)),
        points_after=int(len(pts_b)),
        cells_before=int(sum(len(b) for b in before.cells)),
        cells_after=int(sum(len(b) for b in after.cells)),
        bbox_before=_mesh_bbox(before),
        bbox_after=_mesh_bbox(after),
        max_point_delta=max_delta,
        blocks_before=_block_summary(before),
        blocks_after=_block_summary(after),
        added_regions=sorted(regs_b - regs_a),
        removed_regions=sorted(regs_a - regs_b),
        added_fields=sorted(flds_b - flds_a),
        removed_fields=sorted(flds_a - flds_b),
        changed_fields=changed_fields,
    )


@dataclass
class RevisionRecord:
    """One node in a document's revision history."""

    rev_id: str
    parent_id: Optional[str]
    label: str
    operation: str = ""
    params: dict[str, Any] = field(default_factory=dict)
    timestamp: str = field(default_factory=_utc_now)
    points_count: int = 0
    cells_count: int = 0
    estimated_bytes: int = 0
    checkpoint: Optional[str] = None
    _mesh: Any = field(default=None, repr=False)
    _disk_path: Optional[Path] = field(default=None, repr=False)

    def load_mesh(self):
        if self._mesh is not None:
            return self._mesh
        if self._disk_path is not None and self._disk_path.is_file():
            return solid.read_asset(self._disk_path)
        raise RuntimeError(f"revision {self.rev_id!r} snapshot is no longer available")


@dataclass
class PreviewResult:
    """Disposable preview of an operation before committing it."""

    document: str
    operation: str
    params: dict[str, Any]
    mesh: Any
    diff: RevisionDiff
    estimated_bytes: int
    warnings: list[str] = field(default_factory=list)


class DocumentHistory:
    """Revision DAG with undo, redo, named checkpoints, branching and disk spillover."""

    def __init__(self, initial_mesh, max_memory: int = 8):
        self.max_memory = max(2, int(max_memory))
        self._spill_dir: Optional[Path] = None
        self.revisions: dict[str, RevisionRecord] = {}
        self.checkpoints: dict[str, str] = {}
        self.order: list[str] = []
        self._undo_stack: list[str] = []
        self._redo_stack: list[str] = []
        self.current_id: str = ""
        root = self._create_record(initial_mesh, parent_id=None, label="initial")
        self.current_id = root.rev_id

    def _create_record(
        self,
        mesh,
        *,
        parent_id: Optional[str],
        label: str,
        operation: str = "",
        params: Optional[dict[str, Any]] = None,
    ) -> RevisionRecord:
        rev_id = uuid.uuid4().hex[:10]
        rec = RevisionRecord(
            rev_id=rev_id,
            parent_id=parent_id,
            label=label,
            operation=operation,
            params=dict(params or {}),
            points_count=int(len(mesh.points)),
            cells_count=int(sum(len(b) for b in mesh.cells)),
            estimated_bytes=_mesh_bytes(mesh),
            _mesh=mesh,
        )
        self.revisions[rev_id] = rec
        self.order.append(rev_id)
        self._enforce_memory_budget()
        return rec

    def _enforce_memory_budget(self) -> None:
        in_mem = [
            rid
            for rid in self.order
            if self.revisions[rid]._mesh is not None and rid != self.current_id
        ]
        while len(in_mem) + 1 > self.max_memory:
            victim_id = in_mem.pop(0)
            victim = self.revisions[victim_id]
            if self._spill_dir is None:
                self._spill_dir = Path(tempfile.mkdtemp(prefix="miogui_hist_"))
            spill_path = self._spill_dir / f"{victim.rev_id}.vtu"
            try:
                spill_path = solid.write_asset(spill_path, victim._mesh)
                victim._disk_path = spill_path
                victim._mesh = None
            except Exception:
                # If a mesh cannot be written to VTU (e.g. exotic cell type), keep in memory.
                break

    @property
    def current(self) -> RevisionRecord:
        return self.revisions[self.current_id]

    def can_undo(self) -> bool:
        return bool(self._undo_stack)

    def can_redo(self) -> bool:
        return bool(self._redo_stack)

    def push(
        self,
        mesh,
        *,
        label: str = "edit",
        operation: str = "",
        params: Optional[dict[str, Any]] = None,
    ) -> RevisionRecord:
        """Record a new revision as a child of ``current_id``."""
        self._undo_stack.append(self.current_id)
        # Clear redo stack, but keep the old revisions in self.revisions (preserving branches!).
        self._redo_stack.clear()
        rec = self._create_record(
            mesh,
            parent_id=self.current_id,
            label=label,
            operation=operation,
            params=params,
        )
        self.current_id = rec.rev_id
        return rec

    def undo(self):
        if not self._undo_stack:
            raise RuntimeError("nothing to undo")
        self._redo_stack.append(self.current_id)
        self.current_id = self._undo_stack.pop()
        return self.current.load_mesh()

    def redo(self):
        if not self._redo_stack:
            raise RuntimeError("nothing to redo")
        self._undo_stack.append(self.current_id)
        self.current_id = self._redo_stack.pop()
        return self.current.load_mesh()

    def checkpoint(self, name: str) -> RevisionRecord:
        """Tag the current revision with a human-readable checkpoint name."""
        if not name or not name.strip():
            raise ValueError("checkpoint name must be non-empty")
        rec = self.current
        rec.checkpoint = name
        self.checkpoints[name] = rec.rev_id
        return rec

    def resolve_id(self, rev_or_checkpoint: str) -> str:
        if rev_or_checkpoint in self.checkpoints:
            return self.checkpoints[rev_or_checkpoint]
        if rev_or_checkpoint in self.revisions:
            return rev_or_checkpoint
        raise KeyError(f"no revision or checkpoint named {rev_or_checkpoint!r}")

    def checkout(self, rev_or_checkpoint: str):
        """Switch head to a revision or named checkpoint, enabling branching."""
        target_id = self.resolve_id(rev_or_checkpoint)
        if target_id != self.current_id:
            self._undo_stack.append(self.current_id)
            self._redo_stack.clear()
            self.current_id = target_id
        return self.current.load_mesh()

    def diff(self, rev_a: str, rev_b: str) -> RevisionDiff:
        rec_a = self.revisions[self.resolve_id(rev_a)]
        rec_b = self.revisions[self.resolve_id(rev_b)]
        return diff_meshes(rec_a.load_mesh(), rec_b.load_mesh())

    def entries(self) -> list[dict[str, Any]]:
        """History inspector summary for all recorded revisions."""
        return [
            {
                "rev_id": rec.rev_id,
                "parent_id": rec.parent_id,
                "label": rec.label,
                "operation": rec.operation,
                "params": dict(rec.params),
                "timestamp": rec.timestamp,
                "points": rec.points_count,
                "cells": rec.cells_count,
                "bytes": rec.estimated_bytes,
                "checkpoint": rec.checkpoint,
                "spilled": rec._mesh is None and rec._disk_path is not None,
                "current": rec.rev_id == self.current_id,
            }
            for rec in (self.revisions[rid] for rid in self.order)
        ]
