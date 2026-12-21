"""Mesh quality review, acceptance profiles and protected local edits (18.3.4).

Nothing here imports Qt or VTK. Uses ``meshioplusplus.attach_quality``,
``check_quality`` and ``compute_fvm_quality`` to build histograms, explicit
inapplicable-value masks, sortable failure lists with original IDs and
neighbours, and before/after quality comparisons for local edits.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

import numpy as np

import meshioplusplus as mio

from .selections import _cell_adjacency, _original_cell_ids


@dataclass
class AcceptanceProfile:
    """Discipline-specific quality acceptance thresholds."""

    name: str
    discipline: str = "structural"
    min_scaled_jacobian: float = 0.05
    max_aspect_ratio: float = 20.0
    max_skewness: float = 0.85
    allow_inverted: bool = False

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "discipline": self.discipline,
            "min_scaled_jacobian": self.min_scaled_jacobian,
            "max_aspect_ratio": self.max_aspect_ratio,
            "max_skewness": self.max_skewness,
            "allow_inverted": self.allow_inverted,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> AcceptanceProfile:
        return cls(
            name=str(data["name"]),
            discipline=str(data.get("discipline", "custom")),
            min_scaled_jacobian=float(data.get("min_scaled_jacobian", 0.05)),
            max_aspect_ratio=float(data.get("max_aspect_ratio", 20.0)),
            max_skewness=float(data.get("max_skewness", 0.85)),
            allow_inverted=bool(data.get("allow_inverted", False)),
        )

    def save(self, path: str | Path) -> Path:
        out = Path(path)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(self.to_dict(), indent=2) + "\n", encoding="utf-8")
        return out

    @classmethod
    def load(cls, path: str | Path) -> AcceptanceProfile:
        return cls.from_dict(json.loads(Path(path).read_text(encoding="utf-8")))


BUILTIN_PROFILES: dict[str, AcceptanceProfile] = {
    "structural": AcceptanceProfile(
        name="structural",
        discipline="structural",
        min_scaled_jacobian=0.05,
        max_aspect_ratio=20.0,
        max_skewness=0.85,
    ),
    "cfd": AcceptanceProfile(
        name="cfd",
        discipline="cfd",
        min_scaled_jacobian=0.15,
        max_aspect_ratio=50.0,
        max_skewness=0.8,
    ),
}


@dataclass
class FailureItem:
    """One failing cell in a quality review."""

    cell_index: int
    original_id: int
    cell_type: str
    metric: str
    value: float
    threshold: float
    reason: str
    neighbours: list[int] = field(default_factory=list)


@dataclass
class MetricSummary:
    """Summary and histogram for one quality metric."""

    metric: str
    applicable_count: int
    inapplicable_count: int
    minimum: Optional[float]
    maximum: Optional[float]
    mean: Optional[float]
    bin_edges: list[float] = field(default_factory=list)
    bin_counts: list[int] = field(default_factory=list)
    bin_cells: list[list[int]] = field(default_factory=list)


@dataclass
class QualityReview:
    """Full quality review of a mesh against an :class:`AcceptanceProfile`."""

    profile: AcceptanceProfile
    total_cells: int
    metrics: dict[str, MetricSummary]
    failures: list[FailureItem]
    overlay_mesh: Any = field(default=None, repr=False)
    fvm_summary: Optional[dict[str, Any]] = None

    @property
    def passed(self) -> bool:
        return len(self.failures) == 0

    def sorted_failures(
        self, by: str = "value", reverse: bool = False
    ) -> list[FailureItem]:
        if by == "original_id":
            return sorted(self.failures, key=lambda f: f.original_id, reverse=reverse)
        if by == "cell_type":
            return sorted(self.failures, key=lambda f: f.cell_type, reverse=reverse)
        return sorted(self.failures, key=lambda f: f.value, reverse=reverse)


def _cell_types_flat(mesh) -> list[str]:
    out: list[str] = []
    for b in mesh.cells:
        out.extend([b.type] * len(b))
    return out


def _signed_tet_volumes(mesh) -> np.ndarray:
    """Signed volume per cell for tetrahedra; NaN for non-tetrahedral cells."""
    pts = np.asarray(mesh.points, dtype=float)
    if pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
    n_cells = sum(len(b) for b in mesh.cells)
    vols = np.full(n_cells, np.nan, dtype=float)
    offset = 0
    for b in mesh.cells:
        if b.type.startswith("tetra") and len(b):
            data = np.asarray(b.data, dtype=np.int64)
            v0, v1, v2, v3 = (
                pts[data[:, 0]],
                pts[data[:, 1]],
                pts[data[:, 2]],
                pts[data[:, 3]],
            )
            vols[offset : offset + len(b)] = (
                np.einsum("ij,ij->i", v1 - v0, np.cross(v2 - v0, v3 - v0)) / 6.0
            )
        offset += len(b)
    return vols


def _histogram(metric: str, values: np.ndarray, bins: int = 10) -> MetricSummary:
    finite_mask = np.isfinite(values)
    applicable = int(np.sum(finite_mask))
    inapplicable = int(len(values) - applicable)
    if applicable == 0:
        return MetricSummary(
            metric=metric,
            applicable_count=0,
            inapplicable_count=inapplicable,
            minimum=None,
            maximum=None,
            mean=None,
        )
    valid_vals = values[finite_mask]
    lo, hi = float(valid_vals.min()), float(valid_vals.max())
    if lo == hi:
        edges = np.linspace(lo - 0.5, hi + 0.5, bins + 1)
    else:
        edges = np.linspace(lo, hi, bins + 1)
    counts, _ = np.histogram(valid_vals, bins=edges)
    bin_cells: list[list[int]] = [[] for _ in range(bins)]
    for idx in np.flatnonzero(finite_mask):
        v = float(values[idx])
        b = int(np.searchsorted(edges, v, side="right") - 1)
        b = max(0, min(bins - 1, b))
        bin_cells[b].append(int(idx))
    return MetricSummary(
        metric=metric,
        applicable_count=applicable,
        inapplicable_count=inapplicable,
        minimum=lo,
        maximum=hi,
        mean=float(valid_vals.mean()),
        bin_edges=[float(e) for e in edges],
        bin_counts=[int(c) for c in counts],
        bin_cells=bin_cells,
    )


def review_quality(
    mesh,
    profile: Optional[AcceptanceProfile | str] = None,
    *,
    bins: int = 10,
    include_fvm: bool = False,
) -> QualityReview:
    """Attach quality metrics, compute histograms, and list failing cells."""
    if profile is None:
        prof = BUILTIN_PROFILES["structural"]
    elif isinstance(profile, str):
        prof = BUILTIN_PROFILES[profile]
    else:
        prof = profile

    n_cells = sum(len(b) for b in mesh.cells)
    overlay = mio.attach_quality(mesh)
    orig_ids = _original_cell_ids(mesh)
    cell_types = _cell_types_flat(mesh)
    adj = _cell_adjacency(mesh)

    metrics: dict[str, MetricSummary] = {}
    metric_arrays: dict[str, np.ndarray] = {}
    for key, blocks in overlay.cell_data.items():
        if key.startswith("quality:") and len(blocks) == len(overlay.cells):
            arr = np.concatenate(
                [np.asarray(b, dtype=float).reshape(-1) for b in blocks]
            )
            short = key.split(":", 1)[1]
            metric_arrays[short] = arr
            metrics[short] = _histogram(short, arr, bins=bins)

    # Always include signed tet volume so inverted tetrahedra are caught unambiguously
    # even in mixed meshes containing shells.
    tet_vols = _signed_tet_volumes(mesh)
    if np.any(np.isfinite(tet_vols)):
        metric_arrays["signed_tet_volume"] = tet_vols
        metrics["signed_tet_volume"] = _histogram(
            "signed_tet_volume", tet_vols, bins=bins
        )

    failures: list[FailureItem] = []
    sj = metric_arrays.get("scaled_jacobian")
    ar = metric_arrays.get("aspect_ratio")
    sk = metric_arrays.get("skewness")

    for i in range(n_cells):
        oid = int(orig_ids[i]) if i < len(orig_ids) else i
        ctype = cell_types[i]
        nbrs = sorted(adj.get(i, ()))
        if np.isfinite(tet_vols[i]) and tet_vols[i] <= 0.0 and not prof.allow_inverted:
            failures.append(
                FailureItem(
                    cell_index=i,
                    original_id=oid,
                    cell_type=ctype,
                    metric="signed_tet_volume",
                    value=float(tet_vols[i]),
                    threshold=0.0,
                    reason="inverted tetrahedron (non-positive volume)",
                    neighbours=nbrs,
                )
            )
        if sj is not None and np.isfinite(sj[i]) and sj[i] < prof.min_scaled_jacobian:
            failures.append(
                FailureItem(
                    cell_index=i,
                    original_id=oid,
                    cell_type=ctype,
                    metric="scaled_jacobian",
                    value=float(sj[i]),
                    threshold=prof.min_scaled_jacobian,
                    reason=f"scaled_jacobian {sj[i]:.4g} < {prof.min_scaled_jacobian:g}",
                    neighbours=nbrs,
                )
            )
        if ar is not None and np.isfinite(ar[i]) and ar[i] > prof.max_aspect_ratio:
            failures.append(
                FailureItem(
                    cell_index=i,
                    original_id=oid,
                    cell_type=ctype,
                    metric="aspect_ratio",
                    value=float(ar[i]),
                    threshold=prof.max_aspect_ratio,
                    reason=f"aspect_ratio {ar[i]:.4g} > {prof.max_aspect_ratio:g}",
                    neighbours=nbrs,
                )
            )
        if sk is not None and np.isfinite(sk[i]) and sk[i] > prof.max_skewness:
            failures.append(
                FailureItem(
                    cell_index=i,
                    original_id=oid,
                    cell_type=ctype,
                    metric="skewness",
                    value=float(sk[i]),
                    threshold=prof.max_skewness,
                    reason=f"skewness {sk[i]:.4g} > {prof.max_skewness:g}",
                    neighbours=nbrs,
                )
            )

    fvm_summary = None
    if include_fvm and any(b.dim == 3 for b in mesh.cells):
        try:
            fvm = mio.compute_fvm_quality(mesh)
            fvm_summary = fvm if isinstance(fvm, dict) else {"report": repr(fvm)}
        except Exception:
            fvm_summary = None

    return QualityReview(
        profile=prof,
        total_cells=n_cells,
        metrics=metrics,
        failures=failures,
        overlay_mesh=overlay,
        fvm_summary=fvm_summary,
    )


def clone_mesh(mesh, points=None):
    """Deep-copy a Mesh, optionally replacing ``points``, without mutating source metadata."""
    pts = (
        np.array(mesh.points, copy=True)
        if points is None
        else np.array(points, copy=True)
    )
    field_data = {
        k: np.array(v, copy=True)
        for k, v in (getattr(mesh, "field_data", None) or {}).items()
    }
    return mio.Mesh(
        pts,
        [(b.type, np.array(b.data, copy=True)) for b in mesh.cells],
        point_data={k: np.array(v, copy=True) for k, v in mesh.point_data.items()},
        cell_data={
            k: [np.array(a, copy=True) for a in v] for k, v in mesh.cell_data.items()
        },
        cell_sets={
            k: [np.array(a, copy=True) for a in v]
            for k, v in (getattr(mesh, "cell_sets", None) or {}).items()
        },
        field_data=field_data,
        regions=list(getattr(mesh, "regions", None) or []),
    )


def _clone_mesh(mesh):
    return clone_mesh(mesh)


def repair_inverted_cells(mesh, *, locked_nodes=()):
    """Fix inverted tetrahedra by swapping two vertices without moving any node
    or losing any region, cell_set or data array."""
    out = _clone_mesh(mesh)
    pts = np.asarray(out.points, dtype=float)
    if pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
    fixed = 0
    for block in out.cells:
        if block.type.startswith("tetra") and len(block):
            data = np.asarray(block.data)
            v0, v1, v2, v3 = (
                pts[data[:, 0]],
                pts[data[:, 1]],
                pts[data[:, 2]],
                pts[data[:, 3]],
            )
            vols = np.einsum("ij,ij->i", v1 - v0, np.cross(v2 - v0, v3 - v0)) / 6.0
            inv = np.flatnonzero(vols < 0.0)
            if len(inv):
                data[inv, 1], data[inv, 2] = (
                    data[inv, 2].copy(),
                    data[inv, 1].copy(),
                )
                fixed += int(len(inv))
    return out, fixed


def move_node_protected(mesh, node_index: int, new_position, *, locked_nodes=()):
    """Move ``node_index`` to ``new_position`` unless it is in ``locked_nodes``."""
    idx = int(node_index)
    if idx in {int(n) for n in locked_nodes}:
        raise ValueError(f"node {idx} is locked and cannot be moved")
    out = _clone_mesh(mesh)
    if not 0 <= idx < len(out.points):
        raise IndexError(f"node {idx} out of range")
    pos = np.asarray(new_position, dtype=float).reshape(-1)
    out.points[idx, : len(pos)] = pos
    return out


def preview_local_edit(
    mesh,
    edit: str,
    *,
    locked_nodes=(),
    profile: Optional[AcceptanceProfile | str] = None,
    **kwargs,
) -> dict[str, Any]:
    """Preview a local mesh edit and compare before/after quality without mutating."""
    before = review_quality(mesh, profile=profile)
    locked = {int(n) for n in locked_nodes}
    if edit == "fix_inverted":
        edited, count = repair_inverted_cells(mesh, locked_nodes=locked)
        info = {"fixed_cells": count}
    elif edit == "move_node":
        edited = move_node_protected(
            mesh, kwargs["node_index"], kwargs["new_position"], locked_nodes=locked
        )
        info = {"moved_node": int(kwargs["node_index"])}
    elif edit == "smooth":
        edited = mio.smooth(mesh, **{k: v for k, v in kwargs.items()})
        if locked:
            for nid in locked:
                if 0 <= nid < len(edited.points) and nid < len(mesh.points):
                    edited.points[nid] = mesh.points[nid]
        info = {"locked_preserved": len(locked)}
    elif edit == "merge_tolerance":
        edited = mio.clean(mesh, weld=True, **{k: v for k, v in kwargs.items()})
        info = {}
    else:
        raise ValueError(f"unknown local edit {edit!r}")

    after = review_quality(edited, profile=profile)
    locked_moved = 0
    if locked and len(edited.points) == len(mesh.points):
        for nid in locked:
            if not np.allclose(edited.points[nid], mesh.points[nid]):
                locked_moved += 1
    before_regs = {r.name for r in (getattr(mesh, "regions", None) or [])} | set(
        (getattr(mesh, "cell_sets", None) or {}).keys()
    )
    after_regs = {r.name for r in (getattr(edited, "regions", None) or [])} | set(
        (getattr(edited, "cell_sets", None) or {}).keys()
    )
    return {
        "mesh": edited,
        "before_failures": len(before.failures),
        "after_failures": len(after.failures),
        "before_review": before,
        "after_review": after,
        "locked_nodes_moved": locked_moved,
        "lost_regions": sorted(before_regs - after_regs),
        "info": info,
    }
