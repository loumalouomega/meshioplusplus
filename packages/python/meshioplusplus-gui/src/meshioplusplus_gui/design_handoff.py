"""Design revision comparison, assignment correspondence and handoff manifest (18.2.5).

Nothing here imports Qt or VTK. Compares geometry revisions by part/region,
bounds, topology and sampled deviation; carries forward assignments through an
explicit correspondence table that flags splits, merges and ties as ambiguous
and blocks stale export until resolved; emits a preparation manifest linking
source checksum, units, parts, tolerances and warnings to the generated mesh.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

import numpy as np

from .interfaces import _extract_exterior_facets, _facet_region_map, _pts3
from .layers import _region_cell_indices
from .project import atomic_write_text, sha256_file


@dataclass
class CorrespondenceEntry:
    """Mapping from one old region/face assignment to new revision target(s)."""

    source_name: str
    status: str  # "matched_id", "matched_geom", "ambiguous", "missing", "resolved"
    targets: list[str]
    reason: str = ""
    chosen_targets: Optional[list[str]] = None
    change_kind: str = "unchanged"  # "unchanged", "moved", "split", "merged", "missing"
    approved: bool = True
    affected_mesh_sizes: list[str] = field(default_factory=list)
    affected_dimensions: list[str] = field(default_factory=list)
    affected_assignments: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return {
            "source_name": self.source_name,
            "status": self.status,
            "targets": list(self.targets),
            "reason": self.reason,
            "chosen_targets": (
                list(self.chosen_targets) if self.chosen_targets is not None else None
            ),
            "change_kind": self.change_kind,
            "approved": bool(self.approved),
            "affected_mesh_sizes": list(self.affected_mesh_sizes),
            "affected_dimensions": list(self.affected_dimensions),
            "affected_assignments": list(self.affected_assignments),
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> CorrespondenceEntry:
        chosen = data.get("chosen_targets")
        return cls(
            source_name=str(data["source_name"]),
            status=str(data["status"]),
            targets=list(data.get("targets") or ()),
            reason=str(data.get("reason", "")),
            chosen_targets=list(chosen) if chosen is not None else None,
            change_kind=str(data.get("change_kind", "unchanged")),
            approved=bool(data.get("approved", True)),
            affected_mesh_sizes=list(data.get("affected_mesh_sizes") or ()),
            affected_dimensions=list(data.get("affected_dimensions") or ()),
            affected_assignments=list(data.get("affected_assignments") or ()),
        )


@dataclass
class CorrespondenceTable:
    """Explicit correspondence table blocking stale export while ambiguous entries remain."""

    entries: dict[str, CorrespondenceEntry] = field(default_factory=dict)
    old_hash: Optional[str] = None
    new_hash: Optional[str] = None
    _undo_stack: list[tuple[str, dict[str, Any]]] = field(
        default_factory=list, repr=False
    )

    @property
    def ambiguous(self) -> list[CorrespondenceEntry]:
        return [e for e in self.entries.values() if e.status == "ambiguous"]

    @property
    def missing(self) -> list[CorrespondenceEntry]:
        return [e for e in self.entries.values() if e.status == "missing"]

    @property
    def pending_approvals(self) -> list[CorrespondenceEntry]:
        return [
            e
            for e in self.entries.values()
            if e.change_kind in ("split", "merged") and not e.approved
        ]

    @property
    def export_blocked(self) -> bool:
        return bool(self.ambiguous or self.missing or self.pending_approvals)

    def resolve(self, source_name: str, targets: list[str]) -> None:
        if source_name not in self.entries:
            raise KeyError(f"no correspondence entry {source_name!r}")
        entry = self.entries[source_name]
        self._undo_stack.append((source_name, entry.to_dict()))
        entry.chosen_targets = list(targets)
        entry.status = "resolved"
        entry.approved = True
        entry.reason = f"user selected {targets}"

    def approve(self, source_name: str, targets: Optional[list[str]] = None) -> None:
        """Individually approve a split/merged face mapping with undo support (20.2.2)."""
        if source_name not in self.entries:
            raise KeyError(f"no correspondence entry {source_name!r}")
        entry = self.entries[source_name]
        self._undo_stack.append((source_name, entry.to_dict()))
        if targets is not None:
            entry.chosen_targets = list(targets)
        entry.status = "resolved"
        entry.approved = True
        entry.reason = f"approved mapping to {entry.chosen_targets or entry.targets}"

    def undo(self) -> Optional[str]:
        """Restore the previous mapping for the last resolved/approved entry."""
        if not self._undo_stack:
            return None
        source_name, prev = self._undo_stack.pop()
        self.entries[source_name] = CorrespondenceEntry.from_dict(prev)
        return source_name

    def attach_impacts(
        self,
        *,
        mesh_sizes: Optional[dict[str, list[str]]] = None,
        dimensions: Optional[dict[str, list[str]]] = None,
        assignments: Optional[dict[str, list[str]]] = None,
    ) -> None:
        """Record affected mesh sizes, dimensions and assignments per face (20.2.2)."""
        for name, entry in self.entries.items():
            if mesh_sizes and name in mesh_sizes:
                entry.affected_mesh_sizes = list(mesh_sizes[name])
            if dimensions and name in dimensions:
                entry.affected_dimensions = list(dimensions[name])
            if assignments and name in assignments:
                entry.affected_assignments = list(assignments[name])

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": 1,
            "old_hash": self.old_hash,
            "new_hash": self.new_hash,
            "entries": {k: v.to_dict() for k, v in sorted(self.entries.items())},
        }

    def save_decisions(self, path: str | Path) -> dict[str, Any]:
        data = self.to_dict()
        atomic_write_text(Path(path), json.dumps(data, indent=2, sort_keys=True) + "\n")
        return data

    @classmethod
    def load_decisions(cls, path: str | Path) -> CorrespondenceTable:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        return cls(
            entries={
                k: CorrespondenceEntry.from_dict(v)
                for k, v in (data.get("entries") or {}).items()
            },
            old_hash=data.get("old_hash"),
            new_hash=data.get("new_hash"),
        )


def _region_bboxes(mesh) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    pts = np.asarray(mesh.points, dtype=float)
    if pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
    names = sorted(
        {r.name for r in (getattr(mesh, "regions", None) or [])}
        | set((getattr(mesh, "cell_sets", None) or {}).keys())
    )
    out: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for name in names:
        cells = _region_cell_indices(mesh, name)
        if len(cells) == 0:
            continue
        cset = set(int(c) for c in cells)
        used = set()
        offset = 0
        for b in mesh.cells:
            data = np.asarray(b.data)
            for li, row in enumerate(data):
                if (offset + li) in cset:
                    used.update(int(n) for n in row)
            offset += len(b)
        if used:
            p = pts[sorted(used)]
            out[name] = (p.min(axis=0), p.max(axis=0))
    return out


def compare_geometry_revisions(old_mesh, new_mesh) -> dict[str, Any]:
    """Compare two mesh/CAD revisions by regions, bounds, topology and deviation."""
    old_bb = _region_bboxes(old_mesh)
    new_bb = _region_bboxes(new_mesh)
    old_names, new_names = set(old_bb), set(new_bb)

    pts_old = np.asarray(old_mesh.points, dtype=float)
    pts_new = np.asarray(new_mesh.points, dtype=float)
    # Sampled one-sided Hausdorff deviation (new -> old)
    sample = pts_new[:: max(1, len(pts_new) // 200)] if len(pts_new) else pts_new
    if len(sample) and len(pts_old):
        dists = np.array(
            [float(np.linalg.norm(pts_old - p, axis=1).min()) for p in sample]
        )
        max_dev = float(dists.max())
        mean_dev = float(dists.mean())
    else:
        max_dev = mean_dev = 0.0

    modified = []
    for name in sorted(old_names & new_names):
        lo_a, hi_a = old_bb[name]
        lo_b, hi_b = new_bb[name]
        if not (
            np.allclose(lo_a, lo_b, atol=1e-6) and np.allclose(hi_a, hi_b, atol=1e-6)
        ):
            modified.append(name)

    return {
        "added_parts": sorted(new_names - old_names),
        "removed_parts": sorted(old_names - new_names),
        "modified_parts": modified,
        "max_sampled_deviation": max_dev,
        "mean_sampled_deviation": mean_dev,
        "old_cells": int(sum(len(b) for b in old_mesh.cells)),
        "new_cells": int(sum(len(b) for b in new_mesh.cells)),
    }


def _bbox_overlaps(
    a: tuple[np.ndarray, np.ndarray],
    b: tuple[np.ndarray, np.ndarray],
    tol: float = 1e-4,
) -> bool:
    return bool(np.all(a[0] <= b[1] + tol) and np.all(b[0] <= a[1] + tol))


def build_correspondence(
    old_mesh,
    new_mesh,
    assigned_regions: list[str],
    *,
    geom_tol: float = 1e-2,
    old_hash: Optional[str] = None,
    new_hash: Optional[str] = None,
) -> CorrespondenceTable:
    """Carry forward ``assigned_regions`` from ``old_mesh`` to ``new_mesh``.

    Prefers exact region name matches; when a region disappeared (e.g. split
    into two faces or replaced by identical holes), proposes geometrically
    overlapping candidates and marks multi-candidate splits/ties as
    ``ambiguous`` so stale export is blocked until the user decides.
    """
    old_bb = _region_bboxes(old_mesh)
    new_bb = _region_bboxes(new_mesh)
    table = CorrespondenceTable(old_hash=old_hash, new_hash=new_hash)

    for name in assigned_regions:
        if name in new_bb:
            moved = False
            if name in old_bb:
                lo_a, hi_a = old_bb[name]
                lo_b, hi_b = new_bb[name]
                moved = not (
                    np.allclose(lo_a, lo_b, atol=1e-6)
                    and np.allclose(hi_a, hi_b, atol=1e-6)
                )
            table.entries[name] = CorrespondenceEntry(
                source_name=name,
                status="matched_id",
                targets=[name],
                reason="exact region name match",
                change_kind="moved" if moved else "unchanged",
                approved=True,
            )
            continue
        if name not in old_bb:
            table.entries[name] = CorrespondenceEntry(
                source_name=name,
                status="missing",
                targets=[],
                reason="source region not present in old revision",
                change_kind="missing",
                approved=False,
            )
            continue
        src_box = old_bb[name]
        overlaps = [
            cand
            for cand, cbox in sorted(new_bb.items())
            if _bbox_overlaps(src_box, cbox, tol=geom_tol)
        ]
        if len(overlaps) == 1:
            table.entries[name] = CorrespondenceEntry(
                source_name=name,
                status="matched_geom",
                targets=overlaps,
                reason="unique geometric overlap match",
                change_kind="moved",
                approved=True,
            )
        elif len(overlaps) > 1:
            table.entries[name] = CorrespondenceEntry(
                source_name=name,
                status="ambiguous",
                targets=overlaps,
                reason=f"split or tie across {len(overlaps)} candidate regions: {overlaps}",
                change_kind="split",
                approved=False,
            )
        else:
            table.entries[name] = CorrespondenceEntry(
                source_name=name,
                status="missing",
                targets=[],
                reason="no geometric match found in new revision",
                change_kind="missing",
                approved=False,
            )
    return table


def _facet_triangles(mesh, facets) -> tuple[np.ndarray, np.ndarray]:
    """Fan-triangulate ``facets`` into ``(m, 3, 3)`` corners and, per triangle,
    the position of its facet in ``facets``."""
    pts = _pts3(mesh)
    tris, owner = [], []
    for k, f in enumerate(facets):
        nodes = f["nodes"]
        for i in range(1, len(nodes) - 1):
            tris.append(pts[[nodes[0], nodes[i], nodes[i + 1]]])
            owner.append(k)
    if not tris:
        return np.empty((0, 3, 3)), np.empty(0, dtype=np.int64)
    return np.asarray(tris), np.asarray(owner, dtype=np.int64)


def sample_bidirectional_deviation(
    old_mesh,
    new_mesh,
    *,
    tol: float = 1e-4,
) -> dict[str, Any]:
    """Sample old and new faces in both directions (20.2.1).

    Every face of one revision is sampled at its corners and its centroid and
    measured to the exact closest point of the other revision's triangulated
    faces; a face whose region name exists on both sides is compared with that
    region only, so a moved bore is found even when it now lies inside another
    face's footprint.  ``signed_deviation`` is positive on the side of the
    closest face's outward normal; a face is ``uncovered`` when a sample is
    farther than ``tol`` from the other side.  Accuracy is that of the sample
    set, so features between samples smaller than a face can be missed.
    """
    from .idealisation import closest_on_triangles

    def _side(src, dst, src_regions, dst_regions, src_mesh, dst_mesh):
        out = {
            "max_abs_deviation": 0.0,
            "mean_abs_deviation": 0.0,
            "uncovered_area": 0.0,
            "samples": [],
            "moved_face_pairs": [],
        }
        if not src:
            return out
        if not dst:
            out["uncovered_area"] = float(sum(f["area"] for f in src))
            return out
        tris, owner = _facet_triangles(dst_mesh, dst)
        by_region: dict[str, list[int]] = {}
        for t, k in enumerate(owner):
            for name in dst_regions.get(dst[k]["index"], []):
                by_region.setdefault(name, []).append(t)
        src_pts = _pts3(src_mesh)
        # Group the source faces by the destination triangles they compare with.
        groups: dict[Optional[str], list[int]] = {}
        for i, f in enumerate(src):
            names = src_regions.get(f["index"], [])
            key = next((n for n in names if n in by_region), None)
            groups.setdefault(key, []).append(i)
        abs_devs: list[float] = []
        results: dict[int, tuple] = {}
        for key, members in groups.items():
            cand = np.arange(len(tris)) if key is None else np.asarray(by_region[key])
            queries, slices = [], []
            for i in members:
                nodes = src[i]["nodes"]
                pts = np.vstack([src_pts[nodes], src[i]["centroid"]])
                slices.append((i, len(queries), len(queries) + len(pts)))
                queries.extend(pts)
            queries = np.asarray(queries)
            closest, dist = closest_on_triangles(queries, tris[cand])
            for i, a, b in slices:
                w = a + int(np.argmax(dist[a:b]))
                # The destination triangle the worst sample projects onto.
                _, d_each = _nearest_triangle(closest[w], tris[cand])
                t = int(cand[d_each])
                results[i] = (queries[w], closest[w], float(dist[w]), int(owner[t]))
        for i, f in enumerate(src):
            point, near, d_abs, k = results[i]
            normal = np.asarray(dst[k]["normal"], float)
            offset = point - near
            signed = float(np.dot(offset, normal))
            if abs(signed) < 1e-12 * max(1.0, d_abs):
                signed = d_abs
            abs_devs.append(d_abs)
            s_regs = src_regions.get(f["index"], [])
            d_regs = dst_regions.get(dst[k]["index"], [])
            src_name = s_regs[0] if s_regs else f"face:{f['index']}"
            dst_name = d_regs[0] if d_regs else f"face:{dst[k]['index']}"
            if d_abs > tol:
                out["uncovered_area"] += float(f["area"])
                out["moved_face_pairs"].append((src_name, dst_name, signed))
            out["samples"].append(
                {
                    "face_index": f["index"],
                    "parent_cell": f["cell_index"],
                    "region": src_name,
                    "closest_region": dst_name,
                    "point": tuple(float(v) for v in point),
                    "closest_point": tuple(float(v) for v in near),
                    "closest_face_index": dst[k]["index"],
                    "closest_parent_cell": dst[k]["cell_index"],
                    "signed_deviation": signed,
                    "abs_deviation": d_abs,
                    "uncovered": d_abs > tol,
                }
            )
        out["max_abs_deviation"] = float(max(abs_devs))
        out["mean_abs_deviation"] = float(np.mean(abs_devs))
        return out

    old_f = _extract_exterior_facets(old_mesh)
    new_f = _extract_exterior_facets(new_mesh)
    old_r = _facet_region_map(old_mesh, old_f)
    new_r = _facet_region_map(new_mesh, new_f)
    fwd = _side(old_f, new_f, old_r, new_r, old_mesh, new_mesh)
    bwd = _side(new_f, old_f, new_r, old_r, new_mesh, old_mesh)
    return {
        "tolerance": float(tol),
        "old_to_new": fwd,
        "new_to_old": bwd,
        "symmetric_max_deviation": max(
            fwd["max_abs_deviation"], bwd["max_abs_deviation"]
        ),
        "total_uncovered_area": fwd["uncovered_area"] + bwd["uncovered_area"],
    }


def _nearest_triangle(point, triangles) -> tuple[float, int]:
    """Distance to and index of the triangle nearest ``point``."""
    from .idealisation import closest_on_triangles

    lo, hi = triangles.min(axis=1), triangles.max(axis=1)
    box = np.linalg.norm(np.maximum(0.0, np.maximum(lo - point, point - hi)), axis=1)
    best, index = np.inf, 0
    for t in np.argsort(box, kind="stable"):
        if box[t] > best:
            break
        _, d = closest_on_triangles(point[None, :], triangles[t : t + 1])
        if d[0] < best:
            best, index = float(d[0]), int(t)
    return best, index


def deviation_rows(deviation: dict[str, Any]) -> list[dict[str, Any]]:
    """One row per pair of faces that moved, worst deviation first (20.2.1)."""
    rows: dict[tuple[str, str, str], dict[str, Any]] = {}
    for side, label in (("old_to_new", "old → new"), ("new_to_old", "new → old")):
        for s in deviation[side]["samples"]:
            if not s["uncovered"]:
                continue
            key = (label, s["region"], s["closest_region"])
            row = rows.setdefault(
                key,
                {
                    "direction": label,
                    "source": s["region"],
                    "target": s["closest_region"],
                    "max_signed_deviation": s["signed_deviation"],
                    "faces": 0,
                    "cells": [],
                    "target_cells": [],
                    "point": s["point"],
                    "closest_point": s["closest_point"],
                },
            )
            row["faces"] += 1
            row["cells"].append(s["parent_cell"])
            row["target_cells"].append(s["closest_parent_cell"])
            if abs(s["signed_deviation"]) > abs(row["max_signed_deviation"]):
                row["max_signed_deviation"] = s["signed_deviation"]
                row["point"] = s["point"]
                row["closest_point"] = s["closest_point"]
    return sorted(rows.values(), key=lambda r: -abs(r["max_signed_deviation"]))


def impacts_from_problem(problem, dimensions=(), sizes=None) -> dict[str, dict]:
    """The assignments, dimensions and mesh sizes attached to each region
    name (20.2.2), in the form :meth:`CorrespondenceTable.attach_impacts` takes.

    ``dimensions`` are measurement records with a ``name`` and, when they were
    placed on a region, a ``region``; ``sizes`` maps a region to size labels.
    """
    assignments: dict[str, list[str]] = {}
    if problem is not None:
        for c in problem.conditions:
            assignments.setdefault(c.region, []).append(f"{c.kind} {c.name}")
        for s in problem.sections:
            assignments.setdefault(s.region, []).append(f"material {s.material}")
    dims: dict[str, list[str]] = {}
    for d in dimensions or ():
        get = d.get if isinstance(d, dict) else lambda k, _d=d: getattr(_d, k, None)
        if get("region"):
            dims.setdefault(get("region"), []).append(str(get("name")))
    return {
        "assignments": assignments,
        "dimensions": dims,
        "mesh_sizes": dict(sizes or {}),
    }


def transfer_assignments(problem, table: CorrespondenceTable, new_mesh) -> dict:
    """Move the problem's conditions and sections onto the new revision's
    regions (20.2.2); refused while any mapping still needs a decision.

    A face split into several keeps one condition per target; a
    ``total_force`` load is shared by the targets' area so the resultant is
    unchanged.  Returns the previous condition and section lists, so the
    caller can restore them.
    """
    import copy

    if table.export_blocked:
        names = sorted(
            e.source_name
            for e in table.ambiguous + table.missing + table.pending_approvals
        )
        raise ValueError(f"approve or resolve these faces first: {names}")
    facets = _extract_exterior_facets(new_mesh)
    regions = _facet_region_map(new_mesh, facets)
    area: dict[str, float] = {}
    for f in facets:
        for name in regions.get(f["index"], []):
            area[name] = area.get(name, 0.0) + float(f["area"])
    previous = {
        "conditions": copy.deepcopy(problem.conditions),
        "sections": copy.deepcopy(problem.sections),
    }

    def _targets(region):
        entry = table.entries.get(region)
        if entry is None:
            return [region]
        return list(entry.chosen_targets or entry.targets)

    conditions = []
    for c in problem.conditions:
        targets = _targets(c.region)
        total = sum(area.get(t, 0.0) for t in targets)
        for t in targets:
            moved = copy.deepcopy(c)
            moved.region = t
            if len(targets) > 1:
                moved.name = f"{c.name}@{t}"
                if c.distribution == "total_force" and c.kind == "force":
                    share = area.get(t, 0.0) / total if total else 1.0 / len(targets)
                    moved.value = _scaled(c.value, share)
            conditions.append(moved)
    sections = []
    for sec in problem.sections:
        for t in _targets(sec.region):
            moved = copy.deepcopy(sec)
            moved.region = t
            sections.append(moved)
    problem.conditions[:] = conditions
    problem.sections[:] = sections
    return previous


def _scaled(value, share):
    if value is None:
        return None
    if isinstance(value, (list, tuple)):
        return [_scaled(v, share) for v in value]
    return float(value) * share


def export_preparation_manifest(
    path: str | Path,
    *,
    source_file: Optional[str | Path] = None,
    units: str = "m",
    parts: list[str] = (),
    meshing_settings: Optional[dict[str, Any]] = None,
    tolerances: Optional[dict[str, float]] = None,
    correspondence: Optional[CorrespondenceTable] = None,
    warnings: Optional[list[str]] = None,
) -> dict[str, Any]:
    """Write a preparation handoff manifest; refuses export if correspondence is blocked."""
    if correspondence is not None and correspondence.export_blocked:
        names = [
            e.source_name for e in correspondence.ambiguous + correspondence.missing
        ]
        raise ValueError(
            f"handoff export blocked by unresolved correspondence entries: {names}"
        )
    digest = (
        sha256_file(Path(source_file))
        if source_file is not None and Path(source_file).is_file()
        else None
    )
    manifest = {
        "schema_version": 1,
        "source_file": str(source_file) if source_file else None,
        "source_sha256": digest,
        "units": units,
        "parts": list(parts),
        "meshing_settings": dict(meshing_settings or {}),
        "tolerances": dict(tolerances or {}),
        "correspondence": (
            {
                k: {
                    "status": v.status,
                    "targets": v.chosen_targets or v.targets,
                }
                for k, v in correspondence.entries.items()
            }
            if correspondence is not None
            else {}
        ),
        "warnings": list(warnings or []),
    }
    atomic_write_text(Path(path), json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    return manifest
