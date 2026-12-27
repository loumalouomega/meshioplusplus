"""Acceptance matrices, failure clusters and bounded adaptation (roadmap 20.23).
No Qt."""

from __future__ import annotations

import numpy as np

import meshioplusplus as mio

from .acceptance import Criterion, check, cluster_failed_cells
from .patch_repair import Patch, seed_patch


def metrics_of(mesh) -> dict:
    """Per-cell quality arrays by metric name."""
    overlay = mio.attach_quality(mesh)
    out = {}
    for key, blocks in overlay.cell_data.items():
        if key.startswith("quality:") and len(blocks) == len(overlay.cells):
            out[key.split(":", 1)[1]] = np.concatenate(
                [np.asarray(b, float).reshape(-1) for b in blocks]
            )
    return out


def _families(mesh):
    return np.concatenate([np.full(len(b), b.type) for b in mesh.cells])


def _regions(mesh):
    out = {}
    offsets = np.cumsum([0] + [len(b) for b in mesh.cells])
    for name, blocks in (mesh.cell_sets or {}).items():
        ids = [
            np.asarray(b, int).reshape(-1) + offsets[k]
            for k, b in enumerate(blocks)
            if b is not None
        ]
        out[name] = np.concatenate(ids) if ids else np.zeros(0, int)
    return out


def pass_table(mesh, profiles) -> list:
    """One row per profile, family or region, and metric. A metric that no
    cell of the group can report is ``missing``, never ``pass``."""
    values = metrics_of(mesh)
    groups = {
        f"family {f}": np.flatnonzero(_families(mesh) == f)
        for f in np.unique(_families(mesh))
    }
    groups.update({f"region {k}": v for k, v in _regions(mesh).items()})
    rows = []
    for profile, criteria in profiles.items():
        for criterion in criteria:
            data = values.get(criterion.metric)
            for group, ids in groups.items():
                if data is None or not len(ids) or not np.isfinite(data[ids]).any():
                    status, count = "missing", 0
                else:
                    bad = criterion.violations(data[ids])
                    count = len(bad)
                    status = (
                        "pass" if count <= criterion.max_fraction * len(ids) else "fail"
                    )
                rows.append(
                    dict(
                        profile=profile,
                        group=group,
                        metric=criterion.metric,
                        status=status,
                        failed=count,
                        cells=len(ids),
                    )
                )
    return rows


def adjacency(mesh) -> dict:
    """Cells sharing a face (volume) or an edge (surface)."""
    from .layer_inspect import _FACES

    top = max(b.dim for b in mesh.cells)
    owners: dict = {}
    offset = 0
    for block in mesh.cells:
        if block.dim == top:
            data = np.asarray(block.data)
            if top == 3:
                faces = _FACES[block.type]
            else:
                n = data.shape[1]
                faces = [(i, (i + 1) % n) for i in range(n)]
            for face in faces:
                for k, row in enumerate(data[:, list(face)]):
                    owners.setdefault(tuple(sorted(int(v) for v in row)), []).append(
                        offset + k
                    )
        offset += len(block)
    out: dict = {}
    for cells in owners.values():
        for a in cells:
            out.setdefault(a, set()).update(c for c in cells if c != a)
    return out


def failures(mesh, criteria) -> list:
    report, _ = check(criteria, metrics_of(mesh))
    return sorted({i for r in report if not r["passed"] for i in r["cells"]})


def clusters(mesh, criteria) -> list:
    """Connected failing cells, worst first, with a shape class: ``outlier``,
    ``band`` (long and thin), ``interface`` (on a region boundary) or
    ``patch``."""
    values = metrics_of(mesh)
    failed = failures(mesh, criteria)
    near = adjacency(mesh)
    found = cluster_failed_cells(failed, near)
    nodes = [row for b in mesh.cells for row in np.asarray(b.data)]
    pts = np.asarray(mesh.points, float)
    membership: dict = {}
    for name, ids in _regions(mesh).items():
        for i in ids.tolist():
            membership.setdefault(i, set()).add(name)
    for c in found:
        ids = c["cells"]
        severity = 0.0
        for crit in criteria:
            data = values.get(crit.metric)
            if data is None:
                continue
            bad = ids and [i for i in ids if i in set(crit.violations(data).tolist())]
            if bad:
                gap = np.abs(data[bad] - crit.limit).max() / max(abs(crit.limit), 1e-12)
                severity = max(severity, float(gap))
        c["severity"] = severity
        c["centre"] = pts[np.concatenate([nodes[i] for i in ids])].mean(axis=0).tolist()
        if c["size"] > 1:
            span = np.sort(np.ptp(pts[np.concatenate([nodes[i] for i in ids])], axis=0))
            touching = [
                i
                for i in ids
                if any(membership.get(i) != membership.get(j) for j in near.get(i, ()))
            ]
            if membership and len(touching) * 2 > len(ids):
                c["kind"] = "interface"
            elif span[-2] > 0 and span[-1] > 4 * span[-2]:
                c["kind"] = "band"
    return sorted(found, key=lambda c: (-c["severity"], -c["size"], c["cells"][0]))


def brush(mesh, metric: str, low: float, high: float) -> dict:
    """Cells with ``low <= metric < high`` and their connected parts; the
    record repeats the selection exactly."""
    values = metrics_of(mesh)[metric]
    ids = np.flatnonzero((values >= low) & (values < high)).tolist()
    return dict(
        metric=metric,
        expression=f"{low!r} <= quality:{metric} < {high!r}",
        cells=ids,
        components=[c["cells"] for c in cluster_failed_cells(ids, adjacency(mesh))],
    )


def _protected_shapes(mesh, protected):
    nodes = [row for b in mesh.cells for row in np.asarray(b.data)]
    pts = np.asarray(mesh.points, float)
    return {
        frozenset(map(tuple, np.round(pts[nodes[i]], 9).tolist())) for i in protected
    }


def _intact(mesh, shapes) -> bool:
    pts = np.round(np.asarray(mesh.points, float), 9)
    present = {
        frozenset(map(tuple, pts[row].tolist()))
        for b in mesh.cells
        for row in np.asarray(b.data)
    }
    return shapes <= present


def adapt(
    mesh,
    criteria,
    cells,
    *,
    operation: str = "refine",
    protected=(),
    cell_budget: int = 100000,
    max_iterations: int = 3,
) -> dict:
    """Repeat ``refine``, ``coarsen`` (surfaces) or ``smooth`` on a cluster,
    checking each candidate. Stops on success, stagnation, the budget, the
    iteration limit or a change to a protected cell; returns the best
    admissible revision with its failures."""
    if operation not in ("refine", "coarsen", "smooth"):
        raise ValueError("operation is refine, coarsen or smooth")
    shapes = _protected_shapes(mesh, protected)
    pts = np.asarray(mesh.points, float)
    nodes = [row for b in mesh.cells for row in np.asarray(b.data)]
    lo = np.min([pts[nodes[i]].min(axis=0) for i in cells], axis=0)
    hi = np.max([pts[nodes[i]].max(axis=0) for i in cells], axis=0)

    def inside(current):
        """Failing cells of this candidate within the cluster's box."""
        p = np.asarray(current.points, float)
        rows = [row for b in current.cells for row in np.asarray(b.data)]
        return [
            i
            for i in failures(current, criteria)
            if np.all(p[rows[i]].mean(axis=0) >= lo - 1e-9)
            and np.all(p[rows[i]].mean(axis=0) <= hi + 1e-9)
        ]

    best = mesh
    best_score = (len(inside(mesh)), len(failures(mesh, criteria)))
    history = [dict(iteration=0, failing=best_score[0], total=best_score[1])]
    current, target, stop = mesh, list(cells), "iterations"
    for k in range(1, max_iterations + 1):
        if not target:
            stop = "accepted"
            break
        try:
            if operation == "refine":
                candidate = mio.refine(current, cells=sorted(target))
            elif operation == "smooth":
                # one ring out, so that the distorted node is free to move
                ring = seed_patch(current, target, rings=1)
                patch = Patch(current, sorted(set(ring) - set(protected)))
                patch.smooth()
                candidate = patch.result(patch.transfers()["unsupported"])
            else:
                candidate = mio.coarsen(current, ratio=0.7)
        except Exception as exc:  # a refused operation ends the cycle
            stop = f"refused: {exc}"
            break
        count = sum(len(b) for b in candidate.cells)
        if count > cell_budget:
            stop = "budget"
            history.append(dict(iteration=k, cells=count, rejected="over budget"))
            break
        if not _intact(candidate, shapes):
            stop = "protected region changed"
            history.append(dict(iteration=k, rejected=stop))
            break
        local = inside(candidate)
        score = (len(local), len(failures(candidate, criteria)))
        history.append(dict(iteration=k, failing=score[0], total=score[1], cells=count))
        # Refinement multiplies failing cells, so compare the failing share.
        if score >= best_score:
            stop = "stagnated"
            break
        best, best_score = candidate, score
        current, target = candidate, local
    else:
        if not target:
            stop = "accepted"
    return dict(
        mesh=best,
        stop=stop,
        history=history,
        failing=failures(best, criteria),
        accepted=not inside(best),
    )


__all__ = [
    "Criterion",
    "adapt",
    "adjacency",
    "brush",
    "clusters",
    "failures",
    "metrics_of",
    "pass_table",
]
