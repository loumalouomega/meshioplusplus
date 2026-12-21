"""Thin-wall detection, midsurface offsets and small-feature screening."""

from __future__ import annotations

import numpy as np


def thickness_ratio(thickness, span):
    return float(thickness / span)


def is_thin(thickness, span, ratio=0.1):
    """Candidate for shell idealisation when thickness is under ``ratio`` of
    the smallest in-plane span."""
    return thickness_ratio(thickness, span) < ratio


def midsurface(top, bottom):
    """Midsurface points and per-point thickness of two matched faces."""
    t, b = np.asarray(top, float), np.asarray(bottom, float)
    if t.shape != b.shape:
        raise ValueError("faces need matching points")
    return (t + b) / 2, np.linalg.norm(t - b, axis=1)


def small_features(diameters, min_size):
    """Indices of holes or fillets below a size that the mesh would resolve
    only by over-refining."""
    return [i for i, d in enumerate(diameters) if d < min_size]


def gaps(vertices, tol):
    """Vertex pairs closer than ``tol`` but not coincident: unsewn seams."""
    v = np.asarray(vertices, float)
    out = []
    for i in range(len(v)):
        d = np.linalg.norm(v[i + 1 :] - v[i], axis=1)
        for j in np.flatnonzero((d > 0) & (d <= tol)):
            out.append((i, i + 1 + int(j), float(d[j])))
    return out


def sew(vertices, tol):
    """Map each vertex to the lowest index within ``tol`` (stable)."""
    v = np.asarray(vertices, float)
    rep = np.arange(len(v))
    for i in range(len(v)):
        if rep[i] != i:
            continue
        near = np.flatnonzero(np.linalg.norm(v - v[i], axis=1) <= tol)
        rep[near[near > i]] = i
    return rep


def closest_on_triangles(points, triangles):
    """Closest point of a triangle set to every query point.

    ``points`` is ``(n, 3)`` and ``triangles`` ``(m, 3, 3)`` corner
    coordinates. Returns ``(closest, distance)``: the ``(n, 3)`` nearest
    surface points and their distances. Uses the standard region test
    (vertex, edge or face interior) for each triangle and keeps the best, so
    the answer is exact, unlike pairing with the nearest node."""
    p = np.asarray(points, float).reshape(-1, 3)
    tri = np.asarray(triangles, float).reshape(-1, 3, 3)
    if not len(tri):
        raise ValueError("give at least one triangle")
    a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
    ab, ac = b - a, c - a
    d1 = np.einsum("ij,ij->i", ab, ab)
    d2 = np.einsum("ij,ij->i", ab, ac)
    d3 = np.einsum("ij,ij->i", ac, ac)
    det = d1 * d3 - d2 * d2
    best = np.empty((len(p), 3))
    dist = np.empty(len(p))
    for k, q in enumerate(p):
        ap = q - a
        e1 = np.einsum("ij,ij->i", ap, ab)
        e2 = np.einsum("ij,ij->i", ap, ac)
        with np.errstate(divide="ignore", invalid="ignore"):
            s = (d3 * e1 - d2 * e2) / det
            t = (d1 * e2 - d2 * e1) / det
        inside = (s >= 0) & (t >= 0) & (s + t <= 1) & (det > 0)
        cand = np.where(inside[:, None], a + s[:, None] * ab + t[:, None] * ac, 0.0)
        # Outside the interior the closest point lies on an edge.
        for i in np.flatnonzero(~inside):
            cand[i] = _closest_on_edges(q, a[i], b[i], c[i])
        gap = np.linalg.norm(cand - q, axis=1)
        j = int(np.argmin(gap))
        best[k], dist[k] = cand[j], gap[j]
    return best, dist


def _closest_on_edges(q, a, b, c):
    out, gap = None, np.inf
    for u, v in ((a, b), (b, c), (c, a)):
        d = v - u
        length2 = float(d @ d)
        w = 0.0 if length2 == 0 else float(np.clip((q - u) @ d / length2, 0.0, 1.0))
        x = u + w * d
        g = float(np.linalg.norm(q - x))
        if g < gap:
            out, gap = x, g
    return out


def inventory_candidates(features, target_size, *, keep_rules=None):
    """Inventory small features relative to ``target_size`` and apply keep rules (20.15.1, 20.15.2).

    Each entry in ``features`` is a dict with ``name``, ``kind`` (e.g.
    ``'hole'``, ``'short_edge'``, ``'sliver'``), ``size``, and optional ``tags``.
    ``keep_rules`` maps tag name -> protection reason string.
    """
    rules = dict(keep_rules or {})
    candidates = []
    protected = []
    groups: dict[tuple[str, float], list[str]] = {}
    for feat in features:
        if float(feat["size"]) >= float(target_size):
            continue
        tags = set(feat.get("tags") or ())
        reason = next((rules[t] for t in sorted(tags) if t in rules), None)
        entry = {
            "name": str(feat["name"]),
            "kind": str(feat["kind"]),
            "size": float(feat["size"]),
            "protected": reason is not None,
            "reason": reason,
        }
        if reason is not None:
            protected.append(entry)
        else:
            candidates.append(entry)
            gkey = (entry["kind"], round(entry["size"], 6))
            groups.setdefault(gkey, []).append(entry["name"])
    return {
        "target_size": float(target_size),
        "candidates": candidates,
        "protected": protected,
        "groups": [
            {"kind": k[0], "size": k[1], "names": v} for k, v in sorted(groups.items())
        ],
    }


def compare_geometry_metrics(before, after, *, tolerances=None):
    """Compare volume, wetted area, centroid and min clearance before/after idealisation (20.15.5)."""
    tols = dict(tolerances or {})
    deltas = {}
    violations = []
    for key in ("volume", "wetted_area", "min_clearance"):
        if key in before and key in after:
            a, b = float(before[key]), float(after[key])
            abs_d = abs(b - a)
            rel_d = abs_d / abs(a) if a != 0.0 else abs_d
            deltas[key] = {
                "before": a,
                "after": b,
                "abs_delta": abs_d,
                "rel_delta": rel_d,
            }
            if key in tols and abs_d > float(tols[key]):
                violations.append(key)
    if "centroid" in before and "centroid" in after:
        ca = np.asarray(before["centroid"], dtype=float)
        cb = np.asarray(after["centroid"], dtype=float)
        shift = float(np.linalg.norm(cb - ca))
        deltas["centroid_shift"] = shift
        if "centroid" in tols and shift > float(tols["centroid"]):
            violations.append("centroid")
    return {"deltas": deltas, "violations": violations, "ok": not violations}
