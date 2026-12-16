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
