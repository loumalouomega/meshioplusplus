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
