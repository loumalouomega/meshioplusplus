"""Per-cell material directions for shells (no Qt)."""

from __future__ import annotations

import numpy as np


def cell_normals(points, cells):
    """Unit normals of polygon cells from their first three nodes."""
    p = np.asarray(points, float)
    c = np.asarray(cells)
    n = np.cross(p[c[:, 1]] - p[c[:, 0]], p[c[:, 2]] - p[c[:, 0]])
    length = np.linalg.norm(n, axis=1, keepdims=True)
    return np.divide(n, length, out=np.zeros_like(n), where=length > 0)


def fibre_directions(points, cells, reference, angle_deg=0.0):
    """Unit fibre direction of every cell.

    ``reference`` is projected onto each cell's plane and rotated by
    ``angle_deg`` about the cell normal (right-hand rule). A cell whose normal
    is parallel to ``reference`` falls back to its first edge, and a degenerate
    cell gets a zero vector; both are counted in the returned ``fallback``."""
    p = np.asarray(points, float)
    c = np.asarray(cells)
    ref = np.asarray(reference, float)
    if ref.shape != (3,) or np.linalg.norm(ref) == 0:
        raise ValueError("the reference direction needs three numbers, not all zero")
    ref = ref / np.linalg.norm(ref)
    n = cell_normals(p, c)
    d = ref - (n @ ref)[:, None] * n
    edge = p[c[:, 1]] - p[c[:, 0]]
    edge = edge - np.sum(edge * n, axis=1, keepdims=True) * n
    length = np.linalg.norm(d, axis=1)
    fallback = length < 1e-9
    d[fallback] = edge[fallback]
    length = np.linalg.norm(d, axis=1, keepdims=True)
    d = np.divide(d, length, out=np.zeros_like(d), where=length > 0)
    t = np.radians(angle_deg)
    rotated = d * np.cos(t) + np.cross(n, d) * np.sin(t)
    return rotated, int(np.count_nonzero(fallback))
