"""Circular holes from the free edges of surface meshes (roadmap 20.28.1,
20.25.4).  No Qt."""

from __future__ import annotations

import numpy as np

from .repair_history import boundary_loops


def circular_holes(points, cells, *, tolerance: float = 0.05) -> list:
    """Boundary loops that are circles: centre, axis and diameter.  ``cells``
    are the surface cells; the outer rim of a plate is rejected unless it is
    itself circular."""
    pts = np.asarray(points, float)
    pts = np.pad(pts, ((0, 0), (0, 3 - pts.shape[1])))
    out = []
    for loop in boundary_loops(cells):
        if len(loop) < 8:
            continue
        ring = pts[loop]
        centre = ring.mean(axis=0)
        _, _, vt = np.linalg.svd(ring - centre)
        axis = vt[-1]
        radii = np.linalg.norm(ring - centre, axis=1)
        flat = np.abs((ring - centre) @ axis).max()
        if radii.std() > tolerance * radii.mean() or flat > tolerance * radii.mean():
            continue
        out.append(
            dict(
                name=f"hole_{len(out) + 1}",
                center=centre.tolist(),
                axis=axis.tolist(),
                diameter=float(2 * radii.mean()),
                nodes=[int(i) for i in loop],
            )
        )
    return out


def edge_frames(points, cells, direction_node_pairs, normals) -> np.ndarray:
    """Frames whose first axis follows a reference edge, projected on each
    cell (surface tangent); ``direction_node_pairs`` is the edge ``(a, b)``."""
    pts = np.asarray(points, float)
    a, b = direction_node_pairs
    edge = pts[b] - pts[a]
    n = np.asarray(normals, float)
    t = edge - (n @ edge)[:, None] * n
    length = np.linalg.norm(t, axis=1)
    out = np.full((len(n), 3), np.nan)
    ok = length > 1e-9 * np.linalg.norm(edge)
    out[ok] = t[ok] / length[ok, None]
    return out
