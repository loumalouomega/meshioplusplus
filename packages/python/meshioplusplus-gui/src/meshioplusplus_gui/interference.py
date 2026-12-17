"""Assembly placement and interference between boxes and meshes (no Qt)."""

from __future__ import annotations

import numpy as np


def rotation(axis, degrees):
    a = np.asarray(axis, float)
    a = a / np.linalg.norm(a)
    t = np.radians(degrees)
    K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + np.sin(t) * K + (1 - np.cos(t)) * K @ K


def place(points, rotation_matrix=None, translation=(0, 0, 0)):
    """Rigid placement of a part; returns new points (input untouched)."""
    p = np.asarray(points, float)
    R = np.eye(3) if rotation_matrix is None else rotation_matrix
    return p @ R.T + np.asarray(translation, float)


def aabb(points):
    p = np.asarray(points, float)
    return p.min(0), p.max(0)


def overlap(a, b):
    """Overlap extents of two boxes ``(lo, hi)`` (negative: a gap)."""
    return np.minimum(a[1], b[1]) - np.maximum(a[0], b[0])


def clearance(a, b):
    """Signed separation of two boxes: negative means they overlap, and the
    magnitude is the smallest axis penetration."""
    o = overlap(a, b)
    if np.all(o > 0):
        return -float(o.min())
    return float(np.linalg.norm(np.maximum(-o, 0)))


def pairs(parts, tolerance=0.0):
    """Interfering part pairs with their penetration, by bounding box.
    ``parts``: name -> points. Deterministic order."""
    boxes = {k: aabb(v) for k, v in parts.items()}
    names = sorted(boxes)
    out = []
    for i, a in enumerate(names):
        for b in names[i + 1 :]:
            c = clearance(boxes[a], boxes[b])
            if c < -tolerance:
                out.append((a, b, -c))
    return out


def point_in_convex(points, hull_planes):
    """Points inside a convex region ``[(normal, offset)]`` (n.x <= d)."""
    p = np.asarray(points, float)
    return np.all([p @ np.asarray(n) <= d for n, d in hull_planes], axis=0)


def box_planes(box):
    lo, hi = box
    planes = []
    for k in range(3):
        n = np.zeros(3)
        n[k] = 1
        planes += [(n, hi[k]), (-n, -lo[k])]
    return planes


def penetrating_points(points, box):
    """Points of one part inside another part's bounding box, by index."""
    return np.flatnonzero(point_in_convex(points, box_planes(box)))
