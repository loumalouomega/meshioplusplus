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


def classify_fit(clearance_val: float, tol: float = 1e-6) -> str:
    """Classify separation as 'positive_clearance', 'touching', or 'penetration' (20.16.4)."""
    c = float(clearance_val)
    if c < -float(tol):
        return "penetration"
    if abs(c) <= float(tol):
        return "touching"
    return "positive_clearance"


def sweep_collision(
    eval_clearance,
    start: float,
    end: float,
    *,
    steps: int = 20,
    refine_tol: float = 1e-3,
):
    """Sweep motion parameter over ``[start, end]`` and bisect first collision interval (20.16.5)."""
    vals = np.linspace(float(start), float(end), max(2, int(steps)))
    prev_t = float(vals[0])
    prev_c = float(eval_clearance(prev_t))
    if prev_c < 0.0:
        return {
            "collided": True,
            "interval": (prev_t, prev_t),
            "stop_param": prev_t,
            "clearance": prev_c,
        }
    for t in vals[1:]:
        t = float(t)
        c = float(eval_clearance(t))
        if c < 0.0:
            lo, hi = prev_t, t
            while (hi - lo) > float(refine_tol):
                mid = 0.5 * (lo + hi)
                cm = float(eval_clearance(mid))
                if cm < 0.0:
                    hi, c = mid, cm
                else:
                    lo = mid
            return {
                "collided": True,
                "interval": (lo, hi),
                "stop_param": 0.5 * (lo + hi),
                "clearance": c,
            }
        prev_t, prev_c = t, c
    return {
        "collided": False,
        "interval": None,
        "stop_param": None,
        "clearance": prev_c,
    }


class ComponentTree:
    """Assembly definitions and independent occurrences with local transforms (20.16.1)."""

    def __init__(self) -> None:
        self.definitions: dict[str, np.ndarray] = {}
        self.occurrences: dict[str, dict[str, object]] = {}

    def add_definition(self, name: str, points) -> None:
        self.definitions[str(name)] = np.asarray(points, dtype=float).copy()

    def add_occurrence(
        self,
        occ_name: str,
        def_name: str,
        *,
        translation=(0.0, 0.0, 0.0),
        visible: bool = True,
        suppressed: bool = False,
    ) -> None:
        if def_name not in self.definitions:
            raise KeyError(def_name)
        self.occurrences[str(occ_name)] = {
            "definition": str(def_name),
            "translation": np.asarray(translation, dtype=float).copy(),
            "rotation": np.eye(3, dtype=float),
            "visible": bool(visible),
            "suppressed": bool(suppressed),
        }

    def move_occurrence(self, occ_name: str, translation, rotation_matrix=None) -> None:
        occ = self.occurrences[occ_name]
        occ["translation"] = np.asarray(translation, dtype=float).copy()
        if rotation_matrix is not None:
            occ["rotation"] = np.asarray(rotation_matrix, dtype=float).copy()

    def world_points(self, occ_name: str) -> np.ndarray:
        occ = self.occurrences[occ_name]
        base = self.definitions[occ["definition"]]
        return place(base, occ["rotation"], occ["translation"])
