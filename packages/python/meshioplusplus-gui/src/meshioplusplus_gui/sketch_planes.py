"""Sketch planes and 2-D/3-D transforms (no Qt)."""

from __future__ import annotations

import numpy as np


class Plane:
    """Origin plus orthonormal axes ``u``, ``v`` and normal ``n``."""

    def __init__(self, origin, u, normal):
        n = np.asarray(normal, float)
        n = n / np.linalg.norm(n)
        u = np.asarray(u, float)
        u = u - (u @ n) * n
        if np.linalg.norm(u) < 1e-12:
            raise ValueError("u is parallel to the normal")
        self.origin = np.asarray(origin, float)
        self.u = u / np.linalg.norm(u)
        self.n = n
        self.v = np.cross(n, self.u)

    @classmethod
    def from_points(cls, a, b, c):
        a, b, c = (np.asarray(x, float) for x in (a, b, c))
        n = np.cross(b - a, c - a)
        if np.linalg.norm(n) < 1e-12:
            raise ValueError("points are collinear")
        return cls(a, b - a, n)

    def offset(self, distance):
        return Plane(self.origin + distance * self.n, self.u, self.n)

    def to_local(self, points):
        d = np.atleast_2d(points) - self.origin
        return np.column_stack([d @ self.u, d @ self.v])

    def to_world(self, xy):
        xy = np.atleast_2d(xy)
        return self.origin + xy[:, :1] * self.u + xy[:, 1:2] * self.v

    def distance(self, points):
        return (np.atleast_2d(points) - self.origin) @ self.n

    def project(self, points):
        p = np.atleast_2d(points)
        return p - np.outer(self.distance(p), self.n)


def snap(xy, grid=1.0, angle_step=None):
    """Snap to a grid, optionally also the angle of the vector from origin."""
    xy = np.asarray(xy, float)
    if angle_step:
        r = np.linalg.norm(xy, axis=-1, keepdims=True)
        a = np.arctan2(xy[..., 1:], xy[..., :1])
        a = np.round(a / np.radians(angle_step)) * np.radians(angle_step)
        xy = r * np.concatenate([np.cos(a), np.sin(a)], axis=-1)
    return np.round(xy / grid) * grid


def plane_to_matrix(plane: Plane) -> np.ndarray:
    """4x4 homogeneous transform from local sketch (u, v, n) to model space (20.12.1)."""
    mat = np.eye(4, dtype=float)
    mat[:3, 0] = plane.u
    mat[:3, 1] = plane.v
    mat[:3, 2] = plane.n
    mat[:3, 3] = plane.origin
    return mat


def parse_coord(spec: str, origin=(0.0, 0.0)) -> tuple[float, float]:
    """Parse absolute ``'x,y'``, relative ``'@dx,dy'``, or polar ``'@r<deg'`` (20.12.2)."""
    s = str(spec).strip()
    ox, oy = float(origin[0]), float(origin[1])
    if s.startswith("@") and "<" in s:
        r_s, a_s = s[1:].split("<", 1)
        r = float(r_s.strip())
        rad = float(np.radians(float(a_s.strip())))
        return ox + r * float(np.cos(rad)), oy + r * float(np.sin(rad))
    if s.startswith("@"):
        dx_s, dy_s = s[1:].split(",", 1)
        return ox + float(dx_s.strip()), oy + float(dy_s.strip())
    x_s, y_s = s.split(",", 1)
    return float(x_s.strip()), float(y_s.strip())


def snap_with_relation(
    xy,
    *,
    vertices=(),
    intersections=(),
    midpoints=(),
    grid=None,
    tol=0.25,
):
    """Snap to nearest geometric anchor and report which relation will be recorded (20.12.3)."""
    p = np.asarray(xy, dtype=float)
    best = None
    best_d = float(tol)
    best_rel = "free"
    for rel, pts in (
        ("intersection", intersections),
        ("vertex", vertices),
        ("midpoint", midpoints),
    ):
        for q in pts:
            qa = np.asarray(q, dtype=float)
            d = float(np.linalg.norm(qa - p))
            if d <= best_d:
                best_d = d
                best = (float(qa[0]), float(qa[1]))
                best_rel = rel
    if best is not None:
        return best, best_rel
    if grid is not None:
        snapped = np.round(p / float(grid)) * float(grid)
        return (float(snapped[0]), float(snapped[1])), "grid"
    return (float(p[0]), float(p[1])), "free"


def check_chain_defects(segments, *, tiny_tol=1e-4, endpoint_tol=1e-6):
    """Find tiny segments and open endpoints in a list of ``((x0,y0),(x1,y1))`` segments (20.12.4)."""
    tiny = []
    counts: dict[tuple[int, int], tuple[int, tuple[float, float]]] = {}
    for idx, (a, b) in enumerate(segments):
        pa, pb = np.asarray(a, float), np.asarray(b, float)
        if float(np.linalg.norm(pb - pa)) < tiny_tol:
            tiny.append(idx)
        for p in (pa, pb):
            key = (
                int(round(p[0] / endpoint_tol)),
                int(round(p[1] / endpoint_tol)),
            )
            if key in counts:
                counts[key] = (counts[key][0] + 1, counts[key][1])
            else:
                counts[key] = (1, (float(p[0]), float(p[1])))
    open_endpoints = [pt for cnt, pt in counts.values() if cnt == 1]
    return {"tiny_segments": tiny, "open_endpoints": open_endpoints}


def polygon_area(loop) -> float:
    """Signed shoelace area of a closed 2-D loop."""
    pts = np.asarray(loop, dtype=float)
    if len(pts) < 3:
        return 0.0
    x, y = pts[:, 0], pts[:, 1]
    return 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))


def _point_in_loop(pt, loop) -> bool:
    p = np.asarray(loop, dtype=float)
    x, y = float(pt[0]), float(pt[1])
    inside = False
    j = len(p) - 1
    for i in range(len(p)):
        xi, yi, xj, yj = p[i, 0], p[i, 1], p[j, 0], p[j, 1]
        if (yi > y) != (yj > y) and x < (xj - xi) * (y - yi) / (yj - yi + 1e-30) + xi:
            inside = not inside
        j = i
    return inside


def classify_loops(loops):
    """Classify nested 2-D loops into outer boundaries, holes, and islands (20.12.5)."""
    areas = [abs(polygon_area(lp)) for lp in loops]
    results = []
    for i, lp in enumerate(loops):
        probe = lp[0]
        containers = [
            j
            for j, other in enumerate(loops)
            if j != i and areas[j] > areas[i] and _point_in_loop(probe, other)
        ]
        depth = len(containers)
        parent = min(containers, key=lambda j: areas[j]) if containers else None
        kind = "outer" if depth == 0 else ("hole" if depth % 2 == 1 else "island")
        results.append(
            {
                "index": i,
                "kind": kind,
                "depth": depth,
                "parent": parent,
                "area": areas[i],
            }
        )
    net_area = sum(r["area"] if r["depth"] % 2 == 0 else -r["area"] for r in results)
    return {"loops": results, "net_area": float(net_area)}


def rounded_slot_loop(length: float, radius: float, *, center=(0.0, 0.0), segments=8):
    """Generate a closed rounded-slot polygon centred at ``center`` (20.12.2)."""
    cx, cy = float(center[0]), float(center[1])
    half = max(0.0, 0.5 * float(length) - float(radius))
    r = float(radius)
    pts = []
    for k in range(segments + 1):
        a = -0.5 * np.pi + np.pi * k / segments
        pts.append((cx + half + r * float(np.cos(a)), cy + r * float(np.sin(a))))
    for k in range(segments + 1):
        a = 0.5 * np.pi + np.pi * k / segments
        pts.append((cx - half + r * float(np.cos(a)), cy + r * float(np.sin(a))))
    return pts
