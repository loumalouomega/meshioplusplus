"""Mesh size fields from point, line and box sources (no Qt)."""

from __future__ import annotations

import numpy as np


class Source:
    """Target size ``size`` within ``radius`` of a point, growing linearly at
    ``growth`` (size per unit distance) to ``background`` beyond."""

    def __init__(self, point, size, radius=0.0, growth=0.3):
        if size <= 0 or growth < 0 or radius < 0:
            raise ValueError("size > 0, radius >= 0 and growth >= 0 required")
        self.point = np.asarray(point, float)
        self.size, self.radius, self.growth = size, radius, growth

    def __call__(self, x):
        d = np.linalg.norm(np.asarray(x, float) - self.point, axis=-1)
        return self.size + self.growth * np.maximum(d - self.radius, 0.0)


class LineSource(Source):
    def __init__(self, a, b, size, radius=0.0, growth=0.3):
        super().__init__(a, size, radius, growth)
        self.b = np.asarray(b, float)

    def __call__(self, x):
        x = np.asarray(x, float)
        ab = self.b - self.point
        u = np.clip(((x - self.point) @ ab) / (ab @ ab), 0, 1)
        d = np.linalg.norm(x - (self.point + u[..., None] * ab), axis=-1)
        return self.size + self.growth * np.maximum(d - self.radius, 0.0)


def evaluate(sources, x, background, minimum=0.0):
    """Pointwise minimum of all sources and the background size."""
    x = np.asarray(x, float)
    out = np.full(x.shape[:-1], float(background))
    for s in sources:
        out = np.minimum(out, s(x))
    return np.maximum(out, minimum)


def gradation(sizes, edges):
    """Largest size ratio across any edge; > 1.5 is usually too abrupt."""
    s = np.asarray(sizes, float)
    e = np.asarray(edges)
    a, b = s[e[:, 0]], s[e[:, 1]]
    return float(np.max(np.maximum(a, b) / np.minimum(a, b)))


def compare(field_a, field_b):
    """Ratio of two size fields at the same points: (min, max, mean)."""
    r = np.asarray(field_a, float) / np.asarray(field_b, float)
    return float(r.min()), float(r.max()), float(r.mean())


def estimated_cells(sizes, volume, dim=3):
    """Rough cell count from the mean size (unit-cube cells of that edge)."""
    return float(volume / np.mean(sizes) ** dim)


def source_segments(sources, arm=None):
    """Line segments that mark ``sources`` in a viewport.

    A point source is a three-axis cross whose arm is ``arm`` (default its
    radius, or its size when the radius is zero); a line source is its
    segment. Returns ``(points, segments)`` with 3-D points."""
    pts, segs = [], []

    def add(a, b):
        n = len(pts)
        pts.extend([a, b])
        segs.append([n, n + 1])

    def pad(v):
        out = np.zeros(3)
        v = np.asarray(v, float)
        out[: len(v)] = v
        return out

    for s in sources:
        a = pad(s.point)
        if isinstance(s, LineSource):
            add(a, pad(s.b))
            continue
        length = arm if arm is not None else (s.radius or s.size)
        for axis in np.eye(3):
            add(a - axis * length, a + axis * length)
    return np.array(pts).reshape(-1, 3), segs


class BoxSource:
    """Box of influence assigning ``size`` inside ``[lo, hi]`` with linear growth outside (20.19.1)."""

    def __init__(self, lo, hi, size, growth=0.3):
        if size <= 0 or growth < 0:
            raise ValueError("size > 0 and growth >= 0 required")
        self.lo = np.asarray(lo, dtype=float)
        self.hi = np.asarray(hi, dtype=float)
        self.size = float(size)
        self.growth = float(growth)

    def __call__(self, x):
        xa = np.asarray(x, dtype=float)
        clamped = np.clip(xa, self.lo, self.hi)
        d = np.linalg.norm(xa - clamped, axis=-1)
        return self.size + self.growth * d


class CylinderSource:
    """Cylinder of influence around segment ``a-b`` with ``radius`` (20.19.1)."""

    def __init__(self, a, b, radius, size, growth=0.3):
        if size <= 0 or radius < 0 or growth < 0:
            raise ValueError("size > 0, radius >= 0 and growth >= 0 required")
        self.a = np.asarray(a, dtype=float)
        self.b = np.asarray(b, dtype=float)
        self.radius = float(radius)
        self.size = float(size)
        self.growth = float(growth)

    def __call__(self, x):
        xa = np.asarray(x, dtype=float)
        ab = self.b - self.a
        denom = float(ab @ ab)
        u = np.clip(((xa - self.a) @ ab) / (denom if denom > 0.0 else 1.0), 0.0, 1.0)
        d = np.linalg.norm(xa - (self.a + u[..., None] * ab), axis=-1)
        return self.size + self.growth * np.maximum(d - self.radius, 0.0)


def curvature_size(radius: float, angle_deg: float = 15.0) -> float:
    """Candidate edge length capturing a curved surface within ``angle_deg`` per facet (20.19.2)."""
    return float(2.0 * abs(radius) * np.sin(np.radians(0.5 * float(angle_deg))))


def gap_size(gap: float, elems_across: int = 3) -> float:
    """Candidate edge length placing ``elems_across`` elements across a gap (20.19.2)."""
    return float(gap) / max(1, int(elems_across))


def combine_sources(sources, x, background, *, mode="min", minimum=0.0):
    """Combine sources by 'min' or 'max' and return ``(sizes, winning_source_index)`` (20.19.3)."""
    xa = np.asarray(x, dtype=float)
    out = np.full(xa.shape[:-1], float(background), dtype=float)
    winner = np.full(xa.shape[:-1], -1, dtype=int)
    for idx, src in enumerate(sources):
        vals = np.asarray(src(xa), dtype=float)
        better = vals < out if mode == "min" else vals > out
        out = np.where(better, vals, out)
        winner = np.where(better, idx, winner)
    return np.maximum(out, float(minimum)), winner
