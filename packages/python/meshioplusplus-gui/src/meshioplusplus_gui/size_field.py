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
