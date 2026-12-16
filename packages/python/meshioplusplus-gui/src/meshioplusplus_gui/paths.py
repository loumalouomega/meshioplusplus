"""Interactive paths: arc-length parametrisation and moving probes."""

from __future__ import annotations

import numpy as np


class Path:
    def __init__(self, points):
        self.points = np.asarray(points, float)
        if len(self.points) < 2:
            raise ValueError("a path needs two points")
        seg = np.linalg.norm(np.diff(self.points, axis=0), axis=1)
        self.s = np.concatenate([[0.0], np.cumsum(seg)])

    @property
    def length(self):
        return float(self.s[-1])

    def at(self, s):
        s = np.clip(np.asarray(s, float), 0, self.length)
        return np.column_stack(
            [
                np.interp(s, self.s, self.points[:, k])
                for k in range(self.points.shape[1])
            ]
        )

    def resample(self, n):
        return self.at(np.linspace(0, self.length, n))

    def nearest(self, x):
        """Arc length of the path point nearest to ``x``."""
        best, bs = np.inf, 0.0
        x = np.asarray(x, float)
        for i in range(len(self.points) - 1):
            a, b = self.points[i], self.points[i + 1]
            t = np.clip(((x - a) @ (b - a)) / ((b - a) @ (b - a)), 0, 1)
            d = np.linalg.norm(x - (a + t * (b - a)))
            if d < best:
                best, bs = d, self.s[i] + t * (self.s[i + 1] - self.s[i])
        return float(bs)

    def insert(self, s):
        """Add a vertex at arc length ``s`` (editing a path by one handle)."""
        p = self.at(s)[0]
        i = int(np.searchsorted(self.s, s))
        return Path(np.insert(self.points, i, p, axis=0))


def sample(path, field, n):
    """Field values along a path as ``(s, value)`` arrays."""
    pts = path.resample(n)
    s = np.linspace(0, path.length, n)
    return s, np.array([field(p) for p in pts], float)


def moving_probe(path, field, times, speed):
    """Probe moving at ``speed`` and clamped at the path end; returns rows of
    (time, s, value)."""
    out = []
    for t in times:
        s = min(speed * t, path.length)
        out.append((float(t), float(s), float(field(path.at(s)[0], t))))
    return out
