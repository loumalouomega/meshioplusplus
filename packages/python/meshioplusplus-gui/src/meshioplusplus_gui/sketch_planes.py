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
