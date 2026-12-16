"""Streamline and pathline integration through a vector field (no Qt)."""

from __future__ import annotations

import numpy as np


def rk4(field, seed, step, max_steps=1000, bounds=None, min_speed=1e-12):
    """Integrate dx/ds = field(x) with fixed-step RK4. Stops at ``bounds``
    ``(lo, hi)``, at stagnation or after ``max_steps``. Returns the points and
    the reason it stopped."""
    x = np.asarray(seed, float)
    pts = [x.copy()]
    reason = "max_steps"
    for _ in range(max_steps):
        k1 = np.asarray(field(x), float)
        if np.linalg.norm(k1) < min_speed:
            reason = "stagnation"
            break
        k2 = np.asarray(field(x + step / 2 * k1), float)
        k3 = np.asarray(field(x + step / 2 * k2), float)
        k4 = np.asarray(field(x + step * k3), float)
        x = x + step / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if bounds is not None and (np.any(x < bounds[0]) or np.any(x > bounds[1])):
            reason = "left domain"
            break
        pts.append(x.copy())
    return np.array(pts), reason


def length(points):
    return float(np.linalg.norm(np.diff(points, axis=0), axis=1).sum())


def seeds_on_line(a, b, n):
    return np.linspace(np.asarray(a, float), np.asarray(b, float), n)


def divergence_free_error(field, points, h=1e-5):
    """Largest |div f| at the points, a check on incompressible data."""
    worst = 0.0
    for p in np.atleast_2d(points):
        d = 0.0
        for k in range(len(p)):
            e = np.zeros(len(p))
            e[k] = h
            d += (field(p + e)[k] - field(p - e)[k]) / (2 * h)
        worst = max(worst, abs(d))
    return worst
