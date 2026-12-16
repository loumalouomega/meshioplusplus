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


def seeds_on_ring(centre, axis, radius, n):
    """``n`` seeds on a circle about ``centre`` in the plane normal to ``axis``."""
    a = np.asarray(axis, float)
    if np.linalg.norm(a) == 0:
        raise ValueError("the ring axis needs a direction")
    a = a / np.linalg.norm(a)
    helper = np.array([0.0, 0.0, 1.0]) if abs(a[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    u = np.cross(a, helper)
    u /= np.linalg.norm(u)
    v = np.cross(a, u)
    ang = np.linspace(0.0, 2 * np.pi, int(n), endpoint=False)
    return np.asarray(centre, float) + radius * (
        np.cos(ang)[:, None] * u + np.sin(ang)[:, None] * v
    )


def seeds_on_patch(a, b, n):
    """An ``n`` by ``n`` grid of seeds across the rectangle whose opposite
    corners are ``a`` and ``b``. The two corners must differ in at least two
    coordinates; the axis they share (or the smallest extent) is the normal."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    extent = np.abs(b - a)
    if np.count_nonzero(extent > 1e-12) < 2 and n > 1:
        raise ValueError("a patch needs corners that differ in two coordinates")
    flat = int(np.argmin(extent))
    free = [k for k in range(3) if k != flat]
    s = np.linspace(0.0, 1.0, int(n))
    out = []
    for u in s:
        for v in s:
            x = a.copy()
            x[free[0]] = a[free[0]] + u * (b[free[0]] - a[free[0]])
            x[free[1]] = a[free[1]] + v * (b[free[1]] - a[free[1]])
            out.append(x)
    return np.array(out)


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


def interpolate_in_time(times, values, t):
    """Linear interpolation of per-step ``values`` (shape ``(steps, ...)``) at
    time ``t``; ``None`` outside the recorded interval."""
    times = np.asarray(times, float)
    if t < times[0] - 1e-12 or t > times[-1] + 1e-12:
        return None
    if len(times) == 1:
        return values[0]
    k = int(np.clip(np.searchsorted(times, t, side="right") - 1, 0, len(times) - 2))
    span = times[k + 1] - times[k]
    w = 0.0 if span == 0 else (t - times[k]) / span
    return (1 - w) * values[k] + w * values[k + 1]


def pathline(field, seed, t0, dt, max_steps=1000, bounds=None, t_end=None):
    """Trace a particle through a time-dependent ``field(x, t)`` with RK4.

    Unlike a streamline the velocity changes while the particle moves, so each
    stage is sampled at its own time. ``dt`` may be negative to integrate
    backward; with ``t_end`` the last step is shortened to land on it. Stops on leaving ``bounds``, when ``field`` returns ``None`` (the
    recorded time range ended, or the particle left the mesh), at ``t_end`` or
    after ``max_steps``. Returns the points, their times and the stop reason."""
    x = np.asarray(seed, float)
    t = float(t0)
    pts, times = [x.copy()], [t]
    reason = "max_steps"
    for _ in range(max_steps):
        if t_end is not None and (t - t_end) * np.sign(dt) >= 0:
            reason = "end time"
            break
        h = dt
        if t_end is not None and abs(t_end - t) < abs(dt):
            h = t_end - t  # land exactly on the end time
        stages = []
        probe = ((0.0, 0.0), (0.5, 0.5), (0.5, 0.5), (1.0, 1.0))
        k = np.zeros(3)
        for n, (tf, xf) in enumerate(probe):
            v = field(x + xf * h * k if n else x, t + tf * h)
            if v is None:
                reason = "left time range"
                break
            k = np.asarray(v, float)
            stages.append(k)
        else:
            x = x + h / 6 * (stages[0] + 2 * stages[1] + 2 * stages[2] + stages[3])
            t += h
            if bounds is not None and (np.any(x < bounds[0]) or np.any(x > bounds[1])):
                reason = "left domain"
                break
            pts.append(x.copy())
            times.append(t)
            continue
        break
    return np.array(pts), np.array(times), reason
