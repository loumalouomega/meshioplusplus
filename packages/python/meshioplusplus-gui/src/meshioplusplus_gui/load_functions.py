"""Time functions and load combinations (no Qt)."""

from __future__ import annotations

import numpy as np


class TimeFunction:
    """Scale factor over time: ``table`` (piecewise linear), ``ramp``,
    ``sine`` or ``step``. Outside a table the end values hold."""

    def __init__(self, kind="table", **p):
        if kind not in ("table", "ramp", "sine", "step"):
            raise ValueError("unknown time function")
        self.kind, self.p = kind, p
        if kind == "table":
            t = np.asarray(p["times"], float)
            if len(t) < 1 or np.any(np.diff(t) <= 0):
                raise ValueError("table times must increase strictly")
            if len(p["values"]) != len(t):
                raise ValueError("table needs one value per time")

    def __call__(self, t):
        t = np.asarray(t, float)
        p = self.p
        if self.kind == "table":
            return np.interp(t, p["times"], p["values"])
        if self.kind == "ramp":
            t0, t1 = p["start"], p["end"]
            return np.clip((t - t0) / (t1 - t0), 0, 1) * p.get("value", 1.0)
        if self.kind == "step":
            return np.where(t >= p["at"], p.get("value", 1.0), 0.0)
        return p.get("amplitude", 1.0) * np.sin(
            2 * np.pi * p["frequency"] * t + p.get("phase", 0.0)
        )


class Combination:
    """Linear combination ``sum(factor * load)`` of named load vectors."""

    def __init__(self, name, factors):
        self.name, self.factors = name, dict(factors)

    def evaluate(self, loads, functions=None, t=0.0):
        """``loads``: name -> array; ``functions``: name -> TimeFunction."""
        missing = set(self.factors) - set(loads)
        if missing:
            raise KeyError(f"unknown loads: {sorted(missing)}")
        total = 0
        for k, f in self.factors.items():
            scale = float(functions[k](t)) if functions and k in functions else 1.0
            total = total + f * scale * np.asarray(loads[k], float)
        return total


def governing_combination(combos, loads, entity_index, functions=None, t=0.0):
    """The combination with the largest magnitude at one entry."""
    vals = {
        c.name: float(np.asarray(c.evaluate(loads, functions, t))[entity_index])
        for c in combos
    }
    return max(vals, key=lambda k: abs(vals[k])), vals


PROFILES = ("uniform", "linear", "parabolic")


def distribute_resultant(points, segments, resultant, profile="uniform", axis=None):
    """Spread a resultant force over a polyline of edges (no Qt).

    Each segment carries ``length * weight`` of the total, where the weight is
    the profile at its midpoint: ``uniform`` (1), ``linear`` (the coordinate
    along ``axis``, running from 0 at the start of the line to 1 at the end,
    plus a small floor so no segment is empty) or ``parabolic`` (``4 s (1 - s)``,
    zero at both ends, with the same floor). Every segment gives half of its
    share to each end node. ``axis`` is the direction of the line (default
    first node to last node of the segments). Returns ``(nodes, loads, total)``:
    the node indices, a ``(n, 3)`` force per node and the recovered sum, which
    equals ``resultant`` to rounding. Raises ``ValueError`` for an unknown
    profile, no segments, or a zero-length line."""
    if profile not in PROFILES:
        raise ValueError(f"profile must be one of {', '.join(PROFILES)}")
    pts = np.asarray(points, float)
    pts3 = np.zeros((len(pts), 3))
    pts3[:, : pts.shape[1]] = pts
    seg = np.asarray(segments, int).reshape(-1, 2)
    if not len(seg):
        raise ValueError("give at least one edge segment")
    force = np.asarray(resultant, float).reshape(3)
    nodes = sorted({int(n) for n in seg.ravel()})
    mid = pts3[seg].mean(axis=1)
    length = np.linalg.norm(pts3[seg[:, 1]] - pts3[seg[:, 0]], axis=1)
    if not length.sum() > 0:
        raise ValueError("the edge has no length")
    if axis is None:
        axis = pts3[seg[-1, 1]] - pts3[seg[0, 0]]
    axis = np.asarray(axis, float)
    span = float(np.linalg.norm(axis))
    if span == 0:
        s = np.full(len(seg), 0.5)
    else:
        unit = axis / span
        along = (mid - pts3[seg[0, 0]]) @ unit / span
        s = np.clip(along, 0.0, 1.0)
    if profile == "uniform":
        weight = np.ones(len(seg))
    elif profile == "linear":
        weight = s + 0.05
    else:
        weight = 4 * s * (1 - s) + 0.05
    share = length * weight
    share = share / share.sum()
    index = {n: i for i, n in enumerate(nodes)}
    loads = np.zeros((len(nodes), 3))
    for (a, b), f in zip(seg, share):
        loads[index[int(a)]] += 0.5 * f * force
        loads[index[int(b)]] += 0.5 * f * force
    return nodes, loads, loads.sum(axis=0)


def distribute_over_faces(points, faces, resultant, profile="uniform", axis=None):
    """Spread a resultant force over triangles and quadrilaterals (no Qt).

    Quadrilaterals are split into two triangles. Each triangle carries
    ``area * weight`` of the total and gives a third to each corner. The
    profile is evaluated at the triangle centroid along ``axis`` (default the
    longest side of the patch's bounding box), running from 0 to 1 across the
    patch: ``uniform``, ``linear`` or ``parabolic`` as in
    :func:`distribute_resultant`. Returns ``(nodes, loads, total)``; raises
    ``ValueError`` for an unknown profile, no faces or a zero-area patch."""
    if profile not in PROFILES:
        raise ValueError(f"profile must be one of {', '.join(PROFILES)}")
    pts = np.asarray(points, float)
    pts3 = np.zeros((len(pts), 3))
    pts3[:, : pts.shape[1]] = pts
    tris = []
    for f in faces:
        f = [int(i) for i in f]
        if len(f) == 3:
            tris.append(f)
        elif len(f) == 4:
            tris += [[f[0], f[1], f[2]], [f[0], f[2], f[3]]]
        else:
            raise ValueError("faces must be triangles or quadrilaterals")
    if not tris:
        raise ValueError("give at least one face")
    tri = np.asarray(tris)
    corners = pts3[tri]
    area = 0.5 * np.linalg.norm(
        np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]), axis=1
    )
    if not area.sum() > 0:
        raise ValueError("the patch has no area")
    force = np.asarray(resultant, float).reshape(3)
    nodes = sorted({int(n) for n in tri.ravel()})
    used = pts3[nodes]
    if axis is None:
        axis = np.eye(3)[int(np.argmax(used.max(axis=0) - used.min(axis=0)))]
    axis = np.asarray(axis, float)
    unit = axis / np.linalg.norm(axis)
    proj = used @ unit
    lo, span = proj.min(), proj.max() - proj.min()
    centre = corners.mean(axis=1) @ unit
    s = np.clip((centre - lo) / span, 0.0, 1.0) if span > 0 else np.full(len(tri), 0.5)
    if profile == "uniform":
        weight = np.ones(len(tri))
    elif profile == "linear":
        weight = s + 0.05
    else:
        weight = 4 * s * (1 - s) + 0.05
    share = area * weight
    share = share / share.sum()
    index = {n: i for i, n in enumerate(nodes)}
    loads = np.zeros((len(nodes), 3))
    for t, f in zip(tri, share):
        for n in t:
            loads[index[int(n)]] += f * force / 3.0
    return nodes, loads, loads.sum(axis=0)


def audit_table(functions, times, factors=None):
    """Time-sampled audit of the load scale factors.

    ``functions`` maps a load name to its :class:`TimeFunction`, ``factors``
    (optional) to a constant multiplier. Returns ``(header, rows)``: the
    header is ``["time", *names]`` and every row holds the time and each
    load's effective factor (function value times multiplier) in sorted name
    order, so it can be written as a CSV and compared with the generated deck.
    Raises ``ValueError`` for no times or no functions."""
    names = sorted(functions)
    ts = [float(t) for t in times]
    if not names or not ts:
        raise ValueError("give at least one function and one time")
    mult = factors or {}
    rows = [
        [t] + [float(functions[n](t)) * float(mult.get(n, 1.0)) for n in names]
        for t in ts
    ]
    return ["time", *names], rows


def case_timeline(stages, outputs=(), motions=()):
    """Shared time axis of a case (no Qt).

    ``stages`` is a list of ``(name, start, end)``; ``outputs`` a list of
    ``(name, start, end, every)`` output intervals and ``motions`` imposed
    motions as ``(name, start, end, value)`` (the value reached at ``end``,
    ramped linearly from zero at ``start``). Returns ``dict(bounds,
    outputs, motions, problems)``: the sorted stage boundaries, the output times
    (name -> list) and a list of problems (a stage that ends before it
    starts, an overlap or a gap between consecutive stages, an output outside
    the stages or with a non-positive interval)."""
    ordered = sorted(stages, key=lambda s: (s[1], s[2]))
    problems = []
    for name, a, b in ordered:
        if not b > a:
            problems.append(f"stage {name!r} does not end after it starts")
    for (n0, _, e0), (n1, s1, _) in zip(ordered, ordered[1:]):
        if s1 < e0:
            problems.append(f"stages {n0!r} and {n1!r} overlap")
        elif s1 > e0:
            problems.append(f"gap between stages {n0!r} and {n1!r}")
    lo = min((s[1] for s in ordered), default=0.0)
    hi = max((s[2] for s in ordered), default=0.0)
    bounds = sorted({t for _, a, b in ordered for t in (a, b)})
    out = {}
    for name, a, b, every in outputs:
        if not every > 0:
            problems.append(f"output {name!r} needs a positive interval")
            continue
        if a < lo or b > hi:
            problems.append(f"output {name!r} lies outside the stages")
        n = int(np.floor((b - a) / every + 1e-9))
        out[name] = [float(a + k * every) for k in range(n + 1)]
    for name, a, b, _value in motions:
        if not b > a:
            problems.append(f"motion {name!r} does not end after it starts")
        elif a < lo or b > hi:
            problems.append(f"motion {name!r} lies outside the stages")
    return dict(
        bounds=bounds,
        outputs=out,
        motions=[m[0] for m in motions],
        problems=problems,
    )


def motion_at(motions, t):
    """Imposed value of every motion at time ``t``: zero before it starts,
    a linear ramp while it acts and the final value after.  Returns
    ``{name: value}``."""
    out = {}
    for name, a, b, value in motions:
        out[name] = float(value) * float(np.clip((t - a) / (b - a), 0.0, 1.0))
    return out


def boundary_values(functions, bounds, eps=1e-9):
    """Value of every load function just before and just after each stage
    boundary, so a jump (a step) reads as two numbers.  Returns rows
    ``(time, name, before, after)``."""
    rows = []
    for t in bounds:
        for name in sorted(functions):
            f = functions[name]
            rows.append((float(t), name, float(f(t - eps)), float(f(t + eps))))
    return rows


def nearest_boundary(bounds, t, direction=0):
    """Stage boundary to scrub to: the closest one (``direction`` 0), the
    next one after ``t`` (1) or the previous one before it (-1).  Stays put
    when there is none in that direction."""
    b = sorted(bounds)
    if not b:
        return float(t)
    if direction > 0:
        later = [x for x in b if x > t + 1e-12]
        return float(later[0] if later else t)
    if direction < 0:
        earlier = [x for x in b if x < t - 1e-12]
        return float(earlier[-1] if earlier else t)
    return float(min(b, key=lambda x: abs(x - t)))


def values_at(functions, motions, t):
    """Every load function's factor and every motion's value at ``t``."""
    out = {name: float(functions[name](t)) for name in sorted(functions)}
    out.update({f"motion {k}": v for k, v in motion_at(motions, t).items()})
    return out


def evaluate_combinations(
    base_cases: dict[str, float],
    combinations: list[dict[str, object]],
    *,
    exclusive_groups: list[set[str]] = (),
    linear: bool = True,
):
    """Evaluate named load combinations with mutual-exclusion and linearity guards (20.27.4)."""
    results = []
    for combo in combinations:
        name = str(combo["name"])
        factors = dict(combo.get("factors") or {})
        issues = []
        if not linear and len(factors) > 1:
            issues.append("superposition invalid for nonlinear case")
        active = {k for k, f in factors.items() if abs(float(f)) > 0.0}
        for grp in exclusive_groups:
            hit = sorted(active & set(grp))
            if len(hit) > 1:
                issues.append(f"mutually exclusive actions combined: {hit}")
        total = sum(float(base_cases[k]) * float(f) for k, f in factors.items())
        results.append(
            {
                "name": name,
                "value": float(total),
                "factors": factors,
                "valid": not issues,
                "issues": issues,
            }
        )
    return results
