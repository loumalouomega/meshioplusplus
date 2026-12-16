"""Boundary-layer sizing from flow conditions (no Qt)."""

from __future__ import annotations

import numpy as np


def first_height(y_plus, velocity, length, nu, density=None):
    """Wall distance for a target y+ using a flat-plate skin-friction
    estimate (Cf = 0.026 Re^-1/7). ``nu`` is kinematic viscosity."""
    re = velocity * length / nu
    cf = 0.026 * re ** (-1 / 7)
    u_tau = velocity * np.sqrt(cf / 2)
    return float(y_plus * nu / u_tau)


def layers(first, ratio, count):
    """Heights and cumulative thickness of a geometric stack."""
    h = first * ratio ** np.arange(count)
    return h, np.cumsum(h)


def count_for_thickness(first, ratio, thickness):
    """Smallest layer count whose stack reaches ``thickness``."""
    if ratio == 1:
        return int(np.ceil(thickness / first))
    n = np.log(1 + thickness * (ratio - 1) / first) / np.log(ratio)
    return int(np.ceil(n))


def transition_ratio(last_layer, core_size):
    """Size jump from the last layer to the core mesh; near 1 is smooth."""
    return float(core_size / last_layer)


def collapsed(thickness_per_node, minimum):
    """Nodes whose achieved stack thickness fell below the target."""
    t = np.asarray(thickness_per_node, float)
    return np.flatnonzero(t < minimum)


def plan(y_plus, velocity, length, nu, ratio, thickness, core_size):
    """A boundary-layer stack from flow conditions.

    First height from the target y+, the layer count that reaches
    ``thickness`` at growth ``ratio``, and the jump to the core mesh."""
    values = dict(
        y_plus=y_plus,
        velocity=velocity,
        length=length,
        nu=nu,
        thickness=thickness,
        core_size=core_size,
    )
    bad = sorted(k for k, v in values.items() if not v > 0)
    if bad:
        raise ValueError("must be positive: " + ", ".join(bad))
    if ratio < 1.0:
        raise ValueError("growth ratio must be at least 1")
    first = first_height(y_plus, velocity, length, nu)
    if first >= thickness:
        raise ValueError(
            f"first height {first:.4g} is not below the thickness {thickness:g}"
        )
    count = count_for_thickness(first, ratio, thickness)
    heights, total = layers(first, ratio, count)
    return dict(
        first=first,
        count=count,
        heights=heights,
        total=total,
        last=float(heights[-1]),
        transition=transition_ratio(float(heights[-1]), core_size),
    )


def stack_thickness(first, ratio, count):
    """Total thickness of ``count`` geometric layers."""
    if ratio == 1:
        return float(first * count)
    return float(first * (ratio**count - 1) / (ratio - 1))


def solve_stack(first=None, ratio=None, count=None, thickness=None):
    """Solve a geometric stack for the one quantity left as ``None``.

    The four quantities are tied by ``thickness = first * (ratio**count - 1)
    / (ratio - 1)``; give three and get the fourth. ``count`` is rounded up
    to a whole number of layers when it is the unknown, so the achieved
    thickness is returned too (``achieved``). Raises ``ValueError`` when no
    stack satisfies the three given values."""
    unknown = [
        k
        for k, v in (
            ("first", first),
            ("ratio", ratio),
            ("count", count),
            ("thickness", thickness),
        )
        if v is None
    ]
    if len(unknown) != 1:
        raise ValueError("leave exactly one of first, ratio, count, thickness empty")
    for k, v in (("first", first), ("thickness", thickness)):
        if v is not None and not v > 0:
            raise ValueError(f"{k} must be positive")
    if ratio is not None and ratio < 1:
        raise ValueError("ratio must be at least 1")
    if count is not None and (count < 1 or int(count) != count):
        raise ValueError("count must be a whole number of at least 1")
    what = unknown[0]
    if what == "thickness":
        value = stack_thickness(first, ratio, int(count))
    elif what == "first":
        unit = stack_thickness(1.0, ratio, int(count))
        value = thickness / unit
    elif what == "count":
        if first >= thickness:
            raise ValueError("the first layer is already as thick as the stack")
        if ratio == 1:
            value = int(np.ceil(thickness / first))
        else:
            value = int(
                np.ceil(np.log(1 + thickness * (ratio - 1) / first) / np.log(ratio))
            )
    else:  # ratio, by bisection: thickness grows with the ratio
        n = int(count)
        if thickness < first * n - 1e-15 * thickness:
            raise ValueError(
                "the stack is thinner than count layers of the first height"
            )
        lo, hi = 1.0, 2.0
        while stack_thickness(first, hi, n) < thickness:
            hi *= 2.0
            if hi > 1e6:
                raise ValueError("no growth ratio reaches this thickness")
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if stack_thickness(first, mid, n) < thickness:
                lo = mid
            else:
                hi = mid
        value = 0.5 * (lo + hi)
    out = dict(first=first, ratio=ratio, count=count, thickness=thickness)
    out[what] = value
    out["solved"] = what
    out["achieved"] = stack_thickness(out["first"], out["ratio"], int(out["count"]))
    return out


def assumptions(y_plus, velocity, length, nu):
    """The numbers behind a first-height estimate, for display."""
    re = velocity * length / nu
    cf = 0.026 * re ** (-1 / 7)
    return dict(
        reynolds=float(re),
        skin_friction=float(cf),
        friction_velocity=float(velocity * np.sqrt(cf / 2)),
        model="flat plate, Cf = 0.026 Re^(-1/7)",
        y_plus=y_plus,
    )
