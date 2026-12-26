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


def compare_strategies(first, ratio, count, gap, core_size=None):
    """How each way of handling a narrow channel changes a layer stack.

    Each wall of a channel ``gap`` wide may use at most ``gap / 2`` of it
    (the fronts must not meet). Strategies: ``full`` (the planned stack, kept
    for reference, ``fits`` says whether it respects the limit), ``truncate``
    (drop outer layers until the stack fits), ``reduce growth`` (the same
    count with the growth ratio lowered until the stack fits; not possible
    when even ratio 1 does not fit) and ``exclude`` (no layers). Every row has
    ``count``, ``ratio``, ``thickness``, ``last`` layer height and, given
    ``core_size``, the ``jump`` from the last layer to the core size."""
    if not gap > 0:
        raise ValueError("the gap must be positive")
    room = gap / 2.0

    def row(name, n, r, note):
        n = int(n)
        if n < 1:
            thick = last = 0.0
        else:
            thick = stack_thickness(first, r, n)
            last = first * r ** (n - 1)
        jump = None
        if core_size is not None and last > 0:
            jump = float(core_size / last)
        return dict(
            strategy=name,
            count=n,
            ratio=float(r),
            thickness=float(thick),
            last=float(last),
            jump=jump,
            note=note,
        )

    full = row("full", count, ratio, "")
    full["fits"] = full["thickness"] <= room + 1e-15
    rows = [full]
    n = 0
    while n < count and stack_thickness(first, ratio, n + 1) <= room + 1e-15:
        n += 1
    rows.append(row("truncate", n, ratio, f"drops {int(count) - n} outer layer(s)"))
    if full["fits"]:
        rows.append(row("reduce growth", count, ratio, "no reduction needed"))
    elif first * count <= room + 1e-15:
        solved = solve_stack(first=first, count=count, thickness=room)
        rows.append(
            row("reduce growth", count, solved["ratio"], "lowered to fit the gap")
        )
    else:
        rows.append(
            row("reduce growth", 0, 1.0, "not possible: even constant layers overfill")
        )
    rows.append(row("exclude", 0, 1.0, "no layers on this wall"))
    for r in rows:
        r["fits"] = r["thickness"] <= room + 1e-15
    return rows


def achieved_y_plus(height, velocity, length, nu):
    """The y+ a first-layer ``height`` gives under the same flat-plate
    estimate as :func:`first_height` (the inverse of that function). Works on
    numbers and arrays."""
    re = velocity * length / nu
    cf = 0.026 * re ** (-1 / 7)
    u_tau = velocity * np.sqrt(cf / 2)
    return (
        np.asarray(height, float) * u_tau / nu
        if np.ndim(height)
        else float(height * u_tau / nu)
    )


def overlay_y_plus(solver_y_plus, target_y_plus, *, rel_tol=0.25):
    """Compare solver-supplied wall y+ against original target (20.21.5)."""
    s = np.asarray(solver_y_plus, dtype=float)
    t = float(target_y_plus)
    rel = (s - t) / max(abs(t), 1e-12)
    status = np.where(
        np.abs(rel) <= float(rel_tol),
        "ok",
        np.where(rel > 0.0, "too_coarse", "too_fine"),
    )
    return {
        "target": t,
        "min": float(s.min()) if s.size else 0.0,
        "max": float(s.max()) if s.size else 0.0,
        "mean": float(s.mean()) if s.size else 0.0,
        "within_tol_fraction": float(np.mean(status == "ok")) if s.size else 1.0,
        "status": status.tolist(),
    }


def provider_bl_options(
    provider: str, *, first: float, count: int, ratio: float, strategy: str = "truncate"
):
    """Translate BL strategy options for supported external volume meshers (20.21.1, 20.21.4)."""
    supported = {
        "native": {"truncate", "reduce growth", "exclude"},
        "netgen": {"truncate", "reduce growth", "exclude"},
        "mmg": {"truncate"},
    }
    p = str(provider).lower()
    allowed = supported.get(p, set())
    if strategy not in allowed:
        return {
            "provider": p,
            "supported": False,
            "reason": f"strategy {strategy!r} not supported by provider {p!r}",
            "options": {},
        }
    return {
        "provider": p,
        "supported": True,
        "reason": "",
        "options": {
            "first_height": float(first),
            "layers": int(count),
            "growth_ratio": float(ratio),
            "strategy": strategy,
        },
    }
