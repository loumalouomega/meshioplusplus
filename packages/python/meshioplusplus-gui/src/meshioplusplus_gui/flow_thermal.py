"""Inlet patches, volumetric sources, stage handoff and balances
(roadmap 20.29).  No Qt."""

from __future__ import annotations

import numpy as np

from .thermal_setup import flux_balance


def map_inlet(
    coords,
    table_x,
    table_v,
    *,
    area_weights=None,
    shift: float = 0.0,
    tolerance: float = 1e-9,
) -> dict:
    """Interpolate a tabulated profile onto patch coordinates (1-D), shifted by
    ``shift``.  Points outside the table are *uncovered* and get NaN."""
    x = np.asarray(coords, float)
    xs, vs = np.asarray(table_x, float) + shift, np.asarray(table_v, float)
    covered = (x >= xs.min() - tolerance) & (x <= xs.max() + tolerance)
    values = np.where(covered, np.interp(x, xs, vs), np.nan)
    w = np.ones(len(x)) if area_weights is None else np.asarray(area_weights, float)
    unshifted = np.interp(x, np.asarray(table_x, float), vs)
    return dict(
        values=values,
        uncovered=np.flatnonzero(~covered).tolist(),
        coverage=float(w[covered].sum() / w.sum()),
        flow=float(np.nansum(values * w)),
        flow_without_shift=float((unshifted * w).sum()),
    )


#: patch controls a solver release cannot express
UNAVAILABLE = {
    "calculix 2.21": ("velocity profile", "pressure"),
    "calculix 2.10": ("velocity profile", "pressure", "film"),
    "kratos 10": (),
}


def patch_conditions(kind, solver="kratos 10") -> dict:
    """The controls a solver offers on a boundary patch and its normal
    convention."""
    table = {
        "inlet": ["velocity profile", "temperature"],
        "outlet": ["pressure"],
        "wall": ["temperature", "heat flux", "film"],
        "symmetry": [],
    }
    if kind not in table:
        raise ValueError("kind is inlet, outlet, wall or symmetry")
    missing = [c for c in table[kind] if c in UNAVAILABLE.get(solver, ())]
    normal = "positive flux enters the domain"
    return dict(
        controls=[c for c in table[kind] if c not in missing],
        hidden=missing,
        normal=normal,
        solver=solver,
    )


def temperature(value, unit: str, *, difference: bool = False) -> float:
    """Kelvin.  A difference is only scaled, never offset."""
    if unit == "K":
        k = float(value)
    elif unit == "C":
        k = float(value) if difference else float(value) + 273.15
    elif unit == "F":
        k = float(value) * 5 / 9 if difference else (float(value) - 32) * 5 / 9 + 273.15
    else:
        raise ValueError("unit is K, C or F")
    if not difference and k < 0:
        raise ValueError("below absolute zero")
    return k


def handoff(
    source_points,
    source_values,
    target_points,
    *,
    time: float,
    reference: float,
    radius: float,
) -> dict:
    """Carry a stage temperature onto another mesh by inverse distance within
    ``radius``; nodes with no support are uncovered."""
    s = np.asarray(source_points, float)
    v = np.asarray(source_values, float)
    t = np.asarray(target_points, float)
    out = np.full(len(t), np.nan)
    uncovered = []
    for i, p in enumerate(t):
        d = np.linalg.norm(s - p, axis=1)
        near = d <= radius
        if not near.any():
            uncovered.append(i)
            continue
        if d[near].min() < 1e-12:
            out[i] = v[near][np.argmin(d[near])]
        else:
            w = 1 / d[near] ** 2
            out[i] = (w * v[near]).sum() / w.sum()
    return dict(
        values=out,
        rise=out - reference,
        uncovered=uncovered,
        time=float(time),
        reference=float(reference),
    )


def balance(contributions, *, rel_tol: float = 1e-3) -> dict:
    return flux_balance(contributions, rel_tol=rel_tol)


def channel_balance(
    inlet_coords,
    inlet_values,
    outlet_coords,
    outlet_values,
    inlet_weights,
    outlet_weights,
    *,
    rel_tol: float = 1e-3,
) -> dict:
    """Flow and balance of a channel from recorded inlet and outlet data."""
    qin = float(np.dot(inlet_values, inlet_weights))
    qout = float(np.dot(outlet_values, outlet_weights))
    report = flux_balance(
        [
            dict(patch="inlet", quantity="volume", value=qin),
            dict(patch="outlet", quantity="volume", value=-qout),
        ],
        rel_tol=rel_tol,
    )
    report.update(inflow=qin, outflow=qout)
    return report
