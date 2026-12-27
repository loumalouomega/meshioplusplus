"""Hole matching, fastener definitions, dependencies and result channels
(roadmap 20.28).  No Qt."""

from __future__ import annotations

import numpy as np

from .connections import find_coaxial_holes, preload
from .connectors import DOFS


def bolt_pattern(holes, *, axis_tol_deg: float = 2.0, offset_tol: float = 1e-2) -> dict:
    """Aligned hole pairs with their mismatch; offset holes are excluded."""
    found = find_coaxial_holes(holes, axis_tol_deg=axis_tol_deg, offset_tol=offset_tol)
    # Loops in one plane are concentric rims of one part, not a bolted pair.
    found["aligned"] = [p for p in found["aligned"] if p["separation"] > 1e-6]
    paired = {n for p in found["aligned"] for n in p["pair"]}
    found["excluded"] = sorted(h["name"] for h in holes if h["name"] not in paired)
    for i, pair in enumerate(found["aligned"]):
        pair["name"] = f"bolt_{i + 1}"
    return found


def define_fastener(
    name,
    pair,
    *,
    preload_force=None,
    torque=None,
    diameter=None,
    stage: str = "",
    released=(),
    footprint: str = "hole edge",
    stiffness: float = 0.0,
) -> dict:
    if preload_force is None:
        if torque is None or diameter is None:
            raise ValueError("give a preload or a torque with a diameter")
        preload_force = preload(torque, diameter)
    bad = sorted(set(released) - set(DOFS))
    if bad:
        raise ValueError("unknown degrees of freedom: " + ", ".join(bad))
    if footprint not in ("hole edge", "washer", "distributed"):
        raise ValueError("footprint is hole edge, washer or distributed")
    return dict(
        name=name,
        pair=list(pair),
        preload=float(preload_force),
        stage=stage,
        released=sorted(released),
        footprint=footprint,
        stiffness=float(stiffness),
    )


def deck_lines(fastener) -> list:
    """The coupled degrees of freedom; a released one is left out, so it stays
    free."""
    a, b = fastener["pair"]
    kept = [i + 1 for i, d in enumerate(DOFS) if d not in fastener["released"]]
    lines = [f"** fastener {fastener['name']} ({fastener['footprint']})"]
    lines += [f"*EQUATION\n2\n{b}, {d}, 1.0, {a}, {d}, -1.0" for d in kept]
    lines.append(
        f"** preload {fastener['preload']:g} in stage {fastener['stage'] or '-'}"
    )
    return lines


def dependency_graph(fasteners, restraints=None) -> dict:
    """Edges dependent to independent DOF, duplicates and restraint clashes."""
    edges, seen, problems = [], {}, []
    restraints = restraints or {}
    for f in fasteners:
        a, b = f["pair"]
        for d in DOFS:
            if d in f["released"]:
                continue
            key = (b, d)
            if key in seen:
                problems.append(f"{f['name']} and {seen[key]} both drive {b}:{d}")
            seen[key] = f["name"]
            edges.append((f"{b}:{d}", f"{a}:{d}", f["name"]))
            if d in restraints.get(b, ()) and d in restraints.get(a, ()):
                problems.append(f"{f['name']}: {d} is restrained on both ends")
    return dict(edges=edges, problems=problems)


def channels(fasteners, history) -> dict:
    """Axial force and shear by fastener name from ``{name: [(t, fx, fy, fz)]}``
    in each fastener's local frame (x along the axis)."""
    names = {f["name"] for f in fasteners}
    unknown = sorted(set(history) - names)
    if unknown:
        raise KeyError("no fastener " + ", ".join(unknown))
    out = {}
    for name, rows in history.items():
        data = np.asarray(rows, float)
        out[name] = dict(
            time=data[:, 0].tolist(),
            axial=data[:, 1].tolist(),
            shear=np.hypot(data[:, 2], data[:, 3]).tolist(),
        )
    return out
