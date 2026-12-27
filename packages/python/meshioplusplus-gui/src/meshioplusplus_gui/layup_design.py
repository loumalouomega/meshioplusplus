"""Beam sections along a chain, shell thickness and ply stacks (roadmap 20.26).
No Qt."""

from __future__ import annotations

import numpy as np

from .beam_sections import (
    profile,
    reverse_patch,
    rotated_principal_axes,
    section_properties,
    shell_surfaces,
    stack_report,
)
from .laminate import Layup


def beam_preview(kind, roll_deg: float = 0.0, **dims) -> dict:
    """Scaled outline, centroid, second moments and rolled principal axes."""
    shape = profile(kind, **dims)
    outer, hole = shape if isinstance(shape, tuple) else (shape, None)
    props = section_properties(outer, hole)
    rolled = rotated_principal_axes(props["iyy"], props["izz"], props["iyz"], roll_deg)
    return dict(outline=np.asarray(outer), hole=hole, properties=props, rolled=rolled)


def build_stack(
    plies, material, *, symmetric=False, repeat: int = 1, density=None, drops=None
) -> dict:
    """``plies``: ``(angle, thickness)`` bottom to top; the report lists the
    order seen from the bottom and from the top face."""
    if repeat < 1:
        raise ValueError("repeat at least once")
    layup = Layup(list(plies) * repeat, material, symmetric=symmetric)
    report = stack_report(layup, density, drops)
    angles = [a for a, _ in layup.plies]
    report["from_bottom"] = angles
    report["from_top"] = angles[::-1]
    report["symmetric"] = layup.is_symmetric()
    return report


def reverse_shell(points, cells, seed: int, thickness: float, offset="middle") -> dict:
    """Which cells turn over and where their top face goes."""
    points = np.asarray(points, float)
    cells = [list(map(int, c)) for c in cells]
    patch = sorted(reverse_patch(cells, seed))
    normals = []
    for c in cells:
        n = np.cross(points[c[1]] - points[c[0]], points[c[2]] - points[c[0]])
        normals.append(n / max(np.linalg.norm(n), 1e-30))
    normals = np.array(normals)
    centres = np.array([points[c].mean(axis=0) for c in cells])
    before = shell_surfaces(centres, normals, thickness, offset)
    flipped = normals.copy()
    flipped[patch] *= -1
    after = shell_surfaces(centres, flipped, thickness, offset)
    return dict(patch=patch, top_before=before["top"], top_after=after["top"])


def map_ply_stress(layup_report, rows) -> list:
    """Attach imported stresses ``(ply, z, value)`` to their ply."""
    out = []
    for ply, z, value in rows:
        if not 0 <= ply < len(layup_report["rows"]):
            raise ValueError(f"no ply {ply}")
        _, angle, _, lo, hi = layup_report["rows"][ply]
        if not lo - 1e-9 <= z <= hi + 1e-9:
            raise ValueError(f"z {z:g} lies outside ply {ply}")
        out.append(dict(ply=ply, angle=angle, z=z, value=value))
    return out


def export_check(layup_report, solver: str) -> dict:
    """A laminate is written only where the exporter supports it."""
    supported = solver in ("kratos", "abaqus")
    return dict(
        solver=solver,
        supported=supported,
        kept_stack=layup_report["rows"],
        note=(
            ""
            if supported
            else f"{solver} export cannot hold ply stacks; the stack is kept with the case"
        ),
    )
