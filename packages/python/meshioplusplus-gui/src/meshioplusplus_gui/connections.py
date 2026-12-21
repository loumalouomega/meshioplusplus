"""Fastener patterns, bolt stiffness and load sharing (no Qt)."""

from __future__ import annotations

import numpy as np


def circular_pattern(centre, radius, count, start_deg=0.0):
    a = np.radians(start_deg) + 2 * np.pi * np.arange(count) / count
    c = np.asarray(centre, float)
    return c + radius * np.column_stack([np.cos(a), np.sin(a)])


def bolt_axial_stiffness(E, area, length):
    return E * area / length


def preload(torque, diameter, k=0.2):
    """Short-form torque-tension relation T = K F d."""
    return torque / (k * diameter)


def shear_share(points, force, moment=0.0, ref=None):
    """Rigid-plate distribution of an in-plane force ``(Fx, Fy)`` and a
    moment about ``ref`` (default the pattern centroid) over equal fasteners."""
    p = np.asarray(points, float)
    c = p.mean(0) if ref is None else np.asarray(ref, float)
    n = len(p)
    direct = np.tile(np.asarray(force, float) / n, (n, 1))
    r = p - c
    j = (r**2).sum()
    twist = np.zeros_like(r)
    if j > 0 and moment:
        twist = moment * np.column_stack([-r[:, 1], r[:, 0]]) / j
    return direct + twist


def critical_fastener(share):
    mag = np.linalg.norm(share, axis=1)
    return int(np.argmax(mag)), float(mag.max())


def bearing_stress(force, diameter, thickness):
    return force / (diameter * thickness)


def find_coaxial_holes(holes, *, axis_tol_deg=2.0, offset_tol=1e-2):
    """Match candidate coaxial hole pairs across plates, excluding offset holes (20.28.1).

    Each hole is a dict with ``name``, ``center`` (3-vec), ``axis`` (3-vec), and ``diameter``.
    """
    cos_tol = float(np.cos(np.radians(axis_tol_deg)))
    matched = []
    unmatched = set(range(len(holes)))
    for i, a in enumerate(holes):
        ca = np.asarray(a["center"], dtype=float)
        aa = np.asarray(a["axis"], dtype=float)
        aa = aa / np.linalg.norm(aa)
        for j in range(i + 1, len(holes)):
            b = holes[j]
            cb = np.asarray(b["center"], dtype=float)
            ab = np.asarray(b["axis"], dtype=float)
            ab = ab / np.linalg.norm(ab)
            align = abs(float(np.dot(aa, ab)))
            if align < cos_tol:
                continue
            delta = cb - ca
            axial = float(np.dot(delta, aa))
            radial = float(np.linalg.norm(delta - axial * aa))
            if radial <= float(offset_tol):
                matched.append(
                    {
                        "pair": (a["name"], b["name"]),
                        "separation": abs(axial),
                        "offset": radial,
                        "angle_deg": float(
                            np.degrees(np.arccos(np.clip(align, -1.0, 1.0)))
                        ),
                        "diameter_diff": abs(
                            float(a["diameter"]) - float(b["diameter"])
                        ),
                    }
                )
                unmatched.discard(i)
                unmatched.discard(j)
    return {
        "aligned": matched,
        "excluded": sorted(holes[k]["name"] for k in unmatched),
    }
