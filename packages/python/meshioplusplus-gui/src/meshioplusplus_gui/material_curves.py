"""Material curves: validation, elastic limit and bilinear fits (no Qt)."""

from __future__ import annotations

import numpy as np


def validate(strain, stress):
    """Problems that make a curve unusable, as readable strings."""
    e, s = np.asarray(strain, float), np.asarray(stress, float)
    out = []
    if len(e) != len(s) or len(e) < 2:
        out.append("needs at least two matching points")
        return out
    if not (np.all(np.isfinite(e)) and np.all(np.isfinite(s))):
        out.append("contains non-finite values")
    if np.any(np.diff(e) <= 0):
        out.append("strain must increase strictly")
    if e[0] < 0:
        out.append("strain must start at zero or above")
    return out


def youngs_modulus(strain, stress, fraction=0.4):
    """Slope through the points below ``fraction`` of the peak stress (at
    least two), so the plastic part never lowers the modulus."""
    e, s = np.asarray(strain, float), np.asarray(stress, float)
    n = max(int(np.sum(s <= fraction * s.max())), 2)
    return float(np.polyfit(e[:n], s[:n], 1)[0])


def yield_offset(strain, stress, offset=0.002):
    """Stress where the curve crosses a line of slope E shifted by ``offset``."""
    e, s = np.asarray(strain, float), np.asarray(stress, float)
    E = youngs_modulus(e, s)
    d = s - E * (e - offset)
    i = np.flatnonzero((d[:-1] > 0) & (d[1:] <= 0))
    if not len(i):
        return None
    i = i[0]
    u = d[i] / (d[i] - d[i + 1])
    return float(s[i] + u * (s[i + 1] - s[i]))


def bilinear(strain, stress, offset=0.002):
    """``(E, sigma_y, H)`` with a hardening slope fitted after yield."""
    sy = yield_offset(strain, stress, offset)
    if sy is None:
        raise ValueError("curve never yields at the chosen offset")
    e, s = np.asarray(strain, float), np.asarray(stress, float)
    E = youngs_modulus(e, s)
    after = s >= sy
    H = float(np.polyfit(e[after], s[after], 1)[0]) if after.sum() > 1 else 0.0
    return E, sy, H


def evaluate(curve, strain):
    e, s = curve
    return np.interp(strain, e, s)
