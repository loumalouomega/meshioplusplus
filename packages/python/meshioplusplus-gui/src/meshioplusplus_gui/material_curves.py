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


def interpolate_with_policy(x, xp, fp, *, policy: str = "clamp"):
    """Evaluate 1-D table with explicit out-of-range policy: 'reject', 'clamp', or 'extend' (20.25.2)."""
    xp_a = np.asarray(xp, dtype=float)
    fp_a = np.asarray(fp, dtype=float)
    if len(xp_a) < 2 or np.any(np.diff(xp_a) <= 0):
        raise ValueError("abscissae must be strictly increasing with >= 2 points")
    scalar = np.ndim(x) == 0
    xa = np.atleast_1d(np.asarray(x, dtype=float))
    if policy == "reject":
        if np.any((xa < xp_a[0]) | (xa > xp_a[-1])):
            raise ValueError("query point outside table bounds")
        out = np.interp(xa, xp_a, fp_a)
    elif policy == "clamp":
        out = np.interp(xa, xp_a, fp_a)
    elif policy == "extend":
        out = np.interp(xa, xp_a, fp_a)
        lo = xa < xp_a[0]
        hi = xa > xp_a[-1]
        if np.any(lo):
            slope_lo = (fp_a[1] - fp_a[0]) / (xp_a[1] - xp_a[0])
            out[lo] = fp_a[0] + slope_lo * (xa[lo] - xp_a[0])
        if np.any(hi):
            slope_hi = (fp_a[-1] - fp_a[-2]) / (xp_a[-1] - xp_a[-2])
            out[hi] = fp_a[-1] + slope_hi * (xa[hi] - xp_a[-1])
    else:
        raise ValueError(f"unknown interpolation policy {policy!r}")
    return float(out[0]) if scalar else out


def validate_stiffness_matrix(matrix, *, tol: float = 1e-9):
    """Check symmetry and positive definiteness of an elastic stiffness matrix (20.25.3)."""
    C = np.asarray(matrix, dtype=float)
    if C.ndim != 2 or C.shape[0] != C.shape[1]:
        return {"valid": False, "errors": ["stiffness matrix must be square"]}
    errors = []
    n = C.shape[0]
    for i in range(n):
        for j in range(i + 1, n):
            if abs(C[i, j] - C[j, i]) > tol:
                errors.append(
                    f"asymmetric entry ({i}, {j})={C[i, j]} vs ({j}, {i})={C[j, i]}"
                )
    if not errors:
        eigs = np.linalg.eigvalsh(0.5 * (C + C.T))
        if np.any(eigs <= 0.0):
            errors.append(
                f"stiffness matrix is not positive definite (min eigenvalue {float(eigs.min()):.4g})"
            )
    return {"valid": not errors, "errors": errors}


def cylindrical_frame(points, *, axis=(0.0, 0.0, 1.0), origin=(0.0, 0.0, 0.0)):
    """Compute orthonormal (radial, tangential, axial) frames around a cylinder (20.25.4)."""
    pts = np.atleast_2d(np.asarray(points, dtype=float))
    o = np.asarray(origin, dtype=float)
    ax = np.asarray(axis, dtype=float)
    ax = ax / np.linalg.norm(ax)
    rel = pts - o
    rad = rel - np.outer(rel @ ax, ax)
    r_len = np.linalg.norm(rad, axis=1, keepdims=True)
    degenerate = (r_len[:, 0] < 1e-12).tolist()
    safe_len = np.where(r_len < 1e-12, 1.0, r_len)
    e_r = rad / safe_len
    e_t = np.cross(np.broadcast_to(ax, e_r.shape), e_r)
    e_a = np.broadcast_to(ax, e_r.shape).copy()
    return {"radial": e_r, "tangent": e_t, "axial": e_a, "degenerate": degenerate}
