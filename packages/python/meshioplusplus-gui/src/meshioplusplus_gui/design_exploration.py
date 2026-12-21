"""Sampling plans and sensitivity for parameter studies (no Qt)."""

from __future__ import annotations

import itertools

import numpy as np


def full_factorial(levels: dict):
    names = list(levels)
    return names, np.array(list(itertools.product(*levels.values())), float)


def latin_hypercube(bounds: dict, n, seed=0):
    """Stratified samples: one per stratum in every parameter."""
    rng = np.random.default_rng(seed)
    names = list(bounds)
    u = np.empty((n, len(names)))
    for k in range(len(names)):
        u[:, k] = (rng.permutation(n) + rng.random(n)) / n
    lo = np.array([bounds[k][0] for k in names], float)
    hi = np.array([bounds[k][1] for k in names], float)
    return names, lo + u * (hi - lo)


def summarize(values):
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    return dict(
        count=len(v),
        mean=float(v.mean()),
        std=float(v.std(ddof=1)) if len(v) > 1 else 0.0,
        min=float(v.min()),
        max=float(v.max()),
        p05=float(np.percentile(v, 5)),
        p95=float(np.percentile(v, 95)),
    )


def sensitivity(samples, response):
    """Standardised linear sensitivities (regression of z-scored response on
    z-scored inputs) with R^2; failed runs (non-finite) are excluded."""
    x, y = np.asarray(samples, float), np.asarray(response, float)
    keep = np.isfinite(y)
    x, y = x[keep], y[keep]
    sd = x.std(0)
    sd[sd == 0] = 1.0
    xz = (x - x.mean(0)) / sd
    yz = (y - y.mean()) / (y.std() or 1.0)
    coef, *_ = np.linalg.lstsq(xz, yz, rcond=None)
    r2 = 1 - np.sum((yz - xz @ coef) ** 2) / max(np.sum(yz**2), 1e-300)
    return coef, float(r2)


def exceedance(values, limit):
    """Fraction of finite runs above a limit."""
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    return float((v > limit).mean()) if len(v) else float("nan")


def rerun_set(old_params, new_params, affected):
    """Cases to rerun: those whose ``affected`` parameters changed."""
    return [
        k
        for k in new_params
        if k not in old_params
        or any(old_params[k].get(p) != new_params[k].get(p) for p in affected)
    ]


def pareto_front(objectives, *, minimize=None, feasible=None):
    """Indices of non-dominated feasible rows in ``objectives`` (n_cases, n_obj) (20.32.4).

    By default all objectives are minimised; pass ``minimize=[True, False]`` to
    mix minimisation and maximisation. Infeasible or non-finite rows never enter
    the returned Pareto set.
    """
    obj = np.asarray(objectives, dtype=float)
    if obj.ndim == 1:
        obj = obj[:, None]
    n, m = obj.shape
    mins = (
        np.ones(m, dtype=bool) if minimize is None else np.asarray(minimize, dtype=bool)
    )
    signed = np.where(mins, obj, -obj)
    ok = np.all(np.isfinite(signed), axis=1)
    if feasible is not None:
        ok &= np.asarray(feasible, dtype=bool)
    cand = np.flatnonzero(ok)
    front = []
    for i in cand:
        dominated = False
        for j in cand:
            if i == j:
                continue
            if np.all(signed[j] <= signed[i]) and np.any(signed[j] < signed[i]):
                dominated = True
                break
        if not dominated:
            front.append(int(i))
    return front
