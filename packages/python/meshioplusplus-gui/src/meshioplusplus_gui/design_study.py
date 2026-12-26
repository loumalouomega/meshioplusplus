"""Seeded designs, outcomes, Pareto sets and sensitivity bands (roadmap 20.32).
No Qt."""

from __future__ import annotations

import numpy as np

from . import field_expr
from .design_exploration import latin_hypercube, pareto_front, sensitivity, summarize


def design(parameters, kind: str = "latin", n: int = 20, seed: int = 0, feasible=None):
    """``parameters``: ``{name: (low, high)}`` or ``{name: [choices]}``."""
    ranges = {k: v for k, v in parameters.items() if isinstance(v, tuple)}
    choices = {k: list(v) for k, v in parameters.items() if isinstance(v, list)}
    rng = np.random.default_rng(seed)
    if kind == "factorial":
        levels = {k: np.linspace(lo, hi, n).tolist() for k, (lo, hi) in ranges.items()}
        levels.update(choices)
        rows = [{}]
        for name, values in levels.items():
            rows = [{**r, name: v} for r in rows for v in values]
    else:
        if kind == "latin":
            names, data = (
                latin_hypercube(ranges, n, seed) if ranges else ([], np.zeros((n, 0)))
            )
        elif kind == "random":
            names = list(ranges)
            data = rng.uniform(
                [ranges[k][0] for k in names],
                [ranges[k][1] for k in names],
                (n, len(names)),
            )
        else:
            raise ValueError("kind is factorial, latin or random")
        rows = [dict(zip(names, map(float, row))) for row in data]
        for name, values in choices.items():
            for r, k in zip(rows, rng.integers(0, len(values), n)):
                r[name] = values[int(k)]
    ok = [bool(feasible(r)) if feasible else True for r in rows]
    repeated = len(rows) - len({tuple(sorted(r.items())) for r in rows})
    return dict(rows=rows, feasible=ok, repeated=repeated, seed=seed, kind=kind)


def coverage(rows, parameters) -> dict:
    """Fraction of ten equal bins of each range that hold a sample."""
    out = {}
    for name, bounds in parameters.items():
        if isinstance(bounds, tuple):
            lo, hi = bounds
            v = np.array([r[name] for r in rows])
            bins = np.clip(((v - lo) / (hi - lo) * 10).astype(int), 0, 9)
            out[name] = len(np.unique(bins)) / 10
    return out


def outcomes(rows, responses, records) -> list:
    """One row per case: ``ok``, ``invalid geometry``, ``failed``,
    ``missing output`` or an outside-limits value; ``responses`` maps a name to
    an expression over the recorded outputs."""
    out = []
    for case, rec in zip(rows, records):
        row = dict(parameters=case, status="ok", values={})
        if rec is None:
            row["status"] = "failed"
        elif rec.get("invalid_geometry"):
            row["status"] = "invalid geometry"
        else:
            data = {k: np.asarray(v, float) for k, v in rec.get("outputs", {}).items()}
            for name, expr in responses.items():
                missing = [f for f in field_expr.reads(expr) if f not in data]
                if missing:
                    row["status"] = "missing output"
                    continue
                row["values"][name] = float(
                    np.ravel(field_expr.evaluate(expr, data))[0]
                )
        out.append(row)
    return out


def pareto(table, objectives, limits=None) -> list:
    """Non-dominated admissible rows; ``objectives`` maps names to ``min`` or
    ``max``, ``limits`` names to ``(low, high)``."""
    names = list(objectives)
    values = np.array(
        [
            [
                r["values"].get(n, np.nan) if r["status"] == "ok" else np.nan
                for n in names
            ]
            for r in table
        ]
    )
    feasible = [
        all(
            (lo is None or r["values"].get(n, np.nan) >= lo)
            and (hi is None or r["values"].get(n, np.nan) <= hi)
            for n, (lo, hi) in (limits or {}).items()
        )
        for r in table
    ]
    return pareto_front(
        values, minimize=[objectives[n] == "min" for n in names], feasible=feasible
    )


def candidate_diff(baseline, candidate) -> dict:
    keys = set(baseline["parameters"]) | set(candidate["parameters"])
    return dict(
        parameters={
            k: (baseline["parameters"].get(k), candidate["parameters"].get(k))
            for k in sorted(keys)
            if baseline["parameters"].get(k) != candidate["parameters"].get(k)
        },
        values={
            k: candidate["values"][k] - baseline["values"][k]
            for k in candidate["values"]
            if k in baseline["values"]
        },
    )


def analyse(
    table, response: str, names, *, bootstrap: int = 200, seed: int = 0
) -> dict:
    """Ranked sensitivities with bootstrap bands and warnings."""
    ok = [r for r in table if r["status"] == "ok" and response in r["values"]]
    x = np.array([[r["parameters"][n] for n in names] for r in ok], float)
    y = np.array([r["values"][response] for r in ok])
    warnings = []
    if len(ok) < 5 * len(names):
        warnings.append(f"only {len(ok)} samples for {len(names)} parameters")
    if len(names) > 1:
        corr = np.corrcoef(x.T)
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                if abs(corr[i, j]) > 0.5:
                    warnings.append(
                        f"{names[i]} and {names[j]} are correlated ({corr[i, j]:.2f})"
                    )
    coef, r2 = sensitivity(x, y)
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(bootstrap):
        k = rng.integers(0, len(y), len(y))
        draws.append(sensitivity(x[k], y[k])[0])
    low, high = np.percentile(draws, [5, 95], axis=0)
    order_ = np.argsort(-np.abs(coef))
    return dict(
        ranking=[
            dict(
                name=names[i],
                coefficient=float(coef[i]),
                p05=float(low[i]),
                p95=float(high[i]),
            )
            for i in order_
        ],
        r2=r2,
        samples=len(ok),
        seed=seed,
        method="standardised linear regression with bootstrap bands",
        warnings=warnings,
        response=summarize(y),
    )
