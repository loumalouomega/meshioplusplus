"""Parameter study plans from text and CSV output (no Qt)."""

from __future__ import annotations

import numpy as np

from . import design_exploration as de


def parse_parameters(text):
    """``name lo hi`` lines -> ordered ``{name: (lo, hi)}``."""
    out = {}
    for n, line in enumerate(text.splitlines(), 1):
        parts = line.split("#", 1)[0].replace(",", " ").split()
        if not parts:
            continue
        if len(parts) != 3:
            raise ValueError(f"line {n}: expected name low high")
        name = parts[0]
        if name in out:
            raise ValueError(f"line {n}: {name!r} appears twice")
        try:
            lo, hi = float(parts[1]), float(parts[2])
        except ValueError:
            raise ValueError(f"line {n}: bounds must be numbers")
        if hi < lo:
            raise ValueError(f"line {n}: high is below low")
        out[name] = (lo, hi)
    if not out:
        raise ValueError("no parameters")
    return out


def plan(bounds, kind="latin", n=10, levels=3, seed=0):
    """``(names, samples)`` for a Latin hypercube of ``n`` runs or a factorial
    with ``levels`` per parameter."""
    if kind == "latin":
        if n < 1:
            raise ValueError("at least one run")
        return de.latin_hypercube(bounds, n, seed)
    if kind == "factorial":
        if levels < 2:
            raise ValueError("a factorial needs at least two levels")
        if levels ** len(bounds) > 100000:
            raise ValueError("factorial plan would exceed 100000 runs")
        return de.full_factorial(
            {k: np.linspace(lo, hi, levels) for k, (lo, hi) in bounds.items()}
        )
    raise ValueError(f"unknown plan {kind!r}")


def to_csv(names, samples):
    rows = [",".join(["run"] + list(names))]
    for i, row in enumerate(samples, 1):
        rows.append(",".join([str(i)] + [repr(float(v)) for v in row]))
    return "\n".join(rows) + "\n"


def parse_response(text, runs):
    """One number per line (``nan`` or blank = failed run) for ``runs`` runs."""
    vals = []
    for line in text.splitlines():
        line = line.split("#", 1)[0].strip()
        if not line:
            vals.append(float("nan"))
            continue
        try:
            vals.append(float(line))
        except ValueError:
            raise ValueError(f"not a number: {line!r}")
    if len(vals) != runs:
        raise ValueError(f"{len(vals)} response value(s) for {runs} run(s)")
    return np.array(vals)


def analyse(names, samples, response):
    ok = np.isfinite(response)
    if ok.sum() < len(names) + 1:
        raise ValueError("too few finished runs for a sensitivity fit")
    coef, r2 = de.sensitivity(samples, response)
    return dict(
        summary=de.summarize(response),
        sensitivity=dict(zip(names, coef.tolist())),
        r2=r2,
        failed=int((~ok).sum()),
    )
