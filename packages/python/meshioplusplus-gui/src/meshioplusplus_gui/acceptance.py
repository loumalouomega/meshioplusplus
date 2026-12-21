"""Mesh acceptance criteria and adaptation cycles (no Qt)."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Criterion:
    """``metric`` values must satisfy ``op`` ``limit``. ``max_fraction`` lets
    a small share of cells violate it (for example 0.01 for 1%)."""

    metric: str
    op: str  # ">=", "<=", ">", "<"
    limit: float
    max_fraction: float = 0.0

    def violations(self, values):
        v = np.asarray(values, float)
        ok = {
            ">=": v >= self.limit,
            "<=": v <= self.limit,
            ">": v > self.limit,
            "<": v < self.limit,
        }[self.op]
        return np.flatnonzero(~ok & np.isfinite(v))


def check(criteria, metrics):
    """``metrics``: name -> per-cell array. Returns a report per criterion
    with the violating cell IDs, and whether the whole mesh is accepted."""
    report, accepted = [], True
    for c in criteria:
        if c.metric not in metrics:
            raise KeyError(f"no metric {c.metric!r}")
        bad = c.violations(metrics[c.metric])
        n = len(metrics[c.metric])
        passed = len(bad) <= c.max_fraction * n
        accepted &= passed
        report.append(
            dict(
                metric=c.metric,
                passed=passed,
                count=len(bad),
                fraction=len(bad) / max(n, 1),
                cells=bad.tolist(),
            )
        )
    return report, accepted


def adapt_loop(mesh, criteria, measure, refine, max_cycles=5):
    """Measure, then refine around violating cells until accepted, no
    progress or ``max_cycles``. ``measure(mesh)`` -> metrics, ``refine(mesh,
    cells)`` -> new mesh. Returns ``(mesh, history)``."""
    history, last = [], None
    for k in range(max_cycles + 1):
        report, ok = check(criteria, measure(mesh))
        bad = sorted({i for r in report if not r["passed"] for i in r["cells"]})
        history.append(dict(cycle=k, accepted=ok, violating=len(bad)))
        if ok or k == max_cycles:
            break
        if last is not None and len(bad) >= last:
            history[-1]["stalled"] = True
            break
        last = len(bad)
        mesh = refine(mesh, bad)
    return mesh, history


def trend(runs, tolerance=1e-12):
    """How each metric's violating fraction changed over successive checks.

    ``runs`` is a list of ``(label, report)`` pairs from :func:`check`.
    Returns ``{metric: dict(fractions=[...], change=last - first,
    direction="improving"|"worsening"|"flat")}`` for metrics present in every
    run, so a metric added late is not compared with a run that lacks it."""
    if len(runs) < 2:
        raise ValueError("a trend needs at least two checks")
    common = set.intersection(*({r["metric"] for r in rep} for _, rep in runs))
    out = {}
    for metric in sorted(common):
        fractions = [
            next(r["fraction"] for r in rep if r["metric"] == metric) for _, rep in runs
        ]
        change = fractions[-1] - fractions[0]
        direction = (
            "flat"
            if abs(change) <= tolerance
            else "improving" if change < 0 else "worsening"
        )
        out[metric] = dict(fractions=fractions, change=change, direction=direction)
    return out


def cluster_failed_cells(failed_ids, adj):
    """Group failed cells into connected components sorted largest-first (20.23.2)."""
    failed = set(int(i) for i in failed_ids)
    visited = set()
    clusters = []
    for seed in sorted(failed):
        if seed in visited:
            continue
        stack = [seed]
        visited.add(seed)
        comp = []
        while stack:
            cur = stack.pop()
            comp.append(cur)
            for nb in adj.get(cur, ()):
                nb = int(nb)
                if nb in failed and nb not in visited:
                    visited.add(nb)
                    stack.append(nb)
        comp.sort()
        clusters.append(
            {
                "cells": comp,
                "size": len(comp),
                "kind": "outlier" if len(comp) == 1 else "patch",
            }
        )
    return sorted(clusters, key=lambda c: (-c["size"], c["cells"][0]))


def pass_matrix(profiles, metrics):
    """Compare several acceptance profiles, distinguishing missing metrics from pass (20.23.1)."""
    matrix = {}
    for prof_name, criteria in profiles.items():
        row = {}
        for crit in criteria:
            if crit.metric not in metrics:
                row[crit.metric] = "missing"
                continue
            bad = crit.violations(metrics[crit.metric])
            n = len(metrics[crit.metric])
            row[crit.metric] = "pass" if len(bad) <= crit.max_fraction * n else "fail"
        matrix[prof_name] = row
    return matrix
