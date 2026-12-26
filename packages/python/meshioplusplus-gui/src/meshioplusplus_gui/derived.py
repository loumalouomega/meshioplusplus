"""Saved field expressions with dependencies, temporal operators and
provenance (roadmap 20.33).  No Qt."""

from __future__ import annotations

import numpy as np

from . import field_expr
from .field_graph import FieldGraph, freeze_field


class Recipes:
    def __init__(self, sources: dict, location: dict | None = None):
        self.sources = {k: np.asarray(v, float) for k, v in sources.items()}
        self.location = dict(location or {})
        self.graph = FieldGraph()
        self.expressions: dict = {}
        self.values: dict = {}

    def define(self, name: str, expression: str, rule: str | None = None):
        """``rule`` says how to mix associations: ``"average"`` or None."""
        reads = sorted(field_expr.reads(expression))
        unknown = [
            r for r in reads if r not in self.sources and r not in self.expressions
        ]
        if unknown:
            raise KeyError("unknown field(s): " + ", ".join(unknown))
        places = {self.location.get(r, "point") for r in reads}
        if len(places) > 1 and rule != "average":
            raise ValueError(
                f"{name} mixes {sorted(places)} data: choose a projection rule"
            )
        self.graph.define(name, reads)
        self.expressions[name] = expression
        self.location[name] = sorted(places)[0] if len(places) == 1 else "point"

    def set_source(self, name: str, values):
        self.sources[name] = np.asarray(values, float)
        return self.graph.changed(name)

    def evaluate(self, names=None) -> list:
        """Compute stale fields that are asked for (hidden ones wait)."""
        wanted = set(names or self.expressions)
        todo = set()
        stack = list(wanted)
        while stack:
            n = stack.pop()
            if n in self.expressions and n not in todo:
                todo.add(n)
                stack.extend(self.graph.deps.get(n, ()))
        done = []
        for name in self.graph.order():
            if name in todo:
                data = {
                    r: self.values[r] if r in self.values else self.sources[r]
                    for r in self.graph.deps[name]
                }
                self.values[name] = np.asarray(
                    field_expr.evaluate(self.expressions[name], data)
                )
                self.graph.computed(name)
                done.append(name)
        return done

    def explain(self, name: str, entity: int) -> dict:
        data = {**self.sources, **self.values}
        return dict(
            expression=self.expressions[name],
            inputs={r: float(np.ravel(data[r])[entity]) for r in self.graph.deps[name]},
            value=float(np.ravel(self.values[name])[entity]),
            stale=name in self.graph.stale,
        )

    def freeze(self, name: str, revision: str) -> dict:
        self.evaluate([name])
        return freeze_field(self.values[name], self.expressions[name], revision)


def rate(times, values, *, gap: float | None = None, restarts=()):
    """Derivative by a quadratic stencil on irregular times.  A sample with a
    missing (NaN) neighbour or across a gap or restart has no stencil and is
    listed; returns ``(derivative, missing, stencils)``."""
    t = np.asarray(times, float)
    y = np.asarray(values, float)
    if np.any(np.diff(t) <= 0):
        raise ValueError("times must rise")
    breaks = {
        i
        for i in range(1, len(t))
        if (gap and t[i] - t[i - 1] > gap) or t[i] in restarts
    }
    out = np.full(len(t), np.nan)
    missing, stencils = [], {}
    for i in range(len(t)):
        start = max([b for b in breaks if b <= i], default=0)
        end = min([b for b in breaks if b > i], default=len(t))
        if end - start < 3:
            missing.append(i)
            continue
        first = min(max(i - 1, start), end - 3)
        idx = [first, first + 1, first + 2]
        if np.any(~np.isfinite(y[idx])):
            missing.append(i)
            continue
        ta, tb, tc = t[idx]
        x = t[i]
        d = np.array(
            [
                (2 * x - tb - tc) / ((ta - tb) * (ta - tc)),
                (2 * x - ta - tc) / ((tb - ta) * (tb - tc)),
                (2 * x - ta - tb) / ((tc - ta) * (tc - tb)),
            ]
        )
        out[i] = d @ y[idx]
        stencils[i] = idx
    return out, missing, stencils


def running_integral(times, values) -> np.ndarray:
    """Trapezoidal integral from the first time; NaN stays NaN from there on."""
    t, y = np.asarray(times, float), np.asarray(values, float)
    steps = np.diff(t) * (y[1:] + y[:-1]) / 2
    return np.concatenate([[0.0], np.cumsum(steps)])


def rolling_difference(values, width: int = 1) -> np.ndarray:
    y = np.asarray(values, float)
    out = np.full(len(y), np.nan)
    out[width:] = y[width:] - y[:-width]
    return out
