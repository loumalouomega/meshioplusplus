"""Time functions and load combinations (no Qt)."""

from __future__ import annotations

import numpy as np


class TimeFunction:
    """Scale factor over time: ``table`` (piecewise linear), ``ramp``,
    ``sine`` or ``step``. Outside a table the end values hold."""

    def __init__(self, kind="table", **p):
        if kind not in ("table", "ramp", "sine", "step"):
            raise ValueError("unknown time function")
        self.kind, self.p = kind, p
        if kind == "table":
            t = np.asarray(p["times"], float)
            if len(t) < 1 or np.any(np.diff(t) <= 0):
                raise ValueError("table times must increase strictly")
            if len(p["values"]) != len(t):
                raise ValueError("table needs one value per time")

    def __call__(self, t):
        t = np.asarray(t, float)
        p = self.p
        if self.kind == "table":
            return np.interp(t, p["times"], p["values"])
        if self.kind == "ramp":
            t0, t1 = p["start"], p["end"]
            return np.clip((t - t0) / (t1 - t0), 0, 1) * p.get("value", 1.0)
        if self.kind == "step":
            return np.where(t >= p["at"], p.get("value", 1.0), 0.0)
        return p.get("amplitude", 1.0) * np.sin(
            2 * np.pi * p["frequency"] * t + p.get("phase", 0.0)
        )


class Combination:
    """Linear combination ``sum(factor * load)`` of named load vectors."""

    def __init__(self, name, factors):
        self.name, self.factors = name, dict(factors)

    def evaluate(self, loads, functions=None, t=0.0):
        """``loads``: name -> array; ``functions``: name -> TimeFunction."""
        missing = set(self.factors) - set(loads)
        if missing:
            raise KeyError(f"unknown loads: {sorted(missing)}")
        total = 0
        for k, f in self.factors.items():
            scale = float(functions[k](t)) if functions and k in functions else 1.0
            total = total + f * scale * np.asarray(loads[k], float)
        return total


def governing_combination(combos, loads, entity_index, functions=None, t=0.0):
    """The combination with the largest magnitude at one entry."""
    vals = {
        c.name: float(np.asarray(c.evaluate(loads, functions, t))[entity_index])
        for c in combos
    }
    return max(vals, key=lambda k: abs(vals[k])), vals
