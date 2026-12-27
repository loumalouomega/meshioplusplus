"""Knot-edited time functions, combinations and audits (roadmap 20.27).  No Qt."""

from __future__ import annotations

import numpy as np

from .load_functions import evaluate_combinations


class Knots:
    """A table of ``(time, value)`` with a declared behaviour outside it."""

    def __init__(self, knots, outside: str = "hold"):
        pts = sorted((float(t), float(v)) for t, v in knots)
        if len(pts) < 2:
            raise ValueError("a function needs two knots")
        if outside not in ("hold", "zero", "reject"):
            raise ValueError("outside is hold, zero or reject")
        self.knots, self.outside = pts, outside

    def __call__(self, t: float) -> float:
        times = [a for a, _ in self.knots]
        values = [b for _, b in self.knots]
        if not times[0] - 1e-12 <= t <= times[-1] + 1e-12:
            if self.outside == "reject":
                raise ValueError(f"t = {t:g} is outside the table")
            if self.outside == "zero":
                return 0.0
        return float(np.interp(t, times, values))

    def move(self, index: int, t: float, v: float):
        self.knots[index] = (float(t), float(v))
        self.knots.sort()

    def jumps(self) -> list:
        """Times carrying two values: a step, not a ramp."""
        return [
            a for (a, b), (c, d) in zip(self.knots, self.knots[1:]) if a == c and b != d
        ]


def scrub(functions, boundaries) -> list:
    """Value of every function at every stage boundary."""
    return [
        dict(time=float(t), **{n: f(t) for n, f in sorted(functions.items())})
        for t in boundaries
    ]


def combine(cases, combinations, *, exclusive=(), case_kinds=None) -> dict:
    """A combination matrix.  Superposing a nonlinear case is flagged."""
    kinds = case_kinds or {}
    nonlinear = sorted(k for k, v in kinds.items() if v != "linear")
    mixed = sorted(
        c["name"]
        for c in combinations
        if len(c["factors"]) > 1 and set(c["factors"]) & set(nonlinear)
    )
    out = evaluate_combinations(
        cases,
        [c for c in combinations if c["name"] not in mixed],
        exclusive_groups=[set(g) for g in exclusive],
    )
    return dict(
        results=out,
        flagged_nonlinear=mixed,
        matrix={
            c["name"]: {k: float(c["factors"].get(k, 0.0)) for k in cases}
            for c in combinations
        },
    )


def audit_against_deck(functions, deck_table, times, tol: float = 1e-6) -> list:
    """Samples where a deck's ``{name: [(t, v)]}`` amplitude differs."""
    out = []
    for name, f in sorted(functions.items()):
        if name not in deck_table:
            out.append(dict(name=name, time=None, problem="missing from the deck"))
            continue
        other = Knots(deck_table[name])
        for t in times:
            if abs(f(t) - other(t)) > tol:
                out.append(dict(name=name, time=float(t), here=f(t), deck=other(t)))
    return out


def direction_frames(direction, function, times) -> list:
    """Load arrow vectors sampled over time, independent of result playback."""
    d = np.asarray(direction, float)
    d = d / np.linalg.norm(d)
    return [(float(t), (d * function(t)).tolist()) for t in times]
