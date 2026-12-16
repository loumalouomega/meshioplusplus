"""Time functions and load combinations from text (no Qt)."""

from __future__ import annotations

import numpy as np

from .load_functions import TimeFunction

_REQUIRED = {
    "ramp": {"start", "end"},
    "step": {"at"},
    "sine": {"frequency"},
}
_OPTIONAL = {
    "ramp": {"value"},
    "step": {"value"},
    "sine": {"amplitude", "phase"},
}


def parse_function(kind, text):
    """``TimeFunction`` from ``key=value`` words, or ``t:value`` pairs for a table."""
    words = text.replace(",", " ").split()
    if kind == "table":
        times, values = [], []
        for w in words:
            if ":" not in w:
                raise ValueError(f"table entry {w!r}: expected time:value")
            t, v = w.split(":", 1)
            try:
                times.append(float(t))
                values.append(float(v))
            except ValueError:
                raise ValueError(f"table entry {w!r}: not numbers")
        return TimeFunction("table", times=times, values=values)
    if kind not in _REQUIRED:
        raise ValueError(f"unknown time function {kind!r}")
    params = {}
    for w in words:
        if "=" not in w:
            raise ValueError(f"{w!r}: expected key=value")
        k, v = w.split("=", 1)
        if k not in _REQUIRED[kind] | _OPTIONAL[kind]:
            raise ValueError(f"{kind} has no parameter {k!r}")
        try:
            params[k] = float(v)
        except ValueError:
            raise ValueError(f"{k}: {v!r} is not a number")
    missing = _REQUIRED[kind] - set(params)
    if missing:
        raise ValueError(f"{kind} needs {', '.join(sorted(missing))}")
    if kind == "ramp" and params["end"] <= params["start"]:
        raise ValueError("ramp end must be after start")
    if kind == "sine" and params["frequency"] <= 0:
        raise ValueError("frequency must be positive")
    return TimeFunction(kind, **params)


def parse_factors(text):
    """``load factor [function]`` lines -> ``({load: factor}, {load: function})``."""
    factors, funcs = {}, {}
    for n, line in enumerate(text.splitlines(), 1):
        parts = line.split("#", 1)[0].split()
        if not parts:
            continue
        if len(parts) not in (2, 3):
            raise ValueError(f"line {n}: expected load factor [function]")
        if parts[0] in factors:
            raise ValueError(f"line {n}: {parts[0]!r} appears twice")
        try:
            factors[parts[0]] = float(parts[1])
        except ValueError:
            raise ValueError(f"line {n}: factor is not a number")
        if len(parts) == 3:
            funcs[parts[0]] = parts[2]
    if not factors:
        raise ValueError("no loads")
    return factors, funcs


def preview(function, t0, t1, n=50):
    if n < 2 or t1 <= t0:
        raise ValueError("preview needs t1 > t0 and at least two samples")
    t = np.linspace(t0, t1, n)
    return t, np.asarray(function(t), float)
