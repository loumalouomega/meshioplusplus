"""Text form of a parametric sketch: parameters, points and constraints (no Qt)."""

from __future__ import annotations

import numpy as np

from .constraint_solver import Sketch, evaluate, resolve
from .sketch_planes import Plane

# Constraint keyword -> (method, number of point indices, takes a value)
_KINDS = {
    "distance": ("distance", 2, True),
    "horizontal": ("horizontal", 2, False),
    "vertical": ("vertical", 2, False),
    "perpendicular": ("perpendicular", 4, False),
}


def parse_parameters(text):
    """``name = expression`` lines (``#`` comments) -> resolved values."""
    defs = {}
    for n, line in enumerate(text.splitlines(), 1):
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        if "=" not in line:
            raise ValueError(f"parameters line {n}: expected name = value")
        name, expr = (x.strip() for x in line.split("=", 1))
        if not name.isidentifier():
            raise ValueError(f"parameters line {n}: bad name {name!r}")
        defs[name] = expr
    return resolve(defs)


def parse_points(text):
    rows = []
    for n, line in enumerate(text.splitlines(), 1):
        parts = line.replace(",", " ").split("#", 1)[0].split()
        if not parts:
            continue
        if len(parts) != 2:
            raise ValueError(f"points line {n}: expected x y")
        rows.append([float(p) for p in parts])
    if not rows:
        raise ValueError("no points")
    return np.array(rows)


def build(points_text, constraints_text, parameters_text=""):
    """Build a :class:`Sketch` from the three text blocks."""
    params = parse_parameters(parameters_text)
    sk = Sketch(parse_points(points_text))
    for n, line in enumerate(constraints_text.splitlines(), 1):
        words = line.split("#", 1)[0].split()
        if not words:
            continue
        kind = words[0].lower()
        if kind == "fix":
            if len(words) != 2:
                raise ValueError(f"constraint line {n}: fix needs one point")
            sk.fix(_index(words[1], sk, n))
            continue
        if kind not in _KINDS:
            raise ValueError(f"constraint line {n}: unknown kind {kind!r}")
        method, count, valued = _KINDS[kind]
        need = count + (1 if valued else 0)
        if len(words) != need + 1:
            raise ValueError(f"constraint line {n}: {kind} needs {need} arguments")
        idx = [_index(w, sk, n) for w in words[1 : count + 1]]
        args = idx + ([evaluate(words[-1], params)] if valued else [])
        getattr(sk, method)(*args)
    return sk


def _index(word, sk, n):
    try:
        i = int(word)
    except ValueError:
        raise ValueError(f"constraint line {n}: point index expected, got {word!r}")
    if not 0 <= i < len(sk.points):
        raise ValueError(f"constraint line {n}: no point {i}")
    return i


def to_polyline(points_xy, plane: Plane | None = None, closed=True):
    """World points and line cells of a sketch on ``plane`` (XY by default)."""
    plane = plane or Plane([0, 0, 0], [1, 0, 0], [0, 0, 1])
    world = plane.to_world(np.asarray(points_xy, float))
    n = len(world)
    cells = [[i, (i + 1) % n] for i in range(n if closed else n - 1)]
    return world, np.array(cells, int).reshape(-1, 2)
