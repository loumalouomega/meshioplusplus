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
    "parallel": ("parallel", 4, False),
    "equal": ("equal_length", 4, False),
    "coincident": ("coincident", 2, False),
    "radius": ("radius", 3, True),
    "tangent": ("tangent", 5, False),
    "midpoint": ("midpoint", 3, False),
    "concentric": ("concentric", 6, False),
    "symmetry": ("symmetry", 4, False),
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


def arc_points(a, b, c, segments=16):
    """Points along the circular arc from ``a`` through ``b`` to ``c`` (2-D)."""
    a, b, c = (np.asarray(p, float) for p in (a, b, c))
    if segments < 2:
        raise ValueError("an arc needs at least two segments")
    ax, ay = a
    bx, by = b
    cx, cy = c
    d = 2 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by))
    if abs(d) < 1e-12:
        raise ValueError("the three arc points are collinear")
    ux = (
        (ax**2 + ay**2) * (by - cy)
        + (bx**2 + by**2) * (cy - ay)
        + (cx**2 + cy**2) * (ay - by)
    ) / d
    uy = (
        (ax**2 + ay**2) * (cx - bx)
        + (bx**2 + by**2) * (ax - cx)
        + (cx**2 + cy**2) * (bx - ax)
    ) / d
    centre = np.array([ux, uy])
    r = np.linalg.norm(a - centre)
    angles = [np.arctan2(*(p - centre)[::-1]) for p in (a, b, c)]
    start, mid, end = angles
    two_pi = 2 * np.pi
    # sweep from a to c in the direction that passes through b
    ccw = (mid - start) % two_pi < (end - start) % two_pi
    sweep = (end - start) % two_pi if ccw else -((start - end) % two_pi)
    t = start + sweep * np.linspace(0.0, 1.0, segments + 1)
    return centre + r * np.column_stack([np.cos(t), np.sin(t)])


def parse_arcs(text, count):
    """``arc i j k`` lines: indices of start, a point on the arc and end."""
    arcs = []
    for n, line in enumerate(text.splitlines(), 1):
        words = line.split("#", 1)[0].split()
        if not words:
            continue
        if len(words) != 4 or words[0].lower() != "arc":
            raise ValueError(f"arc line {n}: expected 'arc start middle end'")
        try:
            idx = [int(w) for w in words[1:]]
        except ValueError:
            raise ValueError(f"arc line {n}: point indices are whole numbers")
        if any(not 0 <= i < count for i in idx) or len(set(idx)) != 3:
            raise ValueError(f"arc line {n}: three different points 0 to {count - 1}")
        arcs.append(tuple(idx))
    return arcs


def to_geometry(
    points_xy, arcs=(), plane: Plane | None = None, closed=True, segments=16
):
    """Outline plus tessellated arcs as world points and line cells."""
    pts = np.asarray(points_xy, float)
    world, cells = to_polyline(pts, plane, closed)
    world, cells = list(world), [list(c) for c in cells]
    plane = plane or Plane([0, 0, 0], [1, 0, 0], [0, 0, 1])
    for i, j, k in arcs:
        line = plane.to_world(arc_points(pts[i], pts[j], pts[k], segments))
        base = len(world)
        world.extend(line.tolist())
        cells.extend([base + m, base + m + 1] for m in range(len(line) - 1))
    return np.array(world), np.array(cells, int)
