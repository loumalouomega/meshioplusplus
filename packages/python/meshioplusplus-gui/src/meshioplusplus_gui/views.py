"""Named camera directions, Z up, and the geometry of the navigation cube.

No Qt or VTK. A direction points from the model to the camera, so *Front*
looks along +Y at the side facing -Y. The ribbon's view buttons, the default
camera and the navigation cube (:mod:`.ui.nav_cube`) all read this table.
"""

from __future__ import annotations

import math
from functools import lru_cache
from itertools import product
from typing import Optional

import numpy as np

#: ``{name: (direction to the camera, up)}`` of the ribbon's view buttons.
VIEWS = {
    "front": ((0, -1, 0), (0, 0, 1)),
    "back": ((0, 1, 0), (0, 0, 1)),
    "left": ((-1, 0, 0), (0, 0, 1)),
    "right": ((1, 0, 0), (0, 0, 1)),
    "top": ((0, 0, 1), (0, 1, 0)),
    "bottom": ((0, 0, -1), (0, -1, 0)),
}

#: The default view: from the front, right and above.
HOME = ((1, -1, 1), (0, 0, 1))

_NAMES = {direction: name for name, (direction, _) in VIEWS.items()}

#: Half width of a face's straight side and of its cut corner, for a cube
#: spanning -1 to 1: the bevels between them are the edge and corner parts.
_SIDE, _CUT = 0.76, 0.52


def unit(vector) -> np.ndarray:
    v = np.asarray(vector, dtype=float)
    return v / np.linalg.norm(v)


def frame(direction, up) -> np.ndarray:
    """The view's axes as rows: right, up and towards the camera."""
    d = unit(direction)
    right = unit(np.cross(up, d))
    return np.array([right, np.cross(d, right), d])


def view_up(direction) -> tuple:
    """The up vector to look from ``direction`` with: the table's for a named
    view, +Z otherwise."""
    name = _NAMES.get(tuple(int(np.sign(x)) for x in direction))
    return VIEWS[name][1] if name else (0, 0, 1)


def is_flat(bounds) -> bool:
    """Whether ``bounds`` (xmin, xmax, ymin, ...) is a sheet in the XY plane."""
    dx, dy, dz = (bounds[i + 1] - bounds[i] for i in (0, 2, 4))
    return min(dx, dy) > 0 and dz <= 1e-9 * max(dx, dy)


def rotate(view: np.ndarray, axis: str, degrees: float) -> np.ndarray:
    """``view`` (from :func:`frame`) with the camera moved around it:
    ``"right"`` and ``"up"`` walk the camera that way round the model,
    ``"roll"`` turns the picture anticlockwise."""
    right, up, towards = view
    a = math.radians(degrees)
    c, s = math.cos(a), math.sin(a)
    if axis == "right":
        return np.array([c * right - s * towards, up, c * towards + s * right])
    if axis == "up":
        return np.array([right, c * up - s * towards, c * towards + s * up])
    if axis == "roll":
        return np.array([c * right - s * up, c * up + s * right, towards])
    raise ValueError(f"axis must be 'right', 'up' or 'roll', got {axis!r}")


def between(start: np.ndarray, end: np.ndarray, t: float) -> np.ndarray:
    """The frame a fraction ``t`` of the shortest turn from ``start`` to ``end``."""
    turn = end.T @ start
    angle = math.acos(max(-1.0, min(1.0, (np.trace(turn) - 1.0) / 2.0)))
    if angle < 1e-9 or t >= 1.0:
        return end.copy()
    if math.pi - angle < 1e-5:  # half turn: the skew part vanishes
        values, vectors = np.linalg.eigh((turn + turn.T) / 2.0)
        axis = vectors[:, int(np.argmax(values))]
    else:
        axis = np.array(
            [
                turn[2, 1] - turn[1, 2],
                turn[0, 2] - turn[2, 0],
                turn[1, 0] - turn[0, 1],
            ]
        ) / (2.0 * math.sin(angle))
    k = np.array(
        [[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]]
    )
    a = angle * t
    step = np.eye(3) + math.sin(a) * k + (1.0 - math.cos(a)) * (k @ k)
    return start @ step.T


# -- the cube -----------------------------------------------------------------------
@lru_cache(maxsize=1)
def cube_parts() -> dict[tuple, np.ndarray]:
    """``{direction: polygon}`` of the cube's 6 faces, 12 edges and 8 corners.

    A direction has one, two or three non-zero entries of ±1; the polygon's
    points run anticlockwise seen from outside.
    """
    vertices = [
        np.array(p, dtype=float) * signs
        for signs in product((1, -1), repeat=3)
        for p in (
            (1, _SIDE, _CUT),
            (1, _CUT, _SIDE),
            (_SIDE, 1, _CUT),
            (_CUT, 1, _SIDE),
            (_SIDE, _CUT, 1),
            (_CUT, _SIDE, 1),
        )
    ]
    points = np.array(vertices)
    parts = {}
    for direction in product((-1, 0, 1), repeat=3):
        if not any(direction):
            continue
        reach = points @ np.array(direction, dtype=float)
        face = points[reach > reach.max() - 1e-9]
        right, up, _ = frame(direction, view_up(direction))
        centred = face - face.mean(axis=0)
        order = np.argsort(np.arctan2(centred @ up, centred @ right))
        parts[direction] = face[order]
    return parts


def part_name(direction) -> str:
    """``"front"``, ``"top front right"``: a part's faces, top or bottom first."""
    x, y, z = direction
    names = [
        _NAMES[part] for part in ((0, 0, z), (0, y, 0), (x, 0, 0)) if part in _NAMES
    ]
    return " ".join(names)


#: Half the height of the cube's square viewport, in cube units.
SPAN = 2.5


def _arrow(sign: int) -> list:
    """A curved arrow at the upper left (``sign`` -1) or right (+1)."""

    def at(radius, degrees):
        a = math.radians(degrees)
        return (
            0.5 + sign * radius * math.cos(a) / 284,
            0.5 + radius * math.sin(a) / 284,
        )

    sweep = [72 - i * 27 / 8 for i in range(9)]
    return (
        [at(124, a) for a in sweep]
        + [at(134, 45), at(117, 32), at(98, 45)]
        + [at(106, a) for a in reversed(sweep)]
    )


def _loop(turn: int) -> list:
    """Half of the double arrow that flips to the opposite side."""
    out = []

    def at(rx, ry, degrees):
        a = math.radians(degrees)
        return (
            (247 + turn * rx * math.cos(a)) / 284,
            (256 + turn * ry * math.sin(a)) / 284,
        )

    sweep = [15 + i * 125 / 10 for i in range(11)]
    out += [at(26, 15, a) for a in sweep]
    out += [at(31, 20, 140), at(23, 10, 178), at(11, 3, 140)]
    out += [at(17, 8, a) for a in reversed(sweep)]
    return out


def _pixels(*points) -> list:
    """Points read off a 284-pixel drawing, y down, as fractions, y up."""
    return [(x / 284, 1 - y / 284) for x, y in points]


#: ``{button: polygons}`` around the cube, in fractions of its viewport.
BUTTONS: dict[str, list] = {
    "home": [
        _pixels(
            (10, 28), (33, 9), (41, 16), (41, 11), (47, 11), (47, 21), (56, 28),
            (49, 28), (49, 45), (38, 45), (38, 34), (28, 34), (28, 45), (17, 45),
            (17, 28),
        )
    ],
    "up": [_pixels((142, 10), (118, 36), (166, 36))],
    "down": [_pixels((118, 248), (166, 248), (142, 274))],
    "left": [_pixels((10, 142), (36, 118), (36, 166))],
    "right": [_pixels((274, 142), (248, 118), (248, 166))],
    "roll left": [_arrow(-1)],
    "roll right": [_arrow(1)],
    "opposite": [_loop(1), _loop(-1)],
    "menu": [
        _pixels((230, 234), (265, 234), (265, 240), (230, 240)),
        _pixels((230, 245), (265, 245), (247.5, 262)),
    ],
}  # fmt: skip


def inside(polygon, x: float, y: float) -> bool:
    """Whether ``(x, y)`` is inside ``polygon`` (even-odd rule)."""
    hit = False
    for (x0, y0), (x1, y1) in zip(polygon, [*polygon[1:], polygon[0]]):
        if (y0 > y) != (y1 > y) and x < x0 + (y - y0) * (x1 - x0) / (y1 - y0):
            hit = not hit
    return hit


def pick(view: np.ndarray, x: float, y: float) -> Optional[object]:
    """What is at ``(x, y)`` (fractions of the viewport, y up): a button's
    name, a cube part's direction, or ``None``."""
    for name, polygons in BUTTONS.items():
        # A small target: its whole bounding box counts.
        points = [p for polygon in polygons for p in polygon]
        xs, ys = zip(*points)
        if name.startswith("roll"):
            if inside(polygons[0], x, y):
                return name
        elif min(xs) <= x <= max(xs) and min(ys) <= y <= max(ys):
            return name
    px, py = (2 * x - 1) * SPAN, (2 * y - 1) * SPAN
    for direction, polygon in cube_parts().items():
        if np.dot(direction, view[2]) <= 1e-6:
            continue  # facing away
        if inside([(p @ view[0], p @ view[1]) for p in polygon], px, py):
            return direction
    return None
