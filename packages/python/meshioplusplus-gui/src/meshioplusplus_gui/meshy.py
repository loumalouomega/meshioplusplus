"""Meshy, the assistant's mascot: the bunny of the meshio++ logo, redrawn with
a large head so that its face reads at the size of an icon.

No Qt here. :func:`draw` returns one SVG picture of a mood at a moment, and
:func:`mood_after` says what an answer that ended leaves Meshy in. It mirrors
what the chat already shows and says nothing of its own.
"""

from __future__ import annotations

import math
from typing import NamedTuple, Optional

__all__ = ["MOODS", "Mood", "draw", "mood_after"]

#: The logo's colours, at the feet and at the tips of the ears.
_BLUE, _TEAL = (31, 78, 121), (46, 196, 182)
_INK = "#12344f"
_SIZE = 96

#: ``{part: (points, how many of them make the outline, triangles)}``, back to
#: front, on a square of 96 with y down.
_PARTS = {
    "body": (
        [
            (44, 52),
            (54, 43),
            (67, 40),
            (80, 46),
            (88, 59),
            (86, 76),
            (76, 88),
            (58, 90),
            (40, 90),
            (25, 89),
            (28, 79),
            (31, 66),
            (66, 57),
            (75, 71),
            (57, 72),
            (42, 76),
        ],
        12,
        [
            (0, 1, 12),
            (0, 11, 15),
            (0, 12, 14),
            (0, 14, 15),
            (1, 2, 12),
            (2, 3, 12),
            (3, 4, 12),
            (4, 5, 13),
            (4, 12, 13),
            (5, 6, 13),
            (6, 7, 14),
            (6, 13, 14),
            (7, 8, 15),
            (7, 14, 15),
            (8, 9, 10),
            (8, 10, 15),
            (10, 11, 15),
            (12, 13, 14),
        ],
    ),
    "tail": (
        [(85, 68), (90, 65), (95, 69), (94, 76), (88, 79), (84, 75), (90, 72)],
        6,
        [(0, 1, 6), (0, 5, 6), (1, 2, 6), (2, 3, 6), (3, 4, 6), (4, 5, 6)],
    ),
    "head": (
        [
            (17, 42),
            (26, 36),
            (46, 36),
            (55, 42),
            (58, 54),
            (53, 66),
            (43, 72),
            (29, 72),
            (19, 66),
            (14, 54),
            (36, 46),
            (36, 58),
        ],
        10,
        [
            (0, 1, 10),
            (0, 9, 10),
            (1, 2, 10),
            (2, 3, 10),
            (3, 4, 10),
            (4, 5, 11),
            (4, 10, 11),
            (5, 6, 11),
            (6, 7, 11),
            (7, 8, 11),
            (8, 9, 11),
            (9, 10, 11),
        ],
    ),
    "left": (
        [(23, 39), (16, 26), (13, 11), (18, 3), (25, 8), (30, 21), (33, 37), (22, 20)],
        7,
        [(0, 1, 5), (0, 5, 6), (1, 2, 7), (1, 5, 7), (2, 3, 4), (2, 4, 7), (4, 5, 7)],
    ),
    "right": (
        [(39, 37), (40, 21), (45, 6), (52, 2), (56, 11), (54, 25), (49, 39), (48, 18)],
        7,
        [(0, 1, 5), (0, 5, 6), (1, 2, 7), (1, 5, 7), (2, 3, 4), (2, 4, 7), (4, 5, 7)],
    ),
}
#: Where an ear turns.
_EAR_ROOTS = {"left": (28, 38), "right": (44, 38)}


class Mood(NamedTuple):
    """A face: how the ears stand (degrees outwards) and what the eyes, mouth
    and the sign beside the head show."""

    left: float
    right: float
    eyes: str  # open, wide, happy or sad
    mouth: str  # smile, small, talk, flat, open or frown
    sign: str = ""


MOODS = {
    "idle": Mood(0, 0, "open", "smile"),
    "thinking": Mood(0, 26, "open", "small", "dots"),
    "writing": Mood(6, 6, "open", "talk", "pencil"),
    "working": Mood(-6, -6, "wide", "flat", "mesh"),
    "asking": Mood(-10, -10, "wide", "open", "alert"),
    "done": Mood(10, 10, "happy", "smile", "stars"),
    "error": Mood(100, 104, "sad", "frown", "cross"),
}


def mood_after(entries: list, stopped: bool) -> str:
    """The mood once an answer has ended, from the entries of the chat."""
    if stopped:
        return "idle"
    for entry in reversed(entries):
        if entry["kind"] == "user":
            break
        if entry["kind"] == "note" and entry.get("level") == "error":
            return "error"
    return "done"


def _color(y: float, lift: float) -> str:
    """The logo's gradient over the height, ``lift`` towards white."""
    part = min(1.0, max(0.0, 1 - y / 90))
    mixed = (a + (b - a) * part for a, b in zip(_BLUE, _TEAL))
    return "#" + "".join(f"{round(c + (255 - c) * lift):02x}" for c in mixed)


def _part(name: str) -> str:
    points, outline, triangles = _PARTS[name]
    lift = 0.0 if name in ("body", "tail") else 0.1
    ring = " ".join(f"{x},{y}" for x, y in points[:outline])
    out = [f'<polygon points="{ring}" fill="#fff" stroke="#fff" stroke-width="2.6"/>']
    for triangle in triangles:
        corners = [points[i] for i in triangle]
        color = _color(sum(y for _, y in corners) / 3, lift)
        text = " ".join(f"{x},{y}" for x, y in corners)
        out.append(f'<polygon points="{text}" fill="{color}"/>')
    return (
        '<g stroke="#fff" stroke-width="0.9" stroke-linejoin="round">'
        + "".join(out)
        + "</g>"
    )


_DRAWN = {name: _part(name) for name in _PARTS}


def _line(path: str, width: float = 2.6, color: str = "#fff") -> str:
    return (
        f'<path d="{path}" fill="none" stroke="{color}" stroke-width="{width}" '
        'stroke-linecap="round" stroke-linejoin="round"/>'
    )


def _eyes(kind: str, lid: float, look: tuple) -> str:
    if kind == "happy":
        path = "M19 52Q25.5 43 32 52M40 52Q46.5 43 53 52"
        return _line(path, 7, _color(46, 0.1)) + _line(path, 3.6)
    wide, tall = (7.4, 8.4) if kind == "wide" else (6.6, 7.8)
    out = []
    for x in (25.5, 46.5):
        out.append(
            f'<ellipse cx="{x}" cy="49" rx="{wide}" ry="{tall * lid:.2f}" fill="#fff"/>'
        )
        if lid > 0.5:
            px, py = x + look[0], 49.5 + look[1]
            out.append(
                f'<ellipse cx="{px:.2f}" cy="{py:.2f}" rx="4" ry="5" fill="{_INK}"/>'
                f'<circle cx="{px - 1.3:.2f}" cy="{py - 1.9:.2f}" r="1.5" fill="#fff"/>'
            )
    if kind == "sad":
        # Lids that slope down to the outside.
        lids = "M15 47L34 38L14 38ZM57 47L38 38L58 38Z"
        out.append(f'<path d="{lids}" fill="{_color(42, 0.1)}"/>')
    return "".join(out)


def _mouth(kind: str, talk: float) -> str:
    out = (
        '<polygon points="28,59 36,55.5 44,59 47,65 43,70.5 29,70.5 25,65" '
        'fill="#e4f7f5"/>'
        f'<polygon points="32.5,57.5 39.5,57.5 36,61.5" fill="{_INK}"/>'
    )
    strokes = {
        "smile": "M30 64Q33 68 36 64.5Q39 68 42 64",
        "flat": "M32 66H40",
        "frown": "M31 68Q36 62.5 41 68",
    }
    if kind in strokes:
        return out + _line(strokes[kind], 2, _INK)
    rx, ry = {"small": (1.9, 1.9), "talk": (4.2, 0.7 + 2.2 * talk), "open": (3, 3.2)}[
        kind
    ]
    return out + f'<ellipse cx="36" cy="66.3" rx="{rx}" ry="{ry:.2f}" fill="{_INK}"/>'


def _sign(kind: str, t: float) -> str:
    """The small sign above the back; ``t`` in seconds moves it."""
    bright, edge = "#2ec4b6", 'stroke="#fff" stroke-width="1.2" stroke-linejoin="round"'
    if kind == "dots":
        out = []
        for i, x in enumerate((72, 81, 90)):
            y = 25 - 4 * max(0.0, math.sin(4 * t - 0.9 * i))
            out.append(
                f'<circle cx="{x}" cy="{y:.2f}" r="3.2" fill="{bright}" {edge}/>'
            )
        return "".join(out)
    if kind == "pencil":
        dx, dy = 2 * math.sin(9 * t), 1.5 * math.cos(9 * t)
        return (
            f'<g transform="translate({dx:.2f} {dy:.2f})">'
            f'<polygon points="66,34 68,26 84,10 90,16 74,32" fill="{bright}" {edge}/>'
            f'<polygon points="66,34 68,26 74,32" fill="#fff"/>'
            f'<polygon points="66,34 67,30.5 69.5,33" fill="{_INK}"/></g>'
        )
    if kind == "mesh":
        ring = [
            (
                78 + 11 * math.cos(t + k * math.pi / 3),
                22 + 11 * math.sin(t + k * math.pi / 3),
            )
            for k in range(6)
        ]
        out = []
        for k in range(6):
            (ax, ay), (bx, by) = ring[k], ring[(k + 1) % 6]
            color = _color(12 * k, 0.1)
            out.append(
                f'<polygon points="78,22 {ax:.2f},{ay:.2f} {bx:.2f},{by:.2f}" '
                f'fill="{color}" {edge}/>'
            )
        return "".join(out)
    if kind == "alert":
        return (
            f'<polygon points="78,8 92,33 64,33" fill="#e8a81c" {edge}/>'
            + _line("M78 17V24.5", 3.2)
            + '<circle cx="78" cy="29" r="1.8" fill="#fff"/>'
        )
    if kind == "stars":
        out = []
        for x, y, r, phase in ((78, 18, 8, 0), (66, 31, 4.5, 2), (89, 31, 4, 4)):
            r *= 0.85 + 0.15 * math.cos(6 * t + phase)
            points = " ".join(
                f"{x + q * math.sin(a * math.pi / 4):.2f},{y - q * math.cos(a * math.pi / 4):.2f}"
                for a, q in enumerate((r, r * 0.38) * 4)
            )
            out.append(f'<polygon points="{points}" fill="{bright}" {edge}/>')
        return "".join(out)
    if kind == "cross":
        path = "M74 12L86 24M86 12L74 24"
        return _line(path, 7.2) + _line(path, 4.6, "#d9483b")
    return ""


def draw(mood: str = "idle", t: Optional[float] = None, look: float = 0.0) -> str:
    """Meshy as SVG text. ``t`` is the seconds since the mood began, or
    ``None`` for a still picture; ``look`` turns the eyes, -1 to 1."""
    face = MOODS[mood]
    still, t = t is None, t or 0.0
    lid, talk, lean, dx, dy = 1.0, 0.7, 0.0, 0.0, 0.0
    left, right = face.left, face.right
    gaze = {"thinking": (1.6, -2.0), "writing": (1.2, 1.6), "error": (0, 1.5)}.get(
        mood, (1.8 * look, 0.0)
    )
    if mood == "asking":
        lean = -7.0
    if not still:
        dy = 0.8 * math.sin(2 * t)  # breathing
        if t % 4.6 > 4.45:
            lid = 0.12
        if mood == "idle" and t % 7 > 6.4:
            right += 14 * math.sin((t % 7 - 6.4) / 0.6 * math.pi)  # an ear twitches
        elif mood == "writing":
            talk = 0.5 + 0.5 * math.sin(13 * t)
        elif mood == "working":
            left += 4 * math.sin(7 * t)
            right -= 4 * math.sin(7 * t)
        elif mood == "asking" and t < 0.6:
            lean *= t / 0.6
        elif mood == "done" and t < 0.9:
            dy = -7 * abs(math.sin(t / 0.45 * math.pi))  # two hops
        elif mood == "error" and t < 0.45:
            dx = 2 * math.sin(t / 0.45 * 4 * math.pi)
    ears = "".join(
        f'<g transform="rotate({angle:.2f} {_EAR_ROOTS[name][0]} {_EAR_ROOTS[name][1]})">'
        f"{_DRAWN[name]}</g>"
        for name, angle in (("left", -left), ("right", right))
    )
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="-4 -4 {_SIZE + 8} {_SIZE + 4}">'
        f'<g transform="translate({dx:.2f} {dy:.2f})">{_DRAWN["tail"]}{_DRAWN["body"]}'
        f'<g transform="rotate({lean:.2f} 36 70)">{ears}{_DRAWN["head"]}'
        f"{_eyes(face.eyes, lid, gaze)}{_mouth(face.mouth, talk)}</g></g>"
        f"{_sign(face.sign, t)}</svg>"
    )
