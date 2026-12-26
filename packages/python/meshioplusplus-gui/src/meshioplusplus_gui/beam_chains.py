"""Frames along chains of line elements (roadmap 20.26.2).  No Qt."""

from __future__ import annotations

import numpy as np


def chains(lines) -> list:
    """Node chains of ``(n, 2)`` line cells, broken at ends and junctions.
    Each entry is ``(nodes, cell_indices, reversed_flags)``; a cell is
    reversed when its own node order runs against the chain."""
    lines = [tuple(int(v) for v in c) for c in lines]
    at: dict = {}
    for i, (a, b) in enumerate(lines):
        at.setdefault(a, []).append(i)
        at.setdefault(b, []).append(i)
    used: set = set()
    out = []
    # ends and junctions first, then closed loops
    starts = [n for n, c in at.items() if len(c) != 2] + list(at)
    for start in starts:
        for first in at[start]:
            if first in used:
                continue
            nodes, cells, flags = [start], [], []
            cell, node = first, start
            while cell is not None and cell not in used:
                used.add(cell)
                a, b = lines[cell]
                flags.append(a != node)
                node = b if a == node else a
                nodes.append(node)
                cells.append(cell)
                nxt = [c for c in at[node] if c not in used]
                cell = nxt[0] if len(at[node]) == 2 and nxt else None
            out.append((nodes, cells, flags))
    return out


def _unit(v):
    n = np.linalg.norm(v)
    return v / n if n > 0 else v


def chain_frames(
    points,
    lines,
    *,
    up=(0.0, 0.0, 1.0),
    roll_deg=None,
    offset=(0.0, 0.0),
    releases=None,
    twist_limit_deg: float = 30.0,
) -> list:
    """One frame per member, carried from the start of each chain.

    The start frame takes ``up`` projected off the first member; it is then
    parallel transported and turned by the member's roll (``roll_deg`` maps
    cell index to degrees). ``offset`` moves the insertion point along the
    local ``y`` and ``z``; ``releases`` maps cell index to released degrees of
    freedom. A member is ``twisted`` when its frame turns more than the limit
    against the transported one, and ``reversed`` when it runs against its
    chain."""
    pts = np.asarray(points, float)
    pts = np.pad(pts, ((0, 0), (0, 3 - pts.shape[1])))
    roll_deg, releases = roll_deg or {}, releases or {}
    out = []
    for k, (nodes, cells, flags) in enumerate(chains(lines)):
        previous = None
        last_roll = 0.0
        for j, cell in enumerate(cells):
            x = _unit(pts[nodes[j + 1]] - pts[nodes[j]])
            if previous is None:
                seed = np.asarray(up, float)
                if np.linalg.norm(np.cross(seed, x)) < 1e-6:
                    seed = np.array([0.0, 1.0, 0.0])
                z = _unit(seed - (seed @ x) * x)
            else:
                z = _unit(previous - (previous @ x) * x)
            roll = np.radians(float(roll_deg.get(cell, 0.0)))
            y = np.cross(z, x)
            turned = np.cos(roll) * z + np.sin(roll) * y
            y = np.cross(turned, x)
            twist = abs(np.degrees(roll) - last_roll)
            origin = (pts[nodes[j]] + pts[nodes[j + 1]]) / 2
            origin = origin + offset[0] * y + offset[1] * turned
            out.append(
                dict(
                    chain=k,
                    cell=cell,
                    origin=origin,
                    x=x,
                    y=y,
                    z=turned,
                    reversed=bool(flags[j]),
                    twisted=bool(j > 0 and twist > twist_limit_deg),
                    releases=list(releases.get(cell, ())),
                )
            )
            previous = z
            last_roll = np.degrees(roll)
    return out
