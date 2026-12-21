"""Mesh surgery log with set-preservation checks (no Qt)."""

from __future__ import annotations


def boundary_loops(cells):
    """Closed free-edge loops of a triangle/polygon surface (node tuples)."""
    count = {}
    for c in cells:
        for k in range(len(c)):
            a, b = int(c[k]), int(c[(k + 1) % len(c)])
            count.setdefault((min(a, b), max(a, b)), []).append((a, b))
    nxt = {}
    for e, owners in count.items():
        if len(owners) == 1:
            a, b = owners[0]
            nxt.setdefault(a, []).append(b)
    loops, seen = [], set()
    for start in sorted(nxt):
        if start in seen:
            continue
        loop, cur = [start], start
        seen.add(start)
        while True:
            options = [n for n in nxt.get(cur, []) if n not in seen or n == start]
            if not options:
                break
            cur = options[0]
            if cur == start:
                loops.append(loop)
                break
            loop.append(cur)
            seen.add(cur)
    return loops


def fill_hole(loop):
    """Fan triangulation of a boundary loop."""
    return [(loop[0], loop[i], loop[i + 1]) for i in range(1, len(loop) - 1)]


def preserved(before, after):
    """Named sets that lost or changed members, as ``{set: (lost, gained)}``."""
    out = {}
    for name in sorted(set(before) | set(after)):
        a, b = set(before.get(name, ())), set(after.get(name, ()))
        if a != b:
            out[name] = (sorted(a - b), sorted(b - a))
    return out


class RepairLog:
    def __init__(self):
        self.steps = []

    def record(self, op, **params):
        self.steps.append(dict(op=op, **params))
        return len(self.steps)

    def undo(self):
        return self.steps.pop() if self.steps else None

    def replay(self, handlers, state):
        for s in self.steps:
            state = handlers[s["op"]](
                state, **{k: v for k, v in s.items() if k != "op"}
            )
        return state


def build_repair_patch(seed_cells, adj, *, rings=1, locked_nodes=()):
    """Grow a repair patch around ``seed_cells`` while recording locked nodes (20.22.1)."""
    patch = set(int(c) for c in seed_cells)
    front = set(patch)
    for _ in range(max(0, int(rings))):
        nxt = {int(nb) for c in front for nb in adj.get(c, ())} - patch
        patch |= nxt
        front = nxt
    return {
        "cells": sorted(patch),
        "locked_nodes": sorted(int(n) for n in locked_nodes),
    }


def rank_candidates(candidates):
    """Rank repair alternatives by worst quality (desc), deviation (asc), count (asc) (20.22.3)."""
    return sorted(
        candidates,
        key=lambda c: (
            -float(c.get("min_quality", 0.0)),
            float(c.get("max_deviation", 0.0)),
            int(c.get("element_count", 0)),
        ),
    )
