"""Structured block checks and sweep layer planning (no Qt)."""

from __future__ import annotations

import numpy as np


class Block:
    """Hexahedral block with divisions ``(ni, nj, nk)`` and a name."""

    def __init__(self, name, divisions):
        if any(d < 1 for d in divisions):
            raise ValueError("divisions must be positive")
        self.name, self.divisions = name, tuple(int(d) for d in divisions)

    @property
    def cells(self):
        return int(np.prod(self.divisions))


def link_check(blocks, links):
    """``links``: ``(block_a, axis_a, block_b, axis_b)`` pairs of edges that
    must have equal divisions (a shared face). Returns the mismatches."""
    by = {b.name: b for b in blocks}
    return [
        (a, ia, b, ib, by[a].divisions[ia], by[b].divisions[ib])
        for a, ia, b, ib in links
        if by[a].divisions[ia] != by[b].divisions[ib]
    ]


def propagate(blocks, links):
    """Set linked edges to the larger of their divisions until stable."""
    by = {b.name: b for b in blocks}
    changed = True
    while changed:
        changed = False
        for a, ia, b, ib in links:
            da, db = by[a].divisions[ia], by[b].divisions[ib]
            if da != db:
                m = max(da, db)
                for blk, ax in ((by[a], ia), (by[b], ib)):
                    d = list(blk.divisions)
                    d[ax] = m
                    blk.divisions = tuple(d)
                changed = True
    return blocks


def total_cells(blocks):
    return sum(b.cells for b in blocks)


def sweep_layers(length, first, ratio, max_layers=1000):
    """Layer thicknesses along a sweep with geometric growth that fill
    ``length`` exactly (the last layer is shortened if needed)."""
    if first <= 0 or ratio <= 0 or length <= 0:
        raise ValueError("positive length, first and ratio required")
    out, total = [], 0.0
    t = first
    while total < length - 1e-12 and len(out) < max_layers:
        t = min(t, length - total)
        out.append(t)
        total += t
        t *= ratio
    return out
