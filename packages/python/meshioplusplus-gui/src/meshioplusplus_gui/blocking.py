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


def edge_distribution(
    length: float, n: int, *, bias: float = 1.0, symmetric: bool = False
):
    """Node stations along ``[0, length]`` with uniform, one-sided, or symmetric bias (20.20.2)."""
    n = int(n)
    if n < 1 or length <= 0 or bias <= 0:
        raise ValueError("n >= 1, length > 0 and bias > 0 required")
    u = np.linspace(0.0, 1.0, n + 1)
    if symmetric:
        half = np.where(
            u <= 0.5,
            0.5 * (2.0 * u) ** float(bias),
            1.0 - 0.5 * (2.0 * (1.0 - u)) ** float(bias),
        )
        return half * float(length)
    return (u ** float(bias)) * float(length)


def ogrid_template(inner_r: float, outer_r: float, *, n_circ: int = 16, n_rad: int = 4):
    """Generate a 4-sector annulus O-grid block layout with linked circumferential edges (20.20.3)."""
    if n_circ < 4 or n_circ % 4 != 0:
        raise ValueError("n_circ must be a positive multiple of 4")
    if outer_r <= inner_r or inner_r <= 0:
        raise ValueError("require 0 < inner_r < outer_r")
    per_sector = n_circ // 4
    blocks = [Block(f"sector_{k}", (per_sector, int(n_rad), 1)) for k in range(4)]
    links = [(f"sector_{k}", 1, f"sector_{(k + 1) % 4}", 1) for k in range(4)]
    return {
        "blocks": blocks,
        "links": links,
        "inner_r": float(inner_r),
        "outer_r": float(outer_r),
    }


def conflict_chain(blocks, links, locked: set[tuple[str, int]] = frozenset()):
    """Find shortest propagation chain between conflicting locked edge counts (20.20.2)."""
    from collections import deque

    by = {b.name: b for b in blocks}
    adj: dict[tuple[str, int], list[tuple[str, int]]] = {}
    for a, ia, b, ib in links:
        adj.setdefault((a, ia), []).append((b, ib))
        adj.setdefault((b, ib), []).append((a, ia))

    locked_nodes = sorted(locked)
    for i, start in enumerate(locked_nodes):
        s_div = by[start[0]].divisions[start[1]]
        q = deque([(start, [start])])
        seen = {start}
        while q:
            cur, path = q.popleft()
            if cur in locked and cur != start:
                c_div = by[cur[0]].divisions[cur[1]]
                if c_div != s_div:
                    return path
            for nxt in adj.get(cur, ()):
                if nxt not in seen:
                    seen.add(nxt)
                    q.append((nxt, path + [nxt]))
    return []
