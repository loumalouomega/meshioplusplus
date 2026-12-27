"""Block-structured topology for mapped quad and hex meshes (roadmap 20.20).
No Qt.

Blocks are quads or hexahedra over named vertices (VTK corner order).  An edge
carries its division count and bias; edges opposite each other in a block must
match, so counts live on *chains* of parallel edges.
"""

from __future__ import annotations

from collections import deque

import numpy as np

import meshioplusplus as mio

from .blocking import edge_distribution

_QUAD_DIRS = [[(0, 1), (3, 2)], [(0, 3), (1, 2)]]
_HEX_DIRS = [
    [(0, 1), (3, 2), (4, 5), (7, 6)],
    [(0, 3), (1, 2), (4, 7), (5, 6)],
    [(0, 4), (1, 5), (2, 6), (3, 7)],
]


def _key(a, b):
    return (min(a, b), max(a, b))


class Blocking:
    def __init__(self):
        self.vertices: list = []
        self.blocks: dict = {}
        self.specs: dict = {}  # edge -> {count, bias, symmetric, table, locked}
        self.arcs: dict = {}  # edge -> mid point of a circular arc
        self.periodic: list = []

    # -- building -------------------------------------------------------------------
    def vertex(self, point, tol: float = 1e-9) -> int:
        p = np.zeros(3)
        p[: len(point)] = point
        for i, q in enumerate(self.vertices):
            if np.linalg.norm(p - q) <= tol:
                return i
        self.vertices.append(p)
        return len(self.vertices) - 1

    def add_block(self, name, corners):
        if name in self.blocks:
            raise ValueError(f"block {name!r} exists")
        if len(corners) not in (4, 8):
            raise ValueError("a block has 4 (quad) or 8 (hexahedron) corners")
        ids = [
            c if isinstance(c, (int, np.integer)) else self.vertex(c) for c in corners
        ]
        if len(set(ids)) != len(ids):
            raise ValueError("block corners must differ")
        self.blocks[name] = [int(i) for i in ids]
        return name

    def from_faces(self, name, bottom, top):
        """A hexahedron between two opposite quads."""
        return self.add_block(name, [*bottom, *top])

    def from_sections(self, name, sections):
        """A chain of hexahedra through a stack of quads."""
        if len(sections) < 2:
            raise ValueError("a stack needs two sections")
        return [
            self.from_faces(f"{name}-{k}", sections[k], sections[k + 1])
            for k in range(len(sections) - 1)
        ]

    def directions(self, name):
        return _QUAD_DIRS if len(self.blocks[name]) == 4 else _HEX_DIRS

    def edges(self):
        out = {}
        for name, ids in self.blocks.items():
            for axis, pairs in enumerate(self.directions(name)):
                for a, b in pairs:
                    out.setdefault(_key(ids[a], ids[b]), []).append((name, axis))
        return out

    def spec(self, a, b) -> dict:
        return self.specs.get(_key(a, b), {})

    def chains(self) -> list:
        """Groups of edges that must have the same count."""
        near: dict = {}
        for name, ids in self.blocks.items():
            for pairs in self.directions(name):
                keys = [_key(ids[a], ids[b]) for a, b in pairs]
                for k in keys:
                    near.setdefault(k, set()).update(x for x in keys if x != k)
        for a, b in self.periodic:
            near.setdefault(a, set()).add(b)
            near.setdefault(b, set()).add(a)
        seen, out = set(), []
        for start in sorted(near):
            if start in seen:
                continue
            chain, queue = [], deque([start])
            seen.add(start)
            while queue:
                edge = queue.popleft()
                chain.append(edge)
                for nxt in sorted(near[edge]):
                    if nxt not in seen:
                        seen.add(nxt)
                        queue.append(nxt)
            out.append(chain)
        return out

    def chain_of(self, a, b):
        key = _key(a, b)
        for chain in self.chains():
            if key in chain:
                return chain
        raise KeyError(f"no edge {key}")

    def set_count(self, a, b, count: int, *, locked: bool = False) -> list:
        """Give an edge a count and copy it along its chain; a locked edge of
        the chain with another count refuses it."""
        if count < 1:
            raise ValueError("a count is at least 1")
        chain = self.chain_of(a, b)
        clash = [
            e
            for e in chain
            if e != _key(a, b)
            and self.specs.get(e, {}).get("locked")
            and self.specs[e]["count"] != count
        ]
        if clash:
            raise CountConflict(self.conflict_path(_key(a, b), clash[0]), count)
        for e in chain:
            spec = self.specs.setdefault(e, {})
            spec["count"] = int(count)
        self.specs[_key(a, b)]["locked"] = locked or self.specs[_key(a, b)].get(
            "locked", False
        )
        return chain

    def set_bias(self, a, b, bias=1.0, *, symmetric=False, table=None):
        """One-sided or symmetric bias, or explicit stations in ``[0, 1]``,
        from the lower vertex id to the higher."""
        spec = self.specs.setdefault(_key(a, b), {})
        if table is not None:
            t = np.asarray(table, float)
            if t[0] != 0 or t[-1] != 1 or np.any(np.diff(t) <= 0):
                raise ValueError("a table rises from 0 to 1")
            self.set_count(a, b, len(t) - 1)
        elif bias <= 0:
            raise ValueError("the bias must be positive")
        spec.update(bias=float(bias), symmetric=bool(symmetric), table=table)

    def conflict_path(self, first, second) -> list:
        """The shortest run of parallel edges linking two locked edges."""
        near: dict = {}
        for name, ids in self.blocks.items():
            for pairs in self.directions(name):
                keys = [_key(ids[a], ids[b]) for a, b in pairs]
                for x, y in zip(keys, keys[1:] + keys[:1]):
                    near.setdefault(x, set()).add(y)
                    near.setdefault(y, set()).add(x)
        queue, seen = deque([[first]]), {first}
        while queue:
            path = queue.popleft()
            if path[-1] == second:
                return path
            for nxt in sorted(near.get(path[-1], ())):
                if nxt not in seen:
                    seen.add(nxt)
                    queue.append(path + [nxt])
        return []

    # -- editing -----------------------------------------------------------------------
    def split_sheet(self, a, b, fraction: float = 0.5) -> list:
        """Split every block of the sheet that crosses the chain of edge
        ``a-b``, so no hanging node appears."""
        if not 0 < fraction < 1:
            raise ValueError("the split fraction is inside (0, 1)")
        chain = set(self.chain_of(a, b))
        cut: dict = {}
        start = _key(a, b)
        # Orient every chain edge like the first one, block by block.
        oriented = {start: (a, b)}
        queue = deque([start])
        while queue:
            edge = queue.popleft()
            for name, ids in self.blocks.items():
                for pairs in self.directions(name):
                    ends = [(ids[x], ids[y]) for x, y in pairs]
                    keys = [_key(*e) for e in ends]
                    if edge in keys:
                        head = ends[keys.index(edge)]
                        forward = head == oriented[edge]
                        for e, k in zip(ends, keys):
                            if k not in oriented:
                                oriented[k] = e if forward else e[::-1]
                                queue.append(k)
        for k, (p, q) in oriented.items():
            if k in chain:
                mid = (1 - fraction) * self.vertices[p] + fraction * self.vertices[q]
                cut[k] = self.vertex(mid)
        new: dict = {}
        for name, ids in list(self.blocks.items()):
            hit = None
            for axis, pairs in enumerate(self.directions(name)):
                if _key(ids[pairs[0][0]], ids[pairs[0][1]]) in chain:
                    hit = (axis, pairs)
            if hit is None:
                new[name] = ids
                continue
            _, pairs = hit
            first, second = list(ids), list(ids)
            for x, y in pairs:
                k = _key(ids[x], ids[y])
                p, _ = oriented[k]
                near_end, far_end = (x, y) if ids[x] == p else (y, x)
                first[far_end] = cut[k]
                second[near_end] = cut[k]
            new[f"{name}a"], new[f"{name}b"] = first, second
        self.blocks = new
        self.specs = {e: s for e, s in self.specs.items() if e not in chain}
        return sorted(new)

    def merge_blocks(self, one, two, name=None) -> str:
        """Join two blocks sharing a whole face (or edge, for quads)."""
        a, b = self.blocks[one], self.blocks[two]
        for axis, pairs in enumerate(self.directions(one)):
            face_hi = [a[y] for _, y in pairs]
            face_lo = [a[x] for x, _ in pairs]
            for this, other in ((face_hi, face_lo), (face_lo, face_hi)):
                if set(this) <= set(b):
                    for other_axis, other_pairs in enumerate(self.directions(two)):
                        lo = [b[x] for x, _ in other_pairs]
                        hi = [b[y] for _, y in other_pairs]
                        for shared, far in ((lo, hi), (hi, lo)):
                            if set(shared) == set(this):
                                match = dict(zip(shared, far))
                                merged = [match.get(v, v) for v in a]
                                name = name or f"{one}+{two}"
                                del self.blocks[one], self.blocks[two]
                                self.blocks[name] = merged
                                return name
        raise ValueError("these blocks share no whole face")

    def collapse_sheet(self, a, b) -> list:
        """Remove the sheet crossed by ``a-b`` and weld its two sides."""
        chain = set(self.chain_of(a, b))
        weld = {}
        for p, q in chain:
            weld[max(p, q)] = min(p, q)
        keep = {}
        for name, ids in self.blocks.items():
            if any(
                _key(ids[x], ids[y]) in chain
                for pairs in self.directions(name)
                for x, y in pairs
            ):
                continue
            keep[name] = [weld.get(v, v) for v in ids]
        if not keep:
            raise ValueError("that would remove every block")
        self.blocks = keep
        return sorted(keep)

    # -- meshing ------------------------------------------------------------------------
    def stations(self, a, b) -> np.ndarray:
        """Points along edge ``a -> b``, from its count and distribution."""
        key = _key(a, b)
        spec = self.specs.get(key, {})
        count = spec.get("count", 1)
        if spec.get("table") is not None:
            t = np.asarray(spec["table"], float)
        else:
            t = edge_distribution(
                1.0,
                count,
                bias=spec.get("bias", 1.0),
                symmetric=spec.get("symmetric", False),
            )
        p, q = self.vertices[key[0]], self.vertices[key[1]]
        if key in self.arcs:
            pts = _arc(p, self.arcs[key], q, t)
        else:
            pts = p + t[:, None] * (q - p)
        return pts if a == key[0] else pts[::-1]

    def count(self, a, b) -> int:
        return self.specs.get(_key(a, b), {}).get("count", 1)

    def _surface(self, ids, loc):
        """Coons interpolation of one quad from its four edge point lists."""
        a, b, c, d = (ids[i] for i in loc)
        bottom, top = self.stations(a, b), self.stations(d, c)
        left, right = self.stations(a, d), self.stations(b, c)
        # Use the edges' own parameters so bias carries across the face.
        ub = _params(bottom)[:, None, None]
        vl = _params(left)[None, :, None]
        ut = _params(top)[:, None, None]
        vr = _params(right)[None, :, None]
        s = (1 - vl) * ub + vl * ut
        t = (1 - ub) * vl + ub * vr
        p00, p10, p11, p01 = (self.vertices[i] for i in (a, b, c, d))
        out = (
            (1 - t) * bottom[:, None, :]
            + t * top[:, None, :]
            + (1 - s) * left[None, :, :]
            + s * right[None, :, :]
            - (
                (1 - s) * (1 - t) * p00
                + s * (1 - t) * p10
                + s * t * p11
                + (1 - s) * t * p01
            )
        )
        return out

    def block_points(self, name):
        ids = self.blocks[name]
        if len(ids) == 4:
            return self._surface(ids, (0, 1, 2, 3))
        bottom = self._surface(ids, (0, 1, 2, 3))
        top = self._surface(ids, (4, 5, 6, 7))
        nk = self.count(ids[0], ids[4])
        w = _params(self.stations(ids[0], ids[4]))
        sides = [
            self.stations(ids[i], ids[j]) for i, j in ((0, 4), (1, 5), (2, 6), (3, 7))
        ]
        out = (1 - w)[None, None, :, None] * bottom[:, :, None, :] + w[
            None, None, :, None
        ] * top[:, :, None, :]
        # Correct for curved vertical edges.
        ni, nj = out.shape[0] - 1, out.shape[1] - 1
        u = np.linspace(0, 1, ni + 1)[:, None, None, None]
        v = np.linspace(0, 1, nj + 1)[None, :, None, None]
        corner_w = [(1 - u) * (1 - v), u * (1 - v), u * v, (1 - u) * v]
        for weight, side, (i, j) in zip(
            corner_w, sides, ((0, 4), (1, 5), (2, 6), (3, 7))
        ):
            straight = self.vertices[ids[i]] + w[:, None] * (
                self.vertices[ids[j]] - self.vertices[ids[i]]
            )
            out = out + weight * (side - straight)[None, None, :, :]
        assert out.shape[2] == nk + 1
        return out

    def mesh(self):
        """The welded mesh of every block, with a ``block`` cell data id."""
        points, cells, ids = [], {4: [], 8: []}, {4: [], 8: []}
        total = 0
        for k, name in enumerate(self.blocks):
            grid = self.block_points(name)
            shape = grid.shape[:-1]
            index = total + np.arange(int(np.prod(shape))).reshape(shape)
            points.append(grid.reshape(-1, 3))
            total += index.size
            if len(shape) == 2:
                c = np.stack(
                    [index[:-1, :-1], index[1:, :-1], index[1:, 1:], index[:-1, 1:]],
                    axis=-1,
                ).reshape(-1, 4)
                cells[4].append(c)
                ids[4].append(np.full(len(c), k))
            else:
                base = [
                    index[:-1, :-1, :-1],
                    index[1:, :-1, :-1],
                    index[1:, 1:, :-1],
                    index[:-1, 1:, :-1],
                ]
                base += [
                    index[:-1, :-1, 1:],
                    index[1:, :-1, 1:],
                    index[1:, 1:, 1:],
                    index[:-1, 1:, 1:],
                ]
                c = np.stack(base, axis=-1).reshape(-1, 8)
                cells[8].append(c)
                ids[8].append(np.full(len(c), k))
        points = np.vstack(points)
        _, first, inverse = np.unique(
            np.round(points, 7), axis=0, return_index=True, return_inverse=True
        )
        points, inverse = points[first], inverse.ravel()
        blocks, data = [], []
        for n, kind in ((4, "quad"), (8, "hexahedron")):
            if cells[n]:
                blocks.append((kind, inverse[np.vstack(cells[n])]))
                data.append(np.concatenate(ids[n]))
        return mio.Mesh(points, blocks, cell_data={"block": data})

    # -- inspection ----------------------------------------------------------------------
    def singular_vertices(self) -> list:
        """Vertices where the block count is not the regular four (quads) on
        the inside of the layout."""
        uses: dict = {}
        for name, ids in self.blocks.items():
            for v in ids:
                uses[v] = uses.get(v, 0) + 1
        boundary = set()
        count: dict = {}
        for name, ids in self.blocks.items():
            if len(ids) == 4:
                for i in range(4):
                    k = _key(ids[i], ids[(i + 1) % 4])
                    count[k] = count.get(k, 0) + 1
        for (a, b), n in count.items():
            if n == 1:
                boundary.update((a, b))
        regular = 4 if all(len(i) == 4 for i in self.blocks.values()) else 8
        return sorted(v for v, n in uses.items() if v not in boundary and n != regular)

    def inspect(self, tolerance: float = 1e-6) -> dict:
        """Duplicate points, hanging nodes and unmatched periodic counts."""
        mesh = self.mesh()
        pts = mesh.points
        duplicates = []
        order = np.argsort(pts[:, 0])
        for i, a in enumerate(order):
            for b in order[i + 1 :]:
                if pts[b, 0] - pts[a, 0] > tolerance:
                    break
                if np.linalg.norm(pts[a] - pts[b]) <= tolerance:
                    duplicates.append((int(a), int(b)))
        edges = set()
        for block in mesh.cells:
            pairs = (
                [(i, (i + 1) % 4) for i in range(4)]
                if block.type == "quad"
                else [e for d in _HEX_DIRS for e in d]
            )
            for row in block.data:
                edges.update(_key(int(row[i]), int(row[j])) for i, j in pairs)
        hanging = []
        for a, b in edges:
            d = pts[b] - pts[a]
            t = (pts - pts[a]) @ d / (d @ d)
            near = (t > tolerance) & (t < 1 - tolerance)
            near &= np.linalg.norm(pts - pts[a] - t[:, None] * d, axis=1) < tolerance
            hanging.extend((int(n), (a, b)) for n in np.flatnonzero(near))
        periodic = [
            (a, b) for a, b in self.periodic if self.count(*a) != self.count(*b)
        ]
        return dict(duplicates=duplicates, hanging=hanging, periodic=periodic)

    def diagram_svg(self, size: int = 480) -> str:
        """Block ids, edges labelled with their counts and bias (plan view)."""
        pts = np.array(self.vertices)[:, :2]
        lo, hi = pts.min(0), pts.max(0)
        scale = (size - 40) / max(float((hi - lo).max()), 1e-12)

        def at(p):
            x, y = (p[:2] - lo) * scale + 20
            return x, size - y

        out = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{size}" height="{size}">'
        ]
        for (a, b), owners in sorted(self.edges().items()):
            path = self.stations(a, b)
            line = " ".join(f"{at(p)[0]:.2f},{at(p)[1]:.2f}" for p in path)
            out.append(f'<polyline points="{line}" fill="none" stroke="black"/>')
            x, y = at(path[len(path) // 2])
            spec = self.specs.get((a, b), {})
            label = f"{spec.get('count', 1)}"
            if spec.get("bias", 1.0) != 1.0:
                label += f" b{spec['bias']:g}"
            out.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="10">{label}</text>')
        for name, ids in self.blocks.items():
            x, y = at(np.mean([self.vertices[i] for i in ids], axis=0))
            out.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="12">{name}</text>')
        return "\n".join(out) + "\n</svg>\n"


class CountConflict(ValueError):
    """A locked count refuses another; ``chain`` leads between the edges."""

    def __init__(self, chain, count):
        super().__init__(f"count {count} conflicts with a locked edge along {chain}")
        self.chain = chain


def _params(points) -> np.ndarray:
    """Normalised arc length of a polyline."""
    length = np.concatenate(
        [[0.0], np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))]
    )
    return length / length[-1]


def _arc(a, mid, b, t):
    """Points at parameters ``t`` on the circle arc from ``a`` through ``mid``."""
    u, v = mid - a, b - a
    n = np.cross(u, v)
    centre = a + np.cross((u @ u) * v - (v @ v) * u, n) / (2 * (n @ n))
    n = n / np.linalg.norm(n)
    start = a - centre
    across = np.cross(n, start)

    def angle(p):
        d = p - centre
        return np.arctan2(d @ across, d @ start) % (2 * np.pi)

    sweep = angle(b)
    if angle(mid) > sweep:
        sweep -= 2 * np.pi
    theta = sweep * t
    return centre + np.cos(theta)[:, None] * start + np.sin(theta)[:, None] * across


def ogrid(
    centre,
    inner,
    outer,
    sectors: int = 4,
    *,
    around: int = 8,
    across: int = 4,
    height: float = 0.0,
    layers: int = 1,
) -> Blocking:
    """An O-grid annulus of ``sectors`` blocks, extruded if ``height``."""
    if not 0 < inner < outer or sectors < 3:
        raise ValueError("require 0 < inner < outer and at least three sectors")
    b = Blocking()
    c = np.zeros(3)
    c[: len(centre)] = centre

    def point(r, a, z):
        return c + (r * np.cos(a), r * np.sin(a), z)

    levels = (0.0, height) if height else (0.0,)
    angle = [2 * np.pi * k / sectors for k in range(sectors + 1)]
    for k in range(sectors):
        corners = []
        for z in levels:
            a0, a1 = angle[k], angle[k + 1]
            corners += [
                point(inner, a0, z),
                point(outer, a0, z),
                point(outer, a1, z),
                point(inner, a1, z),
            ]
        b.add_block(f"sector_{k}", corners)
        ids = b.blocks[f"sector_{k}"]
        for level, z in enumerate(levels):
            offset = 4 * level
            mid = (angle[k] + angle[k + 1]) / 2
            b.arcs[_key(ids[1 + offset], ids[2 + offset])] = point(outer, mid, z)
            b.arcs[_key(ids[0 + offset], ids[3 + offset])] = point(inner, mid, z)
    for k in range(sectors):
        ids = b.blocks[f"sector_{k}"]
        b.set_count(ids[1], ids[2], around)
        b.set_count(ids[0], ids[1], across)
        if height:
            b.set_count(ids[0], ids[4], layers)
    return b


def cgrid(
    radius: float,
    outer: float,
    wake: float,
    *,
    around: int = 8,
    across: int = 4,
    along: int = 8,
) -> Blocking:
    """A C-grid: two quarter blocks ahead of the hole and two wake blocks."""
    if not 0 < radius < outer or wake <= 0:
        raise ValueError("require 0 < radius < outer and a positive wake")
    b = Blocking()

    def p(r, deg):
        a = np.radians(deg)
        return (r * np.cos(a), r * np.sin(a), 0.0)

    for name, a0, a1 in (("front_top", 90, 180), ("front_bottom", 180, 270)):
        b.add_block(name, [p(radius, a0), p(outer, a0), p(outer, a1), p(radius, a1)])
        ids = b.blocks[name]
        b.arcs[_key(ids[1], ids[2])] = np.array(p(outer, (a0 + a1) / 2))
        b.arcs[_key(ids[0], ids[3])] = np.array(p(radius, (a0 + a1) / 2))
    for name, sign in (("wake_top", 1), ("wake_bottom", -1)):
        y_in, y_out = sign * radius, sign * outer
        b.add_block(
            name,
            (
                [(0, y_in, 0), (0, y_out, 0), (wake, y_out, 0), (wake, y_in, 0)]
                if sign > 0
                else [(0, y_out, 0), (0, y_in, 0), (wake, y_in, 0), (wake, y_out, 0)]
            ),
        )
    top, bottom = b.blocks["front_top"], b.blocks["front_bottom"]
    b.set_count(top[1], top[2], around)
    b.set_count(bottom[1], bottom[2], around)
    b.set_count(top[0], top[1], across)
    wt = b.blocks["wake_top"]
    b.set_count(wt[1], wt[2], along)
    return b


def sweep_loops(source, target, stations: int = 5):
    """Interpolate source loops to target loops; reports the first failing
    station when the topology changes on the way."""
    if len(source) != len(target):
        raise ValueError(f"{len(source)} source loops cannot map to {len(target)}")
    for k, (a, b) in enumerate(zip(source, target)):
        if len(a) != len(b):
            raise ValueError(f"loop {k}: {len(a)} points cannot map to {len(b)}")
    from .sketch_geometry import intersect

    out = []
    for s in range(stations):
        t = s / (stations - 1)
        section = [
            (1 - t) * np.asarray(a, float) + t * np.asarray(b, float)
            for a, b in zip(source, target)
        ]
        segs = [
            (k, i, loop[i][:2], loop[(i + 1) % len(loop)][:2])
            for k, loop in enumerate(section)
            for i in range(len(loop))
        ]
        for m, (k, i, p, q) in enumerate(segs):
            for l, j, r, t2 in segs[m + 1 :]:
                n = len(section[k])
                if k == l and (abs(i - j) <= 1 or abs(i - j) == n - 1):
                    continue
                if intersect(p, q, r, t2) is not None:
                    return dict(sections=out, failed_station=s, reason="loops cross")
        out.append(section)
    return dict(sections=out, failed_station=None, reason="")


__all__ = ["Blocking", "CountConflict", "cgrid", "ogrid", "sweep_loops"]
