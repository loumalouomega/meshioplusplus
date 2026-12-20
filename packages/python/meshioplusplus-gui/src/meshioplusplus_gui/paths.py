"""Interactive paths: arc-length parametrisation and moving probes."""

from __future__ import annotations

import numpy as np


class Path:
    def __init__(self, points):
        self.points = np.asarray(points, float)
        if len(self.points) < 2:
            raise ValueError("a path needs two points")
        seg = np.linalg.norm(np.diff(self.points, axis=0), axis=1)
        self.s = np.concatenate([[0.0], np.cumsum(seg)])

    @property
    def length(self):
        return float(self.s[-1])

    def at(self, s):
        s = np.clip(np.asarray(s, float), 0, self.length)
        return np.column_stack(
            [
                np.interp(s, self.s, self.points[:, k])
                for k in range(self.points.shape[1])
            ]
        )

    def resample(self, n):
        return self.at(np.linspace(0, self.length, n))

    def nearest(self, x):
        """Arc length of the path point nearest to ``x``."""
        best, bs = np.inf, 0.0
        x = np.asarray(x, float)
        for i in range(len(self.points) - 1):
            a, b = self.points[i], self.points[i + 1]
            t = np.clip(((x - a) @ (b - a)) / ((b - a) @ (b - a)), 0, 1)
            d = np.linalg.norm(x - (a + t * (b - a)))
            if d < best:
                best, bs = d, self.s[i] + t * (self.s[i + 1] - self.s[i])
        return float(bs)

    def insert(self, s):
        """Add a vertex at arc length ``s`` (editing a path by one handle)."""
        p = self.at(s)[0]
        i = int(np.searchsorted(self.s, s))
        return Path(np.insert(self.points, i, p, axis=0))


def sample(path, field, n):
    """Field values along a path as ``(s, value)`` arrays."""
    pts = path.resample(n)
    s = np.linspace(0, path.length, n)
    return s, np.array([field(p) for p in pts], float)


def moving_probe(path, field, times, speed):
    """Probe moving at ``speed`` and clamped at the path end; returns rows of
    (time, s, value)."""
    out = []
    for t in times:
        s = min(speed * t, path.length)
        out.append((float(t), float(s), float(field(path.at(s)[0], t))))
    return out


def tangents(points):
    """Unit tangent at each sample of a polyline (direction of travel).

    A sample inside a segment takes that segment's direction; a vertex shared
    by two segments takes their normalised average, so a corner is bisected.
    Zero-length segments are skipped."""
    p = np.asarray(points, float)
    d = np.diff(p, axis=0)
    n = np.linalg.norm(d, axis=1)
    keep = n > 1e-300
    if not keep.any():
        raise ValueError("the path has no length")
    d = d[keep] / n[keep, None]
    out = np.empty((len(p), p.shape[1]))
    prev = np.vstack([d[:1], d])
    nxt = np.vstack([d, d[-1:]])
    out[:] = prev + nxt
    norm = np.linalg.norm(out, axis=1)
    # A reversal (a U-turn) averages to zero: fall back to the outgoing side.
    out[norm < 1e-12] = nxt[norm < 1e-12]
    norm = np.linalg.norm(out, axis=1)
    return out / norm[:, None]


def offset_points(points, offset, normal=None):
    """The polyline moved by ``offset`` along ``normal`` (default: the in-plane
    left normal of its first segment, ``z`` crossed with the tangent, or ``x``
    for a path along ``z``)."""
    p = np.asarray(points, float)
    if normal is None:
        t = tangents(p)[0]
        z = np.array([0.0, 0.0, 1.0])
        n = np.cross(z, t) if abs(t @ z) < 0.99 else np.array([1.0, 0.0, 0.0])
    else:
        n = np.asarray(normal, float)
    length = np.linalg.norm(n)
    if length == 0:
        raise ValueError("the offset direction is zero")
    return p + float(offset) * (n / length)


def project(vectors, tangent, component="tangent", normal=None):
    """A vector field's component along a path.

    ``tangent`` is along the direction of travel (positive where the vector
    points the way the path runs); ``normal`` is the signed component along
    the given direction (default: ``z`` crossed with the tangent, the left of
    the travel direction seen from +z); ``magnitude`` is the length."""
    v = np.asarray(vectors, float)
    t = np.asarray(tangent, float)
    if component == "magnitude":
        return np.linalg.norm(v, axis=1)
    if component == "tangent":
        return np.einsum("ij,ij->i", v, t)
    if component == "normal":
        if normal is None:
            z = np.array([0.0, 0.0, 1.0])
            n = np.cross(z, t)
            bad = np.linalg.norm(n, axis=1) < 1e-12
            n[bad] = np.array([1.0, 0.0, 0.0])
            n = n / np.linalg.norm(n, axis=1)[:, None]
            return np.einsum("ij,ij->i", v, n)
        n = np.asarray(normal, float)
        return v @ (n / np.linalg.norm(n))
    raise ValueError("component is 'tangent', 'normal' or 'magnitude'")


def sample_positions(path, mode="samples", value=50, keep_corners=False, centre=None):
    """Arc lengths at which to sample a path.

    ``mode="samples"`` spreads ``value`` samples evenly over the length;
    ``"spacing"`` places one every ``value`` (the end is always included);
    ``"segment"`` puts ``value`` samples in each segment, with the vertices
    themselves among them. ``keep_corners`` adds every interior vertex to the
    list so a corner is sampled exactly whatever the mode. Positions are
    sorted and de-duplicated. ``"angle"`` places one every ``value`` degrees of
    swept angle about ``centre`` (default: the mean of the vertices), measured
    in the plane of the path's first two segments, which suits arcs and
    circles; the angle must grow steadily along the path. Returns ``(s, corner_flags)`` where the flag
    marks samples that sit on a vertex."""
    length = path.length
    if mode == "samples":
        n = int(value)
        if n < 2:
            raise ValueError("at least two samples")
        s = np.linspace(0.0, length, n)
    elif mode == "spacing":
        step = float(value)
        if not step > 0:
            raise ValueError("the spacing must be positive")
        s = np.append(np.arange(0.0, length, step), length)
    elif mode == "segment":
        n = int(value)
        if n < 1:
            raise ValueError("at least one sample per segment")
        pieces = [
            np.linspace(path.s[i], path.s[i + 1], n + 1)[:-1]
            for i in range(len(path.s) - 1)
        ]
        s = np.append(np.concatenate(pieces), length)
    elif mode == "angle":
        step = np.radians(float(value))
        if not step > 0:
            raise ValueError("the angle step must be positive")
        pts = path.points
        origin = pts.mean(axis=0) if centre is None else np.asarray(centre, float)
        rel = pts - origin
        first = rel[0]
        if np.linalg.norm(first) < 1e-300:
            raise ValueError("the centre coincides with the path start")
        normal = np.cross(rel[0], rel[1] if len(rel) < 3 else rel[len(rel) // 2])
        if np.linalg.norm(normal) < 1e-12:
            raise ValueError("the path does not turn about the centre")
        u = first / np.linalg.norm(first)
        w = np.cross(normal / np.linalg.norm(normal), u)
        theta = np.unwrap(np.arctan2(rel @ w, rel @ u))
        if theta[-1] < theta[0]:
            theta = -theta
        if np.any(np.diff(theta) < -1e-9):
            raise ValueError("the angle about the centre does not grow steadily")
        swept = theta - theta[0]
        marks = np.append(np.arange(0.0, swept[-1], step), swept[-1])
        s = np.interp(marks, swept, path.s)
    else:
        raise ValueError("mode is 'samples', 'spacing', 'segment' or 'angle'")
    if keep_corners:
        s = np.concatenate([s, path.s[1:-1]])
    s = np.unique(np.round(s, 12))
    corner = np.isin(s, np.round(path.s, 12))
    return s, corner


def locate_in_simplices(points, cells, x, tolerance=1e-9):
    """The simplex (triangle or tetrahedron) of ``cells`` containing ``x`` and
    the barycentric coordinates of ``x`` in it, or ``None``.

    ``points`` is ``(n, 3)`` and ``cells`` ``(m, 3)`` or ``(m, 4)`` node
    indices. A point on a shared face belongs to the first cell found; a point
    in no cell (outside the mesh, or off the plane of a triangle by more than
    ``tolerance`` of the cell size) gives ``None``."""
    p = np.asarray(points, float)
    c = np.asarray(cells, int)
    x = np.asarray(x, float)
    k = c.shape[1]
    if k not in (3, 4):
        raise ValueError("only triangles and tetrahedra are supported")
    corners = p[c]  # (m, k, 3)
    origin = corners[:, 0]
    edges = (corners[:, 1:] - origin[:, None, :]).transpose(0, 2, 1)  # (m, 3, k-1)
    rhs = x - origin
    if k == 4:
        det = np.linalg.det(edges)
        ok = np.abs(det) > 1e-300
        weights = np.full((len(c), 3), np.nan)
        weights[ok] = np.linalg.solve(edges[ok], rhs[ok][..., None])[..., 0]
    else:
        weights = np.full((len(c), 2), np.nan)
        for i in range(len(c)):
            sol, *_ = np.linalg.lstsq(edges[i], rhs[i], rcond=None)
            resid = np.linalg.norm(edges[i] @ sol - rhs[i])
            size = np.linalg.norm(edges[i], axis=0).max()
            if resid <= tolerance * max(size, 1e-300) + 1e-12:
                weights[i] = sol
    bary = np.column_stack([1.0 - weights.sum(axis=1), weights])
    inside = np.all(bary >= -tolerance, axis=1) & ~np.isnan(bary).any(axis=1)
    hits = np.flatnonzero(inside)
    if not len(hits):
        return None
    i = int(hits[0])
    return i, bary[i]


def circle_through(a, b, c, n=32, full=False):
    """Points on the circle through three points.

    By default the arc runs from ``a`` through ``b`` to ``c`` (so ``b`` lies
    on it); ``full`` returns the whole closed circle starting at ``a``. Returns
    ``(points, centre, radius)``. Collinear points raise ``ValueError``."""
    a, b, c = (np.asarray(v, float) for v in (a, b, c))
    ab, ac = b - a, c - a
    normal = np.cross(ab, ac)
    area2 = float(normal @ normal)
    if area2 < 1e-24 * max(float(ab @ ab), float(ac @ ac), 1.0) ** 2:
        raise ValueError("the three points are collinear")
    centre = a + (
        np.cross(normal, ab) * float(ac @ ac) + np.cross(ac, normal) * float(ab @ ab)
    ) / (2.0 * area2)
    radius = float(np.linalg.norm(a - centre))
    u = (a - centre) / radius
    w = np.cross(normal / np.sqrt(area2), u)

    def angle(p):
        d = p - centre
        return float(np.arctan2(d @ w, d @ u)) % (2 * np.pi)

    if full:
        sweep = 2 * np.pi
    else:
        tb, tc = angle(b), angle(c)
        # Go the way that meets b before c.
        sweep = tc if tb < tc else tc - 2 * np.pi
    t = np.linspace(0.0, sweep, int(n))
    pts = centre + radius * (np.cos(t)[:, None] * u + np.sin(t)[:, None] * w)
    if full:
        pts[-1] = pts[0]
    return pts, centre, radius


def chain_segments(segments, tol=1e-9):
    """Join 3-D ``(n, 2, 3)`` segments end to end into polylines.

    A chain that returns to its start is closed (its last point repeats the
    first). Returns the polylines longest first, each an ``(m, 3)`` array."""
    segs = np.asarray(segments, float).reshape(-1, 2, 3)

    def key(p):
        return tuple(np.round(p / tol).astype(np.int64))

    ends = {}
    for i, (a, b) in enumerate(segs):
        ends.setdefault(key(a), []).append((i, 0))
        ends.setdefault(key(b), []).append((i, 1))
    used, out = set(), []

    def extend(chain, backward=False):
        while True:
            here = key(chain[0] if backward else chain[-1])
            nxt = next(((j, e) for j, e in ends.get(here, ()) if j not in used), None)
            if nxt is None:
                return
            j, e = nxt
            used.add(j)
            point = segs[j][1 - e]
            if backward:
                chain.insert(0, point)
            else:
                chain.append(point)

    for i in range(len(segs)):
        if i in used:
            continue
        used.add(i)
        chain = [segs[i][0], segs[i][1]]
        extend(chain)
        extend(chain, backward=True)
        out.append(np.array(chain))
    out.sort(key=lambda c: -float(np.linalg.norm(np.diff(c, axis=0), axis=1).sum()))
    return out


def plane_cut_paths(points, cells, origin, normal, tol=1e-12):
    """Polylines where the plane through ``origin`` with ``normal`` cuts the
    surface ``cells`` (rings of node indices), in 3-D, longest first."""
    from .section_drawing import section_edges

    p = np.asarray(points, float)
    if p.shape[1] < 3:
        p = np.hstack([p, np.zeros((len(p), 3 - p.shape[1]))])
    segs = []
    for ring in cells:
        ring = [int(i) for i in ring]
        edges = [(ring[i], ring[(i + 1) % len(ring)]) for i in range(len(ring))]
        hits = []
        for _, x in section_edges(p, edges, origin, normal, tol):
            if not any(np.linalg.norm(x - h) <= 1e-9 for h in hits):
                hits.append(x)
        if len(hits) == 2:
            segs.append(hits)
    if not segs:
        return []
    return chain_segments(np.array(segs))


def feature_edge_paths(points, cells, angle_deg=30.0, include_boundary=True):
    """Polylines along the sharp edges of a surface, longest first.

    An edge is sharp when the normals of its two faces differ by more than
    ``angle_deg``; with ``include_boundary`` an edge used by one face only
    counts too. ``cells`` are rings of node indices. Edges are chained end to
    end at shared nodes; at a junction of more than two edges the chain
    carries on along whichever unused edge comes first."""
    p = np.asarray(points, float)
    if p.shape[1] < 3:
        p = np.hstack([p, np.zeros((len(p), 3 - p.shape[1]))])
    normals, sides = [], {}
    for f, ring in enumerate(cells):
        ring = [int(i) for i in ring]
        n = np.zeros(3)
        for i in range(1, len(ring) - 1):  # Newell-style fan sum
            n += np.cross(p[ring[i]] - p[ring[0]], p[ring[i + 1]] - p[ring[0]])
        length = np.linalg.norm(n)
        normals.append(n / length if length > 0 else n)
        for i in range(len(ring)):
            a, b = ring[i], ring[(i + 1) % len(ring)]
            sides.setdefault((min(a, b), max(a, b)), []).append(f)
    limit = np.cos(np.radians(float(angle_deg)))
    segs = []
    for (a, b), faces in sides.items():
        if len(faces) == 1:
            sharp = include_boundary
        else:
            sharp = float(normals[faces[0]] @ normals[faces[1]]) < limit
        if sharp:
            segs.append([p[a], p[b]])
    if not segs:
        return []
    return chain_segments(np.array(segs))
