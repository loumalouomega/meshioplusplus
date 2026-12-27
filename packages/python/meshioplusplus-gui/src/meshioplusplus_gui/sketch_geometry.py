"""Sketch geometry on a plane: draw, snap, edit, find defects, pick domains
and sweep them (roadmap 20.12).  No Qt.

An entity is a dict ``{"type", "points", "closed", "construction"}`` whose
points are the sampled polyline in the plane's ``(u, v)`` coordinates; curves
are sampled finely enough for the engineering sketches the GUI draws.
"""

from __future__ import annotations

from typing import Optional

import numpy as np

from .sketch_planes import (
    Plane,
    classify_loops,
    parse_coord,
    polygon_area,
    rounded_slot_loop,
)

#: Segments of a full circle.
CIRCLE_SEGMENTS = 64


def _entity(kind, points, closed=False, construction=False) -> dict:
    return {
        "type": kind,
        "points": [(float(x), float(y)) for x, y in points],
        "closed": bool(closed),
        "construction": bool(construction),
    }


def circle(center, radius, segments: int = CIRCLE_SEGMENTS) -> dict:
    if not radius > 0:
        raise ValueError("the radius must be positive")
    a = 2 * np.pi * np.arange(segments) / segments
    return _entity(
        "circle",
        np.column_stack(
            [center[0] + radius * np.cos(a), center[1] + radius * np.sin(a)]
        ),
        closed=True,
    )


def slot(center, length, radius, angle: float = 0.0, segments: int = 16) -> dict:
    """A rounded slot of overall ``length`` turned by ``angle`` degrees."""
    if not (radius > 0 and length >= 2 * radius):
        raise ValueError("a slot needs radius > 0 and length >= 2 * radius")
    pts = np.asarray(rounded_slot_loop(length, radius, segments=segments))
    c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    return _entity("slot", pts @ np.array([[c, s], [-s, c]]) + center, closed=True)


def tangent_arc(start, tangent, end, segments: int = 24) -> dict:
    """The arc leaving ``start`` along ``tangent`` and ending at ``end``."""
    p, q = np.asarray(start, float), np.asarray(end, float)
    t = np.asarray(tangent, float)
    t = t / np.linalg.norm(t)
    n = np.array([-t[1], t[0]])
    chord = q - p
    across = float(chord @ n)
    if abs(across) < 1e-12:
        return _entity("arc", [p, q])
    r = float(chord @ chord) / (2 * across)
    centre = p + r * n
    a0 = np.arctan2(*(p - centre)[::-1])
    a1 = np.arctan2(*(q - centre)[::-1])
    # Turn the way the tangent leaves: anticlockwise when the centre is left.
    sweep = (a1 - a0) % (2 * np.pi) if r > 0 else -((a0 - a1) % (2 * np.pi))
    a = a0 + sweep * np.linspace(0, 1, segments + 1)
    pts = centre + abs(r) * np.column_stack([np.cos(a), np.sin(a)])
    pts[0], pts[-1] = p, q
    return _entity("arc", pts)


def spline(controls, segments: int = 12, closed: bool = False) -> dict:
    """A Catmull-Rom curve through every control point."""
    p = np.asarray(controls, float)
    if len(p) < 3:
        raise ValueError("a spline needs at least three points")
    if closed:
        ext = np.vstack([p[-1], p, p[0], p[1]])
    else:
        ext = np.vstack([2 * p[0] - p[1], p, 2 * p[-1] - p[-2]])
    out = []
    for i in range(1, len(ext) - 2):
        a, b, c, d = ext[i - 1], ext[i], ext[i + 1], ext[i + 2]
        for t in np.linspace(0, 1, segments, endpoint=False):
            out.append(
                0.5
                * (
                    2 * b
                    + (-a + c) * t
                    + (2 * a - 5 * b + 4 * c - d) * t * t
                    + (-a + 3 * b - 3 * c + d) * t**3
                )
            )
    if not closed:
        out.append(p[-1])
    return _entity("spline", out, closed=closed)


def parse_entity(command: str, previous: Optional[dict] = None) -> dict:
    """One typed drawing command.

    ``line P1 P2 [P3 ...]``, ``closed P1 P2 P3 ...``, ``construction P1 P2``,
    ``circle C radius``, ``slot C length radius [angle]``,
    ``arc START END MID`` (through three points), ``tarc END`` (tangent to the
    previous entity), ``spline P1 P2 P3 ...`` and ``centre P``.  Points are
    absolute ``x,y``, relative ``@dx,dy`` or polar ``@r<deg`` from the last
    point typed (or the previous entity's end).
    """
    words = command.split()
    if not words:
        raise ValueError("type a drawing command")
    kind, args = words[0].lower(), words[1:]
    origin = previous["points"][-1] if previous else (0.0, 0.0)

    def points(tokens):
        nonlocal origin
        out = []
        for tok in tokens:
            origin = parse_coord(tok, origin)
            out.append(origin)
        return out

    def need(n):
        if len(args) < n:
            raise ValueError(f"{kind} needs {n} values")

    if kind in ("line", "closed", "construction"):
        need(2)
        pts = points(args)
        return _entity(
            "line" if kind != "construction" else "construction",
            pts,
            closed=kind == "closed",
            construction=kind == "construction",
        )
    if kind == "centre":
        need(1)
        return _entity("centre", points(args[:1]), construction=True)
    if kind == "circle":
        need(2)
        return circle(points(args[:1])[0], float(args[1]))
    if kind == "slot":
        need(3)
        centre = points(args[:1])[0]
        angle = float(args[3]) if len(args) > 3 else 0.0
        return slot(centre, float(args[1]), float(args[2]), angle)
    if kind == "arc":
        need(3)
        a, b, c = points(args[:3])
        return _arc_through(a, c, b)
    if kind == "tarc":
        need(1)
        if previous is None or len(previous["points"]) < 2:
            raise ValueError("a tangent arc needs a previous line or curve")
        p0, p1 = np.asarray(previous["points"][-2]), np.asarray(previous["points"][-1])
        return tangent_arc(p1, p1 - p0, points(args[:1])[0])
    if kind == "spline":
        need(3)
        return spline(points(args))
    raise ValueError(f"unknown drawing command {kind!r}")


def _arc_through(a, mid, c) -> dict:
    from .sketch_script import arc_points

    return _entity("arc", arc_points(a, mid, c, segments=24))


def segments_of(entity) -> list:
    """The entity's polyline as ``[(p, q), ...]``."""
    pts = entity["points"]
    pairs = list(zip(pts[:-1], pts[1:]))
    if entity["closed"] and len(pts) > 2:
        pairs.append((pts[-1], pts[0]))
    return pairs


def intersect(p, q, r, s, tol: float = 1e-9):
    """Where segments ``pq`` and ``rs`` cross, or ``None``."""
    p, q, r, s = (np.asarray(v, float) for v in (p, q, r, s))
    d1, d2 = q - p, s - r
    den = d1[0] * d2[1] - d1[1] * d2[0]
    if abs(den) < tol:
        return None
    w = r - p
    t = (w[0] * d2[1] - w[1] * d2[0]) / den
    u = (w[0] * d1[1] - w[1] * d1[0]) / den
    if -tol <= t <= 1 + tol and -tol <= u <= 1 + tol:
        return tuple(p + t * d1)
    return None


def anchors(entities, cursor=None) -> dict:
    """Snap targets: vertices, midpoints, intersections, circle centres and,
    from ``cursor``, the tangent points of the circles."""
    vertices, midpoints, intersections, centres, tangencies = [], [], [], [], []
    solid = [e for e in entities if e["type"] != "centre"]
    for e in entities:
        if e["type"] == "centre":
            vertices += e["points"]
            continue
        if e["type"] not in ("circle", "slot", "spline"):
            vertices += e["points"]
            midpoints += [tuple(np.mean([a, b], axis=0)) for a, b in segments_of(e)]
        if e["type"] == "circle":
            c = np.mean(e["points"], axis=0)
            radius = float(np.linalg.norm(np.asarray(e["points"][0]) - c))
            centres.append(tuple(c))
            if cursor is not None:
                d = np.asarray(cursor, float) - c
                dist = float(np.linalg.norm(d))
                if dist > radius:
                    base = np.arctan2(d[1], d[0])
                    offset = np.arccos(radius / dist)
                    for a in (base + offset, base - offset):
                        tangencies.append(
                            (c[0] + radius * np.cos(a), c[1] + radius * np.sin(a))
                        )
    for i, a in enumerate(solid):
        for b in solid[i + 1 :]:
            for p, q in segments_of(a):
                for r, s in segments_of(b):
                    hit = intersect(p, q, r, s)
                    if hit is not None:
                        intersections.append(hit)
    return dict(
        vertex=vertices,
        midpoint=midpoints,
        intersection=intersections,
        centre=centres,
        tangent=tangencies,
    )


def snap(entities, xy, *, grid=None, tol=0.1, override=None, cursor=None):
    """Snap a typed or picked point and say which relation it records.

    ``override`` is ``"off"`` for no snapping, or one anchor kind to use only.
    """
    p = np.asarray(xy, float)
    if override == "off":
        return (float(p[0]), float(p[1])), "free"
    found = anchors(entities, cursor=cursor if cursor is not None else xy)
    order = ["intersection", "vertex", "centre", "tangent", "midpoint"]
    if override:
        order = [override]
    best, best_d, relation = None, float(tol), "free"
    for kind in order:
        for q in found.get(kind, []):
            d = float(np.linalg.norm(np.asarray(q) - p))
            if d < best_d - 1e-12:
                best, best_d, relation = (float(q[0]), float(q[1])), d, kind
    if best is not None:
        return best, relation
    if grid and (override in (None, "grid")):
        q = np.round(p / grid) * grid
        return (float(q[0]), float(q[1])), "grid"
    return (float(p[0]), float(p[1])), "free"


# -- editing -----------------------------------------------------------------


def _nearest_segment(entity, at):
    p = np.asarray(at, float)
    best = (np.inf, 0, p)
    for k, (a, b) in enumerate(segments_of(entity)):
        a, b = np.asarray(a), np.asarray(b)
        d = b - a
        t = float(np.clip((p - a) @ d / max(d @ d, 1e-30), 0, 1))
        q = a + t * d
        dist = float(np.linalg.norm(p - q))
        if dist < best[0]:
            best = (dist, k, q)
    return best[1], best[2]


def _cuts(entities, index):
    """The points where other entities cross ``entities[index]``, as
    ``[(segment, parameter, point)]`` along its polyline."""
    mine = segments_of(entities[index])
    out = []
    for j, other in enumerate(entities):
        if j == index or other["type"] == "centre":
            continue
        for k, (a, b) in enumerate(mine):
            d = np.asarray(b) - np.asarray(a)
            for r, s in segments_of(other):
                hit = intersect(a, b, r, s)
                if hit is not None:
                    t = float((np.asarray(hit) - a) @ d / max(d @ d, 1e-30))
                    out.append((k, t, hit))
    return sorted(out, key=lambda x: (x[0], x[1]))


def _path(entity):
    pts = list(entity["points"])
    return pts + [pts[0]] if entity["closed"] else pts


def split(entities, index, at) -> list:
    """Cut one entity at the point of it nearest ``at``: two open pieces, or a
    closed one opened there."""
    e = entities[index]
    k, q = _nearest_segment(e, at)
    q = (float(q[0]), float(q[1]))
    path = _path(e)
    if e["closed"]:
        pts = [q] + path[k + 1 : -1] + path[: k + 1] + [q]
        pieces = [_entity(e["type"], _dedupe(pts), construction=e["construction"])]
    else:
        pieces = [
            _entity(e["type"], _dedupe(path[: k + 1] + [q])),
            _entity(e["type"], _dedupe([q] + path[k + 1 :])),
        ]
    return entities[:index] + pieces + entities[index + 1 :]


def _dedupe(pts, tol=1e-9):
    out = [pts[0]]
    for p in pts[1:]:
        if np.linalg.norm(np.subtract(p, out[-1])) > tol:
            out.append(p)
    return out


def trim(entities, index, at) -> list:
    """Remove the piece of one entity nearest ``at``, between the crossings
    around it."""
    e = entities[index]
    cuts = _cuts(entities, index)
    if not cuts:
        raise ValueError("nothing crosses this entity, so there is no piece to trim")
    path = _path(e)
    seg, q = _nearest_segment(e, at)
    d = np.subtract(path[seg + 1], path[seg])
    here = seg + float(np.subtract(q, path[seg]) @ d / max(d @ d, 1e-30))
    stations = sorted({round(k + t, 9) for k, t, _ in cuts})
    point = {round(k + t, 9): p for k, t, p in cuts}
    before = [s for s in stations if s < here]
    after = [s for s in stations if s > here]
    lo = before[-1] if before else None
    hi = after[0] if after else None
    if e["closed"] and (lo is None or hi is None):
        lo = lo if lo is not None else stations[-1]
        hi = hi if hi is not None else stations[0]

    def part(start, stop):
        """The path from station ``start`` to ``stop`` (cyclic if closed)."""
        n = len(path) - 1
        pts = [point.get(round(start, 9), path[int(start)])]
        k = int(np.floor(start)) + 1
        end = stop if stop > start else stop + n
        while k < end - 1e-9:
            pts.append(path[k % n] if e["closed"] else path[k])
            k += 1
        pts.append(point.get(round(stop, 9), path[min(int(stop), n)]))
        return _dedupe(pts)

    pieces = []
    if e["closed"]:
        pieces.append(part(hi, lo))
    else:
        if lo is not None:
            start = _dedupe(path[: int(lo) + 1] + [point[lo]])
            pieces.append(start)
        if hi is not None:
            pieces.append(_dedupe([point[hi]] + path[int(np.floor(hi)) + 1 :]))
    new = [
        _entity(e["type"], p, construction=e["construction"])
        for p in pieces
        if len(p) > 1
    ]
    return entities[:index] + new + entities[index + 1 :]


def extend(entities, index, at) -> list:
    """Lengthen the end of an open entity nearest ``at`` to the first entity
    its last segment would meet."""
    e = entities[index]
    if e["closed"]:
        raise ValueError("a closed entity has no end to extend")
    pts = list(e["points"])
    at_start = np.linalg.norm(np.subtract(at, pts[0])) < np.linalg.norm(
        np.subtract(at, pts[-1])
    )
    if at_start:
        pts.reverse()
    a, b = np.asarray(pts[-2]), np.asarray(pts[-1])
    far = b + (b - a) / np.linalg.norm(b - a) * 1e6
    hits = []
    for j, other in enumerate(entities):
        if j == index or other["type"] == "centre":
            continue
        for r, s in segments_of(other):
            hit = intersect(b, far, r, s)
            if hit is not None and np.linalg.norm(np.subtract(hit, b)) > 1e-9:
                hits.append(hit)
    if not hits:
        raise ValueError("this end meets nothing when extended")
    pts.append(min(hits, key=lambda h: np.linalg.norm(np.subtract(h, b))))
    if at_start:
        pts.reverse()
    new = _entity(e["type"], pts, construction=e["construction"])
    return entities[:index] + [new] + entities[index + 1 :]


def offset(entities, index, distance) -> list:
    """Add a parallel copy at ``distance`` (positive to the left of travel, or
    outwards for an anticlockwise loop) with mitred corners."""
    e = entities[index]
    pts = np.asarray(e["points"], float)
    closed = e["closed"]
    if closed and polygon_area(pts) < 0:
        pts = pts[::-1]
    if closed:
        distance = -distance  # left of an anticlockwise loop is inside
    segs = list(zip(pts, np.roll(pts, -1, axis=0))) if closed else []
    if not closed:
        segs = list(zip(pts[:-1], pts[1:]))
    lines = []
    for a, b in segs:
        d = (b - a) / np.linalg.norm(b - a)
        n = np.array([-d[1], d[0]]) * distance
        lines.append((a + n, b + n))
    out = []
    count = len(lines)
    for i in range(count):
        a, b = lines[i]
        if not closed and i == 0:
            out.append(a)
        if closed or i > 0:
            p, q = lines[i - 1]
            d1, d2 = q - p, b - a
            den = d1[0] * d2[1] - d1[1] * d2[0]
            if abs(den) < 1e-12:
                out.append(a)
            else:
                w = a - p
                t = (w[0] * d2[1] - w[1] * d2[0]) / den
                out.append(p + t * d1)
        if not closed and i == count - 1:
            out.append(b)
    return entities + [_entity("line", _dedupe(out), closed=closed)]


def mirror(entities, index, axis_a, axis_b) -> list:
    """Add the reflection of one entity across the line through two points."""
    e = entities[index]
    a = np.asarray(axis_a, float)
    d = np.asarray(axis_b, float) - a
    d = d / np.linalg.norm(d)
    pts = np.asarray(e["points"], float) - a
    refl = a + 2 * np.outer(pts @ d, d) - pts
    if e["closed"]:
        refl = refl[::-1]
    new = _entity(e["type"], refl, e["closed"], e["construction"])
    return entities + [new]


# -- loops, defects and domains ----------------------------------------------


def assemble(entities, tol: float = 1e-6):
    """Join open entities end to end into chains.

    Returns ``(loops, open_chains)``: closed polygons (without a repeated
    last point) and chains that do not close.  Construction geometry is left
    out.
    """
    loops, pieces = [], []
    for e in entities:
        if e["construction"]:
            continue
        if e["closed"]:
            loops.append(list(e["points"]))
        elif len(e["points"]) > 1:
            pieces.append(list(e["points"]))
    chains = []
    while pieces:
        chain = pieces.pop()
        grown = True
        while grown:
            grown = False
            for i, other in enumerate(pieces):
                for flip_chain, flip_other in ((0, 0), (0, 1), (1, 0), (1, 1)):
                    head = chain[::-1] if flip_chain else chain
                    tail = other[::-1] if flip_other else other
                    if np.linalg.norm(np.subtract(head[-1], tail[0])) <= tol:
                        chain = head + tail[1:]
                        pieces.pop(i)
                        grown = True
                        break
                if grown:
                    break
        if len(chain) > 3 and np.linalg.norm(np.subtract(chain[0], chain[-1])) <= tol:
            loops.append(chain[:-1])
        else:
            chains.append(chain)
    return loops, chains


def defects(entities, tiny: float = 1e-4, tol: float = 1e-6) -> list:
    """Open endpoints, tiny segments and crossing or overlapping curves, each
    with the point to zoom to."""
    loops, chains = assemble(entities, tol)
    out = []
    for chain in chains:
        for end in (chain[0], chain[-1]):
            out.append({"kind": "open endpoint", "point": tuple(map(float, end))})
    solid = [(i, e) for i, e in enumerate(entities) if not e["construction"]]
    for i, e in solid:
        for a, b in segments_of(e):
            if np.linalg.norm(np.subtract(b, a)) < tiny:
                out.append({"kind": "tiny segment", "point": a, "entity": i})
    seen = []
    for i, e in solid:
        segs = segments_of(e)
        seen.extend(
            (i, k, a, b, len(segs), e["closed"]) for k, (a, b) in enumerate(segs)
        )
    for m, (i, k, a, b, n, closed) in enumerate(seen):
        for j, q, c, d, _, _ in seen[m + 1 :]:
            shared = any(
                np.linalg.norm(np.subtract(x, y)) <= tol for x in (a, b) for y in (c, d)
            )
            if not shared:
                hit = intersect(a, b, c, d)
                if hit is not None:
                    out.append(
                        {
                            "kind": "crossing",
                            "point": tuple(map(float, hit)),
                            "entity": i,
                        }
                    )
            d1, d2 = np.subtract(b, a), np.subtract(d, c)
            if abs(d1[0] * d2[1] - d1[1] * d2[0]) < 1e-12:
                w = np.subtract(c, a)
                if abs(d1[0] * w[1] - d1[1] * w[0]) < 1e-9:
                    t = sorted(
                        float(np.subtract(p, a) @ d1 / max(d1 @ d1, 1e-30))
                        for p in (c, d)
                    )
                    if min(1.0, t[1]) - max(0.0, t[0]) > 1e-6:
                        out.append(
                            {
                                "kind": "overlap",
                                "point": tuple(map(float, a)),
                                "entity": i,
                            }
                        )
    return out


def domains(entities, tol: float = 1e-6) -> list:
    """The regions the loops bound: each outer loop or island with its holes.

    Returns ``[{"outer": loop, "holes": [loops], "area": net, "kind": ...}]``.
    """
    loops, _ = assemble(entities, tol)
    if not loops:
        return []
    info = classify_loops(loops)["loops"]
    out = []
    for r in info:
        if r["depth"] % 2:
            continue
        holes = [loops[h["index"]] for h in info if h["parent"] == r["index"]]
        hole_area = sum(h["area"] for h in info if h["parent"] == r["index"])
        out.append(
            {
                "outer": loops[r["index"]],
                "holes": holes,
                "area": r["area"] - hole_area,
                "kind": r["kind"],
                "depth": r["depth"],
            }
        )
    return out


def face_mesh(plane: Plane, domain: dict, target: float = 0.0):
    """The triangulated domain placed on the sketch plane."""
    import meshioplusplus as mio

    tri = mio.triangulate_polygon_2d(
        np.asarray(domain["outer"], float),
        [np.asarray(h, float) for h in domain["holes"]],
        target,
    )
    world = plane.to_world(np.asarray(tri.points, float)[:, :2])
    return mio.Mesh(world, tri.cells)


def extrude_domains(plane: Plane, selected: list, distance: float, layers: int = 1):
    """Sweep the chosen domains along the plane's normal into one volume."""
    import meshioplusplus as mio

    if not selected:
        raise ValueError("choose at least one domain")
    solids = [
        mio.extrude(face_mesh(plane, d), tuple(plane.n * distance), num_layers=layers)
        for d in selected
    ]
    return solids[0] if len(solids) == 1 else mio.merge(solids)


def revolve_domains(plane: Plane, selected: list, a, b, angle=360.0, layers=32):
    """Turn the chosen domains about the sketch line through ``a`` and ``b``."""
    import meshioplusplus as mio

    if not selected:
        raise ValueError("choose at least one domain")
    origin = plane.to_world(np.asarray(a, float))[0]
    axis = plane.to_world(np.asarray(b, float))[0] - origin
    side = None
    solids = []
    for d in selected:
        for p in d["outer"]:
            u = np.subtract(b, a)
            w = np.subtract(p, a)
            s = np.sign(u[0] * w[1] - u[1] * w[0])
            if s and side and s != side:
                raise ValueError("a domain crosses the revolve axis")
            side = side or s
        solids.append(
            mio.revolve(
                face_mesh(plane, d),
                tuple(axis),
                axis_point=tuple(origin),
                angle=angle,
                num_layers=layers,
            )
        )
    return solids[0] if len(solids) == 1 else mio.merge(solids)


__all__ = [
    "anchors",
    "assemble",
    "circle",
    "defects",
    "domains",
    "extend",
    "extrude_domains",
    "face_mesh",
    "intersect",
    "mirror",
    "offset",
    "parse_entity",
    "revolve_domains",
    "segments_of",
    "slot",
    "snap",
    "spline",
    "split",
    "tangent_arc",
    "trim",
]
