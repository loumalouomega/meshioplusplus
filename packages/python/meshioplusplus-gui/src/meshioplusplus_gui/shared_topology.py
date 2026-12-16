"""Shared interfaces between parts and fluid-domain bookkeeping (no Qt)."""

from __future__ import annotations

import numpy as np


def merge_nodes(parts, tol=1e-9):
    """Merge coincident nodes across parts. ``parts``: name -> points.
    Returns global points and ``{name: global index array}``."""
    keys, points, maps = {}, [], {}
    for name in sorted(parts):
        idx = []
        for p in np.asarray(parts[name], float):
            k = tuple(np.round(p / tol).astype(np.int64))
            if k not in keys:
                keys[k] = len(points)
                points.append(p)
            idx.append(keys[k])
        maps[name] = np.array(idx)
    return np.array(points), maps


def face_key(nodes):
    return tuple(sorted(int(n) for n in nodes))


def shared_faces(faces_by_part, maps):
    """Faces (in merged numbering) that two parts both have: conformal
    interfaces. ``faces_by_part``: name -> list of local node tuples."""
    owner = {}
    for name in sorted(faces_by_part):
        for f in faces_by_part[name]:
            owner.setdefault(face_key(maps[name][list(f)]), []).append(name)
    return {k: v for k, v in owner.items() if len(set(v)) > 1}


def outer_faces(faces_by_part, maps):
    """Faces used by exactly one part: the wetted or external boundary."""
    count = {}
    for name in faces_by_part:
        for f in faces_by_part[name]:
            k = face_key(maps[name][list(f)])
            count[k] = count.get(k, 0) + 1
    return sorted(k for k, c in count.items() if c == 1)


def enclosure(points, margin):
    """Box around parts for an external fluid domain."""
    p = np.asarray(points, float)
    return p.min(0) - margin, p.max(0) + margin


def open_edges(faces_by_part, maps):
    """Edges (merged node pairs) used by exactly one face across all parts.

    In a watertight union of surfaces every edge is shared by two faces, so
    an edge left over marks a leak."""
    count = {}
    for name in faces_by_part:
        for f in faces_by_part[name]:
            nodes = [int(n) for n in maps[name][list(f)]]
            for a, b in zip(nodes, nodes[1:] + nodes[:1]):
                if a != b:
                    key = (a, b) if a < b else (b, a)
                    count[key] = count.get(key, 0) + 1
    return sorted(k for k, c in count.items() if c == 1)


def leak_groups(edges):
    """Connected groups of open edges: one group per hole in the shell.

    Returns ``[{"edges": [...], "nodes": [...]}]``, largest first."""
    parent = {}

    def find(x):
        while parent.setdefault(x, x) != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in edges:
        parent[find(a)] = find(b)
    groups = {}
    for e in edges:
        groups.setdefault(find(e[0]), []).append(e)
    out = [
        dict(edges=es, nodes=sorted({n for e in es for n in e}))
        for es in groups.values()
    ]
    return sorted(out, key=lambda g: (-len(g["edges"]), g["nodes"][0]))


def triangulate(faces):
    """Fan-triangulate polygon rows (tuples of node ids) into triangles."""
    out = []
    for f in faces:
        for k in range(1, len(f) - 1):
            out.append((f[0], f[k], f[k + 1]))
    return out


def point_in_shell(points, triangles, seed):
    """Whether ``seed`` lies inside the closed shell made of ``triangles``.

    Casts a ray in a fixed, off-axis direction and counts the triangles it
    crosses (Moller-Trumbore); an odd count is inside. Only meaningful for a
    watertight shell, so check :func:`open_edges` first."""
    p = np.asarray(points, float)
    tri = np.asarray(triangles, int).reshape(-1, 3)
    o = np.asarray(seed, float)
    d = np.array([0.5773, 0.4619, 0.6722])
    d = d / np.linalg.norm(d)
    a, b, c = p[tri[:, 0]], p[tri[:, 1]], p[tri[:, 2]]
    e1, e2 = b - a, c - a
    h = np.cross(d, e2)
    det = np.einsum("ij,ij->i", e1, h)
    ok = np.abs(det) > 1e-14
    inv = np.zeros_like(det)
    inv[ok] = 1.0 / det[ok]
    s = o - a
    u = np.einsum("ij,ij->i", s, h) * inv
    q = np.cross(s, e1)
    v = (q @ d) * inv
    t = np.einsum("ij,ij->i", e2, q) * inv
    hit = ok & (u >= 0) & (v >= 0) & (u + v <= 1) & (t > 1e-12)
    return bool(int(hit.sum()) % 2)


def farfield_box(body_min, body_max, flow_axis, upstream, downstream, lateral):
    """Domain box around a body, sized in body lengths along the flow.

    ``flow_axis`` is 0, 1 or 2. The body length ``L`` is its extent along the
    flow; the box reaches ``upstream * L`` before the body, ``downstream * L``
    after it and ``lateral * L`` to each side. Returns ``(lo, hi)``."""
    lo, hi = np.asarray(body_min, float), np.asarray(body_max, float)
    if flow_axis not in (0, 1, 2):
        raise ValueError("flow axis must be 0, 1 or 2")
    if np.any(hi < lo):
        raise ValueError("the body's maximum is below its minimum")
    length = float(hi[flow_axis] - lo[flow_axis])
    if length <= 0:
        raise ValueError("the body has no extent along the flow")
    if min(upstream, downstream, lateral) < 0:
        raise ValueError("extents must not be negative")
    out_lo, out_hi = lo - lateral * length, hi + lateral * length
    out_lo[flow_axis] = lo[flow_axis] - upstream * length
    out_hi[flow_axis] = hi[flow_axis] + downstream * length
    return out_lo, out_hi


def blockage_ratio(body_min, body_max, domain_min, domain_max, flow_axis):
    """Frontal area of the body's bounding box over the domain's cross
    section normal to the flow (0 to 1; above about 0.05 a wall
    effect is likely)."""
    cross = [a for a in range(3) if a != flow_axis]

    def area(lo, hi):
        e = np.asarray(hi, float) - np.asarray(lo, float)
        return float(e[cross[0]] * e[cross[1]])

    total = area(domain_min, domain_max)
    if total <= 0:
        raise ValueError("the domain has no cross section")
    return area(body_min, body_max) / total
