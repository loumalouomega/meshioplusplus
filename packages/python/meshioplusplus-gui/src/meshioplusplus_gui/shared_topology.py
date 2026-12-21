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


def flow_frame(direction):
    """Orthonormal rows ``(flow, side1, side2)`` with ``flow`` along
    ``direction``."""
    d = np.asarray(direction, float)
    if d.shape != (3,) or np.linalg.norm(d) == 0:
        raise ValueError("the flow direction needs three numbers, not all zero")
    f = d / np.linalg.norm(d)
    helper = np.array([0.0, 0.0, 1.0]) if abs(f[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    s1 = np.cross(f, helper)
    s1 /= np.linalg.norm(s1)
    return np.array([f, s1, np.cross(f, s1)])


def oriented_farfield(points, direction, upstream, downstream, lateral):
    """A far-field box aligned with ``direction``, sized in body lengths.

    The body is its points' extent in the flow frame. Returns the frame, the
    box limits in that frame (``lo``, ``hi``), its eight world corners and the
    blockage ratio of the body's frontal bounding rectangle."""
    frame = flow_frame(direction)
    local = np.asarray(points, float) @ frame.T
    lo, hi = local.min(axis=0), local.max(axis=0)
    dlo, dhi = farfield_box(lo, hi, 0, upstream, downstream, lateral)
    ratio = blockage_ratio(lo, hi, dlo, dhi, 0)
    corners = np.array(
        [
            [x, y, z]
            for x in (dlo[0], dhi[0])
            for y in (dlo[1], dhi[1])
            for z in (dlo[2], dhi[2])
        ]
    )
    return dict(frame=frame, low=dlo, high=dhi, corners=corners @ frame, blockage=ratio)


def leak_path(points, seed, centre, margin=0.1):
    """Polyline ``seed -> opening -> outside`` for a seed trapped behind a leak.

    The path leaves through ``centre`` along the seed-to-opening direction and
    stops ``margin`` (a fraction of the model's diagonal) beyond the model's
    bounding box, so it ends where the fluid or heat would be outside."""
    pts = np.asarray(points, float)
    lo, hi = pts.min(axis=0), pts.max(axis=0)
    seed = np.asarray(seed, float)
    centre = np.asarray(centre, float)
    d = centre - seed
    norm = np.linalg.norm(d)
    if norm == 0:
        d = centre - (lo + hi) / 2
        norm = np.linalg.norm(d)
        if norm == 0:
            d, norm = np.array([1.0, 0.0, 0.0]), 1.0
    d = d / norm
    reach = np.linalg.norm(hi - lo) * (1 + margin)
    ends = np.inf
    for k in range(3):
        if abs(d[k]) > 1e-12:
            limit = (hi[k] if d[k] > 0 else lo[k]) - centre[k]
            ends = min(ends, max(limit / d[k], 0.0))
    extra = (0.0 if np.isinf(ends) else ends) + reach * margin
    return np.array([seed, centre, centre + d * extra])


def shell_components(triangles):
    """Label each triangle with the connected shell it belongs to.

    Triangles that share a node are in the same shell, so two bodies that
    only touch at a point count as one. Returns an ``int`` array of labels
    numbered from zero in order of first appearance."""
    tri = np.asarray(triangles, int).reshape(-1, 3)
    parent = {}

    def find(a):
        parent.setdefault(a, a)
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for t in tri:
        r0 = find(int(t[0]))
        for n in t[1:]:
            parent[find(int(n))] = r0
    names, labels = {}, []
    for t in tri:
        labels.append(names.setdefault(find(int(t[0])), len(names)))
    return np.array(labels, int)


def cavity_shells(points, triangles, seeds):
    """The shells that enclose each seed, from the outermost to the innermost.

    Returns one list per seed of ``(label, volume_proxy)`` pairs sorted by the
    shell's bounding-box volume, largest first. A seed in a hole of a larger
    shell sees both: the cavity it keeps is bounded by the last one."""
    p = np.asarray(points, float)
    tri = np.asarray(triangles, int).reshape(-1, 3)
    labels = shell_components(tri)
    out = []
    for x in seeds:
        found = []
        for k in range(labels.max() + 1 if len(labels) else 0):
            sub = tri[labels == k]
            if point_in_shell(p, sub, np.asarray(x, float)):
                box = p[np.unique(sub)]
                found.append((k, float(np.prod(np.ptp(box, axis=0) + 1e-12))))
        out.append(sorted(found, key=lambda e: -e[1]))
    return out


def nested_shells(points, triangles):
    """``(inner, outer)`` label pairs: shell ``inner`` lies inside shell
    ``outer`` (one of its nodes is inside the other closed shell)."""
    p = np.asarray(points, float)
    tri = np.asarray(triangles, int).reshape(-1, 3)
    labels = shell_components(tri)
    n = int(labels.max()) + 1 if len(labels) else 0
    subs = [tri[labels == k] for k in range(n)]
    pairs = []
    for i in range(n):
        probe = p[int(subs[i][0][0])]
        for j in range(n):
            if i != j and point_in_shell(p, subs[j], probe):
                pairs.append((i, j))
    return pairs


def cap_triangles(points, edges):
    """Close one hole with a fan of triangles around its centroid.

    ``edges`` are the merged node pairs of a single leak (one closed loop is
    expected; a branched group is capped edge by edge, which still closes
    the shell). Returns ``(points, triangles)``: the loop's nodes followed by
    the centroid, and one triangle per edge."""
    p = np.asarray(points, float)
    nodes = sorted({int(n) for e in edges for n in e})
    index = {n: k for k, n in enumerate(nodes)}
    pts = np.vstack([p[nodes], p[nodes].mean(axis=0)])
    hub = len(nodes)
    tris = [(index[int(a)], index[int(b)], hub) for a, b in edges]
    return pts, tris


def cap_multiple_ports(points, named_leak_edges: dict[str, list]):
    """Cap several selected ports in one step, preserving each cap's assigned name (20.17.1)."""
    caps = {}
    for name, edges in named_leak_edges.items():
        pts, tris = cap_triangles(points, edges)
        caps[str(name)] = {"name": str(name), "points": pts, "triangles": tris}
    return caps


def build_patch_inventory(patches: list[dict[str, object]]):
    """Export a deterministic patch inventory with role, orientation, area and lineage (20.17.5)."""
    valid_roles = {"inlet", "outlet", "wall", "coupled"}
    out = []
    for p in patches:
        role = str(p.get("role", "wall"))
        if role not in valid_roles:
            raise ValueError(f"unsupported patch role {role!r}")
        out.append(
            {
                "name": str(p["name"]),
                "role": role,
                "area": float(p.get("area", 0.0)),
                "normal": tuple(float(v) for v in p.get("normal", (0.0, 0.0, 1.0))),
                "source_faces": list(p.get("source_faces") or ()),
            }
        )
    return sorted(out, key=lambda r: r["name"])
