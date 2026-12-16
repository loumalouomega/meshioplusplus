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
