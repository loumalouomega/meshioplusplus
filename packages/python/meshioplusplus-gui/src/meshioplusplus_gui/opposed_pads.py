"""Opposed planar pads as candidate connections (roadmap 20.28.1).  No Qt."""

from __future__ import annotations

import numpy as np


def pads(points, faces, *, angle_deg: float = 5.0) -> list:
    """Planar patches: connected faces whose normals agree."""
    pts = np.asarray(points, float)
    pts = np.pad(pts, ((0, 0), (0, 3 - pts.shape[1])))
    faces = [[int(v) for v in f] for f in faces]
    normals, areas, centres = [], [], []
    for f in faces:
        ring = pts[f]
        n = np.cross(ring, np.roll(ring, -1, axis=0)).sum(axis=0) / 2
        areas.append(float(np.linalg.norm(n)))
        normals.append(n / max(areas[-1], 1e-30))
        centres.append(ring.mean(axis=0))
    edges: dict = {}
    for i, f in enumerate(faces):
        for k in range(len(f)):
            edges.setdefault(frozenset((f[k], f[(k + 1) % len(f)])), []).append(i)
    limit = np.cos(np.radians(angle_deg))
    seen: set = set()
    out = []
    for seed in range(len(faces)):
        if seed in seen:
            continue
        seen.add(seed)
        stack, members = [seed], []
        while stack:
            i = stack.pop()
            members.append(i)
            f = faces[i]
            for k in range(len(f)):
                for j in edges[frozenset((f[k], f[(k + 1) % len(f)]))]:
                    if j not in seen and normals[i] @ normals[j] >= limit:
                        seen.add(j)
                        stack.append(j)
        area = sum(areas[i] for i in members)
        out.append(
            dict(
                faces=sorted(members),
                area=area,
                normal=sum(areas[i] * normals[i] for i in members) / area,
                centre=sum(areas[i] * centres[i] for i in members) / area,
                nodes=sorted({n for i in members for n in faces[i]}),
            )
        )
    return out


def opposed_pads(points, faces, *, max_gap: float, max_offset: float) -> list:
    """Pairs of pads that face each other across a gap, closest first."""
    found = pads(points, faces)
    out = []
    for i, a in enumerate(found):
        for j in range(i + 1, len(found)):
            b = found[j]
            if a["normal"] @ b["normal"] > -np.cos(np.radians(10)):
                continue
            d = b["centre"] - a["centre"]
            gap = float(d @ a["normal"])
            lateral = float(np.linalg.norm(d - gap * a["normal"]))
            if 0 <= gap <= max_gap and lateral <= max_offset:
                out.append(
                    dict(
                        name=f"pad_pair_{len(out) + 1}",
                        pair=(i, j),
                        gap=gap,
                        offset=lateral,
                        area=(a["area"], b["area"]),
                        nodes=(a["nodes"], b["nodes"]),
                        centres=(a["centre"].tolist(), b["centre"].tolist()),
                    )
                )
    return sorted(out, key=lambda r: r["gap"])
