"""Plane sections of edge sets and drawing annotations (no Qt)."""

from __future__ import annotations

import numpy as np


def section_edges(points, edges, origin, normal, tol=1e-12):
    """Intersection points of edges with a plane, with the edge index."""
    p = np.asarray(points, float)
    n = np.asarray(normal, float)
    n = n / np.linalg.norm(n)
    d = (p - np.asarray(origin, float)) @ n
    out = []
    for k, (a, b) in enumerate(edges):
        da, db = d[a], d[b]
        if abs(da) <= tol and abs(db) <= tol:
            continue  # lies in the plane
        if da * db <= 0:
            u = da / (da - db) if da != db else 0.0
            out.append((k, p[a] + u * (p[b] - p[a])))
    return out


def dimension(a, b):
    """Linear dimension record: length and mid position for the label."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    return dict(length=float(np.linalg.norm(b - a)), label_at=((a + b) / 2).tolist())


def hatch(polygon, spacing, angle_deg=45.0):
    """Hatch segments clipped to a convex-or-simple polygon (even-odd)."""
    poly = np.asarray(polygon, float)
    t = np.radians(angle_deg)
    R = np.array([[np.cos(t), np.sin(t)], [-np.sin(t), np.cos(t)]])
    q = poly @ R.T
    out = []
    for y in np.arange(
        np.ceil(q[:, 1].min() / spacing) * spacing, q[:, 1].max(), spacing
    ):
        xs = []
        for i in range(len(q)):
            a, b = q[i], q[(i + 1) % len(q)]
            if (a[1] > y) != (b[1] > y):
                xs.append(a[0] + (y - a[1]) / (b[1] - a[1]) * (b[0] - a[0]))
        xs.sort()
        for x0, x1 in zip(xs[0::2], xs[1::2]):
            out.append(np.array([[x0, y], [x1, y]]) @ R)
    return out


def title_block(title, scale, units, revision, author=""):
    """Reproducible metadata; no clock time so exports are deterministic."""
    return dict(title=title, scale=scale, units=units, revision=revision, author=author)
