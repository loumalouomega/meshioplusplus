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


def loops(segments, tol=1e-9):
    """Closed outlines made by chaining ``segments`` end to end.

    Returns a list of ``(n, 2)`` vertex arrays; chains that do not close are
    left out."""
    segs = np.asarray(segments, float).reshape(-1, 2, 2)

    def key(p):
        return tuple(np.round(p / tol).astype(np.int64))

    ends = {}
    for i, (a, b) in enumerate(segs):
        ends.setdefault(key(a), []).append((i, 0))
        ends.setdefault(key(b), []).append((i, 1))
    used, out = set(), []
    for i in range(len(segs)):
        if i in used:
            continue
        used.add(i)
        chain = [segs[i][0], segs[i][1]]
        closed = False
        while True:
            here = key(chain[-1])
            if here == key(chain[0]) and len(chain) > 2:
                closed = True
                break
            nxt = next(((j, e) for j, e in ends.get(here, ()) if j not in used), None)
            if nxt is None:
                break
            j, e = nxt
            used.add(j)
            chain.append(segs[j][1 - e])
        if closed:
            out.append(np.array(chain[:-1]))
    return out


def snap_to_vertices(segments, point):
    """The section vertex closest to ``point`` and its distance.

    Lets a dimension be placed by pointing near a corner instead of typing
    its exact coordinates."""
    segs = np.asarray(segments, float).reshape(-1, 2, 2)
    if not len(segs):
        raise ValueError("there is no section to snap to")
    verts = np.unique(segs.reshape(-1, 2), axis=0)
    d = np.linalg.norm(verts - np.asarray(point, float), axis=1)
    k = int(np.argmin(d))
    return verts[k], float(d[k])


def title_block(title, scale, units, revision, author=""):
    """Reproducible metadata; no clock time so exports are deterministic."""
    return dict(title=title, scale=scale, units=units, revision=revision, author=author)


def plane_basis(normal):
    """Two orthonormal in-plane axes for a plane with this normal."""
    n = np.asarray(normal, float)
    n = n / np.linalg.norm(n)
    helper = np.array([1.0, 0, 0]) if abs(n[0]) < 0.9 else np.array([0, 1.0, 0])
    u = np.cross(n, helper)
    u /= np.linalg.norm(u)
    return u, np.cross(n, u)


def section_segments(points, cells, origin, normal, tol=1e-12):
    """Segments where a plane cuts surface cells, in 2-D plane coordinates.

    Every cell is a ring of node indices; a cell the plane crosses yields one
    segment between its two cut points. Returns an ``(n, 2, 2)`` array."""
    p = np.asarray(points, float)
    u, v = plane_basis(normal)
    o = np.asarray(origin, float)
    segs = []
    for ring in cells:
        ring = [int(i) for i in ring]
        edges = [(ring[i], ring[(i + 1) % len(ring)]) for i in range(len(ring))]
        hits = [x for _, x in section_edges(p, edges, o, normal, tol)]
        uniq = []
        for h in hits:
            if not any(np.linalg.norm(h - g) <= 1e-9 for g in uniq):
                uniq.append(h)
        if len(uniq) == 2:
            segs.append([[(h - o) @ u, (h - o) @ v] for h in uniq])
    return np.asarray(segs, float).reshape(-1, 2, 2)


def to_svg(
    segments,
    block,
    size=480,
    margin=24,
    dimensions=False,
    hatch_spacing=0.0,
    features=(),
):
    """A deterministic SVG of the section lines with a title block.

    ``dimensions`` adds the overall width and height as dimension lines
    with their lengths in model units; ``hatch_spacing`` above zero hatches
    every closed outline with lines that far apart (in model units);
    ``features`` are ``(a, b)`` pairs of in-plane points drawn as dimension
    lines labelled with their length."""
    segs = np.asarray(segments, float).reshape(-1, 2, 2)
    lines = []
    if len(segs):
        lo, hi = segs.reshape(-1, 2).min(axis=0), segs.reshape(-1, 2).max(axis=0)
        scale = (size - 2 * margin) / max(float((hi - lo).max()), 1e-12)
        for a, b in segs:
            x0, y0 = (a - lo) * scale + margin
            x1, y1 = (b - lo) * scale + margin
            lines.append(
                f'<line x1="{x0:.3f}" y1="{size - y0:.3f}" '
                f'x2="{x1:.3f}" y2="{size - y1:.3f}" stroke="black"/>'
            )
        if hatch_spacing > 0:
            for ring in loops(segs):
                for a, b in hatch(ring, hatch_spacing):
                    x0, y0 = (a - lo) * scale + margin
                    x1, y1 = (b - lo) * scale + margin
                    lines.append(
                        f'<line x1="{x0:.3f}" y1="{size - y0:.3f}" '
                        f'x2="{x1:.3f}" y2="{size - y1:.3f}" stroke="gray"/>'
                    )
        for a, b in features:
            d = dimension(a, b)
            p0 = (np.asarray(a, float) - lo) * scale + margin
            p1 = (np.asarray(b, float) - lo) * scale + margin
            mid = (np.asarray(d["label_at"]) - lo) * scale + margin
            lines.append(
                f'<line x1="{p0[0]:.3f}" y1="{size - p0[1]:.3f}" '
                f'x2="{p1[0]:.3f}" y2="{size - p1[1]:.3f}" stroke="red"/>'
            )
            lines.append(
                f'<text x="{mid[0]:.3f}" y="{size - mid[1] - 3:.3f}" '
                f'font-size="10" fill="red" text-anchor="middle">{d["length"]:.6g}</text>'
            )
        if dimensions:
            w, h = (float(v) for v in hi - lo)
            x_end, y_end = margin + w * scale, margin + h * scale
            below, right = size - margin / 2, size - margin / 2
            lines += [
                f'<line x1="{margin:.3f}" y1="{below:.3f}" x2="{x_end:.3f}" '
                f'y2="{below:.3f}" stroke="blue"/>',
                f'<text x="{(margin + x_end) / 2:.3f}" y="{below - 3:.3f}" '
                f'font-size="10" fill="blue" text-anchor="middle">{w:.6g}</text>',
                f'<line x1="{right:.3f}" y1="{size - margin:.3f}" x2="{right:.3f}" '
                f'y2="{size - y_end:.3f}" stroke="blue"/>',
                f'<text x="{right - 3:.3f}" y="{(size - margin + size - y_end) / 2:.3f}" '
                f'font-size="10" fill="blue" text-anchor="end">{h:.6g}</text>',
            ]
    text = " | ".join(f"{k}: {v}" for k, v in block.items() if v != "")
    text = text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{size}" height="{size + 24}" '
        f'viewBox="0 0 {size} {size + 24}">\n'
        + "\n".join(lines)
        + f'\n<text x="{margin}" y="{size + 16}" font-size="12">{text}</text>\n</svg>\n'
    )


def scaled_span(
    model_length: float, scale_num: float = 1.0, scale_den: float = 1.0
) -> float:
    """Sheet span for a model length drawn at ``scale_num:scale_den`` (20.18.1)."""
    if float(scale_den) <= 0.0 or float(scale_num) <= 0.0:
        raise ValueError("scale numerator and denominator must be positive")
    return float(model_length) * (float(scale_num) / float(scale_den))


def export_dxf_segments(segments, path=None) -> str:
    """Serialize 2-D model-space segments as minimal ASCII DXF preserving model units (20.18.5)."""
    from pathlib import Path

    segs = np.asarray(segments, float).reshape(-1, 2, 2)
    lines = ["0", "SECTION", "2", "ENTITIES"]
    for a, b in segs:
        lines += [
            "0",
            "LINE",
            "8",
            "0",
            "10",
            f"{a[0]:.6g}",
            "20",
            f"{a[1]:.6g}",
            "30",
            "0",
            "11",
            f"{b[0]:.6g}",
            "21",
            f"{b[1]:.6g}",
            "31",
            "0",
        ]
    lines += ["0", "ENDSEC", "0", "EOF"]
    content = "\n".join(lines) + "\n"
    if path is not None:
        Path(path).write_text(content, encoding="utf-8")
    return content


def flag_detached_callouts(callouts: list[dict[str, object]], present_ids: set[str]):
    """Mark drawing callouts whose referenced feature ID no longer exists (20.18.3)."""
    out = []
    for c in callouts:
        ref = str(c.get("ref_id", ""))
        item = dict(c)
        item["detached"] = ref not in present_ids
        out.append(item)
    return out
