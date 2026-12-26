"""Spatial sizing rules, derived candidates and provider translation
(roadmap 20.19).  No Qt.

A rule is a plain dict, so a recipe saves and reloads exactly.  Rules derived
from the geometry keep the points and sizes they found, so a saved recipe
reproduces the field without the model.
"""

from __future__ import annotations

import numpy as np

from .size_field import (
    BoxSource,
    CylinderSource,
    LineSource,
    Source,
    curvature_size,
    gap_size,
)

KINDS = ("point", "line", "box", "cylinder", "paint", "cloud")
MODES = ("min", "max", "priority", "smooth")
BYTES_PER_CELL = 250


def _pad(points):
    p = np.atleast_2d(np.asarray(points, float))
    return np.pad(p, ((0, 0), (0, 3 - p.shape[1])))[:, :3]


def cloud_field(rule, x):
    """``min_i (size_i + growth |x - p_i|)`` over a rule's sample points."""
    pts, sizes = _pad(rule["points"]), np.asarray(rule["sizes"], float)
    growth = rule.get("growth", 0.3)
    out = np.full(len(x), np.inf)
    for start in range(0, len(pts), 512):
        d = np.linalg.norm(x[:, None, :] - pts[start : start + 512][None], axis=2)
        out = np.minimum(out, (sizes[start : start + 512] + growth * d).min(axis=1))
    return out


def rule_values(rule, x, background):
    """One rule's target at points ``x`` (``(n, 3)``)."""
    kind, growth = rule["kind"], rule.get("growth", 0.3)
    if kind == "point":
        src = Source(
            _pad(rule["point"])[0], rule["size"], rule.get("radius", 0), growth
        )
    elif kind == "line":
        src = LineSource(
            _pad(rule["a"])[0],
            _pad(rule["b"])[0],
            rule["size"],
            rule.get("radius", 0),
            growth,
        )
    elif kind == "box":
        src = BoxSource(_pad(rule["lo"])[0], _pad(rule["hi"])[0], rule["size"], growth)
    elif kind == "cylinder":
        src = CylinderSource(
            _pad(rule["a"])[0], _pad(rule["b"])[0], rule["radius"], rule["size"], growth
        )
    elif kind in ("paint", "cloud"):
        return np.minimum(cloud_field(rule, x), float(background))
    else:
        raise ValueError(f"rule kinds are {KINDS}")
    return np.minimum(src(x), float(background))


def check_rule(rule) -> dict:
    rule = dict(rule)
    if rule.get("kind") not in KINDS:
        raise ValueError(f"rule kinds are {KINDS}")
    rule.setdefault("name", rule["kind"])
    rule.setdefault("priority", 0)
    rule_values(rule, np.zeros((1, 3)), 1.0)
    return rule


def combine(rules, x, background, *, mode="min", minimum=0.0, smooth=0.1):
    """``(sizes, winner)``: ``winner`` is the rule index in control, -1 for the
    background."""
    if mode not in MODES:
        raise ValueError(f"combination modes are {MODES}")
    x = _pad(x)
    values = np.array([rule_values(r, x, background) for r in rules]).reshape(
        len(rules), len(x)
    )
    stack = np.vstack([np.full(len(x), float(background)), values])
    if mode == "min":
        winner = stack.argmin(axis=0)
        out = stack[winner, np.arange(len(x))]
    elif mode == "max":
        active = np.where(stack < background, stack, -np.inf)
        winner = active.argmax(axis=0)
        out = np.where(np.isfinite(active.max(axis=0)), active.max(axis=0), background)
    elif mode == "priority":
        order = np.array([-np.inf] + [r.get("priority", 0) for r in rules])
        covers = stack < background
        score = np.where(covers, order[:, None], -np.inf)
        winner = score.argmax(axis=0)
        out = stack[winner, np.arange(len(x))]
    else:  # a soft minimum that still cannot exceed the plain one
        winner = stack.argmin(axis=0)
        width = smooth * stack.min(axis=0)
        low = stack.min(axis=0)
        out = low - width * np.log(np.exp(-(stack - low) / width).sum(axis=0))
        out = np.maximum(out, low * (1 - smooth))
    out = np.where(np.isfinite(out), out, background)
    return np.maximum(out, float(minimum)), winner - 1


def limit_growth(points, edges, sizes, growth):
    """Lower sizes until ``h_i <= h_j + growth * length`` on every edge."""
    out = np.asarray(sizes, float).copy()
    length = np.linalg.norm(points[edges[:, 0]] - points[edges[:, 1]], axis=1)
    for _ in range(len(out)):
        before = out.copy()
        np.minimum.at(out, edges[:, 0], out[edges[:, 1]] + growth * length)
        np.minimum.at(out, edges[:, 1], out[edges[:, 0]] + growth * length)
        if np.allclose(out, before):
            break
    return out


def mesh_edges(mesh):
    pairs = set()
    for block in mesh.cells:
        if block.dim < 2:
            continue
        data = np.asarray(block.data)
        n = data.shape[1]
        ring = n if block.dim == 2 else None
        for row in data:
            if ring:
                pairs.update(
                    tuple(sorted((int(row[i]), int(row[(i + 1) % n]))))
                    for i in range(n)
                )
            else:
                pairs.update(
                    tuple(sorted((int(a), int(b))))
                    for i, a in enumerate(row)
                    for b in row[i + 1 :]
                )
    return np.array(sorted(pairs), int).reshape(-1, 2)


def boundary_loops(mesh):
    """The boundary of a surface mesh as ordered node loops."""
    count: dict = {}
    for block in mesh.cells:
        if block.dim == 2:
            for row in np.asarray(block.data):
                for a, b in zip(row, np.roll(row, -1)):
                    key = (min(int(a), int(b)), max(int(a), int(b)))
                    count[key] = count.get(key, 0) + 1
    near: dict = {}
    for (a, b), n in count.items():
        if n == 1:
            near.setdefault(a, []).append(b)
            near.setdefault(b, []).append(a)
    loops, seen = [], set()
    for start in sorted(near):
        if start in seen:
            continue
        loop, prev, node = [start], None, start
        seen.add(start)
        while True:
            step = [n for n in near[node] if n != prev and n not in seen]
            if not step:
                break
            prev, node = node, step[0]
            loop.append(node)
            seen.add(node)
        loops.append(loop)
    return loops


def curvature_rule(mesh, angle: float = 15.0, *, lower=0.0, upper=np.inf, growth=0.3):
    """A candidate size at every curved boundary node of a flat mesh, so each
    facet turns by ``angle`` degrees."""
    points = _pad(mesh.points)
    pts, sizes = [], []
    for loop in boundary_loops(mesh):
        for k, node in enumerate(loop):
            a, b, c = (
                points[loop[k - 1]],
                points[node],
                points[loop[(k + 1) % len(loop)]],
            )
            cross = np.linalg.norm(np.cross(b - a, c - b))
            if cross < 1e-9 * np.linalg.norm(b - a) * np.linalg.norm(c - b):
                continue  # straight
            radius = (
                np.linalg.norm(b - a)
                * np.linalg.norm(c - b)
                * np.linalg.norm(c - a)
                / (2 * np.linalg.norm(np.cross(b - a, c - a)))
            )
            turn = np.degrees(
                np.arccos(
                    np.clip(
                        (b - a)
                        @ (c - b)
                        / np.linalg.norm(b - a)
                        / np.linalg.norm(c - b),
                        -1,
                        1,
                    )
                )
            )
            if turn > 60:  # a corner, not a curve
                continue
            pts.append(b.tolist())
            sizes.append(float(np.clip(curvature_size(radius, angle), lower, upper)))
    if not pts:
        raise ValueError("there is no curved boundary")
    return dict(
        kind="cloud",
        name="curvature",
        points=pts,
        sizes=sizes,
        growth=growth,
        priority=0,
        angle=angle,
        lower=lower,
        upper=None if np.isinf(upper) else upper,
    )


def gap_rule(mesh, elements: int = 3, *, max_gap, lower=0.0, growth=0.3, name="gap"):
    """A candidate size where two different boundary loops come within
    ``max_gap``, putting ``elements`` across the gap."""
    points = _pad(mesh.points)
    loops = boundary_loops(mesh)
    pts, sizes = [], []
    for i, loop in enumerate(loops):
        others = [n for j, other in enumerate(loops) if j != i for n in other]
        if not others:
            continue
        for node in loop:
            gap = float(np.linalg.norm(points[others] - points[node], axis=1).min())
            if gap <= max_gap:
                pts.append(points[node].tolist())
                sizes.append(max(gap_size(gap, elements), lower))
    if not pts:
        raise ValueError("no two boundary loops come that close")
    return dict(
        kind="cloud",
        name=name,
        points=pts,
        sizes=sizes,
        growth=growth,
        priority=0,
        elements=elements,
        max_gap=max_gap,
    )


def paint_rule(mesh, cells, size: float, *, growth=0.3, name="paint"):
    """A target on the given cells (block-major indices)."""
    if not size > 0:
        raise ValueError("size must be positive")
    points = _pad(mesh.points)
    cells = sorted({int(c) for c in cells})
    nodes, offset = set(), 0
    for block in mesh.cells:
        for c in cells:
            if offset <= c < offset + len(block):
                nodes.update(int(n) for n in np.asarray(block.data[c - offset]))
        offset += len(block)
    if not nodes:
        raise ValueError("paint some cells first")
    nodes = sorted(nodes)
    return dict(
        kind="paint",
        name=name,
        points=points[nodes].tolist(),
        sizes=[float(size)] * len(nodes),
        growth=growth,
        priority=1,
        cells=cells,
    )


def estimate(mesh, sizes) -> dict:
    """Cells an isotropic mesher would make, and their memory."""
    points = _pad(mesh.points)
    total = 0.0
    for block in mesh.cells:
        data = np.asarray(block.data)
        h = np.asarray(sizes)[data].mean(axis=1)
        p = points[data]
        if block.dim == 2:
            area = (
                np.linalg.norm(
                    sum(
                        np.cross(p[:, i], p[:, (i + 1) % data.shape[1]])
                        for i in range(data.shape[1])
                    ),
                    axis=1,
                )
                / 2
            )
            total += float(np.sum(area / (np.sqrt(3) / 4 * h**2)))
        elif block.dim == 3:
            a, b, c = (p[:, k] - p[:, 0] for k in (1, 2, 3))
            volume = np.abs(np.einsum("ij,ij->i", a, np.cross(b, c))) / 6
            total += float(np.sum(volume / (h**3 / (6 * np.sqrt(2)))))
    return dict(cells=int(round(total)), memory=int(total * BYTES_PER_CELL))


def translate(provider: str, rules, sizes, mode: str) -> dict:
    """What each provider can express, and what it only approximates."""
    sizes = np.asarray(sizes, float)
    options: dict = {}
    notes: list = []
    kinds = {r["kind"] for r in rules}
    if provider == "mmg":
        options = dict(
            size_field="per node (.sol)",
            hmin=float(sizes.min()),
            hmax=float(sizes.max()),
        )
    elif provider == "netgen":
        points = [r for r in rules if r["kind"] == "point"]
        options = dict(
            maxh=float(sizes.max()),
            restrict=[dict(point=r["point"], h=r["size"]) for r in points],
        )
        extra = sorted(kinds - {"point"})
        if extra:
            notes.append(f"{', '.join(extra)} rules are only kept as the global maxh")
        if mode != "min":
            notes.append(f"the {mode} combination is not available")
    elif provider == "native":
        options = dict(target_size=float(sizes.min()))
        notes.append("only one target size: the smallest is used everywhere")
    else:
        raise ValueError("providers are mmg, netgen and native")
    growth = sorted({r.get("growth", 0.3) for r in rules})
    if provider != "mmg" and len(growth) > 1:
        notes.append("per-rule growth rates are not supported")
    return dict(provider=provider, options=options, unsupported=notes)


__all__ = [
    "KINDS",
    "MODES",
    "check_rule",
    "combine",
    "curvature_rule",
    "estimate",
    "gap_rule",
    "limit_growth",
    "mesh_edges",
    "paint_rule",
    "translate",
]
