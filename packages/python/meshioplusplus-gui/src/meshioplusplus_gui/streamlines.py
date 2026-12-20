"""Streamline and pathline integration through a vector field (no Qt)."""

from __future__ import annotations

import numpy as np


def flow_frame(mesh, field, scalar=None):
    """Three-dimensional coordinates and velocities, optionally with a scalar."""
    points = np.asarray(mesh.points, float)
    vector = np.asarray(mesh.point_data[field], float)
    if vector.shape not in ((len(points), 2), (len(points), 3)):
        raise ValueError("a vector field is needed")
    if not len(points):
        raise ValueError("the flow mesh has no points")
    xyz = np.zeros((len(points), 3))
    xyz[:, : points.shape[1]] = points
    values = np.zeros((len(points), 4 if scalar else 3))
    values[:, : vector.shape[1]] = vector
    if scalar:
        data = np.asarray(mesh.point_data[scalar], float)
        if data.shape != (len(points),):
            raise ValueError("a scalar point field is needed")
        values[:, 3] = data
    return xyz, values


def sample_flow(points, values, x, times=None, t=None):
    """Sample all channels with the same four nearest nodes and time weights."""
    d = np.linalg.norm(points - x, axis=1)
    k = min(4, len(points))
    near = np.argpartition(d, k - 1)[:k]
    if times is None:
        local = values[near]
    else:
        local = interpolate_in_time(times, values, t, nodes=near)
        if local is None:
            return None
    distances = d[near]
    if distances.min() < 1e-12:
        return local[distances.argmin()]
    return np.average(local, axis=0, weights=1.0 / distances)


def release_window(times, release, stop, backward):
    """Validate a directed interval within the recorded times."""
    first, last = (times[-1], times[0]) if backward else (times[0], times[-1])
    start = first if release is None else float(release)
    end = last if stop is None else float(stop)
    if not (times[0] <= start <= times[-1] and times[0] <= end <= times[-1]):
        raise ValueError("release and stop must be inside the recorded time range")
    if (start - end if backward else end - start) <= 0:
        raise ValueError("stop must follow release in the integration direction")
    return start, end


def rk4(field, seed, step, max_steps=1000, bounds=None, min_speed=1e-12):
    """Integrate dx/ds = field(x) with fixed-step RK4. Stops at ``bounds``
    ``(lo, hi)``, at stagnation or after ``max_steps``. Returns the points and
    the reason it stopped."""
    x = np.asarray(seed, float)
    pts = [x.copy()]
    reason = "max_steps"
    for _ in range(max_steps):
        k1 = np.asarray(field(x), float)
        if np.linalg.norm(k1) < min_speed:
            reason = "stagnation"
            break
        k2 = np.asarray(field(x + step / 2 * k1), float)
        k3 = np.asarray(field(x + step / 2 * k2), float)
        k4 = np.asarray(field(x + step * k3), float)
        x = x + step / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if bounds is not None and (np.any(x < bounds[0]) or np.any(x > bounds[1])):
            reason = "left domain"
            break
        pts.append(x.copy())
    return np.array(pts), reason


def length(points):
    return float(np.linalg.norm(np.diff(points, axis=0), axis=1).sum())


def seeds_on_line(a, b, n):
    return np.linspace(np.asarray(a, float), np.asarray(b, float), n)


def seeds_on_ring(centre, axis, radius, n):
    """``n`` seeds on a circle about ``centre`` in the plane normal to ``axis``."""
    a = np.asarray(axis, float)
    if np.linalg.norm(a) == 0:
        raise ValueError("the ring axis needs a direction")
    a = a / np.linalg.norm(a)
    helper = np.array([0.0, 0.0, 1.0]) if abs(a[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    u = np.cross(a, helper)
    u /= np.linalg.norm(u)
    v = np.cross(a, u)
    ang = np.linspace(0.0, 2 * np.pi, int(n), endpoint=False)
    return np.asarray(centre, float) + radius * (
        np.cos(ang)[:, None] * u + np.sin(ang)[:, None] * v
    )


def seeds_on_patch(a, b, n):
    """An ``n`` by ``n`` grid of seeds across the rectangle whose opposite
    corners are ``a`` and ``b``. The two corners must differ in at least two
    coordinates; the axis they share (or the smallest extent) is the normal."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    extent = np.abs(b - a)
    if np.count_nonzero(extent > 1e-12) < 2 and n > 1:
        raise ValueError("a patch needs corners that differ in two coordinates")
    flat = int(np.argmin(extent))
    free = [k for k in range(3) if k != flat]
    s = np.linspace(0.0, 1.0, int(n))
    out = []
    for u in s:
        for v in s:
            x = a.copy()
            x[free[0]] = a[free[0]] + u * (b[free[0]] - a[free[0]])
            x[free[1]] = a[free[1]] + v * (b[free[1]] - a[free[1]])
            out.append(x)
    return np.array(out)


def divergence_free_error(field, points, h=1e-5):
    """Largest |div f| at the points, a check on incompressible data."""
    worst = 0.0
    for p in np.atleast_2d(points):
        d = 0.0
        for k in range(len(p)):
            e = np.zeros(len(p))
            e[k] = h
            d += (field(p + e)[k] - field(p - e)[k]) / (2 * h)
        worst = max(worst, abs(d))
    return worst


def interpolate_in_time(times, values, t, *, nodes=None):
    """Linear interpolation of per-step ``values`` (shape ``(steps, ...)``) at
    time ``t``; ``None`` outside the recorded interval."""
    times = np.asarray(times, float)
    if t < times[0] - 1e-12 or t > times[-1] + 1e-12:
        return None
    if len(times) == 1:
        return values[0] if nodes is None else values[0][nodes]
    k = int(np.clip(np.searchsorted(times, t, side="right") - 1, 0, len(times) - 2))
    span = times[k + 1] - times[k]
    w = 0.0 if span == 0 else (t - times[k]) / span
    left, right = values[k], values[k + 1]
    if nodes is not None:
        left, right = left[nodes], right[nodes]
    return (1 - w) * left + w * right


def pathline(field, seed, t0, dt, max_steps=1000, bounds=None, t_end=None):
    """Trace a particle through a time-dependent ``field(x, t)`` with RK4.

    Unlike a streamline the velocity changes while the particle moves, so each
    stage is sampled at its own time. ``dt`` may be negative to integrate
    backward; with ``t_end`` the last step is shortened to land on it. Stops on leaving ``bounds``, when ``field`` returns ``None`` (the
    recorded time range ended, or the particle left the mesh), at ``t_end`` or
    after ``max_steps``. Returns the points, their times and the stop reason."""
    x = np.asarray(seed, float)
    t = float(t0)
    pts, times = [x.copy()], [t]
    reason = "max_steps"
    for _ in range(max_steps):
        if t_end is not None and (t - t_end) * np.sign(dt) >= 0:
            reason = "end time"
            break
        h = dt
        if t_end is not None and abs(t_end - t) <= abs(dt):
            h = t_end - t  # land exactly on the end time
        stages = []
        probe = ((0.0, 0.0), (0.5, 0.5), (0.5, 0.5), (1.0, 1.0))
        k = np.zeros(3)
        for n, (tf, xf) in enumerate(probe):
            v = field(x + xf * h * k if n else x, t + tf * h)
            if v is None:
                reason = "left time range"
                break
            k = np.asarray(v, float)
            stages.append(k)
        else:
            x = x + h / 6 * (stages[0] + 2 * stages[1] + 2 * stages[2] + stages[3])
            t += h
            if bounds is not None and (np.any(x < bounds[0]) or np.any(x > bounds[1])):
                reason = "left domain"
                break
            pts.append(x.copy())
            times.append(t)
            if t_end is not None and abs(t - t_end) <= 1e-12:
                reason = "end time"
                break
            continue
        break
    return np.array(pts), np.array(times), reason


def split_lines(cells):
    """Group consecutive ``[a, b]`` segments into polylines: a new line starts
    where a segment does not begin at the previous one's end. Returns lists of
    point indices."""
    lines = []
    for a, b in np.asarray(cells, int).reshape(-1, 2):
        if lines and lines[-1][-1] == a:
            lines[-1].append(int(b))
        else:
            lines.append([int(a), int(b)])
    return lines


def trajectory_stats(points, cells, reasons=None, times=None):
    """One row per traced line: ``points``, travelled ``length``, ``duration``
    (``None`` without ``times``), the stop ``reason`` and the ``end`` position.

    ``reasons`` lists the stop reasons of the seeds in order; seeds that
    produced no line have no row, so the reasons are matched only when their
    number equals the line count, and left out (``None``) otherwise."""
    pts = np.asarray(points, float)
    lines = split_lines(cells)
    match = reasons is not None and len(reasons) == len(lines)
    rows = []
    for k, line in enumerate(lines):
        xs = pts[line]
        rows.append(
            dict(
                index=k,
                points=len(line),
                length=length(xs),
                duration=(
                    None
                    if times is None
                    else float(abs(times[line[-1]] - times[line[0]]))
                ),
                reason=reasons[k] if match else None,
                end=xs[-1].tolist(),
            )
        )
    return rows


def group_trajectories(rows):
    """Count lines per stop reason, as ``{reason: [line indices]}``."""
    out = {}
    for r in rows:
        out.setdefault(r["reason"] or "unknown", []).append(r["index"])
    return out


def patch_centres(mesh, names=None):
    """``{patch name: facet centres}`` of a mesh's named boundary regions.

    A patch is a region or cell set with at least one facet (a cell of
    dimension below that of the mesh's highest-dimensional cells; on a mesh of
    one dimension only, every cell counts). ``names``
    restricts the choice; by default every region and cell set is looked at."""
    from .layers import _region_cell_indices

    pts = np.asarray(mesh.points, float)
    pts3 = np.zeros((len(pts), 3))
    pts3[:, : pts.shape[1]] = pts
    top = max((b.dim for b in mesh.cells), default=0)
    if all(b.dim == top for b in mesh.cells):
        top += 1  # a surface mesh: its own cells are the patches
    centres, dims = [], []
    for block in mesh.cells:
        data = np.asarray(block.data)
        if data.ndim == 2 and len(data):
            centres.append(pts3[data].mean(axis=1))
        else:
            centres.append(np.zeros((len(block), 3)))
        dims.append(np.full(len(block), block.dim))
    if not centres:
        return {}
    allc, alld = np.vstack(centres), np.concatenate(dims)
    found = list(names) if names is not None else []
    if names is None:
        found += [r.name for r in (getattr(mesh, "regions", None) or [])]
        found += list((getattr(mesh, "cell_sets", None) or {}).keys())
    out = {}
    for name in dict.fromkeys(found):
        idx = _region_cell_indices(mesh, name)
        idx = idx[alld[idx] < top] if len(idx) else idx
        if len(idx):
            out[name] = allc[idx]
    return out


def exit_patches(ends, patches, within=None):
    """For each end position, the patch it is nearest to and the distance.

    ``within`` is a distance (``None`` for no limit) beyond which an end is
    ``'none'`` (a trapped or free-floating end). Returns ``[(name, distance)]``."""
    out = []
    for x in np.asarray(ends, float).reshape(-1, 3):
        best, name = np.inf, "none"
        for patch, c in patches.items():
            d = float(np.linalg.norm(c - x, axis=1).min())
            if d < best:
                best, name = d, patch
        if within is not None and best > within:
            name = "none"
        out.append((name, best))
    return out


def seeds_in_grid(a, b, n):
    """An ``n`` per side lattice of seeds filling the box with opposite
    corners ``a`` and ``b`` (a degenerate side gives a flat patch)."""
    n = int(n)
    if n < 1:
        raise ValueError("at least one seed per side")
    a, b = np.asarray(a, float), np.asarray(b, float)
    axes = [np.linspace(a[k], b[k], n) if a[k] != b[k] else [a[k]] for k in range(3)]
    return np.array(np.meshgrid(*axes, indexing="ij")).reshape(3, -1).T


def clip_seeds(seeds, points, within=None):
    """Keep the seeds that lie within ``within`` of a mesh node.

    By default ``within`` is the typical node spacing (the bounding-box
    diagonal over the cube root of the node count), which drops seeds in
    the empty space around the model. Returns the kept seeds and a boolean
    mask over the input."""
    seeds = np.asarray(seeds, float).reshape(-1, 3)
    pts = np.asarray(points, float)
    pts3 = np.zeros((len(pts), 3))
    pts3[:, : pts.shape[1]] = pts
    if within is None:
        span = np.linalg.norm(pts3.max(axis=0) - pts3.min(axis=0))
        within = span / max(len(pts3), 1) ** (1 / 3)
    keep = np.array(
        [np.linalg.norm(pts3 - x, axis=1).min() <= within for x in seeds], bool
    )
    return seeds[keep], keep


def clip_seeds_to_box(seeds, lo, hi):
    """Keep the seeds inside the box ``lo`` to ``hi`` (corners in any order).

    Returns the kept seeds and a boolean mask over the input."""
    seeds = np.asarray(seeds, float).reshape(-1, 3)
    a, c = np.asarray(lo, float), np.asarray(hi, float)
    low, high = np.minimum(a, c), np.maximum(a, c)
    keep = np.all((seeds >= low) & (seeds <= high), axis=1)
    return seeds[keep], keep


def clip_seeds_to_region(seeds, mesh, region, within=None):
    """Keep the seeds within ``within`` of a node of the named region.

    ``within`` defaults to the typical node spacing of the region's nodes (as
    in :func:`clip_seeds`). Raises ``ValueError`` for a region with no cells.
    Returns the kept seeds and a boolean mask over the input."""
    from .layers import _region_cell_indices

    ids = {int(c) for c in _region_cell_indices(mesh, region)}
    if not ids:
        raise ValueError(f"region {region!r} has no cells")
    nodes, offset = set(), 0
    for block in mesh.cells:
        for k, row in enumerate(np.asarray(block.data, dtype=np.int64)):
            if offset + k in ids:
                nodes.update(int(v) for v in row)
        offset += len(block)
    pts = np.asarray(mesh.points, float)[sorted(nodes)]
    return clip_seeds(seeds, pts, within)


def arrow_marks(points, cells, spacing, size=None):
    """Arrowheads at equal arc-length steps along traced lines.

    Every polyline (see :func:`split_lines`) gets an arrow at ``spacing``,
    ``2 * spacing`` ... from its start, pointing the way the line was traced.
    Each arrow is two barbs of length ``size`` (default a quarter of the
    spacing) swept back at 25 degrees; the barbs are drawn with the tip as
    their shared end. Returns ``(vertices, segments, positions)``: an
    ``(m, 3)`` array, ``(k, 2)`` index pairs and the ``(n, 3)`` arrow tips."""
    if not spacing > 0:
        raise ValueError("the spacing must be positive")
    size = spacing / 4 if size is None else float(size)
    pts = np.asarray(points, float)
    verts, segs, tips = [], [], []
    for line in split_lines(cells):
        xs = pts[line]
        seg = np.linalg.norm(np.diff(xs, axis=0), axis=1)
        arc = np.concatenate([[0.0], np.cumsum(seg)])
        for s in np.arange(spacing, arc[-1] + 1e-12, spacing):
            k = int(np.clip(np.searchsorted(arc, s, side="right") - 1, 0, len(seg) - 1))
            if seg[k] == 0:
                continue
            d = (xs[k + 1] - xs[k]) / seg[k]
            u = (s - arc[k]) / seg[k]
            tip = xs[k] + u * (xs[k + 1] - xs[k])
            # Any vector not parallel to d gives the plane of the barbs.
            ref = (
                np.array([0.0, 0.0, 1.0]) if abs(d[2]) < 0.9 else np.array([1.0, 0, 0])
            )
            side = np.cross(d, ref)
            side /= np.linalg.norm(side)
            back = -np.cos(np.radians(25)) * d * size
            wing = np.sin(np.radians(25)) * side * size
            base = len(verts)
            verts.extend([tip + back + wing, tip, tip + back - wing])
            segs.extend([[base, base + 1], [base + 2, base + 1]])
            tips.append(tip)
    return np.array(verts).reshape(-1, 3), segs, np.array(tips).reshape(-1, 3)


def ribbon_mesh(points, cells, width, hint=None):
    """Flat ribbons along traced lines, as triangles.

    Each polyline (see :func:`split_lines`) becomes a strip ``width`` wide.
    The strip's side direction is carried along the line without twisting
    (parallel transport) from a start perpendicular to the first segment, or,
    where ``hint`` (one vector per point, for example the vorticity) is given,
    follows its part perpendicular to the line, so the ribbon turns with the
    flow's rotation. Returns ``(vertices, triangles, source)``: the strip
    corners, ``(k, 3)`` triangle indices and, per vertex, the index of the line
    point it was made from (to carry point data over)."""
    if not width > 0:
        raise ValueError("the ribbon width must be positive")
    pts = np.asarray(points, float)
    hints = None if hint is None else np.asarray(hint, float)
    if hints is not None and hints.shape != pts.shape:
        raise ValueError("give one hint vector per point")
    verts, tris, source = [], [], []
    for line in split_lines(cells):
        xs = pts[line]
        tang = np.gradient(xs, axis=0) if len(xs) > 2 else np.diff(xs, axis=0)
        if len(xs) == 2:
            tang = np.vstack([tang[0], tang[0]])
        norm = np.linalg.norm(tang, axis=1)
        if np.any(norm == 0):
            continue
        tang = tang / norm[:, None]
        ref = (
            np.array([0.0, 0.0, 1.0])
            if abs(tang[0, 2]) < 0.9
            else np.array([1.0, 0.0, 0.0])
        )
        side = np.cross(tang[0], ref)
        side /= np.linalg.norm(side)
        sides = []
        for i, t in enumerate(tang):
            if i:  # parallel transport: drop the part along the new tangent
                side = side - np.dot(side, t) * t
                if np.linalg.norm(side) < 1e-12:
                    side = np.cross(t, ref)
            if hints is not None:
                h = hints[line[i]]
                h = h - np.dot(h, t) * t
                if np.linalg.norm(h) > 1e-12:
                    side = np.cross(t, h)
            side = side / np.linalg.norm(side)
            sides.append(side)
        base = len(verts)
        for i, p in enumerate(line):
            verts.append(xs[i] - 0.5 * width * sides[i])
            verts.append(xs[i] + 0.5 * width * sides[i])
            source.extend([p, p])
        for i in range(len(line) - 1):
            a = base + 2 * i
            tris.append([a, a + 1, a + 2])
            tris.append([a + 1, a + 3, a + 2])
    return np.array(verts).reshape(-1, 3), np.array(tris, int).reshape(-1, 3), source
