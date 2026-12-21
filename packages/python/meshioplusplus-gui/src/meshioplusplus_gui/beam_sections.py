"""Beam cross-section profiles and ply stack-up reports (Qt-free)."""

import math

import numpy as np


def profile(kind, **d):
    """Outline ``(n, 2)`` of a common section, counter-clockwise.

    Kinds: ``rect(b, h)``, ``circle(d)``, ``tube(d, t)``, ``box(b, h, t)``,
    ``i(b, h, tf, tw)`` and ``custom(points)``.  A hollow section returns the
    outer outline and carries the inner one under ``hole``; use
    ``section_properties`` on the pair.
    """
    outer, hole = _outline(kind, d)
    return outer if hole is None else (outer, hole)


def _circle(r, n=64):
    a = np.linspace(0, 2 * math.pi, n, endpoint=False)
    return np.c_[r * np.cos(a), r * np.sin(a)]


def _rect(b, h):
    return np.array(
        [[-b / 2, -h / 2], [b / 2, -h / 2], [b / 2, h / 2], [-b / 2, h / 2]]
    )


def _outline(kind, d):
    if kind == "rect":
        return _rect(d["b"], d["h"]), None
    if kind == "circle":
        return _circle(d["d"] / 2), None
    if kind == "tube":
        if d["t"] <= 0 or 2 * d["t"] >= d["d"]:
            raise ValueError("the wall must be thinner than the radius")
        return _circle(d["d"] / 2), _circle(d["d"] / 2 - d["t"])
    if kind == "box":
        if 2 * d["t"] >= min(d["b"], d["h"]) or d["t"] <= 0:
            raise ValueError("the wall is thicker than the box")
        return _rect(d["b"], d["h"]), _rect(d["b"] - 2 * d["t"], d["h"] - 2 * d["t"])
    if kind == "i":
        b, h, tf, tw = d["b"], d["h"], d["tf"], d["tw"]
        if 2 * tf >= h or tw >= b:
            raise ValueError("the flanges or web do not fit the section")
        x, y = b / 2, h / 2
        w = tw / 2
        pts = [(-x, -y), (x, -y), (x, -y + tf), (w, -y + tf), (w, y - tf), (x, y - tf)]
        pts += [
            (x, y),
            (-x, y),
            (-x, y - tf),
            (-w, y - tf),
            (-w, -y + tf),
            (-x, -y + tf),
        ]
        return np.array(pts, float), None
    if kind == "custom":
        p = np.asarray(d["points"], float)
        if p.ndim != 2 or p.shape[1] != 2 or len(p) < 3:
            raise ValueError("a custom profile needs at least three (y, z) points")
        return p, None
    raise ValueError(f"unknown profile kind {kind!r}")


def _poly(p):
    x, y = p[:, 0], p[:, 1]
    x1, y1 = np.roll(x, -1), np.roll(y, -1)
    c = x * y1 - x1 * y
    a = c.sum() / 2
    cx = ((x + x1) * c).sum() / 6
    cy = ((y + y1) * c).sum() / 6
    ixx = ((y * y + y * y1 + y1 * y1) * c).sum() / 12
    iyy = ((x * x + x * x1 + x1 * x1) * c).sum() / 12
    ixy = ((x * y1 + 2 * x * y + 2 * x1 * y1 + x1 * y) * c).sum() / 24
    return a, cx, cy, ixx, iyy, ixy


def section_properties(outer, hole=None):
    """Area, centroid, second moments about the centroid, principal angle.

    Returns ``dict(area, centroid, iyy, izz, iyz, principal_angle, i1, i2)``
    where ``iyy`` is the moment about the horizontal axis.  Angles are in
    degrees.
    """
    parts = [(np.asarray(outer, float), 1.0)]
    if hole is not None:
        parts.append((np.asarray(hole, float), -1.0))
    area = sx = sy = ixx = iyy = ixy = 0.0
    for p, sign in parts:
        a, cx, cy, xx, yy, xy = _poly(p)
        if a < 0:  # clockwise: flip every signed moment
            a, cx, cy, xx, yy, xy = -a, -cx, -cy, -xx, -yy, -xy
        # _poly returns first moments already divided by 6 (= area * centroid)
        area += sign * a
        sx += sign * cx
        sy += sign * cy
        ixx += sign * xx
        iyy += sign * yy
        ixy += sign * xy
    if area <= 0:
        raise ValueError("the section has no area")
    cx, cy = sx / area, sy / area
    ixx_c, iyy_c, ixy_c = ixx - area * cy**2, iyy - area * cx**2, ixy - area * cx * cy
    mean, diff = (ixx_c + iyy_c) / 2, math.hypot((ixx_c - iyy_c) / 2, ixy_c)
    return {
        "area": float(area),
        "centroid": (float(cx), float(cy)),
        "iyy": float(ixx_c),
        "izz": float(iyy_c),
        "iyz": float(ixy_c),
        "principal_angle": math.degrees(0.5 * math.atan2(-2 * ixy_c, ixx_c - iyy_c)),
        "i1": float(mean + diff),
        "i2": float(mean - diff),
    }


def stack_report(layup, density=None, drops=None):
    """Stacking picture of a laminate: one row per ply, bottom to top.

    Rows hold ``(index, angle, thickness, z_bottom, z_top)``.  ``density``
    (mass per volume) adds ``mass_per_area``; ``drops`` is a list of ply
    indices removed locally and gives the thickness of the dropped region.
    """
    z = layup.z_levels()
    rows = [(k, a, t, z[k], z[k + 1]) for k, (a, t) in enumerate(layup.plies)]
    out = {"rows": rows, "thickness": layup.thickness}
    if density is not None:
        out["mass_per_area"] = float(density) * layup.thickness
    if drops:
        drop = {int(i) for i in drops}
        if any(i < 0 or i >= len(rows) for i in drop):
            raise ValueError("a dropped ply does not exist")
        out["thickness_after_drop"] = layup.thickness - sum(
            t for k, (_, t) in enumerate(layup.plies) if k in drop
        )
        out["dropped_plies"] = sorted(drop)
    return out


def order_chain(segments):
    """Order line cells ``(a, b)`` into one open path (no Qt).

    Returns the node indices along the path, starting at the lower-numbered
    end.  Raises ``ValueError`` when the cells branch, form a closed loop or
    fall into several pieces, naming the first node where that happens."""
    nbr = {}
    for a, b in segments:
        a, b = int(a), int(b)
        if a == b:
            raise ValueError(f"member {a}-{b} has the same node at both ends")
        nbr.setdefault(a, []).append(b)
        nbr.setdefault(b, []).append(a)
    if not nbr:
        raise ValueError("there are no line cells")
    for node, ns in sorted(nbr.items()):
        if len(ns) > 2:
            raise ValueError(f"node {node} joins {len(ns)} members: not a chain")
    ends = sorted(n for n, ns in nbr.items() if len(ns) == 1)
    if not ends:
        raise ValueError("the members form a closed loop")
    path, seen = [ends[0]], {ends[0]}
    while True:
        nxt = [n for n in nbr[path[-1]] if n not in seen]
        if not nxt:
            break
        path.append(nxt[0])
        seen.add(nxt[0])
    if len(path) != len(nbr):
        raise ValueError("the members fall into more than one chain")
    return path


def chain_frames(points, ups, start_up=None, twist_limit=30.0):
    """Propagate beam frames along a chain of nodes and flag trouble.

    ``points`` are the chain's nodes in order; ``ups`` gives each member's
    section "up" vector (``len(points) - 1`` rows, or ``None`` to carry the
    start frame by parallel transport).  Returns ``dict(frames, twist,
    flags)``: ``frames`` holds one ``(tangent, up, side)`` per member, ``twist``
    the rotation in degrees about the beam axis between consecutive members
    after removing the bend, and ``flags`` lists ``(member, reason)`` for
    twists above ``twist_limit`` degrees and for reversed or zero-length
    members (a tangent turning back on itself).
    """
    pts = np.asarray(points, float)
    if pts.ndim != 2 or pts.shape[1] != 3 or len(pts) < 2:
        raise ValueError("a chain needs at least two 3D nodes")
    n = len(pts) - 1
    if ups is not None and len(ups) != n:
        raise ValueError("give one up vector per member")
    flags, frames, twist = [], [], [0.0]
    prev_t = prev_u = None
    for i in range(n):
        d = pts[i + 1] - pts[i]
        length = np.linalg.norm(d)
        if length < 1e-12:
            flags.append((i, "zero-length member"))
            frames.append(frames[-1] if frames else None)
            twist.append(0.0) if i else None
            continue
        t = d / length
        if prev_t is not None and float(t @ prev_t) < -0.5:
            flags.append((i, "reversed member"))
        carried = None
        if prev_t is not None:  # carry the previous up around the bend
            axis = np.cross(prev_t, t)
            s = np.linalg.norm(axis)
            carried = prev_u
            if s > 1e-12:
                carried = _rotate(prev_u, axis / s, math.atan2(s, float(prev_t @ t)))
        if ups is not None:
            u = np.asarray(ups[i], float)
        elif carried is not None:
            u = carried
        elif start_up is not None:
            u = np.asarray(start_up, float)
        else:
            u = np.array([0.0, 0.0, 1.0])
        u = u - (u @ t) * t
        if np.linalg.norm(u) < 1e-12:  # up parallel to the axis: pick any
            u = np.cross(t, [1.0, 0, 0] if abs(t[0]) < 0.9 else [0, 1.0, 0])
        u /= np.linalg.norm(u)
        if carried is not None:
            carried = carried - (carried @ t) * t
            nc = np.linalg.norm(carried)
            if nc > 1e-12:
                carried /= nc
                ang = math.degrees(
                    math.atan2(float(np.cross(carried, u) @ t), float(carried @ u))
                )
                twist.append(ang)
                if abs(ang) > twist_limit and ups is not None:
                    flags.append((i, f"twist of {ang:.1f} deg"))
            else:
                twist.append(0.0)
        frames.append((t, u, np.cross(t, u)))
        prev_t, prev_u = t, u
    return {"frames": frames, "twist": twist[:n], "flags": flags}


def _rotate(v, axis, angle):
    c, s = math.cos(angle), math.sin(angle)
    return v * c + np.cross(axis, v) * s + axis * (axis @ v) * (1 - c)


DOFS = ("ux", "uy", "uz", "rx", "ry", "rz")
OFFSETS = {"bottom": -0.5, "middle": 0.0, "top": 0.5}


def shell_surfaces(points, normals, thickness, offset="middle"):
    """Top and bottom surface points of a shell at its physical thickness.

    ``points`` are the reference-surface nodes, ``normals`` the unit shell
    normals (one per node), ``thickness`` a number or one value per node.
    ``offset`` places the reference surface: ``"bottom"``, ``"middle"``,
    ``"top"`` or a fraction of the thickness in ``[-0.5, 0.5]`` that the
    reference sits above the mid-plane.  Returns ``dict(top, bottom, middle)``
    and ``shift``, the distance from the reference surface to the mid-plane.
    """
    p = np.asarray(points, float)
    n = np.asarray(normals, float)
    if p.shape != n.shape or p.ndim != 2 or p.shape[1] != 3:
        raise ValueError("points and normals must both be (n, 3)")
    t = np.broadcast_to(np.asarray(thickness, float), (len(p),))
    if np.any(t <= 0):
        raise ValueError("the thickness must be positive")
    if isinstance(offset, str) and offset not in OFFSETS:
        raise ValueError(f"unknown offset {offset!r}")
    frac = OFFSETS[offset] if isinstance(offset, str) else float(offset)
    if not -0.5 <= frac <= 0.5:
        raise ValueError("an offset fraction lies between -0.5 and 0.5")
    # the reference surface at ``frac`` above the mid-plane: mid-plane sits
    # ``frac * t`` below it along the normal
    mid = p - (frac * t)[:, None] * n
    half = (t / 2)[:, None] * n
    return {"top": mid + half, "bottom": mid - half, "middle": mid, "shift": frac * t}


def reverse_patch(cells, seed_cell):
    """Cells reachable from ``seed_cell`` across shared edges (a connected
    patch); reversing their normals is previewed by the caller.  ``cells``
    are index tuples; returns the sorted list of member cell indices."""
    edges = {}
    for ci, c in enumerate(cells):
        for k in range(len(c)):
            e = tuple(sorted((c[k], c[(k + 1) % len(c)])))
            edges.setdefault(e, []).append(ci)
    seen, stack = {int(seed_cell)}, [int(seed_cell)]
    while stack:
        ci = stack.pop()
        c = cells[ci]
        for k in range(len(c)):
            e = tuple(sorted((c[k], c[(k + 1) % len(c)])))
            for nb in edges[e]:
                if nb not in seen:
                    seen.add(nb)
                    stack.append(nb)
    return sorted(seen)


def check_releases(members, restrained=None):
    """Find mechanisms caused by end releases along beam chains.

    ``members`` maps a name to ``(node_a, node_b, released_a, released_b)``
    where the released sets name DOFs (``ux`` .. ``rz``) freed at each end.
    ``restrained`` maps node -> set of fixed DOFs.  Returns
    ``(member or node, reason)`` rows: a member that releases every
    translation at both ends or all of its end DOFs at one end, a node whose
    members all release the same rotation with no restraint of it (a
    hinge mechanism) and a member whose two ends release the same
    translation (it carries nothing along it).
    """
    restrained = restrained or {}
    rows = []
    at_node = {}
    for name, (a, b, ra, rb) in sorted(members.items()):
        ra, rb = set(ra), set(rb)
        bad = (ra | rb) - set(DOFS)
        if bad:
            raise ValueError(f"member {name!r} releases unknown {sorted(bad)[0]!r}")
        if ra >= set(DOFS) or rb >= set(DOFS):
            rows.append((name, "an end releases every degree of freedom"))
        for dof in ("ux", "uy", "uz"):
            if dof in ra and dof in rb:
                rows.append((name, f"both ends release {dof}"))
        at_node.setdefault(a, []).append(ra)
        at_node.setdefault(b, []).append(rb)
    for node in sorted(at_node):
        for dof in ("rx", "ry", "rz"):
            if dof in restrained.get(node, ()):
                continue
            if len(at_node[node]) > 1 and all(dof in r for r in at_node[node]):
                rows.append((node, f"every member releases {dof}: hinge mechanism"))
    return rows


def frame_overlay(points, frames, scale=0.2):
    """Line segments drawing each member's frame for the viewport: the
    member itself, then its up (``scale`` times the member length) and side
    axes from the midpoint.  Returns ``(vertices, segments)`` ready for
    ``Scene.show_overlay_lines``; zero-length members are skipped."""
    pts = np.asarray(points, float)
    verts, segs = [], []
    for i, frame in enumerate(frames):
        if frame is None:
            continue
        a, b = pts[i], pts[i + 1]
        length = float(np.linalg.norm(b - a))
        if length < 1e-12:
            continue
        mid = (a + b) / 2
        base = len(verts)
        verts += [
            a,
            b,
            mid,
            mid + frame[1] * scale * length,
            mid + frame[2] * scale * length,
        ]
        segs += [(base, base + 1), (base + 2, base + 3), (base + 2, base + 4)]
    return np.array(verts, float).reshape(-1, 3), np.array(segs, int).reshape(-1, 2)


def vertex_normals(points, faces):
    """Unit area-weighted vertex normals of triangles and quadrilaterals;
    points on no face get a zero normal."""
    pts = np.asarray(points, float)
    nrm = np.zeros((len(pts), 3))
    for f in faces:
        f = [int(i) for i in f]
        tris = [f] if len(f) == 3 else [[f[0], f[1], f[2]], [f[0], f[2], f[3]]]
        for a, b, c in tris:
            n = np.cross(pts[b] - pts[a], pts[c] - pts[a])
            for i in (a, b, c):
                nrm[i] += n
    length = np.linalg.norm(nrm, axis=1)
    nrm[length > 0] /= length[length > 0][:, None]
    return nrm


def shell_overlay(points, faces, thickness, offset="middle"):
    """Line segments showing a shell at physical thickness for the viewport:
    the edges of the top and bottom surfaces and a vertical line at every
    used node.  Returns ``(vertices, segments)`` for
    ``Scene.show_overlay_lines``."""
    pts = np.asarray(points, float)
    used = sorted({int(i) for f in faces for i in f})
    if not used:
        raise ValueError("give at least one face")
    nrm = vertex_normals(pts, faces)
    surf = shell_surfaces(pts, nrm, thickness, offset)
    n = len(pts)
    verts = np.vstack([surf["top"], surf["bottom"]])
    segs = set()
    for f in faces:
        f = [int(i) for i in f]
        for k in range(len(f)):
            a, b = sorted((f[k], f[(k + 1) % len(f)]))
            segs.add((a, b))
    out = []
    for a, b in sorted(segs):
        out += [(a, b), (n + a, n + b)]
    out += [(i, n + i) for i in used]
    return verts, np.array(out, int)


def nearest_face(points, faces, position):
    """Index (into ``faces``) of the face whose centroid is closest to
    ``position``; raises ``ValueError`` without faces."""
    if not len(faces):
        raise ValueError("there are no faces")
    pts = np.asarray(points, float)
    cen = np.array([pts[[int(i) for i in f]].mean(axis=0) for f in faces])
    return int(np.argmin(np.linalg.norm(cen - np.asarray(position, float), axis=1)))


def rotated_principal_axes(
    ixx: float, iyy: float, ixy: float = 0.0, roll_deg: float = 0.0
):
    """Rotate second moments and principal axes by ``roll_deg`` about the beam axis (20.26.2)."""
    th = float(np.radians(roll_deg))
    c, s = float(np.cos(th)), float(np.sin(th))
    avg = 0.5 * (float(ixx) + float(iyy))
    diff = 0.5 * (float(ixx) - float(iyy))
    c2, s2 = float(np.cos(2.0 * th)), float(np.sin(2.0 * th))
    ixx_r = avg + diff * c2 + float(ixy) * s2
    iyy_r = avg - diff * c2 - float(ixy) * s2
    ixy_r = -diff * s2 + float(ixy) * c2
    return {
        "ixx": ixx_r,
        "iyy": iyy_r,
        "ixy": ixy_r,
        "axis_1": (c, s),
        "axis_2": (-s, c),
    }
