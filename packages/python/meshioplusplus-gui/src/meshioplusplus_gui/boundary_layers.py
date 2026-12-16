"""Boundary layer design calculator, fluid region roles and collision checks (18.3.3).

Nothing here imports Qt or VTK. Computes consistent geometric-progression layer
parameters, estimates optional y+ first-cell height with explicit fluid
assumptions, and detects boundary-layer collisions in narrowing channels while
retaining all boundary region names.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Optional

import numpy as np

from .layers import _region_cell_indices


@dataclass
class LayerStackSpec:
    """Consistent geometric boundary-layer stack parameters."""

    first_height: float
    growth_ratio: float
    num_layers: int
    total_thickness: float
    layer_heights: list[float] = field(default_factory=list)


def compute_layer_stack(
    *,
    first_height: Optional[float] = None,
    growth_ratio: Optional[float] = None,
    num_layers: Optional[int] = None,
    total_thickness: Optional[float] = None,
) -> LayerStackSpec:
    """Solve for the missing parameter from any 3 consistent boundary-layer inputs."""
    provided = sum(
        x is not None for x in (first_height, growth_ratio, num_layers, total_thickness)
    )
    if provided < 3:
        raise ValueError(
            "provide at least 3 of first_height, growth_ratio, num_layers, total_thickness"
        )
    if growth_ratio is not None and growth_ratio <= 0.0:
        raise ValueError("growth_ratio must be positive")
    if num_layers is not None and num_layers < 1:
        raise ValueError("num_layers must be >= 1")

    if total_thickness is None:
        assert (
            first_height is not None
            and growth_ratio is not None
            and num_layers is not None
        )
        h0, r, n = float(first_height), float(growth_ratio), int(num_layers)
        total = h0 * n if abs(r - 1.0) < 1e-12 else h0 * (r**n - 1.0) / (r - 1.0)
    elif first_height is None:
        assert (
            total_thickness is not None
            and growth_ratio is not None
            and num_layers is not None
        )
        total, r, n = float(total_thickness), float(growth_ratio), int(num_layers)
        h0 = total / n if abs(r - 1.0) < 1e-12 else total * (r - 1.0) / (r**n - 1.0)
    elif num_layers is None:
        assert (
            first_height is not None
            and growth_ratio is not None
            and total_thickness is not None
        )
        h0, r, total = float(first_height), float(growth_ratio), float(total_thickness)
        if abs(r - 1.0) < 1e-12:
            n = max(1, int(round(total / h0)))
        else:
            val = 1.0 + total * (r - 1.0) / h0
            if val <= 0.0:
                raise ValueError("inconsistent total_thickness and growth_ratio")
            n = max(1, int(round(math.log(val) / math.log(r))))
        total = h0 * n if abs(r - 1.0) < 1e-12 else h0 * (r**n - 1.0) / (r - 1.0)
    else:
        h0 = float(first_height)
        r = float(growth_ratio) if growth_ratio is not None else 1.2
        n = int(num_layers)
        total = float(total_thickness)

    heights = [h0 * (r**k) for k in range(n)]
    return LayerStackSpec(
        first_height=h0,
        growth_ratio=r,
        num_layers=n,
        total_thickness=float(sum(heights)),
        layer_heights=heights,
    )


def estimate_yplus_first_height(
    *,
    target_yplus: float,
    velocity: float,
    density: float,
    dynamic_viscosity: float,
    characteristic_length: float,
) -> dict[str, Any]:
    """Estimate first-layer height from flat-plate Schlichting skin-friction correlation."""
    re = density * velocity * characteristic_length / dynamic_viscosity
    if re <= 0.0:
        raise ValueError("Reynolds number must be positive")
    cf = (2.0 * math.log10(re) - 0.65) ** (-2.3)
    tau_w = 0.5 * cf * density * velocity**2
    u_tau = math.sqrt(tau_w / density)
    y1 = target_yplus * dynamic_viscosity / (density * u_tau)
    return {
        "first_height": y1,
        "reynolds": re,
        "u_tau": u_tau,
        "assumptions": "flat-plate turbulent boundary layer (Schlichting Cf correlation)",
    }


def detect_layer_collisions(
    mesh,
    wall_region: str,
    stack: LayerStackSpec,
    *,
    boundary_roles: Optional[dict[str, str]] = None,
) -> dict[str, Any]:
    """Detect where opposing boundary-layer fronts collide (e.g. a narrowing throat).

    For each wall facet, compares ``2 * stack.total_thickness`` against the
    local channel gap to opposing wall facets, identifying colliding facet IDs
    while reporting straight-section thickness and preserved boundary names.
    """
    pts = np.asarray(mesh.points, dtype=float)
    if pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
    wall_cells = _region_cell_indices(mesh, wall_region)
    if len(wall_cells) == 0:
        raise ValueError(f"wall region {wall_region!r} has no cells")

    centers = []
    normals = []
    cell_ids = []
    cset = set(int(c) for c in wall_cells)
    offset = 0
    for b in mesh.cells:
        if b.dim == 2:
            data = np.asarray(b.data, dtype=np.int64)
            for li, row in enumerate(data):
                gid = offset + li
                if gid not in cset:
                    continue
                p = pts[row]
                c = p.mean(axis=0)
                nrm = np.cross(p[1] - p[0], p[2] - p[0])
                ln = float(np.linalg.norm(nrm))
                if ln > 0.0:
                    centers.append(c)
                    normals.append(nrm / ln)
                    cell_ids.append(gid)
        offset += len(b)

    centers_arr = np.asarray(centers, dtype=float)
    normals_arr = np.asarray(normals, dtype=float)
    colliding: list[int] = []
    min_gap = float("inf")
    req_gap = 2.0 * stack.total_thickness

    for i in range(len(centers_arr)):
        # Find nearest opposing facet (dot(n_i, n_j) < -0.5)
        dots = normals_arr @ normals_arr[i]
        opp = np.flatnonzero(dots < -0.5)
        if len(opp) == 0:
            continue
        dists = np.linalg.norm(centers_arr[opp] - centers_arr[i], axis=1)
        d_min = float(dists.min())
        min_gap = min(min_gap, d_min)
        if d_min < req_gap:
            colliding.append(int(cell_ids[i]))

    preserved = sorted(
        {r.name for r in (getattr(mesh, "regions", None) or [])}
        | set((getattr(mesh, "cell_sets", None) or {}).keys())
    )
    return {
        "wall_region": wall_region,
        "stack_total_thickness": stack.total_thickness,
        "required_gap": req_gap,
        "min_detected_gap": min_gap if math.isfinite(min_gap) else None,
        "colliding_cells": colliding,
        "has_collisions": bool(colliding),
        "preserved_boundaries": preserved,
        "boundary_roles": dict(boundary_roles or {}),
    }


def collision_rays(
    mesh, wall_region: str, thickness: float, skip=None
) -> dict[str, Any]:
    """Rays from each wall facet towards the wall facing it, for a viewport
    preview of where a stack of ``thickness`` would close the channel.

    A facet's ray starts at its centre, points at the centre of the nearest
    facet whose normal opposes its own and is ``thickness`` long. ``gap`` is
    the distance between the two centres, ``clearance`` the gap left between
    the two fronts (``gap - 2 * thickness``; negative where they collide) and
    ``opposite`` the facing facet. Facets with nothing facing them have no ray;
    facet ids in ``skip`` (excluded or symmetry facets) get no ray but still
    count as facing walls.
    Returns ``cells`` (global facet ids), ``start``, ``end``, ``gap``,
    ``clearance``, ``opposite`` and ``colliding``, all in matching order."""
    if not thickness > 0:
        raise ValueError("thickness must be positive")
    pts = np.asarray(mesh.points, dtype=float)
    if pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
    wanted = {int(c) for c in _region_cell_indices(mesh, wall_region)}
    if not wanted:
        raise ValueError(f"wall region {wall_region!r} has no cells")
    blocked = {int(c) for c in (skip or ())}
    centres, normals, ids = [], [], []
    offset = 0
    for block in mesh.cells:
        if block.dim == 2:
            for k, row in enumerate(np.asarray(block.data, dtype=np.int64)):
                if offset + k not in wanted:
                    continue
                p = pts[row]
                n = np.cross(p[1] - p[0], p[2] - p[0])
                length = float(np.linalg.norm(n))
                if length > 0.0:
                    centres.append(p.mean(axis=0))
                    normals.append(n / length)
                    ids.append(offset + k)
        offset += len(block)
    c, nrm = np.asarray(centres), np.asarray(normals)
    out: dict[str, Any] = {
        k: [] for k in ("cells", "start", "end", "gap", "clearance", "opposite")
    }
    for i in range(len(c)):
        if ids[i] in blocked:
            continue
        facing = np.flatnonzero(nrm @ nrm[i] < -0.5)
        if not len(facing):
            continue
        dist = np.linalg.norm(c[facing] - c[i], axis=1)
        j = int(np.argmin(dist))
        direction = (c[facing[j]] - c[i]) / dist[j] if dist[j] > 0 else -nrm[i]
        out["cells"].append(ids[i])
        out["start"].append(c[i].tolist())
        out["end"].append((c[i] + direction * thickness).tolist())
        out["gap"].append(float(dist[j]))
        out["clearance"].append(float(dist[j] - 2.0 * thickness))
        out["opposite"].append(ids[int(facing[j])])
    out["colliding"] = [
        cell for cell, cl in zip(out["cells"], out["clearance"]) if cl < 0
    ]
    return out


def facet_normals(mesh, wall_region: str, length: float | None = None):
    """Centres and unit normals of the surface facets of ``wall_region``.

    The normal is the right-hand normal of the facet's node order. ``length``
    scales the returned segment ends (``end = centre + length * normal``);
    left ``None`` it is a tenth of the region's bounding-box diagonal.
    Returns ``cells`` (global facet ids), ``centre``, ``normal`` and ``end``;
    degenerate facets are skipped."""
    pts = np.asarray(mesh.points, dtype=float)
    if pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
    wanted = {int(c) for c in _region_cell_indices(mesh, wall_region)}
    if not wanted:
        raise ValueError(f"wall region {wall_region!r} has no cells")
    cells, centres, normals = [], [], []
    offset = 0
    for block in mesh.cells:
        if block.dim == 2:
            for k, row in enumerate(np.asarray(block.data, dtype=np.int64)):
                if offset + k not in wanted:
                    continue
                p = pts[row]
                n = np.cross(p[1] - p[0], p[2] - p[0])
                size = float(np.linalg.norm(n))
                if size > 0.0:
                    cells.append(offset + k)
                    centres.append(p.mean(axis=0))
                    normals.append(n / size)
        offset += len(block)
    centre, normal = np.asarray(centres), np.asarray(normals)
    if length is None:
        span = float(np.linalg.norm(np.ptp(centre, axis=0))) if len(centre) else 0.0
        length = 0.1 * span if span > 0 else 1.0
    return dict(
        cells=cells,
        centre=centre,
        normal=normal,
        end=centre + length * normal,
    )


def measure_first_height(mesh, patches, requested=None) -> dict[str, Any]:
    """Achieved first-layer height at the nodes of each wall patch.

    For every node of a patch's facets, the height is the shortest distance
    to a node of the same volume cell that is not on any measured patch (the
    first layer's top). Nodes with no such neighbour (no layer grew there)
    are counted as ``missing``. ``patches`` is a list of region names; with
    ``requested`` each row also carries ``ratio`` (mean over requested) and
    ``within_10pct``, the share of nodes within 10 % of it. Returns
    ``{patch: row}`` with ``nodes``, ``missing``, ``minimum``, ``mean``,
    ``maximum``, ``survival`` (share of the patch's nodes with a layer) and ``heights`` (node index -> achieved height).
    """
    pts = np.asarray(mesh.points, dtype=float)
    top = max((b.dim for b in mesh.cells), default=0)
    wall_nodes: dict[str, set] = {}
    offset = 0
    owned: dict[int, str] = {}
    for name in patches:
        for g in _region_cell_indices(mesh, name):
            owned[int(g)] = name
    volume = []
    for block in mesh.cells:
        data = np.asarray(block.data, dtype=np.int64)
        if block.dim == top and top >= 3:
            volume.extend(data.tolist())
        elif block.dim < top:
            for k, row in enumerate(data):
                name = owned.get(offset + k)
                if name is not None:
                    wall_nodes.setdefault(name, set()).update(int(i) for i in row)
        offset += len(block)
    if not wall_nodes:
        raise ValueError("none of the patches has surface facets")
    on_wall = set().union(*wall_nodes.values())
    best: dict[int, float] = {}
    for cell in volume:
        walls = [n for n in cell if n in on_wall]
        free = [n for n in cell if n not in on_wall]
        if not walls or not free:
            continue
        for w in walls:
            d = float(np.linalg.norm(pts[free] - pts[w], axis=1).min())
            if w not in best or d < best[w]:
                best[w] = d
    out: dict[str, Any] = {}
    for name, nodes in wall_nodes.items():
        vals = np.array([best[n] for n in nodes if n in best])
        row: dict[str, Any] = dict(
            nodes=len(nodes),
            missing=len(nodes) - len(vals),
            survival=len(vals) / len(nodes),
            minimum=float(vals.min()) if len(vals) else None,
            mean=float(vals.mean()) if len(vals) else None,
            maximum=float(vals.max()) if len(vals) else None,
            heights={n: best[n] for n in sorted(nodes) if n in best},
        )
        if requested and len(vals):
            row["ratio"] = float(vals.mean() / requested)
            row["within_10pct"] = float(np.mean(np.abs(vals / requested - 1.0) <= 0.1))
        out[name] = row
    return out


def layer_thickness(mesh, patches) -> dict[str, Any]:
    """Layer count and total thickness of the stack grown on each wall patch.

    Stacks are followed through the extruded cells: in a wedge node ``i`` sits
    under ``i + 3`` and in a hexahedron under ``i + 4`` (the first-layer
    ordering the generators write). From every node of a patch the chain of
    nodes above it is walked until it ends; the number of steps is the layer
    count and the distance to the last node the total thickness. Nodes whose
    chain cannot be followed (other cell types, or no layer) count as
    ``missing``. Returns ``{patch: row}`` with ``nodes``, ``missing``,
    ``layers`` and ``thickness`` as ``(minimum, mean, maximum)`` (or ``None``)
    and ``thickness_by_node``."""
    pts = np.asarray(mesh.points, dtype=float)
    owned: dict[int, str] = {}
    for name in patches:
        for g in _region_cell_indices(mesh, name):
            owned[int(g)] = name
    top = max((b.dim for b in mesh.cells), default=0)
    wall_nodes: dict[str, set] = {}
    up: dict[int, set] = {}
    offset = 0
    for block in mesh.cells:
        data = np.asarray(block.data, dtype=np.int64)
        if block.dim < top:
            for k, row in enumerate(data):
                name = owned.get(offset + k)
                if name is not None:
                    wall_nodes.setdefault(name, set()).update(int(i) for i in row)
        elif block.type in ("wedge", "hexahedron"):
            half = 3 if block.type == "wedge" else 4
            for row in data:
                for i in range(half):
                    up.setdefault(int(row[i]), set()).add(int(row[i + half]))
        offset += len(block)
    if not wall_nodes:
        raise ValueError("none of the patches has surface facets")
    on_wall = set().union(*wall_nodes.values())
    out: dict[str, Any] = {}
    for name, nodes in wall_nodes.items():
        steps, thick = {}, {}
        for n in sorted(nodes):
            cur, count, seen = n, 0, {n}
            while True:
                nxt = sorted(c for c in up.get(cur, ()) if c not in seen)
                if not nxt or nxt[0] in on_wall:
                    break
                cur = nxt[0]
                seen.add(cur)
                count += 1
            if count:
                steps[n] = count
                thick[n] = float(np.linalg.norm(pts[cur] - pts[n]))
        vals = np.array(list(thick.values()))
        cnt = np.array(list(steps.values()))
        out[name] = dict(
            nodes=len(nodes),
            missing=len(nodes) - len(vals),
            layers=(
                (int(cnt.min()), float(cnt.mean()), int(cnt.max()))
                if len(cnt)
                else None
            ),
            thickness=(
                (float(vals.min()), float(vals.mean()), float(vals.max()))
                if len(vals)
                else None
            ),
            thickness_by_node=thick,
        )
    return out


ROLES = ("wall", "exclude", "symmetry")


def assign_roles(mesh, roles: dict[str, str]) -> dict[str, Any]:
    """Check and summarise the layer roles given to named boundary regions.

    ``roles`` maps a region name to ``"wall"`` (grow layers), ``"exclude"``
    (no layers, for example an inlet or a patch the user paints out) or
    ``"symmetry"`` (a symmetry plane: no layers, and the neighbouring walls'
    layers end on it). Unknown roles or regions with no cells raise
    ``ValueError``. Returns the role of each region with its facet count and
    the ``growth`` (walls) and ``blocked`` (exclude and symmetry) facet ids."""
    out: dict[str, Any] = {"regions": {}, "growth": [], "blocked": []}
    for name, role in roles.items():
        if role not in ROLES:
            raise ValueError(f"role of {name!r} must be one of {', '.join(ROLES)}")
        cells = [int(c) for c in _region_cell_indices(mesh, name)]
        if not cells:
            raise ValueError(f"region {name!r} has no cells")
        out["regions"][name] = dict(role=role, facets=len(cells))
        (out["growth"] if role == "wall" else out["blocked"]).extend(cells)
    clash = sorted(set(out["growth"]) & set(out["blocked"]))
    if clash:
        raise ValueError(
            f"{len(clash)} facet(s) are both a wall and excluded or symmetry"
        )
    out["growth"] = sorted(set(out["growth"]))
    out["blocked"] = sorted(set(out["blocked"]))
    return out


def _region_facet_nodes(mesh, name: str):
    """``{global facet id: node ids}`` of the surface facets of ``name``."""
    wanted = {int(c) for c in _region_cell_indices(mesh, name)}
    out, offset = {}, 0
    for block in mesh.cells:
        if block.dim == 2:
            for k, row in enumerate(np.asarray(block.data, dtype=np.int64)):
                if offset + k in wanted:
                    out[offset + k] = row
        offset += len(block)
    return out


def _mean_normal(pts, facets):
    total = np.zeros(3)
    for row in facets:
        p = pts[row]
        total += np.cross(p[1] - p[0], p[2] - p[0])  # area-weighted
    size = float(np.linalg.norm(total))
    return total / size if size > 0 else total


def explain_neighbours(mesh, roles: dict[str, str], kink: float = 30.0) -> list:
    """Explain what happens to the layers of each wall where it meets another
    named patch.

    ``roles`` maps region names to ``"wall"``, ``"exclude"`` or ``"symmetry"``
    (see :func:`assign_roles`). For every wall and every other named patch
    sharing nodes with it, returns a dict with ``wall``, ``other``,
    ``role`` (of ``other``), ``shared`` (nodes in common), ``angle`` (degrees
    between the two patches' mean normals, near the shared nodes; the facet
    orientation is assumed consistent) and a ``text`` saying what to expect:
    layers continuing across a smooth join, meeting at a sharp corner (angle
    above ``kink`` degrees), ending against an excluded patch, or ending on a
    symmetry plane (ideally square to it). Raises ``ValueError`` for an
    unknown role or a region with no surface facets."""
    for name, role in roles.items():
        if role not in ROLES:
            raise ValueError(f"role of {name!r} must be one of {', '.join(ROLES)}")
    pts = np.asarray(mesh.points, dtype=float)
    if pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
    facets = {}
    for name in roles:
        facets[name] = _region_facet_nodes(mesh, name)
        if not facets[name]:
            raise ValueError(f"region {name!r} has no surface facets")
    nodes = {n: {int(i) for row in f.values() for i in row} for n, f in facets.items()}
    out = []
    for wall, role in roles.items():
        if role != "wall":
            continue
        for other, other_role in roles.items():
            if other == wall:
                continue
            shared = nodes[wall] & nodes[other]
            if not shared:
                continue
            near_w = [r for r in facets[wall].values() if shared & {int(i) for i in r}]
            near_o = [r for r in facets[other].values() if shared & {int(i) for i in r}]
            cos = float(
                np.clip(_mean_normal(pts, near_w) @ _mean_normal(pts, near_o), -1, 1)
            )
            angle = float(np.degrees(np.arccos(cos)))
            if other_role == "wall":
                if angle <= kink:
                    text = f"joins {other} smoothly ({angle:.0f} deg): the layers continue across"
                else:
                    text = (
                        f"meets {other} at a corner of {angle:.0f} deg: the layers of both "
                        "walls close in on it, so expect squeezed cells; consider "
                        "truncating the outer layers there"
                    )
            elif other_role == "exclude":
                text = (
                    f"ends against {other}, which has no layers: expect a step in "
                    "thickness along the shared edge; consider a transition"
                )
            else:
                text = (
                    f"ends on the symmetry plane {other} ({angle:.0f} deg between "
                    f"them): the layers are cut there, and the wall should meet it "
                    f"square (90 deg), here off by {abs(angle - 90.0):.0f} deg"
                )
            out.append(
                dict(
                    wall=wall,
                    other=other,
                    role=other_role,
                    shared=len(shared),
                    angle=angle,
                    text=f"{wall} {text}",
                )
            )
    return out


def wall_surface(mesh, facets):
    """A surface mesh of just the given global facets (triangles and
    quadrilaterals), with its points renumbered, ready for
    :func:`meshioplusplus.boundary_layer`. Facets of other cell types are
    ignored; raises ``ValueError`` when none are left."""
    import meshioplusplus as mio

    wanted = {int(c) for c in facets}
    rows = {"triangle": [], "quad": []}
    offset = 0
    for block in mesh.cells:
        if block.type in rows:
            for k, row in enumerate(np.asarray(block.data, dtype=np.int64)):
                if offset + k in wanted:
                    rows[block.type].append(row)
        offset += len(block)
    if not any(rows.values()):
        raise ValueError("no triangle or quad facets to grow layers from")
    used = np.unique(np.concatenate([np.ravel(r) for r in rows.values() if r]))
    renumber = {int(old): new for new, old in enumerate(used)}
    cells = [
        (kind, np.array([[renumber[int(i)] for i in row] for row in data]))
        for kind, data in rows.items()
        if data
    ]
    pts = np.asarray(mesh.points, dtype=float)[used]
    return mio.Mesh(pts, cells)


def hold_on_plane(result, base_points, point, normal, tol: float = 1e-9):
    """Keep layers that start on a symmetry plane in that plane.

    ``meshioplusplus.boundary_layer`` stores layer ``k`` of base point ``i``
    at index ``k * n + i`` (``n`` the number of base points), so each base
    point within ``tol`` of the plane has its layer copies projected onto it.
    Returns ``(mesh, moved)`` with the number of points that moved; the
    result is returned unchanged (``moved = 0``) when its point count does not
    follow that layout (for example after collapsed points were merged)."""
    import meshioplusplus as mio

    base = np.asarray(base_points, dtype=float)
    n = len(base)
    pts = np.asarray(result.points, dtype=float)
    nrm = np.asarray(normal, dtype=float)
    length = float(np.linalg.norm(nrm))
    if length == 0.0:
        raise ValueError("the symmetry plane normal must not be zero")
    nrm = nrm / length
    org = np.asarray(point, dtype=float)
    if n == 0 or len(pts) % n or len(pts) == n:
        return result, 0
    on = np.abs((base - org) @ nrm) <= tol
    new = pts.copy()
    moved = 0
    for k in range(1, len(pts) // n):
        rows = k * n + np.flatnonzero(on)
        dist = (new[rows] - org) @ nrm
        new[rows] -= np.outer(dist, nrm)
        moved += int(np.count_nonzero(np.abs(dist) > 0.0))
    out = mio.Mesh(new, result.cells)
    for attr in ("point_data", "cell_data", "field_data"):
        setattr(out, attr, getattr(result, attr))
    return out, moved
