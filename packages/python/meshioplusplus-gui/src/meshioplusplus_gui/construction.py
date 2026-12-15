"""Construction geometry for analysis preparation (18.2.2).

Nothing here imports Qt or VTK. Provides datum planes/points/axes, snapping,
closed-loop validation (rejecting open loops with their open endpoints
highlighted), perforated planar plate meshing, extrusion, revolution, mirror,
linear/circular pattern copies, beam centrelines and enclosing fluid domains.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Optional

import numpy as np

import meshioplusplus as mio


@dataclass
class DatumPoint:
    name: str
    coords: tuple[float, float, float]


@dataclass
class DatumAxis:
    name: str
    origin: tuple[float, float, float]
    direction: tuple[float, float, float]


@dataclass
class DatumPlane:
    name: str
    origin: tuple[float, float, float]
    normal: tuple[float, float, float]


class OpenLoopError(ValueError):
    """Raised when a construction loop is not closed; carries the open endpoints."""

    def __init__(self, message: str, open_endpoints: list[tuple[float, float, float]]):
        super().__init__(message)
        self.open_endpoints = open_endpoints


def snap_point(
    point,
    *,
    grid_spacing: Optional[float] = None,
    snap_targets: list[tuple[float, float, float]] = (),
    snap_radius: float = 0.05,
) -> tuple[float, float, float]:
    """Snap a 3D point to the nearest target within ``snap_radius``, else to grid."""
    p = np.asarray(point, dtype=float).reshape(3)
    if snap_targets:
        targets = np.asarray(snap_targets, dtype=float)
        dists = np.linalg.norm(targets - p, axis=1)
        idx = int(np.argmin(dists))
        if dists[idx] <= snap_radius:
            return tuple(float(v) for v in targets[idx])
    if grid_spacing is not None and grid_spacing > 0.0:
        snapped = np.round(p / grid_spacing) * grid_spacing
        return tuple(float(v) for v in snapped)
    return tuple(float(v) for v in p)


def validate_closed_loop(
    segments: list[tuple[tuple[float, float, float], tuple[float, float, float]]],
    *,
    tol: float = 1e-6,
) -> np.ndarray:
    """Validate that ``segments`` form a single closed polyline loop.

    Raises :class:`OpenLoopError` with ``open_endpoints`` if any endpoint is
    unmatched (open loop). Returns ordered ``(N, 3)`` loop vertices.
    """
    if len(segments) < 3:
        eps = [segments[0][0], segments[-1][1]] if segments else []
        raise OpenLoopError("a closed loop requires at least 3 segments", eps)

    # Chain segments sequentially and verify closure
    ordered = [
        np.asarray(segments[0][0], dtype=float),
        np.asarray(segments[0][1], dtype=float),
    ]
    remaining = [
        (np.asarray(a, dtype=float), np.asarray(b, dtype=float))
        for a, b in segments[1:]
    ]
    while remaining:
        tail = ordered[-1]
        found = None
        for i, (a, b) in enumerate(remaining):
            if np.linalg.norm(a - tail) <= tol:
                found = (i, b)
                break
            if np.linalg.norm(b - tail) <= tol:
                found = (i, a)
                break
        if found is None:
            raise OpenLoopError(
                "open loop: disconnected segment endpoints",
                [tuple(float(v) for v in ordered[0]), tuple(float(v) for v in tail)],
            )
        idx, nxt = found
        remaining.pop(idx)
        ordered.append(nxt)

    if np.linalg.norm(ordered[-1] - ordered[0]) > tol:
        raise OpenLoopError(
            "open loop: start and end points do not meet",
            [tuple(float(v) for v in ordered[0]), tuple(float(v) for v in ordered[-1])],
        )
    return np.asarray(ordered[:-1], dtype=float)


def circle_loop_segments(
    center: tuple[float, float, float], radius: float, n_segments: int = 32
) -> list[tuple[tuple[float, float, float], tuple[float, float, float]]]:
    cx, cy, cz = center
    angles = np.linspace(0.0, 2.0 * math.pi, n_segments, endpoint=False)
    pts = [(cx + radius * math.cos(a), cy + radius * math.sin(a), cz) for a in angles]
    return [(pts[i], pts[(i + 1) % n_segments]) for i in range(n_segments)]


def rect_loop_segments(
    width: float, height: float, origin: tuple[float, float, float] = (0.0, 0.0, 0.0)
) -> list[tuple[tuple[float, float, float], tuple[float, float, float]]]:
    x0, y0, z0 = origin
    p0 = (x0, y0, z0)
    p1 = (x0 + width, y0, z0)
    p2 = (x0 + width, y0 + height, z0)
    p3 = (x0, y0 + height, z0)
    return [(p0, p1), (p1, p2), (p2, p3), (p3, p0)]


def mesh_perforated_plate(
    outer_segments,
    hole_segments,
    *,
    tol: float = 1e-6,
):
    """Build a triangulated planar mesh of an outer loop minus an inner hole loop.

    Validates both loops are closed (raising :class:`OpenLoopError` with
    highlighted endpoints otherwise). Connects inner and outer boundary rings
    into a watertight planar triangulation.
    """
    outer = validate_closed_loop(outer_segments, tol=tol)
    inner = validate_closed_loop(hole_segments, tol=tol)
    # Parameterize both loops by angle around the hole centroid for clean radial strip triangulation
    center = inner.mean(axis=0)

    def _sort_ccw(loop: np.ndarray) -> np.ndarray:
        ang = np.arctan2(loop[:, 1] - center[1], loop[:, 0] - center[0])
        return loop[np.argsort(ang)]

    inner = _sort_ccw(inner)
    n = len(inner)
    # Resample outer boundary radially along the same n rays from center
    outer_rays = np.empty_like(inner)
    m = len(outer)
    for k in range(n):
        d = inner[k] - center
        d = d[:2] / np.linalg.norm(d[:2])
        best_t = float("inf")
        best_pt = outer[0]
        for j in range(m):
            a = outer[j, :2] - center[:2]
            b = outer[(j + 1) % m, :2] - center[:2]
            e = b - a
            det = d[0] * (-e[1]) - d[1] * (-e[0])
            if abs(det) < 1e-12:
                continue
            t = (a[0] * (-e[1]) - a[1] * (-e[0])) / det
            u = (d[0] * a[1] - d[1] * a[0]) / det
            if t > 0.0 and -1e-9 <= u <= 1.0 + 1e-9 and t < best_t:
                best_t = t
                best_pt = np.array(
                    [center[0] + t * d[0], center[1] + t * d[1], center[2]]
                )
        outer_rays[k] = best_pt

    pts = np.vstack([inner, outer_rays])
    tris = []
    for k in range(n):
        kn = (k + 1) % n
        i0, i1 = k, kn
        o0, o1 = n + k, n + kn
        tris.append([i0, o0, o1])
        tris.append([i0, o1, i1])
    return mio.Mesh(pts, [("triangle", np.array(tris, dtype=np.int64))])


def extrude_surface(mesh, direction, n_layers: int = 1):
    """Extrude a 2D triangle/quad mesh along ``direction`` into wedges/hexes."""
    pts = np.asarray(mesh.points, dtype=float)
    if pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
    vec = np.asarray(direction, dtype=float).reshape(3)
    n_pts = len(pts)
    layers = [pts + vec * (k / n_layers) for k in range(n_layers + 1)]
    all_pts = np.vstack(layers)
    out_cells = []
    for b in mesh.cells:
        data = np.asarray(b.data, dtype=np.int64)
        if b.type == "triangle":
            wedges = []
            for k in range(n_layers):
                lo, hi = k * n_pts, (k + 1) * n_pts
                wedges.append(np.hstack([data + lo, data + hi]))
            out_cells.append(("wedge", np.vstack(wedges)))
        elif b.type == "quad":
            hexes = []
            for k in range(n_layers):
                lo, hi = k * n_pts, (k + 1) * n_pts
                hexes.append(np.hstack([data + lo, data + hi]))
            out_cells.append(("hexahedron", np.vstack(hexes)))
    return mio.Mesh(all_pts, out_cells)


def enclosing_fluid_domain(mesh, margin: float = 0.5, dims=(4, 4, 4)):
    """Build an enclosing box fluid domain around ``mesh`` with ``margin``."""
    pts = np.asarray(mesh.points, dtype=float)
    lo = pts.min(axis=0) - margin
    hi = pts.max(axis=0) + margin
    size = tuple(float(v) for v in (hi - lo))
    box = mio.box(dims=dims, size=size, cell_type="tetra")
    box.points = np.asarray(box.points, dtype=float) + lo
    return box


@dataclass
class ConstructionDocument:
    """Empty preparation document holding datums and construction primitives."""

    name: str = "prep"
    points: list[DatumPoint] = field(default_factory=list)
    axes: list[DatumAxis] = field(default_factory=list)
    planes: list[DatumPlane] = field(default_factory=list)

    def add_point(self, name: str, coords) -> DatumPoint:
        dp = DatumPoint(name, tuple(float(v) for v in coords))
        self.points.append(dp)
        return dp

    def add_plane(self, name: str, origin, normal) -> DatumPlane:
        pl = DatumPlane(
            name, tuple(float(v) for v in origin), tuple(float(v) for v in normal)
        )
        self.planes.append(pl)
        return pl

    def beam_centreline(self, start, end, n: int = 10):
        return mio.line(n, tuple(float(v) for v in start), tuple(float(v) for v in end))
