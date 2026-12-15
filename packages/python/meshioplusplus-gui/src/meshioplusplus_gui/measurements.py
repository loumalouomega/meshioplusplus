"""Persistent measurements, section properties and drawing export (18.2.4).

Nothing here imports Qt or VTK. Dimensions are anchored to world coordinates
and optional entity/face IDs so moving the camera never alters them, while
deleting a referenced entity flags the dimension as stale.
"""

from __future__ import annotations

import csv
import math
import uuid
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

import numpy as np

import meshioplusplus as mio

from . import cad


@dataclass
class Dimension:
    """A persistent anchored measurement with units and optional tolerance band."""

    id: str
    kind: str  # distance, projected_distance, angle, radius, path_length, clearance, wall_thickness
    label: str
    value: float
    unit: str = "m"
    precision: int = 4
    tolerance_band: Optional[tuple[float, float]] = None
    status: str = "ok"  # "ok", "out_of_tolerance", "stale"
    status_reason: str = ""
    document: Optional[str] = None
    revision_id: Optional[str] = None
    anchors: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self):
        self._check_tolerance()

    def _check_tolerance(self):
        if self.tolerance_band is not None and self.status == "ok":
            lo, hi = float(self.tolerance_band[0]), float(self.tolerance_band[1])
            if not (lo <= self.value <= hi):
                self.status = "out_of_tolerance"
                self.status_reason = f"{self.value:.{self.precision}g} outside [{lo:g}, {hi:g}] {self.unit}"

    def formatted(self) -> str:
        return f"{self.value:.{self.precision}f} {self.unit}".strip()

    def to_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "kind": self.kind,
            "label": self.label,
            "value": float(self.value),
            "unit": self.unit,
            "precision": int(self.precision),
            "tolerance_band": (
                list(self.tolerance_band) if self.tolerance_band is not None else None
            ),
            "status": self.status,
            "status_reason": self.status_reason,
            "document": self.document,
            "revision_id": self.revision_id,
            "anchors": dict(self.anchors),
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> Dimension:
        tb = data.get("tolerance_band")
        return cls(
            id=str(data["id"]),
            kind=str(data["kind"]),
            label=str(data.get("label", "")),
            value=float(data["value"]),
            unit=str(data.get("unit", "m")),
            precision=int(data.get("precision", 4)),
            tolerance_band=(float(tb[0]), float(tb[1])) if tb is not None else None,
            status=str(data.get("status", "ok")),
            status_reason=str(data.get("status_reason", "")),
            document=data.get("document"),
            revision_id=data.get("revision_id"),
            anchors=dict(data.get("anchors") or {}),
        )


def _pt3(p) -> np.ndarray:
    arr = np.asarray(p, dtype=float).reshape(-1)
    if len(arr) == 2:
        return np.array([arr[0], arr[1], 0.0], dtype=float)
    if len(arr) != 3:
        raise ValueError(f"expected a 2D or 3D point, got shape {arr.shape}")
    return arr


def measure_distance(
    p1,
    p2,
    *,
    label: str = "Distance",
    unit: str = "m",
    precision: int = 4,
    tolerance_band: Optional[tuple[float, float]] = None,
    face_ids: tuple[int, ...] = (),
    document: Optional[str] = None,
    revision_id: Optional[str] = None,
) -> Dimension:
    a, b = _pt3(p1), _pt3(p2)
    val = float(np.linalg.norm(b - a))
    return Dimension(
        id=uuid.uuid4().hex[:10],
        kind="distance",
        label=label,
        value=val,
        unit=unit,
        precision=precision,
        tolerance_band=tolerance_band,
        document=document,
        revision_id=revision_id,
        anchors={
            "p1": a.tolist(),
            "p2": b.tolist(),
            "face_ids": [int(f) for f in face_ids],
        },
    )


def measure_projected_distance(
    p1,
    p2,
    axis,
    *,
    label: str = "Projected distance",
    unit: str = "m",
    precision: int = 4,
    tolerance_band: Optional[tuple[float, float]] = None,
    document: Optional[str] = None,
    revision_id: Optional[str] = None,
) -> Dimension:
    a, b, n = _pt3(p1), _pt3(p2), _pt3(axis)
    norm = float(np.linalg.norm(n))
    if norm == 0.0:
        raise ValueError("projection axis must be non-zero")
    val = abs(float(np.dot(b - a, n / norm)))
    return Dimension(
        id=uuid.uuid4().hex[:10],
        kind="projected_distance",
        label=label,
        value=val,
        unit=unit,
        precision=precision,
        tolerance_band=tolerance_band,
        document=document,
        revision_id=revision_id,
        anchors={"p1": a.tolist(), "p2": b.tolist(), "axis": (n / norm).tolist()},
    )


def measure_angle(
    p1,
    vertex,
    p2,
    *,
    label: str = "Angle",
    precision: int = 3,
    tolerance_band: Optional[tuple[float, float]] = None,
    document: Optional[str] = None,
    revision_id: Optional[str] = None,
) -> Dimension:
    v1 = _pt3(p1) - _pt3(vertex)
    v2 = _pt3(p2) - _pt3(vertex)
    n1, n2 = float(np.linalg.norm(v1)), float(np.linalg.norm(v2))
    if n1 == 0.0 or n2 == 0.0:
        raise ValueError("angle rays must have non-zero length")
    cos_a = float(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0))
    deg = math.degrees(math.acos(cos_a))
    return Dimension(
        id=uuid.uuid4().hex[:10],
        kind="angle",
        label=label,
        value=deg,
        unit="deg",
        precision=precision,
        tolerance_band=tolerance_band,
        document=document,
        revision_id=revision_id,
        anchors={
            "p1": _pt3(p1).tolist(),
            "vertex": _pt3(vertex).tolist(),
            "p2": _pt3(p2).tolist(),
        },
    )


def measure_radius(
    p1,
    p2,
    p3,
    *,
    label: str = "Radius",
    unit: str = "m",
    precision: int = 4,
    tolerance_band: Optional[tuple[float, float]] = None,
    face_ids: tuple[int, ...] = (),
    document: Optional[str] = None,
    revision_id: Optional[str] = None,
) -> Dimension:
    """Circumcircle radius through three non-collinear 3D points."""
    a, b, c = _pt3(p1), _pt3(p2), _pt3(p3)
    ab = b - a
    ac = c - a
    cross = np.cross(ab, ac)
    denom = 2.0 * float(np.linalg.norm(cross))
    if denom < 1e-14:
        raise ValueError("three points are collinear; radius is undefined")
    r = (
        float(np.linalg.norm(ab))
        * float(np.linalg.norm(ac))
        * float(np.linalg.norm(c - b))
        / denom
    )
    # Circle centre
    cross2 = float(np.dot(cross, cross))
    center = a + (
        np.cross(cross, ab) * float(np.dot(ac, ac))
        + np.cross(ac, cross) * float(np.dot(ab, ab))
    ) / (2.0 * cross2)
    return Dimension(
        id=uuid.uuid4().hex[:10],
        kind="radius",
        label=label,
        value=r,
        unit=unit,
        precision=precision,
        tolerance_band=tolerance_band,
        document=document,
        revision_id=revision_id,
        anchors={
            "points": [a.tolist(), b.tolist(), c.tolist()],
            "center": center.tolist(),
            "face_ids": [int(f) for f in face_ids],
        },
    )


def measure_path_length(
    points,
    *,
    label: str = "Path length",
    unit: str = "m",
    precision: int = 4,
    tolerance_band: Optional[tuple[float, float]] = None,
    document: Optional[str] = None,
    revision_id: Optional[str] = None,
) -> Dimension:
    pts = np.asarray([_pt3(p) for p in points], dtype=float)
    if len(pts) < 2:
        raise ValueError("path_length needs at least 2 points")
    length = float(np.linalg.norm(np.diff(pts, axis=0), axis=1).sum())
    return Dimension(
        id=uuid.uuid4().hex[:10],
        kind="path_length",
        label=label,
        value=length,
        unit=unit,
        precision=precision,
        tolerance_band=tolerance_band,
        document=document,
        revision_id=revision_id,
        anchors={"points": pts.tolist()},
    )


def measure_clearance(
    points_a,
    points_b,
    *,
    label: str = "Clearance",
    unit: str = "m",
    precision: int = 4,
    tolerance_band: Optional[tuple[float, float]] = None,
    document: Optional[str] = None,
    revision_id: Optional[str] = None,
) -> Dimension:
    a = np.asarray(points_a, dtype=float)
    b = np.asarray(points_b, dtype=float)
    if len(a) == 0 or len(b) == 0:
        raise ValueError("clearance needs non-empty point sets")
    # Vectorized chunked minimum distance to keep memory bounded.
    best_d = float("inf")
    best_pair = (a[0], b[0])
    for i in range(0, len(a), 256):
        chunk = a[i : i + 256]
        diff = chunk[:, None, :] - b[None, :, :]
        d2 = np.einsum("ijk,ijk->ij", diff, diff)
        idx = int(np.argmin(d2))
        r, c = divmod(idx, len(b))
        d = math.sqrt(float(d2[r, c]))
        if d < best_d:
            best_d = d
            best_pair = (chunk[r], b[c])
    return Dimension(
        id=uuid.uuid4().hex[:10],
        kind="clearance",
        label=label,
        value=best_d,
        unit=unit,
        precision=precision,
        tolerance_band=tolerance_band,
        document=document,
        revision_id=revision_id,
        anchors={"p1": best_pair[0].tolist(), "p2": best_pair[1].tolist()},
    )


def _triangle_soup(mesh) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(points_3d, tri_connectivity)`` for all 2D surface cells."""
    pts = np.asarray(mesh.points, dtype=float)
    if pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
    tris = []
    for block in mesh.cells:
        if block.dim != 2:
            continue
        data = np.asarray(block.data, dtype=np.int64)
        if data.ndim != 2 or len(data) == 0:
            continue
        if data.shape[1] == 3:
            tris.append(data)
        elif data.shape[1] >= 4:
            for k in range(1, data.shape[1] - 1):
                tris.append(data[:, [0, k, k + 1]])
    return pts, (np.vstack(tris) if tris else np.zeros((0, 3), dtype=np.int64))


def _is_closed_surface(tris: np.ndarray) -> bool:
    """True when every undirected triangle edge is shared by an even number (>=2) of triangles."""
    if len(tris) < 4:
        return False
    edges = np.vstack([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]])
    edges = np.sort(edges, axis=1)
    _, counts = np.unique(edges, axis=0, return_counts=True)
    return bool(np.all(counts == 2))


def mass_properties(mesh, *, density: float = 1.0, unit: str = "m") -> dict[str, Any]:
    """Compute area, volume, centroid and inertia tensor with density assumptions.

    Refuses solid volume/mass on an open shell (raises ``ValueError``), returning
    solid properties only for 3D volume meshes or watertight closed surfaces.
    """
    if density <= 0.0:
        raise ValueError("density must be positive")
    has_vol = any(b.dim == 3 for b in mesh.cells)
    surf = mio.extract_surface(mesh) if has_vol else mesh
    pts, tris = _triangle_soup(surf)
    if len(tris) == 0:
        raise ValueError("mesh has no surface cells to measure")

    v0 = pts[tris[:, 0]]
    v1 = pts[tris[:, 1]]
    v2 = pts[tris[:, 2]]
    cross = np.cross(v1 - v0, v2 - v0)
    tri_areas = 0.5 * np.linalg.norm(cross, axis=1)
    surface_area = float(tri_areas.sum())

    if not has_vol and not _is_closed_surface(tris):
        raise ValueError(
            "cannot compute solid mass or volume for an open shell "
            "(surface has free boundary edges)"
        )

    # Signed tetrahedron volumes from the origin: V = sum det(v0, v1, v2) / 6.
    vol6 = np.einsum("ij,ij->i", v0, np.cross(v1, v2))
    signed_vol = float(vol6.sum() / 6.0)
    if signed_vol < 0.0:
        vol6 = -vol6
        signed_vol = -signed_vol
    if signed_vol <= 0.0:
        raise ValueError("degenerate zero-volume mesh")

    tet_vols = vol6 / 6.0
    tet_centroids = (v0 + v1 + v2) / 4.0
    centroid = (tet_centroids * tet_vols[:, None]).sum(axis=0) / signed_vol

    # Inertia tensor about centroid (exact formula for tetrahedra with apex at centroid).
    p0 = v0 - centroid
    p1 = v1 - centroid
    p2 = v2 - centroid
    # Canonical covariance of a tetrahedron with apex at origin: C = |V| / 20 * (sum p_i p_i^T + (sum p_i)(sum p_i)^T)
    s = p0 + p1 + p2
    cov = np.zeros((3, 3), dtype=float)
    for a in range(3):
        for b in range(a, 3):
            term = (
                p0[:, a] * p0[:, b]
                + p1[:, a] * p1[:, b]
                + p2[:, a] * p2[:, b]
                + s[:, a] * s[:, b]
            )
            val = float(np.sum(tet_vols * term) / 20.0)
            cov[a, b] = cov[b, a] = val
    tr = float(np.trace(cov))
    inertia = density * (tr * np.eye(3) - cov)
    mass = density * signed_vol

    return {
        "surface_area": surface_area,
        "volume": signed_vol,
        "mass": mass,
        "density": float(density),
        "density_assumption": f"uniform density = {density:g} mass/{unit}^3",
        "centroid": centroid.tolist(),
        "inertia_tensor": inertia.tolist(),
        "unit": unit,
    }


def section_properties(mesh, origin, normal) -> dict[str, Any]:
    """Slice ``mesh`` by a plane and compute section curve/area/centroid."""
    orig = _pt3(origin)
    nrm = _pt3(normal)
    norm = float(np.linalg.norm(nrm))
    if norm == 0.0:
        raise ValueError("section normal must be non-zero")
    nrm = nrm / norm
    sliced = mio.slice(mesh, origin=tuple(orig), normal=tuple(nrm))
    pts = np.asarray(sliced.points, dtype=float)
    if len(pts) and pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])

    area = 0.0
    weighted_centroid = np.zeros(3, dtype=float)
    perimeter = 0.0
    _, tris = _triangle_soup(sliced)
    if len(tris):
        v0, v1, v2 = pts[tris[:, 0]], pts[tris[:, 1]], pts[tris[:, 2]]
        tri_a = 0.5 * np.linalg.norm(np.cross(v1 - v0, v2 - v0), axis=1)
        area = float(tri_a.sum())
        if area > 0.0:
            weighted_centroid = (((v0 + v1 + v2) / 3.0) * tri_a[:, None]).sum(
                axis=0
            ) / area
    for block in sliced.cells:
        if block.dim == 1:
            data = np.asarray(block.data, dtype=np.int64)
            if data.ndim == 2 and data.shape[1] >= 2 and len(data):
                perimeter += float(
                    np.linalg.norm(pts[data[:, 1]] - pts[data[:, 0]], axis=1).sum()
                )
    if area == 0.0 and len(pts):
        weighted_centroid = pts.mean(axis=0)

    return {
        "mesh": sliced,
        "origin": orig.tolist(),
        "normal": nrm.tolist(),
        "area": area,
        "perimeter": perimeter,
        "centroid": weighted_centroid.tolist(),
        "num_points": int(len(pts)),
        "num_cells": int(sum(len(b) for b in sliced.cells)),
    }


def validate_dimensions(mesh, dimensions: list[Dimension]) -> list[Dimension]:
    """Check anchored CAD faces/node IDs against ``mesh`` and flag missing ones stale."""
    ids = cad.entity_ids(mesh)
    present_faces: Optional[set[int]] = None
    if ids is not None:
        kind, index = ids
        present_faces = {int(i) for i in index[kind == cad.FACE]}
    n_pts = len(mesh.points)
    flagged: list[Dimension] = []
    for dim in dimensions:
        face_ids = dim.anchors.get("face_ids") or []
        node_ids = dim.anchors.get("node_ids") or []
        missing_faces = (
            [
                f
                for f in face_ids
                if present_faces is None or int(f) not in present_faces
            ]
            if face_ids
            else []
        )
        missing_nodes = [n for n in node_ids if not (0 <= int(n) < n_pts)]
        original = dim.anchors.get("reference_points")
        if original and node_ids and not missing_nodes:
            if not np.array_equal(np.asarray(mesh.points)[node_ids], original):
                dim.status = "stale"
                dim.status_reason = "Measured nodes moved or were renumbered"
                flagged.append(dim)
                continue
            if dim.status == "stale" and not missing_faces:
                dim.status = "ok"
                dim.status_reason = ""
                dim._check_tolerance()
        if missing_faces or missing_nodes:
            dim.status = "stale"
            parts = []
            if missing_faces:
                parts.append(f"deleted face(s) {missing_faces}")
            if missing_nodes:
                parts.append(f"deleted node(s) {missing_nodes}")
            dim.status_reason = "; ".join(parts)
            flagged.append(dim)
    return flagged


def export_drawing(
    mesh,
    path: str | Path,
    *,
    fmt: Optional[str] = None,
    dimensions: Optional[list[Dimension]] = None,
) -> Path:
    """Export an orthographic drawing as SVG or DXF."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    file_format = fmt or out.suffix.lstrip(".").lower()
    if file_format not in ("svg", "dxf"):
        raise ValueError(f"drawing export supports 'svg' or 'dxf', got {file_format!r}")
    mio.write(str(out), mesh, file_format=file_format)
    if file_format == "svg" and dimensions:
        text = out.read_text(encoding="utf-8")
        notes = "\n".join(
            f"<!-- dim {d.id}: {d.label} = {d.formatted()} ({d.status}) -->"
            for d in dimensions
        )
        out.write_text(text + "\n" + notes + "\n", encoding="utf-8")
    return out


def export_dimensions_table(dimensions: list[Dimension], path: str | Path) -> Path:
    """Write a CSV parts/dimensions table with source revision."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(
            [
                "id",
                "kind",
                "label",
                "value",
                "unit",
                "status",
                "document",
                "revision_id",
            ]
        )
        for d in dimensions:
            writer.writerow(
                [
                    d.id,
                    d.kind,
                    d.label,
                    f"{d.value:.{d.precision}f}",
                    d.unit,
                    d.status,
                    d.document or "",
                    d.revision_id or "",
                ]
            )
    return out
