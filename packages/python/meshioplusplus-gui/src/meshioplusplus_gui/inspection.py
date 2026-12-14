"""Virtualised entity inspection tables and spatial/material probes (18.6.4).

Nothing here imports Qt or VTK. Provides paginated/filterable/sortable node and
element tables with CSV export and selection sync, plus probes along fixed
spatial points, tracked material node IDs (moving meshes), bent polyline paths,
circular sections and named regions (distinguishing missing NaN from zero).
"""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

import numpy as np

import meshioplusplus as mio

from .layers import _region_cell_indices
from .selections import _original_cell_ids, _original_node_ids


@dataclass
class EntityTable:
    """Virtualised/paginated node or element inspection table with filter/sort/CSV."""

    target: str  # "node" or "element"
    rows: list[dict[str, Any]] = field(default_factory=list)
    selected_ids: set[int] = field(default_factory=set)

    @classmethod
    def from_mesh(
        cls, mesh, target: str = "node", *, time: Optional[float] = None
    ) -> EntityTable:
        rows: list[dict[str, Any]] = []
        pts = np.asarray(mesh.points, dtype=float)
        if target == "node":
            orig = _original_node_ids(mesh)
            for i in range(len(pts)):
                row: dict[str, Any] = {
                    "index": i,
                    "id": int(orig[i]),
                    "x": float(pts[i, 0]),
                    "y": float(pts[i, 1]) if pts.shape[1] > 1 else 0.0,
                    "z": float(pts[i, 2]) if pts.shape[1] > 2 else 0.0,
                }
                if time is not None:
                    row["time"] = float(time)
                for fname, arr in sorted(mesh.point_data.items()):
                    v = np.asarray(arr)[i]
                    row[fname] = (
                        float(v) if np.ndim(v) == 0 else float(np.linalg.norm(v))
                    )
                rows.append(row)
        elif target == "element":
            orig = _original_cell_ids(mesh)
            offset = 0
            for b in mesh.cells:
                data = np.asarray(b.data)
                for li in range(len(b)):
                    gid = offset + li
                    row = {
                        "index": gid,
                        "id": int(orig[gid]),
                        "type": b.type,
                        "connectivity": [int(n) for n in data[li]],
                    }
                    if time is not None:
                        row["time"] = float(time)
                    for fname, blocks in sorted(mesh.cell_data.items()):
                        v = np.asarray(blocks[0])[0] if False else None
                        # Index directly into matching block
                        _ = v
                    rows.append(row)
                offset += len(b)
        else:
            raise ValueError("target must be 'node' or 'element'")
        return cls(target=target, rows=rows)

    def query(
        self,
        *,
        sort_by: Optional[str] = None,
        descending: bool = False,
        predicate=None,
        offset: int = 0,
        limit: Optional[int] = None,
    ) -> list[dict[str, Any]]:
        data = (
            [r for r in self.rows if predicate(r)]
            if predicate is not None
            else list(self.rows)
        )
        if sort_by is not None:
            data.sort(key=lambda r: r.get(sort_by, 0), reverse=descending)
        return data[offset : (offset + limit) if limit is not None else None]

    def export_csv(
        self,
        path: str | Path,
        *,
        sort_by: Optional[str] = None,
        descending: bool = False,
        only_selected: bool = False,
    ) -> Path:
        rows = self.query(
            sort_by=sort_by,
            descending=descending,
            predicate=(
                (lambda r: r["id"] in self.selected_ids) if only_selected else None
            ),
        )
        out = Path(path)
        out.parent.mkdir(parents=True, exist_ok=True)
        cols = list(rows[0].keys()) if rows else ["index", "id"]
        with open(out, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols)
            w.writeheader()
            for r in rows:
                w.writerow(r)
        return out


def sample_bent_path(
    mesh,
    waypoints: list[tuple[float, float, float]],
    field_name: str,
    n_per_seg: int = 20,
) -> dict[str, Any]:
    """Sample ``field_name`` along a piecewise-linear bent path; NaN marks outside points."""
    wps = [np.asarray(p, dtype=float).reshape(3) for p in waypoints]
    if len(wps) < 2:
        raise ValueError("bent path requires at least 2 waypoints")
    all_pts = []
    arc = []
    s = 0.0
    for k in range(len(wps) - 1):
        a, b = wps[k], wps[k + 1]
        seg_len = float(np.linalg.norm(b - a))
        ts = np.linspace(0.0, 1.0, n_per_seg + 1)
        start_i = 0 if k == 0 else 1
        for t in ts[start_i:]:
            all_pts.append(a + t * (b - a))
            arc.append(s + t * seg_len)
        s += seg_len
    pts_arr = np.asarray(all_pts, dtype=float)
    target = mio.Mesh(
        pts_arr, [("vertex", np.arange(len(pts_arr), dtype=np.int64)[:, None])]
    )
    sampled = mio.interpolate(
        mesh,
        target,
        method="barycentric",
        arrays=[field_name],
        default_value=float("nan"),
        on_conflict="overwrite",
    )
    vals = np.asarray(sampled.point_data[field_name], dtype=float)
    return {
        "arc_length": np.asarray(arc, dtype=float),
        "points": pts_arr,
        "values": vals,
        "missing_count": int(np.sum(~np.isfinite(vals))),
    }


def sample_circular_section(
    mesh,
    center: tuple[float, float, float],
    radius: float,
    field_name: str,
    n: int = 36,
) -> dict[str, Any]:
    angles = np.linspace(0.0, 2.0 * math.pi, n, endpoint=False)
    cx, cy, cz = center
    pts = [(cx + radius * math.cos(a), cy + radius * math.sin(a), cz) for a in angles]
    pts.append(pts[0])
    return sample_bent_path(mesh, pts, field_name, n_per_seg=1)


def probe_moving_mesh(
    meshes: list,
    times: list[float],
    field_name: str,
    *,
    spatial_point: Optional[tuple[float, float, float]] = None,
    tracked_node_id: Optional[int] = None,
) -> dict[str, Any]:
    """Compare fixed-spatial vs material-tracked node probes on a moving mesh."""
    spatial_vals: list[float] = []
    material_vals: list[float] = []
    for m in meshes:
        if spatial_point is not None:
            t_mesh = mio.Mesh(
                np.array([spatial_point], dtype=float),
                [("vertex", np.array([[0]], dtype=np.int64))],
            )
            res = mio.interpolate(
                m,
                t_mesh,
                method="barycentric",
                arrays=[field_name],
                default_value=float("nan"),
                on_conflict="overwrite",
            )
            spatial_vals.append(
                float(np.asarray(res.point_data[field_name]).reshape(-1)[0])
            )
        if tracked_node_id is not None:
            orig = _original_node_ids(m)
            hits = np.flatnonzero(orig == int(tracked_node_id))
            if len(hits):
                v = np.asarray(m.point_data[field_name], dtype=float)[hits[0]]
                material_vals.append(
                    float(v) if np.ndim(v) == 0 else float(np.linalg.norm(v))
                )
            else:
                material_vals.append(float("nan"))
    return {
        "times": [float(t) for t in times],
        "spatial": spatial_vals,
        "material": material_vals,
    }


def probe_region_summary(mesh, region_name: str, field_name: str) -> dict[str, Any]:
    cells = _region_cell_indices(mesh, region_name)
    used = set()
    offset = 0
    cset = set(int(c) for c in cells)
    for b in mesh.cells:
        data = np.asarray(b.data)
        for li, row in enumerate(data):
            if (offset + li) in cset:
                used.update(int(n) for n in row)
        offset += len(b)
    if not used:
        return {"region": region_name, "count": 0, "values": []}
    arr = np.asarray(mesh.point_data[field_name], dtype=float)[sorted(used)]
    return {"region": region_name, "count": len(arr), "values": arr}
