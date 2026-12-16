"""Virtualised entity inspection tables and spatial/material probes (18.6.4).

Nothing here imports Qt or VTK. Provides paginated/filterable/sortable node and
element tables with CSV export and selection sync, plus probes along fixed
spatial points, tracked material node IDs (moving meshes), bent polyline paths,
circular sections and named regions (distinguishing missing NaN from zero).
"""

from __future__ import annotations

import csv
import math
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

import numpy as np

import meshioplusplus as mio

from . import results_display as rd
from .layers import _region_cell_indices
from .selections import _original_cell_ids, _original_node_ids


class EntityRows(Sequence):
    """Column arrays with on-demand rows and block-major element connectivity."""

    def __init__(self, mesh, target, time=None, *, display_ids=False):
        if target not in ("node", "element"):
            raise ValueError("target must be 'node' or 'element'")
        self.mesh = mesh
        self.target = target
        node = target == "node"
        if display_ids:
            ids = rd.entity_ids(mesh, "node" if node else "cell")
        else:
            ids = _original_node_ids(mesh) if node else _original_cell_ids(mesh)
        count = len(ids)
        self.columns = {"index": np.arange(count), "id": ids}
        self.fields = {}
        if node:
            points = np.asarray(mesh.points)
            for i, key in enumerate("xyz"):
                self.columns[key] = (
                    points[:, i] if points.shape[1] > i else np.zeros(count)
                )
            fields = mesh.point_data
        else:
            self.node_ids = rd.entity_ids(mesh, "node") if display_ids else None
            self.columns["type"] = (
                np.repeat(
                    np.array([b.type for b in mesh.cells], dtype=object),
                    [len(b) for b in mesh.cells],
                )
                if mesh.cells
                else np.array([], dtype=object)
            )
            self.columns["connectivity"] = None
            fields = mesh.cell_data
        if time is not None:
            self.columns["time"] = np.broadcast_to(float(time), (count,))
        for name, data in sorted(fields.items()):
            if not node:
                if not len(data) or len(data) != len(mesh.cells):
                    continue
                try:
                    data = np.concatenate(data)
                except (ValueError, TypeError):
                    continue
            values = np.asarray(data)
            if values.ndim == 0 or len(values) != count or not count:
                continue
            if values.ndim == 1:
                self._add(name, values, name, None)
            elif values.dtype.kind in "biuf":
                flat = values.reshape(count, -1)
                n = flat.shape[1]
                if not n:
                    continue
                self._add(name, rd.component_values(flat, None), name, None)
                if n > 1:
                    labels = list("xyz"[:n]) if n <= 3 else [f"c{i}" for i in range(n)]
                    if n == 6:
                        labels = ["xx", "yy", "zz", "xy", "yz", "xz"]
                    elif n == 9:
                        labels = [a + b for a in "xyz" for b in "xyz"]
                    available = set(rd.component_options(n))
                    for i, label in enumerate(labels):
                        key = self._add(f"{name}.{label}", flat[:, i], name, label)
                        if label not in available:
                            self.fields.pop(key, None)
                    if n in (6, 9):
                        self._add(
                            f"{name}.von_mises",
                            rd.component_values(flat, "von_mises"),
                            name,
                            "von_mises",
                        )

    def _add(self, key, values, field_name, component):
        while key in self.columns:
            key = "field:" + key
        self.columns[key] = values
        if values.dtype.kind in "iuf":
            self.fields[key] = (field_name, component)
        return key

    def __len__(self):
        return len(self.columns["id"])

    def value(self, index, key):
        column = self.columns[key]
        if column is None:
            nodes = rd.cell_nodes(self.mesh, index)
            return (
                self.node_ids[nodes] if self.node_ids is not None else nodes
            ).tolist()
        value = column[index]
        return value.item() if isinstance(value, np.generic) else value

    def __getitem__(self, index):
        if isinstance(index, slice):
            return [self[i] for i in range(*index.indices(len(self)))]
        if index < 0:
            index += len(self)
        if not 0 <= index < len(self):
            raise IndexError(index)
        return {key: self.value(index, key) for key in self.columns}


@dataclass
class EntityTable:
    """Virtualised/paginated node or element inspection table with filter/sort/CSV."""

    target: str  # "node" or "element"
    rows: Sequence[dict[str, Any]] = field(default_factory=list)
    selected_ids: set[int] = field(default_factory=set)

    @classmethod
    def from_mesh(
        cls, mesh, target: str = "node", *, time: Optional[float] = None
    ) -> EntityTable:
        return cls(target=target, rows=list(EntityRows(mesh, target, time)))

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
