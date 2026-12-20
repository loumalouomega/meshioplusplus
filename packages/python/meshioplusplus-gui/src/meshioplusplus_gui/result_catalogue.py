"""Result catalogues, restart-aware time navigation and interface averaging (18.6.1).

Nothing here imports Qt or VTK. Indexes result sets, associations, units,
extrema, physical times, restart segments and missing frames; groups GiD
``.post.msh``/``.post.res`` and VTK/XDMF companions; disambiguates coincident
times by ``(segment, step)``; and preserves material-interface discontinuities
when nodal averaging is off or material-scoped.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

import numpy as np

from .field_units import describe


@dataclass
class FrameEntry:
    """One unambiguously addressed frame in a transient/modal result catalogue."""

    frame_id: str
    segment: int
    step: int
    time: float
    path: Optional[str] = None
    mode: Optional[int] = None
    frequency: Optional[float] = None
    phase_deg: Optional[float] = None
    missing: bool = False
    event_marker: Optional[str] = None


def group_result_companions(directory: str | Path) -> dict[str, list[str]]:
    """Group GiD (``.post.msh``/``.post.res``), VTK/PVD and XDMF/HDF5 companions by stem."""
    root = Path(directory)
    groups: dict[str, list[str]] = {}
    if not root.is_dir():
        return groups
    for p in sorted(root.iterdir()):
        if not p.is_file():
            continue
        name = p.name
        if name.endswith(".post.msh") or name.endswith(".post.res"):
            stem = name.rsplit(".post.", 1)[0]
        else:
            stem = p.stem
        groups.setdefault(stem, []).append(str(p))
    return groups


class TimeNavigator:
    """First/last/step/loop/ping-pong/physical-time navigator over restart-segmented frames."""

    def __init__(self, frames: list[FrameEntry]):
        self.frames = list(frames)
        self.index = 0
        self._direction = 1
        self.playback_mode = "once"  # "once", "loop", "ping_pong"
        self.frame_stride = 1

    @property
    def current(self) -> FrameEntry:
        return self.frames[self.index]

    def first(self) -> FrameEntry:
        self.index = 0
        return self.current

    def last(self) -> FrameEntry:
        self.index = max(0, len(self.frames) - 1)
        return self.current

    def select(self, *, segment: int, step: int) -> FrameEntry:
        """Unambiguously select a frame by ``(segment, step)`` even when times coincide."""
        for i, fr in enumerate(self.frames):
            if fr.segment == segment and fr.step == step:
                self.index = i
                return fr
        raise KeyError(f"no frame with segment={segment}, step={step}")

    def select_nearest_time(
        self, t: float, *, segment: Optional[int] = None
    ) -> FrameEntry:
        cands = [
            (i, fr)
            for i, fr in enumerate(self.frames)
            if not fr.missing and (segment is None or fr.segment == segment)
        ]
        if not cands:
            raise ValueError("no available frames")
        best_i, best_fr = min(cands, key=lambda pair: abs(pair[1].time - t))
        self.index = best_i
        return best_fr

    def advance(self) -> FrameEntry:
        n = len(self.frames)
        if n <= 1:
            return self.current
        nxt = self.index + self._direction * self.frame_stride
        if self.playback_mode == "loop":
            self.index = nxt % n
        elif self.playback_mode == "ping_pong":
            if nxt >= n:
                self._direction = -1
                self.index = max(0, n - 2)
            elif nxt < 0:
                self._direction = 1
                self.index = min(n - 1, 1)
            else:
                self.index = nxt
        else:
            self.index = max(0, min(n - 1, nxt))
        return self.current


@dataclass
class ResultCatalogue:
    """Indexed catalogue of result arrays, units, extrema and frames."""

    frames: list[FrameEntry] = field(default_factory=list)
    fields: dict[str, dict[str, Any]] = field(default_factory=dict)

    def index_mesh(
        self, mesh, *, units: Optional[dict[str, str]] = None, overrides=None
    ) -> None:
        units = units or {}

        def metadata(key, name):
            options = dict((overrides or {}).get(key, {}))
            options.setdefault("unit", units.get(key, units.get(name)))
            return describe(mesh, key, **options)

        for name, arr in sorted(mesh.point_data.items()):
            a = np.asarray(arr, dtype=float)
            self.fields[f"point:{name}"] = {
                "association": "point",
                "components": 1 if a.ndim == 1 else int(a.shape[1]),
                "min": float(np.nanmin(a)) if a.size else None,
                "max": float(np.nanmax(a)) if a.size else None,
                **metadata(f"point:{name}", name),
            }
        for name, blocks in sorted(mesh.cell_data.items()):
            flat = np.concatenate([np.asarray(b, dtype=float) for b in blocks])
            self.fields[f"cell:{name}"] = {
                "association": "cell",
                "components": 1 if flat.ndim == 1 else int(flat.shape[1]),
                "min": float(np.nanmin(flat)) if flat.size else None,
                "max": float(np.nanmax(flat)) if flat.size else None,
                **metadata(f"cell:{name}", name),
            }


def nodal_stress_with_averaging(
    mesh,
    cell_field: str,
    *,
    averaging: str = "none",  # "none", "material", "global"
    material_field: str = "material_id",
) -> dict[str, Any]:
    """Derive nodal values from a cell field with explicit material-boundary policy.

    - ``averaging="none"``: keeps per-(cell, node) values completely distinct so
      discontinuities across a material interface are preserved.
    - ``averaging="material"``: averages only across cells sharing the same
      material ID, keeping distinct values per ``(node, material)`` at interfaces.
    - ``averaging="global"``: averages across all incident cells and labels the
      output as derived.
    """
    if averaging not in ("none", "material", "global"):
        raise ValueError("averaging must be 'none', 'material' or 'global'")
    vals = np.concatenate(
        [np.asarray(b, dtype=float) for b in mesh.cell_data[cell_field]]
    )
    mats = (
        np.concatenate(
            [
                np.asarray(b, dtype=np.int64).reshape(-1)
                for b in mesh.cell_data[material_field]
            ]
        )
        if material_field in mesh.cell_data
        else np.zeros(len(vals), dtype=np.int64)
    )

    if averaging == "none":
        per_node: dict[int, list[tuple[int, Any]]] = {}
        offset = 0
        for b in mesh.cells:
            data = np.asarray(b.data, dtype=np.int64)
            for li, row in enumerate(data):
                gid = offset + li
                for nid in row:
                    per_node.setdefault(int(nid), []).append((gid, vals[gid].tolist()))
            offset += len(b)
        return {"averaging": "none", "derived": False, "per_node_values": per_node}

    if averaging == "material":
        accum: dict[tuple[int, int], list[np.ndarray]] = {}
        offset = 0
        for b in mesh.cells:
            data = np.asarray(b.data, dtype=np.int64)
            for li, row in enumerate(data):
                gid = offset + li
                mid = int(mats[gid])
                for nid in row:
                    accum.setdefault((int(nid), mid), []).append(vals[gid])
            offset += len(b)
        averaged = {k: np.mean(v, axis=0).tolist() for k, v in accum.items()}
        return {"averaging": "material", "derived": True, "per_node_material": averaged}

    # Global averaging
    n_pts = len(mesh.points)
    shape = (n_pts,) if vals.ndim == 1 else (n_pts, vals.shape[1])
    sums = np.zeros(shape, dtype=float)
    counts = np.zeros(n_pts, dtype=np.int64)
    offset = 0
    for b in mesh.cells:
        data = np.asarray(b.data, dtype=np.int64)
        for li, row in enumerate(data):
            gid = offset + li
            for nid in row:
                sums[int(nid)] += vals[gid]
                counts[int(nid)] += 1
        offset += len(b)
    mask = counts > 0
    out = np.full(shape, np.nan, dtype=float)
    if vals.ndim == 1:
        out[mask] = sums[mask] / counts[mask]
    else:
        out[mask] = sums[mask] / counts[mask, None]
    return {"averaging": "global", "derived": True, "nodal_values": out}
