"""Linked multi-pane viewports, display clipping and deformation overlays (18.6.2).

Nothing here imports Qt or VTK. Manages 1-, 2- and 4-pane layouts with
independent fields, warp scale, undeformed outline, camera and time linking,
physical-time alignment with mismatch tolerance, and display-only clip/threshold
filters that never modify the underlying mesh or its field integrals.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Optional

import numpy as np

import meshioplusplus as mio


@dataclass
class ScaleRange:
    """Colour-scale range policy: linear, symmetric, logarithmic or categorical."""

    mode: str = "linear"  # "linear", "symmetric", "log", "categorical"
    lo: Optional[float] = None
    hi: Optional[float] = None
    missing_color: tuple[float, float, float] = (0.5, 0.5, 0.5)

    def resolve(self, values: np.ndarray) -> tuple[float, float]:
        arr = np.asarray(values, dtype=float)
        finite = arr[np.isfinite(arr)]
        if len(finite) == 0:
            return (0.0, 1.0)
        d_lo = float(finite.min()) if self.lo is None else float(self.lo)
        d_hi = float(finite.max()) if self.hi is None else float(self.hi)
        if self.mode == "symmetric":
            m = max(abs(d_lo), abs(d_hi))
            return (-m, m) if m > 0.0 else (-1.0, 1.0)
        if self.mode == "log":
            pos = finite[finite > 0.0]
            if len(pos) == 0:
                raise ValueError("logarithmic scale requires positive values")
            return (float(pos.min()), float(pos.max()))
        return (d_lo, d_hi)


@dataclass
class ClipPlaneFilter:
    """Display-only clipping plane (never modifies source mesh)."""

    origin: tuple[float, float, float]
    normal: tuple[float, float, float]
    cap_section: bool = False


@dataclass
class PaneState:
    """Independent display settings for one viewport pane."""

    pane_id: str
    document: Optional[str] = None
    color_by: Optional[str] = None
    warp_field: Optional[str] = None
    warp_scale: float = 0.0
    show_undeformed_outline: bool = False
    camera: dict[str, Any] = field(default_factory=dict)
    time: float = 0.0
    scale_range: ScaleRange = field(default_factory=ScaleRange)
    clip_planes: list[ClipPlaneFilter] = field(default_factory=list)
    threshold: Optional[tuple[str, float, float]] = None


class ViewportLayout:
    """1-, 2- or 4-pane viewport layout with selective property linking."""

    def __init__(self, mode: str = "2_pane"):
        if mode not in ("1_pane", "2_pane", "4_pane"):
            raise ValueError("mode must be '1_pane', '2_pane' or '4_pane'")
        self.mode = mode
        count = {"1_pane": 1, "2_pane": 2, "4_pane": 4}[mode]
        self.panes: dict[str, PaneState] = {
            f"pane_{i + 1}": PaneState(f"pane_{i + 1}") for i in range(count)
        }
        self.link_camera: bool = False
        self.link_time: bool = False
        self.link_range: bool = False
        self.time_tolerance: float = 1e-3

    def set_camera(self, pane_id: str, camera_state: dict[str, Any]) -> None:
        self.panes[pane_id].camera = dict(camera_state)
        if self.link_camera:
            for pid, pane in self.panes.items():
                if pid != pane_id:
                    pane.camera = dict(camera_state)

    def align_time(
        self, target_time: float, available_times: dict[str, list[float]]
    ) -> dict[str, dict[str, Any]]:
        """Align panes by physical time and report mismatch against ``time_tolerance``."""
        alignment: dict[str, dict[str, Any]] = {}
        for pid, pane in self.panes.items():
            times = available_times.get(pid) or [pane.time]
            nearest = min(times, key=lambda t: abs(t - target_time))
            mismatch = abs(nearest - target_time)
            pane.time = nearest
            alignment[pid] = {
                "time": nearest,
                "mismatch": mismatch,
                "within_tolerance": mismatch <= self.time_tolerance,
            }
        return alignment


def displaced_display_mesh(mesh, disp_field: str, scale: float = 1.0):
    """Return a display-only warped copy without modifying ``mesh``."""
    disp = np.asarray(mesh.point_data[disp_field], dtype=float)
    pts = np.asarray(mesh.points, dtype=float).copy()
    if pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
    pts[:, : disp.shape[1]] += float(scale) * disp
    return mio.Mesh(
        pts,
        [(b.type, np.array(b.data, copy=True)) for b in mesh.cells],
        point_data=dict(mesh.point_data),
        cell_data=dict(mesh.cell_data),
    )


def apply_display_clip(mesh, clip: ClipPlaneFilter):
    """Return a display-only clipped copy of ``mesh`` leaving ``mesh`` completely untouched."""
    target = mio.extract_surface(mesh) if any(b.dim == 3 for b in mesh.cells) else mesh
    return mio.clip(
        target, origin=clip.origin, normal=clip.normal, cap=clip.cap_section
    )
