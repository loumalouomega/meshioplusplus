"""Modal phase animation, camera-keyframe flythroughs, turntable, and video export (19.2.3).

No Qt dependency: renders off-screen via VTK and assembles GIFs (via Pillow) or
MP4/WebM videos (via ``ffmpeg`` when available on PATH).
"""

from __future__ import annotations

import math
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import numpy as np

from .session import Session
from .viewports import displaced_display_mesh


@dataclass
class CameraKeyframe:
    """One camera pose at normalized time ``t`` in ``[0, 1]``."""

    t: float
    position: tuple[float, float, float]
    focal_point: tuple[float, float, float] = (0.0, 0.0, 0.0)
    view_up: tuple[float, float, float] = (0.0, 1.0, 0.0)


def interpolate_camera(keyframes: list[CameraKeyframe], t: float) -> dict:
    """Interpolate camera pose smoothly across sorted :class:`CameraKeyframe`s."""
    if not keyframes:
        raise ValueError("keyframes must be non-empty")
    ordered = sorted(keyframes, key=lambda k: k.t)
    if t <= ordered[0].t or len(ordered) == 1:
        k = ordered[0]
        return {
            "position": list(k.position),
            "focal_point": list(k.focal_point),
            "view_up": list(k.view_up),
        }
    if t >= ordered[-1].t:
        k = ordered[-1]
        return {
            "position": list(k.position),
            "focal_point": list(k.focal_point),
            "view_up": list(k.view_up),
        }
    for i in range(len(ordered) - 1):
        a, b = ordered[i], ordered[i + 1]
        if a.t <= t <= b.t:
            span = max(b.t - a.t, 1e-12)
            u = (t - a.t) / span
            # Smoothstep ease-in-out
            s = u * u * (3.0 - 2.0 * u)
            pos = (1.0 - s) * np.asarray(a.position) + s * np.asarray(b.position)
            foc = (1.0 - s) * np.asarray(a.focal_point) + s * np.asarray(b.focal_point)
            up = (1.0 - s) * np.asarray(a.view_up) + s * np.asarray(b.view_up)
            un = float(np.linalg.norm(up))
            if un > 0.0:
                up = up / un
            return {
                "position": [float(v) for v in pos],
                "focal_point": [float(v) for v in foc],
                "view_up": [float(v) for v in up],
            }
    return interpolate_camera([ordered[-1]], t)


def harmonic_phase_mesh(mesh, mode_field: str, phase: float, *, amplitude: float = 1.0):
    """Return a non-mutating displaced copy at harmonic phase ``cos(phase)``."""
    scale = float(amplitude) * math.cos(float(phase))
    return displaced_display_mesh(mesh, mode_field, scale=scale)


def _render_window_to_png(window, path: Path) -> Path:
    from vtkmodules.vtkIOImage import vtkPNGWriter
    from vtkmodules.vtkRenderingCore import vtkWindowToImageFilter

    window.Render()
    grab = vtkWindowToImageFilter()
    grab.SetInput(window)
    grab.Modified()
    grab.Update()
    writer = vtkPNGWriter()
    writer.SetFileName(str(path))
    writer.SetInputConnection(grab.GetOutputPort())
    writer.Write()
    return path


def export_modal_frames(
    mesh,
    mode_field: str,
    out_dir: str | Path,
    *,
    n_frames: int = 16,
    amplitude: float = 1.0,
    phase_offset: float = 0.0,
    size: tuple[int, int] = (640, 480),
    color_by: Optional[str] = None,
    cmap: str = "rainbow",
) -> list[Path]:
    """Render ``n_frames`` cosine frames from ``phase_offset`` radians over one cycle."""
    from vtkmodules.vtkRenderingCore import vtkRenderWindow

    from .render import Scene

    if n_frames < 2:
        raise ValueError("n_frames must be >= 2")
    dest = Path(out_dir)
    dest.mkdir(parents=True, exist_ok=True)

    session = Session()
    session.add(mesh, "mode")
    if color_by:
        session.set_view(color_by=color_by, cmap=cmap, document="mode")

    scene = Scene(session)
    window = vtkRenderWindow()
    window.SetOffScreenRendering(1)
    window.AddRenderer(scene.renderer)
    window.SetSize(int(size[0]), int(size[1]))
    scene.reset_camera()
    cam_state = scene.camera_state()

    frames: list[Path] = []
    try:
        for i in range(n_frames):
            phase = phase_offset + 2.0 * math.pi * i / n_frames
            warped = harmonic_phase_mesh(mesh, mode_field, phase, amplitude=amplitude)
            doc = session.document("mode")
            session._replace(doc, warped)
            scene.on_event("changed", "mode")
            scene.apply_camera_state(cam_state)
            frames.append(_render_window_to_png(window, dest / f"modal_{i:04d}.png"))
    finally:
        window.Finalize()
    return frames


def export_turntable_frames(
    session: Session,
    out_dir: str | Path,
    *,
    n_frames: int = 24,
    size: tuple[int, int] = (640, 480),
) -> list[Path]:
    """Orbit the camera 360 degrees around the scene and write PNG frames."""
    from vtkmodules.vtkRenderingCore import vtkRenderWindow

    from .render import Scene

    if n_frames < 2:
        raise ValueError("n_frames must be >= 2")
    dest = Path(out_dir)
    dest.mkdir(parents=True, exist_ok=True)

    scene = Scene(session)
    window = vtkRenderWindow()
    window.SetOffScreenRendering(1)
    window.AddRenderer(scene.renderer)
    window.SetSize(int(size[0]), int(size[1]))
    scene.reset_camera()
    step_deg = 360.0 / n_frames

    frames: list[Path] = []
    try:
        for i in range(n_frames):
            if i > 0:
                cam = scene.renderer.GetActiveCamera()
                cam.Azimuth(step_deg)
                cam.OrthogonalizeViewUp()
                scene.renderer.ResetCameraClippingRange()
            frames.append(
                _render_window_to_png(window, dest / f"turntable_{i:04d}.png")
            )
    finally:
        window.Finalize()
    return frames


def export_flythrough_frames(
    session: Session,
    keyframes: list[CameraKeyframe],
    out_dir: str | Path,
    *,
    n_frames: int = 24,
    size: tuple[int, int] = (640, 480),
) -> list[Path]:
    """Render a camera-keyframe flythrough to PNG frames."""
    from vtkmodules.vtkRenderingCore import vtkRenderWindow

    from .render import Scene

    if n_frames < 2:
        raise ValueError("n_frames must be >= 2")
    dest = Path(out_dir)
    dest.mkdir(parents=True, exist_ok=True)

    scene = Scene(session)
    window = vtkRenderWindow()
    window.SetOffScreenRendering(1)
    window.AddRenderer(scene.renderer)
    window.SetSize(int(size[0]), int(size[1]))

    frames: list[Path] = []
    try:
        for i in range(n_frames):
            t = i / (n_frames - 1)
            scene.apply_camera_state(interpolate_camera(keyframes, t))
            frames.append(
                _render_window_to_png(window, dest / f"flythrough_{i:04d}.png")
            )
    finally:
        window.Finalize()
    return frames


def assemble_video(
    frame_paths: list[Path],
    output_path: str | Path,
    *,
    fps: int = 24,
) -> Path:
    """Assemble PNG ``frame_paths`` into a GIF (Pillow) or MP4/WebM (ffmpeg)."""
    if not frame_paths:
        raise ValueError("frame_paths must be non-empty")
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    suffix = out.suffix.lower()

    if suffix == ".gif":
        from PIL import Image

        imgs = [Image.open(p).convert("RGBA") for p in frame_paths]
        duration_ms = max(20, int(round(1000.0 / max(1, int(fps)))))
        imgs[0].save(
            out,
            save_all=True,
            append_images=imgs[1:],
            duration=duration_ms,
            loop=0,
            optimize=False,
        )
        return out

    if suffix in (".mp4", ".webm"):
        ffmpeg = shutil.which("ffmpeg")
        if ffmpeg is None:
            raise RuntimeError(
                "ffmpeg not found on PATH; export a PNG sequence or .gif instead"
            )
        list_file = out.parent / f".{out.stem}_frames.txt"
        lines = [
            f"file '{Path(p).resolve()}'\nduration {1.0 / max(1, int(fps)):.6f}"
            for p in frame_paths
        ]
        list_file.write_text("\n".join(lines) + "\n", encoding="utf-8")
        codec = "libvpx-vp9" if suffix == ".webm" else "libx264"
        try:
            subprocess.run(
                [
                    ffmpeg,
                    "-y",
                    "-f",
                    "concat",
                    "-safe",
                    "0",
                    "-i",
                    str(list_file),
                    "-c:v",
                    codec,
                    "-pix_fmt",
                    "yuv420p",
                    str(out),
                ],
                check=True,
                capture_output=True,
                text=True,
            )
        finally:
            list_file.unlink(missing_ok=True)
        return out

    raise ValueError(f"unsupported video format {suffix!r}; use .gif, .mp4, or .webm")
