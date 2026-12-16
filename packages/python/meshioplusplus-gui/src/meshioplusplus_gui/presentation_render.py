"""Render a frame plan to PNG files, resumably."""

from __future__ import annotations

import os

from .presentation_tracks import pending_frames, record_frame

#: Display properties a track can drive: camera zoom factor and orbit angles.
PROPERTIES = ("zoom", "azimuth", "elevation", "roll")
#: Plan settings that are not tracks: ``callouts`` is a list of
#: ``(start, end, text)`` drawn while ``start <= time <= end``.
EXTRAS = ("time", "callouts")


def render_plan(session, plan, folder, size=(640, 480), on_frame=None):
    """Render the frames of ``plan`` still missing from ``folder``.

    ``zoom`` multiplies the fitted view, ``azimuth`` and ``elevation`` orbit
    the camera by that many degrees from it. Each frame is recorded only after
    its file is written, so an interrupted run resumes without redoing work.
    Returns the file names written."""
    from vtkmodules.vtkRenderingCore import vtkRenderWindow

    from .render import Scene, capture_png

    os.makedirs(folder, exist_ok=True)
    todo = pending_frames(plan, folder)
    unknown = sorted(
        {
            k
            for e in plan
            for k in e["settings"]
            if k not in PROPERTIES and k not in EXTRAS
        }
    )
    if unknown:
        raise ValueError(
            f"cannot drive {', '.join(unknown)}; tracks may use {', '.join(PROPERTIES)}"
        )
    written = []
    scene = Scene(session)
    window = vtkRenderWindow()
    window.SetOffScreenRendering(1)
    window.AddRenderer(scene.renderer)
    window.SetSize(*size)
    try:
        for entry in todo:
            scene.reset_camera()
            camera = scene.renderer.GetActiveCamera()
            s = entry["settings"]
            camera.Azimuth(float(s.get("azimuth", 0.0)))
            camera.Elevation(float(s.get("elevation", 0.0)))
            camera.OrthogonalizeViewUp()
            camera.Roll(float(s.get("roll", 0.0)))
            zoom = float(s.get("zoom", 1.0))
            if zoom <= 0:
                raise ValueError(f"zoom must be positive (frame {entry['frame']})")
            camera.Zoom(zoom)
            actors = []
            for t0, t1, text in s.get("callouts", ()):
                if t0 <= entry["time"] <= t1:
                    actors.append(_callout(scene.renderer, text, len(actors)))
            name = f"frame_{entry['frame']:05d}.png"
            capture_png(window, scene.renderer, os.path.join(folder, name))
            record_frame(folder, entry)
            for actor in actors:
                scene.renderer.RemoveViewProp(actor)
            written.append(name)
            if on_frame is not None:
                on_frame(entry["frame"], len(todo))
    finally:
        window.Finalize()
    return written


def assemble(plan, folder, output, fps):
    """Join the rendered frames of ``plan`` into a GIF, MP4 or WebM.

    Refuses while any planned frame is missing or stale, so a video never
    mixes frames from different settings."""
    from pathlib import Path

    from .animation import assemble_video

    missing = pending_frames(plan, folder)
    if missing:
        raise ValueError(
            f"{len(missing)} frame(s) are not rendered yet; render them first"
        )
    frames = [Path(folder) / f"frame_{e['frame']:05d}.png" for e in plan]
    return assemble_video(frames, output, fps=fps)


def _callout(renderer, text, slot):
    """Add a text label near the top left, one line per active callout."""
    from vtkmodules.vtkRenderingCore import vtkTextActor

    actor = vtkTextActor()
    actor.SetInput(str(text))
    prop = actor.GetTextProperty()
    prop.SetFontSize(18)
    prop.SetColor(0.1, 0.1, 0.1)
    prop.SetBackgroundColor(1.0, 1.0, 1.0)
    prop.SetBackgroundOpacity(0.7)
    actor.SetDisplayPosition(10, renderer.GetSize()[1] - 30 - 28 * slot)
    renderer.AddViewProp(actor)
    return actor


def parse_callouts(text):
    """``start end label...`` lines -> ``[(start, end, label)]``."""
    out = []
    for n, raw in enumerate(text.splitlines(), 1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        parts = line.split(None, 2)
        if len(parts) != 3:
            raise ValueError(f"callout line {n}: expected 'start end text'")
        try:
            t0, t1 = float(parts[0]), float(parts[1])
        except ValueError:
            raise ValueError(f"callout line {n}: start and end are numbers")
        if t1 < t0:
            raise ValueError(f"callout line {n}: end is before start")
        out.append((t0, t1, parts[2]))
    return out
