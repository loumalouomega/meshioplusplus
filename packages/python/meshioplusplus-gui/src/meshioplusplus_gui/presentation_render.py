"""Render a frame plan to PNG files, resumably."""

from __future__ import annotations

import hashlib
import os
import subprocess
from copy import copy
from dataclasses import asdict, replace

import numpy as np

from .presentation_tracks import frame_key, pending_frames, record_frame

PROPERTIES = (
    "zoom",
    "azimuth",
    "elevation",
    "roll",
    "result_time",
    "clip",
    "warp_scale",
    "annotations",
)
EXTRAS = (
    "time",
    "callouts",
    "size",
    "source",
    "paired",
    "transparent",
    "orthographic",
    "scale_bar",
)


def _digest(mesh):
    from .workflow import mesh_digest

    digest = hashlib.sha256(mesh_digest(mesh).encode())
    for group, fields in enumerate((mesh.point_data, mesh.cell_data)):
        digest.update(str(group).encode())
        for name, data in sorted(fields.items()):
            digest.update(name.encode())
            for values in (data if isinstance(data, list) else [data]):
                array = np.ascontiguousarray(values)
                digest.update(str((array.dtype, array.shape)).encode())
                digest.update(
                    repr(array.tolist()).encode()
                    if array.dtype.hasobject
                    else array.tobytes()
                )
    return digest.hexdigest()


def bind_plan(session, plan, size):
    """Include actual solver samples, visible inputs and image dimensions in each key."""
    active = session.document() if session else None
    cache = {}
    views = (
        {
            name: asdict(doc.view)
            for name, doc in session.documents.items()
            if doc.view.visible or doc is active
        }
        if active
        else {}
    )
    for entry in plan:
        s = entry["settings"]
        s["size"] = list(size)
        if active:
            source = dict(active=active.name, views=views, meshes={})
            for name in views:
                doc = session.documents[name]
                step = doc.step
                if doc is active:
                    if "result_time" in s:
                        if doc.series is None:
                            raise ValueError("result_time needs a time series")
                        times = np.asarray(doc.series.times, float)
                        if (
                            times.ndim != 1
                            or not len(times)
                            or not np.isfinite(times).all()
                            or np.any(np.diff(times) <= 0)
                        ):
                            raise ValueError("Expected increasing solver times")
                        step = max(
                            0,
                            int(np.searchsorted(times, s["result_time"], side="right"))
                            - 1,
                        )
                    source["step"] = int(step)
                    if doc.series is not None:
                        source["physical_time"] = float(doc.series.times[step])
                key = (name, step)
                if key not in cache:
                    mesh = (
                        doc.series[step][1]
                        if doc is active and "result_time" in s
                        else doc.mesh
                    )
                    cache[key] = _digest(mesh)
                source["meshes"][name] = cache[key]
            s["source"] = source
        entry["key"] = frame_key(s)


def _snapshot(session, settings):
    from .results_display import displacement_fields

    isolated = copy(session)
    isolated.documents = {
        k: replace(doc, view=replace(doc.view)) for k, doc in session.documents.items()
    }
    active = isolated.document()
    if "result_time" in settings:
        active.step = settings["source"]["step"]
        _, active.mesh = active.series[active.step]
    if "warp_scale" in settings:
        if active.view.warp_field not in displacement_fields(active.mesh):
            raise ValueError("Select a displacement field before animating warp_scale")
        active.view.warp_scale = settings["warp_scale"]
    if settings.get("annotations", 1) < 0.5:
        for doc in isolated.documents.values():
            doc.view.labels = None
            doc.view.show_extrema = False
    return isolated


def _panel(scene, entry, reference):
    s = entry["settings"]
    camera = scene.renderer.GetActiveCamera()
    camera.SetParallelProjection(bool(s.get("orthographic")))
    scene.reset_camera()
    camera.Azimuth(s.get("azimuth", 0))
    camera.Elevation(s.get("elevation", 0))
    camera.OrthogonalizeViewUp()
    camera.Roll(s.get("roll", 0))
    camera.Zoom(s.get("zoom", 1))
    scene.renderer.ResetCameraClippingRange()
    if "clip" in s and not reference:
        plane = s["clip"]
        scene.set_clip_plane(plane[:3], plane[3:], show_plane=False)
    if s.get("scale_bar"):
        from vtkmodules.vtkRenderingAnnotation import vtkLegendScaleActor

        ruler = vtkLegendScaleActor()
        ruler.AllAxesOff()
        ruler.SetLegendVisibility(True)
        for prop in (ruler.GetLegendTitleProperty(), ruler.GetLegendLabelProperty()):
            prop.SetColor(0.1, 0.1, 0.1)
            prop.ShadowOff()
        scene.renderer.AddViewProp(ruler)


def render_plan(session, plan, folder, size=(640, 480), on_frame=None):
    """Resolve the current sources and write only missing or changed PNG frames."""
    from vtkmodules.vtkRenderingCore import vtkRenderWindow

    from .presentation_labels import add_labels
    from .render import Scene, capture_png

    if session.document() is None:
        raise ValueError("Open a document to render")
    for entry in plan:
        settings = entry["settings"]
        for name, value in settings.items():
            if name in EXTRAS:
                continue
            if name not in PROPERTIES:
                raise ValueError(
                    f"cannot drive {name}; tracks may use {', '.join(PROPERTIES)}"
                )
            if (
                np.shape(value) != ((6,) if name == "clip" else ())
                or not np.isfinite(value).all()
            ):
                raise ValueError(f"Invalid track dimensions or values for {name}")
        if settings.get("zoom", 1) <= 0:
            raise ValueError("zoom must be positive")
        if "clip" in settings and not any(settings["clip"][3:]):
            raise ValueError("clip needs a nonzero normal")
        if settings.get("scale_bar") and not settings.get("orthographic"):
            raise ValueError("Scale bars need orthographic projection")
    bind_plan(session, plan, size)
    os.makedirs(folder, exist_ok=True)
    todo = pending_frames(plan, folder)
    if not todo:
        return []
    written = []
    window = vtkRenderWindow()
    window.SetOffScreenRendering(1)
    window.SetSize(*size)
    window.SetAlphaBitPlanes(1)
    try:
        for entry in todo:
            s = entry["settings"]
            isolated = _snapshot(session, s)
            count = 2 if s.get("paired") else 1
            scenes = []
            for i in range(count):
                scene = Scene(isolated)
                scenes.append(scene)
                window.AddRenderer(scene.renderer)
                scene.renderer.SetViewport(i / count, 0, (i + 1) / count, 1)
                if s.get("transparent"):
                    scene.renderer.GradientBackgroundOff()
                    scene.renderer.SetBackgroundAlpha(0)
                _panel(scene, entry, count == 2 and i == 0)
            if s.get("callouts") or "physical_time" in s["source"]:
                window.Render()
                for pane in scenes:
                    add_labels(pane, entry)
            name = f"frame_{entry['frame']:05d}.png"
            path = os.path.join(folder, name)
            temp = path + ".part.png"
            capture_png(
                window, scene.renderer, temp, transparent=bool(s.get("transparent"))
            )
            from PIL import Image

            with Image.open(temp) as image:
                image.verify()
            os.replace(temp, path)
            record_frame(folder, entry, [pane.camera_state() for pane in scenes])
            for pane in scenes:
                window.RemoveRenderer(pane.renderer)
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
    try:
        return assemble_video(frames, output, fps=fps)
    except subprocess.CalledProcessError as exc:
        raise RuntimeError(f"Video encoder failed: {exc.stderr or exc}") from exc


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
        if not np.isfinite([t0, t1]).all():
            raise ValueError(f"callout line {n}: expected finite times")
        if parts[2].startswith(("@node ", "@cell ")):
            try:
                kind, item, dx, dy, label = parts[2].split(None, 4)
                out.append((t0, t1, label, kind[1:], int(item), int(dx), int(dy)))
            except ValueError as exc:
                raise ValueError(
                    f"callout line {n}: use @node or @cell followed by ID dx dy text"
                ) from exc
        else:
            out.append((t0, t1, parts[2]))
    return out
