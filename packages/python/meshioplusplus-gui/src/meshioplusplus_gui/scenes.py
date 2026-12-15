"""Portable display snapshots. Geometry stays in the source documents."""

from __future__ import annotations

from copy import copy
from math import isfinite

from .project import _apply_view_dict, _view_to_dict


def camera_state(data):
    """Check project data before passing camera parameters to VTK."""
    if not data:
        return {}
    state = {"parallel_projection": bool(data.get("parallel_projection"))}
    for key in ("position", "focal_point", "view_up"):
        state[key] = _vector(data, key)
    if state["position"] == state["focal_point"] or not any(state["view_up"]):
        raise ValueError("Invalid camera orientation")
    for key in ("parallel_scale", "view_angle"):
        value = float(data[key])
        if not isfinite(value) or value <= 0:
            raise ValueError(f"Invalid camera {key}")
        state[key] = value
    return state


def _vector(data, key):
    vector = [float(v) for v in data[key]]
    if len(vector) != 3 or not all(map(isfinite, vector)):
        raise ValueError(f"Invalid scene {key}")
    return vector


def clip_state(data):
    """Normalise the clip and slice controls for project and macro round trips."""
    if data is None:
        return None
    normal = _vector(data, "normal")
    if not any(normal) or data["mode"] not in ("clip", "slice"):
        raise ValueError("Invalid section plane")
    return dict(
        origin=_vector(data, "origin"),
        normal=normal,
        mode=data["mode"],
        invert=bool(data["invert"]),
        crinkle=bool(data["crinkle"]),
        show_plane=bool(data["show_plane"]),
        document=data.get("document"),
    )


def snapshot(session, camera, clip):
    return {
        "camera": camera_state(camera),
        "clip": clip_state(clip),
        "active": session.active,
        "documents": {
            name: {
                "id": doc.doc_id,
                "revision": doc.history.current_id if doc.history else None,
                "step": doc.step,
                "time": float(doc.time) if doc.time is not None else None,
                "view": _view_to_dict(doc.view),
            }
            for name, doc in session.documents.items()
        },
    }


def prepare(session, scene):
    """Read series frames and check all layers before changing any live document."""
    from .session import ViewState

    camera_state(scene["camera"])
    clip_state(scene.get("clip"))
    layers = scene["documents"]
    if scene["active"] not in layers:
        raise ValueError("Scene has no active document")
    staged = []
    for name, layer in layers.items():
        doc = session.documents.get(name)
        if doc is None or doc.doc_id != layer["id"]:
            raise ValueError(f"Scene source {name!r} is missing or has been replaced")
        candidate = copy(doc)
        step = layer["step"]
        if doc.step != step:
            if doc.series is None:
                raise ValueError(
                    f"{name!r} needs the original series for step {step + 1}"
                )
            if doc.modified:
                raise ValueError(f"Save edits to {name!r} before changing steps")
            _, candidate.mesh = doc.series[step]
            candidate.step = step
        if doc.series is not None and candidate.time != layer["time"]:
            raise ValueError(f"Time has changed for {name!r}")
        candidate.view = ViewState()
        data = layer["view"]
        _apply_view_dict(candidate, data)
        for key in ("color_by", "warp_field", "component"):
            if getattr(candidate.view, key) != data.get(key):
                raise ValueError(f"{name!r} no longer supports {data[key]!r}")
        staged.append((doc, candidate))
    return staged
