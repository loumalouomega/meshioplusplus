"""Presentation tracks, interpolation and resumable frame manifests (no Qt)."""

from __future__ import annotations

import hashlib
import json
import os
from dataclasses import dataclass, field

import numpy as np

MODES = ("hold", "linear", "ease")


def _ease(u):
    return u * u * (3.0 - 2.0 * u)


@dataclass
class Track:
    """Keyframes ``(time, value)`` of one display property."""

    name: str
    mode: str = "linear"
    keys: list = field(default_factory=list)

    def __post_init__(self):
        if self.mode not in MODES:
            raise ValueError(f"mode must be one of {MODES}")

    def add(self, time, value, snap=(), tol=0.0):
        """Insert a key, snapping to the nearest event time within ``tol``."""
        near = [e for e in snap if abs(e - time) <= tol]
        if near:
            time = min(near, key=lambda e: abs(e - time))
        self.keys = sorted([k for k in self.keys if k[0] != time] + [(time, value)])
        return time

    def value(self, t):
        if not self.keys:
            raise ValueError("track has no keys")
        times = [k[0] for k in self.keys]
        if t <= times[0]:
            return self.keys[0][1]
        if t >= times[-1]:
            return self.keys[-1][1]
        i = int(np.searchsorted(times, t, side="right")) - 1
        (t0, v0), (t1, v1) = self.keys[i], self.keys[i + 1]
        if self.mode == "hold":
            return v0
        u = (t - t0) / (t1 - t0)
        if self.mode == "ease":
            u = _ease(u)
        return np.asarray(v0) * (1 - u) + np.asarray(v1) * u


def sample_time(solver_times, t, interpolate=False):
    """Result time for presentation time ``t``: the latest solver sample at or
    before it, unless ``interpolate`` asks for the exact time."""
    ts = np.asarray(solver_times, dtype=float)
    if interpolate:
        return float(np.clip(t, ts[0], ts[-1]))
    i = int(np.searchsorted(ts, t, side="right")) - 1
    return float(ts[max(i, 0)])


def frame_key(settings: dict) -> str:
    """Checksum of everything that decides a frame's pixels."""
    return hashlib.sha256(json.dumps(settings, sort_keys=True).encode()).hexdigest()


def plan_frames(tracks, times, base=None) -> list:
    """Manifest entries, one per output time, with every track's value."""
    entries = []
    for n, t in enumerate(times):
        settings = dict(base or {})
        for tr in tracks:
            v = tr.value(t)
            settings[tr.name] = np.asarray(v).tolist()
        settings["time"] = float(t)
        entries.append(
            dict(frame=n, time=float(t), settings=settings, key=frame_key(settings))
        )
    return entries


def _checksum(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _records(path):
    try:
        with open(path, encoding="utf-8") as fh:
            data = json.load(fh)
        return {entry["frame"]: entry for entry in data["done"]}
    except (FileNotFoundError, ValueError, TypeError, KeyError):
        return {}


def pending_frames(manifest, directory, name="frame_{:05d}.png") -> list:
    """Frames to (re)render: missing files, or whose recorded key differs from
    the manifest's. Verified frames are skipped, so an interrupted export
    resumes to the same sequence as a clean one."""
    done = _records(os.path.join(directory, "manifest.json"))
    todo = []
    for entry in manifest:
        index = entry["frame"]
        saved = done.get(index, {})
        path = os.path.join(directory, name.format(index))
        if (
            saved.get("key") != entry["key"]
            or not os.path.isfile(path)
            or saved.get("sha256") != _checksum(path)
        ):
            todo.append(entry)
    return todo


def record_frame(directory, entry, camera=None):
    """Record the exact bytes, display settings and fitted camera after writing."""
    path = os.path.join(directory, "manifest.json")
    done = _records(path)
    index = entry["frame"]
    image = os.path.join(directory, f"frame_{index:05d}.png")
    done[index] = dict(entry, camera=camera, sha256=_checksum(image))
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump({"done": [done[i] for i in sorted(done)]}, fh)
    os.replace(tmp, path)
