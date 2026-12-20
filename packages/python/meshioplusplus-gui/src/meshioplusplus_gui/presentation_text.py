"""Presentation tracks from text (no Qt)."""

from __future__ import annotations

import numpy as np

from .presentation_tracks import MODES, Track


def parse_tracks(text, snap=(), tol=0.0):
    """Blocks of a header ``name [mode]`` followed by ``time value...`` lines,
    separated by blank lines."""
    tracks, current = [], None
    for n, raw in enumerate(text.splitlines(), 1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            current = None
            continue
        parts = line.replace(",", " ").split()
        if current is None:
            if len(parts) > 2:
                raise ValueError(f"line {n}: expected 'name [mode]'")
            mode = parts[1] if len(parts) == 2 else "linear"
            if mode not in MODES:
                raise ValueError(f"line {n}: mode must be one of {', '.join(MODES)}")
            if any(t.name == parts[0] for t in tracks):
                raise ValueError(f"line {n}: track {parts[0]!r} appears twice")
            current = Track(parts[0], mode)
            tracks.append(current)
            continue
        try:
            nums = [float(p) for p in parts]
        except ValueError:
            raise ValueError(f"line {n}: not a number")
        if len(nums) < 2:
            raise ValueError(f"line {n}: expected time and value")
        if not np.isfinite(nums).all():
            raise ValueError(f"line {n}: use finite keyframes")
        if current.keys and np.size(current.keys[0][1]) != len(nums) - 1:
            raise ValueError(f"line {n}: inconsistent track dimensions")
        count = len(current.keys)
        current.add(nums[0], nums[1] if len(nums) == 2 else nums[1:], snap, tol)
        if count == len(current.keys):
            raise ValueError(f"line {n}: keys coincide after snapping")
    for t in tracks:
        if not t.keys:
            raise ValueError(f"track {t.name!r} has no keys")
    if not tracks:
        raise ValueError("no tracks")
    return tracks


def output_times(start, end, fps):
    if fps <= 0 or end < start:
        raise ValueError("fps must be positive and end must not precede start")
    n = int(np.floor((end - start) * fps + 1e-9)) + 1
    return start + np.arange(n) / fps
