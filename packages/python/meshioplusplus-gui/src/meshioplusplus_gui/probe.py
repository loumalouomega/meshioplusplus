"""Line probes: sample a mesh's fields along a segment. No Qt.

A probe is :func:`meshioplusplus.interpolate` onto :func:`meshioplusplus.line`
with barycentric weights, so values between the points of a cell are
interpolated the way the rest of meshio++ interpolates them; points of the
line outside the mesh are NaN.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

import meshioplusplus as mio


@dataclass
class ProbeSpec:
    """A probe as the session stores it: re-evaluated on every time step."""

    start: tuple
    end: tuple
    n: int = 200
    field: Optional[str] = None  # a point_data name; None is every array


def probe_line(mesh, start, end, n: int = 200, arrays=None):
    """``(arc_length, {name: values})`` of ``mesh``'s point data along
    ``start``-``end`` at ``n + 1`` evenly spaced points.

    Vector arrays keep their components (``(n + 1, k)``); NaN marks points
    outside the mesh.
    """
    start = np.asarray(start, dtype=float)
    end = np.asarray(end, dtype=float)
    if start.shape != (3,) or end.shape != (3,):
        raise ValueError("start and end must be 3-D points")
    if n < 1:
        raise ValueError("n must be at least 1")
    if arrays is None:
        arrays = [
            k for k, v in mesh.point_data.items() if np.asarray(v).dtype.kind in "iuf"
        ]
    arrays = list(arrays)
    if not arrays:
        raise ValueError("the mesh has no numeric point data to probe")
    target = mio.line(n, tuple(start), tuple(end))
    sampled = mio.interpolate(
        mesh,
        target,
        method="barycentric",
        arrays=arrays,
        default_value=float("nan"),
    )
    arc = np.linalg.norm(np.asarray(target.points, dtype=float) - start, axis=1)
    order = np.argsort(arc, kind="stable")
    values = {name: np.asarray(sampled.point_data[name])[order] for name in arrays}
    return arc[order], values


def magnitude(values: np.ndarray) -> np.ndarray:
    """A scalar per point: the value itself, or a vector's norm."""
    values = np.asarray(values, dtype=float)
    return values if values.ndim == 1 else np.linalg.norm(values, axis=1)


def sample_curves(mesh, spec, number):
    """Produce the same scalar curves for the chart, snapshot and CSV."""
    arc, values = probe_line(
        mesh, spec.start, spec.end, spec.n, None if spec.field is None else [spec.field]
    )
    for name, vals in values.items():
        yield f"{number}: {name}", arc, magnitude(vals)


def curve_statistics(x, y):
    """Sample statistics and signed trapezoidal area over contiguous finite pairs."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    finite = np.isfinite(x) & np.isfinite(y)
    indices = np.flatnonzero(finite)
    result = {"Samples": len(indices), "Missing": len(x) - len(indices)}
    if not len(indices):
        return result
    valid = y[finite]
    low = indices[valid.argmin()]
    high = indices[valid.argmax()]
    scale = np.abs(valid).max()
    result.update(
        {
            "Minimum": y[low],
            "At min": x[low],
            "At min index": int(low),
            "Maximum": y[high],
            "At max": x[high],
            "At max index": int(high),
            "Mean": valid.mean(),
            "RMS": scale * np.sqrt(np.mean((valid / scale) ** 2)) if scale else 0.0,
        }
    )
    left = np.flatnonzero(finite[:-1] & finite[1:])
    if len(left) and np.all(np.diff(x[finite]) > 0):
        result["Integral"] = np.sum(
            (x[left + 1] - x[left]) * (0.5 * y[left] + 0.5 * y[left + 1])
        )
    return result
