"""Per-cell material directions for shells (no Qt)."""

from __future__ import annotations

import numpy as np


def cell_normals(points, cells):
    """Unit normals of polygon cells from their first three nodes."""
    p = np.asarray(points, float)
    c = np.asarray(cells)
    n = np.cross(p[c[:, 1]] - p[c[:, 0]], p[c[:, 2]] - p[c[:, 0]])
    length = np.linalg.norm(n, axis=1, keepdims=True)
    return np.divide(n, length, out=np.zeros_like(n), where=length > 0)


def fibre_directions(points, cells, reference, angle_deg=0.0):
    """Unit fibre direction of every cell.

    ``reference`` is projected onto each cell's plane and rotated by
    ``angle_deg`` about the cell normal (right-hand rule). A cell whose normal
    is parallel to ``reference`` falls back to its first edge, and a degenerate
    cell gets a zero vector; both are counted in the returned ``fallback``."""
    p = np.asarray(points, float)
    c = np.asarray(cells)
    ref = np.asarray(reference, float)
    n = cell_normals(p, c)
    if ref.ndim == 2:
        if ref.shape != (len(c), 3):
            raise ValueError("a per-cell reference needs one 3-vector per cell")
        length = np.linalg.norm(ref, axis=1, keepdims=True)
        ref = np.divide(ref, length, out=np.zeros_like(ref), where=length > 0)
        d = ref - np.sum(n * ref, axis=1, keepdims=True) * n
    else:
        if ref.shape != (3,) or np.linalg.norm(ref) == 0:
            raise ValueError(
                "the reference direction needs three numbers, not all zero"
            )
        ref = ref / np.linalg.norm(ref)
        d = ref - (n @ ref)[:, None] * n
    edge = p[c[:, 1]] - p[c[:, 0]]
    edge = edge - np.sum(edge * n, axis=1, keepdims=True) * n
    length = np.linalg.norm(d, axis=1)
    fallback = length < 1e-9
    d[fallback] = edge[fallback]
    length = np.linalg.norm(d, axis=1, keepdims=True)
    d = np.divide(d, length, out=np.zeros_like(d), where=length > 0)
    t = np.radians(angle_deg)
    rotated = d * np.cos(t) + np.cross(n, d) * np.sin(t)
    return rotated, int(np.count_nonzero(fallback))


def circumferential_reference(points, cells, axis_point, axis_direction):
    """Per-cell reference that circles an axis: the axis direction crossed
    with the vector from the axis to each cell centroid. Cells on the axis
    get a zero vector (they fall back to their first edge)."""
    p = np.asarray(points, float)
    c = np.asarray(cells)
    axis = np.asarray(axis_direction, float)
    if axis.shape != (3,) or np.linalg.norm(axis) == 0:
        raise ValueError("the axis direction needs three numbers, not all zero")
    axis = axis / np.linalg.norm(axis)
    centroid = p[c].mean(axis=1) - np.asarray(axis_point, float)
    radial = centroid - np.outer(centroid @ axis, axis)
    return np.cross(axis, radial)


def expression_reference(points, cells, expressions):
    """Per-cell reference given by three expressions in the centroid
    coordinates ``x``, ``y`` and ``z`` (arithmetic only), for example
    ``("-y", "x", "0")`` for a swirl about the z axis. Raises ``ValueError``
    for the wrong number of expressions or one that uses another name."""
    from .constraint_solver import evaluate

    if len(expressions) != 3:
        raise ValueError("give three expressions, one per component")
    centroid = np.asarray(points, float)[np.asarray(cells)].mean(axis=1)
    out = np.zeros((len(centroid), 3))
    for i, (x, y, z) in enumerate(centroid):
        env = {"x": x, "y": y, "z": z}
        try:
            out[i] = [evaluate(e, env) for e in expressions]
        except KeyError as exc:
            raise ValueError(f"{exc.args[0]}: use only x, y and z") from None
    return out


def table_reference(points, cells, samples, power=2.0):
    """Per-cell reference interpolated from sampled directions.

    ``samples`` is a list of ``(x, y, z, dx, dy, dz)`` rows. Each cell takes
    the inverse-distance-weighted (``power``) mean of the sampled vectors at
    its centroid; a centroid on a sample takes that sample exactly. Raises
    ``ValueError`` for no samples or a row that is not six numbers."""
    rows = np.asarray(samples, float)
    if rows.ndim != 2 or rows.shape[1] != 6 or not len(rows):
        raise ValueError("give samples as rows of x y z dx dy dz")
    centroid = np.asarray(points, float)[np.asarray(cells)].mean(axis=1)
    out = np.zeros((len(centroid), 3))
    for i, c in enumerate(centroid):
        dist = np.linalg.norm(rows[:, :3] - c, axis=1)
        if dist.min() < 1e-12:
            out[i] = rows[int(dist.argmin()), 3:]
            continue
        w = dist**-power
        out[i] = (w[:, None] * rows[:, 3:]).sum(axis=0) / w.sum()
    return out
