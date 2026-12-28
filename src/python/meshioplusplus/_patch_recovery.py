"""The gradient of a point field by a polynomial fit over each point's patch
(roadmap 15.10): the numpy twin of ``src/cpp/src/detail/patch_recovery.hpp``.

Around every point a quadratic is fitted by least squares to the nodal values of
the point and its neighbours (Zhang and Naga 2005), growing the patch by a ring
of nodes until the quadratic is well posed; a patch that never is takes the
quadratic if it has full rank at all, else a linear fit. The gradient of the fit
at the point is exact for a quadratic field on any mesh. Shared by
``estimate_error(method="spr")`` and the wall shear of ``vortex_criteria``; not
public.
"""

from __future__ import annotations

import numpy as np

from ._data_average import _cell_node_lists, _pad3

#: The most rings of nodes a patch takes (``kPatchMaxRings``).
_MAX_RINGS = 4
#: A column whose remainder falls below this share of its length is dependent.
_RANK_TOLERANCE = 1e-7
#: The remainder a patch must leave to be fitted before its last ring.
_POSED_TOLERANCE = 0.1


def _node_neighbours(mesh):
    """Per point, the sorted points it shares a cell with."""
    out = [set() for _ in range(len(mesh.points))]
    for block in mesh.cells:
        for ids in _cell_node_lists(block):
            row = set(ids.tolist())
            for v in row:
                out[v] |= row
    return [np.array(sorted(s - {v}), dtype=np.int64) for v, s in enumerate(out)]


def _frame(x, dim):
    """The axes of the fit: the leading directions of a patch of a line or a
    surface, the coordinates of a volume."""
    if dim == 3:
        return np.eye(3)
    centred = x - x.mean(axis=0)
    _, vectors = np.linalg.eigh(centred.T @ centred)
    return vectors[:, ::-1].T[:dim]


def _fit(x, values, dim, quadratic, tolerance):
    """The gradient of the least-squares polynomial at the origin of ``x``, or
    ``None`` when the patch does not determine it."""
    h = np.sqrt((x * x).sum(axis=1).max())
    if not h > 0.0:
        return None
    scaled = x / h
    axes = _frame(scaled, dim)
    t = scaled @ axes.T
    columns = [np.ones(len(t))] + [t[:, i] for i in range(dim)]
    if quadratic:
        columns += [t[:, i] * t[:, j] for i in range(dim) for j in range(i, dim)]
    a = np.stack(columns, axis=1)
    if a.shape[0] < a.shape[1]:
        return None
    q, r = np.linalg.qr(a)
    if np.any(np.abs(np.diag(r)) <= tolerance * np.linalg.norm(a, axis=0)):
        return None
    solution = np.linalg.solve(r, q.T @ values)
    return (axes.T @ solution[1 : dim + 1] / h).T


def recover_gradient(mesh, field, dim):
    """``(gradient, num_linear, num_failed)``: the recovered gradient at every
    point, ``(n, components, 3)``, NaN where no fit exists."""
    points = _pad3(mesh.points)
    field = np.asarray(field, dtype=float).reshape(len(points), -1)
    neighbours = _node_neighbours(mesh)
    gradient = np.full((len(points), field.shape[1], 3), np.nan)
    linear = failed = 0
    for v in range(len(points)):
        patch = np.array([v], dtype=np.int64)
        result = None
        for _ in range(_MAX_RINGS):
            grown = np.unique(np.concatenate([patch] + [neighbours[u] for u in patch]))
            if len(grown) == len(patch):
                break
            patch = grown
            x, values = points[patch] - points[v], field[patch] - field[v]
            result = _fit(x, values, dim, True, _POSED_TOLERANCE)
            if result is not None:
                break
        x, values = points[patch] - points[v], field[patch] - field[v]
        if result is None:
            result = _fit(x, values, dim, True, _RANK_TOLERANCE)
        if result is None:
            result = _fit(x, values, dim, False, _RANK_TOLERANCE)
            if result is None:
                failed += 1
                continue
            linear += 1
        gradient[v] = result
    return gradient, linear, failed
