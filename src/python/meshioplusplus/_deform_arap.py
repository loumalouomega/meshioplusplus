"""As-rigid-as-possible deformation (roadmap 17.3.1).

``deform_arap`` moves a few points of a surface or a volume and lets the rest
follow by turning rather than by shearing, so a bent bar keeps its section where
``morph``, a linear solve, flattens it. See ``doc/deform_arap.md``.

C++-core only, with no numpy fallback (the ``parameterize`` precedent).
"""

from __future__ import annotations

import numpy as np

__all__ = ["deform_arap"]


def deform_arap(
    mesh,
    handle_points=None,
    handle_positions=None,
    *,
    handle_array: str = "",
    fixed_region: str = "",
    fixed_points=None,
    max_iterations: int = 25,
    tolerance: float = 1e-5,
    spokes_and_rims: bool = True,
    return_report: bool = False,
):
    """Move some points of a mesh and let the rest follow as rigidly as it can.

    :param mesh: triangles, or a volume mesh (never modified). With a volume cell
        its tetrahedra take part, otherwise its triangles; other linear cells are
        cut into simplices for the energy only.
    :param handle_points: the indices of the points to move.
    :param handle_positions: where to: ``(m, 3)``, or ``(m, 2)`` for a mesh in the
        plane.
    :param handle_array: point data of displacements instead, or as well: every
        point whose row is finite is a handle moved by it, a row with a NaN
        leaves its point free.
    :param fixed_region: a point or cell region whose points stay.
    :param fixed_points: indices of points that stay. A handle that is also fixed
        is a handle.
    :param max_iterations: steps to take at most.
    :param tolerance: stop once no point moves by more than this times the
        bounding box's diagonal in one step.
    :param spokes_and_rims: triangles only: the consistent energy (Chao et al.
        2010); ``False`` takes the 2007 paper's.
    :param return_report: also return ``{"num_nodes_moved",
        "max_displacement", "num_inverted", "num_handles", "num_fixed",
        "num_free", "iterations", "converged", "energy"}``; ``energy`` is the
        mean squared distance of the deformation gradient from a rotation.
    :returns: the mesh with its points moved, or ``(mesh, report)``. Points of a
        connected piece with neither a handle nor a fixed point stand still.
    :raises ValueError: without a handle, on a point given two positions, on an
        index, region or array the mesh does not have, on a non-finite position,
        or on a mesh with no linear cell of dimension 2 or 3.
    :raises NotImplementedError: when the compiled C++ core is unavailable.
    """
    from ._hull import _core_op

    points = [] if handle_points is None else np.asarray(handle_points).ravel()
    where = np.zeros((0, 3))
    if handle_positions is not None:
        where = np.asarray(handle_positions, dtype=np.float64)
        if where.ndim == 1 and len(points) > 0 and len(where) % len(points) == 0:
            where = where.reshape(len(points), -1)
        if where.ndim != 2 or where.shape[1] not in (2, 3):
            raise ValueError(
                "meshio++: deform_arap: handle_positions must be (m, 3), or (m, 2) for "
                f"a mesh in the plane, got shape {where.shape}"
            )
        if where.shape[1] == 2:
            where = np.column_stack([where, np.zeros(len(where))])
    res = _core_op("deform_arap")(
        mesh,
        [int(p) for p in points],
        where.ravel().tolist(),
        str(handle_array),
        str(fixed_region),
        [] if fixed_points is None else [int(p) for p in np.ravel(fixed_points)],
        int(max_iterations),
        float(tolerance),
        bool(spokes_and_rims),
    )
    out = res.pop("mesh")
    return (out, res) if return_report else out
