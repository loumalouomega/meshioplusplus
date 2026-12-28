"""Deformation by a cage (roadmap 17.3.2).

``deform_cage`` carries a mesh of any kind along from a closed triangle cage to
its deformed twin, by mean value or Green coordinates. See
``doc/deform_cage.md``.

C++-core only, with no numpy fallback (the ``parameterize`` precedent).
"""

from __future__ import annotations

import numpy as np

__all__ = ["deform_cage", "COORDINATES"]

#: The coordinates ``deform_cage`` can write the points in.
COORDINATES = ("mean_value", "green")


def deform_cage(
    mesh,
    cage,
    cage_deformed,
    *,
    coordinates: str = "mean_value",
    return_report: bool = False,
):
    """Carry ``mesh`` along from ``cage`` to ``cage_deformed``.

    :param mesh: any mesh with three coordinates, polyhedra and point clouds
        included (never modified).
    :param cage: a closed surface of triangles about it.
    :param cage_deformed: the cage moved: a mesh with the same points and
        triangles, or an ``(n, 3)`` array of the points.
    :param coordinates: ``"mean_value"`` (Ju et al. 2005: everywhere, exact for
        an affine map), or ``"green"`` (Lipman et al. 2008: inside the cage only;
        turns shapes with the cage instead of shearing them).
    :param return_report: also return ``{"num_nodes_moved",
        "max_displacement", "num_inverted", "num_outside"}``.
    :returns: the mesh with its points moved, or ``(mesh, report)``.
    :raises ValueError: on a cage that is open, wound inconsistently or not of
        triangles, on a deformed cage with other points or triangles, on an
        unknown ``coordinates``, or with ``"green"`` on a point outside the cage.
    :raises NotImplementedError: when the compiled C++ core is unavailable.
    """
    from ._hull import _core_op
    from ._mesh import Mesh

    if not hasattr(cage_deformed, "cells"):
        where = np.asarray(cage_deformed, dtype=np.float64)
        if where.shape != np.shape(cage.points):
            raise ValueError(
                "meshio++: deform_cage: cage_deformed must be a mesh or an array of "
                f"shape {np.shape(cage.points)}, got shape {where.shape}"
            )
        cage_deformed = Mesh(where, list(cage.cells))
    res = _core_op("deform_cage")(mesh, cage, cage_deformed, str(coordinates))
    out = res.pop("mesh")
    return (out, res) if return_report else out
