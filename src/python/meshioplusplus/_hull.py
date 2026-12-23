"""The convex hull and the Delaunay triangulations of a point set (roadmap
7.5.1 and 23.2).

``convex_hull(points)`` is the closed hull of scattered points (quickhull in
3-D, Andrew's monotone chain in 2-D), ``delaunay_2d(points)`` the Delaunay
triangulation of their ``x, y`` coordinates and ``delaunay_3d(points)`` their
Delaunay tetrahedra: an ``xyz``, ``pcd`` or ``ply`` scan turned into a hull, a
footprint, a terrain or a body. See ``doc/hull.md``.

**These operations are C++-core only, with no numpy fallback** (the
``geodesic_distance`` precedent): every decision is an exact geometric
predicate, which floating-point numpy cannot reproduce on degenerate input
(cocircular, coplanar or collinear points), so a twin would disagree exactly
where it matters. This module raises when ``_core`` cannot be used.
"""

from __future__ import annotations

import numpy as np

__all__ = ["convex_hull", "delaunay_2d", "delaunay_3d", "HULL_POINT_ID_NAME"]

#: Point data on a hull: the input point each hull vertex is. Twins
#: ``kHullPointIdName``.
HULL_POINT_ID_NAME = "hull:point_id"


def _as_mesh(points_or_mesh):
    from ._mesh import Mesh

    if hasattr(points_or_mesh, "points") and hasattr(points_or_mesh, "cells"):
        return points_or_mesh
    pts = np.asarray(points_or_mesh, dtype=np.float64)
    if pts.ndim != 2 or pts.shape[1] not in (2, 3):
        raise ValueError(
            "meshio++: expected a mesh or an (n, 2) or (n, 3) array of points, got "
            f"shape {pts.shape}"
        )
    return Mesh(pts, [])


def _core_op(name):
    try:
        from . import _core
    except ImportError:
        _core = None
    if _core is None or not hasattr(_core, name):
        raise NotImplementedError(
            f"meshio++: {name}: this operation is C++-core only and has no pure-numpy "
            "fallback -- install a build with the compiled meshioplusplus._core "
            "extension"
        )
    return getattr(_core, name)


def convex_hull(points, *, dimension: int = 0, return_report: bool = False):
    """The convex hull of a point set.

    In 3-D a closed ``triangle`` surface wound outward; in 2-D (the ``x, y``
    coordinates) a counter-clockwise closed ``line`` loop. Only the extreme
    points are vertices; the output holds them alone, in ascending input
    order, with their point data and ``hull:point_id`` (the input point each
    one is). Every decision is exact, so coplanar and cospherical points are
    handled without a tolerance.

    :param points: a mesh (its points; its cells are ignored) or an
        ``(n, 2)``/``(n, 3)`` array.
    :param dimension: 2, 3, or 0 to take 2 for 2-D points and for 3-D points
        whose ``z`` are all equal, else 3.
    :param return_report: also return ``{"dimension", "num_vertices",
        "num_facets", "area", "volume", "perimeter"}`` (``area`` is the
        enclosed area in 2-D and the surface area in 3-D).
    :returns: the hull mesh, or ``(mesh, report)``.
    :raises ValueError: on a non-finite coordinate, fewer than three points,
        or points that span no hull (collinear in 2-D, coplanar in 3-D).
    :raises NotImplementedError: when the compiled C++ core is unavailable.
    """
    res = _core_op("convex_hull")(_as_mesh(points), int(dimension))
    out = res.pop("mesh")
    return (out, res) if return_report else out


def delaunay_2d(
    points,
    *,
    max_size: float = 0.0,
    min_angle: float = 0.0,
    alpha: float = 0.0,
    constraints: bool = False,
    max_points: int = 1_000_000,
    return_report: bool = False,
):
    """The Delaunay triangulation of a point set's ``x, y`` coordinates.

    The output keeps every input point -- its coordinates (a terrain keeps
    its ``z``) and its point data -- with one counter-clockwise ``triangle``
    block covering the convex hull. Every decision is exact; among cocircular
    points the choice is deterministic. A point that coincides in ``x, y``
    with an earlier one is in no triangle.

    The options act in this order: the constraints, then ``alpha``, then the
    refinement of what is left. Points the refinement adds follow the input's,
    with ``z`` and point data interpolated.

    :param points: a mesh (its points; its cells are replaced) or an
        ``(n, 2)``/``(n, 3)`` array.
    :param max_size: refine until no edge is longer than this; 0 does not.
    :param min_angle: refine until no angle is under this many degrees (0 to
        60, beyond about 30 the refinement may not end by itself); 0 does not.
    :param alpha: keep only the triangles whose circumradius is at most this,
        so a cloud gives a footprint with bays and holes, not its hull; 0 keeps
        all.
    :param constraints: recover the mesh's ``line`` cells as edges; they come
        back as a ``line`` block, in pieces where a point lies on them.
    :param max_points: the most points the refinement may add.
    :param return_report: also return ``{"num_triangles", "num_duplicates",
        "num_boundary", "num_trimmed", "num_unused", "num_constraint_edges",
        "num_added", "num_forced", "num_unresolved", "least_angle",
        "longest_edge", "warnings"}``: ``num_forced`` triangles miss the target
        at a small angle of the outline or of the constraints, and
        ``num_unresolved`` for want of points.
    :returns: the triangulated mesh, or ``(mesh, report)``.
    :raises ValueError: on a non-finite coordinate or one outside the exact
        range (a magnitude above 2**128 or below 2**-128), fewer than three
        distinct points, collinear points, an option out of range, a ``line``
        cell that crosses another, or an ``alpha`` that keeps no triangle.
    :raises NotImplementedError: when the compiled C++ core is unavailable.
    """
    res = _core_op("delaunay_2d")(
        _as_mesh(points),
        alpha=float(alpha),
        constraints=bool(constraints),
        min_angle=float(min_angle),
        max_size=float(max_size),
        max_points=int(max_points),
    )
    out = res.pop("mesh")
    return (out, res) if return_report else out


def delaunay_3d(points, *, alpha: float = 0.0, return_report: bool = False):
    """The Delaunay tetrahedra of a point set.

    The output keeps every input point and its data, with one positively
    oriented ``tetra`` block covering the convex hull. Every decision is exact;
    cospherical points (a lattice, for one) are cut by a rule on the coordinates
    alone, so the tetrahedra do not depend on the order of the points and none
    is flat. A point that coincides with an earlier one is in no tetrahedron.

    :param points: a mesh (its points; its cells are replaced) or an ``(n, 3)``
        array.
    :param alpha: keep only the tetrahedra whose circumradius is at most this,
        so a cloud gives a body rather than its hull; 0 keeps all.
    :param return_report: also return ``{"num_tetrahedra", "num_duplicates",
        "num_trimmed", "num_unused", "num_hull_facets", "num_boundary_facets",
        "num_open_edges", "num_non_manifold_edges", "volume", "warnings"}``:
        the boundary counts are those of the tetrahedra kept.
    :returns: the tetrahedral mesh, or ``(mesh, report)``.
    :raises ValueError: on a non-finite coordinate or one outside the exact
        range (a magnitude above 2**128 or below 2**-128), points without three
        coordinates, points that all lie in one plane (:func:`delaunay_2d` is
        for those), or an ``alpha`` that is negative or keeps no tetrahedron.
    :raises NotImplementedError: when the compiled C++ core is unavailable.
    """
    res = _core_op("delaunay_3d")(_as_mesh(points), alpha=float(alpha))
    out = res.pop("mesh")
    return (out, res) if return_report else out
