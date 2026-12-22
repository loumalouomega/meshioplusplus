"""The intrinsic Delaunay triangulation of a surface, and the Laplacian over it
(roadmap 17.1).

``intrinsic_delaunay(surface)`` flips edges in the metric of their lengths alone
(Bobenko and Springborn 2007), so every interior edge gets a non-negative
cotangent weight while no point moves. ``mesh_operator``, ``geodesic_distance``,
``laplacian_eigenmodes`` and ``spectral_descriptors`` take the same thing as
``intrinsic_delaunay=True``. See ``doc/intrinsic_delaunay.md``.

**C++-core only, with no numpy fallback** (the ``mesh_operator`` precedent).
"""

from __future__ import annotations

import numpy as np

__all__ = ["intrinsic_delaunay", "save_npz"]


def intrinsic_delaunay(
    mesh, *, max_flips: int = 0, sparse=None, return_report: bool = False
):
    """The cotangent Laplacian and lumped mass over the intrinsic Delaunay
    triangulation of a triangle surface.

    An edge opposite two wide angles (a needle or a cap) has a negative weight
    in the ordinary cotangent Laplacian. Here such an edge is replaced by the
    other diagonal of its two triangles, unfolded into a plane, until none is
    left. The points, the surface and its area stay as they are.

    :param mesh: a surface: its ``triangle`` blocks (never modified). A volume
        cell, a quad, a polygon or a higher-order cell is refused naming the
        operation that makes triangles.
    :param max_flips: the flip cap; 0 picks a large one. The flips end by
        themselves.
    :param sparse: how the matrices come back, as in ``mesh_operator``:
        ``scipy.sparse.csr_matrix``, or ``(indptr, indices, values, shape)``.
    :param return_report: also return ``{"num_flips", "num_interior_edges",
        "num_boundary_edges", "num_fixed_edges", "num_negative_before",
        "num_negative_after", "min_cotan_weight_before",
        "min_cotan_weight_after", "num_degenerate", "converged", "warnings",
        "triangles", "edge_lengths"}``. ``triangles`` is ``(T, 3)`` point ids and
        ``edge_lengths`` ``(T, 3)``, the length opposite each corner; they are
        not a mesh to draw, since a flipped edge runs across the input triangles.
    :returns: ``(laplacian, mass)``, or ``(laplacian, mass, report)``.
    :raises ValueError: on an out-of-scope cell, no triangle, every triangle
        degenerate, or a negative ``max_flips``.
    :raises NotImplementedError: when the compiled C++ core is unavailable.
    """
    from ._hull import _core_op
    from ._mesh_operator import _as_matrix

    report = _core_op("intrinsic_delaunay")(mesh, int(max_flips))
    laplacian = _as_matrix(report.pop("laplacian"), sparse)
    mass = _as_matrix(report.pop("mass"), sparse)
    for message in report["warnings"]:
        from ._common import warn

        warn(message)
    return (laplacian, mass, report) if return_report else (laplacian, mass)


def save_npz(path, laplacian, mass, report):
    """Write the matrices and the triangulation, taking the two arrays out of
    ``report``."""
    parts = {}
    for name, matrix in (("laplacian", laplacian), ("mass", mass)):
        for key, value in zip(("indptr", "indices", "values", "shape"), matrix):
            parts[f"{name}_{key}"] = np.asarray(value)
    np.savez(
        path,
        triangles=report.pop("triangles"),
        edge_lengths=report.pop("edge_lengths"),
        **parts,
    )
