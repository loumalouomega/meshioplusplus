"""Mend the connectivity of a quadrilateral surface by local moves (roadmap
16.4.1). See ``doc/clean_quads.md``.

The C++ core does the work; there is no numpy twin.
"""

from __future__ import annotations

from ._extrude import _core_module, _count

__all__ = ["clean_quads"]


def clean_quads(
    mesh,
    *,
    doublets: bool = True,
    flat_corners: bool = True,
    valence: bool = True,
    feature_angle: float = 30.0,
    flat_corner_angle: float = 165.0,
    min_quality: float = 0.2,
    max_iterations: int = 20,
    return_report: bool = False,
):
    """Mend the connectivity of a quad surface.

    Remove doublets and flat boundary corners and lower the irregular points of
    a quad surface by local moves, with creases, borders and regions held.

    :param mesh: the mesh.
    :param doublets: merge pairs of quads that share two edges.
    :param flat_corners: fold away quads with a flat boundary corner.
    :param valence: collapse, open and swap to lower the valence defect.
    :param feature_angle: the dihedral angle, in degrees, above which an edge
        is a crease.
    :param flat_corner_angle: a boundary corner of at least this many degrees
        is flat.
    :param min_quality: the least corner scaled Jacobian a move may leave, or
        the worst there before; in [0, 1).
    :param max_iterations: passes at most.
    :param return_report: also return the report.
    :returns: the mesh, or ``(mesh, report)`` with ``num_doublets``,
        ``num_flat_corners``, ``num_collapsed``, ``num_opened``,
        ``num_swapped``, ``num_doublets_left``, ``num_irregular_before``,
        ``num_irregular_after``, ``defect_before``, ``defect_after``,
        ``iterations``, ``min_quality_before``, ``min_quality_after`` and
        ``warnings``.
    :raises ValueError: for a mesh without quads or a bad option.
    """
    prefix = "meshio++: clean_quads: "
    res = _core_module("clean_quads").clean_quads(
        mesh,
        doublets=bool(doublets),
        flat_corners=bool(flat_corners),
        valence=bool(valence),
        feature_angle=float(feature_angle),
        flat_corner_angle=float(flat_corner_angle),
        min_quality=float(min_quality),
        max_iterations=_count(max_iterations, "max_iterations", prefix),
    )
    out = res.pop("mesh")
    return (out, res) if return_report else out
