"""Remove the needles and caps of a triangle surface. See ``doc/remove_degenerate_faces.md``."""

from __future__ import annotations

from ._repair_step import public_step

__all__ = ["remove_degenerate_faces"]


def remove_degenerate_faces(
    mesh,
    *,
    needle_ratio: float = 0.01,
    cap_angle: float = 177.0,
    max_iterations: int = 10,
    preserve_boundary: bool = True,
    preserve_features: bool = True,
    feature_angle: float = 30.0,
    record_parent_ids: bool = False,
    return_report: bool = False,
):
    """Remove the needles and caps of a triangle surface.

    Needles are collapsed and caps are flipped or cut away, where that keeps
    the surface manifold and turns no face over.

    Quads and polygons are left alone and reported as skipped.

    :param mesh: a mesh with surface cells; it is not changed.
    :param needle_ratio: a triangle whose shortest edge is below this fraction
        of its longest is a needle.
    :param cap_angle: a triangle with an angle of at least this, in degrees, is
        a cap.
    :param max_iterations: rounds at most.
    :param preserve_boundary: keep the boundary where it is.
    :param preserve_features: keep the edges where the faces meet at more than
        feature_angle.
    :param feature_angle: the angle of a feature edge, in degrees.
    :param record_parent_ids: attach repair:parent_cell and
        repair:source_point.
    :param return_report: also return the report.
    :returns: the mesh, or ``(mesh, report)``: the counts
        ``num_needles_before``, ``num_caps_before``, ``num_needles_after``,
        ``num_caps_after``, ``num_edges_collapsed``, ``num_edges_flipped``,
        ``num_faces_removed``, ``num_points_removed``, ``iterations``, then
        ``defects_remain``, ``examples``, ``skipped`` and ``warnings``.
    :raises ValueError: for an option out of range or a higher-order surface
        cell (``convert_cells(mode="linearize")`` first).
    """
    return public_step(
        "remove_degenerate_faces",
        mesh,
        return_report,
        needle_ratio=needle_ratio,
        cap_angle=cap_angle,
        max_iterations=max_iterations,
        preserve_boundary=preserve_boundary,
        preserve_features=preserve_features,
        feature_angle=feature_angle,
        record_parent_ids=record_parent_ids,
    )
