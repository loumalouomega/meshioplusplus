"""Join the boundary edges of a surface that lie on each other. See ``doc/stitch.md``."""

from __future__ import annotations

from ._repair_step import public_step

__all__ = ["stitch"]


def stitch(
    mesh,
    *,
    tolerance: float = 1e-06,
    relative: bool = True,
    t_junctions: bool = True,
    only_within_component: bool = False,
    record_parent_ids: bool = False,
    return_report: bool = False,
):
    """Join the boundary edges of a surface that lie on each other.

    Boundary edges that run opposite ways between the same places within the
    tolerance are joined, the lower point staying, and edges are cut where a
    boundary point lies on them (T-junctions).

    A pair is refused when joining it would give an edge a third face or join
    two points of one face.

    :param mesh: a mesh with surface cells; it is not changed.
    :param tolerance: how far apart two points may be to be joined.
    :param relative: tolerance is a fraction of the bounding-box diagonal.
    :param t_junctions: cut edges where a boundary point lies on them.
    :param only_within_component: join only edges of one connected component.
    :param record_parent_ids: attach repair:parent_cell and
        repair:source_point.
    :param return_report: also return the report.
    :returns: the mesh, or ``(mesh, report)``: the counts
        ``num_boundary_edges_before``, ``num_boundary_edges_after``,
        ``num_edges_stitched``, ``num_points_merged``,
        ``num_t_junctions_split``, ``num_pairs_refused``,
        ``num_same_direction``, ``rounds``, then ``defects_remain``,
        ``examples``, ``skipped`` and ``warnings``.
    :raises ValueError: for an option out of range or a higher-order surface
        cell (``convert_cells(mode="linearize")`` first).
    """
    return public_step(
        "stitch",
        mesh,
        return_report,
        tolerance=tolerance,
        relative=relative,
        t_junctions=t_junctions,
        only_within_component=only_within_component,
        record_parent_ids=record_parent_ids,
    )
