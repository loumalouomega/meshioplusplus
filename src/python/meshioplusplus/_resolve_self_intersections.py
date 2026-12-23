"""Cut the self-intersections out of a surface and close the gaps. See ``doc/resolve_self_intersections.md``."""

from __future__ import annotations

from ._repair_step import public_step

__all__ = ["resolve_self_intersections"]


def resolve_self_intersections(
    mesh,
    *,
    ring: int = 1,
    max_iterations: int = 10,
    max_hole_edges: int = 100,
    fill_value: float | None = None,
    region_for_new_cells: str | None = None,
    record_parent_ids: bool = False,
    return_report: bool = False,
):
    """Cut the self-intersections out of a surface and close the gaps.

    The faces that pass through each other and the faces round them are removed
    and patched, in rounds, while that lowers the number of intersecting pairs.
    This is no union of bodies: a component that would lose more than half of
    its faces is left alone.

    For heavily intersecting input use :func:`tetrahedralize` with
    ``backend="ftetwild"`` and :func:`extract_surface`, or :func:`wrap`.

    :param mesh: a mesh with surface cells; it is not changed.
    :param ring: rings of faces to remove round the intersecting ones.
    :param max_iterations: rounds at most.
    :param max_hole_edges: the most edges a hole may have to be closed; 0 for
        no limit.
    :param fill_value: the floating-point data of the new cells; NaN when not
        given.
    :param region_for_new_cells: the cell region the new cells join.
    :param record_parent_ids: attach repair:parent_cell and
        repair:source_point.
    :param return_report: also return the report.
    :returns: the mesh, or ``(mesh, report)``: the counts ``num_pairs_before``,
        ``num_pairs_after``, ``num_faces_removed``, ``num_faces_added``,
        ``num_points_added``, ``iterations``, then ``defects_remain``,
        ``examples``, ``skipped`` and ``warnings``.
    :raises ValueError: for an option out of range or a higher-order surface
        cell (``convert_cells(mode="linearize")`` first).
    """
    return public_step(
        "resolve_self_intersections",
        mesh,
        return_report,
        ring=ring,
        max_iterations=max_iterations,
        max_hole_edges=max_hole_edges,
        fill_value=fill_value,
        region_for_new_cells=region_for_new_cells,
        record_parent_ids=record_parent_ids,
    )
