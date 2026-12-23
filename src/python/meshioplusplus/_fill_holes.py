"""Close the holes of a surface with patches. See ``doc/fill_holes.md``."""

from __future__ import annotations

from ._repair_step import public_step

__all__ = ["fill_holes"]


def fill_holes(
    mesh,
    *,
    max_hole_edges: int = 100,
    max_hole_size: float = 0.1,
    relative: bool = True,
    fill_style: str = "curved",
    refine: bool = True,
    density: float = 2**0.5,
    keep_boundaries: list[str] | None = None,
    fill_value: float | None = None,
    region_for_new_cells: str | None = None,
    record_parent_ids: bool = False,
    return_report: bool = False,
):
    """Close the holes of a surface with patches.

    Each hole is closed by the triangulation of its rim that bends least,
    refined to the density of the rim and faired, after Liepa (2003).

    The patches are a new triangle block whose cells have ``repair:created`` 1.
    Integer cell data comes from the face across the longest shared edge,
    floating-point cell data is ``fill_value``, and the data of new points is
    interpolated.

    :param mesh: a mesh with surface cells; it is not changed.
    :param max_hole_edges: the most edges a hole may have to be closed; 0 for
        no limit.
    :param max_hole_size: the longest bounding-box diagonal of a hole to close;
        0 for no limit.
    :param relative: max_hole_size is a fraction of the mesh's bounding-box
        diagonal.
    :param fill_style: how a hole is filled: fan, flat or curved.
    :param refine: refine the patch to the density of the rim.
    :param density: the higher, the finer the patch.
    :param keep_boundaries: regions whose holes stay open: side regions, cell
        regions of lines or point regions.
    :param fill_value: the floating-point data of the new cells; NaN when not
        given.
    :param region_for_new_cells: the cell region the new cells join.
    :param record_parent_ids: attach repair:parent_cell and
        repair:source_point.
    :param return_report: also return the report.
    :returns: the mesh, or ``(mesh, report)``: the counts ``num_holes``,
        ``num_holes_filled``, ``num_holes_skipped``, ``num_faces_added``,
        ``num_points_added``, ``num_boundary_edges_before``,
        ``num_boundary_edges_after``, then ``defects_remain``, ``examples``,
        ``skipped`` and ``warnings``.
    :raises ValueError: for an option out of range or a higher-order surface
        cell (``convert_cells(mode="linearize")`` first).
    """
    return public_step(
        "fill_holes",
        mesh,
        return_report,
        max_hole_edges=max_hole_edges,
        max_hole_size=max_hole_size,
        relative=relative,
        fill_style=fill_style,
        refine=refine,
        density=density,
        keep_boundaries=keep_boundaries,
        fill_value=fill_value,
        region_for_new_cells=region_for_new_cells,
        record_parent_ids=record_parent_ids,
    )
