"""Repair a surface in rounds of steps, with a diagnosis before and after. See ``doc/repair.md``."""

from __future__ import annotations

from ._repair_step import public_step

__all__ = ["repair_ladder"]


def repair_ladder(
    mesh,
    *,
    steps: list[str] | None = None,
    max_rounds: int = 3,
    weld_tolerance: float = 1e-09,
    relative: bool = True,
    check_intersections: bool = True,
    resolve_self_intersections: bool = False,
    remove_islands: bool = False,
    stitch_tolerance: float = 1e-06,
    max_hole_edges: int = 100,
    max_hole_size: float = 0.1,
    fill_style: str = "curved",
    keep_boundaries: list[str] | None = None,
    needle_ratio: float = 0.01,
    cap_angle: float = 177.0,
    feature_angle: float = 30.0,
    ring: int = 1,
    min_island_diagonal: float = 0.01,
    fill_value: float | None = None,
    region_for_new_cells: str | None = None,
    record_parent_ids: bool = False,
    fallback: str = "none",
    fallback_cell_size: float = 0.01,
    fallback_sharp_edges: bool = False,
    return_report: bool = False,
):
    """Repair a surface in rounds of steps, with a diagnosis before and after.

    The steps repeat while diagnose counts fewer defects and at most max_rounds
    times; a round that makes things worse is taken back. With a fallback, what
    the rounds leave is wrapped, and that is kept when it has fewer defects.

    The default steps are ``clean``, ``split_non_manifold``, ``orient``,
    ``stitch``, ``fill_holes``, ``orient_outward``, ``remove_degenerate_faces``
    and ``remove_orphans``.

    :param mesh: a mesh with surface cells; it is not changed.
    :param steps: the steps of a round, in order: clean, split_non_manifold,
        orient, stitch, fill_holes, orient_outward, remove_degenerate_faces,
        resolve_self_intersections, remove_islands, remove_orphans; the default
        ones when not given.
    :param max_rounds: rounds at most.
    :param weld_tolerance: the distance within which points are joined.
    :param relative: weld_tolerance is a fraction of the bounding-box diagonal.
    :param check_intersections: count self-intersections in the diagnoses.
    :param resolve_self_intersections: add that step to the default ones.
    :param remove_islands: add that step to the default ones.
    :param stitch_tolerance: stitch's tolerance, as a fraction of the bounding-
        box diagonal.
    :param max_hole_edges: the most edges a hole may have to be closed; 0 for
        no limit.
    :param max_hole_size: the largest hole to close, as a fraction of the
        mesh's bounding-box diagonal; 0 for no limit.
    :param fill_style: how a hole is filled: fan, flat or curved.
    :param keep_boundaries: regions whose holes stay open: side regions, cell
        regions of lines or point regions.
    :param needle_ratio: a triangle whose shortest edge is below this fraction
        of its longest is a needle.
    :param cap_angle: a triangle with an angle of at least this, in degrees, is
        a cap.
    :param feature_angle: the angle of an edge that remove_degenerate_faces
        keeps, in degrees.
    :param ring: rings of faces that resolve_self_intersections removes.
    :param min_island_diagonal: remove_islands drops the components below this
        fraction of the mesh's bounding-box diagonal.
    :param fill_value: the floating-point data of the new cells; NaN when not
        given.
    :param region_for_new_cells: the cell region the new cells join.
    :param record_parent_ids: attach repair:parent_cell and
        repair:source_point.
    :param fallback: what to do when the rounds leave defects: none, local
        (wrap the places that have some) or full (wrap the whole surface).
    :param fallback_cell_size: the lattice cells of the fallback, as a fraction
        of the bounding-box diagonal.
    :param fallback_sharp_edges: put points on the edges and corners of the
        input in the fallback.
    :param return_report: also return the report.
    :returns: the mesh, or ``(mesh, report)``: ``before`` and ``after`` as
        :func:`diagnose` reports them, ``steps`` (each ``round``, ``step`` and
        ``report``), ``rounds`` and ``fully_repaired``.
    :raises ValueError: for an option out of range or a higher-order surface
        cell (``convert_cells(mode="linearize")`` first).
    """
    return public_step(
        "repair_ladder",
        mesh,
        return_report,
        steps=steps,
        max_rounds=max_rounds,
        weld_tolerance=weld_tolerance,
        relative=relative,
        check_intersections=check_intersections,
        resolve_self_intersections=resolve_self_intersections,
        remove_islands=remove_islands,
        stitch_tolerance=stitch_tolerance,
        max_hole_edges=max_hole_edges,
        max_hole_size=max_hole_size,
        fill_style=fill_style,
        keep_boundaries=keep_boundaries,
        needle_ratio=needle_ratio,
        cap_angle=cap_angle,
        feature_angle=feature_angle,
        ring=ring,
        min_island_diagonal=min_island_diagonal,
        fill_value=fill_value,
        region_for_new_cells=region_for_new_cells,
        record_parent_ids=record_parent_ids,
        fallback=fallback,
        fallback_cell_size=fallback_cell_size,
        fallback_sharp_edges=fallback_sharp_edges,
    )
