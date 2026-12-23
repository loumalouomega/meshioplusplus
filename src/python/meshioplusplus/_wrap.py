"""A new closed manifold surface round what a surface encloses. See ``doc/wrap.md``."""

from __future__ import annotations

from ._repair_step import public_step

__all__ = ["wrap"]


def wrap(
    mesh,
    *,
    cell_size: float = 0.01,
    offset: float = 0.0,
    relative: bool = True,
    isovalue: float = 0.5,
    project: bool = True,
    max_cells: int = 20000000,
    sharp_edges: bool = False,
    feature_angle: float = 30.0,
    close_gaps: float = 0.0,
    transfer_data: bool = False,
    local: bool = False,
    rings: int = 1,
    max_hole_size: float = 0.1,
    keep_boundaries: list[str] | None = None,
    return_report: bool = False,
):
    """A new closed manifold surface round what a surface encloses.

    For surfaces past mending: soups, overlapping bodies, large holes. The new
    surface follows the winding number of the input, or a distance to it with
    an offset. It has no data and no regions of the input unless ``transfer_data``
    is set. With ``local``, only the places with defects are rebuilt and every
    other cell stays as it is.

    The default ``isovalue`` of 0.5 needs a surface that is wound outward where
    it is closed. With an ``offset`` the winding does not matter.

    :param mesh: a mesh with surface cells; it is not changed.
    :param cell_size: the size of the lattice cells at the input.
    :param offset: everything within this distance of the input counts as
        inside.
    :param relative: cell_size and offset are fractions of the bounding-box
        diagonal.
    :param isovalue: the winding number that counts as inside, between 0 and 1.
    :param project: move the points onto the input where it is near (not with
        an offset).
    :param max_cells: the most lattice cells to make.
    :param sharp_edges: put points on the edges and corners of the input.
    :param feature_angle: the least angle between two faces that makes the edge
        between them sharp, in degrees.
    :param close_gaps: fill the gaps up to this width without making the rest
        thicker; 0 for none; in the units of cell_size.
    :param transfer_data: give the new cells and points the data and the cell
        regions of the nearest input.
    :param local: rebuild only the places with defects and keep every other
        cell.
    :param rings: with local: rings of cells round a defect to rebuild as well.
    :param max_hole_size: with local: the longest bounding-box diagonal of a
        hole to close, in the units of cell_size; 0 for no limit.
    :param keep_boundaries: with local: regions whose holes stay open: side
        regions, cell regions of lines or point regions.
    :param return_report: also return the report.
    :returns: the mesh, or ``(mesh, report)``: the counts ``num_points``,
        ``num_faces``, ``num_components``, ``num_projected``,
        ``num_projection_refused`` and ``num_lattice_cells``, with
        ``sharp_edges`` also ``num_feature_points`` and with ``transfer_data``
        ``num_faces_far``; with ``local`` instead ``num_places``,
        ``num_places_left``, ``num_faces_removed``, ``num_faces_added``,
        ``num_points_added``, ``num_defects_before``, ``num_defects_after`` and
        ``iterations``. Then ``defects_remain``, ``examples``, ``skipped`` and
        ``warnings``.
    :raises ValueError: for an option out of range or a higher-order surface
        cell (``convert_cells(mode="linearize")`` first).
    """
    return public_step(
        "wrap",
        mesh,
        return_report,
        cell_size=cell_size,
        offset=offset,
        relative=relative,
        isovalue=isovalue,
        project=project,
        max_cells=max_cells,
        sharp_edges=sharp_edges,
        feature_angle=feature_angle,
        close_gaps=close_gaps,
        transfer_data=transfer_data,
        local=local,
        rings=rings,
        max_hole_size=max_hole_size,
        keep_boundaries=keep_boundaries,
    )
