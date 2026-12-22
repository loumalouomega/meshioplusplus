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
    return_report: bool = False,
):
    """A new closed manifold surface round what a surface encloses.

    For surfaces past mending: soups, overlapping bodies, large holes. The new
    surface follows the winding number of the input, or a distance to it with
    an offset. It has no data and no regions of the input; interpolate brings
    data over.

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
    :param return_report: also return the report.
    :returns: the mesh, or ``(mesh, report)``: the counts ``num_points``,
        ``num_faces``, ``num_components``, ``num_projected``,
        ``num_projection_refused``, ``num_lattice_cells``, then
        ``defects_remain``, ``examples``, ``skipped`` and ``warnings``.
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
    )
