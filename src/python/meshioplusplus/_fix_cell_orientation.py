"""Turn the mirrored volume cells of a mesh right side out. See ``doc/fix_cell_orientation.md``."""

from __future__ import annotations

from ._repair_step import public_step

__all__ = ["fix_cell_orientation"]


def fix_cell_orientation(
    mesh,
    *,
    types: list[str] | None = None,
    return_report: bool = False,
):
    """Turn the mirrored volume cells of a mesh right side out.

    A volume cell whose corners are all inside out is renumbered. A cell with
    corners of both signs is tangled: it is left alone and counted, for
    untangle.

    Points stay where they are and cells keep their place and data.

    :param mesh: a mesh with volume cells; it is not changed.
    :param types: the cell types to look at; all when not given.
    :param return_report: also return the report.
    :returns: the mesh, or ``(mesh, report)``: the counts
        ``num_cells_checked``, ``num_mirrored_before``, ``num_mirrored_after``,
        ``num_flipped``, ``num_tangled``, ``num_flat``, then
        ``defects_remain``, ``examples``, ``skipped`` and ``warnings``.
    :raises ValueError: for an option out of range.
    """
    return public_step(
        "fix_cell_orientation",
        mesh,
        return_report,
        types=types,
    )
