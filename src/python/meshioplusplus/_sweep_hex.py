"""Fill a sweepable solid with hexahedra and wedges between two caps (roadmap
16.3). See ``doc/sweep_hex.md``.

The C++ core does the work; there is no numpy twin.
"""

from __future__ import annotations

from ._extrude import _core_module, _count

__all__ = ["sweep_hex"]


def sweep_hex(
    mesh,
    *,
    source: str = "source",
    target: str = "target",
    wall: str = "",
    copy_target: bool = False,
    untangle: bool = True,
    record_layers: bool = False,
    max_cells: int = 20000000,
    return_report: bool = False,
):
    """Fill a sweepable solid with hexahedra and wedges.

    Sweep the cells of the source cap to the target cap inside a skin whose
    wall is layers of quads.

    :param mesh: the skin: triangles and quads, with the caps named by ``Cell``
        regions.
    :param source: the cell region of the source cap.
    :param target: the cell region of the target cap; empty when the target is
        open.
    :param wall: the cell region of the wall; empty takes every other surface
        cell.
    :param copy_target: put the source's cells on the target even where its own
        match.
    :param untangle: move the inner points when a cell comes out with a corner
        that is not positive.
    :param record_layers: attach ``sweep_hex:layer`` cell data.
    :param max_cells: refuse more cells than this; 0 or less has no limit.
    :param return_report: also return the report.
    :returns: the mesh, or ``(mesh, report)`` with ``num_layers``,
        ``num_loops``, ``num_hexahedra``, ``num_wedges``, ``num_new_points``,
        ``num_inverted_placed``, ``num_inverted``, ``min_scaled_jacobian``,
        ``target_copied`` and ``warnings``.
    :raises ValueError: for an unknown or empty region, a wall that is not
        layers of quads from rim to rim, or an exceeded budget.
    """
    prefix = "meshio++: sweep_hex: "
    res = _core_module("sweep_hex").sweep_hex(
        mesh,
        source=str(source),
        target=str(target),
        wall=str(wall),
        copy_target=bool(copy_target),
        untangle=bool(untangle),
        record_layers=bool(record_layers),
        max_cells=_count(max_cells, "max_cells", prefix),
    )
    out = res.pop("mesh")
    return (out, res) if return_report else out
