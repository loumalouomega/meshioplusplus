"""Cut a surface apart where it is not manifold. See ``doc/split_non_manifold.md``."""

from __future__ import annotations

from ._repair_step import public_step

__all__ = ["split_non_manifold"]


def split_non_manifold(
    mesh,
    *,
    vertices: bool = True,
    edges: bool = True,
    record_parent_ids: bool = False,
    return_report: bool = False,
):
    """Cut a surface apart where it is not manifold.

    Edges used by more than two faces are cut so that at most two faces share
    each, and points whose faces form several fans get one copy per fan. No
    face is added or removed and nothing moves.

    New points follow the original ones and carry their data.

    :param mesh: a mesh with surface cells; it is not changed.
    :param vertices: split the points whose faces form several fans.
    :param edges: split the edges used by more than two faces.
    :param record_parent_ids: attach repair:parent_cell and
        repair:source_point.
    :param return_report: also return the report.
    :returns: the mesh, or ``(mesh, report)``: the counts
        ``num_non_manifold_edges_before``,
        ``num_non_manifold_vertices_before``, their ``_after``,
        ``num_vertices_split``, ``num_points_added``, ``num_edges_cut``, then
        ``defects_remain``, ``examples``, ``skipped`` and ``warnings``.
    :raises ValueError: for an option out of range or a higher-order surface
        cell (``convert_cells(mode="linearize")`` first).
    """
    return public_step(
        "split_non_manifold",
        mesh,
        return_report,
        vertices=vertices,
        edges=edges,
        record_parent_ids=record_parent_ids,
    )
