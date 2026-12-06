"""``merge_partitions``: the pieces of a decomposition put back together
(roadmap 10.4).

Each piece's halo is dropped (``partition:ghost > 0``, or ``vtkGhostType``'s
``DUPLICATECELL`` bit when there is no ``partition:ghost``) and the owned cells
are merged by ``global:node_id``/``global:cell_id``, or, on pieces without them,
by ``partition:original_point_id``/``partition:original_cell_id`` (0-based, as
``partition(..., record_ids=True)`` writes them). The C++ core does the work
(``operations/merge_partitions.hpp``); the numpy twin below runs when it is
absent, through the same merge as the Nemesis reader
(``_merge_by_global_id.py``).
"""

from __future__ import annotations

import numpy as np

from ._fallback import core_op_declined
from ._mesh import Mesh

_GHOST = "partition:ghost"
_OWNER = "partition:owner"
_PART = "partition:part"
_ORIG_POINT = "partition:original_point_id"
_ORIG_CELL = "partition:original_cell_id"
_VTK_GHOST = "vtkGhostType"
_PER_PIECE = (_GHOST, _OWNER, _PART, _ORIG_POINT, _ORIG_CELL, _VTK_GHOST)


def merge_partitions(pieces, *, drop_ghosts: bool = True, return_report: bool = False):
    """Merge the pieces of a decomposition into one mesh.

    Parameters
    ----------
    pieces :
        the pieces in piece order: what :func:`partition` returns (ghosted or
        not), the pieces of a ``.pvtu`` read one by one, or the members of a
        decomposed file.
    drop_ghosts :
        drop each piece's halo cells first (default). Off, a cell two pieces
        hold is kept once, from the first piece that has it.
    return_report :
        also return ``{"num_pieces", "num_ghost_cells"}``.

    Returns
    -------
    Mesh
        Points in ascending global id (the original order for a partition with
        ``record_ids=True``), each cell type's cells in ascending global cell
        id, ``partition:part`` naming the piece each cell came from; the
        per-piece arrays (``partition:ghost``, ``partition:owner``,
        ``partition:original_*``, ``vtkGhostType``) are not carried.
    """
    pieces = list(pieces)
    if not pieces:
        raise ValueError("merge_partitions: need at least one piece")
    for p, piece in enumerate(pieces):
        if not isinstance(piece, Mesh):
            raise TypeError(f"merge_partitions: piece {p} is not a Mesh")
    try:
        from . import _core

        res = _core.merge_partitions(pieces, bool(drop_ghosts))
        mesh = res["mesh"]
        report = {
            "num_pieces": int(res["num_pieces"]),
            "num_ghost_cells": int(res["num_ghost_cells"]),
        }
    except Exception as exc:
        if not core_op_declined(exc, "merge_partitions"):
            raise
        mesh, report = _merge_partitions_py(pieces, drop_ghosts)
    return (mesh, report) if return_report else mesh


def _owned_rows(piece, drop_ghosts):
    """Per block, the rows a piece owns, and the number of halo rows."""
    nblocks = len(piece.cells)
    sizes = [len(cb.data) for cb in piece.cells]

    def aligned(name):
        blocks = piece.cell_data.get(name)
        return (
            blocks is not None
            and len(blocks) == nblocks
            and all(len(np.asarray(b)) == n for b, n in zip(blocks, sizes))
        )

    if drop_ghosts and aligned(_GHOST):
        masks = [np.asarray(b) == 0 for b in piece.cell_data[_GHOST]]
    elif drop_ghosts and aligned(_VTK_GHOST):
        masks = [
            (np.asarray(b).astype(np.int64) & 1) == 0
            for b in piece.cell_data[_VTK_GHOST]
        ]
    else:
        masks = [np.ones(n, dtype=bool) for n in sizes]
    kept = [np.nonzero(m)[0].astype(np.int64) for m in masks]
    return kept, int(sum(n - len(k) for n, k in zip(sizes, kept)))


def _uses_original_cells(piece):
    """Whether a piece falls back on ``partition:original_cell_id``."""
    orig = piece.cell_data.get(_ORIG_CELL)
    return (
        "global:cell_id" not in piece.cell_data
        and orig is not None
        and len(orig) == len(piece.cells)
        and all(len(np.asarray(a)) == len(cb.data) for a, cb in zip(orig, piece.cells))
    )


def _cell_bases(pieces):
    """The block bases that make the block-local ``partition:original_cell_id``
    global: block ``b`` of the source held the largest id any piece holds in it,
    plus one. The pieces that fall back on them need one block structure."""
    first, sizes = None, []
    for piece in pieces:
        if not _uses_original_cells(piece):
            continue
        types = [cb.type for cb in piece.cells]
        if first is None:
            first, sizes = types, [0] * len(types)
        elif types != first:
            raise ValueError(
                "merge_partitions: the pieces' partition:original_cell_id are local to "
                "their cell blocks, so the pieces need one block structure (the one "
                "partition gives them); give them global:cell_id instead"
            )
        for b, ids in enumerate(piece.cell_data[_ORIG_CELL]):
            ids = np.asarray(ids, dtype=np.int64)
            if len(ids):
                sizes[b] = max(sizes[b], int(ids.max()) + 1)
    return (
        np.concatenate([[0], np.cumsum(sizes)[:-1]]).astype(np.int64) if sizes else []
    )


def _prepare(piece, drop_ghosts, cell_bases):
    from ._crop import _subset_py

    kept, ghosts = _owned_rows(piece, drop_ghosts)
    base = _subset_py(piece, kept, False)[0] if ghosts else piece
    point_data = {k: v for k, v in base.point_data.items() if k not in _PER_PIECE}
    cell_data = {k: v for k, v in base.cell_data.items() if k not in _PER_PIECE}
    orig_point = base.point_data.get(_ORIG_POINT)
    if "global:node_id" not in point_data and orig_point is not None:
        if len(orig_point) == len(base.points):
            point_data["global:node_id"] = np.asarray(orig_point, dtype=np.int64) + 1
    if _uses_original_cells(base):
        cell_data["global:cell_id"] = [
            np.asarray(a, dtype=np.int64) + 1 + cell_bases[b]
            for b, a in enumerate(base.cell_data[_ORIG_CELL])
        ]
    out = Mesh(
        base.points,
        [(cb.type, cb.data) for cb in base.cells],
        point_data=point_data,
        cell_data=cell_data,
        field_data=dict(base.field_data),
    )
    out.regions = list(getattr(base, "regions", []) or [])
    return out, ghosts


def _merge_partitions_py(pieces, drop_ghosts):
    from ._merge_by_global_id import merge_by_global_id

    cell_bases = _cell_bases(pieces)
    prepared, ghosts = [], 0
    for piece in pieces:
        mesh, n = _prepare(piece, drop_ghosts, cell_bases)
        prepared.append(mesh)
        ghosts += n
    mesh = merge_by_global_id(prepared, "merge_partitions")
    return mesh, {"num_pieces": len(pieces), "num_ghost_cells": ghosts}
