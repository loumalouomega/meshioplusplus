"""Whether curved cells are valid everywhere, proved, and mending those that are
not (roadmap 16.1).

:func:`check_curved_jacobian` bounds the Jacobian determinant of every cell of
orders 1 to 4 by its Bernstein coefficients (Johnen, Remacle and Geuzaine 2013)
and splits the cell until the sign is proved. :func:`untangle_curved` moves
nodes by a moving log barrier (Toulorge, Geuzaine, Remacle and Lambrechts 2013)
until every cell passes. See ``doc/untangle_curved.md``.

The C++ core does the work; there is no numpy twin.
"""

from __future__ import annotations

import numpy as np

from ._extrude import _core_module, _count

__all__ = ["check_curved_jacobian", "untangle_curved"]


def check_curved_jacobian(
    mesh,
    *,
    attach: bool = True,
    tighten: bool = False,
    max_parts: int = 4096,
    return_report: bool = False,
):
    """Prove that curved cells are valid everywhere.

    Bound the Jacobian determinant of every cell of orders 1 to 4 by its
    Bernstein coefficients, splitting the cell until its sign is proved, and
    attach the cell data ``curved:bound``, ``curved:sampled``,
    ``curved:scaled`` and ``curved:status``.

    :param mesh: the mesh.
    :param attach: attach the four ``curved:*`` cell data.
    :param tighten: close the gap between the two bounds of valid cells to a
        hundredth, instead of stopping at the proof.
    :param max_parts: parts a cell may be split into before it is left
        undecided.
    :param return_report: also return the report.
    :returns: the mesh, or ``(mesh, report)`` with ``num_checked``,
        ``num_valid``, ``num_invalid``, ``num_undecided``, ``num_skipped``,
        ``worst_cell``, ``min_bound``, ``min_sampled``, ``min_scaled`` and
        ``warnings``.
    :raises ValueError: for a cell naming a missing point or a bad option.
    """
    prefix = "meshio++: check_curved_jacobian: "
    res = _core_module("check_curved_jacobian").check_curved_jacobian(
        mesh,
        attach=bool(attach),
        tighten=bool(tighten),
        max_parts=_count(max_parts, "max_parts", prefix),
    )
    out = res.pop("mesh")
    return (out, res) if return_report else out


def untangle_curved(
    mesh,
    *,
    fix_boundary: bool = True,
    frozen=None,
    move_corners: bool = True,
    target: float = 0.1,
    max_iterations: int = 100,
    rings: int = 1,
    return_report: bool = False,
):
    """Untangle curved cells until they are proved valid.

    Move the nodes on the edges and faces and inside curved cells, then the
    inner corners, by a moving log barrier until every cell's Jacobian
    determinant is proved positive.

    :param mesh: the mesh.
    :param fix_boundary: keep the points on the mesh's boundary.
    :param frozen: more points to keep: one entry per point, nonzero keeps it.
    :param move_corners: move inner corners too, once the other nodes have
        settled.
    :param target: the least Bernstein coefficient to reach, as a part of the
        straight cell's determinant; in [0, 1).
    :param max_iterations: sweeps at most for each of the two rounds.
    :param rings: rings of cells around one short of the target whose nodes
        move.
    :param return_report: also return the report.
    :returns: the mesh, or ``(mesh, report)`` with ``num_checked``,
        ``num_skipped``, ``num_invalid_before``, ``num_invalid_after``,
        ``num_moved``, ``iterations``, ``min_scaled_before``,
        ``min_scaled_after``, ``max_displacement`` and ``warnings``.
    :raises ValueError: for a mesh without a cell it covers, a ``frozen`` mask
        of the wrong length or a bad option.
    """
    prefix = "meshio++: untangle_curved: "
    mask = (
        []
        if frozen is None
        else np.asarray(frozen).ravel().astype(bool).astype(np.uint8).tolist()
    )
    res = _core_module("untangle_curved").untangle_curved(
        mesh,
        fix_boundary=bool(fix_boundary),
        frozen=mask,
        move_corners=bool(move_corners),
        target=float(target),
        max_iterations=_count(max_iterations, "max_iterations", prefix),
        rings=_count(rings, "rings", prefix),
    )
    out = res.pop("mesh")
    return (out, res) if return_report else out
