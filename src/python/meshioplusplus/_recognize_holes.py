"""The holes of a fitted skin and the grids and bolt circles they make (roadmap
17.5). C++-core only (see ``doc/recognize_holes.md``)."""

from __future__ import annotations

__all__ = ["recognize_holes"]


def recognize_holes(
    skin,
    solid=None,
    *,
    tolerance: float = 0.0,
    angle_tolerance: float = 1.0,
    units: str = "",
    return_report: bool = False,
):
    """Read the drilled holes off a ``fit_primitives`` skin: each cylinder with
    its material outside becomes a ``through``, ``blind`` or ``counterbore``
    hole with its dimensions, or an ``unclassified`` one with the reason, and
    holes alike on one plane are searched for rectangular grids, rows and
    equally spaced circles.

    ``solid`` is the ``fit_cad`` result of ``skin``, which says which patches
    became faces (and, after ``face_support``, which of them the scan
    supports); the native backend's result carries the fit itself and may be
    given alone. ``tolerance`` is a distance in the mesh's units (0: three times
    the largest ``fit:patch_tolerance``), ``angle_tolerance`` is in degrees, and
    ``units`` is copied to the report.

    :returns: the skin with ``hole:id``, ``hole:kind`` (0 unclassified, 1
        through, 2 blind, 3 counterbore) and ``hole:pattern`` cell data; with
        ``return_report`` ``(mesh, report)``: ``holes`` (each ``kind``,
        ``reason``, ``through``, ``axis``, ``centre``, ``diameter``, ``depth``,
        ``steps``, ``residual``, ``support``, ``pattern``, ``patches``,
        ``faces``), ``patterns`` (each ``model``: ``"grid"``, ``"circle"`` or,
        when both explain the same holes, ``"ambiguous"``; ``axis``,
        ``diameter``, ``depth``, ``residual``, ``members``, ``missing``,
        ``outliers``, ``grid``, ``circle``), ``num_classified``,
        ``num_bosses``, ``tolerance`` and ``units``.
    :raises ValueError: on a mesh without ``segment:patch`` or the
        ``fit:patch_*`` table, or a tolerance out of range.
    :raises NotImplementedError: when the compiled C++ core is unavailable.
    """
    from ._hull import _core_op

    res = _core_op("recognize_holes")(
        skin, solid, float(tolerance), float(angle_tolerance), str(units)
    )
    out = res.pop("mesh")
    return (out, res) if return_report else out
