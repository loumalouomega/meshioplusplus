"""The critical points and separatrices of a vector field (roadmap 15.9).

``vector_field_topology(mesh, "v")`` finds where a velocity vanishes, says what
the flow does there and traces the lines that separate its regions. See
``doc/vector_field_topology.md``.

**C++-core only, with no numpy fallback** (the ``critical_points`` precedent).
"""

from __future__ import annotations

__all__ = ["vector_field_topology", "VECTOR_FIELD_POINT_TYPES"]

#: What each value of ``point_data["vf:type"]`` means.
VECTOR_FIELD_POINT_TYPES = (
    "attracting_node",
    "repelling_node",
    "attracting_focus",
    "repelling_focus",
    "saddle",
    "center",
    "degenerate",
)


def vector_field_topology(
    mesh,
    array: str,
    *,
    separatrices: bool = True,
    tolerance: float = 1e-10,
    max_iterations: int = 50,
    merge_tolerance: float = 1e-6,
    center_tolerance: float = 0.01,
    offset: float = 1e-3,
    max_length: float = 2.0,
    max_steps: int = 0,
    return_report: bool = False,
):
    """The topological skeleton of a point vector field.

    Every zero is found once, also on a shared facet, edge or point, and
    classified by the eigenvalues of the field's Jacobian. From each saddle the
    separatrices are traced along the real eigenvectors that stand alone on
    their side, with the flow and against it.

    :param array: the 2- or 3-component ``point_data`` field; on 2-D cells its
        part in the cells' plane.
    :param separatrices: trace the lines.
    :param tolerance: the residual Newton stops at, relative to the greatest
        vector.
    :param max_iterations: Newton steps at most.
    :param merge_tolerance: zeroes closer than this share of the mesh's diagonal
        are one.
    :param center_tolerance: a complex pair is a center when its real part is at
        most this share of its modulus.
    :param offset: where a line starts off its saddle, as a share of the diagonal.
    :param max_length: the longest a line may be, in diagonals.
    :param max_steps: the step limit of a line; 0 is 20000.
    :param return_report: also return the count of each kind of point,
        ``num_separatrices``, ``num_connected`` (lines that end in another
        critical point) and ``num_skipped`` (cells that cannot be searched).
    :returns: a mesh of ``vertex`` and ``line`` cells, or ``(mesh, report)``.
        ``point_data``: ``vf:type`` (an index into
        ``VECTOR_FIELD_POINT_TYPES``, -1 along the lines),
        ``vf:eigenvalues_real``, ``vf:eigenvalues_imag`` and ``vf:cell``;
        ``cell_data``: ``vf:saddle_id``, ``vf:end_id`` and ``vf:direction``.
    :raises ValueError: on a missing or misshapen array, a value that is not
        finite, a mesh without 2-D or 3-D cells, or an option out of range.
    :raises NotImplementedError: when the compiled C++ core is unavailable.
    """
    from ._hull import _core_op

    res = _core_op("vector_field_topology")(
        mesh,
        str(array),
        float(tolerance),
        int(max_iterations),
        float(merge_tolerance),
        float(center_tolerance),
        float(offset),
        float(max_length),
        int(max_steps),
        bool(separatrices),
    )
    out = res.pop("mesh")
    return (out, res) if return_report else out
