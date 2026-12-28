"""Discrete exterior calculus on triangles and tetrahedra (roadmap 15.12).

``dec_operators(mesh)`` returns the incidence matrices ``d0``, ``d1``, ``d2`` and
the diagonal Hodge stars; ``helmholtz_hodge(mesh, "u")`` splits a vector field
into a gradient, a curl and a harmonic part with them. See
``doc/dec_operators.md``.

**C++-core only, with no numpy fallback** (the ``mesh_operator`` precedent).
"""

from __future__ import annotations

__all__ = ["dec_operators", "helmholtz_hodge", "DEC_STARS"]

#: The Hodge stars ``star`` accepts.
DEC_STARS = ("cotan", "circumcentric", "barycentric")


def dec_operators(mesh, *, star: str = "cotan", positive: bool = False, sparse=None):
    """The exterior derivatives and Hodge stars of a mesh.

    :param mesh: ``triangle`` cells, or ``tetra`` cells (never modified).
    :param star: ``"cotan"`` (``d0^T *1 d0`` is ``mesh_operator``'s Laplacian),
        ``"circumcentric"`` (dual volumes between circumcentres) or
        ``"barycentric"`` (between barycentres, always positive).
    :param positive: raise every star entry to at least a thousandth of the
        barycentric one, which is always positive.
    :param sparse: how the matrices come back, as in ``mesh_operator``.
    :returns: ``{"dim", "edges", "faces", "d0", "d1", "d2", "star0", "star1",
        "star2", "star3", "num_clamped", "num_degenerate"}``. ``edges`` is
        ``(E, 2)``, lower point first, and ``faces`` ``(F, 3)``, each in its own
        orientation; ``d0`` is edges x points, ``d1`` faces x edges, ``d2``
        tetrahedra x faces (no rows on triangles); ``star<k>`` is the diagonal
        for ``k``-forms.
    :raises ValueError: on another cell type, no cell, or every cell degenerate.
    :raises NotImplementedError: when the compiled C++ core is unavailable.
    """
    from ._hull import _core_op
    from ._mesh_operator import _as_matrix

    res = _core_op("dec_operators")(mesh, str(star), bool(positive))
    for key in ("d0", "d1", "d2"):
        res[key] = _as_matrix(res[key], sparse)
    return res


def helmholtz_hodge(
    mesh,
    array: str,
    *,
    location: str = "point",
    star: str = "cotan",
    tolerance: float = 1e-13,
    overwrite: bool = False,
    return_report: bool = False,
):
    """Split a vector field into a gradient, a curl and a harmonic part.

    The parts are orthogonal in the inner product of the 1-form Hodge star, so
    their energies add up to the field's. The harmonic part, with neither
    divergence nor curl, is zero unless the mesh has holes or handles.

    :param array: a 2- or 3-component vector array, or with
        ``location="field"`` one value per edge of ``dec_operators``.
    :param location: ``"point"``, ``"cell"`` or ``"field"``.
    :param star: the Hodge star, as in ``dec_operators``; entries that are not
        positive are raised, as with its ``positive``.
    :param tolerance: the relative residual iterative solves stop at.
    :param overwrite: allow replacing existing output arrays.
    :param return_report: also return ``{"energy", "energy_exact",
        "energy_coexact", "energy_harmonic", "num_edges", "num_clamped"}``.
    :returns: the mesh, or ``(mesh, report)``, with for a field ``u``
        ``cell_data`` ``u:exact``, ``u:coexact``, ``u:harmonic``, ``u:curl`` and,
        on triangles, ``u:stream``; ``point_data`` ``u:potential`` and
        ``u:divergence``; and ``field_data`` ``u:exact``, ``u:coexact`` and
        ``u:harmonic``, one value per edge.
    :raises ValueError: on another cell type, a missing or misshapen array, or
        an output that exists.
    :raises NotImplementedError: when the compiled C++ core is unavailable.
    """
    from ._hull import _core_op

    res = _core_op("helmholtz_hodge")(
        mesh, str(array), str(location), str(star), float(tolerance), bool(overwrite)
    )
    out = res.pop("mesh")
    return (out, res) if return_report else out
