"""An anisotropic size field from a field's recovered Hessian (roadmap 15.10.2).

``error_metric(mesh, "u", target_vertices)`` is the metric that spends a given
number of vertices where the interpolation error of ``u`` is, ready for
``adapt``. See ``doc/error_metric.md``.

**C++-core only, with no numpy fallback** (the ``prepare_metric`` precedent).
"""

from __future__ import annotations

__all__ = ["error_metric"]


def error_metric(
    mesh,
    array: str,
    target_vertices: float,
    *,
    norm: float = 2.0,
    hmin: float = 0.0,
    hmax: float = 0.0,
    gradation: float = 0.0,
    output: str = "metric",
    overwrite: bool = False,
    return_report: bool = False,
):
    """The L^p-optimal metric of a point field (Loseille and Alauzet 2011).

    The Hessian of ``array`` is recovered by a quadratic fit over each point's
    patch of cells, its eigenvalues are made positive, and the result is scaled
    by ``det^(-1 / (2p + d))`` and normalised so a mesh of unit edges in it has
    about ``target_vertices`` vertices; then sizes are clamped and graded as
    ``prepare_metric`` does.

    :param array: the one-component ``point_data`` field.
    :param target_vertices: the vertex count to aim at.
    :param norm: the L^p norm of the error, at least 1; 0 is infinity. A small
        one resolves weak features too, infinity only the strongest.
    :param hmin, hmax: the size range; 0 leaves ``hmin`` open and makes ``hmax``
        the diagonal of the mesh's box.
    :param gradation: the largest size growth per unit length, > 1 (0: skip).
    :param output: the ``point_data`` name of the result.
    :param overwrite: allow replacing an array of that name.
    :param return_report: also return ``{"complexity", "max_anisotropy",
        "num_graded", "num_unrecovered"}``.
    :returns: the mesh with ``point_data[output]`` (six components ``m11 m21 m22
        m31 m32 m33`` in 3-D, three ``m11 m21 m22`` in 2-D), or
        ``(mesh, report)``.
    :raises ValueError: on a missing or multi-component field, a target that is
        not positive, a bad option, or a field whose Hessian is zero everywhere.
    :raises NotImplementedError: when the compiled C++ core is unavailable.
    """
    from ._hull import _core_op

    res = _core_op("error_metric")(
        mesh,
        str(array),
        float(target_vertices),
        float(norm),
        float(hmin),
        float(hmax),
        float(gradation),
        str(output),
        bool(overwrite),
    )
    out = res.pop("mesh")
    return (out, res) if return_report else out
