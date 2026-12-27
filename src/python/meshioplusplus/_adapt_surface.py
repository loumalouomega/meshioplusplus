"""Size-field surface remeshing (``meshioplusplus.adapt_surface``).

A mesh *operation*: turn a triangulated surface into one of well-shaped
triangles, sized by its curvature, without leaving a given distance of it. Each
iteration splits the edges longer than 4/3 in the metric, collapses those
shorter than 4/5, flips edges towards larger least angles and smooths along the
surface; a last pass works on the triangles still below ``min_angle``. Corners
stay, ridge, border and region-interface vertices move along their chain, the
others within their patch, and every edit keeps the new triangles within
``hausd`` of the input and the input within ``hausd`` of them.

:func:`remesh` is the other isotropic remesher: a vertex budget, no distance
bound and no regions kept. The algorithm is from published descriptions only
(Botsch and Kobbelt 2004; Dapogny, Dobrzynski and Frey 2014); see
``doc/adapt_surface.md``.

**C++-core only, with no numpy fallback**: every edit is a discrete branch on
exact predicates and near-tie comparisons, so a second implementation could
diverge into a different mesh. Without ``_core`` this raises
:class:`NotImplementedError`.
"""

from __future__ import annotations

__all__ = ["adapt_surface"]

_PREFIX = "meshio++: adapt_surface: "

_REPORT_INTS = (
    "num_triangles_before",
    "num_triangles_after",
    "num_points_before",
    "num_points_after",
    "num_collapsed",
    "num_split",
    "num_swapped",
    "num_smoothed",
    "num_rejected_by_link",
    "num_rejected_by_inversion",
    "num_rejected_by_quality",
    "num_rejected_by_length",
    "num_rejected_by_class",
    "num_rejected_by_hausdorff",
    "num_rejected_by_normal",
    "num_rejected_by_intersection",
    "num_below_min_angle",
    "num_below_at_sharp_corners",
    "num_corners",
    "num_ridge_vertices",
    "num_chains",
    "num_patches",
    "iterations",
)
_REPORT_FLOATS = (
    "min_angle_before",
    "min_angle_after",
    "max_angle_before",
    "max_angle_after",
    "mean_min_angle_before",
    "mean_min_angle_after",
    "max_deviation",
    "hmin",
    "hmax",
    "hausd",
    "area_before",
    "area_after",
)


def adapt_surface(
    mesh,
    *,
    hmin=0.0,
    hmax=0.0,
    hgrad=1.3,
    hausd=0.0,
    hausd_relative=False,
    size_array=None,
    sizing="geometry",
    min_angle=30.0,
    feature_angle=30.0,
    corner_angle=30.0,
    max_normal_deviation=30.0,
    preserve_boundary=False,
    preserve_features=True,
    max_iterations=10,
    frozen=None,
    material_arrays=None,
    collapse=True,
    split=True,
    swap=True,
    smooth=True,
    return_report=False,
    avoid_intersections=False,
):
    """Remesh a surface towards a graded isotropic size field, within a distance.

    :param mesh: a surface: ``triangle``, ``quad`` and ``polygon`` blocks (cut
        into triangles), with any ``line`` and ``vertex`` cells on it. Never
        modified.
    :param hmin: the smallest target edge length; ``<= 0`` takes
        ``hausd``.
    :param hmax: the largest target edge length; ``<= 0`` takes an eighth of
        the bounding-box diagonal.
    :param hgrad: the gradation: neighbouring sizes differ by at most
        ``(hgrad - 1) |uv|``.
    :param hausd: how far the output may lie from the input, and the input from
        the output; ``<= 0`` takes 1e-3 of the bounding-box diagonal.
    :param hausd_relative: read ``hausd`` as a fraction of the diagonal.
    :param size_array: a one-component float ``point_data`` name of target
        sizes, or ``None``; the smaller of it and the sizing rule is used.
    :param sizing: ``"geometry"`` (the edge whose triangle stays ``hausd / 2``
        from a sphere of the local curvature radius, ``hmax`` where the surface
        is flat) or ``"input"`` (the input's own edge lengths).
    :param min_angle: the last pass works on triangles below this angle, in
        degrees; the ones left are counted in ``num_below_min_angle`` and named
        in ``warnings``.
    :param feature_angle: edges whose faces turn by more than this many degrees
        are ridges (with ``preserve_features``).
    :param corner_angle: a ridge vertex where its chain turns by more than this
        is a corner.
    :param max_normal_deviation: the most a face may turn in one edit.
    :param preserve_boundary: keep the open border's edges bit for bit.
    :param preserve_features: keep sharp edges and corners.
    :param max_iterations: split / collapse / flip / smooth cycles.
    :param frozen: a per-point mask of vertices that never move or go.
    :param material_arrays: integer ``cell_data`` names whose interfaces are
        kept; ``None`` takes the known material names.
    :param collapse: run the collapse pass (and ``split``, ``swap``, ``smooth``
        theirs), for debugging and ablation.
    :param split: split the edges longer than the sizes allow.
    :param swap: flip edges where that raises the least angle.
    :param smooth: move vertices along the surface.
    :param return_report: also return the report: counts before and after, the
        edits, the refusals by guard (``num_rejected_by_*``), the least,
        greatest and mean least angles, ``num_below_min_angle`` and how many of
        those sit at a corner of the input sharper than ``min_angle``,
        ``max_deviation`` (the symmetric distance to the input),
        ``hmin``/``hmax``/``hausd`` used, the areas, the classification counts,
        ``iterations``, ``timings`` and ``warnings``.
    :param avoid_intersections: also refuse an edit whose new triangles meet
        others, away from a shared corner, that the ones they replace do not
        (the exact test of :func:`find_intersections`), counted in
        ``num_rejected_by_intersection``. A surface that does not cross itself
        then never comes to, however close its sheets are to one another.
    :returns: the remeshed surface, or ``(mesh, report)``.
    :raises ValueError: on a cell that is no surface, no faces, a non-finite
        point or a bad option.
    :raises NotImplementedError: without the compiled core.
    """
    if not float(hgrad) >= 1.0:
        raise ValueError(f"{_PREFIX}hgrad must be >= 1")
    if int(max_iterations) < 0:
        raise ValueError(f"{_PREFIX}max_iterations must be >= 0")
    if str(sizing) not in ("geometry", "input"):
        raise ValueError(f"{_PREFIX}sizing must be 'geometry' or 'input'")
    try:
        from . import _core
    except ImportError as exc:
        raise NotImplementedError(
            f"{_PREFIX}this operation is C++-core only and has no numpy "
            "fallback (its edits are discrete branches on exact predicates, so a "
            "second implementation could diverge) -- install a build with the "
            "compiled meshioplusplus._core extension"
        ) from exc
    res = _core.adapt_surface(
        mesh,
        hmin=float(hmin),
        hmax=float(hmax),
        hgrad=float(hgrad),
        hausd=float(hausd),
        hausd_relative=bool(hausd_relative),
        size_array="" if size_array is None else str(size_array),
        sizing=str(sizing),
        min_angle=float(min_angle),
        feature_angle=float(feature_angle),
        corner_angle=float(corner_angle),
        max_normal_deviation=float(max_normal_deviation),
        preserve_boundary=bool(preserve_boundary),
        preserve_features=bool(preserve_features),
        max_iterations=int(max_iterations),
        frozen=None if frozen is None else [1 if v else 0 for v in frozen],
        material_arrays=(
            [] if material_arrays is None else [str(n) for n in material_arrays]
        ),
        collapse=bool(collapse),
        split=bool(split),
        swap=bool(swap),
        smooth=bool(smooth),
        avoid_intersections=bool(avoid_intersections),
    )
    out = res["mesh"]
    if not return_report:
        return out
    report = {k: int(res[k]) for k in _REPORT_INTS}
    report.update({k: float(res[k]) for k in _REPORT_FLOATS})
    report["timings"] = {str(k): float(v) for k, v in res["timings"]}
    report["warnings"] = [str(w) for w in res["warnings"]]
    return out, report
