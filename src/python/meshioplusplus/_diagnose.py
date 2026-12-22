"""What is wrong with a mesh, in one read-only report.

The defects of a mesh's surface and of its volume cells, a quality summary, and
a verdict: ``clean``, ``repairable`` or ``defective``. See ``doc/diagnose.md``.

The C++ core does the work and there is no numpy twin: the self-intersection
test is exact, and the coincidence tests share their tolerances with ``clean``
and ``check_conformity``.
"""

from __future__ import annotations

import json

from ._hull import _core_op

__all__ = ["diagnose"]


def _run(
    mesh,
    *,
    tolerance=1e-9,
    relative=True,
    check_intersections=True,
    quality=True,
    needle_ratio=0.01,
    cap_angle=177.0,
    max_listed=100,
    fail_on=(),
):
    """The core's answer, for the CLI and the pipeline as well as the public call.

    ``json`` (the report text every binding returns), ``summary`` (for a
    terminal), ``verdict`` (0 clean, 1 repairable, 2 defective) and ``failed``:
    the ``fail_on`` counts that are not zero, or ``["verdict"]`` when none were
    named and the mesh is not clean.
    """
    return _core_op("diagnose")(
        mesh,
        tolerance=float(tolerance),
        relative=bool(relative),
        check_intersections=bool(check_intersections),
        quality=bool(quality),
        needle_ratio=float(needle_ratio),
        cap_angle=float(cap_angle),
        max_listed=int(max_listed),
        fail_on=[str(key) for key in fail_on],
    )


def diagnose(
    mesh,
    *,
    tolerance: float = 1e-9,
    relative: bool = True,
    check_intersections: bool = True,
    quality: bool = True,
    needle_ratio: float = 0.01,
    cap_angle: float = 177.0,
    max_listed: int = 100,
) -> dict:
    """Report the defects of ``mesh``, which is not changed.

    The 2-D cells are examined as they are stored: nothing is welded, quads and
    polygons are not triangulated, and higher-order cells count by their corners.
    The volume cells are examined on their own, so a mixed mesh gets both
    sections.

    :param mesh: any mesh.
    :param tolerance: the length below which two things coincide: points no
        farther apart are duplicates, a cell no thicker has zero area or volume,
        and a point no farther from an edge or a face lies on it.
    :param relative: ``tolerance`` is a fraction of the bounding-box diagonal;
        ``False`` makes it a length.
    :param check_intersections: count self-intersections, the most expensive
        check.
    :param quality: add the summary of :func:`~meshioplusplus.compute_quality`.
    :param needle_ratio: a triangle whose shortest edge is below this fraction of
        its longest is a needle.
    :param cap_angle: a triangle that is no needle and has an angle above this,
        in degrees, is a cap.
    :param max_listed: keep at most this many entries in each list; the counts
        cover everything.
    :returns: a ``dict`` with

        - ``surface``: the counts for the 2-D cells, or ``None`` without any;
        - ``volume``: the counts for the volume cells, or ``None`` without any;
        - ``quality``: the quality summary, or ``None`` when turned off;
        - ``verdict``: ``"clean"`` when no defect was found, ``"repairable"``
          when a meshio++ operation fixes each kind that was, else
          ``"defective"``. Unreferenced and duplicate points, needles and caps
          are reported but are no defect by themselves;
        - ``examples``: the ids of the offenders, by kind;
        - ``skipped``: the checks that did not run, each with its reason;
        - ``warnings``.

    :raises ValueError: for an option out of range, a cell that names a point the
        mesh does not have, or a coordinate that is not finite.
    """
    res = _run(
        mesh,
        tolerance=tolerance,
        relative=relative,
        check_intersections=check_intersections,
        quality=quality,
        needle_ratio=needle_ratio,
        cap_angle=cap_angle,
        max_listed=max_listed,
    )
    return json.loads(res["json"])
