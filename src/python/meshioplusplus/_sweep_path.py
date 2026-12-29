"""Sweep a profile along a curved rail, or through matching sections (roadmap
16.2).

:func:`sweep_path` carries a surface (or a curve) along a polyline or a spline
in frames that do not twist (discrete parallel transport); :func:`loft` joins
two or more sections of the same connectivity node by node. Both give the cells
``extrude`` gives. See ``doc/sweep_path.md``.

The C++ core does the work; there is no numpy twin.
"""

from __future__ import annotations

import numpy as np

from ._extrude import _core_module, _count, _vector

__all__ = ["sweep_path", "loft"]


def sweep_path(
    mesh,
    rail,
    *,
    smooth_rail: bool = False,
    subdivisions: int = 0,
    scale_start: float = 1.0,
    scale_end: float = 1.0,
    twist: float = 0.0,
    closed: bool = False,
    cap_ends: bool = True,
    up=(0.0, 0.0, 0.0),
    in_place: bool = False,
    allow_folded: bool = False,
    record_layers: bool = False,
    max_cells: int = 20000000,
    return_report: bool = False,
):
    """Sweep a surface or a curve along a curved rail.

    Carry a profile of triangles and quads (or of lines) along a rail in frames
    that do not twist, into wedges and hexahedra (or quads).

    :param mesh: the profile: triangles and quads, or lines.
    :param rail: a mesh with one chain of ``line`` cells, or the rail's points
        as an ``(n, 3)`` array.
    :param smooth_rail: run the cubic spline through the rail's points instead
        of the polyline.
    :param subdivisions: levels added inside every rail segment.
    :param scale_start: the profile's scale at the rail's start.
    :param scale_end: the profile's scale at the rail's end.
    :param twist: the profile's turn about the rail from start to end, in
        degrees.
    :param closed: join the rail's end to its start.
    :param cap_ends: close the ends of a swept closed loop of lines with
        triangles.
    :param up: the direction the profile's x axis starts out nearest to; zero
        picks an axis.
    :param in_place: the profile already stands at the rail's first point.
    :param allow_folded: return folded cells, counted, instead of refusing
        them.
    :param record_layers: attach ``sweep_path:layer`` cell data.
    :param max_cells: refuse more profile cells times layers; 0 or less has no
        limit.
    :param return_report: also return the report.
    :returns: the mesh, or ``(mesh, report)`` with ``num_layers``,
        ``num_cells``, ``num_hexahedra``, ``num_wedges``, ``num_quads``,
        ``num_cap_triangles``, ``num_flipped``, ``num_folded``, ``length``,
        ``holonomy``, ``min_scaled_jacobian`` and ``warnings``.
    :raises ValueError: for a bad option or rail, a face along the rail, a
        folded cell (unless ``allow_folded``) or an exceeded budget.
    """
    prefix = "meshio++: sweep_path: "
    rail_mesh, points = None, []
    if hasattr(rail, "cells"):
        rail_mesh = rail
    else:
        points = np.asarray(rail, dtype=float)
        if points.ndim != 2 or points.shape[1] != 3:
            raise ValueError(f"{prefix}the rail must be a mesh or an (n, 3) array")
        points = points.tolist()
    res = _core_module("sweep_path").sweep_path(
        mesh,
        rail_mesh,
        points,
        smooth_rail=bool(smooth_rail),
        subdivisions=_count(subdivisions, "subdivisions", prefix),
        scale_start=float(scale_start),
        scale_end=float(scale_end),
        twist=float(twist),
        closed=bool(closed),
        cap_ends=bool(cap_ends),
        up=_vector(up, "up", prefix),
        in_place=bool(in_place),
        allow_folded=bool(allow_folded),
        record_layers=bool(record_layers),
        max_cells=_count(max_cells, "max_cells", prefix),
    )
    out = res.pop("mesh")
    return (out, res) if return_report else out


def loft(
    sections,
    *,
    subdivisions_per_span: int = 4,
    interpolation: str = "catmull-rom",
    closed: bool = False,
    cap_ends: bool = True,
    allow_folded: bool = False,
    record_layers: bool = False,
    max_cells: int = 20000000,
    return_report: bool = False,
):
    """Join matching sections into a volume.

    Join two or more sections of the same connectivity, node by node, into
    wedges and hexahedra (or quads from curves).

    :param sections: two or more meshes with the same cells.
    :param subdivisions_per_span: layers between two consecutive sections.
    :param interpolation: the curve through each node's places: "linear",
        "catmull-rom" or "bspline".
    :param closed: join the last section to the first.
    :param cap_ends: close the ends of a swept closed loop of lines with
        triangles.
    :param allow_folded: return folded cells, counted, instead of refusing
        them.
    :param record_layers: attach ``loft:layer`` cell data.
    :param max_cells: refuse more section cells times layers; 0 or less has no
        limit.
    :param return_report: also return the report.
    :returns: the mesh, or ``(mesh, report)`` with ``num_layers``,
        ``num_cells``, ``num_hexahedra``, ``num_wedges``, ``num_quads``,
        ``num_cap_triangles``, ``num_flipped``, ``num_folded``, ``length``,
        ``min_scaled_jacobian`` and ``warnings``.
    :raises ValueError: for fewer than two sections, sections that do not
        match, a folded cell (unless ``allow_folded``), a bad option or an
        exceeded budget.
    """
    prefix = "meshio++: loft: "
    res = _core_module("loft").loft(
        list(sections),
        subdivisions_per_span=_count(
            subdivisions_per_span, "subdivisions_per_span", prefix
        ),
        interpolation=str(interpolation).replace("_", "-"),
        closed=bool(closed),
        cap_ends=bool(cap_ends),
        allow_folded=bool(allow_folded),
        record_layers=bool(record_layers),
        max_cells=_count(max_cells, "max_cells", prefix),
    )
    out = res.pop("mesh")
    return (out, res) if return_report else out
