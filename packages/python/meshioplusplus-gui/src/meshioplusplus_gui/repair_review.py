"""Rows and markers for ``meshioplusplus.diagnose``, and the repairs it names.
No Qt."""

from __future__ import annotations

import numpy as np

#: The operations the repair panel offers, the ladder first.
REPAIRS = (
    "repair_ladder",
    "clean",
    "stitch",
    "fill_holes",
    "split_non_manifold",
    "remove_degenerate_faces",
    "resolve_self_intersections",
    "remove_islands",
    "fix_cell_orientation",
    "untangle",
    "repair",
)

_FIXED_BY = {
    "unreferenced_points": "clean",
    "duplicate_points": "clean, stitch",
    "degenerate_cells": "clean, remove_degenerate_faces",
    "zero_area_cells": "clean, remove_degenerate_faces",
    "needles": "remove_degenerate_faces",
    "caps": "remove_degenerate_faces",
    "duplicate_cells": "clean",
    "boundary_edges": "fill_holes, stitch, repair",
    "non_manifold_edges": "split_non_manifold, clean",
    "non_manifold_vertices": "split_non_manifold, repair",
    "inconsistent_edges": "repair",
    "unorientable_components": "",
    "inside_out_components": "repair",
    "self_intersecting_pairs": "resolve_self_intersections",
    "t_junctions": "stitch",
    "inverted_cells": "fix_cell_orientation, untangle",
    "tangled_cells": "untangle",
    "zero_volume_cells": "clean",
    "hanging_nodes": "",
}
_EDGE_KINDS = ("boundary_edges", "non_manifold_edges", "inconsistent_edges")
_POINT_KINDS = (
    "unreferenced_points",
    "duplicate_points",
    "non_manifold_vertices",
    "t_junctions",
    "hanging_nodes",
)


def defect_counts(report: dict) -> dict:
    """``{kind: count}`` of the defects a ``diagnose`` report names."""
    counts = {}
    for kind, listed in report["examples"].items():
        total = 0
        for section in ("surface", "volume", "quality"):
            value = (report.get(section) or {}).get(f"num_{kind}")
            if isinstance(value, dict):  # per cell type
                value = sum(value.values())
            total += int(value or 0)
        total = total or len(listed)
        if total:
            counts[kind] = total
    return counts


def defect_rows(report: dict) -> list:
    """``(kind, count, operations that fix it)`` per defect found."""
    return [
        (kind, count, _FIXED_BY.get(kind, ""))
        for kind, count in defect_counts(report).items()
    ]


def markers(mesh, report: dict, kind: str):
    """``(cells, points, segments)`` that show the examples of ``kind``: global
    cell ids, or points and line segments to draw over the model."""
    listed = report["examples"].get(kind) or []
    if not listed:
        return [], None, None
    ids = np.asarray(listed, dtype=np.int64)
    pts = np.zeros((len(mesh.points), 3))
    pts[:, : mesh.points.shape[1]] = mesh.points
    if kind in _EDGE_KINDS:
        ends = pts[ids.reshape(-1)]
        segments = np.arange(len(ends)).reshape(-1, 2)
        return [], ends, segments
    if kind in _POINT_KINDS:  # a small cross at each point
        centres = pts[ids.reshape(-1)]
        size = 0.01 * float(np.linalg.norm(np.ptp(pts, axis=0))) or 1.0
        ends = np.array(
            [
                c + sign * size * np.eye(3)[axis]
                for c in centres
                for axis in range(3)
                for sign in (-1.0, 1.0)
            ]
        )
        return [], ends, np.arange(len(ends)).reshape(-1, 2)
    return sorted(set(ids.reshape(-1).tolist())), None, None


def comparison_rows(before: dict, after: dict) -> list:
    """``(kind, before, after)`` for every defect either report names."""
    first, second = defect_counts(before), defect_counts(after)
    kinds = list(dict.fromkeys([*first, *second]))
    return [(kind, first.get(kind, 0), second.get(kind, 0)) for kind in kinds]
