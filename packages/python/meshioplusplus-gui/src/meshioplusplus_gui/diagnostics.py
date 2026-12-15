"""Geometry/mesh diagnostics, repair preview and protected openings (18.2.3).

Nothing here imports Qt or VTK. Groups free edges, non-manifold edges,
duplicated faces, slivers and inconsistent normals by severity, distinguishes
exact B-rep metadata from tessellation estimates, and protects intentional
named openings (ports) from being sealed by overly aggressive repair tolerances.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from typing import Any, Optional

import numpy as np

import meshioplusplus as mio

from . import cad
from .layers import _region_cell_indices
from .measurements import _triangle_soup


@dataclass
class DiagnosticFinding:
    """One grouped geometry/mesh defect."""

    kind: str  # free_edges, non_manifold_edges, duplicate_faces, slivers, inconsistent_normals, self_intersections
    severity: str  # "error", "warning", "info"
    count: int
    source: str  # "cad_exact" or "tessellation_estimate"
    message: str
    entity_ids: list[Any] = field(default_factory=list)


@dataclass
class DiagnosticsReport:
    """Complete diagnostic summary of a surface or volume mesh."""

    is_cad: bool
    findings: list[DiagnosticFinding]
    boundary_loops: list[list[int]]
    surface_area: float
    virtual_suppressed_edges: list[tuple[int, int]] = field(default_factory=list)

    def by_kind(self, kind: str) -> Optional[DiagnosticFinding]:
        for f in self.findings:
            if f.kind == kind:
                return f
        return None


def _extract_boundary_loops(free_edges: list[tuple[int, int]]) -> list[list[int]]:
    """Trace connected cycles/chains of undirected free edges."""
    adj: dict[int, set[int]] = defaultdict(set)
    for u, v in free_edges:
        adj[u].add(v)
        adj[v].add(u)
    visited: set[tuple[int, int]] = set()
    loops: list[list[int]] = []
    for u, v in free_edges:
        edge = (min(u, v), max(u, v))
        if edge in visited:
            continue
        loop = [u, v]
        visited.add(edge)
        cur = v
        while True:
            nxt = None
            for cand in adj[cur]:
                e = (min(cur, cand), max(cur, cand))
                if e not in visited:
                    nxt = cand
                    visited.add(e)
                    break
            if nxt is None:
                break
            loop.append(nxt)
            cur = nxt
            if cur == loop[0]:
                break
        loops.append(loop)
    return loops


def diagnose_mesh(
    mesh,
    *,
    sliver_aspect_threshold: float = 20.0,
    short_edge_threshold: Optional[float] = None,
) -> DiagnosticsReport:
    """Diagnose free edges, non-manifold edges, duplicates, slivers and normal flips."""
    has_cad = cad.is_cad(mesh)
    src_tag = "cad_exact" if has_cad else "tessellation_estimate"
    pts, tris = _triangle_soup(mesh)
    findings: list[DiagnosticFinding] = []
    if len(tris) == 0:
        return DiagnosticsReport(
            is_cad=has_cad, findings=[], boundary_loops=[], surface_area=0.0
        )

    v0, v1, v2 = pts[tris[:, 0]], pts[tris[:, 1]], pts[tris[:, 2]]
    areas = 0.5 * np.linalg.norm(np.cross(v1 - v0, v2 - v0), axis=1)
    surface_area = float(areas.sum())

    # Edge incidence & directed-edge orientation check
    edge_tris: dict[tuple[int, int], list[int]] = defaultdict(list)
    directed_counts: dict[tuple[int, int], int] = defaultdict(int)
    for ti, (a, b, c) in enumerate(tris):
        for u, v in ((int(a), int(b)), (int(b), int(c)), (int(c), int(a))):
            edge_tris[(min(u, v), max(u, v))].append(ti)
            directed_counts[(u, v)] += 1

    free_edges = [e for e, ts in edge_tris.items() if len(ts) == 1]
    non_manifold = [e for e, ts in edge_tris.items() if len(ts) > 2]
    inconsistent = [
        e
        for e, ts in edge_tris.items()
        if len(ts) == 2
        and (directed_counts[e] == 2 or directed_counts[(e[1], e[0])] == 2)
    ]

    # Duplicate faces (same sorted vertex triple)
    sorted_tris = np.sort(tris, axis=1)
    _, idx, counts = np.unique(
        sorted_tris, axis=0, return_index=True, return_counts=True
    )
    dup_tris = [int(i) for i, c in zip(idx, counts) if c > 1]

    # Slivers (max edge / min altitude > threshold)
    e01 = np.linalg.norm(v1 - v0, axis=1)
    e12 = np.linalg.norm(v2 - v1, axis=1)
    e20 = np.linalg.norm(v0 - v2, axis=1)
    max_e = np.maximum(np.maximum(e01, e12), e20)
    with np.errstate(divide="ignore", invalid="ignore"):
        alt = np.where(max_e > 0.0, 2.0 * areas / max_e, 0.0)
        aspect = np.where(alt > 0.0, max_e / alt, np.inf)
    slivers = [int(i) for i in np.flatnonzero(aspect > sliver_aspect_threshold)]

    if free_edges:
        findings.append(
            DiagnosticFinding(
                "free_edges",
                "warning",
                len(free_edges),
                src_tag,
                f"{len(free_edges)} free boundary edge(s)",
                free_edges[:200],
            )
        )
    if non_manifold:
        findings.append(
            DiagnosticFinding(
                "non_manifold_edges",
                "error",
                len(non_manifold),
                src_tag,
                f"{len(non_manifold)} non-manifold edge(s) shared by >2 faces",
                non_manifold[:200],
            )
        )
    if dup_tris:
        findings.append(
            DiagnosticFinding(
                "duplicate_faces",
                "error",
                len(dup_tris),
                src_tag,
                f"{len(dup_tris)} duplicated face(s)",
                dup_tris[:200],
            )
        )
    if inconsistent:
        findings.append(
            DiagnosticFinding(
                "inconsistent_normals",
                "warning",
                len(inconsistent),
                src_tag,
                f"{len(inconsistent)} edge(s) with inconsistent face winding",
                inconsistent[:200],
            )
        )
    if slivers:
        findings.append(
            DiagnosticFinding(
                "slivers",
                "warning",
                len(slivers),
                src_tag,
                f"{len(slivers)} sliver triangle(s) (aspect > {sliver_aspect_threshold:g})",
                slivers[:200],
            )
        )

    short_edges: list[tuple[int, int]] = []
    if short_edge_threshold is not None:
        for u, v in edge_tris:
            if float(np.linalg.norm(pts[v] - pts[u])) < short_edge_threshold:
                short_edges.append((u, v))

    return DiagnosticsReport(
        is_cad=has_cad,
        findings=findings,
        boundary_loops=_extract_boundary_loops(free_edges),
        surface_area=surface_area,
        virtual_suppressed_edges=short_edges,
    )


def preview_stitch_repair(
    mesh,
    tolerance: float,
    *,
    protected_ports: tuple[str, ...] = (),
) -> dict[str, Any]:
    """Preview tolerance-based vertex stitching while protecting intentional openings.

    If ``tolerance`` is large enough to collapse or seal any boundary loop
    belonging to ``protected_ports`` (or reduces the number of protected port
    openings), ``requires_review`` is set to ``True`` with a warning naming the
    affected port.
    """
    before = diagnose_mesh(mesh)
    pts = np.asarray(mesh.points, dtype=float)

    # Check if tolerance >= minimum diameter of any protected port region
    port_warnings: list[str] = []
    for port in protected_ports:
        cells = _region_cell_indices(mesh, port)
        if len(cells) == 0:
            # Also check point_sets for port boundary nodes
            pset = (getattr(mesh, "point_sets", None) or {}).get(port)
            if pset is not None and len(pset) >= 2:
                p_pts = pts[np.asarray(pset, dtype=np.int64)]
                span = float(np.linalg.norm(p_pts.max(0) - p_pts.min(0)))
                if tolerance >= 0.45 * span:
                    port_warnings.append(
                        f"tolerance {tolerance:g} would seal protected port {port!r} (span {span:g})"
                    )
        else:
            used = set()
            offset = 0
            cset = set(int(c) for c in cells)
            for b in mesh.cells:
                data = np.asarray(b.data)
                for li, row in enumerate(data):
                    if (offset + li) in cset:
                        used.update(int(n) for n in row)
                offset += len(b)
            if len(used) >= 2:
                p_pts = pts[sorted(used)]
                span = float(np.linalg.norm(p_pts.max(0) - p_pts.min(0)))
                if tolerance >= 0.45 * span:
                    port_warnings.append(
                        f"tolerance {tolerance:g} would seal protected port {port!r} (span {span:g})"
                    )

    repaired = mio.clean(mesh, weld=True, atol=float(tolerance))
    after = diagnose_mesh(repaired)
    if protected_ports and len(after.boundary_loops) < len(protected_ports):
        port_warnings.append(
            f"repair reduced boundary loops from {len(before.boundary_loops)} to "
            f"{len(after.boundary_loops)}, below {len(protected_ports)} protected port(s)"
        )

    return {
        "mesh": repaired,
        "before_loops": len(before.boundary_loops),
        "after_loops": len(after.boundary_loops),
        "before_area": before.surface_area,
        "after_area": after.surface_area,
        "requires_review": bool(port_warnings),
        "warnings": port_warnings,
    }
