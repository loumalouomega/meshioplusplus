"""Interfaces, periodic/tie pairing and MPC constraint validation (18.4.4).

Nothing here imports Qt or VTK. Supports shared topology, ties, periodic pairs,
rigid links, multipoint constraints (MPCs) and contact surface pairs, with
gap/overlap/normal diagnostics, one-to-one node pairing checks, and cycle /
duplicate dependent-DOF detection.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from typing import Any, Optional

import numpy as np

from .layers import _region_cell_indices


@dataclass
class InterfacePair:
    """One tie, periodic pair, rigid link or contact surface pair."""

    name: str
    kind: str  # "tie", "periodic", "rigid_link", "contact"
    master_region: str
    secondary_region: str
    tolerance: float = 1e-4
    translation: tuple[float, float, float] = (0.0, 0.0, 0.0)
    settings: dict[str, Any] = field(default_factory=dict)


@dataclass
class MpcConstraint:
    """Multipoint constraint: ``dependent_node`` DOF driven by ``master_nodes``."""

    name: str
    dependent_node: int
    dof: str  # e.g. "UX", "UY", "UZ", "T"
    master_nodes: list[int]
    weights: list[float] = field(default_factory=list)


@dataclass
class PairingPreview:
    """Diagnostics for a master/secondary surface pairing."""

    name: str
    kind: str
    matched_pairs: list[tuple[int, int]]
    unmatched_master: list[int]
    unmatched_secondary: list[int]
    max_gap: float
    opposing_normals: bool
    one_to_one_valid: bool


def _region_nodes_and_normal(mesh, region_name: str) -> tuple[list[int], np.ndarray]:
    pts = np.asarray(mesh.points, dtype=float)
    if pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
    cells = _region_cell_indices(mesh, region_name)
    nodes: set[int] = set()
    normal_sum = np.zeros(3, dtype=float)
    cset = set(int(c) for c in cells)
    offset = 0
    for b in mesh.cells:
        data = np.asarray(b.data, dtype=np.int64)
        for li, row in enumerate(data):
            if (offset + li) in cset:
                nodes.update(int(n) for n in row)
                if b.dim == 2 and len(row) >= 3:
                    normal_sum += np.cross(
                        pts[row[1]] - pts[row[0]], pts[row[2]] - pts[row[0]]
                    )
        offset += len(b)
    if not nodes:
        pset = (getattr(mesh, "point_sets", None) or {}).get(region_name)
        if pset is not None:
            nodes.update(int(n) for n in pset)
    nrm = np.linalg.norm(normal_sum)
    if nrm > 0.0:
        normal_sum /= nrm
    return sorted(nodes), normal_sum


def preview_interface_pairing(mesh, pair: InterfacePair) -> PairingPreview:
    """Preview gap, normal opposition and 1-to-1 node matching for ``pair``."""
    pts = np.asarray(mesh.points, dtype=float)
    if pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
    m_nodes, m_nrm = _region_nodes_and_normal(mesh, pair.master_region)
    s_nodes, s_nrm = _region_nodes_and_normal(mesh, pair.secondary_region)
    shift = np.asarray(pair.translation, dtype=float)

    matched: list[tuple[int, int]] = []
    used_s: set[int] = set()
    unmatched_m: list[int] = []
    max_gap = 0.0

    for mn in m_nodes:
        target = pts[mn] + shift
        best_sn = None
        best_d = float("inf")
        for sn in s_nodes:
            if sn in used_s:
                continue
            d = float(np.linalg.norm(pts[sn] - target))
            if d < best_d:
                best_d = d
                best_sn = sn
        if best_sn is not None and best_d <= pair.tolerance:
            matched.append((mn, best_sn))
            used_s.add(best_sn)
            max_gap = max(max_gap, best_d)
        else:
            unmatched_m.append(mn)

    unmatched_s = [sn for sn in s_nodes if sn not in used_s]
    opposing = bool(
        np.linalg.norm(m_nrm) > 0.0
        and np.linalg.norm(s_nrm) > 0.0
        and float(np.dot(m_nrm, s_nrm)) < 0.0
    )
    one_to_one = len(unmatched_m) == 0 and len(unmatched_s) == 0 and len(matched) > 0
    return PairingPreview(
        name=pair.name,
        kind=pair.kind,
        matched_pairs=matched,
        unmatched_master=unmatched_m,
        unmatched_secondary=unmatched_s,
        max_gap=max_gap,
        opposing_normals=opposing,
        one_to_one_valid=one_to_one,
    )


def validate_constraints(
    constraints: list[MpcConstraint],
    *,
    num_nodes: Optional[int] = None,
) -> list[dict[str, Any]]:
    """Detect circular dependencies, duplicate dependent DOFs and orphan node IDs."""
    issues: list[dict[str, Any]] = []
    seen_dep: dict[tuple[int, str], list[str]] = defaultdict(list)
    graph: dict[tuple[int, str], list[tuple[int, str]]] = defaultdict(list)

    for c in constraints:
        dep_key = (int(c.dependent_node), c.dof)
        seen_dep[dep_key].append(c.name)
        if num_nodes is not None:
            for nid in [c.dependent_node, *c.master_nodes]:
                if not (0 <= int(nid) < num_nodes):
                    issues.append(
                        {
                            "code": "orphan_node",
                            "constraint": c.name,
                            "message": f"constraint {c.name!r} references out-of-range node {nid}",
                        }
                    )
        for m in c.master_nodes:
            graph[dep_key].append((int(m), c.dof))

    for (nid, dof), names in seen_dep.items():
        if len(names) > 1:
            issues.append(
                {
                    "code": "duplicate_dependent_dof",
                    "node": nid,
                    "dof": dof,
                    "constraints": names,
                    "message": f"duplicate dependent DOF ({nid}, {dof}) in {names}",
                }
            )

    # Cycle detection via 3-colour DFS
    color: dict[tuple[int, str], int] = {}  # 0=unvisited, 1=visiting, 2=done

    def _dfs(node_key) -> Optional[list[tuple[int, str]]]:
        color[node_key] = 1
        for nxt in graph.get(node_key, ()):
            st = color.get(nxt, 0)
            if st == 1:
                return [nxt, node_key]
            if st == 0:
                cyc = _dfs(nxt)
                if cyc is not None:
                    return cyc
        color[node_key] = 2
        return None

    for key in list(graph):
        if color.get(key, 0) == 0:
            cyc = _dfs(key)
            if cyc is not None:
                issues.append(
                    {
                        "code": "dependency_cycle",
                        "cycle": cyc,
                        "message": f"circular MPC dependency detected involving {cyc}",
                    }
                )
                break

    return issues


_PATCH_PALETTE = (
    (0.18, 0.56, 0.84),
    (0.90, 0.49, 0.13),
    (0.84, 0.24, 0.24),
    (0.19, 0.68, 0.44),
    (0.56, 0.35, 0.72),
    (0.86, 0.68, 0.12),
    (0.16, 0.67, 0.71),
    (0.60, 0.40, 0.27),
)


@dataclass
class FacetPatch:
    """Connected exterior facet patch classified by active load case (20.3.1)."""

    patch_id: int
    status: str  # "assigned", "free", "conflicting", "unassigned"
    facet_indices: list[int]
    node_indices: list[int]
    cell_indices: list[int]
    area: float
    normal: tuple[float, float, float]
    color: tuple[float, float, float]
    regions: list[str] = field(default_factory=list)
    conditions: list[str] = field(default_factory=list)


@dataclass
class CoverageReport:
    """Exterior boundary coverage summary for one load case/stage (20.3.1)."""

    stage: Optional[str]
    total_area: float
    patches: list[FacetPatch]
    by_status: dict[str, float]
    unassigned_area: float
    conflicting_area: float

    def facet_ids_for_patch(self, patch_id: int) -> list[int]:
        for p in self.patches:
            if p.patch_id == patch_id:
                return list(p.facet_indices)
        raise KeyError(patch_id)


@dataclass
class ContactDiagnosticRow:
    """Section-view contact diagnostic with gap, penetration and normal checks (20.3.2)."""

    pair_name: str
    master_region: str
    secondary_region: str
    master_area: float
    secondary_area: float
    unmatched_master_area: float
    unmatched_secondary_area: float
    max_gap: float
    max_penetration: float
    min_gap: float
    opposing_normals: bool
    reversed_normal: bool
    master_normal: tuple[float, float, float]
    secondary_normal: tuple[float, float, float]
    unmatched_master_cells: list[int] = field(default_factory=list)
    unmatched_secondary_cells: list[int] = field(default_factory=list)
    gap_segments: list[
        tuple[tuple[float, float, float], tuple[float, float, float], float]
    ] = field(default_factory=list)


def _pts3(mesh) -> np.ndarray:
    pts = np.asarray(mesh.points, dtype=float)
    if pts.ndim == 1:
        return pts.reshape(-1, 3) if pts.size else np.zeros((0, 3), dtype=float)
    if pts.shape[1] < 3:
        return np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]), dtype=float)])
    return pts[:, :3]


def _polygon_area_and_normal(coords: np.ndarray) -> tuple[float, np.ndarray]:
    if len(coords) < 3:
        return 0.0, np.zeros(3, dtype=float)
    origin = coords[0]
    n_sum = np.zeros(3, dtype=float)
    for i in range(1, len(coords) - 1):
        n_sum += np.cross(coords[i] - origin, coords[i + 1] - origin)
    twice = float(np.linalg.norm(n_sum))
    if twice <= 0.0:
        return 0.0, np.zeros(3, dtype=float)
    return 0.5 * twice, n_sum / twice


_CELL_FACES = {
    "tetra": ((0, 2, 1), (0, 1, 3), (1, 2, 3), (2, 0, 3)),
    "hexahedron": (
        (0, 3, 2, 1),
        (4, 5, 6, 7),
        (0, 1, 5, 4),
        (1, 2, 6, 5),
        (2, 3, 7, 6),
        (3, 0, 4, 7),
    ),
    "wedge": ((0, 2, 1), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)),
    "pyramid": ((0, 3, 2, 1), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)),
}


def _extract_exterior_facets(mesh) -> list[dict[str, Any]]:
    """Return exterior surface facets with global cell id, nodes, area, normal, centroid."""
    pts = _pts3(mesh)
    facets: list[dict[str, Any]] = []
    has_volume = any(getattr(b, "dim", 0) == 3 for b in mesh.cells)

    if not has_volume:
        offset = 0
        for b in mesh.cells:
            if getattr(b, "dim", 0) != 2:
                offset += len(b)
                continue
            data = np.asarray(b.data, dtype=np.int64)
            for li, row in enumerate(data):
                nodes = [int(n) for n in row]
                coords = pts[nodes]
                area, nrm = _polygon_area_and_normal(coords)
                facets.append(
                    {
                        "index": len(facets),
                        "cell_index": offset + li,
                        "nodes": nodes,
                        "area": area,
                        "normal": nrm,
                        "centroid": coords.mean(axis=0),
                    }
                )
            offset += len(b)
        return facets

    # Volume mesh: try core extract_surface first; always keep exact parent face keys.
    seen: dict[tuple[int, ...], list[tuple[int, tuple[int, ...]]]] = defaultdict(list)
    offset = 0
    for b in mesh.cells:
        faces = _CELL_FACES.get(b.type)
        if faces is None:
            offset += len(b)
            continue
        data = np.asarray(b.data, dtype=np.int64)
        for li, row in enumerate(data):
            gid = offset + li
            for f in faces:
                fn = tuple(int(row[i]) for i in f)
                seen[tuple(sorted(fn))].append((gid, fn))
        offset += len(b)

    for entries in seen.values():
        if len(entries) != 1:
            continue
        gid, fn = entries[0]
        coords = pts[list(fn)]
        area, nrm = _polygon_area_and_normal(coords)
        facets.append(
            {
                "index": len(facets),
                "cell_index": gid,
                "nodes": list(fn),
                "area": area,
                "normal": nrm,
                "centroid": coords.mean(axis=0),
            }
        )
    return facets


def _facet_region_map(mesh, facets: list[dict[str, Any]]) -> dict[int, list[str]]:
    """Map each facet index to the named regions covering it."""
    names: set[str] = set()
    for reg in getattr(mesh, "regions", None) or ():
        names.add(reg.name)
    for k in (getattr(mesh, "cell_sets", None) or {}).keys():
        names.add(k)
    for k in (getattr(mesh, "point_sets", None) or {}).keys():
        names.add(k)

    out: dict[int, list[str]] = defaultdict(list)
    for name in sorted(names):
        cset = set(int(c) for c in _region_cell_indices(mesh, name))
        pset_raw = (getattr(mesh, "point_sets", None) or {}).get(name)
        pset = set(int(n) for n in pset_raw) if pset_raw is not None else set()
        for f in facets:
            if f["cell_index"] in cset or (pset and all(n in pset for n in f["nodes"])):
                out[f["index"]].append(name)
    return out


def classify_boundary_coverage(
    mesh,
    conditions: list[Any],
    *,
    stage: Optional[str] = None,
    free_regions: tuple[str, ...] = (),
) -> CoverageReport:
    """Classify exterior facets by active load case and group connected patches (20.3.1)."""
    facets = _extract_exterior_facets(mesh)
    f_regions = _facet_region_map(mesh, facets)
    free_set = set(free_regions)

    active = [
        c
        for c in conditions
        if stage is None or getattr(c, "stage", None) in (None, stage)
    ]

    status_by_facet: list[str] = []
    conds_by_facet: list[list[str]] = []
    for f in facets:
        regs = set(f_regions.get(f["index"], ()))
        applied = [c for c in active if getattr(c, "region", None) in regs]
        conds_by_facet.append([getattr(c, "name", "") for c in applied])
        if applied:
            by_kind: dict[str, int] = defaultdict(int)
            for c in applied:
                by_kind[str(getattr(c, "kind", ""))] += 1
            if any(v > 1 for v in by_kind.values()):
                status_by_facet.append("conflicting")
            else:
                status_by_facet.append("assigned")
        elif regs & free_set:
            status_by_facet.append("free")
        else:
            status_by_facet.append("unassigned")

    # Group connected facets of the same status (sharing at least an edge / 2 nodes).
    edge_to_facets: dict[tuple[int, int], list[int]] = defaultdict(list)
    for f in facets:
        nodes = f["nodes"]
        n = len(nodes)
        for i in range(n):
            a, b = nodes[i], nodes[(i + 1) % n]
            key = (a, b) if a < b else (b, a)
            edge_to_facets[key].append(f["index"])

    adj: dict[int, set[int]] = defaultdict(set)
    for flist in edge_to_facets.values():
        if len(flist) > 1:
            for i in flist:
                for j in flist:
                    if i != j:
                        adj[i].add(j)

    visited: set[int] = set()
    patches: list[FacetPatch] = []
    for f in facets:
        idx = f["index"]
        if idx in visited:
            continue
        st = status_by_facet[idx]
        stack = [idx]
        visited.add(idx)
        comp: list[int] = []
        while stack:
            cur = stack.pop()
            comp.append(cur)
            for nb in adj.get(cur, ()):
                if nb not in visited and status_by_facet[nb] == st:
                    visited.add(nb)
                    stack.append(nb)
        comp.sort()
        area = sum(facets[i]["area"] for i in comp)
        n_sum = sum(
            (facets[i]["normal"] * facets[i]["area"] for i in comp),
            np.zeros(3, dtype=float),
        )
        n_len = float(np.linalg.norm(n_sum))
        nrm = (
            tuple(float(v) for v in (n_sum / n_len)) if n_len > 0.0 else (0.0, 0.0, 0.0)
        )
        nodes = sorted({n for i in comp for n in facets[i]["nodes"]})
        cells = sorted({facets[i]["cell_index"] for i in comp})
        regs = sorted({r for i in comp for r in f_regions.get(i, ())})
        cnames = sorted({c for i in comp for c in conds_by_facet[i] if c})
        pid = len(patches)
        patches.append(
            FacetPatch(
                patch_id=pid,
                status=st,
                facet_indices=comp,
                node_indices=nodes,
                cell_indices=cells,
                area=float(area),
                normal=nrm,
                color=_PATCH_PALETTE[pid % len(_PATCH_PALETTE)],
                regions=regs,
                conditions=cnames,
            )
        )

    by_status = {"assigned": 0.0, "free": 0.0, "conflicting": 0.0, "unassigned": 0.0}
    for p in patches:
        by_status[p.status] = by_status.get(p.status, 0.0) + p.area
    total = sum(by_status.values())
    return CoverageReport(
        stage=stage,
        total_area=float(total),
        patches=patches,
        by_status=by_status,
        unassigned_area=float(by_status["unassigned"]),
        conflicting_area=float(by_status["conflicting"]),
    )


def _region_facets(mesh, region_name: str) -> list[dict[str, Any]]:
    """Return surface facets belonging to ``region_name``."""
    pts = _pts3(mesh)
    cset = set(int(c) for c in _region_cell_indices(mesh, region_name))
    out: list[dict[str, Any]] = []
    offset = 0
    for b in mesh.cells:
        if getattr(b, "dim", 0) != 2:
            offset += len(b)
            continue
        data = np.asarray(b.data, dtype=np.int64)
        for li, row in enumerate(data):
            gid = offset + li
            if gid not in cset:
                continue
            nodes = [int(n) for n in row]
            coords = pts[nodes]
            area, nrm = _polygon_area_and_normal(coords)
            out.append(
                {
                    "cell_index": gid,
                    "nodes": nodes,
                    "area": area,
                    "normal": nrm,
                    "centroid": coords.mean(axis=0),
                }
            )
        offset += len(b)
    return out


def diagnose_contact_coverage(mesh, pair: InterfacePair) -> ContactDiagnosticRow:
    """Measure paired contact normals, signed gaps, penetrations and unmatched area (20.3.2)."""
    m_facets = _region_facets(mesh, pair.master_region)
    s_facets = _region_facets(mesh, pair.secondary_region)
    shift = np.asarray(pair.translation, dtype=float)

    def _avg_normal(flist):
        if not flist:
            return np.zeros(3, dtype=float)
        s = sum((f["normal"] * f["area"] for f in flist), np.zeros(3, dtype=float))
        n = float(np.linalg.norm(s))
        return s / n if n > 0.0 else np.zeros(3, dtype=float)

    m_nrm = _avg_normal(m_facets)
    s_nrm = _avg_normal(s_facets)
    m_area = sum(f["area"] for f in m_facets)
    s_area = sum(f["area"] for f in s_facets)

    matched_s: set[int] = set()
    unmatched_m_cells: list[int] = []
    unmatched_m_area = 0.0
    gaps: list[float] = []
    segments: list[
        tuple[tuple[float, float, float], tuple[float, float, float], float]
    ] = []

    for mf in m_facets:
        target = mf["centroid"] + shift
        best_j = None
        best_d = float("inf")
        for j, sf in enumerate(s_facets):
            d = float(np.linalg.norm(sf["centroid"] - target))
            if d < best_d:
                best_d = d
                best_j = j
        if best_j is not None and best_d <= pair.tolerance:
            sf = s_facets[best_j]
            matched_s.add(best_j)
            vec = sf["centroid"] - target
            signed = (
                float(np.dot(vec, mf["normal"]))
                if np.linalg.norm(mf["normal"]) > 0.0
                else best_d
            )
            gaps.append(signed)
            segments.append(
                (
                    tuple(float(v) for v in mf["centroid"]),
                    tuple(float(v) for v in sf["centroid"]),
                    signed,
                )
            )
        else:
            unmatched_m_cells.append(mf["cell_index"])
            unmatched_m_area += mf["area"]

    unmatched_s_cells = [
        sf["cell_index"] for j, sf in enumerate(s_facets) if j not in matched_s
    ]
    unmatched_s_area = sum(
        sf["area"] for j, sf in enumerate(s_facets) if j not in matched_s
    )

    has_normals = (
        float(np.linalg.norm(m_nrm)) > 0.0 and float(np.linalg.norm(s_nrm)) > 0.0
    )
    dot = float(np.dot(m_nrm, s_nrm)) if has_normals else 0.0
    opposing = bool(has_normals and dot < 0.0)
    reversed_nrm = bool(has_normals and dot > 0.0)
    max_gap = float(max((g for g in gaps if g >= 0.0), default=0.0))
    max_pen = float(max((-g for g in gaps if g < 0.0), default=0.0))
    min_gap = float(min(gaps)) if gaps else 0.0

    return ContactDiagnosticRow(
        pair_name=pair.name,
        master_region=pair.master_region,
        secondary_region=pair.secondary_region,
        master_area=float(m_area),
        secondary_area=float(s_area),
        unmatched_master_area=float(unmatched_m_area),
        unmatched_secondary_area=float(unmatched_s_area),
        max_gap=max_gap,
        max_penetration=max_pen,
        min_gap=min_gap,
        opposing_normals=opposing,
        reversed_normal=reversed_nrm,
        master_normal=tuple(float(v) for v in m_nrm),
        secondary_normal=tuple(float(v) for v in s_nrm),
        unmatched_master_cells=unmatched_m_cells,
        unmatched_secondary_cells=unmatched_s_cells,
        gap_segments=segments,
    )


def create_repair_selection(
    session, name: str, cell_indices: list[int], document: Optional[str] = None
) -> dict[str, Any]:
    """Save a diagnostic row's cell IDs as a named selection set for repair (20.3.2)."""
    doc = session._require(document)
    ids = sorted({int(i) for i in cell_indices})
    if not hasattr(session, "selection_sets"):
        session.selection_sets = {}
    session.selection_sets[name] = {
        "document": doc.name,
        "kind": "cell",
        "ids": ids,
    }
    return {"name": name, "document": doc.name, "count": len(ids), "ids": ids}
