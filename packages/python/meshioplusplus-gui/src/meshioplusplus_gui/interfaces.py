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
