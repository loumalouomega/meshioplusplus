"""Headless local mesh editing operations (19.4.4).

Nothing here imports Qt or VTK. Provides non-mutating, undo-friendly local
edits: vertex dragging with optional surface projection, triangle edge swap,
triangle edge split, bad-cell removal with fan hole-capping, and 3D spherical
brush painting of sizing fields or region tags.
"""

from __future__ import annotations

from typing import Iterable

import numpy as np

import meshioplusplus as mio


def _clone(
    mesh, *, points=None, cells=None, point_data=None, cell_data=None, cell_sets=None
):
    pts = (
        np.array(mesh.points, dtype=float, copy=True)
        if points is None
        else np.asarray(points, dtype=float)
    )
    cbs = (
        [(b.type, np.array(b.data, copy=True)) for b in mesh.cells]
        if cells is None
        else cells
    )
    out = mio.Mesh(
        pts,
        cbs,
        point_data=dict(mesh.point_data) if point_data is None else point_data,
        cell_data=dict(mesh.cell_data) if cell_data is None else cell_data,
        cell_sets=dict(mesh.cell_sets or {}) if cell_sets is None else cell_sets,
        point_sets=dict(mesh.point_sets or {}),
    )
    return out


def move_vertex(
    mesh,
    vertex_id: int,
    new_position,
    *,
    locked_nodes: Iterable[int] = (),
    project_surface=None,
) -> mio.Mesh:
    """Move ``vertex_id`` to ``new_position`` (with optional closest-point surface projection)."""
    vid = int(vertex_id)
    locked = {int(n) for n in locked_nodes}
    if vid in locked:
        raise ValueError(f"vertex {vid} is locked and cannot be moved")
    pts = np.array(mesh.points, dtype=float, copy=True)
    if vid < 0 or vid >= len(pts):
        raise IndexError(f"vertex_id {vid} out of range (n={len(pts)})")
    target = np.asarray(new_position, dtype=float).reshape(-1)
    if project_surface is not None:
        surf_pts = np.asarray(project_surface.points, dtype=float)
        if len(surf_pts) > 0:
            d = min(len(target), surf_pts.shape[1])
            dists = np.linalg.norm(surf_pts[:, :d] - target[:d], axis=1)
            target = surf_pts[int(np.argmin(dists))]
    dim = min(pts.shape[1], len(target))
    pts[vid, :dim] = target[:dim]
    return _clone(mesh, points=pts)


def swap_edge(mesh, v0: int, v1: int) -> mio.Mesh:
    """Flip the shared diagonal ``(v0, v1)`` of two adjacent triangles."""
    a, b = int(v0), int(v1)
    tri_idx = [i for i, blk in enumerate(mesh.cells) if blk.type == "triangle"]
    if not tri_idx:
        raise ValueError("swap_edge requires a triangle block")
    bi = tri_idx[0]
    tris = np.array(mesh.cells[bi].data, dtype=np.int64, copy=True)
    incident = []
    for ti, row in enumerate(tris):
        s = set(int(v) for v in row)
        if a in s and b in s:
            incident.append(ti)
    if len(incident) != 2:
        raise ValueError(
            f"edge ({a}, {b}) is shared by {len(incident)} triangle(s), expected 2"
        )
    t0, t1 = incident
    opp0 = [int(v) for v in tris[t0] if int(v) not in (a, b)][0]
    opp1 = [int(v) for v in tris[t1] if int(v) not in (a, b)][0]
    if opp0 == opp1:
        raise ValueError("degenerate opposite vertices; cannot swap edge")
    tris[t0] = [opp0, opp1, a]
    tris[t1] = [opp1, opp0, b]
    new_cells = [
        (blk.type, tris if i == bi else np.array(blk.data, copy=True))
        for i, blk in enumerate(mesh.cells)
    ]
    return _clone(mesh, cells=new_cells)


def split_edge(mesh, v0: int, v1: int) -> mio.Mesh:
    """Insert the midpoint of ``(v0, v1)`` and split every incident triangle into two."""
    a, b = int(v0), int(v1)
    tri_idx = [i for i, blk in enumerate(mesh.cells) if blk.type == "triangle"]
    if not tri_idx:
        raise ValueError("split_edge requires a triangle block")
    bi = tri_idx[0]
    pts = np.array(mesh.points, dtype=float, copy=True)
    mid = 0.5 * (pts[a] + pts[b])
    new_vid = len(pts)
    new_pts = np.vstack([pts, mid.reshape(1, -1)])

    old_tris = np.asarray(mesh.cells[bi].data, dtype=np.int64)
    new_tris = []
    splits = 0
    for row in old_tris:
        r = [int(v) for v in row]
        if a in r and b in r:
            opp = [v for v in r if v not in (a, b)][0]
            new_tris.append([a, new_vid, opp])
            new_tris.append([new_vid, b, opp])
            splits += 1
        else:
            new_tris.append(r)
    if splits == 0:
        raise ValueError(f"edge ({a}, {b}) not found in triangle block")

    # Interpolate point_data linearly at the new midpoint
    new_pd = {}
    for k, arr in mesh.point_data.items():
        a_np = np.asarray(arr)
        mid_val = 0.5 * (a_np[a].astype(float) + a_np[b].astype(float))
        new_pd[k] = np.concatenate(
            [a_np, np.asarray([mid_val], dtype=a_np.dtype)], axis=0
        )

    new_cells = [
        (
            blk.type,
            (
                np.asarray(new_tris, dtype=np.int64)
                if i == bi
                else np.array(blk.data, copy=True)
            ),
        )
        for i, blk in enumerate(mesh.cells)
    ]
    return _clone(
        mesh, points=new_pts, cells=new_cells, point_data=new_pd, cell_data={}
    )


def delete_and_cap_cells(mesh, cell_indices: Iterable[int]) -> mio.Mesh:
    """Remove triangle ``cell_indices`` and fan-cap the resulting open loop around its centroid."""
    tri_idx = [i for i, blk in enumerate(mesh.cells) if blk.type == "triangle"]
    if not tri_idx:
        raise ValueError("delete_and_cap_cells requires a triangle block")
    bi = tri_idx[0]
    to_del = {int(c) for c in cell_indices}
    old_tris = np.asarray(mesh.cells[bi].data, dtype=np.int64)
    kept = [row for i, row in enumerate(old_tris) if i not in to_del]
    removed = [row for i, row in enumerate(old_tris) if i in to_del]
    if not removed:
        return _clone(mesh)

    # Directed boundary edges of the removed patch
    edge_counts: dict[tuple[int, int], int] = {}
    dir_edges: list[tuple[int, int]] = []
    for row in removed:
        for u, v in (
            (int(row[0]), int(row[1])),
            (int(row[1]), int(row[2])),
            (int(row[2]), int(row[0])),
        ):
            key = (min(u, v), max(u, v))
            edge_counts[key] = edge_counts.get(key, 0) + 1
            dir_edges.append((u, v))
    boundary_edges = [
        (u, v) for (u, v) in dir_edges if edge_counts[(min(u, v), max(u, v))] == 1
    ]
    pts = np.array(mesh.points, dtype=float, copy=True)
    if boundary_edges:
        b_nodes = sorted({n for e in boundary_edges for n in e})
        centroid = pts[b_nodes].mean(axis=0)
        cid = len(pts)
        pts = np.vstack([pts, centroid.reshape(1, -1)])
        for u, v in boundary_edges:
            kept.append(np.array([u, v, cid], dtype=np.int64))

    new_cells = [
        (
            blk.type,
            (
                np.asarray(kept, dtype=np.int64)
                if i == bi
                else np.array(blk.data, copy=True)
            ),
        )
        for i, blk in enumerate(mesh.cells)
    ]
    return _clone(mesh, points=pts, cells=new_cells, point_data={}, cell_data={})


def brush_paint_field(
    mesh,
    center,
    radius: float,
    value: float,
    *,
    field_name: str = "sizing",
    default_value: float = 1.0,
) -> mio.Mesh:
    """Paint a scalar point field inside the sphere ``(center, radius)``."""
    pts = np.asarray(mesh.points, dtype=float)
    c = np.asarray(center, dtype=float).reshape(-1)
    dim = min(pts.shape[1], len(c))
    dists = np.linalg.norm(pts[:, :dim] - c[:dim], axis=1)
    mask = dists <= float(radius)
    if field_name in mesh.point_data:
        arr = np.array(mesh.point_data[field_name], dtype=float, copy=True)
    else:
        arr = np.full(len(pts), float(default_value), dtype=float)
    arr[mask] = float(value)
    pd = dict(mesh.point_data)
    pd[field_name] = arr
    return _clone(mesh, point_data=pd)


def brush_paint_region(
    mesh,
    center,
    radius: float,
    region_name: str,
) -> mio.Mesh:
    """Tag cells whose centroids lie within ``(center, radius)`` into ``cell_sets[region_name]``."""
    pts = np.asarray(mesh.points, dtype=float)
    c = np.asarray(center, dtype=float).reshape(-1)
    dim = min(pts.shape[1], len(c))
    csets = dict(mesh.cell_sets or {})
    blocks_sel = []
    for blk in mesh.cells:
        data = np.asarray(blk.data, dtype=np.int64)
        centers = pts[data].mean(axis=1)
        dists = np.linalg.norm(centers[:, :dim] - c[:dim], axis=1)
        blocks_sel.append(np.where(dists <= float(radius))[0].astype(np.int64))
    csets[str(region_name)] = blocks_sel
    return _clone(mesh, cell_sets=csets)
