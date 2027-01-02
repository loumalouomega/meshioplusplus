"""Block-structured AMR as a mesh and back: levels of index boxes, each box a lattice
with nodes of its own.

``vtkhdf`` (``OverlappingAMR``) and ``amrex`` share the layout: one block of hexahedra
(quads, lines) per level, the coarsest first, box after box, x fastest within a box. A
box is a row ``(lo, hi)`` of the first and the last cell in its level's indices; an axis
whose last is before its first has no cells and one node. The twin of
``src/cpp/src/detail/amr_boxes.hpp``.
"""

import numpy as np

from ._exceptions import WriteError
from ._grid import lattice_cells

AMR_LEVEL = "vtkhdf:amr:level"
AMR_BLANKED = "vtkhdf:amr:blanked"


def box_cells(box):
    """Cells of a box along each axis."""
    lo, hi = box
    return np.maximum(np.asarray(hi) - np.asarray(lo) + 1, 0)


def _index(counts):
    """The indices of a lattice, x fastest."""
    k, j, i = np.meshgrid(*(np.arange(n) for n in counts[::-1]), indexing="ij")
    return np.stack([i.ravel(), j.ravel(), k.ravel()], 1)


def _coarsen(coarse, fine):
    """The boxes of ``fine`` as cells of the level above."""
    ratio = np.maximum(np.rint(coarse[1] / fine[1]), 1).astype(np.int64)
    return [(lo // ratio, hi // ratio) for lo, hi in fine[0]]


def build(origin, levels):
    """``(points, blocks, blanked, num_nodes)`` of ``levels``, a list of ``(boxes,
    spacing)``: the blocks as ``(type, conn)``, and per level whether a finer box covers
    each cell and how many points it has. ``blocks`` is shorter than ``levels`` when a
    level mixes boxes of different dimensions: it is the next one."""
    points, blocks, blanked, num_nodes, offset = [], [], [], [], 0
    for lv, (boxes, spacing) in enumerate(levels):
        finer = _coarsen(levels[lv], levels[lv + 1]) if lv + 1 < len(levels) else []
        cell_type, conns, masks, first = None, [], [], offset
        for lo, hi in boxes:
            lo = np.asarray(lo, dtype=np.int64)
            cells = box_cells((lo, hi))
            points.append(origin + (_index(cells + 1) + lo) * spacing)
            ctype, conn = lattice_cells(*(int(n) for n in cells + 1))
            cell_type = cell_type or ctype
            if ctype != cell_type:
                return points, blocks, blanked, num_nodes
            conns.append(conn + offset)
            offset += int(np.prod(cells + 1))
            shape = np.maximum(cells, 1)
            mask = np.zeros(shape[::-1], dtype=np.uint8)
            for flo, fhi in finer:
                a, b = np.maximum(flo - lo, 0), np.minimum(fhi - lo + 1, shape)
                b[(cells == 0) & (fhi < flo)] = 1  # flat in both
                if np.all(a < b):
                    mask[a[2] : b[2], a[1] : b[1], a[0] : b[0]] = 1
            masks.append(mask.ravel())
        blocks.append(
            (
                cell_type or "hexahedron",
                np.concatenate(conns) if conns else np.zeros((0, 8), np.int64),
            )
        )
        blanked.append(np.concatenate(masks) if masks else np.zeros(0, np.uint8))
        num_nodes.append(offset - first)
    points = np.concatenate(points) if points else np.zeros((0, 3))
    return points, blocks, blanked, num_nodes


def _lattices(conn, points, start, refuse):
    """The boxes one level's cells are made of: ``[(first point, spacing, cells per
    axis)]`` and the next free node."""
    boxes, at, width = [], 0, conn.shape[1]
    solid = width == 8
    while at < len(conn):
        row = conn[at] - start
        # Node 3 of a cell is one row on, node 4 one layer.
        ni = int(row[3])
        nij = int(row[4]) if solid else ni
        if (
            row[0] != 0
            or ni < 2
            or nij > len(points)
            or nij % ni
            or (solid and nij < 2 * ni)
        ):
            refuse(f"cell {at} starts no box with nodes of its own")
        step = (ni - 1) * (nij // ni - 1) if solid else ni - 1
        count = 1
        while (
            at + count * step <= len(conn)
            and conn[at + (count - 1) * step, 0] == start + (count - 1) * nij
        ):
            count += 1
        shape = (ni, nij // ni, count) if solid else (ni, count, 1)
        if count > 1 and start + nij * count > len(points):
            refuse("it names points the mesh does not have")
        num = (count - 1) * step
        if count < 2 or not np.array_equal(
            conn[at : at + num] - start, lattice_cells(*shape)[1]
        ):
            refuse(f"the cells from {at} on are not ordered as a lattice")
        nodes = points[start : start + nij * count]
        cells = np.array(shape) - 1
        spacing = (nodes[-1] - nodes[0]) / np.maximum(cells, 1)
        spacing[cells == 0] = 0.0
        size = np.where(cells > 0, spacing, spacing.max())
        off = np.abs(nodes - (nodes[0] + _index(shape) * spacing))
        if np.any(spacing[cells > 0] <= 0) or not np.all(off <= 1e-6 * size):
            refuse("a box is not an axis-aligned lattice of uniform spacing")
        boxes.append((nodes[0], spacing, cells))
        at += num
        start += nij * count
    return boxes, start


def recover(mesh, allow_quads, prefix, advice):
    """``(origin, levels, first_node)`` of a mesh of one block per level laid out as
    :func:`build` makes them. ``prefix`` begins an error message and ``advice`` ends the
    one of a level that is no list of boxes."""
    kinds = {b.type for b in mesh.cells}
    if kinds != {"hexahedron"} and not (allow_quads and kinds == {"quad"}):
        raise WriteError(
            f"{prefix} needs one block of hexahedra"
            f"{' or quads' if allow_quads else ''} per level"
        )
    flat = kinds == {"quad"}
    points = np.zeros((len(mesh.points), 3))
    raw = np.asarray(mesh.points, dtype=np.float64)
    points[:, : raw.shape[1]] = raw[:, :3]

    named = mesh.cell_data.get(AMR_LEVEL)
    found, first_node, start = [], [], 0
    for lv, block in enumerate(mesh.cells):
        if named is not None and np.any(np.asarray(named[lv]) != lv):
            raise WriteError(
                f"{prefix}: '{AMR_LEVEL}' of cell block {lv} is not {lv}; there must be "
                "one block per level, the coarsest first"
            )

        def refuse(why, lv=lv):
            raise WriteError(f"{prefix} level {lv} is no list of boxes: {why}{advice}")

        first_node.append(start)
        conn = np.asarray(block.data, dtype=np.int64)
        boxes, start = _lattices(conn, points, start, refuse)
        if not boxes:
            raise WriteError(f"{prefix} level {lv} is empty")
        found.append(boxes)
    first_node.append(start)
    if start != len(points):
        raise WriteError(f"{prefix} has points that belong to no box")

    origin = np.min([b[0] for b in found[0]], axis=0)
    axes = slice(0, 2 if flat else 3)
    levels = []
    for lv, lattices in enumerate(found):
        spacing = lattices[0][1]
        boxes = []
        for corner, step, cells in lattices:
            lo = np.zeros(3)
            if flat and abs(corner[2] - origin[2]) > 1e-6 * spacing[0]:
                raise WriteError(f"{prefix} level {lv} is not in the plane of level 0")
            lo[axes] = (corner - origin)[axes] / spacing[axes]
            if (
                np.any(np.abs(step - spacing)[axes] > 1e-6 * spacing[axes])
                or np.any(np.abs(lo - np.rint(lo)) > 1e-3)
                or np.any(np.abs(lo) > 2e9)
            ):
                raise WriteError(
                    f"{prefix}: the boxes of level {lv} do not lie on one grid"
                )
            lo = np.rint(lo).astype(np.int64)
            boxes.append((lo, lo + cells - 1))
        if lv:
            ratio = levels[lv - 1][1][axes] / spacing[axes]
            if np.any(ratio < 1 - 1e-6) or np.any(
                np.abs(ratio - np.rint(ratio)) > 1e-3
            ):
                raise WriteError(
                    f"{prefix} level {lv} does not refine level {lv - 1} by a whole "
                    "number"
                )
        levels.append((boxes, spacing))
    return origin, levels, first_node
