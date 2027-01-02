"""The pieces of a decomposed file merged into one mesh by their global ids.

Twin of ``detail/merge_by_global_id.cpp`` (roadmap 2.3.8.1); see its header for
the rules. A piece's node ``i`` is global node ``global:node_id[i]`` (``i + 1``
without the array) and its block-major cell ``c`` global cell
``global:cell_id[c]`` (``c + 1`` likewise). Points come out in ascending global
id; cells grouped by (type, the first cell region holding the block's first
cell), in ascending global id within a group, a shared cell kept once;
``partition:part`` names each cell's piece.
"""

from __future__ import annotations

import numpy as np

from ._common import warn
from ._exceptions import ReadError
from ._mesh import Mesh
from ._regions import Region

NODE_ID = "global:node_id"
CELL_ID = "global:cell_id"
PART = "partition:part"
_KINDS = ("point", "cell", "side")


def _node_ids(mesh):
    ids = mesh.point_data.get(NODE_ID)
    if ids is not None and len(ids) == len(mesh.points):
        return np.asarray(ids, dtype=np.int64)
    return np.arange(1, len(mesh.points) + 1, dtype=np.int64)


def _cell_ids(mesh):
    total = sum(len(cb.data) for cb in mesh.cells)
    blocks = mesh.cell_data.get(CELL_ID)
    if blocks is None or len(blocks) != len(mesh.cells):
        return np.arange(1, total + 1, dtype=np.int64)
    if any(len(a) != len(cb.data) for a, cb in zip(blocks, mesh.cells)):
        return np.arange(1, total + 1, dtype=np.int64)
    return np.concatenate([np.asarray(a, dtype=np.int64) for a in blocks] or [[]])


def _common(pieces, names_of, arrays_of, skip, dropped):
    """The names every piece carries with one dtype and row shape."""
    keep = []
    for name in sorted({n for m in pieces for n in names_of(m)} - set(skip)):
        first, ok = None, True
        for m in pieces:
            arrays = arrays_of(m, name)
            if not arrays or any(a is None for a in arrays):
                ok = False
                break
            for a in arrays:
                a = np.asarray(a)
                if first is None:
                    first = a
                elif a.dtype != first.dtype or a.shape[1:] != first.shape[1:]:
                    ok = False
        (keep if ok and first is not None else dropped).append(name)
    return keep


def merge_by_global_id(pieces, who="Exodus"):
    """One mesh from ``pieces`` (a list of :class:`Mesh`), merged by global id."""
    if not pieces:
        return Mesh(np.zeros((0, 3)), [])
    # --- points ----------------------------------------------------------------
    node_ids = [_node_ids(m) for m in pieces]
    first = {}
    for p, ids in enumerate(node_ids):
        for i, gid in enumerate(ids.tolist()):
            first.setdefault(gid, (p, i))
    gids = np.asarray(sorted(first), dtype=np.int64)
    node_index = {gid: k for k, gid in enumerate(gids.tolist())}
    src = [first[g] for g in gids.tolist()]
    dim = max(np.asarray(m.points).shape[1] for m in pieces)
    points = np.zeros((len(src), dim))
    for k, (p, i) in enumerate(src):
        row = np.asarray(pieces[p].points[i], dtype=np.float64)
        points[k, : len(row)] = row
    dropped = []
    point_data = {}
    for name in _common(
        pieces,
        lambda m: list(m.point_data),
        lambda m, n: [m.point_data.get(n)],
        [NODE_ID],
        dropped,
    ):
        arrays = [np.asarray(m.point_data[name]) for m in pieces]
        point_data[name] = (
            np.stack([arrays[p][i] for p, i in src]) if src else arrays[0][:0]
        )
    if not np.array_equal(gids, np.arange(1, len(gids) + 1)):
        point_data[NODE_ID] = gids

    # --- cells -----------------------------------------------------------------
    cell_ids = [_cell_ids(m) for m in pieces]
    keys, groups = [], []
    for p, m in enumerate(pieces):
        region_of = {}
        cell_regions = sorted(
            (r for r in m.regions if r.kind == "cell"),
            key=lambda r: (r.name, r.dim, r.tag),
        )
        for r in cell_regions:
            for e in np.asarray(r.entries, dtype=np.int64).ravel().tolist():
                region_of.setdefault(e, r.name)
        base = 0
        for b, cb in enumerate(m.cells):
            if not isinstance(cb.data, np.ndarray) or cb.data.ndim != 2:
                raise ReadError(
                    f"{who}: a piece's {cb.type} block is ragged, which the merge "
                    "by global id does not take"
                )
            key = (cb.type, region_of.get(base, ""))
            if key not in keys:
                keys.append(key)
                groups.append([])
            rows = groups[keys.index(key)]
            for r in range(len(cb.data)):
                rows.append((p, b, r, base + r, int(cell_ids[p][base + r])))
            base += len(cb.data)
    dropped_cells = []
    cell_names = _common(
        pieces,
        lambda m: list(m.cell_data),
        lambda m, n: (
            list(m.cell_data[n])
            if n in m.cell_data and len(m.cell_data[n]) == len(m.cells)
            else [None]
        ),
        [CELL_ID, PART],
        dropped_cells,
    )
    dropped += dropped_cells
    cell_index = {}
    cell_new = [np.full(len(ids), -1, dtype=np.int64) for ids in cell_ids]
    out_cells, out_data, parts, out_gids = [], {n: [] for n in cell_names}, [], []
    identity, nxt = True, 0
    # Groups by their smallest global id, so that their order is not that in which
    # the pieces happen to hold them; stable, as are the rows' among equal ids.
    ordered = sorted(
        ((key, sorted(rows, key=lambda r: r[4])) for key, rows in zip(keys, groups)),
        key=lambda group: group[1][0][4] if group[1] else 0,
    )
    for key, rows in ordered:
        kept = []
        for row in rows:
            if row[4] not in cell_index:
                cell_index[row[4]] = nxt
                nxt += 1
                kept.append(row)
            cell_new[row[0]][row[3]] = cell_index[row[4]]
        if not kept:
            continue
        width = pieces[kept[0][0]].cells[kept[0][1]].data.shape[1]
        conn = np.empty((len(kept), width), dtype=np.int64)
        for k, (p, b, r, _c, _g) in enumerate(kept):
            data = pieces[p].cells[b].data
            if data.shape[1] != width:
                raise ReadError(
                    f"{who}: two pieces' {key[0]} blocks have different node counts"
                )
            conn[k] = [node_index[int(node_ids[p][n])] for n in data[r]]
            identity = identity and kept[k][4] == cell_index[kept[k][4]] + 1
        out_cells.append((key[0], conn))
        for name in cell_names:
            out_data[name].append(
                np.stack(
                    [
                        np.asarray(pieces[p].cell_data[name][b])[r]
                        for p, b, r, _c, _g in kept
                    ]
                )
            )
        parts.append(np.asarray([row[0] for row in kept], dtype=np.int64))
        out_gids.append(np.asarray([row[4] for row in kept], dtype=np.int64))
    cell_data = dict(out_data)
    if out_cells:
        cell_data[PART] = parts
        if not identity:
            cell_data[CELL_ID] = out_gids
    for name in dropped:
        warn(f"{who}: '{name}' is not on every piece with one type and shape; dropped")

    # --- regions ---------------------------------------------------------------
    merged = {}
    for p, m in enumerate(pieces):
        for r in m.regions:
            key = (_KINDS.index(r.kind), r.name, r.dim, r.tag)
            entries = np.asarray(r.entries, dtype=np.int64)
            if r.kind == "point":
                mapped = [node_index[int(node_ids[p][e])] for e in entries.ravel()]
                merged.setdefault(key, []).append(np.asarray(mapped, dtype=np.int64))
            elif r.kind == "cell":
                merged.setdefault(key, []).append(cell_new[p][entries.ravel()])
            else:
                pairs = entries.reshape(-1, 2)
                merged.setdefault(key, []).append(
                    np.column_stack([cell_new[p][pairs[:, 0]], pairs[:, 1]])
                )
    regions = []
    for (kind, name, dim, tag), parts_ in sorted(merged.items()):
        if _KINDS[kind] == "side":
            entries = np.unique(np.concatenate(parts_).reshape(-1, 2), axis=0)
        else:
            entries = np.unique(np.concatenate(parts_))
        regions.append(Region(name, _KINDS[kind], entries, dim=dim, tag=tag))
    return Mesh(
        points,
        out_cells,
        point_data=point_data,
        cell_data=cell_data,
        field_data=dict(pieces[0].field_data),
        regions=regions,
    )
