"""What is under the cursor: one cell, its nearest point and their values.

No Qt or VTK: :meth:`~.render.Scene.query` finds the cell a click hits and
this module describes it from the mesh itself, so the numbers are the
document's own (not the copy drawn on screen).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Optional

import numpy as np


@dataclass
class EntityReadout:
    """One cell of a document and the point of it nearest a picked position."""

    document: str
    cell: int  #: global, block-major cell index
    block: int
    local: int  #: index within ``block``
    cell_type: str
    point: int  #: the cell's point nearest ``position``
    position: tuple[float, float, float]
    point_values: dict[str, Any] = field(default_factory=dict)
    cell_values: dict[str, Any] = field(default_factory=dict)
    #: The IDs shown for the cell and point: the reader's original IDs when
    #: the mesh carries them, else 1-based numbers (see results_display).
    cell_id: Optional[int] = None
    point_id: Optional[int] = None

    def summary(self, limit: int = 4) -> str:
        """One line for a status bar: ids first, then up to ``limit`` values."""
        x, y, z = self.position
        cell_id = self.cell + 1 if self.cell_id is None else self.cell_id
        point_id = self.point + 1 if self.point_id is None else self.point_id
        parts = [
            f"{self.document}: cell {cell_id} ({self.cell_type}, block {self.block})",
            f"node {point_id}",
            f"at ({x:.4g}, {y:.4g}, {z:.4g})",
        ]
        values = [
            *(f"{k}={_format(v)}" for k, v in self.point_values.items()),
            *(f"{k}={_format(v)}" for k, v in self.cell_values.items()),
        ]
        if len(values) > limit:
            values = values[:limit] + [f"+{len(values) - limit} more"]
        return "  •  ".join(parts + values)


def _format(value) -> str:
    arr = np.asarray(value)
    if arr.ndim == 0:
        return f"{arr.item():.6g}" if arr.dtype.kind in "fc" else str(arr.item())
    if arr.size <= 3:
        return "(" + ", ".join(f"{v:.4g}" for v in arr.ravel().tolist()) + ")"
    return f"<{arr.shape} {arr.dtype}>"


def _cell_points(row) -> np.ndarray:
    # A polyhedron row is a list of faces of different lengths.
    try:
        return np.asarray(row, dtype=np.int64).ravel()
    except ValueError:
        return np.unique(
            np.concatenate([np.asarray(f, dtype=np.int64).ravel() for f in row])
        )


def _locate(mesh, cell: int) -> tuple[int, int]:
    offset = 0
    for index, block in enumerate(mesh.cells):
        if cell < offset + len(block):
            return index, cell - offset
        offset += len(block)
    raise IndexError(f"cell {cell} outside the mesh's {offset} cells")


def describe(
    mesh, document: str, cell: int, position: Optional[tuple] = None
) -> EntityReadout:
    """Describe cell ``cell`` (global, block-major) of ``mesh``.

    The point reported is the cell's point nearest ``position`` (the picked
    world position), or its first point without one. Field values are read
    from ``mesh.point_data`` and ``mesh.cell_data`` at that point and cell.
    """
    block_index, local = _locate(mesh, int(cell))
    block = mesh.cells[block_index]
    points = np.asarray(mesh.points, dtype=float)
    conn = _cell_points(block.data[local])
    if position is None or len(conn) == 0:
        point = int(conn[0]) if len(conn) else -1
        pos = points[point] if point >= 0 else np.zeros(points.shape[1])
    else:
        target = np.zeros(points.shape[1])
        target[:] = np.asarray(position, dtype=float)[: points.shape[1]]
        dist = np.linalg.norm(points[conn] - target, axis=1)
        point = int(conn[int(np.argmin(dist))])
        pos = np.asarray(position, dtype=float)
    pos3 = tuple(
        float(v) for v in np.pad(np.asarray(pos)[:3], (0, max(0, 3 - len(pos))))
    )
    point_values = (
        {
            name: np.asarray(values)[point]
            for name, values in sorted(mesh.point_data.items())
        }
        if point >= 0
        else {}
    )
    cell_values = {}
    for name, blocks in sorted(mesh.cell_data.items()):
        if len(blocks) == len(mesh.cells):
            cell_values[name] = np.asarray(blocks[block_index])[local]
    from .results_display import entity_ids

    return EntityReadout(
        cell_id=int(entity_ids(mesh, "cell")[int(cell)]),
        point_id=int(entity_ids(mesh, "node")[point]) if point >= 0 else None,
        document=document,
        cell=int(cell),
        block=block_index,
        local=int(local),
        cell_type=str(block.type),
        point=point,
        position=pos3,
        point_values=point_values,
        cell_values=cell_values,
    )
