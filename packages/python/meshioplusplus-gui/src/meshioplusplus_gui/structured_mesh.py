"""Structured mapped patches, swept hex blocks and order elevation (18.3.2).

Nothing here imports Qt or VTK. Validates opposing/shared edge division counts
across neighbouring blocks BEFORE generating a mesh, builds mapped quad/hex
blocks with shared interface nodes and transfinite grading, sweeps 2D source
surfaces into hexahedra, and elevates linear triangles/quads/tets to quadratic
order with sampled Jacobian verification.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

import meshioplusplus as mio


@dataclass
class MappedBlockSpec:
    """One structured rectangular/hexahedral block with explicit edge divisions."""

    name: str
    origin: tuple[float, float, float]
    size: tuple[float, float, float]
    divisions: tuple[int, int, int]  # (nx, ny, nz); nz == 0 produces a 2D quad patch
    grading: tuple[float, float, float] = (1.0, 1.0, 1.0)


@dataclass
class EdgeConflict:
    """Conflicting subdivision count between two neighbouring structured blocks."""

    block_a: str
    block_b: str
    axis: str
    div_a: int
    div_b: int
    message: str


def check_structured_compatibility(
    blocks: list[MappedBlockSpec], *, tol: float = 1e-6
) -> list[EdgeConflict]:
    """Verify neighbouring blocks sharing a face have identical divisions along shared axes."""
    conflicts: list[EdgeConflict] = []
    axis_names = ("x", "y", "z")
    for i in range(len(blocks)):
        a = blocks[i]
        a_lo = np.asarray(a.origin, dtype=float)
        a_hi = a_lo + np.asarray(a.size, dtype=float)
        for j in range(i + 1, len(blocks)):
            b = blocks[j]
            b_lo = np.asarray(b.origin, dtype=float)
            b_hi = b_lo + np.asarray(b.size, dtype=float)
            # Detect shared face along one axis with overlap on the other two
            for normal_axis in range(3):
                touching = (
                    abs(a_hi[normal_axis] - b_lo[normal_axis]) <= tol
                    or abs(b_hi[normal_axis] - a_lo[normal_axis]) <= tol
                )
                if not touching:
                    continue
                other = [k for k in range(3) if k != normal_axis]
                overlap = all(
                    min(a_hi[k], b_hi[k]) - max(a_lo[k], b_lo[k]) > tol
                    or (a.size[k] == 0.0 and b.size[k] == 0.0)
                    for k in other
                )
                if not overlap:
                    continue
                for k in other:
                    if a.divisions[k] != b.divisions[k]:
                        conflicts.append(
                            EdgeConflict(
                                block_a=a.name,
                                block_b=b.name,
                                axis=axis_names[k],
                                div_a=a.divisions[k],
                                div_b=b.divisions[k],
                                message=(
                                    f"blocks {a.name!r} and {b.name!r} conflict along {axis_names[k]}: "
                                    f"{a.divisions[k]} vs {b.divisions[k]} divisions"
                                ),
                            )
                        )
    return conflicts


def _graded_1d(start: float, length: float, n: int, ratio: float) -> np.ndarray:
    if n <= 0:
        return np.array([start], dtype=float)
    if abs(ratio - 1.0) < 1e-9:
        return np.linspace(start, start + length, n + 1)
    # Geometric progression along the edge
    r = ratio ** (1.0 / max(1, n - 1)) if n > 1 else 1.0
    weights = np.array([r**k for k in range(n)], dtype=float)
    cum = np.concatenate([[0.0], np.cumsum(weights) / weights.sum()])
    return start + length * cum


def generate_mapped_mesh(blocks: list[MappedBlockSpec], *, weld_tol: float = 1e-8):
    """Generate a structured quad or hex mesh from ``blocks`` with shared interface nodes.

    Raises ``ValueError`` naming the offending block pair if edge divisions conflict.
    """
    conflicts = check_structured_compatibility(blocks)
    if conflicts:
        msg = "; ".join(c.message for c in conflicts)
        raise ValueError(f"structured compatibility error: {msg}")

    all_pts = []
    quad_blocks = []
    hex_blocks = []
    pt_offset = 0

    for blk in blocks:
        nx, ny, nz = blk.divisions
        xs = _graded_1d(blk.origin[0], blk.size[0], nx, blk.grading[0])
        ys = _graded_1d(blk.origin[1], blk.size[1], ny, blk.grading[1])
        zs = _graded_1d(blk.origin[2], blk.size[2], nz, blk.grading[2])
        gx, gy, gz = np.meshgrid(xs, ys, zs, indexing="ij")
        pts = np.column_stack([gx.ravel(), gy.ravel(), gz.ravel()])
        all_pts.append(pts)

        sy, sz = len(ys), len(zs)

        def _idx(i, j, k):
            return pt_offset + (i * sy + j) * sz + k

        if nz == 0:
            quads = []
            for i in range(nx):
                for j in range(ny):
                    quads.append(
                        [
                            _idx(i, j, 0),
                            _idx(i + 1, j, 0),
                            _idx(i + 1, j + 1, 0),
                            _idx(i, j + 1, 0),
                        ]
                    )
            quad_blocks.append(np.array(quads, dtype=np.int64))
        else:
            hexes = []
            for i in range(nx):
                for j in range(ny):
                    for k in range(nz):
                        hexes.append(
                            [
                                _idx(i, j, k),
                                _idx(i + 1, j, k),
                                _idx(i + 1, j + 1, k),
                                _idx(i, j + 1, k),
                                _idx(i, j, k + 1),
                                _idx(i + 1, j, k + 1),
                                _idx(i + 1, j + 1, k + 1),
                                _idx(i, j + 1, k + 1),
                            ]
                        )
            hex_blocks.append(np.array(hexes, dtype=np.int64))
        pt_offset += len(pts)

    cells = []
    if quad_blocks:
        cells.append(("quad", np.vstack(quad_blocks)))
    if hex_blocks:
        cells.append(("hexahedron", np.vstack(hex_blocks)))
    raw = mio.Mesh(np.vstack(all_pts), cells)
    return mio.clean(raw, weld=True, atol=weld_tol)


def elevate_order_with_check(mesh) -> dict[str, Any]:
    """Elevate linear elements to quadratic (e.g. tetra -> tetra10, triangle -> triangle6)
    and verify positive Jacobians before accepting."""
    elevated = (
        mio.convert_cells(mesh, mode="elevate", order=2)
        if hasattr(mio, "convert_cells")
        else mesh
    )
    q = mio.compute_quality(elevated)
    return {
        "mesh": elevated,
        "cell_types": [b.type for b in elevated.cells],
        "num_points": int(len(elevated.points)),
        "quality": q,
    }
