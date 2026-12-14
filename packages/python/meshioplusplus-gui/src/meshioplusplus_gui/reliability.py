"""Large-model proxies, bounded frame cache and desktop diagnostics (18.6.7).

Nothing here imports Qt or VTK directly (probes them safely inside
:func:`system_diagnostics`). Provides a decimated interaction proxy that maps
every proxy cell back to its full-resolution original cell ID, a bounded LRU
frame cache with revision-stamped cancellation rejecting stale/late loads and
releasing memory on close, and platform/provider diagnostics.
"""

from __future__ import annotations

import platform
import sys
from collections import OrderedDict
from dataclasses import dataclass
from typing import Any, Callable, Optional

import numpy as np

import meshioplusplus as mio

from .selections import _original_cell_ids


@dataclass
class DecimatedProxy:
    """Decimated display proxy preserving full-resolution original cell IDs."""

    proxy_mesh: Any
    proxy_to_full_cell: np.ndarray
    proxy_to_original_id: np.ndarray
    stride: int

    def resolve_pick(self, proxy_cell: int) -> tuple[int, int]:
        """Return ``(full_cell_index, original_cell_id)`` for ``proxy_cell``."""
        idx = int(proxy_cell)
        return int(self.proxy_to_full_cell[idx]), int(self.proxy_to_original_id[idx])


def build_decimated_proxy(mesh, max_cells: int = 500) -> DecimatedProxy:
    """Build a strided interaction proxy keeping <= ``max_cells`` cells with ID mapping."""
    n_cells = sum(len(b) for b in mesh.cells)
    orig = _original_cell_ids(mesh)
    stride = max(1, (n_cells + max_cells - 1) // max(1, max_cells))
    full_indices: list[int] = []
    proxy_blocks = []
    offset = 0
    for b in mesh.cells:
        data = np.asarray(b.data)
        kept = np.arange(0, len(b), stride, dtype=np.int64)
        if len(kept):
            proxy_blocks.append((b.type, data[kept].copy()))
            full_indices.extend((offset + kept).tolist())
        offset += len(b)
    proxy_mesh = mio.Mesh(np.asarray(mesh.points, dtype=float), proxy_blocks)
    full_arr = np.asarray(full_indices, dtype=np.int64)
    return DecimatedProxy(
        proxy_mesh=proxy_mesh,
        proxy_to_full_cell=full_arr,
        proxy_to_original_id=(
            orig[full_arr] if len(full_arr) else np.zeros(0, dtype=np.int64)
        ),
        stride=stride,
    )


class BoundedFrameCache:
    """Strict LRU frame cache with revision-stamped superseded-read rejection."""

    def __init__(self, max_frames: int = 3):
        if max_frames < 1:
            raise ValueError("max_frames must be >= 1")
        self.max_frames = int(max_frames)
        self._cache: OrderedDict[int, Any] = OrderedDict()
        self._revision: int = 0
        self.active_step: Optional[int] = None
        self.active_frame: Any = None
        self.rejected_late_count: int = 0

    def request_step(self, step: int) -> int:
        """Issue a new step request, superseding any earlier in-flight revision."""
        self._revision += 1
        return self._revision

    def deliver(self, step: int, revision: int, frame: Any) -> bool:
        """Accept ``frame`` only if ``revision`` matches the latest request; enforce LRU."""
        if revision != self._revision:
            self.rejected_late_count += 1
            return False
        self._cache[step] = frame
        self._cache.move_to_end(step)
        while len(self._cache) > self.max_frames:
            self._cache.popitem(last=False)
        self.active_step = step
        self.active_frame = frame
        return True

    def get_or_load(self, step: int, loader: Callable[[int], Any]) -> Any:
        rev = self.request_step(step)
        if step in self._cache:
            self._cache.move_to_end(step)
            self.active_step = step
            self.active_frame = self._cache[step]
            return self.active_frame
        frame = loader(step)
        self.deliver(step, rev, frame)
        return frame

    def __len__(self) -> int:
        return len(self._cache)

    def clear(self) -> None:
        """Release all cached grids (e.g. when closing a project)."""
        self._cache.clear()
        self.active_step = None
        self.active_frame = None


def system_diagnostics() -> dict[str, Any]:
    """Report Python, Qt, VTK and optional provider availability."""
    info: dict[str, Any] = {
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "meshioplusplus": getattr(mio, "__version__", "unknown"),
        "providers": {
            "occt": bool(getattr(mio, "__has_occt__", False)),
            "netgen": bool(getattr(mio, "__has_netgen__", False)),
            "mmg": bool(getattr(mio, "__has_mmg__", False)),
            "hdf5": bool(getattr(mio, "__has_hdf5__", False)),
            "netcdf": bool(getattr(mio, "__has_netcdf__", False)),
        },
    }
    try:
        import PySide6

        info["pyside6"] = getattr(PySide6, "__version__", "installed")
    except ImportError:
        info["pyside6"] = None
    try:
        import vtkmodules

        info["vtk"] = getattr(vtkmodules, "__version__", "installed")
    except ImportError:
        info["vtk"] = None
    return info
