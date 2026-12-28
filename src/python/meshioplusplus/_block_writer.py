"""Writing one mesh a slice at a time, without ever holding it whole."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np

from ._hull import _core_op

__all__ = ["BlockWriter"]

# Whatever the format's own writer does (BlockWriterOptions::kDefaultGzip).
_DEFAULT_GZIP = -2


def _array_specs(arrays):
    """``{name: dtype}`` or ``{name: (dtype, row_shape)}`` as the core's triples."""
    out = []
    for name, spec in (arrays or {}).items():
        dtype, shape = spec if isinstance(spec, tuple) else (spec, ())
        shape = (shape,) if np.isscalar(shape) else shape
        out.append((name, np.dtype(dtype), [int(n) for n in shape]))
    return out


class BlockWriter:
    """Writes a mesh whose arrays arrive in slices (see ``doc/streaming_writer.md``).

    The counts, cell types and dtypes come first, the values afterwards in slices
    of any size, so a file far larger than memory can be written. The slices come
    in the file's order: the points, the cells block by block, the point data by
    name in sorted order, then the cell data by name in sorted order and, within a
    name, block by block. A ``vtkhdf``, ``vtu`` or ``xdmf`` file is byte for byte
    the one the whole-mesh native writer makes.

    ``cells`` lists the blocks as ``(type, count)`` or ``(type, count, dtype)``;
    ``point_data`` and ``cell_data`` map a name to its dtype, or to ``(dtype,
    row_shape)`` for a vector or tensor. ``regions`` are :class:`Region` objects.
    ``codec`` is ``vtu``'s block compression, ``gzip_level`` (0 to 9, -1 for none)
    and ``data_format`` (``"HDF"`` or ``"Binary"``) ``xdmf``'s, the level also
    ``vtkhdf``'s; an option the format has no use for is an error.

    Use it as a context manager: a body that completes finishes the file, one that
    raises removes it. ::

        with BlockWriter("big.vtkhdf", n_points, [("tetra", n_cells)],
                         point_data={"T": "float64"}) as w:
            for xyz in point_slices():
                w.write_points(xyz)
            for conn in cell_slices():
                w.write_cells(0, conn)
            for values in value_slices():
                w.write_point_data("T", values)
    """

    def __init__(
        self,
        path,
        num_points,
        cells,
        *,
        point_dim=3,
        point_dtype="float64",
        point_data=None,
        cell_data=None,
        regions=None,
        field_data=None,
        file_format=None,
        codec="none",
        gzip_level=None,
        data_format=None,
    ):
        cls = _core_op("BlockWriter")
        blocks = []
        for block in cells:
            cell_type, count, *dtype = block
            blocks.append((cell_type, int(count), np.dtype(*dtype or ["int64"])))
        self._core = cls(
            str(path),
            file_format or "",
            int(num_points),
            int(point_dim),
            np.dtype(point_dtype),
            blocks,
            _array_specs(point_data),
            _array_specs(cell_data),
            SimpleNamespace(regions=list(regions or [])),
            dict(field_data or {}),
            codec or "none",
            _DEFAULT_GZIP if gzip_level is None else int(gzip_level),
            data_format or "",
        )

    def write_points(self, rows):
        """The next points, ``(n, point_dim)`` of the declared dtype."""
        self._core.write_points(rows)

    def write_cells(self, block, rows):
        """The next cells of a block, ``(n, nodes per cell)`` point indices."""
        self._core.write_cells(int(block), rows)

    def write_point_data(self, name, rows):
        """The next rows of a point data array."""
        self._core.write_point_data(name, rows)

    def write_cell_data(self, name, block, rows):
        """The next rows of a cell data array on one block."""
        self._core.write_cell_data(name, int(block), rows)

    def finish(self):
        """Complete the file. Raises, naming what is missing, while rows are."""
        self._core.finish()

    def abandon(self):
        """Give an unfinished file up, removing what was written of it."""
        self._core.abandon()

    @property
    def finished(self):
        return self._core.finished

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        if exc_type is None:
            try:
                self.finish()
            finally:
                self.abandon()  # a no-op on a finished file
        else:
            self.abandon()
        return False
