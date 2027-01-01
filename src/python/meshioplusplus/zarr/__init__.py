from importlib.util import find_spec

from .. import _core
from .._fallback import core_declined
from .._files import is_buffer
from .._helpers import register_format
from .._interop import _emit
from .._physicsnemo_store import native_dim, numeric_mesh, retype
from ._zarr import DEFAULT_CHUNK_ROWS
from ._zarr import read as _py_read
from ._zarr import write as _py_write


def _has_twin() -> bool:
    """Whether zarr-python, which the twin is written over, is there to fall back to."""
    return find_spec("zarr") is not None


def read(filename):
    """Read a Zarr store written in the physicsnemo mesh layout.

    A Zarr v3 store with the codecs ``bytes``, ``zstd``, ``gzip``, ``crc32c`` and
    ``sharding_indexed`` needs no other package; any other codec and a Zarr v2 store are
    read through zarr-python (``pip install meshioplusplus[zarr]``).
    """
    if not is_buffer(filename, "r"):
        try:
            mesh, notes, retyped = _core.zarr_read(str(filename))
        except Exception as exc:
            if not core_declined(exc, "zarr", "read", filename) or not _has_twin():
                raise
        else:
            _emit("zarr", notes)
            return retype(mesh, retyped)
    return _py_read(filename)


def write(
    filename,
    mesh,
    *,
    manifold_dim="auto",
    float32=True,
    chunk_rows=DEFAULT_CHUNK_ROWS,
    zstd_level=3,
):
    """Write ``mesh`` as a Zarr v3 store in the physicsnemo mesh layout.

    ``manifold_dim``/``float32`` are :func:`meshioplusplus.pmsh.write`'s;
    ``chunk_rows``/``zstd_level`` are upstream's own chunk and compression
    policy, and ``zstd_level=0`` writes uncompressed (as does a build of the core
    without Zstandard when zarr-python is not installed either).
    """
    native = not is_buffer(filename, "w")
    if native and zstd_level > 0 and not _core.__has_zstd__:
        native = not _has_twin()
    if native:
        try:
            numeric, notes = numeric_mesh(mesh)
            notes += _core.zarr_write(
                str(filename),
                numeric,
                native_dim(manifold_dim),
                bool(float32),
                int(chunk_rows),
                int(zstd_level),
            )
        except Exception as exc:
            if not core_declined(exc, "zarr", "write", filename) or not _has_twin():
                raise
        else:
            _emit("zarr", notes)
            return
    _py_write(
        filename,
        mesh,
        manifold_dim=manifold_dim,
        float32=float32,
        chunk_rows=chunk_rows,
        zstd_level=zstd_level,
    )


register_format("zarr", [".zarr"], read, {"zarr": write})

__all__ = ["read", "write"]
