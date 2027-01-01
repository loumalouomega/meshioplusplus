from .. import _core
from .._fallback import core_declined
from .._files import is_buffer
from .._helpers import register_format
from .._interop import _emit
from .._physicsnemo_store import native_dim, numeric_mesh
from ._pmsh import read as _py_read
from ._pmsh import write as _py_write

# `read` is the Python twin on purpose: it maps the blobs copy-on-write, so a store costs
# nothing until its arrays are touched, and the core would copy them. The native reader
# (`_core.pmsh_read`) serves the other languages, and the tests hold the two equal.
read = _py_read


def write(filename, mesh, *, manifold_dim="auto", float32=True):
    """Write ``mesh`` as a ``.pmsh`` directory.

    ``manifold_dim`` selects the one simplex kind the target holds
    (``"auto"`` = the highest dimension present); non-simplex cells at that
    dimension are tessellated and everything the target cannot hold is
    dropped **with a warning**. ``float32`` follows the upstream convention
    for point coordinates; cells are always int64.
    """
    if not is_buffer(filename, "w"):
        try:
            numeric, notes = numeric_mesh(mesh)
            notes += _core.pmsh_write(
                str(filename), numeric, native_dim(manifold_dim), bool(float32)
            )
        except Exception as exc:
            if not core_declined(exc, "pmsh", "write", filename):
                raise
        else:
            _emit("pmsh", notes)
            return
    _py_write(filename, mesh, manifold_dim=manifold_dim, float32=float32)


register_format("pmsh", [".pmsh"], read, {"pmsh": write})

__all__ = ["read", "write"]
