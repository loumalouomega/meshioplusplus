from .. import _core
from .._exceptions import WriteError
from .._fallback import core_declined
from .._files import is_buffer
from .._helpers import register_format
from .._vtk_codecs import CPP_CODECS, cpp_codec_ok
from ._vtu import read as _py_read
from ._vtu import write as _py_write


def read(filename, points_only=False, arrays=None):
    """Read a VTU file.

    Uses the C++ core, falling back to the reference Python reader for what
    this build's core does not handle (a codec it was built without, such as
    lzma) and for buffers.
    """
    # points_only/arrays reach the C++ reader, which skips the unwanted
    # <DataArray>/section bodies outright. The Python fallback below has no
    # selective support, so _helpers.read trims its result instead -- same
    # answer, just without the saving.
    if not is_buffer(filename, "r"):
        try:
            return _core.vtu_read(str(filename), points_only=points_only, arrays=arrays)
        except Exception as exc:
            if not core_declined(exc, "vtu", "read", filename):
                raise
    return _py_read(filename)


def write(
    filename,
    mesh,
    binary=True,
    compression="zlib",
    header_type=None,
    appended=False,
    share_faces=False,
):
    """Write a VTU file.

    Uses the C++ core for the cases it supports (ASCII and binary, the latter
    uncompressed or zlib-compressed, polyhedra included, written to a real file
    path) and otherwise falls back to the reference Python writer. The
    fallback also catches any limitation hit by the C++ path, so behaviour is
    identical to the pure-Python implementation.

    ``appended=True`` (since v16.21.0) writes every piece array into one raw
    ``<AppendedData>`` section -- binary, with no base64 -- compressed with
    ``compression`` as usual. It needs ``binary=True``.

    ``share_faces=True`` (since v24.0.0) stores a face of two polyhedra once, in
    the four-array layout of VTK XML 2.5. The file is smaller, but older VTK
    readers do not know the layout. A mesh without polyhedra is written as usual.
    """
    if appended and not binary:
        raise WriteError(
            "VTU: appended data is binary; appended=True needs binary=True"
        )
    # zstd/lz4 reach the C++ writer when this build has them; otherwise the
    # Python reference path handles it (needing the `codecs` extra), so a
    # request never silently degrades to a different codec.
    if cpp_codec_ok(compression, header_type) and not is_buffer(filename, "w"):
        try:
            if appended:
                _core.vtu_write_appended(
                    str(filename), mesh, CPP_CODECS[compression], share_faces
                )
            else:
                _core.vtu_write_codec(
                    str(filename), mesh, binary, CPP_CODECS[compression], share_faces
                )
            return
        except Exception as exc:
            if not core_declined(exc, "vtu", "write", filename):
                raise
    return _py_write(
        filename,
        mesh,
        binary=binary,
        compression=compression,
        header_type=header_type,
        appended=appended,
        share_faces=share_faces,
    )


register_format("vtu", [".vtu"], read, {"vtu": write})

__all__ = ["read", "write"]
