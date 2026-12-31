"""What a reader may allocate for data the file does not hold byte for byte.

The Python twin of ``detail/read_limits.hpp``: a compressed file, an HDF5 dataset whose
chunks were never written or a virtual dataset can stand for terabytes in a few
kilobytes. Such data may expand to ``max(FLOOR, RATIO * stored)`` bytes, or to
``MESHIOPLUSPLUS_MAX_READ_ALLOC_MB`` MiB when that is set (0 for no limit). A file named
inside an HDF5 file is opened only when it lies in that file's directory or below, unless
``MESHIOPLUSPLUS_ALLOW_EXTERNAL_LINKS=1``.
"""

from __future__ import annotations

import os
import zlib

import numpy as np

from ._exceptions import ReadError

FLOOR = 256 << 20
#: Just over what deflate can reach (1032).
RATIO = 1100

_ALLOC = "MESHIOPLUSPLUS_MAX_READ_ALLOC_MB"
_LINKS = "MESHIOPLUSPLUS_ALLOW_EXTERNAL_LINKS"
_CHUNK = 1 << 20
_READ = 1 << 24


def expansion_limit(stored: int) -> int:
    """The most bytes that ``stored`` bytes of a file may expand to."""
    text = os.environ.get(_ALLOC, "")
    if text.isdigit():
        return int(text) << 20 if int(text) else 1 << 64
    return max(FLOOR, RATIO * stored)


def check_expansion(expanded: int, stored: int, what: str) -> None:
    """Raise :class:`ReadError` when ``expanded`` is past ``expansion_limit(stored)``."""
    limit = expansion_limit(stored)
    if expanded > limit:
        raise ReadError(
            f"meshio++: {what} expands past the {limit >> 20} MiB allowed for its stored "
            f"size; set {_ALLOC} to a larger number of MiB to read it anyway"
        )


def _grow(out: bytearray, piece: bytes, stored: int, what: str) -> None:
    check_expansion(len(out) + len(piece), stored, what)
    out += piece


def inflate(data, wbits: int = 15, what: str = "zlib data"):
    """One deflate stream at the start of ``data``: its bytes and the bytes after it, or
    ``None`` in place of those when it is truncated. A damaged stream is a ``zlib.error``.
    """
    stream = zlib.decompressobj(wbits)
    out = bytearray()
    piece = data
    while not stream.eof:
        got = stream.decompress(piece, _CHUNK)
        _grow(out, got, len(data), what)
        piece = stream.unconsumed_tail
        if not got and not piece and not stream.eof:
            return bytes(out), None
    return bytes(out), stream.unused_data


def _members(data, make, what: str) -> bytes:
    """Every member of a ``.bz2`` or ``.xz`` file, one after the other."""
    out = bytearray()
    rest = data
    while rest:
        stream = make()
        piece = rest
        while not stream.eof:
            got = stream.decompress(piece, _CHUNK)
            _grow(out, got, len(data), what)
            piece = b""
            if not got and stream.needs_input:
                raise EOFError("the stream is truncated")
        rest = stream.unused_data
        # xz pads its streams with zeros.
        if not rest.strip(b"\0"):
            break
    return bytes(out)


def gunzip(data) -> bytes:
    """Every member of a gzip file (trailing zeros are padding)."""
    out = bytearray()
    rest = data
    while rest:
        piece, after = inflate(rest, 31, "gzip data")
        if after is None:
            raise EOFError("the stream is truncated")
        _grow(out, piece, len(data), "gzip data")
        rest = after if after.strip(b"\0") else b""
    return bytes(out)


def bunzip2(data) -> bytes:
    import bz2

    return _members(data, bz2.BZ2Decompressor, "bzip2 data")


def unxz(data) -> bytes:
    import lzma

    return _members(data, lzma.LZMADecompressor, "xz data")


def unzstd(data, what: str = "zstd data") -> bytes:
    """Every frame of ``data``, with the ``zstandard`` package (``ImportError`` without).

    Its stream reader takes a truncated frame for a finished one, hence the frame
    objects; they cannot bound one call's output, hence the short slices.
    """
    import zstandard

    out = bytearray()
    rest = memoryview(data)
    while len(rest):
        frame = zstandard.ZstdDecompressor().decompressobj()
        at = 0
        while not frame.eof:
            if at >= len(rest):
                raise EOFError("the stream is truncated")
            try:
                got = frame.decompress(rest[at : at + 2048])
            except zstandard.ZstdError as exc:
                raise ValueError(str(exc)) from None
            _grow(out, got, len(data), what)
            at += 2048
        rest = rest[min(at, len(rest)) - len(frame.unused_data) :]
    return bytes(out)


def drain(reader, stored: int, what: str) -> bytes:
    """Everything a decompressing file object gives, piece by piece."""
    out = bytearray()
    while True:
        piece = reader.read(_CHUNK)
        if not piece:
            return bytes(out)
        _grow(out, piece, stored, what)


def _file_size(f):
    """The bytes behind an open file, or ``None`` when it cannot say."""
    try:
        return os.fstat(f.fileno()).st_size
    except (AttributeError, OSError, ValueError):
        pass
    value = getattr(f, "getvalue", None)
    return len(value()) if value is not None else None


def check_count(count, available, what: str, width: int = 1) -> int:
    """``count`` items of a header, refused when they cannot fit: each takes ``width``
    bytes at least of ``available`` (a size, or an open file)."""
    count = int(count)
    size = available if isinstance(available, int) else _file_size(available)
    if count < 0 or (size is not None and count * width > size):
        raise ReadError(
            f"meshio++: a header declares {count} {what}, more than the file can hold"
        )
    return count


def fromfile(f, dtype=float, count=-1, sep=""):
    """``numpy.fromfile``, which allocates ``count`` items before it reads one, for a
    ``count`` that comes from the file."""
    if count != -1:
        count = check_count(count, f, "values", 1 if sep else np.dtype(dtype).itemsize)
    return np.fromfile(f, dtype=dtype, count=count, sep=sep)


def read_bytes(f, count) -> bytes:
    """``f.read(count)`` (fewer at the end of the file) for a ``count`` that comes from
    the file: ``read`` allocates all of it first."""
    left = int(count)
    if left <= _READ:
        return f.read(max(left, 0))
    parts = []
    while left > 0:
        piece = f.read(min(left, _READ))
        if not piece:
            break
        parts.append(piece)
        left -= len(piece)
    return b"".join(parts)


class Numbering:
    """The position of each id of a list, for ids that come from a file: an array over
    the ids when they are dense, a sorted search when they are not."""

    def __init__(self, ids):
        ids = np.asarray(ids, dtype=np.int64).reshape(-1)
        self._size = int(ids.max()) + 1 if len(ids) else 0
        if self._size <= 16 * len(ids) + (1 << 20):
            self._dense = np.full(self._size, -1, dtype=np.int64)
            self._dense[ids] = np.arange(len(ids), dtype=np.int64)
            return
        self._dense = None
        self._order = np.argsort(ids, kind="stable")
        self._ids = ids[self._order]

    def __call__(self, ids):
        """The positions of ``ids``, -1 for one the list does not hold."""
        ids = np.asarray(ids, dtype=np.int64)
        out = np.full(ids.shape, -1, dtype=np.int64)
        known = (ids >= 0) & (ids < self._size)
        if self._dense is not None:
            out[known] = self._dense[ids[known]]
            return out
        # The last of equal ids wins, as in the array.
        at = np.searchsorted(self._ids, ids, side="right") - 1
        known &= at >= 0
        known[known] = self._ids[at[known]] == ids[known]
        out[known] = self._order[at[known]]
        return out


def external_file_allowed(file: str, target: str) -> bool:
    """Whether ``target``, a file named inside ``file``, may be opened: it lies in the
    directory of ``file`` or below. An absolute name that does not exist is allowed too:
    HDF5 then looks for its last component beside ``file``."""
    if os.environ.get(_LINKS) == "1":
        return True
    if os.path.isabs(target) and not os.path.exists(target):
        return True
    base = os.path.dirname(os.path.realpath(file))
    full = os.path.realpath(os.path.join(base, target))
    return full == base or full.startswith(base.rstrip(os.sep) + os.sep)


def _source(file: str, target: str) -> int:
    """The size of ``target`` (0 when absent), or a refusal."""
    if not external_file_allowed(file, target):
        raise ReadError(
            f"meshio++: '{file}' refers to '{target}', outside its own directory; set "
            f"{_LINKS}=1 to follow it"
        )
    path = os.path.join(os.path.dirname(file), target)
    return os.path.getsize(path) if os.path.isfile(path) else 0


def _check_dataset(dset, file: str) -> None:
    import h5py

    if h5py.check_vlen_dtype(dset.dtype) is not None or dset.shape is None:
        return
    stored = dset.id.get_storage_size()
    if dset.is_virtual:
        names = {s.file_name for s in dset.virtual_sources()}
        stored += sum(
            os.path.getsize(file) if n == "." and os.path.isfile(file) else 0
            for n in names
        )
        stored += sum(_source(file, n) for n in names if n != ".")
    elif dset.external:
        stored += sum(_source(file, n) for n in {e[0] for e in dset.external})
    check_expansion(
        dset.size * dset.dtype.itemsize, stored, f"HDF5 dataset '{dset.name}'"
    )


def open_hdf5(filename):
    """``h5py.File(filename, "r")``, refused when one of its links or datasets reaches
    outside the file's directory or stands for far more than is stored."""
    import h5py

    f = h5py.File(filename, "r")
    try:
        _check_hdf5(f)
    except ReadError:
        f.close()
        raise
    return f


def _check_hdf5(f) -> None:
    import h5py

    file = f.filename if isinstance(f.filename, str) else os.fsdecode(f.filename)
    targets = []

    def link(name, info):
        if info.type == h5py.h5l.TYPE_EXTERNAL:
            targets.append(f.id.links.get_val(name)[0])

    refusal = []

    def item(_, obj):
        if isinstance(obj, h5py.Dataset):
            try:
                _check_dataset(obj, file)
            except ReadError as exc:
                refusal.append(exc)
                return True
        return None

    try:
        f.id.links.visit(link, info=True)
        for target in targets:
            _source(file, os.fsdecode(target))
        f.visititems(item)
    except (OSError, RuntimeError, KeyError, ValueError, TypeError):
        # A damaged file: the reader says what is wrong with what it needs.
        return
    if refusal:
        raise refusal[0]


def check_netcdf(nc, filename) -> None:
    """Every dimension and variable of an open ``netCDF4.Dataset`` against the file's
    size. A dimension counts eight bytes an entry, as in the core."""
    stored = os.path.getsize(filename)
    for name, dim in nc.dimensions.items():
        check_expansion(8 * len(dim), stored, f"netCDF dimension '{name}'")
    for name, var in nc.variables.items():
        size = getattr(var.dtype, "itemsize", 1)
        for n in var.shape:
            size *= int(n)
        check_expansion(size, stored, f"netCDF variable '{name}'")


def open_netcdf(filename):
    """``netCDF4.Dataset(filename)`` with the checks of :func:`open_hdf5`."""
    import netCDF4

    filename = os.fspath(filename)
    try:
        import h5py

        if h5py.is_hdf5(filename):
            with h5py.File(filename, "r") as f:
                _check_hdf5(f)
    except (ImportError, OSError):
        pass
    nc = netCDF4.Dataset(filename, "r")
    try:
        check_netcdf(nc, filename)
    except ReadError:
        nc.close()
        raise
    return nc
