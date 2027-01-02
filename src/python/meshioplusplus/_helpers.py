from __future__ import annotations

import importlib
import logging
import os
import sys
import threading
from pathlib import Path
from typing import Any, Callable, Iterable, Mapping, Sequence, Union

import numpy as np
from numpy.typing import ArrayLike

from ._common import num_nodes_per_cell, warn
from ._exceptions import ReadError, WriteError
from ._files import (
    is_binout_filename,
    is_buffer,
    is_d3plot_filename,
    is_d3plot_member,
    is_nemesis_member,
    is_radioss_anim_filename,
    is_radioss_th_filename,
    is_z88_filename,
)
from ._format_table import (
    ALL_MODULES,
    EXTENSION_MODULES,
    FORMAT_MODULES,
    READER_NAMES,
    WRITER_NAMES,
)
from ._mesh import CellBlock, Mesh

_LOG = logging.getLogger("meshioplusplus")
_REGISTRY_LOCK = threading.RLock()


def _load_format(module: str) -> None:
    """Import one format subpackage, which registers its formats (once)."""
    with _REGISTRY_LOCK:
        if f"{__package__}.{module}" not in sys.modules:
            importlib.import_module(f".{module}", __package__)


def _ensure_plugins() -> None:
    """Register the installed third-party formats (the ``meshioplusplus.formats``
    entry points, roadmap 7.1.3) on the first use of the registry."""
    from ._plugins import _format_state, load_format_plugins

    with _REGISTRY_LOCK:
        if not _format_state["done"]:
            load_format_plugins()  # type: ignore[no-untyped-call]


def _load_all() -> None:
    """Import every format subpackage in the static table (``_format_table``)."""
    global _ALL_LOADED
    with _REGISTRY_LOCK:
        _ensure_plugins()
        if _ALL_LOADED:
            return
        for module in ALL_MODULES:
            _load_format(module)
        _ALL_LOADED = True


_ALL_LOADED = False


class _Registry(dict[str, Any]):
    """A format registry that is complete whenever it is read.

    Format subpackages register themselves when they are imported, and
    ``import meshioplusplus`` no longer imports them all. Every public read of
    one of the three registries below therefore imports the rest first, so
    ``formats()``, a CLI's ``choices`` or a plugin enumerating ``reader_map``
    sees every format as before. ``read`` and ``write`` do not go through
    these methods: they load only the format a path or name selects
    (``_ensure_extension``, ``_ensure_format``) and read the dict directly.
    Registering and writing are not wrapped, so a format subpackage can fill
    the registry while it is being loaded.
    """

    __slots__ = ()


def _loading(name: str) -> Callable[..., Any]:
    method = getattr(dict, name)

    def wrapper(self: _Registry, *args: Any, **kwargs: Any) -> Any:
        _load_all()
        return method(self, *args, **kwargs)

    wrapper.__name__ = name
    wrapper.__doc__ = method.__doc__
    return wrapper


for _name in (
    "__contains__",
    "__eq__",
    "__getitem__",
    "__iter__",
    "__len__",
    "__repr__",
    "copy",
    "get",
    "items",
    "keys",
    "pop",
    "values",
):
    setattr(_Registry, _name, _loading(_name))
del _name

# ``__eq__`` without ``__hash__`` is unhashable, as dict itself is.
_Registry.__hash__ = None

extension_to_filetypes = _Registry()
reader_map = _Registry()
_writer_map = _Registry()


def _ensure_extension(ext: str) -> None:
    """Load the format subpackages that register ``ext`` (a dotted, lowercase
    suffix), so the registry can be read directly afterwards."""
    _ensure_plugins()
    for module in EXTENSION_MODULES.get(ext, ()):
        _load_format(module)


def _ensure_format(name: str) -> None:
    """Load the format subpackage that registers the format or writer ``name``."""
    _ensure_plugins()
    module = FORMAT_MODULES.get(name)
    if module is not None:
        _load_format(module)


def _registered_names(registry: dict[str, Any], built_in: tuple[str, ...]) -> list[str]:
    """``sorted(registry)`` without importing every format subpackage first.

    The built-in names come from the generated table; the installed plugins
    register into the dict itself, so its keys are added. Once everything is
    loaded the dict alone is the answer (a ``deregister_format`` is honoured).
    """
    _ensure_plugins()
    if _ALL_LOADED:
        return sorted(dict.keys(registry))
    return sorted(set(built_in).union(dict.keys(registry)))


def _reader_names() -> list[str]:
    """Every readable format name, sorted (a CLI's ``--input-format`` choices)."""
    return _registered_names(reader_map, READER_NAMES)


def _writer_names() -> list[str]:
    """Every writer name, sorted (a CLI's ``--output-format`` choices)."""
    return _registered_names(_writer_map, WRITER_NAMES)


def _get_reader(name: str) -> Union[Callable[..., Mesh], None]:
    """The reader registered as ``name``, or ``None``; loads only its format."""
    _ensure_format(name)
    return dict.get(reader_map, name)


def _get_writer(name: str) -> Union[Callable[..., Any], None]:
    """The writer registered as ``name``, or ``None``; loads only its format."""
    _ensure_format(name)
    return dict.get(_writer_map, name)


# Formats spread across sibling files, which a single in-memory buffer cannot
# serve. "gid"'s ascii flavour writes a `.post.msh`/`.post.res` pair; its
# binary/hdf5 flavours are single-file, but the buffer path cannot express a
# flavour choice, so the format as a whole is excluded here, same as the
# other three.
#
# "pmsh" and "zarr" are directory stores (many files under one path, the
# `openfoam` shape) and "usd" hands its path to a pxr layer, which opens the
# file itself -- none of the three can be given a buffer either.
_MULTIFILE_FORMATS = (
    "tetgen",
    "triangle",
    "ensight",
    "gid",
    "pmsh",
    "zarr",
    "elmer",
    "amrex",
    "usd",
    # An index whose piece paths resolve against its own directory, which a
    # buffer does not have.
    "pvd",
    "pvtu",
    "pvtp",
    "vtpd",
    "vtpc",
    # A DOLFINx VTX `.bp` is a directory ADIOS2 opens itself.
    "vtx",
)


def formats() -> dict[str, Any]:
    """What this build can read and write, and which extension implies which.

    ``{"readable": [...], "writable": [...], "extensions": {".stl": ["stl"], ...}}``
    — all sorted, and the extension keys carry their leading dot.

    Public because a file dialog needs exactly this and the registries backing
    it are private; the Blender add-on and the ParaView plugin call it.
    """
    return {
        "readable": sorted(reader_map),
        "writable": sorted(_writer_map),
        "extensions": {
            ext: list(fmts) for ext, fmts in sorted(extension_to_filetypes.items())
        },
    }


# The order in which the formats sharing an extension are tried, for the six
# extensions more than one format claims. It used to be an accident of import
# order (``_cli`` came first in the package's ``from . import (...)`` and pulled
# its formats in ahead of the alphabetical list), which is what kept ``.msh`` at
# ansys, gmsh, freefem: Gmsh files are by far the commonest, so they must not
# first be handed to FreeFEM. Pinned here so no import order can change it;
# ``register_format`` inserts by this rank, and a format not named here (a
# third-party one) goes after those that are, in the order it registered.
_EXTENSION_PRIORITY: dict[str, tuple[str, ...]] = {
    ".dat": ("marc", "tecplot"),
    ".ele": ("tetgen", "triangle"),
    ".g": ("exodus", "plot3d"),
    ".inp": ("abaqus", "ansysInp"),
    ".mesh": ("medit", "mfem"),
    ".msh": ("ansys", "gmsh", "freefem"),
    ".node": ("tetgen", "triangle"),
}


def register_format(
    format_name: str,
    extensions: list[str],
    reader: Union[Callable[..., Mesh], None],
    writer_map: Mapping[str, Callable[..., Any]],
) -> None:
    # ``dict`` methods throughout: a registry read through its own methods would
    # import every format, and this runs while one is being imported.
    with _REGISTRY_LOCK:
        for ext in extensions:
            if not dict.__contains__(extension_to_filetypes, ext):
                extension_to_filetypes[ext] = []
            names = dict.__getitem__(extension_to_filetypes, ext)
            names.append(format_name)
            order = _EXTENSION_PRIORITY.get(ext)
            if order is not None and len(names) > 1:
                # Stable, so formats outside the pin keep their arrival order.
                names.sort(key=lambda n: order.index(n) if n in order else len(order))

        if reader is not None:
            reader_map[format_name] = reader

        dict.update(_writer_map, writer_map)


def deregister_format(format_name: str) -> None:
    with _REGISTRY_LOCK:
        for extension, value in list(extension_to_filetypes.items()):
            if format_name in value:
                value.remove(format_name)
                if not value:
                    del extension_to_filetypes[extension]

        if format_name in reader_map:
            reader_map.pop(format_name)

        if format_name in _writer_map:
            _writer_map.pop(format_name)


def _filetypes_from_path(path: Path) -> list[str]:
    ext = ""
    out: list[str] = []
    for suffix in reversed(path.suffixes):
        # `ext` grows from the shortest suffix to the longest as the loop
        # proceeds, so PREPENDING (not appending) puts the longest match
        # first -- what lets ".post.msh" resolve to "gid" rather than to
        # ".msh"'s own first candidate ("ansys") in _pick_best_format.
        # Behaviour-preserving for every extension registered before compound
        # ones existed: the only pre-existing compound-extension formats
        # (".vol.gz", ".post.gz", ".dato.gz") have no registered ".gz" alone,
        # so at most one iteration of this loop ever contributed to `out`
        # for any real filename -- prepend and append were indistinguishable
        # until "gid" made a shorter AND a longer suffix both match at once.
        ext = (suffix + ext).lower()
        _ensure_extension(ext)
        try:
            out = dict.__getitem__(extension_to_filetypes, ext) + out
        except KeyError:
            pass

    # Z88's fixed file names come before the generic ``.txt`` (xyz).
    if is_z88_filename(path) and "z88" not in out:
        out = ["z88"] + out
    # LS-DYNA's state database is named ``d3plot``, with no extension.
    # ... and its numbered members, which the reader refuses by name.
    if (
        is_d3plot_filename(path) or is_d3plot_member(path)
    ) and "lsdyna_d3plot" not in out:
        out = ["lsdyna_d3plot"] + out
    # A Nemesis member (``mesh.e.4.0``) reads its whole family as Exodus.
    if is_nemesis_member(path) and "exodus" not in out:
        out = ["exodus"] + out
    # LS-DYNA's binary output database: ``binout``, no extension.
    if is_binout_filename(path) and "lsdyna_binout" not in out:
        out = ["lsdyna_binout"] + out
    # OpenRadioss animation files: `<run>A001`..., no extension.
    if not out and is_radioss_anim_filename(path):
        out = ["radioss_anim"]
    # ... and their time-history files: `<run>T01`..., no extension.
    if not out and is_radioss_th_filename(path):
        out = ["radioss_th"]
    if not out:
        raise ReadError(f"Could not deduce file format from path '{path}'.")
    return out


def _apply_read_filter(
    mesh: Mesh, points_only: bool, arrays: Union[Iterable[str], None]
) -> Mesh:
    """Drop the data arrays a selective read did not ask for.

    Applied unconditionally after every read, which is what makes the option
    mean the same thing for all formats: readers with a native selective path
    (vtu/vtp/xdmf/gmsh) never materialize the unwanted arrays in the first
    place, and for them this pass is a no-op. Everything else is read whole and
    trimmed here -- correct, just not faster.
    """
    if not points_only and arrays is None:
        return mesh

    keep: set[str] = set() if points_only else set(arrays)  # type: ignore[arg-type]
    for attr in ("point_data", "cell_data", "field_data"):
        current = getattr(mesh, attr, None)
        if not current:
            continue
        for name in [k for k in current if k not in keep]:
            del current[name]
    return mesh


GHOST_POLICIES = ("keep", "drop")


def _call_reader(
    reader: Callable[..., Mesh],
    arg: Any,
    points_only: bool,
    arrays: Union[Iterable[str], None],
    time_step: int = 0,
    piece: Union[int, None] = None,
    ghosts: str = "keep",
) -> Mesh:
    """Invoke `reader`, passing the selective-read options when it accepts them.

    Readers are plain callables registered by each format, and only some take
    the options. Rather than maintaining a second registry of which do, ask
    directly -- and note that `_apply_read_filter` guarantees correct semantics
    either way, so this is purely an optimization.

    `time_step` is handled separately from the narrowing options, because it is
    not one: no caller-side filter can recover a step that was never read, so a
    non-default request must reach a reader that understands it or fail loudly
    rather than silently returning the first step.

    `piece` is in the same class: a request for one piece of a partitioned file
    cannot be emulated after a merged read, so it must reach a reader that
    understands it or fail loudly.

    `ghosts` is deliberately *not*: like the C++ `ReadOptions::mGhosts` it is
    honoured by `pvtu`/`pvtp`/`pvd` and ignored by every other reader, because a
    file with no halo is already the answer `"drop"` asks for.
    """
    kwargs: dict[str, Any] = {}
    if points_only or arrays is not None:
        kwargs.update(points_only=points_only, arrays=arrays)
    if time_step:
        kwargs.update(time_step=time_step)
    if piece is not None:
        kwargs.update(piece=piece)
    if ghosts != "keep":
        kwargs.update(ghosts=ghosts)
    if not kwargs:
        return reader(arg)
    try:
        return reader(arg, **kwargs)
    except TypeError:
        if ghosts != "keep":
            # A reader with no halo concept: retry without it, so the other
            # options still reach a reader that does understand them.
            return _call_reader(reader, arg, points_only, arrays, time_step, piece)
        if piece is not None:
            raise ReadError(
                f"meshio++: this format's reader does not support piece "
                f"(requested {piece})"
            ) from None
        if time_step:
            # Unlike the narrowing options, this one cannot be emulated after
            # the fact -- say so instead of handing back the wrong step.
            raise ReadError(
                f"meshio++: this format's reader does not support time_step "
                f"(requested {time_step})"
            ) from None
        # Reader has no selective support; the caller-side filter handles it.
        return reader(arg)


def read(
    filename: Any,
    file_format: Union[str, None] = None,
    points_only: bool = False,
    arrays: Union[Iterable[str], None] = None,
    time_step: int = 0,
    piece: Union[int, None] = None,
    ghosts: str = "keep",
    cache: Union[str, os.PathLike[str], None] = None,
    sha256: Union[str, Mapping[str, str], None] = None,
) -> Mesh:
    """Reads an unstructured mesh with added data.

    :param filenames: The files/PathLikes to read from.
    :type filenames: str
    :param points_only: Read geometry only, skipping every data array.
    :param arrays: Restrict data to these names. ``None`` (default) reads every
        array; an empty list reads none. Names absent from the file are ignored.
    :param time_step: Which step of a multi-step file to materialize. ``0``
        (default) is the first, preserving the historical behaviour; negative
        counts from the end. Out of range is an error naming the available
        count, and a format whose reader has no time concept raises rather than
        silently returning the first step. Currently honoured by ``exodus``.
    :param piece: Keep only this piece of a partitioned file (VTKHDF partitions
        or composite blocks); negative counts from the end. ``None`` (default)
        merges every piece into one mesh with one cell region per piece. A format
        whose reader has no pieces raises rather than returning the merged mesh.
    :param ghosts: ``"keep"`` (default) leaves the ghost cells (halo) of a
        partitioned file in the mesh; ``"drop"`` removes every cell with a
        ``vtkGhostType`` bit set and the points only they used. Honoured by
        ``pvtu``, ``pvtp`` and ``pvd``; every other reader ignores it.
    :param cache: A directory that keeps the files read from URLs, named by the
        SHA-256 of their bytes. Every read asks the server whether the file
        changed (a conditional request, so an unchanged one is not transferred)
        and checks the copy before using it. Local files are not copied.
    :param sha256: The SHA-256 the file's bytes must have, in hexadecimal, or a
        mapping of file names to them; a mismatch is a ``ReadError``. With
        ``cache``, a copy of those bytes is read without any request.

    :returns mesh{2,3}d: The mesh data.
    """
    if ghosts not in GHOST_POLICIES:
        raise ValueError(f"meshio++: ghosts must be 'keep' or 'drop', got {ghosts!r}")
    from ._remote import is_url

    if sha256 is not None:
        sha256 = _expected_sha256(filename, sha256)
    if is_url(filename):
        # A URL is fetched to a local copy under its own name (`_remote.py`).
        from ._remote import fetched

        with fetched(filename, file_format, cache, sha256) as local:
            mesh = _read_file(
                Path(local), file_format, points_only, arrays, time_step, piece, ghosts
            )
    elif is_buffer(filename, "r"):
        mesh = _read_buffer(
            filename, file_format, points_only, arrays, time_step, piece, ghosts
        )
    else:
        mesh = _read_file(
            Path(filename),
            file_format,
            points_only,
            arrays,
            time_step,
            piece,
            ghosts,
        )
    return _apply_read_filter(mesh, points_only, arrays)


def _expected_sha256(filename: Any, sha256: Any) -> Union[str, None]:
    """The digest ``filename`` must have; checked here for a local file, and
    after the download for a URL."""
    from ._remote import check_sha256, expected_sha256, file_sha256, is_url

    if is_buffer(filename, "r"):
        raise ValueError("meshio++: sha256 needs a path or a URL, not an open file")
    expected = expected_sha256(sha256, str(filename))
    if expected is not None and not is_url(filename):
        check_sha256(str(filename), file_sha256(filename), expected)
    return expected


def read_metadata(
    filename: Any,
    file_format: Union[str, None] = None,
    cache: Union[str, os.PathLike[str], None] = None,
    sha256: Union[str, Mapping[str, str], None] = None,
) -> dict[str, Any]:
    """Summarize a mesh file without loading its heavy arrays.

    Returns a dict with ``num_points``, ``point_dim``, ``num_cells``,
    ``cell_blocks``, the ``*_data_names`` lists, ``format``, ``time_values`` and
    ``fell_back_to_full_read``. ``bbox_min``/``bbox_max`` are present only when
    a bounding box was computed -- absent rather than ``None``, so "not
    computed" cannot be mistaken for a real box at the origin.

    ``provenance`` is the block the file carries (one line per entry, comment
    punctuation stripped), always present and empty for a file with none;
    ``provenance_recognised`` says whether its first line is meshio++'s own
    tag format. See :doc:`provenance`.

    ``regions`` lists each named region's ``name``/``kind``/``dim``/``tag``/
    ``num_entries`` (not the entries themselves) -- always present, empty for a
    format that maps no regions. The native metadata paths of VTU/VTP/XDMF
    (since v16.27.0) and Gmsh 4.1 read them from headers and declared array
    sizes (VTU/VTP report ``dim``/``tag`` as -1: those live in the payload).
    Cheap whenever the summary was
    produced from an already-read mesh (every fallback path, and Exodus, which
    always falls back).

    ``fell_back_to_full_read`` is the honest part: formats without a native
    metadata path are read in full and summarized. The answer is always
    correct; this says whether it was cheap.

    ``cache`` and ``sha256`` are :func:`read`'s.
    """
    from ._remote import is_url

    if sha256 is not None:
        sha256 = _expected_sha256(filename, sha256)
    if is_url(filename):
        from ._remote import fetched

        with fetched(filename, file_format, cache, sha256) as local:
            return read_metadata(local, file_format)
    if not is_buffer(filename, "r"):
        try:
            from . import _core

            _core_mod: Any = _core
            meta: dict[str, Any] = _core_mod.read_metadata(
                str(filename), file_format or ""
            )
            return meta
        except ReadError as e:
            _LOG.debug(
                "meshio++: read_metadata(%s): C++ core declined: %s", filename, e
            )

    # Fallback for buffers, Python-only formats, and any file the C++ core
    # declines (gmsh $Entities, multi-piece VTU, ...). Deliberately lives here
    # rather than in each format shim: read_metadata has no per-format Python
    # twin, so one fallback covers every format at once.
    mesh = read(filename, file_format)
    resolved_format = file_format
    if resolved_format is None and not is_buffer(filename, "r"):
        # The C++ attempt above never got a name to report either (it was
        # given "" too), so resolve it the same way `_read_file` would --
        # otherwise a file_format=None caller silently gets format="" here.
        path = Path(filename)
        try:
            resolved_format = _filetypes_from_path(path)[0]
        except ReadError:
            from ._sniff import sniff_format

            resolved_format = sniff_format(path) or None
    out = _metadata_from_mesh(mesh, resolved_format)
    # Provenance lives in the file's bytes, so unlike everything else in a
    # summary it cannot come from the Mesh -- fill it here, where the path is
    # still in hand. A buffer has no path to scan and keeps the empty default.
    if not is_buffer(filename, "r"):
        from ._provenance import read_provenance_lines

        lines_found, recognised = read_provenance_lines(filename)
        out["provenance"] = lines_found
        out["provenance_recognised"] = recognised
    return out


def _metadata_from_mesh(mesh: Mesh, file_format: Union[str, None]) -> dict[str, Any]:
    """The pure-Python twin of the C++ ``metadata_from_mesh``."""
    import numpy as np

    blocks: list[dict[str, Any]] = []
    for block in mesh.cells:
        data = np.asarray(block.data) if not isinstance(block.data, list) else None
        blocks.append(
            {
                "type": block.type,
                "num_cells": len(block.data),
                "nodes_per_cell": (
                    int(data.shape[1]) if data is not None and data.ndim >= 2 else 0
                ),
                "ragged": data is None,
            }
        )

    raw_times: Any = getattr(mesh, "time_values", None)
    out: dict[str, Any] = {
        "num_points": len(mesh.points),
        "point_dim": int(np.asarray(mesh.points).shape[1]) if len(mesh.points) else 0,
        "num_cells": sum(b["num_cells"] for b in blocks),
        "cell_blocks": blocks,
        "point_data_names": sorted(mesh.point_data),
        "cell_data_names": sorted(mesh.cell_data),
        "field_data_names": sorted(mesh.field_data),
        "fell_back_to_full_read": True,
        "format": file_format or "",
        # Always present. A pure-Python read hands back a Mesh, which holds one
        # step and no record of how many there were -- empty unless the format's
        # reader attached the full series as a `.time_values` side channel on
        # the mesh itself (the Exodus reader does this; see `_exodus.py`).
        "time_values": [float(v) for v in (raw_times if raw_times is not None else [])],
        # The mesh is already in memory (this path always fully reads), so
        # regions cost nothing extra to report -- mirrors metadata_from_mesh.
        "regions": [
            {
                "name": r.name,
                "kind": r.kind,
                "dim": r.dim,
                "tag": r.tag,
                "num_entries": len(r),
            }
            for r in getattr(mesh, "regions", [])
        ],
        # Always present, matching the C++ path. Filled by `read_metadata`
        # when it has a real path; a Mesh alone cannot supply it.
        "provenance": [],
        "provenance_recognised": False,
    }
    if len(mesh.points):
        pts = np.asarray(mesh.points, dtype=float)
        out["bbox_min"] = tuple(pts.min(axis=0)[:3])
        out["bbox_max"] = tuple(pts.max(axis=0)[:3])
    return out


def _read_buffer(
    filename: Any,
    file_format: Union[str, None],
    points_only: bool = False,
    arrays: Union[Iterable[str], None] = None,
    time_step: int = 0,
    piece: Union[int, None] = None,
    ghosts: str = "keep",
) -> Mesh:
    if file_format is None:
        raise ReadError("File format must be given if buffer is used")
    if file_format in _MULTIFILE_FORMATS:
        raise ReadError(
            f"{file_format} format is spread across multiple files "
            "and so cannot be read from a buffer"
        )
    reader = _get_reader(file_format)
    if reader is None:
        raise ReadError(f"Unknown file format '{file_format}'")

    return _call_reader(
        reader,
        filename,
        points_only,
        arrays,
        time_step,
        piece,
        ghosts,
    )


def _by_content(path: Path, candidates: list[str]) -> list[str]:
    """``candidates`` with the format the file's content shows first.

    An ambiguous extension (.msh, .dat, .inp, .mesh, .ele/.node) tries first
    the candidate the content sniff recognises -- 512 bytes -- so a Gmsh
    file is not read whole by the ansys reader before gmsh gets it. Every
    candidate is still tried; the order only decides who goes first.
    """
    attempts = list(candidates)
    if len(attempts) > 1:
        from ._sniff import is_netcdf, sniff_format

        try:
            sniffed = sniff_format(path)
        except (ReadError, OSError):
            sniffed = ""  # advisory only: keep the extension's order
        if sniffed in attempts:
            attempts.remove(sniffed)
            attempts.insert(0, sniffed)
        # ``.g``: PLOT3D's, and an Exodus file's when it is netCDF.
        if "exodus" in attempts and not is_netcdf(path):
            attempts.remove("exodus")
            attempts.append("exodus")
    return attempts


def _read_file(
    path: Path,
    file_format: Union[str, None],
    points_only: bool = False,
    arrays: Union[Iterable[str], None] = None,
    time_step: int = 0,
    piece: Union[int, None] = None,
    ghosts: str = "keep",
) -> Mesh:
    if not path.exists():
        raise ReadError(f"File {path} not found.")

    from ._compressed import compression_of

    suffix = compression_of(path) if path.is_file() else ""
    if suffix:
        return _read_compressed(
            path, suffix, file_format, points_only, arrays, time_step, piece, ghosts
        )

    if file_format:
        possible_file_formats = [file_format]
    else:
        # deduce possible file formats from extension, falling back to a
        # conservative content sniff when the extension is unknown/ambiguous
        try:
            possible_file_formats = _filetypes_from_path(path)
        except ReadError:
            from ._sniff import sniff_format

            sniffed = sniff_format(path)
            if not sniffed:
                raise
            possible_file_formats = [sniffed]

    attempts = _by_content(path, possible_file_formats)
    failures: list[tuple[str, ReadError]] = []
    for file_format in attempts:
        reader = _get_reader(file_format)
        if reader is None:
            raise ReadError(f"Unknown file format '{file_format}' of '{path}'.")

        try:
            return _call_reader(
                reader,
                str(path),
                points_only,
                arrays,
                time_step,
                piece,
                ghosts,
            )
        except (ReadError, UnicodeDecodeError) as e:
            if isinstance(e, UnicodeDecodeError):
                e = ReadError(f"not a text file ({e.reason} at byte {e.start})")
            _LOG.debug("meshio++: %s: '%s' declined: %s", path, file_format, e)
            failures.append((file_format, e))

    detail = "; ".join(f"{fmt}: {err}" for fmt, err in failures)
    if len(possible_file_formats) == 1:
        msg = f"Couldn't read file {path} as {possible_file_formats[0]} ({detail})"
    else:
        lst = ", ".join(possible_file_formats)
        msg = f"Couldn't read file {path} as either of {lst} ({detail})"

    raise ReadError(msg) from (failures[-1][1] if failures else None)


def _read_compressed(
    path: Path,
    suffix: str,
    file_format: Union[str, None],
    points_only: bool,
    arrays: Union[Iterable[str], None],
    time_step: int,
    piece: Union[int, None],
    ghosts: str,
) -> Mesh:
    """``cube.msh.gz``: read through a decompressed copy, the format inferred
    from the name before compression (roadmap 7.1.1, ``_compressed.py``)."""
    from ._compressed import decompressed, decompressed_name, refuse_multi_file

    if file_format:
        refuse_multi_file(file_format, path)
    else:
        try:
            candidates = _filetypes_from_path(decompressed_name(path, suffix))
        except ReadError:
            candidates = []  # the decompressed bytes are sniffed instead
        if candidates and all(
            f in _MULTIFILE_FORMATS or f == "openfoam" for f in candidates
        ):
            refuse_multi_file(candidates[0], path)
    with decompressed(path, suffix) as inner:
        return _read_file(
            inner, file_format, points_only, arrays, time_step, piece, ghosts
        )


def write_points_cells(
    filename: Any,
    points: ArrayLike,
    cells: Union[
        dict[str, ArrayLike], Sequence[Union[tuple[str, ArrayLike], CellBlock]]
    ],
    point_data: Union[dict[str, ArrayLike], None] = None,
    cell_data: Union[dict[str, list[ArrayLike]], None] = None,
    field_data: Union[dict[str, Any], None] = None,
    point_sets: Union[dict[str, ArrayLike], None] = None,
    cell_sets: Union[dict[str, list[ArrayLike]], None] = None,
    file_format: Union[str, None] = None,
    **kwargs: Any,
) -> None:
    points = np.asarray(points)
    mesh = Mesh(
        points,
        cells,
        point_data=point_data,
        cell_data=cell_data,
        field_data=field_data,
        point_sets=point_sets,
        cell_sets=cell_sets,
    )
    mesh.write(filename, file_format=file_format, **kwargs)


def _pick_best_format(file_formats: Sequence[str], mesh: Mesh) -> str:
    # Only reconsider when gmsh is the extension's OWN ambiguity (a plain
    # ".msh", whose registered candidates are ansys/gmsh/freefem) -- not when
    # a longer, unambiguous compound extension already resolved to something
    # else (".post.msh" -> gid, which still lists "gmsh" as a shorter-suffix
    # candidate in `file_formats`). A specific extension match must beat this
    # tag heuristic, so the heuristic only applies when gmsh (or one of its
    # ".msh" siblings) is genuinely the top candidate.
    if file_formats[0] in ("ansys", "freefem", "gmsh") and "gmsh" in file_formats:
        gmsh_keys = {"gmsh:physical", "gmsh:geometrical", "gmsh:dim_tags"}
        med_keys = {"cell_tags", "point_tags"}
        has_gmsh = bool(gmsh_keys & set(mesh.cell_data.keys())) or bool(
            gmsh_keys & set(mesh.point_data.keys())
        )
        has_med = (
            bool(med_keys & set(mesh.cell_data.keys()))
            or bool(med_keys & set(mesh.point_data.keys()))
            or any(k.startswith("med:") for k in mesh.field_data)
        )
        if has_gmsh or has_med:
            return "gmsh"
    return file_formats[0]


# Extensions shared by several writable formats, and the one a write picks
# (the native registry_extension_defaults agrees): a write never lets an
# existing file's content choose, so ".dat" is Tecplot's even over a Marc deck and
# ".g" PLOT3D's even over an Exodus file, which are written by name.
_WRITE_DEFAULTS = {".dat": "tecplot", ".g": "plot3d"}


def _write_format_for_path(
    path: Union[str, Path], mesh: Union[Mesh, None] = None
) -> str:
    """The format a write to ``path`` picks when none is named: only a
    writable candidate of its extension, so a read-only format registered for
    the same extension (``marc`` for ``.dat``) never shadows a writer. When no
    candidate is writable the first is returned, and ``write`` names it."""
    candidates = _filetypes_from_path(Path(path))
    writable = [f for f in candidates if _get_writer(f) is not None]
    if not writable:
        return candidates[0]
    default = _WRITE_DEFAULTS.get(Path(path).suffix.lower())
    if default in writable:
        return default
    return _pick_best_format(writable, mesh) if mesh is not None else writable[0]


# Formats with no integer data field: they write every array as single-precision
# floats or as a few significant digits of text, so an integer above 2**24 comes
# back rounded (roadmap 3.19). Value: which arrays the format carries at all.
# Keep in step with `ip_formats()` in src/cpp/src/detail/integer_precision.cpp;
# tests/python/test_integer_precision.py compares the two.
_EXACT_FLOAT_INTEGER = 2**24
_FLOAT_STORED_INTEGER_FORMATS = {
    "cae": ("cell",),
    "ensight": ("point", "cell"),
    "frd": ("point",),
    "gid": ("point", "cell"),
    "gltf": ("point",),
    "marc_t19": ("point", "cell"),
    "radioss_anim": ("point", "cell"),
    "xplt": ("point", "cell"),
}


def _is_inexact_integer_array(values: Any) -> bool:
    a = np.asarray(values)
    if a.dtype.kind not in "iu" or a.size == 0:
        return False
    return bool(a.max() > _EXACT_FLOAT_INTEGER or a.min() < -_EXACT_FLOAT_INTEGER)


def _warn_integer_precision(file_format: str, mesh: Mesh) -> None:
    """Say, once per array, that ``file_format`` rounds an integer array of ``mesh``."""
    kinds = _FLOAT_STORED_INTEGER_FORMATS.get(file_format)
    if kinds is None:
        return
    arrays: list[tuple[str, list[Any]]] = []
    if "point" in kinds:
        arrays += [(n, [v]) for n, v in mesh.point_data.items()]
    if "cell" in kinds:
        arrays += list(mesh.cell_data.items())
    for name, blocks in arrays:
        if any(_is_inexact_integer_array(b) for b in blocks):
            warn(
                f"{file_format}: the integer array '{name}' is stored as floating "
                f"point, so values above {_EXACT_FLOAT_INTEGER} are rounded"
            )


def write(
    filename: Any,
    mesh: Mesh,
    file_format: Union[str, None] = None,
    **kwargs: Any,
) -> Any:
    """Writes mesh together with data to a file.

    :params filename: File to write to.
    :type filename: str

    :params point_data: Named additional point data to write to the file.
    :type point_data: dict
    """
    if is_buffer(filename, "r"):
        if file_format is None:
            raise WriteError("File format must be supplied if `filename` is a buffer")
        if file_format in _MULTIFILE_FORMATS:
            raise WriteError(
                f"{file_format} format is spread across multiple files, "
                "and so cannot be written to a buffer"
            )
    else:
        path = Path(filename)
        if not file_format:
            # deduce the format from the extension, among its writers
            file_format = _write_format_for_path(path, mesh)

    writer = _get_writer(file_format)
    if writer is None:
        formats = sorted(list(_writer_map.keys()))
        if file_format in reader_map:
            raise WriteError(
                f"Format '{file_format}' can be read but not written. "
                f"Pick one of {formats}"
            )
        raise WriteError(f"Unknown format '{file_format}'. Pick one of {formats}")

    # check cells for sanity
    for cell_block in mesh.cells:
        key = cell_block.type
        value = cell_block.data
        if key in num_nodes_per_cell:
            if value.shape[1] != num_nodes_per_cell[key]:
                raise WriteError(
                    f"Unexpected cells array shape {value.shape} for {key} cells. "
                    + f"Expected shape [:, {num_nodes_per_cell[key]}]."
                )
        else:
            # we allow custom keys <https://github.com/nschloe/meshio/issues/501> and
            # cannot check those
            pass

    # Write
    # Bound scope-less provenance notes to this write, so a note raised by an
    # earlier operation cannot attach itself to this file. No-op inside a
    # caller's own scope. See _provenance.begin_write().
    from ._provenance import begin_write

    _warn_integer_precision(file_format, mesh)
    begin_write()
    try:
        return writer(filename, mesh, **kwargs)
    except KeyError as exc:
        # A writer looks a block's type up in its format's own table.
        cell_type = exc.args[0] if exc.args else None
        if cell_type not in {c.type for c in mesh.cells}:
            raise
        raise WriteError(
            f"Format '{file_format}' has no cell type for '{cell_type}' cells"
        ) from exc
