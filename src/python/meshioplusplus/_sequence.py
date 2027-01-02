"""Multi-file / transient datasets: a *set* of files (or the steps inside one
multi-step file) treated as one ordered logical sequence.

This is how transient solver output actually arrives -- ``out_0000.vtu …
out_0500.vtu`` -- and how most of the 42 formats have to express time, since
only a minority carry several steps natively.

It is a **driver, not a new operation**. Everything here reads and writes
through the public ``read``/``write`` and runs operation chains through
``_pipeline``'s existing step dispatch, so the settings vocabulary has exactly
one owner. Like ``_pipeline.run_pipeline``, this is a pure-Python twin of the
C++ engine (``operations/sequence.hpp``): it dispatches over the public Python
API, which is what gives it the per-format Python fallbacks the C++ driver
lacks. The two are pinned against each other by ``tests/python/test_sequence.py``.

Three shapes, inferred from how many files the input expands to and whether the
output path carries a ``{step}``/``{index}`` token:

``fan-out``
    one multi-step file -> ``out_{step}.vtu``. The answer for every format that
    cannot express time, which is most of them.
``fan-in``
    N single-step files -> one multi-step file (XDMF today).
``sequence``
    N files -> N files, with the operation chain applied per step.

**The streaming invariant.** ``read_sequence`` is a generator and yields exactly
one live ``Mesh`` per iteration; ``write_sequence`` and
``run_sequence_pipeline`` read step *i*, write step *i*, and release it. Nothing
here holds the sequence in memory -- that is a contract, not an optimization,
because the whole feature exists so a 500-step dataset is traversable on a
laptop. ``tests/python/test_sequence.py`` pins it with weak references rather
than trusting the prose.

See ``doc/sequences.md``.
"""

import math
import os
import pathlib
import re

import numpy as np

from ._exceptions import ReadError, WriteError
from ._files import is_d3plot_member
from ._helpers import read, write

__all__ = [
    "read_sequence",
    "write_sequence",
    "sequence_entries",
    "run_sequence_pipeline",
    "resample_sequence",
    "blend_steps",
    "TimeSeries",
]


# The `field_data` key carrying a single mesh's own time value: a length-1
# array, generalizing the `exodus:time` convention the Exodus reader/writer
# already round-trips. Colon-namespaced like `partition:part` -- a bare "time"
# would collide with a solver's own field far too often. Twin of
# `meshioplusplus::kSequenceTimeKey`.
TIME_KEY = "meshio:time"

# The formats whose writer can emit a MULTI-step file. There is no file to
# probe on the write side, so unlike the step *count* (which comes from
# `read_metadata`) this is a small owned set, kept honest by a test that
# cross-checks it against what a real two-step fan-in accepts.
#
# **`gid` joined in v10.19.0**, through `_core.gid_write_series` rather than a
# `_SeriesWriter`: it pulls steps (a callable returning `(time, mesh)` or None)
# instead of being pushed to, which is what lets a generator drive it with one
# mesh alive.
# **`usd` joined in v10.35.0**: one stage carries many time samples, so a
# fan-in is its natural shape (`usd.SeriesWriter`, pushed like XDMF's).
# **`vtkhdf` joined in v14.0.0**: its `Steps` group is an offset table into flat
# arrays, so a fan-in is the geometry once plus one appended step per entry --
# the on-disk form of this engine. Pushed like XDMF's (`_SeriesWriter`).
# **`pvd` joined in v15.0.0**: a collection is an index over one file per step,
# so a fan-in is one piece written and one index line appended per entry
# (`pvd.SeriesWriter`, pushed like XDMF's; the index is rewritten after every
# step so a killed run still opens).
# **`femap` joined in v16.17.0**: a neutral file holds one mesh and any number
# of output sets, so a fan-in is the mesh once plus one output set per entry
# (`femap.SeriesWriter`, pushed like XDMF's).
# **`frd` joined in v16.39.0**: a CalculiX result file holds one mesh and any
# number of increments, the same shape (`frd.SeriesWriter`, pushed likewise).
#
# **`radioss_th` joined with the same writer shape**: a time-history file holds
# its variables once and an output per step (`radioss_th.SeriesWriter`, pushed
# like Femap's).
#
# **`nastran_op2` joined with the same writer shape**: the model once and a
# block per step in each result table (`nastran_op2.SeriesWriter`, which holds
# the tables and assembles the file when it closes).
#
# **`lsdyna_binout` joined likewise**: `nodout`'s ids once and an output folder
# per step, any other database's whenever its own time moves
# (`lsdyna_binout.SeriesWriter`, which assembles the file when it closes).
#
# **`abaqus_fil` joined likewise**: the model once and an increment per step
# (`abaqus_fil.SeriesWriter`; `binary=True` writes the binary layout).
#
# **`nastran_h5` joined likewise**: the model once and a result domain per step
# (`nastran_h5.SeriesWriter`, which assembles the file when it closes).
_SERIES_WRITERS = (
    "xdmf",
    "gid",
    "usd",
    "vtkhdf",
    "pvd",
    "femap",
    "frd",
    "radioss_th",
    "radioss_anim",
    "xplt",
    "vtx",
    "szplt",
    "marc_t19",
    "ansys_rst",
    "lsdyna_d3plot",
    "openfoam",
    "nastran_op2",
    "nastran_h5",
    "lsdyna_binout",
    "abaqus_fil",
    "exodus",
    "unv",
    "gmsh",
    "ensight",
    "cgns",
    "tecplot",
    "med",
    "gltf",
    "ugrid_nc",
    "selafin",
)

# The formats whose step COUNT can be discovered, so a bare `convert in.X
# out.Y` on one of them might silently write step 0 of many. Consulted before
# `read_metadata`, which for a format with no native metadata reader costs a
# full read -- so this list is what keeps the multi-step guard free for the
# other 39 formats. Same discipline as `_SERIES_WRITERS`: a small owned set,
# kept honest by a test that cross-checks it against which readers actually
# accept a `time_step` kwarg.
#
# **MED is deliberately absent.** It honours `time_step` in the C++ core, but
# has no entry in `registry_metadata_readers()`, so there is no count to read:
# probing it would cost a full read and still report one step. That is a
# recorded gap in MED's metadata support (doc/sequences.md), and listing it
# here would buy nothing while doubling the work of every MED convert. It
# closes for free the moment `read_med_metadata` fills `time_values`.
#
# **`gid` joined in v10.19.0.** Its reader had always honoured `time_step`, but
# `read_gid_metadata` never opened the `.post.res` sibling where steps live, so
# it reported one step and there was nothing here to gate on -- exactly the
# shape of gap MED still has above.
#
# **`usd` joined in v10.35.0.** Unlike the other three its count comes from a
# FULL read -- `read_metadata` has no native USD path, so it falls back and
# reads the stage, whose reader attaches `mesh.time_values` (the Exodus
# side-channel). Correct but not cheap; stated in doc/sequences.md.
#
# **`pvd` joined in v15.0.0.** Its steps are the distinct `timestep=` values of
# the index, so the C++ metadata reader answers without opening a piece; the
# pure-Python twin reads one step and attaches every step's time the same way
# `usd` does.
#
# **`frd` joined in v15.3.0.** Its steps are the `100C` increments; the C++
# metadata reader parses the whole file (no header-only path), and the Python
# twin attaches `mesh.time_values` the same way.
#
# **`unv` joined in v15.6.0.** Its steps are the (analysis, step, value) keys of
# its 2414/55/56 results and the abscissa samples of its 58 functions; like
# `frd`, the C++ metadata reader parses the whole file.
#
# **`nastran_h5` joined in v15.7.0.** Its steps are the result domains that the
# INDEX tables of its nodal and element results reference; the C++ metadata
# reader reads the model and the first domain, and the Python twin attaches
# `mesh.time_values` the same way.
#
# **`ansys_rst_cyclic` joined in v16.8.0.** The full-rotor reading of a static
# cyclic `.rst`: the same result sets as `ansys_rst`, so the same steps.
#
# **`marc_t19` joined in v16.8.0.** Its steps are the increments of a Marc
# formatted post file; the C++ metadata reader parses the whole file.
#
# **`lsdyna_d3plot` joined in v16.9.0.** Its steps are the states of an LS-DYNA
# d3plot family (`d3plot`, `d3plot01`...); a glob keeps the base file only.
#
# **`nastran_op2` joined in v16.9.0.** Its steps are the (subcase, mode, time
# or frequency) of the result tables it reads.
#
# **`radioss_anim` joined in v16.11.0.** One step per animation file (`runA001`,
# `runA002`...), its time read from the file rather than the name's number.
#
# **`lsdyna_binout` joined in v16.12.0.** Its steps are the `nodout` outputs of
# an LS-DYNA binout (else the first database's).
#
# **`radioss_th` joined in v16.12.0.** Its steps are the outputs of an
# OpenRadioss time-history file (`runT01`).
#
# **`vtx` joined in v16.13.0.** Its steps are the ADIOS2 steps of a DOLFINx
# `.bp` directory. **`szplt` joined with it:** a Tecplot SZL file's steps are
# `tecplot`'s (the distinct solution times).
_TIME_CAPABLE_READERS = (
    "xdmf",
    "exodus",
    "gid",
    "usd",
    "med",
    "cgns",
    "tecplot",
    "gmsh",
    "ensight",
    "openfoam",
    "vtkhdf",
    "pvd",
    "nastran_h5",
    "frd",
    "unv",
    "xplt",
    "ansys_rst",
    "ansys_rst_cyclic",
    "marc_t19",
    "femap",
    "abaqus_fil",
    "lsdyna_d3plot",
    "nastran_op2",
    "radioss_anim",
    "lsdyna_binout",
    "radioss_th",
    "vtx",
    "szplt",
    "gltf",
    "ugrid_nc",
    "selafin",
    "nek5000",
    "amrex",
    "egrid",
)

# Formats whose "file" is a DIRECTORY. A glob must keep those entries, which
# `os.path.isfile` alone would drop -- and it is a suffix test rather than a
# registry lookup because the plan is built before any format is resolved.
# Deliberately narrower than "every directory": an ordinary subdirectory that
# happens to match a pattern is still skipped. An Elmer mesh
# directory and an AMReX plotfile have no suffix and are kept by their files, in both
# engines; an OpenFOAM case is not, since it holds several steps itself.
DIRECTORY_FORMAT_SUFFIXES = (".pmsh", ".zarr", ".bp")


def is_sample_path(path) -> bool:
    """Whether ``path`` is one step's worth of data: a file, a directory store
    (see :data:`DIRECTORY_FORMAT_SUFFIXES`), an Elmer mesh directory or an AMReX
    plotfile."""
    text = str(path)
    if os.path.isfile(text):
        return True
    if not os.path.isdir(text):
        return False
    if text.lower().endswith(DIRECTORY_FORMAT_SUFFIXES):
        return True
    from ._sniff import _sniff_directory

    return _sniff_directory(pathlib.Path(text)) in ("elmer", "amrex")


_SEQUENCE_INPUT_KEYS = ("Pattern", "Paths", "Times", "TimeFrom")
_SEQUENCE_DOC_KEYS = ("Mode", "Parallel", "Prefetch", "Workers", "Resample")

_DIGITS = re.compile(r"\d+")


# --------------------------------------------------------------------------- #
# The pure units. No I/O -- pinned against the C++ ones through `_core`, never
# merely transcribed: a comparator or a matcher that disagreed across the
# boundary would order a transient dataset differently depending on which
# engine ran it, silently.
# --------------------------------------------------------------------------- #


def _natural_key_parts(text):
    """Split into alternating non-digit / digit runs, tagged for comparison."""
    parts = []
    pos = 0
    for match in _DIGITS.finditer(text):
        if match.start() > pos:
            parts.append((False, text[pos : match.start()]))
        digits = match.group()
        parts.append((True, digits.lstrip("0") or "0"))
        pos = match.end()
    if pos < len(text):
        parts.append((False, text[pos:]))
    return parts


def natural_less(a, b):
    """Natural-numeric ordering, so ``out_9.vtu`` sorts before ``out_10.vtu``.

    The rule, which is a documented contract (see ``doc/sequences.md``):

    1. Both strings split into maximal digit / non-digit runs, compared run by
       run.
    2. Non-digit runs compare byte by byte (as ``bytes``, so the ordering
       matches C++'s ``unsigned char`` comparison rather than Python's
       code-point one -- they differ above U+007F).
    3. Digit runs compare numerically: leading zeros stripped, shorter is less,
       equal lengths compare lexicographically. Done on the digits themselves,
       never through ``int()``, so a 40-digit name cannot surprise.
    4. A digit run sorts before a non-digit run at the same position.
    5. All runs equal -> the *unstripped* strings compare byte-wise, so
       ``out_1`` < ``out_01`` deterministically. This is what makes the
       comparator a strict weak ordering.
    6. The whole path is compared, not the basename.
    """
    pa, pb = _natural_key_parts(a), _natural_key_parts(b)
    for (da, va), (db, vb) in zip(pa, pb):
        if da != db:
            return da  # rule 4
        if da:
            if len(va) != len(vb):
                return len(va) < len(vb)
            if va != vb:
                return va < vb
        elif va != vb:
            ba, bb = va.encode("utf-8", "surrogateescape"), vb.encode(
                "utf-8", "surrogateescape"
            )
            return ba < bb
    if len(pa) != len(pb):
        return len(pa) < len(pb)
    # Rule 5: the tie-break that makes this a strict weak ordering.
    return a.encode("utf-8", "surrogateescape") < b.encode("utf-8", "surrogateescape")


def _natural_sort_key(text):
    """A ``sorted(key=)`` adaptor for :func:`natural_less`."""
    key = []
    for is_digit, value in _natural_key_parts(text):
        # (kind, length, value): kind 0 sorts digit runs first (rule 4), length
        # before value gives numeric order on the stripped digits (rule 3).
        if is_digit:
            key.append((0, len(value), value.encode("utf-8", "surrogateescape")))
        else:
            key.append((1, 0, value.encode("utf-8", "surrogateescape")))
    return (key, text.encode("utf-8", "surrogateescape"))


def glob_match(pattern, name):
    """Match ``name`` against ``pattern``.

    The meshio++ pattern language is exactly ``*`` (any run, possibly empty)
    and ``?`` (exactly one character) -- **no** ``**``, no ``[set]``, no brace
    expansion. Deliberately narrower than :mod:`glob`/:mod:`fnmatch`, and
    hand-written rather than delegated to either, so this matcher and the C++
    one cannot accept different things: ``[abc]`` is three literal characters
    here, not a set.
    """
    p = n = 0
    star = -1
    mark = 0
    while n < len(name):
        if p < len(pattern) and pattern[p] in ("?", name[n]):
            p += 1
            n += 1
        elif p < len(pattern) and pattern[p] == "*":
            star = p
            p += 1
            mark = n
        elif star >= 0:
            p = star + 1
            mark += 1
            n = mark
        else:
            return False
    while p < len(pattern) and pattern[p] == "*":
        p += 1
    return p == len(pattern)


def pattern_has_token(path):
    """Whether ``path`` carries a ``{step}`` or ``{index}`` token."""
    text = str(path)
    return "{step}" in text or "{index}" in text


def expand_pattern(pattern, index, count):
    """Expand ``{step}`` / ``{index}`` in an output pattern.

    ``{index}`` is the plain decimal index; ``{step}`` is that index zero-padded
    to ``max(4, digits(count - 1))``, so a 12-step run writes ``out_0000 …
    out_0011`` and a 20000-step run widens rather than sorting wrongly in a
    directory listing.

    Substring replacement, **not** ``str.format``: this matches the C++ twin and
    means an unrelated ``{`` in the path is a literal. Note that the older
    ``{key}``/``{part}`` expansions in ``_cli/_split.py`` and
    ``_cli/_partition.py`` *do* use ``str.format`` and so raise on a stray
    brace; that asymmetry between the Python and C++ CLIs is pre-existing, and
    these tokens deliberately inherit the C++ side's semantics rather than
    introducing a third convention.
    """
    text = str(pattern)
    width = max(4, len(str(count - 1)) if count > 1 else 1)
    return text.replace("{step}", str(index).zfill(width)).replace(
        "{index}", str(index)
    )


# --------------------------------------------------------------------------- #
# Expansion and the time-value precedence.
# --------------------------------------------------------------------------- #


def _glob(pattern):
    """Expand a ``*``/``?`` pattern to an ordered list of existing files.

    The C++ twin, ``seq_split_pattern``, finds the rightmost of either ``/``
    or ``\\`` in ONE pass (``find_last_of("/\\\\")``). This used to instead
    prefer ``os.sep`` unconditionally whenever it appeared anywhere in the
    text -- correct for a purely native-separator pattern, but wrong for a
    portable ``/``-style pattern (a hand-edited dataset manifest, per
    ``doc/datasets.md``) joined onto a Windows-native ``base_dir``: the mixed
    string's LAST separator is still the ``/`` right before the glob suffix,
    and re-splitting on the last ``\\`` instead silently walked one directory
    too high, so the glob suffix (e.g. ``cases/case_*.vtu``) never matched a
    bare filename. Mirror the C++ split exactly: rightmost of either.
    """
    text = str(pattern)
    seps = ("/",) if os.sep == "/" else ("/", os.sep)
    idx = max((text.rfind(s) for s in seps), default=-1)
    if idx == -1:
        head, sep, base = "", "", text
    else:
        head, sep, base = text[:idx], text[idx], text[idx + 1 :]
    directory = head if sep else "."
    if not directory:
        directory = os.sep
    if "*" in directory or "?" in directory:
        raise ValueError(
            "meshio++: sequence: the directory part of a pattern is taken "
            f"literally, so '{directory}' cannot contain '*' or '?'; glob one "
            "directory at a time"
        )
    try:
        names = os.listdir(directory)
    except OSError as e:
        raise ReadError(
            f"meshio++: sequence: cannot list directory '{directory}' for "
            f"pattern '{text}': {e}"
        ) from None
    matched = [
        os.path.join(directory, name)
        for name in names
        if glob_match(base, name) and is_sample_path(os.path.join(directory, name))
        # `d3plot01`, `d3plot02`... continue the `d3plot` beside them: one sample.
        and not is_d3plot_member(os.path.join(directory, name))
    ]
    matched.sort(key=_natural_sort_key)
    if not matched:
        raise ReadError(f"meshio++: sequence: pattern '{text}' matched no files")
    return matched


def _format_of(path, file_format):
    """The format ``path`` is read as, or ``None``: the given one, the one of its
    extension, or for a directory the one its files show.

    ``None`` rather than an error: how many steps a path has is a capability question,
    and the real read produces the diagnostics.
    """
    from ._helpers import _filetypes_from_path

    if file_format:
        return file_format
    try:
        candidates = _filetypes_from_path(pathlib.Path(str(path)))
    except Exception:
        candidates = []
    if candidates:
        return candidates[0]
    if os.path.isdir(str(path)):
        from ._sniff import _sniff_directory

        return _sniff_directory(pathlib.Path(str(path))) or None
    return None


def _num_steps_and_times(path, file_format):
    """``read_metadata``-derived step times, or ``[]`` for a single-step file.

    Registry-derived rather than a per-format table -- but **gated** on
    :data:`_TIME_CAPABLE_READERS` first, because ``read_metadata`` on a format
    with no native metadata reader costs a full read, and a plain single-file
    run must not pay for a probe whose answer is known to be "one step".
    """
    from ._helpers import read_metadata

    fmt = _format_of(path, file_format)
    if fmt not in _TIME_CAPABLE_READERS:
        return []
    try:
        meta = read_metadata(path, file_format=fmt)
    except Exception:
        return []
    times = meta.get("time_values") or []
    return [float(t) for t in times]


def num_steps(path, file_format=None):
    """How many time steps ``path`` carries; at least 1.

    Registry-derived (``read_metadata``'s ``time_values``) rather than a
    per-format table, and skipped outright for a format that cannot carry time
    -- which is what keeps this free for the 38 such formats, since
    ``read_metadata`` on a format with no native metadata reader costs a full
    read.

    A format with a time concept but no metadata reader reports 1: MED is
    today's case, a documented gap that closes the moment ``read_med_metadata``
    fills ``time_values``.
    """
    return max(1, len(_num_steps_and_times(path, file_format)))


def _time_from_filename(path):
    """The last maximal digit run of the stem, or ``None``.

    "Last", so ``run17/out_0042.vtu`` gives 42 -- and the stem, so the
    directory's own digits never leak in.
    """
    stem = pathlib.Path(str(path)).stem
    runs = _DIGITS.findall(stem)
    if not runs:
        return None
    try:
        return float(int(runs[-1]))
    except (ValueError, OverflowError):
        return None


def _time_from_mesh(mesh):
    """A mesh's own single time value, or ``None``.

    ``meshio:time``, or a length-1 ``exodus:time`` -- the convention this
    generalizes. A longer ``exodus:time`` is the writer's whole-history vector
    and is deliberately not read as a per-file scalar.
    """
    import numpy as np

    for key in (TIME_KEY, "exodus:time"):
        value = mesh.field_data.get(key)
        if value is None:
            continue
        flat = np.asarray(value).ravel()
        if flat.size == 1:
            return float(flat[0])
    return None


def _remote_glob(pattern):
    """The URLs a remote ``*``/``?`` pattern matches, naturally sorted."""
    from ._remote import glob

    found = glob(pattern)
    if not found:
        raise ReadError(f"meshio++: sequence: pattern '{pattern}' matched no files")
    return sorted(found, key=_natural_sort_key)


def _remote_exists(url):
    from ._remote import exists

    return exists(url)


def sequence_entries(
    source, *, file_format=None, times=None, time_from="auto", sort=False
):
    """The ordered plan for a sequence, without reading any heavy data.

    :param source: a glob pattern (a ``str`` containing ``*``/``?``), a single
        path, or an iterable of paths.
    :param file_format: forced input format; ``None`` resolves per file.
    :param times: explicit per-entry times; its length must equal the entry
        count.
    :param time_from: ``"auto"`` (the documented precedence), ``"file"``,
        ``"filename"`` or ``"index"``.
    :param sort: also natural-numeric sort an explicit path *list*. A pattern
        is always sorted; a caller-supplied list is a stated order and is not
        re-ordered unless asked.
    :returns: a list of ``{"path", "step", "time", "time_source"}`` dicts, in
        order. ``time_source`` is one of ``explicit``/``file``/``filename``/
        ``index`` -- reported rather than left to be guessed, because "this
        time is 0.25 because the file said so" and "this time is 3 because
        nothing said anything" are different facts.
    """
    if time_from not in ("auto", "file", "filename", "index"):
        raise ValueError(
            "meshio++: sequence: time_from must be 'auto', 'file', 'filename' "
            f"or 'index', not {time_from!r}"
        )

    if isinstance(source, (str, os.PathLike)):
        text = os.fspath(source) if isinstance(source, os.PathLike) else source
        if "*" in text or "?" in text:
            from ._remote import is_url

            files = _remote_glob(text) if is_url(text) else _glob(text)
        else:
            files = [text]
    else:
        files = [os.fspath(p) if isinstance(p, os.PathLike) else str(p) for p in source]
        if not files:
            raise ValueError("meshio++: sequence: the input path list is empty")
        if sort:
            files = sorted(files, key=_natural_sort_key)

    entries = []
    from ._remote import is_url

    for path in files:
        if not (_remote_exists(path) if is_url(path) else os.path.exists(path)):
            raise ReadError(f"meshio++: sequence: input file not found: '{path}'")
        step_times = []
        if time_from in ("auto", "file"):
            step_times = _num_steps_and_times(path, file_format)
        for k in range(max(1, len(step_times))):
            entry = {"path": path, "step": k, "time": 0.0, "time_source": "index"}
            if k < len(step_times):
                entry["time"] = step_times[k]
                entry["time_source"] = "file"
            entries.append(entry)

    if times is not None:
        times = [float(t) for t in times]
        if len(times) != len(entries):
            raise ValueError(
                f"meshio++: sequence: {len(times)} explicit time value(s) for "
                f"{len(entries)} sequence entr(ies); the counts must match"
            )
        for entry, value in zip(entries, times):
            entry["time"] = value
            entry["time_source"] = "explicit"
        return entries

    for i, entry in enumerate(entries):
        if time_from == "index":
            entry["time"] = float(i)
            entry["time_source"] = "index"
            continue
        if entry["time_source"] == "file":
            continue  # a multi-step file already told us
        if time_from != "file":
            value = _time_from_filename(entry["path"])
            if value is not None:
                entry["time"] = value
                entry["time_source"] = "filename"
                continue
        # Provisional: a single-step file's `meshio:time` needs a real read, so
        # the drivers upgrade this from the mesh they were going to read
        # anyway. No file is ever read twice just to find its time.
        entry["time"] = float(i)
        entry["time_source"] = "index"
    return entries


def _resolve_time(entry, mesh, time_from):
    """Upgrade a provisional index time from the mesh now in hand."""
    if entry["time_source"] != "index" or time_from == "index":
        return entry["time"]
    value = _time_from_mesh(mesh)
    return entry["time"] if value is None else value


# --------------------------------------------------------------------------- #
# The lazy read surface and the writers.
# --------------------------------------------------------------------------- #


def read_sequence(
    source, *, file_format=None, times=None, time_from="auto", sort=False, **read_kwargs
):
    """Yield ``(time, mesh)`` for each step of a sequence, lazily.

    A **generator**, not a list: exactly one ``Mesh`` is alive per iteration, so
    a 500-step dataset is traversable without materialising it. Calling
    ``list(read_sequence(...))`` is the caller's choice and the caller's memory.

    Nothing is read until the first ``next()`` -- the entry plan is built on
    first iteration, so a bad pattern raises there rather than at call time.

    :param source: a glob pattern, a single path, or an iterable of paths.
    :param read_kwargs: forwarded to :func:`meshioplusplus.read`
        (``points_only``, ``arrays``, ...). A per-entry ``time_step`` is
        supplied by the driver and must not be passed here.
    """
    if "time_step" in read_kwargs:
        raise TypeError(
            "meshio++: sequence: read_sequence supplies time_step per entry; "
            "select a single step with meshioplusplus.read instead"
        )
    entries = sequence_entries(
        source, file_format=file_format, times=times, time_from=time_from, sort=sort
    )
    for entry in entries:
        mesh = read(
            entry["path"],
            file_format=file_format or None,
            time_step=entry["step"],
            **read_kwargs,
        )
        yield _resolve_time(entry, mesh, time_from), mesh


class TimeSeries:
    """An ordered ``(time, Mesh)`` sequence, held as **one value** with random
    access — the Python data-model counterpart of the C/Fortran/Julia/R
    sequence handles, which already give lazy, indexable per-step traversal
    (``mio_sequence_read(seq, i)``, ``read_step(seq, i)``, ...).

    ``read_sequence`` is a single-pass generator: once consumed, it is gone,
    and it cannot answer ``len(...)`` or be indexed. A ``TimeSeries`` is built
    once (an ordinary :func:`sequence_entries` expansion) and can then be
    indexed, sliced, iterated over more than once, or interrogated for its
    length or its full time range — the "hold a series as one value" case
    ``doc/roadmap.md`` had left open.

    **It still honours the streaming invariant**: only the entry *plan*
    (paths, per-file step indices, time values) is held — never a mesh.
    ``series[i]`` performs exactly one read and returns immediately; nothing
    is cached across accesses, so repeated indexing costs a repeated read, by
    design, precisely so that holding a 500-entry ``TimeSeries`` costs no more
    memory than holding its plan.

    :param source: a glob pattern, a single path, or an iterable of paths (see
        :func:`sequence_entries`).
    :param read_kwargs: forwarded to :func:`meshioplusplus.read` on every
        access (``points_only``, ``arrays``, ...).

    .. code-block:: python

        series = TimeSeries("out_*.vtu")
        len(series)                  # 12, without reading anything heavy
        t0, mesh0 = series[0]        # exactly one read
        t_last, mesh_last = series[-1]
        for t, mesh in series:       # a fresh, independent pass each time
            ...
        series.times                 # [0.0, 1.0, ..., 11.0], from the plan alone
    """

    def __init__(
        self,
        source,
        *,
        file_format=None,
        times=None,
        time_from="auto",
        sort=False,
        **read_kwargs,
    ):
        if "time_step" in read_kwargs:
            raise TypeError(
                "meshio++: sequence: TimeSeries supplies time_step per entry; "
                "select a single step with meshioplusplus.read instead"
            )
        self._entries = sequence_entries(
            source,
            file_format=file_format,
            times=times,
            time_from=time_from,
            sort=sort,
        )
        self._file_format = file_format
        self._time_from = time_from
        self._read_kwargs = read_kwargs

    def __len__(self):
        return len(self._entries)

    def __getitem__(self, index):
        if isinstance(index, slice):
            return [self[i] for i in range(*index.indices(len(self)))]
        entry = self._entries[index]  # a plain list index: negative works too
        mesh = read(
            entry["path"],
            file_format=self._file_format or None,
            time_step=entry["step"],
            **self._read_kwargs,
        )
        return _resolve_time(entry, mesh, self._time_from), mesh

    def __iter__(self):
        for i in range(len(self)):
            yield self[i]

    def __repr__(self):
        return f"TimeSeries({len(self)} step(s))"

    @property
    def times(self):
        """Every step's time value, from the plan alone -- no reads."""
        return [e["time"] for e in self._entries]

    @property
    def paths(self):
        """Every step's source file path, from the plan alone -- no reads."""
        return [e["path"] for e in self._entries]

    def entries(self):
        """The full plan (see :func:`sequence_entries`): a list of
        ``{"path", "step", "time", "time_source"}`` dicts, one per step."""
        return list(self._entries)


def _series_target_format(path, file_format):
    """The format a multi-step write to ``path`` would use."""
    from ._helpers import _write_format_for_path

    if file_format:
        return file_format
    return _write_format_for_path(pathlib.Path(str(path)))


#: The write options of the series writers that are not built from them directly, where
#: a mistyped or unsupported one would be lost.
_SERIES_OPTIONS = {
    "gid": (),
    "selafin": (),
    "ugrid_nc": (),
    "vtkhdf": ("dataset_type", "mode", "compression", "compression_opts"),
    "xdmf": ("data_format", "compression", "compression_opts"),
}


def _check_series_target(path, file_format):
    """Refuse a multi-step write to a format that cannot hold one, by name."""
    fmt = _series_target_format(path, file_format)

    if fmt not in _SERIES_WRITERS:
        raise WriteError(
            f"meshio++: sequence: format '{fmt}' cannot hold a multi-step "
            f"series (only {' / '.join(repr(f) for f in _SERIES_WRITERS)} can); "
            "write one file per step with an output path containing '{step}' "
            "instead"
        )


def write_sequence(path, steps, *, file_format=None, **write_kwargs):
    """Write an iterable of ``(time, mesh)`` pairs.

    A ``{step}``/``{index}`` token in ``path`` writes one file per step
    (fan-out); a plain path writes one multi-step file (fan-in), and a format that
    cannot hold several steps raises by name -- never a silent truncation to the
    first step.

    Streams: at most one ``Mesh`` is held, so ``steps`` may be a generator over
    a dataset far larger than memory.

    ``write_kwargs`` go to the format's writer: that of one file per step, or its
    series writer (for XDMF ``data_format``, ``"HDF"`` or ``"XML"``, and
    ``compression="gzip"`` with ``compression_opts``). One it does not take is a
    ``TypeError``.

    :returns: the list of paths written.
    """
    if pattern_has_token(path):
        # The zero-padding width comes from the total count, which only a sized
        # iterable can report. A generator gets the default width of 4 for
        # every file -- self-consistent, and never a run whose first files were
        # padded differently from its last, which is what deriving the width
        # from the running index would produce past 10000 steps.
        count = len(steps) if hasattr(steps, "__len__") else 0
        written = []
        for i, (time, mesh) in enumerate(steps):
            out = expand_pattern(path, i, count)
            mesh.field_data[TIME_KEY] = _time_array(time)
            write(out, mesh, file_format=file_format or None, **write_kwargs)
            written.append(out)
        return written

    _check_series_target(path, file_format)

    fmt = _series_target_format(path, file_format)
    if fmt in _SERIES_OPTIONS:
        known = _SERIES_OPTIONS[fmt]
        unknown = sorted(set(write_kwargs) - set(known))
        if unknown:
            raise TypeError(
                f"meshio++: sequence: the '{fmt}' series writer does not take "
                f"{', '.join(unknown)} (it takes {', '.join(known) or 'no options'})"
            )

    if fmt == "usd":
        from .usd._usd import SeriesWriter

        # Pushed, like XDMF's: one stage, one time sample per step, topology
        # re-authored only when it changes -- so one mesh is alive at a time.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "exodus":
        from .exodus import TimeSeriesWriter

        if write_kwargs:
            raise ValueError("Exodus series writer does not accept write options")
        with TimeSeriesWriter(path) as writer:
            wrote_grid = False
            for time, mesh in steps:
                if not wrote_grid:
                    writer.write_points_cells(mesh)
                    wrote_grid = True
                writer.write_data(time, mesh)
        return [str(path)]

    if fmt == "femap":
        from .femap import SeriesWriter

        # Pushed: the mesh with the first step, then one output set per step.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "med":
        from .med import SeriesWriter

        # Pushed: the mesh with the first step, then one step group per field.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "tecplot":
        from .tecplot import SeriesWriter

        # Pushed: each step's zones, appended with their solution time.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "cgns":
        from .cgns import SeriesWriter

        # Pushed: the mesh with the first step, then one FlowSolution_t per step; the
        # iterative data is written when the writer closes.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "ensight":
        from .ensight import SeriesWriter

        # Pushed: the geometry with the first step, then one variable file per step;
        # the case file with its TIME section is written when the writer closes.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "gmsh":
        from .gmsh import SeriesWriter

        # Pushed: the mesh with the first step, then each step's data sections.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "unv":
        from .unv import SeriesWriter

        # Pushed: the mesh with the first step, then each step's results datasets.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "frd":
        from .frd import SeriesWriter

        # Pushed: the mesh with the first step, then one increment per step.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "radioss_th":
        from .radioss_th import SeriesWriter

        # Pushed: the descriptions with the first step, then one output per step.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "nastran_op2":
        from .nastran_op2 import SeriesWriter

        # Pushed: each step's tables are held, and the file is assembled when
        # the writer closes (a result table holds every step).
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "radioss_anim":
        from .radioss_anim import SeriesWriter

        # Pushed: one numbered file per step.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return list(writer.paths)

    if fmt == "marc_t19":
        from .marc import SeriesWriter

        # Pushed: an increment per mesh, the file written when the writer closes.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "szplt":
        from .szplt import SeriesWriter

        # Pushed: a strand of zones per step into one .szplt file.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "vtx":
        from .vtx import SeriesWriter

        # Pushed: a step per mesh into one .bp directory.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "openfoam":
        from .openfoam import SeriesWriter

        # Pushed: the polyMesh once, a time directory of fields per step.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "lsdyna_d3plot":
        from .lsdyna_d3plot import SeriesWriter

        # Pushed: the geometry once, a state per step.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "ansys_rst":
        from .ansys_rst import SeriesWriter

        # Pushed: the model once, a result set per step.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "xplt":
        from .xplt import SeriesWriter

        # Pushed: the mesh with the first step, then a state per step.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "nastran_h5":
        from .nastran_h5 import SeriesWriter

        # Pushed: the model with the first step, then a domain per step.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "lsdyna_binout":
        from .lsdyna_binout import SeriesWriter

        # Pushed: an output per step, assembled into the file when it closes.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "abaqus_fil":
        from .abaqus_fil import SeriesWriter

        # Pushed: the model with the first step, then an increment per step.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "pvd":
        from .pvd import SeriesWriter

        # Pushed: one `.vtu` per step next to the index, so one mesh is alive
        # at a time and the index lists every step finished so far.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "gltf":
        from .gltf import SeriesWriter

        # Pushed: base mesh at step 0, morph targets for subsequent steps.
        with SeriesWriter(path, **write_kwargs) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "ugrid_nc":
        from .ugrid_nc import SeriesWriter

        with SeriesWriter(path) as writer:
            for time, mesh in steps:
                writer.write_step(time, mesh)
        return [str(path)]

    if fmt == "selafin":
        from .selafin import SeriesWriter

        with SeriesWriter(path) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        return [str(path)]

    if fmt == "gid":
        from . import _core

        # Pull, not push: gid's series writer asks for the next step, so the
        # iterator is consumed one item at a time and only one mesh is ever
        # alive -- the same streaming property the XDMF branch below has.
        it = iter(steps)

        def _next():
            return next(it, None)

        _core.gid_write_series(str(path), _next)
        return [str(path)]

    with _SeriesWriter(path, fmt, **write_kwargs) as writer:
        for time, mesh in steps:
            writer.write(time, mesh)
    return [str(path)]


def _time_array(value):
    import numpy as np

    return np.array([float(value)])


class _SeriesWriter:
    """One interface over the pushed time-series writers (XDMF and VTKHDF).

    For XDMF it prefers the C++ one (``_core.XdmfTimeSeriesWriter``) because it
    writes its heavy-data companion as a **sibling** of the ``.xdmf``, whereas the
    pure-Python ``xdmf.TimeSeriesWriter`` writes ``<stem>.h5`` relative to the
    process's working directory (a documented divergence -- see
    ``doc/xdmf_time_series.md``). For a sequence the output path is routinely
    not in the CWD, so the Python writer would leave a ``.xdmf`` pointing at a
    companion that is not where it says it is.

    For VTKHDF (``fmt="vtkhdf"``) it prefers ``_core.VtkhdfTimeSeriesWriter`` too,
    though the two write the same layout; both consume the step's point, cell and
    field data. ``options`` are ``vtkhdf.TimeSeriesWriter``'s: ``dataset_type``,
    ``mode``, ``compression`` and ``compression_opts``; for XDMF they are those of
    :meth:`_open_xdmf`.

    Falls back to the Python writer when the C++ one is unavailable (no HDF5 in
    the build, or an older ``_core``), which is the repo-wide shim pattern.
    """

    def __init__(self, path, fmt=None, **options):
        from . import _core

        self._path = str(path)
        self._wrote_grid = False
        self._vtkhdf = fmt == "vtkhdf"
        if self._vtkhdf:
            from .vtkhdf import TimeSeriesWriter as _PyVtkhdfWriter

            # Checks the options; the file is opened on entry, not here.
            self._impl = _PyVtkhdfWriter(self._path, **options)
            writer_cls = getattr(_core, "VtkhdfTimeSeriesWriter", None)
            if writer_cls is not None and getattr(_core, "__has_hdf5__", False):
                gzip = self._impl._gzip
                try:
                    self._impl = writer_cls(
                        self._path,
                        gzip_level=-1 if gzip is None else gzip,
                        mode=self._impl._mode,
                        dataset_type=self._impl._type,
                    )
                    self._cpp = True
                    return
                except Exception:
                    pass
            self._cpp = False
            return
        self._open_xdmf(**options)

    def _open_xdmf(self, data_format=None, compression=None, compression_opts=None):
        """``data_format`` is ``"HDF"`` or ``"XML"``; ``compression="gzip"`` with a
        level in ``compression_opts`` (4) compresses the HDF5 companion."""
        from . import _core

        if compression not in (None, "gzip"):
            raise WriteError(
                "meshio++: sequence: an XDMF series is compressed with 'gzip' or not "
                f"at all, got '{compression}'"
            )
        level = -1
        if compression is not None:
            level = 4 if compression_opts is None else int(compression_opts)
        # Follow the build, exactly like the registry's own xdmf entry does
        # ("HDF when HDF5 is available, XML otherwise"): an HDF-format series
        # is unreadable by a core with no HDF5 support, including the very
        # core that just wrote it, so relying on either writer's own default
        # of "HDF" would produce a file only the pure-Python (single-grid-only)
        # reader could ever read back.
        if data_format is None:
            data_format = "HDF" if getattr(_core, "__has_hdf5__", False) else "XML"
        elif data_format not in ("HDF", "XML"):
            raise WriteError(
                f"meshio++: sequence: an XDMF series has no data format '{data_format}' "
                "(use 'HDF' or 'XML')"
            )
        writer_cls = getattr(_core, "XdmfTimeSeriesWriter", None)
        if writer_cls is not None:
            try:
                self._impl = writer_cls(self._path, data_format, gzip_level=level)
                self._cpp = True
                return
            except Exception:
                pass
        from .xdmf import TimeSeriesWriter

        if level >= 0 and data_format == "HDF":
            raise WriteError(
                "meshio++: sequence: compressing an XDMF series needs the C++ core "
                "built with HDF5"
            )
        self._impl = TimeSeriesWriter(self._path, data_format)
        self._cpp = False

    def __enter__(self):
        self._impl.__enter__()
        self._wrote_grid = False
        return self

    def __exit__(self, *exc):
        return self._impl.__exit__(*exc)

    def write(self, time, mesh):
        if not self._wrote_grid:
            if self._cpp:
                self._impl.write_points_cells(mesh)
            else:
                self._impl.write_points_cells(
                    mesh.points, mesh.cells, regions=mesh.regions
                )
            self._wrote_grid = True
        if self._cpp:
            self._impl.write_data(time, mesh)
        elif self._vtkhdf:
            self._impl.write_data(
                time,
                point_data=mesh.point_data,
                cell_data=mesh.cell_data,
                field_data=mesh.field_data,
            )
        else:
            self._impl.write_data(
                time, point_data=mesh.point_data, cell_data=mesh.cell_data
            )


# --------------------------------------------------------------------------- #
# The settings-document driver.
# --------------------------------------------------------------------------- #


def _is_sequence_document(doc, input_path=None, output_path=None):
    """Whether a settings document describes a sequence rather than one file.

    True when it uses any sequence-only key, or when its output path carries a
    ``{step}``/``{index}`` token. The token counts because a document naming
    ``out_{step}.vtu`` obviously means a series -- writing a file with a
    literal brace in its name is nobody's intent.
    """
    if not isinstance(doc, dict):
        return False
    if any(key in doc for key in _SEQUENCE_DOC_KEYS):
        return True
    inp = doc.get("Input")
    if isinstance(inp, dict) and any(k in inp for k in _SEQUENCE_INPUT_KEYS):
        return True
    out = doc.get("Output")
    path = output_path
    if path is None and isinstance(out, dict):
        path = out.get("Path")
    if bool(path) and pattern_has_token(path):
        return True
    # Spatial v2 deliberately materializes one state (default first step),
    # matching the native typed runner and auxiliary Inputs. Only explicit
    # transient vocabulary above routes it to the sequence-schema rejection.
    if doc.get("Version") == 2:
        return False
    # A multi-step input aimed at a single-step output must not quietly become
    # step 0 -- route it here so the driver refuses by name. An explicit
    # Input.Options.TimeStep IS a deliberate single-step selection, so it opts
    # out. The probe is skipped for the formats that cannot carry time at all
    # (see _TIME_CAPABLE_READERS), which is what keeps it free.
    if not isinstance(inp, dict):
        return False
    if (inp.get("Options") or {}).get("TimeStep"):
        return False
    source = input_path if input_path is not None else inp.get("Path")
    if not source:
        return False
    return num_steps(source, inp.get("Format")) > 1


def _infer_mode(entries, out_path, stated):
    """Infer the mode, then check a stated one agrees. See ``doc/sequences.md``."""
    token = pattern_has_token(out_path)
    files = len({entry["path"] for entry in entries})
    if token:
        inferred = "fan-out" if files == 1 and len(entries) > 1 else "sequence"
    elif len(entries) > 1:
        if files == 1:
            raise ValueError(
                f"meshio++: sequence: the input has {len(entries)} time steps "
                f"but the output path '{out_path}' names a single file; add "
                "'{step}' to write one file per step, or select a single step "
                "(--time-step on the CLI, Input.Options.TimeStep in a settings "
                "document)"
            )
        inferred = "fan-in"
    else:
        inferred = "sequence"
    if stated not in (None, "auto") and stated != inferred:
        raise ValueError(
            f"meshio++: sequence: Mode says '{stated}' but the input ({files} "
            f"file(s), {len(entries)} step(s)) and output '{out_path}' describe "
            f"'{inferred}'"
        )
    return inferred


def _source_from_input(inp, input_path):
    """``Input`` -> the source argument :func:`sequence_entries` takes."""
    given = [k for k in ("Path", "Pattern", "Paths") if k in inp]
    if input_path is not None:
        return input_path
    if not given:
        raise ValueError(
            "meshio++: sequence: Input.Path is required (or Input.Pattern / "
            "Input.Paths)"
        )
    if len(given) > 1:
        raise ValueError(
            "meshio++: sequence: Input names more than one source; set exactly "
            "one of Path, Pattern or Paths"
        )
    if "Path" in inp:
        return inp["Path"]
    if "Pattern" in inp:
        if not inp["Pattern"]:
            raise ValueError("meshio++: sequence: Input.Pattern must not be empty")
        return inp["Pattern"]
    paths = inp["Paths"]
    if not isinstance(paths, list) or not paths:
        raise ValueError(
            "meshio++: sequence: Input.Paths must be a non-empty array of strings"
        )
    return list(paths)


class _ReadAhead:
    """The steps of a sequence in order, reading step ``i + 1`` on a second
    thread while step ``i`` is processed and written (``"Prefetch"``).

    The twin of the C++ engine's read-ahead: the same ``read`` call, so the
    mesh and the errors are the serial run's, and a failed read surfaces when
    its step is asked for, after the step before it was written. The native
    readers release the GIL, so the two overlap; a reader written in Python
    holds it and the run is as serial as before. The cost is a second mesh
    alive. Use it as a context manager so a pending read is waited for.
    """

    def __init__(self, entries, file_format, read_kwargs, enabled):
        self._entries = entries
        self._file_format = file_format
        self._read_kwargs = read_kwargs
        self._pool = None
        self._pending = None  # (index, Future)
        if enabled and len(entries) > 1:
            from concurrent.futures import ThreadPoolExecutor

            self._pool = ThreadPoolExecutor(max_workers=1)

    def _read(self, index):
        entry = self._entries[index]
        return read(
            entry["path"],
            file_format=self._file_format or None,
            time_step=entry["step"],
            **self._read_kwargs,
        )

    def read(self, index):
        if self._pending is not None and self._pending[0] == index:
            future = self._pending[1]
            self._pending = None
            mesh = future.result()
        else:
            mesh = self._read(index)
        if self._pool is not None and index + 1 < len(self._entries):
            self._pending = (index + 1, self._pool.submit(self._read, index + 1))
        return mesh

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        if self._pool is not None:
            self._pool.shutdown(wait=True)
        return False


def _prefetch_flag(doc):
    """``Prefetch``: true or false, or the integers 1 and 0."""
    value = doc.get("Prefetch", False)
    if isinstance(value, bool):
        return value
    if isinstance(value, int) and value in (0, 1):
        return bool(value)
    raise ValueError(
        "meshio++: pipeline: the settings document.Prefetch must be true, false, "
        "1 or 0"
    )


def _run_one(args, mesh=None):
    """One (read -> chain -> write) unit.

    The whole point of the parallel path is that each file is independent --
    so the unit takes plain data and returns plain data. A ``mesh`` the
    caller already read (the read-ahead's) skips the read.
    """
    (
        entry,
        index,
        count,
        file_format,
        read_kwargs,
        steps_spec,
        out_path,
        out_format,
        write_kwargs,
        time_from,
    ) = args
    from ._pipeline import _apply_step

    if mesh is None:
        mesh = read(
            entry["path"],
            file_format=file_format or None,
            time_step=entry["step"],
            **read_kwargs,
        )
    time = _resolve_time(entry, mesh, time_from)
    steps, warnings = [], []
    for step in steps_spec:
        mesh = _apply_step(mesh, step, steps, warnings)
    token = pattern_has_token(out_path)
    if token:
        # `meshio:time` labels a file that is one step OF A SERIES, so it is
        # attached only for a pattern. A document with a single plain output
        # must produce byte-identical output to the single-file pipeline it
        # degenerates to.
        mesh.field_data[TIME_KEY] = _time_array(time)
    path = expand_pattern(out_path, index, count) if token else str(out_path)
    write(path, mesh, file_format=out_format or None, **write_kwargs)
    return steps, warnings


def run_sequence_pipeline(settings, input_path=None, output_path=None):
    """Run a whole sequence settings document: expand, then per step read ->
    apply the chain -> write.

    The sequence-aware twin of :func:`meshioplusplus.run_pipeline`, which
    delegates here automatically for a document that uses any sequence key or
    names a ``{step}``/``{index}`` output. See ``doc/sequences.md`` for the
    schema, the ordering rule and the mode-inference table.

    :returns: the run report ``{"steps": [...], "warnings": [...]}`` -- one
        entry per (step, op), PascalCase counter keys, exactly as the
        single-file runner's.
    """
    from ._pipeline import (
        _check_keys,
        _read_kwargs_from,
        _resolve_settings,
        _validate_step,
        _write_kwargs_from,
    )

    doc = _resolve_settings(settings)
    if not isinstance(doc, dict):
        raise ValueError("meshio++: pipeline: the settings document must be an object")
    _check_keys(
        doc,
        "the settings document",
        (
            "Version",
            "Input",
            "Operations",
            "Output",
            "Mode",
            "Parallel",
            "Prefetch",
            "Workers",
            "Resample",
        ),
    )
    resample = _resample_spec(doc.get("Resample"))
    version = doc.get("Version", 1)
    if not isinstance(version, int) or isinstance(version, bool) or version != 1:
        # Version 2 is a SPATIAL schema (see doc/pipeline.md): auxiliary file
        # inputs and terminal fan-out over one mesh. It is parsed and run by
        # `run_pipeline`, and the transient sequence vocabulary it does not use
        # is not its to validate.
        raise ValueError(
            f"meshio++: pipeline: unsupported Version {version!r} in a sequence "
            "document (Version 1 handles transient runs; spatial Version 2 is "
            "run by run_pipeline)"
        )

    inp = doc.get("Input")
    out = doc.get("Output")
    if not isinstance(inp, dict):
        raise ValueError("meshio++: pipeline: Input is required and must be an object")
    if not isinstance(out, dict):
        raise ValueError("meshio++: pipeline: Output is required and must be an object")
    _check_keys(
        inp,
        "Input",
        ("Path", "Format", "Options", "Pattern", "Paths", "Times", "TimeFrom"),
    )
    _check_keys(out, "Output", ("Path", "Format", "Encoding", "Codec", "FloatFormat"))

    mode = doc.get("Mode")
    if mode is not None and mode not in ("auto", "sequence", "fan-in", "fan-out"):
        raise ValueError(
            "meshio++: sequence: Mode must be 'sequence', 'fan-in' or "
            f"'fan-out', not {mode!r}"
        )
    workers = doc.get("Workers", 0)
    if not isinstance(workers, int) or isinstance(workers, bool) or workers < 0:
        raise ValueError(
            "meshio++: sequence: Workers must be a non-negative integer "
            "(0 means one per core)"
        )

    out_path = output_path if output_path is not None else out.get("Path")
    if not out_path:
        raise ValueError("meshio++: pipeline: Output.Path is required")
    source = _source_from_input(inp, input_path)

    warnings = []
    read_kwargs = _read_kwargs_from(inp, warnings)
    steps_spec = doc.get("Operations", [])
    if not isinstance(steps_spec, list):
        raise ValueError("meshio++: pipeline: Operations must be an array of steps")
    # Validate the whole chain before anything is read: a typo in step 7 must
    # not cost reading 500 files first.
    for step in steps_spec:
        _validate_step(step)
    write_kwargs = _write_kwargs_from(out, out_path)

    entries = sequence_entries(
        source,
        file_format=inp.get("Format"),
        times=doc["Input"].get("Times") if "Times" in inp else None,
        time_from=inp.get("TimeFrom", "auto"),
    )
    if resample is not None:
        return _run_resampled(
            entries,
            resample,
            inp,
            read_kwargs,
            steps_spec,
            out_path,
            out.get("Format"),
            write_kwargs,
            warnings,
        )
    resolved_mode = _infer_mode(entries, out_path, mode)

    fallbacks = sum(1 for e in entries if e["time_source"] == "index")
    if fallbacks and inp.get("TimeFrom") != "index":
        warnings.append(
            f"sequence: no time value found for {fallbacks} of {len(entries)} "
            "entr(ies); using the integer index for those"
        )

    parallel = bool(doc.get("Parallel", False))
    prefetch = _prefetch_flag(doc)
    if parallel and resolved_mode == "fan-in":
        # Not a silent serialization: the series writer is one stateful handle
        # whose steps must be appended in order, and the obvious workaround
        # (parallel reads feeding an ordered queue) would hold `workers + 1`
        # meshes and break the streaming invariant. See doc/sequences.md.
        raise ValueError(
            "meshio++: sequence: Parallel is not available for a fan-in; the "
            "series writer appends steps in order, and buffering them would "
            "break the streaming guarantee"
        )

    steps_report = []
    if resolved_mode == "fan-in":
        _check_series_target(out_path, out.get("Format"))

        def _steps():
            # Streaming: one mesh enters scope per iteration and leaves it
            # (two with Prefetch: the next step is read while this one runs).
            with _ReadAhead(
                entries, inp.get("Format"), read_kwargs, prefetch and not parallel
            ) as ahead:
                for i, entry in enumerate(entries):
                    mesh = ahead.read(i)
                    time = _resolve_time(entry, mesh, inp.get("TimeFrom", "auto"))
                    for step in steps_spec:
                        mesh = _apply_step_shim(mesh, step, steps_report, warnings)
                    yield time, mesh

        # write_sequence picks the target's own series writer (until v16.17.0
        # this built the XDMF one directly, so a fan-in to .gid, .pvd or .usd
        # wrote XDMF under that name).
        write_sequence(out_path, _steps(), file_format=out.get("Format") or None)
        return {"steps": steps_report, "warnings": warnings}

    jobs = [
        (
            entry,
            i,
            len(entries),
            inp.get("Format"),
            read_kwargs,
            steps_spec,
            out_path,
            out.get("Format"),
            write_kwargs,
            inp.get("TimeFrom", "auto"),
        )
        for i, entry in enumerate(entries)
    ]

    if parallel and len(jobs) > 1:
        # Files are embarrassingly parallel at the driver level. A thread pool:
        # the native reads, writes and operations release the GIL, and the
        # formats that reach HDF5 and the other non-thread-safe libraries
        # serialise themselves on a core lock instead of on the GIL (roadmap
        # 3.4.1), so threads scale where a process pool only added start-up and
        # pickling. Only this twin's own Python steps still hold the GIL.
        # ``map`` yields in submission order, so the report is identical to the
        # serial run's.
        from concurrent.futures import ThreadPoolExecutor

        with ThreadPoolExecutor(max_workers=workers or os.cpu_count()) as pool:
            for job_steps, job_warnings in pool.map(_run_one, jobs):
                steps_report.extend(job_steps)
                warnings.extend(job_warnings)
    else:
        with _ReadAhead(entries, inp.get("Format"), read_kwargs, prefetch) as ahead:
            for i, job in enumerate(jobs):
                job_steps, job_warnings = _run_one(job, ahead.read(i))
                steps_report.extend(job_steps)
                warnings.extend(job_warnings)
    return {"steps": steps_report, "warnings": warnings}


# --------------------------------------------------------------------------- #
# time resampling (v16.25.0)                                                   #
# --------------------------------------------------------------------------- #
_RESAMPLE_METHODS = ("linear", "nearest", "previous")


def resample_times_range(start, stop, step):
    """``start, start + step, ...`` up to ``stop`` inclusive (within a relative
    ``1e-9`` of a step, so ``0:1:0.1`` ends at 1)."""
    start, stop, step = float(start), float(stop), float(step)
    if not step > 0.0 or not all(math.isfinite(v) for v in (start, stop, step)):
        raise ValueError("meshio++: resample: a time range needs a positive step")
    if stop < start:
        raise ValueError("meshio++: resample: a time range needs Stop >= Start")
    count = math.floor((stop - start) / step + 1e-9) + 1
    if count > 10_000_000:
        raise ValueError(
            "meshio++: resample: a time range of more than ten million steps"
        )
    return [start + i * step for i in range(count)]


def parse_times(text):
    """Target times from the CLI spelling: ``START:STOP:STEP`` or ``T1,T2,...``."""
    text = str(text).strip()
    if text.count(":") == 2:
        a, b, c = text.split(":")
        return resample_times_range(float(a), float(b), float(c))
    return [float(t) for t in text.split(",") if t.strip()]


def resample_plan(source, targets, method="linear", extrapolate="error"):
    """``(lo, hi, weight)`` per target time: blend source step ``lo`` toward
    ``hi`` by ``weight`` (the twin of ``operations/sequence.hpp``'s)."""
    import bisect

    if method not in _RESAMPLE_METHODS:
        raise ValueError(
            f"meshio++: resample: unknown method '{method}' "
            "(expected linear, nearest or previous)"
        )
    t = [float(v) for v in source]
    if not t:
        raise ValueError("meshio++: resample: the source sequence has no steps")
    for i in range(1, len(t)):
        if not t[i] > t[i - 1]:
            raise ValueError(
                f"meshio++: resample: the source times must increase strictly, but step "
                f"{i} is at {t[i]:g} after {t[i - 1]:g}"
            )
    out = []
    for target in targets:
        target = float(target)
        if not math.isfinite(target):
            raise ValueError("meshio++: resample: a target time is not finite")
        if target < t[0] or target > t[-1]:
            if extrapolate != "clamp":
                raise ValueError(
                    f"meshio++: resample: target time {target:g} is outside the source range "
                    f'[{t[0]:g}, {t[-1]:g}] (pass Extrapolate "clamp" to take the end steps)'
                )
            k = 0 if target < t[0] else len(t) - 1
            out.append((k, k, 0.0))
            continue
        hi = bisect.bisect_left(t, target)
        if t[hi] == target:
            out.append((hi, hi, 0.0))
            continue
        lo = hi - 1
        if method == "linear":
            out.append((lo, hi, (target - t[lo]) / (t[hi] - t[lo])))
        elif method == "nearest":
            k = hi if t[hi] - target < target - t[lo] else lo
            out.append((k, k, 0.0))
        else:
            out.append((lo, lo, 0.0))
    return out


def _blend_py(a, b, w, blend_points):
    from ._mesh import Mesh

    def blend(x, y, what):
        x = np.asarray(x)
        y = np.asarray(y)
        if x.shape != y.shape:
            raise ValueError(
                f"meshio++: blend_steps: {what} has different shapes in the two steps"
            )
        if x.dtype.kind != "f" or y.dtype.kind != "f":
            return np.array(x if w < 0.5 else y, copy=True)
        out = (1.0 - w) * x.astype(np.float64) + w * y.astype(np.float64)
        return out.astype(x.dtype)

    if len(a.points) != len(b.points):
        raise ValueError(
            f"meshio++: blend_steps: the steps have {len(a.points)} and {len(b.points)} "
            "points; blending needs one topology across the steps"
        )
    if [(c.type, len(c.data)) for c in a.cells] != [
        (c.type, len(c.data)) for c in b.cells
    ]:
        raise ValueError("meshio++: blend_steps: the steps have different cell blocks")
    for what in ("point_data", "cell_data", "field_data"):
        if sorted(getattr(a, what)) != sorted(getattr(b, what)):
            raise ValueError(
                f"meshio++: blend_steps: the steps carry different {what} arrays"
            )
    out = Mesh(
        (
            blend(a.points, b.points, "the point array")
            if blend_points
            else a.points.copy()
        ),
        [c for c in a.cells],
        point_data={
            k: blend(v, b.point_data[k], f"point_data '{k}'")
            for k, v in a.point_data.items()
        },
        cell_data={
            k: [blend(x, y, f"cell_data '{k}'") for x, y in zip(v, b.cell_data[k])]
            for k, v in a.cell_data.items()
        },
        field_data={
            k: blend(v, b.field_data[k], f"field_data '{k}'")
            for k, v in a.field_data.items()
        },
    )
    out.regions = [r.copy() for r in (getattr(a, "regions", None) or [])]
    return out


def blend_steps(a, b, w: float, blend_points: bool = False):
    """``a`` with every floating-point data array blended toward ``b``:
    ``(1 - w) * a + w * b``.

    The two steps must share a topology -- the same point count, cell blocks
    and data arrays -- which a solver's output series has. Points,
    connectivity and regions come from ``a`` unless ``blend_points`` also
    blends the coordinates (a moving mesh); an integer array is taken from the
    nearer step. The kernel ``resample_sequence`` builds on.
    """
    from ._fallback import core_op_declined

    try:
        from . import _core

        return _core.blend_steps(a, b, float(w), bool(blend_points))
    except Exception as exc:
        if not core_op_declined(exc, "blend_steps"):
            raise
    return _blend_py(a, b, float(w), bool(blend_points))


def _resample_spec(spec):
    """The validated ``Resample`` block of a settings document, or None."""
    if spec is None:
        return None
    from ._pipeline import _check_keys

    if not isinstance(spec, dict):
        raise ValueError("meshio++: pipeline: Resample must be an object")
    _check_keys(
        spec, "Resample", ("Times", "TimesFrom", "Method", "Extrapolate", "BlendPoints")
    )
    times = spec.get("Times")
    if isinstance(times, dict):
        _check_keys(times, "Resample.Times", ("Start", "Stop", "Step"))
        times = resample_times_range(
            times.get("Start"), times.get("Stop"), times.get("Step")
        )
    elif times is not None:
        if not isinstance(times, list) or not all(
            isinstance(v, (int, float)) and not isinstance(v, bool) for v in times
        ):
            raise ValueError("meshio++: pipeline: Resample.Times must be numbers")
        times = [float(v) for v in times]
    times_from = spec.get("TimesFrom")
    if (not times) == (not times_from):
        raise ValueError(
            "meshio++: pipeline: Resample needs exactly one of Times and TimesFrom"
        )
    method = spec.get("Method", "linear") or "linear"
    if method not in _RESAMPLE_METHODS:
        raise ValueError(
            f"meshio++: resample: unknown method '{method}' (expected linear, nearest or previous)"
        )
    extrapolate = spec.get("Extrapolate", "error") or "error"
    if extrapolate not in ("error", "clamp"):
        raise ValueError(
            'meshio++: pipeline: Resample.Extrapolate must be "error" or "clamp"'
        )
    return {
        "times": times,
        "times_from": times_from,
        "method": method,
        "extrapolate": extrapolate,
        "blend_points": bool(spec.get("BlendPoints", False)),
    }


def sequence_times(source, file_format=None, times=None, time_from="auto"):
    """The resolved time of every step of a sequence: ``sequence_entries``'
    times, except that a single-step file whose only time is inside it
    (``field_data["meshio:time"]``) is read to find it."""
    entries = sequence_entries(
        source, file_format=file_format, times=times, time_from=time_from
    )
    return [_entry_time(e, file_format, time_from) for e in entries]


def _entry_time(entry, file_format, time_from, read_kwargs=None):
    if entry["time_source"] != "index" or time_from == "index":
        return float(entry["time"])
    mesh = read(
        entry["path"],
        file_format=file_format or None,
        time_step=entry["step"],
        **(read_kwargs or {}),
    )
    return float(_resolve_time(entry, mesh, time_from))


def _run_resampled(
    entries,
    rs,
    inp,
    read_kwargs,
    steps_spec,
    out_path,
    out_format,
    write_kwargs,
    warnings,
):
    """The resample stage: each target time from at most two source meshes."""
    fmt = inp.get("Format")
    time_from = inp.get("TimeFrom", "auto")
    targets = rs["times"]
    if not targets:
        targets = sequence_times(rs["times_from"], time_from=time_from)
    source = [_entry_time(e, fmt, time_from, read_kwargs) for e in entries]
    plan = resample_plan(source, targets, rs["method"], rs["extrapolate"])
    cache = []  # [(index, mesh)], at most two live meshes
    steps_report = []

    def fetch(i):
        for k, m in cache:
            if k == i:
                return m
        if len(cache) == 2:
            cache.pop(0)
        e = entries[i]
        cache.append(
            (
                i,
                read(
                    e["path"],
                    file_format=fmt or None,
                    time_step=e["step"],
                    **read_kwargs,
                ),
            )
        )
        return cache[-1][1]

    def target(k):
        lo, hi, w = plan[k]
        if lo == hi or w == 0.0:
            mesh = fetch(lo).copy()
        else:
            a = fetch(lo)
            b = fetch(hi)
            mesh = blend_steps(a, b, w, rs["blend_points"])
        for step in steps_spec:
            mesh = _apply_step_shim(mesh, step, steps_report, warnings)
        mesh.field_data[TIME_KEY] = _time_array(targets[k])
        return mesh

    n = len(targets)
    if pattern_has_token(out_path):
        for k in range(n):
            write(
                expand_pattern(out_path, k, n),
                target(k),
                file_format=out_format or None,
                **write_kwargs,
            )
    else:
        _check_series_target(out_path, out_format)
        write_sequence(
            out_path,
            ((targets[k], target(k)) for k in range(n)),
            file_format=out_format or None,
        )
    return {"steps": steps_report, "warnings": warnings}


def resample_sequence(
    source,
    output,
    times=None,
    times_from=None,
    method="linear",
    extrapolate="error",
    blend_points=False,
    file_format=None,
    time_from="auto",
    operations=None,
):
    """Resample a sequence onto new times -- align two solvers' timelines.

    :param source: the input sequence: a glob pattern or a list of paths.
    :param output: a ``{step}``/``{index}`` pattern (one file per target time)
        or a single series file of a format that carries time (XDMF, PVD, ...).
    :param times: the target times (a list, or ``"START:STOP:STEP"``).
    :param times_from: instead of ``times``, a second sequence's glob whose
        step times are the targets.
    :param method: ``"linear"`` (blend the bracketing steps), ``"nearest"`` or
        ``"previous"`` (sample and hold).
    :param extrapolate: ``"error"`` or ``"clamp"`` for targets outside the
        source range.
    :param blend_points: blend the point coordinates too (a moving mesh).
    :param file_format: the input format, when the extension does not say.
    :param time_from: where the source times come from (``"auto"``,
        ``"file"``, ``"filename"``, ``"index"``).
    :param operations: pipeline steps to run on every resampled step.
    :returns: the run report ``{"steps", "warnings"}``.
    """
    if isinstance(times, str):
        times = parse_times(times)
    inp = {"TimeFrom": time_from}
    if isinstance(source, (list, tuple)):
        inp["Paths"] = [str(p) for p in source]
    else:
        inp["Pattern"] = str(source)
    if file_format:
        inp["Format"] = file_format
    resample = {
        "Method": method,
        "Extrapolate": extrapolate,
        "BlendPoints": bool(blend_points),
    }
    if times is not None:
        resample["Times"] = [float(t) for t in times]
    if times_from is not None:
        resample["TimesFrom"] = str(times_from)
    return run_sequence_pipeline(
        {
            "Version": 1,
            "Input": inp,
            "Operations": list(operations or []),
            "Output": {"Path": str(output)},
            "Resample": resample,
        }
    )


def _apply_step_shim(mesh, step, steps, warnings):
    """Indirection so ``_pipeline`` is imported lazily (it imports this module)."""
    from ._pipeline import _apply_step

    return _apply_step(mesh, step, steps, warnings)
