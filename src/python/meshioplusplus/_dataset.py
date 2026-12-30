"""Dataset manifests: a hand-editable catalogue of solution outputs.

A training run is driven off a *directory of solution outputs* -- many cases,
each possibly a time series -- not one mesh. A :class:`DatasetManifest` is the
JSON document that catalogues such a collection: each entry records the
*source plan inputs* a :class:`~meshioplusplus.TimeSeries` needs (a pattern, a
path list, explicit times, ...), a split assignment, free-form tags, an
optional group path, and open notes/metadata.

Two rules shape everything here:

- **The manifest is the single source of truth, and hand-editing it is a
  first-class workflow.** The CLI (``meshioplusplus dataset ...``), the MCP
  tools and a plain text editor all read and write the same JSON;
  serialization is stable (sorted-by-nothing: entry order is preserved, keys
  are emitted in a fixed order) so hand edits and tool edits interleave
  without clobbering each other.
- **Entries record the plan inputs, never the resolved plan.** Caching
  resolved paths/steps/times in the file would make it a hidden cache that
  goes stale the moment a case directory changes; resolution is one
  :func:`~meshioplusplus.sequence_entries` call away and stays live.

The document is a settings-family JSON (the ``doc/pipeline.md`` /
``doc/sequences.md`` conventions): PascalCase keys, lowercase enum values,
``"Version": 1``, and strict parsing -- an unknown key anywhere is an error
naming the offender, never silently ignored. See ``doc/datasets.md``.
"""

import json
import os
import random
from dataclasses import dataclass, field
from dataclasses import fields as _dataclass_fields

from ._sequence import TimeSeries, sequence_entries

DATASET_MANIFEST_VERSION = 1

_TIME_FROM = ("auto", "file", "filename", "index")
_TOP_KEYS = ("Version", "Name", "Description", "Metadata", "Entries")
_ENTRY_KEYS = (
    "Id",
    "Source",
    "Target",
    "Split",
    "Tags",
    "Group",
    "Notes",
    "Thumbnail",
    "Metadata",
    "Stats",
)
#: The keys of one ``Stats`` record (one per source file; see
#: :meth:`DatasetManifest.compute_stats`).
_STATS_KEYS = (
    "Path",
    "Bytes",
    "MTimeNs",
    "Sha256",
    "Format",
    "Points",
    "Cells",
    "Blocks",
    "BoundsMin",
    "BoundsMax",
    "PointData",
    "CellData",
    "FieldData",
    "FullRead",
)
_SOURCE_KEYS = ("Pattern", "Path", "Paths", "Format", "Times", "TimeFrom", "Sort")


def _err(message):
    return ValueError(f"meshio++: dataset: {message}")


def _check_keys(obj, where, allowed):
    for key in obj:
        if key not in allowed:
            raise _err(f"unknown key '{key}' in {where} (known: {', '.join(allowed)})")


def _validate_source(source, where, block="Source"):
    """Validate a ``Source``-shaped object; returns a normalized plain-dict copy.

    ``block`` is the key being validated, so an entry's optional ``Target``
    reports ``Entries[0].Target.Paths ...`` rather than naming ``Source``.
    """
    where = f"{where}.{block}"
    if not isinstance(source, dict):
        raise _err(f"{where} must be an object")
    _check_keys(source, where, _SOURCE_KEYS)
    kinds = [k for k in ("Pattern", "Path", "Paths") if k in source]
    if len(kinds) != 1:
        raise _err(
            f"{where} needs exactly one of Pattern, Path or Paths "
            f"(got {', '.join(kinds) if kinds else 'none'})"
        )
    kind = kinds[0]
    out = {}
    if kind == "Paths":
        paths = source["Paths"]
        if not isinstance(paths, (list, tuple)) or not paths:
            raise _err(f"{where}.Paths must be a non-empty array of paths")
        if not all(isinstance(p, str) and p for p in paths):
            raise _err(f"{where}.Paths entries must be non-empty strings")
        out["Paths"] = list(paths)
    else:
        value = source[kind]
        if not isinstance(value, str) or not value:
            raise _err(f"{where}.{kind} must be a non-empty string")
        out[kind] = value
    if "Format" in source:
        if not isinstance(source["Format"], str) or not source["Format"]:
            raise _err(f"{where}.Format must be a non-empty string")
        out["Format"] = source["Format"]
    if "Times" in source:
        times = source["Times"]
        if not isinstance(times, (list, tuple)) or not all(
            isinstance(t, (int, float)) and not isinstance(t, bool) for t in times
        ):
            raise _err(f"{where}.Times must be an array of numbers")
        out["Times"] = [float(t) for t in times]
    if "TimeFrom" in source:
        if source["TimeFrom"] not in _TIME_FROM:
            raise _err(
                f"{where}.TimeFrom must be one of "
                f"{', '.join(repr(v) for v in _TIME_FROM)}"
            )
        out["TimeFrom"] = source["TimeFrom"]
    if "Sort" in source:
        if not isinstance(source["Sort"], bool):
            raise _err(f"{where}.Sort must be true or false")
        if kind != "Paths":
            # A pattern is always sorted and a single path has nothing to
            # sort; accepting the key there would imply a choice that does
            # not exist.
            raise _err(f"{where}.Sort applies only with Paths")
        out["Sort"] = source["Sort"]
    return out


def _coerce_source(source, where, block="Source"):
    """A Source object, a plain string, or a list of paths -> a validated dict."""
    if isinstance(source, dict):
        return _validate_source(source, where, block=block)
    if isinstance(source, (str, os.PathLike)):
        text = os.fspath(source)
        key = "Pattern" if ("*" in text or "?" in text) else "Path"
        return _validate_source({key: text}, where, block=block)
    return _validate_source(
        {"Paths": [os.fspath(p) for p in source]}, where, block=block
    )


def _validate_thumbnail(value):
    if value is None:
        return None
    if not isinstance(value, (str, os.PathLike)) or not os.fspath(value):
        raise _err("the thumbnail must be a non-empty path")
    return os.fspath(value)


def _validate_stats(value, where):
    if value is None:
        return ()
    if not isinstance(value, (list, tuple)):
        raise _err(f"{where} must be an array of objects")
    out = []
    for i, record in enumerate(value):
        here = f"{where}[{i}]"
        if not isinstance(record, dict):
            raise _err(f"{here} must be an object")
        _check_keys(record, here, _STATS_KEYS)
        for key in ("Path", "Sha256"):
            if not isinstance(record.get(key), str) or not record[key]:
                raise _err(f"{here}.{key} is required and must be a non-empty string")
        out.append(dict(record))
    return tuple(out)


def _stats_record(path, stored_path, size, mtime_ns, sha256):
    """One ``Stats`` record from :func:`~meshioplusplus.read_metadata` (no full
    read where the format has a metadata path)."""
    from ._helpers import read_metadata

    meta = read_metadata(path)
    record = {
        "Path": stored_path,
        "Bytes": size,
        "MTimeNs": mtime_ns,
        "Sha256": sha256,
        "Format": meta.get("format", ""),
        "Points": int(meta.get("num_points", 0)),
        "Cells": int(meta.get("num_cells", 0)),
        "Blocks": [
            [b["type"], int(b["num_cells"])] for b in meta.get("cell_blocks", [])
        ],
        "PointData": list(meta.get("point_data_names", [])),
        "CellData": list(meta.get("cell_data_names", [])),
        "FieldData": list(meta.get("field_data_names", [])),
        "FullRead": bool(meta.get("fell_back_to_full_read", False)),
    }
    if "bbox_min" in meta and "bbox_max" in meta:
        record["BoundsMin"] = [float(v) for v in meta["bbox_min"]]
        record["BoundsMax"] = [float(v) for v in meta["bbox_max"]]
    return record


def _source_stem(source):
    """The id an entry with this Source gets by default: its file stem."""
    if "Paths" in source:
        text = source["Paths"][0]
    else:
        text = source.get("Pattern", source.get("Path"))
    stem = os.path.splitext(os.path.basename(text))[0]
    stem = stem.replace("*", "").replace("?", "").rstrip("-_.")
    if not stem:
        raise _err(f"cannot derive an id from {text!r}; pass one explicitly")
    return stem


def _validate_metadata(value, where):
    if value is None:
        return {}
    if not isinstance(value, dict):
        raise _err(f"{where} must be an object")
    return dict(value)


def _resolve_source_path(path, base_dir):
    from ._remote import is_url

    if base_dir and not os.path.isabs(path) and not is_url(path):
        # Stored paths are "/"-separated (see portable_relpath); split them so
        # that a Windows path comes out with backslashes throughout.
        return os.path.join(base_dir, *os.fspath(path).split("/"))
    return path


def portable_relpath(path, base_dir):
    """``os.path.relpath(path, base_dir)``, normalized to ``/`` for storage.

    A manifest is meant to be portable, hand-editable JSON (``doc/datasets.md``),
    so a relative source written by one platform must resolve correctly when
    read back on another -- and `_glob`'s own directory/glob split
    (``_sequence.py``) takes the rightmost of either ``/`` or ``os.sep``, so a
    stored path that already uses the *native* separator on Windows works there
    too. The one thing that must never happen is writing a bare
    ``os.path.relpath()`` result: on Windows that is backslash-separated, and a
    manifest checked out and read back on Linux/macOS would then see a literal
    backslash as part of a filename, matching nothing.
    """
    return os.path.relpath(path, base_dir).replace(os.sep, "/")


@dataclass(frozen=True)
class DatasetEntry:
    """One catalogued case: a source plan plus its curation state.

    Immutable -- curation goes through :class:`DatasetManifest`, which
    replaces entries wholesale, so no half-updated entry is ever observable.
    ``base_dir`` (the directory relative source paths resolve against; set by
    :meth:`DatasetManifest.load`) is carried for resolution only and is not
    part of the document or of equality.

    ``target`` is an optional **second** source of the same shape, describing
    the paired series a coarse/fine problem needs -- a superresolution model
    trains on ``(Source, Target)`` pairs. It is absent for most entries, and
    absent means *self-supervised*: one mesh supplying both sides, which is the
    usual shape of a superresolution dataset since you normally have only the
    high-resolution solve.
    """

    id: str
    source: dict
    target: dict = None
    split: str = None
    tags: tuple = ()
    group: str = None
    notes: str = None
    metadata: dict = field(default_factory=dict)
    #: A picture of the case: the path of a PNG, resolved like a source path
    #: (against the manifest's directory when relative). ``None`` when there is
    #: none. A key of the document since v16.37.0: an older reader refuses a
    #: manifest that carries it, by name, as it does any unknown key.
    thumbnail: str = None
    #: Per-file statistics, one record per source file in plan order, as
    #: :meth:`DatasetManifest.compute_stats` measured them (points, cells,
    #: blocks, bounds, data names, the file's size, mtime and SHA-256). A record
    #: of what was measured, keyed by digest, not a cache of the plan: a file
    #: that changed since is measured again by the next ``compute_stats``. A
    #: key of the document since roadmap 12.3 (after v20.2.0).
    stats: tuple = ()
    base_dir: str = field(default=None, compare=False)

    @classmethod
    def from_dict(cls, obj, *, where="Entries[?]", base_dir=None):
        if not isinstance(obj, dict):
            raise _err(f"{where} must be an object")
        _check_keys(obj, where, _ENTRY_KEYS)
        entry_id = obj.get("Id")
        if not isinstance(entry_id, str) or not entry_id:
            raise _err(f"{where}.Id is required and must be a non-empty string")
        if "Source" not in obj:
            raise _err(f"{where}.Source is required")
        source = _validate_source(obj["Source"], where)
        target = None
        if obj.get("Target") is not None:
            target = _validate_source(obj["Target"], where, block="Target")
        split = obj.get("Split")
        if split is not None and (not isinstance(split, str) or not split):
            raise _err(f"{where}.Split must be a non-empty string")
        tags = obj.get("Tags", [])
        if not isinstance(tags, (list, tuple)) or not all(
            isinstance(t, str) and t for t in tags
        ):
            raise _err(f"{where}.Tags must be an array of non-empty strings")
        group = obj.get("Group")
        if group is not None and (not isinstance(group, str) or not group):
            raise _err(f"{where}.Group must be a non-empty string")
        notes = obj.get("Notes")
        if notes is not None and not isinstance(notes, str):
            raise _err(f"{where}.Notes must be a string")
        thumbnail = obj.get("Thumbnail")
        if thumbnail is not None and (not isinstance(thumbnail, str) or not thumbnail):
            raise _err(f"{where}.Thumbnail must be a non-empty string")
        metadata = _validate_metadata(obj.get("Metadata"), f"{where}.Metadata")
        stats = _validate_stats(obj.get("Stats"), f"{where}.Stats")
        return cls(
            id=entry_id,
            source=source,
            target=target,
            split=split,
            tags=tuple(tags),
            group=group,
            notes=notes,
            metadata=metadata,
            thumbnail=thumbnail,
            stats=stats,
            base_dir=base_dir,
        )

    def to_dict(self):
        """The entry as its document object -- PascalCase, optional keys
        omitted when empty so a hand-edited file stays minimal."""
        out = {"Id": self.id, "Source": dict(self.source)}
        if self.target:
            out["Target"] = dict(self.target)
        if self.split is not None:
            out["Split"] = self.split
        if self.tags:
            out["Tags"] = list(self.tags)
        if self.group is not None:
            out["Group"] = self.group
        if self.notes is not None:
            out["Notes"] = self.notes
        if self.thumbnail is not None:
            out["Thumbnail"] = self.thumbnail
        if self.metadata:
            out["Metadata"] = dict(self.metadata)
        if self.stats:
            out["Stats"] = [dict(r) for r in self.stats]
        return out

    def thumbnail_path(self, *, base_dir=None):
        """The thumbnail's path, resolved against ``base_dir`` (default: the
        manifest's directory), or ``None`` when the entry has none. The file is
        not checked: a thumbnail is a convenience, never a requirement."""
        if self.thumbnail is None:
            return None
        return _resolve_source_path(
            self.thumbnail, self.base_dir if base_dir is None else base_dir
        )

    def _url_digests(self):
        """The SHA-256 ``Stats`` records for each source that is a URL."""
        from ._remote import is_url

        return {r["Path"]: r["Sha256"] for r in self.stats if is_url(r["Path"])}

    def _resolved_source(self, base_dir, source=None):
        source = self.source if source is None else source
        base = self.base_dir if base_dir is None else base_dir
        if "Paths" in source:
            return [_resolve_source_path(p, base) for p in source["Paths"]]
        key = "Pattern" if "Pattern" in source else "Path"
        return _resolve_source_path(source[key], base)

    @staticmethod
    def _plan_kwargs(source):
        return {
            "file_format": source.get("Format"),
            "times": source.get("Times"),
            "time_from": source.get("TimeFrom", "auto"),
            "sort": source.get("Sort", False),
        }

    def _require_target(self, op):
        if not self.target:
            raise _err(
                f"entry '{self.id}' has no Target, so {op} has nothing to pair with "
                "(an entry without a Target is self-supervised: one mesh supplies "
                "both sides)"
            )
        return self.target

    def time_series(self, *, base_dir=None, **read_kwargs):
        """The entry's :class:`~meshioplusplus.TimeSeries` -- the Source
        mapped 1:1 onto the sequence machinery; plan only, no mesh read.

        A URL that ``Stats`` has a SHA-256 for is checked against it when it is
        read: a file that changed behind its URL is a ``ReadError``, not a
        silently different case. ``cache=directory`` keeps the downloads
        (:func:`~meshioplusplus.read`)."""
        digests = self._url_digests()
        if digests:
            read_kwargs.setdefault("sha256", digests)
        return TimeSeries(
            self._resolved_source(base_dir),
            **self._plan_kwargs(self.source),
            **read_kwargs,
        )

    def target_time_series(self, *, base_dir=None, **read_kwargs):
        """The paired ``Target`` series, or a named error when there is none.

        :meth:`time_series`' twin. Use :attr:`target` to test for one first --
        an entry without a ``Target`` is self-supervised, not broken.
        """
        target = self._require_target("target_time_series()")
        return TimeSeries(
            self._resolved_source(base_dir, target),
            **self._plan_kwargs(target),
            **read_kwargs,
        )

    def entries(self, *, base_dir=None):
        """The resolved :func:`~meshioplusplus.sequence_entries` plan
        (``{"path", "step", "time", "time_source"}`` dicts); no mesh read."""
        return sequence_entries(
            self._resolved_source(base_dir), **self._plan_kwargs(self.source)
        )

    def target_entries(self, *, base_dir=None):
        """The paired ``Target``'s resolved plan; no mesh read."""
        target = self._require_target("target_entries()")
        return sequence_entries(
            self._resolved_source(base_dir, target), **self._plan_kwargs(target)
        )


#: Two plans' times must agree to this, relatively, to count as the same step.
PAIRING_TIME_RTOL = 1e-9


def check_pairing(entry, *, base_dir=None):
    """Check that an entry's ``Source`` and ``Target`` describe the same steps.

    Returns the number of paired steps. An entry with no ``Target`` is
    self-supervised and pairs with itself, so this returns its own step count.

    Two things are checked, and the second is the one that matters. **Equal step
    counts** catches the obvious mismatch. **Agreeing times** catches the silent
    one: a coarse run written at a different output interval produces two plans
    of the same length whose steps are at different instants, so index pairing
    would train the model to map one moment onto another. That is a quiet
    corruption rather than a crash, so it is refused here.

    Times are only compared where both sides carry a real one -- a plan whose
    ``time_source`` is ``"index"`` says nothing about when its steps happened,
    so there is nothing to disagree with.
    """
    plan = entry.entries(base_dir=base_dir)
    if not entry.target:
        return len(plan)
    target = entry.target_entries(base_dir=base_dir)
    if len(plan) != len(target):
        raise _err(
            f"entry '{entry.id}' pairs {len(plan)} source steps with "
            f"{len(target)} target steps; a coarse/fine pair must have the same "
            "number of steps"
        )
    for step, (a, b) in enumerate(zip(plan, target)):
        if a.get("time_source") == "index" or b.get("time_source") == "index":
            continue
        ta, tb = float(a["time"]), float(b["time"])
        if abs(ta - tb) > PAIRING_TIME_RTOL * max(abs(ta), abs(tb), 1.0):
            raise _err(
                f"entry '{entry.id}' step {step} is at time {ta!r} in its Source "
                f"and {tb!r} in its Target; the two runs are not at the same "
                "instants (give both sides agreeing Times, or -- if the instants "
                "are not meaningful -- drop Times and set TimeFrom: index, which "
                "an explicit Times list always overrides)"
            )
    return len(plan)


class DatasetManifest:
    """An ordered, id-keyed collection of :class:`DatasetEntry`.

    See the module docstring for the two rules (single source of truth,
    plan inputs only) and ``doc/datasets.md`` for the document schema.
    """

    def __init__(
        self, entries=(), *, name=None, description=None, metadata=None, base_dir=None
    ):
        self.name = name
        self.description = description
        self.metadata = _validate_metadata(metadata, "Metadata")
        self.base_dir = base_dir
        self._entries = []
        self._by_id = {}
        for entry in entries:
            self._append(entry)

    # ------------------------------------------------------------------ #
    # Serialization                                                      #
    # ------------------------------------------------------------------ #
    @classmethod
    def load(cls, settings):
        """Load a manifest -- a dict, the JSON text itself, or a file path
        (the ``_resolve_settings`` tri-modal rule). Loading from a *file*
        records its directory as ``base_dir``, so relative source paths
        resolve against the manifest's own location and the file stays
        portable; dict/JSON-text loads resolve against the CWD."""
        base_dir = None
        if isinstance(settings, os.PathLike):
            settings = os.fspath(settings)
        if isinstance(settings, str) and not settings.lstrip().startswith("{"):
            base_dir = os.path.dirname(os.path.abspath(settings))
            with open(settings, "r", encoding="utf-8") as handle:
                doc = json.load(handle)
        elif isinstance(settings, str):
            doc = json.loads(settings)
        elif isinstance(settings, dict):
            doc = settings
        else:
            raise TypeError(
                "meshio++: dataset: the manifest must be a dict, JSON text or a path"
            )
        if not isinstance(doc, dict):
            raise _err("the manifest document must be an object")
        _check_keys(doc, "the manifest document", _TOP_KEYS)
        version = doc.get("Version", 1)
        if not isinstance(version, int) or isinstance(version, bool) or version != 1:
            raise _err(f"unsupported Version {version!r} (this build knows 1)")
        name = doc.get("Name")
        if name is not None and not isinstance(name, str):
            raise _err("Name must be a string")
        description = doc.get("Description")
        if description is not None and not isinstance(description, str):
            raise _err("Description must be a string")
        metadata = _validate_metadata(doc.get("Metadata"), "Metadata")
        raw_entries = doc.get("Entries", [])
        if not isinstance(raw_entries, list):
            raise _err("Entries must be an array")
        entries = [
            DatasetEntry.from_dict(obj, where=f"Entries[{i}]", base_dir=base_dir)
            for i, obj in enumerate(raw_entries)
        ]
        return cls(
            entries,
            name=name,
            description=description,
            metadata=metadata,
            base_dir=base_dir,
        )

    def to_dict(self):
        """The whole document, round-trip exact against :meth:`load`."""
        out = {"Version": DATASET_MANIFEST_VERSION}
        if self.name is not None:
            out["Name"] = self.name
        if self.description is not None:
            out["Description"] = self.description
        if self.metadata:
            out["Metadata"] = dict(self.metadata)
        out["Entries"] = [entry.to_dict() for entry in self._entries]
        return out

    def save(self, path):
        """Write the document (``indent=2``, trailing newline -- a stable
        serialization, so tool edits and hand edits diff cleanly). The saved
        location becomes ``base_dir``: relative sources now resolve against
        where the file actually is."""
        path = os.fspath(path)
        with open(path, "w", encoding="utf-8") as handle:
            json.dump(self.to_dict(), handle, indent=2)
            handle.write("\n")
        self.base_dir = os.path.dirname(os.path.abspath(path))
        for i, entry in enumerate(self._entries):
            self._entries[i] = self._with(entry, base_dir=self.base_dir)
            self._by_id[entry.id] = self._entries[i]

    # ------------------------------------------------------------------ #
    # Query                                                              #
    # ------------------------------------------------------------------ #
    def __len__(self):
        return len(self._entries)

    def __iter__(self):
        return iter(list(self._entries))

    def __contains__(self, entry_id):
        return entry_id in self._by_id

    def __getitem__(self, entry_id):
        try:
            return self._by_id[entry_id]
        except KeyError:
            raise KeyError(
                f"meshio++: dataset: no entry '{entry_id}' "
                f"(known: {', '.join(sorted(self._by_id)) or 'none'})"
            ) from None

    def __repr__(self):
        return f"DatasetManifest({len(self)} entr{'y' if len(self) == 1 else 'ies'})"

    def ids(self):
        """Every entry id, in entry order."""
        return [entry.id for entry in self._entries]

    def entries(self, *, split=None, tags=None, group=None):
        """The entries matching every given filter, in entry order.

        ``split`` is an exact match (an entry with no split matches only
        ``split=None``, i.e. no filter); ``tags`` means the entry must carry
        **all** of them; ``group`` matches the group path itself or any
        descendant (``"a/b"`` matches ``"a/b"`` and ``"a/b/c"``, never
        ``"a/bc"`` -- path segments, not string prefixes).
        """
        wanted_tags = set([tags] if isinstance(tags, str) else tags or ())
        selected = []
        for entry in self._entries:
            if split is not None and entry.split != split:
                continue
            if wanted_tags and not wanted_tags.issubset(entry.tags):
                continue
            if group is not None:
                have = entry.group or ""
                if have != group and not have.startswith(group + "/"):
                    continue
            selected.append(entry)
        return selected

    def splits(self):
        """``{split: entry count}``; entries with no split count under
        ``None``."""
        counts = {}
        for entry in self._entries:
            counts[entry.split] = counts.get(entry.split, 0) + 1
        return counts

    # ------------------------------------------------------------------ #
    # Curation                                                           #
    # ------------------------------------------------------------------ #
    def add(
        self,
        source,
        *,
        target=None,
        id=None,
        split=None,
        tags=(),
        group=None,
        notes=None,
        metadata=None,
        thumbnail=None,
        validate_source=True,
    ):
        """Add an entry and return it.

        ``source`` is a Source object (``{"Pattern": ...}``), a plain string
        (a pattern when it contains ``*``/``?``, else a path), or a list of
        paths. ``id=None`` derives one from the source's stem; a derived or
        given id colliding with an existing entry is an error, never a silent
        overwrite. ``validate_source=True`` expands the plan once
        (:func:`~meshioplusplus.sequence_entries`), so a glob matching
        nothing fails here, by name, not at first training access.

        ``target`` takes the same three shapes and records the paired series a
        coarse/fine problem needs. Leave it out for the ordinary case: an entry
        without a target is self-supervised.

        ``thumbnail`` is the path of a picture of the case (see
        :meth:`render_thumbnail`, which draws one).
        """
        source = _coerce_source(source, "add()")
        if target is not None:
            target = _coerce_source(target, "add()", block="Target")
        entry_id = self._derive_id(source) if id is None else id
        if not isinstance(entry_id, str) or not entry_id:
            raise _err("the entry id must be a non-empty string")
        if entry_id in self._by_id:
            raise _err(f"an entry '{entry_id}' already exists; pass a distinct id")
        entry = DatasetEntry(
            id=entry_id,
            source=source,
            target=target,
            split=split,
            tags=tuple([tags] if isinstance(tags, str) else tags),
            group=group,
            notes=notes,
            metadata=_validate_metadata(metadata, "metadata"),
            thumbnail=_validate_thumbnail(thumbnail),
            base_dir=self.base_dir,
        )
        if validate_source:
            entry.entries()  # raises, naming the offender, on a bad source
            if target is not None:
                entry.target_entries()
                check_pairing(entry)
        self._append(entry)
        return entry

    def remove(self, entry_id):
        """Remove the entry with this id (:class:`KeyError` if absent)."""
        entry = self[entry_id]
        self._entries.remove(entry)
        del self._by_id[entry_id]

    def set_split(self, ids, split):
        """Assign ``split`` (a string, or ``None`` to clear) to the given
        ids -- one id, an iterable, or ``"all"``."""
        if split is not None and (not isinstance(split, str) or not split):
            raise _err("the split must be a non-empty string or None")
        for entry_id in self._id_list(ids):
            self._replace(entry_id, split=split)

    def assign_splits(self, fractions, *, seed=0, by_group=False):
        """Assign every entry to a split by fractions, deterministically.

        ``fractions`` is ``{"train": 0.8, "valid": 0.1, "test": 0.1}`` and
        must sum to 1. The shuffle is ``random.Random(seed)`` over the sorted
        ids, so the same manifest and seed always produce the same
        assignment. ``by_group=True`` keeps entries sharing a ``Group``
        together (whole groups are assigned, targets counted in entries) --
        the leakage guard for cases that are variations of one another.
        """
        if not isinstance(fractions, dict) or not fractions:
            raise _err("fractions must be a non-empty {split: fraction} object")
        for split_name, frac in fractions.items():
            if not isinstance(split_name, str) or not split_name:
                raise _err("every split name must be a non-empty string")
            if not isinstance(frac, (int, float)) or isinstance(frac, bool) or frac < 0:
                raise _err(f"the fraction for '{split_name}' must be a number >= 0")
        total = sum(fractions.values())
        if abs(total - 1.0) > 1e-9:
            raise _err(f"the fractions must sum to 1 (got {total!r})")

        if by_group:
            units = {}
            for entry in self._entries:
                units.setdefault(entry.group or f"\x00{entry.id}", []).append(entry.id)
            unit_list = [units[key] for key in sorted(units)]
        else:
            unit_list = [[entry_id] for entry_id in sorted(self._by_id)]
        # A seeded, reproducible split: the generator is not for security.
        rng = random.Random(seed)
        rng.shuffle(unit_list)

        n = len(self._entries)
        names = list(fractions)
        # Cumulative targets; the last split takes every remaining entry, so
        # rounding never drops one.
        boundaries = []
        acc = 0.0
        for split_name in names[:-1]:
            acc += fractions[split_name]
            boundaries.append(int(round(acc * n)))
        boundaries.append(n)
        index, assigned = 0, 0
        for unit in unit_list:
            while index < len(names) - 1 and assigned >= boundaries[index]:
                index += 1
            for entry_id in unit:
                self._replace(entry_id, split=names[index])
            assigned += len(unit)

    def tag(self, ids, *, add=(), remove=()):
        """Add and/or remove tags on the given ids (one id, an iterable, or
        ``"all"``). Order of a tag list is preserved; duplicates never
        accumulate."""
        add = [add] if isinstance(add, str) else list(add)
        remove = {remove} if isinstance(remove, str) else set(remove)
        for entry_id in self._id_list(ids):
            entry = self[entry_id]
            tags = [t for t in entry.tags if t not in remove]
            tags += [t for t in add if t not in tags and t not in remove]
            self._replace(entry_id, tags=tuple(tags))

    def annotate(
        self, entry_id, *, notes=None, group=None, metadata=None, drop_metadata=()
    ):
        """Update an entry's notes/group/metadata. ``None`` leaves a field
        unchanged; ``metadata`` merges key-wise; ``drop_metadata`` removes
        keys."""
        entry = self[entry_id]
        changes = {}
        if notes is not None:
            changes["notes"] = notes
        if group is not None:
            changes["group"] = group
        if metadata is not None or drop_metadata:
            merged = dict(entry.metadata)
            merged.update(_validate_metadata(metadata, "metadata"))
            for key in (
                [drop_metadata] if isinstance(drop_metadata, str) else drop_metadata
            ):
                merged.pop(key, None)
            changes["metadata"] = merged
        if changes:
            self._replace(entry_id, **changes)

    def compute_stats(self, entry_id, *, resume=True, on_record=None, cache=None):
        """Measure each source file of an entry and record it in its ``Stats``.

        Each file is summarized by :func:`~meshioplusplus.read_metadata` (no
        full read where the format has a metadata path; ``FullRead`` says when
        it did not): points, cells, blocks, bounds when the summary has them,
        and the data names. Field value ranges are not recorded, since they
        need the arrays. The file's size, mtime and SHA-256 are kept with it.

        With ``resume=True`` (the default) a file already measured is not read
        again: one whose path, size and mtime match its record is skipped
        without being opened, and one whose SHA-256 matches a record (a copy, or
        a file touched without being changed) reuses that record. A file that
        changed is measured again. ``resume=False`` measures every file.

        A source that is a URL is downloaded, through ``cache`` when given
        (:func:`~meshioplusplus.read`), and recorded with no mtime; its SHA-256
        is what :meth:`DatasetEntry.time_series` checks later reads against.

        ``on_record(entry, done, total)`` is called after each file measured
        (not after each one skipped); the CLI saves the manifest there, so an
        interrupted run resumes where it stopped. Returns the updated entry.
        """
        from ._remote import fetched, file_sha256, is_url

        entry = self[entry_id]
        plan = entry.entries()
        previous = list(entry.stats) if resume else []
        by_path = {r["Path"]: r for r in previous}
        by_digest = {r["Sha256"]: r for r in previous}
        records = []
        measured = 0

        def measure(path, stored, size, mtime_ns):
            """Record one file; whether it had to be read for that."""
            known = by_path.get(stored)
            if (
                known is not None
                and not is_url(stored)
                and known.get("Bytes") == size
                and known.get("MTimeNs") == mtime_ns
            ):
                records.append(known)
                return False
            sha256 = file_sha256(path) if os.path.isfile(path) else ""
            same = by_digest.get(sha256) if sha256 else None
            if same is not None:
                records.append(dict(same, Path=stored, Bytes=size, MTimeNs=mtime_ns))
                return False
            # A directory store has no one digest: name it by its path, so two
            # directories never share a record.
            records.append(
                _stats_record(
                    path, stored, size, mtime_ns, sha256 or f"directory:{stored}"
                )
            )
            return True

        for step in plan:
            path = os.fspath(step["path"])
            if is_url(path):
                with fetched(path, step.get("format"), cache) as local:
                    new = measure(local, path, os.path.getsize(local), 0)
            else:
                stored = path
                if self.base_dir:
                    relative = portable_relpath(os.path.abspath(path), self.base_dir)
                    if not relative.startswith(".."):
                        stored = relative
                stat = os.stat(path)
                new = measure(path, stored, int(stat.st_size), int(stat.st_mtime_ns))
            if not new:
                continue
            measured += 1
            # Keep what is not yet re-measured, so a save here loses nothing.
            done_paths = {r["Path"] for r in records}
            pending = [r for r in previous if r["Path"] not in done_paths]
            self._replace(entry_id, stats=tuple(records + pending))
            if on_record is not None:
                on_record(self[entry_id], measured, len(plan))
        self._replace(entry_id, stats=tuple(records))
        return self[entry_id]

    def set_thumbnail(self, entry_id, path):
        """Record ``path`` (a PNG; ``None`` clears it) as the entry's
        thumbnail. A relative path is kept as given and resolves against the
        manifest's directory, like a source."""
        self._replace(entry_id, thumbnail=_validate_thumbnail(path))

    def render_thumbnail(
        self,
        entry_id,
        path=None,
        *,
        step=0,
        width=256,
        height=192,
        **render_options,
    ):
        """Draw a picture of an entry and record it as its thumbnail.

        The mesh is step ``step`` of the entry's ``Source`` (the first by
        default), drawn by the software rasterizer (:func:`~meshioplusplus.snapshot`,
        so no display is needed) at ``width`` x ``height`` pixels; any
        ``render_options`` (``color_by``, ``view``, ...) are passed through.
        ``path`` is where the PNG goes: by default ``thumbnails/<id>.png`` under
        the manifest's directory (the working directory for a manifest that has
        not been saved). It is stored relative to the manifest's directory when
        it lies under it, so the manifest stays portable. Returns the path
        written.
        """
        from ._render import snapshot

        entry = self[entry_id]
        series = entry.time_series()
        if not -len(series) <= step < len(series):
            raise _err(
                f"entry '{entry_id}' has {len(series)} step(s); there is no step {step}"
            )
        base = self.base_dir or os.getcwd()
        if path is None:
            path = os.path.join(base, "thumbnails", f"{entry_id}.png")
        path = os.fspath(path)
        if not path.lower().endswith(".png"):
            raise _err(f"a thumbnail is a .png file, not '{path}'")
        parent = os.path.dirname(os.path.abspath(path))
        os.makedirs(parent, exist_ok=True)
        _, mesh = series[step]
        snapshot(mesh, path, width=width, height=height, **render_options)
        absolute = os.path.abspath(path)
        stored = path
        if self.base_dir and not os.path.isabs(path):
            stored = portable_relpath(absolute, self.base_dir)
        elif self.base_dir:
            relative = portable_relpath(absolute, self.base_dir)
            if not relative.startswith(".."):
                stored = relative
        self._replace(entry_id, thumbnail=stored)
        return path

    # ------------------------------------------------------------------ #
    # Internals                                                          #
    # ------------------------------------------------------------------ #
    def _append(self, entry):
        if not isinstance(entry, DatasetEntry):
            raise TypeError("meshio++: dataset: entries must be DatasetEntry objects")
        if entry.id in self._by_id:
            raise _err(f"duplicate entry id '{entry.id}'")
        self._entries.append(entry)
        self._by_id[entry.id] = entry

    @staticmethod
    def _with(entry, **changes):
        # Derived from the dataclass rather than enumerated by hand: this runs
        # on every save(), so a field missing from the list would be silently
        # dropped from the document the next time the manifest is written.
        values = {f.name: getattr(entry, f.name) for f in _dataclass_fields(entry)}
        values.update(changes)
        return DatasetEntry(**values)

    def _replace(self, entry_id, **changes):
        entry = self[entry_id]
        replacement = self._with(entry, **changes)
        self._entries[self._entries.index(entry)] = replacement
        self._by_id[entry_id] = replacement

    def _id_list(self, ids):
        if ids == "all":
            return self.ids()
        ids = [ids] if isinstance(ids, str) else list(ids)
        if not ids:
            raise _err("no entry ids given")
        for entry_id in ids:
            self[entry_id]  # KeyError, naming the known ids, if absent
        return ids

    def _derive_id(self, source):
        stem = _source_stem(source)
        if stem in self._by_id:
            raise _err(f"the derived id '{stem}' already exists; pass a distinct id")
        return stem
