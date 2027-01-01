# Dataset manifests

A training run is driven off a *directory of solution outputs* — many cases, each possibly a time series — not one mesh. A **dataset manifest** is the JSON document that catalogues such a collection: what each case's files are, which split it belongs to, how it is tagged and grouped, and whatever notes or run parameters it needs to carry.

```python
import meshioplusplus as mio

manifest = mio.DatasetManifest.load("dataset_manifest.json")
manifest.entries(split="train")          # the curated view
series = manifest["case_0042"].time_series()   # one case as a TimeSeries
```

Two rules shape everything here:

- **The manifest is the single source of truth, and hand-editing it is a first-class workflow.** The [`dataset` CLI group](./cli#meshioplusplus-dataset), the [MCP tools](./mcp) and a plain text editor all read and write the same JSON; serialization is stable (entry order preserved, fixed key order, `indent=2`), so hand edits and tool edits interleave without clobbering each other.
- **Entries record the plan inputs, never the resolved plan.** An entry holds what a [`TimeSeries`](./sequences#timeseries) is *constructed from* — a pattern, a path list, explicit times — and resolution happens live, one `sequence_entries` call away. Caching resolved paths in the file would make it a hidden cache that goes stale the moment a case directory changes.

## The document

A settings-family JSON (the [pipeline](./pipeline) / [sequences](./sequences) conventions): PascalCase keys, lowercase enum values, `"Version": 1`, and **strict parsing** — an unknown key anywhere is an error naming the offender, never silently ignored.

```jsonc
{
  "Version": 1,
  "Name": "cylinder-campaign",            // optional
  "Description": "Re sweep, coarse",      // optional
  "Metadata": { "solver": "kratos" },     // optional, open object
  "Entries": [
    {
      "Id": "case_0042",                  // required, unique
      "Source": {                         // required: the TimeSeries plan inputs
        "Pattern": "runs/c42/out_*.vtu",  // exactly one of Pattern | Path | Paths
        "Format": "vtu",                  // optional forced input format
        "Times": [0.0, 0.1, 0.2],         // optional explicit times
        "TimeFrom": "auto",               // optional: auto | file | filename | index
        "Sort": false                     // optional, Paths only
      },
      "Split": "train",                   // optional (train/valid/test by convention)
      "Tags": ["re100", "coarse"],        // optional
      "Group": "cylinder/laminar",        // optional organizing path
      "Notes": "restarted at t=0.3",      // optional free text
      "Thumbnail": "thumbs/case_0042.png", // optional picture of the case (v16.37.0)
      "Metadata": { "Re": 100 }           // optional, open object
    }
  ]
}
```

| key | meaning |
|---|---|
| `Source.Pattern` | a glob — the [sequence glob language](./sequences#globs-and-ordering): `*`/`?` only, directory part literal, expansion natural-numeric sorted |
| `Source.Path` | a single file (possibly multi-step — each step becomes one entry of the case's series) |
| `Source.Paths` | an explicit ordered file list; `Sort: true` natural-sorts it |
| `Source.Times` / `TimeFrom` | the [time-value precedence](./sequences#where-time-values-come-from), verbatim |
| `Target` | an optional **second** source of the same shape, for a paired coarse/fine case — see [Paired cases](#paired-cases) below |
| `Split` | free string; exact-match filtering (`entries(split=...)`) |
| `Tags` | free strings; filtering requires **all** given tags |
| `Group` | slash-separated path; filtering matches the path or any descendant (path segments, not string prefixes) |
| `Notes` / `Metadata` | free text / open object for whatever a case needs to carry (provenance, run parameters, known issues) |
| `Thumbnail` | the path of a PNG picture of the case, resolved like a source path (against the manifest's directory when relative); see [Thumbnails](#thumbnails) |

**Relative paths resolve against the manifest file's directory** — a manifest loaded from `campaign/m.json` finds `cases/out_*.vtu` under `campaign/`, so the whole directory moves as one portable unit. A manifest loaded from a dict or JSON text (no file location) resolves against the CWD; `save(path)` makes the saved location the new anchor.

**A source can be a URL** (`s3://bucket/runs/c42/out_*.vtu`, `https://...`) when the optional `fsspec` is installed (the `remote` extra, plus `s3fs`, `gcsfs` or `adlfs` for an object store): a URL is never joined to the manifest's directory, a `Pattern` is expanded on the remote filesystem with the same natural-numeric sort, and each step is fetched when it is read. `compute_stats` records the SHA-256 of a URL's file in `Stats`, and from then on `time_series()` raises an error when the file behind the URL is another one; `cache=directory` on either keeps the downloads. See [remote files](./formats.md#remote-files).

## Python API

```python
m = mio.DatasetManifest()                       # or .load(dict | JSON text | path)
entry = m.add("runs/c42/out_*.vtu", split="train", tags=["re100"],
              metadata={"Re": 100})             # validates the glob NOW, by name
m.add(["a.vtu", "b.vtu"], id="pair")            # explicit list
m.assign_splits({"train": 0.8, "valid": 0.1, "test": 0.1}, seed=0)
m.tag("all", add=["raw"]); m.set_split("case_7", "test")
m.annotate("case_7", notes="sensor dropout", metadata={"exclude_reason": "…"})
m.save("dataset_manifest.json")

m.entries(split="train", tags=["re100"])        # filtered, in entry order
m.splits()                                      # {"train": 160, "valid": 20, ...}
for entry in m:
    for t, mesh in entry.time_series():         # one mesh alive at a time
        ...
```

- `add` derives an id from the source stem when none is given; a collision is a named error, never a silent overwrite. `validate_source=True` (default) expands the plan once so an empty glob fails at `add` time, not at first training access.
- `assign_splits` is deterministic — `random.Random(seed)` over the sorted ids — so the same manifest and seed always produce the same assignment; `by_group=True` assigns whole groups together (the leakage guard for cases that are variations of one another).
- `entry.time_series(**read_kwargs)` maps `Source` 1:1 onto [`TimeSeries`](./sequences#timeseries); `entry.entries()` returns the resolved `{"path", "step", "time", "time_source"}` plan without reading a mesh.

## Per-file statistics

An entry can carry what each of its files holds, measured once, so a manager or a split script sees sizes and extents without opening the files. `compute_stats(entry_id)` reads every file of the entry's `Source` through [`read_metadata`](./selective_read.md) (no full read where the format has a metadata path; `FullRead` records when it did not) and stores one record per file under the entry's `Stats` key:

```jsonc
"Stats": [
  { "Path": "runs/c42/out_0.vtu", "Bytes": 81234, "MTimeNs": 1767225600000000000,
    "Sha256": "9f2c…", "Format": "vtu", "Points": 1200, "Cells": 5400, "Blocks": 1,
    "BoundsMin": [0, 0, 0], "BoundsMax": [1, 1, 0.5],
    "PointData": ["T"], "CellData": [], "FieldData": [], "FullRead": false }
]
```

`Path` is stored as the source stores it (relative to the manifest). Bounds appear when the summary has them, and field value ranges are not recorded, since they need the arrays. A directory-shaped store (a Zarr or OpenFOAM case) has no single digest and records `directory:<path>` instead. With `resume=True` (the default) a file whose path, size and modification time match its record is not read again, and a file whose SHA-256 matches a record (moved or touched, same bytes) reuses it with its new path, size and time; `on_record(entry, measured, total)` is called after each measured file, which is where a caller saves. `DatasetEntry.stats` holds the records, `to_dict` and `from_dict` round-trip them, and a manifest without the key reads and writes as before.

On the command line, `dataset add --stats` measures the new entry and saves the manifest after every file, and `--resume` continues an interrupted run: an entry with the same id (the given `--id`, or the one derived from the source) and the same source is picked up rather than refused, and only the files not yet measured are read. An entry with that id and a different source is still an error. `dataset_add` and `dataset_update` take `stats` in the [MCP server](./mcp.md).

**Compatibility.** As with `Thumbnail`, a release before this one refuses a manifest that carries `Stats` by name, and `Version` stays 1.

## Thumbnails

An entry can carry a picture of itself (v16.37.0), so a manager shows what a case looks like without opening the file. The key is `Thumbnail`, the path of a PNG, stored relative to the manifest like a source. The manifest does not read or check the file: a thumbnail is a convenience, never a requirement, and a missing one is just a missing picture.

```python
m.render_thumbnail("case_0042", width=256, height=192, color_by="pressure", cmap="coolwarm")
# draws step 0 with the software rasterizer to thumbnails/case_0042.png beside the manifest,
# records it, and returns the path; step=-1 draws the last step instead
m.set_thumbnail("case_7", "pics/seven.png")     # an existing picture (None clears it)
m.add("runs/c43/out_*.vtu", thumbnail="pics/c43.png")
entry.thumbnail_path()                          # resolved against the manifest's directory
```

`render_thumbnail` is [`snapshot`](./tui) over the entry's `Source`, so it needs the compiled core but no display, GPU or optional extra, and any [render option](./tui#field-rendering) works (`view`, `color_by`, `streamlines`, ...). The command line has `dataset thumbnail` and `dataset add --thumbnail / --render-thumbnail`; the MCP `dataset_add` and `dataset_update` take `thumbnail` and `render_thumbnail`, with every path inside the sandbox.

**Compatibility.** Parsing is strict, so a release before v16.37.0 refuses a manifest that carries a `Thumbnail` by name (`unknown key 'Thumbnail'`), exactly as it refuses any key it does not know; `Version` stays 1, because a manifest without the key reads and writes identically everywhere. The [browser dataset manager](#curating-in-the-browser) shows the picture (from v24.0.0) on the manifest's card, beside the entry in the list and above its details, without opening the case: from the picked directory, or from the [companion process](./dashboard) when only that has the file. **Save preview as thumbnail** writes the current view as a 256 × 192 PNG to `thumbnails/<id>.png` and records it in the entry; a browser that cannot write into the directory downloads the picture instead and says where to put it.

## Curating in the browser

![The dataset-manager page: a curated manifest with three entries, previewing a transient case coloured by point data, with its step scrubber and per-array summary table](/viewer/dataset-manager.png)

The [dataset manager](https://loumalouomega.github.io/meshioplusplus/viewer/dataset.html) is a second page of the [browser viewer](./viewer) (v9.29.0): point it at a local case directory, add cases (single files, explicit lists, or a suggested `Pattern` verified to match your selection exactly; a [`.pmsh`](./formats/pmsh.md), [`.zarr`](./formats/zarr.md) or `.bp` directory counts as one file, v24.0.0), assign splits/tags/groups, edit notes and metadata, preview any entry through the viewer's own render pipeline — a multi-step case gets a step scrubber — and **Scan** the whole manifest to badge entries whose data arrays carry NaN/Inf before they corrupt a training split. Everything runs client-side against the same WASM build as the viewer; no file is uploaded anywhere. Since v10.22.0 the page opens on an **overview** of every manifest in the picked directory — a card per manifest with its split balance, tags, health badges and a thumbnail, sortable by health, plus a manifest **diff** view — and a card drills down into this curation view; see [the dashboard page](./dashboard).

It writes the **same JSON** this page documents, with the same serialization (so hand edits, CLI edits and UI edits diff cleanly), and refuses to load a document with unknown keys rather than silently dropping what it doesn't understand — the single-source-of-truth rule, enforced in both directions.

| capability | Chromium / Edge | Firefox / Safari |
|---|---|---|
| browse a case directory | File System Access picker | `webkitdirectory` input |
| save the manifest | **in place**, back into the picked directory | downloads a copy (the browser cannot write back) |
| reopen after a reload | **Reopen** button (the handle persists in IndexedDB; one click re-grants access) | re-pick the directory |

Since v9.30.0 the picked directory handle is remembered (best-effort, in IndexedDB — private mode or an unsupported browser silently degrades to re-picking): the next visit shows a **Reopen** button, whose click re-grants permission — the browser requires that user gesture, so nothing restores automatically — and a denied or stale handle is forgotten and falls back to a fresh pick.

The per-entry summary and the **Scan** also report **quality metrics** (v9.30.0): each preview's summary table gains the `quality:*` rows (worst scaled Jacobian, inverted/degenerate counts, …), and a scan badges entries with inverted cells alongside the NaN/Inf badge. One rule is load-bearing here: a quality metric's NaN means *"does not apply to this cell type"* by design (`compute_quality`'s own convention), so quality rows are **excluded** from the NaN/Inf bad-case counts — a quality row flags red only on actual inverted/degenerate cells or a negative scaled Jacobian.

Two knowingly-accepted gaps, stated rather than hidden: fraction-based `assign_splits` stays in Python/the CLI (its seeded shuffle is `random.Random`, which a JS reimplementation could only mimic approximately — a "same seed, different assignment" trap worse than absence), and JavaScript has no int/float distinction, so a Python-written `0.0` in `Times` normalizes to `0` on the first UI save (a one-time diff line; the values are equal).

## Relation to `write_dataset`'s manifest

[`write_dataset`](./ml#dataset-export-write_dataset) emits `meshioplusplus_dataset.json` — a **machine-written output artefact** (snake_case, layout-versioned, atomically written at the end of an export run) describing rows already on disk. A dataset manifest is the opposite: a **hand-edited input** describing sources still in their native formats. They stay separate documents deliberately; the natural composition is directional — iterate a manifest's split and feed each case to `write_dataset`, or use the [PhysicsNeMo adapter](./physicsnemo), which trains straight off the manifest with no export step at all.

## Paired cases

A superresolution model trains on *pairs*: a coarse field in, a fine field out. An entry describes that with an optional `Target`, a second source of exactly the same shape as `Source`:

```json
{
  "Id": "cyl_re100",
  "Source": { "Pattern": "coarse/out_*.vtu" },
  "Target": { "Pattern": "fine/out_*.vtu" },
  "Split": "train"
}
```

**Leave it out for the ordinary case.** An entry with no `Target` is *self-supervised*: one mesh supplies both sides, sampled onto a coarse grid and a fine one. That is the usual shape of a superresolution dataset, because you normally have only the high-resolution solve and make the coarse input by sampling it less finely — so `Target` is for the less common case where the coarse data is a genuinely separate run.

Two things are checked when a `Target` is present, and the second is the one that matters:

- **Equal step counts.** The obvious mismatch, refused by name.
- **Agreeing times.** A coarse run written at a different output interval produces two plans of the same length whose steps are at *different instants*. Pairing by index would then train the model to map one moment onto another — a quiet corruption rather than a crash, so it is refused too. Times are compared only where both sides carry a real one; a plan whose `time_source` is `index` says nothing about when its steps happened, so there is nothing to disagree with.

An explicit `Times` list always overrides `TimeFrom`, so the two cannot be combined to mean "ignore these times": declaring times is taken to mean them. If the instants genuinely carry no information, drop `Times` and set `TimeFrom: index` on both sides.

The pairing is checked at `dataset add` time, again when a training index is built, and reported per entry by `dataset_health` as `target_steps` / `pairing_error` — a broken pair counts as a bad entry.

```python
entry.target                    # the Target source dict, or None
entry.target_time_series()      # time_series()'s twin; raises by name when there is none
entry.target_entries()          # entries()'s twin
```

```bash
meshioplusplus dataset add m.json 'coarse/*.vtu' --target 'fine/*.vtu' --id cyl_re100
```

See [mesh and regular grids](./grids) for what the two sides become, and [the PhysicsNeMo adapter](./physicsnemo#grid-samples) for `grid_sample_pair` / `iter_grid_samples` / `grid_stats`.

## Per-surface entry points

| surface | entry point |
|---|---|
| Python | `DatasetManifest` / `DatasetEntry` |
| CLI | [`meshioplusplus dataset add / list / split / tag / annotate / thumbnail`](./cli#meshioplusplus-dataset) |
| MCP | `dataset_add` / `dataset_list` / `dataset_update` (sandboxed like `sequence`), plus `dataset_find` / `dataset_health` — the [dashboard](./dashboard#the-companion-process)'s server-side manifest discovery and health producer |
| PhysicsNeMo | [`iter_samples` / `field_stats` / `make_dataset` / `make_reader`](./physicsnemo), [`grid_sample_pair` / `iter_grid_samples` / `grid_stats`](./physicsnemo#grid-samples) for paired grids, and [`run_training` / `predict`](./physicsnemo#training-and-prediction) over a manifest's splits |

The manifest is Python-only (like `data export`): it never reaches the C++/WASM/C/Fortran core, and there is no native-CLI counterpart.
