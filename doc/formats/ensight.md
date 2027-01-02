# EnSight Gold (`.case` / `.encas` / `.geo`)

The [EnSight Gold](https://vis.lbl.gov/archive/NERSC/Software/ensight/doc/OnlineHelp/UM-C11.pdf) format: a small `.case` index file plus a Gold geometry file (conventionally `.geo`), the de-facto exchange format for EnSight/ParaView post-processing. Ansys names the case file `.encas`. [EnSight 6](#ensight-6) cases are read too. meshio++ handles geometry and `VARIABLE` point/cell/field data alike, in ASCII, C-binary and Fortran-binary form.

| | |
|---|---|
| **Format name** | `ensight` |
| **Extensions** | `.case`, `.encas`, `.geo` |
| **Read / Write** | ✓ / ✓ |
| **Extra dependencies** | — |

## Reading & writing

The native ASCII geometry adapter shares bounded line/prefix-number positioning while keeping its grammar, record skipping and owned names/results; binary adapters and writer code are unchanged. See the [cursor comparison](../benchmarks.md#shared-byte-and-record-cursors), which measures ASCII geometry rather than transient or binary fields.

```python
import meshioplusplus

mesh = meshioplusplus.read("out.case")          # or the .geo directly
meshioplusplus.ensight.write("out.case", mesh, binary=True)
meshioplusplus.ensight.write("out.case", mesh, fortran=True)   # Fortran binary
```

- **`binary`** — write C-binary geometry (default `True`); `False` writes ASCII (`%12.5e` floats — EnSight caps usable precision at 6 significant digits).
- **`fortran`** (v16.17.0) — write Fortran binary instead of C binary: the same records, each framed as a Fortran sequential unformatted record (a 4-byte length before and after it, in the host byte order), under a `"Fortran Binary"` first record; one record per string, count and array, each coordinate and variable component its own, the layout ParaView's `vtkEnSightGoldBinaryReader` reads. `fortran=True` with `binary=False` is a `WriteError`. From C++, `write_ensight(path, mesh, binary, fortran)`; the other surfaces write C binary.

Either path (`.case` or `.geo`) selects the sibling pair on write; both files are always written. On read, a `.case` path is parsed for its `GEOMETRY`/`model:` entry (resolved relative to the case file's directory), while any other path is treated as a Gold geometry file directly.

## File structure

**`.case`**: `FORMAT` (`type: ensight gold`, or `type: ensight` for [EnSight 6](#ensight-6)) and `GEOMETRY` (`model: [ts] [fs] <file>.geo`) are always consumed; a transient wildcard geometry name (`model: name.****.geo`) resolves at the selected `time_step` like a variable file, and `change_coords_only` takes the connectivity from the first file and the coordinates from the step's (whose element sections, if any, are ignored). Since v11.3.0 (roadmap §1 tier B1) `TIME` and `VARIABLE` are consumed too — see [Reading transient variables](#reading-transient-variables).

**`.geo`** (Gold): 2 description records, `node id <off|given|assign|ignore>`, `element id <...>`, an optional `extents` block, then per part: `part`, part number, description, `coordinates`, node count, optional node-id array, and the X, Y, Z coordinate arrays (blocked), followed by element sections (`tria3`, `tetra4`, ..., each with a count, an optional element-id array, and connectivity). Binary files start with an 80-char `"C Binary"` record; all strings are 80-char records and all numbers 32-bit ints/floats in the writer's native byte order. A Fortran-binary file (v16.17.0) is the same stream with every record framed as a Fortran sequential unformatted record, the first holding `"Fortran Binary"`: the reader recognises the framing (4- or 8-byte markers, either byte order, through the shared `detail/fortran_records.hpp` / `_fortran_records.py`), joins the payloads and reads the result like C binary, taking the byte order from the markers. Both engines read Fortran-binary geometry; the C++ core reads its variable files too.

Per the Gold specification, **connectivity is positional** (1-based index into the part's coordinate list); `given`/`ignore` id arrays are present in the file but skipped — the same interpretation VTK's EnSight readers use.

A `block` part (`block`, `block uniform` or `block rectilinear`, each optionally `iblanked`) is expanded to its points, with `i` fastest, and a lattice of hexahedra (quads or lines when a dimension is 1); its `iblank` array becomes `point_data["ensight:iblank"]` (`uint8`, per node: EnSight's iblank is nodal). A block of `with_ghost` cells is read with all of them, and one given as a `range` of a larger block is refused. The header may announce node and element ids that a block does not carry (EnSight 7.3 writes such files): they are skipped when something other than the next part follows. The writer emits a single part (id 1, description `Mesh`) unless the cells carry `ensight:part` (below), with `node id assign` / `element id assign` (no id arrays) and always writes three coordinate components (z padded with 0 for 2D meshes).

## EnSight 6 {#ensight-6}

A geometry file whose `coordinates` come before its first part is an EnSight 6 one, whatever the case file calls it; both engines read it, and neither writes it. Its differences:

- One list of points, `x y z` by rows, serves every unstructured part, so the points are not split by part. A part's record holds its number (`part 1`). `nsided` and `nfaced` do not exist.
- With `node id given` the connectivity names nodes by their ids; with `ignore`, `assign` and `off` it is positional, as VTK reads it.
- ASCII numbers fill their columns (`3e12.5`, `6e12.5`), so a negative one leaves no blank before it: such fields are cut by their width.
- A per-node variable file starts with the values of the shared points; a structured part's follow in a `block` section. Vectors and tensors are written row by row, except in the structured parts of ASCII files, where one component follows the other. That binary files have rows there too is how VTK reads and writes them; no file of EnSight's own was available to confirm it.

## Cell types

| EnSight keyword | meshio++ type |
|---|---|
| `point` | `vertex` |
| `bar2` / `bar3` | `line` / `line3` |
| `tria3` / `tria6` | `triangle` / `triangle6` |
| `quad4` / `quad8` | `quad` / `quad8` |
| `tetra4` / `tetra10` | `tetra` / `tetra10` |
| `pyramid5` / `pyramid13` | `pyramid` / `pyramid13` |
| `penta6` / `penta15` | `wedge` / `wedge15` |
| `hexa8` / `hexa20` | `hexahedron` / `hexahedron20` |
| `nsided` | `polygon` |
| `nfaced` | `polyhedron<N>` |

Node ordering matches meshio for every type except `penta15`, which differs from `wedge15` by the involution `{0,2,1,3,5,4, 8,7,6, 11,10,9, 12,14,13}` (the same map VTK's EnSight readers apply; note that Kratos's penta15/hexa20 permutations fix Kratos-specific ordering and do **not** apply here). Ghost-cell sections (`g_*`) are read as their base type.

## Data mapping

- Multi-part files are concatenated into one point array; every per-part element section becomes its own cell block.
- `cell_data["ensight:part"]` — the owning part number per cell (Int64), emitted only when the file has **two or more** parts, so single-part round-trips stay clean. The writer writes one part per distinct value, each with the points its blocks use (so a point shared by two parts is written once in each) — see [Variable write](#variable-write).
- A `.case` file's `VARIABLE` entries become `point_data`/`cell_data` on read (since v11.3.0, roadmap §1 tier B1) and `point_data`/`cell_data`/`field_data` are written back out (since v15.5.0, roadmap §1.1) — see [Reading transient variables](#reading-transient-variables) and [Variable write](#variable-write).

## Reading transient variables

A `.case` file's `VARIABLE` section lists `scalar per node:`/`vector per node:`/`tensor symm per node:`/`tensor asym per node:` (and their `per element:` and `per measured node:` counterparts, including `complex ` pairs) entries, each `[ts] [fs] <name> <file>`, where `<file>` may contain a `*` run standing in for the step number, plus `constant per case: <name> <value>` (the value is inline, not a file reference). Since v11.3.0 (roadmap §1 tier B1) the file-backed kinds are read into `point_data`/`cell_data` under `<name>`; since v15.5.0 (roadmap §1.1) `tensor symm`/`tensor asym` are understood too and `constant per case` becomes `field_data`. When `GEOMETRY` carries a `measured:` (`particle coordinates`) entry, its particles are appended as points with a `vertex` cell block; `per node` arrays are NaN-padded over the measured points, `per measured node` arrays are NaN-padded over the model points, and `per element` arrays get a NaN-padded block for the vertex cells. EnSight's usual convention is one file per step, so only the file name needs resolving; several steps in one file are read as well.

**Tensor component order.** EnSight Gold's own file order for `tensor symm` is `11 22 33 12 13 23` (xx, yy, zz, xy, xz, yz) — confirmed empirically against ParaView's `vtkEnSightGoldReader` (a hand-built file with distinct per-component values, read back through `pvpython`), which itself transposes the last two components into VTK's own `xx yy zz xy yz xz` tensor6 convention on the way in. meshio++'s own six-component symmetric-tensor convention (see [the data model](../mesh_data_model.md#symmetric-tensors)) is `xx yy zz xy yz zx`, the same six values with the last two transposed (`zx` and `xz` are the same component of a symmetric tensor) — so reading (and writing) a `tensor symm` array is the geometry/vector convention plus that one swap. `tensor asym` (9 components) needs no such swap: EnSight's file order is row-major `11 12 13 21 22 23 31 32 33`, which is meshio++'s own 9-component convention exactly, also confirmed against `pvpython`.

`ReadOptions::mTimeStep` (0-based, negative counts from the end — the `ResolveTimeStep` contract, see [selective reads](../selective_read.md#reading-one-time-step)) counts in the `time set:` with the most `time values:` (the first of them when several have as many), which is also the one whose times the metadata reports. An entry of another time set takes the same step when its set is as long, and otherwise its last step that is not after the requested time. A `*`-bearing file name gets its number from `filename start number:` + step × `filename increment:`, or from the list in `filename numbers:`, zero-padded to the `*` run's own width — e.g. `pressure.****.scl` with `start=0`, `increment=1`, step 3 becomes `pressure.0003.scl`. A file name without `*` whose file holds several steps, each between a `BEGIN TIME STEP` and an `END TIME STEP` record (what a case file's `FILE` section describes), gives the step from inside the file. A file with no `TIME` section has exactly one step; a non-default `mTimeStep` against it is refused rather than silently answering step 0.

A variable file is read against the geometry's parts: each `part` by its number, then `coordinates` or `block` (per node) or one section per element type, or `block` (per element), with **no counts of its own** (they are only ever given in the geometry file) and no `node id`/`element id` header. Multi-component (vector) data is component-major (every X, then every Y, then every Z), the same convention geometry coordinates use. What the file leaves out is NaN: a whole part, an element type of a part, the entries that a `partial` section does not list, and those equal to the value that an `undef` section declares. A part or an element type that the geometry does not have is a `ReadError`.

`read_ensight_metadata` reads only the `.case` file's `TIME` section for `time_values`; the mesh shape still needs a full geometry read (no native header-only shape scan, unlike CGNS/Gmsh 4.1), so `fell_back_to_full_read` is always `true` here — the same shape Exodus's own metadata override has.

## Variable write

Since v15.5.0 (roadmap §1.1), `write` emits a `VARIABLE` section and one variable file per array, alongside the geometry file it always wrote:

- `point_data`/`cell_data` with 1, 2, 3, 6 or 9 components become `scalar`/`vector`/`tensor symm`/`tensor asym` respectively (2 components pad to 3, the vector convention the geometry writer's own 2D coordinates already use); any other component count is skipped with a `log::warn` naming the array. A `cell_data` array must be present on **every** cell block — a variable file mirrors the geometry file's own part/section structure exactly (see [Reading transient variables](#reading-transient-variables)), so one missing block has nowhere to put its section — an array that does not cover every block is skipped with a `log::warn` too.
- `field_data` holding a single scalar becomes a `constant per case: <name> <value>` line, inline in the `.case` file itself rather than a separate variable file; any other shape is skipped with a `log::warn`.
- Variable files follow the geometry file's encoding (ASCII, C binary or Fortran binary) with 32-bit records, as EnSight defines them: a variable file has no format record and starts with its description. Until v16.17.0 a binary variable file began with a `"C Binary"` record as the geometry file does, which no other reader expects: VTK and ParaView read the geometry and none of the variables. Such files still read, and so does a text variable file next to a binary geometry file, which hand-made cases hold.
- Filenames are `<name>.<ext>`, with `<ext>` naming the kind and location (`scl`/`vec`/`tsym`/`tasym` per node, `escl`/`evec`/`etsym`/`etasym` per element) — arbitrary, since only the `.case` file's own declared kind matters on read, not the extension.
- A mesh with `cell_data["ensight:part"]` of two or more values is written as that many parts, and each variable file has one `part` section per part. A transient write is the [series writer](#writing-a-series).

## Writing a series

`meshioplusplus.ensight.SeriesWriter` (C++: `EnsightSeriesWriter`, and `write_sequence` / `sequence_to_timeseries`) writes a transient case: the geometry once (the first step's), one numbered variable file per step (`name.0000.scl`, …, referred to in the case file as `name.****.scl`) and a `TIME` section (`time set: 1`, the step count, `filename start number: 0`, `filename increment: 1` and the time values) in the `.case` file, which is written when the writer closes. Each step is written as a single `write` writes it, so ASCII, C binary and Fortran binary are all available, and a step's constants (`constant per case`) are the first step's. Every step must have the first step's points, cell blocks and variables; at most 10000 steps. A moving geometry (`change_coords_only`) is read but not written.

## Quirks & limitations

- The format spans two files and **cannot** be read from or written to a buffer.
- Foreign-endian binaries are auto-detected: the reader checks the plausibility of the part-number/count records (preferring the smaller of two plausible interpretations at the tiny part-number record) and byte-swaps all subsequent reads.
- `polygon` blocks (jagged or uniform) are written as `nsided` and `polyhedron<N>` blocks as `nfaced`, by both engines with identical bytes (ASCII, C binary and Fortran binary). The layout is the inverse of what the reader parses: a per-cell node count (`nsided`) or face count (`nfaced`), for `nfaced` a per-face node count, then the node ids, with no orientation contract and no global face table. Reading groups `nfaced` cells by node count into `polyhedron<N>` blocks in first-seen order (the openfoam convention), so a `polyhedron` block mixing node counts comes back split by count, and every `nsided` section comes back as one `polygon` block. Because the writer emits one section per cell block, a part with several `nsided`/`nfaced` sections reads back as several blocks.
- EnSight 5 files are not supported, and [EnSight 6](#ensight-6) ones are read only. `measured:` particle geometry and `per measured node` variables are read (ASCII, C binary and Fortran binary; binary particle files await a check against an EnSight-written sample) and not written. A transient write is the [series writer](#writing-a-series); a single `write` never writes a `TIME` section.
- The `.geo` extension is also used by Gmsh *script* files — those are not meshes and not claimed by meshio++'s gmsh reader, but a stray Gmsh `.geo` passed to `ensight` will simply fail to parse.

## Units {#units}

EnSight Gold's case file has no unit per variable, so `meshio:unit:<array>` ([units](/units)) is not mapped; a unit travels with the mesh only through formats that keep field data or have a unit slot.

## Notes

The native reader uses `TextStream` for case/time/id records over bounded source buffers, retaining classic-locale extraction. This is a small allocation cleanup, not a claimed bulk-read speedup; see the [stream-batch evidence](../benchmarks.md#ensight-vtk-ansys-patran-and-tecplot-stream-batch). Writer bytes are unchanged.

- `tests/python/meshes/ensight/simple.case`/`simple.geo` — hand-authored two-part ASCII example (non-sequential `node id given` ids, `tetra4` + `tria3` + `nsided`) exercising part concatenation, positional connectivity, and `ensight:part` tagging.
- Geometry (ASCII + binary, both endiannesses) is fully handled by the C++ core, with the pure-Python reference implementing the identical feature set for fallback platforms. `VARIABLE` reading and writing are implemented in both engines (the Python twin since the unreleased parity work, roadmap 3.4.5): the twin writes the same bytes as the core (ASCII, C binary and Fortran binary, variable files included) and reads the same cases, `time_step` included.
