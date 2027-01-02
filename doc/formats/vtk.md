# VTK legacy (`.vtk`)

The [VTK legacy](https://vtk.org/wp-content/uploads/2015/04/file-formats.pdf) file format, versions **4.2** and **5.1**, in ASCII and big-endian binary. Both engines read `UNSTRUCTURED_GRID`, `POLYDATA`, `STRUCTURED_POINTS`, `STRUCTURED_GRID` and `RECTILINEAR_GRID`; writers emit `UNSTRUCTURED_GRID`. Two Python sub-readers handle the two versions; the native reader shares its structured geometry and attribute paths across them.

| | |
|---|---|
| **Format name** | `vtk` (writes v5.1), `vtk42`, `vtk51` |
| **Extensions** | `.vtk` |
| **Read / Write** | ✓ / ✓ |
| **Extra dependencies** | — |

## Reading & writing

The native legacy reader shares bounded line/prefix-number positioning while retaining ASCII leniency, big-endian binary offsets and owned result arrays. Writer code/bytes are unchanged; see the [cursor comparison](../benchmarks.md#shared-byte-and-record-cursors), whose timing input is ASCII and whose fixture gates include binary/structured paths.

```python
import meshioplusplus

mesh = meshioplusplus.read("mesh.vtk")
meshioplusplus.vtk.write("out.vtk", mesh, binary=True)   # version via file_format
```

- **`binary`** — big-endian binary (`True`) or ASCII.
- Version: `file_format="vtk"`/`"vtk51"` writes 5.1 (default); `"vtk42"` writes 4.2.

Binary numeric data is **always big-endian** regardless of host platform — an explicit VTK-wiki-documented convention, not a meshio++ choice.

## File structure

Line 1: `# vtk DataFile Version <ver>` (the version string's exact value — `"5.1"` vs. anything else — is what selects the 4.2 vs. 5.1 sub-reader, so this also works for genuinely older version strings). Line 2: title (skipped). Line 3: `ASCII` or `BINARY`. Then `DATASET <TYPE>` where `TYPE` is one of `UNSTRUCTURED_GRID`, `POLYDATA`, `STRUCTURED_POINTS`, `STRUCTURED_GRID`, `RECTILINEAR_GRID`.

**4.2 `CELLS` layout** — interleaved: `CELLS <num_cells> <total_ints>` then, per cell, `[n, p0, p1, ..., p_{n-1}]` (int32, big-endian in binary mode); followed by a separate `CELL_TYPES <num_cells>` section.

**5.1 `CELLS` layout** — no official published spec; reverse-engineered from real files and a ParaView forum discussion:
```
CELLS <num_offsets> <num_conn_items>
OFFSETS <dtype>
<num_offsets values, first is 0, last equals len(connectivity)>
CONNECTIVITY <dtype>
<num_conn_items values>
```
`<dtype>` is a literal type token like `vtktypeint64`.

`POINT_DATA`/`CELL_DATA` sub-sections: `SCALARS <name> <type> [numComp]` + `LOOKUP_TABLE <name>` (the lookup table itself is consumed but discarded); `VECTORS <name> <type>` (3 components); `TENSORS <name> <type>` (3×3); `NORMALS`, `TEXTURE_COORDINATES <name> <dim> <type>`, `GLOBAL_IDS` and `PEDIGREE_IDS`; `FIELD FieldData <n>` (a list of `<name> <numComp> <numTuples> <type>` blocks, each optionally preceded by a `METADATA` sub-block skipped up to the next blank line).

`POLYDATA` holds up to four lists of cells, `VERTICES`, `LINES`, `POLYGONS` and `TRIANGLE_STRIPS`, each in the `CELLS` layout of its version and in any order. Its cell data follow VTK's order of them (the one above), and so do the cell blocks. Polygons of three and four nodes are read as `triangle` and `quad`; poly-vertices, poly-lines and strips as [the cells they are made of](./vtu.md#cells-read-as-several).

VTK reads tokens, not lines, and some files start the values on the line of their keyword (`POINTS 434 float 0 0 0 …`) or leave blank lines before `ASCII`; both engines read those.

Structured dataset types (`STRUCTURED_POINTS`/`STRUCTURED_GRID`/ `RECTILINEAR_GRID`) are converted to unstructured line/quad/hex cells, generated in Fortran (column-major) point/cell order, matching VTK's own convention for these types.

## Cell types

Shared with VTU — see [VTU](./vtu.md#cell-types) for the full numeric type-code table. The legacy format reads and writes the VTK Bézier cells too (since v16.40.0); it has no marker for their weights, so those travel as an ordinary array (name it `RationalWeights` to have the [VTU](./vtu.md#bezier-cells-and-rational-weights) writer mark it). Only `wedge` needs a node-order permutation relative to VTK (`[0,2,1,3,5,4]`, self-inverse); every other type uses natural order.

## Data mapping

Generic `SCALARS`/`VECTORS`/`TENSORS`/`FIELD` blocks map 1:1 to `point_data`/`cell_data`; no reserved key names. `point_sets`/`cell_sets` round-trip as extra data arrays (v5.1 only), same as VTU.

## Quirks & limitations

- Native VTK 5.1 reads reject NaN, infinity and floating-point offsets or connectivity outside the signed 64-bit range with `ReadError`, before converting topology arrays to integers.
- Native structured reads require positive `DIMENSIONS`, matching explicit point/axis counts, and correctly sized point/cell attributes. `STRUCTURED_POINTS` accepts `SPACING` or the historical `ASPECT_RATIO`. Active axes determine line/quad/hexahedron connectivity, including grids in any coordinate plane; native scalar/vector/tensor/field arrays preserve their shapes and big-endian binary `int` is 32-bit. Python's 5.1 reference now converts its generated structured cells into offset-based connectivity too.
- Polyhedra have no cell of their own in a legacy file: writing them raises a `WriteError` that names `.vtu`. Polygons are written whatever their storage (`polygon`, or `polygon5` of one size).
- `_cpp_ok(mesh)` gate: the C++ path is skipped for meshes with polyhedron cells, or with any 2-component vector data — because the Python writer pads 2-component vectors to 3 components (**mutating the input mesh in place**), which the C++ writer deliberately does not replicate.
- `COLOR_SCALARS` sections are read and discarded (only to advance the file cursor correctly).
- The registered write-dict aliases `vtk42`/`vtk51` both dispatch through `meshioplusplus.vtk.write` (the C++-accelerated path on supported meshes, the Python writer otherwise) with `fmt_version` pinned to `"4.2"`/`"5.1"` respectively — `file_format="vtk42"`, `file_format="vtk51"` and the default `file_format="vtk"` (5.1) all reliably select their stated version.

## Notes

The native header-token splitter uses `TextStream` rather than an owning string stream. ASCII and binary behavior and writer bytes are unchanged; see the [stream-batch evidence](../benchmarks.md#ensight-vtk-ansys-patran-and-tecplot-stream-batch), which measures the ASCII path without claiming a bulk-read speedup.

- `tests/python/meshes/vtk/00_image.vtk`/`01_image.vtk` (`STRUCTURED_POINTS`, generating 81/100 and 72/147 points/cells), `02_structured.vtk` (`STRUCTURED_GRID`), `03-05_rectilinear.vtk` (`RECTILINEAR_GRID` variants), `06_unstructured.vtk` (hexahedron, 12/42), `06_color_scalars.vtk` (5 points/2 cells, exercises `COLOR_SCALARS`), `gh-935.vtk` (triangle regression test), `rbc_001.vtk` (996 cells, a red-blood-cell mesh).
- The C++ core handles both versions in ASCII and big-endian binary for all five dataset types above; no Python fallback is needed for structured input on the native CLI or flat bindings.
