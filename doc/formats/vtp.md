# VTP — VTK XML PolyData (`.vtp`)

The [VTK XML PolyData format](https://docs.vtk.org/en/latest/vtk_file_formats/vtkxml_file_format.html): the same XML container as [VTU](./vtu.md) with a `<PolyData>` grid holding `<Verts>/<Lines>/<Polys>/<Strips>` connectivity+offsets sections instead of `<Cells>`. Surface meshes only.

| | |
|---|---|
| **Format name** | `vtp` |
| **Extensions** | `.vtp` |
| **Read / Write** | ✓ / ✓ |
| **Extra dependencies** | — (zlib compression via the optional zlib build in C++, stdlib `zlib` in Python) |

## Reading & writing

```python
import meshioplusplus

mesh = meshioplusplus.read("surface.vtp")
meshioplusplus.vtp.write("out.vtp", mesh, binary=True, compression="zlib")
```

- **`binary`** — base64 "binary" DataArrays (default `True`) vs ASCII.
- **`compression`** — `"zlib"` (default), `None`, or `"lzma"` (the core needs a `MESHIOPLUSPLUS_WITH_LZMA=ON` build, otherwise Python writes it).
- **`header_type`** — VTU-style header integer type; leave `None` (default `UInt32`) for the C++ fast path.

## Cell types

| PolyData section | meshio++ types |
|---|---|
| `Verts` | `vertex` (a poly-vertex is read as one per node) |
| `Lines` | `line` (two-node rows only; polylines are rejected) |
| `Polys` | `triangle` (3 nodes), `quad` (4), `polygon` (≥5) |
| `Strips` | not supported (rejected) |

Anything else — volume cells, quadratic cells, polyhedra — cannot be held by PolyData and raises `WriteError` in both the C++ and Python writers.

## Data mapping

- `point_data` / `cell_data` round-trip as in VTU. Cell data follows **VTK's canonical PolyData cell order** — Verts, then Lines, then Polys — in both directions; the writer reorders the mesh's blocks (and their cell_data) into that partition, preserving relative order within each section.
- Ragged (jagged) `polygon` blocks are written as-is; on read, polygons are grouped by node count into rectangular blocks.
- Named regions travel as `region:<kind>:<name>` `<FieldData>` arrays (v16.27.0), their cell indices in the Verts/Lines/Polys file order; see [the VTK XML convention](../regions.md#the-vtk-xml-convention).
- `<FieldData>` ↔ `mesh.field_data` (v15.0.0): mesh-level arrays travel in a `<FieldData>` element on the grid, before the `<Piece>`, exactly where VTK's own writers put it, one `<DataArray>` per name with the `NumberOfTuples` VTK requires (and `NumberOfComponents` for a two-or-more-dimensional array; a higher rank is flattened to `(tuples, components)`, and a rank-0 scalar reads back as a length-1 array). Reading accepts it on the grid and inside a `<Piece>` (the piece's overriding the grid's); an array of a non-numeric type (`type="String"`) has no meshio++ dtype and is skipped with a warning rather than failing the read. A mesh without field data writes no `<FieldData>` element at all, so every existing file is byte-identical. A `TimeValue` array is VTK's "time in field data" convention: ParaView reads it as the dataset's time step (verified against ParaView 6.1.1), and a [`.pvd`](./pvd.md) entry with no `timestep=` takes its step time from it. A value that is not a numeric array has no VTK type and is not written (Python warns). (Same layout as [VTU](./vtu.md#data-mapping); before v15.0.0 neither engine read or wrote field data for PolyData.)

## Quirks & limitations

- **PolyData has no cell-type array**, so the triangle/quad vs 3-/4-noded-polygon distinction cannot survive a round-trip: a `polygon` cell with 3 or 4 nodes reads back as `triangle`/`quad`. (Genuine ≥5-noded polygons are unaffected.)
- Both readers accept inline ASCII/base64 binary and appended raw/base64 arrays, with UInt32/UInt64 headers and either byte order. The native reader supports optional zlib/LZ4/ZSTD codecs; missing build codecs fail explicitly. Python needs the corresponding optional module for LZ4/ZSTD. Appended offsets address bytes for raw encoding and encoded characters for base64 encoding. Writers remain inline; no appended-output option is added.
- Both readers concatenate multiple `<Piece>`s in document order, shifting each piece's connectivity without welding boundary points. Cell data follows piece-major Verts/Lines/Polys order before reconstruction into blocks. Compatible arrays present in every piece survive; missing or incompatible arrays are dropped with a warning. Dataset-level field arrays describe the assembled mesh; piece-local region indices are shifted and same-named regions unioned (piece-local regions take precedence over dataset-level ones of the same name). Ordinary piece field arrays override dataset fields in document order. Metadata and selective reads support the same piece framing.
- Poly-vertices, poly-lines and triangle strips are read as the cells they are made of ([VTU](./vtu.md#cells-read-as-several)), and written back as those. lzma needs a build with `MESHIOPLUSPLUS_WITH_LZMA`, or the Python engine.
- The C++ writer's output layout mirrors the VTU writer (same `<DataArray>` encoding, `%.11e` ASCII floats, 32 KiB zlib blocks).
