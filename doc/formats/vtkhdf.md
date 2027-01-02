# VTKHDF — Kitware's HDF5-based VTK format (`.vtkhdf`)

The one ParaView-native format that puts time, partitions and fields in a single file: geometry and connectivity once, every field as a flat array, and small offset tables saying which slice of each array belongs to which step and which piece. That is the shape of a physics-ML dataset — one trajectory is one file, with random access per step. See the [VTKHDF documentation](https://docs.vtk.org/en/latest/vtk_file_formats/vtkhdf_file_format/index.html).

| | |
|---|---|
| **Format name** | `vtkhdf` |
| **Extensions** | `.vtkhdf`; `.hdf` is also registered (see [the `.hdf` extension](#the-hdf-extension)) |
| **Read / Write** | ✓ / ✓ |
| **Extra dependencies** | HDF5 (C++ core built with `MESHIOPLUSPLUS_WITH_HDF5`, otherwise `h5py`) |


**`ImageData`** is read and written by both engines. On read, the `WholeExtent`, `Origin`, `Spacing` and `Direction` attributes become the lattice's points (x fastest, at `Origin + Direction · (Spacing × index)`) and hexahedra (quads or lines when a dimension has one point), and the `PointData` and `CellData` datasets, which VTK shapes `(nz, ny, nx[, components])`, are flattened to one row per point or cell. A transient image, as VTK's `vtkHDFWriter` writes one (a `Steps` group; each temporal array stacks its images on a leading axis, `Steps/PointDataOffsets/<name>` and `CellDataOffsets` naming each step's), is read one step at a time (`time_step`), its times in `read_metadata`; an array without offsets is static. On write, `dataset_type="ImageData"` accepts only a mesh that is a lattice (one hexahedron block whose points tile an axis-aligned box with uniform spacing, as `.vti` asks) and writes it in VTK's own layout, which `vtkHDFReader` reads back; anything else is a `WriteError`. The writer is static, and the mesh does not remember it was an image (8.6).

**`OverlappingAMR`** is read by both engines in the layout `vtkHDFReader` reads: per `Level<k>`, its `Spacing` and `AMRBox` rows (`ilo ihi jlo jhi klo khi` in that level's cell indices), each box a lattice at `Origin + lo · Spacing` with its own nodes, and the level's `PointData`/`CellData` arrays concatenated box after box. The mesh has one hexahedral block per level (quads or lines for a lower-dimensional AMR), `cell_data["vtkhdf:amr:level"]` and a `uint8` `cell_data["vtkhdf:amr:blanked"]` flagging each coarse cell a finer level's box covers (VTK's own blanking: equal, cell for cell, to the hidden cells `vtkHDFReader` reports). Boxes are not welded and no hanging-node closure is made. A transient file is read one step at a time: `Steps/Level<k>` names the boxes of the step and the first row of each array, so a level may have other boxes, or none, at another step. The names `vtkHDFReader` 9.7 asks for (`AMRBoxOffset`, `NumberOfAMRBox`, `CellDataOffset`) and the plural ones of the specification's text are both taken. VTK 9.7's `vtkHDFWriter` has no `OverlappingAMR` output: it writes an AMR as a `PartitionedDataSetCollection` of `ImageData` blocks, one per box or level, which is read as any composite. The checks therefore build files by hand and from VTK's `vtkAMRGaussianPulseSource`, and compare each step with what `vtkHDFReader` gives.

Since v24.0.0 `write(..., dataset_type="OverlappingAMR")` writes the same static layout (version 2.2) from a mesh shaped as the reader makes it: one block of hexahedra per level, the coarsest first, whose cells are boxes one after another, each a lattice in its own nodes (x fastest). `Origin`, `Spacing` and the `AMRBox` rows are recovered from the points, and a level whose boxes have different spacings, do not lie on one grid, or do not refine the level above by a whole number is refused with its number. `vtkhdf:amr:level` need not be there but must agree when it is; neither it nor `vtkhdf:amr:blanked` is stored, because a reader derives both from the boxes. `vtkHDFReader` opens the result. [AMReX plotfiles](./amrex.md) are read and written in the same shape, so the two convert into each other.

**`StructuredGrid` and `RectilinearGrid`** (VTKHDF 2.7, as VTK 9.7's `vtkHDFWriter` writes them: a `Dimensions` attribute of point counts, `Points` shaped `(nz, ny, nx, 3)` or `XCoordinates`/`YCoordinates`/`ZCoordinates`, and data arrays shaped as `ImageData`'s) are read by both engines as their lattice of points and hexahedra, annotated with [`meshio:structured:0`](../mesh_data_model.md). Since v24.0.0 a transient one is read a step at a time (`Steps/XCoordinatesOffsets` and its siblings, or `Steps/PointOffsets` into a five-dimensional `Points`), and `dataset_type="RectilinearGrid"` or `"StructuredGrid"` writes one: the mesh must be one block of hexahedra that is a dense grid, annotated (as every structured reader leaves it) or uniform, and for a rectilinear grid its points must lie on axis-aligned planes. Anything else is a `WriteError`. The default stays `UnstructuredGrid`, which also carries the annotation (in `FieldData`) and which older VTK readers know.

## Reading & writing

```python
import meshioplusplus

meshioplusplus.vtkhdf.write("case.vtkhdf", mesh,
    compression="gzip",        # "gzip" (default) or None; datasets under 4 KiB are never compressed
    compression_opts=4,        # gzip level 0-9
    dataset_type="UnstructuredGrid",  # or "PolyData", "ImageData", "RectilinearGrid", "StructuredGrid", "OverlappingAMR", "PartitionedDataSetCollection", "MultiBlockDataSet"
    version=None,              # None = the oldest version that covers the content; or (major, minor)
    share_faces=False,         # True: a face of two polyhedra stored once (version 2.9)
)

mesh = meshioplusplus.read("case.vtkhdf")                  # every piece merged, step 0
last = meshioplusplus.read("run.vtkhdf", time_step=-1)     # the last step of a transient file
part = meshioplusplus.read("case.vtkhdf", piece=1)         # one partition, not the merged mesh
```

`meshioplusplus.read`/`write` dispatch on the extension, so `.vtkhdf` needs no explicit format name. The reader also takes `points_only` and `arrays` (narrowing what is materialized) and, on `meshioplusplus.vtkhdf.read` itself, `lenient` (see [PolyData](#polydata)).

A transient file is best written through the [time-series writers](../vtkhdf_time_series.md), or through the [sequence engine](../sequences.md) (`convert 'out_*.vtu' series.vtkhdf`), which fans a set of per-step files into one.

## Supported types

| `Type` | Read | Write | Notes |
|---|---|---|---|
| `UnstructuredGrid` | ✓ | ✓ | polyhedra, partitions, time |
| `PolyData` | ✓ | ✓ | `Vertices`/`Lines`/`Polygons`/`Strips`; never chosen automatically on write |
| `PartitionedDataSetCollection` | ✓ | ✓ | blocks are `UnstructuredGrid`/`PolyData`; read with time, written static |
| `MultiBlockDataSet` | ✓ | ✓ | nesting is flattened; read with time, written static |
| `ImageData` | ✓ | ✓ | read as its lattice, transient too; written from a lattice mesh |
| `StructuredGrid`, `RectilinearGrid` | ✓ | ✓ | read as their lattice, transient too; written static from a dense structured grid |
| `Table` | ✓ | — | its columns, as `field_data` of a mesh with no points and no cells |
| `OverlappingAMR` | ✓ | ✓ | read static or one step of a transient file, written static; one block per level, blanking as a mask; written on request from hexahedral boxes |
| `HyperTreeGrid` | — | — | refused by name |

## The mesh side of the deal

| meshio++ | VTKHDF |
|---|---|
| `points` | `Points`, `(n, 3)`; a 2-D mesh is zero-padded. The stored dtype is kept on read (VTK writes `float32`) and the mesh's own dtype on write |
| cell blocks | `Connectivity`/`Offsets`/`Types`, with VTK's ids and node order, which is meshio++'s for every type (the linear wedge too: VTK's reference wedge is Gmsh's prism) |
| `point_data` | `PointData/<name>`, `(n,)` or `(n, k)`; higher rank is folded to `(n, prod)`; a `bool` array is stored as `uint8` |
| `cell_data` | `CellData/<name>`, one flat array over all cells (concatenated in block order); split back per block on read |
| `field_data` | `FieldData/<name>`; a non-numeric entry is skipped with a warning on write |
| named cell regions | one per partition or composite block on read (`piece_<i>`, or the block's name); the block layout on write of a composite type |
| provenance | the `VTKHDF` group's `meshioplusplus:provenance` attribute (plain UTF-8 text) |

`Type` is written as a **fixed-length ASCII** string attribute and `Version` as a two-element `int64` array. `Type` as HDF5's default variable-length UTF-8 has tripped readers, so it is never written that way; both forms are accepted on read.

## Versions

The version written is the **oldest that covers the content**, never a fixed maximum: `2.0` for a plain mesh (the version that added time), `2.1` for a composite, `2.2` for an `OverlappingAMR`, `2.5` once a polyhedron is present, `2.7` for a `RectilinearGrid` or `StructuredGrid`, `2.9` when polyhedra share faces. Pin one with `version=(major, minor)`; a version too old for the content is a `WriteError` naming the feature (`polyhedral cells needs VTKHDF 2.5 or newer`). VTK master documents `2.10` (with `2.9` adding negative `PolyhedronToFaces` ids `-(n+1)` for reversed shared faces), and this build knows minors up to 10.

The reader accepts major versions 1 and 2 and **dispatches on features, not on the declared minor**: if `FaceConnectivity` exists it decodes polyhedra whatever `Version` claims, and if `Steps` exists it honours it. Files in the wild declare sloppy versions, so the minor only produces a good message — a newer minor than 10 is read with a warning, a different major is refused.

## Partitions

A file with several partitions (VTK's `vtkPartitionedDataSet`, or `partition` output written piece by piece) has one entry per piece in every `NumberOf*` dataset, with the big arrays concatenated. `Offsets` holds `NumberOfCells + 1` entries **per piece**, and connectivity holds **piece-local** point ids.

By default the pieces are **merged** into one mesh, in order, and one cell region per piece is attached, named `piece_0`, `piece_1`, …; the region's `tag` is the piece's position. Pass `piece=k` (negative counts from the end) to read **one piece alone**, in which case no regions are attached. An out-of-range piece is an error naming the piece count. A format whose reader has no pieces refuses `piece` rather than returning the merged mesh.

Polyhedra are bucketed into `polyhedron<N>` blocks (N = the cell's unique node count) **per piece**, so a piece's cells always occupy one contiguous range of the merged mesh, and reading `piece=k` alone reproduces region `k` of the merged read exactly. Runs of any other cell type join across piece boundaries.

## Composites

A `PartitionedDataSetCollection` or `MultiBlockDataSet` keeps each block as a flat group directly under `VTKHDF`, with a hierarchy of soft links in an `Assembly` group. On read the blocks are merged in Assembly order — never re-welded, never regrouped by type — and each becomes one cell region named after its Assembly link. A nested block is named by its path (`wing/flap`, a [region hierarchy](../regions.md)); the group a `PartitionedDataSetCollection` puts around every block adds nothing to the name. The optional `Name` attribute of version 2.10 on a block or an assembly group overrides its HDF5 name (since v24.0.0). A block that is itself partitioned yields one region per partition, `<block>/piece_<j>`. Pass `piece=k` to select across the flattened `(block, partition)` list.

On write the mesh is carved into blocks along its **cell regions** when they partition the cells (disjoint, covering every cell), and along its cell blocks otherwise (named `block_<i>`, with a warning if regions were present but unusable). Each block is pruned to the points it references. Blocks are written in `(tag, name)` order, which is what a read composite's regions carry, so a read→write round trip restores the order; regions without tags come out in name order. Both engines use the same rule, because the C++ mesh stores regions sorted by name and cannot remember an insertion order.

Three measured constraints of `vtkHDFReader` shape the writer, all confirmed against VTK 9.7 rather than taken from the prose specification:

- the `VTKHDF` group, the `Assembly` group and its children must **track link creation order** — a reader given an untracked one aborts the whole process, so the writer creates them with `H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED`;
- a `PartitionedDataSetCollection` block needs its **`Index`** attribute — without it the reader returns empty blocks;
- a composite's **root may hold only blocks and the `Assembly`**: a root `FieldData` group is read as a phantom block and the read fails. `field_data` is therefore replicated onto every block's own `FieldData` group and read back from the first block.

## Time

The `Steps` group (`NSteps` attribute, `Values`, and per-step offset tables) turns the flat arrays into a time series. `time_step=k` selects a step (negative counts from the end; out of range is an error naming the step count) and attaches that step's time as `field_data["meshio:time"]`, so a fanned-out step carries its time like every other format. A static file has exactly one step. `read_metadata(path)["time_values"]` lists every step's time without touching the geometry.

A static mesh is written **once**: every step's `PartOffsets`, `PointOffsets`, `CellOffsets` and `ConnectivityIdOffsets` are zero, while `PointData/<name>` gains `NumberOfPoints` rows per step and `PointDataOffsets/<name>` counts `k * NumberOfPoints`. `vtkHDFReader` plays this layout: `TIME_STEPS` is right, the geometry is identical at every step and each array is exact. (VTK's own writer repeats the geometry for every step instead.)

Offsets are read tolerantly: the data offset tables may hold `NSteps` or `NSteps + 1` entries (VTK writes the latter), `CellOffsets` may be `(N,)` or `(N, 1)` for an unstructured grid and is `(N, 4)` for `PolyData`, and `Values` may be `float32` or `float64`. For polyhedra the face-level starts are derived from the `NumberOf*` counters rather than from `FaceConnectivityOffsets` and its siblings, because VTK's writer leaves the last piece out of those tables for partitioned steps.

**A transient composite is read one step at a time.** VTK 9.7's `vtkHDFWriter` writes a temporal `PartitionedDataSetCollection`/`MultiBlockDataSet` with a `Steps` group in each block, laid out as a transient leaf's; both engines read every block at the requested `time_step` (a block with one step is static and read at every step), and `read_metadata` reports the times. Blocks that disagree on their step count are refused by name. The blocks can be `UnstructuredGrid`, `PolyData`, `ImageData`, `RectilinearGrid` or `StructuredGrid`; those of the last three become the cells of their lattice, without the lattice annotation, since a mesh merged from several is no lattice. Checked against composites VTK 9.7 wrote over three steps with changing data. Since v24.0.0 one is written too: [`TimeSeriesWriter(…, dataset_type="PartitionedDataSetCollection")`](../vtkhdf_time_series.md#composites).

## Tables

A `Table` (VTKHDF 2.8) has no geometry: `NumberOfRows` and one dataset per column under `RowData`. It is read (since v24.0.0) as a mesh with no points and no cells whose `field_data` holds the columns, `(rows,)` or `(rows, k)`, in their own dtype. `time_step=k` picks a step through `Steps/RowDataOffsets/<column>` (a column without offsets is static) and adds `meshio:time`; `arrays` narrows the columns. A column of strings is skipped with a warning. `Table` blocks inside a composite are refused, and no table is written.

```python
table = meshioplusplus.read("probe.vtkhdf")
table.field_data["pressure"]        # one value per row
```

## Polyhedra

A polyhedral cell is stored with four arrays: for cell `i`, `PolyhedronToFaces[PolyhedronOffsets[i] : PolyhedronOffsets[i+1]]` lists its face ids, and face `f` is `FaceConnectivity[FaceOffsets[f] : FaceOffsets[f+1]]`. `PolyhedronOffsets` has `NumberOfCells + 1` entries and covers **every** cell — a non-polyhedral cell is a zero-length span — which is how a mixed mesh (an OpenFOAM mesh always mixes hexahedra, polyhedra and boundary faces) works. The cell's own `Connectivity` row is its **sorted unique node set**, exactly what the [`.vtu`](./vtu.md) writer emits.

VTKHDF's face table may be shared between neighbouring polyhedra; meshio++ owns faces per cell, so on read the sharing is expanded and not recorded, and on write faces are appended without de-duplication, which every reader of 2.5 understands. `share_faces=True` (since v24.0.0; also `--share-faces` in both CLIs and in every binding, see [VTU](./vtu.md#polyhedra)) stores a common face once instead, the second cell naming it as `-(n + 1)`, and declares version 2.9, which no VTK release up to 9.7 knows (they misread or crash on such a file). See [polyhedra](../polyhedra.md).

## PolyData

`Vertices`, `Lines`, `Polygons` and `Strips` each hold their own connectivity set. On read, `Polygons` rows of 3, 4 or more nodes become `triangle`, `quad` and `polygon`; a `Vertices` row of one node is a `vertex` and a `Lines` row of two nodes a `line`. VTK's cell order — and the order of `CellData` — is **piece-major** (each partition's cells in category order), while the topology arrays are category-major; the reader interleaves accordingly, which is what keeps `cell_data` aligned.

**Poly-vertices, poly-lines and triangle strips** are read as the vertices, lines and triangles they are made of, as in every [reader of VTK cells](./vtu.md#cells-read-as-several). A cell of a VTK type meshio++ has none for is a `ReadError`; `lenient=True` (`ReadOptions::mLenient`) skips it with a warning instead, and drops its `cell_data` row with it.

On write, `dataset_type="PolyData"` regroups the blocks into VTK's canonical order (`Vertices`, `Lines`, `Polygons`, `Strips`) and reorders `cell_data` to match, so a mesh whose blocks are in another order does not round-trip block-for-block. Any block that is not a vertex, line, triangle, quad or polygon is a `WriteError` naming it and pointing at `UnstructuredGrid` — deliberately stricter than the [`.vtp`](./vtp.md) writer.

## The `.hdf` extension

`.hdf` is a generic HDF5 extension, so it is registered but not sniffed: a file with no `/VTKHDF` group is refused with a message telling the caller to name the format explicitly (`meshioplusplus.read(path, file_format="vtkhdf")`, or the right format for the file). The content sniffer deliberately does not claim generic HDF5 magic.

## Quirks & limitations

- `PolyData`, composites and polyhedral files fall back to a full read for `read_metadata` (their block structure needs the arrays); a polyhedron-free `UnstructuredGrid` is summarized from `Steps/Values`, the counters and `Types` alone.
- `compress`/`decompress` do **not** support `vtkhdf`: they rewrite a file in place from a single merged read, which would silently drop every step but the first from a transient file. `convert` to a new file with `--compression gzip|none` (MCP: `compression`) is supported.
- A partitioned write from `partition` is not produced directly: write each piece as a composite block (`dataset_type="PartitionedDataSetCollection"` with one cell region per piece) or use the [time-series writers](../vtkhdf_time_series.md) for a transient case.
- `NumberOfPoints`, `Points` and the other partition datasets are written for a single piece; a plain mesh has one partition.

## C++ core and the Python reference

Both engines read and write everything on this page and are cross-checked: a sweep of 28 files (VTK-written and meshio++-written) across 14 read-option combinations gives identical results from the two readers, and every file the C++ writer produces reads back through the Python reference. The C++ path is used whenever the core is built with HDF5 and the file is a path; the `h5py` reference is used otherwise, or when the core declines a file (`MESHIOPLUSPLUS_STRICT_CORE=1` turns a decline into an error).

The C++ API is `write_vtkhdf(path, mesh, gzip_level, type, version)`, `read_vtkhdf(path[, ReadOptions])` and `read_vtkhdf_metadata` in `meshioplusplus/formats/vtkhdf.hpp`, plus `VtkhdfTimeSeriesWriter` in `vtkhdf_time_series.hpp`. `ReadOptions` gained `mPiece`/`mPieceSet` for this format (ABI 14); see [selective reads](../selective_read.md).

## See also

- [VTU](./vtu.md) — the XML sibling whose cell-type tables, node order and polyhedron convention this format reuses.
- [VTM](./vtm.md) — the multi-file equivalent of a composite.
- [VTKHDF time series](../vtkhdf_time_series.md) — the stateful writers.
- [Sequences](../sequences.md) — how a set of per-step files becomes one transient `.vtkhdf`.
- [Regions](../regions.md), [polyhedra](../polyhedra.md), [selective reads](../selective_read.md).
