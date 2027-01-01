# DOLFINx VTX (ADIOS2 `.bp`)

The output of DOLFINx's `VTXWriter` (`dolfinx.io.VTXWriter`): an ADIOS2 BP4 or BP5 *directory* (`u.bp/` holding `md.idx`, `md.0`, `data.0`…) with a `vtk.xml` schema attribute and, per time step, the mesh and the functions written. It is what ParaView opens with its ADIOS2 VTX reader. New in v16.13.0; written too since the writer joined.

| | |
|---|---|
| **Format name** | `vtx` |
| **Extensions** | `.bp` (a directory; one without the extension is found by its `md.idx` and `data.0`) |
| **Read / Write** | ✓ / ✓ ([conformance](../conformance.md#vtx)) |
| **Time steps** | ✓ — `time_step=`, `read_metadata()["time_values"]`, [`read_sequence`](/sequences) |
| **Extra dependencies** | ADIOS2: a core built with `MESHIOPLUSPLUS_WITH_ADIOS2=ON`, or the `adios2` Python package (`pip install meshioplusplus[adios2]`) |

## Reading

```python
import meshioplusplus

mesh = meshioplusplus.read("u.bp")                    # step 0
last = meshioplusplus.read("u.bp", time_step=-1)      # the last step
last.field_data["meshio:time"]                        # its time
meshioplusplus.vtx.time_values("u.bp")                # every step's time

for t, mesh in meshioplusplus.read_sequence("u.bp"):  # one mesh alive at a time
    ...

# a parallel run: weld each rank's ghost points onto their owners
serial = meshioplusplus.vtx.read("u.bp", ghosts="drop")
```

```bash
meshioplusplus info u.bp
meshioplusplus convert u.bp u.vtkhdf                  # every step
meshioplusplus convert 'run_*.bp' run.pvd             # a glob keeps .bp directories
```

ADIOS2 is a heavy dependency for one consumer, so it is never a default: the PyPI wheels have no ADIOS2 in their core, and read `.bp` through the `adios2` package when it is installed. A core built with `MESHIOPLUSPLUS_WITH_ADIOS2=ON` (see [installation](/installation)) reads it natively, which is also what the C, Fortran, Julia and R bindings and the native CLI need; the WASM build has no ADIOS2. The two engines give the same meshes. A process never holds both: a core built with ADIOS2 does not fall back to the Python reader, whose `adios2` package brings its own copy of the ADIOS2 libraries.

## Writing

```python
meshioplusplus.write("u.bp", mesh)                                   # one step
meshioplusplus.write_sequence("u.bp", steps, file_format="vtx")     # a step per mesh
```

```bash
meshioplusplus convert model.vtu u.bp
```

The writer produces `VTXWriter`'s layout (BP5): the `vtk.xml` schema, then per step `step` (the time, `field_data["meshio:time"]`), `NumberOfNodes` and `NumberOfEntities`, the arrays `geometry`, `connectivity` and one variable per point or cell array, and the value `types`. Cells are written as the `VTK_LAGRANGE_*` types DOLFINx uses wherever the node order allows (every degree-1 cell, `line3`, `triangle6`, `quad9`, `tetra10`), as plain VTK types otherwise. A mesh of one cell type is one block, as one rank of DOLFINx's output. A mesh with several cell types, or whose cells carry `partition:part` values of several parts (the [partitioner](../partition.md)'s cell array), is **one block per cell type (and part)**: every block holds the points its cells use, renumbered, with `NumberOfNodes` and `NumberOfEntities` one value per block. `types` is one value for the whole file when the blocks share a cell type, as DOLFINx writes it, and one value per block otherwise. A point used by several blocks is a ghost copy in all but the first, the lowest block that uses it owning it: `vtkGhostType` (1 on a ghost copy) and `vtkOriginalPointIds` (the point's number in the mesh) are written for it, and the `meshio.shared_points` attribute tells the reader to weld the copies back, so the mesh reads back with its points in their own order, the points no cell uses included. The cells of a partitioned mesh are written part by part, so they come back grouped by part. ParaView reads one cell type per file (it shows a file of several without cells, or crashes), so that is meshio++'s own extension of the layout, and the writer warns: write such a mesh with `schema="fides"` ([below](#the-fides-schema)) for ParaView. A mesh with no cells is a `WriteError`. `VtxSeriesWriter(mesh_policy="reuse")` (`SeriesWriter(path, mesh_policy="reuse")`, `write_sequence(..., mesh_policy="reuse")`) is DOLFINx's `VTXMeshPolicy.reuse`: the mesh, and the ghost arrays, are written at the first step only and every step must then have the first step's points and connectivity; the default, `"update"`, writes the mesh at every step. A series needs the first step's points, cells and array names at every step. Arrays keep their dtype; those of more than two dimensions, or whose rows are not the points' or cells', are dropped with a warning, and `geometry`, `connectivity`, `types`, `step`, `TIME`, `NumberOfNodes` and `NumberOfEntities` are reserved names (so are the two ghost arrays on a mesh written in several blocks, where they are replaced). A core built with ADIOS2 writes through its own library, otherwise the `adios2` package does; both write the same variables and values (the byte layout of a BP5 directory is ADIOS2's).

## The layout

`vtk.xml` is the VTK XML model with variable names in place of data: `Points` names the `geometry` variable (points × 3), `Cells` the `connectivity` (cells × (1 + nodes), each row prefixed with its node count, VTK legacy style) and `types` variables, `PointData`/`CellData` one variable per array, and a `TIME` array the `step` variable. Every step holds `step`; the mesh variables are written at every step (`VTXMeshPolicy.update`) or only at the first (`VTXMeshPolicy.reuse`). Every MPI rank writes one block of each variable, with its own point numbering and its ghost points.

## Mapping

- **Steps** are the file's ADIOS2 steps; a step's time is its `step` value (the step index where there is none), attached as `field_data["meshio:time"]`. A step without mesh variables takes the mesh of the last step that has one.
- **Ranks** are concatenated in block order, each rank's connectivity offset by the points before it, as ParaView merges them. `ghosts="drop"` (`ReadOptions::mGhosts = GhostPolicy::Drop`) instead welds every point onto the owned point with the same `vtkOriginalPointIds` and removes `vtkGhostType` and `vtkOriginalPointIds`; the result is the serial run's mesh (checked on a two-rank run of the fixture below). A file with the `meshio.shared_points` attribute, which this library's writer sets, is always welded, the points ordered by `vtkOriginalPointIds`. A ghost array a `reuse` file wrote at its first step only is taken from there for the later steps.
- **Cells**: DOLFINx writes `VTK_LAGRANGE_*` types for every degree. A Lagrange cell whose node order is a linear or quadratic VTK cell's is read as that cell: every degree-1 cell (`line`, `triangle`, `quad`, `tetra`, `hexahedron`, `wedge`, `pyramid`), and the 3-node curve (`line3`), 6-node triangle (`triangle6`), 9-node quadrilateral (`quad9`) and 10-node tetrahedron (`tetra10`). Other degrees stay `VTK_LAGRANGE_*`, as the VTU reader reads them.
- **Data**: `PointData` arrays are point data and `CellData` arrays (DG0 functions) cell data, named as in the schema; a vector is padded to three components and a tensor to nine, as DOLFINx writes them; a complex function is two arrays, `<name>_real` and `<name>_imag`. `vtkOriginalPointIds` and `vtkGhostType` are kept as point data. `arrays=` and `points_only=` narrow the data.

## Quirks of DOLFINx 0.11 output

- The schema's `NumberOfCells` names a variable DOLFINx writes as `NumberOfEntities` when the mesh comes from a function space; the counts are taken from the `connectivity` blocks, never from those variables.
- In the first step of a `reuse` file DOLFINx writes `vtkOriginalPointIds` and `vtkGhostType` a second time, as one-value blocks whose payload is not what their count says, and ADIOS2 then misreads the next rank's block too. A block that matches no rank's size is never read, and a ghost array whose blocks do not match the ranks one to one is taken from the nearest step where they do (DOLFINx rewrites both, unchanged, every step). ParaView 6.1 appends the stray blocks to the arrays (26 ids for 25 points).
- ParaView 6.1 aborts on every step after the first of a `reuse` file; meshio++ reads them all.

## The Fides schema

The same `.bp` extension also holds ParaView's Fides files (the ADIOS2 visualization schema its `FidesWriter` writes and `FidesReader` opens): `Fides_*` attributes name the ADIOS2 variables that hold the mesh, where a VTX file has the `vtk.xml` schema. `read` tells them apart by the `Fides_Data_Model` attribute (`schema="auto"`, the default; `schema="fides"` or `"vtx"` insist), `write(..., schema="fides")` and `SeriesWriter(..., schema="fides")` write it, and the C++ API is `write_fides` and `FidesSeriesWriter` (`read_vtx` reads either schema). Both engines do it, under the same ADIOS2 gate.

- **Read**: `unstructured_single` (a `Fides_Cell_Type` of `vertex`, `line`, `triangle`, `quad`, `tetrahedron`, `hexahedron`, `wedge` or `pyramid` over a flat connectivity), `unstructured` (`Fides_Cell_Types_Variable` and `Fides_Num_Vertices_Variable` per cell), `uniform` (`Fides_Dimensions`, `Fides_Origin` and `Fides_Spacing` name the variables) and `rectilinear` (`Fides_X_Variable`, `Fides_Y_Variable`, `Fides_Z_Variable` and `Fides_Dimensions`). A grid reads as its points and the hexahedra (quads, lines) between them, x fastest, the cells ParaView shows after `MergeBlocks` (it reads an image as `VTK_VOXEL` cells, the same cells in the order meshio++ calls a hexahedron). `Fides_Variable_List` and `Fides_Variable_Associations` (`points` or `cell_set`) name the arrays; `Fides_Variable_Vectors` marks a three-component one, which is an `(n, 3)` array, flat or not. `Fides_Time_Variable` gives each step's time (`field_data["meshio:time"]`, the step index where absent); `time_step=`, `points_only=` and `arrays=` apply as for the VTX schema.
- **Written**: `unstructured_single` for a mesh of one VTK cell type, `unstructured` otherwise, with `coordinates` (n × 3), `connectivity` (int64, flat), `cell_types` (uint8) and `num_verts` (int32) in the second case, `time`, and one variable per point or cell array; every step holds all of them (there is no `reuse` policy). The cell blocks are flattened in order and read back as the same blocks. Arrays keep their dtype; those of more than two dimensions, or whose rows are not the points' or cells', are dropped with a warning, and `coordinates`, `connectivity`, `cell_types`, `num_verts` and `time` are reserved names. A cell type without a VTK id is a `WriteError`: unlike the VTX writer, Fides gets no `VTK_LAGRANGE_*` types. Neither engine writes the `uniform` or `rectilinear` models, since a mesh does not say it is a grid, and neither writes the `fides/schema` JSON attribute ParaView's writer adds, which `FidesReader` does not need.
- **Checked against ParaView** (the Kitware 6.0.1 binary, ADIOS2 2.10, `FidesReader` after `MergeBlocks`): `tests/python/meshes/fides` holds an `unstructured` and a `uniform` file `FidesWriter` wrote and a `rectilinear` one written with the `adios2` package (`FidesWriter` writes no rectilinear grid), each with `<name>.reference.npz`, what ParaView shows (`tools/gen_fides_reference.py`); both engines read them to the same points, connectivity, cell types and arrays. In the other direction a file either engine writes is opened by ParaView with the same points, cells and fields (`tools/gen_fides_reference.py read`, driven by `tests/python/test_vtx_fides.py` when `MESHIOPLUSPLUS_PVPYTHON` names a `pvpython`).

## Not read

- `adios4dolfinx` checkpoints are another ADIOS2 layout, with no `vtk.xml`; such a `.bp` is a `ReadError` that says so. A file with the `Fides_Data_Model` attribute is read as [Fides](#the-fides-schema); of its data models, `xgc` and the file-per-rank variants are not read.
- MPI ranks as such: the writer's blocks are cell types and parts in one process, not ranks of a run; DOLFINx reads its own meshes from XDMF, which meshio++ also writes.

## Validation

The fixtures are real DOLFINx 0.11.0 runs (ADIOS2 2.12.1, conda-forge, September 2026): the heat equation (P1 triangles, three steps, `reuse`, BP5), on one rank and on two; a P2 vector and a DG0 field on tetrahedra (`update`, BP4); a mesh-only quadrilateral file; and a complex field in DOLFINx's layout. Every step both engines read matches ParaView 6.1's `ADIOS2VTXReader` (points, connectivity, cell types and arrays, bit for bit) where ParaView can read it, and the raw ADIOS2 arrays elsewhere; see `tests/python/meshes/vtx/README.md`.

In the other direction, ParaView 6.2.1 shows what was written for a quadratic mesh, a mesh of two parts and a series with either mesh policy (`test_paraview_reads_what_meshio_writes` of `tests/python/test_vtx.py`, run when `MESHIOPLUSPLUS_PVPYTHON` names a `pvpython`). One caution: in a `reuse` file, DOLFINx's included, ParaView shows a later step correctly when it is reached from the first step on; a program that asks for it directly can lose arrays or crash. The default policy, `update`, has no such limit. DOLFINx itself writes this layout and has no reader for it.
