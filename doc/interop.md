# Interoperability

Convert a meshio++ `Mesh` to and from the in-memory objects of the tools you reach for next — **without a file round-trip** — sharing the underlying numpy buffers wherever the target accepts them as they are.

```python
import meshioplusplus as mio

mesh = mio.read("bracket.msh")
grid = mio.to_pyvista(mesh)          # a pyvista.UnstructuredGrid, buffers shared
grid.plot(scalars="T")
```

The targets are **PyVista**, **trimesh**, [**Open3D**](#open3d), [**DOLFINx**](#dolfinx), [**manim**](#manim), the solvers [**PETSc**, **MFEM**, **Kratos** and **preCICE**](#solvers), **Apache Arrow / Parquet**, **pandas**, **polars** and [**Conduit**](#conduit-mesh-blueprint). The same story continues on the [GPU handoff page](./gpu) — DLPack export and CuPy transfer — and the [ML data handling page](./ml) — graphs, feature matrices, dataset export and PyTorch/JAX tensors — both built on this module's payload conventions.

Apart from the [Arrow C Data Interface](#arrow-c-data), nothing here is part of the C++ core, which stays dependency-free. This is pure Python over the numpy the readers already return: no format is added, no binding is touched, and every third-party import is lazy.

## Installation

| Extra | Brings | For |
|---|---|---|
| `meshioplusplus[pyvista]` | [PyVista](https://pyvista.org/) (BSD-3-Clause) | `to_pyvista` / `from_pyvista` |
| `meshioplusplus[trimesh]` | [trimesh](https://trimesh.org/) (MIT) | `to_trimesh` / `from_trimesh` |
| `meshioplusplus[arrow]` | [pyarrow](https://arrow.apache.org/) (Apache-2.0) | `to_arrow` / `write_parquet` / … |
| `meshioplusplus[pandas]` | [pandas](https://pandas.pydata.org/) (BSD-3-Clause) | `to_pandas` |
| `meshioplusplus[polars]` | [polars](https://pola.rs/) (MIT) | `to_polars` |
| `meshioplusplus[open3d]` | [Open3D](https://www.open3d.org/) (MIT) | `to_open3d` / `from_open3d` |
| `meshioplusplus[manim]` | [ManimCommunity](https://www.manim.community/) (MIT) | [`to_manim`](./manim.md) |
| `meshioplusplus[interop]` | all but Open3D and manim | everything else on this page |
| — (conda-forge or apt) | [DOLFINx](https://github.com/FEniCS/dolfinx) (LGPL-3.0-or-later) | `to_dolfinx` / `from_dolfinx` |
| — | PETSc, MFEM, Kratos, preCICE | [the solver bridges](#solvers) |

These are **not** in `meshioplusplus[all]`. `[all]` means "the optional dependencies the *formats* need" — h5py and netCDF4 — and quietly adding a PyVista-sized dependency there would surprise anyone who installs it to read an XDMF file. `[viewer]`, `[kahip]` and `[codecs]` stand apart for the same reason.

Each entry point imports its target *inside* the function and raises a named error when it is missing, so an install without the extra behaves exactly as before:

```
ImportError: meshio++: to_pyvista: pyvista is not installed;
             install it with `pip install meshioplusplus[pyvista]`
```

`has_pyvista()`, `has_trimesh()`, `has_arrow()`, `has_pandas()`, `has_polars()`, `has_open3d()`, `has_manim()`, `has_dolfinx()`, `has_petsc()`, `has_mfem()`, `has_kratos()` and `has_precice()` answer the same question without raising.

## Architecture: the pure payload layer

![The pure payload layer under the thin lazily-imported wrappers for PyVista, trimesh, Arrow, pandas, polars, Blender and the device frameworks](/diagrams/interop_layers.svg)

`src/python/meshioplusplus/_interop.py` is split exactly the way [`_viewer.py`](./viewer) is, and for the same reason. The bulk of it is a **pure payload layer** — `_to_vtk_payload`, `_to_triangles_payload`, `_to_table_payload` — which imports no third-party library at all, does not mutate its input, and returns plain numpy plus frozen dataclasses. The public `to_*` / `from_*` functions are thin wrappers over it.

That split is what makes the genuinely subtle parts testable with none of the optional libraries installed: block-major cell indexing, which arrays are shared and which are copied, and the routing of non-triangle input through existing operations. `tests/python/test_interop.py` runs that half in every CI leg; the gated half runs in the dedicated `interop` job.

Two things are **reused rather than transcribed**: the meshio↔VTK cell-type map and node orderings come from `_vtk_common.py` (the same tables the VTU/VTK writers use), and the global block-major cell index comes from `_regions.block_bases` — the Python owner of the core's `detail/cell_index.hpp` numbering. Nothing here re-derives a block offset.

## The zero-copy contract

A buffer is **shared** when the target accepts the array as-is: contiguous, supported dtype, right shape. Every `to_*` takes `zero_copy_only` — with one deliberate exception: [`to_polars`](#pandas-and-polars) takes none, because polars always copies into its own Arrow-backed buffers, and a flag that could only ever raise would be dishonest:

- `zero_copy_only=False` (default) — copies happen, and each is recorded in a `notes` list surfaced as a warning. Nothing is lost silently.
- `zero_copy_only=True` — any step that would copy raises `InteropError` (a `ValueError`), naming the array and the reason. pyarrow's own `zero_copy_only` is the precedent.

```python
grid = mio.to_pyvista(mesh, zero_copy_only=True)
# InteropError: meshio++: to_pyvista: connectivity cannot be shared with the
#               target: connectivity dtype int32 is not int64 (VTK's vtkIdType)
```

### What the flag governs

It governs arrays that **exist in the `Mesh`**: `points`, each `point_data` array, each `cell_data` array, and — for a single-block mesh — connectivity.

It does **not** govern *derived* arrays. VTK's `offsets` and `celltypes` have no meshio++ counterpart at all, and a multi-block mesh has no single connectivity array to share, so those are always constructed. Making them fatal would mean the flag rejected every mixed-type mesh, which is the normal case rather than an edge case. Derived arrays are listed on the payload's `derived` field but are not warnings — they are not a loss, just a difference in data model.

### What forces a copy

| Cause | Where |
|---|---|
| connectivity is not `int64` (VTK's `vtkIdType`) | PyVista |
| points are not `(P, 3)`; a 2-D mesh is padded with zeros | both |
| points are not `float64` | trimesh |
| any array that is not C-contiguous, or is `bool` (widened to `uint8`) | all |
| `cell_data` spanning more than one block (concatenated block-major) | derived |
| the `x`/`y`/`z` columns — strided slices of a row-major `points` array | derived |

Arrays that cannot be represented at all — `object` dtype, complex, strings — are **dropped with a note**, never an exception.

### Lifetime

meshio++'s readers hand back capsule-backed numpy owned by the C++ core, so a wrapper that shares a buffer without holding a reference is a use-after-free rather than a wrong answer. Every returned wrapper carries a `_meshioplusplus_refs` list holding each shared array, so it stays valid after the source mesh is garbage-collected. (VTK's own `numpy_to_vtk(deep=0)` also attaches a `_numpy_reference`, but this does not rely on that.) A test converts, deletes the source `Mesh`, forces `gc.collect()`, churns the allocator, and re-reads the values.

## PyVista

```python
grid = mio.to_pyvista(mesh)
mesh2 = mio.from_pyvista(grid)
```

PyVista ships its own `from_meshio`, but it targets the upstream `meshio` package and does not recognize `meshioplusplus` — hence these functions.

The blocks are turned into the VTK 9 `connectivity` / `offsets` / `celltypes` triple in block order, so **mixed-type meshes are the normal case**. `point_data` and `cell_data` land on `grid.point_data` / `grid.cell_data`, the latter concatenated block-major.

| meshio++ | PyVista | Notes |
|---|---|---|
| `points` | `grid.points` | shared for `float32`/`float64` `(P, 3)`; a 2-D mesh is padded |
| cell blocks | `connectivity`/`offsets`/`celltypes` | in block order, in meshio++'s node order, which is VTK's (the linear wedge too) |
| ragged `polygon` blocks | `VTK_POLYGON` with per-row offsets | supported |
| `polyhedron<n>` | `VTK_POLYHEDRON` cells and their faces (`SetPolyhedralCells` on VTK 9.4 and later, the legacy face stream before) | both ways |
| `custom`, unmapped types | — | **dropped**, warned by name |
| `point_data` / `cell_data` | `grid.point_data` / `grid.cell_data` | shared where dtype/contiguity allow |
| `Point` / `Cell` regions | `region:<name>` int8 masks + a sidecar | see below |
| `Side` regions | — | **dropped**: VTK has no `(cell, local facet)` concept |
| `field_data`, `mesh.info`, `gmsh_periodic` | — | not carried |

### Cell types

A mesh of one cell of each type, with point and cell data, goes through `to_pyvista` and `from_pyvista` in `tests/python/test_interop.py`; this is what comes back. ✓ is an exact round trip, → a change of type, ✗ a cell dropped with a warning that names it.

<!-- pyvista-types: generated by tools/gen_interop_table.py -->

| Cell type | Round trip | Result |
|---|---|---|
| `vertex`, `line`, `line3`, `line4`, `triangle`, `triangle6`, `triangle7`, `quad`, `quad6`, `quad8`, `quad9`, `polygon`, `tetra`, `tetra10`, `hexahedron`, `hexahedron20`, `hexahedron24`, `hexahedron27`, `wedge`, `wedge12`, `wedge15`, `wedge18`, `pyramid`, `pyramid13`, `penta_prism`, `hexa_prism`, `polyhedron` | ✓ | the same type, nodes, points and data |
| `VTK_LAGRANGE_CURVE`, `VTK_LAGRANGE_TRIANGLE`, `VTK_LAGRANGE_QUADRILATERAL`, `VTK_LAGRANGE_TETRAHEDRON`, `VTK_LAGRANGE_HEXAHEDRON`, `VTK_LAGRANGE_WEDGE`, `VTK_LAGRANGE_PYRAMID`, `VTK_BEZIER_CURVE`, `VTK_BEZIER_TRIANGLE`, `VTK_BEZIER_QUADRILATERAL`, `VTK_BEZIER_TETRAHEDRON`, `VTK_BEZIER_HEXAHEDRON`, `VTK_BEZIER_WEDGE`, `VTK_BEZIER_PYRAMID` | ✓ | the same, at any order |
| the fixed types of order 3 to 10 other than `line4` (`triangle10`, `quad16`, `tetra20`, `hexahedron64`, `wedge40`, …) | → | come back as `VTK_LAGRANGE_CURVE`, `VTK_LAGRANGE_TRIANGLE`, `VTK_LAGRANGE_QUADRILATERAL`, `VTK_LAGRANGE_TETRAHEDRON`, `VTK_LAGRANGE_HEXAHEDRON`, `VTK_LAGRANGE_WEDGE` with the same nodes in VTK's order |
| `pyramid14` | ✗ | VTK has no 14-node pyramid (its quadratic ones have 13 and 19) |
| `hexahedron1331` | ✗ | no VTK type is registered for order 10 |
| PyVista's `PIXEL` | → | read as `quad`; the corners are put in counter-clockwise order |
| PyVista's `VOXEL` | → | read as `hexahedron`; the corners are put in hexahedron order |
| PyVista's `EMPTY_CELL` | ✗ | has no nodes |
| PyVista's `POLY_VERTEX` | ✗ | no meshio++ type has a free number of nodes of this kind; split it into vertices |
| PyVista's `POLY_LINE` | ✗ | no meshio++ type has a free number of nodes of this kind; split it into lines |
| PyVista's `TRIANGLE_STRIP` | ✗ | no meshio++ type has a free number of nodes of this kind; `grid.triangulate()` splits it |
| PyVista's `QUADRATIC_POLYGON`, `CONVEX_POINT_SET` | ✗ | no meshio++ type has a free number of nodes of this kind |
| PyVista's `TRIQUADRATIC_PYRAMID` | ✗ | meshio++ has no 19-node pyramid |
| PyVista's `PARAMETRIC_CURVE`, `PARAMETRIC_SURFACE`, `PARAMETRIC_TRI_SURFACE`, `PARAMETRIC_QUAD_SURFACE`, `PARAMETRIC_TETRA_REGION`, `PARAMETRIC_HEX_REGION`, `HIGHER_ORDER_CURVE`, `HIGHER_ORDER_TRIANGLE`, `HIGHER_ORDER_QUADRILATERAL`, `HIGHER_ORDER_POLYGON`, `HIGHER_ORDER_TETRAHEDRON`, `HIGHER_ORDER_WEDGE`, `HIGHER_ORDER_PYRAMID`, `HIGHER_ORDER_HEXAHEDRON` | ✗ | VTK declares the id and implements no such cell |

<!-- /pyvista-types -->

### Regions

`Point` and `Cell` regions become **int8 0/1 mask arrays** named `region:<name>` on `grid.point_data` / `grid.cell_data`, which is directly colourable in ParaView. A mask alone cannot express a region's `dim` and `tag`, so a JSON sidecar rides in `grid.field_data["meshioplusplus:regions"]`:

```json
[{"name": "inlet", "kind": "point", "dim": 2, "tag": 11},
 {"name": "steel", "kind": "cell",  "dim": 3, "tag": 7}]
```

`from_pyvista` reconstructs regions exactly when the sidecar is present, so a gmsh physical group's integer tag survives the round-trip. A grid built by something else carries the masks but not the sidecar; its regions come back with `dim = tag = -1` and a warning.

A cell region entry landing in a **dropped** block is removed from the mask, with a note — the global block-major index advances over skipped blocks, so nothing silently lands on the wrong cell.

`Side` regions are the one asymmetry: VTK has no `(cell, local facet)` concept, so they are dropped with a warning naming them, and `from_pyvista` cannot invent them back.

## trimesh

```python
tm = mio.to_trimesh(mesh)
mesh2 = mio.from_trimesh(tm)
```

trimesh is **triangles only**. Non-triangle input is routed through meshio++'s own operations rather than a reimplementation, in this order, each warned about:

1. volume cells → [`extract_surface`](./extract_surface)
2. higher-order 2-D cells → [`convert_cells("linearize")`](./convert_cells)
3. quads and polygons → `convert_cells("simplexify")`
4. anything still not a triangle (`line`, `vertex`) → dropped with a note

`payload.ops` records exactly which of these ran.

| meshio++ | trimesh | Notes |
|---|---|---|
| `points` | `tm.vertices` | shared for `float64` `(P, 3)` |
| triangle blocks | `tm.faces` | shared for a single `int64` block |
| `point_data` | `tm.vertex_attributes` | |
| `cell_data` | `tm.face_attributes` | for the surviving triangle blocks |
| `color`/`rgb`/`*_color`/`*_rgb` | `trimesh.visual.ColorVisuals` | matched by **name**, never inferred from a `[0, 1]` range |
| `Point` / `Cell` regions | `region:<name>` masks + `tm.metadata` sidecar | only what the composed operations preserve |
| `Side` regions | — | dropped |

`trimesh.Trimesh(..., process=False)` is used deliberately: the default `process=True` merges coincident vertices, which silently renumbers the mesh and would invalidate every index-based attribute.

**Regions follow the composed operations' documented behaviour and get no second policy here.** In practice: a pure-triangle input keeps its `Point`/`Cell` regions; anything routed through `extract_surface` loses them, because `extract_surface` drops regions (its output cells and points are newly created and have no correspondence with the input's). `convert_cells` remaps them.

## Arrow and Parquet

```python
table = mio.to_arrow(mesh, location="cell")   # a pyarrow.Table
mio.write_parquet(mesh, "data.parquet", location="point")
arrays = mio.read_parquet("data.parquet")     # {name: ndarray}
```

::: warning This is not a mesh format.
It exports `point_data` / `cell_data` **for analytics** — pandas, polars, DuckDB — and does not round-trip geometry. It is deliberately *not* registered in meshio++'s format registry, so `meshioplusplus convert mesh.vtu out.parquet` does not work and will not be made to.
:::

For pandas and polars specifically there is also a [direct path](#pandas-and-polars) — `to_pandas` / `to_polars` — with no pyarrow or Parquet detour; Arrow remains the route when you need an on-disk file, a self-describing schema, or shared buffers.

**Point table** — `x`/`y`/`z` (as many as the mesh has) plus one column per `point_data` array.

**Cell table** — `block` (the block index), `cell_type`, `cell` (the **global block-major** cell index, the same numbering regions and [`partition_labels`](./partition) use), plus one column per `cell_data` array, concatenated block-major.

### Multi-component arrays

A `(N, 3)` array becomes a single Arrow **`fixed_size_list<double>[3]`** column, not three `v_0` / `v_1` / `v_2` columns. Flattening loses the shape, and `from_arrow` restores `(N, 3)` exactly:

```python
arrays = mio.from_arrow(mio.to_arrow(mesh))
arrays["v"].shape        # (N, 3)
```

### Schema metadata

The table is self-describing — the metadata survives a Parquet round-trip:

| Key | Value |
|---|---|
| `meshioplusplus:version` | the meshio++ version that wrote it |
| `meshioplusplus:location` | `point` or `cell` |
| `meshioplusplus:num_points` / `:num_cells` | the mesh's counts |
| `meshioplusplus:cell_types` | JSON `[[type, count], …]` in block order |
| `meshioplusplus:regions` | JSON `[{name, kind, dim, tag}, …]` |

```python
arrays, metadata = mio.read_parquet("data.parquet", return_metadata=True)
metadata["meshioplusplus:cell_types"]   # '[["triangle",1],["quad",1],["tetra",2]]'
```

Arrow's zero-copy is genuine for numeric buffers, and the implementation asserts it rather than assuming it — note that `ChunkedArray.combine_chunks()` copies even for a single chunk, so `from_arrow` takes the chunk directly.

### CLI

```bash
meshioplusplus data export mesh.vtu out.parquet --location cell
```

A sub-verb of the [`data` group](./cli#meshioplusplus-data). It exists in the **Python CLI only** — the native C++ CLI has no counterpart, since pyarrow is a Python library. Same caveat as above: it exports data, not a mesh.

## The Arrow C Data Interface {#arrow-c-data}

Any library that speaks Arrow's [C Data Interface](https://arrow.apache.org/docs/format/CDataInterface.html) takes a mesh's arrays directly, with no pyarrow in between and no value copied:

```python
view = mio.arrow_view(mesh)                    # the point table of to_arrow
polars.DataFrame(view)
pyarrow.table(view)
duckdb.sql("SELECT max(T) FROM view")          # finds it by the variable's name

pyarrow.array(mio.arrow_view(mesh, "points"))            # fixed_size_list<double>[3]
pyarrow.array(mio.arrow_view(mesh, "cells", block=0))    # connectivity, 0-based
```

`arrow_view` returns an object with Arrow's PyCapsule protocol (`__arrow_c_array__`, `__arrow_c_stream__`, `__arrow_c_schema__`). `"point"` and `"cell"` give the tables of [`to_arrow`](#arrow-and-parquet), schema metadata included. The arrays stay alive while the consumer holds them, also after the mesh is gone; writing into them shows through, as with `to_arrow`.

The export is the C++ core's (`meshioplusplus/arrow_c_data.hpp`), so every binding whose language has a consumer offers it:

| Mesh array | Arrow type |
|---|---|
| a data array `(n,)` | the primitive type |
| points, a data array `(n, k)`, a rectangular cell block | `fixed_size_list[k]` |
| a polygon block | `large_list<int64>` of node ids |
| a polyhedron block | `large_list` of faces, each a `large_list<int64>` of node ids |
| all arrays of a location | a struct, which consumers read as a record batch |

| Language | Export | Import (copies) |
|---|---|---|
| C++ | `export_ndarray_to_arrow`, `export_cells_to_arrow`, `export_columns_to_arrow`, `export_arrow_stream` | `import_ndarray_from_arrow`, `import_columns_from_arrow` |
| C | `mio_mesh_export_points_arrow`, `mio_mesh_export_cells_arrow`, `mio_mesh_export_data_arrow` | `mio_mesh_import_data_arrow` |
| Python | `arrow_view` | `from_arrow` |
| Rust, feature `arrow` | `points_arrow`, `cell_block_arrow`, `point_data_arrow`, `cell_data_arrow`, `point_data_batch`, `cell_data_batch` | `add_point_data_arrow`, `append_cell_data_arrow` |
| R, with [nanoarrow](https://arrow.apache.org/nanoarrow/) | `mio_to_nanoarrow` | `mio_from_nanoarrow` |

In C, Rust and R an export outlives its mesh, and replacing an array of the mesh leaves the exports of it as they were. Cell data are exported per cell block, one batch each; field data have no rows and are not exported. An import copies, because Arrow data are immutable and a mesh's arrays are not, and refuses nulls, text and nested types other than fixed-size lists. In Python a ragged cell block is a list of rows, so its flat arrays are built for the export. Fortran, Julia, Octave and MATLAB have no wrapper, since nothing there takes the structures; their own accessors already share the buffers (or, in Octave, copy them).

## pandas and polars

```python
df = mio.to_pandas(mesh, location="cell")     # a pandas.DataFrame
pf = mio.to_polars(mesh, location="point")    # a polars.DataFrame
```

The same tabular export as [Arrow](#arrow-and-parquet) — same columns, same point/cell tables, same "not a mesh format" caveat — but straight to a frame, with **no pyarrow dependency and no Parquet detour**. Both are thin wrappers over the same `_to_table_payload` seam `to_arrow` uses.

### Multi-component arrays, revisited

The Arrow rule above — a `(N, 3)` array stays one `fixed_size_list` column, never `v_0`/`v_1`/`v_2` — holds for polars too: `to_polars` maps it to a **`pl.Array(Float64, 3)`** column, so the shape survives structurally.

pandas is the one target that genuinely cannot comply: a DataFrame column is one-dimensional, full stop. So `to_pandas` — and only `to_pandas` — flattens a `(N, k)` array into suffixed columns `v_0` … `v_{k-1}`, which is also the layout a training script wants. The grouping is recorded so nothing is lost:

```python
df = mio.to_pandas(mesh, location="point")
list(df.columns)                              # [x, y, z, T, v_0, v_1, v_2]
df.attrs["meshioplusplus:components"]         # '{"v":["v_0","v_1","v_2"]}'
```

If an expanded name collides with an existing column (a scalar `v_1` next to a vector `v`), the first-produced column wins and the later one is dropped with a warning — pandas cannot hold two columns of one name.

### Metadata

`df.attrs` carries all the [schema metadata](#schema-metadata) keys plus `meshioplusplus:components` above. Note pandas drops `attrs` on many operations, so read it before transforming the frame. polars has **no** attrs/metadata slot at all; the shape survives structurally, and `to_arrow` remains the self-describing-table path.

### Copy semantics

`to_pandas` takes `zero_copy_only` like every other `to_*`, and sharing is measured, never assumed. A multi-component array **always** copies here (the suffix expansion slices a row-major array), so under `zero_copy_only=True` it raises, pointing at `to_arrow` as the shared-buffer path for vector data. `to_polars` takes no `zero_copy_only` — polars always copies into its own Arrow-backed buffers, so the frame is independent of the mesh by construction.

### No `from_pandas` / `from_polars`

Deliberate, not an omission: the "from" direction of a table target returns plain arrays, not a `Mesh` (a table never carried the geometry), and a frame is one `{c: df[c].to_numpy() for c in df.columns}` away from the dict `from_arrow` already returns.

## Conduit Mesh Blueprint

`to_conduit(mesh, node=None)` fills a `conduit.Node` with the mesh as one Mesh Blueprint domain, and `from_conduit(node, domain=None, topology=None)` reads one back. That node is what Catalyst 2 and Ascent hand an in situ pipeline, so a simulation holding one reaches every meshio++ writer, and a mesh any reader returns can be handed to them. Both also take a plain nested `dict` of the same paths, which is how they are tested and how a node can be built without Conduit. Conduit's Python module is not on PyPI (the `conduit` package there is another project): it comes with Conduit, Ascent and ParaView builds and with conda-forge's `conduit`, so there is no extra; `has_conduit()` says whether it imports, and `to_conduit()` without a `node` raises a named `ImportError` when it does not.

```python
node = mio.to_conduit(mesh)          # a conduit.Node
back = mio.from_conduit(node)        # a Mesh
paths = mio.to_conduit(mesh, {})     # the same, as nested dicts
```

| meshio++ | Blueprint |
|---|---|
| points | `coordsets/coords`, `explicit`, `values/x`, `y`, `z` |
| one fixed-size cell type | `topologies/mesh`, `unstructured`, `elements/shape` (`point`, `line`, `tri`, `quad`, `tet`, `hex`, `wedge`, `pyramid`) and `connectivity` |
| several fixed-size types | `elements/shape: mixed`, `shape_map` (VTK's type numbers), `shapes`, `sizes`, `offsets` |
| only polygons | `polygonal`, with `sizes` and `offsets` |
| only polyhedra | `polyhedral`: cells list face ids in `elements`, faces are `polygonal` `subelements` |
| `point_data` / `cell_data` | `fields/<name>` with `association` `vertex` / `element`; a vector as one child per component (`x`, `y`, `z`, or `c0`, `c1`, ... beyond three) |
| `field_data["meshio:time"]` | `state/time` |

Reading also expands `uniform` and `rectilinear` coordsets and `uniform`, `rectilinear` and `structured` topologies to lines, quads or hexahedra (the points numbered `i` fastest, as the Blueprint numbers them); a multi-domain node reads its first domain with a warning unless `domain=` picks one. Not carried, with a warning on write: higher-order cells, polygons or polyhedra beside other cells (one Blueprint topology holds one kind), regions and other field data; `matsets` and `adjsets` are not read. A mixed topology whose `shape_map` names `polyhedral` reads those cells as a `polyhedron` block, their faces from `subelements`, as Conduit's own `braid` example writes them. `shape_map` is written as Int32, the type Conduit reads it as.

The node order of the linear shapes is VTK's, which is meshio++'s. `tests/python/test_conduit.py` checks every written node with `conduit.blueprint.mesh.verify` (each linear shape alone, mixed, polygonal and polyhedral) and reads Conduit's own `braid` examples (uniform, rectilinear, structured, tris, quads, tets, hexs, mixed); the tests skip without Conduit, and the `conduit` CI job runs them against conda-forge's `conduit` with `MESHIOPLUSPLUS_REQUIRE_CONDUIT=1`, which turns the skip into a failure.

### In C++

`meshioplusplus/conduit_blueprint.hpp` is the same adapter for a C++ application that holds a `conduit::Node`, with no Python in the loop: `to_blueprint(mesh, node, &notes)` fills the node and `from_blueprint(node, topology = "", domain = 0)` reads one back. The node layout is the Python functions', so a node either writes reads in the other. The header is header-only and opt-in: nothing in the library includes it or links Conduit, and without `<conduit.hpp>` on the include path it declares nothing, so an application that wants it includes it and links `conduit::conduit` and `conduit_blueprint` itself.

```cpp
#include <conduit_blueprint.hpp>
#include "meshioplusplus/conduit_blueprint.hpp"

conduit::Node node;
std::vector<std::string> notes;  // what had no Blueprint place, as the Python warnings say
meshioplusplus::to_blueprint(mesh, node, &notes);
conduit::Node info;
conduit::blueprint::mesh::verify(node, info);           // true
meshioplusplus::Mesh back = meshioplusplus::from_blueprint(node);
```

The writer reads the mesh through [`MeshView`](/cpp_api#views-and-user-meshes) on any backend, keeps each field's element type, and writes `float` coordinates as `float64`. The reader takes the `explicit` coordset and the `unstructured` topology of every shape the writer emits (one shape, `mixed`, `polygonal`, `polyhedral`), canonicalizing field values to Float64 or Int64 by kind; a `uniform`, `rectilinear` or `structured` coordset or topology throws `Unsupported` naming the Python reader, which expands them, and a malformed node (an out-of-range connectivity entry, a missing path) throws `ReadError`. `tests/cpp/conduit/test_conduit_blueprint.cpp` verifies every node it writes with `conduit::blueprint::mesh::verify`, round-trips each topology and reads Conduit's own `braid` examples; it is built when CMake finds Conduit (`Conduit_DIR` or `CMAKE_PREFIX_PATH`), and the `conduit` CI job builds and runs it on the NATIVE backend against conda-forge's Conduit.

## Open3D

```python
surface = mio.to_open3d(mesh)                  # open3d.t.geometry.TriangleMesh
cloud = mio.to_open3d(mesh, kind="points")     # open3d.t.geometry.PointCloud
solid = mio.to_open3d(mesh, kind="tetra")      # open3d.geometry.TetraMesh
mesh2 = mio.from_open3d(surface)
```

A surface and a point set become Open3D's **tensor** classes, `open3d.t.geometry`, which take a numpy buffer as it is and hold any number of named attributes. The legacy `open3d.geometry` classes copy into their own vectors and hold one colour and one normal; `.to_legacy()` on the result gives those. `kind="auto"` is `"points"` for a mesh with no cell of dimension 2 or 3 and `"triangles"` for the rest, and a non-triangle mesh is brought to triangles by the operations [`to_trimesh`](#trimesh) uses.

| meshio++ | Open3D | Notes |
|---|---|---|
| `points` | `vertex.positions` / `point.positions` | shared for `float32` or `float64` `(P, 3)` |
| triangle blocks | `triangle.indices` | shared for a single `int64` block |
| `point_data`, `cell_data` | an attribute of the same name | shared; a cloud has no cells, so it drops `cell_data` |
| an array called `normals` (any case) | also `normals` | three columns; Open3D's renderer and its algorithms read this name |
| the first array with a colour's name | also `colors` | matched as [`view`](./viewer) matches it, by name |
| `Point` / `Cell` regions | a `region:<name>` mask | tags are not kept: an Open3D attribute is an array per element |

A `TetraMesh` exists in the legacy API only: it always copies, so `zero_copy_only=True` refuses it, and it holds coordinates and cells and nothing else. Volume cells that are not tetrahedra are split first. `from_open3d` takes the tensor `TriangleMesh`, `PointCloud` and `LineSet` and the legacy `TriangleMesh`, `PointCloud`, `LineSet` and `TetraMesh`; the arrays of a tensor geometry on the CPU are shared.

`[open3d]` is not in `[interop]`: the wheel is 400 MB on Linux, where it bundles CUDA (`open3d-cpu`, 100 MB, is the same library without it and works as well here).

## manim

```python
group = mio.to_manim(mesh, color_by="T")       # a manim.VGroup, one Polygon per face
```

A picture of the mesh for [ManimCommunity](https://www.manim.community/) scenes, so there is no way back and nothing is shared. [Animation with manim](./manim.md) describes the options, the payload the group carries (`group.meshio_payload`: which cell each face belongs to, the colours, the scale) and the scene library of `example/manim/`.

## DOLFINx

```python
domain, cell_tags, facet_tags, names, functions = mio.to_dolfinx(mesh)
inlet = facet_tags.find(names["inlet"][1])     # facets of the side region "inlet"
T = functions["T"]                             # a dolfinx.fem.Function
```

`to_dolfinx` builds a `dolfinx.mesh.Mesh` with what FEniCSx needs beside it: the regions as `MeshTags` and the floating-point arrays as functions. DOLFINx is on conda-forge (`fenics-dolfinx`), in Debian and Ubuntu (`python3-dolfinx`) and in Docker images but **not on PyPI**, so there is no extra for it. Releases 0.9, 0.10 and 0.11 are tested.

| meshio++ | DOLFINx | Notes |
|---|---|---|
| cells of the highest dimension | the topology | one cell type; lower-dimensional blocks give facet tags (below) and are otherwise dropped with a note |
| `points` | the geometry | trailing columns that are all zero are dropped down to the cells' dimension; `gdim=3` keeps them |
| `Cell` regions | `cell_tags` | |
| `Side` regions, and `Cell` regions of boundary cells (a gmsh physical curve or surface) | `facet_tags` | |
| `Point` regions | — | dropped with a note: a point is not an entity DOLFINx tags with the mesh |
| `point_data` | a function in the mesh's own Lagrange space | floating-point arrays only |
| `cell_data` | a DG0 function | floating-point arrays only; named `<name>_cell` where a point array has the name |

`names` maps each region to `(dimension, tag)`. The tag is the region's own where it has one no other region of that dimension took, and the next free number otherwise. A `MeshTags` holds **one** tag per entity, so a cell or facet in two regions keeps the first and the loss is a note.

Cells may be of order 1 or 2: `line`, `triangle`, `quad`, `tetra`, `hexahedron`, `wedge`, `pyramid` and their full second-order forms `line3`, `triangle6`, `quad9`, `tetra10`, `hexahedron27`, `wedge18` and `pyramid14`. The nodes are renumbered from VTK's order to basix's. A mesh of mixed cell types is refused with the types it has, and a serendipity type (`quad8`, `hexahedron20`) with the call that completes it. DOLFINx before 0.11 crashes on `wedge18`, so that pair is refused by name.

In parallel, give the mesh on rank 0 and `None` elsewhere:

```python
out = mio.to_dolfinx(mesh if comm.rank == 0 else None, comm)
piece = mio.from_dolfinx(out)                  # this rank's cells
```

`from_dolfinx` takes what `to_dolfinx` returned, or any `dolfinx.mesh.Mesh` with its `functions=`, `cell_tags=`, `facet_tags=` and `names=`. Each rank gets the cells it owns; tags without a name become the regions `cell_<tag>` and `facet_<tag>`. A function in the mesh's Lagrange space becomes `point_data` and one in DG0 `cell_data`; another space is interpolated onto the mesh's nodes.

## Solvers

Four more bridges end in a solver's own mesh object. Each is one-copy: the solvers keep their meshes in their own classes, so there is no buffer to share. None has an extra, because a mesh library should not install a solver:

| Solver | Install | meshio++ |
|---|---|---|
| [PETSc](https://petsc.org/) (BSD-2-Clause) | `conda install -c conda-forge petsc4py` | [`to_petsc_dmplex` / `from_petsc_dmplex`](#petsc) |
| [MFEM](https://mfem.org/) (BSD-3-Clause) | `pip install mfem` | [`to_mfem` / `from_mfem`](#mfem) |
| [Kratos Multiphysics](https://github.com/KratosMultiphysics/Kratos) (BSD-4-Clause) | `pip install KratosMultiphysics` | [`to_kratos_model_part` / `from_kratos_model_part`](#kratos) |
| [preCICE](https://precice.org/) (LGPL-3.0) | `conda install -c conda-forge pyprecice` | [`to_precice_mesh`](#precice) |

CI solves a Poisson problem with an exact solution through each of the first three and transfers a field between two coupled participants through the last. deal.II needs no bridge: it reads formats meshio++ writes.

### PETSc

```python
dm, names, vectors = mio.to_petsc_dmplex(mesh)
label, value = names["inlet"]                  # ("Face Sets", 3)
faces = dm.getStratumIS(label, value)          # DMPlex points of the side region
mesh2 = mio.from_petsc_dmplex(dm, vectors)
```

The cells of the highest dimension become the DMPlex, of any mix of `line`, `triangle`, `quad`, `tetra`, `pyramid`, `wedge` and `hexahedron`. PETSc sees the first face of a volume cell from inside and VTK from outside, so the corners are permuted; `-dm_plex_check_all` passes on the result. Higher-order cells keep their corners, with a note: a DMPlex has no nodes between its vertices. Points no cell uses are left out.

| meshio++ | DMPlex | Notes |
|---|---|---|
| `Cell` regions | `Cell Sets` | |
| `Side` regions, and `Cell` regions of boundary cells | `Face Sets` | |
| `Point` regions | `Vertex Sets` | |
| `point_data`, `cell_data` | a `Vec` per floating-point array | with its section, on the vertices or the cells |

`names` maps a region to its label and value: the region's own tag where it has one no other region of that label took. In parallel, give the mesh on rank 0, `None` on the others and a communicator, then call `dm.distribute()`; `from_petsc_dmplex` gives each rank the cells it owns. It reads PETSc's extruded tensor cells too.

### MFEM

```python
fes_mesh, names, functions = mio.to_mfem(mesh)
dimension, attributes = names["inlet"]         # (2, [3]): boundary attributes
T = functions["T"]                             # an mfem.ser.GridFunction
mesh2 = mio.from_mfem(fes_mesh, {"T": T})
```

This is the [MFEM format](./formats/mfem) in memory, with everything it holds: regions as named attribute sets, side regions as boundary elements, quadratic and Lagrange cells of any order as a curved mesh, and arrays as grid functions, `H1` at the mesh's order for `point_data` and piecewise constant for `cell_data`. MFEM makes the whole boundary with attribute 1 for a mesh that has none of it; a mesh with one side region has that boundary only. Grid functions refer to their mesh, so keep the result while you use them. A `ParMesh` gives this rank's part.

### Kratos

```python
import KratosMultiphysics as KM
model = KM.Model()
part = model.CreateModelPart("Main")
mio.to_kratos_model_part(mesh, part, elements={"tetra": "LaplacianElement3D4N"})
mesh2 = mio.from_kratos_model_part(part)
```

The model part must be an empty root one, because Kratos adds historical variables only before the first node: add those your solver needs, then call this.

| meshio++ | Kratos | Notes |
|---|---|---|
| cells of the highest dimension | elements | the generic entity of Kratos' core (`Element3D4N`), which has no physics, unless `elements=` names another |
| other cells, and facets of `Side` regions | conditions | `conditions=` names them; a facet that is a cell already is not doubled |
| regions | SubModelParts | `Parts/Left` is `Left` inside `Parts`; the nodes of the entities come along |
| `point_data["TEMPERATURE"]` | the historical variable `TEMPERATURE` | any array named after a variable; `<VAR>_fixed_status` fixes it; the others are dropped with a note |
| `cell_data["DENSITY"]` | the entities' value | NaN means no value |
| `cell_data["gmsh:physical"]` | the Properties id | the properties' values are yours to set |
| `"mdpa:id"` | the node, element and condition ids | 1, 2, 3 and so on without it |

Going back, `from_kratos_model_part` takes a SubModelPart as well, uses the current coordinates (the deformed shape of a structural result), and reads every variable the part holds, or those `variables=` names. For a file instead of an object see [MDPA](./formats/mdpa).

### preCICE

```python
participant = precice.Participant("Fluid", "precice-config.xml", 0, 1)
interface = mio.to_precice_mesh(mesh, participant, "Fluid-Mesh", region="wall")
participant.initialize()
participant.write_data("Fluid-Mesh", "Force", interface.vertex_ids, force[interface.points])
```

It registers the vertices of a region, or of the whole mesh, and what a projection or cell interpolation needs between them: the facets of a side region as triangles and quadrilaterals, volume cells as tetrahedra. preCICE is asked whether a mapping needs that connectivity; `connectivity=` decides instead. Quadratic facets are split at their mid-nodes, so every node takes part. `interface.points` says which mesh point each vertex is. In parallel, each rank registers its own part.

