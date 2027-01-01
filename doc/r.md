# R

## Exodus series and pipeline Version 2

`mio_exodus_series(path)` returns an owning external pointer with a distinct tag and GC finalizer. `mio_exodus_series_write_points_cells(series, mesh)` fixes geometry, sets and attributes; `mio_exodus_series_write_data(series, time, mesh)` appends fields. `_flush`, `_finalize`, `_num_steps`, `_finalized`, `_is_open` and idempotent `_release` expose the lifecycle. Released/foreign pointers are R errors, never dereferenced; without netCDF construction fails naming the dependency. See [Exodus](./formats/exodus.md#stateful-series-writing).

The existing status/report pipeline functions accept [Version 2](./pipeline.md#version-2-spatial-multi-mesh-steps) documents with auxiliary `Inputs` and terminal `Output.Pattern`; the binding requires no JSON parser package. Transient sequence documents remain Version 1.

## Pipeline reports

`mio_pipeline_run_file_report(path)`, `mio_pipeline_run_json_report(text)` and `mio_sequence_pipeline_run_*_report` return a JSON character scalar with `steps` and `warnings`, automatically releasing its native owner. Parsing with `jsonlite::fromJSON` is optional; no new binding dependency is required. Existing status-only APIs are unchanged. See [pipeline reports](./pipeline.md#structured-reports-on-the-flat-abi).

## MED named meshes

`mio_med_mesh_names(path)` enumerates file link order; `mio_med_read_named(path, name, time_step=0L, lenient=FALSE)` returns an owning mesh handle; `mio_med_write_multi(path, meshes, names, version="4.1.0")` writes a nonempty list of meshes with one unique name per mesh. HDF5 is required; ordinary nodal/element profiles expand with NaN fill. See [MED](./formats/med.md#native-named-meshes-and-profiles).

`mio_write(mesh, 'cloud.pcd', codec='lzf')` selects PCD compressed binary without an optional codec library; explicit ASCII or non-PCD combinations fail. Generic writes also accept `encoding` and `float_format` (`encoding = 'binary'` on a `.frd` writes CalculiX's binary result layout). `mio_write_gltf(mesh, 'colored.glb', color_by='temperature', cmap='turbo', up_axis='z', scale=0.001)` exposes all native glTF options, `compression = "meshopt"` among them; `component` is 1-based or `NULL` for magnitude, and unset `vmin`/`vmax` select automatic bounds. Native reads also support XDMF2/3 with absolute DataItem references and Netgen names/periodic arrays; Netgen periodic arrays live in `field_data` and keep file node ids 1-based, while `.vol.gz` requires zlib. `share_faces = TRUE` stores a polyhedron face shared by two cells once in a `vtu` or `vtkhdf` file.

XDMF series `mio_xdmf_series_write_points_cells(series, mesh)` now stores the mesh's fixed point/cell/side regions once with the shared topology. Existing step, flush and append calls retain them without new arguments. See [shared named regions](xdmf_time_series.md#shared-named-regions).

The shared native reader supports multiple pieces without welding and appended raw/base64 arrays in `vtu`, `vtp`, `vts`, `vtr` and `vti`, with UInt32/UInt64 headers and either byte order. VTP/VTS/VTR/VTI writers remain inline; optional codecs follow the C library build. Legacy `vtk` also reads structured points, structured grids and rectilinear grids in ASCII and big-endian binary through the existing read API. See [formats](formats.md).

meshio++ ships an R package, `meshioplusplus`, layered on the [C API](/c_api) — the same flat C library the [Fortran](/fortran) and [Julia](/julia) bindings sit on:

```r
library(meshioplusplus)

m <- mio_read("bracket.msh")
m
#> <mio_mesh: 9231 points, 42145 cells in 3 block(s)>

surf <- mio_extract_surface(m)
mio_write(surf, "bracket_surface.vtu")
mio_release(m)
```

Every exported function is prefixed `mio_`, which keeps the package clear of base R names such as `points()`, `stats()`, `split()` and `merge()`.

`mio_read(path, format = "gmsh")` reads non-periodic Gmsh 2.2, 4.0, 4.1 and 4.2 through the native library. The 4.0 path accepts ASCII and binary with 4- or 8-byte producer counts. Periodic files use `mio_read_with_info` / `mio_write_with_info`; output remains 4.1 (`gmsh`; 4.2 with polygons or polyhedra) or 2.2 (`gmsh22`). Info-less reads refuse `$Periodic` rather than lose it. See [Gmsh](formats/gmsh.md).

`mio_read` reads compressed files transparently (`mio_read("cube.msh.gz")`: `.gz`, `.bz2`, `.xz`, `.zst` or a single-member `.zip`), through the codecs the native library links. See [compressed files](formats.md#compressed-files).

The package is MIT-licensed like the rest of meshio++. (The sibling [Julia](/julia) binding is deliberately not — see its page.)

## Building and installing

The package binds the **installed** C library; it compiles only its own thin C shim. On Linux (x86-64, arm64) and macOS the library of the package's own version can be installed with it, from v24 on, with nothing to build or to put on the loader path:

```sh
MESHIOPLUSPLUS_DOWNLOAD=1 R CMD INSTALL bindings/r/meshioplusplus
```

That downloads the [release archive](./download.md#c-library-for-the-language-bindings) and checks it against the release's `SHA256SUMS.txt`; it has no HDF5, netCDF or threads. `MESHIOPLUSPLUS_ARCHIVE=<file or URL>` takes an archive of your own in its place, unchecked. For the whole library, build it:

```sh
./build/configure.sh --c-api --build
cmake --install build/cpp-release --prefix /opt/meshioplusplus
```

Then make it discoverable, either through pkg-config (the relocatable `.pc` the C API already installs):

```sh
export PKG_CONFIG_PATH=/opt/meshioplusplus/lib/pkgconfig
```

or by naming the prefix directly:

```sh
export MESHIOPLUSPLUS_HOME=/opt/meshioplusplus
```

and install:

```sh
R CMD INSTALL bindings/r/meshioplusplus
```

At run time the shared library must also be on the loader path (`LD_LIBRARY_PATH` on Linux, `DYLD_LIBRARY_PATH` on macOS). On Windows `configure` is not run: set `MESHIOPLUSPLUS_HOME` and put `libmeshioplusplus.dll` on `PATH`.

The package's `configure` script probes those routes and generates `src/Makevars` from `src/Makevars.in`. That indirection is deliberate: a committed `Makevars` containing a `$(shell ...)` earns a *non-portable flags* NOTE from `R CMD check --as-cran`, while generating it from a `.in` is the pattern CRAN packages such as **sf** and **xml2** use.

## Array layout — column-major, no transpose

R matrices are column-major and the C core row-major, so

```r
mio_points(m)                     # dim x num_points
mio_connectivity(m, i)            # nodes_per_cell x num_cells
mio_point_data(m, "displacement") # components x num_points
```

are the **same layout** as the C API's row-major `(num_points, dim)`, `(num_cells, nodes_per_cell)` and `(num_points, components)`. One `memcpy` and the shape is already right — nothing is transposed on either side, exactly as in the Fortran and Julia bindings.

The one deliberate exception is `mio_transform()`, whose 4×4 affine matrix *is* transposed on the way out: that is a mathematical object, not a mesh array.

## R is copy-only

::: warning No zero-copy borrow in R
R vectors are R-managed, so the C API's zero-copy borrow **does not survive into R** without ALTREP machinery that is out of scope here. **Every accessor in this package copies.** That is a real difference from the [Julia](/julia) and [Fortran](/fortran) bindings, which do hand out live views into the C++ core's buffers.
:::

Because of that there is **no `_ptr` accessor at all**. The 0-based reader is named `mio_connectivity_raw()`, deliberately *not* `mio_connectivity_ptr()`, so nobody reads it as a borrow:

| accessor | copies? | node indices |
|---|---|---|
| `mio_points(m)` | yes | n/a |
| `mio_connectivity(m, i)` | yes | **1-based** |
| `mio_connectivity_raw(m, i)` | yes | **0-based** — the ABI's own |

The one exception goes through another package: `mio_to_nanoarrow(m, location, name, block)` gives points, connectivity (0-based) or data arrays as a [nanoarrow](https://arrow.apache.org/nanoarrow/) array over the core's own buffer, which the arrow, polars and duckdb packages take and which stays valid after `mio_release(m)`; `mio_from_nanoarrow(m, location, name, array)` attaches one, with a copy ([Arrow C Data Interface](/interop#arrow-c-data)).

The ±1 shift happens in that one copy (dtype conversion and shift are fused into a single pass over the result), which is where the other two bindings put it too.

## 64-bit integers

R has no native 64-bit integer type. The `int64` arrays the C API returns — connectivity, region entries, index maps, permutations — therefore arrive as `double`. That is exact to 2^53, far beyond any mesh this library will meet, and it avoids a hard dependency on **bit64** for a theoretical case. It is a limitation of the R side, not of the ABI.

The dtype a data array was actually stored as is reported separately rather than silently lost:

```r
attr(mio_point_data(m, "temperature"), "dtype")
#> [1] "float64"
```

## Indexing

Cell-block indices, data-name indices, connectivity and region entries are all **1-based**. Index maps and permutations are 1-based too, with the C API's `-1` "pruned / absent" sentinel becoming **`0`** — never a valid 1-based index, so it stays unambiguous. That is verbatim the Fortran and Julia rule.

`mio_partition_labels()` is the exception: those are part **ids**, not indices, so they stay in `0:(nparts - 1)`.

Region entries are 1-based with one further exception (see [`doc/regions.md`](/regions)): for a `"side"` region the second row is a **facet ordinal within the cell type**, not a mesh index, so it is passed through unshifted.

## Memory management

A mesh handle is an **external pointer** (`R_MakeExternalPtr`) with a registered finalizer calling `mio_mesh_free`, so it is released when garbage-collected. `mio_release()` frees it immediately and is idempotent; using a released handle raises a clean R error rather than crashing, and so does passing something that is not a mesh handle at all.

`mio_refine()` takes an optional cell selection: at most one of `cells` (global block-major, **1-based** here), `region` (a cell region selects its cells, a point region every cell with any node in it; a side region is an error) and `where_array` + `where_op` + `where_value`, plus `closure` (`"redgreen"`, local, or `"propagate"`, which reaches the whole edge-connected component) and `record_levels`. With no selector every cell is refined. `record_hierarchy` attaches `refine:cell_id`/`refine:parent_id` — the persistent parent/child hierarchy a multigrid caller resolves across the sequence of meshes it keeps — and forces `refine:entity` (the multigrid prolongation stencil) to be attached even when the closure leaves no hanging node. See [refine](/refine#refinecell_id-and-refineparent_id). Note that R's data setters always write `Float64`, so a predicate over an array built fresh in R still works — the comparison is numeric — but `mio_split(by = "region")`'s integer-tag restriction does not apply here.

Operations producing an opaque C result (`mio_split()`, `mio_partition()`, `mio_reorder()`, `mio_refine()`, `mio_decimate()`, `mio_convert_cells()`, `mio_subdivide()`, `mio_agglomerate()`) always **transfer ownership** of the mesh out of that result rather than returning a borrow into it, so a piece stays valid after the result is gone.

## Error handling

Every failure becomes an R condition carrying the C API's own thread-local message via `Rf_error()`; a `mio_status` code never reaches R.

```r
mio_read("/nope.vtu")
#> Error: meshio++: cannot open file '/nope.vtu'
```

## Format detection

`mio_sniff_format(path)` returns the format a content signature names, or `""`; `mio_detect(path)` returns a data frame with columns `format`, `confidence` (`"certain"`, `"likely"` or `"guess"`) and `reason`, best first. See the [CLI's `detect`](./cli.md#meshioplusplus-detect).

## Named regions

```r
mio_add_region(m, "inlet", "point", c(1, 3, 5))
mio_add_region(m, "solid", "cell", c(1, 2), dim = 3L, tag = 17)
mio_add_region(m, "wall", "side", matrix(c(1, 0, 2, 2), nrow = 2))

for (r in mio_regions(m)) {
  cat(r$name, r$kind, ncol(r$entries), "entries\n")
}
```

The interface operations use the same named regions: `mio_region_adjacency()` extracts conforming shared facets, `mio_find_interface()` matches two Cell-region boundaries, `mio_contact_pairs()` projects a Point region to a master Cell region, and `mio_split_interface()` duplicates point fans along a Side region. These return copied arrays and/or an owned mesh; point and global cell ids are 1-based in R, while local facet/subfacet ordinals remain 0-based. The full signatures and examples are in [Interfaces and contact](/region_adjacency).

## Why plain `.Call`, not Rcpp

`.Call` with R's own C API keeps the dependency footprint at exactly zero — the package has no `Imports` and needs no C++ toolchain during `R CMD check` — and it matches the flat C ABI the rest of meshio++'s bindings sit on. The whole surface is scalars, vectors and matrices, where `Rf_allocVector` / `Rf_allocMatrix` plus a `memcpy` is all that is required; Rcpp would buy convenience this surface does not need.

## Selective reads and time steps

Format inference is the shared registry's, the C API's: the extension picks the format, with seven exceptions: a `.mesh` file whose first line names an MFEM mesh is read as `mfem` rather than `medit` (v16.5.0), Z88's fixed file names (`z88i1.txt`, `z88o2.txt`, …) are `z88` rather than xyz (v16.7.0), a `.dat` file that opens as an MSC Marc input deck is `marc` rather than `tecplot` (v16.8.0), a file named `d3plot`, which has no extension, is LS-DYNA's `lsdyna_d3plot` (v16.9.0), a file named like `crashA001` (a stem, `A` and three or more digits, no extension) is an OpenRadioss animation file, `radioss_anim` (v16.11.0), a file named `binout` (or `binout0000`…) is LS-DYNA's `lsdyna_binout`, and one named like `crashT01` (a stem, `T` and two digits, no extension) an OpenRadioss time-history file, `radioss_th` (both v16.12.0). The two content checks are for reading: a write goes by the extension alone, so a `.dat` is written as Tecplot and a `.mesh` as Medit whatever the file being replaced holds (v16.17.0), and a Marc deck is written by naming `marc`. Formats added to the registry (Patran, Femap and MFEM in v16.5.0; libMesh, Z88, Abaqus `.fil` and Radioss in v16.7.0; Marc's `marc` and `marc_t19` and the `ansys_rst_cyclic` full rotor in v16.8.0; `lsdyna_d3plot` and `nastran_op2` in v16.9.0; Tecplot's binary `.plt` in v16.10.0; `radioss_anim`, the libMesh writer and its `.gz`/`.bz2` names in v16.11.0; `lsdyna_binout` and `radioss_th` in v16.12.0; `vtx`, DOLFINx's ADIOS2 `.bp` directories, and `szplt`, Tecplot SZL, in v16.13.0, when the library was built with ADIOS2 and TecIO; the `radioss` and `marc` writers in v16.17.0, the `radioss_th`, `nastran_op2`, `lsdyna_binout` and `abaqus_fil` writers after them, and `medit_sol`, Medit's `.sol`/`.solb` solutions, v17.23.0) reach this binding with no code change.

`mio_read()` narrows what it materializes, and since v8.6.0 also picks which time step of a multi-step file to decode:

```r
m <- mio_read("big.vtu", points_only = TRUE)

# 0 (the default) is the first step; negative counts from the end.
last <- mio_read("run.exo", time_step = -1)

meta <- mio_read_metadata("run.exo")
meta$time_values   # c(0, 0.5, 1) -- how many steps `time_step` may name
```

Out of range is an error naming the available count, never a silent clamp. `meta$time_values` has length 0 for a format with no time concept. Honoured by `exodus`; see [Selective reads](/selective_read).

## Transient (time-series) XDMF writing

`mio_xdmf_series()` is the write half of the above, and the one writer `mio_write()` cannot express: a series is a **stateful** multi-call object, so it gets its own handle rather than an argument. The grid goes out once and each solve appends a cheap step. See [XDMF time series](/xdmf_time_series).

```r
s <- mio_xdmf_series("simulation.xdmf")        # "HDF" by default
mio_xdmf_series_write_points_cells(s, mesh)    # the static grid, once
for (k in 0:9) {
  solve(mesh)
  mio_xdmf_series_write_data(s, k * dt, mesh)  # point_data/cell_data only
}
mio_xdmf_series_num_steps(s)
#> [1] 10
mio_xdmf_series_finalize(s)                    # release() would do this too
mio_xdmf_series_release(s)
```

`data_format` is `"HDF"` (the default; needs an HDF5-enabled library), `"XML"` (everything inline in the `.xdmf`) or `"Binary"`; `gzip_level` applies to `"HDF"` datasets only and is negative (no compression) by default. An unknown format, or `"HDF"` against a library built without HDF5, is an error carrying the C API's own message.

Two things worth knowing before reading the result back:

- the `.xdmf` light data is **buffered until the series is finalized**, so the file is only readable after `mio_xdmf_series_finalize()` (or `mio_xdmf_series_release()`, which finalizes first);
- a write failure during that implicit finalize cannot be reported from a GC finalizer at all, which is exactly why `mio_xdmf_series_finalize()` exists as a separate call. Prefer it, and release the handle before the directory it writes into goes away.

The handle is an external pointer with its **own** tag, so a `mio_mesh` and a `mio_xdmf_series` are never accepted for one another; `mio_xdmf_series_release()` is the idempotent deterministic free, and `mio_xdmf_series_is_open()` the predicate. Reading a finished series back is the ordinary `mio_read(path, time_step = k)`.

## Documented gaps

Sets↔data conversions are available as `mio_sets_to_data(mesh, location, data_name=NULL, join_char="-", order=NULL)` and `mio_data_to_sets(mesh, location, key)` for `location="point"` or `"cell"`. Both return a new mesh. Labels are values, not indices: zero-based labels and -1 for uncovered rows are not shifted. Omit `order` for native region-name order, or list every set name once. See [sets/data semantics](data_manage.md#sets--integer-data).

These are gaps in the **C ABI**, shared with the [Fortran](/fortran) and [Julia](/julia) bindings; the R package invents no workaround for any of them:

- **Two Python-only formats.** `cae` and `usd` (v10.35.0, the physics-ML data path) are registered in the Python layer only, not in the shared C++ dispatch registry, so this surface cannot read or write them. They are export targets for a training pipeline rather than interchange formats; see [formats](/formats).

- **point / cell sets beyond regions** never reach the C++ core at all;
- the **`frozen` pin mask** of `mio_smooth()` and `mio_decimate()`;
- **per-cell-type counts** in `mio_stats()` — use `mio_cell_block_types()` with `mio_cell_block_info()`;
- ~~ragged block connectivity~~ — **closed in v9.15.0**: `mio_polygon_block()` / `mio_polyhedron_block()` read them as nested 1-based lists and `mio_add_polygon_block()` / `mio_add_polyhedron_block()` build them. `mio_connectivity()` still raises, since a ragged block has no matrix. See [Polyhedra and ragged cells](/polyhedra);
- the combined **`data_manage`** — `mio_data_drop()` / `mio_data_keep()` / `mio_data_rename()` compose to the same effect;

As on the Julia page: **gmsh does not currently round-trip named regions** (the `$PhysicalNames` entry is written, but no physical tag is attached to an entity in `$Elements`, so a reader cannot rebuild the group). This is pre-existing meshio++ behaviour, reproducible from Python; `abaqus` round-trips regions correctly.

One further limitation is specific to this binding rather than the C ABI: **the data *setters* always write `Float64`.** `mio_add_point_data()`, `mio_append_cell_data()` and `mio_add_field_data()` copy through `REALSXP` regardless of the R vector's own storage mode, because R has no integer type reaching the C ABI here — the same reason [64-bit integers](#bit-integers) come back as `double` on the *reading* side. The practical consequence: `mio_split(by = "region")` needs a genuinely **integer** cell-data tag, so a tag array built fresh in R cannot drive it — only an integer tag already present in a *read* file (a gmsh physical group, an Exodus block id, an `mio_isosurface()`-produced `iso:index`, …) can. `example/r/03_mesh_operations.ipynb`'s split demo uses `by = "type"` for exactly this reason.

## Tests

```sh
R CMD build bindings/r/meshioplusplus
R CMD check --as-cran meshioplusplus_*.tar.gz
```

with `PKG_CONFIG_PATH` and `LD_LIBRARY_PATH` pointed at the install prefix. The `testthat` suite mirrors the Julia one on the same deliberately non-square fixture, so a transposed mapping or a missed shift cannot cancel out.

## Software rendering (v16.34.0)

A deterministic software rasterizer and its terminal, HTML and PNG encodings, with no display or GPU: see [terminal rendering](/tui) for what is drawn and every option. Every option is a named argument in `...`, with the C `mio_render_opts` field's name; an unknown name is an error listing the ones that exist.

```r
f <- mio_render(mesh, width = 800L, height = 600L, supersample = 2L,
                color_by = "temperature", colorbar = TRUE, clip = c(2, 98), isolines = 8L)
f$rgba        # integer array c(4, width, height); f$cell_ids is width x height, -1 for none
f$range       # c(vmin, vmax), or NULL when no field is mapped; f$notes the ticks and keys
rasterImage(mio_frame_array(f), 0, 0, 1, 1)   # numeric c(height, width, 4) in [0, 1]

cat(mio_render_text(mesh, cols = 80L, rows = 24L, encoding = "braille", color_by = "temperature"))
png <- mio_render_png(mesh, width = 800L, height = 600L)   # a raw vector
mio_write_snapshot("part.png", mesh)                       # .png .txt .ansi .html .cast
```

**Cut-aways (v16.36.0).** `cutaway = c(px, py, pz, nx, ny, nz)` (a point and the normal of the side kept), or a list of up to two such vectors, with `cutaway_tint = mio_rgba(...)`, clips the geometry away, caps the cut through a volume or a closed surface, and tints the back faces of an open one now in view: `mio_render(mesh, view = "-x", cutaway = c(0.5, 0, 0, 1, 0, 0))`.

**Streamlines (v16.37.0).** `streamlines = "velocity"` follows a vector point array over the mesh's cells, with `stream_seeds` (default 40), `stream_length` (model diagonals each way, default 0.5) and `stream_color = mio_rgba(...)`: `mio_render(m, streamlines = "velocity", stream_seeds = 60L)`. An unknown array or a seed count outside 1 to 10000 is an error naming it.

Colours are numbers `0xRRGGBBAA` (`mio_rgba(r, g, b, a)`) or `c(r, g, b[, a])`; `clip = c(2, NA)` leaves the high end alone. The text is UTF-8 whatever the session's locale. `mio_detect_color_depth(no_color, color_term, term)` returns `"truecolor"`, `"256"`, `"16"` or `"mono"`.

## Tetrahedral ⇄ polyhedral additions

- `mio_tet_to_poly(mesh, feature_angle = 1, point_data_to_cell_data = FALSE, record_vertex_ids = FALSE, dual = "median", collapse_edges = 0)` — the median or (`dual = "voronoi"`) Voronoi dual of a tetrahedral mesh, one polyhedron per vertex; returns `mesh`, `vertex_map` (a single flat 1-based vector, output cell → input vertex), `num_new_points`, `num_boundary_faces`, `num_split_vertices`, `num_parts`, `num_non_convex`, `num_collapsed_edges` and `max_tilt_deg`. See [tetrahedral ⇄ polyhedral](/tet_poly).
- `mio_poly_to_tet(mesh, record_parent_ids = FALSE)` — `mio_convert_cells(mesh, "simplexify")`, except that a polyhedron that already is a tetrahedron becomes that one tetra; returns `mesh`, `point_map`, `cell_maps`, `num_exact_tets` and `num_fanned_cells`.

## v15.4.0 additions

- `mio_compute_normals(mesh, point_normals = TRUE, cell_normals = FALSE, weight = "angle", split_angle = NULL, record_parent_ids = FALSE, region = "")` — point and cell normals of a surface, written as `normals` (an `(n, 3)` point-data matrix; a cell-data array with `cell_normals`). `split_angle = NULL` gives one smooth normal per point; a number of degrees in `[0, 180]` duplicates points at creases so every point carries exactly one normal, appending the copies after the original points while cells keep their numbering. Returns a list of `mesh`, `quality`, `num_isolated`, `num_undefined`, `num_degenerate`, `num_split_points` and `num_added_points`. Never reorients: check `quality$inconsistent_pairs`. See [normals](/normals).
- `mio_check_quality(mesh, require = "", max_inverted = 0, max_degenerate = 0)` — the [quality gate](/mesh_quality#quality-gate); a list of `passed`, the counts and `summary`.
- `mio_check_conformity(mesh, tolerance = 1e-9, attach_flags = TRUE)` — the hanging nodes, T-junctions, partly overlapping and unwelded facets of a mesh, `conforming` and the `interface_mode` that suits `mio_find_interface()`; `warnings` is a character vector. See [conformity](check_conformity.md).
- `mio_check_tetrahedra(mesh, zero_volume_factor = NULL)` — the `tetra` and `tetra10` cells that are inverted or degenerate (a volume within `zero_volume_factor`, default `1e-6`, times the longest edge cubed) and the pairs that overlap across a shared face; returns `num_tetrahedra`, `num_inverted`, `num_degenerate`, `num_overlaps`, `min_volume`, `max_volume`, `valid` and `warnings` (a character vector), and leaves the mesh unchanged. See [check_tetrahedra](check_tetrahedra.md).
- [`mio_split_non_manifold`](./split_non_manifold.md), [`mio_fill_holes`](./fill_holes.md), [`mio_fix_cell_orientation`](./fix_cell_orientation.md), [`mio_stitch`](./stitch.md), [`mio_remove_degenerate_faces`](./remove_degenerate_faces.md), [`mio_resolve_self_intersections`](./resolve_self_intersections.md), [`mio_wrap`](./wrap.md), [`mio_repair_ladder`](./repair.md#the-repair-ladder): the repair operations. Each takes the mesh and the options of its page by name and returns a list of `mesh` and `report_json`, the report as JSON text with 0-based ids.
- `mio_diagnose(mesh, tolerance = 1e-9, relative = TRUE, check_intersections = TRUE, quality = TRUE, needle_ratio = 0.01, cap_angle = 177, max_listed = 100)` — [everything that is wrong with a mesh](diagnose.md): a list of the `verdict` (`"clean"`, `"repairable"` or `"defective"`) and `report_json`, the report as JSON text with 0-based ids.
- `mio_feature_edges(mesh, feature_angle = 30, feature = TRUE, boundary = TRUE, non_manifold = TRUE, inconsistent = TRUE, region = "")` — the sharp, open, non-manifold and inconsistently wound edges as a `line` mesh; returns a list of `mesh` and the per-category counts. See [feature edges](/feature_edges).
- `mio_tessellate(mesh, levels = 2, curved = TRUE, fields = TRUE, record_stencil = FALSE)` — isoparametric tessellation of `triangle6`/`quad8`/`quad9`/`tetra10`/`hexahedron27` cells into triangles and tetrahedra: a list of `mesh` (with `tessellate:source_point`, `tessellate:source_cell`, `tessellate:sub_index` and, with `record_stencil`, `tessellate:stencil`/`tessellate:weights`) and the counts `num_source_points`, `num_source_cells`, `num_curved_source_cells`, `num_pass_through_source_cells`, `num_points`, `num_cells`, `num_boundary_facets`, `num_interior_facets` and `num_facets_with_bad_count`; see [tessellation](/tessellation).
- `mio_optimize_volume(mesh, ..., objective = "worst", max_ring_size = 7L, insert_vertices = FALSE, reconnect = FALSE, improve_below = 20)` — since ABI 37 the least dihedral angle never drops by default (`objective = "energy"` is the former ODT energy); the list adds `num_edge_removals`, `num_multi_face_removals`, `num_worst_smoothed`, `min_dihedral_before` and `min_dihedral_after`. See [optimize_volume](/optimize_volume).
- `mio_adapt_surface(mesh, hmin = 0, hmax = 0, hgrad = 1.3, hausd = 0, hausd_relative = FALSE, size_array = NULL, sizing = "geometry", min_angle = 30, feature_angle = 30, corner_angle = 30, max_normal_deviation = 30, preserve_boundary = FALSE, preserve_features = TRUE, max_iterations = 10L, collapse = TRUE, split = TRUE, swap = TRUE, smooth = TRUE, avoid_intersections = FALSE)` — a surface remeshed to a graded size field within `hausd` of it ([adapt_surface](adapt_surface.md)); the list holds `mesh` and every counter of the report.
- `mio_adapt_volume(mesh, hmin = 0, hmax = 0, hgrad = 1.3, hausd = 0, hausd_relative = FALSE, size_array = NULL, preserve_boundary = FALSE, preserve_features = TRUE, quality_metric = "min_dihedral", quality_min = -1, max_iterations = 10L, collapse = TRUE, split = TRUE, swap = TRUE, smooth = TRUE, boundary_sizing = "input", insert_vertices = FALSE, reconnect = FALSE, improve_below = 20)` — size-field tetrahedral remeshing ([adapt_volume](adapt_volume.md)); the list holds `mesh` and every counter of the report. `mio_octree_mesh` has no `post_adapt`: call `mio_adapt_volume` on its mesh, which is the same operation.
- `mio_select(mesh, name, kind = "cell", box = NULL, plane = NULL, sphere = NULL, where_array = "", where_op = "<", where_value = 0, quality_metric = "", quality_op = "<", quality_value = 0, component = NULL, seed = NULL, feature_angle = 30, normal_tolerance = 0, mode = "all", boundary_only = TRUE, tag = -1)` — one named point, cell or side region chosen by geometry, data, quality, component (1-based) or a grown patch; returns `mesh`, `num_candidates`, `num_selected`, `num_grown` and `num_components`. See [select](/select).
- `mio_segment(mesh, feature_angle = 30, normal_tolerance = 0, curvature_tolerance = 0, min_patch_cells = 1, region = "", prefix = "patch", method = "angle", tolerance = 1e-3)` — smooth patches bounded by the feature edges (or, with `method = "primitive"`, one per plane, cylinder, cone, sphere or torus): a list of `mesh` (with `segment:patch`, `segment:adjacency` and one cell region per patch), `num_patches`, `num_merged`, `num_feature_edges` and `num_boundary_edges`; see [segment](/segment).
- `mio_fit_primitives(mesh, patch_data = "segment:patch", tolerance = 1e-3, relative = TRUE, min_inlier_fraction = 0.9, types = c("plane", "sphere", "cylinder", "cone", "torus"), max_iterations = 50, region = "", seeds = NULL, feature_angle = 30, rim_angle = 15, output_region = "fit:feature", used_points = "auto", criterion = "least_squares")` — a primitive fitted to each patch: a list of `mesh` (with `fit:*` cell data and `fit:patch_*` field data), the per-type counts, `num_feature_cells` and `warnings`; `region`, `seeds` (an `n x 3` matrix) and `used_points` fit one feature robustly (roadmap 7.1.1, 7.1.2); see [fit primitives](/fit_primitives).
- `mio_refine_patches(mesh, tolerance = 1e-3, relative = TRUE, normal_weight = 1, epsilon = 1e-3, feature_angle = 30, max_iterations = 10L, min_patch_cells = 3L, ransac_seed = NULL, types = NULL, allow_split = TRUE, allow_merge = TRUE, prefix = "patch")` (v17.11.0) — refines the `segment:patch` labels by variational shape approximation, moving boundaries, splitting a freeform patch where seeded RANSAC finds a primitive inside it and merging neighbours one primitive explains: a list of `mesh` (with the patches, regions and `fit:*` data rewritten plus `refine:*` field data), `num_patches`, `num_iterations`, `num_splits`, `num_merges`, `num_absorbed`, `num_primitive`, `num_freeform`, `num_facets`, the absolute `tolerance`, `explained_area_fraction`, `initial_explained_area_fraction`, `hausdorff_max`, `hausdorff_rms`, `initial_energy`, `energy` and `stop` (`"unchanged"`, `"small_gain"`, `"iteration_cap"` or `"energy_rose"`). `types = NULL` allows every primitive. `ransac_seed = NULL` takes the default seed (the bytes of "meshio++", above 2^53); since R numbers are doubles, a seed given as a number is a whole number in `[0, 2^64)` taken exactly only below 2^53. See [refine patches](/refine_patches).
- `mio_iga_refine(info, subdivisions = 1, elevate = 0, sample_subdivisions = 0, trim_samples = 16, edges = TRUE, trim = TRUE)`, `mio_iga_sample(info, sample_subdivisions = 0, …)` and `mio_iga_evaluate(info, patch, params, derivatives = 0, trim_samples = 16)` act on the NURBS model of a `mio_read_with_info()` handle (MFEM NURBS, CAD JSON, STEP, IGES): the first two return `list(mesh, info)` (the sampled mesh and the model, for `mio_write_with_info()`), the last `list(points, fields, derivatives, normals, inside)` with `params` a `(d, N)` matrix and `patch` 1-based. See [isogeometric layer](/iga). `mio_iga_bezier_extract(info, patch = 1)` returns one patch (1-based) of a NURBS model as a mesh of VTK Bezier cells. `mio_iga_remove_knots(info, direction = 1, knots = numeric(), tolerance = 0, patch = 1, sample_subdivisions = 0)` removes knots from one patch within a tolerance and returns `list(mesh, info, report)`, the report holding `knots`, `requested`, `removed` and `num_removed`. `mio_iga_closest_point(info, points, patch = 1)` returns `list(params, points, distances)` for the columns of the `(space_dim, N)` matrix `points`.
- `mio_mesh_cad_surface(info, target_size, max_chordal_deviation = 0, min_points_per_edge = 0, tolerance = 0, record_face_ids = TRUE, edges = TRUE, match_unreferenced_trims = TRUE, strict = FALSE, max_points = 50000000, min_angle = 0, smooth_iterations = 0, smooth_method = c("laplacian", "odt"), order = 1, grading = 0, curvature_deviation = 0, cells_across_gaps = 0, pole_rings = 0, face_sizes = NULL, edge_sizes = NULL, background = NULL, background_array = "size", metric = c("mean", "varying"), virtual_edges = FALSE, reparam_condition_number = 0, model_tolerances = TRUE, virtual_faces = TRUE, lop_corners = FALSE, metric_background = NULL, metric_array = "", metric_error = 0, untangle = FALSE, quads = c("none", "dominant", "all"))` triangulates the faces of a `cad_json`, `step` or `iges` handle into one conforming surface mesh and returns a list with `mesh`, the counts, the extreme angles and edge lengths, `max_edge_gap`, `face_status` and `face_reason` (one entry per face) and `warnings`. `min_angle` refines to a smallest angle on the surface and `smooth_iterations` smooths; the list adds `num_refinement_points`, `num_faces_below_bound`, `num_smoothed`, `min_input_angle_deg`, `angle_histogram` (18 ten-degree bins) and `corners`, a data frame of the corners under 60 degrees and poles (1-based `face` and `point`). `order` 2 or 3 (v17.16.0) writes curved `triangle6` or `triangle10` elements whose nodes lie on the geometry, and `num_curved_straightened` counts those kept straight-sided. `curvature_deviation` and `cells_across_gaps` (v17.18.0) size the mesh by the model's curvature and gaps, `grading` bounds the size's growth and `pole_rings` grades the poles. `face_sizes` and `edge_sizes` (v17.19.0; a named vector or a two-column matrix of 1-based indices and sizes) and a `background` mesh with its point data `background_array` give sizes that join the same field, `metric = "varying"` meshes each face in its surface's own metric and `virtual_edges` skips slivers of edges; the list adds `face_size_limits` (per face, the 1-based edges holding it finer than its given size) and `virtual_edges` (each chain's 1-based edges). `reparam_condition_number` (v17.20.0) meshes a face whose parameters stretch more than that in a flattening of its coarse mesh, `virtual_faces` meshes a sliver face with its tangent neighbour, `model_tolerances` accepts the gaps the model declares (both on by default since v19.0.0) and `lop_corners` lops acute corners ([Pav and Walkington 2005](./references.md#pav-and-walkington-2005)) in place of concentric shells; a `metric_background` mesh whose 9-component point data `metric_array` is a field's Hessian (or whose 1-component one is the field itself, its Hessian then taken), with the target interpolation error `metric_error`, sizes the triangles by an anisotropic metric at any order (roadmap 6.10.2; `min_metric_angle` is the least corner angle in the metric, 0 without one); `untangle` (order 2 or 3) untangles folded curved elements on the faces' own nodes, quads' included (6.6.3) and `quads` recombines the triangles into quads (6.8; `order` 2 or 3 writes curved `quad9` or `quad16` cells, and `"all"` takes no `virtual_edges`), paired by `quad_pairs` (`"matching"`, the default maximum-weight matching, or `"greedy"`, 6.8.1), counted in `num_untangled`, `num_quads`, `num_leftover_triangles`, `min_quad_scaled_jacobian` and `min_metric_angle`; the list adds the data frames `reparametrised` (`face`, `condition_number`, `condition_number_disc`, `method`, `reason`), `merged_faces` (`sliver`, `host`, `width`, `merged`, `reason`) , `tolerance_uses` (`edge`, `declared`, `gap`, `where`) and `lopped_corners` (`face`, `point`, `angle_deg`, `lfs0`, `lop_radius`, `turning_deg`, `stated_bound_deg`, `num_forced`, `min_forced_deg`, `within_two_radii`, `guaranteed`, `reason`), every index 1-based. See [mesh generation from CAD](/mesh_cad).
- `mio_fit_cad(mesh, step_path = "", tolerance = 0, exact_edges = TRUE, types = c("plane", "sphere", "cylinder", "cone", "torus"), mesh_deflection = 0, max_demotion_rounds = 8, freeform = TRUE, freeform_degree = 3, freeform_max_control = 64, freeform_split = TRUE, fillets = TRUE, threads = TRUE, merge_faces = TRUE, backend = "auto", refine_segmentation = FALSE, max_refine_iterations = 10L, refine_epsilon = 1e-3, normal_weight = 1, allow_merge = TRUE, allow_split = TRUE, ransac_seed = NULL, refine_tolerance = 1e-3, relative_tolerance = TRUE, freeform_general = FALSE, freeform_tolerance = 0, freeform_smoothing = 1e-12, max_freeform_poles = 40L, max_freeform_iterations = 30L, max_freeform_splits = 2L, sew_tolerance = 0, extend_surfaces = FALSE, snap_junctions = FALSE, face_deviation = FALSE, freeform_mode = "legacy", freeform_parameterization = "auto", extraordinary_vertex = "g1x", local_refine = "knots", freeform_g1_tolerance_deg = 1, freeform_max_control_points = 400L, layout_target_patch_size = 0.1, layout_max_valence_deviation = 2L, resegment_rounds = 2L, layout_snap_to_features = TRUE, validate_by_surface_sampling = TRUE, constrain_primitives = FALSE, validation_report = FALSE, validation_acceptance = FALSE, freeform_fit_schedule = "legacy", freeform_objective = "default", kinematic_surfaces = FALSE, freeform_g1_solve = "sweeps")` — the fitted patches as a CAD solid with analytic faces (and, for the patches no primitive explains, rolling-ball fillet and blend faces with `fillets`, helical thread faces with `threads` and, with `freeform`, B-spline faces, a patch folding over every flattening split into pieces with `freeform_split`), written as STEP to `step_path` when given: a list of `mesh` (the solid re-meshed, with `fit_cad:*` cell data), `valid`, the volumes and their ratio, `max_deviation`, the faces by type (`num_bspline`, `num_fillet` and `num_helical` among them, and of those `num_variable_fillet`, `num_blend` and `num_rounded_thread`), `num_vertex_blend` and `num_chamfer` (v17.2.0) and, of the fillets and threads, `num_conic_blend`, `num_tapered_thread` and `num_variable_pitch_thread`, `num_split_patches`, `num_demoted`, the edge counts and `backend`. `backend = "occt"` needs a library built with OpenCASCADE, which `mio_has_occt()` reports, and fails naming `-DMESHIOPLUSPLUS_WITH_OCCT=ON` otherwise; `"native"` writes the fitted primitives as analytic STEP faces with no CAD kernel; `"auto"` picks OpenCASCADE when present. Since v17.11.0, `refine_segmentation = TRUE` first refines the patches as `mio_refine_patches()` does (through `mio_fit_cad2`), with `refine_tolerance` (relative while `relative_tolerance`), `normal_weight`, `refine_epsilon`, `max_refine_iterations`, `allow_split`, `allow_merge` and `ransac_seed` (`NULL` the default seed, a number exact below 2^53); the list adds `refined`, `refinement_kept` (whether the solid was built from the refined patches), `refine_iterations`, `num_refine_splits`, `num_refine_merges`, `initial_explained_area_fraction` and `explained_area_fraction`, zero when the refinement did not run. `freeform_general = TRUE` tries a patch the plane and cylinder freeform fit leaves unexplained as a general B-spline face (`freeform_tolerance`, `freeform_smoothing`, `max_freeform_poles`, `max_freeform_iterations`, `max_freeform_splits`), and, OpenCASCADE only, `sew_tolerance` (0: the tolerance) sets the sewing tolerance, `extend_surfaces` extends freeform surfaces past their patches, `snap_junctions` places the corners where analytic faces meet by least squares and `face_deviation` measures each face against the skin (the `fit_cad:face_hausdorff` / `fit_cad:face_rms` field data); the list always adds `closed`, `num_freeform_general`, `num_freeform_refinements`, `avg_freeform_poles`, `num_extended_edges`, `num_snapped_junctions`, `hausdorff_max` and `hausdorff_rms` (`NaN` when not measured). Since v17.12.0 the [freeform modes](/fit_cad#freeform-modes) go through `mio_fit_cad3`: `freeform_mode` (`"legacy"`, `"adaptive"`, `"network"` or `"auto"`), `freeform_parameterization` (`"auto"`, `"projection"`, `"lscm"`, `"harmonic"`), `extraordinary_vertex` (`"g0"`, `"g1"`, `"g1x"`, `"g1xx"`) and `local_refine` (`"knots"`, `"thb"`) as strings, with the layout and budget arguments above; the list always adds `brep_checked`, `freeform_mode`, `facet_area_fraction` (the share of the area left on facet faces), `num_freeform_adaptive`, `num_network_patches`, `num_network_edges`, `num_extraordinary_vertices`, `num_resegmented`, `num_escalations`, `max_g1_angle_deg`, `max_freeform_distance`, `rms_freeform_distance` and `num_face_records`, and outside `"legacy"` the mesh carries the face records as `fit_cad:face_table` field data (one row per patch tried as a surface). `constrain_primitives` fits related primitives together on either backend ([constrained primitives](/fit_cad#constrained-primitives)), counted by `num_constrained_primitives` and `num_constraint_groups`; `validation_report` and `validation_acceptance` (off) are the [validation report](/fit_cad#validation-report) (unreleased), whose measures the result carries as `validation_reported`, `cad_to_mesh_max`, `cad_to_mesh_p95`, `cad_to_mesh_p99`, `mesh_to_cad_max`, `mesh_to_cad_p95`, `mesh_to_cad_p99`, `normal_deviation_max_deg`, `normal_deviation_p95_deg`, `step_round_trip_checked`, `step_round_trip_valid`, `step_round_trip_volume_ratio` and `total_freeform_control_points` (NaN and false unmeasured); `freeform_fit_schedule` (`"legacy"`, `"continuation"`) and `freeform_objective` (`"default"`, `"pdm"`, `"tdm"`, `"sdm"`) are [the fit's schedule and objective](/fit_cad#the-fit-s-schedule-and-objective); `kinematic_surfaces` first tries a patch no primitive explains as a [kinematic surface](/fit_cad#kinematic-surfaces) (unreleased), counted in `num_extrusion`, `num_revolution` and `num_kinematic_helical`; `freeform_g1_solve` (`"sweeps"`, `"coupled"`) is the [coupled G1 solve](/fit_cad#the-coupled-g1-solve), with `max_g1_angle_away_deg`, `max_g1_angle_at_ev_deg` and `num_coupled_regions`. See [fit CAD](/fit_cad).
- `mio_load_plugins(paths)` loads [provider plugins](cpp_api.md#providers-and-plugins), the OpenCASCADE, Netgen and MMG backends as shared libraries, from `:`-separated libraries and directories (`;` on Windows) and returns how many registered; probe with `mio_has_occt()`, `mio_has_netgen()` and `mio_has_mmg()`. Not on Windows.
- `mio_region_adjacency(mesh, regions = NULL)` — conforming shared facets between Cell regions; when fewer than two are selected or present, multiple cell blocks are used as groups. See [region adjacency](/region_adjacency).
- `mio_hausdorff_distance(a, b, face_samples = 0, region_a = "", region_b = "")` — a list of `distance`, the one-sided maxima with means and RMS, the sample counts and the worst points. See [Hausdorff distance](/hausdorff).
- `mio_mass_properties(mesh, density = 1, density_array = "", region = "", thickness = 0, about = c("centroid", "origin"))` — a list of `kind`, `total`, `regions` (one list per named cell region) and `warnings`; each entry holds `name`, `num_cells`, `measure`, `mass`, `centre`, `inertia` (`xx yy zz xy yz zx`), `principal_moments`, `principal_axes` (a 3 x 3 matrix, one axis per column) and `gyration_radii`. See [Mass properties](/mass_properties).
- `mio_cast_rays(mesh, origins, directions, max_distance = 0, region = "")` — a list of `hit`, `distance`, `point` and `normal` (3 x n), `cell` (1-based, 0 on a miss) and `num_hits` for the 3 x n matrix `origins` (`directions`: 3 x n, or three numbers for every ray); `mio_locate_points(mesh, points, tolerance = 1e-12)` — a list of `cell`, `nodes` (4 x n, 1-based, 0 for none), `barycentric` (4 x n) and `num_located`. See [Ray casting and point location](/ray_queries).
- `mio_filter_points(mesh, statistical_k = 0, std_ratio = 1, radius = 0, min_neighbors = 4, voxel_size = 0, min_distance = 0)` — a list of `mesh` (the point cloud), `point_map` (1-based), `num_removed` (named `statistical`, `radius`, `voxel`, `poisson`) and `warnings`. See [Point-cloud conditioning](/filter_points).
- `mio_edit_regions(mesh, op, inputs, output = "", kind = NULL, dim = NULL, tag = NULL, keep_inputs = TRUE)` and `mio_remove_region(mesh, index)` (1-based). See [editing regions](/regions#editing-regions).
- `mio_match_periodic_nodes(mesh, slave, master, matrix = NULL, translate = NULL, atol = 1e-8, require_complete = TRUE)` — a list of 1-based `slave` / `master` ids, `unmatched`, `num_fixed` and `max_residual`; `matrix` is an R 4x4 (`M %*% c(p, 1)`). See [periodic node pairs](/periodic).
- `mio_geodesic_distance(mesh, sources = integer(0), source_region = NULL, time_factor = 1, tolerance = 1e-10, max_iterations = 0, intrinsic_delaunay = FALSE)` — a list of `mesh` (with `geodesic:distance` point data), `num_sources`, `num_unreached`, `max_distance`, `time_step` and `converged`; 1-based sources. See [geodesic distance](/geodesic).
- `mio_parameterize(mesh, padding = 0.02, max_depth = 8, max_stretch = 2, method = "lscm", slim_iterations = 20, pack_method = "shelf")` — a list of `mesh` (with `uv` point data, split at the seams), `num_charts`, `num_flipped`, `stretch`, `packing_efficiency`, `num_seam_points` and `distortion`; `method = "slim"` stretches less, `pack_method = "skyline"` fills the square better. See [parameterize](/parameterize).
- `mio_deform_arap(mesh, handle_points = integer(0), handle_positions = matrix(0, 0, 3), handle_array = NULL, fixed_region = NULL, fixed_points = integer(0), max_iterations = 25, tolerance = 1e-5, spokes_and_rims = TRUE)` — move some points (1-based) and let the rest follow rigidly: a list of `mesh` and the report. See [ARAP deformation](/deform_arap).
- `mio_deform_cage(mesh, cage, cage_deformed, coordinates = "mean_value")` — carry a mesh along from a closed cage to its deformed twin (`"mean_value"` or `"green"`): a list of `mesh` and the report. See [cage deformation](/deform_cage).
- `mio_intrinsic_delaunay(mesh, max_flips = 0)` — a list of `laplacian` and `mass` (as `mio_mesh_operator` returns them), the flip and edge counts, the least weights and `converged`; `mio_mesh_operator`, `mio_geodesic_distance` and `mio_laplacian_eigenmodes` take `intrinsic_delaunay = TRUE`. See [intrinsic Delaunay](/intrinsic_delaunay).
- `mio_laplacian_eigenmodes(mesh, num_modes = 10, tolerance = 1e-8, max_iterations = 0, intrinsic_delaunay = FALSE)` — a list of `mesh` (with `laplacian:modes` point data and `laplacian:eigenvalues` field data), `iterations`, `max_residual` and `converged`. See [eigenmodes](/eigenmodes).
- `mio_morph(mesh, array, fix_boundary = TRUE, constrained_array = NULL, stiffening = 1, steps = 1, allow_inverted = FALSE)` — a list of `mesh` (moved), `num_constrained`, `num_free`, `num_inverted`, `max_displacement` and `converged`: boundary-driven morphing by harmonic extension. See [morphing](/morph).
- `mio_untangle(mesh, fix_boundary = TRUE, rings = 2, smooth = FALSE, max_sweeps = 100)` — a list of `mesh`, `num_inverted_before`, `num_inverted_after`, `min_quality_before`, `min_quality_after` and `sweeps`: repair inverted tetrahedra and hexahedra. See [untangling](/untangle).
- `mio_prepare_metric(mesh, arrays, output = "metric", target_vertices = 0, norm = 2, hmin = 0, hmax = 0, gradation = 0)` — a list of `mesh`, `complexity_before`, `complexity_after` and `num_graded`: intersect, normalise, clamp and grade metric fields. See [metric toolbox](/metric).
- `mio_convert_coordinates(mesh, system = "cylindrical", axis = c(0, 0, 1), origin = c(0, 0, 0), reference = c(1, 0, 0), arrays = character(0), inverse = FALSE, record_coordinates = TRUE)` — a list of `mesh` (with `coords:<system>` point data and the named arrays in local components), `num_arrays` and `num_singular`. See [coordinates](/coordinates).
- `mio_convex_hull(mesh, dimension = 0)` `mio_delaunay_2d(mesh, max_size = 0, min_angle = 0, alpha = 0, constraints = FALSE, max_points = 1e6)` and `mio_delaunay_3d(mesh, alpha = 0)` — lists of `mesh` and the counts (`dimension`, `num_vertices`, `num_facets`, `area`, `volume`, `perimeter`; `num_triangles`, `num_duplicates`, `num_boundary`): the convex hull of the points (extreme points with `hull:point_id`, 0-based) and their Delaunay triangulation in `x, y`. See [hull](/hull).
- `mio_estimate_normals(mesh, k = 16, orientation = "consistent", viewpoint = c(0, 0, 0), record_variation = FALSE)` — a list of `mesh` (with `normals` point data from local plane fits), `num_degenerate` and `num_components`. See [point-cloud normals](/point_normals).
- `mio_reconstruct_surface(mesh, normals = "normals", k = 8, cell_size = 0, resolution = 0, max_distance = 0, estimate_normals = TRUE, normals_k = 16, max_cells = 2e7, method = "tangent_plane", depth = 8, point_weight = 4, samples_per_node = 1.5, radii = NULL)` — a list of `mesh` (a triangle surface through the oriented point cloud), `num_samples`, `spacing`, `cell_size`, `max_distance`, `num_lattice_points`, `num_undefined`, `num_triangles`, `num_components`, `estimated_normals`, `depth`, `num_leaves`, `iso_value`, `num_unused` and `largest_radius`; `method = "screened_poisson"` closes the surface, `"ball_pivoting"` joins the samples themselves. See [surface reconstruction](/reconstruct_surface).
- `mio_register_rigid(source, target, method = "point_to_point", max_iterations = 50, tolerance = 1e-10, max_distance = 0, initial = NULL, symmetric_check = FALSE, source_region = "", target_region = "", adaptive_trim = 0)` — a list of `matrix` (4 × 4), `initial_rms`, `rms`, `iterations`, `num_pairs`, `converged`, `num_rejected`, `chosen_candidate`, `candidate_rms` and `warnings`: rigid registration by iterative closest points; `initial = "auto"` the global start. See [rigid registration](/registration).
- `mio_register_landmarks(source, target, weights = NULL)` — `matrix`, `residuals` and `rms` from picked `n x 3` points; `mio_find_symmetry_plane(mesh, seed = NULL, tolerance = 0, min_share = 0.9, max_samples = 4000)` — `origin`, `normal`, `rms`, `share`, `tolerance`, `chosen_candidate`; `mio_auto_align(mesh, angle_tolerance = 10, subdivisions = 3, region = "", rotate_vector_data = FALSE)` — `mesh`, `matrix`, `mode`, `primary`, `secondary`, `share`, `face_share`, `axis_share`, `opening_area`. See [alignment](/registration#a-global-start).
- `mio_adjacency(mesh, kind = "node")` — a list of **1-based** `indptr` and `indices`, the node (`"node"`), FEM-sparsity (`"clique"`) or facet-sharing cell (`"cell"`) graph in CSR form; `mio_write_graph(mesh, path, kind = "node", format = NULL)` writes it as a METIS `.graph` or Scotch `.grf` file and returns `num_vertices`, `num_edges` and `max_degree`. See [adjacency graphs](/adjacency).
- `mio_multiscale_graph(mesh, num_levels = 3, coarsening = "bistride", kind = NULL, ratio = 0.25, edge_features = TRUE, world_radius = 0)` — the mesh's graph and its coarsenings: a list of `levels`, the finest first, `world_edge_index` and `world_edge_features`. Each level is a list of `points` (`d` by `n`), `edge_index` (`e` by 2, **1-based**), `edge_features` (`d + 1` by `e`), `ids`, `indptr`, `indices` and `weights`, `NULL` where absent; see [multiscale graphs](./proximity_graphs.md#a-mesh-s-whole-hierarchy-multiscale-graph).

## Math on meshes

The operations of [metric from an error](/error_metric), [vortex criteria](/vortex_criteria), [vector field topology](/vector_field_topology), [exterior calculus](/dec_operators), [mortar interfaces](/mortar_interface) and [modal decomposition](/modal_decomposition); each page has the options, the report and the arrays written. `estimate_error` takes the method `spr` ([patch recovery](/error#patch-recovery-spr)).

- `mio_error_metric(mesh, array, target_vertices, norm = 2, hmin = 0, hmax = 0, gradation = 0, output = "metric", overwrite = FALSE)` — size a mesh from a field's recovered Hessian: a list of `mesh` and the report.
- `mio_vortex_criteria(mesh, velocity, criteria = character(0), method = "green-gauss", location = "cell", viscosity = 1, wall_regions = character(0), wall_facets = FALSE, overwrite = FALSE)` — vortex criteria and wall shear stress: a list of `mesh` and the report.
- `mio_vector_field_topology(mesh, array, tolerance = 1e-10, max_iterations = 50, merge_tolerance = 1e-06, center_tolerance = 0.01, offset = 0.001, max_length = 2, max_steps = 0, separatrices = TRUE)` — critical points and separatrices of a vector field: a list of `mesh` and the report.
- `mio_helmholtz_hodge(mesh, array, location = "point", star = "cotan", tolerance = 1e-13, overwrite = FALSE)` — helmholtz-Hodge decomposition: a list of `mesh` and the report.
- `mio_sequence_pod(seq, field, location = "point", num_modes = 10, method = "auto", oversampling = 10, power_iterations = 1, seed = 0, max_snapshots = 64, subtract_mean = TRUE, mass_weighted = TRUE)` — proper orthogonal decomposition of a sequence: a list of `mesh` and the report.
- `mio_sequence_dmd(seq, field, location = "point", rank = 0, tolerance = 1e-10, delays = 1, sparsity = 0, time_step = 0, method = "auto", oversampling = 10, power_iterations = 1, seed = 0, max_snapshots = 64, max_directions = 64, subtract_mean = FALSE, mass_weighted = TRUE)` — dynamic mode decomposition of a sequence: a list of `mesh` and the report.
- `mio_mortar_interface(slave, master, slave_region = "", master_region = "", basis = "dual", max_gap = 0, normal_angle = 45, order = 0, return_quadrature = FALSE)` — mortar matrices between two non-matching surfaces: a list of `p`, `d`, `m`, `quadrature` and the report.
- `mio_dec_operators(mesh, star = "cotan", positive = FALSE)` — a list of `dim`, `edges` and `faces` (one row each, **1-based**), `d0`, `d1`, `d2` as `mio_mesh_operator` returns its matrices, `star0` to `star3`, `num_clamped` and `num_degenerate`.

## Curved cells, sweeps and clean-up

The operations of [curved cells](/untangle_curved), [sweeps along a rail and lofts](/sweep_path), [swept hexahedra](/sweep_hex), [quad clean-up](/clean_quads) and [pillowing](/pillow_hex); each page has the options, the report and the arrays written.

- `mio_check_curved_jacobian(mesh, attach = TRUE, tighten = FALSE, max_parts = 4096)` — prove that curved cells are valid everywhere: a list of `mesh` and the report.
- `mio_untangle_curved(mesh, fix_boundary = TRUE, frozen = NULL, move_corners = TRUE, target = 0.1, max_iterations = 100, rings = 1)` — untangle curved cells until they are proved valid: a list of `mesh` and the report.
- `mio_sweep_path(mesh, rail, smooth_rail = FALSE, subdivisions = 0, scale_start = 1, scale_end = 1, twist = 0, closed = FALSE, cap_ends = TRUE, up = c(0, 0, 0), in_place = FALSE, allow_folded = FALSE, record_layers = FALSE, max_cells = 20000000)` — sweep a surface or a curve along a curved rail: a list of `mesh` and the report.
- `mio_loft(sections, subdivisions_per_span = 4, interpolation = "catmull-rom", closed = FALSE, cap_ends = TRUE, allow_folded = FALSE, record_layers = FALSE, max_cells = 20000000)` — join matching sections into a volume: a list of `mesh` and the report.
- `mio_sweep_hex(mesh, source = "source", target = "target", wall = "", copy_target = FALSE, untangle = TRUE, record_layers = FALSE, max_cells = 20000000)` — fill a sweepable solid with hexahedra and wedges: a list of `mesh` and the report.
- `mio_clean_quads(mesh, doublets = TRUE, flat_corners = TRUE, valence = TRUE, feature_angle = 30, flat_corner_angle = 165, min_quality = 0.2, max_iterations = 20)` — mend the connectivity of a quad surface: a list of `mesh` and the report.
- `mio_pillow_hex(mesh, region = "", thickness = 0.3, iterations = 3, rings = 4, hold_interfaces = TRUE, record_layer = FALSE)` — insert a sheet of hexahedra under a skin: a list of `mesh` and the report.

A rail is a mesh of lines or a `3 x n` matrix, one column per point, `sections` a list of meshes, and `frozen` one entry per point.

## 3D Tiles

`tile` writes a surface, or a volume's skin, as an [OGC 3D Tiles](/tile) directory: a level-of-detail pyramid that viewers stream. It returns a report, not a mesh.

- `mio_tile(mesh, directory, max_triangles = 65536, max_depth = 20, feature_angle = 30, scale = 1, up_axis = "z", fields = TRUE, normals = TRUE, arrays = character(0), overwrite = FALSE, compression = "none")` — a list of the report and `warnings`.

## v10.9.0 additions

- `mio_hessian(mesh, array, method = "green-gauss", location = "cell", output = "", overwrite = FALSE)` — the Hessian (second derivative) of a **scalar point-data** field, `mio_gradient()`'s companion one order further. A composition of TWO `mio_gradient()` calls, not a new numerical kernel: the field is differentiated once (point location), then that `(n, 3)` gradient is differentiated again with the default `"gradient"` operator, producing `(n, 9)` — the flattened row-major 3x3 Hessian, `H[i,j]` at index `i*3+j`. `method` is forwarded to BOTH internal passes. Returns a list of `mesh`, `num_skipped` and `num_fallback`. See [`doc/hessian.md`](hessian.md).

A field that is at most LINEAR has an exactly zero Hessian everywhere — the one mesh-shape-independent guarantee. For a genuinely quadratic field the composition is exact on a structured/symmetric mesh away from its own boundary and a good, standard, but genuinely approximate curvature estimate on an irregular mesh. Input must have exactly one component — a vector field's Hessian is a separate quantity per component.

A curvature-driven refinement indicator needs no new function: `norm(...)` in `mio_data_calc()` on the 9-component output is exactly its Frobenius norm, ready for `mio_refine()`'s `where` selector.

## v10.8.0 additions

- `mio_data_integrate(mesh, names = NULL)` — cell-measure-weighted total/mean of one or more `cell_data` arrays, `mio_gradient()`'s integration counterpart (`mio_gradient` differentiates a field, this integrates one), returning a list of per-array summaries — each with `name`, `num_components`, `domain` (`num_cells`, `num_skipped`, and a `num_components x 4` `total`/`mean`/`domain_measure`/`num_nan` `components` matrix) and `regions` (a list of the same shape, one per named Cell region present). See [`doc/field_integration.md`](field_integration.md).

Every sum is weighted by `|measure(cell)|`; a cell whose measure is not computable, or a component whose value is non-finite, is excluded from that component's numerator **and** denominator, never given a fallback weight of 1. Regions are not a partition: a cell in two regions contributes fully to both. A `point_data`-only name fails, naming `mio_data_point_to_cell()` as the fix.

## v10.5.0 additions

- `mio_project_to_cad(mesh, info, face_array = "cad:face", edge_array = "cad:edge", max_distance = 0, trim_samples = 16)` — moves a mesh's points back onto the CAD model `info` it was made from, by the `cad:face` and `cad:edge` cell data `mio_mesh_cad_surface()` writes; returns a list of `mesh`, the report's counts (`num_on_curves` the points on edges put onto the edge's own 3-D curve), `max_move` and `outside_trim` (1-based). See [`doc/project_to_cad.md`](project_to_cad.md).
- `mio_boundary_layer(mesh, first_height, num_layers = 3, growth = 1.2, reverse = FALSE, collision_fraction = 0.45, smooth_iterations = 5, max_shrink = 6, collapse = "points", normal_smooth_iterations = 0, front_check = TRUE)` — grows prismatic layers from a triangle and quad surface along its most normal normals, a folding point's layers halved and collapsed (`collapse = "points"`) or its top layer dropped (`"layers"`); returns a list of `mesh` and the report's fields, `num_fewer_layers` and `num_front_crossings` among them. See [`doc/boundary_layer.md`](boundary_layer.md).
- `mio_extrude(mesh, direction = c(0, 0, 1), num_layers = 1, ratio = 1, offsets = numeric(0), record_layers = FALSE, max_cells = 20000000)` and `mio_revolve(mesh, axis = c(0, 1, 0), axis_point = c(0, 0, 0), angle = 360, num_layers = 16, tolerance = 1e-9, record_layers = FALSE, max_cells = 20000000)` — a surface swept into a volume (or a curve into a surface) along a vector or around an axis; the list holds the counts, `full` and `warnings` (a character vector). See [sweeps](extrude.md).
- `mio_mirror(mesh, origin = c(0, 0, 0), normal = c(1, 0, 0), keep_original = FALSE, weld = TRUE, tolerance = 1e-9, reflect_vector_data = FALSE)` — a reflection with every cell right side out. See [mirror](mirror.md).
- `mio_find_intersections(mesh, other = NULL, region = "", region_other = "", segments = TRUE, max_pairs = 0)` — self-intersections of a surface, or where two meet, by exact triangle–triangle tests; `pairs` is an `n x 2` matrix of 1-based global cell ids. See [intersections](find_intersections.md).
- `mio_thickness(mesh, other = NULL, direction = "auto", max_distance = 0, threshold = 0, region = "", region_other = "", method = "ray", cone_angle = 15, cone_rays = 16, two_sided = FALSE, max_normal_deviation = 90)` — wall thickness (inward) or clearance (outward) per facet by a ray along its normal, or by the sphere or cone method (the list adds `method`, `p2` and `p95`); `min_cell` is 1-based. See [thickness](thickness.md).
- `mio_slice(mesh, origin, normal, record_parent_ids = FALSE, chain = FALSE, min_length = 0)` and `mio_sections(mesh, direction, offsets, min_length = 0, record_parent_ids = FALSE)` — the planar cross-section, and with `chain` a surface's section walked into polylines; `mio_sections` merges the chained sections at parallel planes. See [chained sections](slice.md#chained-sections).
- `mio_fit_curves(sections, tolerance = 0, snap_angle = 0, normal = c(0, 0, 0), min_arc_points = 4, min_arc_sweep = 5)` — lines, arcs and circles from chained sections, `pieces` a data frame. See [fit curves](fit_curves.md).
- `mio_silhouette(mesh, normal = c(0, 0, 1), clearance = 0, round_angle = 180, arc_segments = 64, extrude = FALSE, region = NULL, merge_tolerance = 1e-9)` — the outline of a part along a direction, offset or a prism. See [silhouette](silhouette.md).
- `mio_write_step_elements(path, mesh, patches = numeric(0), segments = 64)` — fitted primitives as exact STEP geometry. See [STEP elements](formats/step.md#elements).
- `mio_remove_islands(mesh, connectivity = "edge", min_diagonal = 0.01, min_area = 0, min_cells = 0, relative = TRUE, dry_run = FALSE)`, `mio_flip_normals(mesh, region = NULL)` and `mio_clip(mesh, origin, normal, keep_below = TRUE, cap = TRUE)` — scan editing. See [remove islands](remove_islands.md), [flip normals](flip_normals.md) and [clip](clip.md).
- `mio_profile_solid(sketch, features, step_path = NULL, scan = NULL, provider = "", deflection = 0)` — a profile solid through OpenCASCADE, the features as text. See [profile solids](profile_solid.md).
- `mio_face_support(solid, scan, ...)`, `mio_fit_cad_iterate(scan, step_path = NULL, part_class = "any", ...)` and `mio_constrain_primitives(mesh, force = NULL, forbid = NULL, ...)` (relations as `list(patch_a, patch_b, relation)`) — closing the reverse-engineering loop. See [closing the CAD loop](fit_cad_loop.md) and [constraining primitives](constrain_primitives.md).
- `mio_recognize_holes(skin, solid = NULL, tolerance = 0, angle_tolerance = 1)` — the holes of a fitted skin and the grids and bolt circles they make, as lists; pattern and member indices are 1-based. See [recognising holes](recognize_holes.md)
- `mio_offset_surface(mesh, distance, smooth_iterations = 0)`, `mio_thicken(mesh, thickness, side = "inward", smooth_iterations = 0)` and `mio_hollow(mesh, wall, smooth_iterations = 0)` — offset, thicken and hollow. See [offset](offset_surface.md).
- `mio_measure(mesh, spec)`, `mio_align_datums(mesh, primary, secondary, origin = NULL)` and `mio_measure_element_primitive(mesh, name)` — elements, dimensions and GD&T tolerances, the report as `report_json`. See [measure](measure.md).
- `mio_deviation(scan, reference = NULL, type = NULL, params = NULL, tolerance = 0, bins = 20, range = NULL, max_normal_angle = 90, reference_region = "")` — the signed deviation of every scan point from a reference surface, or with `reference = NULL` from a fitted primitive, and its statistics (`percentiles` named `p1` to `p99`, `histogram_edges`, `histogram_counts`, `share_within`, `suggested_range`, ...); see [deviation](/deviation).
- `mio_deviation_regions(mesh, tolerance, field = "deviation:distance", prefix = "deviation:", min_area = 0)` — the connected excess and missing-material regions beyond a tolerance, as named cell regions; per region `name`, `sign`, `num_cells`, `area`, `extreme`, `mean`, `volume`, `centroid` (n x 3) and `bounds` (n x 6); see [deviation](/deviation#excess-and-missing-material).
- `mio_exaggerate(mesh, field = "deviation:distance", scale = 10, clamp = 0, smooth_fraction = 0.01)` and `mio_colorize(mesh, field, cmap = "viridis", vmin = NULL, vmax = NULL, symmetric = FALSE, steps = 0, nan_color = "#808080", component = NULL)` (1-based `component`); see [deviation](/deviation#exaggerated-maps) and [colorize](/colorize).
- `mio_tetrahedralize(mesh, backend = "auto", max_size = 0, max_volume = 0, grading = 0.3, optimize_steps = 3, max_cells = 5e7, face_array = "cad:face", post_optimize = FALSE, strict_boundary = FALSE, resolve_intersections = FALSE, split_surface = FALSE)` — fills a closed, manifold, consistently oriented triangle surface with tetrahedra, one region per shell: through Netgen its triangles and points kept exactly, through the native octree backend its boundary fitted within `hausdorff_to_surface`; returns a list of `mesh`, `num_tetrahedra`, `num_points`, `num_new_points`, `num_regions`, `num_boundary_triangles`, `boundary_preserved`, `hausdorff_to_surface`, `min_dihedral_deg`, `max_dihedral_deg`, `volume`, `backend`, `num_boundary_points_added`, `boundary_subdivided`, `surface_changed`, `num_intersections_resolved`, `surface_deviation`, `num_flat_tetrahedra` and `num_forced_flat_tetrahedra`. `backend = "auto"` takes Netgen when `mio_has_netgen()` and `"octree"` otherwise; `backend = "netgen"` without it fails naming `MESHIOPLUSPLUS_WITH_NETGEN`. Any other name of `mio_tetrahedralize_backends()` is a named mesher: `"tetgen"` and `"gmsh"` run those installed programs as separate processes, the surface kept (checked). See [`doc/tetrahedralize.md`](tetrahedralize.md).
- `mio_remesh_quads(mesh, target_faces = 0, backend = "auto", sharp = FALSE, boundary = TRUE, adaptive = FALSE, dominant = FALSE, seed = 0L, max_cells = 5e7)` — field-aligned quads through an installed QuadriFlow or Instant Meshes, run as a separate process; returns a list of `mesh`, `num_quads`, `num_triangles`, `num_points`, `min_scaled_jacobian`, `mean_scaled_jacobian`, `hausdorff_to_surface` and `backend`, and `mio_remesh_quads_backends()` lists the remeshers installed. See [`doc/remesh_quads.md`](remesh_quads.md).
- `mio_cut_level_set(mesh, level_sets = character(0), planes = NULL, selection = "", include_uncut = TRUE, backend = "auto", degree = 2L, triangulate = FALSE, record_parent_ids = TRUE)` and `mio_cut_quadrature(mesh, ..., order = 2L)` — the part level sets select and quadrature on it, through CutCells ([level-set cutting](/cut)); `planes` is a list of `c(origin, normal)` or a 6-row matrix; `mio_has_cutcells()` reports the backend, without which both fail naming `MESHIOPLUSPLUS_WITH_CUTCELLS`.
- `mio_adapt(mesh, hsiz = -1, size = "", metric = "", hmin = -1, hmax = -1, hausd = -1, hgrad = -1, angle_detection = 45, frozen = NULL, required = character(0))` remeshes with [MMG](/mmg) and returns a list with the mesh and the report; `frozen` is 1-based; it fails naming `MESHIOPLUSPLUS_WITH_MMG` without the backend (`mio_has_mmg()`, `mio_has_mmg_elas()`). `mio_metric_from_hessian(mesh, hessian, error = 1e-2, hmin = 1e-3, hmax = 1, output = "metric")` makes its metric and needs no MMG. `mio_discretize_levelset(mesh, level_set, isovalue = 0, remove_small_components = -1, materials = NULL, ...)` embeds a level set with MMG (`materials` a matrix with columns `ref`, `split`, `ref_inside`, `ref_outside`), and `mio_mesh_domain(boundary, hsiz = -1, size = "", holes = NULL, ...)` triangulates the domain a line mesh bounds (`holes` a two-column matrix), adding `num_subdomains` and `num_holes`; `mio_move(mesh, displacement, moving, lagrangian = 1, ...)` moves the `moving` regions' boundary by a displacement with MMG's Lagrangian mode (needs `mio_has_mmg_elas()`); all take `mio_adapt`'s MMG arguments.
- `mio_undo_green(coarse, fine)` — green-element undo: restores `fine`'s transitional (closure-only) cells back to their original parent, read verbatim from `coarse` — a **lookup, not a reconstruction**, since `mio_refine()` never renumbers or prunes points, so a green parent's exact connectivity and cell_data are already sitting, byte-for-byte, in `coarse` at the row `fine`'s `refine:parent_id` names. Returns a list of `mesh`, `num_groups_undone` and `num_cells_removed`. See [`doc/undo_green.md`](undo_green.md).
- `mio_merge_partitions(pieces, drop_ghosts = TRUE)` — the pieces of one decomposition merged back into one mesh: each piece's halo dropped (`partition:ghost`, or vtkGhostType's `DUPLICATECELL` bit) and the owned cells merged by `global:node_id`/`global:cell_id` (or the `partition:original_*` ids), with `partition:part` naming each cell's piece. Returns a list of `mesh`, `num_pieces` and `num_ghost_cells`. See [merge partitions](/merge_partitions).

A **two-mesh** operation, like `mio_interpolate()`: `coarse` is the mesh a prior `mio_refine(coarse, ..., record_hierarchy = TRUE, record_levels = TRUE)` call was run on, `fine` is that call's output — both flags are required, `record_hierarchy` alone does not imply `record_levels`. The six reserved `refine:*` arrays are always dropped from the output; only a single-pass (`levels = 1`) hierarchy is supported, a deeper multi-level hierarchy being refused by name. Unlike `mio_subdivide()`/`mio_agglomerate()`, this operation has no winding repair or discrete sign branch anywhere in it — pure array bookkeeping, which on the Python side means a full numpy reference implementation rather than C++-core-only (this binding always calls the installed C library either way).

- `mio_conservative_interpolate(source, target, arrays = NULL, default_value = 0, on_conflict = "error")` — mass-preserving field transfer, `mio_interpolate()`'s sibling: conserves `sum(target value * target measure) == sum(source value * source measure)` over the region the two meshes share, a property `mio_interpolate()`'s pointwise sampling does not have. Both meshes are simplexified first, accepting ragged/polyhedron blocks for free. Unlike `mio_interpolate()`, a `NULL` `arrays` means every source point_data **and** cell_data array. Output arrays are always Float64. Like `mio_undo_green()`, a **two-mesh** operation, and like `mio_subdivide()`/`mio_agglomerate()` this is C++-core only — the 3D clip kernel's discrete branches could disagree with a second implementation near a degenerate overlap, so there is no pure-R fallback either; the installed C library is always called. See [`doc/conservative_interpolate.md`](conservative_interpolate.md).

## v10.4.0 additions

- `mio_agglomerate(mesh, target_group_size = 8)` — polyhedral coarsening, the many-to-one counterpart to `mio_subdivide()`: greedy seed-and-grow over the mesh's shared-face dual, absorbing face-adjacent neighbours by accumulated shared-face area until each group reaches `target_group_size` members, then emitting one polyhedron per group whose faces are exactly its external boundary — conserving volume exactly, since internal faces are simply dropped rather than re-triangulated. Returns a list of `mesh` and `cell_map`. See [`doc/agglomerate.md`](agglomerate.md).

Unlike every other opaque-result operation here, `cell_map` is a **single flat**, not per-block, 1-based vector — an agglomerated cell's output index is a function of which group it joined, not which input block it came from — so there is no `subdivide_cell_maps()`-style per-block helper here, only the same single-array shift `mio_split()`'s node map already uses. Like `mio_subdivide()`, there is **no `point_map`**: points are never pruned or renumbered, so `mio_clean(mesh, remove_orphans = TRUE)` is the documented follow-up for a minimal point set. A non-manifold input (a face shared by three or more cells) raises an R error naming the face rather than guessing.

## v10.3.0 additions

- `mio_subdivide(mesh, record_parent_ids = FALSE)` — polyhedral refinement: one polyhedral child per face of every eligible 3D cell, connected to a new interior point, returning a list of `mesh` and `cell_maps`. Needs no per-type template table — tabulated types (reduced to corners for a quadratic variant) and existing polyhedron blocks are handled uniformly — and is automatically conforming, unlike `mio_refine()`. See [`doc/subdivide.md`](subdivide.md).

Unlike `mio_convert_cells()`, there is **no `point_map`**: subdivide never prunes or renumbers an original point. `cell_maps[[b]]` is 1-based input cell → the index of its **first** child (one per face) in the corresponding output block, the same shape `mio_convert_cells()` already uses for its own one-to-many splits.

## v10.2.0 additions

- `mio_estimate_error(mesh, array, method = "zz", marking = "none", marking_value = 0.0, output = "", marked = "", overwrite = FALSE)` — the Zienkiewicz-Zhu recovery-based error indicator of a **point-data** field, plus optional marking, returning a list of `mesh`, `global_error`, `num_skipped` and `num_marked`. A composition of `mio_gradient` with the point↔cell averaging round trip, not a new kernel. See [`doc/error.md`](error.md).

`error:zz` is always attached; `error:marked` too when `marking` is not `"none"`, so `mio_refine`'s own predicate needs no change to consume it. Cells that cannot be evaluated read `NaN` in `error:zz` and `0` (never `NaN`) in `error:marked`, counted in `num_skipped` and excluded from `global_error`/`num_marked`. The three counters come back as `double`, like every other 64-bit integer in this binding (see [64-bit integers](#bit-integers)).

- `mio_error_size(mesh, target_error, error_array = "error:zz", order = 1, min_size = 0, max_size = 0, output = "size", overwrite = FALSE)` — a per-point size field from that per-cell indicator (roadmap 6.10.2) by the Zienkiewicz-Zhu adaptive procedure: with `N` cells evaluated, a cell of diameter `h` and indicator `eta` asks `h * (target_error / sqrt(N) / eta)^(1 / order)`, clamped to `[min_size, max_size]` (0: no bound), each point the least of its cells' (`NaN` where none is evaluated), written as point data `output`, what `mio_mesh_cad_surface()`'s `background` reads; returns a list of `mesh`, `num_cells`, `num_skipped`, `num_clamped`, `min_size` and `max_size`.

## v9.11.0 additions

- The [settings pipeline](pipeline.md): `mio_pipeline_run_file(settings_path)` and `mio_pipeline_run_json(json_text)` run a whole `settings.json` (read → operation chain → write; PascalCase ops/keys) through the C++ engine, and `mio_pipeline_has_json()` reports the JSON parser, which every library has since v24. The flat ABI carries JSON text only; the structured run report is a recorded follow-up.

## v9.10.0 additions

- `mio_gradient(mesh, array, op = "gradient", method = "green-gauss", location = "cell", output = "", component = -1L, overwrite = FALSE)` — the gradient, divergence or curl of a **point-data** field, returning a list of `mesh`, `num_skipped` and `num_fallback`. See [`doc/gradient.md`](gradient.md).

The two counters come back as `double`, like every other 64-bit integer in this binding (see [64-bit integers](#bit-integers)); they are exact well past any plausible cell count. `component` is negative for **every** component here — deliberately the opposite of `mio_isosurface()`, where negative means the row magnitude.

## v9.1.0 additions

- `mio_read(..., lenient = TRUE)` — see [`doc/selective_read.md`](selective_read.md).
- `mio_read(..., piece = k)` — keep one piece of a partitioned file (VTKHDF partitions or composite blocks, or a [CGNS](/formats/cgns) file's bases, of which the default is the first): `0` is the first, negative counts from the end, `NULL` (the default) merges every piece into one mesh with one cell region per piece; out of range is an error naming the piece count. See [`doc/selective_read.md`](selective_read.md#picking-a-piece).
- `mio_read(..., drop_ghosts = TRUE)` — remove the ghost cells (halo) of a partitioned `.pvtu`, `.pvtp` or `.pvd`: every cell with a `vtkGhostType` bit set, and the points only they used. `FALSE` (the default) keeps them; every other reader ignores it. See [`doc/selective_read.md`](selective_read.md#dropping-ghost-cells). The `mio_read` entry point in `R/meshioplusplus.R` takes the argument; the generated `man/mio_read.Rd` was already behind the roxygen source (no `time_step`/`lenient`); regenerate it with `roxygen2::roxygenise()`.
- XDMF series: `mio_xdmf_series_flush()`, `mio_xdmf_series_finalized()`, and `mio_xdmf_series(..., mode = "append", auto_flush = FALSE)`.

As elsewhere in this binding, remember to release a series *before* its tempdir is removed: a write failure during the implicit finalize in a GC finalizer cannot be reported. 

## Format side channels

Gmsh `mio_read_with_info` returns a format-info handle; `mio_gmsh_info(info)` copies `bounding_entities` (signed tags per 4.1 cell block) and `periodic` links with `entity` (dimension, slave entity tag, master entity tag), `affine` (0 or 16 coefficients), and `node_pairs` (`(2, N)`, **1-based point rows**). Entity tags stay file ids; ordering and duplicates survive. All arrays use R `double`, like the other binding getters. `mio_write_with_info(mesh, info, path, format = "gmsh")` or `"gmsh22"` restores the records; `mio_format_info_release(info)` frees the handle, not the copies. Operations do not remap the channel; rebuild it after point/topology edits.

MDPA's `mio_mdpa_info(info)$submodelparts` entries contain `name`, `data`, `tables`, `geometry_ids` and `constraint_ids`. Membership values retain raw file ids, ordering and duplicates without R's point-index shift (represented as `double`, as other file ids are); mesh operations do not remap them. `mio_write_with_info` restores nested membership-only parts; constraints stay opaque in `raw_blocks`.

MFEM NURBS meshes (v16.40.0): `mio_read_with_info(path, format = "mfem")` returns the patches an `MFEM NURBS mesh` was sampled from, and `mio_nurbs_info(info)` copies them into a list: `patches` (`degrees`, `knots`, `control_points` as a `(space_dimension, points)` matrix, `weights`, `fields`), `field_names`, `topology` (`NULL` when the source states none) and the cell map `cell_patch`, `cell_span` and `boundary_cell_patch`. Vertices, patches and knot spans are 1-based; attributes and knot-vector ids stay as the file spelled them. `mio_write_with_info(mesh, info, path, format = "mfem")` writes the patches back ([MFEM](formats/mfem.md#the-patches-themselves-the-nurbs-side-channel)).

Exodus files (v24.0.0): `mio_exodus_info(info)` copies `info_records` (a character vector), `qa_records` (a list of `c(name, version, date, time)`) and `assemblies` (a list of `name`, `id`, `type` and `members`, `type` being Exodus's code for the members: 1 element blocks, 2 node sets, 3 side sets, 16 assemblies). `mio_write_with_info(mesh, info, path)` writes them back ([Exodus](formats/exodus.md)).

Kratos CAD JSON (and, with OpenCASCADE, STEP and IGES): `mio_read_with_info(path, format = "cad_json")` returns the B-rep a mesh was sampled from, and `mio_brep_info(info)` copies it into a list: `patches` (`degrees`, the full `knots`, `control_points` as a `(3, points)` matrix, `weights`), `faces` (`id`, `name`, 1-based `patch`, `swapped_normal`, `trimmed`, `rational`, `reduced_knots`, `control_point_ids`, `loops` of `type`, `trims` and `extra`, `embedded_edges`, `surface_extra`, `extra`; each trim `trim_index`, `direction`, `curve`, `extra`), `edges` (`id`, `name`, `curve` or `NULL`, `topology`, `extra`), `vertices`, `breps` (1-based `faces`, `edges`, `vertices`) and the file's `extra`. A curve is `degree`, `knots`, `reduced_knots`, `rational`, `control_points`, `weights`, `ids`, `active_range`, `extra`. Ids are -1 where the file names the entity instead; the copy outlives the handle, and `mio_write_with_info()` writes the B-rep back as CAD JSON.

`mio_read_with_info(path, format = NULL, lenient = FALSE, deflection = 0, angular_deflection = 0.5, heal = FALSE, sew_tolerance = 0, geometry = "auto")` (the last five for STEP and IGES: the triangulation's deflections, and healing, [STEP reading](formats/step.md#reading); `geometry` is STEP's, `"auto"`, `"brep"` or `"tessellated"`, [the triangles an AP242 file stores](formats/step.md#ap242-triangles)) returns `list(mesh = , info = )`, `info` a `mio_format_info` external pointer for a format with a side channel (MDPA: tables, geometries, `Mesh` blocks, sub-model-part data, text `ModelPartData`, raw blocks such as `Constraints`) and `NULL` otherwise. `mio_write_with_info(mesh, info, path)` puts it back, `mio_format_info_release(info)` frees it, and `mio_mdpa_info(info)` copies the MDPA side channel into a list (`tables`, `geometries` with 1-based connectivity, `mesh_blocks`, `submodelparts`, `raw_blocks`, …); ids arrive as `double`. See [MDPA](formats/mdpa.md#the-blocks-the-mesh-cannot-hold-v16-26-0).

## Sequences (transient / multi-file datasets)

`mio_sequence()` wraps the C API's ordered plan over a set of files (or the steps inside one multi-step file). Ordering is natural-numeric, so `out_9.vtu` precedes `out_10.vtu`; nothing is read until `mio_sequence_read()`, which hands back a mesh independent of the sequence — the sequence caches nothing, so a 500-step dataset is traversable without materialising it.

```r
seq <- mio_sequence("out_*.vtu")            # or mio_sequence_list(c("a.vtu", ...))
for (i in seq_len(mio_sequence_count(seq))) {
  mesh <- mio_sequence_read(seq, i)         # one mesh alive at a time
  cat(mio_sequence_time(seq, i), mio_sequence_time_source(seq, i), "\n")
}
mio_sequence_to_timeseries(seq, "series.xdmf")            # fan-in
mio_sequence_resample(seq, "u_{index}.vtu", seq(0, 2, by = 0.1))  # onto new times
mio_sequence_free(seq)

# ascii=TRUE selects XDMF's "XML" data format (no HDF5 needed) -- the option
# this package's own HDF5-off notebook environment needs; see below.

mio_timeseries_to_sequence("series.xdmf", "step_{step}.vtu")   # fan-out
mio_sequence_pipeline_run_file("transient.json")               # per-step chain
```

Indices are 1-based, like every other R accessor. The external pointer has its own tag, so a `mio_mesh`, a `mio_xdmf_series` and a `mio_sequence` can never be passed for one another; a released handle is an R error, never a dereference.

`mio_sequence_resample(seq, out_path, times, method = "linear", clamp = FALSE, blend_points = FALSE, out_format = NULL)` resamples onto new times (`"nearest"` and `"previous"` too) holding at most two source meshes, and `mio_blend_steps(a, b, w, blend_points = FALSE)` blends two steps of one topology. `mio_agglomerate()` takes `merge_coplanar_faces`, `coplanar_angle` and `min_sphericity` and reports `num_faces_merged` and `num_rejected` (see [agglomerate](/agglomerate)). See [Resampling onto new times](sequences.md#resampling-onto-new-times).

See [sequences](sequences.md) for the ordering rule, the time-value precedence and the streaming guarantee.

- `mio_grid()`, `mio_voxelize()` (`plane` chooses a 2-D skin's plane under `resolution = c(nx, ny, 0)`), `mio_sample_distance()`, `mio_distance_to_surface()` and `mio_surface_watertight_check()` (v9.24.0) — regular grids and signed distance. The `mio_` prefix keeps `mio_grid()` clear of base R's own `grid` package. Counters come back as `double`, as everywhere else here. See [`doc/voxelize.md`](voxelize.md) and [`doc/sdf.md`](sdf.md).
- `mio_rectangle()`, `mio_box()`, `mio_disk()`, `mio_uv_sphere()`, `mio_icosa_sphere()`, `mio_cylinder()`, the planar domains `mio_reference_triangle()`, `mio_ngon()`, `mio_annulus()`, `mio_lshape()`, `mio_plate_with_hole()` and `mio_honeycomb()`, the curves and point clouds `mio_line()`, `mio_circle()`, `mio_helix()`, `mio_sphere_points()` and `mio_box_points()`, the surfaces `mio_tetra_sphere()`, `mio_octa_sphere()`, `mio_cube_sphere()`, `mio_geo_sphere()`, `mio_torus()`, `mio_moebius()`, `mio_tube()`, `mio_cone()`, `mio_capsule()`, `mio_box_surface()` and `mio_platonic()`, the solids `mio_ball()`, `mio_spherical_shell()`, `mio_pipe()`, `mio_fichera()` and `mio_solid_torus()`, and `mio_reference_cells()` — parametric generators that take no input mesh, like `mio_grid()`; arguments mirror the Python functions (`complete = TRUE` for full-Lagrange order 2, `order` up to 10), `cell_type` and `split` are strings, and a bad request is an R error naming the shape. See [parametric primitives](primitives.md).
- `mio_octree()` — an octree (quadtree for a planar `line` skin) around a mesh, fine only where the skin is (`root_cells`, `min_level`, `max_level`, `balance`, `fill`, `transition`, `snap`, `surface_level`, `curvature_threshold`, `feature_angle`, `size_array`, `plane`, ...); returns a list with `mesh`, `dimension`, `num_leaves`, `num_hanging`, `finest_level`, `origin` and `root_size`. See [`doc/octree.md`](octree.md).
- `mio_octree_mesh()` — mesh the inside of a skin on a balanced octree: graded tetrahedra by default, `output = "castellated"` for the hexahedral leaves (`output`, `min_size`, `max_size`, `max_level`, `bounds`, `curvature_angle`, `feature_angle`, `gap_cells`, `size_array`, `surface_region`, `skin_grading`, `conformity`, `fill`, `keep_outside`, `attach_distance`, `attach_quality`, `hex_grading`, `max_cells`, `max_tets`, `volume_fix`, `zero_volume_factor`, `cap_flatness`, `crossing_margin`, `crossing_gap`, ...), returning also `leaves_per_level` and `timings` (seconds, named by stage). Every argument left `NULL` keeps the `mio_octree_mesh_opts_init()` default (the Python defaults), and an unknown `output`, `conformity`, `skin_grading`, `fill` or `hex_grading` is an R error. Returns a named list with `mesh`, every `mio_octree_mesh_report` field (`output` as its name, counters as `double`) and `warnings`, a character vector with one entry per warning. See [`doc/octree_mesh.md`](octree_mesh.md).
- `mio_compute_sdf()` (v9.25.0) — the grid and the field in one call, returning a named list `(mesh, dims, origin, spacing, max_depth, num_banded, quality)`. `structure = "octree"` refines only near the surface and sizes itself from `root_resolution`/`max_depth`, so passing `resolution` or `cell_size` with it is an error; its output is 1-irregular.
- `mio_crop_predicate(mesh, array, compare, value)` (v9.25.0) — keep the cells whose scalar `cell_data` value satisfies a comparison. There is deliberately no `mode`: a per-cell value has nothing for an all/any rule to reduce. See [`doc/crop.md`](crop.md).

## Subdivision, units, CRS, booleans and the surface query

`mio_subdivide_surface`, `mio_set_field_unit`, `mio_field_unit`, `mio_convert_units`, `mio_mesh_crs`, `mio_set_mesh_crs`, `mio_convert_coordinates_crs`, `mio_has_crs_provider`, `mio_mesh_boolean`, `mio_has_boolean_provider`, `mio_graph_partitioner_names`, `mio_undo_green_fine`, and the surface query handle `mio_surface_query` (an external pointer with a finalizer) with `mio_surface_query_cast_rays`, `mio_surface_query_closest_points`, `mio_surface_query_num_triangles` and `mio_surface_query_free`. `mio_refine` takes `undo_green_first` and `closure = "mixed_green"`, `mio_partition` `connected_parts`, `mio_convert_cells` `order` and `full`. See [smooth subdivision](/subdivide_surface), [units and CRS](/units), [surface booleans](/mesh_boolean) and [the surface query](/ray_queries#surface-query).

## Embedded MCP server

```r
server <- mio_mcp_server(root = "work", name = "my-solver")
mio_mcp_server_add_tool(server, "residual", "The residual of the last step.",
                        function(arguments) '{"residual": 1e-6}')   # JSON in, JSON out
reply <- mio_mcp_server_handle(server, message)   # NULL for a notification
mio_mcp_server_free(server)
```

`mio_mcp_server_serve_stdio(server)` runs the loop over standard input and output instead. An error a tool raises with `stop()` becomes the tool's error.

See [embedding the server](mcp.md#embedding-the-server) for the tools it offers, the sandbox and the rules for a tool of your own.
