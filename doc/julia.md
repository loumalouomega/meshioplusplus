# Julia

## Exodus series and pipeline Version 2

`ExodusSeries(path)` (or its do-block form) owns the fixed-grid Exodus writer. Call `write_points_cells!(series, mesh)` once and `write_data!(series, time, mesh)` for each step; `flush!`, `finalize!`, `finalized`, `num_steps` and idempotent `close` follow the XDMF lifecycle. netCDF is required; named `MeshioError`s report missing support. Geometry, sets and attributes are static; field schema is fixed by the first step. See [Exodus](./formats/exodus.md#stateful-series-writing).

Existing `run_pipeline_*` and report routines accept [Version 2](./pipeline.md#version-2-spatial-multi-mesh-steps) without new parser dependencies: auxiliary path `Inputs` and terminal `Output.Pattern` with `{key}`/`{part}`. Transient sequence schemas remain Version 1.

## Pipeline reports

`run_pipeline_file_report(path)`, `run_pipeline_json_report(text)` and `run_sequence_file_report` / `run_sequence_json_report` return structured report JSON (`steps` and `warnings`) without adding package dependencies. The native owner is always released in `finally`; existing status-only APIs are unchanged. See [pipeline reports](./pipeline.md#structured-reports-on-the-flat-abi).

## MED named meshes

`med_mesh_names(path)` enumerates file link order; `read_med_named(path, name; options=ReadOptions())` returns an owning `Mesh` (close it normally); `write_med_multi(path, meshes, names; version="4.1.0")` borrows input meshes only for the call. Names must be unique/nonempty, without `/` or `@`. HDF5 is required; ordinary nodal/element profiles expand with NaN fill. See [MED](./formats/med.md#native-named-meshes-and-profiles).

Parameterized writes support `mio.write(mesh, path; encoding="binary", codec="lzf")` for PCD compressed binary (no optional dependency; ASCII/non-PCD combinations fail), and `mio.write(mesh, "run.frd"; encoding="binary")` writes CalculiX's binary result layout. `write_gltf(mesh, path; color_by="temperature", cmap="turbo", up_axis="z", scale=0.001)` exposes all native glTF options, `compression="meshopt"` among them; `component` is 1-based or `nothing` for magnitude, and unset `vmin`/`vmax` selects automatic bounds. Native reads accept XDMF2/3 and absolute DataItem references and carry Netgen names/periodic arrays; Netgen periodic arrays use `field_data` and keep file node ids 1-based, while `.vol.gz` requires native zlib. `share_faces=true` stores a polyhedron face shared by two cells once in a `vtu` or `vtkhdf` file.

XDMF series `write_points_cells!(series, mesh)` now stores the mesh's fixed point/cell/side regions once with the shared topology. Existing step, flush and append calls retain them without new arguments. See [shared named regions](xdmf_time_series.md#shared-named-regions).

The shared native reader supports multiple pieces without welding and appended raw/base64 arrays in `vtu`, `vtp`, `vts`, `vtr` and `vti`, with UInt32/UInt64 headers and either byte order. VTP/VTS/VTR/VTI writers remain inline; optional codecs follow the C library build. Legacy `vtk` also reads structured points, structured grids and rectilinear grids in ASCII and big-endian binary through the existing read API. See [formats](formats.md).

meshio++ ships a Julia package, `MeshioPlusPlus`, layered on the [C API](/c_api) via `ccall` — the same way the [Fortran](/fortran) module is, and aimed at the same HPC audience:

```julia
import MeshioPlusPlus as mio
using MeshioPlusPlus

m = mio.read("bracket.msh")
println(m)                     # Mesh(9231 points, 42145 cells in 3 blocks)
surf = extract_surface(m)
mio.write(surf, "bracket_surface.vtu")
```

::: warning This binding is not MIT
`bindings/julia/` is released under the **GNU General Public License, version 3 (GPL-3.0)**, not the MIT licence covering the rest of meshio++. GPL-3.0 is a **copyleft** license, not a permission-required one: anyone — including a company — may use, modify or sell it commercially with **no permission needed**, but *distributing* it or a modified version of it must be under GPL-3.0 too, with source available. Purely private/internal use that is never distributed carries no obligation.

The C API and C++ core this binding calls are unaffected and stay MIT. Calling that stable, non-GPL C ABI via `ccall`/`dlopen` at runtime is the standard "linking exception" case — it does not require the C library to also be GPL. See [`bindings/julia/LICENSE`](https://github.com/loumalouomega/meshioplusplus/blob/master/bindings/julia/LICENSE).
:::

`read(path; format="gmsh")` reads non-periodic Gmsh 2.2, 4.0, 4.1 and 4.2 through the native library. The 4.0 path accepts ASCII and binary with 4- or 8-byte producer counts. Periodic files use `read_with_info` / `write_with_info`; output remains 4.1 (`gmsh`; 4.2 with polygons or polyhedra) or 2.2 (`gmsh22`). Info-less reads refuse `$Periodic` rather than lose it. See [Gmsh](formats/gmsh.md).

`read` reads compressed files transparently (`read("cube.msh.gz")`: `.gz`, `.bz2`, `.xz`, `.zst` or a single-member `.zip`), through the codecs the native library links. See [compressed files](formats.md#compressed-files).

## Building and installing

The package binds the **installed** C library; no C++ is compiled by it.

A [release archive](./download.md#c-library-for-the-language-bindings) has the C library ready for four platforms, without HDF5, netCDF and threads (`MESHIOPLUSPLUS_LIB` names its library). To build it:

```sh
./build/configure.sh --c-api --build
cmake --install build/cpp-release --prefix /opt/meshioplusplus
```

Then either put `/opt/meshioplusplus/lib` on the loader path, or point the package straight at the library:

```julia
ENV["MESHIOPLUSPLUS_LIB"] = "/opt/meshioplusplus/lib/libmeshioplusplus.so"

using Pkg
Pkg.develop(path="bindings/julia/MeshioPlusPlus")
```

`MESHIOPLUSPLUS_LIB` is checked first, then the standard loader path (`Libdl.find_library`). Failing both raises an error naming these two build commands.

::: warning A build with HDF5 can fail to load from Julia on Debian/Ubuntu
If the C API was built with `-DMESHIOPLUSPLUS_WITH_HDF5=ON`, loading it from a Julia process can fail with `libcurl.so.4: version 'CURL_OPENSSL_4' not found`. This is a real Debian/Ubuntu + Julia interaction, not a meshio++ bug: `libhdf5-dev` there pulls in `libhdf5_openmpi`, which links the *system* `libcurl`, while Julia bundles its own `libcurl` — and depending on the process's library-resolution order (an IJulia kernel subprocess is more likely to hit it than an interactive `julia` invocation), the two can conflict. Build with `-DMESHIOPLUSPLUS_WITH_HDF5=OFF -DMESHIOPLUSPLUS_WITH_NETCDF=OFF` if this binding is all you need from the library, as the `julia` CI job does.
:::

::: tip No registration yet, and no JLL
GPL-3.0 **is** OSI-approved, so the package is eligible for Julia's General registry — but registering it is a separate follow-up step, not done yet, so `Pkg.add("MeshioPlusPlus")` will not work until then; install by path or by URL in the meantime.

There is no [JLL](https://docs.binarybuilder.org/stable/jll/) yet either: the recipe that builds one is in [the release's manifests](./packaging.md#registry-manifests), and has not been submitted to Yggdrasil.
:::

## Array layout and 1-based indexing

The C core stores points row-major as `(num_points, dim)` and connectivity as `(num_cells, nodes_per_cell)`. Because Julia is column-major, the **same memory** is naturally

```julia
points(m)                      # (dim, num_points)
connectivity(m, 1)             # (nodes_per_cell, num_cells)
point_data(m, "displacement")  # (components, num_points)
```

so nothing is ever transposed — exactly the reasoning the Fortran module documents. Node indices are **1-based** here, and the ±1 shift happens inside the **copying** accessors, where a copy is made anyway:

| accessor | copies? | node indices |
|---|---|---|
| `points(m)` | yes | n/a — coordinates carry no indices |
| `points_ptr(m)` | **no** (zero-copy borrow) | n/a |
| `connectivity(m, i)` | yes | **1-based** |
| `connectivity_ptr(m, i)` | **no** | **0-based** — the ABI's own |

A borrow cannot be shifted without copying it, which is the whole point of a borrow — hence the two names. `point_data_ptr`, `cell_data_ptr` and `field_data_ptr` follow the same pattern.

Index maps and permutations (`refine`, `convert_cells`, `subdivide`, `agglomerate`, `decimate`, `decimate_volume`, `partition`, `reorder`) are copies, so they are 1-based too, and the C API's `-1` "pruned / absent" sentinel becomes **`0`** — never a valid 1-based index. That is verbatim the Fortran rule; the bindings agree deliberately.

`partition_labels` is the exception: those are part **ids**, not indices, so they stay in `0:nparts-1`.

## The borrow window

`points_ptr` and friends return a `MeshBorrow`, a real zero-copy view of the buffer inside the C++ core (`unsafe_wrap`). The C API's rule is that such a pointer stays valid until the next **mutating** `mio_mesh_*` call on that mesh, or until it is freed; read-only accessors never invalidate it.

`MeshBorrow` enforces exactly that rather than trusting the caller:

```julia
b = points_ptr(m)
b[1, 2]                                # fine
add_point_data!(m, "T", temperatures)  # a MUTATING call ends the window
b[1, 2]                                # BorrowError -- not a stale read
```

It also holds a reference to the owning `Mesh`, so the mesh cannot be garbage-collected while a view of it is alive. `parent(b)` returns the raw `Array` for hot loops; that escape hatch is **unchecked** and valid only inside the window.

## Memory management

A `Mesh` releases its handle through a **finalizer** — the one real difference from the Fortran module, where meshes are freed explicitly with `call m%free()`. `close(m)` releases one deterministically and is idempotent.

`refine` takes an optional cell selection: at most one of `cells` (global block-major, **1-based** here), `region` (a cell region selects its cells, a point region every cell with any node in it; a side region is an error) and `where_array` + `where_op` + `where_value`, plus `closure` (`"redgreen"`, local, or `"propagate"`, which reaches the whole edge-connected component) and `record_levels`. With no selector every cell is refined. `record_hierarchy` attaches `refine:cell_id`/`refine:parent_id` — the persistent parent/child hierarchy a multigrid caller resolves across the sequence of meshes it keeps, riding the raw C-side numbering unshifted like `partition_labels`' part ids — and forces `refine:entity` (the multigrid prolongation stencil) to be attached even when the closure leaves no hanging node. See [refine](/refine#refinecell_id-and-refineparent_id).

Operations producing an opaque C result (`split`, `partition`, `reorder`, `refine`, `decimate`, `decimate_volume`, `convert_cells`, `subdivide`, `agglomerate`) always **transfer ownership** of the mesh out of that result rather than handing back a borrow into it, so a piece stays valid after the result is gone:

```julia
for (key, piece) in mio.split(m; by="type")
    mio.write(piece, "part_$key.vtu")   # still valid; the result is long gone
end
```

## Names that would shadow `Base`

`read`, `write`, `convert`, `merge`, `split` and `diff` are **not exported**, because they collide with `Base`. Call them qualified:

```julia
import MeshioPlusPlus as mio
m = mio.read("bracket.msh")
```

Everything else — the accessors, the setters, `regions`, and the remaining operations — is exported. `close` and `isopen` are proper `Base` method extensions.

## Error handling

Every failure raises a `MeshioError` carrying the C API's own thread-local message; a status code never reaches the caller.

```julia
julia> mio.read("/nope.vtu")
ERROR: MeshioError (read error): meshio++: cannot open file '/nope.vtu'
```

Using a borrow outside its window raises `BorrowError` instead.

## Format detection

`sniff_format(path)` returns the format a content signature names, or `""`; `detect(path)` returns every candidate as `(format, confidence, reason)` named tuples, best first: `certain` (a signature matched), `likely` (the extension names it and its metadata reads) or `guess` (the extension alone). See the [CLI's `detect`](./cli.md#meshioplusplus-detect).

## Named regions

```julia
add_region!(m, "inlet", :point, [1, 3, 5])
add_region!(m, "solid", :cell, [1, 2]; dim=3, tag=17)
add_region!(m, "wall", :side, Int64[1 2; 0 2])   # (cell, facet) pairs

for r in regions(m)
    println(r.name, " ", r.kind, " ", size(r.entries, 2), " entries")
end
```

Entries are 1-based, with one exception documented in [`doc/regions.md`](/regions): for a `:side` region the second row is a **facet ordinal within the cell type**, not a mesh index, so it is passed through unshifted — the same rule Fortran's `partition_labels` follows.

## Selective reads and time steps

`ReadOptions` narrows what a read materializes, and since v8.6.0 also picks which time step of a multi-step file to decode:

```julia
using MeshioPlusPlus

m = MeshioPlusPlus.read("big.vtu"; options = ReadOptions(points_only = true))

# 0 (the default) is the first step; negative counts from the end.
last = MeshioPlusPlus.read("run.exo"; options = ReadOptions(time_step = -1))

meta = read_metadata("run.exo")
meta.time_values          # [0.0, 0.5, 1.0] -- how many steps `time_step` may name
```

Format inference is the shared registry's, the C API's: the extension picks the format, with seven exceptions: a `.mesh` file whose first line names an MFEM mesh is read as `mfem` rather than `medit` (v16.5.0), Z88's fixed file names (`z88i1.txt`, `z88o2.txt`, …) are `z88` rather than xyz (v16.7.0), a `.dat` file that opens as an MSC Marc input deck is `marc` rather than `tecplot` (v16.8.0), a file named `d3plot`, which has no extension, is LS-DYNA's `lsdyna_d3plot` (v16.9.0), a file named like `crashA001` (a stem, `A` and three or more digits, no extension) is an OpenRadioss animation file, `radioss_anim` (v16.11.0), a file named `binout` (or `binout0000`…) is LS-DYNA's `lsdyna_binout`, and one named like `crashT01` (a stem, `T` and two digits, no extension) an OpenRadioss time-history file, `radioss_th` (both v16.12.0). The two content checks are for reading: a write goes by the extension alone, so a `.dat` is written as Tecplot and a `.mesh` as Medit whatever the file being replaced holds (v16.17.0), and a Marc deck is written by naming `marc`. Formats added to the registry (Patran, Femap and MFEM in v16.5.0; libMesh, Z88, Abaqus `.fil` and Radioss in v16.7.0; Marc's `marc` and `marc_t19` and the `ansys_rst_cyclic` full rotor in v16.8.0; `lsdyna_d3plot` and `nastran_op2` in v16.9.0; Tecplot's binary `.plt` in v16.10.0; `radioss_anim`, the libMesh writer and its `.gz`/`.bz2` names in v16.11.0; `lsdyna_binout` and `radioss_th` in v16.12.0; `vtx`, DOLFINx's ADIOS2 `.bp` directories, and `szplt`, Tecplot SZL, in v16.13.0, when the library was built with ADIOS2 and TecIO; the `radioss` and `marc` writers in v16.17.0, the `radioss_th`, `nastran_op2`, `lsdyna_binout` and `abaqus_fil` writers after them, and `medit_sol`, Medit's `.sol`/`.solb` solutions, v17.23.0) reach this binding with no code change.

Out of range is an error naming the available count, never a silent clamp. `meta.time_values` is empty for a format with no time concept, so `length(...)` is always safe. Honoured by `exodus`; see [Selective reads](/selective_read).

## Transient (time-series) XDMF writing

`XdmfSeries` is the write half of the above, and the one writer `write` cannot express: a series is a **stateful** multi-call object, so it gets its own handle rather than a keyword. The grid goes out once and each solve appends a cheap step. See [XDMF time series](/xdmf_time_series).

```julia
using MeshioPlusPlus

s = XdmfSeries("simulation.xdmf")          # "HDF" by default
write_points_cells!(s, mesh)               # the static grid, once
for k in 0:nsteps-1
    solve!(mesh)
    write_data!(s, k * dt, mesh)           # point_data/cell_data only
end
num_steps(s)                               # 10
finalize!(s)                               # close(s) would do this too
close(s)
```

The function form closes the series afterwards even if the body throws:

```julia
XdmfSeries("simulation.xdmf"; data_format = "XML") do s
    write_points_cells!(s, mesh)
    write_data!(s, 0.0, mesh)
end
```

`data_format` is `"HDF"` (the default; needs an HDF5-enabled library), `"XML"` (everything inline in the `.xdmf`) or `"Binary"`; `gzip_level` applies to `"HDF"` datasets only and is negative (no compression) by default. An unknown format, or `"HDF"` against a library built without HDF5, throws a `MeshioError` from the constructor.

Two things worth knowing before reading the result back:

- the `.xdmf` light data is **buffered until the series is finalized**, so the file is only readable after `finalize!(s)` (or `close(s)`, which finalizes first);
- `close` swallows a write failure during that implicit finalize — call `finalize!` explicitly to see one.

Like `Mesh`, the handle is released by a GC finalizer and `close` is the deterministic, idempotent form. The name is `finalize!` rather than `finalize` because `Base.finalize` runs an object's GC finalizer and means something quite different. Reading a finished series back is the ordinary `MeshioPlusPlus.read(path; options = ReadOptions(time_step = k))`.

## Sets ↔ integer data

`sets_to_data(mesh, :point; data_name=nothing, join_char="-", order=String[])` and `data_to_sets(mesh, :cell, "material")` operate on region-backed memberships and return a new mesh. Labels remain zero-based (uncovered rows are -1), even though region accessors are 1-based. See [sets/data conversions](data_manage.md#sets--integer-data).

## Documented gaps

These are gaps in the **C ABI**, shared with the [Fortran](/fortran) and [R](/r) bindings; the Julia package invents no workaround for any of them:

- **Two Python-only formats.** `cae` and `usd` (v10.35.0, the physics-ML data path) are registered in the Python layer only, not in the shared C++ dispatch registry, so this surface cannot read or write them. They are export targets for a training pipeline rather than interchange formats; see [formats](/formats).

- ~~the `frozen` pin mask~~ — **closed**: `smooth`, `decimate` and `decimate_volume` take `frozen` (1-based point ids, range-checked);
- **per-cell-type counts** in `stats` — use `cell_block_types` with `cell_block_info`;
- ~~ragged block connectivity~~ — **closed in v9.15.0**: `polygon_block` / `polyhedron_block` read them as nested 1-based vectors and `add_polygon_block!` / `add_polyhedron_block!` build them. `connectivity` still throws, since a ragged block has no matrix. See [Polyhedra and ragged cells](/polyhedra);
- the combined **`data_manage`** — `data_drop` / `data_keep` / `data_rename` compose to the same effect;

One further limitation is a *format* one rather than an ABI one, and easy to trip over: **gmsh does not currently round-trip named regions.** The writer emits the `$PhysicalNames` entry but does not attach the physical tag to an entity in `$Elements`, so a reader finds nothing to rebuild the group from. This is pre-existing meshio++ behaviour, reproducible from Python; `abaqus` round-trips regions correctly.

## Tests

```sh
MESHIOPLUSPLUS_LIB=/opt/meshioplusplus/lib/libmeshioplusplus.so \
  julia --project=bindings/julia/MeshioPlusPlus -e 'using Pkg; Pkg.test()'
```

The suite uses the same deliberately non-square fixture as [`tests/fortran/test_fortran_api.f90`](https://github.com/loumalouomega/meshioplusplus/blob/master/tests/fortran/test_fortran_api.f90) — 5 points × 3 dims, 2 tetrahedra × 4 nodes, 3-component vector data — so a transposed mapping or a missed shift cannot cancel out and pass anyway. It pins the column-major identity, the 1-based/0-based accessor pair, the borrow window, regions, and every operation.

## Software rendering (v16.34.0)

A deterministic software rasterizer and its terminal, HTML and PNG encodings, with no display or GPU: see [terminal rendering](/tui) for what is drawn and every option. Every option is a keyword argument of the same name as the C `mio_render_opts` field.

```julia
frame = render(mesh; width=800, height=600, supersample=2,
               color_by="temperature", colorbar=true, clip=(2, 98), isolines=8)
frame.rgba        # Array{UInt8,3} (4, width, height); frame.rgba[:, x, y] is a pixel, row 1 on top
frame.cell_ids    # (width, height): the input cell at each pixel, -1 for none
frame.range       # (vmin, vmax), or nothing when no field is mapped
frame.notes       # the colour range, ticks and keys

print(render_text(mesh; cols=80, rows=24, encoding="braille", color_by="temperature"))
png = render_png(mesh; width=800, height=600)          # Vector{UInt8}
write_snapshot("part.png", mesh)                       # .png .txt .ansi .html .cast
```

**Cut-aways (v16.36.0).** `cutaway=[px, py, pz, nx, ny, nz]` (a point and the normal of the side kept), or a collection of up to two such planes, with `cutaway_tint=rgba(...)`, clips the geometry away, caps the cut through a volume or a closed surface, and tints the back faces of an open one now in view: `render(mesh; view="-x", cutaway=[0.5, 0, 0, 1, 0, 0])`. A wrong length is an `ErrorException`; a zero normal a `MeshioError`.

**Streamlines (v16.37.0).** `streamlines="velocity"` follows a vector point array over the mesh's cells, with `stream_seeds` (default 40), `stream_length` (model diagonals each way, default 0.5) and `stream_color=rgba(...)`: `render(mesh; streamlines="velocity", stream_seeds=60)`. An unknown array or a seed count outside 1 to 10000 is a `MeshioError`.

`render` copies the frame out of the library, so a `Frame` owns its arrays and nothing needs closing. Colours are `0xRRGGBBAA` integers or `(r, g, b[, a])` tuples (`rgba(r, g, b, a)` builds the integer); `shading`, `edges`, `scale` and `diagnostic` take their names (`"smooth"`, `"feature"`, `"log"`, `"orientation"`, ...). `render_text(...; format="html")` returns a self-contained page, which a notebook shows with `display("text/html", ...)`. An unknown option or enum name is an `ErrorException` listing the choices; a library failure (an unknown array, a bad range) is a `MeshioError`. `detect_color_depth(; no_color, color_term, term)` returns `"truecolor"`, `"256"`, `"16"` or `"mono"`.

## Tetrahedral ⇄ polyhedral additions

- `tet_to_poly(mesh; feature_angle=1.0, point_data_to_cell_data=false, record_vertex_ids=false, dual="median", collapse_edges=0.0) -> (; mesh, vertex_map, num_new_points, num_boundary_faces, num_split_vertices, num_parts, num_non_convex, num_collapsed_edges, max_tilt_deg)` — the median or (`dual="voronoi"`) Voronoi dual of a tetrahedral mesh, one polyhedron per vertex; `vertex_map` is a single flat 1-based array, output cell → input vertex. See [tetrahedral ⇄ polyhedral](/tet_poly).
- `poly_to_tet(mesh; record_parent_ids=false) -> (; mesh, point_map, cell_maps, num_exact_tets, num_fanned_cells)` — `convert_cells(mesh, "simplexify")`, except that a polyhedron that already is a tetrahedron becomes that one tetra.

## Volume decimation

- `decimate_volume(mesh; ratio=-1.0, target_cells=-1, max_error=-1.0, placement="optimal", preserve_boundary=false, preserve_features=true, feature_angle=30.0, frozen=nothing) -> (; mesh, point_map, cell_maps, tets_removed, points_removed, collapses_rejected, max_error_applied)` — quadric-error tet-edge collapse of a tet-only mesh, the volume sibling of `decimate`, through `mio_decimate_volume_ex`. Exactly one of `ratio`, `target_cells` and `max_error` must be set (negative = unset), or the call raises a `MeshioError`. Boundary vertices participate by default (`preserve_boundary=false`, the opposite of `decimate`). `frozen` takes **1-based** point ids, shifted to 0-based across the ABI; an out-of-range id raises by name. The maps are 1-based with `0` for a cell that did not survive. A non-tet block fails by name: simplexify first with `convert_cells(mesh, "simplexify")`. See [volume decimation](/decimate_volume).

## v16.25.0 additions

- `agglomerate(mesh; target_group_size=8, merge_coplanar_faces=false, coplanar_angle=1.0, min_sphericity=0.0) -> (; mesh, cell_map, num_faces_merged, num_rejected)` — the coplanar-face merge and sphericity gate of [agglomerate](/agglomerate).
- `resample(seq, out_path, times; method=:linear, clamp=false, blend_points=false, format="")` — resample a `Sequence` onto new times (`:linear`, `:nearest` or `:previous`), at most two source meshes live; and `blend_steps(a, b, w; blend_points=false) -> Mesh`. See [Resampling onto new times](/sequences#resampling-onto-new-times). Both are exported.

## v15.4.0 additions

- `compute_normals(mesh; point_normals=true, cell_normals=false, weight=:angle, split_angle=nothing, record_parent_ids=false, region="") -> (; mesh, quality, num_isolated, num_undefined, num_degenerate, num_split_points, num_added_points)` — point and cell normals of a surface, written as `normals` (`(n, 3)` point data; `(cells, 3)` cell data with `cell_normals`). `split_angle=nothing` gives one smooth normal per point; a number of degrees in `[0, 180]` duplicates points at creases so every point carries exactly one normal, appending the copies after the original points while cells keep their numbering. Never reorients: check `quality.inconsistent_pairs`. See [normals](/normals).
- `check_quality(mesh; require="", max_inverted=0, max_degenerate=0) -> (; passed, num_checks, num_failed, num_cells, num_inverted, num_degenerate, summary)` — the [quality gate](/mesh_quality#quality-gate).
- `check_conformity(mesh; tolerance=1e-9, attach_flags=true) -> (; mesh, dimension, num_hanging_nodes, num_t_junctions, num_partial_overlaps, num_unwelded_facets, num_boundary_facets, num_non_manifold_facets, conforming, interface_mode, warnings)` — whether a mesh is conforming, and which `find_interface` mode suits it. See [conformity](check_conformity.md).
- `check_tetrahedra(mesh; zero_volume_factor=1e-6) -> (; num_tetrahedra, num_inverted, num_degenerate, num_overlaps, min_volume, max_volume, valid, warnings)` — whether the `tetra` and `tetra10` cells are usable: inverted (a signed volume below minus the tolerance), degenerate (within it) and the pairs that overlap across a shared face; the mesh is not changed (`doc/check_tetrahedra.md`)
- [`split_non_manifold`](./split_non_manifold.md), [`fill_holes`](./fill_holes.md), [`fix_cell_orientation`](./fix_cell_orientation.md), [`stitch`](./stitch.md), [`remove_degenerate_faces`](./remove_degenerate_faces.md), [`resolve_self_intersections`](./resolve_self_intersections.md), [`wrap`](./wrap.md), [`repair_ladder`](./repair.md#the-repair-ladder): the repair operations. Each takes the mesh and the keyword arguments of its page and returns `(; mesh, report_json)`, the new mesh and the report as JSON text with 0-based ids. `fill_value` is `NaN`, a name `""` and a list `String[]` when not given. `wrap`'s `local` is `local_only` here, a reserved word otherwise.
- `diagnose(mesh; tolerance=1e-9, relative=true, check_intersections=true, quality=true, needle_ratio=0.01, cap_angle=177.0, max_listed=100) -> (; verdict, report_json)` — [everything that is wrong with a mesh](diagnose.md); `verdict` is `"clean"`, `"repairable"` or `"defective"` and `report_json` the report as JSON text, its ids 0-based.
- `feature_edges(mesh; feature_angle=30.0, feature=true, boundary=true, non_manifold=true, inconsistent=true, region="") -> (; mesh, num_feature, num_boundary, num_non_manifold, num_inconsistent)` — the sharp, open, non-manifold and inconsistently wound edges of a surface (or of a volume mesh's skin) as a `line` mesh with `feature:kind`/`feature:angle`. See [feature edges](/feature_edges).
- `tessellate(mesh; levels=2, curved=true, fields=true, record_stencil=false) -> (; mesh, num_source_points, num_source_cells, num_curved_source_cells, num_pass_through_source_cells, num_points, num_cells, num_boundary_facets, num_interior_facets, num_facets_with_bad_count)` — isoparametric tessellation of `triangle6`/`quad8`/`quad9`/`tetra10`/`hexahedron27` cells into triangles and tetrahedra, with `tessellate:source_point` point data (0-based source point, or -1), `tessellate:source_cell`/`tessellate:sub_index` cell data and, with `record_stencil`, the `(27, num_points)` `tessellate:stencil`/`tessellate:weights`; see [tessellation](/tessellation).
- `optimize_volume(mesh; ..., objective="worst", max_ring_size=7, insert_vertices=false, reconnect=false, improve_below=20.0)` — since ABI 37 the least dihedral angle never drops by default (`objective="energy"` is the former ODT energy); the result adds `num_edge_removals`, `num_multi_face_removals`, `num_worst_smoothed`, `min_dihedral_before` and `min_dihedral_after`. See [optimize_volume](/optimize_volume).
- `adapt_surface(mesh; hmin, hmax, hgrad, hausd, hausd_relative, size_array, sizing, min_angle, feature_angle, corner_angle, max_normal_deviation, preserve_boundary, preserve_features, max_iterations, collapse, split, swap, smooth, avoid_intersections)` — a surface remeshed to a graded size field within `hausd` of it ([adapt_surface](adapt_surface.md)); every keyword defaults to `mio_adapt_surface_opts_init`, and the result is `(; mesh, num_triangles_before, ...)` with every field of the C report.
- `adapt_volume(mesh; hmin, hmax, hgrad, hausd, hausd_relative, size_array, curvature_sizing, feature_angle, corner_angle, max_normal_deviation, preserve_boundary, preserve_features, quality_metric, quality_min, max_iterations, target_min_dihedral, collapse, split, swap, smooth, boundary_sizing, insert_vertices, reconnect, improve_below)` — size-field tetrahedral remeshing ([adapt_volume](adapt_volume.md)); every keyword defaults to `mio_adapt_volume_opts_init`, and the result is `(; mesh, num_tets_before, num_tets_after, ...)` with every field of the C report. `octree_mesh` takes `post_adapt` and `adapt_hmin`, `adapt_hmax`, `adapt_hgrad`, `adapt_hausd`, `adapt_max_iterations`, `adapt_preserve_boundary`, and its result an `adapt` entry (`nothing` when off).
- `select_region(mesh, name; kind="cell", box=nothing, plane=nothing, sphere=nothing, where_array="", where_op="<", where_value=0.0, quality_metric="", quality_op="<", quality_value=0.0, component=nothing, seed=nothing, feature_angle=30.0, normal_tolerance=0.0, mode="all", boundary_only=true, tag=-1) -> (; mesh, num_candidates, num_selected, num_grown, num_components)` — one named point, cell or side region chosen by geometry, data, quality, component (1-based) or a grown patch; `select_region`, not `select`, so it does not clash with `DataFrames.select`. See [select](/select).
- `segment(mesh; feature_angle=30.0, normal_tolerance=0.0, curvature_tolerance=0.0, min_patch_cells=1, region="", prefix="patch", method="angle", tolerance=1e-3) -> (; mesh, num_patches, num_merged, num_feature_edges, num_boundary_edges, num_non_manifold_edges)` — smooth patches bounded by the feature edges, as `segment:patch` cell data, `segment:adjacency` field data and one cell region per patch, `method="primitive"` ending a patch where its plane, cylinder, cone, sphere or torus does; see [segment](/segment).
- `fit_primitives(mesh; patch_data="segment:patch", tolerance=1e-3, relative=true, min_inlier_fraction=0.9, types=("plane", "sphere", "cylinder", "cone", "torus"), max_iterations=50, region="", seeds=nothing, feature_angle=30.0, rim_angle=15.0, output_region="fit:feature", used_points="auto", criterion="least_squares") -> (; mesh, num_patches, num_plane, num_sphere, num_cylinder, num_cone, num_torus, num_unfitted, num_feature_cells, warnings)` — a primitive fitted to each patch, with `fit:*` cell data and `fit:patch_*` field data; `region`, `seeds` (a vector of 3-vectors) and `used_points` fit one feature robustly (roadmap 7.1.1, 7.1.2); see [fit primitives](/fit_primitives).
- `refine_patches(mesh; tolerance=1e-3, relative=true, normal_weight=1.0, epsilon=1e-3, feature_angle=30.0, max_iterations=10, min_patch_cells=3, ransac_seed=0x6d657368696f2b2b, types=nothing, allow_split=true, allow_merge=true, prefix="patch") -> (; mesh, num_patches, num_iterations, num_splits, num_merges, num_absorbed, num_primitive, num_freeform, num_facets, tolerance, explained_area_fraction, initial_explained_area_fraction, hausdorff_max, hausdorff_rms, initial_energy, energy, stop)` (v17.11.0) — refines the `segment:patch` labels by variational shape approximation, moving boundaries, splitting a freeform patch where seeded RANSAC finds a primitive inside it and merging neighbours one primitive explains, and returns the mesh with the patches, regions and `fit:*` data rewritten plus `refine:*` field data. `types=nothing` allows every primitive, `ransac_seed` is a `UInt64` (exact over its whole range, unlike R's doubles) and `stop` is `:unchanged`, `:small_gain`, `:iteration_cap` or `:energy_rose`; a mesh without `segment:patch` or an option out of range throws a `MeshioError`. See [refine patches](/refine_patches).
- `iga_refine(info; subdivisions=1, elevate=0, sample_subdivisions=0, trim_samples=16, edges=true, trim=true) -> (Mesh, FormatInfo)`, `iga_sample(info; sample_subdivisions=0, …) -> (Mesh, FormatInfo)` and `iga_evaluate(info, patch, params; derivatives=0, trim_samples=16) -> (; points, fields, derivatives, normals, inside)` (`patch` 1-based, `params` a `(d, N)` matrix; absent parts are `nothing`) act on the NURBS model of a `read_with_info` handle (MFEM NURBS, CAD JSON, STEP, IGES); the returned `FormatInfo` writes back through `write_with_info`. See [isogeometric layer](/iga). `iga_bezier_extract(info, patch=1) -> Mesh` extracts one patch (1-based) of a NURBS model as VTK Bezier cells. `iga_remove_knots(info; direction=1, knots=Float64[], tolerance=0.0, patch=1, sample_subdivisions=0) -> (Mesh, FormatInfo, report)` removes knots from one patch within a tolerance; the report is a named tuple `(knots, requested, removed, num_removed)`. `iga_closest_point(info, points; patch=1) -> (; params, points, distances)` for the columns of the `(space_dim, N)` matrix `points`.
- `mesh_cad_surface(info; target_size, max_chordal_deviation=0.0, min_points_per_edge=0, tolerance=0.0, record_face_ids=true, edges=true, match_unreferenced_trims=true, strict=false, max_points=50_000_000, min_angle=0.0, smooth_iterations=0, smooth_method="laplacian", order=1, grading=0.0, curvature_deviation=0.0, cells_across_gaps=0.0, pole_rings=0, face_sizes=nothing, edge_sizes=nothing, background=nothing, background_array="size", metric="mean", virtual_edges=false, reparam_condition_number=0.0, model_tolerances=true, virtual_faces=true, lop_corners=false, metric_background=nothing, metric_array="", metric_error=0.0, untangle=false, quads="none") -> (; mesh, num_points, num_triangles, …, faces, warnings, angle_histogram, corners, virtual_edges, reparametrised, merged_faces, tolerance_uses, lopped_corners, num_untangled, num_quads, num_leftover_triangles, min_quad_scaled_jacobian, min_metric_angle)` triangulates the faces of a `cad_json`, `step` or `iges` handle into one conforming surface mesh; `faces` holds each face's 1-based index, `status` and `reason`. `min_angle` refines to a smallest angle on the surface and `smooth_iterations` smooths (`"laplacian"` or `"odt"`); the result adds `num_refinement_points`, `num_faces_below_bound`, `num_smoothed`, `min_input_angle_deg`, the 18 ten-degree bins of `angle_histogram` and the `corners` under 60 degrees and poles (1-based `face` and `point`). `order` 2 or 3 (v17.16.0) writes curved `triangle6` or `triangle10` elements whose nodes lie on the geometry, and `num_curved_straightened` counts those kept straight-sided. `curvature_deviation` and `cells_across_gaps` (v17.18.0) size the mesh by the model's curvature and gaps, `grading` bounds the size's growth and `pole_rings` grades the poles. `face_sizes` and `edge_sizes` (v17.19.0; a `Dict` or pairs of 1-based indices and sizes) and a `background` mesh with its point data `background_array` give sizes that join the same field, `metric="varying"` meshes each face in its surface's own metric and `virtual_edges` skips slivers of edges; each face adds `limited_by_edges` (1-based) and the result `virtual_edges`. `reparam_condition_number` (v17.20.0) meshes a face whose parameters stretch more than that in a flattening of its coarse mesh, `virtual_faces` meshes a sliver face with its tangent neighbour, `model_tolerances` accepts the gaps the model declares (both on by default since v19.0.0) and `lop_corners` lops acute corners ([Pav and Walkington 2005](./references.md#pav-and-walkington-2005)) in place of concentric shells; a `metric_background` mesh whose 9-component point data `metric_array` is a field's Hessian (or whose 1-component one is the field itself, its Hessian then taken), with the target interpolation error `metric_error`, sizes the triangles by an anisotropic metric at any order (roadmap 6.10.2; `min_metric_angle` is the least corner angle in the metric, 0 without one); `untangle` (order 2 or 3) untangles folded curved elements on the faces' own nodes, quads' included (6.6.3) and `quads` (`"none"`, `"dominant"`, `"all"`) recombines the triangles into quads (6.8), `order` 2 or 3 writing curved `quad9` or `quad16` cells (`"all"` takes no `virtual_edges`), pairing them by `quad_pairs` (`"matching"`, the default maximum-weight matching, or `"greedy"`, 6.8.1); the result adds `reparametrised` (`face`, `condition_number`, `condition_number_disc`, `taken`, `method`, `reason`), `merged_faces` (`sliver`, `host`, `width`, `edges`, `merged`, `reason`) , `tolerance_uses` (`edge`, `declared`, `gap`, `where`) and `lopped_corners` (`face`, `point`, `angle_deg`, `lfs0`, `lop_radius`, `turning_deg`, `stated_bound_deg`, `num_forced`, `min_forced_deg`, `within_two_radii`, `guaranteed`, `reason`), every index 1-based. See [mesh generation from CAD](/mesh_cad).
- `fit_cad(mesh; step_path="", tolerance=0.0, exact_edges=true, types=("plane", "sphere", "cylinder", "cone", "torus"), mesh_deflection=0.0, max_demotion_rounds=8, freeform=true, freeform_degree=3, freeform_max_control=64, freeform_split=true, fillets=true, threads=true, merge_faces=true, backend="auto", refine_segmentation=false, max_refine_iterations=10, refine_epsilon=1e-3, normal_weight=1.0, allow_merge=true, allow_split=true, ransac_seed=0x6d657368696f2b2b, refine_tolerance=1e-3, relative_tolerance=true, freeform_general=false, freeform_tolerance=0.0, freeform_smoothing=1e-12, max_freeform_poles=40, max_freeform_iterations=30, max_freeform_splits=2, sew_tolerance=0.0, extend_surfaces=false, snap_junctions=false, face_deviation=false, freeform_mode="legacy", freeform_parameterization="auto", extraordinary_vertex="g1x", local_refine="knots", freeform_g1_tolerance_deg=1.0, freeform_max_control_points=400, layout_target_patch_size=0.1, layout_max_valence_deviation=2, resegment_rounds=2, layout_snap_to_features=true, validate_by_surface_sampling=true, constrain_primitives=false, validation_report=false, validation_acceptance=false, freeform_fit_schedule="legacy", freeform_objective="default", kinematic_surfaces=false, freeform_g1_solve="sweeps") -> (; mesh, backend, valid, closed, tolerance, volume, skin_volume, volume_ratio, max_deviation, num_faces, num_plane, num_sphere, num_cylinder, num_cone, num_torus, num_bspline, num_faceted_faces, num_patches, num_demoted, num_exact_edges, num_approx_edges, num_solids, num_split_patches, num_fillet, num_helical, num_variable_fillet, num_blend, num_rounded_thread, num_vertex_blend, num_chamfer, num_conic_blend, num_tapered_thread, num_variable_pitch_thread, refined, refinement_kept, refine_iterations, num_refine_splits, num_refine_merges, initial_explained_area_fraction, explained_area_fraction, num_freeform_general, num_freeform_refinements, avg_freeform_poles, num_extended_edges, num_snapped_junctions, hausdorff_max, hausdorff_rms, brep_checked, freeform_mode, facet_area_fraction, num_freeform_adaptive, num_network_patches, num_network_edges, num_extraordinary_vertices, num_resegmented, num_escalations, max_g1_angle_deg, max_freeform_distance, rms_freeform_distance, num_face_records, num_constrained_primitives, num_constraint_groups)` — the fitted patches as a CAD solid with analytic faces (and, for the patches no primitive explains, rolling-ball fillet and blend faces with `fillets`, helical thread faces with `threads` and, with `freeform`, B-spline faces, a patch folding over every flattening split into pieces with `freeform_split`), written as STEP to `step_path` when given; `backend` `"occt"` needs a library built with OpenCASCADE, which `has_occt()` reports, and throws a `MeshioError` naming `-DMESHIOPLUSPLUS_WITH_OCCT=ON` otherwise, `"native"` writes the fitted primitives as analytic STEP faces with no CAD kernel, and `"auto"` picks OpenCASCADE when present; `backend` in the result names the one that ran. Since v17.11.0, `refine_segmentation=true` first refines the patches as `refine_patches` does (through `mio_fit_cad2`), with `refine_tolerance` (relative while `relative_tolerance`), `normal_weight`, `refine_epsilon`, `max_refine_iterations`, `allow_split`, `allow_merge` and `ransac_seed`; `refined` says whether it ran, `refinement_kept` whether the solid was built from the refined patches (the OpenCASCADE backend also builds it from the patches as given and keeps the better), and the refinement's counts and explained area shares are zero when it did not. `freeform_general=true` tries a patch the plane and cylinder freeform fit leaves unexplained as a general B-spline face (`freeform_tolerance`, `freeform_smoothing`, `max_freeform_poles`, `max_freeform_iterations`, `max_freeform_splits`; `num_freeform_general`, `num_freeform_refinements` and `avg_freeform_poles` report it), and, OpenCASCADE only, `sew_tolerance` (0: the tolerance) sets the sewing tolerance, `extend_surfaces` extends freeform surfaces past their patches (`num_extended_edges`), `snap_junctions` places the corners where analytic faces meet by least squares (`num_snapped_junctions`) and `face_deviation` measures each face against the skin (`hausdorff_max` and `hausdorff_rms`, `NaN` when not measured, and the `fit_cad:face_hausdorff` / `fit_cad:face_rms` field data); `closed` says whether every shell is closed. Since v17.12.0 the [freeform modes](/fit_cad#freeform-modes) go through `mio_fit_cad3`: `freeform_mode` (`"legacy"`, `"adaptive"`, `"network"` or `"auto"`), `freeform_parameterization` (`"auto"`, `"projection"`, `"lscm"`, `"harmonic"`), `extraordinary_vertex` (`"g0"`, `"g1"`, `"g1x"`, `"g1xx"`) and `local_refine` (`"knots"`, `"thb"`) as strings, an unknown one an `ArgumentError`, with the layout and budget keywords above; the result always carries `brep_checked`, `freeform_mode`, `facet_area_fraction` (the share of the area left on facet faces), the network and escalation counts, `max_g1_angle_deg`, the freeform distances and `num_face_records`, and outside `"legacy"` the mesh carries the face records as `fit_cad:face_table` field data (one row per patch tried as a surface). `constrain_primitives` fits related primitives together on either backend ([constrained primitives](/fit_cad#constrained-primitives)), counted by `num_constrained_primitives` and `num_constraint_groups`; `validation_report` and `validation_acceptance` (off) are the [validation report](/fit_cad#validation-report) (unreleased), whose measures the result carries as `validation_reported`, `cad_to_mesh_max`, `cad_to_mesh_p95`, `cad_to_mesh_p99`, `mesh_to_cad_max`, `mesh_to_cad_p95`, `mesh_to_cad_p99`, `normal_deviation_max_deg`, `normal_deviation_p95_deg`, `step_round_trip_checked`, `step_round_trip_valid`, `step_round_trip_volume_ratio` and `total_freeform_control_points` (NaN and false unmeasured); `freeform_fit_schedule` (`"legacy"`, `"continuation"`) and `freeform_objective` (`"default"`, `"pdm"`, `"tdm"`, `"sdm"`) are [the fit's schedule and objective](/fit_cad#the-fit-s-schedule-and-objective); `kinematic_surfaces` first tries a patch no primitive explains as a [kinematic surface](/fit_cad#kinematic-surfaces) (unreleased), counted in `num_extrusion`, `num_revolution` and `num_kinematic_helical`; `freeform_g1_solve` (`"sweeps"`, `"coupled"`) is the [coupled G1 solve](/fit_cad#the-coupled-g1-solve), with `max_g1_angle_away_deg`, `max_g1_angle_at_ev_deg` and `num_coupled_regions`. See [fit CAD](/fit_cad).
- `load_plugins(paths)` loads [provider plugins](cpp_api.md#providers-and-plugins), the OpenCASCADE, Netgen and MMG backends as shared libraries, from `:`-separated libraries and directories (`;` on Windows) and returns how many registered; probe with `has_occt()`, `has_netgen()` and `has_mmg()`. Not on Windows.
- `hausdorff_distance(a, b; face_samples=0, region_a="", region_b="") -> (; distance, a_to_b, b_to_a, mean_a_to_b, rms_a_to_b, mean_b_to_a, rms_b_to_a, num_samples_a, num_samples_b, worst_point_a, worst_point_b)`. See [Hausdorff distance](/hausdorff).
- `mass_properties(mesh; density=1.0, density_array="", region="", thickness=0.0, about=:centroid) -> (; kind, total, regions, warnings)` — mass, centre of mass and inertia of a volume mesh, a closed surface or (with `thickness > 0`) a shell; `total` and each of `regions` is a named tuple of `name`, `num_cells`, `measure`, `mass`, `centre`, `inertia` (`xx yy zz xy yz zx`), `principal_moments`, `principal_axes` (a 3x3 matrix, one axis per column) and `gyration_radii`. See [Mass properties](/mass_properties).
- `cast_rays(mesh, origins, directions; max_distance=0.0, region="") -> (; hit, distance, point, normal, cell, num_hits)` — the nearest surface hit of each column of the `3 x n` matrix `origins` (`directions`: `3 x n`, or three numbers for every ray); `cell` is the 1-based input cell hit, `0` on a miss. `locate_points(mesh, points; tolerance=1e-12) -> (; cell, nodes, barycentric, num_located)` — the cell containing each column of `points`, with `nodes` and `barycentric` as `4 x n` (1-based ids, `0` for none). See [Ray casting and point location](/ray_queries).
- `filter_points(mesh; statistical_k=0, std_ratio=1.0, radius=0.0, min_neighbors=4, voxel_size=0.0, min_distance=0.0) -> (; mesh, point_map, num_removed, warnings)` — statistical and radius outlier removal, voxel and Poisson-disk thinning of a point cloud; `point_map` is 1-based, `num_removed` a named tuple `(statistical, radius, voxel, poisson)`. See [Point-cloud conditioning](/filter_points).
- `edit_regions(mesh, op, inputs; output="", kind=nothing, dim=nothing, tag=nothing, keep_inputs=true) -> Mesh` (`op` one of `:union`, `:intersection`, `:difference`, `:rename`, `:retag`, `:delete`) and `remove_region!(mesh, index)` (1-based). See [editing regions](/regions#editing-regions).
- `region_adjacency(mesh; regions=nothing) -> Mesh` returns conforming shared facets between Cell regions, falling back to multiple cell blocks when fewer than two Cell regions exist — see [region adjacency](/region_adjacency).
- `find_interface(mesh_a, region_a, region_b; mesh_b=nothing, mode=:conforming, master=:a, gap_tolerance=0, angle_tolerance=30, overlap_tolerance=0) -> (; mesh, report)` returns the master facets and source Side entries; `contact_pairs(slave, slave_points, master_cells; master_mesh=nothing, tolerance=0, require_complete=false)` returns copied point/facet projections; `split_interface(mesh, side; add_cohesive=false)` duplicates the incident-cell fans. Point and global cell ids are 1-based; local facet/subfacet ordinals remain 0-based. See [interfaces and contact](/region_adjacency).
- `match_periodic_nodes(mesh, slave, master; translate=nothing, matrix=nothing, atol=1e-8, require_complete=true) -> (; slave, master, unmatched, num_fixed, max_residual)` — 1-based node ids; `matrix` is 16 numbers, row-major. See [periodic node pairs](/periodic).
- `geodesic_distance(mesh, sources=Int[]; source_region="", time_factor=1.0, tolerance=1e-10, max_iterations=0, intrinsic_delaunay=false) -> (; mesh, num_sources, num_unreached, num_degenerate, max_distance, time_step, heat_iterations, poisson_iterations, converged)` — the heat-method surface distance from 1-based source points, as `geodesic:distance` point data. See [geodesic distance](/geodesic).
- `parameterize(mesh; padding=0.02, max_depth=8, max_stretch=2.0, method=:lscm, slim_iterations=20, pack_method=:shelf) -> (; mesh, num_charts, num_flipped, stretch, packing_efficiency, num_seam_points, distortion)` — a UV atlas of a triangle surface: `uv` point data, the surface split at its seams (`parameterize:parent_point`, 0-based); `method=:slim` stretches less, `pack_method=:skyline` fills the square better — see [parameterize](/parameterize).
- `deform_arap(mesh, handle_points=Int[], handle_positions=zeros(0, 3); handle_array="", fixed_region="", fixed_points=Int[], max_iterations=25, tolerance=1e-5, spokes_and_rims=true) -> (; mesh, num_nodes_moved, max_displacement, num_inverted, num_handles, num_fixed, num_free, iterations, converged, energy)` — move some points (1-based) and let the rest follow rigidly. See [ARAP deformation](/deform_arap).
- `deform_cage(mesh, cage, cage_deformed; coordinates=:mean_value) -> (; mesh, num_nodes_moved, max_displacement, num_inverted, num_outside)` — carry a mesh along from a closed cage to its deformed twin (`:mean_value` or `:green`). See [cage deformation](/deform_cage).
- `intrinsic_delaunay(mesh; max_flips=0) -> (; laplacian, mass, num_flips, num_interior_edges, num_boundary_edges, num_fixed_edges, num_negative_before, num_negative_after, min_cotan_weight_before, min_cotan_weight_after, num_degenerate, converged)` — the cotangent Laplacian and lumped mass over the intrinsic Delaunay triangulation; `mesh_operator`, `geodesic_distance`, `laplacian_eigenmodes` and `spectral_descriptors` take `intrinsic_delaunay=true`. See [intrinsic Delaunay](/intrinsic_delaunay).
- `laplacian_eigenmodes(mesh; num_modes=10, tolerance=1e-8, max_iterations=0, intrinsic_delaunay=false) -> (; mesh, iterations, max_residual, converged, num_degenerate)` — the lowest Laplace–Beltrami eigenpairs, as `laplacian:modes` point data and `laplacian:eigenvalues` field data. See [eigenmodes](/eigenmodes).
- `morph(mesh, array; fix_boundary=true, constrained_array="", stiffening=1.0, steps=1, allow_inverted=false, tolerance=1e-10, max_iterations=0) -> (; mesh, num_constrained, num_free, num_inverted, iterations, max_displacement, converged)` — boundary-driven morphing by harmonic extension. See [morphing](/morph).
- `untangle(mesh; fix_boundary=true, rings=2, smooth=false, max_sweeps=100) -> (; mesh, num_inverted_before, num_inverted_after, min_quality_before, min_quality_after, sweeps, moves)` — repair inverted tetrahedra and hexahedra. See [untangling](/untangle).
- `prepare_metric(mesh, arrays; output="metric", target_vertices=0.0, norm=2.0, hmin=0.0, hmax=0.0, gradation=0.0, max_sweeps=100) -> (; mesh, complexity_before, complexity_after, num_graded, sweeps)` — intersect, normalise, clamp and grade metric fields. See [metric toolbox](/metric).
- `convert_coordinates(mesh; system="cylindrical", axis=(0.0, 0.0, 1.0), origin=(0.0, 0.0, 0.0), reference=(1.0, 0.0, 0.0), arrays=String[], inverse=false, record_coordinates=true) -> (; mesh, num_arrays, num_singular)` — `coords:<system>` point data and the named vector/tensor arrays in cylindrical or spherical components. See [coordinates](/coordinates).
- `convex_hull(mesh; dimension=0) -> (; mesh, dimension, num_vertices, num_facets, area, volume, perimeter)` and `delaunay_2d(mesh; max_size=0, min_angle=0, alpha=0, constraints=false, max_points) -> (; mesh, num_triangles, num_duplicates, num_boundary, ...)` and `delaunay_3d(mesh; alpha=0) -> (; mesh, num_tetrahedra, ...)` — the convex hull of the points (extreme points with `hull:point_id`, 0-based), their Delaunay triangulation in `x, y`, refined and trimmed when asked, and their Delaunay tetrahedra. See [hull](/hull).
- `estimate_normals(mesh; k=16, orientation="consistent", viewpoint=(0.0, 0.0, 0.0), record_variation=false) -> (; mesh, num_degenerate, num_components)` — normals of a point cloud by local plane fits, as `normals` point data. See [point-cloud normals](/point_normals).
- `reconstruct_surface(mesh; normals="normals", k=8, cell_size=0.0, resolution=0, max_distance=0.0, estimate_normals=true, normals_k=16, max_cells=20_000_000, method=:tangent_plane, depth=8, point_weight=4.0, samples_per_node=1.5, radii=Float64[]) -> (; mesh, num_samples, spacing, cell_size, max_distance, num_lattice_points, num_undefined, num_triangles, num_components, estimated_normals, depth, num_leaves, iso_value, num_unused, largest_radius)` — a triangle surface through an oriented point cloud; `method=:screened_poisson` closes it, `:ball_pivoting` joins the samples themselves. See [surface reconstruction](/reconstruct_surface).
- `register_rigid(source, target; method="point_to_point", max_iterations=50, tolerance=1e-10, max_distance=0.0, initial=nothing, symmetric_check=false, symmetric_tolerance=0.05, source_region="", target_region="", adaptive_trim=0.0) -> (; matrix, initial_rms, rms, iterations, num_pairs, converged, num_rejected, candidate_rms, chosen_candidate, warnings)` — rigid registration by iterative closest points; `matrix` is 4 × 4, `initial="auto"` the global start, `chosen_candidate` 0-based. See [rigid registration](/registration).
- `register_landmarks(source_points, target_points; weights=nothing) -> (; matrix, residuals, rms)` — the weighted Horn solve on picked `n × 3` points. See [landmarks](/registration#landmarks).
- `find_symmetry_plane(m; seed=nothing, tolerance=0.0, min_share=0.9, max_samples=4000, max_iterations=50) -> (; origin, normal, rms, share, tolerance, chosen_candidate)` — see [the symmetry plane](/registration#the-symmetry-plane).
- `auto_align(m; angle_tolerance=10.0, subdivisions=3, region="", rotate_vector_data=false) -> (; mesh, matrix, mode, primary, secondary, share, face_share, axis_share, opening_area)` — see [auto-align](/registration#auto-align-from-the-scan-alone).
- `adjacency(mesh; kind="node") -> (; indptr, indices)` — the node (`"node"`), FEM-sparsity (`"clique"`) or facet-sharing cell (`"cell"`) graph in CSR form, both arrays **1-based** (a `SparseMatrixCSC`'s `colptr`/`rowval` layout); `write_graph(path, mesh; kind="node", format=nothing) -> (; num_vertices, num_edges, max_degree)` writes it as a METIS `.graph` or Scotch `.grf` file. See [adjacency graphs](/adjacency).
- `multiscale_graph(mesh; num_levels=3, coarsening="bistride", kind=nothing, ratio=0.25, edge_features=true, world_radius=0) -> (; levels, world_edge_index, world_edge_features)` — the mesh's graph and its coarsenings, the finest first. Each level is a named tuple of `points` (`d × n`), `edge_index` (`e × 2`, **1-based**), `edge_features` (`(d + 1) × e`), `ids`, `indptr`, `indices` and `weights`, `nothing` where absent; see [multiscale graphs](./proximity_graphs.md#a-mesh-s-whole-hierarchy-multiscale-graph).

## Math on meshes

The operations of [metric from an error](/error_metric), [vortex criteria](/vortex_criteria), [vector field topology](/vector_field_topology), [exterior calculus](/dec_operators), [mortar interfaces](/mortar_interface) and [modal decomposition](/modal_decomposition); each page has the options, the report and the arrays written. `estimate_error` takes the method `spr` ([patch recovery](/error#patch-recovery-spr)).

- `error_metric(mesh, array, target_vertices; norm=2.0, hmin=0.0, hmax=0.0, gradation=0.0, output="metric", overwrite=false)` — size a mesh from a field's recovered Hessian: a named tuple of `mesh` and the report.
- `vortex_criteria(mesh, velocity; criteria=String[], method="green-gauss", location="cell", viscosity=1.0, wall_regions=String[], wall_facets=false, overwrite=false)` — vortex criteria and wall shear stress: a named tuple of `mesh` and the report.
- `vector_field_topology(mesh, array; tolerance=1e-10, max_iterations=50, merge_tolerance=1e-06, center_tolerance=0.01, offset=0.001, max_length=2.0, max_steps=0, separatrices=true)` — critical points and separatrices of a vector field: a named tuple of `mesh` and the report.
- `helmholtz_hodge(mesh, array; location="point", star="cotan", tolerance=1e-13, overwrite=false)` — helmholtz-Hodge decomposition: a named tuple of `mesh` and the report.
- `sequence_pod(seq, field; location="point", num_modes=10, method="auto", oversampling=10, power_iterations=1, seed=0, max_snapshots=64, subtract_mean=true, mass_weighted=true)` — proper orthogonal decomposition of a sequence: a named tuple of `mesh` and the report.
- `sequence_dmd(seq, field; location="point", rank=0, tolerance=1e-10, delays=1, sparsity=0.0, time_step=0.0, method="auto", oversampling=10, power_iterations=1, seed=0, max_snapshots=64, max_directions=64, subtract_mean=false, mass_weighted=true)` — dynamic mode decomposition of a sequence: a named tuple of `mesh` and the report.
- `mortar_interface(slave, master; slave_region="", master_region="", basis="dual", max_gap=0.0, normal_angle=45.0, order=0, return_quadrature=false)` — mortar matrices between two non-matching surfaces: a named tuple of `p`, `d`, `m`, `quadrature` and the report.
- `dec_operators(mesh; star="cotan", positive=false)` — a named tuple of `dim`, `edges` and `faces` (one column each, **1-based**), `d0`, `d1`, `d2` as `mesh_operator` returns its matrices, `star0` to `star3`, `num_clamped` and `num_degenerate`.

## Curved cells, sweeps and clean-up

The operations of [curved cells](/untangle_curved), [sweeps along a rail and lofts](/sweep_path), [swept hexahedra](/sweep_hex), [quad clean-up](/clean_quads) and [pillowing](/pillow_hex); each page has the options, the report and the arrays written.

- `check_curved_jacobian(mesh; attach=true, tighten=false, max_parts=4096)` — prove that curved cells are valid everywhere: a named tuple of `mesh` and the report.
- `untangle_curved(mesh; fix_boundary=true, frozen=nothing, move_corners=true, target=0.1, max_iterations=100, rings=1)` — untangle curved cells until they are proved valid: a named tuple of `mesh` and the report.
- `sweep_path(mesh, rail; smooth_rail=false, subdivisions=0, scale_start=1.0, scale_end=1.0, twist=0.0, closed=false, cap_ends=true, up=(0.0, 0.0, 0.0), in_place=false, allow_folded=false, record_layers=false, max_cells=20000000)` — sweep a surface or a curve along a curved rail: a named tuple of `mesh` and the report.
- `loft(sections; subdivisions_per_span=4, interpolation="catmull-rom", closed=false, cap_ends=true, allow_folded=false, record_layers=false, max_cells=20000000)` — join matching sections into a volume: a named tuple of `mesh` and the report.
- `sweep_hex(mesh; source="source", target="target", wall="", copy_target=false, untangle=true, record_layers=false, max_cells=20000000)` — fill a sweepable solid with hexahedra and wedges: a named tuple of `mesh` and the report.
- `clean_quads(mesh; doublets=true, flat_corners=true, valence=true, feature_angle=30.0, flat_corner_angle=165.0, min_quality=0.2, max_iterations=20)` — mend the connectivity of a quad surface: a named tuple of `mesh` and the report.
- `pillow_hex(mesh; region="", thickness=0.3, iterations=3, rings=4, hold_interfaces=true, record_layer=false)` — insert a sheet of hexahedra under a skin: a named tuple of `mesh` and the report.

A rail is a mesh of lines or a `3 x n` matrix, one column per point, `sections` a vector of meshes, and `frozen` one entry per point.

## 3D Tiles

`tile` writes a surface, or a volume's skin, as an [OGC 3D Tiles](/tile) directory: a level-of-detail pyramid that viewers stream. It returns a report, not a mesh.

- `tile(mesh, directory; max_triangles=65536, max_depth=20, feature_angle=30.0, scale=1.0, up_axis="z", fields=true, normals=true, arrays=String[], overwrite=false, compression="none")` — a named tuple of the report and `warnings`.

## v10.9.0 additions

- `hessian(mesh, array; method=:green_gauss, location=:cell, output="", overwrite=false) -> (; mesh, num_skipped, num_fallback)` — the Hessian (second derivative) of a **scalar point-data** field, [`gradient`](@ref)'s companion one order further. A composition of TWO `gradient` calls, not a new numerical kernel: the field is differentiated once (point location), then that `(n, 3)` gradient is differentiated again with the default `:gradient` operator, producing `(n, 9)` — the flattened row-major 3x3 Hessian, `H[i,j]` at index `i*3+j`. `method` is forwarded to BOTH internal passes. See [`doc/hessian.md`](hessian.md).

A field that is at most LINEAR has an exactly zero Hessian everywhere — the one mesh-shape-independent guarantee. For a genuinely quadratic field the composition is exact on a structured/symmetric mesh away from its own boundary and a good, standard, but genuinely approximate curvature estimate on an irregular mesh. Input must have exactly one component — a vector field's Hessian is a separate quantity per component.

A curvature-driven refinement indicator needs no new function: `norm(...)` in [`data_calc`](@ref) on the 9-component output is exactly its Frobenius norm, ready for [`refine`](@ref)'s `where` selector.

`hessian` shadows nothing in `Base`, so unlike `read`/`write`/`split` it is exported.

## v10.8.0 additions

- `data_integrate(mesh, names=String[])` — cell-measure-weighted total/mean of one or more `cell_data` arrays, [`gradient`](@ref)'s integration counterpart (`gradient` differentiates a field, this integrates one), returning a `Vector{NamedTuple}` with `name`, `num_components`, `domain` (`num_cells`, `num_skipped`, `components` — a vector of `(total, mean, domain_measure, num_nan)` NamedTuples) and `regions` (the same shape, one per named Cell region present). See [`doc/field_integration.md`](field_integration.md).

Every sum is weighted by `|measure(cell)|`; a cell whose measure is not computable, or a component whose value is non-finite, is excluded from that component's numerator **and** denominator, never given a fallback weight of 1. Regions are not a partition: a cell in two regions contributes fully to both. A `point_data`-only name throws a `MeshioError` naming `data_point_to_cell` as the fix.

`data_integrate` shadows nothing in `Base`, so unlike `read`/`write`/`split` it is exported.

## v10.5.0 additions

- `project_to_cad(mesh, info; face_array="cad:face", edge_array="cad:edge", max_distance=0.0, trim_samples=16)` — moves a mesh's points back onto the CAD model `info` it was made from, by the `cad:face` and `cad:edge` cell data `mesh_cad_surface` writes; returns `(; mesh, num_projected, num_on_edges, num_on_curves, num_corners, num_ambiguous, num_too_far, num_failed, num_outside_trim, max_move, outside_trim)`, `outside_trim` 1-based and `num_on_curves` the points on edges put onto the edge's own 3-D curve. See [`doc/project_to_cad.md`](project_to_cad.md).
- `boundary_layer(mesh; first_height, num_layers=3, growth=1.2, reverse=false, collision_fraction=0.45, smooth_iterations=5, max_shrink=6, collapse="points", normal_smooth_iterations=0, front_check=true)` — grows prismatic layers from a triangle and quad surface along its most normal normals, a folding point's layers halved and collapsed (`collapse="points"`) or its top layer dropped (`"layers"`); returns `(; mesh, num_cells, num_wedges, num_hexahedra, num_pyramids, num_tetrahedra, num_shrunk, num_collapsed, num_not_visible, num_fewer_layers, num_front_crossings, min_scaled_jacobian, min_thickness, max_thickness, cap_closed)`. See [`doc/boundary_layer.md`](boundary_layer.md).
- `extrude(mesh; direction=(0.0, 0.0, 1.0), num_layers=1, ratio=1.0, offsets=nothing, record_layers=false, max_cells=20_000_000)` and `revolve(mesh; axis=(0.0, 1.0, 0.0), axis_point=(0.0, 0.0, 0.0), angle=360.0, num_layers=16, tolerance=1e-9, record_layers=false, max_cells=20_000_000) -> (; mesh, num_cells, num_hexahedra, num_wedges, num_pyramids, num_tetrahedra, num_quads, num_triangles, num_flipped, num_on_axis, min_scaled_jacobian, full, warnings)` — a surface swept into a volume (or a curve into a surface) along a vector or around an axis; the struct mirrors are size-checked by `_check_abi_layout`. See [sweeps](extrude.md).
- `mirror(mesh; origin=(0.0, 0.0, 0.0), normal=(1.0, 0.0, 0.0), keep_original=false, weld=true, tolerance=1e-9, reflect_vector_data=false) -> (; mesh, num_flipped_cells, num_points_on_plane, num_dropped_cells, num_dropped_sides, warnings)` — a reflection with every cell right side out. See [mirror](mirror.md).
- `find_intersections(mesh, other=nothing; region="", region_other="", segments=true, max_pairs=0) -> (; mesh, other, segments, pairs, num_pairs, num_triangle_pairs, num_coplanar, num_segments, num_cells_a, num_cells_b, truncated, clean, warnings)` — self-intersections of a surface, or where two meet, by exact triangle–triangle tests; `pairs` is a `2 x n` matrix of 1-based global cell ids. See [intersections](find_intersections.md).
- `thickness(mesh, other=nothing; direction="auto", max_distance=0.0, threshold=0.0, region="", region_other="", method="ray", cone_angle=15.0, cone_rays=16, two_sided=false, max_normal_deviation=90.0) -> (; mesh, direction, method, num_cells, num_hit, num_missed, num_below, min, max, mean, p2, p95, min_cell, min_point, max_distance, warnings)` — wall thickness (inward) or clearance (outward) per facet by a ray along its normal, or by the sphere or cone method; `min_cell` is 1-based. See [thickness](thickness.md).
- `slice(mesh, origin, normal; record_parent_ids=false, chain=false, min_length=0.0)` and `sections(mesh, direction, offsets; min_length=0.0, record_parent_ids=false)` — the planar cross-section, and with `chain` a surface's section walked into polylines; `sections` merges the chained sections at parallel planes. See [chained sections](slice.md#chained-sections).
- `fit_curves(sections; tolerance=0.0, snap_angle=0.0, normal=nothing, min_arc_points=4, min_arc_sweep=5.0) -> (; mesh, pieces, frames, num_lines, num_arcs, num_circles, max_residual, tolerance, warnings)` — lines, arcs and circles from chained sections. See [fit curves](fit_curves.md).
- `silhouette(m, normal=(0, 0, 1); clearance=0.0, round_angle=180.0, arc_segments=64, extrude=false, region="", merge_tolerance=1e-9) -> (; mesh, num_loops, num_outer, num_holes, num_triangles, area, perimeter, min_height, max_height, warnings)` — the outline of a part along a direction, offset or a prism. See [silhouette](silhouette.md).
- `write_step_elements(path, m; patches=Int64[], segments=64) -> (; num_planes, num_spheres, num_cylinders, num_cones, num_tori, num_skipped, warnings)` — fitted primitives as exact STEP geometry. See [STEP elements](formats/step.md#elements).
- `remove_islands(m; connectivity="edge", min_diagonal=0.01, min_area=0.0, min_cells=0, relative=true, dry_run=false) -> (; mesh, num_components, num_removed, num_cells_removed, num_points_removed)`, `flip_normals(m; region="") -> (; mesh, num_flipped)` and `clip(m, origin, normal; keep_below=true, cap=true) -> (; mesh, num_kept, num_split, num_cap_triangles, num_loops, num_open_chains, warnings)` — scan editing. See [remove islands](remove_islands.md), [flip normals](flip_normals.md) and [clip](clip.md).
- `profile_solid(sketch, features; step_path="", scan=nothing, provider="", deflection=0.0) -> (; mesh, volume, area, num_faces, valid, warnings)` — a profile solid through OpenCASCADE, the features as text. See [profile solids](profile_solid.md).
- `face_support(solid, scan; tolerance=0.0, measured_share=0.9, inferred_share=0.1, hole_data="repair:hole")`, `fit_cad_iterate(scan; step_path="", part_class="any", ...)` and `constrain_primitives(m; force=(), forbid=(), ...)` — closing the reverse-engineering loop. See [closing the CAD loop](fit_cad_loop.md) and [constraining primitives](constrain_primitives.md).
- `recognize_holes(skin; solid=nothing, tolerance=0.0, angle_tolerance=1.0)` — the holes of a fitted skin and the grids and bolt circles they make, as named tuples; pattern and member indices are 1-based. See [recognising holes](recognize_holes.md)
- `offset_surface(m, distance; smooth_iterations=0)`, `thicken(m, thickness; side="inward", smooth_iterations=0)` and `hollow(m, wall; smooth_iterations=0) -> (; mesh, num_not_visible, num_clamped, num_folded, num_rim_quads, max_move, warnings)` — offset, thicken and hollow. See [offset](offset_surface.md).
- `measure(m, spec) -> (; mesh, num_elements, num_dimensions, num_tolerances, num_fail, report_json, warnings)`, `align_datums(m, primary, secondary; origin="") -> (; mesh, matrix)` and `measure_element_primitive(m, name) -> (; type, params)` — elements, dimensions and GD&T tolerances. See [measure](measure.md).
- `deviation(scan, reference; tolerance=0.0, bins=20, range=nothing, max_normal_angle=90.0, reference_region="")` and `deviation(scan, type, params; tolerance=0.0, bins=20, range=nothing)` -> `(; mesh, num_points, num_measured, min, max, mean, rms, sigma, percentiles, histogram_edges, histogram_counts, num_outside_range, share_within, suggested_range, num_without_normal, warnings)` — the signed deviation of every scan point from a reference surface or a fitted primitive (`"plane"` to `"torus"`, ten `fit:patch_params` entries); see [deviation](/deviation).
- `deviation_regions(mesh, tolerance; field="deviation:distance", prefix="deviation:", min_area=0.0)` -> `(; mesh, regions, num_excess, num_missing, num_dropped, warnings)`, each region `(; name, sign, num_cells, area, extreme, mean, volume, centroid, bounds)` — the connected excess and missing-material regions beyond a tolerance; see [deviation](/deviation#excess-and-missing-material).
- `exaggerate(mesh; field="deviation:distance", scale=10.0, clamp=0.0, smooth_fraction=0.01)` -> `(; mesh, clamp, radius, num_moved, warnings)` and `colorize(mesh, field; cmap="viridis", vmin=nothing, vmax=nothing, symmetric=false, steps=0, nan_color="#808080", component=nothing)` -> `(; mesh, vmin, vmax, location)`; see [deviation](/deviation#exaggerated-maps) and [colorize](/colorize).
- `tetrahedralize(mesh; backend="auto", max_size=0.0, max_volume=0.0, grading=0.3, optimize_steps=3, max_cells=50_000_000, face_array="cad:face", post_optimize=false, strict_boundary=false, resolve_intersections=false, split_surface=false)` — fills a closed, manifold, consistently oriented triangle surface with tetrahedra, one region per shell: through Netgen its triangles and points kept exactly, through the native octree backend its boundary fitted within `hausdorff_to_surface`; returns `(; mesh, num_tetrahedra, num_points, num_new_points, num_regions, num_boundary_triangles, boundary_preserved, hausdorff_to_surface, min_dihedral_deg, max_dihedral_deg, volume, backend, num_boundary_points_added, boundary_subdivided, surface_changed, num_intersections_resolved, surface_deviation, num_flat_tetrahedra, num_forced_flat_tetrahedra)`. `backend="auto"` takes Netgen when `has_netgen()` and `"octree"` otherwise; `backend="netgen"` without it throws a `MeshioError` naming `MESHIOPLUSPLUS_WITH_NETGEN`. Any other name of `tetrahedralize_backends()` is a named mesher: `"tetgen"` and `"gmsh"` run those installed programs as separate processes, the surface kept (checked). See [`doc/tetrahedralize.md`](tetrahedralize.md).
- `remesh_quads(mesh; target_faces=0, backend="auto", sharp=false, boundary=true, adaptive=false, dominant=false, seed=0, max_cells=50_000_000)` — field-aligned quads through an installed QuadriFlow or Instant Meshes, run as a separate process; returns `(; mesh, num_quads, num_triangles, num_points, min_scaled_jacobian, mean_scaled_jacobian, hausdorff_to_surface, backend)`, and `remesh_quads_backends()` lists the remeshers installed. No remesher installed throws a `MeshioError` naming the programs. See [`doc/remesh_quads.md`](remesh_quads.md).
- `cut_level_set(mesh; level_sets=String[], planes=[], selection="", include_uncut=true, backend="auto", degree=2, triangulate=false, record_parent_ids=true)` and `cut_quadrature(mesh; ..., order=2)` — the part level sets select and quadrature on it, through CutCells ([level-set cutting](/cut)); `planes` are `(origin, normal)` pairs; `has_cutcells()` reports the backend, without which both throw a `MeshioError` naming `MESHIOPLUSPLUS_WITH_CUTCELLS`.
- `adapt(mesh; hsiz=nothing, size=nothing, metric=nothing, hmin=-1, hmax=-1, hausd=-1, hgrad=-1, hgradreq=-1, angle_detection=45.0, optim=false, ..., frozen=Int[], required=String[], local_params=Dict())` remeshes with [MMG](/mmg) and returns the mesh with the report (`status`, `library`, the counts in and out, `quality`); `frozen` is 1-based; it throws naming `MESHIOPLUSPLUS_WITH_MMG` without the backend (`has_mmg()`, `has_mmg_elas()`). `metric_from_hessian(mesh, hessian; error=1e-2, hmin=1e-3, hmax=1.0, output="metric")` makes its metric and needs no MMG. `discretize_levelset(mesh, level_set; isovalue=0.0, remove_small_components=nothing, materials=(), ...)` embeds a level set with MMG (`materials` as `(ref, split, ref_inside, ref_outside)` tuples), and `mesh_domain(boundary; hsiz=nothing, size=nothing, holes=(), ...)` triangulates the domain a line mesh bounds, adding `num_subdomains` and `num_holes` to the report; `move(mesh, displacement, moving; lagrangian=1, ...)` moves the `moving` regions' boundary by a displacement with MMG's Lagrangian mode (needs [`has_mmg_elas`](@ref)); all take `adapt`'s MMG keywords.
- `undo_green(coarse, fine)` — green-element undo: restores `fine`'s transitional (closure-only) cells back to their original parent, read verbatim from `coarse` — a **lookup, not a reconstruction**, since [`refine`](@ref) never renumbers or prunes points, so a green parent's exact connectivity and cell_data are already sitting, byte-for-byte, in `coarse` at the row `fine`'s `refine:parent_id` names. Returns `(; mesh, num_groups_undone, num_cells_removed)`. See [`doc/undo_green.md`](undo_green.md).
- `merge_partitions(pieces; drop_ghosts=true)` — the pieces of one decomposition merged back into one mesh: each piece's halo dropped (`partition:ghost`, or vtkGhostType's `DUPLICATECELL` bit) and the owned cells merged by `global:node_id`/`global:cell_id` (or the `partition:original_*` ids), with `partition:part` naming each cell's piece. Returns `(; mesh, num_pieces, num_ghost_cells)`. See [merge partitions](/merge_partitions).

A **two-mesh** operation, like [`interpolate`](@ref): `coarse` is the mesh a prior `refine(coarse, ...; record_hierarchy=true, record_levels=true)` call was run on, `fine` is that call's output — both flags are required, `record_hierarchy` alone does not imply `record_levels`. The six reserved `refine:*` arrays are always dropped from the output; only a single-pass (`levels=1`) hierarchy is supported, a deeper multi-level hierarchy being refused by name. Unlike `subdivide`/`agglomerate`, this operation has **no winding repair or discrete sign branch anywhere in it** — it is pure array bookkeeping, which on the Python side means it has a full numpy reference implementation rather than being C++-core-only (this binding always calls the installed C library either way).

`undo_green` shadows nothing in `Base`, so unlike `read`/`write`/`split` it is exported.

- `conservative_interpolate(source, target; arrays=String[], default_value=0.0, on_conflict="error")` — mass-preserving field transfer, [`interpolate`](@ref)'s sibling: conserves `sum(target value * target measure) == sum(source value * source measure)` over the region the two meshes share, a property `interpolate`'s pointwise sampling does not have. Both meshes are simplexified first, accepting ragged/polyhedron blocks for free. Unlike `interpolate`, an empty `arrays` means every source point_data **and** cell_data array. Output arrays are always Float64. Like `undo_green`, a **two-mesh** operation, and like `subdivide`/`agglomerate` this is C++-core only — the 3D clip kernel's discrete branches could disagree with a second implementation near a degenerate overlap, so there is no pure-Julia fallback either; the installed C library is always called. See [`doc/conservative_interpolate.md`](conservative_interpolate.md).

## v10.4.0 additions

- `agglomerate(mesh; target_group_size=8)` — polyhedral coarsening, the many-to-one counterpart to [`subdivide`](@ref): greedy seed-and-grow over the mesh's shared-face dual, absorbing face-adjacent neighbours by accumulated shared-face area until each group reaches `target_group_size` members, then emitting one polyhedron per group whose faces are exactly its external boundary — conserving volume exactly, since internal faces are simply dropped rather than re-triangulated. Returns `(; mesh, cell_map)`. See [`doc/agglomerate.md`](agglomerate.md).

Unlike every other opaque-result operation here, `cell_map` is a **single flat**, not block-indexed, 1-based array: an agglomerated cell's output index is a function of which group it joined, not which input block it came from, so `_result_map` (the same single-array reader `split`'s node map uses) reads it rather than `_result_cell_maps`. Like `subdivide`, there is no `point_map` — points are never pruned or renumbered, so `clean(mesh; remove_orphans=true)` is the documented follow-up for a minimal point set. A non-manifold input (a face shared by three or more cells) raises a `MeshioError` naming the face rather than guessing.

`agglomerate` shadows nothing in `Base`, so unlike `read`/`write`/`split` it is exported.

## v10.3.0 additions

- `subdivide(mesh; record_parent_ids=false)` — polyhedral refinement: one polyhedral child per face of every eligible 3D cell, connected to a new interior point, returning `(; mesh, cell_maps)`. Needs no per-type template table — tabulated types (reduced to corners for a quadratic variant) and existing polyhedron blocks are handled uniformly through the same `detail::cell_rings`/`orient_rings` machinery `gradient` uses — and is automatically conforming, unlike [`refine`](@ref). See [`doc/subdivide.md`](subdivide.md).

Unlike [`convert_cells`](@ref), there is no `point_map`: `subdivide` never prunes or renumbers an original point. `cell_maps[b]` is 1-based input cell → the index of its **first** child (one per face) in the corresponding output block, the same `FirstChild` shape `convert_cells` already uses for its own one-to-many splits.

`subdivide` shadows nothing in `Base`, so unlike `read`/`write`/`split` it is exported.

## v10.2.0 additions

- `estimate_error(mesh, array; method=:zz, marking=:none, marking_value=0.0, output="", marked="", overwrite=false)` — the Zienkiewicz-Zhu recovery-based error indicator of a **point-data** field, plus optional marking, returning `(; mesh, global_error, num_skipped, num_marked)`. A composition of `gradient` with the point↔cell averaging round trip, not a new kernel. See [`doc/error.md`](error.md).

`error:zz` is always attached; `error:marked` too when `marking` is not `:none`, so `refine`'s own `where` selector needs no change to consume it — `refine(mesh, where="error:marked > 0.5")`. Cells that cannot be evaluated read `NaN` in `error:zz` and `0` (never `NaN`) in `error:marked`, counted in `num_skipped` and excluded from `global_error`/`num_marked`.

- `error_size(mesh; target_error, error_array="error:zz", order=1.0, min_size=0.0, max_size=0.0, output="size", overwrite=false)` — a per-point size field from that per-cell indicator (roadmap 6.10.2) by the Zienkiewicz-Zhu adaptive procedure: with `N` cells evaluated, a cell of diameter `h` and indicator `eta` asks `h * (target_error / sqrt(N) / eta)^(1 / order)`, clamped to `[min_size, max_size]` (0: no bound), each point the least of its cells' (`NaN` where none is evaluated), written as point data `output`, what `mesh_cad_surface`'s `background` reads; returns `(; mesh, num_cells, num_skipped, num_clamped, min_size, max_size)`.

`estimate_error` and `error_size` shadow nothing in `Base`, so unlike `read`/`write`/`split` they are exported.

## v9.11.0 additions

- The [settings pipeline](pipeline.md): `run_pipeline_file(settings_path)` and `run_pipeline_json(json_text)` run a whole `settings.json` (read → operation chain → write; PascalCase ops/keys) through the C++ engine, and `pipeline_has_json()` reports the JSON parser, which every library has since v24. The flat ABI carries JSON text only; the structured run report is a recorded follow-up. All three are exported (none shadows `Base`).

## v9.10.0 additions

- `gradient(mesh, array; operator=:gradient, method=:green_gauss, location=:cell, output="", component=-1, overwrite=false)` — the gradient, divergence or curl of a **point-data** field, returning `(; mesh, num_skipped, num_fallback)`. See [`doc/gradient.md`](gradient.md).

Two spellings to note. `method` is given as an underscored symbol (`:green_gauss`, `:least_squares`) and translated to the C API's hyphenated name by the binding, because a Julia symbol cannot carry a hyphen. And `component` is negative for **every** component here — deliberately the opposite of `isosurface`, where negative means the row magnitude.

`gradient` shadows nothing in `Base`, so unlike `read`/`write`/`split` it is exported.

## v9.1.0 additions

- `ReadOptions(; lenient=true)` — see [`doc/selective_read.md`](selective_read.md).
- `ReadOptions(; piece=k)` — keep one piece of a partitioned file (VTKHDF partitions or composite blocks, or a [CGNS](/formats/cgns) file's bases, of which the default is the first): `0` is the first, negative counts from the end, `nothing` (the default) merges every piece into one mesh with one cell region per piece; out of range fails the read naming the piece count. See [`doc/selective_read.md`](selective_read.md#picking-a-piece).
- `ReadOptions(; drop_ghosts=true)` — remove the ghost cells (halo) of a partitioned `.pvtu`, `.pvtp` or `.pvd`: every cell with a `vtkGhostType` bit set, and the points only they used. `false` (the default) keeps them; every other reader ignores it. See [`doc/selective_read.md`](selective_read.md#dropping-ghost-cells).
- XDMF series: `flush!(s)`, `finalized(s)`, `XdmfSeries(path; mode=:append, auto_flush=false)`, and `write_data!(s, t, Dict("u" => values))` for writing a step from raw arrays with no `Mesh` in between. An `n x k` matrix is transposed on the way out, since Julia is column-major and the C ABI expects `k` components per entity row-major.

`flush!` is named with a bang for the same reason `finalize!` is: `Base.flush` means "flush this IO stream". 

## Format side channels

Gmsh `read_with_info` returns a `FormatInfo`; `gmsh_info(info)` copies `bounding_entities` (signed tags per 4.1 cell block) and `periodic` links `(entity, affine, node_pairs)`. `entity` is `(dimension, slave entity tag, master entity tag)` in raw file ids, `affine` has 0 or 16 coefficients, and `node_pairs` is `(2, N)` with **1-based point rows**, retaining ordering and duplicates. `write_with_info(mesh, info, path; format="gmsh")` or `"gmsh22"` restores the records. `close(info)` releases the handle, not the copies. Operations do not remap the channel; rebuild it after point/topology edits.

MDPA's `mdpa_info(info).submodelparts` entries contain `name`, `data`, `tables`, `geometry_ids` and `constraint_ids`. The last two lists retain original file ids, ordering and duplicates without Julia's point-index shift; mesh operations do not remap them. `write_with_info` restores nested membership-only parts, with constraints themselves kept opaque in `raw_blocks`.

MFEM NURBS meshes (v16.40.0): `read_with_info(path; format="mfem")` returns the patches an `MFEM NURBS mesh` was sampled from, and `nurbs_info(info)` copies them into a `NamedTuple`: `patches` (`degrees`, `knots`, `control_points` as `(space_dimension, points)`, `weights`, `fields` as `(components, points)` matrices), `field_names`, `topology` (`nothing` when the source states none) and the cell map `cell_patch`, `cell_span` (`(3, cells)`) and `boundary_cell_patch`. Vertices, patches and knot spans are 1-based; attributes and knot-vector ids stay as the file spelled them. `write_with_info(mesh, info, path; format="mfem")` writes the patches back ([MFEM](formats/mfem.md#the-patches-themselves-the-nurbs-side-channel)).

Exodus files (v24.0.0): `exodus_info(info)` copies `info_records`, `qa_records` (`(name, version, date, time)` per producing code) and `assemblies` (`(name, id, type, members)`, `type` being Exodus's code for the members: 1 element blocks, 2 node sets, 3 side sets, 16 assemblies). `write_with_info(mesh, info, path)` writes them back ([Exodus](formats/exodus.md)).

Kratos CAD JSON (and, with OpenCASCADE, STEP and IGES): `read_with_info(path; format="cad_json")` returns the B-rep a mesh was sampled from, and `brep_info(info)` copies it into a `NamedTuple`: `patches` (`degrees`, the full `knots`, `control_points` as `(3, points)` with direction 1 fastest, `weights`), `faces` (`id`, `name`, `patch`, `swapped_normal`, `trimmed`, `rational`, `reduced_knots`, `control_point_ids`, `loops` of `(type, trims, extra)`, `embedded_edges`, `surface_extra`, `extra`; a trim is `(trim_index, direction, curve, extra)`), `edges` (`id`, `name`, `curve` or `nothing`, `topology`, `extra`), `vertices` (`id`, `name`, `topology`, `extra`), `breps` and the file's `extra`. A curve is `(degree, knots, reduced_knots, rational, control_points, weights, ids, active_range, extra)`. Indices (a face's `patch`, a brep's lists) are 1-based; ids (-1 where the file names the entity instead) and trim indices stay as the file spelled them. `write_with_info` writes the B-rep back as CAD JSON; the `MIO_BREP_*` section constants are exported for the raw accessors.

`read_with_info(path; format="", options=nothing, deflection=0.0, angular_deflection=0.5, heal=false, sew_tolerance=0.0, geometry="auto")` (the last five for STEP and IGES: the triangulation's deflections, and healing, [STEP reading](formats/step.md#reading); `geometry` is STEP's, `"auto"`, `"brep"` or `"tessellated"`, [the triangles an AP242 file stores](formats/step.md#ap242-triangles)) returns `(mesh, info)`, `info` a `FormatInfo` for a format that has a side channel (MDPA: tables, geometries, `Mesh` blocks, sub-model-part data, text `ModelPartData`, raw blocks such as `Constraints`) and `nothing` otherwise; `write_with_info(mesh, info, path)` puts it back and `close(info)` releases it. `mdpa_info(info)` copies the MDPA side channel into a `NamedTuple` (`tables`, `geometries` with 1-based `(nodes, n)` connectivity, `mesh_blocks`, `submodelparts`, `raw_blocks`, …); file ids stay as the file spelled them. See [MDPA](formats/mdpa.md#the-blocks-the-mesh-cannot-hold-v16-26-0).

## Sequences (transient / multi-file datasets)

`Sequence` wraps the C API's ordered plan over a set of files (or the steps inside one multi-step file). Ordering is natural-numeric, so `out_9.vtu` precedes `out_10.vtu`; nothing is read until `read_step`, and the sequence caches nothing, so a 500-step dataset is traversable without materialising it.

```julia
seq = Sequence("out_*.vtu")               # or Sequence(["a.vtu", "b.vtu"])
for i in 1:length(seq)
    mesh = read_step(seq, i)              # OWNED; one mesh alive at a time
    @show MeshioPlusPlus.time(seq, i), MeshioPlusPlus.time_source(seq, i)
end
to_timeseries(seq, "series.xdmf")         # fan-in
to_timeseries(seq, "series2.xdmf"; ascii=true)  # "XML" data format, no HDF5 needed
resample(seq, "u_{index}.vtu", 0:0.1:2)   # onto new times, two meshes live
close(seq)

timeseries_to_sequence("series.xdmf", "step_{step}.vtu")   # fan-out
run_sequence_file("transient.json")                        # per-step chain
```

`Sequence` is also iterable (`for mesh in seq`), and has a `do`-block form that closes the handle even if the body throws.

**Not exported**, because they shadow `Base`: `path`, `step`, `time`, `time_source`. Reach them as `MeshioPlusPlus.time(seq, i)` — the same rule the binding already applies to `read`/`write`/`split`.

See [sequences](sequences.md) for the ordering rule, the time-value precedence and the streaming guarantee.

- `grid(dims; origin, spacing)`, `voxelize(m; resolution, fill, ..., plane)` (`plane` `:auto`, `:xy`, `:xz` or `:yz` for 2-D pixels, a zero third `resolution` entry), `sample_distance(surface, points)`, `distance_to_surface(query, surface)` and `surface_watertight_check(m)` (v9.24.0) — regular grids and signed distance. `grid` shadows nothing in `Base`, so it is exported plainly. See [`doc/voxelize.md`](voxelize.md) and [`doc/sdf.md`](sdf.md).
- `rectangle(; dims, size, origin, cell_type, split, order)`, `box`, `disk`, `uv_sphere`, `icosa_sphere`, `cylinder`, the planar domains `reference_triangle`, `ngon`, `annulus`, `lshape`, `plate_with_hole` and `honeycomb`, the curves and point clouds `line` (`start`, `stop`), `circle`, `helix`, `sphere_points` and `box_points`, the surfaces `tetra_sphere`, `octa_sphere`, `cube_sphere`, `geo_sphere`, `torus`, `moebius`, `tube`, `cone`, `capsule`, `box_surface` and `platonic(name)`, the solids `ball`, `spherical_shell`, `pipe`, `fichera` and `solid_torus`, and `reference_cells(types; pairs)` — parametric generators that take no input mesh, like `grid`; keyword arguments mirror the Python functions (`size` and `center` instead of numpy arrays, `complete=true` for full-Lagrange order 2, `order` up to 10), `cell_type` and `split` are strings, and an unknown one throws `ArgumentError`. None of the names shadows `Base`. See [parametric primitives](primitives.md).
- `octree(m; root_cells, min_level, max_level, balance, fill, transition, snap, surface_level, curvature_threshold, feature_angle, size_array, plane, ...)` — an octree (quadtree for a planar `line` skin) around `m`, fine only where the skin is; returns `(; mesh, dimension, num_leaves, num_hanging, finest_level, origin, root_size)`. See [`doc/octree.md`](octree.md).
- `octree_mesh(m; output, min_size, max_size, max_level, bounds, curvature_angle, feature_angle, gap_cells, size_array, surface_region, skin_grading, conformity, fill, keep_outside, attach_distance, attach_quality, max_cells, max_tets, volume_fix, zero_volume_factor, cap_flatness, crossing_margin, crossing_gap, ...), returning also `leaves_per_level` and `timings` (stage and seconds pairs)` — mesh the inside of a skin on a balanced octree: graded tetrahedra by default, `output=:castellated` for the hexahedral leaves. Every keyword left at `nothing` keeps the `mio_octree_mesh_opts_init` default (the Python defaults), and an unknown `output`, `conformity`, `skin_grading`, `fill` or `hex_grading` (`:uniform` or `:graded`) throws `ArgumentError`. Returns `(; mesh, output, guarantee_applies, ..., num_inverted, num_warnings, warnings)` with every `mio_octree_mesh_report` field and `warnings::Vector{String}`; the struct mirrors are size-checked by `_check_abi_layout`. See [`doc/octree_mesh.md`](octree_mesh.md).
- `compute_sdf(surface; structure, resolution, root_resolution, max_depth, ...)` (v9.25.0) — the grid and the field in one call, returning `(; mesh, dims, origin, spacing, max_depth, num_banded, quality)`. `structure=:octree` refines only near the surface and sizes itself from `root_resolution`/`max_depth`, so passing `resolution` or `cell_size` with it is an error; its output is 1-irregular.
- `crop_predicate(m, array; compare, value, record_ids)` (v9.25.0) — keep the cells whose scalar `cell_data` value satisfies a comparison, the same vocabulary `refine`'s `where_op` uses. There is deliberately no `mode`: a per-cell value has nothing for an all/any rule to reduce. See [`doc/crop.md`](crop.md).

## Subdivision, units, CRS, booleans and the surface query

`subdivide_surface(m; scheme, levels, crease_angle, ...)`, `set_field_unit!(m, array, unit)`, `field_unit(m, array)`, `convert_units(m; system, strict)`, `mesh_crs(m)`, `set_mesh_crs!(m, crs)`, `convert_coordinates_crs(m, target)`, `has_crs_provider()`, `mesh_boolean(a, b; op, backend)`, `has_boolean_provider()`, `graph_partitioner_names()`, `undo_green(fine)` (one argument), and `SurfaceQuery(m; region)` with `cast_rays(q, origins, directions)`, `closest_points(q, points)` and `num_triangles(q)` (released by a finalizer or `close`). `refine` takes `undo_green_first` and `closure="mixed_green"`, `partition` `connected_parts`, `convert_cells` `order` and `full`. See [smooth subdivision](/subdivide_surface), [units and CRS](/units), [surface booleans](/mesh_boolean) and [the surface query](/ray_queries#surface-query).

## Embedded MCP server

```julia
server = McpServer(root = "work", name = "my-solver")
add_tool!(server, "residual", "The residual of the last step.") do arguments   # JSON text
    "{\"residual\": 1e-6}"
end
reply = handle_message(server, message)   # nothing for a notification
close(server)
```

`serve_stdio(server)` runs the loop over standard input and output instead. An exception a tool throws becomes the tool's error.

See [embedding the server](mcp.md#embedding-the-server) for the tools it offers, the sandbox and the rules for a tool of your own.
