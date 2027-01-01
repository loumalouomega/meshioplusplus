# Octave / MATLAB

meshio++ ships a binding for GNU Octave and MATLAB, `bindings/octave/meshioplusplus`, layered on the [C API](/c_api) like the [Fortran](/fortran), [Julia](/julia) and [R](/r) bindings:

```matlab
m = mio.read('bracket.msh');
m
%   <mio.MeshHandle: 9231 points, 42145 cells in 3 block(s)>

surf = mio.extract_surface(m);
mio.write(surf, 'bracket_surface.vtu');
p = mio.points(surf);              % num_points x 3
t = mio.connectivity(surf, 1);     % num_cells x 3, 1-based
trisurf(t, p(:, 1), p(:, 2), p(:, 3));
```

Every function lives in the `mio` package namespace, so the binding never shadows a built-in (`points`, `merge`, `split`, `stats`, ...). The binding is a port of the R binding, function for function: R's `mio_foo(...)` is `mio.foo(...)` here, with the same arguments and defaults. Each function has help text (`help mio.read`). The [R page](/r) and the per-operation pages describe what each function computes. This page covers what differs in Octave and MATLAB.

The package is MIT-licensed, like the rest of meshio++.

## Octave and MATLAB

Development and CI use **GNU Octave** (8 or later). The sources are written for both runtimes:

- The native part is plain C over the **MEX API** (`mex.h`), which both runtimes implement. Octave's C++ `oct.h` interface is never used. One gateway, `meshioplusplus_mex`, exports every entry point.
- The `.m` files keep to the language subset the two share: `%` comments, `~=`, `end`, single-quoted strings, `fprintf`, `onCleanup`. `tests/python/test_octave_binding_parity.py` rejects Octave-only syntax (`#`, `!=`, `endfunction`, `++`, double-quoted strings, ...).
- Meshes and the other native objects are `classdef` handle classes, which both runtimes support.

MATLAB is not exercised in CI, because hosted runners do not provide it. A MATLAB-specific problem should be reported as a bug.

## Building and installing

The binding uses the **installed** C library and compiles only its own C shim:

A [release archive](./download.md#c-library-for-the-language-bindings) has the C library ready for four platforms, without HDF5, netCDF and threads (`MESHIOPLUSPLUS_HOME` names its folder). To build it:

```sh
./build/configure.sh --c-api --build
cmake --install build/cpp-release --prefix /opt/meshioplusplus
```

The library is found the same way the R package finds it:

1. `MESHIOPLUSPLUS_CFLAGS` / `MESHIOPLUSPLUS_LIBS`, for a fully manual setup.
2. `MESHIOPLUSPLUS_HOME`, an install prefix.
3. `pkg-config meshioplusplus`, through the relocatable `.pc` the C API installs (`export PKG_CONFIG_PATH=/opt/meshioplusplus/lib/pkgconfig`).

In **Octave**, install the package from a tarball:

```sh
tar -C bindings/octave -czf meshioplusplus.tar.gz meshioplusplus
octave --eval "pkg install meshioplusplus.tar.gz"
```

Then load it with `pkg load meshioplusplus`.

In **MATLAB** (or in Octave without `pkg`), add the package to the path and compile the gateway once:

```matlab
addpath('/path/to/meshioplusplus/bindings/octave/meshioplusplus/inst');
mio_build();                                    % or mio_build('prefix', '/opt/meshioplusplus')
```

`mio_build` calls `mkoctfile --mex` in Octave and `mex -R2018a` in MATLAB, and writes `meshioplusplus_mex.<mexext>` next to itself. At run time the shared library must be on the loader path: `LD_LIBRARY_PATH` on Linux, `DYLD_LIBRARY_PATH` on macOS and `PATH` on Windows. For MATLAB, set it before MATLAB starts.

If no C library is found, the build fails with a message that says how to build and install one, rather than with a bare compiler error.

## Calling convention

Arguments that R requires are positional. Optional arguments can follow positionally in R's order, or be given as name/value pairs:

```matlab
mio.connectivity(m, 2)                               % block 2
mio.connectivity(m, 'block', 2)                      % the same
mio.read('a.msh', 'gmsh')                            % format, positionally
mio.read('a.msh', 'format', 'gmsh', 'lenient', true)
mio.write(m, 'out.vtu', 'encoding', 'binary', 'codec', 'zstd')
```

The first character argument that names an option starts the name/value part. A scalar struct of options in place of all the optional arguments is accepted too. A misspelt option name is an error. The defaults are R's, translated: R's `NULL` is `[]`, `character(0)` is `{}`, and `TRUE`/`FALSE` are `true`/`false`. As in R, `'arrays', []` reads every array and `'arrays', {}` reads none.

A function that R returns `invisible(mesh)` from (the builders `mio.set_points`, `mio.add_cell_block`, ...) returns the mesh, so calls can chain. One R function changes shape: `mio.with_provenance` takes a function handle, `mio.with_provenance(@() ..., ...)`, where R takes an expression.

## Array layout: one entity per row

MATLAB puts one point, cell or entry per **row**. That is the shape `patch`, `trisurf` and `scatter3` expect, so every per-entity array crosses that way:

| Value | Shape | Class |
| --- | --- | --- |
| `mio.points(m)` | `num_points x dim` | `double` |
| `mio.connectivity(m, b)` | `num_cells x nodes_per_cell`, 1-based | `double` |
| `mio.point_data(m, name)` | `num_points x components...` (a scalar field is a column) | stored class |
| `mio.cell_data(m, name, b)` | `num_cells x components...` | stored class |
| region `entries` | `num_entries x stride` | `double` |
| index maps, id lists | `n x 1` columns | `double` |
| `bbox` | `2 x 3`: the minimum corner row, then the maximum corner row | `double` |

Here R differs: R keeps the C API's row-major memory as a column-major `(dim x n)` matrix and never transposes. The Octave binding copies and transposes in the same pass, so it costs nothing extra over R's copy. Setters take the same row orientation. Mathematical matrices keep their meaning: a 4x4 affine for `mio.transform` or `mio.match_periodic_nodes` is written as it reads, `T(1:3, 4)` being the translation.

Ragged blocks come back as cell arrays. `mio.polygon_block` returns one 1-based **row** vector per cell. `mio.polyhedron_block` returns, per cell, a cell array of face rows. The matching builders `mio.add_polygon_block` and `mio.add_polyhedron_block` take the same shapes.

## Types

MATLAB has every integer width, so data arrays keep their **stored class**: an `int32` material id comes back as `int32`, a `float32` field as `single`. A setter keeps the class it is given, and `logical` is stored as `uint8`. R, which lacks most of these types, converts everything to `double`. Points, connectivity, indices and counts are `double` here, exact to 2^53. Integer results that R returns as `integer(1)` come back as `double` scalars.

## Indexing

Connectivity, cell blocks, region indices, point and cell ids, and index maps are **1-based**. In an index map, the C API's "absent" sentinel `-1` becomes `0`, which is never a valid 1-based index. This is the rule the Fortran, Julia and R bindings follow. A side region's second column is a facet ordinal within the cell type, not a mesh index, so it is not shifted. `mio.connectivity_raw` returns the C API's 0-based numbering, as a copy.

## Handles and memory

A mesh is a `mio.MeshHandle`. Format side channels (`mio.FormatInfo`), sequences (`mio.SequenceHandle`), and XDMF and Exodus series writers (`mio.XdmfSeries`, `mio.ExodusSeries`) are handles too. All derive from `mio.Handle < handle`:

- The native object is freed when the last MATLAB reference goes away (`delete`), or earlier by `mio.release(m)` or `m.release()`. Releasing is idempotent.
- A handle holds only an opaque id into a registry inside the MEX. Each id carries a generation counter, so a released handle, a handle loaded back from a `.mat` file or a forged id is **rejected with an error, never dereferenced**. Passing the wrong kind (a series where a mesh is expected) is an error too. This is the counterpart of R's external-pointer tags.
- The MEX stays locked (`mexLock`) while any handle is live, so `clear mex` cannot unload it from under them.
- Handles have reference semantics: `b = a` shares one mesh. Operations always return new meshes and leave their inputs untouched.

Every accessor copies, as in R: the C API's zero-copy borrows do not survive into runtime-managed arrays. To work on a whole mesh as plain data, copy it into a struct and back:

```matlab
s = m.toStruct();                       % points, cells, point_data, cell_data, field_data, regions
m2 = mio.MeshHandle.fromStruct(s);
```

Data names such as `gmsh:physical` are not valid field names, so the struct's data sections are struct arrays of `name`/`data` pairs.

## Error handling

A failing call raises a MATLAB error whose identifier starts with `meshioplusplus:` and whose message is the C library's own (`mio.last_error()` returns the same text):

```matlab
try
    mio.read('missing.vtu');
catch err
    disp(err.identifier);   % meshioplusplus:read
    disp(err.message);
end
```

A `mio_status` code never reaches user code. Temporary memory is MEX-managed and is released if a call raises, and native objects a call has allocated are freed before it raises.

## Format detection

`mio.sniff_format(path)` returns the format a content signature names, or `''`; `mio.detect(path)` returns a struct array with fields `format`, `confidence` (`'certain'`, `'likely'` or `'guess'`) and `reason`, best first, the R binding's data frame as rows. See the [CLI's `detect`](./cli.md#meshioplusplus-detect).

## Named regions, selective reads and series

These follow the R binding exactly, apart from the layout rules above:

- `mio.regions(m)` returns an `n x 1` struct array with the fields `name`, `kind`, `dim`, `tag` and `entries`.
- `mio.add_region`, `mio.edit_regions`, `mio.remove_region` and `mio.match_periodic_nodes` edit and pair regions. See [regions](./regions.md).
- `mio.read(path, 'arrays', {...}, 'points_only', true, 'time_step', k, 'piece', p)` and `mio.read_metadata(path)` do [selective reads](./selective_read.md).
- `mio.read_with_info(path, 'geometry', 'tessellated')` reads [the triangles an AP242 STEP file stores](formats/step.md#ap242-triangles), which needs no OpenCASCADE; `'brep'` and `'auto'`, the default, are the other values.
- `mio.exodus_info(info)` copies the records and assemblies of an Exodus file read with `mio.read_with_info`, as struct arrays (`qa_records` with `name`, `version`, `date` and `time`; `assemblies` with `name`, `id`, `type` and `members`).
- `mio.xdmf_series`, `mio.exodus_series` and `mio.sequence` return handle objects whose `_write_*`, `_flush`, `_finalize`, `_step` and similar functions mirror R's. See [XDMF time series](./xdmf_time_series.md), [Exodus](./formats/exodus.md#stateful-series-writing) and [sequences](./sequences.md).
- Pipeline reports (`mio.pipeline_run_json_report`, ...) return the JSON text as a char row vector, which `jsondecode` parses.

## Software rendering

`f = mio.render(mesh, ...)` rasterises a mesh with the core's software renderer. Every option is a name/value pair named after its `mio_render_opts` field, exactly as in R. The frame is a struct:

- `f.rgba` is an `H x W x 4` `uint8` array with straight alpha. Row 1 is the top of the picture and column 1 its left edge, so `image(f.rgba(:, :, 1:3))` shows it upright and `imwrite(f.rgba(:, :, 1:3), 'view.png', 'Alpha', f.rgba(:, :, 4))` saves it.
- `f.cell_ids` is `H x W` in the same orientation, holding **1-based** cell ids with `0` where no cell is drawn. R returns 0-based ids, with `-1` for none.
- `f.range` is `[vmin vmax]`, or `[]` when no field is mapped.
- `f.notes` is an `n x 1` cellstr.

`mio.frame_array(f)` is `double(f.rgba) / 255`. `mio.render_png` returns the encoded PNG as a `uint8` column, `mio.write_snapshot` writes a file, and `mio.render_text` returns terminal art as a char row (UTF-8 decoded). See [terminal rendering](/tui) for every option.

## Tetrahedral remeshing

`r = mio.adapt_volume(mesh, 'hmin', h, 'hmax', H, ...)` ports `mio_adapt_volume` option for option ([adapt_volume](adapt_volume.md)): `'hgrad'`, `'hausd'`, `'hausd_relative'`, `'size_array'`, `'preserve_boundary'`, `'preserve_features'`, `'quality_metric'`, `'quality_min'`, `'max_iterations'`, `'collapse'`, `'split'`, `'swap'`, `'smooth'`, `'boundary_sizing'`, `'insert_vertices'`, `'reconnect'` and `'improve_below'`; `r` holds `mesh` and every counter of the report. As in R, `mio.octree_mesh` has no `post_adapt`; call `mio.adapt_volume` on its mesh.

## Surface remeshing and Delaunay

`r = mio.adapt_surface(mesh, 'hausd', d, 'hmax', H, ...)` remeshes a surface to a graded size field within `'hausd'` of it ([adapt_surface](adapt_surface.md)), and `r = mio.delaunay_2d(mesh, 'max_size', h, 'min_angle', a, 'alpha', r, 'constraints', true)` and `r = mio.delaunay_3d(mesh, 'alpha', r)` triangulate a mesh's points ([hull](hull.md)); each struct holds `mesh` and every counter of the C report. `adapt_surface` takes `'avoid_intersections'`, `tetrahedralize` `'resolve_intersections'` and `'split_surface'`, and `tet_to_poly` `'dual'` (`'median'` or `'voronoi'`) and `'collapse_edges'`.

## Where the shapes differ from R

Lists follow one rule. A named list becomes a 1x1 struct. A list of same-shaped records (regions, partitions, data_info entries) becomes an `n x 1` struct array. An unnamed list becomes an `n x 1` cell, and a character vector an `n x 1` cellstr. An R data frame becomes a struct of `n x 1` columns. The few other differences:

- `[pieces, keys] = mio.split(m, ...)` returns an `n x 1` cell of meshes and an `n x 1` cellstr of keys, where R returns a named list.
- A single coordinate (an origin, a spacing, a bbox corner, a centroid, a worst point) is a `1 x 3` row, like one row of `mio.points`. Statistics triples (min, mean, max) are `3 x 1` columns.
- Warning texts that R returns as one string with newlines come back as an `n x 1` cellstr.
- `mio.check_tetrahedra(m, 'zero_volume_factor', x)` is `mio_check_tetrahedra(m, zero_volume_factor = x)`: the same eight fields, `valid` a logical and `warnings` an `n x 1` cellstr.
- [`mio.split_non_manifold`](./split_non_manifold.md), [`mio.fill_holes`](./fill_holes.md), [`mio.fix_cell_orientation`](./fix_cell_orientation.md), [`mio.stitch`](./stitch.md), [`mio.remove_degenerate_faces`](./remove_degenerate_faces.md), [`mio.resolve_self_intersections`](./resolve_self_intersections.md), [`mio.wrap`](./wrap.md), [`mio.repair_ladder`](./repair.md#the-repair-ladder): the repair operations. Each takes the mesh and the options of its page as name/value pairs and returns a struct of `mesh` and `report_json`, the report as JSON text with 0-based ids.
- `mio.diagnose(m, 'tolerance', x, ...)` is `mio_diagnose`: a struct of the `verdict` and `report_json`, the [diagnose](diagnose.md) report as JSON text with 0-based ids (`jsondecode` reads it).
- `mio.line` names R's `end` option `'stop'`, because `end` is reserved.
- Index arguments (`frozen` nodes, `sources`, refined `cells`) must be positive integers. A `0` or a fraction raises "is 1-based here", where R would pass it on to the library.

Octave prints `warning: function .../+mio/diff.m shadows a built-in function` (and the same for `merge` and `pipe`) when the package is added to the path. Package functions cannot shadow anything, so the built-in `diff`, `merge` and `pipe` keep working. `warning('off', 'Octave:shadowed-function')` silences the message.

## Tests

`bindings/octave/meshioplusplus/tests` holds the suite. The files port the R testthat files, and the fixtures are the same five-point, two-tetra mesh, asymmetric in every axis, so a transposed mapping or a missed 1-based shift cannot cancel out:

```sh
cd bindings/octave/meshioplusplus/tests
octave --no-gui --eval "exit(run_tests() > 0)"          # or run_tests('render')
```

`run_tests` works in MATLAB too (`matlab -batch "exit(run_tests() > 0)"`). Tests that need an optional dependency (MED and HDF5, netCDF, OpenCASCADE, ...) or an environment-supplied fixture are skipped. The `octave` CI job builds the binding both ways (`pkg install` and `mio_build`) and runs the suite after each. The static Python test `tests/python/test_octave_binding_parity.py` fails when:

- an R export lacks its `inst/+mio/<name>.m` wrapper,
- an R `.Call` entry point lacks its MEX command, or the two have different argument counts,
- a wrapper calls an unregistered command, or
- a `.m` file uses Octave-only syntax.

## Extending the binding

A new R entry point gets its Octave counterpart in the same change:

- Add a handler `static mxArray *O_mio_x(const mxArray **a)` to the `src/` file that mirrors the R source file, with its arguments in R's `.Call` order, and add the handler to that file's table.
- Add an `inst/+mio/x.m` wrapper that ports the R function's defaults and normalisation through `mio.internal.opts` / `choice` / `block`.
- Add a test in `tests/test_*.m`.

`src/mio_oct.h` documents the helper layer and the rules above.

## Subdivision, units, CRS, booleans and the surface query

`mio.subdivide_surface`, `mio.set_field_unit`, `mio.field_unit`, `mio.convert_units`, `mio.mesh_crs`, `mio.set_mesh_crs`, `mio.convert_coordinates_crs`, `mio.has_crs_provider`, `mio.mesh_boolean`, `mio.has_boolean_provider`, `mio.graph_partitioner_names`, `mio.undo_green_fine`, `mio.merge_partitions` ([merge partitions](/merge_partitions)), and the surface query handle `mio.surface_query` (a `mio.SurfaceQueryHandle`) with `mio.surface_query_cast_rays`, `mio.surface_query_closest_points`, `mio.surface_query_num_triangles` and `mio.surface_query_free`. `mio.refine` takes `'undo_green_first'` and `'closure', 'mixed_green'`, `mio.partition` `'connected_parts'`, `mio.convert_cells` `'order'` and `'full'`. Each ports its R counterpart. See [smooth subdivision](/subdivide_surface), [units and CRS](/units), [surface booleans](/mesh_boolean) and [the surface query](/ray_queries#surface-query).

## Recognising holes

`mio.recognize_holes(skin, 'solid', solid)` returns the holes of a fitted skin and the grids and bolt circles they make, as cell arrays of structs with 1-based indices; `'tolerance'` and `'angle_tolerance'` are its other options. See [recognising holes](./recognize_holes.md).

## Intrinsic Delaunay

`mio.intrinsic_delaunay(mesh)` returns the cotangent Laplacian and lumped mass of a triangle surface over its [intrinsic Delaunay triangulation](./intrinsic_delaunay.md), with the flip report; `'max_flips'` caps the flips. `mio.mesh_operator`, `mio.geodesic_distance` and `mio.laplacian_eigenmodes` take `'intrinsic_delaunay', true`.

## Multiscale graphs

`mio.multiscale_graph(mesh, ...)` returns the mesh's graph and its coarsenings, [as a multiscale graph network reads them](./proximity_graphs.md#a-mesh-s-whole-hierarchy-multiscale-graph): a struct of `levels` (a struct array, the finest first), `world_edge_index` and `world_edge_features`. A level has `points` (`n` by `d`), `edge_index` (`e` by 2, 1-based), `edge_features` (`e` by `d + 1`), `ids`, `indptr`, `indices` and `weights`, `[]` where absent. The options are `'num_levels'`, `'coarsening'`, `'kind'`, `'ratio'`, `'edge_features'` and `'world_radius'`.

## Math on meshes

The operations of [metric from an error](/error_metric), [vortex criteria](/vortex_criteria), [vector field topology](/vector_field_topology), [exterior calculus](/dec_operators), [mortar interfaces](/mortar_interface) and [modal decomposition](/modal_decomposition); each page has the options, the report and the arrays written. `estimate_error` takes the method `spr` ([patch recovery](/error#patch-recovery-spr)).

Options are name and value pairs, and each call returns a struct.

- `mio.error_metric(mesh, array, target_vertices)` — size a mesh from a field's recovered Hessian.
- `mio.vortex_criteria(mesh, velocity)` — vortex criteria and wall shear stress.
- `mio.vector_field_topology(mesh, array)` — critical points and separatrices of a vector field.
- `mio.helmholtz_hodge(mesh, array)` — helmholtz-Hodge decomposition.
- `mio.sequence_pod(seq, field)` — proper orthogonal decomposition of a sequence.
- `mio.sequence_dmd(seq, field)` — dynamic mode decomposition of a sequence.
- `mio.mortar_interface(slave, master)` — mortar matrices between two non-matching surfaces.
- `mio.dec_operators(mesh)` — the exterior derivatives and Hodge stars, `edges` and `faces` 1-based.

## Curved cells, sweeps and clean-up

The operations of [curved cells](/untangle_curved), [sweeps along a rail and lofts](/sweep_path), [swept hexahedra](/sweep_hex), [quad clean-up](/clean_quads) and [pillowing](/pillow_hex); each page has the options, the report and the arrays written.

Options are name and value pairs, and each call returns a struct of `mesh` and the report.

- `mio.check_curved_jacobian(mesh)` — prove that curved cells are valid everywhere.
- `mio.untangle_curved(mesh)` — untangle curved cells until they are proved valid.
- `mio.sweep_path(mesh, rail)` — sweep a surface or a curve along a curved rail.
- `mio.loft(sections)` — join matching sections into a volume.
- `mio.sweep_hex(mesh)` — fill a sweepable solid with hexahedra and wedges.
- `mio.clean_quads(mesh)` — mend the connectivity of a quad surface.
- `mio.pillow_hex(mesh)` — insert a sheet of hexahedra under a skin.

A rail is a mesh of lines or a matrix with one row per point, `sections` a cell array of meshes, and `frozen` one entry per point.

## 3D Tiles

`tile` writes a surface, or a volume's skin, as an [OGC 3D Tiles](/tile) directory: a level-of-detail pyramid that viewers stream. It returns a report, not a mesh.

- `mio.tile(mesh, directory, 'max_triangles', 65536, 'up_axis', 'z', 'arrays', {}, 'overwrite', false)` — a struct of the report and `warnings`; the other options are `'max_depth'`, `'feature_angle'`, `'scale'`, `'fields'`, `'normals'` and `'compression'` (`'meshopt'`).

## Reconstruction, deformation and UV methods

[As-rigid-as-possible deformation](/deform_arap), [cage deformation](/deform_cage), the screened Poisson and ball-pivoting methods of [surface reconstruction](/reconstruct_surface) and the `slim` and `skyline` options of [UV parameterization](/parameterize); each page has the options and the report.

- `mio.deform_arap(mesh, 'handle_points', ids, 'handle_positions', positions)` — move some points and let the rest follow rigidly; ids are 1-based, `positions` has a row per point.
- `mio.deform_cage(mesh, cage, cage_deformed)` — carry a mesh along from a cage to its deformed twin; `'coordinates'` is `'mean_value'` or `'green'`.
- `mio.reconstruct_surface(mesh, 'method', 'screened_poisson')` — a closed surface; `'ball_pivoting'` joins the samples themselves.
- `mio.parameterize(mesh, 'method', 'slim', 'pack_method', 'skyline')` — less stretch, fewer charts, a fuller square.

## Embedded MCP server

```matlab
server = mio.mcp_server('root', 'work', 'name', 'my-solver');
mio.mcp_server_add_tool(server, 'residual', 'The residual of the last step.', ...
    @(arguments) '{"residual": 1e-6}');              % JSON in, JSON out
reply = mio.mcp_server_handle(server, message);      % [] for a notification
mio.mcp_server_free(server);
```

`mio.mcp_server_serve_stdio(server)` runs the loop over standard input and output instead. An error a tool raises becomes the tool's error. The function handles stay in `mio.internal.mcp_tool` until `clear functions`.

See [embedding the server](mcp.md#embedding-the-server) for the tools it offers, the sandbox and the rules for a tool of your own.
