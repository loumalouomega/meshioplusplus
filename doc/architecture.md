# Architecture

meshio++ is one C++ core with six language surfaces on top of it and a set of tools built on those surfaces. This page is the map; every box below links to the page that owns it.

![meshio++ architecture: one C++ core holding the format registry, the operations layer and one of three mesh backends; the Python, C, Fortran, Julia, R, WebAssembly and C++ surfaces over it; and the CLIs, viewers, MCP server, Blender add-on, ParaView plugin and PhysicsNeMo adapter built on those](/diagrams/architecture.svg)

## One C++ core

Everything compiles into a single object library, `meshioplusplus_core_obj` (C++20), and every optional dependency compiles out when it is absent, so the core is dependency-free by default. Four things live in it.

- **The format registry** — [79 readable and 72 writable formats](./formats.md) (80 distinct core formats; five more are Python-only), each a reader and a writer over the uniform mesh API, registered in one dispatch table (`registry.cpp`: format name to reader and writer, file extension to default format). The Python binding keeps one function per format and dispatches in Python; every flat binding (C, Fortran, Julia, R, WebAssembly, the native CLI) dispatches through this table, which is why a new C++ format must be registered there to be reachable from them.
- **The operations layer** — 46 mesh operations and 6 data operations, described below.
- **The `detail/` kernels** — the shared machinery the formats and operations are built from: the face and edge tables (`cell_faces`, `cell_edges`), the single owners of cell indexing and region remapping (`cell_index`, `region_remap`), the marching-tetrahedra cutter, the spatial hash, the polyhedron kernel, the refinement templates and the provenance scope.
- **The mesh backend** — exactly one per build, selected by `MESHIOPLUSPLUS_MESH_BACKEND`: the meshio-mirroring `MESHIO` layout the Python wheel uses, the canonical `NATIVE` layout the WebAssembly build uses, or the Kratos-style `KRATOS` ModelPart. Formats, operations and bindings never touch a backend's own members; they go through the [uniform mesh API](./cpp_backends.md), which is what lets one implementation compile under all three.

The in-memory model those pieces share is the [Mesh data model](./mesh_data_model.md): points, a list of homogeneous cell blocks, data aligned to points or to blocks, and [named regions](./regions.md). Ragged cells (polygons and polyhedra) have their own [representation](./polyhedra.md) and cross every flat binding as CSR arrays.

## The operations layer

An operation is a computation *on* a mesh rather than a file format: it is written against the uniform mesh API only, parallelises its hot loop with `parallel_for`, and is exposed on every binding surface plus a CLI verb and an MCP tool. They group naturally.

| Group | Operations |
| --- | --- |
| Inspection and topology | [diagnose](./diagnose.md), [quality](./mesh_quality.md), [stats](./stats.md), [diff](./diff.md), [find_intersections](./find_intersections.md), [thickness](./thickness.md), [deviation](./deviation.md), [colorize](./colorize.md), [select](./select.md), [extract_surface](./extract_surface.md), [extract_skin](./extract_skin.md), [reorder](./reorder.md), [transform](./transform.md), [mirror](./mirror.md), [clean](./clean.md), [merge](./merge.md), [merge_partitions](./merge_partitions.md), [crop](./crop.md), [split](./split.md), [partition](./partition.md), [convert_cells](./convert_cells.md) |
| Refinement and coarsening | [refine](./refine.md), [undo_green](./undo_green.md), [subdivide](./subdivide.md), [agglomerate](./agglomerate.md), [tet_to_poly / poly_to_tet](./tet_poly.md), [decimate](./decimate.md), [decimate_volume](./decimate_volume.md) |
| Remeshing and smoothing | [remesh](./remesh.md), [remesh_volume](./remesh_volume.md), [optimize_volume](./optimize_volume.md), [adapt_volume](./adapt_volume.md), [adapt_surface](./adapt_surface.md), [smooth](./smooth.md) |
| Fields | [interpolate](./interpolate.md), [conservative_interpolate](./conservative_interpolate.md), [gradient](./gradient.md), [hessian](./hessian.md), [estimate_error](./error.md), [data_integrate](./field_integration.md), [intrinsic_delaunay](./intrinsic_delaunay.md) |
| Cutting, grids and distance | [slice](./slice.md), [clip](./clip.md), [silhouette](./silhouette.md), [measure](./measure.md), [isosurface](./isosurface.md), [grid and voxelize](./voxelize.md), [parametric primitives](./primitives.md), [extrude and revolve](./extrude.md), [signed distance](./sdf.md), [closing the CAD loop](./fit_cad_loop.md), [constraining primitives](./constrain_primitives.md), [recognise holes](./recognize_holes.md), [profile solids](./profile_solid.md) |
| Geometry helpers (physics-ML) | [curvature](./curvature.md), [normals](./normals.md), [repair](./repair.md), [split_non_manifold](./split_non_manifold.md), [fill_holes](./fill_holes.md), [fix_cell_orientation](./fix_cell_orientation.md), [stitch](./stitch.md), [remove_degenerate_faces](./remove_degenerate_faces.md), [resolve_self_intersections](./resolve_self_intersections.md), [wrap](./wrap.md), [remove islands](./remove_islands.md), [flip normals](./flip_normals.md), [offset, thicken and hollow](./offset_surface.md), [shrinkwrap](./shrinkwrap.md), [sobolev_deform](./sobolev_deform.md), [tessellation](./tessellation.md) |
| Data operations | [manage, average, calc, condition, info, tensor_invariants](./data_operations.md) — the six that never touch geometry |

Two things tie the operations together. Chains of them are described declaratively by the [settings pipeline](./pipeline.md), whose typed layer (`run_pipeline_steps`) is the single owner of the step dispatch on every surface, and the [sequence driver](./sequences.md) runs such a chain once per step of a transient dataset with at most one mesh alive at a time. Every write can carry a [provenance record](./provenance.md) of where the mesh came from and what was done to it.

## The language surfaces

- **Python** — the `meshioplusplus._core` pybind11 extension with zero-copy numpy at the I/O boundary, wrapped by one shim per format that falls back to the pure-Python reference implementation when the core declines a file, logging why (see [when the native path declines](./formats.md#when-the-native-path-declines)). This is the surface the Python CLI, the MCP server and the integrations are built on.
- **C** — [`libmeshioplusplus`](./c_api.md), a pure C99 header with `SOVERSION 0` and append-only option structs, compiled under every mesh backend. [Fortran](./fortran.md), [Julia](./julia.md), [R](./r.md) and [Octave / MATLAB](./octave.md) ride on it, each in its own idiom for handles, ownership and indexing.
- **WebAssembly** — the [`@meshioplusplus/wasm`](./wasm.md) npm package (embind over the NATIVE backend), in a sequential and a threaded build, working on a MEMFS virtual filesystem.
- **C++** — the [installable C++ API](./cpp_api.md), one real library per backend exported into the same CMake package as the C API, under a deliberate [ABI contract](./abi.md); or the [single-header amalgamation](./single_header.md) for a build with no CMake at all.

### Threads and the GIL

The Python extension releases the GIL while the core reads, writes or computes, so other Python threads keep running during a long call, and files can be converted in a `concurrent.futures.ThreadPoolExecutor`. Before v19.1 the Linux wheels' core was sequential, and threads were the only way to run several conversions at once; they now build the THREADS backend ([installation](./installation.md)), so one call uses the cores too. The binding converts its arguments and builds its result with the GIL held, and releases it only around the C++ call. An array passed in stays alive for the whole call, but writing to it from another thread while the call runs is a data race.

The formats that reach HDF5 (`xdmf`, `cgns`, `h5m`, `hmf`, `vtkhdf`, `nastran_h5`, `med`, and `gid`'s HDF5 flavour), netCDF (`exodus`), ADIOS2 (`vtx`), TecIO (`szplt`) or gidpost (`gid`), and the OpenCASCADE backend of `fit_cad` (its STEP writer keeps global state), use libraries that are not thread-safe. They serialise themselves on one process-wide lock in the core (`detail/library_lock.hpp`), taken at every entry point that can reach one of them, and the series writers take it in every method and in their destructor. It is one lock rather than one per library because netCDF-4, CGNS and MED sit on the same HDF5. So concurrent HDF5-family reads and writes queue rather than run in parallel, except for their gzip compression and decompression and the VTKHDF reader's mesh assembly, which give the lock up while they run (`detail::LibraryUnlock`), while ASCII and binary formats, and every operation, still run concurrently. The lock lives in the core, so the C, Fortran, Julia, R and WASM bindings get it too, and a pipeline or sequence takes it only around the reads and writes that need it. A Python binding releases the GIL before it takes the lock and nothing waits for the lock while holding the GIL, so the two cannot deadlock; the one path back into Python from under the lock, `gid_write_series`' callback, takes the GIL itself.

The lock cannot protect a library that someone else also calls: an `h5py` linked against the same `libhdf5` does not take it. The PyPI wheels are built without HDF5, so they never hold a second copy; in a source or conda build that shares `libhdf5` with `h5py`, do not read or write HDF5 from both at once.

Each OpenMP or TBB region inside an operation uses the whole machine. N Python threads that each run a parallel operation therefore oversubscribe the cores N times. When running a thread pool on a parallel build, cap the inner threads, for example with `OMP_NUM_THREADS=1` (or `MESHIOPLUSPLUS_NUM_THREADS=1` for the THREADS backend). The THREADS backend has one pool per process: a call that finds it busy with another thread's loop runs its own loop on its calling thread instead of waiting, so a thread pool of conversions does not oversubscribe it.

## The tools built on them

The Python [CLI](./cli.md) and the Python-free native CLI mirror each other verb for verb. The [MCP server](./mcp.md) exposes the whole Python surface to AI agents as file-path-based tools, with a read cache between calls. The [browser viewer and dataset manager](./viewer.md) consume the published WebAssembly package, while the Polyscope viewer is a Python extra. The [Blender add-on](./blender.md) and [ParaView plugin](./paraview_plugin.md) bring meshio++'s formats into those applications, and the [interoperability](./interop.md), [GPU](./gpu.md), [machine-learning](./ml.md), [dataset](./datasets.md) and [PhysicsNeMo](./physicsnemo.md) layers hand meshes to the wider Python ecosystem without a file round-trip.

## Two patterns that recur

**A pure layer under gated wrappers.** The interoperability, GPU, MCP, Blender and viewer modules all split the same way: the bulk of the logic is a pure payload layer that imports no optional library, mutates nothing and is tested in the default CI matrix with none of the targets installed, and the public functions are thin wrappers that import their target inside the function and raise a named install hint when it is missing. A feature that needs a heavy or version-pinned dependency never makes the core, or its tests, depend on it.

**A single owner for anything two places could compute.** The block-major cell index (`detail/cell_index.hpp`), the remapping of regions through an operation (`detail/region_remap.hpp`), the refinement templates, the marching cutter, the provenance credit line and the pipeline step dispatch each live in exactly one place and are reused by every consumer, including the numpy twins on the Python side, which are pinned byte-for-byte against the C++ path by tests. Where a second implementation would have to reproduce a discrete branch on a sign (a winding repair, a flip acceptance, a warp), the operation is C++-core only and says so by name.

**Load on first use.** `import meshioplusplus` imports no format subpackage and only the operations it must: formats register themselves when imported, so `read` and `write` find the subpackage a path or format name needs in a generated table (`_format_table.py`, written by `tools/gen_format_table.py`) and import just that one. Operations and submodules load through a module `__getattr__`. Reading a registry (`reader_map`, `extension_to_filetypes`, `formats()`) or listing every writer in an error message imports the rest first, so those still show every format, and `from meshioplusplus import *` still loads everything.

## What keeps it honest

Four checks run over the whole of it rather than one feature. The C++ suite runs under ASan and UBSan on every pull request, and a libFuzzer campaign over every native reader runs weekly, its findings replayed on every pull request as regression inputs ([fuzzing and sanitizers](./fuzzing.md)). Every writable format round-trips one canonical mesh against a declaration of what it keeps ([format conformance](./conformance.md)). Property-based tests hold the operations to the invariants their pages state — volume and mass conservation, conformity, determinism, map composition (`tests/python/test_properties.py`). A benchmark harness records every format's read and write and the main operations per parallel backend, without gating ([benchmarks](./benchmarks.md)).

## Where to go next

Start with the [quickstart](./quickstart.md), then the [format table](./formats.md) and the [CLI reference](./cli.md). The [roadmap](./roadmap.md) lists what is not built yet.
