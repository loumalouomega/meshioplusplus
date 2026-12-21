<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 5. Performance {#performance}

*Admission: a slowdown in a path a user hits, measured or verified in the code, with the shape of the fix named. Every item lands through [landing a performance change](../benchmarks.md#landing-a-performance-change): output byte-identical across backends, thread counts and the baseline digests, SEQ not slower, the ABI tier stated. The section closed in October 2026 with its decisions recorded in the [non-goals](#non-goals-and-decisions-taken); the November 2026 audit reopened it with what those decisions do not cover, and the review later that month reopened two decisions with a narrower shape (an in-place `transform` and vector kernels behind run-time dispatch), both measured and closed again: see the non-goals. The impact estimates come from reading the code and from the tier rows of [benchmarks](../benchmarks.md) and the [XL spike](../spikes.md), not from new measurements: each item's first step is the measurement its probe names. A second audit that month (5.1.5 and 5.17 to 5.22) read the instruction baseline, `benchmark/instructions_S.csv`, against the code of its heaviest rows and against the operations the harness has no row for; nothing was profiled for it, so its items say what to measure before they say what to change. Its rows for the operations the harness lacked (5.1.5) landed the same month, 46 of them, with the operations that have none and why listed in [benchmarks](../benchmarks.md#rows-for-every-operation); no row's digest differed between SEQ, OpenMP and THREADS at 1, 4 and 8 threads (tiers S and M; TBB was not installed). Items 5.23 to 5.28 (`smooth_volume` tet fast path, sparse solver workspace/IC(0)/Nested-Dissection LDLᵀ upgrades, `check_conformity` stack clipping and O(F) boundary-facet extraction, `untangle` analytic gradients and coloured parallel sweeps, `estimate_error` zero-clone recovery, and `--allocs` / `benchmark/allocs_S.csv` CI tracking) closed in November 2026: see [benchmarks](../benchmarks.md#performance-tier-pass-roadmap-523-to-528). A third audit in December 2026 (5.46 to 5.55) read the octree mesher and the tetrahedral adaptation, optimisation and decimation code against the profiles already in [benchmarks](../benchmarks.md) and the tier-S baselines, where `adapt_volume`, `optimize_volume`, `decimate_volume`, `octree_mesh_tet` and `tetrahedralize_octree` are the five heaviest rows; nothing was profiled for it, so each item starts with its measurement, and every item but 5.55 is meant to keep the digests.*

**The tools every item uses.** Rows are defined in `src/cpp/benchmark/bench_ops.cpp` through `row(name, lambda)` (line 521), `read_row(op, format, ext, mesh)` (774), `file_row` (801) and `write_row` (921); tiers are `S` 12, `M` 30, `L` 50, `XL` 120 cells a side (line 378). `tools/bench_ops.sh [OUT.csv] [BACKENDS] [THREADS] -- --hash --tier S` sweeps backends and threads and compares digests against `BASELINE=<csv>`. `python3 tools/bench_instructions.py --check benchmark/instructions_S.csv` is the pull-request gate (1% above the baseline fails; `--record` re-records it, on CI's `ubuntu-24.04` toolchain, saying why), and `python3 tools/bench_allocs.py --check benchmark/allocs_S.csv --advisory` tracks heap allocation counts and peak live bytes beside it. `benchmark/bench.py --sizes S,M,L --formats a,b` times formats from Python.

### 5.2 The wheels' parallel runtimes

The Linux wheels build the THREADS backend since v19.0.0 (`wheels.yml` lines 143–147; [installation](../installation.md)), a `std::thread` pool in the core that needs no runtime library. **S**

- **State today.** `.github/workflows/wheels.yml` builds the `THREADS` backend into the Linux wheels (lines 143–147, [installation](../installation.md)); the macOS wheel installs Homebrew's libomp in `CIBW_BEFORE_ALL_MACOS` and keeps cibuildwheel's default `delocate`. No recorded measurement compares the threaded wheel with the last single-thread one.
- **5.2.1 The measurement.** One manylinux wheel from a `wheels.yml` dispatch against the last SEQ wheel (v18): `python benchmark/bench.py --sizes L --formats vtu,xdmf` and `tools/bench_ops.sh` at 1, 4 and 8 threads on the same machine; numbers into the table of [benchmarks](../benchmarks.md#a-threads-backend-for-the-linux-wheels), whose last sentence names this probe.
- **5.2.2 macOS.** The base wheel installs Homebrew's libomp (`CIBW_BEFORE_ALL_MACOS`, line 112), sets no backend (so `AUTO` picks OpenMP) and no repair command, leaving cibuildwheel's default `delocate`. Add `delocate-listdeps --all` on the built wheel to the job's test step and assert `libomp.dylib` is bundled; if it is not, switch macOS to THREADS too. Then replace "to be confirmed in a wheel listing" in [installation](../installation.md) (line 53) with the result.
- **Done when.** [Benchmarks](../benchmarks.md#a-threads-backend-for-the-linux-wheels) has a table of the v19 manylinux wheel against v18 at 1, 4 and 8 threads for `bench.py --sizes L --formats vtu,xdmf` and `tools/bench_ops.sh`, and the macOS job's test step fails when `delocate-listdeps --all` does not list `libomp.dylib`.

### 5.8 HDF5

- **5.8.2 The library lock around library calls only.**
  - **State today.** `src/cpp/src/detail/library_lock.hpp`: `LibraryLock` (RAII over a recursive mutex) and `LibraryUnlock`, which gives the lock up for a scope and retakes it; used by the parallel deflate (`detail/hdf5_util.cpp` lines 231 and 321) and the VTKHDF reader's assembly (`formats/vtkhdf.cpp` lines 1100, 1120, 1654). The writers hold the lock for their whole body: `write_vtkhdf` (line 1577), the series writer's methods (2048–2169), `write_xdmf` (`formats/xdmf.cpp` lines 829–831) and `xdmf_time_series.cpp` (eight sites). Giving it up around `vtkhdf_collect` (line 1231) was tried and measured no change on four concurrent writes of a 125,000-hexahedron box (0.63 s either way), the deflate being the bulk ([benchmarks](../benchmarks.md#compression-outside-the-library-lock)).
  - **Steps.** Reopen only on a profile that shows preparation dominating: an uncompressed write of a mesh with many small arrays, or XDMF's light-data assembly. Then split each writer into *prepare* (no library call, no lock) and *write* (locked), which 3.10.3's annotations can enforce. The invariant, no two threads inside the libraries, is unchanged.
  - **Done when.** Either a profile is recorded showing nothing to gain, and the item closes into the non-goals, or four concurrent uncompressed writes scale. **S–M**

### 5.13 Browser memory: a 64-bit build

Several decisions rest on the browser's heap: the viewer's applies are not cached because a second copy of the mesh shares it with MEMFS. The 32-bit heap now reaches 4 GB (`-sMAXIMUM_MEMORY=4GB`, [WebAssembly](../wasm.md#the-heap-ceiling): about 13 to 16 million tetrahedra became 25 to 35 million through a write and a read-back); what is left is the step past 4 GB. **M, verify first**

- **State today.** Lengths cross embind as `std::size_t` (`arr["length"].as<std::size_t>()`, `js_bindings.cpp`) and `-sWASM_BIGINT` is set. The loader picks sequential or threaded by `crossOriginIsolated` (`src/wasm/src/index.mjs`) and the full artifact only on request. `tests/wasm/memory.mjs` fails with `std::bad_alloc` on a 2 GB heap and passes on the 4 GB one; `tests/wasm/bench.mjs` times the JS boundary.
- **Steps.**
  - **5.13.2 Memory64.** Verified in part (November 2026, emsdk 6.0.3: `-sMEMORY64=1` on the core, with no HDF5, netCDF or zlib). It builds and links, with Emscripten warning that `-sMEMORY64` is deprecated in favour of `-m64` or `--target=wasm64` (use those). Node 22's V8 (12.4) will not load it (`invalid table elements limits flags`: the 64-bit table), Node 24 (V8 13.6) instantiates it. The first call into JS then fails, `new Float64Array(n)` with `n` a BigInt (`TypeError: Cannot convert a BigInt value to a number`): embind passes a 64-bit `size_t` as a BigInt, so every `size_t` that crosses must be converted at the boundary, 9 typed-array constructors and 18 length reads in `js_bindings.cpp` at least, and every exported signature that takes or returns one, with `index.d.ts` unchanged. Not yet checked: the slowdown of 64-bit pointers (nothing runs before the boundary is fixed), the dependencies of `build/build-wasm-deps.sh` rebuilt for `wasm64`, and Safari's support. If it holds: a fifth artifact (`meshioplusplus_wasm_64.{mjs,wasm}`) built by `build/configure-wasm.sh --memory64`, chosen by the loader only on request (`{ memory64: true }`), as full is.
  - **5.13.3 Measure the caching decision again** on the 4 GB heap: the [non-goal](#non-goals-and-decisions-taken) on caching between the viewer's applies cites the shared 32-bit heap, which is now twice the size; the viewer's own largest mesh before and after is the number to record (the Node measurement above is the core's, not the viewer's).
- **Done when.** `node tests/wasm/memory.mjs` against a `--target=wasm64` build on Node 24 passes at the sizes the 32-bit 4 GB build passes, `src/wasm/index.d.ts` is unchanged, the 64-bit slowdown is recorded in [WebAssembly](../wasm.md#the-heap-ceiling), and the caching non-goal is restated with the viewer's measured largest mesh.

### 5.16 Streaming writers for one large mesh {#streaming-writers}

The [sequence driver](../sequences.md) already keeps one mesh alive at a time (two with its opt-in [`Prefetch`](../sequences.md#prefetch)); a *single* mesh of 10⁸ cells (~4 GB of points and connectivity) is held whole before any writer sees it, preventing external generators, out-of-core lattice builders, or distributed rank-0 gatherers from streaming chunks directly to disk. **L, design pass first**

- **State today.** `write` takes a whole `Mesh`. Since roadmap 6.1.1 closed ([spikes](../spikes.md#what-landed)), `vtu` binary/appended streams 8 MiB chunks from an in-memory `Mesh` (+178 MB extra RSS on the 10.37M-tet XL cube), and `vtkhdf`/`xdmf` write chunked HDF5 datasets under `detail::LibraryLock`. No incremental chunk-by-chunk public writer API exists.
- **Decisions to take first (`doc/streaming_writers_plan.md`).**
  - *Format capability tiers*: (a) **True single-pass HDF5 append** (`vtkhdf`, `xdmf` with HDF5 heavy data): `H5Dcreate2` with unlimited/known `maxdims` and 1 MiB chunking (`H5Dset_extent` + `H5Sselect_hyperslab` per `WritePointChunk` / `WriteCellChunk`), needing zero temporary files and zero second passes; (b) **Header-reserved raw appended VTU** (`vtu` raw `appended=True`): when total point/cell counts and array dtypes/shapes are declared in `BlockWriterHeader`, every `<AppendedData encoding="raw">` byte offset is known deterministically up front, so XML headers write first and binary chunks stream straight to `ostream`; (c) **Compressed appended VTU**: zlib/zstd/lz4 compressed block sizes are unknown until compressed, so either reserve fixed-width zero-padded ASCII `<DataArray offset="…">` slots patched via `seekp` at `Finish()`, or spool compressed blocks to a single temporary file and emit XML + body sequentially when the sink is non-seekable; (d) **NetCDF/Exodus** (`exodus`): pre-define fixed `num_nodes` / `num_el_in_blk` dimensions in `nc_enddef`, then stream `nc_put_vara_*` slabs.
  - *API shape*: installed `include/meshioplusplus/formats/block_writer.hpp` (`BlockWriterHeader` declaring `mPointDim`, `mPointDtype`, `mTotalPoints`, `std::vector<BlockSpec> mBlocks`, `mPointDataSpecs`, `mCellDataSpecs`; `class BlockWriter` with `Open(path, format, header, write_opts)`, `WritePoints(NDArrayView)`, `WriteCells(block_idx, NDArrayView)`, `WritePointData(name, NDArrayView)`, `WriteCellData(name, block_idx, NDArrayView)`, `AddRegion(Region)`, `Finish()`), plus opaque C handle `mio_block_writer*` (`mio_block_writer_open`, `_write_points`, `_write_cells`, `_finish`, `_free`) for flat bindings.
- **Steps.**
  - **5.16.1 Core `BlockWriter` for `vtkhdf` and raw-appended `vtu`.** Implement hyperslab HDF5 chunk streaming (releasing `LibraryLock` during parallel chunk deflate via `LibraryUnlock`) and deterministic offset-precomputed raw-appended VTU; verify that feeding an in-memory `Mesh` in 64K-row slices writes **byte-identical** files to `write_vtkhdf` and `write_vtu(..., appended=True, codec=None)`. **M**
  - **5.16.2 Compressed-appended `vtu`, `xdmf`, and `exodus`, plus C/Python/Rust surfaces.** Add `seekp`-patched XML offset slots for compressed appended VTU, `H5Sselect_hyperslab` heavy-data streaming for XDMF, and `nc_put_vara` slab streaming for Exodus; expose Python context manager `with meshioplusplus.open_block_writer(...) as w:` and C API entry points. **M**
- **ABI.** Pure addition (new header `formats/block_writer.hpp` and new C symbols): Tier C ([ABI review](../abi_reviews.md) row).
- **Done when.** Streaming a synthetic 10⁸-tetrahedron grid in 10⁶-cell chunks peaks at ≤ 2 × one chunk's byte footprint (under 250 MB resident RSS, verified via `/proc/self/status` `VmHWM` in a standalone C++ benchmark) and produces byte-identical output to the one-shot in-memory writer at tiers S, M, and L.

### 5.30 Flat point KD-tree and hoisted block views in `interpolate` (`interpolate_cells` XL 268 s) {#perf-interpolate}

At tier XL (10.37M tetrahedra), `interpolate_cells` previously took **268.24 s** (+1.5 GB) and `interpolate` took **59.72 s** (+3.7 GB) (`doc/spikes.md` lines 38 and 80); the KD-tree, hoisted `DoubleView`s and early `PointLocator` destruction have landed and only the tier-L/XL re-measurement remains. **S**

- **State today.** The nearest searches (point data with `method="nearest"`, extrapolation, and the `cell_data` centroids) use `detail/point_kdtree.hpp` (`PointKdTree`, exact tie-break to the lowest id), and the `cell_data` gather resolves source blocks once and finds the block by binary search. The point-data loops read through hoisted `detail::DoubleView`s (`detail/typed_view.hpp`) and the `PointLocator` is destroyed (after its corner ids are copied into a flat table) before the output `PointData` arrays are allocated; `ConvertCellsResult simp` stays alive for the source arrays. Tier S/M digests are unchanged across SEQ and OpenMP at 1 and 4 threads; tier L/XL timing and peak RSS are not yet measured.
- **Steps.**
  - **5.30.3 Measure.** Record tier L and XL timings and peak RSS of `interpolate` and `interpolate_cells` against `before.csv`.
- **ABI.** Core-private implementation change: ABI unchanged.
- **Done when.** `interpolate_cells` at tier L/XL speeds up by `> 5×` (XL under 30 s, `interpolate` XL extra RSS cut by `> 1.5 GB`), and all `bench_ops --hash` digests match `before.csv` bit-for-bit across backends and thread counts.

### 5.32 XL peak-memory and scratch reduction in `feature_edges`, `agglomerate`, and `region_adjacency` {#perf-xl-peak-rss}

In the 10.37M-tet XL study (`doc/spikes.md` lines 56, 57, and 64), the three highest resident-memory spikes above the 6.3 GB setup baseline are `feature_edges` (**11.3 GB**, **+5.0 GB**, 56.85 s), `agglomerate` (**11.0 GB**, **+4.8 GB**, 51.66 s), and `region_adjacency` (**10.3 GB**, **+4.1 GB**, 39.25 s). **M**

- **State today (verified in `src/cpp/src/operations/`).**
  - `feature_edges.cpp`: `fe_rings` now moves `SelectionSkin::mFaceStart`/`mFaceNodes` directly into `rStart`/`rNodes` with in-place reversal when valid, and `ring_unit_normal` borrows `rMesh.Points().As<double>()` when `Float64` `(N, 3)` instead of allocating `surface_xyz` (tier-S `feature_edges` instructions 24.89 M -> 24.62 M, allocs 69 -> 66, digests unchanged). Inside `build_selection_skin` (`detail/face_skin.cpp`), all 4 × 10.37M = 41.5M tet faces are still sorted at once.
  - `agglomerate.cpp`: replaced `std::set<FrontierKey>` with a flat `std::vector<FrontierKey>` min-heap + lazy deletion (tier-S `agglomerate` allocs 83,876 -> 64,009 (-23.7%), instructions 71.64 M -> 67.23 M (-6.2%), digests unchanged); phase-scoped `GlobalFaces` release was measured with no tier-L peak gain. `region_adjacency` (`operations/interfaces.cpp`, 9.60 MB peak at tier S) holds `const detail::GlobalFaces gf = detail::build_global_faces(rMesh);` live across interface assembly and has not yet been profiled at XL.
- **Steps.**
  - **5.32.1 Chunked/radix skin extraction and XL measurement for `feature_edges`.** Replace the full-mesh face sort in `detail/face_skin.cpp` (`build_selection_skin`) with chunked/radix extraction and record tier-L/XL peak RSS.
  - **5.32.2 Remaining `agglomerate` allocations and `region_adjacency` XL RSS profile.** Profile the remaining `64,009` tier-S allocations in `agglomerate` (`valgrind --tool=dhat`) and profile `region_adjacency` (`operations/interfaces.cpp`) at tier L/XL to cut its `+4.1 GB` peak spike.
- **ABI.** Core-private: ABI unchanged.
- **Done when.** Extra RSS above setup at tier L and XL drops by `> 45%` across `feature_edges`, `agglomerate`, and `region_adjacency` (bringing all three under 8.8 GB at XL) with identical `bench_ops --hash` digests.

### 5.35 Parallel sweeps in `optimize_volume` and `adapt_volume`: the remaining serial passes {#perf-parallel-tet-sweeps}

`optimize_volume` and `adapt_volume` now run their worst-cell smoothing and their 2-3, edge-removal, and multi-face passes in parallel with results bit-identical to the serial sweep; what is left serial caps their thread scaling below the target. **M–L**

- **State today.** Worst-cell smoothing (`detail/tet_flips.cpp`, `tet_flip_smooth_worst`) runs as a wavefront; 2-3 and edge-removal passes judge candidates in `parallel_for` and commit serially; `tet_flip_pass_multi_face` now also evaluates disc candidates speculatively in `parallel_for` (recording consulted tets and reusing verdicts when all consulted tets remain alive, verified bit-identical across SEQ and OpenMP at 1 and 4 threads at tier S). Measured on a 4-core container (OpenMP, one run each, prior to speculative multi-face removal): `optimize_volume` tier M 16.6 s at 1 thread to 7.1 s at 4 (2.3×; SEQ was 25.0 s before roadmap 5.29's kernels and this item, 15.4 s after), tier L 86.2 s to 38.8 s (2.2×; SEQ 118.5 s to 81.3 s); `adapt_volume` tier M 14.1 s to 10.8 s (1.3×), tier L 21.0 s to 15.4 s (1.4×). Still serial: the rollback loop of `tet_flip_guarded_odt`, the commit loops, and `adapt_volume`'s priority-queue collapse and split passes, which mutate the mesh as they pop.
- **Steps.**
  - **5.35.4 Profile the 4-thread run.** Record where `optimize_volume` and `adapt_volume` spend their serial time at tier L (stage timers in `adapt_volume.cpp`, `perf` for `optimize_volume`) before choosing between the ODT rollback, `adapt_volume`'s queues, or the sorts. A parallel collapse or split pass that keeps the digests needs the same judge-then-commit split with a dependency check against earlier commits; one that does not keep them needs its own decision here. **M**
  - **5.35.5 Measure on 8 threads.** Repeat the timings with `OPENMP` and `THREADS` on the same 8-core machine. Report the median of five warm runs at 1, 4 and 8 threads. For each queue count popped, stale, rejected and committed candidates. Use a graded mesh with competing edits at a shared vertex to catch invalid reuse. Compare the first differing accepted edge and incident tetrahedra before looking at aggregate speedup. **S**
- **ABI.** Core-private (`detail/tet_flips.*`, `operations/adapt_volume.cpp`): ABI unchanged.
- **Done when.** On 8 threads (`OPENMP` and `THREADS`), `optimize_volume` and `adapt_volume` achieve `>= 3.5×` wall-clock speedup over one thread at tiers M and L, `SEQ` is no slower than today, and digests at 1, 4, and 8 threads agree bit-for-bit with the serial code.

### 5.38 Chunked parallel number parsing for the remaining large ASCII readers {#perf-ascii-chunked}

`detail/chunked_parse.hpp` (roadmap 5.7.2, closed) parses blank-separated numbers in parallel and `detail/file_source.hpp` memory-maps the file; `gmsh.cpp`, `vtk_read.cpp`, `vtk_xml.cpp`, `medit.cpp` and `stl.cpp` use them. Three large ASCII readers remain unmeasured: `obj.cpp`, `tecplot.cpp` and `ensight.cpp`. **S–M, measure first**

- **State today.** `grep -ln chunked_parse src/cpp/src/formats/*.cpp src/cpp/src/detail/*.cpp` lists the five above and `vtk_xml.cpp`; `read_row(op, format, ext, mesh)` in `src/cpp/benchmark/bench_ops.cpp` times a reader per format. Measured in December 2026 (tier L, one thread, temporary `read_row` rows not committed): `read_ply` 7.8 ms and `read_off` 3.1 ms over the cube's ~30,000-triangle boundary surface (below `chunked_parse_worthwhile`'s 32,768-token threshold for most runs; not adopted unless a tier-XL surface warrants it), `read_stl` 22.6 ms for comparison, and `read_su2` 186 ms over the 750,000-tetrahedron cube (mixed `type n0 n1 n2 n3 index` rows mean only the point block is a flat number run and an element-block gain requires restructuring the line loop first; not adopted). `obj.cpp`, `tecplot.cpp` and `ensight.cpp` remain unmeasured.
- **Steps.**
  - **5.38.1 Measure `obj`, `tecplot` and `ensight`.** Record the tier-L read time and the share spent in number parsing (`perf record` or `tools/bench_instructions.py`) for `obj.cpp`, `tecplot.cpp` and `ensight.cpp`.
  - **5.38.2 Adopt where it pays.** Call `parse_tokens` first in each reader whose number runs are long (OBJ's `v` lines are not a contiguous run of blank-separated numbers, so its gain may be nil; Tecplot block-format ASCII and EnSight ASCII geometry blocks are), keeping the serial loop as the fallback so values and errors do not change.
  - **5.38.3 Check.** `tools/bench_ops.sh … --hash` digests unchanged across backends and thread counts, and the reader fuzz regressions replayed.
- **Done when.** Each adopting reader reads a tier-L file at least 1.5 times faster on 4 threads with equal digests, and each reader that was measured and not changed is listed here with its number.

### 5.39 Remaining allocation hotspots after the December 2026 pass (octrees, `mesh_cad_surface_*`) {#perf-alloc-tail}

The December 2026 pass (shared kernels, CSR staging, and flat-table rewrites) was driven by a per-call-site heap profile: `valgrind --tool=dhat` on `build/bench-instructions/meshioplusplus_bench_ops_allocs --tier S --ops <op> --runs 1`, aggregating `pps` by call stack (`tbk` is the block count). Numbers are tier-S allocation counts after the pass. **S–M**

- **State today (landed and shared; do not redo).** `orient_rings` sorts with a tie-break instead of a buffered `std::stable_sort` and `clean` keeps per-thread polyhedron scratch (`clean_ragged` 166,090 -> 202; `simplexify_ragged`, `quality_ragged`, `feature_edges_ragged`, `poly_to_tet`, `subdivide_ragged`, `thicken` fall with it). The exact in-circle predicate runs on stack arrays (`pred_incircle_exact`; `pred_orient2d_exact` and it are `MIO_NOINLINE`). `Cdt2d` keeps one insertion's scratch as members (`mScratch*`) and offers `TrianglesAroundInto`. `boundary_layer`'s front test reuses its BVH stack, `offset_normals` and `feature_snap` reserve per-point lists exactly, and `read_openfoam` (2,154) and `read_nastran` (206) are closed under 5.34. In `operations/mesh_cad_face.cpp`, `stretched_cache` and `folded_cache` moved to flat open-addressing `McadTriBoolCache` (`mesh_cad_surface_refined` allocs 63,456 -> 57,375, instructions 218.1 M -> 189.8 M (-13.0%)). In the octree path, `bcc_octree_lattice` was chunked (64 chunks) with reused scratch, `tri_bvh_segment_hits_into` uses `thread_local` scratch, and `octree_mesh_optimize.cpp` replaced its `std::map` with a sorted flat vector (`octree_mesh_tet` 390,071 -> 227,260, `tetrahedralize_octree` 551,330 -> 326,891, instructions 4.08 B -> 4.00 B).
- **Steps.**
  - **5.39.1 Remaining `mesh_cad_surface_*` allocations (2,189 to 100,939).** Profile trimmed, quads and untangle separately (2,189, 100,939 and 97,028 allocations). Attribute setup shared with 5.43.2 once. Check growth in `mcad_mesh_face` buffers, `Cdt2d::InsertAt`'s `fresh` triangles, `McadGrid::AddPoint`, and `mcad_assemble_and_curve`'s edge map. Landed: `operations/mesh_cad_face.cpp` flattened `pending` and reused `judge`/`touched`/`flipped` in `surface_flips` (`mesh_cad_surface_refined` 53,647 -> 43,690, `mesh_cad_surface_sized` 52,138 -> 44,627, `mesh_cad_surface_quads` 100,939 -> 91,103); `detail/curved_triangle.cpp` replaced vector-returning `ct_lattice` with static constexpr degree-2/4 tables and `detail/curved_untangle.cpp` hoisted `was_valid` and flattened `touched` (`mesh_cad_surface_untangle` 97,028 -> 21,642 (-77.7%), `mesh_cad_surface_curved` 89,917 -> 68,953 (-23.3%), `mesh_cad_surface_quads` 91,103 -> 88,919, `boundary_layer` 25,565 -> 23,453 (-8.3%)).
  - **5.39.2 Remaining octree allocations (`octree_mesh_tet` 227,260, `tetrahedralize_octree` 323,777, `octree_mesh_hex_graded` 193,206, `octree_mesh_hex` 101,494, `octree_mesh_castellated` 27,123).** The December 2026 audit moved the named sites into their own items: the optimizer's incidence and buffers to 5.46, the stuffing pieces and lattice to 5.48, manifold repair, the dual construction and the projector to 5.50. What remains here is the castellated row and whatever 5.46.1's profile attributes to none of them.
  - **5.39.4 Multi-core and tier-L/XL verification.** Tier-S digest sweeps ran SEQ and OpenMP at 1 and 4 threads (206/206 bit-identical); `benchmark/instructions_S.csv` and `benchmark/allocs_S.csv` were re-recorded on Ubuntu 24.04 (`g++ 13.3.0`, `valgrind 3.22.0`). Run TBB, 8-thread timings, and tier-L/XL timings on an 8+ core host.
- **ABI.** Core-private throughout: ABI unchanged.
- **Done when.** Each site above is either reduced with identical digests and no gate row slower than 1%, or recorded here with the reason it was left.

### 5.43 Isolate boundary-layer cost and bound distance-query scratch {#perf-sdf-and-bl}

- **State today.** The tier-S rows in `benchmark/{allocs,instructions}_S.csv` include setup. Uniform-grid `compute_sdf` already chunks queries and hits (11,638,648 peak live bytes). Keep that row as a regression check. It does not measure arbitrary point batches. **S–M**

- **5.43.2 Separate meshing from extrusion.** The `boundary_layer` row costs 25,565 allocations and 1,081,561,461 instructions. Capture DHAT and Callgrind stacks for the whole row and a replay using the same prebuilt CAD surfaces. Charge meshing to 5.39.1. Within extrusion, compare collision traversal, normal smoothing and layer assembly before moving scratch out of loops. Test a narrow gap that stops growth early and an unobstructed stack. Preserve the stopping layer, connectivity and warnings. Target fewer than 5,000 allocations for the original end-to-end row and a 15% instruction reduction there or in `compute_sdf` (1,233,988,312 instructions).
- **5.43.3 Stream `sample_distance` inputs.** In `operations/sdf.cpp` this path still materializes both `queries(n)` and `hits(n)`. Build the soup, edge runs and query once. Read points into reusable chunks, call `query_distances_range` and scatter only signed distances. Separately profile the remaining `sdfop_query_points` allocation for non-grid locations before changing centroid generation. Compare 2D and 3D inputs at zero, one less than, exactly and one more than a chunk, including points on a shared edge. At fixed surface size, doubling a large point batch should grow only the required input and output storage.
- **Done when.** Record peak live bytes separately from RSS, compare tier S and M, and match the original hashes across SEQ, OPENMP, TBB and THREADS. Keep both changes core-private.

### 5.45 Separate streamline tracing from frame rendering {#perf-streamline-render}

- **State today.** The tier-S `render_streamlines_320x192` row records 727,040,563 instructions, 9,520 allocations and 12,003,828 peak live bytes. It combines 200 seeds in a rotating flow, a cut plane and 2× supersampling. The standalone `streamlines` row uses a different input and tracer. Subtracting its time would give a misleading estimate. **M**
- **5.45.1 Measure the stages.** Keep the same `with_flow` mesh and camera in `src/cpp/benchmark/bench_ops.cpp`. Time `prepare_render` separately from repeated `render_scene` calls. Vary only the seed count, then only supersampling. Record bucket candidates per successful sample, traced vertices and bytes allocated per seed. Profile `SlField::Locate` separately from rasterisation.
- **5.45.2 Optimise the measured cost.** If tracing dominates, try caching tetrahedron edge vectors and determinants in `detail/streamlines.cpp`. Retain division order and the first containing simplex on a shared face. If line assembly dominates allocations, reuse the backward and forward buffers per worker and concatenate in seed order. Measure each change alone and reject a cache that costs more peak memory than it saves in time at tier M.
- **5.45.3 Check the complete frame.** `frame_of` hashes pixels and cell IDs only. Add a companion parity test for `mColored`, limits and ordered notes with a long component label, non-finite values and a clipped face. Compare a one-shot render with repeated draws of a prepared scene under ASan. Include a seed exactly on a shared face, an outside seed and a degenerate tet.
- **Done when.** Cut tier-S instructions by 15% or allocations by half without increasing peak live bytes by more than 5%. Require identical trace order, frame hashes and metadata on SEQ and four-thread OPENMP, then repeat at tier M before updating either gate.


### 5.46 The octree tetrahedral optimizer: flip passes without `optimize_volume`, persistent buffers {#perf-octree-optimizer}

The profile of `octree_mesh_tet` in [benchmarks](../benchmarks.md) puts the optimizer at 48% of the row (dihedral angles 24%, the flips through `optimize_volume` 16%), and a uniform sphere spends about 23 of its 28 s outside the stuffing. Each fit round goes through more layers than the flips need. **S–M**

- **State today.** `octree_mesh_optimize` (`operations/octree_mesh_optimize.cpp` lines 296–323) runs once per fit round (5 by default). Each round builds a `Mesh` with `mesh_from_soup` and calls `optimize_volume`, which copies the points and cells into its own buffers and runs four serial whole-mesh scans whose results this caller never reads (`min_quality` and `min_dihedral`, `optimize_volume.cpp` lines 192, 200, 288 and 289). On return, `octmo_angles` is evaluated twice over every tet (lines 316–317). Each round also rebuilds `octmo_incidence` (lines 96–103) as one vector per point and copies `before = pts` (line 191), `smooth_odt_pass` rebuilds its own cell table and incidence on every call (`smooth.cpp` lines 1370–1383), and the write-back (lines 343–346) copies `mPoints`, `mOnSkin` and `mFeature`. Tier S: `octree_mesh_tet` 4.72 G instructions and 227,260 allocations, `tetrahedralize_octree` 4.00 G and 323,777.
- **Steps.**
  - **5.46.1 Profile.** Record DHAT and Callgrind call stacks for `octree_mesh_tet` and `tetrahedralize_octree`, and split the cost by fit round into smoothing, sliders, floor guard and flips.
  - **5.46.2 Call the flip passes directly.** With `mRelocate=false` the pin mask is never read, so call `tet_flip_pass_23` and `tet_flip_pass_32` (`detail/tet_flips.hpp`) on the optimizer's own coordinates and tets. Compute the bounding box, `eps_len` and `eps_vol6` exactly as `optimize_volume.cpp` lines 170–184 do, and orient with `tet_flip_orient_positive`. Reuse the angle arrays the floor guard's last sweep left, and compute angles only for tets whose sorted corner key is new after the flips.
  - **5.46.3 Persistent buffers.** One coordinate buffer for all rounds; a `detail/vertex_cell_csr.hpp` incidence rebuilt only when a flip is accepted; an overload of `smooth_odt_pass` that takes a prebuilt table and incidence; moves instead of copies in the write-back.
- **ABI.** Core-private: unchanged.
- **Done when.** The `octree_mesh_tet` and `tetrahedralize_octree` digests and goldens are unchanged on SEQ, OPENMP and THREADS at 1, 4 and 8 threads, and instructions fall by at least 15% and allocations by at least half on both rows.

### 5.47 Octree prepare and flood: tree build, balance and surface marking {#perf-octree-prepare}

This stage runs before every octree output, tetrahedral and hexahedral alike; [benchmarks](../benchmarks.md) measures the flood at up to 1.3 s on uniform meshes, mostly in `octm_blocked`. **M**

- **State today.**
  - **Refresh.** `octree_adaptive_refresh` (`detail/octree_size_field.cpp` lines 447–468) runs twice in `octm_prepare` and once per castellated iteration. It retests every inherited candidate triangle against every new leaf, including leaves whose key and level did not change, and allocates one vector per leaf.
  - **Blocked leaves.** `octm_blocked` (`octree_mesh.cpp` lines 265–315) scans every finest-level (y, z) row of each triangle's box and skips only along x, so a coarse leaf of span s is located and tested about s² times; it allocates one vector per triangle.
  - **Neighbour loops.** The flood's deep-leaf loop (`octree_mesh.cpp` line 411) and the castellated mark loop (`octree_mesh_castellated.cpp` line 93) allocate a neighbour vector per leaf inside `parallel_for`.
  - **Serial balance and dilate.** `linear_octree_balance` (`detail/linear_octree.cpp` lines 332–337) scans all leaves serially once per level, `linear_octree_dilate` (lines 367–380) generates up to 124 requests per seed serially, and `linear_octree_pair` (lines 411–428) rebalances the whole tree each round.
  - **Smaller items.** `octree_adaptive_build` (line 391) allocates eight children for leaves that do not split; `build_tri_bvh` (`detail/tri_bvh.cpp` lines 129–148) and `octree_skin` (lines 117–139) compute centroids, keys and normals serially.
- **Steps.**
  - **5.47.1 Reuse unchanged leaves.** When a new leaf's key and level equal its origin's, move the old candidate list instead of retesting it: it is the same `octree_prim_hits` call on the same box.
  - **5.47.2 Mark each blocked leaf once per triangle.** Descend aligned cubes from the roots, test each leaf with the same `tri_box_overlap` call, and set flags with an idempotent atomic OR. Pruning at an internal cube relies on the separating-axis test being monotone in the box: keep a slack until a test proves it.
  - **5.47.3 Parallel loops that do not change the result.** Balance by parallel mark-then-compact per level; dilate by count, prefix-sum and fill (the requests are sorted afterwards anyway); rebalance only the leaves just split in `pair`; allocate children only for leaves that split; `thread_local` neighbour buffers; `parallel_for` over the per-triangle setup loops. The BVH's node-moment loop stays serial, because its order fixes the bits.
- **ABI.** Core-private: unchanged.
- **Done when.** The `octree` row and the prepare stage of the `octree_mesh_*` rows fall in instructions and allocations with identical digests, and the flood time of the uniform cases in [benchmarks](../benchmarks.md) is re-recorded at tier L at half or less.

### 5.48 BCC lattice and isosurface stuffing: allocations, peak memory and bounded skin queries {#perf-octree-stuffing}

Stuffing is 35% of `octree_mesh_tet` (`fast_windings` 17%, cut points 16%), and its peak memory sets the largest mesh `mMaxTets` (100 million by default) can reach. **M**

- **State today.**
  - **Pieces.** `isosurface_stuff` (`detail/isosurface_stuffing.cpp` lines 239–259) builds heap `near` and `far` vectors for every tet it splits; its output assembly (lines 261–293) copies `mPoints`, `mCentre` and `mPinned` without reserving.
  - **Lattice memory.** `bcc_octree_lattice` (`detail/bcc_octree_tets.cpp` lines 268–310) holds per-chunk tets, `keys` and `unique_keys` at once, about 240 bytes per tet; `octree_mesh_tetra.cpp` line 88 copies `lattice.mTets`, and `mKey` and `mIjk2` stay alive through the stuffing. Vertex numbering does four binary searches per tet, and `is_corner` (lines 183 and 190) one per segment midpoint.
  - **Skin queries.** The on-skin tests (`octree_mesh_tetra.cpp` lines 98–109), the cut callback (lines 158–163), the dual-centre test of `octmh_graded` (`octree_mesh_hex.cpp` line 356) and the per-hex test (lines 1153–1162, serial) need only whether a point lies within a small distance, but run an unbounded nearest search; the cut callback also builds batch-of-one vectors behind a `std::function`. `sd_nearest_triangle` already takes a squared limit (`detail/surface_distance.cpp` line 573).
- **Steps.**
  - **5.48.1 Fixed piece buffers.** Each side of a cut yields at most three tets: a fixed array and a count per side (or count, prefix-sum and fill flat arrays), then reserve, move and fill the output at prefix-sum offsets in the existing order.
  - **5.48.2 Lattice peak memory.** Sort and deduplicate the keys per chunk, keeping the lowest type per key as the pair sort does today, then k-way merge; free each chunk's tets once its keys exist; move `mTets` into the stuffing mesh and release `mKey` and `mIjk2` once the points are built; number vertices by rank from the sort pass and answer `is_corner` from neighbour leaves.
  - **5.48.3 Bounded queries.** A core-private `query_closest_points_within` with a per-point squared limit, and a scalar single-point query beside it. Callers keep their own `<=` / `<` comparison, so a result inside the band is the global nearest, as the comment at `surface_distance.cpp` lines 637–639 states. Batch the serial per-hex loop.
- **ABI.** Core-private if the queries stay out of the installed `surface_distance.hpp`; otherwise a Tier C addition with an [ABI review](../abi_reviews.md) row.
- **Done when.** Digests unchanged, tier-S peak live bytes of `tetrahedralize_octree` down by at least 30%, the stuffing stage's allocations halved, and tier-L peak RSS recorded before and after.

### 5.49 Octree tetrahedral repair passes: volume fix, chain gaps, feature snap and Hausdorff {#perf-octree-repair}

These passes are cheap on the benchmark cube but grow with the number of creases, gaps and degenerate tets, which is where scans spend their time. **M**

- **State today.**
  - **Volume fix.** In `octree_mesh_fix_volumes` (`octree_mesh_tetra.cpp`), `any_tet` (lines 656–665) is a serial full scan run up to 17 times; `faces_of` (lines 822–831) is a `std::map` from a sorted triple to a vector, about 4·T nodes; `valid` builds a `std::map` per skin collapse (line 691); each degenerate tet allocates its own `edges` (line 734) and `shell` (line 932) vectors.
  - **Chain gaps.** `octree_mesh_fill_chain_gaps` (lines 401–432 and 593) re-sorts the whole boundary after every fill, O(gaps · T log T).
  - **Feature snap.** `feature_snap` (`detail/feature_snap.cpp` lines 373–437) and `octmh_snap` (`octree_mesh_hex.cpp` lines 108–141) allocate mesh-sized distance and predecessor arrays per chain, scan every boundary vertex per corner, and the tet variant recomputes `feature_snap_on_polyline` on every relaxation.
  - **Hausdorff.** `octree_mesh_hausdorff_to_skin` (lines 1120–1127) builds the input skin as a new `Mesh` at each of its three call sites, although `rS.mQuery` already indexes it.
- **Steps.**
  - **5.49.1 Volume fix.** A parallel any-of (a max-reduction over a flag), a sorted vector of (key, tet) in place of `faces_of`, and fixed arrays for edges and shells (at most 12 edges).
  - **5.49.2 Chain gaps.** Update `triangles` and `incident` locally around each filled pocket, assigning ids in the same sorted-face order.
  - **5.49.3 Feature snap.** Allocate the arrays once and reset only the touched entries; memoize the distance to each chain; find corner candidates through a spatial grid, then sort by (distance, vertex) as today.
  - **5.49.4 Hausdorff.** Reuse the skin query for the output-to-skin direction. It must reproduce `hausdorff_distance`'s sampling (`mFaceSamples = 2`) exactly; the goldens decide.
- **Fixtures.** A scan with hundreds of creases and a skin with gaps, as tier-S rows, since the cube exercises none of this.
- **ABI.** Core-private: unchanged.
- **Done when.** The new rows are at least twice as fast with identical digests, and the cube rows do not get slower.

### 5.50 Octree hexahedral outputs: manifold repair, dual construction and the projector {#perf-octree-hex}

`octree_mesh_hex` makes 101,494 allocations and `octree_mesh_hex_graded` 193,206 for 16 MB in total: many small allocations. **M**

- **State today.**
  - **Manifold repair.** `hexfit_star_repair` (`detail/hex_fit.cpp` lines 148–264), run through `hex_make_manifold` in `octmh_graded` and twice per material level in `octmh_nest`, re-examines every node on every outer pass: it copies the star (line 214), rebuilds the link as a vector of vectors (line 218), allocates a work-list per component (line 197) and finds hexes with a linear `std::find` (line 233).
  - **Dual construction.** In `detail/hex_dual_schemes.cpp`, `hds_grid` (lines 226–299) uses a `std::map` for face ids, two unordered maps and seven vector-of-vector tables; `HdsPrimal` (lines 1295–1333) keys a `std::map` on `std::vector<int32>` and copies the key on every lookup; `hds_primal` (line 1338) rebuilds the grid's vertex map; `hex_dual_mesh` (lines 1576–1579) re-runs the serial `linear_octree_check` and `is_paired` on a tree `linear_octree_pair` has just produced.
  - **Projector.** The projector of `hex_untangle` (`octree_mesh_hex.cpp` lines 943–965) makes batch-of-one queries through a `std::function` for each candidate, up to 30 per node over 50 sweeps.
  - **Fallback fit.** The fallback (lines 1304–1315) runs a second complete fit after the first.
- **Steps.**
  - **5.50.1 Manifold repair.** Skip stars whose hexes are all kept or all removed; re-check only nodes whose star changed since they were last checked, in ascending order within a pass; search stars of eight or fewer hexes with a bitmask instead of the heap.
  - **5.50.2 Dual construction.** Face ids are internal: key faces on a fixed four-integer key in a flat hash table and keep poly insertion order; CSR adjacency tables; centroids and labels in parallel, then one serial pass for `point_of` in vertex order; the tree checks in debug builds only.
  - **5.50.3 Projector.** The scalar queries of 5.48.3, with the projector a template parameter of `hex_untangle`. The Gauss–Seidel order of `hex_untangle` is the algorithm and stays serial.
  - **5.50.4 Fallback.** Run the two fits concurrently; they only read the shared setup.
- **ABI.** Core-private: unchanged.
- **Done when.** Allocations of `octree_mesh_hex` and `octree_mesh_hex_graded` fall by at least two thirds and instructions by 20%, with identical digests and goldens.

### 5.51 `adapt_volume`: the envelope test and rejected collapses {#perf-adapt-envelope}

`adapt_volume` is the heaviest tier-S row, 19.39 G instructions, about twice `optimize_volume`. Its profile in [benchmarks](../benchmarks.md#profiling-adapt-volume-and-conservative-interpolate) gives overlapping Callgrind shares: `InEnvelope` 27%, `SmoothInteriorPass` 27%, `SwapPass` 15%, `TryCollapse` 15%, and `tet_min_dihedral` 19% inside them. 5.35 parallelises the queues; this item makes each attempt cheaper and stops repeating rejected ones. **M**

- **State today.**
  - **Envelope.** `InEnvelope` (`adapt_volume.cpp` lines 1458–1495) reads only `mFound` (lines 1491–1493) but runs a full nearest search with `sqrt` and `sd_feature_normal` through `query_surface_projections_filtered` (`surface_distance.cpp` lines 767–795) for every sample before checking any. Each face's corner samples are its vertices, shared by about six faces, and its midpoints are bitwise equal from either neighbour, so about 40% of the queries at `n = 2` repeat.
  - **Collapse.** `CollapsePass` (lines 965–974) tries `TryCollapse(B, A)` after `TryCollapse(A, B)` fails, recomputing `SharedTets` and `LinkCondition` (lines 790–860), which is symmetric in A and B; every iteration retries the same rejected edges.
  - **Guards.** `TryCollapse`, `TrySplit` and `StarValid` (lines 901–904, 1061–1064 and 1624–1627) compute `tet_volume6` and the exact sign, then call `Quality` (lines 323–330), which computes both again; `old_min` (lines 887–892) evaluates the whole star before the cheap rejects. Nothing caches a tet's quality between calls.
  - **Boundary lookups.** `BoundaryFacesOf` and `OnBoundary` (`detail/tet_remesh.cpp` lines 241–278) hash three faces of every tet in the star, and `ReverseCovered` (lines 1408–1413) does it for every vertex in `around`.
- **Steps.**
  - **5.51.1 An existence query.** A core-private `any_triangle_within_filtered` that stops at the first accepted triangle within the limit, with the kernel and box bound of `sd_nearest_triangle_if`; try the triangle that answered the face's previous sample first, and return `false` at the first failing sample.
  - **5.51.2 Deduplicate samples.** Sort and deduplicate the envelope samples by (point bits, patch) before querying.
  - **5.51.3 Cheaper guards.** A `QualityUnchecked`; checks ordered inversion, length, quality (the same reject order, so the same counters); a per-tet quality cache (NaN for unknown) invalidated by `SetPoint`, the in-place rewrite of `CommitCollapse`, the smoothing passes and `ReplaceTets`.
  - **5.51.4 Per-vertex boundary rows.** Keep each vertex's boundary faces in a sorted row, as `decimate_volume`'s `vboundary` does, updated in `Build`, `CommitSplit` and `CommitBoundaryCollapse`.
  - **5.51.5 Remember rejected collapses.** Compute the link verdict once per edge; keep a per-vertex stamp bumped by any topology or position change in its star (including the ring vertices `CommitCollapse` does not bump today); cache `(A, B, direction) → (reason, stamp)` and replay `CountReject` so the report's counters are unchanged. The cache is exact only if its dependency set is complete (both stars, plus the boundary 2-ring for the envelope and `ReverseCovered`): prove it with `MESHIOPLUSPLUS_ADAPT_VOLUME_CHECK=1` and the digests first.
- **ABI.** Core-private: unchanged.
- **Done when.** `adapt_volume` instructions fall by at least 30% at tier S with identical digests and report counters on SEQ, OPENMP and THREADS at 1, 4 and 8 threads, and a new profile shows 5.51.1 and 5.51.2 halving the `InEnvelope` share.

### 5.52 `adapt_volume`: allocations and the interior-smoothing rollback {#perf-adapt-alloc}

254,348 allocations at tier S, most of them in the boundary paths. **S–M**

- **State today.**
  - **Boundary allocations.** `BoundarySmoothPass` allocates `nb` (line 1657), `s` (1683), `around` (1699), `FaceGeometry` (1704) and the `ReverseCovered` result (1418) per surface vertex per iteration; `ProjectToPatch` (line 1446), the hits vector of `InEnvelope`, `BoundaryCollapse` (lines 1535–1577) and the boundary path of `TrySplit` (lines 1090–1117) allocate per call; `CommitCollapse` (line 927) and `CommitSplit` (line 1148) copy their `moving` and `shared` sets.
  - **Incidence rebuild.** `ReplaceTets` (`tet_remesh.cpp` lines 386–391) calls `BuildVertexTets`, whose `mVertexTets.assign(n, {})` (line 104) frees and reallocates every row after each swap pass that changed something.
  - **Rollback.** `SmoothInteriorPass` (lines 1801–1836) repeats serial full sweeps over every tet, tombstones included, running exact `orient3d` until nothing reverts. This is not the `tet_flip_guarded_odt` rollback 5.35 names.
  - **Smaller items.** `NumAliveTets` (`tet_remesh.cpp` line 216) is a full scan; tombstones are compacted only by a successful swap pass, so with `mEnableSwap=false` the tet array only grows; `StarAmips` (lines 1860–1866) recomputes the `tet_mean_ratio` `Quality` already returned; `Measure` (lines 694–698) evaluates the minimum dihedral twice in that mode.
- **Steps.**
  - **5.52.1 Scratch buffers.** Member scratch buffers, `_into` variants of `FaceGeometry`, `ProjectToPatch` and the queries, and moves in the commits. Attribute the allocations with DHAT first, as 5.39 did.
  - **5.52.2 Keep row capacity.** Clear each row instead of reassigning in `BuildVertexTets`.
  - **5.52.3 Parallel judging for the rollback.** In the first sweep compute every candidate tet's sign in `parallel_for`; the serial pass re-evaluates only tets touching a vertex reverted earlier in that sweep, and later sweeps visit only those tets, in ascending order.
  - **5.52.4 Small fixes.** A live-tet counter; order-preserving tombstone compaction above a dead fraction; `e += 1.0 / q` in `StarAmips`; one `Measure` call.
- **ABI.** Core-private: unchanged.
- **Done when.** `adapt_volume` allocations fall by at least 60% at tier S with identical digests, and peak live bytes do not rise.

### 5.53 The shared flip kernels: quality cache, merged tables and 32-bit corners {#perf-tet-flip-kernels}

`optimize_volume` (9.20 G instructions at tier S, 823 s at XL in [spikes](../spikes.md)) and the swap pass of `adapt_volume` share `detail/tet_flips`. 5.35 parallelises their serial passes; this item removes repeated work inside them. **M**

- **State today.**
  - **Quality recomputed.** `tet_flip_pass_23` (`tet_flips.hpp` line 204), `tet_flip_pass_edge_removal` (`tet_flips.cpp` lines 472–473), `tet_flip_pass_multi_face` (lines 601–602), `tet_flip_smooth_worst` (lines 1117–1119) and the floors of `tet_flip_guarded_odt` (lines 259–263) each recompute `tet_flip_worst_q` for every tet, three to four full evaluations per sweep, though flips move no coordinates.
  - **Tables re-sorted.** Each sweep re-sorts the face and edge tables from scratch with four or five `parallel_sort` calls over 24- to 40-byte records (`tet_flips.hpp` lines 173–182; `tet_flips.cpp` lines 59–68, 459–468 and 549–568).
  - **Duplicate work.** `smooth_odt_pass` (`smooth.cpp` lines 1379–1380) and `tet_flip_guarded_odt` (line 258) build the same vertex-to-tet table; the edge-removal commit loop (lines 510–513) repeats the triangulation search its judging phase did; the multi-face speculation (lines 751–771) makes three heap vectors per candidate and gates on `#ifndef MESHIOPLUSPLUS_PARALLEL_SEQ` (line 735) where the other passes use `kTetFlipSerialBackend`.
  - **64-bit corners.** `TetCorners` and `TetFlipTet` store corners as 64-bit integers, although `TetRemeshStore::Build` already caps points at 2³².
  - **Serial reductions.** `min_quality`, `min_dihedral` and the final orientation of `optimize_volume` (lines 186–200 and 317–321) are serial passes.
- **Steps.**
  - **5.53.1 A quality cache.** A per-tet quality array (NaN for unknown) passed through the passes, compacted with `rTets`, and invalidated for the tets of moved vertices after ODT and the worst-cell smoothing.
  - **5.53.2 Merge instead of re-sort.** Surviving records keep their order under a monotone renumbering: sort only the new tets' records and `std::merge`; new tets come last, so ties still break by ascending tet. Re-profile first, since the 7.4% share is from 2023.
  - **5.53.3 Small fixes.** The first round's star minima of `tet_flip_guarded_odt` in parallel; one vertex-to-tet table per sweep; the edge-removal triangulation stored from the judging phase; flat offset arrays in the speculation; one serial-backend constant; `parallel_reduce` for the minima of `optimize_volume`.
  - **5.53.4 32-bit corners.** `uint32` corners in the stores and records, halving tet storage and sort traffic; `optimize_volume` takes the same cap.
- **ABI.** Core-private: unchanged.
- **Done when.** `optimize_volume` instructions fall by at least 15% at tier S, and tier-L peak RSS by at least 25% after 5.53.4, with identical digests across backends and thread counts.

### 5.55 Volume stop rules and vertex order: decisions that change output {#perf-volume-decisions}

Items 5.46 to 5.53 keep every digest; the larger gains change output, so each needs a recorded decision and re-recorded goldens. **S, design pass first**

- **State today.** The stop rule of `optimize_volume` (`optimize_volume.cpp` line 283) needs `moved == 0`, and guarded ODT nearly always moves something, so a run takes all 10 sweeps of `mMaxIterations`. Almost every `adapt_volume` benchmark case stops at its iteration cap, not at its 1% rule (line 2184). Split vertices and flip-created tets are appended, so locality decays over the sweeps. Guard 6 of `decimate_volume` computes a polyhedron volume where an exact sign would answer, and `EdgeLength` (`detail/size_field_utils.cpp` lines 39–50) takes one `log` per non-uniform edge.
- **Decisions to take.** Measure each first and record the decision in [benchmarks](../benchmarks.md):
  - **A stall stop for `optimize_volume`**: stop when a sweep makes no flips and no worst-cell moves and its largest ODT displacement is under a tolerance; first count how many of the 10 sweeps do real work.
  - **A dirty-region schedule for `adapt_volume`**: skip vertices rejected earlier whose stamps (5.51.5) have not changed, and reconsider the 1% rule.
  - **Hilbert reordering before adaptation and optimisation**, through `reorder(method="hilbert")`; queue tie-breaks and sweep order change with it.
  - **The exact sign for guard 6** of `decimate_volume`.
  - **Per-vertex `log h` in `EdgeLength`**, which moves split and collapse thresholds in the last bits.
- **Done when.** Each idea is either adopted, with re-recorded goldens, `CHANGELOG.md` lines and its quality distribution compared with today's, or recorded in the [non-goals](#non-goals-and-decisions-taken) with its numbers.

---

---

[← Back to Roadmap overview](../roadmap.md)
