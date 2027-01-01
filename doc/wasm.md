# WebAssembly / JavaScript

## Exodus series and pipeline Version 2

`createExodusTimeSeriesWriter(path)` returns a handle wrapper with `writePointsCells(mesh)`, `writeData(time, mesh)`, `flush`, `finalize`, `numSteps`, `finalized` and idempotent `close`. It uses MEMFS, fixes geometry/sets/attributes once and retains no step history. Shipped netCDF-enabled artifacts support it; custom builds without netCDF throw a named dependency error. Invalid/stale native handles fail rather than accessing freed memory. See [Exodus](./formats/exodus.md#stateful-series-writing).

`runPipeline` accepts [Version 2 spatial documents](./pipeline.md#version-2-spatial-multi-mesh-steps) with per-step file `Inputs` and terminal Split/Partition `Output.Pattern` (`{key}`/`{part}`), all in MEMFS. Version 1, `convertSurfaceOps`/`surfaceBuffersOps` and the browser viewer's per-mesh chip pipeline are unchanged; spatial branches and transient sequence schemas are separate.

## Pipeline reports

`runPipeline` already returns the shared structured report object (`steps`, `warnings`). The new C/Fortran/Julia/R caller-buffer report APIs use the same names and PascalCase counters; non-finite counters serialize as JSON `null`. See [pipeline reports](./pipeline.md#structured-reports-on-the-flat-abi).

For a sequential-only local artifact, run the complete WASM smoke suite with `MESHIOPLUSPLUS_WASM_VARIANT=seq node tests/wasm/smoke.mjs`; the default still exercises the threaded artifact and checks its OpenMP backend.

## MED named meshes

HDF5-enabled artifacts expose `medMeshNames(path)`, `readMedNamed(path, name, {timeStep: 0, lenient: false})` and `writeMedMulti(path, meshes, names, {version: '4.1.0'})`; paths refer to MEMFS. Named reads include the MED side channel as `mesh.info`. Names must be unique/nonempty, without `/` or `@`; ordinary nodal/element profiles expand with NaN fill. Artifacts without HDF5 throw a capability error. See [MED](./formats/med.md#native-named-meshes-and-profiles).

XDMF series `writePointsCells(mesh)` now stores the mesh's fixed point/cell/side regions once with the shared topology. Existing step, flush and append calls retain them without new arguments; `readMeshSelective` returns the regions at every selected step. See [shared named regions](xdmf_time_series.md#shared-named-regions).

Native serial VTK XML reads (`vtu`, `vtp`, `vts`, `vtr`, `vti`) support multiple pieces without welding, appended raw/base64 arrays, UInt32/UInt64 headers and either byte order, including selective reads and metadata summaries. VTP/VTS/VTR/VTI writers remain inline; optional codecs follow the WASM build. Legacy `vtk` also reads structured points, structured grids and rectilinear grids in ASCII and big-endian binary through the existing `readMesh` API. See [formats](formats.md).

The C++ core also compiles to WebAssembly and ships as an npm package, [`@meshioplusplus/wasm`](https://www.npmjs.com/package/@meshioplusplus/wasm), for reading and writing meshes in the browser or Node.js. (It is one of two "flat" bindings over the same core and shared format-dispatch registry — the other is the [C API](/c_api).)

## Install

```sh
npm install @meshioplusplus/wasm
```

## Lean and full builds

The package ships two pairs of artifacts behind one loader (v17.2.0, roadmap 6.2). The **lean** pair, `meshioplusplus_wasm` and its threaded flavour `meshioplusplus_wasm_mt`, is the default: MIT, with every library in it permissively licensed except Eigen (MPL-2.0, the MED transpose; see [Licence](#licence)). The **full** pair, `meshioplusplus_wasm_full` and `meshioplusplus_wasm_full_mt`, has the same core and the same JS API, linked with every optional library the Emscripten toolchain cross-compiles: [OpenCASCADE](https://github.com/Open-Cascade-SAS/OCCT) 7.6.3 (reading [STEP](./formats/step.md#reading) and [IGES](./formats/iges.md), and [`fitCad`](#fitcad)), [zstd](./codecs.md) and lz4 (VTK XML block compression), bzip2 (libMesh `.xda.bz2`/`.xdr.bz2`), the serial KaHIP kaffpa partitioner (`partition` with `method: 'kahip'`), [Netgen](https://github.com/NGSolve/netgen) 6.2.2401 (`tetrahedralize` keeping the surface's triangles), and [MMG](./mmg.md) 5.8.0 (`adapt`, `discretizeLevelset` and `meshDomain`; [below](#mmg-in-the-full-artifact)).

```js
const lean = await loadMeshioPlusPlus();                    // the default, MIT
const full = await loadMeshioPlusPlus({}, { full: true });  // OpenCASCADE + codecs
full.buildFlavour();   // 'full'
full.hasOcct();        // true; hasZstd(), hasLz4(), hasBzip2(), hasNetgen(), hasMmg() too
```

`full` takes the same `variant` (`'auto'`, `'mt'` or `'seq'`) as the lean pair, and only the artifact loaded is fetched: a page that never asks for `full` never downloads it. Ten reporters tell which artifact loaded and what it carries, beside `hasCgnslib()`: `buildFlavour()` (`'lean'` or `'full'`), `hasOcct()`, `hasZstd()`, `hasLz4()`, `hasMeshopt()`, `hasDraco()`, `hasBzip2()`, `hasKahip()`, `hasNetgen()` and `hasMmg()`, all false in the lean pair and true in the full one (`hasMmgElas()` is false in both), and `availableFormats()` lists `step` and `iges` among the readers only where OpenCASCADE is linked (`step` is a writer in both: the faceted solid needs no kernel). Reading a STEP or IGES file in the lean artifact, or calling `fitCad` with `backend: 'occt'`, throws an `Error` that names `loadMeshioPlusPlus({}, {full: true})`, as `tetrahedralize` with `backend: 'netgen'` does; `fitCad` with the default `backend: 'auto'` runs the kernel-free native backend there (since v17.9.0). The loader checks `buildFlavour()` against what it was asked for, as it checks `parallelBackend()`, so a `locateFile` that hands the full glue the lean `.wasm` (or the reverse) fails at load with a `MeshioPlusPlusLoadError` (its `full` field set) rather than at the first CAD call.

| Artifact | `.wasm` | `.mjs` | Carries |
| --- | --- | --- | --- |
| `meshioplusplus_wasm` (lean) | 13.5 MB (4.5 MB gzipped) | 94 kB | HDF5, netCDF, CGNS, zlib, gidpost, Eigen (MED transpose, MPL-2.0) |
| `meshioplusplus_wasm_mt` (lean, threaded) | 14.2 MB (4.7 MB gzipped) | 113 kB | the same, with OpenMP over pthreads |
| `meshioplusplus_wasm_full` | 26.2 MB (8.8 MB gzipped) | 98 kB | the lean libraries, plus OpenCASCADE, zstd, lz4, meshoptimizer, Draco, bzip2, KaHIP (serial kaffpa), Netgen (nglib), MMG (libmmg) and CutCells |
| `meshioplusplus_wasm_full_mt` (threaded) | 26.6 MB (9.0 MB gzipped) | 118 kB | the same, with OpenMP over pthreads |

Measured for v17.2.0 with Emscripten 6.0.3 (`gzip -9` in parentheses; a server's Brotli does better). OpenCASCADE's modelling, healing, meshing and STEP/IGES toolkits about double the binary, which is why the full pair is opt-in. MMG (October 2026, Emscripten 6.0.3, roadmap 3.1.8) adds 0.99 MB to the full `.wasm` (0.35 MB gzipped) and nothing to the `.mjs`: measured on the sequential full artifact built twice in the same configuration (OpenCASCADE and HDF5 left out to keep the comparison quick), 14.76 MB (5.12 MB gzipped) without MMG and 15.75 MB (5.47 MB gzipped) with it, 6.7% more.

**Bundlers.** The lean pair's imports are literal, so Vite, webpack and the rest emit both chunks as before. The full pair's import is computed at run time on purpose: a bundler that saw it would put the full bytes into every lean bundle (the browser viewer, a single-file Vite build, is checked in CI to carry none of them). Under Node and native browser ESM it resolves next to the package's `src/index.mjs` with no setup; a bundled app copies `dist/meshioplusplus_wasm_full*.{mjs,wasm}` into its assets and passes `{ full: true, fullGlue: url }` with a `locateFile` returning the matching `.wasm`.

**The 64-bit artifact.** A fifth artifact, `meshioplusplus_wasm_64` (v24.0.0, roadmap 5.13), is the lean sequential build with 64-bit pointers: the same libraries, formats and JS API, and a heap that grows to 16 GB instead of 4 ([the heap ceiling](#the-heap-ceiling)). It loads only on request, `loadMeshioPlusPlus({}, { memory64: true })`, because it is a little slower and needs a runtime with Memory64: Node 24, Chrome 133 or Firefox 134; Safari has none yet, and there the load fails with a `MeshioPlusPlusLoadError`. It has no threaded and no full variant (`memory64` with either throws a `TypeError`). Its import is computed like the full pair's, so a bundled app copies `dist/meshioplusplus_wasm_64.{mjs,wasm}` and passes `{ memory64: true, memory64Glue: url }`. Sizes at v24.0.0, side by side: 24.7 MB (8.2 MB gzipped) against 23.2 MB (7.9 MB gzipped) for the 32-bit lean `.wasm`.

### Licence

The lean pair is MIT, and its bundled libraries (zlib, HDF5, netCDF, CGNS, the vendored gidpost) are all permissively licensed; the one exception is Eigen (MPL-2.0, file-level copyleft), which the lean build compiles in for the MED transpose. The full pair also links **OpenCASCADE, licensed under the LGPL 2.1 with the OCCT exception, Netgen, licensed under the LGPL 2.1, and MMG, licensed under the LGPL 3.0**, statically, so it is not plain MIT; the package's licence expression says so (`MIT AND (LGPL-2.1-only WITH OCCT-exception-1.0) AND LGPL-2.1-only AND LGPL-3.0-or-later`). An application that ships the full artifact takes on the LGPL's obligations for OpenCASCADE, Netgen and MMG (not for meshio++), the central one being that a recipient can relink against a modified library: the artifact is rebuilt from source by `build/build-wasm-deps.sh --full` (OpenCASCADE at the pinned tag `V7_6_3`, commit `b079fb98…`, unpatched; Netgen at `v6.2.2401`, commit `2ff88645…`, and MMG at `v5.8.0`, commit `4d8232c8…`, each with its one build patch in `build/patches/`) and `build/configure-wasm.sh --full-only --build`. MMG is built without ELAS, the GPL-3.0 library its `move` needs, which would make the full pair a GPL-3.0 work. The package's `THIRD_PARTY_NOTICES.md` lists every bundled component with its version and licence; natively the PyPI wheels and the release CLI binaries link the same commit statically too, and a source build links a system OpenCASCADE when it finds one ([fit CAD](./fit_cad.md#getting-opencascade)).

### What stays out

Some libraries are in neither pair, each for a reason, and each still answers by name:

- **CutCells in the lean pair**: `cutLevelSet` and `cutQuadrature` ([level-set cutting](cut.md)) run in the full artifact only (CutCells 0.5.0 at the commit `build/deps-pins.sh` pins, static, without OpenMP, built by `build-wasm-deps.sh --full`); on lean, `hasCutcells()` is false and both throw naming `MESHIOPLUSPLUS_WITH_CUTCELLS`.
- **KaHIP in the lean pair**: the graph partitioner ships only in the full artifact (serial kaffpa, Emscripten port of v3.25 built by `build-wasm-deps.sh --full`); on lean, `partition(..., 'kahip')` throws naming `MESHIOPLUSPLUS_WITH_KAHIP`, and `'auto'` resolves to the SFC method.
- **ADIOS2** (`vtx`): no one has made a wasm build of it; `vtx` is absent from `availableFormats()`, and a `.bp` path names ADIOS2.
- **TecIO** (`szplt`): its redistribution terms; absent, and named, the same way.
- **The Kokkos parallel backend**: CMake refuses it under Emscripten; `parallelBackend()` is `seq` or `openmp`.
- **Memory mapping**: there is nothing to map inside MEMFS; the option is accepted and ignored.
- **MMG in the lean pair, and ELAS in either**: MMG ships only in the full artifact; on lean, `adapt`, `discretizeLevelset`, `meshDomain` and `move` throw naming `loadMeshioPlusPlus({}, {full: true})`. ELAS, the GPL-3.0 linear-elasticity library MMG's `move` needs, is in neither, so `move` throws naming ELAS in the full artifact too and `hasMmgElas()` is false in both ([below](#mmg-in-the-full-artifact)).

The smoke suite asserts this set exactly on each artifact (`MESHIOPLUSPLUS_WASM_VARIANT=full` and `full-seq` run it on the full pair).

## MMG in the full artifact

The full pair links [MMG](./mmg.md) 5.8.0 statically (roadmap 3.1.8), so the remeshing operations of the native [MMG backend](./mmg.md) run in the browser: `adapt(mesh, {hsiz | size | metric, hmin, hmax, hausd, ...})`, `discretizeLevelset(mesh, {levelSet, isovalue, removeSmallComponents, materials, ...})` and `meshDomain(boundary, {hsiz | size, holes, ...})`, each returning `{ mesh, report }` (`report`: `status` `'success'` or `'lowFailure'`, `library` (`'mmg2d'`, `'mmgs'` or `'mmg3d'`), the point and element counts in and out, the `quality` summary and `warnings`; `meshDomain` adds `numSubdomains` and `numHoles`). Every option object takes the shared MMG parameters of the C API's `mio_mmg_params`, camelCased: `hmin`, `hmax`, `hausd`, `hgrad`, `hgradreq`, `angleDetection`, the switches `optim`, `noInsert`, `noSwap`, `noMove`, `noSurf`, `nreg` and `opnbdy`, `mem`, `verbose`, `frozen` (point ids), `required` (region names) and `local` (`[{region, hmin, hmax, hausd}]`); an unknown key throws naming it. `move` is bound too, and throws naming ELAS: MMG is linked without it, which keeps the artifact LGPL. `metricFromHessian(mesh, {hessian, error, hmin, hmax, output})` needs no MMG and runs in both pairs.

```js
const full = await loadMeshioPlusPlus({}, { full: true });
full.hasMmg();                                        // true
const { mesh, report } = full.adapt(square, { hsiz: 0.05, hausd: 0.01 });
report.library;                                       // 'mmg2d'
```

MMG is built by `build/build-wasm-deps.sh --full` from its pinned commit, as C with `-Oz`, without SCOTCH, VTK or ELAS and with 32-bit `MMG5_int`; one patch stubs its Fortran headers (their generator runs `perl` through `system()`) and initialises one tentative definition (wasm has no common symbols). The embedding hazards [the native backend handles](./mmg.md#embedding-mmg) are handled the same way: MMG's prints go to MEMFS's `/dev/null`, its signal handlers are put back after each call, and calls are serialised.

## Publishing a release to npm

Pushing a `v*` tag builds the WASM artifacts and publishes `@meshioplusplus/wasm` at that tag's version through the `publish-npm` job in `.github/workflows/wasm.yml`.

Authentication is npm trusted publishing (OIDC), so there is no long-lived token to expire. It needs a one-time setup by a package maintainer on npmjs.com: on the package's Access page, add a Trusted Publisher for GitHub Actions with owner `loumalouomega`, repository `meshioplusplus`, workflow file name `wasm.yml`, and environment `npm` (matching the job's `environment:`). Until that entry exists, the job falls back to the `NPM_TOKEN` repo secret; a rejected token fails the job's `npm whoami` check with an actionable error instead of npm's cryptic scoped-PUT 404 (the registry masks auth failures on scoped publishes as "not in this registry").

If a publish fails after the artifacts built fine, fix the credential (the trusted-publisher entry, or a fresh `NPM_TOKEN`) and re-run only the failed job with `gh run rerun <run-id> --failed`. The job skips publishing when the version is already on the registry, so re-runs are safe.

## Usage

```js
import { loadMeshioPlusPlus } from "@meshioplusplus/wasm";

const meshio = await loadMeshioPlusPlus();

// Write bytes into the Emscripten virtual filesystem, then read them as a mesh.
const response = await fetch("example.vtu");
meshio.FS.writeFile("/example.vtu", new Uint8Array(await response.arrayBuffer()));
const mesh = meshio.readMesh("/example.vtu");

console.log(mesh.points);          // Float64Array, flat (numPoints * dim)
console.log(mesh.cells[0].type);   // e.g. "triangle"
console.log(mesh.cells[0].data);   // Int32Array connectivity, flat (numCells * nodesPerCell)

// Convert directly (no intermediate JS object), or round-trip through one.
meshio.convert("/example.vtu", "/example.stl");
meshio.writeMesh("/example.msh", mesh, "gmsh");

// What this build can actually read and write, both sorted.
const { readers, writers } = meshio.availableFormats();
```

`readMesh` reads a compressed MEMFS file transparently (`readMesh('/cube.msh.gz')`): `.gz` and a single-member `.zip` in both artifacts, `.bz2` and `.zst` in the full one; `.xz` is not built for WASM. See [compressed files](formats.md#compressed-files).

`regionAdjacency(mesh, regions?)` returns the conforming facets shared by named Cell regions. When the selector list is omitted or empty, the module uses all Cell regions, or multiple cell blocks when fewer than two Cell regions exist. The result carries parent-cell/facet ids and per-facet length or area; see [region adjacency](/region_adjacency).

`findInterface(mesh, regionA, regionB, options?)` returns `{mesh, report}` for conforming or proximity matching; `contactPairs(slaveMesh, slavePoints, masterCells, options?)` returns typed projection arrays; and `splitInterface(mesh, side, options?)` returns `{mesh, report}` after duplicating point fans. Cell, point, facet and subfacet ids are 0-based, matching the JS mesh representation. The `options` shapes are documented in [`index.d.ts`](https://github.com/loumalouomega/meshioplusplus/blob/master/src/wasm/index.d.ts); see also [interfaces and contact](/region_adjacency).

```js
const found = meshio.findInterface(mesh, 'part_a', 'part_b', { mode: 'proximity' });
const pairs = meshio.contactPairs(mesh, 'slave_nodes', 'master_cells', { tolerance: 0.01 });
const split = meshio.splitInterface(mesh, 'crack_sides', { addCohesive: true });
```

### Rendering a mesh

`convertSurface` produces something a surface renderer can draw: a mesh with 3D cells becomes its boundary, anything else passes through, and the result is linearized (a triangle renderer has no mid-side nodes, so `triangle6` connectivity drawn verbatim is visible garbage). Boundary facets inherit their owning cell's data, so a per-cell material or tag still colours correctly.

```js
meshio.convertSurface("/solid.msh", "/solid.vtp");
const vtp = meshio.FS.readFile("/solid.vtp");   // hand this to vtk.js
```

Prefer it over `readMesh` → `extractSkin` → `writeMesh` for anything headed to a renderer: it never materializes a JS mesh, so nothing is copied through the boundary at all, and multi-component arrays keep their exact dtype rather than being widened to `Float64` (they survive the object boundary too since v9.9.0, via `*_components` — see "The mesh object shape" — but at the cost of a copy).

### Applying operations first

`convertSurfaceOps` takes a pipeline and applies it before extracting the surface — all inside C++:

```js
const report = meshio.convertSurfaceOps('/part.msh', '/part.vtp', [
  { op: 'clean', weld: true },
  { op: 'smooth', method: 'taubin', iterations: 20 },
  { op: 'quality' },
]);
console.log(report.steps, report.warnings);
```

Prefer it over chaining the individual operation bindings (`clean`, `smooth`, …): each of those takes and returns a JS `Mesh`, so a pipeline built from them copies the whole mesh across the boundary once per step (and, before v9.9.0, flattened every multi-component array on the first one). An **empty** pipeline is byte-identical to `convertSurface`, which is what lets a viewer use one code path for the plain and the post-operation display — and makes undo a replay of a shortened pipeline rather than a set of inverse operations.

`convertSurfaceOps` takes `{ inFormat, outFormat, keepProvenance, compressVtp }` as its options. A `.vtp` output is zlib-compressed by default; `compressVtp: false` writes it as uncompressed base64 (still binary, never ASCII). The option is ignored for every other output format. Leave it at the default for anything that renders with vtk.js: the uncompressed file carries a 4-byte header (a `header_type="UInt64"` only appears when an array could pass 4 GiB), and vtk.js reads an uncompressed array as `new Float64Array(buffer, headerBytes)`, which throws a `RangeError` at offset 4.

### Handing the surface to a renderer as arrays

`surfaceBuffersOps(inPath, ops, { inFormat, keepProvenance })` runs the same read, pipeline and surface extraction as `convertSurfaceOps` and returns the surface instead of writing it: `{ surface, steps, warnings }`, where `surface` is `{ points, verts, lines, polys, pointData, cellData }`, the arrays a vtk.js `vtkPolyData` is built from. `points` holds x, y and z per point (2-D meshes are padded with z = 0), as a `Float32Array` for float32 points and a `Float64Array` otherwise. `verts`, `lines` and `polys` are `Uint32Array`s in VTK's legacy cell layout (a count, then the ids), filled in the VTP writer's order: vertex blocks, then line blocks, then triangle, quad and polygon blocks, each in block order. `pointData` and `cellData` are lists of `{ name, values, components }`, sorted by name, with cell values in that same cell order. The cell ids are therefore the VTP file's, so `surface:parent_cell` and a picked cell id mean the same in both. Values keep their dtype, except that a 64-bit integer array arrives as an `Int32Array` or `Uint32Array` when every value fits and as a `Float64Array` when one does not, never as a `BigInt64Array`, which vtk.js cannot hold (vtk.js's own VTP reader keeps the low 32 bits instead). `components` is the product of an array's trailing dimensions, so a 3×3 tensor has 9. The [browser viewer](./viewer.md) renders through this call; on a 980,000-triangle surface it takes 0.41 s where writing, reading out and parsing the VTP took 4.08 s ([benchmarks](./benchmarks.md#a-typed-array-channel-for-the-browser-viewer)).

```js
const { surface } = meshio.surfaceBuffersOps('/part.msh', [{ op: 'quality' }], { keepProvenance: true });
const polydata = vtkPolyData.newInstance();
polydata.getPoints().setData(surface.points, 3);
polydata.setPolys(vtkCellArray.newInstance({ values: surface.polys }));
for (const a of surface.cellData)
  polydata.getCellData().addArray(
    vtkDataArray.newInstance({ name: a.name, values: a.values, numberOfComponents: a.components }));
```

This is exactly what the [browser viewer](./viewer.md) does. It is built on this package and is worth reading as a worked example of the whole pipeline — worker, transferable buffers, and vtk.js — as well as being a live client-side format converter you can try at **<https://loumalouomega.github.io/meshioplusplus/viewer/>**.

### Running a settings pipeline

`runPipeline` (v9.11.0) runs a whole [settings document](./pipeline.md) — read → operation chain → write, against MEMFS paths — with **no** surface-extraction tail: what the pipeline produces is what is written.

```js
const report = meshio.runPipeline({
  Input: { Path: '/part.msh' },
  Operations: [
    { Op: 'ConvertCells', Mode: 'simplexify' },
    { Op: 'Gradient', Array: 'temperature' },
    { Op: 'Quality' },
  ],
  Output: { Path: '/part.vtu' },
});
```

It accepts the parsed object, the JSON text, or a MEMFS path ending in `.json` (the wrapper `JSON.parse`s the string forms). Note the vocabulary is the settings.json **PascalCase** one (`Op`/`RemoveOrphans`), while `convertSurfaceOps` keeps its pre-existing camelCase op specs — the two dispatch through the same core engine (`apply_pipeline_step`), differing only in spelling, so they cannot drift. The returned report is `{steps: [{op, ...counters}], warnings: []}` with PascalCase counter keys; parsing is strict (unknown ops/keys error by name), and the multi-mesh ops (`Merge`, `Split`, ...) are rejected pointing at the CLI verbs.

## The mesh object shape

Unlike the Python bindings (which hand numpy a zero-copy view straight into the C++ buffer), WASM linear memory and the JS heap are different address spaces, so every value crossing the boundary is copied once. `readMesh` returns, and `writeMesh` accepts, a plain object:

```ts
{
  points: Float64Array,       // flat, row-major: numPoints * dim
  dim: number,                 // 2 or 3
  cells: [
    { type: string, data: Int32Array, nodesPerCell: number }
    // one entry per cell block, data flat row-major: numCells * nodesPerCell
  ],
  point_data?: { [name: string]: DataArray },
  cell_data?: { [name: string]: DataArray[] },   // one array per cell block
  field_data?: { [name: string]: DataArray },

  // Per-array component count, for any array that is not a scalar (v9.9.0).
  point_data_components?: { [name: string]: number },
  cell_data_components?:  { [name: string]: number },   // per ARRAY, not per block
  field_data_components?: { [name: string]: number },
}
```

This deliberately mirrors the Python `Mesh`'s structure (points, a list of cell blocks, `cell_data` as one array per block). Cell connectivity is always `Int32Array` — the C++ core's connectivity dtype is Int64, but node/point counts for any mesh a browser can reasonably hold fit comfortably in 32 bits, and `Int32Array` is far more ergonomic in JS than `BigInt64Array`; a connectivity value that does not fit `Int32Array` throws a catchable `Error` naming it, instead of silently wrapping.

### Data array dtypes

`points` is always `Float64Array` and connectivity is always `Int32Array` (see above), but `point_data`/`cell_data`/`field_data` arrays carry their own dtype as `DataArray = Float32Array | Float64Array | Int8Array | Int16Array | Int32Array | BigInt64Array | Uint8Array | Uint16Array | Uint32Array | BigUint64Array`, instead of every array always widening to `Float64Array` (as it did before v11.2.0). `writeMesh`/`convert`-side callers may hand over any of those classes (or a plain `Array`, treated as `Float64`); every block of one named `cell_data` array must share the same class, or the call throws naming the array.

What actually comes back out of `readMesh` is bounded by the mesh's own in-memory representation, which canonicalizes *within kind* — every floating-point dtype to `Float64Array`, every integer dtype to `BigInt64Array` — rather than preserving the exact input class. Concretely: a `Uint8Array` or `Int32Array` array you write is accepted, but a mesh you then read back has it as `BigInt64Array`, with every value exact (not the double it silently became before v11.2.0). `BigInt64Array` elements are JS `bigint`, not `number`; `Number(x)` or `Array.from(arr, Number)` converts them where you need ordinary numbers (see `XdmfTimeSeriesWriter.writeDataArrays`, which does this for you on the values it accepts).

### Passing typed arrays is the fast path

A typed array (`Float64Array`, `Int32Array`, `BigInt64Array` and the rest) is copied into the core's own buffer in one call when its element type converts to the array's dtype without changing a value: the same type, a narrower integer into a wider one, an integer or a float into a `Float64` array. A plain `Array`, a `BigInt64Array` into anything but a 64-bit integer, and a narrowing (a `Float64Array` of connectivity) take the element-by-element path, which gives the same values and the same errors, only slower. On a Kuhn cube of 998,250 tetrahedra (a `Float64Array` of points, an `Int32Array` of connectivity, one point field and one cell field), `writeMesh` to a binary legacy VTK takes 251 ms where it took 847 ms before the bulk copy, and `readMesh` 86 ms; `node tests/wasm/bench.mjs` measures it ([benchmarks](./benchmarks.md#the-js-to-core-copy-in-webassembly)).

### Multi-component (vector / tensor) data arrays

Data arrays are flat, and **a flat typed array carries no shape** — the same problem `xdmfSeriesWriteDataArrays`' own `components` argument solves. Each of the three data maps therefore has a sibling `*_components` object giving the per-entity width of any array that is not a scalar:

```js
const mesh = {
  points, dim: 3, cells,
  point_data: { velocity: new Float64Array(n * 3) },   // interleaved
  point_data_components: { velocity: 3 },
};
meshio.writeMesh('/out.med', mesh, 'med');
const back = meshio.readMesh('/out.med', 'med');
back.point_data_components.velocity;   // 3
```

- **An absent name means one component.** A caller that never sets `*_components` gets exactly the pre-v9.9.0 scalar behaviour, and `readMesh` only writes an entry for genuinely multi-component arrays — so a scalar-only mesh comes back with three empty objects and no existing consumer sees a new key.
- **`cell_data_components` is one value per array, not per block**: every block of a named `cell_data` array must agree on its component count, which is the uniform mesh API's own invariant.
- A length that is not a multiple of the declared count, or a non-positive/non-integer count, is a catchable `Error` naming the array.

Before v9.9.0 there was no such metadata: an `(n,3)` array re-entered C++ as `(3n,1)`, so writing a vector field to MED produced a file the reader itself rejected (`"field data size does not match its declared shape"`), and every object-based operation silently passed the array through instead of gathering it, leaving stale values of the wrong length. The path-based `convert`/`convertSurface`/`convertSurfaceOps` calls were never affected, because they never materialize a JS mesh at all.

**Ragged cell blocks** (polygon/polyhedron blocks with a varying node count per cell, e.g. MED Voronoi polygons or OpenFOAM general polyhedra) cross the boundary as flat CSR arrays instead of a single rectangular `data`/`nodesPerCell` pair, since embind has no efficient representation for a nested array of arrays:

- **Polygon** (1-level ragged, jagged rows): `{type, data, rowOffsets}` — `data` is every row's node ids concatenated, `rowOffsets` is each cell's start index into `data` (length `numCells + 1`).
- **Polyhedron** (2-level ragged, cell → faces → node ids): `{type, data, faceOffsets, cellOffsets}` — `data` is every face's node ids concatenated, `faceOffsets` is each face's start index into `data` (length `totalFaces + 1`), `cellOffsets` is each cell's start index into the face list (length `numCells + 1`).

```js
// A triangle and a 4-gon in one polygon block.
const poly = {
  points: new Float64Array([0, 0, 0, 1, 0, 0, 1, 1, 0, 2, 0, 0, 2, 1, 0]),
  dim: 3,
  cells: [{ type: 'polygon', data: new Int32Array([0, 1, 2, 1, 3, 4, 2]), rowOffsets: new Int32Array([0, 3, 7]) }],
};
m.writeMesh('/ragged.med', poly, 'med'); // MED is the ragged-polygon-capable writer (POG/POG2)
```

These are the same three arrays the [C API](/c_api) hands out through its `mio_poly_conn` snapshot and the Fortran/Julia/R bindings expose in each language's own shape — see [Polyhedra and ragged cells](/polyhedra) for the shared vocabulary and the winding rule. Malformed offsets (non-monotonic, or running past the end of `data`) throw naming the offending array rather than reading out of range.

`readMesh` reports whichever shape the source held; `writeMesh` accepts either, and the target format's own writer decides what it can represent. Polyhedron blocks are written by `vtu` (`VTK_POLYHEDRON` face streams), `ensight` (`nfaced`), `cgns` (`NFACE_n`), `med` (`MED_POLYHEDRON`, since v9.19.0) and `openfoam`; a format that cannot hold one (legacy `vtk`, `vtp`, …) throws naming the format rather than silently dropping data. The JS boundary itself carries polyhedron blocks unchanged through operations like `clean`/`merge`/`convertCells`.

### Property sets

`Begin Properties <id>` blocks (Kratos material data; currently only MDPA populates them) ride on the mesh object itself, like regions — `mesh.propertySets` is an array of `{id, values}`, where each `values` entry is `{key, values, text, isTable, components?}`. Exactly one of `values` (a `Float64Array`, a table's `components` giving its row width when `> 1`) and `text` carries the value: a plain number is a one-element `values`; an inline `Begin Table` is `values` shaped `(n, k)` with `isTable` set and `key` holding the table header's arguments verbatim; anything else (a constitutive-law name, a bracketed vector/matrix) is kept verbatim in `text`, which is what makes an unrecognized value lossless.

```js
const withProps = {
  ...mesh,
  propertySets: [
    { id: 1, values: [{ key: 'YOUNG_MODULUS', values: new Float64Array([2.1e11]), text: '', isTable: false }] },
  ],
};
meshio.writeMesh('/out.mdpa', withProps, 'mdpa');
meshio.readMesh('/out.mdpa', 'mdpa').propertySets;   // the same, read back
```

Property sets are keyed by **id, not entity index**, so shape-preserving operations (`clean`, `smooth`, `transform`, `attachQuality`, the `data*` ops) carry them through unchanged while restructuring/multi-input ones (`merge`, `cropBbox`/`cropPlane`/`cropPredicate`, `split`, `partition`, `diff`) do not — the same rule the C++ core documents in `mesh_api.hpp`.

### Side channel (info)

Some formats carry metadata a generic `Mesh` cannot represent at all: OpenFOAM patch names/types, MED field units and family groups, MDPA entity names, Ansys (and UNV, whose groups also arrive as `mesh.regions` since v15.6.0) named point and cell sets, Gmsh `$Entities` bounding-entity tags, Exodus info/QA records. `readMeshSelective(path, {info: true})` attaches it as the result's `.info` for the formats that have one; `writeMesh(path, mesh, format, {info})` writes it back (or, with no explicit `options.info`, reuses `mesh.info` when its own `format` field matches the write target — a `{info: true}` read round-trips through a write with no extra plumbing):

```js
const mesh = meshio.readMeshSelective('/case.foam', { format: 'openfoam', info: true });
mesh.info;   // { format: 'openfoam', patches: [{ familyId, names, type? }, ...] }
meshio.writeMesh('/out.foam', mesh, 'openfoam', { info: mesh.info });   // or just `{ info: mesh.info }` omitted -- mesh.info.format already matches
```

Each format's `info` shape (see `doc/wasm.md`'s TypeScript-adjacent field names below match `index.d.ts`'s `MeshInfo` union exactly):

| Format | Shape | Writable |
| --- | --- | --- |
| `openfoam` | `{patches: [{familyId, names, type?}]}` | yes |
| `med` | `{pointTags, cellTags, meshName, description, unitTime, unitCoords, pointTagGroups, cellTagGroups, skippedConstructs, fieldUnits, stepMeta, fieldTimeValues}` (`skippedConstructs`/`fieldUnits`/`stepMeta` are read-side, lenient-mode diagnostics only; `fieldTimeValues` is always filled) | yes |
| `mdpa` | `{entityNames: [{name, isCondition}], skippedConstructs}` — properties are `mesh.propertySets`, not here | yes Since v16.27.0 it also carries `modelPartData`, `tables`, `geometries`, `meshBlocks`, `subModelParts` and `rawBlocks` (see [MDPA](formats/mdpa.md#the-blocks-the-mesh-cannot-hold-v16-26-0)). |
| `ansysinp` / `unv` | `{pointSets: {name: number[]}, cellSets: {name: number[][]}}` (identical shape on both) | yes |
| `gmsh` | `{boundingEntities: number[][], periodic: {entity: number[], affine: number[], nodePairs: BigInt64Array}[]}` | yes (4.1 or `gmsh22`) |
| `exodus` | `{infoRecords: string[], qaRecords: string[][], assemblies: {name, id, type, members}[]}` (a QA record is `[code name, version, date, time]`; `type` is Exodus's code for the members: 1 element blocks, 2 node sets, 3 side sets, 16 assemblies) | yes |
| `mfem` | `{patches: [{degrees, knots, spaceDim, controlPoints, weights, fields}], fieldNames, fieldComponents, topology: {dimension, numVertices, patchVertices, patchAttributes, boundaryVertices, boundaryAttributes, edges} \| null, cellPatch, cellSpan, boundaryCellPatch}` — the patches of an `MFEM NURBS mesh` (v16.40.0), flat arrays with their widths beside them, 0-based ([MFEM](formats/mfem.md#the-patches-themselves-the-nurbs-side-channel)) | yes (as an `MFEM NURBS mesh`, while the mesh still is their sampling) |
| `cad_json` (and `step` and `iges` read as a B-rep, in the full artifact, read only) | `{patches: [{degrees, knots, controlPoints, weights}], breps, faces: [{id, name, patch, swappedNormal, trimmed, rational, reducedKnots, controlPointIds, loops: [{type, trims, extra}], embeddedEdges, surfaceExtra, extra}], edges: [{id, name, curve, topology, extra}], vertices, extra}` — the trimmed NURBS B-rep of a [Kratos CAD JSON](formats/cad_json.md) file (`CadJsonInfo`, with `BrepCurve`, `BrepTrim` and `BrepRef`); ids are -1 where the file names the entity instead, every index is 0-based and the `extra` strings hold the JSON members meshio++ does not model. In the [full artifact](#lean-and-full-builds) a `step` or `iges` file read with `{info: true}` returns its B-rep in this shape too (still `format: 'cad_json'`); the lean artifact has no reader for either | yes, as CAD JSON (`step` and `iges` info is read-only) |

Every shape includes a `format` discriminator matching the table's left column. `pointsOnly`/`arrays`/`timeStep` (`readMeshSelective`'s other selective-read options) reach the read only for the formats whose info-bearing reader takes them natively (`med`/`mdpa`/`gmsh`/`exodus`/`unv`/`mfem`); `openfoam`/`ansysinp` have no selective-read path with or without `info`, exactly as they have none without it. `info: true` for a format with no side channel is silently ignored (no `.info` on the result) rather than thrown, so a caller can always pass it and check `mesh.info` itself; writing `info` for a format with no Info-bearing writer throws naming it. There is no generic `registry_read_info`/`registry_write_info` hook in the C++ core reaching every flat binding — this is a WASM-only dispatch table calling each format's own Info-bearing reader/writer directly, the same per-format special-casing the Python bindings already do; a shared core hook is a roadmap remainder.

STEP and IGES also take `cadRead: {deflection, angularDeflection, heal, sewTolerance, geometry}`. Every artifact reads [the triangles an AP242 STEP file stores](formats/step.md#ap242-triangles) (`geometry: 'tessellated'`, or `'auto'` when the file holds no B-rep or the artifact no OpenCASCADE); a B-rep needs the full one, where the rest applies: the triangulation's deflections, and `heal: true`, which heals the shape before it is read (`ShapeFix_Shape`, then sewing at `sewTolerance`, 0 automatic); the heal report is the `heal` member of `JSON.parse(mesh.info.extra)` with `info: true` ([STEP reading](formats/step.md#reading)). `tetrahedralize`'s external meshers (`backend: 'tetgen'`, `'gmsh'`) run separate programs and never exist in WebAssembly, where the name is refused listing the backends the build has; for the same reason `remeshQuads(mesh, options)` ([remesh_quads](remesh_quads.md)) is bound for parity with the C API but always throws there, naming the QuadriFlow and Instant Meshes programs the native builds run. `cutLevelSet(mesh, {levelSets, planes, selection, includeUncut, backend, degree, triangulate, recordParentIds})` and `cutQuadrature(mesh, {..., order})` ([level-set cutting](cut.md); `planes` as `[origin, normal]` pairs) are bound too, but neither artifact links CutCells yet (`hasCutcells()` is false), so both throw naming it.

MDPA's `info.subModelParts` entries carry `name`, `data`, `tables`, `geometryIds` and `constraintIds`; the last two retain raw file ids, ordering and duplicates and are not remapped by operations. `writeMesh(path, mesh, 'mdpa', {info})` restores nested membership-only parts. Constraints themselves remain opaque `rawBlocks` content. Omitting the two new fields on write is equivalent to empty lists.

## Mesh operations

Region-backed sets↔integer data conversions use `setsToData(mesh, "point", {dataName, joinChar: "-", order: []})` and `dataToSets(mesh, "cell", key)`, returning a new mesh without changing geometry. Both accept only point/cell locations. Omit `order` for native region-name order; otherwise it must list every distinct set name once. Later overlaps win, uncovered rows are -1, and converted regions/source fields are removed; side regions survive. See [sets/data semantics](data_manage.md#sets--integer-data).

Besides read/write/convert, the module exposes the mesh operations on the same mesh-object shape: `extractSurface(mesh [, recordParentIds])`, `extractSkin(mesh [, linearize])`, `attachQuality(mesh)`, `sniffFormat(path)`, `detect(path)` (every format the file could be, `[{format, confidence, reason}]` best first: `certain`, `likely` or `guess`), `computeBandwidth(mesh)`, and `reorder(mesh, method)` (method `"rcm"`, `"morton"`, or `"hilbert"`). `reorder` returns `{ mesh, nodePermutation, cellPermutations }` — the renumbered mesh plus the applied old→new permutations (`Int32Array`s). See [Reordering / renumbering](./reorder.md). Comparison is exposed as `meshesEqual(meshA, meshB, atol, rtol, unordered)` (boolean) and `diff(meshA, meshB, atol, rtol, unordered)` (a report object with `verdict`, `points`, `blocks`, `pointData`/`cellData`/`fieldData`); named point/cell sets are not compared. See [Mesh comparison (diff)](./diff.md). Merging is exposed as `merge([meshA, meshB, ...], weld, atol, sourceTag, dataPolicy, dropDuplicateCells)` (`dataPolicy` is `"intersection"` or `"fill"`), returning a new mesh object; named point/cell sets are not carried. See [Merge / combine](./merge.md). `mergePartitions([piece0, piece1, ...], dropGhosts)` puts the pieces of one decomposition back together (halos dropped, owned cells merged by global ids) → `{ mesh, numPieces, numGhostCells }`; see [merge partitions](./merge_partitions.md). The editing/stats bundle is exposed too: `transform(mesh, matrix, rotateVectorData)` (a 16-element row-major matrix) → mesh; `clean(mesh, weld, atol, removeOrphans, dropDegenerate, dropDuplicateCells)` → `{ mesh, pointsWelded, ... }`; `cropBbox(mesh, lo, hi, mode, recordIds)` / `cropPlane(mesh, point, normal, mode, recordIds)` (`mode` `"all"`/`"any"`) / `cropPredicate(mesh, array, compare, value, recordIds)` (a scalar `cell_data` comparison, `"<"`/`"<="`/`">"`/`">="`/`"=="`/`"!="`; **no `mode`** — a per-cell value has nothing for an all/any rule to reduce) → mesh; `split(mesh, by, tagName)` → an array of `{ key, mesh }`; and `stats(mesh)` → an object of geometric measures (`bboxMin`/`bboxMax`/`extent`/`centroid`, `cellTypeCounts`, `totalArea`, `signedVolume`, `unsignedVolume`, `numInverted`). Element-representation conversion is exposed as `convertCells(mesh, mode, recordParentIds)` with `mode` `"linearize"`, `"simplexify"`, or `"elevate"`, returning a new mesh; a polyhedron block under `"simplexify"` and the full-Lagrange targets (`quad9`/`hexahedron27`) under `"elevate"` throw a catchable `Error`. **Polyhedral refinement** is exposed as `subdivide(mesh, recordParentIds)`: one polyhedral child per face of every eligible 3D cell, connected to a new interior point, with no per-type template table — tabulated types (reduced to corners for a quadratic variant) and existing polyhedron blocks are handled uniformly, and the result is automatically conforming, unlike `refine`. There is no point map, unlike `convertCells` (subdivide never prunes or renumbers a point); a cell whose faces are not a closed orientable surface throws a catchable `Error`. See [subdivide](/subdivide). **Polyhedral coarsening**, the many-to-one counterpart, is exposed as `agglomerate(mesh, targetGroupSize, returnMaps, options)` (`options`: `{mergeCoplanarFaces, coplanarAngle, minSphericity}`; with `returnMaps` the result adds `numFacesMerged` and `numRejected`): greedy seed-and-grow over the mesh's shared-face dual, absorbing face-adjacent neighbours by accumulated shared-face area until each group reaches `targetGroupSize` (default 8) members, then emitting one polyhedron per group whose faces are exactly its external boundary — conserving volume exactly, since internal faces are simply dropped rather than re-triangulated. Like `subdivide` there is no point map (points are never pruned or renumbered — `clean(mesh, ..., removeOrphans: true)` is the follow-up for a minimal point set), and a non-manifold input (a face shared by three or more cells) throws a catchable `Error` naming the face. It is also a `convertSurfaceOps`/`runPipeline` pipeline step (`{op: 'agglomerate', targetGroupSize}`), reached through the same generic `pipe_op_table()` dispatch every other step goes through with no extra WASM code. See [agglomerate](/agglomerate). Uniform refinement is exposed as `refine(mesh, levels, recordParentIds, options)`, subdividing every cell into same-type children (`triangle`/`quad` into 4, `tetra`/`wedge`/`hexahedron` into 8) with shared mid-entity nodes, so the result has no hanging nodes; a higher-order cell, a `pyramid`, or a ragged block throws a catchable `Error`. The optional fourth argument selects a **subset** to refine — `{cells, region, array, compare, value, closure, recordLevels, recordHierarchy}`, at most one selector — in which case the hanging nodes that leaves are resolved by the closure and, for `'redgreen'` and `'propagate'`, the output is still conforming (`'balanced'` deliberately keeps them and reports each in `refine:hanging`); the `convertSurfaceOps` pipeline op `{op: 'refine', ...}` takes the same fields, where the comparison is spelled `compare` because `op` is the step's own discriminant. `recordHierarchy` attaches the persistent `refine:cell_id`/`refine:parent_id` cell_data — a link between the meshes a multigrid caller keeps across passes, not a tree inside one — and forces `refine:entity` (the prolongation stencil) even when the closure leaves no hanging node; see [refine](/refine#refinecell_id-and-refineparent_id). **Green-element undo**, the two-mesh op restoring `refine`'s transitional cells to their coarse parent, is exposed as `undoGreen(coarse, fine)` → `{ mesh, numGroupsUndone, numCellsRemoved }` — a lookup and substitution read verbatim from `coarse` (no template inversion, no winding repair), needing `fine` to carry `refine:cell_id`/`refine:parent_id`/`refine:level` (i.e. it must come from a `refine(coarse, ..., {recordHierarchy: true, recordLevels: true})` call). The six reserved `refine:*` arrays are dropped from the output. Being a two-mesh op it is deliberately **not** reachable as a `convertSurfaceOps` pipeline step — `{op: 'undoGreen'}` throws the same "unknown operation" catchable `Error` `Merge`/`Interpolate`/`Split`/`Diff` already throw there, since none of the two-mesh ops ever reach `pipeline_op_table()`. See [green-element undo](/undo_green). **Projection back onto the CAD** is `projectToCad(mesh, info, {faceArray, edgeArray, maxDistance, trimSamples})` → `{ mesh, numProjected, numOnEdges, numOnCurves, numCorners, numAmbiguous, numTooFar, numFailed, numOutsideTrim, maxMove, outsideTrim, warnings }` ([project to CAD](/project_to_cad)), and **boundary layers** are `boundaryLayer(mesh, {firstHeight, numLayers, growth, reverse, collisionFraction, smoothIterations, maxShrink, collapse, normalSmoothIterations, frontCheck})` (`collapse` `'points'` or `'layers'`, `frontCheck` true by default) → `{ mesh, numCells, numWedges, numHexahedra, numPyramids, numTetrahedra, numShrunk, numCollapsed, numNotVisible, numFewerLayers, numFrontCrossings, minScaledJacobian, minThickness, maxThickness, capClosed, warnings }` ([boundary layers](/boundary_layer)). **Sweeps** are `extrude(mesh, {direction, numLayers, ratio, offsets, recordLayers, maxCells})` and `revolve(mesh, {axis, axisPoint, angle, numLayers, tolerance, recordLayers, maxCells})` → `{ mesh, numCells, numHexahedra, numWedges, numPyramids, numTetrahedra, numQuads, numTriangles, numFlipped, minScaledJacobian, warnings }` (`revolve` adds `numOnAxis` and `full`; [sweeps](/extrude)), and a **reflection** with every cell right side out is `mirror(mesh, {origin, normal, keepOriginal, weld, tolerance, reflectVectorData})` → `{ mesh, numFlippedCells, numPointsOnPlane, numDroppedCells, numDroppedSides, warnings }` ([mirror](/mirror)). `tetrahedralize(mesh, {backend, maxSize, maxVolume, grading, optimizeSteps, maxCells, faceArray, postOptimize, strictBoundary})` → `{ mesh, numTetrahedra, numPoints, numNewPoints, numRegions, numBoundaryTriangles, boundaryPreserved, hausdorffToSurface, minDihedralDeg, maxDihedralDeg, volume, backend, warnings }` fills a closed triangle surface: the full artifact links Netgen (`hasNetgen()` is true), so `backend: "auto"` keeps the surface's triangles and points exactly, as a native build with Netgen does; the lean artifact has none, so there `backend: "auto"` is the native octree backend, its boundary fitted to the surface within `hausdorffToSurface` (`boundaryPreserved` false, with a warning saying so), and `backend: "netgen"` throws naming `loadMeshioPlusPlus({}, {full: true})` ([tetrahedralize](/tetrahedralize)). **Mass-preserving field transfer**, the sibling of `interpolate` that conserves `sum(value * measure)` over the region two meshes share rather than sampling pointwise, is exposed as `conservativeInterpolate(source, target, arrays, defaultValue, onConflict)` → mesh (always Float64 arrays). Both meshes are simplexified first, accepting ragged/polyhedron blocks for free; unlike `interpolate`, an empty `arrays` means every source point_data **and** cell_data array. Like `interpolate` it is a two-mesh op and so is **not** reachable as a `convertSurfaceOps` pipeline step (`{op: 'conservativeInterpolate'}` throws the same "unknown operation" catchable `Error`). See [conservative interpolation](/conservative_interpolate). Partitioning is exposed as `partition(mesh, nparts, method, imbalance, mode, seed, recordIds, ghostLayers, weightsKey)` → an array of `{ partId, mesh }` (exactly `nparts` entries, blocks kept 1:1 with the input, unlike `split`) and `partitionLabels(mesh, nparts, method, imbalance, mode, seed, weightsKey)` → one label array per cell block. **Only the SFC method exists in the WASM build** — KaHIP is never compiled in (no Emscripten port, and it would bloat the bundle), so `method: "kahip"` throws a catchable `Error` naming `MESHIOPLUSPLUS_WITH_KAHIP` and `"auto"` always resolves to SFC — a deliberate constraint, recorded in the roadmap's [Non-goals](/roadmap#non-goals-and-decisions-taken). Smoothing is exposed as `smooth(mesh, method, iterations, lambda, mu, fixBoundary, preserveFeatures, featureAngle, guardInversion, frozen)` with `method` `"taubin"` (the default, shrink-free), `"laplacian"` (stronger per pass, but shrinking) or `"odt"` (tet-only: each free interior vertex moves toward the volume-weighted average of its incident tets' circumcenters), returning `{ mesh, numNodesMoved, maxDisplacement, numSkippedInversion }`; only the point coordinates move, so connectivity and every data value come through unchanged. Boundary nodes, feature nodes and the nodes of blocks with unknown edge topology are pinned by default; `frozen` is an optional array of 0-based point ids to pin outright, unioned with those pins, and an out-of-range id throws a catchable `Error` naming it. Volume decimation is exposed as `decimateVolume(mesh, ratio, targetCells, maxError, placement, preserveBoundary, preserveFeatures, featureAngle, frozen)` (`decimate`'s tetrahedral-mesh sibling: quadric-error-metric tet-edge collapse, exactly one of `ratio`/`targetCells`/`maxError` non-negative) → `{ mesh, tetsRemoved, pointsRemoved, collapsesRejected, maxErrorApplied }`; `preserveBoundary` defaults to `false` here (unlike `decimate`'s `true`), since a volume mesh's outer surface is usually interior geometry a solver still wants simplified rather than a boundary to protect. See [decimate](/decimate) and [decimate_volume](/decimate_volume). The two cutters are exposed as `slice(mesh, origin, normal, recordParentIds [, {chain, minLength}])` — the planar cross-section, one dimension below the cut cells; `sections(mesh, direction, offsets [, {minLength, recordParentIds}])` merges chained sections at parallel planes and `fitCurves(sections [, {tolerance, snapAngle, normal, minArcPoints, minArcSweep}])` fits lines, arcs and circles to them; `silhouette(mesh [, {normal, clearance, roundAngle, arcSegments, extrude, region, mergeTolerance}])` outlines a part along a direction, holes included, offset by a clearance or as a prism ([silhouette](/silhouette)); `writeStepElements(path, mesh [, {patches, segments}])` writes fitted primitives to a STEP file in the virtual file system as exact geometry ([STEP elements](/formats/step#elements)); `measure(mesh, spec)`, `alignDatums(mesh, primary, secondary [, origin])` and `measureElementPrimitive(mesh, name)` measure elements, dimensions and GD&T tolerances ([measure](/measure)); `removeIslands(mesh [, {connectivity, minDiagonal, minArea, minCells, relative, dryRun}])` drops a scan's small components ([remove islands](/remove_islands)), `flipNormals(mesh [, region])` reverses the winding ([flip normals](/flip_normals)) and `clip(mesh, origin, normal [, {keepBelow, cap}])` cuts by a plane, keeps a side and caps it ([clip](/clip)); `offsetSurface(mesh, distance [, {smoothIterations}])`, `thicken(mesh, thickness [, {side, smoothIterations}])` and `hollow(mesh, wall [, {smoothIterations}])` offset a surface, thicken it into a shell and hollow a solid ([offset](/offset_surface)); `faceSupport(solid, scan [, options])`, `fitCadIterate(scan [, options])` ([closing the CAD loop](/fit_cad_loop)) and `constrainPrimitives(mesh [, {force, forbid, ...}])` ([constraining primitives](/constrain_primitives)); `recognizeHoles(skin [, {solid, tolerance, angleTolerance, units}])` ([recognising holes](/recognize_holes)); `profileSolid(sketch, features [, {stepPath, scan, provider, deflection}])` (the full artifact, with OpenCASCADE; [profile solids](/profile_solid)) — and `isosurface(mesh, array, isovalues, component, recordParentIds, method, gradient)`, its data-driven sibling: the level set of a scalar `point_data` array. `isovalues` accepts a number or an array (several contours land in one mesh, tagged per cell with `iso:value` and `iso:index`), `component` is negative for the row magnitude, and naming a `cell_data` array throws a catchable `Error` — cell data is piecewise constant and has no level set, so convert it with `dataCellToPoint` first.

`computeNormals(mesh [, pointNormals, cellNormals, weight, splitAngle, recordParentIds, region])` returns `{ mesh, numIsolated, numUndefined, numDegenerate, numSplitPoints, numAddedPoints, quality }`: point (and optionally cell) normals of a surface written as the `normals` array, with vertices split at creases when `splitAngle` is a number of degrees in `[0, 180]` (a negative `splitAngle`, the default, means no split — the copies a split makes are appended after the original points and cells keep their numbering). `weight` is `"angle"` or `"area"`. It never reorients: check `quality.inconsistentPairs`. See [normals](/normals).

`checkQuality(mesh [, require, maxInverted, maxDegenerate])` returns `{ passed, numCells, numInverted, numDegenerate, checks, summary }`: the [quality gate](/mesh_quality#quality-gate), every check with its violations and worst cell.

`checkConformity(mesh [, {tolerance, attachFlags}])` returns `{ mesh, dimension, numHangingNodes, numTJunctions, numPartialOverlaps, numUnweldedFacets, numBoundaryFacets, numNonManifoldFacets, conforming, interfaceMode, warnings }`: whether every two cells meet in a whole shared facet with the same point ids, the mesh carrying `conformity:hanging` (see [conformity](check_conformity.md)).

`checkTetrahedra(mesh [, {zeroVolumeFactor}])` returns `{ numTetrahedra, numInverted, numDegenerate, numOverlaps, minVolume, maxVolume, valid, warnings }`: whether the `tetra` and `tetra10` cells are inverted, degenerate (a volume within `zeroVolumeFactor` times the longest edge cubed, default 1e-6) or overlap across a shared face, without changing the mesh (see [check_tetrahedra](check_tetrahedra.md)).

The repair operations [`splitNonManifold`](./split_non_manifold.md), [`fillHoles`](./fill_holes.md), [`fixCellOrientation`](./fix_cell_orientation.md), [`stitch`](./stitch.md), [`removeDegenerateFaces`](./remove_degenerate_faces.md), [`resolveSelfIntersections`](./resolve_self_intersections.md), [`wrap`](./wrap.md), [`repairLadder`](./repair.md#the-repair-ladder) take a mesh and an options object with the keys of their page in camelCase, and return `{ mesh, report }`. The report is the object of the shared JSON, its keys in `snake_case` and its ids 0-based. `clean` takes `rtol`, `degenerateArea` and `pointDataMerge` after `returnMaps`, and `repair` takes `orient`, `maxHoleSize` and `refine` after `fillStyle`.

`diagnose(mesh [, {tolerance, relative, checkIntersections, quality, needleRatio, capAngle, maxListed}])` returns [everything that is wrong with a mesh](/diagnose) as one object, `{ verdict, surface, volume, quality, examples, skipped, warnings }`. Its keys are the Python report's, in `snake_case`, not the camelCase of the other results, and its ids are 0-based.

`findIntersections(mesh [, {other, region, regionOther, segments, maxPairs}])` returns `{ mesh, other, segments, pairs, numPairs, numTrianglePairs, numCoplanar, numSegments, numCellsA, numCellsB, truncated, clean, warnings }`: where a surface intersects itself, or where it and `other` meet, by exact triangle–triangle tests; `pairs` is an `Int32Array` of global cell ids, two per pair, and `mesh` carries `intersections:count` (see [intersections](find_intersections.md)). `thickness(mesh [, {other, direction, maxDistance, threshold, region, regionOther, method, coneAngle, coneRays, twoSided, maxNormalDeviation}])` returns `{ mesh, direction, method, numCells, numHit, numMissed, numBelow, min, max, mean, p2, p95, minCell, minPoint, maxDistance, warnings }`: wall thickness (`'inward'`) or clearance (`'outward'`) per facet by a ray along its normal, the mesh carrying `thickness:distance` and `thickness:hit_cell` (see [thickness](thickness.md)).

`deviation(scan, {reference | primitive: {type, params}, tolerance, bins, range, maxNormalAngle, referenceRegion})` returns `{ mesh, numPoints, numMeasured, min, max, mean, rms, sigma, percentiles: {p1, p5, p50, p95, p99}, histogramEdges, histogramCounts, numOutsideRange, shareWithin, suggestedRange, numWithoutNormal, warnings }`: the signed deviation of every scan point from a reference surface (with the far-side rule) or a fitted primitive, `mesh` carrying `deviation:distance`; see [deviation](/deviation).

`deviationRegions(mesh, {tolerance, field, prefix, minArea})` returns `{ mesh, regions, numExcess, numMissing, numDropped, warnings }`, each region `{ name, sign, numCells, area, extreme, mean, volume, centroid, bounds }`: the connected excess and missing-material regions of a measured surface beyond a tolerance, written as named cell regions; see [deviation](/deviation#excess-and-missing-material).

`exaggerate(mesh [, {field, scale, clamp, smoothFraction}])` returns `{ mesh, clamp, radius, numMoved, warnings }` and `colorize(mesh, {field, cmap, vmin, vmax, symmetric, steps, nanColor, component})` returns `{ mesh, vmin, vmax, location }`, the mesh carrying UInt8 `red`, `green` and `blue`; see [deviation](/deviation#exaggerated-maps) and [colorize](/colorize).

`featureEdges(mesh [, featureAngle, feature, boundary, nonManifold, inconsistent, region])` returns `{ mesh, numFeature, numBoundary, numNonManifold, numInconsistent }`: the sharp, open, non-manifold and inconsistently wound edges as a `line` mesh with `feature:kind`/`feature:angle` (see [feature edges](/feature_edges)). `hausdorffDistance(a, b [, faceSamples, regionA, regionB])` returns `{ distance, aToB, bToA, meanAToB, rmsAToB, meanBToA, rmsBToA, numSamplesA, numSamplesB, worstPointA, worstPointB }` (see [Hausdorff distance](/hausdorff)). `massProperties(mesh [, density, densityArray, region, thickness, about])` returns `{ kind, total, regions, warnings }`, each entry `{ name, numCells, measure, mass, centre, inertia, principalMoments, principalAxes, gyrationRadii }` with `Float64Array`s (see [mass properties](/mass_properties)). `castRays(mesh, origins, directions [, maxDistance, region])` (flat `[x, y, z, ...]` arrays; `directions` of length 3 serves every ray) returns `{ hit, distance, point, normal, cell, numHits }` with 0-based `cell` (-1 on a miss), and `locatePoints(mesh, points [, tolerance])` returns `{ cell, nodes, barycentric, numLocated }` with 0-based `Int32Array` ids, four nodes and four weights per point (see [ray casting and point location](/ray_queries)). `filterPoints(mesh [, {statisticalK, stdRatio, radius, minNeighbors, voxelSize, minDistance}])` returns `{ mesh, pointMap, numRemoved, warnings }` with a 0-based `Int32Array` `pointMap` and `numRemoved` `{ statistical, radius, voxel, poisson }` (see [point-cloud conditioning](/filter_points)). `editRegions(mesh, edits)` applies `{op, inputs, output, dim, tag, keepInputs}` edits in order and returns the edited mesh (see [editing regions](/regions#editing-regions)). `matchPeriodicNodes(mesh, slave, master, matrix [, atol, requireComplete])` returns `{ slave, master, unmatched, numFixed, maxResidual }` with 0-based `Int32Array` ids, `matrix` being 16 numbers, row-major (see [periodic node pairs](/periodic)). `geodesicDistance(mesh, sources [, {sourceRegion, timeFactor, tolerance, maxIterations, intrinsicDelaunay}])` returns `{ mesh, numSources, numUnreached, numDegenerate, maxDistance, timeStep, heatIterations, poissonIterations, converged }`, the mesh carrying `geodesic:distance` point data (0-based sources; see [geodesic distance](/geodesic)). `parameterize(mesh [, {padding, maxDepth, maxStretch}])` returns `{ mesh, numCharts, numFlipped, stretch, packingEfficiency, numSeamPoints }`, the mesh carrying `uv` point data, split at its seams (see [parameterize](/parameterize)). `intrinsicDelaunay(mesh [, {maxFlips}])` returns `{ laplacian, mass, numFlips, numInteriorEdges, numBoundaryEdges, numFixedEdges, numNegativeBefore, numNegativeAfter, minCotanWeightBefore, minCotanWeightAfter, numDegenerate, converged }`, the two matrices as `meshOperator` returns them; `meshOperator`, `geodesicDistance`, `laplacianEigenmodes` and `spectralDescriptors` take `intrinsicDelaunay: true` (see [intrinsic Delaunay](/intrinsic_delaunay)). `laplacianEigenmodes(mesh [, {numModes, tolerance, maxIterations, intrinsicDelaunay}])` returns `{ mesh, eigenvalues, iterations, maxResidual, converged }`, the mesh carrying `laplacian:modes` point data and `laplacian:eigenvalues` field data (see [eigenmodes](/eigenmodes)). `morph(mesh, {array, fixBoundary, constrainedArray, constrained, stiffening, steps, allowInverted, tolerance, maxIterations})` returns `{ mesh, numConstrained, numFree, numInverted, iterations, maxDisplacement, converged }` (see [morphing](/morph)). `untangle(mesh [, {fixBoundary, frozen, rings, smooth, maxSweeps}])` returns `{ mesh, numInvertedBefore, numInvertedAfter, minQualityBefore, minQualityAfter, sweeps, moves }` (see [untangling](/untangle)). `prepareMetric(mesh, {arrays, output, targetVertices, norm, hmin, hmax, gradation, maxSweeps})` returns `{ mesh, complexityBefore, complexityAfter, numGraded, sweeps }` (see [metric toolbox](/metric)). `convertCoordinates(mesh [, {system, axis, origin, reference, arrays, inverse, recordCoordinates}])` returns `{ mesh, numArrays, numSingular }`, the mesh carrying `coords:cylindrical` or `coords:spherical` point data and the named arrays in local components (see [coordinates](/coordinates)). `convexHull(mesh [, {dimension}])` returns `{ mesh, dimension, numVertices, numFacets, area, volume, perimeter }` `delaunay2d(mesh, {maxSize, minAngle, alpha, constraints, maxPoints})` returns `{ mesh, numTriangles, numDuplicates, numBoundary, ... }` and `delaunay3d(mesh, {alpha})` returns `{ mesh, numTetrahedra, ... }`: the convex hull of the points (the extreme points with `hull:point_id`), their Delaunay triangulation in `x, y`, refined and trimmed when asked, and their Delaunay tetrahedra (see [hull](/hull)). `estimateNormals(mesh [, {k, orientation, viewpoint, recordVariation}])` returns `{ mesh, numDegenerate, numComponents }`, the mesh carrying `normals` point data from local plane fits (see [point-cloud normals](/point_normals)). `reconstructSurface(mesh [, {normals, k, cellSize, resolution, maxDistance, estimateNormals, normalsK, maxCells}])` returns `{ mesh, numSamples, spacing, cellSize, maxDistance, numLatticePoints, numUndefined, numTriangles, numComponents, estimatedNormals }`, a triangle surface through the oriented point cloud (see [surface reconstruction](/reconstruct_surface)). `registerRigid(source, target [, {method, maxIterations, tolerance, maxDistance, initial, symmetricCheck, symmetricTolerance, sourceRegion, targetRegion, adaptiveTrim}])` returns `{ matrix, initialRms, rms, iterations, numPairs, converged, numRejected, candidateRms, chosenCandidate, warnings }`, `matrix` 16 numbers row-major and `initial` 16 numbers or `'auto'`; `registerLandmarks(source, target [, weights])` (flat xyz) returns `{ matrix, residuals, rms }`, `findSymmetryPlane(mesh [, {seedOrigin, seedNormal, tolerance, minShare, maxSamples, maxIterations}])` returns `{ origin, normal, rms, share, tolerance, candidateRms, chosenCandidate, warnings }` and `autoAlign(mesh [, {angleTolerance, subdivisions, region, rotateVectorData}])` returns `{ mesh, matrix, mode, primary, secondary, share, faceShare, axisShare, openingArea, warnings }` (see [rigid registration](/registration)). `adjacency(mesh [, kind])` returns `{ indptr, indices }`, the `'node'`, `'clique'` or `'cell'` graph in CSR form as 0-based `Int32Array`s (throwing past 2^31 entries), and `writeGraph(mesh, path [, kind, format])` writes it into MEMFS as a METIS `.graph` or Scotch `.grf` file and returns `{ format, numVertices, numEdges, maxDegree }` (see [adjacency graphs](/adjacency)).

`multiscaleGraph(mesh [, options])` returns `{ levels, worldEdgeIndex, worldEdgeFeatures }`, the mesh's graph and its coarsenings, the finest first: each level has `points` (row-major, `pointDim` values a node), `edgeIndex` (the sources, then the targets; 0-based), `edgeFeatures`, `ids`, `indptr`, `indices` and `weights`, `null` where absent. The options are `numLevels`, `coarsening`, `kind`, `ratio`, `edgeFeatures` and `worldRadius`; see [multiscale graphs](./proximity_graphs.md#a-mesh-s-whole-hierarchy-multiscale-graph).

`optimizeVolume(mesh [, maxIterations, relocate, flip, preserveBoundary, minImprovement, objective, maxRingSize, insertVertices, reconnect, improveBelow])` raises the least dihedral angle by default (`objective` `'worst'`; `'energy'` is the former ODT energy) and returns the flip counts, `numEdgeRemovals`, `numMultiFaceRemovals`, `numWorstSmoothed` and `minDihedralBefore`/`minDihedralAfter` beside the scaled-Jacobian ones (see [optimize_volume](/optimize_volume)).

`adaptSurface(mesh, {hmin, hmax, hgrad, hausd, hausdRelative, sizeArray, sizing, minAngle, featureAngle, cornerAngle, maxNormalDeviation, preserveBoundary, preserveFeatures, maxIterations, collapse, split, swap, smooth, avoidIntersections})` remeshes a surface to a graded size field within `hausd` of it ([adapt_surface](adapt_surface.md)) and returns `{mesh, numTrianglesBefore, numTrianglesAfter, ..., minAngleAfter, maxDeviation, warnings}`.

`adaptVolume(mesh, {hmin, hmax, hgrad, hausd, hausdRelative, sizeArray, curvatureSizing, featureAngle, cornerAngle, maxNormalDeviation, preserveBoundary, preserveFeatures, qualityMetric, qualityMin, maxIterations, targetMinDihedral, collapse, split, swap, smooth, boundarySizing, insertVertices, reconnect, improveBelow})` remeshes a tetrahedral mesh to a graded size field ([adapt_volume](adapt_volume.md)), every option optional, and returns `{mesh, numTetsBefore, numTetsAfter, ..., maxBoundaryDeviation, hausd, warnings}` with every counter of the report. `octreeMesh` has no `postAdapt`: call `adaptVolume` on its mesh.

`selectRegion(mesh, name [, {kind, tag, mode, boundaryOnly, box, plane, sphere, where, quality, component, seed, featureAngle, normalTolerance}])` returns `{ mesh, numCandidates, numSelected, numGrown, numComponents }`: the input plus one named point, cell or side region; `box` is six numbers, `plane` six (point, normal), `sphere` four, `where` and `quality` `[name, op, value]`, `component` 0-based (see [select](/select)).

`segment(mesh [, featureAngle, normalTolerance, curvatureTolerance, minPatchCells, region, prefix, method, tolerance])` returns `{ mesh, numPatches, numMerged, numFeatureEdges, numBoundaryEdges, numNonManifoldEdges }`: the input with `segment:patch` cell data, `segment:adjacency` field data and one cell region per patch, `method` `'primitive'` ending a patch where its primitive does ([segment](/segment)). `fitPrimitives(mesh [, patchData, tolerance, relative, minInlierFraction, types, maxIterations, options])` returns `{ mesh, numPatches, numPlane, numSphere, numCylinder, numCone, numTorus, numUnfitted, numFeatureCells, warnings }`, with `types` an array of `'plane'`, `'sphere'`, `'cylinder'`, `'cone'`, `'torus'` and `options` `{region, seeds, featureAngle, rimAngle, outputRegion, usedPoints, criterion}`, a feature fitted from seed points or a region and sigma trimming (roadmap 7.1.1, 7.1.2; [fit primitives](/fit_primitives)). <a id="fitcad"></a>`fitCad(mesh [, options])` turns those fits into an analytic CAD solid ([fit CAD](/fit_cad)): with OpenCASCADE in the [full artifact](#lean-and-full-builds), and through the kernel-free [native backend](/fit_cad#the-native-backend) in the lean one (`backend: 'occt'` there throws naming `{full: true}`). `options` is `{stepPath, tolerance, exactEdges, types, meshDeflection, maxDemotionRounds, freeform, freeformDegree, freeformMaxControl, freeformSplit, fillets, threads, mergeFaces, backend, refineSegmentation, maxRefineIterations, refineEpsilon, normalWeight, allowMerge, allowSplit, ransacSeed, refineTolerance, relativeTolerance, freeformGeneral, freeformTolerance, freeformSmoothing, maxFreeformPoles, maxFreeformIterations, maxFreeformSplits, sewTolerance, extendSurfaces, snapJunctions, faceDeviation, freeformMode, freeformParameterization, extraordinaryVertex, localRefine, freeformG1ToleranceDeg, freeformMaxControlPoints, layoutTargetPatchSize, layoutMaxValenceDeviation, resegmentRounds, layoutSnapToFeatures, validateBySurfaceSampling, constrainPrimitives, validationReport, validationAcceptance, freeformFitSchedule, freeformObjective, kinematicSurfaces}` (an unknown key is an error), and the result carries `backend` (`'occt'` or `'native'`), `mesh` (the solid re-meshed, with the `fit_cad:*` cell data; native, the skin itself), `valid`, the volumes, `maxDeviation`, every face count of the native report in camelCase (`numPlane`, `numFillet`, `numHelical`, `numChamfer`, `numVertexBlend`, `numConicBlend`, `numTaperedThread`, ...) and `info`, the solid's B-rep in CAD JSON's shape, which `writeMesh(path, mesh, 'cad_json', {info})` writes and the `iga*` operations take. With `stepPath` the solid is written to MEMFS as AP214 STEP. `refineSegmentation: true` (v17.11.0) first refines the patches as `refinePatches` does, with `maxRefineIterations` (10), `refineEpsilon` (`1e-3`), `normalWeight` (1), `allowMerge` and `allowSplit` (true), `ransacSeed`, `refineTolerance` (`1e-3`) and `relativeTolerance` (true); the result always carries `refined` (false when it did not run), `refinementKept` (whether the solid was built from the refined patches; the OpenCASCADE backend also builds it from the patches as given and keeps the better), `refineIterations`, `numRefineSplits`, `numRefineMerges`, `initialExplainedAreaFraction` and `explainedAreaFraction` (zeros when it did not run). `freeformGeneral: true` (v17.11.0) tries a patch the plane and cylinder freeform fit leaves unexplained as a general B-spline face, with `freeformTolerance` (0: a quarter of the tolerance), `freeformSmoothing` (`1e-12`), `maxFreeformPoles` (40), `maxFreeformIterations` (30) and `maxFreeformSplits` (2); on the full artifact `sewTolerance` (0: the tolerance) sets the sewing tolerance, `extendSurfaces` extends freeform surfaces past their patches, `snapJunctions` places the corners where analytic faces meet by least squares and `faceDeviation` measures each face against the skin (the `fit_cad:face_hausdorff` and `fit_cad:face_rms` field data). The result always carries `closed`, `numFreeformGeneral`, `numFreeformRefinements`, `avgFreeformPoles`, `numExtendedEdges`, `numSnappedJunctions` (zeros when off), and `hausdorffMax` and `hausdorffRms` (`NaN` unless measured). The [freeform modes](/fit_cad#freeform-modes) (v17.12.0, both artifacts: the native backend writes adaptive faces too) take `freeformMode` (`'legacy'`, the default, `'adaptive'`, `'network'`, `'auto'`), `freeformParameterization` (`'auto'`, `'projection'`, `'lscm'`, `'harmonic'`), `extraordinaryVertex` (`'g1x'`; `'g0'`, `'g1'`, `'g1xx'`), `localRefine` (`'knots'` or `'thb'`), `freeformG1ToleranceDeg` (1), `freeformMaxControlPoints` (400), `layoutTargetPatchSize` (0.1), `layoutMaxValenceDeviation` (2), `resegmentRounds` (2), `layoutSnapToFeatures` and `validateBySurfaceSampling` (true); the result always carries `brepChecked` (false from the native backend), `freeformMode`, `facetAreaFraction`, `numFreeformAdaptive`, `numNetworkPatches`, `numNetworkEdges`, `numExtraordinaryVertices`, `numResegmented`, `numEscalations`, `maxG1AngleDeg`, `maxFreeformDistance` and `rmsFreeformDistance`, `constrainPrimitives` (false) fits related primitives together on either backend ([constrained primitives](/fit_cad#constrained-primitives)) and the result always carries `numConstrainedPrimitives` and `numConstraintGroups`; `validationReport` (false) adds the [validation report](/fit_cad#validation-report) (`validationReported`, `cadToMeshMax`, `cadToMeshP95`, `cadToMeshP99`, `meshToCadMax`, `meshToCadP95`, `meshToCadP99`, `normalDeviationMaxDeg`, `normalDeviationP95Deg`, `stepRoundTripChecked`, `stepRoundTripValid`, `stepRoundTripVolumeRatio`, always present, NaN and false unmeasured) and `validationAcceptance` (false) holds the freeform faces to it; `freeformFitSchedule` (`'legacy'`, `'continuation'`) and `freeformObjective` (`'default'`, `'pdm'`, `'tdm'`, `'sdm'`) are [the fit's schedule and objective](/fit_cad#the-fit-s-schedule-and-objective), `kinematicSurfaces` first tries a patch no primitive explains as a [kinematic surface](/fit_cad#kinematic-surfaces) (unreleased) and adds `numExtrusion`, `numRevolution` and `numKinematicHelical`, `freeformG1Solve` (`'sweeps'`, `'coupled'`) is the [coupled G1 solve](/fit_cad#the-coupled-g1-solve), with `maxG1AngleAwayDeg`, `maxG1AngleAtEvDeg` and `numCoupledRegions`, and outside `'legacy'` `faces`, one `FitCadFaceRecord` per patch tried as a surface (`patch`, `face`, `kind`, `paramMethod`, `numCtrl`, `iterations`, `refinements`, `maxDist`, `rmsDist`, `reverseMaxDist`, `maxG1AngleDeg`, `escalationSteps`, `demotionReason`, the enums in camelCase such as `'meanValue'` and `'hausdorffExceeded'`), with the same table as the mesh's `fit_cad:face_table` field data. <a id="refinepatches"></a>`refinePatches(mesh [, options])` (v17.11.0, both artifacts: it needs no OpenCASCADE) refines the `segment:patch` labels of `segment`'s output by variational shape approximation until a primitive explains each patch where one can: boundaries move, freeform patches are split by seeded RANSAC and neighbours one primitive explains are merged. `options` is `{tolerance, relative, normalWeight, epsilon, featureAngle, maxIterations, minPatchCells, ransacSeed, types, allowSplit, allowMerge, prefix}` with the defaults of `RefinePatchesOptions` (an unknown key is an error), and the result is `{ mesh, numPatches, numIterations, numSplits, numMerges, numAbsorbed, numPrimitive, numFreeform, numFacets, tolerance, explainedAreaFraction, initialExplainedAreaFraction, hausdorffMax, hausdorffRms, initialEnergy, energy, stop }`, `stop` one of `'unchanged'`, `'small_gain'`, `'iteration_cap'`, `'energy_rose'`; `mesh` is the input with `segment:patch`, `segment:adjacency`, the patch regions and the `fit:*` data rewritten and `refine:*` field data added. A JS number holds an integer exactly only up to 2^53, so `ransacSeed` (in both) must be an integer in `[0, 2^53]`; the default seed, `0x6d657368696f2b2b`, lies beyond it and is reached by leaving the key out. Without `segment:patch` `refinePatches` throws.

`igaRefine(info [, options])`, `igaSample(info [, options])` and `igaEvaluate(info, patch, params [, options])` act on the NURBS model in `readMeshSelective(path, {info: true}).info` (`format: 'mfem'` or `'cad_json'`): `igaRefine` takes `{subdivisions, elevate}` (a number, or one per direction) and the sampling options `{sampleSubdivisions, trimSamples, edges, trim}` and returns `{ mesh, info }`, the refined model sampled and the refined model for `writeMesh(path, mesh, format, {info})`; `igaSample` returns the same for the model as it is; `igaEvaluate` takes a flat `params` array (one parametric coordinate per direction of the patch, per point), `{derivatives, trimSamples}` and returns `{ spaceDim, points, fields, fieldComponents, derivatives?, normals?, inside? }`. See [isogeometric layer](/iga). `igaBezierExtract(info [, patch])` (0-based, default 0) returns one patch of an MFEM NURBS model as a mesh of VTK Bezier cells (`HigherOrderDegrees`, `iga:patch`, `iga:span`, and `RationalWeights` for a rational patch); a patch with unequal degrees or a B-rep throws. `igaRemoveKnots(info [, options])` (`direction` and `patch` 0-based, `knots`, `tolerance`, `sampleSubdivisions`) removes knots from one patch of an MFEM NURBS model within a tolerance and returns `{mesh, info, report}` with `report.knots`, `requested`, `removed` and `numRemoved`. `igaClosestPoint(info, patch, points)` (0-based patch, flat `points`) returns `{paramDim, spaceDim, params, points, distances}` as typed arrays.

`meshCadSurface(info, {targetSize, maxChordalDeviation, minPointsPerEdge, tolerance, recordFaceIds, edges, matchUnreferencedTrims, strict, maxPoints, minAngle, smoothIterations, smoothMethod, order, curvatureDeviation, cellsAcrossGaps, grading, poleRings, faceSizes, edgeSizes, background, backgroundArray, metric, virtualEdges, reparamConditionNumber, modelTolerances, virtualFaces, lopCorners, metricBackground, metricArray, metricError, untangle, quads})` triangulates the faces of the B-rep in `readMeshSelective(path, {info: true}).info` of a CAD JSON file (STEP and IGES in the full artifact) into one conforming surface mesh with edges of about `targetSize` (required), in both artifacts: it needs no CAD kernel. It returns `{mesh, numPoints, numTriangles, …, faces, warnings}`, `faces` one record per face with its `status` and `reason`; an unknown option key is an error. `minAngle` refines to a smallest angle on the surface and `smoothIterations` smooths (`smoothMethod` `'laplacian'` or `'odt'`); the result adds `numRefinementPoints`, `numFacesBelowBound`, `numSmoothed` and the 18 bins of `angleHistogram`, and each face record its `belowBound`, `boundDeg`, `minInputAngleDeg` and `corners` (the corners under 60 degrees and poles). `order` 2 or 3 (v17.16.0) writes curved `triangle6` or `triangle10` elements whose nodes lie on the geometry, and `numCurvedStraightened` counts those kept straight-sided. `curvatureDeviation` and `cellsAcrossGaps` (v17.18.0) size the mesh by the model's curvature and gaps, `grading` bounds the size's growth and `poleRings` grades the poles. `faceSizes` and `edgeSizes` (v17.19.0; objects `{index: size}`, 0-based) and a `background` mesh with its point data `backgroundArray` give sizes that join the same field, `metric: 'varying'` meshes each face in its surface's own metric and `virtualEdges` skips slivers of edges; each face record adds `limitedByEdges` and the result `virtualEdges`. `reparamConditionNumber` (v17.20.0) meshes a face whose parameters stretch more than that in a flattening of its coarse mesh, `virtualFaces` meshes a sliver face with its tangent neighbour, `modelTolerances` accepts the gaps the model declares (both on by default since v19.0.0) and `lopCorners` lops acute corners ([Pav and Walkington 2005](./references.md#pav-and-walkington-2005)) in place of concentric shells; a `metricBackground` mesh whose 9-component point data `metricArray` is a field's Hessian (or whose 1-component one is the field itself, its Hessian then taken), with the target interpolation error `metricError`, sizes the triangles by an anisotropic metric at any order (roadmap 6.10.2; `minMetricAngle` is the least corner angle in the metric, 0 without one); `untangle` (order 2 or 3) untangles folded curved elements on the faces' own nodes, quads' included (6.6.3) and `quads` (`'none'`, `'dominant'`, `'all'`) recombines the triangles into quads (6.8; `order` 2 or 3 writes curved `quad9` or `quad16` cells, and `'all'` takes no `virtualEdges`), paired by `quadPairs` (`'matching'`, the default maximum-weight matching, or `'greedy'`, 6.8.1), counted in `numUntangled`, `numQuads`, `numLeftoverTriangles` and `minQuadScaledJacobian`, and `minMetricAngle`; the result adds `reparametrised`, `mergedFaces`, `toleranceUses` and `loppedCorners` (`face`, `point`, `angleDeg`, `lfs0`, `lopRadius`, `turningDeg`, `statedBoundDeg`, `numForced`, `minForcedDeg`, `withinTwoRadii`, `guaranteed`, `reason`). See [mesh generation from CAD](/mesh_cad).

`tessellate(mesh [, levels, curved, fields, recordStencil])` (defaults `2`, `true`, `true`, `false`) returns `{ mesh, numSourcePoints, numSourceCells, numCurvedSourceCells, numPassThroughSourceCells, numPoints, numCells, numBoundaryFacets, numInteriorFacets, numFacetsWithBadCount }`: every `triangle6`, `quad8`, `quad9`, `tetra10` and `hexahedron27` cell sampled on a reference lattice through its own quadratic shape functions, curved surface cells becoming one `triangle` block and curved volume cells one `tetra` block after the unchanged pass-through blocks ([tessellation](/tessellation)). The mesh carries `tessellate:source_point` (Int64 point data, -1 for a new point), `tessellate:source_cell` and `tessellate:sub_index` (Int64 cell data); `fields` interpolates point data and copies cell data onto the children, and `recordStencil` adds the `(P, 27)` `tessellate:stencil`/`tessellate:weights` point data. The facet counts cover the output `tetra` block, so `numFacetsWithBadCount` is 0 for a conforming tessellation; `levels` must be an integer in 0..20.

`gradient(mesh, array, operator, method, location, output, component, overwrite)` returns `{ mesh, numSkipped, numFallback }` — the gradient, divergence or curl of a `point_data` field. Unlike the cutters it changes no geometry: it attaches one array and hands the mesh back. **Its result is an `(n, 3)` or `(n, 9)` array, so its width travels in the returned mesh's `point_data_components` / `cell_data_components` sibling maps** (see "The mesh object shape" above) — a JS caller that rebuilds a mesh by hand must carry them, or the array re-enters C++ flattened. Note that `component` is negative for **every** component here, deliberately the opposite of `isosurface`'s sentinel. It is also a `convertSurfaceOps` pipeline step (`{op: 'gradient', array, operator, method, location, output}`).

`hessian(mesh, array, method, location, output, overwrite)` returns `{ mesh, numSkipped, numFallback }` — the Hessian (second derivative) of a **scalar** `point_data` field, `gradient`'s companion one order further. A composition of TWO `gradient` calls, not a new numerical kernel: the field is differentiated once (point location, regardless of the caller's own `location`), then that `(n, 3)` gradient is differentiated again with the default gradient operator, producing `(n, 9)` — the flattened row-major 3x3 Hessian. `method` is forwarded to BOTH internal passes. Like `gradient`, the result's `(n, 9)` width travels in the returned mesh's `point_data_components` / `cell_data_components` sibling maps. A field that is at most linear has an exactly zero Hessian everywhere — the one mesh-shape-independent guarantee; a genuinely quadratic field's composition is exact on a structured/symmetric mesh away from its own boundary and approximate on an irregular mesh (see [second derivatives](./hessian.md)). Input must have exactly one component. It is also a `convertSurfaceOps` pipeline step (`{op: 'hessian', array, method, location, output}`).

`estimateError(mesh, array, method, marking, markingValue, output, marked, overwrite)` returns `{ mesh, globalError, numSkipped, numMarked }` — the Zienkiewicz-Zhu recovery-based error indicator of a `point_data` field, a composition of `gradient` with the measure-weighted point↔cell averaging round trip, not a new kernel. Like `gradient` it changes no geometry: `error:zz` (Float64) is always attached, and `error:marked` (Int64 0/1) too when `marking` is not `"none"` — so `refine`'s own `where` selector needs no change at all. Cells that cannot be evaluated read NaN in `error:zz` and `0` (never NaN) in `error:marked`, counted in `numSkipped`. It is also a `convertSurfaceOps` pipeline step (`{op: 'estimateError', array, method, marking, markingValue, output, marked}`). `errorSize(mesh, {targetError, errorArray, order, minSize, maxSize, output, overwrite})` returns `{ mesh, numCells, numSkipped, numClamped, minSize, maxSize }` — that indicator turned into a per-point size field by the Zienkiewicz-Zhu adaptive procedure (roadmap 6.10.2): a cell of diameter `h` and indicator `eta` asks `h (targetError / sqrt(N) / eta)^(1 / order)`, clamped to `[minSize, maxSize]` (0: no bound), each point the least of its cells', written as point data `output` (`"size"`, what `meshCadSurface`'s `background` reads); only `targetError` is required. See [error estimation](./error.md), [field derivatives](./gradient.md), [second derivatives](./hessian.md), [transform](./transform.md), [clean](./clean.md), [crop](./crop.md), [split](./split.md), [stats](./stats.md), [cell conversion](./convert_cells.md), [polyhedral refinement](./subdivide.md), [polyhedral coarsening](./agglomerate.md), [refine](./refine.md), [green-element undo](./undo_green.md), [partitioning](./partition.md), [smoothing](./smooth.md), [slicing](./slice.md), and [isosurfaces](./isosurface.md).

::: tip Reachable from `loadMeshioPlusPlus()` since v7.4.0
Before v7.4.0 the geometry operations above were bound in the WASM module but **not forwarded by the package wrapper**, so they were unreachable through `loadMeshioPlusPlus()` (only file I/O and the `data_*` operations were). They are all forwarded now.

`tetToPoly(mesh [, options, returnMaps])` builds the median or the Voronoi dual of a tetrahedral mesh, one polyhedron per vertex (`options`: `{featureAngle, pointDataToCellData, recordVertexIds, dual: 'median' | 'voronoi', collapseEdges}`); with `returnMaps` it returns `{ mesh, vertexMap, numNewPoints, numBoundaryFaces, numSplitVertices, numParts, numNonConvex, numCollapsedEdges, maxTiltDeg }`. `polyToTet(mesh [, recordParentIds, returnMaps])` decomposes a polyhedral mesh into tetrahedra like `convertCells(mesh, "simplexify")`, keeping a polyhedron that already is a tetrahedron as one tetra; with `returnMaps` it returns `{ mesh, pointMap, cellMaps, numExactTets, numFannedCells }`. See [tetrahedral ⇄ polyhedral](/tet_poly).

### Index maps

`clean`, `decimate`, `decimateVolume`, `convertCells`, `refine`, `cropBbox`, `cropPlane` and `cropPredicate` accept a trailing `returnMaps` argument (default `false`, so the return shape is unchanged from before v11.2.0): when `true`, the result also carries `pointMap` (`Int32Array`, input point index → output point index, `-1` if pruned/collapsed away) and `cellMaps` (one `Int32Array` per **input** cell block, input cell index → output index within the corresponding output block, `-1` if dropped) — `decimate`'s own `-1`/survivor convention is documented on [decimate](/decimate). `subdivide` and `agglomerate` also take `returnMaps`, but their shape differs: `subdivide` never prunes or renumbers a point, so there is no `pointMap` at all, only `cellMaps`; `agglomerate` returns a single **flat** `cellMap` (global input cell index → global output cell index) instead of per-block `cellMaps`, since an output cell's group membership does not depend on which input block it came from. `split` and `partition` attach `pointMap`/`cellMaps` **per piece** when `returnMaps` is set — each piece's maps are relative to the whole input mesh, not to the piece. `merge` attaches `pointMaps`/`cellMaps` **per input mesh** (not per input block) when `returnMaps` is set: input `i`'s local point/cell index → the output index.

Without `returnMaps`, use the `recordIds`/`recordParentIds` flags instead, which attach the same provenance as ordinary data arrays (or `partitionLabels` for the raw per-cell assignment) — `smooth` needs neither, since it never adds, removes or renumbers a node or a cell. `extractSurface`/`extractSkin` have no index map in the C++ core at all (tracked as a roadmap remainder — see [roadmap](/roadmap)); `undoGreen`'s per-block cell maps are likewise not exposed here, a documented flat-binding gap shared with its C API/Fortran counterparts.
:::

The [data operations](./data_operations.md) — which act on `point_data` / `cell_data` / `field_data` and never modify the geometry — are exposed as `dataDrop(mesh, location, names, ignoreMissing)`, `dataKeep(...)`, `dataRename(mesh, location, from, to)`, `dataPointToCell(mesh, names, suffix)`, `dataCellToPoint(mesh, names, weight, suffix)`, `dataCalc(mesh, expression, location, outputName, overwrite)`, `dataCondition(mesh, location, names, mode, lo, hi, scope, nanPolicy, nanReplacement, suffix)`, `tensorInvariants(mesh, location, names, outputs, prefix, suffix, overwrite)` — each returning a new mesh — and `dataInfo(mesh)`, which returns an array of per-array summary objects (`location`, `name`, `dtype`, `shape`, `numBlocks`, `numEntries`, `numComponents`, `numValues`, `min`, `max`, `mean`, `minPerComponent`/`maxPerComponent`/`meanPerComponent`, `numNan`, `numInf`, `numFinite`, `inconsistentBlocks`). Enumerations cross as strings: `location` is `"point"`/`"cell"`/`"field"`, `weight` is `"uniform"`/`"measure"`, `mode` is `"clamp"`/`"normalize"`/`"standardize"`, `scope` is `"component"`/`"magnitude"`, `nanPolicy` is `"ignore"`/`"replace"`/`"fail"`, and `outputs` is a JS array of any of `"mises"`/`"principal"`/`"hydrostatic"`/`"deviatoric"` (empty means all four). A malformed `dataCalc` expression throws a catchable `Error`. See [data operations](./data_operations.md), [array management](./data_manage.md), [averaging](./data_average.md), [expressions](./data_calc.md), [conditioning](./data_condition.md), [tensor invariants](./tensor_invariants.md) and [data summary](./data_info.md).

`dataIntegrate(mesh, arrays)` returns an array of per-array field-integral objects (`name`, `numComponents`, `domain`, `regions`) — a cell-measure-weighted total/mean of one or more `cell_data` arrays, `gradient`'s integration counterpart. `domain` and each entry in `regions` share one shape (`numCells`, `numSkipped`, and parallel `totalPerComponent`/`meanPerComponent`/`domainMeasurePerComponent`/`numNanPerComponent` arrays — the `dataInfo` `*PerComponent` convention), `regions` carrying one entry per named Cell region present on the mesh (not a partition: a cell in two regions contributes fully to both). `arrays` empty/undefined means every `cell_data` array. Unlike `gradient`/`estimateError` it is **read-only** — like `dataInfo`, it changes no geometry and is not a `convertSurfaceOps`/pipeline step. A `point_data`-only name throws a catchable `Error` naming `dataPointToCell` as the fix. See [field integration](./field_integration.md).

## Transient (time-series) XDMF

`createXdmfTimeSeriesWriter(path, { dataFormat, gzipLevel })` is the **one stateful** thing in this API: every other binding is a pure function over a mesh object, but a time series writes the mesh **once** and then appends one cheap step per solve, and its `.xdmf` light data can only be written when the collection is complete. See [XDMF time series](./xdmf_time_series.md).

```javascript
const w = m.createXdmfTimeSeriesWriter('/series.xdmf');   // 'HDF' by default
w.writePointsCells(mesh);                                 // the static grid, once
for (let k = 0; k < nsteps; ++k) {
    w.writeData(k * dt, stepMesh(k));   // only point_data/cell_data are used
}
w.close();                              // the files appear HERE

const xdmf = m.FS.readFile('/series.xdmf');
const h5 = m.FS.readFile('/series.h5'); // 'HDF' writes TWO files — see below
```

The returned object has `writePointsCells(mesh)`, `writeData(time, mesh)`, `finalize()`, `numSteps()`, `finalized()` and `close()`. `close()` finalizes if needed and releases the handle; it is safe to call twice and safe to call from a `finally`. After it, every method throws a catchable `Error` — the underlying handle is an index into a module-local table, not a pointer, so a stale handle can never be a use-after-free.

::: warning `'HDF'` writes TWO files into the virtual filesystem
The `.xdmf` at the path you gave **and** its sibling heavy-data file `<path minus extension>.h5` (a sibling of the `.xdmf`, not a file in the current directory — this differs from the pure-Python `TimeSeriesWriter`). Copy both out of `FS`; an `.xdmf` without its `.h5` is unreadable. `'XML'` writes one self-contained file; `'Binary'` writes the `.xdmf` plus one `<path minus extension><n>.bin` per array. Nothing is on the filesystem until `finalize()`/`close()` runs.
:::

`'HDF'` works here: the shipped artifact links a wasm32 HDF5 (v8.0.0+). Read a series back with the ordinary `readMesh` (which resolves the temporal collection structurally and gives you the first step), `readMeshSelective(path, { timeStep: k })` for a particular one (negative counts from the end), or `readMetadata(path).timeValues` to see the steps without loading any payload.

::: tip Why a handle and not a class
The raw embind surface is an opaque integer handle plus seven free functions (`xdmfSeriesCreate`, `xdmfSeriesWritePointsCells`, `xdmfSeriesWriteData`, `xdmfSeriesFinalize`, `xdmfSeriesNumSteps`, `xdmfSeriesFinalized`, `xdmfSeriesFree`), deliberately **not** an embind `class_`, and the object above is the wrapper's ergonomic face of it. `@meshioplusplus/wasm` never hands JS a live C++ object — `NDArray`, `CellBlock` and `Mesh` are all internal — so an embind class instance, with the Emscripten-specific `.delete()` it comes with, would be the API's one exception. Free functions also all go through the same C++ error wrapper, so a `WriteError` arrives as a readable JS `Error`; a bound *member* function surfaces as a bare, message-less `WebAssembly.Exception`. It matches the [C API](/c_api)'s `mio_xdmf_series*` too, so the two flat bindings describe the same object the same way.
:::

This is not a registry format (there is no single `(path, mesh)` call for the registry to name), so it does **not** change the format counts below and does not appear in `availableFormats()`.

## Format support

**As of v8.0.0 the WASM build ships every format the C++ core has**, including the five that need HDF5 or netCDF — there is no longer a WASM-specific format gap. That is about a hundred readable format keys in the lean pair, nearly all of them writable, and one more in the [full pair](#lean-and-full-builds), which also reads `iges` and a `step` file's B-rep (the lean pair reads the [triangles an AP242 `step` file stores](./formats/step.md#ap242-triangles); `gmsh22` is write-only; `ansys_rst_cyclic` read-only, for the reason the [conformance page](./conformance.md#formats-missing-a-direction) gives; `libmesh` gained its writer and `radioss_anim` joined in v16.11.0, `lsdyna_binout` and `radioss_th` in v16.12.0, `radioss` and `marc` gained writers in v16.17.0, `nastran_op2`, `lsdyna_binout` and `abaqus_fil` after them). The two formats of v16.13.0 are not in it: `vtx` needs ADIOS2 and `szplt` TecIO, neither of which the Emscripten build links, so both report the missing library by name. `gid` gained a reader in v10.19.0 and is now both. `.vts`/`.vtr`/`.vtm` (v11.6.0, tier B4) added three of each, none needing a `js_bindings.cpp` change at all -- see the format list above. `.pvd`/`.pvtu`/`.pvtp` (v15.0.0) added three more of each, again with no `js_bindings.cpp` change: they are registered in `registry.cpp` and reached through the existing read options. `.pcd` and `.xyz` (v15.1.0, point clouds) added one of each the same way; `.vtpd` and `.vtpc`, the partitioned datasets, too, their piece files written next to the index in MEMFS; `.k`/`.key`/`.dyn` (v15.2.0, LS-DYNA keyword decks) did too, with `*INCLUDE` files resolved next to the deck in MEMFS; `.frd` (v15.3.0, CalculiX results) added one **read-only** key the same way, its increments reachable through the existing `timeStep` read option; `.h5` (v15.7.0, MSC Nastran HDF5 results) added another **read-only** key, on the wasm32 HDF5 already linked, its result domains reachable through `timeStep` too; `.mail` (v16.0.0, Code_Aster meshes) added one of each; `.mphbin` (v16.1.0, COMSOL binary meshes) added one of each; `elmer` and `.feb` (v16.2.0, Elmer mesh directories and FEBio input) added one of each, the Elmer writer creating its directory in MEMFS and the reader finding it by sniffing the directory, and `.xplt` (FEBio plot files) one **read-only** key, its states reachable through `timeStep` and its compressed states inflated by Emscripten's zlib port; `.rst`/`.rth` (v16.3.0, Ansys MAPDL results) added one more **read-only** key, its result sets reachable through `timeStep`; `.xda`/`.xdr`, `.fil` and `.rad` (v16.7.0: libMesh, Abaqus results, OpenRadioss) added three **read-only** keys, the `.fil` increments reachable through `timeStep`, and Z88 one of each, found by its fixed file name; `marc` (`.dat` files that open as MSC Marc decks), `.t19` (Marc post files, increments through `timeStep`) and `ansys_rst_cyclic` (by name) (v16.8.0) added three more **read-only** keys; `lsdyna_d3plot` (a family written into MEMFS as `d3plot`, `d3plot01`...: found by its file name, its states through `timeStep`) and `.op2` (Nastran OP2 results, steps through `timeStep`) (v16.9.0) added two more; `.pcd` is also the one format whose LZF stream (`binary_compressed`) is decoded in WASM with no dependency at all. `openfoam` became writable in v9.20.0; `gid` (the GiD postprocess format, on a vendored gidpost) needed no WASM-specific binding at all — it reaches every registry-driven consumer, including this one, purely by being registered in the shared `registry.cpp` writer/extension tables, and `-sUSE_ZLIB=1` supplies the `<zlib.h>` its vendored C sources need at the compiler (not just the linker).

> **Two Python-only formats are absent here.** `cae` and `usd` (v10.35.0, the physics-ML data path — see [formats](./formats.md)) are registered in the Python layer only, not in the shared C++ dispatch registry, so this surface does not see them. [`pmsh`](./formats/pmsh.md) and [`zarr`](./formats/zarr.md) are in the core since v24.0.0: a store is a directory, so write its files into the virtual file system and pass the directory's path. A Zstandard-compressed `.zarr` needs the full build. `neuroglancer` has a native reader and writer (unreleased) and is in the list below, with no extension, so pass its format name.

`abaqus`, `abaqus_fil` (Abaqus results `.fil`, written since the `.fil` writer joined; every increment is a step, see [Abaqus `.fil`](./formats/abaqus_fil.md)), `amrex` (a plotfile directory in the virtual file system), `ansys`, `ansys_rst` (Ansys MAPDL results, written since the writer joined; every result set is a step, see [Ansys results](./formats/ansys_rst.md)), `ansys_rst_cyclic` (the full rotor of a static cyclic `.rst`, **read-only**, by name), `ansysinp` (read/write; `CMBLOCK` components become regions, see [Ansys coded database](./formats/ansysinp.md)), `avsucd`, `cgns`, `code_aster` (Code_Aster `.mail`; `GROUP_MA`/`GROUP_NO` become regions, see [Code_Aster](./formats/code_aster.md)), `dex`, `dolfin`, `las` (ASPRS LAS point clouds), `3mf` (3MF packages), `gifti` (GIFTI surfaces), `freesurfer` (FreeSurfer surfaces), `adcirc` (ADCIRC `fort.14` grids and `fort.63`/`fort.64` results), `selafin` (TELEMAC Selafin results), `ugrid_nc` (UGRID-conventions NetCDF; needs the netCDF build), `plot3d` (PLOT3D multi-block structured grids, the variant inferred from the size; written as Fortran unformatted double precision), `dxf` (a line mesh or a `fit_curves` sketch as an R2000 drawing; reads `LINE`, `ARC`, `CIRCLE`, `LWPOLYLINE` and `SPLINE` — see [DXF](./formats/dxf.md)), `elmer` (Elmer mesh directories; written into MEMFS, read back with no format by sniffing the directory — see [Elmer](./formats/elmer.md)), `grdecl` and `egrid` (Eclipse corner-point grids — see [GRDECL](./formats/grdecl.md); an `.egrid` reads the `.init` and `.unrst` beside it in MEMFS), `ensight` (EnSight Gold, `.case`/`.encas`/`.geo`, and EnSight 6 read; ASCII + C-binary, and Fortran binary read since v16.17.0), `exodus`, `femap` (Femap neutral `.neu`; every output set is a step, see [Femap](./formats/femap.md)), `febio` (FEBio `.feb` meshes; surfaces become side regions, see [FEBio](./formats/febio.md)), `flac3d` (including `ZGROUP`/`FGROUP` cell groups, which ride on the mesh object as named regions — see [FLAC3D](./formats/flac3d.md#data-mapping)), `fluent_h5` (Ansys Fluent `.cas.h5` cases, see [Fluent HDF5](./formats/fluent_h5.md); full variant only, HDF5), `flux`, `frd` (CalculiX results, ASCII or binary written too; every increment is a step, see [CalculiX results](./formats/frd.md)), `freefem`, `gid` (GiD postprocess; *writing* rides a vendored gidpost and needs zlib, *reading* is meshio++'s own code and needs nothing for the ascii flavour), `gltf` (`.glb`/`.gltf` — written as the surface in glTF 2.0 with the default options, and read back by a general glTF 2.0 reader, see [glTF](./formats/gltf.md)), `gmsh`, `h5m`, `hmf`, `ip`, `libmesh` (libMesh `.xda`/`.xdr`, read and, since v16.11.0, written; gzip is read in both artifacts, bzip2 read and written in the [full](#lean-and-full-builds) one; see [libMesh](./formats/libmesh.md)), `lsdyna` (LS-DYNA keyword decks; `*PART`/`*SET_*` become regions, see [LS-DYNA](./formats/lsdyna.md)), `lsdyna_d3plot` (LS-DYNA state databases, written since the writer joined; the file named `d3plot` and its numbered family, every state a step, see [LS-DYNA d3plot](./formats/lsdyna_d3plot.md)), `marc` (MSC Marc input decks; a `.dat` that opens as a Marc deck reads as one, Tecplot's otherwise; written by name since v16.17.0, `writeMesh(path, mesh, 'marc')`, since a `.dat` alone writes Tecplot — see [Marc](./formats/marc.md)), `marc_t19` (Marc formatted post files `.t19`, written too; every increment is a step), `mdpa` (Kratos; mesh-level blocks only — see [MDPA](./formats/mdpa.md#c-core)), `med`, `medit`, `medit_sol` (Medit solutions `.sol`/`.solb`: vertex fields on a geometry-less mesh, see [Medit solution](./formats/medit_sol.md)), `mfem` (MFEM `.mesh`; a `.mesh` whose first line names an MFEM mesh is read as one, see [MFEM](./formats/mfem.md)), `mff`, `mfm`, `mphbin`, `neuroglancer` (precomputed mesh fragments, triangles only, no extension: pass the format name), `mphtxt` (COMSOL meshes, binary and text; Selections become regions, see [COMSOL](./formats/mphtxt.md)), `nastran` (any bulk-data deck; HyperMesh components and OptiStruct `SET`s become regions, see [Nastran](./formats/nastran.md)), `nastran_h5` (MSC Nastran HDF5 results, written too; every result domain is a step, see [MSC Nastran HDF5](./formats/nastran_h5.md)), `nastran_op2` (Nastran OP2 results; every subcase, mode or time is a step, written too, see [Nastran OP2](./formats/nastran_op2.md)), `netgen`, `obj`, `off`, `openfoam` (read/write; writing creates a `constant/polyMesh` directory in MEMFS), `patran` (Patran 2 neutral `.pat`/`.out`; components become regions, see [Patran](./formats/patran.md)), `pcd` (PCL point clouds; reads `ascii`/`binary`/`binary_compressed`, writes `ascii`/`binary`), `permas`, `ply`, `pvd` (a time-indexed collection of `.vtu` steps), `pvtp`, `pvtu` (parallel indices over per-part pieces; index and pieces sit side by side in MEMFS), `pvti`, `pvtr`, `pvts` (**read-only** parallel indexes over structured pieces, each placed by its `Extent`), `radioss` (OpenRadioss starter `_0000.rad`, read and, since v16.17.0, written; `#include` files resolved next to the deck in MEMFS, see [Radioss](./formats/radioss.md)), `radioss_anim` (OpenRadioss animation files `<run>A001`…, v16.11.0, written since; see [OpenRadioss animation files](./formats/radioss_anim.md)), `radioss_th` (OpenRadioss time-history files `<run>T01`, read v16.12.0 and written since from the `radioss_th:*` field data, each output a step through `timeStep`; see [OpenRadioss time-history files](./formats/radioss_th.md)), `lsdyna_binout` (LS-DYNA's binout, read v16.12.0, written since; see [LS-DYNA binout](./formats/lsdyna_binout.md)), `step` (a closed surface written as a faceted CAD solid in both artifacts, and read, as its triangulation and B-rep, in the [full](#lean-and-full-builds) one; see [STEP](./formats/step.md)), `iges` (read in the full artifact only, see [IGES](./formats/iges.md)), `stl`, `su2`, `svg` (2D drawing; reads back only the drawings meshio++ wrote, as planar meshes, and refuses an unmarked file — see [SVG](./formats/svg.md)), `tecplot` (`.dat`/`.tec`, and binary `.plt` read-only), `tetgen`, `tikz` (reads back only the figures meshio++ wrote, as planar meshes, and refuses an unmarked file — see [TikZ](./formats/tikz.md); 2D LaTeX visualization), `triangle` (`.poly` by default; see the ambiguous-extensions table for `.node`/`.ele`), `ugrid`, `unv` (`.unv`/`.uff`; groups become regions, results are steps — see [UNV](./formats/unv.md)), `vti` (VTK XML ImageData: a regular lattice, so writing needs one — see [VTI](./formats/vti.md)), `vtk`, `vtkhdf` (HDF5-backed: UnstructuredGrid, PolyData and the two composite types, including polyhedra, partitions and time; `piece`/`timeStep` select what to read), `vtp`, `vtu` (zlib compression works via Emscripten's built-in port), `wkt`, `xdmf` (XML, Binary **and** HDF), `xplt` (FEBio plot files, written too; every state is a step, see [FEBio plot files](./formats/xplt.md)), `xyz` (headerless ASCII point clouds, see [XYZ](./formats/xyz.md)), `z88` (Z88 `z88i1.txt`, found by file name; its `z88o2.txt`/`z88o3.txt` results are read from beside it, see [Z88](./formats/z88.md)). The three field-only formats (`dex`, `ip`, `mff`) read/write geometry-less meshes (field values in `point_data`).

Ask the loaded module rather than trusting this list — it is generated from the same registry the build actually links:

```javascript
const { readers, writers } = m.availableFormats();
```

`readMesh(path, 'gmsh')` reads non-periodic Gmsh 2.2, 4.0, 4.1 and 4.2. The 4.0 path supports ASCII and binary with either 4- or 8-byte producer counts, independent of WASM's own integer widths. For `$Periodic`, use `readMeshSelective(path, {format: 'gmsh', info: true})`; info-less reads refuse the section rather than lose it. `mesh.info.periodic` contains raw `entity` tags `[dimension, slave, master]`, `affine` (0 or 16 coefficients) and flattened `(N, 2)` `nodePairs` as **0-based point rows**, keeping ordering and duplicates. `writeMesh` automatically restores Gmsh info to 4.1 (`gmsh`) or 2.2 (`gmsh22`); callers may also supply `{info}` explicitly. Operations do not remap the channel, so rebuild it after point/topology edits. See [Gmsh](formats/gmsh.md).

### What the HDF5/netCDF formats cost, and what changed

- **The `.wasm` is ~6.3 MB sequential / ~6.7 MB threaded, up from ~2.3 MB before HDF5/netCDF** (the published npm tarball is roughly a third of that, since the binary compresses about 3:1 and browsers fetch it compressed). libhdf5, libnetcdf and libcgns are statically linked, and they are real bytes — though cgnslib itself is the cheap one, adding about **290 KB** (measured, v9.22.0), because it is a thin layer over the HDF5 already there. If you do not need these formats, build your own artifact with `./build/configure-wasm.sh --without-hdf5 --build`, or keep HDF5 and drop only cgnslib with `--without-cgnslib` (see below) — the JS API is identical either way, and `availableFormats()` reports the smaller set while `hasCgnslib()` reports whether cgnslib is present.
- **Breaking: `.xdmf` now writes an HDF companion file.** The registry's XDMF writer default follows the build, exactly as it does natively: with HDF5 present it emits `Format="HDF"` heavy data into a sibling `<base>.h5` and leaves only the XML skeleton in the `.xdmf`. A caller that used to pull one file out of the virtual filesystem must now pull **two**. Reading is unaffected (all three data formats are read).
- **MED writes plain fields, but not the enhanced ones.** The C++ MED writer handles ordinary `point_data`/`cell_data` — the single-timestep `CHA` common case, including multi-component fields since v9.9.0 — so a field-carrying mesh writes fine here. What it cannot do is the constructs the Python reference writer alone implements (units, multi-timestep metadata, component names supplied via `med:nom`, named profiles, ELNO/ELGA), and this build has no Python to defer to, so those throw by name. MED geometry, `point_tags`/`cell_tags`, families, named regions and `med:num` global numbering are all written normally. See [MED quirks](./formats/med.md#quirks-limitations).
- **`sniffFormat` still cannot identify them.** A plain HDF5 magic number says nothing about which of `med`/`cgns`/`h5m`/`hmf`/`vtkhdf`/XDMF-HDF a file is, so the sniffer deliberately never claims it. Use the extension, or pass `format` explicitly.

### Ambiguous extensions

Some extensions are shared by more than one format. `readMesh`/`writeMesh`/ `convert` all take an optional trailing `format` argument (or an `{inFormat, outFormat}` options object for `convert`) to disambiguate, mirroring Python's `file_format=` kwarg:

| Extension | Default format | Pass `format=` to select instead |
|-----------|-----------------|-----------------------------------|
| `.msh` | `gmsh` | `"ansys"`, `"freefem"` |
| `.inp` | `abaqus` | `"ansysinp"` |
| `.node` / `.ele` | `tetgen` | `"triangle"` (2D Triangle pairs) |

## Threads (OpenMP)

The package ships **two** native artifacts and picks one at load time:

- `meshioplusplus_wasm` — the **sequential** build. Always loadable, anywhere.
- `meshioplusplus_wasm_mt` — the **threaded** build, compiled with the OpenMP parallel backend over Emscripten's Wasm threads (pthreads + `SharedArrayBuffer`). The core's parallel loops — every [mesh operation](#mesh-operations) run through `convertSurfaceOps`, and VTU zlib compression — run multi-threaded here.

`loadMeshioPlusPlus()` **auto-selects**: the threaded build under Node (where `SharedArrayBuffer` is always available) and in a **cross-origin-isolated** browser context, the sequential build otherwise. Force one with the `variant` option:

```js
const meshio = await loadMeshioPlusPlus({}, { variant: "mt" });  // "auto" (default) | "mt" | "seq"
meshio.parallelBackend();  // "openmp" for the threaded build, "seq" for the sequential one
```

**A browser page must be [cross-origin isolated](https://developer.mozilla.org/en-US/docs/Web/API/crossOriginIsolated) to load the threaded build.** `SharedArrayBuffer` requires the document to be served with:

```
Cross-Origin-Opener-Policy: same-origin
Cross-Origin-Embedder-Policy: require-corp
```

A threaded module **cannot instantiate** without this — and there is no in-artifact fallback — which is exactly why both variants ship and the loader chooses. Where you cannot set those headers (e.g. static hosts like GitHub Pages), a COOP/COEP [service worker](https://github.com/gzuidhof/coi-serviceworker) is the usual workaround; it is what the meshio++ browser viewer's Pages demo uses. If a page is not isolated, `loadMeshioPlusPlus()` transparently loads the sequential build instead, so correctness never depends on the headers — only speed does.

When you pass a `locateFile` override to relocate the `.wasm` (a bundler/CDN setup), return the URL matching the requested filename, since the two variants ask for different binaries:

```js
const meshio = await loadMeshioPlusPlus({
    locateFile: (path) => (path.includes("_mt") ? mtWasmUrl : wasmUrl),
});
```

Under Node no headers are needed — Wasm threads use `worker_threads`. The threaded artifact pre-spawns a worker pool of `navigator.hardwareConcurrency` (falling back to 8 where `navigator` is absent, e.g. Node < 21, then growing on demand).

If instantiation fails — a missing `.wasm` file, a `locateFile` that resolved to the wrong URL, or an environment that cannot host the requested variant — `loadMeshioPlusPlus()` rejects with a `MeshioPlusPlusLoadError` (extends `Error`) instead of a bare Emscripten abort. It carries `variant`, `glue`, `requestedFile` and `resolvedUrl` (what Emscripten asked `locateFile` for and what it returned) and `cause` (the underlying error). A `locateFile` that returns the sequential `.wasm` for the threaded glue (or vice versa) can link successfully and only then report the wrong `parallelBackend()`; `loadMeshioPlusPlus()` checks for this and rejects with the same error type rather than returning a module that silently runs the other variant.

## The heap ceiling

The WebAssembly heap grows on demand up to 4 GB, the most a 32-bit WebAssembly memory can address (`-sMAXIMUM_MEMORY=4GB`; Emscripten's default stops at 2 GB). Measured with `tests/wasm/bench.mjs` on Kuhn tetrahedral cubes, writing a JS mesh object to a binary `.vtk` in the module's file system and reading it back, where the mesh, the in-memory file and the read-back all sit in the heap:

| Heap ceiling | Largest size that round-trips | First size that fails |
| --- | ---: | ---: |
| 2 GB (before) | 13.2 million tetrahedra | 16.5 million (`std::bad_alloc` in `readMesh`) |
| 4 GB | 24.6 million | 35.0 million (`std::bad_alloc`) |

`node tests/wasm/memory.mjs` round-trips 20.3 million tetrahedra, which needs more than 2 GB, and fails on a 2 GB build; it takes about 15 seconds and 4 GB of memory, so it is not part of `smoke.mjs`. A runtime that cannot give 4 GB fails as before, with `std::bad_alloc`: some browsers cap a tab's memory lower, and Node needs the memory to exist. A mesh in the viewer shares this heap with its file in the module's file system, so the viewer's own limit is lower than the core's: it opens a binary `.vtk` of 23.7 million tetrahedra and fails at 27.0 million, where the 2 GB heap opened 9.1 million and failed at 13.2 million (headless Chromium, sequential artifact).

**Past 4 GB: `memory64`.** The [64-bit artifact](#lean-and-full-builds) has a ceiling of 16 GB, which is what V8 and SpiderMonkey allow one 64-bit memory. `MESHIOPLUSPLUS_WASM_VARIANT=64 node tests/wasm/memory.mjs --cells-a-side 190` round-trips 41.2 million tetrahedra on Node 24 with 10 GB resident; the 32-bit artifact stops at 35.0 million. Every step of `tests/wasm/smoke.mjs` passes on it, HDF5, netCDF and CGNS included. Its price, medians of three runs of `tests/wasm/bench.mjs --cells-a-side 40` (384,000 tetrahedra, Node 24, one core):

| Step | 32-bit, ms | 64-bit, ms | Slowdown |
| --- | ---: | ---: | ---: |
| `writeMesh`, JS object to binary `.vtk` | 58.9 | 59.8 | 1.02 |
| `readMesh`, binary `.vtk` to JS object | 30.3 | 38.6 | 1.27 |
| `extractSurface` | 66.5 | 84.1 | 1.26 |
| `attachQuality` | 227.8 | 246.0 | 1.08 |
| `smooth`, 5 sweeps | 233.7 | 246.8 | 1.06 |

The likely cause is bounds checking: engines cover a 32-bit memory with guard pages and check a 64-bit one at each access. Sizes and indices cross the JS boundary as Numbers in both builds, so `index.d.ts` is the same for all artifacts.

## Known v1 limitations

- **No zero-copy.** Every array is copied once crossing the JS/WASM boundary (see above) — for very large meshes this has a real memory/time cost that the Python bindings' numpy views avoid.
- **Per-format write options are limited to encoding/codec/float format/shared faces.** `writeMesh`/`convert` accept `{encoding, codec, floatFormat, shareFaces}` (see "Write options" below); there is no gzip *level* control or a VTK 4.2 vs 5.1 selector, since `WriteOptions` has neither on the C++ side (gzip level 4 is a fixed registry default; `vtk42`/`vtk51` are separate format keys, not a `vtk` option). Omitting `options` entirely reproduces the exact pre-v11.2.0 default for every format (e.g. `vtu` binary+zlib, `stl` ASCII, `gmsh` the 4.1 binary format; `stl`/`ply` extract and write the boundary **skin** of a 3D volume mesh — the Python default, see [Skin extraction](./extract_skin.md) — and `svg`/`tikz` render 3D meshes with the default isometric camera).

### Write options

`writeGltf(path, mesh, options)` exposes all native glTF options independently of generic `writeMesh`: `{colorBy, cmap, component, vmin, vmax, splitAngle, upAxis, scale, container, normalWeight, normals, fields, recenter, byRegion, unlit, nanColor, compression}`. Components are 0-based, omitted selects magnitude, and the return value lists every written MEMFS path (`.gltf` plus `.bin`, or `.glb`). For example, `meshio.writeGltf('/colored.glb', mesh, {colorBy: 'temperature', cmap: 'turbo', upAxis: 'z', scale: 0.001})`. `compression: 'meshopt'` needs the full artifact (`hasMeshopt()`), which is also the one that reads [compressed glTF](./formats/gltf.md#compression). Native reads also accept XDMF2/3 with absolute DataItem references and Netgen name/periodic tables; Netgen periodic arrays remain in `field_data` with 1-based file node ids, and `.vol.gz` needs a zlib-enabled build.

`writeMesh(path, mesh, format, options)` and `convert(inPath, outPath, {..., encoding, codec, floatFormat, shareFaces})` take an options object honoured through the same core entry point (`registry_write_ex`) the C API and native CLI use:

```js
meshio.writeMesh('/out.vtu', mesh, '', { encoding: 'ascii', codec: 'none' });
meshio.convert('/in.vtu', '/out.stl', { encoding: 'binary' });
```

- `encoding` — `'ascii'` or `'binary'`; throws for a format with only one variant (`frd` has both: `'binary'` writes the layout `ccx` uses for `*NODE OUTPUT`, see [CalculiX results](./formats/frd.md#binary-output)). `'raw_appended'` (since v16.21.0) writes a `vtu`'s arrays as raw binary in one `<AppendedData>` section and throws for any other format.
- `codec` — `'none'`, `'zlib'`, `'lz4'`, or `'zstd'` for VTK-XML (`vti`/`vtu`/`vtp`), or `'lzf'` for PCD `binary_compressed`. LZF needs no optional library; combining it with ASCII or a non-PCD format throws.
- `floatFormat` — a `printf`-style float format for ASCII writers that take one (e.g. `".16e"`, the default).
- `shareFaces` — `true` stores a polyhedron face shared by two cells once (`vtu` and `vtkhdf`).

An option the target format cannot honour throws a catchable `Error` naming the format and the option, rather than silently ignoring it — the same rule the CLI's own `--encoding`/`--codec`/`--float-format` flags follow.

Both calls **return every virtual-FS path the write touched** (new or changed since the call started), sorted: `['/out.vtu']` for a single-file writer, `['/out.h5', '/out.xdmf']` for `xdmf`'s HDF companion, or the five `constant/polyMesh/*` files (plus the `case.foam` marker) for `openfoam`. This is computed by diffing the output's directory before and after the write (there is no core-level "list of paths written" yet — a documented roadmap remainder), so it is exact for any present or future writer with no binding change, at the cost of a directory walk per call.
- **Named regions are carried** (since v8.1.0). They ride on the mesh object itself — `mesh.regions` is an array of `{ name, kind, dim, tag, entries }` — so `readMesh` / `writeMesh` / `convert` carry them with no extra call, and nothing new had to be forwarded by the wrapper. `kind` is `'point'`, `'cell'` (global block-major cell indices) or `'side'` (`(cell, facet)` pairs). The Phase-1 formats (gmsh, abaqus, and MED since v9.6.0 — one region per `FAS`/`GRO` group name) map onto them fully; Exodus reads but does not yet write them. See [Named regions](./regions.md).
- **Side-channel data is exposed since v11.2.0.** `openfoam`'s patch names/types, MED field units/step metadata, MDPA properties/entity names, and the `ansysInp`/`unv` set channels all reach JS via `readMeshSelective(path, {info: true})` and `writeMesh(path, mesh, format, {info})` — see [Side channel (info)](#side-channel-info) above.
- **Data arrays are `Float64` or `BigInt64`, not their exact source width.** Since v11.2.0 an integer material id no longer becomes a double crossing the boundary (see "Data array dtypes" above), but the mesh's own storage still canonicalizes *within kind* rather than preserving e.g. `Int32Array` vs. `Uint8Array` exactly — every integer dtype comes back as `BigInt64Array`, every float dtype as `Float64Array`. Multi-component (vector/tensor) arrays *are* supported since v9.9.0 via the `*_components` objects (see "The mesh object shape" above); before that they were flattened to N unrelated scalars in both directions. The path-based `convert`/`convertSurface` calls still avoid the boundary entirely, and so preserve exact dtypes as well as shapes.

## Building from source

Requires the [Emscripten SDK](https://emscripten.org/docs/getting_started/downloads.html):

```sh
git clone https://github.com/emscripten-core/emsdk.git
cd emsdk && ./emsdk install latest && ./emsdk activate latest
source ./emsdk_env.sh
cd ../meshioplusplus  # this repo
./build/configure-wasm.sh --build
node tests/wasm/smoke.mjs
```

`build/configure-wasm.sh --build` builds **both** artifacts by default (`--seq-only` skips the threaded one). Each is configured with `-DMESHIOPLUSPLUS_BUILD_PYTHON=OFF` (no Python/pybind11 involved) and `-DMESHIOPLUSPLUS_MESH_BACKEND=NATIVE` (the fastest [in-memory mesh backend](cpp_backends.md) — canonical Float64/Int64 storage, so the embind typed-array boundary needs no dtype dispatch; the JS API shape is unchanged, and `meshBackend()` on the loaded module reports `"native"`). The two differ only in the parallel backend: the sequential variant uses `-DMESHIOPLUSPLUS_PARALLEL_BACKEND=SEQ`, the threaded one `-DMESHIOPLUSPLUS_PARALLEL_BACKEND=OPENMP -DMESHIOPLUSPLUS_WASM_THREADS=ON` (which adds `-pthread` and a pre-spawned worker pool — see [Threads (OpenMP)](#threads-openmp)). They build in separate trees (`build/wasm-<type>` and `build/wasm-<type>-mt`) because `-pthread` is a whole-translation-unit property. See `--help` for `--without-zlib`, `--without-hdf5`, `--without-netcdf`, `--deps-prefix` and `--build-type`. CI (`.github/workflows/wasm.yml`) builds and smoke-tests both on PRs touching the wasm surface, and publishes to npm on `v*` tags.

`--full` adds the [full pair](#lean-and-full-builds) (`--full-only` builds only it; `--without-occt` leaves OpenCASCADE out of it, for a codecs-only full build that stays MIT), configured with `-DMESHIOPLUSPLUS_WASM_FULL=ON` in its own trees (`build/wasm-<type>-full[-mt]`). Only under that option does CMake look for OpenCASCADE, zstd, lz4, meshoptimizer, Draco and KaHIP on a wasm target, in the prefixes `build/build-wasm-deps.sh --full` builds, one per threading flavour (OpenCASCADE's reference counts are `std::atomic`, and an object built without `-pthread` cannot join the threaded link); bzip2 is Emscripten's port, like zlib. A full build never drops a library it was asked for: one not found is a configure error, not a smaller artifact. OpenCASCADE is a long build, most of an hour per flavour on four cores; CI caches its prefix apart from the lean one, and the release job assembles the package from both builds' artifacts.

```sh
./build/build-wasm-deps.sh --full                       # lean deps + OpenCASCADE, zstd, lz4, meshoptimizer, Draco, KaHIP, Netgen, MMG and CutCells (seq and mt)
./build/configure-wasm.sh --full --build                # all four artifacts
MESHIOPLUSPLUS_WASM_VARIANT=full node tests/wasm/smoke.mjs
```

`--memory64` builds only the [64-bit artifact](#lean-and-full-builds), in its own tree (`build/wasm-<type>-memory64`) and against its own HDF5/netCDF/cgnslib prefix (`build/build-wasm-deps.sh --memory64`), since `-m64` is another architecture. Node 24 runs it:

```sh
./build/configure-wasm.sh --memory64 --build
MESHIOPLUSPLUS_WASM_VARIANT=64 node tests/wasm/smoke.mjs
```

The deps script fetches release tarballs by checksum and the OpenCASCADE tag by a shallow clone verified against its commit; netCDF and CGNS fall back to such a clone of their tags when GitHub's archive host is unreachable, as some proxies make it.

### The HDF5 and netCDF dependencies

Neither is a system library on this target, and meshio++'s CMake never downloads anything — so `build/build-wasm-deps.sh` produces them, and CMake only *finds* the result:

```sh
./build/build-wasm-deps.sh                 # HDF5 1.14.6 + netcdf-c 4.9.3 -> a prefix
./build/build-wasm-deps.sh --print-prefix   # where that prefix is
```

`configure-wasm.sh` runs it automatically the first time (several minutes) and passes the prefix to CMake via `CMAKE_FIND_ROOT_PATH` — the required knob, since the Emscripten toolchain re-roots every `find_package` at its sysroot, which makes `CMAKE_PREFIX_PATH` and `HINTS` alone ineffective. Pass `--deps-prefix` to reuse a prefix you already have.

Both libraries are built static, `-Oz`, against Emscripten's own zlib port, with everything that assumes an OS this target does not have switched off: HDF5 without threadsafe/MPI/plugins and without the ROS3, direct, mirror and subfiling VFDs; netCDF without DAP, DAP4, byterange, NCZarr, S3, libxml2 (it falls back to its bundled `ezxml`), the `dlopen` plugin loader and mmap. Two upstream-neutral fix-ups are applied and documented in the script: a one-hunk patch guarding HDF5's `feclearexcept(FE_INVALID)` (wasm defines no floating-point exception flags at all), and a rewrite of the exported CMake link interfaces, which name imported targets (`ZLIB::ZLIB`, `HDF5::HDF5`, `hdf5::hdf5_hl`) that no single `find_package` in a consumer defines.

**cgnslib is linked in too** (v9.22.0), cross-compiled by the same `build/build-wasm-deps.sh` as a third pinned + SHA256-checked source build. It is strictly an *addition*: meshio++ reads and writes CGNS itself over raw HDF5, including polyhedral `NGON_n`/`NFACE_n` sections since v9.21.0, so what the library buys here is **ADF-backed containers**, which are not HDF5 and which it copies into an HDF5 file of the virtual file system for that reader. `--without-cgnslib` drops it and keeps everything else.

**The wasm stack is sized for them.** `CMakeLists.txt` links the wasm target with `-sSTACK_SIZE=4MB`, well above Emscripten's 64 KiB default, because HDF5's and netCDF-4's frames overrun it. That overrun is silent — the stack grows down into the static data segment — and cost a real bug during development: one Exodus write clobbered libc++'s locale facets, after which every ASCII reader in the module trapped. `-sSTACK_OVERFLOW_CHECK=1` is on so a recurrence aborts loudly instead.

## Selective reads, metadata, and codecs

`readMeshSelective(path, { format, pointsOnly, arrays, timeStep })` and `readMetadata(path, format)` mirror the Python API; `readerSupportsOptions(format)` reports whether a format has a native selective path. `arrays: null` reads every data array, `arrays: []` reads none.

```javascript
const mesh = m.readMeshSelective('big.vtu', { arrays: ['u'] });
const meta = m.readMetadata('big.vtu');   // meta.fellBackToFullRead

// A multi-step file: 0 (default) is the first step, negative counts from the end.
const last = m.readMeshSelective('run.exo', { format: 'exodus', timeStep: -1 });
m.readMetadata('run.exo', 'exodus').timeValues;  // [0, 0.5, 1] -- always present
```

**Memory mapping is unavailable** here — the Emscripten virtual filesystem has nothing to map, so `FileSource` always uses buffered reads. The option is accepted and ignored.

**zstd and lz4 are in the full artifact only.** The lean pair keeps zlib (`-sUSE_ZLIB=1`) as its one block codec, unchanged and still the default, so every file a WASM build wrote before still round-trips; `codec: 'zstd'` or `'lz4'` with `encoding: 'binary'` there throws naming the codec (the codec applies to binary blocks only, and a VTK XML write is ASCII unless `encoding` says otherwise). The [full pair](#lean-and-full-builds) links both (zstd 1.5.7 and lz4 1.10.0, cross-compiled by `build/build-wasm-deps.sh --full`), and `hasZstd()`/`hasLz4()` say which artifact you have. A zstd-compressed VTK XML file is a meshio++ extension (VTK has no zstd compressor), so vtk.js and ParaView do not read it; meshio++'s native, Python and full WASM readers do. lz4 is VTK's own `vtkLZ4DataCompressor`.

## Software rendering (v16.34.0)

`render` draws a mesh with a deterministic software rasterizer: **no WebGL**, so it works in a Node script or a server-side preview where the [browser viewer](/viewer) cannot. See [terminal rendering](/tui) for what is drawn and every option; the options are one object with camelCase names (`colorBy`, `scaleBar`, `isoLevels`, ...), and an unknown key is an error listing the ones that exist.

```js
const frame = m.render(mesh, { width: 800, height: 600, supersample: 2, colorBy: 'temperature', colorbar: true, clip: [2, 98] });
const image = new ImageData(frame.rgba, frame.width, frame.height);   // rgba is a Uint8ClampedArray
frame.cellIds;   // Float64Array: the input cell at each pixel, -1 for none
frame.range;     // [vmin, vmax], or null when no field is mapped; frame.notes holds the ticks and keys

console.log(m.renderText(mesh, { colorBy: 'temperature' }, { cols: 80, rows: 24, encoding: 'braille' }));
const png = m.renderPng(mesh, { width: 800, height: 600 });           // Uint8Array
```

**Cut-aways (v16.36.0).** `cutaway: [px, py, pz, nx, ny, nz]` (a point and the normal of the side kept), or an array of up to two such arrays, with `cutawayTint`, clips the geometry away, caps the cut through a volume or a closed surface, and tints the back faces of an open one now in view: `m.render(mesh, { view: '-x', cutaway: [0.5, 0, 0, 1, 0, 0] })`.

**Streamlines (v16.37.0).** `streamlines: 'velocity'` follows a vector point array over the mesh's cells, with `streamSeeds` (default 40), `streamLength` (model diagonals each way, default 0.5) and `streamColor`: `m.render(mesh, { streamlines: 'velocity', streamSeeds: 60 })`. The point array is a flat typed array of three numbers per point. An unknown array or a seed count outside 1 to 10000 throws, naming it.

Colours are `0xRRGGBBAA` numbers or `[r, g, b, a?]`. `renderText` takes the cell encodings only (`halfblock`, `quadrant`, `sextant`, `braille`, `ascii`): the Kitty, iTerm2 and Sixel protocols and the interactive terminal loop are CLI features and are not exported, so nothing is added to the bundle but the rasterizer itself.

## v9.1.0 additions

- `readMeshSelective(path, { lenient: true })` — see [`doc/selective_read.md`](selective_read.md).
- `readMeshSelective(path, { piece: k })` — keep one piece of a partitioned file (VTKHDF partitions or composite blocks, or a [CGNS](/formats/cgns) file's bases, of which the default is the first): `0` is the first, negative counts from the end, `null` (the default) merges every piece into one mesh with one `cell` region per piece; out of range throws naming the piece count. See [`doc/selective_read.md`](selective_read.md#picking-a-piece).
- `readMeshSelective(path, { dropGhosts: true })` — remove the ghost cells (halo) of a partitioned `.pvtu`, `.pvtp` or `.pvd`: every cell with a `vtkGhostType` bit set, and the points only they used. `false` (the default) keeps them; every other reader ignores it. See [`doc/selective_read.md`](selective_read.md#dropping-ghost-cells).
- XDMF series: `w.flush()`, `w.writeDataArrays(time, pointData, cellData, components)`, and `createXdmfTimeSeriesWriter(path, { mode: 'append', autoFlush: true })`. With `flush()` the `.xdmf` appears in MEMFS before `finalize()`, so a partially-written series can be copied out.

## Sequences (transient / multi-file datasets)

A set of MEMFS files — or the steps inside one multi-step file — treated as one ordered dataset, the same surface `convert` and `runPipeline` already work on. See [sequences](sequences.md) for the ordering rule, the time-value precedence and the streaming guarantee.

```js
// Stage the steps in MEMFS, then treat them as one dataset.
for (let i = 0; i < 12; ++i) m.writeMesh(`/seq/out_${i}.vtu`, meshes[i]);

const plan = m.sequenceEntries('/seq/out_*.vtu');
// -> [{path, step, time, timeSource}, ...] in NATURAL-NUMERIC order, so
//    out_9.vtu precedes out_10.vtu (a plain sort gets that backwards).

m.sequenceToTimeseries('/seq/out_*.vtu', '/seq/series.xdmf');   // fan-in  -> 12
const bytes = m.FS.readFile('/seq/series.xdmf');

const paths = m.timeseriesToSequence('/seq/series.xdmf', '/seq/back_{step}.vtu');
// -> ['/seq/back_0000.vtu', ...] fan-out; read them back with Module.FS

// Onto new times (linear blend of the two bracketing steps; at most two live):
m.resampleSequence('/seq/out_*.vtu', '/seq/u_{index}.vtu',
                   { Times: { Start: 0, Stop: 11, Step: 0.5 }, Method: 'linear' });  // -> 23
const half = m.blendSteps(meshes[0], meshes[1], 0.5);   // one blended step

// A whole transient post-processing run: the chain applies to EVERY step.
m.runPipeline({
  Version: 1,
  Input: { Pattern: '/seq/out_*.vtu' },
  Operations: [{ Op: 'Quality' }],
  Output: { Path: '/seq/post_{step}.vtu' },
});
```

`runPipeline` **routes** a transient document (a `Pattern`/`Paths` input, a `{step}`/`{index}` output, or `Mode`/`Parallel`/`Prefetch`/`Workers`) to the sequence driver automatically; a plain single-mesh document takes the unchanged path, so nobody has to know which kind of document they hold.

The pattern language is deliberately just `*` and `?` — **no** `**`, no `[set]`, and the directory component is literal — identical to the core's, so the browser and the CLIs accept exactly the same words.

Three things that fail **by name** rather than doing something surprising: a fan-in to a format that cannot hold a series (only XDMF can), a fan-out without a `{step}`/`{index}` token, and a multi-step input aimed at a single-step output. None of them silently keeps step 0.

**`Parallel` is accepted and ignored with a warning** in the report: it is a Python-driver feature (a thread pool), which this build does not run. The steps run in order, which is what the streaming guarantee needs anyway.

### Reading a sequence step by step

`openSequence(source, options)` is `sequenceEntries`' **stateful** counterpart: it plans the sequence once (no heavy data read, same `source`/`options`), then lets you read one step's mesh at a time — at most one mesh alive, whatever the step count, the same streaming guarantee `sequenceToTimeseries`/`timeseriesToSequence` give you without a JS-side loop managing state of your own:

```js
const seq = m.openSequence('/seq/out_*.vtu');
seq.count;                    // 12
seq.entry(3);                 // {path, step, time, timeSource} -- entry(i) === entries()[i]
seq.read(3);                  // the full Mesh at entry 3
seq.read(3, { pointsOnly: true, arrays: ['temperature'], lenient: true });   // as readMeshSelective
seq.close();                  // release the handle; safe to call twice / from a `finally`
```

`read`'s options are `readMeshSelective`'s (`pointsOnly`/`arrays`/`lenient`); the entry's own step index is always used, so there is no separate `timeStep` option. Every method after `close()` throws a catchable `Error` naming the handle, not a use-after-free. `sequenceEntries` (a single call, the whole plan at once) is still the right choice when you want every entry's metadata up front without reading any mesh at all — `openSequence` is for when you also intend to read some or all of the meshes, one at a time.

## Parametric generators

`rectangle(dims, size, origin, cellType, split, order, maxCells, complete)`, `box(dims, size, origin, cellType, order, maxCells, complete)`, `disk(radius, n, center, cellType, order, maxCells, complete)`, `uvSphere(radius, nu, nv, center, cellType, order, maxCells, complete)`, `icosaSphere(radius, subdivisions, center, order, maxCells, complete)`, `cylinder(radius, height, nxy, nz, center, cellType, order, maxCells, complete)`, the planar domains `referenceTriangle(n, size, origin, order, maxCells, complete)`, `ngon(sides, radius, rings, center, order, maxCells, complete)`, `annulus(innerRadius, outerRadius, ntheta, nr, angle, center, cellType, order, maxCells, complete)`, `lshape(n, size, center, cellType, order, maxCells, complete)`, `plateWithHole(radius, size, nt, nr, center, cellType, order, maxCells, complete)` and `honeycomb(dims, edge, origin, maxCells)`, the curves and point clouds `line(n, start, end, order, maxCells, complete)`, `circle(radius, n, center, …)`, `helix(radius, pitch, turns, n, center, …)`, `spherePoints(n, radius, center, maxCells)` and `boxPoints(n, size, origin, seed, maxCells)`, the surfaces `tetraSphere(radius, subdivisions, center, …)`, `octaSphere(…)`, `cubeSphere(radius, n, center, cellType, …)`, `geoSphere(radius, n, center, …)`, `torus(majorRadius, minorRadius, nu, nv, center, cellType, …)`, `moebius(radius, width, nu, nv, numTwists, center, cellType, …)`, `tube(radius, height, ntheta, nz, center, cellType, …)`, `cone(…)`, `capsule(radius, height, ntheta, nz, ncap, center, cellType, …)`, `boxSurface(dims, size, origin, cellType, …)` and `platonic(name, radius, center, maxCells)`, the solids `ball(radius, n, center, cellType, …)`, `sphericalShell(innerRadius, outerRadius, n, nr, ratio, center, …)`, `pipe(innerRadius, outerRadius, height, ntheta, nr, nz, ratio, center, …)`, `fichera(n, size, center, cellType, …)` and `solidTorus(majorRadius, minorRadius, n, nu, center, …)` (each `…` ending in `order, maxCells, complete`), and `referenceCells(types, pairs)` build a mesh from parameters and, like `grid`, take no input mesh. Every argument is optional (`null` takes the default), `order` goes to 10 (3 and up the `VTK_LAGRANGE_*` family), `complete` asks for the full-Lagrange types at order 2, a bad request throws a catchable `Error` naming the shape, and the meshes carry their named side regions. The `Generate` pipeline step is described in [pipeline](pipeline.md#generate). See [`doc/primitives.md`](primitives.md).

## Regular grids and signed distance (v9.24.0, `computeSdf` v9.25.0)

`grid(dims, origin, spacing)`, `voxelize(mesh, resolution, ..., watertightCheck, plane)` (`plane` `'auto'`, `'xy'`, `'xz'` or `'yz'` for 2-D pixels, a zero third `resolution` entry), `surfaceWatertightCheck(mesh)`, `sampleDistance(surface, points)` and `distanceToSurface(query, surface)`. `grid` is the only binding in the package that takes no input mesh — it creates one. `sampleDistance` takes a **flat** `[x0,y0,z0, x1,y1,z1, …]` array and returns a `Float64Array`.

`computeSdf(surface, structure, resolution, ...)` does both halves in one call, returning `{ mesh, dims, origin, spacing, maxDepth, numBanded, quality }`. `structure: 'octree'` refines only near the surface, and sizes itself from `rootResolution`/`maxDepth` — passing `resolution` or `cellSize` with it is an error, since its finest cell is already determined. Its output is 1-irregular (it has hanging nodes).

`{ Op: 'Voxelize' }` and `{ Op: 'ComputeSdf' }` also work as pipeline / `convertSurfaceOps` steps, and are the only steps that *replace* their input's geometry rather than transforming it.

The generated grid carries an `sdf:*` numeric `field_data` header describing itself. No file format persists arbitrary `field_data`, so write it as [`.vti`](formats/vti.md), whose `Origin`/`Spacing`/`WholeExtent` attributes are the same information.

See [`doc/voxelize.md`](voxelize.md) and [`doc/sdf.md`](sdf.md).
`octree(mesh, rootCells, minLevel, maxLevel, bounds, ..., transition, snap, surfaceLevel, curvatureThreshold, featureAngle, sizeArray, plane)` builds an octree (quadtree for a planar `line` skin) around a mesh, fine only where the skin is, and returns `{mesh, dimension, numLeaves, numHanging, finestLevel, origin, rootSize}`; `{ op: 'octree' }` also works as a pipeline step. See [`doc/octree.md`](octree.md).

`octreeMesh(mesh [, options])` meshes the inside of a skin on a balanced octree ([octree mesh](octree_mesh.md)): conforming graded tetrahedra fitted to the skin (`output: 'tet'`, the default), castellated hexahedral leaves with surrogate-boundary tags (`'castellated'`) or all-hexahedra (`'hex'`). It is a separate operation from `octree`. `options` is `{output, minSize, maxSize, maxLevel, bounds, padding, paddingRelative, curvatureAngle, featureAngle, cornerAngle, featureSize, gapCells, gapOutside, sizeArray, surfaceRegion, gradingLayers, skinGrading, surfaceSize, windingThreshold, windingBeta, conformity, alphaLong, alphaShort, preserveFeatures, fitIterations, dihedralFloorGuard, fill, keepOutside, attachDistance, attachQuality, pillow, hexGrading, untangleIterations, maxCells, maxTets, volumeFix, zeroVolumeFactor, capFlatness, crossingMargin, crossingGap}`, the camelCase names of the Python options, every key optional with the defaults of `OctreeMeshOptions` (an unknown key is an error); `skinGrading` is `'graded'` or `'uniform'`, `conformity` `'stuffing'` or `'cleaving'`, `fill` `'inside'`, `'all'` or `'cover'` and `bounds` six numbers. The result carries `mesh` and the [report](octree_mesh.md#report) in camelCase: `output`, `origin`, `rootSize`, `rootCells`, `maxLevel`, `finestLevel`, `surfaceLevel`, `minSize`, `maxSize`, `numLeaves`, `leavesPerLevel`, `numPoints`, `numCells`, `numHexahedra`, `numTetrahedra`, `numInside`, `numBoundaryCells`, `numSurrogateFaces`, `numHanging`, `numCutPoints`, `numWarped`, `numWarpRefused`, `minDihedral`, `maxDihedral`, `minScaledJacobian`, `numInverted`, `hausdorffToSkin`, `numBoundaryEdgesOpen`, `numNonManifoldBoundaryEdges`, `numCorners`, `numCornersSnapped`, `numFeatureChains`, `numFeatureChainsMissed`, `numFeatureMoves`, `numOptimizedMoves`, `numFlips`, `guaranteeApplies`, `numWindingRechecks`, `numWindingSkipped`, `numGapsFilled`, `numGapsSkipped`, `timings` (an array of `[stage, seconds]` pairs) and `warnings` (an array of strings); the `quality` histograms of the Python report are not carried. `{ op: 'octreeMesh' }` also works as a pipeline step, the core `OctreeMesh` step, with the same option keys.

## Subdivision, units, CRS, booleans and the surface query

`subdivideSurface(mesh, {scheme, levels, creaseAngle, ...})`, `setFieldUnit`, `fieldUnit`, `convertUnits(mesh, {system, strict})`, `meshCrs`, `setMeshCrs`, `convertCoordinates(mesh, {system: "crs", targetCrs})`, `meshBoolean(a, b, {op, backend})`, `hasBooleanProvider()` (false in the default artifact, which links no boolean provider), `graphPartitionerNames()`, `undoGreenFine(fine)`, and `createSurfaceQuery(mesh, region)` returning `{numTriangles, castRays, closestPoints, free}`. `refine` takes `{undoGreenFirst, closure: "mixed_green"}`, `partition` a trailing `connectedParts`, `convertCells` trailing `order` and `full`. The default artifact links neither PROJ nor Manifold, so `convertCoordinates` with `targetCrs` and `meshBoolean` throw naming the missing provider. See [smooth subdivision](/subdivide_surface), [units and CRS](/units), [surface booleans](/mesh_boolean) and [the surface query](/ray_queries#surface-query).

## Math on meshes

The operations of [metric from an error](/error_metric), [vortex criteria](/vortex_criteria), [vector field topology](/vector_field_topology), [exterior calculus](/dec_operators), [mortar interfaces](/mortar_interface) and [modal decomposition](/modal_decomposition); each page has the options, the report and the arrays written. `estimate_error` takes the method `spr` ([patch recovery](/error#patch-recovery-spr)).

Options are an object with the camel-case names of the pages, and each returns the report's fields beside its result.

| Function | Returns |
| --- | --- |
| `errorMetric(mesh, { array, targetVertices })` | `{ mesh, ... }` |
| `vortexCriteria(mesh, { velocity })` | `{ mesh, ... }` |
| `vectorFieldTopology(mesh, { array })` | `{ mesh, ... }` |
| `helmholtzHodge(mesh, { array })` | `{ mesh, ... }` |
| `sequencePod(meshes, { field })` | `{ mesh, ... }` |
| `sequenceDmd(meshes, { field })` | `{ mesh, ... }` |
| `mortarInterface(slave, master, { ... })` | `{ p, d, m, quadrature, ... }` |
| `decOperators(mesh, { star, positive })` | `{ dim, edges, faces, d0, d1, d2, star0, ..., star3, numClamped, numDegenerate }` |

The sequence functions take an array of meshes in memory, with `times` in the options. Matrices are `{ rows, cols, indptr, indices, values }`, 0-based.

## Curved cells, sweeps and clean-up

The operations of [curved cells](/untangle_curved), [sweeps along a rail and lofts](/sweep_path), [swept hexahedra](/sweep_hex), [quad clean-up](/clean_quads) and [pillowing](/pillow_hex); each page has the options, the report and the arrays written.

Options are an object with the camel-case names of the pages, and each returns `{ mesh, ... }` with the report's fields and `warnings`.

| Function | |
| --- | --- |
| `checkCurvedJacobian(mesh, { attach, tighten, maxParts })` | Prove that curved cells are valid everywhere |
| `untangleCurved(mesh, { fixBoundary, frozen, moveCorners, target, maxIterations, rings })` | Untangle curved cells until they are proved valid |
| `sweepPath(mesh, rail, { smoothRail, subdivisions, scaleStart, scaleEnd, twist, closed, capEnds, up, inPlace, allowFolded, recordLayers, maxCells })` | Sweep a surface or a curve along a curved rail |
| `loft(sections, { subdivisionsPerSpan, interpolation, closed, capEnds, allowFolded, recordLayers, maxCells })` | Join matching sections into a volume |
| `sweepHex(mesh, { source, target, wall, copyTarget, untangle, recordLayers, maxCells })` | Fill a sweepable solid with hexahedra and wedges |
| `cleanQuads(mesh, { doublets, flatCorners, valence, featureAngle, flatCornerAngle, minQuality, maxIterations })` | Mend the connectivity of a quad surface |
| `pillowHex(mesh, { region, thickness, iterations, rings, holdInterfaces, recordLayer })` | Insert a sheet of hexahedra under a skin |

A rail is a mesh of lines or an array of `[x, y, z]` points, `sections` an array of meshes, and `frozen` a list of 0-based point ids.

## 3D Tiles

`tile(mesh, { maxTriangles, maxDepth, featureAngle, scale, upAxis, fields, normals, arrays, compression })` makes an [OGC 3D Tiles](/tile) pyramid of a surface, or of a volume's skin. There is no directory to write to, so it returns the files: `{ files: [{ path, bytes }], numTiles, numLeaves, numLevels, numTriangles, numTileTriangles, numRootTriangles, numOversized, numBytes, rootError, warnings }`, `tileset.json` first and every `bytes` a `Uint8Array`. The viewer streams such a set without WebAssembly.

## Reconstruction, deformation and UV methods

[As-rigid-as-possible deformation](/deform_arap), [cage deformation](/deform_cage), the screened Poisson and ball-pivoting methods of [surface reconstruction](/reconstruct_surface) and the `slim` and `skyline` options of [UV parameterization](/parameterize); each page has the options and the report.

| Function | |
| --- | --- |
| `deformArap(mesh, { handlePoints, handlePositions, handleArray, fixedRegion, fixedPoints, maxIterations, tolerance, spokesAndRims })` | Move some points and let the rest follow rigidly |
| `deformCage(mesh, cage, cageDeformed, { coordinates })` | Carry a mesh along from a cage to its deformed twin |
| `reconstructSurface(cloud, { method, depth, pointWeight, samplesPerNode, radii, … })` | `method` is `"tangent_plane"`, `"screened_poisson"` or `"ball_pivoting"` |
| `parameterize(mesh, { method, slimIterations, packMethod, … })` | `method` is `"lscm"` or `"slim"`, `packMethod` `"shelf"` or `"skyline"` |

Point ids are 0-based and `handlePositions` is flat, three numbers a point. Each returns `{ mesh, ... }` with the report's fields.

## Embedded MCP server

```js
const server = mio.createMcpServer({ root: '/work', name: 'my-app' });
server.addTool('selection', 'The ids the user has selected.', null, () => ({ ids: selected }));
const reply = server.handle(message);   // text or a parsed message in; JSON text, or null, out
server.free();
```

Its tools read and write MEMFS paths, so put a file there with `mio.FS.writeFile` first. A tool of your own is a synchronous function: it gets the arguments as an object and returns anything `JSON.stringify` takes.

See [embedding the server](mcp.md#embedding-the-server) for the tools it offers, the sandbox and the rules for a tool of your own.
