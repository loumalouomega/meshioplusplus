# Repository guidance

meshio++ (`meshioplusplus`) reads, writes, and operates on scientific meshes. Python exposes a unified `Mesh`; the C++20 core (`meshioplusplus._core`, pybind11) builds with scikit-build-core and CMake. Many formats have Python reference implementations and C++ acceleration.

## Keeping this guide lean

Keep this file focused on working rules, commands, and architectural constraints. Put feature behavior and format caveats in the relevant `doc/` page, release history in `CHANGELOG.md`, and local setup details outside shared guidance. Link to those sources instead of repeating their contents. Update this guide when a change affects how contributors should work; do not append an entry for every feature or release.

## Change checklist

- Update `README.md` and relevant `doc/` pages with user-facing changes. Format changes belong in [doc/formats.md](doc/formats.md) and their `doc/formats/<format>.md` page. Registry or binding changes also require the affected [WASM](doc/wasm.md), [C](doc/c_api.md), [Fortran](doc/fortran.md), [Julia](doc/julia.md), [R](doc/r.md), [Octave / MATLAB](doc/octave.md), and [Rust](doc/rust.md) docs.
- Keep the MCP server in sync with the Python public API: update both `src/python/meshioplusplus/mcp/_tools.py` and `_server.py`, `tests/python/test_mcp.py`, and [doc/mcp.md](doc/mcp.md) in the same change. This includes signatures, defaults, report fields, and format capabilities. The `test_every_operation_has_a_tool` parity guard checks `__all__` against tool `wraps`; use `_NOT_TOOLS` exemptions only for APIs that cannot be expressed through file paths, such as in-memory interop and interactive viewing.
- Regenerate the Python API dump with `python tools/gen_api_dump.py` when a public Python name, parameter or default changes ([static analysis](doc/static_analysis.md#python-api-dump)). Removing or renaming public API, or changing a default, also needs a `**Breaking:**` line in `CHANGELOG.md`; the `lint` job checks it.
- CI installs Python packages from hash-locked files: a workflow that needs a new one adds it to a `requirements/*.in` set and runs `python tools/lock_requirements.py`, as does a change to `pyproject.toml`'s dependencies ([locked CI requirements](doc/static_analysis.md#locked-ci-requirements)).
- When implementing a gap in [doc/roadmap.md](doc/roadmap.md), remove the completed item or narrow it to the remaining work. Add the closed number to `tools/roadmap_retired.txt`; `python tools/check_roadmap.py` (the `lint` job) checks the file's rules ([roadmap lint](doc/static_analysis.md#roadmap-lint)).
- Demonstrate new user-facing capabilities in `example/python/*.ipynb` with graphical output: PyVista off-screen rendering embedded through matplotlib, with a matplotlib fallback when GL is unavailable. Follow `03_mesh_operations.ipynb`; re-execute and commit outputs. Mirror notable additions in the C++ notebooks where practical.
- Keep prose in `doc/**/*.md` on one line per paragraph or list item; do not hard-wrap it. Code fences are exempt. Add new pages to the appropriate sidebar group in `doc/.vitepress/config.mts`.
- Before implementing a common operation or writing a helper, check whether it already exists: [common utilities](doc/common_utilities.md) lists the shared ones by role (number and stream I/O, array and region plumbing, topology tables, geometry and search, the private utility classes such as `MathUtils`, `GeometryUtils` and `BoundingBoxUtils`, `always_inline.hpp`, the bindings' `capi_*`, `core_def_*`, `cli_opt_*`, `mio_r_*` and `mio_o_*` helpers, and the Python `_helpers.py`, `_fallback.py`, `_shims.py`, `_cli/_common.py`, `_forward` and `_run_op`), and [shared geometry and FEM kernels](doc/geometry_kernels.md) the per-cell formulas. Grep for the loop you are about to write and run `tools/dup_report.py` on the change ([static analysis](doc/static_analysis.md#local-duplication-report)). Reuse what exists; when it nearly fits, extend that utility (a new overload, member or option beside the old one, with its test); when nothing fits and a second place needs the code, add a new shared utility (core-private under `src/cpp/src/detail/` first, a Kratos-style static-member class for a family of helpers) rather than copying a body into another file's anonymous namespace. Record a new or extended utility in [common utilities](doc/common_utilities.md) in the same change.
- Run relevant tests and lint checks before opening or updating a PR. Do not wait for CI to catch formatting errors.
- The coverage job (pull requests, `master` and release tags alike) skips the slow C++ suites (`FitCad*`, `OctreeMesh*`, `MeshCad*`, `PatchNetwork`, `HexDualSchemes`; see `.github/workflows/ci.yml`). A change to the code they cover adds or extends the small version of its test in `tests/cpp/test_quick_*.cpp` (suite names start with `Quick`, skins of a few hundred triangles, seconds optimized and a minute or two instrumented), sharing fixtures with the full test through a `tests/cpp/*_fixtures.hpp` header rather than copying them.
- A PR description covers the whole branch, never just the first or last commit. Before writing or updating it, read `git log --oneline <base>..HEAD` and `git diff --stat <base>..HEAD`, group every change by theme (behaviour changes, benchmarks and tooling, decisions and docs), state what was and was not verified locally, and update the description whenever later commits are pushed.

## Commands

Run from the repository root unless specified otherwise.

| Task | Command / notes |
| --- | --- |
| Development environment | `uv venv --python 3.12 .venv` if needed; install build requirements from `pyproject.toml` before using `--no-build-isolation` |
| Editable native build | `CMAKE_ARGS="-DMESHIOPLUSPLUS_WITH_HDF5=ON -DMESHIOPLUSPLUS_WITH_NETCDF=ON -DMESHIOPLUSPLUS_WITH_ZLIB=ON" uv pip install --python .venv --no-build-isolation -e .`; OpenCASCADE (on by default) is linked when found, e.g. `OpenCASCADE_ROOT=<prefix>` |
| OpenCASCADE | `build/build-occt.sh <prefix>` builds the pinned static kernel the CLI binaries link (`--shared` builds the libraries the `meshioplusplus-occt` wheel ships) (`build/occt-recipe.sh` holds the pin, shared with the WASM full build; `MIO_OCCT_PIN=7.9` builds the second CI pin); see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) |
| fit_cad goldens | `tests/cpp/test_fit_cad_goldens.cpp` and `tests/python/test_fit_cad_goldens.py` (`MESHIOPLUSPLUS_FIT_CAD_GOLDENS=1`) pin `fit_cad`'s output per OpenCASCADE version; a change meant to move it re-records with `MESHIOPLUSPLUS_RECORD_GOLDENS=1` and says why |
| Standard editable install | `pip install -e ".[all]"` in a virtual environment |
| Python tests | `.venv/bin/python -m pytest tests/python/`; scope to affected files while developing |
| Python lint | `isort --check <files>`, `black --check <files>`, `flake8 <files>`; full hooks: `pre-commit run -a` |
| Standalone C++ tests | `build/configure.sh --tests --build`, then `ctest --test-dir <configured-tree> --output-on-failure` |
| Sanitizers / fuzzing | `CC=clang CXX=clang++ build/configure.sh --sanitize address,undefined --tests` (or `--fuzzers`); run `ctest` serially; see [doc/fuzzing.md](doc/fuzzing.md) |
| Operation determinism | `CMAKE_BUILD_PARALLEL_LEVEL=4 tools/bench_ops.sh before.csv "SEQ OPENMP TBB" "1 4 8" -- --hash --tier S --tier M --runs 1`, then the same with `BASELINE=before.csv` after a change: digests must agree across backends, thread counts and the baseline; see [benchmarks](doc/benchmarks.md#determinism-check) |
| SonarCloud | `.github/workflows/sonarcloud.yml` on `master` pushes, after `ci.yml` on `master` (coverage from its `coverage-reports` artifact) and on demand, build-free (`sonar-project.properties`, needs the `SONAR_TOKEN` secret); its duplication ranking orders roadmap §2's cleaning items. Close a false positive with `NOSONAR(<rule>): <reason>` on the reported line, or once per rule in `sonar.issue.ignore.multicriteria`, preferring a behaviour-identical code change; see [static analysis](doc/static_analysis.md#false-positives) |
| Instruction-count gate | `python3 tools/bench_instructions.py --check benchmark/instructions_S.csv` (needs valgrind ≥ 3.22); CI fails a tier S row more than 1% above the baseline. A change that moves counts on purpose re-records it (`--record benchmark/instructions_S.csv`, same toolchain as CI's `ubuntu-24.04`) and says why; see [benchmarks](doc/benchmarks.md#instruction-count-gate) |
| Allocation gate | `python3 tools/bench_allocs.py --check benchmark/allocs_S.csv`; CI fails a tier S row whose heap allocation calls rise more than `max(32, 2%)` or peak live bytes more than `max(16 KiB, 3%)`. A change that moves them on purpose re-records it (`--record benchmark/allocs_S.csv`, same toolchain as CI's `ubuntu-24.04`) and says why; see [benchmarks](doc/benchmarks.md#allocation-gate) |
| Native MCP tools | `python tools/gen_mcp_tools.py` after a change to an MCP tool's signature or description or to `tools/pipeline_steps.json`: writes `src/cpp/src/detail/mcp_tools_table.hpp`, the tools of the [embedded server](doc/mcp.md#embedding-the-server). A new MCP tool gets an entry in `tools/mcp_native_tools.json`, under `tools` or, with a reason, `exempt` (`tests/python/test_mcp_native.py`) |
| Format conformance | `python tools/gen_conformance_table.py` regenerates `doc/conformance.md` and the formats-table column; `--observe <fmt>` prints a declaration to review |
| Native CLI | `build/configure.sh --cli --build` |
| C / Fortran libraries | `build/configure.sh --c-api` or `--fortran`, then build and install the configured tree |
| Installable C++ API | `build/configure.sh --install-cpp --cpp-backends MESHIO,NATIVE`; see [doc/cpp_api.md](doc/cpp_api.md) |
| Octave / MATLAB | With the C API installed: `tar -C bindings/octave -czf mio.tgz meshioplusplus` and `octave --eval "pkg install mio.tgz"`, or `addpath bindings/octave/meshioplusplus/inst; mio_build`; then `octave --eval "exit(run_tests() > 0)"` in `bindings/octave/meshioplusplus/tests`. Use only the MATLAB-compatible language subset and the MEX API; see [doc/octave.md](doc/octave.md) |
| Rust | With the C API installed into `<prefix>`: `MESHIOPLUSPLUS_DIR=<prefix> LD_LIBRARY_PATH=<prefix>/lib cargo test --manifest-path bindings/rust/Cargo.toml` (and `--features ndarray`); see [doc/rust.md](doc/rust.md) |
| WASM | `build/configure-wasm.sh --build`; requires Emscripten; see [doc/wasm.md](doc/wasm.md) |
| C++20 module | `python tools/gen_cpp_module.py` after adding, removing or renaming a public C++ name or header (writes `meshioplusplus_all.hpp` and `src/cpp/modules/meshioplusplus.cppm`; then amalgamate); `--check` in CI; see [C++ API](doc/cpp_api.md#import-meshioplusplus) |
| Package managers | `python tools/gen_registry_manifests.py --out <dir> --assets <release files>` writes the registries' files from `conanfile.py`, `packages/` and `pyproject.toml`; `nix flake check` builds the flake; see [packaging](doc/packaging.md) |
| Single header | `tools/amalgamate.sh` to regenerate; `--check` to check freshness; `--smoke` to regenerate and compile |
| C++ includes | `tools/include-cleanup.sh --check` with HDF5/netCDF installed; unused includes fail, missing-include suggestions are advisory |
| C++ clang-tidy | `tools/tidy-diff.sh --base origin/master`: every check of `.clang-tidy` on the changed lines (CI's `tidy-diff` job); fix or `// NOLINT(<check>): <reason>`; baselines for the existing debt live in `tools/tidy/` (`tools/tidy_baseline.py`); see [static analysis](doc/static_analysis.md#clang-tidy) |
| C++ performance audit | `tools/performance-tidy.sh --jobs 4`; advisory `performance-*` findings, fatal parsing/tool failures; see [benchmarks](doc/benchmarks.md#clang-tidy-performance-audit) for coverage and ABI review |
| Paper | `make -C paper`, then `make -C paper check`; numbers and tables are generated (`tools/gen_paper_numbers.py`), never typed; see [paper/README.md](paper/README.md) |
| Docs (VitePress) | In `doc/`: `npm install`, then `npm run docs:build` (or `npm run docs:dev`) |
| Doxygen reference | In `doc/`: `doxygen Doxyfile`; after the VitePress build, copy `doxygen-build/html` to `.vitepress/dist/api` |
| Python notebook outputs | `PYVISTA_OFF_SCREEN=true jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.store_widget_state=False example/python/*.ipynb` (a stored widget state is 1.4 MB of JavaScript) |

`build/configure.bat` is the Windows counterpart. Configure scripts support `--backend` and `--mesh-backend`; non-MESHIO mesh backends disable Python. Quote multi-entry `--cpp-backends` lists on Windows. Optional native libraries are feature-gated; check the configured capabilities rather than assuming they are available.

## Architecture and implementation rules

### Source map

| Area | Location / reference |
| --- | --- |
| Python mesh model and dispatch | `src/python/meshioplusplus/_mesh.py`, `_helpers.py`, `__init__.py` |
| Native interfaces and implementations | `src/cpp/include/meshioplusplus/`, `src/cpp/src/` |
| Python conversion and bindings | `bindings/python/np_conversions.hpp`, `_core.cpp` (the module) and its `_core_*.cpp` units, sharing `_core_internal.hpp` |
| Shared native format registry | `src/cpp/src/registry.cpp`; consumed by the native CLI, C API, and WASM |
| Language bindings | `bindings/{c,fortran,julia,r,octave,rust,wasm}/`; the Octave/MATLAB binding ports the R binding entry point for entry point (`tests/python/test_octave_binding_parity.py`), and `tests/python/test_binding_parity.py` guards C-header coverage across Julia, R, and Rust |
| CLIs | `src/python/meshioplusplus/_cli/`, `src/cpp/cli/` |
| Browser viewer / npm library | `src/viewer/` / `src/wasm/`; separate packages and dependencies |
| Desktop GUI | `packages/python/meshioplusplus-gui/` (PySide6 + VTK + IPython; pure Python over the public API, its `session` layer imports no Qt or VTK); see [doc/gui.md](doc/gui.md) |
| Tests | `tests/python/`, `tests/cpp/`; per-format round trips use `tests/python/helpers.py` |
| CI | `.github/workflows/`; consult the affected workflow for its dependency/backend matrix |

See [architecture](doc/architecture.md), [mesh data model](doc/mesh_data_model.md), and [mesh backends](doc/cpp_backends.md) for details.

### C++ core

- Use the uniform mesh API (`mesh_api.hpp`) in formats, operations, shared helpers, and flat bindings. Use `AssignPoints`, `AddCellBlock`, data accessors, and `CellView` methods rather than backend members. Code must work with MESHIO, NATIVE, and KRATOS; KRATOS meshes are not copy-constructible, so clone through the uniform API. Hoist mesh/data lookups out of hot loops.
- `bindings/python/np_conversions.hpp` is the backend-specific exception: Python requires MESHIO. Rectangular arrays use capsule-backed, writable NumPy storage on reads and views on writes. Do not mutate caller-owned buffers. Copy regions before canonicalizing; carry format-specific metadata through explicit side channels when the common conversion cannot represent it.
- Support ragged polygons/polyhedra through `Row`/`Face` accessors and the shared [polyhedron kernel](doc/polyhedra.md). Python ragged conversions copy and require `allow_ragged` opt-in. A polygon can have rectangular storage: use its cell type, not just `IsRagged()`, to decide support.
- Reuse `detail/region_remap.*` for [regions](doc/regions.md). Select the correct map shape (`Direct`, `FirstChild`, or `Global`); retain empty named groups and warn when dropping regions. Region cell indices are global block-major; compatibility `cell_sets` entries are local to each block. Property sets are keyed by ID, not cell index; preserve them according to the operation's documented contract.
- Preserve buffer ownership when cloning arrays, including rank-0 scalars: an empty shape with a buffer is one element; a default absent array is zero elements. Use owned copies where results outlive inputs.
- Do not add file-local vector or element helpers: use `detail/geometry.hpp`'s `vec3_*`, `triple_product` and `det3`, the private Kratos-style utility classes (`MathUtils`, `GeometryUtils`, `BoundingBoxUtils`: static members, each with its `tests/cpp/test_*_utils.cpp`), and the private `src/cpp/src/detail/fem_kernels.hpp` (tet volume, scaled-Jacobian corner factors, corner tables) and `cell_centroids.hpp`; extend them when a formula is missing. A shared kernel keeps the exact arithmetic of the copies it replaces, proven by the determinism check against a baseline. See [shared geometry and FEM kernels](doc/geometry_kernels.md).
- Data-only operations must leave points, connectivity, and block order bit-identical. Reuse `detail/data_ops.*`, topology tables, subdivision helpers, and shared geometry kernels instead of introducing parallel implementations.
- Use `registry_write_ex` / `WriteOptions` for parameterized native writes. The basic registry writer has fixed defaults. Flat bindings have no Python fallback; test their native paths directly.
- Reach the CAD kernel through the provider registry (`providers.hpp`: `cad_kernel()`), never `#ifdef MESHIOPLUSPLUS_HAS_OCCT` in the core's control flow. OpenCASCADE code lives in `src/cpp/providers/occt/`, compiled into the core in a monolithic build and into the `meshioplusplus-occt` wheel in a split one; the native `fit_cad` helpers it builds on are exposed through `detail/fit_cad_native.hpp`. Exceptions cross between the shared core and an add-on, so the Linux split wheels link `libstdc++.so.6` dynamically (never `-static-libstdc++`, whose exported `STB_GNU_UNIQUE` locale facet IDs collide with system `libstdc++.so.6` loaded by NumPy). See [the plan](doc/python_packages_plan.md).
- Use `parallel_for` for independent hot loops; preserve deterministic ordering and reduction behavior. Default parallel backend selection is `AUTO`; do not assume it means a particular runtime.
- Prefer unordered containers for order-independent lookup. Preserve sorted data-name iteration and deterministic output.
- Follow `.clang-format`: K&R braces, four spaces. Types and methods use `PascalCase`, members `mPascalCase`, reference/pointer parameters `rName`/`pName` (excluding forwarding/move references), and free functions/local variables/files `snake_case`. Keep Python/JS API string names stable. Do not format third-party code.
- Use `meshioplusplus::log::{debug,info,warn,error}` from `log.hpp`; errors remain exceptions. Avoid ad hoc `printf`/`cerr` logging.
- Keep number I/O locale-independent. Floating-point parsing and formatting go through `detail/fast_number.hpp` (`parse_double`, `snprintf_c`), never bare `strtod`/`stod`/`snprintf("%f")`; every stream is built with `detail/classic_stream.hpp` (`auto in = detail::make_classic_ifstream(rPath)`), never `std::ifstream in(...)`, because a global locale otherwise groups integers (`1.234.567`) and misreads `1.5`. `tests/python/test_no_locale_sensitive_number_io.py` fails either mistake.
- Prefix anonymous-namespace helpers uniquely per `.cpp`: amalgamation combines them into one translation unit. Regenerate and commit `src/single_include/meshioplusplus/meshioplusplus.hpp` after any `src/cpp/` change; edit the source, not the generated header.

### ABI and bindings

Follow [doc/abi.md](doc/abi.md) for every installed C++ header change. Layout changes and changes to existing inline/template bodies or default arguments require a bump to `MESHIOPLUSPLUS_ABI_VERSION` in `abi_version.hpp`. Pure additions use a release-specific [ABI review](doc/abi_reviews.md) naming each changed header. Keep `tests/cpp/test_abi_layout.cpp` current; layout tests cannot detect inline-body changes.

C entry points must catch exceptions through the existing guards and return status/errors. Setters copy; getter borrows expire on mutation. Preserve C option-struct layouts and reserved tails. Update Fortran, Julia, R, Octave/MATLAB, Rust, and WASM wrappers with native API changes, including layout checks, exports (especially R's `NAMESPACE` and the matching `inst/+mio/*.m` files), defaults, and reports. See the language-specific docs for indexing and ownership conventions.

### Adding a new format or operation

1. For a format, add the Python reference and registration under `src/python/meshioplusplus/<format>/`, then export it in the package `__init__.py` (`__all__` and the `TYPE_CHECKING` imports) and run `python tools/gen_format_table.py`: format subpackages load on first use through the generated `_format_table.py`, not through the package import. A native implementation is optional. If added, put it in `src/cpp/{include/meshioplusplus,src}/formats/`, bind it in a `bindings/python/_core_formats_*.cpp` unit, register it in `registry.cpp` (one `registry_rows()` row holds its reader, writer, options reader and metadata reader; the extension defaults are their own table), and add the C++/Python fallback shim: a shim that only tries `_core.<fmt>_read` / `<fmt>_write` is `read, write = plain_shims(__name__, ...)` (`_shims.py`; `vtk_xml_shims` for the VTK XML family), keeping its `register_format` call in the package. In a hand-written shim, ask `core_declined(exc, "<fmt>", "read"|"write", filename)` from `_fallback.py` inside `except Exception as exc:` and re-raise when it returns `False`; never write a bare `except Exception: pass` (`tests/python/test_no_broad_core_swallow.py` fails it). Set `MESHIOPLUSPLUS_STRICT_CORE=1` to make every fallback an error and prove the core handles a file. An operation's shim asks `core_op_declined(exc, "<op>")` instead (bad arguments propagate; a native kernel declines an input its twin handles by throwing `Unsupported`), and an import-only guard catches `ImportError` alone; the same test fails either mistake.
2. For a native operation, use `operations/` and expose it through Python, C, Fortran, Julia, R, Octave/MATLAB, Rust, WASM, and both CLIs as appropriate. Add pipeline support where the operation fits the pipeline contract: add the step and its keys (with each key's kind and default) to `tools/pipeline_steps.json`, run `python tools/gen_pipeline_table.py`, which writes both engines' step tables, and parse the options in `_pipeline.py` and `pipeline.cpp` with the spec's defaults (`tests/python/test_pipeline_spec.py` checks both). Python-only integrations can remain Python-only.
3. A native reader must return a mesh or throw `ReadError` on any input: check tokens and header counts with `detail/parse_guard.hpp` before indexing or allocating. Every reader crash fix commits its minimized input under `tests/fuzz/regressions/<format>/` ([doc/fuzzing.md](doc/fuzzing.md)), and a new writable format needs a declaration in `tests/python/conformance_spec.py`.
4. Give a new operation its metamorphic relation in `tests/python/metamorphic_spec.py` (`RELATIONS`, and `UNITS` for what its outputs measure), or a reason in `EXEMPT`; a missing one fails `tests/python/test_metamorphic_ops.py`. Test direct C++ behavior as well as Python dispatch: broad fallback handlers can hide a broken native implementation. Check cross-compatibility with the Python reference, optional dependencies, relevant mesh backends, and meaningful edge cases. Preserve documented numerical parity; do not silently substitute a different algorithm where parity is unavailable.
5. Follow the change checklist above, including MCP, docs, examples, and generated outputs.

Reference fixtures in `tests/python/meshes/` and `tests/python/input/` use Git LFS. Do not copy GPL fixtures into this MIT repository; generate them or use compatible licensed sources with attribution in `CITATION.cff`/`CHANGELOG.md`.

## Version bumps

Update all of these files to the same release version:

| File | Field |
| --- | --- |
| `pyproject.toml` | `version`, and the `meshioplusplus-{occt,netgen,mmg,manifold,openvdb}==` pins of the `occt`, `netgen`, `mmg`, `manifold`, `openvdb` and `addons` extras (`addons` holds only what `wheels.yml` publishes: `openvdb` joins it once its first release is on PyPI) |
| `packages/python/meshioplusplus-{occt,netgen,mmg,manifold,openvdb}/pyproject.toml` | `version`, and the `meshioplusplus==` pins of `build-system.requires` and `dependencies` (five files) |
| `packages/python/meshioplusplus-gui/pyproject.toml` | `version` and the `meshioplusplus==` pin of `dependencies`; the root `gui` extra pins it |
| `server.json`, `packages/mcp/bundle/{manifest.json,pyproject.toml}`, `Dockerfile` | the MCP registry entry's `version`, package `version` and image tag; the desktop extension's `version` and `meshioplusplus[mcp]==` pin; the two `ARG VERSION` defaults (`tests/python/test_mcp_packaging.py` compares them) |
| `CMakeLists.txt` | `project(... VERSION ...)` |
| `conanfile.py` | `version` |
| `packages/vcpkg/meshioplusplus/vcpkg.json` | `version` |
| `src/wasm/package.json` | `version` |
| `src/viewer/package-lock.json` | Local `@meshioplusplus/wasm` dependency; regenerate with `npm install` in `src/viewer/` using npm ≥10, do not hand-edit |
| `bindings/julia/MeshioPlusPlus/Project.toml` | `version` |
| `bindings/r/meshioplusplus/DESCRIPTION` | `Version:` |
| `bindings/octave/meshioplusplus/DESCRIPTION` | `Version:` and `Date:` |
| `bindings/rust/Cargo.toml` | `[workspace.package] version` |
| `bindings/rust/meshioplusplus/Cargo.toml` | `meshioplusplus-sys` dependency `version` |
| `src/cpp/include/meshioplusplus/version.hpp` | `MESHIOPLUSPLUS_VERSION_MAJOR/MINOR/PATCH` and `MESHIOPLUSPLUS_VERSION_STRING` |
| `bindings/c/include/meshioplusplus/meshioplusplus.h` | `MIO_VERSION_MAJOR/MINOR/PATCH` |

Also, in the same change:

- Update the `find_package(meshioplusplus X.Y.Z EXACT CONFIG REQUIRED COMPONENTS CXX)` pins in `README.md` and `doc/cpp_api.md`.
- Refresh the four `BASELINE_HASHES` in `tests/python/test_io_baseline.py`. First substitute the old version into newly written bytes and verify the old hashes: a version bump must not conceal an unrelated output regression.
- Add a dated `CHANGELOG.md` entry; prefix breaking items with **Breaking:**. A bugfix release can use a short entry.
- Re-record the native `fit_cad` goldens: the STEP header carries `Written by meshio++ vX.Y.Z`, so every release moves the STEP digests of `tests/cpp/test_fit_cad_goldens.cpp` and the `native` table of `tests/python/fit_cad_goldens.json` (`MESHIOPLUSPLUS_RECORD_GOLDENS=1`; the mesh and report digests must not change, which proves the fit did not).
- Regenerate the single header. Assess C++ ABI changes separately using the policy above; a release bump alone does not imply an ABI bump.
- Bump the two Spack recipes in [`spack/spack-packages`](https://github.com/spack/spack-packages/tree/develop/repos/spack_repo/builtin/packages) (`meshioplusplus` and `py-meshioplusplus`) in the same change: after the tag, add one `version(...)` line per release worth keeping to each, with `spack checksum` (never a hand-computed hash), re-check every `when="@X:"` variant guard and `depends_on` floor against this version's `CMakeLists.txt` and `pyproject.toml`, and run `spack style`. Add a variant for any `MESHIOPLUSPLUS_WITH_*` option that post-dates the recipes and has a Spack package to depend on. Then open the PR.

## Topic references

Use [doc/formats.md](doc/formats.md) and `doc/formats/<format>.md` for supported formats, limitations, and ordering rules. Operation details live in their named `doc/` pages.

- [Provenance](doc/provenance.md), [pipelines](doc/pipeline.md), [sequences](doc/sequences.md), [selective reads](doc/selective_read.md), [codecs](doc/codecs.md).
- [Viewer](doc/viewer.md), [interop](doc/interop.md), [GPU handoff](doc/gpu.md), [Blender](doc/blender.md), [PhysicsNeMo](doc/physicsnemo.md), [datasets](doc/datasets.md).
- Notebook setup: [C++](example/cpp/README.md), [Julia](example/julia/README.md), [R](example/r/README.md), [Octave](example/octave/README.md). Use each language's binding and rendering helpers.
- Generated visuals: [diagrams](doc/diagrams/README.md), [icons](doc/icons/README.md), [logo](doc/logo/README.md), and `tools/gen_doc_images.py`. Edit sources and regenerate committed assets.
