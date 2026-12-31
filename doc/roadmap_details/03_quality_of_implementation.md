<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 3. Quality of implementation {#quality-of-implementation}

*Admission: work that makes every other item safer to land. None of it is a feature, so none of it competes for the same attention — it can run in parallel with everything.*

Each item names the files it touches, its exact remaining blocker or debt count, the commands to reproduce or verify it, and what closes it.

### 3.1 OSS-Fuzz submission

Calendar-bound, like the registries in [§4](#ecosystem-reach). **S**

- **State today.** The maintainer's Google-account contact is confirmed, the submission files pass OSS-Fuzz's presubmit checks, and the helper-container image and external-engine ASan build pass. The four files are `tools/fuzz/oss-fuzz/{Dockerfile,build.sh,project.yaml,package_seeds.py}`: the image clones `master` with the Eigen and JSON submodules; `build.sh` configures with `-DMESHIOPLUSPLUS_FUZZING_ENGINE="$LIB_FUZZING_ENGINE"`, HDF5, netCDF, gidpost and bzip2 off and the SEQ backend, copies `meshioplusplus_fuzz_read` once per format (from `meshioplusplus_fuzz_replay -list-formats` minus `tools/fuzz/not_fuzzed.txt`), builds the operation fuzz targets (`meshioplusplus_fuzz_mesh_cad_surface`, `meshioplusplus_fuzz_triangulate_polygon_2d`, `meshioplusplus_fuzz_adapt_volume`), and packs both reader and `op_*` seeds; `project.yaml` asks for `address` and `undefined` with libFuzzer. [Fuzzing](../fuzzing.md#oss-fuzz) holds the helper commands; `tests/python/test_fuzz_tools.py` tests the tools; `SECURITY.md` is landed so OSS-Fuzz can file reports against it.
- **Blocker.** External PR submission and review in `google/oss-fuzz` (cannot be closed inside this repository alone).
- **Steps.**
  - **3.1.1** In a checkout of `google/oss-fuzz` with the four files under `projects/meshioplusplus/`: run `python3 infra/helper.py build_image meshioplusplus`, then for `address` and `undefined`: `build_fuzzers --clean --sanitizer <s>`, `check_build --sanitizer <s>`, and `run_fuzzer --sanitizer <s> meshioplusplus meshioplusplus_fuzz_read_vtu -- -max_total_time=30`.
  - **3.1.2** Run `build_fuzzers --clean --sanitizer coverage`, unpack one seed corpus, run `coverage --no-corpus-download --no-serve --fuzz-target=meshioplusplus_fuzz_read_vtu`, and inspect readers with near-zero coverage (add any missing seed or dictionary to `tools/fuzz/seed_corpus.py` or `tools/fuzz/dicts/`).
  - **3.1.4** Open the pull request in `google/oss-fuzz`, answer review, and replace the command block in [Fuzzing](../fuzzing.md#oss-fuzz) with the record of what ran and when. Acceptance is not certain: [the rules](https://google.github.io/oss-fuzz/getting-started/accepting-new-projects/) say that "an open-source project must have a significant user base and/or be critical to the global IT infrastructure". After it, follow the [new project guide](https://google.github.io/oss-fuzz/getting-started/new-project-guide/) and consider [CIFuzz](https://google.github.io/oss-fuzz/getting-started/continuous-integration/) for pull requests.
- **Done when.** The project builds on oss-fuzz.com and its first reports arrive.

### 3.3 The meshing corpora: sources and first numbers

The CAD corpus ([benchmarks](../benchmarks.md#cad-corpus), `tools/cad_corpus.py`, `.github/workflows/cad_corpus.yml`) and the Thingi10K sample `tetrahedralize` is measured on (`tools/tet_corpus.py`, `.github/workflows/tet_corpus.yml`) run weekly, with `archive: "7z"` support in `fetch_https` and `--record` hash recording in both scripts. **S**

- **State today.** `tools/cad_corpus.py` and `tools/tet_corpus.py` fetch, measure and (`--record`) hash their archives; `.github/workflows/cad_corpus.yml` and `tet_corpus.yml` run them weekly, and `fetch_https` takes `archive: "7z"`. `tools/tet_corpus/known_failures.json` lists the 57 sample models Netgen crashes or hangs on (runs `48114476738`, `49693294718` and `51063022879`; some crash in one run and not in the next), so `tet_corpus.yml` fails only on a new crash or hang. Both workflows are green; the CAD manifest holds no NIST or ABC source yet.
- **Remaining issues.**
  - **3.3.1 NIST MBE PMI CTC/FTC archives.** Record the downloaded archive SHA-256 hashes from a scheduled `cad_corpus.yml` run (`tools/cad_corpus.py fetch --record`) and commit them to the CAD corpus manifest so subsequent runs verify integrity instead of recording.
  - **3.3.2 ABC chunk sample.** Record the SHA-256 hashes of the selected ABC STEP chunk from a scheduled `cad_corpus.yml` run and commit them to the manifest.
- **Done when.** The CAD corpus manifest names the NIST and ABC sources with pinned SHA-256 hashes and `cad_corpus.yml` stays green.

### 3.5 Clang-Tidy beyond includes {#clang-tidy}

Every check of `.clang-tidy` is clean on the MESHIO, NATIVE and KRATOS trees, with the exceptions marked in the code and the checks left off explained in the file's header; see [static analysis](../static_analysis.md#clang-tidy). **XS**

- **State today.** `tidy-diff` in `.github/workflows/ci.yml` gates changed lines on pull requests, and `tidy-report` compares the whole tree with the empty baselines of `tools/tidy/` on `master`.
- **Steps.**
  - **3.5.3** *(Repo admin)* Mark `tidy-diff` as a required status check in GitHub branch-protection settings for `master`.
- **Done when.** `tidy-diff` is required on `master`.

### 3.10 More analyzers, triaged once

`.github/workflows/codeql.yml`, weekly GCC `-fanalyzer` (`.github/workflows/weekly_quality.yml`), thread-safety annotations (`src/cpp/src/detail/thread_annotations.hpp`), and the rule-family ownership table in [static analysis](../static_analysis.md#rule-family-ownership) are landed. **S**

- **State today.** `.github/workflows/codeql.yml` runs CodeQL, `.github/workflows/weekly_quality.yml` runs GCC `-fanalyzer`, `src/cpp/src/detail/thread_annotations.hpp` carries the thread-safety annotations, and [static analysis](../static_analysis.md#rule-family-ownership) has the rule-family table. Nothing reads the code-scanning alerts back.
- **Blocker.** *(Repo admin)* Code-scanning alert query via API requires repository security-events read permission (`gh api repos/loumalouomega/meshioplusplus/code-scanning/alerts` returns HTTP 403 for non-admin tokens), and promoting CodeQL requires branch-protection admin access.
- **Steps.**
  - **3.10.1 Read the alerts.** With a token that has `security-events: read`, run `gh api 'repos/loumalouomega/meshioplusplus/code-scanning/alerts?state=open&severity=high'` and list the open alerts in the pull request.
  - **3.10.2 Triage once.** Fix each high-severity alert, or dismiss it in the Security tab with a stated reason; add the reason beside the rule family in [static analysis](../static_analysis.md#rule-family-ownership).
  - **3.10.3 Require it.** *(Repo admin)* Add the CodeQL check to `master`'s branch-protection rules.
- **Done when.** Zero high-severity CodeQL alerts are confirmed in the repository Security tab and CodeQL is marked as a required status check in GitHub branch-protection settings.

### 3.11 Coverage and test depth

- **3.11.4 Examples that run.** Python notebooks (`example/python/*.ipynb`), `pytest --codeblocks README.md doc/` (`codeblocks` job), advisory `notebooks-julia`, `notebooks-r`, and `notebooks-octave` jobs, and `notebooks-cpp` (`tools/check_cpp_notebooks.py` compiles each C++ notebook's cells as one program against the installed C++ API and runs it) are wired in `.github/workflows/notebooks.yml`. **Remaining:** (1) confirm the `codeblocks`, `notebooks-julia`, `notebooks-r`, `notebooks-octave` and `notebooks-cpp` jobs finish green on CI and fix any environment or snippet drift they surface; (2) optionally, a step that executes the C++ notebooks on the real `xeus-cpp` kernel (Micromamba, `conda-forge`), which alone catches a construct the interpreter rejects and a compiler accepts. **S**
- **3.11.5 Low-coverage production hotspots ranked by SonarCloud.** Direct in-process `_vtx.py` tests (`tests/python/test_vtx_python_twin.py`) are landed using mock `adios2` stand-ins so `_vtx.py` is covered even when `_core` carries ADIOS2. **Remaining:** run the next `master` CI coverage + SonarCloud scan (`ci.yml` → `sonarcloud.yml`), verify `tests/python/test_vtx_python_twin.py` passes with `_core` built, and confirm >80% line coverage across all six targeted files (`src/python/meshioplusplus/_vtx.py`, `_abaqus.py`, `_vtkhdf.py`, `src/cpp/src/detail/external_mesher.cpp`, `src/cpp/src/operations/measure.cpp`, `src/cpp/src/operations/pipeline.cpp`) in SonarCloud's `component_tree`; add targeted unit tests for any file still below 80%. **S**

### 3.14 Supply chain

`SECURITY.md`, Dependabot (`.github/dependabot.yml`), SHA-pinned GitHub Actions, `.github/workflows/scorecard.yml`, weekly `deps-pins-check`, build provenance attestation (`actions/attest-build-provenance`), CycloneDX SBOM generation (`tools/gen_sbom.py`), `REUSE.toml`, and `LICENSES/` are landed. **S**

- **State today.** `SECURITY.md`, `.github/dependabot.yml`, SHA-pinned actions, `.github/workflows/scorecard.yml`, the weekly `deps-pins-check`, build-provenance attestation, `tools/gen_sbom.py` (CycloneDX), `REUSE.toml` and `LICENSES/` are in place. Every installed header carries its SPDX line (`tools/add_spdx_headers.py --check`) and `reuse lint` passes; the `lint` job runs both.
- **3.14.8 Hash-pinned Python and npm installs in CI.** OpenSSF Scorecard's `PinnedDependencies` check raises 78 open code-scanning alerts: 75 `pip install` commands, 2 `npm` commands and 1 download-then-run step in `.github/workflows/{ci,notebooks,weekly_quality,wheels,wasm,tet_corpus,boolean_corpus,sonarcloud,packages,fuzz,docs}.yml` (`ci.yml` holds 55) install packages by name, so a compromised upload would reach a job unchecked. It was left out of the code-scanning fixes because the lockfiles can only be verified by running the whole CI matrix, and a wrong hash fails every job. Steps: (1) **Inventory.** List every `pip install`, `python -m pip install`, `npm install` and `curl | sh` in the workflows, grouped by the file that would own the pins. (2) **Locks.** Add one `requirements/*.in` per job family (test, docs, notebooks, wheels build, fuzz, corpora) and compile each to a hash-locked `*.txt` with `uv pip compile --generate-hashes`, once per OS and Python version where the resolved set differs (`--universal` where it does not). (3) **Installs.** Replace the bare installs with `pip install --require-hashes -r requirements/<set>.txt`; keep `pip install -e ".[all]"` for the project itself and pin only its dependencies, by installing the lock first and the project with `--no-deps`. (4) **npm.** Use `npm ci` against the committed `package-lock.json` in `src/viewer/` and `src/wasm/` instead of `npm install`. (5) **Download-then-run.** Fetch the installer to a file, check its SHA-256 against a value in the workflow, then run it. (6) **Upkeep.** Let Dependabot's `pip` ecosystem update the `requirements/` directories and have the weekly `deps-pins-check` also fail on a lock older than its `.in`. Tests: every workflow green on a PR and `scorecard.yml` reports the check at 10. **Done when** `PinnedDependenciesID` has no open alert. **M–L**

### 3.15 The platform matrix

- **3.15.2 musllinux.** All five `CIBW_SKIP` entries in `.github/workflows/wheels.yml` (lines 113, 248, 345, 445, 533) currently skip `*-musllinux*`. **Remaining:** run `docker run --rm -v "$PWD:/work" -w /work quay.io/pypa/musllinux_1_2_x86_64 bash build/build-permissive-libs.sh /tmp/deps` (which builds static PIC `bzip2`, `zstd`, `lz4`, `HDF5`, `netCDF`, `cgnslib`, `KaHIP`, and `CutCells` from `build/deps-pins.sh`) to catch glibc-isms (`execinfo.h`, `gnu_get_libc_version`, `mallinfo`, `off64_t`, `feenableexcept`, or POSIX thread stack sizes — Alpine/musl defaults worker thread stacks to 128 KiB, so verify `THREADS` backend and recursive `CsrLdlt` / `Cdt2d` set `pthread_attr_setstacksize` ≥ 2 MiB or avoid deep stack recursion), fix any musl build/stack breaks, and drop `*-musllinux*` from `CIBW_SKIP` for the base wheel job in `.github/workflows/wheels.yml`. **S–M**
- **3.15.3 Big-endian.** The weekly `s390x-big-endian` job in `.github/workflows/weekly_quality.yml` now cross-compiles natively on `x86_64` with `g++-s390x-linux-gnu` and executes `ctest` under `qemu-s390x -L /usr/s390x-linux-gnu` (eliminating the 180-minute QEMU compilation timeout). **Remaining:** trigger or await the first scheduled `weekly_quality.yml` run, confirm the cross-compile + `qemu-s390x` test run passes green, and file any byte-swap/endianness bugs it catches in §1. **S**

### 3.16 Documentation checks

- **3.16.1 Links.** `.github/workflows/links.yml` runs `lychee` on docs and is green. **Remaining:** *(Repo admin)* promote the internal link check in GitHub branch-protection settings for `master` (paired with 7.4). **S**

### 3.17 Build ergonomics

- **3.17.1 CMake presets.** `CMakePresets.json` (including `msan`), `build/configure.sh --preset`, and eight CI jobs (`cpp-tests`, `coverage`, `cpp-sanitize`, `cpp-tsan`, `fuzz-msan`, `notebooks-julia`, `notebooks-r`, `notebooks-octave`) use `--preset`. **Remaining:** migrate the remaining optional-dependency CI legs in `.github/workflows/ci.yml` (`kahip`, `occt`, `netgen`, `mmg`, `manifold`, `hdf5`/`netcdf`, `paraview-plugin`, `c-api`, `fortran`, `julia`, `r`, `octave`, `rust`) to presets where their flag combinations are stable. **S**
- **3.17.3 Compile time.** Optional precompiled headers (`MESHIOPLUSPLUS_USE_PCH`) are landed for `meshioplusplus_tests` in `CMakeLists.txt`, and `CMAKE_UNITY_BUILD=ON` is verified end-to-end on `meshioplusplus_core_obj`, `meshioplusplus_cli`, and `meshioplusplus_c_obj` (`libmeshioplusplus.so`). **Remaining:** (1) capture a Clang `-ftime-trace` build (`CXXFLAGS="-ftime-trace"` + `ClangBuildAnalyzer --all build/ cba.bin && ClangBuildAnalyzer --analyze cba.bin`) and summarize the top template-instantiation and header-inclusion hotspots in [benchmarks](../benchmarks.md); (2) split `bindings/python/_core.cpp` (12,280 lines / 11,096 ncloc, single-TU bottleneck of every `pip install -e .`) into `bindings/python/_core_internal.hpp` (holding `core_def_*`, `core_named_arrays`, `core_distance_options`, and forward declarations `bind_core_{mesh,formats,ops_topology,ops_remesh,ops_cad,ops_fields}(py::module_&)`) + 7 TUs under 2,000 lines each (`_core.cpp`, `_core_mesh.cpp`, `_core_formats.cpp`, `_core_ops_topology.cpp`, `_core_ops_remesh.cpp`, `_core_ops_cad.cpp`, `_core_ops_fields.cpp`); (3) split `bindings/wasm/js_bindings.cpp` (12,469 lines / 11,375 ncloc) into `bindings/wasm/js_bindings_internal.hpp` (shared `JsMeshHandle` table, typed-array marshalers, and explicit `init_js_{mesh,io,ops_topology,ops_remesh,ops_cad,ops_fields}()` functions invoked from one `EMSCRIPTEN_BINDINGS(meshioplusplus)` block so `--whole-archive` is never needed). **M**

### 3.22 The `kahip` wheels from 3.27 on mostly need AVX-512 {#kahip-327}

Most `kahip` PyPI wheels from 3.27 on die with `Illegal instruction` (`SIGILL`) on import on an x86-64 CPU without AVX-512, which Python cannot catch. **S**

- **State today.** The `kahip` extra and the `kahip` job of `.github/workflows/ci.yml` hold the wheel below 3.27, and `tests/python/test_extras_pins.py` keeps the two bounds equal. The `kahip` job also builds KaHIP v3.25 from source (cache key `kahip-v3.25`).
- **Measured.** Each release's `cp312` `manylinux` x86-64 wheel was imported and partitioned a small graph on an emulated Haswell (`qemu-x86_64 -cpu Haswell`, December 2026): 3.25, 3.26 and 3.28 work; 3.27 and 3.29 to 3.33 die with an illegal instruction. Their disassembly holds AVX-512 instructions, in 3.31 and 3.33 on `xmm`/`ymm` registers with mask registers only, so a count of `zmm` alone misses them. Other Python versions, macOS, Windows and ARM were not tried. The alternation suggests the wheels are built for the build machine's own CPU (an inference: the upstream build was not read).
- **Steps.**
  - **3.22.3 Report it upstream.** File the evidence at `KaHIP/KaHIP`.
  - **3.22.4 Lift the bound.** Once a release ships baseline x86-64 wheels, raise the bound in `pyproject.toml` and `ci.yml` together.
- **Done when.** A release newer than 3.28 imports and partitions on a CPU without AVX-512, and both bounds allow it.

### 3.27 Operation digests on macOS and Windows {#cross-isa-determinism}

The digests of the tier S operations agree between x86-64, aarch64 and wasm32 wherever the maths library does ([across architectures](../benchmarks.md#across-architectures)). Apple's and Microsoft's libraries and compilers have not been compared. **S**

- **State today.** `tools/compare_digests.py` compares two runs of `meshioplusplus_bench_ops --hash --canonical --dump`, and `weekly_quality.yml` compares x86-64 with aarch64 on Linux. MSVC builds rely on `/fp:precise`, and no digest from macOS or Windows exists.
- **Steps.**
  - **3.27.2 Digests of Apple Clang and MSVC.** Add `macos-15` and `windows-2025` legs to the `architecture-digests` job and compare each with the Linux run of its architecture. Expect the rows that call the maths library to differ, and look for any row that does not call it.
- **Done when.** Every tier S row that differs on macOS or Windows is explained by a maths function, and the result is in the benchmarks page.

### 3.30 Compile-time memory-safety spike with Safe C++ (`safec++ -fsyntax-only`) {#safe-cxx-spike}

The current C++ quality stack (`-Wall -Wextra -Wconversion -Wsign-conversion -Werror`, `.clang-tidy`, Clang `-Wthread-safety`, CodeQL, weekly GCC `-fanalyzer`, ASan/UBSan/MSan/TSan, and libFuzzer) catches dynamic memory errors only on paths exercised by tests or fuzzers, and keeps Clang-Tidy's ownership/bounds families off because they conflict with `NDArray` views ([static analysis](../static_analysis.md#clang-tidy)). [Safe C / Safe C++](https://safe-c-project.github.io/) is an alpha Clang fork (`safec++ -fsafe-cxx`, Apache-2.0 with LLVM Exceptions) that checks dangling borrows, iterator/`std::string_view`/`std::span` invalidation, use-after-move, null dereferences, and overlapping mutable-reference arguments statically per translation unit, and can run in `-fsyntax-only` mode beside the shipping compilers with zero runtime overhead and file-by-file opt-in. Replacing GCC, stock Clang, MSVC, or Emscripten with `safec++` as the shipping compiler (and its runtime bounds-check mode) is out of scope because it would break libstdc++/MSVC/WASM ABI compatibility, third-party C/C++ library builds, and the 1% instruction-count gate; this item measures whether `-fsyntax-only` checking pays for itself on untrusted-input parsers and core detail kernels. **S**

- **State today.** No `safec++` or `safecc` invocation exists in `tools/` or `.github/workflows/`. Installed headers (`src/cpp/include/meshioplusplus/ndarray.hpp`, `mesh_view.hpp`, `mesh_api.hpp`) carry no `[[gsl::Owner]]`, `[[gsl::Pointer]]`, or `[[clang::lifetimebound]]` annotations, and `src/cpp/src/detail/` plus `src/cpp/src/formats/` have never been checked under `-fsafe-cxx`.
- **Steps.**
  - **3.30.1 Measure check-only feasibility on self-contained parser and detail units.** Install a pinned `safe-c` release binary in a local or scratch environment and run `safec++ -fsyntax-only` (using the `compile_commands.json` flags from `build/configure.sh`) on six small, untrusted-input-facing translation units with minimal third-party coupling: `src/cpp/src/detail/fortran_records.cpp`, `src/cpp/src/detail/zlib_inflate.cpp`, `src/cpp/src/detail/gzip_deflate.cpp`, `src/cpp/src/detail/csg_parser.cpp`, `src/cpp/src/formats/stl.cpp`, and `src/cpp/src/formats/off.cpp` (plus `ply.cpp` if those pass). Tabulate per-file diagnostic counts grouped into real lifetime/bounds/aliasing defects (open §1 for any real bug found), straightforward ISO C++20 rewrites (`std::span`, range calls, avoiding raw pointer arithmetic), and friction with project abstractions (`NDArray`, `CellView`, `parallel_for`, `detail/fast_number.hpp`, `detail/byteswap.hpp`).
  - **3.30.2 Assess header annotations, ABI, and single-header compatibility.** Determine the minimal trusted-code surface (`[[gsl::Owner]]`, `[[gsl::Pointer]]`, `[[clang::lifetimebound]]`, or `__unsafe` guarded behind a macro that expands to nothing on GCC, stock Clang, MSVC, and Emscripten) needed for `NDArray`, `Mesh`, and `CellView` to let format readers compile cleanly under `safec++ -fsyntax-only`. Verify that GCC, stock Clang, MSVC, `tools/check_headers.py`, and `tools/amalgamate.sh --smoke` stay warning-free and ABI-identical (`abidiff` / `test_abi_layout.cpp`).
  - **3.30.3 Go/no-go decision and advisory CI wiring.** Record the measured table in [static analysis](../static_analysis.md) (in the pattern of the [clice spike](../static_analysis.md#clice-spike)). If the signal-to-noise ratio is positive and the `__unsafe` surface stays small (<5% of checked lines) without fighting `NDArray`, add an advisory `safecxx-check` job in `.github/workflows/weekly_quality.yml` running `safec++ -fsyntax-only` over an explicit opt-in allowlist of checked parser/detail files (pinned by release archive SHA-256 per 3.14.8) and grow the list incrementally as readers are hardened; otherwise decline adoption and record the measurements and reopen condition in [Non-goals and decisions taken](#non-goals-and-decisions-taken).
- **Done when.** The six-unit measurement table and the go/no-go decision are recorded in [static analysis](../static_analysis.md), any real memory/lifetime bug surfaced during 3.30.1 is fixed with a regression test, and either the advisory weekly job is green on the allowlisted units or the decline is recorded in [Non-goals and decisions taken](#non-goals-and-decisions-taken).

### 3.34 Automated release artifact smoke matrix **S** {#release-artifact-smoke}

`.github/workflows/cli.yml` builds static CLI binaries and native desktop GUI packages (`.AppImage` on Linux, `.dmg` on macOS, `.exe` on Windows) and smoke-tests them in `verify` and `verify-gui`.

- **State today.** `.github/workflows/cli.yml` builds and verifies the static CLI archives and the GUI packages of Linux x86_64, macOS arm64 and Windows x86_64, checks the SBOM against the CycloneDX schema and attaches an attested `SHA256SUMS.txt`. The Linux aarch64 and Intel macOS GUI legs are new.
- **Key files.** `.github/workflows/cli.yml` (`build`, `verify`, `gui`, `verify-gui`, `release` jobs), `tools/gen_sbom.py`, `packages/python/meshioplusplus-gui/pyproject.toml`.
- **Steps.**
  - **3.34.1 See the new GUI legs pass.** `linux-aarch64` (`ubuntu-24.04-arm`) and `macos-x86_64` (`macos-15-intel`) are in the `gui` and `verify-gui` matrices of `.github/workflows/cli.yml` with `continue-on-error`, because they have not run yet. After their first green run, take them out of `continue-on-error`, make their files `required` in the `release` job, and add them to [Download](../download.md) and `tools/gen_gui_manifests.py` (the Homebrew cask is arm64 only).
- **Done when.** Every supported GUI architecture builds and passes its smoke test in `cli.yml`, with none of them allowed to fail.

---

[← Back to Roadmap overview](../roadmap.md)
