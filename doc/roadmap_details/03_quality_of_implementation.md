<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 3. Quality of implementation {#quality-of-implementation}

*Admission: work that makes every other item safer to land. None of it is a feature, so none of it competes for the same attention — it can run in parallel with everything.*

Each item names the files it touches, its exact remaining blocker or debt count, the commands to reproduce or verify it, and what closes it.

### 3.1 OSS-Fuzz submission {#oss-fuzz-submission}

Calendar-bound, like the registries in [§4](./04_ecosystem_reach.md). **S**

- **State today.** The maintainer's Google-account contact is confirmed, the submission files pass OSS-Fuzz's presubmit checks, and the helper-container image and external-engine ASan build pass. The four files are `tools/fuzz/oss-fuzz/{Dockerfile,build.sh,project.yaml,package_seeds.py}`: the image clones `master` with the Eigen and JSON submodules; `build.sh` configures with `-DMESHIOPLUSPLUS_FUZZING_ENGINE="$LIB_FUZZING_ENGINE"`, HDF5, netCDF, gidpost and bzip2 off and the SEQ backend, copies `meshioplusplus_fuzz_read` once per format (from `meshioplusplus_fuzz_replay -list-formats` minus `tools/fuzz/not_fuzzed.txt`), builds the operation fuzz targets (`meshioplusplus_fuzz_mesh_cad_surface`, `meshioplusplus_fuzz_triangulate_polygon_2d`, `meshioplusplus_fuzz_adapt_volume`), and packs both reader and `op_*` seeds; `project.yaml` asks for `address` and `undefined` with libFuzzer. [Fuzzing](../fuzzing.md#oss-fuzz) holds the helper commands; `tests/python/test_fuzz_tools.py` tests the tools; `SECURITY.md` is landed so OSS-Fuzz can file reports against it. OSS-Fuzz's build has no HDF5 or netCDF, so the formats on top of them stay with this repository's `fuzz.yml` (3.38).
- **Blocker.** External PR submission and review in `google/oss-fuzz` (cannot be closed inside this repository alone).
- **Steps.**
  - **3.1.1** In a checkout of `google/oss-fuzz` with the four files under `projects/meshioplusplus/`: run `python3 infra/helper.py build_image meshioplusplus`, then for `address` and `undefined`: `build_fuzzers --clean --sanitizer <s>`, `check_build --sanitizer <s>`, and `run_fuzzer --sanitizer <s> meshioplusplus meshioplusplus_fuzz_read_vtu -- -max_total_time=30`.
  - **3.1.2** Run `build_fuzzers --clean --sanitizer coverage`, unpack one seed corpus, run `coverage --no-corpus-download --no-serve --fuzz-target=meshioplusplus_fuzz_read_vtu`, and inspect readers with near-zero coverage (add any missing seed or dictionary to `tools/fuzz/seed_corpus.py` or `tools/fuzz/dicts/`).
  - **3.1.4** Open the pull request in `google/oss-fuzz`, answer review, and replace the command block in [Fuzzing](../fuzzing.md#oss-fuzz) with the record of what ran and when. Acceptance is not certain: [the rules](https://google.github.io/oss-fuzz/getting-started/accepting-new-projects/) say that "an open-source project must have a significant user base and/or be critical to the global IT infrastructure". After it, follow the [new project guide](https://google.github.io/oss-fuzz/getting-started/new-project-guide/) and consider [CIFuzz](https://google.github.io/oss-fuzz/getting-started/continuous-integration/) for pull requests.
- **Done when.** The project builds on oss-fuzz.com and its first reports arrive.

### 3.3 The meshing corpora: sources and first numbers {#meshing-corpora}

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
  - **3.5.3** *(Repo admin)* Mark `tidy-diff` as a required status check in GitHub branch-protection settings for `master`. It was not one on 2 January 2027; 7.4 lists the whole visit.
- **Done when.** `tidy-diff` is required on `master`, and the `Clang-Tidy (full report)` job is green there: it failed on the last three complete `master` runs, and has since become one job per mesh backend, which no `master` run has tried.

### 3.10 More analyzers, triaged once {#more-analyzers}

`.github/workflows/codeql.yml`, weekly GCC `-fanalyzer` (`.github/workflows/weekly_quality.yml`), thread-safety annotations (`src/cpp/src/detail/thread_annotations.hpp`), and the rule-family ownership table in [static analysis](../static_analysis.md#rule-family-ownership) are landed. **S**

- **State today.** `.github/workflows/codeql.yml` runs CodeQL, `.github/workflows/weekly_quality.yml` runs GCC `-fanalyzer`, `src/cpp/src/detail/thread_annotations.hpp` carries the thread-safety annotations, and [static analysis](../static_analysis.md#rule-family-ownership) has the rule-family table. Nothing reads the code-scanning alerts back.
- **Blocker.** *(Repo admin)* Code-scanning alert query via API requires repository security-events read permission (`gh api repos/loumalouomega/meshioplusplus/code-scanning/alerts` returns HTTP 403 for non-admin tokens), and promoting CodeQL requires branch-protection admin access.
- **Steps.**
  - **3.10.1 Read the alerts.** With a token that has `security-events: read`, run `gh api 'repos/loumalouomega/meshioplusplus/code-scanning/alerts?state=open&severity=high'` and list the open alerts in the pull request.
  - **3.10.2 Triage once.** Fix each high-severity alert, or dismiss it in the Security tab with a stated reason; add the reason beside the rule family in [static analysis](../static_analysis.md#rule-family-ownership).
  - **3.10.3 Require it.** *(Repo admin)* Add the CodeQL check to `master`'s branch-protection rules, in the same visit as 7.4.
- **Done when.** Zero high-severity CodeQL alerts are confirmed in the repository Security tab and CodeQL is marked as a required status check in GitHub branch-protection settings.

### 3.11 Coverage and test depth {#coverage-and-test-depth}

- **3.11.4 Examples that run.** The notebook jobs of `.github/workflows/notebooks.yml` (Python, Julia, R, Octave, the C++ notebooks as programs with `tools/check_cpp_notebooks.py`, and on their own kernel with `--kernel xcpp20`) have all finished green on pull request #336 in January 2027. The Python job took 116 minutes of its 150; the one Julia failure was an `apt-get update` that fetched nothing (3.35.6). **Remaining:** the `codeblocks` job (`pytest --codeblocks README.md doc/`, 279 pages and some 630 Python blocks) has never finished: its `timeout-minutes: 30` cancelled it in all twelve runs of that pull request and in the last three weekly ones, so nothing is known about the later pages. **S**
  - **3.11.4.1 See where the time goes.** Run it once with `--durations=40` and no limit: a few blocks that mesh or read large files, or the cost of starting each page.
  - **3.11.4.2 Split it** by page over a matrix, or keep one process per group of pages; mark with the plugin's skip comment the blocks that are illustrations, each with its reason; then set the limit from the measured time.
  - **3.11.4.3 Fix the drift it then shows**, and drop `continue-on-error` from the jobs that have been green for a month.
- **3.11.5 Low-coverage production hotspots ranked by SonarCloud.** The six files (`_vtx.py`, `_abaqus.py`, `_vtkhdf.py`, `external_mesher.cpp`, `measure.cpp`, `pipeline.cpp`) have tests for what was uncovered, every pipeline step runs in both engines (`tests/python/test_pipeline_every_step.py`), and the coverage job installs the libraries whose tests it skipped (ADIOS2, nibabel, pye57 and others). Left: confirm at least 80% on each in SonarCloud after a `master` scan. **S**

### 3.14 Supply chain {#supply-chain}

`SECURITY.md`, Dependabot (`.github/dependabot.yml`), SHA-pinned GitHub Actions, `.github/workflows/scorecard.yml`, weekly `deps-pins-check`, build provenance attestation (`actions/attest-build-provenance`), CycloneDX SBOM generation (`tools/gen_sbom.py`), `REUSE.toml`, and `LICENSES/` are landed. **S**

- **State today.** `SECURITY.md`, `.github/dependabot.yml`, SHA-pinned actions, `.github/workflows/scorecard.yml`, the weekly `deps-pins-check`, build-provenance attestation, `tools/gen_sbom.py` (CycloneDX), `REUSE.toml` and `LICENSES/` are in place. Every installed header carries its SPDX line (`tools/add_spdx_headers.py --check`) and `reuse lint` passes; the `lint` job runs both.
- **3.14.8 Hash-pinned Python and npm installs in CI.** Every `pip install` and `npm` step of the workflows installs from a hash-locked file, the wheels' build requirements included ([locked CI requirements](../static_analysis.md#locked-ci-requirements)), checked here by resolving each lock for its platforms and Python versions. The `cli`, `wasm`, `packages`, `notebooks` and `fuzz` workflows have run with them. A lock depends on the version of `uv` that compiled it (0.11 and 0.14 write different markers), so recompile with the version CI uses. Left: a complete `ci.yml` run with them, and what Scorecard still reports on `master` afterwards (it may flag the installs of the project's own checkout, `pip install --no-deps .`, which have nothing to hash).

### 3.15 The platform matrix {#platform-matrix}

- **3.15.3 Big-endian.** The C++ tests, without HDF5, netCDF and zlib, pass on s390x under `qemu-s390x`: 584 suites, run here on 1 January 2027, which found and fixed wrong byte orders in six formats. The weekly `s390x-big-endian` job in `.github/workflows/weekly_quality.yml` runs all but the long geometry suites. Its previous form ran everything and was cancelled by the 90-minute limit on 27 December 2026. **Remaining:** the first scheduled run of the new one, inside that limit; if it does not fit, split the suites over two jobs rather than raise it. **S**

### 3.16 Documentation checks {#documentation-checks}

- **3.16.1 Links.** `.github/workflows/links.yml` runs `lychee` on docs and is green. **Remaining:** *(Repo admin)* promote the internal link check in GitHub branch-protection settings for `master` (paired with 7.4). The workflow starts only when its paths change, so it has to start always before it can be required (3.35.3). **S**

### 3.22 The `kahip` wheels from 3.27 on mostly need AVX-512 {#kahip-327}

Most `kahip` PyPI wheels from 3.27 on die with `Illegal instruction` (`SIGILL`) on import on an x86-64 CPU without AVX-512, which Python cannot catch. **S**

- **State today.** The `kahip` extra and the `kahip` job of `.github/workflows/ci.yml` hold the wheel below 3.27, and `tests/python/test_extras_pins.py` keeps the two bounds equal. The `kahip` job also builds KaHIP v3.25 from source (cache key `kahip-v3.25`).
- **Measured.** Each release's `cp312` `manylinux` x86-64 wheel was imported and partitioned a small graph on an emulated Haswell (`qemu-x86_64 -cpu Haswell`, December 2026): 3.25, 3.26 and 3.28 work; 3.27 and 3.29 to 3.33 die with an illegal instruction. Their disassembly holds AVX-512 instructions, in 3.31 and 3.33 on `xmm`/`ymm` registers with mask registers only, so a count of `zmm` alone misses them. Other Python versions, macOS, Windows and ARM were not tried. The alternation suggests the wheels are built for the build machine's own CPU (an inference: the upstream build was not read).
- **Steps.**
  - **3.22.3 Report it upstream.** File the evidence at `KaHIP/KaHIP`.
  - **3.22.4 Lift the bound.** Once a release ships baseline x86-64 wheels, raise the bound in `pyproject.toml` and `ci.yml` together. Drop the `kahip` ignore rule of `.github/dependabot.yml`, which stops Dependabot from proposing the bump until then.
- **Done when.** A release newer than 3.28 imports and partitions on a CPU without AVX-512, and both bounds allow it.

### 3.27 Operation digests on macOS and Windows {#cross-isa-determinism}

The digests of the tier S operations agree between x86-64, aarch64 and wasm32 wherever the maths library does ([across architectures](../benchmarks.md#across-architectures)). Apple's and Microsoft's libraries and compilers have not been compared. **S**

- **State today.** `tools/compare_digests.py` compares two runs of `meshioplusplus_bench_ops --hash --canonical --dump`, and `weekly_quality.yml` compares x86-64 with aarch64 on Linux. MSVC builds rely on `/fp:precise`, and no digest from macOS or Windows exists.
- **Steps.**
  - **3.27.2 Digests of Apple Clang and MSVC.** The advisory `platform-digests` and `platform-differences` jobs of `weekly_quality.yml` hash tier S on `macos-15` and `windows-2025` and compare each with the Linux run of its architecture, in the run's summary; they have not run yet. Left: read the first comparison, explain every differing row that does not call the maths library, record the counts in [Benchmarks](../benchmarks.md#across-architectures), and then require the rows that should be equal (a list per platform, as `benchmark/arch_rows.txt` is).
  - **3.27.3 The mesh backends.** The `mesh-backends` job of the same workflow (MESHIO, NATIVE and KRATOS, tier S) failed in the weekly run of 27 December 2026, at `9470e95b8`. Read which rows differ, and see that the first run after the merge passes: an output that depends on the mesh backend is a [correctness debt](./01_correctness_debts.md).
- **Done when.** Every tier S row that differs on macOS or Windows is explained by a maths function, the three mesh backends agree, and the result is in the benchmarks page.

### 3.30 Compile-time memory-safety spike with Safe C++ (`safec++ -fsyntax-only`) {#safe-cxx-spike}

The current C++ quality stack (`-Wall -Wextra -Wconversion -Wsign-conversion -Werror`, `.clang-tidy`, Clang `-Wthread-safety`, CodeQL, weekly GCC `-fanalyzer`, ASan/UBSan/MSan/TSan, and libFuzzer) catches dynamic memory errors only on paths exercised by tests or fuzzers, and keeps Clang-Tidy's ownership/bounds families off because they conflict with `NDArray` views ([static analysis](../static_analysis.md#clang-tidy)). [Safe C / Safe C++](https://safe-c-project.github.io/) is an alpha Clang fork (`safec++ -fsafe-cxx`, Apache-2.0 with LLVM Exceptions) that checks dangling borrows, iterator/`std::string_view`/`std::span` invalidation, use-after-move, null dereferences, and overlapping mutable-reference arguments statically per translation unit, and can run in `-fsyntax-only` mode beside the shipping compilers with zero runtime overhead and file-by-file opt-in. Replacing GCC, stock Clang, MSVC, or Emscripten with `safec++` as the shipping compiler (and its runtime bounds-check mode) is out of scope because it would break libstdc++/MSVC/WASM ABI compatibility, third-party C/C++ library builds, and the 1% instruction-count gate; this item measures whether `-fsyntax-only` checking pays for itself on untrusted-input parsers and core detail kernels. **S**

- **State today.** No `safec++` or `safecc` invocation exists in `tools/` or `.github/workflows/`. Installed headers (`src/cpp/include/meshioplusplus/ndarray.hpp`, `mesh_view.hpp`, `mesh_api.hpp`) carry no `[[gsl::Owner]]`, `[[gsl::Pointer]]`, or `[[clang::lifetimebound]]` annotations, and `src/cpp/src/detail/` plus `src/cpp/src/formats/` have never been checked under `-fsafe-cxx`.
- **Steps.**
  - **3.30.1 Measure check-only feasibility on self-contained parser and detail units.** Install a pinned `safe-c` release binary in a local or scratch environment and run `safec++ -fsyntax-only` (using the `compile_commands.json` flags from `build/configure.sh`) on six small, untrusted-input-facing translation units with minimal third-party coupling: `src/cpp/src/detail/fortran_records.cpp`, `src/cpp/src/detail/zlib_inflate.cpp`, `src/cpp/src/detail/gzip_deflate.cpp`, `src/cpp/src/detail/csg_parser.cpp`, `src/cpp/src/formats/stl.cpp`, and `src/cpp/src/formats/off.cpp` (plus `ply.cpp` if those pass). Tabulate per-file diagnostic counts grouped into real lifetime/bounds/aliasing defects (open §1 for any real bug found), straightforward ISO C++20 rewrites (`std::span`, range calls, avoiding raw pointer arithmetic), and friction with project abstractions (`NDArray`, `CellView`, `parallel_for`, `detail/fast_number.hpp`, `detail/byteswap.hpp`).
  - **3.30.2 Assess header annotations, ABI, and single-header compatibility.** Determine the minimal trusted-code surface (`[[gsl::Owner]]`, `[[gsl::Pointer]]`, `[[clang::lifetimebound]]`, or `__unsafe` guarded behind a macro that expands to nothing on GCC, stock Clang, MSVC, and Emscripten) needed for `NDArray`, `Mesh`, and `CellView` to let format readers compile cleanly under `safec++ -fsyntax-only`. Verify that GCC, stock Clang, MSVC, `tools/check_headers.py`, and `tools/amalgamate.sh --smoke` stay warning-free and ABI-identical (`abidiff` / `test_abi_layout.cpp`).
  - **3.30.3 Go/no-go decision and advisory CI wiring.** Record the measured table in [static analysis](../static_analysis.md) (in the pattern of the [clice spike](../static_analysis.md#clice-spike)). If the signal-to-noise ratio is positive and the `__unsafe` surface stays small (<5% of checked lines) without fighting `NDArray`, add an advisory `safecxx-check` job in `.github/workflows/weekly_quality.yml` running `safec++ -fsyntax-only` over an explicit opt-in allowlist of checked parser/detail files (pinned by release archive SHA-256 per 3.14.8) and grow the list incrementally as readers are hardened; otherwise decline adoption and record the measurements and reopen condition in [Non-goals and decisions taken](./non_goals.md).
- **Done when.** The six-unit measurement table and the go/no-go decision are recorded in [static analysis](../static_analysis.md), any real memory/lifetime bug surfaced during 3.30.1 is fixed with a regression test, and either the advisory weekly job is green on the allowlisted units or the decline is recorded in [Non-goals and decisions taken](./non_goals.md).

### 3.34 Automated release artifact smoke matrix **S** {#release-artifact-smoke}

`.github/workflows/cli.yml` builds static CLI binaries and native desktop GUI packages (`.AppImage` on Linux, `.dmg` on macOS, `.exe` on Windows) and smoke-tests them in `verify` and `verify-gui`.

- **State today.** `.github/workflows/cli.yml` builds and verifies the static CLI archives and the GUI packages of Linux x86_64, macOS arm64 and Windows x86_64, checks the SBOM against the CycloneDX schema and attaches an attested `SHA256SUMS.txt`. The Linux aarch64 GUI package was built and verified in all 18 finished runs of pull request #336; the Intel macOS one passes since its `cryptography` wheel links OpenSSL statically and `hdiutil` is retried when the disk image is busy (13 of 18 runs passed; those two causes account for the five that failed).
- **Key files.** `.github/workflows/cli.yml` (`build`, `verify`, `gui`, `verify-gui`, `release` jobs), `tools/gen_sbom.py`, `packages/python/meshioplusplus-gui/pyproject.toml`.
- **Steps.**
  - **3.34.1 Stop treating them as optional.** Take `linux-aarch64` and `macos-x86_64` out of the `continue-on-error` expressions of the `gui` and `verify-gui` jobs, make their files `required` in the `release` job, and add them to [Download](../download.md) and `tools/gen_gui_manifests.py` (the Homebrew cask is arm64 only). `macos-arm64` is optional too outside a `macos-only` run: decide whether it stays so. What the installers contain is 24.2.
- **Done when.** Every supported GUI architecture builds and passes its smoke test in `cli.yml`, with none of them allowed to fail.

### 3.35 CI that finishes {#ci-that-finishes}

A pull request learns little from a run that is cancelled before its jobs start, and `master` has not been green for a while, so a failure there says nothing new. Every other item waits on this one. **M**

- **State today.** Measured on 2 January 2027.
  - **`master`:** none of the last ten runs of `ci.yml` was green (six failures, four cancelled). The last complete one (`53144266845`) took 82 jobs, 3,093 runner-minutes (52 hours) and 10 hours from start to end; the two before, 2,584 and 2,777 minutes and 7 to 8 hours.
  - **Pull request #336:** twenty runs of `ci.yml`, 16 of them cancelled by the next push. Everything `needs: lint` and then waits for a runner for hours, so no job but `lint` had passed by then.
  - **The longest jobs:** Coverage (360 minutes: it met GitHub's limit of six hours; 262 when it last passed), the C++ API install (116 shared, 88 static), ASan and UBSan (77 to 114), OpenCASCADE (66 for each of two versions).
  - **The compiler cache does nothing.** In twelve jobs (`cpp-tests`, `cpp-sanitize`, `cpp-tsan`, `cpp-hardened`, `compiler-matrix`, `warnings`, `python-asan`, `narrowing`, `determinism`, `instructions`, `cpp-install`, `optional-readers`) the `ccache` step comes before `actions/checkout`. It restores the cache into `<workspace>/.ccache`, and checkout then logs *Deleting the contents of* the workspace. The logs of four such jobs in two `master` runs show 2 hits in 905 and 2 in 888 compilations.
- **Steps.** Cheapest first; each can land alone.
  - **3.35.1 A cache that works.** Put the `ccache` step after checkout, as `coverage` has it, and print the hit rate in the job's summary. Then give it to the seventeen jobs that compile without it (`occt`, `netgen`, `mmg`, `kokkos`, `cutcells`, `providers`, `plugins` and the others). Windows uses `sccache` with the Visual Studio generator, which ignores compiler launchers: try Ninja (*verify first*). Mind the repository's 10 GB of cache: some thirty caches of 300 MB nearly fill it, so the jobs that share flags share a key. **S**
  - **3.35.2 Stop runs nobody will read.** `cli`, `codeql`, `links`, `notebooks`, `packages` and `paper` have no `concurrency` group, so each push leaves the previous ones queueing for the same runners. Cancel only on pull requests: a release tag must never be cancelled. **XS**
  - **3.35.3 Run what a change can break.** `ci.yml` has no filter: a change to a page of documentation starts all 82 jobs. A first job that classifies the changed files, and an `if:` on the others. A required check that never reports blocks the merge, so the required jobs have to start and succeed at once, or be replaced by one *all required jobs* check that reads the others' results. `master`, tags and the weekly run always do everything. **S**
  - **3.35.4 Shorter long jobs.** Split coverage in C++ and two or three Python shards and merge the reports. Run `ctest` with `-j` where it is serial (`cpp-tests`, `cpp-sanitize`, `cpp-hardened`, `kokkos`) with one or two threads per test and a temporary directory each, as coverage already does with `tools/ci/private_tmpdir.sh`; a local run of 4,540 tests took 1,244 seconds one at a time. Then look at the slowest tests: 50 of some 5,000 take 63% of the time. **S**
  - **3.35.5 All of `lint` at once.** Its checks run in one sequence and the first failure hides the rest, which cost this branch several rounds of ten hours. Give each check `if: success() || failure()` after the installation, or a matrix. **XS**
  - **3.35.6 One way to install packages.** Removing the unused `packages.microsoft.com` source and `apt-get update` are copied in some 36 places with no retry, and a mirror that answers with nothing fails the job. A composite action beside `.github/actions/init-submodules`, with retries and a list of packages. **S**
  - **3.35.7 Scheduled runs that someone reads.** On the last three Wednesdays `boolean_corpus` was cancelled by its 240-minute limit, the weekly `codeblocks` by its 30, and two jobs of `weekly_quality` failed, without anybody noticing. Split the boolean sample in shards that fit, and let a failed or cancelled scheduled run open an issue, or update the one it opened. **S**
  - **3.35.8 A budget.** A table of the jobs with their minutes in [static analysis](../static_analysis.md), and what moves from every push to `master` or the week (one OpenCASCADE version, one of the two API installs, Kokkos). **S**
- **Also seen.** `test (macos-latest, 3.14)` was cancelled in two runs because no runner could be had (*The job was not acquired by Runner of type hosted even after multiple attempts*): that is GitHub's capacity, and a job that fails for it says nothing about the code.
- **Done when.** A pull request that changes code has all its results within three hours and one that changes a page within twenty minutes; the second run of a commit hits the cache above 90%; and five `master` runs in a row are green.

### 3.36 Local checks that match CI {#local-preflight}

Most of the red runs of January 2027 were not defects of the code but differences between the machine where a change was checked and CI, each found hours later. **S–M**

- **State today.** `pre-commit`, `justfile` and the commands of `AGENTS.md` each cover a part. What slipped through: another version of `uv` wrote other lock files; `flake8` without the bugbear plugin and `codespell` on fewer files than CI; warnings that only Clang or only GCC 13 gives; MSVC's C4702 (code that cannot be reached), LNK2038 (two runtimes in one library) and Git Bash rewriting `/Od` into a path, none of which Linux can show; expected messages that only the Emscripten job compares. Only one job builds with `-k 0`, so each `-Werror` run reports the first failing file. `git clang-format` runs out of memory on the 20 MB single header (3.39).
- **Steps.**
  - **3.36.1 One command.** `just preflight` (or `tools/preflight.py`) that runs the steps of the `lint` job, read from the same list the workflow uses, with the tools at CI's versions installed from `requirements/` into their own environment; only what the changed files need, all of it with `--all`. Every check reports, also after one fails. **S**
  - **3.36.2 Every warning at once.** `cmake --build … -- -k 0` in the `-Werror`, `warnings` and MSVC jobs, and a list of the distinct warnings in the summary. The command-line program is left out of the `-Werror` job because GCC 13 reports `-Wstringop-overflow` in `src/cpp/cli/json_out.hpp`, probably wrongly: settle it and build it too. **XS**
  - **3.36.3 Windows without Windows.** Try `clang-cl` with Microsoft's headers and libraries on Linux to compile the core and the C library: it gives many of MSVC's warnings and its linker rules, not C4702. Their licence decides whether it can run in CI or only on a developer's machine (*verify first*). If it cannot, a manual `workflow_dispatch` of the MSVC jobs alone is the second choice. **S**
  - **3.36.4 One toolchain image.** The container of the Linux jobs, published, so that `preflight` uses the compiler, `clang-format` and `valgrind` of CI. It would also let the instruction and allocation baselines be recorded anywhere. **M**
- **Done when.** A change that passes `preflight` passes `lint`, and a push that fails CI for a difference of tools is an entry in this item, not a routine.

### 3.37 Tests that silently do not run {#unexpected-skips}

A test that skips itself is green. A tree without HDF5 reported 4,547 passes while a CGNS test was broken, and a branch of the full WebAssembly smoke test had never run until a job first reached it. **S**

- **State today.** 72 `GTEST_SKIP` calls and some 1,300 places in `tests/python/` that skip for a missing library or program. `MESHIOPLUSPLUS_FAIL_ON_SKIP=1` (`tests/python/conftest.py`) turns every skip into a failure, and only the `crosscheck` job sets it. No other job says what it left out, but the GUI's, which runs `pytest -ra`.
- **Steps.**
  - **3.37.1 Say it.** Every test job writes its skips by reason in the job's summary, from `pytest`'s and `ctest`'s own reports. **XS**
  - **3.37.2 Expect it.** A list of allowed reasons per job in `tools/ci/expected_skips/`; `MESHIOPLUSPLUS_FAIL_ON_SKIP` also accepts such a file, and a reason that is not in it fails; the same for `ctest` from its JUnit output. Entries that no longer happen are reported. **S**
  - **3.37.3 Run everywhere once.** From the lists of all jobs together: a test that no job runs is an error. The tests that need a licence keep an entry that names their item of 2.2. **S**
- **Done when.** Removing HDF5 from a job that should have it turns that job red, and a table shows that every test runs in at least one.

### 3.38 Fuzz the two engines against each other {#differential-fuzzing}

Every format has two readers that must agree, which is the best oracle a fuzzer can have, and the fuzzers only look for crashes. **S**

- **State today.** `tools/fuzz/diff_engines.py` reads each file of a corpus with the C++ core and with its Python twin and lists those that one reads and the other refuses, or whose numbers of points and cells differ. No workflow and no test runs it. `fuzz.yml` keeps its corpora between weekly runs as artifacts. Two smaller debts of the same campaign: `show_finding` in `tools/fuzz/run_campaign.sh` prints the log from `ERROR: AddressSanitizer` or `libFuzzer` on, so a leak (`ERROR: LeakSanitizer`) or an uninitialised read (`MemorySanitizer`) shows its input and no stack; and a leak inside HDF5 (the name `H5Dopen2` duplicates, when the datatype behind it is corrupt) is suppressed in `tools/fuzz/lsan_libraries.supp`.
- **Steps.**
  - **3.38.1 The first report.** Run it over the kept corpora of every format with a twin; group the differences by message. Expect many where both are right in their own way. **S**
  - **3.38.2 Decide what equal means.** Either both refuse or both read; then the same points, blocks, data names and regions, with values compared by the digest of the metamorphic tests. Exceptions per format in a file, each with its reason. **S**
  - **3.38.3 Weekly.** A job after the campaign with that week's corpora; a new difference fails it and its input joins `tests/fuzz/regressions/`. A difference where one engine returns wrong values opens a [correctness debt](./01_correctness_debts.md). **S**
  - **3.38.4 Readable findings.** Match every sanitizer's first line in `show_finding`, and check that frames carry names (`llvm-symbolizer` in the job). **XS**
  - **3.38.5 Report the HDF5 leak** with its input to the HDF Group, and drop the suppression when the pinned version has the fix. **XS**
- **Done when.** The weekly job is green with a list of explained differences, and breaking one twin on purpose turns it red.

### 3.39 The single header in Git {#single-header-in-git}

`src/single_include/meshioplusplus/meshioplusplus.hpp` is 20 MB of generated text in the repository, rewritten by almost every change to the core. **S**

- **State today.** One branch rewrote it in 52 commits: 1.0 GB of text, about 300 MB of compressed objects in a local clone before Git packs them (packed deltas will be smaller: *verify first* with `git verify-pack` on a fresh clone). It makes every diff hard to read, conflicts on every merge, and stops `git clang-format`. CI already builds it and compiles with it. Who uses the committed copy: `README.md` and [single header](../single_header.md) (a link to the raw file), the xeus-cpp notebooks of `example/cpp/`, and `tests/python/test_amalgamate_closure.py`.
- **Decisions to take.**
  - Generate it in CI and attach it to each release, with a job artifact for every commit, and remove it from the tree: the option the numbers favour. What breaks is the raw link to `master` and `FetchContent` of the one file, which would point to the release instead.
  - Or keep it and update it only on `master` by a bot commit, so branches stop carrying it: nobody's link breaks and the history still grows, by one version per merge.
  - Or leave it, if the packed size turns out small.
  - Rewriting the past is out: it would change every commit identifier that this documentation and the changelog cite.
- **Steps.** (1) Measure the packed cost per rewrite; (2) decide; (3) change `tools/amalgamate.sh --check`, the `amalgamate` job, the notebooks, the two pages and the rule in `AGENTS.md` in one commit.
- **Done when.** The decision is recorded in the [non-goals](./non_goals.md) with its numbers, and the rule in `AGENTS.md` matches it.

---

[← Back to Roadmap overview](../roadmap.md)
