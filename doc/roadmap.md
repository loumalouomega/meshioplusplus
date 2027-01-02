# meshio++ roadmap

Status at time of writing: **v24.0.0** (unreleased), ABI 52. What ships is listed where it is documented rather than counted here, where counts went stale: the formats in [supported formats](./formats.md) and the [conformance matrix](./conformance.md), the operations in [architecture](./architecture.md#the-operations-layer), the language surfaces in the [C API](./c_api.md), [Fortran](./fortran.md), [Julia](./julia.md), [R](./r.md), [Octave / MATLAB](./octave.md), [Rust](./rust.md) and [WebAssembly](./wasm.md) pages.

This document lists what is *not* built. Nothing here duplicates shipped functionality; where a feature partially exists, the shipped half is named and the gap is stated explicitly. Release history lives in [`CHANGELOG.md`](https://github.com/loumalouomega/meshioplusplus/blob/master/CHANGELOG.md), not here.

Effort key: **XS** = hours, **S** = days, **M** = a couple of weeks, **L** = a month or more, **XL** = a project in its own right. An item names a **probe** — the failing test that proves the gap — wherever one is cheap.

## Sections at a glance

| Section | Focus | Details |
| --- | --- | --- |
| [1. Correctness debts](#correctness-debts) | Data loss, refusals, controls that do nothing | [01_correctness_debts.md](./roadmap_details/01_correctness_debts.md) |
| [2. Format reach](#format-reach) | Licensed verification, format depth, files still to check | [02_format_reach.md](./roadmap_details/02_format_reach.md) |
| [3. Quality of implementation](#quality-of-implementation) | A CI that finishes, fuzzing, coverage, determinism, static analysis | [03_quality_of_implementation.md](./roadmap_details/03_quality_of_implementation.md) |
| [4. Ecosystem reach](#ecosystem-reach) | Registries, packaging, hosted MCP | [04_ecosystem_reach.md](./roadmap_details/04_ecosystem_reach.md) |
| [5. Performance](#performance) | Lost speed-ups, ASCII decks, sparse solves, rows without a measurement | [05_performance.md](./roadmap_details/05_performance.md) |
| [7. SonarCloud findings](#sonarcloud-findings) | The quality gate and the checks `master` requires | [07_sonarcloud.md](./roadmap_details/07_sonarcloud.md) |
| [14. The paper](#paper) | Decisions, final runs, review and submission | [14_paper.md](./roadmap_details/14_paper.md) |
| [24. Desktop GUI](#desktop-gui) | What the window lacks or makes its user wait for | [24_desktop_gui.md](./roadmap_details/24_desktop_gui.md) |
| [25. Mesh workflows](#mesh-workflows) | Cached pipelines, decks in editors, meshes in Git | [25_mesh_workflows.md](./roadmap_details/25_mesh_workflows.md) |

## How this file works

Open items are numbered stably (`section.item.subitem`), carry an effort badge (`XS`/`S`/`M`/`L`/`XL`), and link to their full specifications in `doc/roadmap_details/`. Closed items are removed and recorded in `tools/roadmap_retired.txt`. See [How this file works & landing checklists](./roadmap_details/guide_and_checklists.md) for full rules and Checklists F/O.

### Landing checklists {#landing-checklists}

See [Checklist F (formats) and Checklist O (operations)](./roadmap_details/guide_and_checklists.md#landing-checklists).

---

## The map

![The roadmap at a glance: open items grouped by section, shaded by effort, with dependency arrows and the items that need a design pass or a research spike first](/diagrams/roadmap_map.svg)

---

## 1. Correctness debts {#correctness-debts}

Full context, code anchors, and probes: [01_correctness_debts.md](./roadmap_details/01_correctness_debts.md).

### 1.1 Ansys `.rst` records flagged both bit-sparse and windowed-sparse are refused, not yet decoded **M**

- **State today.** `src/cpp/src/formats/ansys_rst.cpp` defines `kRstBsparse = 0x08` and `kRstWsparse = 0x10` (lines 67–68), and `RstFile::Record` (lines 118–120) throws `ReadError` when `(flags & kRstBsparse) && (flags & kRstWsparse)` right after the zlib check (`kRstZlib = 0x20`); `src/python/meshioplusplus/ansys_rst/_ansys_rst.py` (`_Reader.record`) mirrors the refusal.
- **Steps.**
  - **1.1.2 Decode it.** Add a reproducible probe helper `contrib/ansys_dpf/dump_sparse_records.py` (run once on the licensed DPF host from 2.2.3): iterate `ansys.dpf.core.examples`, scan every `.rst` file's 64-bit record headers for `(flags & 0x18) == 0x18`, record the file SHA-256, record word offset, uncompressed payload length `n_total`, raw payload words (after optional `kRstZlib` inflation), and the dense nodal/elemental vector returned by `ansys.dpf.core.Model(path).results` for the corresponding result pointer.
- **Done when.** Both engines decode the synthesized clean-room fixture and all three DPF example files to bit-exact parity (`max |Δ| == 0`) with DPF's dense arrays… ([Details →](./roadmap_details/01_correctness_debts.md#ansys-rst-both-sparse))

### 1.4 Desktop GUI controls that do nothing or fail **S** {#gui-controls-that-fail}

- **State today.** The Pipeline Graph offers 5 of 141 steps, because it looks for `"name"` in a file whose steps are keyed `"op"`. JSON pipeline macros and Netgen layers start `sys.executable` as a Python, which in the installed program is the program itself (*verify first*). Display groups are stored and never drawn. Old revisions are written to temporary files that are never deleted, while the same meshes stay in memory. About a dozen docks run outside the log the documentation promises.
- **Steps.** (1) Read `"op"` and test the number of steps offered; (2) a hidden mode of the packaged program that runs the command line or the Netgen worker, tried in `verify-gui`; (3) draw the groups from `layers.visible_cell_indices`; (4) one owner for the old meshes, and directories that are deleted; (5) correct the page until 24.1 closes.
- **Done when.** Each step has a test that fails on today's code, and the packaged program runs a JSON macro in CI. ([Details →](./roadmap_details/01_correctness_debts.md#gui-controls-that-fail))

---

## 2. Format reach {#format-reach}

Full context, code anchors, and probes: [02_format_reach.md](./roadmap_details/02_format_reach.md).

### 2.1 Open verification items before coding

#### 2.1.1 Every link and call marked † or taken from a reference **S**

- **State today.** The bibliographic entries of the specification index were re-checked by search on 10 December 2026 (see its legend).
- **Steps.**
  - **2.1.1.1 Open the portal links in a browser.** For each † row of the [specification index](#specification-index), open the link, remove the † if the page says what the row claims, correct the link if it moved, and keep the † otherwise.
  - **2.1.1.2 Re-check the policy rows at submission time.** The arXiv, JOSS and journal rows of §14 change; they are checked when 14.7 starts, not before.
  - **2.1.1.3 Close the two vendor calls with 2.2.4 and 2.2.5.** `femap.feFileWriteNeutral(` in `contrib/femap/export_neutral.py` and `$!READDATASET` in `contrib/tecplot/szplt_to_plt.mcr` are confirmed by those licensed…
- **Done when.** `grep -rn "†" doc` returns only the legends. **S** ([Details →](./roadmap_details/02_format_reach.md#links-to-check))

### 2.2 Awaiting a licensed run {#awaiting-a-licensed-run}

- **2.2.1 Abaqus `.odb`.** Abaqus 2020 or later (its `abaqus python`, whose bundled numpy the script needs; 2023 and before run Python 2.7, 2024 and later Python 3).
- **2.2.2 Marc `.t16`.** Marc/Mentat 2020 or later with PyPost (`py_post`, run with Mentat's Python).
- **2.2.3 Ansys results via PyDPF.** A DPF Server (Ansys 2021 R1 or later, or the standalone DPF Server 2024 R2 or later) and `pip install ansys-dpf-core pyvista meshioplusplus[h5py]`.
- **2.2.4 Femap `.modfem`.** Femap 2301 or later on Windows, and `pip install pywin32`.
- **2.2.5 Tecplot `.szplt`.** Tecplot 360 2023 or later, and `pip install pytecplot`.
- **2.2.6 Tecplot.** A `.plt` written by `preplot` from the ASCII fixtures (`#!TDV112`), read identically to its `.dat`, and the `.plt` meshio++ now writes opened in Tecplot or checked by…
- **2.2.7 Femap.** Element (404) and group (408) records written by Femap 10 and by 12 or later (the public 2401 files hold none); the slot layout of the 13-node pyramid (topology 19); a file…
- **2.2.8 Patran.** A neutral file exported by ANSA or HyperMesh.
- **2.2.9 Abaqus `.fil`.** A binary run with shells and C3D20R, checked against its `.dat` printout (the truss run TenBarArea is checked), with `ip_to_points` on a C3D8 run checked against the…
- **2.2.10 Radioss.** Animation files of the layouts before OpenRadioss (magic numbers `0x5426` to `0x542B`): neither OpenRadioss's tools nor its readers document them.
- **2.2.11 Marc.** A run of Marc itself, including on a deck or a `.t19` post file (a remeshing series included) meshio++ writes (`SIZING`'s fields, one type per `ELEMENTS` line, and the shell…
- **2.2.12 Ansys `.rst`.** A file written with `/FCOMP,RST,1` or higher (zlib records): `detail/zlib_inflate` is ready, the record framing needs a sample.
- **2.2.13 LS-DYNA.** A family from LS-DYNA with adaptive remeshing (`NADAPT`), the `d3thdt` time-history database, the cubic and bubble solids (21P, 15T, 20T, 40P, 64), airbag particles and rigid…
- **2.2.14 Nastran OP2.** Random element tables, complex SORT2 nodal tables, CBUSH and CGAP forces, CBUSH real stresses, and NX's solid types 300–303 (read from pyNastran's layouts; no sample).
- **2.2.16 FEBio `.xplt`.** FEBio Studio or `febio4` opening a file meshio++ wrote: the remeshed series (a mesh section per remeshed step), surfaces with per-surface-node variables, and the compressed…
- **2.2.17 Nastran HDF5.** MSC's own post-processors (Patran, Simcenter) reading a file meshio++ wrote: its tables follow the column sets of the six MSC Nastran 2020 files, but the `CBUSH`, `CGAP`…
- **2.2.19 Fluent.** Fluent opening the `.cas`/`.dat` and `.cas.h5`/`.dat.h5` pairs meshio++ writes, with the solution of the data file and an array of a name Fluent does not know; VTK's two Fluent readers check the layout today.
| Item | Script or reader | Version recorded in | Stand-in or existing test |
| --- | --- | --- | --- |
| 2.2.1 | `contrib/abaqus_odb/odb_to_vtu.py` (with `contrib/common/mio_vtu_series.py`) | [route](./routes/abaqus_odb.md) *Checked against* | `test_contrib_routes.py::test_abaqus_odb_route`, `::test_abaqus_element_table`; compare with `test_abaqus_fil.py` |
| 2.2.2 | `contrib/marc_t16/t16_to_vtu.py` | [route](./routes/marc_t16.md) *Checked against* | `::test_marc_t16_route` (the `_PyPost` stand-in) |
| 2.2.3 | `contrib/ansys_dpf/rst_to_vtkhdf.py` | [route](./routes/ansys_dpf.md) *Checked against* | `::test_ansys_dpf_route` |
| 2.2.4 | `contrib/femap/export_neutral.py` | [route](./routes/femap_modfem.md): *add* the section | `::test_femap_route_calls` |
| 2.2.5 | `contrib/tecplot/szplt_to_plt.py` and `.mcr`; TecIO paths of `tecplot.cpp` | [route](./routes/tecplot_szplt.md): *add* the section; [szplt](./formats/szplt.md) | `::test_tecplot_route_calls`; `test_szplt.py`, `test_szplt.cpp` |
| 2.2.6 | `tecplot.cpp` | [Tecplot](./formats/tecplot.md) *Older versions* | `test_tecplot_plt.py`, `test_tecplot_plt.cpp`; `tools/gen_tecplot_plt_fixtures.py` |
| 2.2.7 | `femap.cpp` | [Femap](./formats/femap.md) *Verification* | `test_femap.py`, `test_femap.cpp`; `tools/gen_femap_fixtures.py` |
| 2.2.8 | `patran.cpp` | [Patran](./formats/patran.md): *add* a *Verification* section | `test_patran.py` |
| 2.2.9 | `abaqus_fil.cpp` | [Abaqus `.fil`](./formats/abaqus_fil.md) *Validation* | `test_abaqus_fil.py`, `test_abaqus_fil_write.py` |
| 2.2.10 | `radioss_anim.cpp`, `radioss_th.cpp` | [animation](./formats/radioss_anim.md) *Validation*, [time history](./formats/radioss_th.md) *Verification* | `test_radioss_anim.py` |
| 2.2.11 | `marc.cpp` | [Marc](./formats/marc.md) *Validation* and *Not read* | `test_marc.py`, `test_marc.cpp`; `tools/gen_marc_fixtures.py` |
| 2.2.12 | `ansys_rst.cpp` (the zlib refusal is at lines 112–113) | [Ansys `.rst`](./formats/ansys_rst.md) *Not read* and *Notes* | `test_ansys_rst.py`; `tools/gen_ansys_rst_reference.py` |
| 2.2.13 | `lsdyna_d3plot.cpp`, `lsdyna_binout.cpp` (no `d3thdt` reader exists) | [d3plot](./formats/lsdyna_d3plot.md) *What is not read* and *Verification*; [binout](./formats/lsdyna_binout.md) *Verification* | `test_lsdyna_d3plot.py`; `tools/gen_d3plot_reference.py` |
| 2.2.14 | `nastran_op2.cpp` | [OP2](./formats/nastran_op2.md) *Verification* | `test_nastran_op2.py`, `test_nastran_op2_write.py` |
| 2.2.16 | `xplt.cpp` | [FEBio](./formats/xplt.md) *Notes* | `test_xplt.py` |
| 2.2.17 | `nastran_h5.cpp` | [Nastran HDF5](./formats/nastran_h5.md) *Verification* | `test_nastran_h5.py` |
| 2.2.19 | `ansys.cpp`, `fluent_h5.cpp` | [Fluent](./formats/ansys.md) *Notes*, [Fluent HDF5](./formats/fluent_h5.md) *Test data and compatibility* | `test_ansys.py`, `test_fluent_h5.py` |

Full context and probes: [Details →](./roadmap_details/02_format_reach.md#awaiting-a-licensed-run).

### 2.3 Depth in formats already read {#format-depth}

#### 2.3.3 EnSight Gold **XS**

- **State today.** `ensight.cpp` / `ensight/_ensight.py`. Read and written in both engines: several parts, transient geometry, structured `block` parts, complex variables, a time set per variable, and `measured:` particles in ASCII, C binary and Fortran binary. The readers were checked against VTK's on its sample files, and the binary measured layout against its documentation only.
- **Steps.**
  - **2.3.3.5 Measured binary verification.** Verify the C-binary (`80`-char header + `int32` count + `[id, x, y, z]` vs planar `[x..][y..][z..]`) and Fortran-record particle file layout against a binary `measured:` file written by Ansys EnSight itself.
- **Done when.** An EnSight-written binary particle case reads identically to its ASCII export. ([Details →](./roadmap_details/02_format_reach.md#ensight-gold))

### 2.4 New formats {#new-formats}

#### 2.4.3 Coastal and ocean meshes **XS**

- **State today.** `formats/adcirc.cpp`, `formats/ugrid_nc.cpp` and `formats/selafin.cpp` with their Python twins read and write meshes, nodal and elemental fields and time series, tested on inline-built files (`tests/python/test_adcirc.py`, `test_ugrid_nc.py`, `test_selafin.py`).
- **Steps.**
  - **2.4.3.3 ADCIRC: verify.** Test `adcirc` on ADCIRC's public quarter-annular tidal harbour benchmark (`fort.14`, `fort.63`, `fort.64`), and verify NetCDF `fort.63.nc` delegates cleanly through `ugrid_nc`.
  - **2.4.3.4 TELEMAC-3D Selafin: elevations.** Read a 3-D file that holds `ELEVATION Z`, as a TELEMAC-3D run writes by default. The one real 3-D file checked (four planes, six steps) holds the two velocities only, so the elevations are checked on inline-built files; `MDAL` refuses 3-D ones.
- **Done when.** ADCIRC's quarter-annular files read in both engines (`test_adcirc.py`, `MESHIOPLUSPLUS_STRICT_CORE=1`), and a TELEMAC-3D `selafin` file reads with its prisms at the elevations of the chosen step. ([Details →](./roadmap_details/02_format_reach.md#coastal-and-ocean-meshes))

#### 2.4.7 OpenVDB (`.vdb`): first release of the wheels **XS**

- **State today.** `wheels.yml` builds, tests and, on a tag, publishes `meshioplusplus-openvdb` with OpenVDB, oneTBB, Blosc and zlib linked statically from pinned sources; the Linux wheel was tested locally, the job has not run. Written volumes open in Blender 4.2 and 5.3 ([OpenVDB](./formats/openvdb.md#checks)).
- **Steps.** (1) Run `wheels.yml` and fix what macOS and Windows turn up; (2) register the PyPI trusted publisher (environment `pypi-openvdb`), a repository owner's step; (3) after the first release, name it in the `addons` extra and the `Dockerfile`.
- **Done when.** `pip install "meshioplusplus[addons]"` installs `meshioplusplus-openvdb` from PyPI on Linux, macOS and Windows. ([Details →](./roadmap_details/02_format_reach.md#openvdb-first-release))

#### 2.4.9 Nek5000 `.re2` files of version `#v004` **S**

- **State today.** Both engines read `.re2` meshes that begin with `#v002` or `#v004` and write `#v002`, whose values are already in double precision. PyFR and the rest of Nek5000 are checked against the solvers' own files and exporters ([PyFR](./formats/pyfr.md#checks), [Nek5000](./formats/nek5000.md)). No public file or specification with `#v004` was found: its reader follows what was described of it.
- **Steps.** Get a `.re2` with `#v004` from a Nek5000 or NekRS user, or read the layout from the solver's source; correct `_read_re2` and its C++ twin; write it too if a solver needs it.
- **Done when.** A `#v004` file from Nek5000 reads in both engines to the mesh of its `#v002` twin. ([Details →](./roadmap_details/02_format_reach.md#nek5000-re2-v004))

---

## 3. Quality of implementation {#quality-of-implementation}

Full context, code anchors, and probes: [03_quality_of_implementation.md](./roadmap_details/03_quality_of_implementation.md).

### 3.1 OSS-Fuzz submission **S**

- **State today.** The maintainer's Google-account contact is confirmed, the submission files pass OSS-Fuzz's presubmit checks, and the helper-container image and external-engine ASan build pass.
- **Steps.**
  - **3.1.1** In a checkout of `google/oss-fuzz` with the four files under `projects/meshioplusplus/`: run `python3 infra/helper.py build_image meshioplusplus`, then…
  - **3.1.2** Run `build_fuzzers --clean --sanitizer coverage`, unpack one seed corpus, run…
  - **3.1.4** Open the pull request in `google/oss-fuzz`, answer review, and replace the command block in [Fuzzing](./fuzzing.md#oss-fuzz) with the record of what ran…
- **Done when.** The project builds on oss-fuzz.com and its first reports arrive. ([Details →](./roadmap_details/03_quality_of_implementation.md#oss-fuzz-submission))

### 3.3 The meshing corpora: sources and first numbers **S**

- **State today.** `tools/cad_corpus.py` and `tools/tet_corpus.py` fetch, measure and (`--record`) hash their archives; `.github/workflows/cad_corpus.yml` and `tet_corpus.yml` run them weekly and are green, and `fetch_https` takes `archive: "7z"`. The CAD manifest holds no NIST or ABC source yet.
- **Steps.**
  - **3.3.1 NIST MBE PMI CTC/FTC archives.** Record the downloaded archive SHA-256 hashes from a scheduled `cad_corpus.yml` run (`tools/cad_corpus.py fetch --record`) and commit them to the CAD…
  - **3.3.2 ABC chunk sample.** Record the SHA-256 hashes of the selected ABC STEP chunk from a scheduled `cad_corpus.yml` run and commit them to the manifest.
- **Done when.** The CAD corpus manifest names the NIST and ABC sources with pinned SHA-256 hashes and `cad_corpus.yml` stays green. ([Details →](./roadmap_details/03_quality_of_implementation.md#meshing-corpora))

### 3.5 Clang-Tidy beyond includes **XS** {#clang-tidy}

- **State today.** Every check of `.clang-tidy` is clean on the three mesh backends ([static analysis](./static_analysis.md#clang-tidy)): `tidy-diff` in `.github/workflows/ci.yml` gates changed lines and `tidy-report` reads the whole tree on `master`.
- **Steps.**
  - **3.5.3** *(Repo admin)* Mark `tidy-diff` as a required status check in GitHub branch-protection settings for `master`, in the visit that 7.4 lists.
- **Done when.** `tidy-diff` is required on `master`, and `Clang-Tidy (full report)`, which failed on its last three `master` runs, is green there. ([Details →](./roadmap_details/03_quality_of_implementation.md#clang-tidy))

### 3.10 More analyzers, triaged once **S**

- **State today.** `.github/workflows/codeql.yml` runs CodeQL, `.github/workflows/weekly_quality.yml` runs GCC `-fanalyzer`, `src/cpp/src/detail/thread_annotations.hpp` carries the thread-safety annotations, and [static analysis](./static_analysis.md#rule-family-ownership) has the rule-family table.
- **Steps.**
  - **3.10.1 Read the alerts.** With a token that has `security-events: read`, run `gh api 'repos/loumalouomega/meshioplusplus/code-scanning/alerts?state=open&severity=high'` and list…
  - **3.10.2 Triage once.** Fix each high-severity alert, or dismiss it in the Security tab with a stated reason; add the reason beside the rule family in [static…
  - **3.10.3 Require it.** *(Repo admin)* Add the CodeQL check to `master`'s branch-protection rules, in the visit that 7.4 lists.
- **Done when.** Zero high-severity CodeQL alerts are confirmed in the repository Security tab and CodeQL is marked as a required status check in GitHub branch-protection settings. ([Details →](./roadmap_details/03_quality_of_implementation.md#more-analyzers))

### 3.11 Coverage and test depth **S**

- **3.11.4 Examples that run.** The Python, Julia, R, Octave and C++ notebook jobs of `.github/workflows/notebooks.yml`, the xeus-cpp ones included, have finished green. Left: the `codeblocks` job (`pytest --codeblocks README.md doc/`, 279 pages and some 630 blocks), which its 30-minute limit has cancelled every time: time the blocks, split the pages over several jobs, then set the limit and fix the drift it shows. **S**
- **3.11.5 Low-coverage production hotspots ranked by SonarCloud.** The six files (`_vtx.py`, `_abaqus.py`, `_vtkhdf.py`, `external_mesher.cpp`, `measure.cpp`, `pipeline.cpp`) have tests for what was uncovered, every pipeline step runs in both engines (`tests/python/test_pipeline_every_step.py`), and the coverage job installs the libraries whose tests it skipped (ADIOS2, nibabel, pye57 and others). Left: confirm at least 80% on each in SonarCloud after a `master` scan. **S**

Full context and probes: [Details →](./roadmap_details/03_quality_of_implementation.md#coverage-and-test-depth).

### 3.14 Supply chain **S**

- **State today.** `SECURITY.md`, `.github/dependabot.yml`, SHA-pinned actions, `.github/workflows/scorecard.yml`, the weekly `deps-pins-check`, build-provenance attestation, `tools/gen_sbom.py` (CycloneDX), `REUSE.toml`, `LICENSES/`, an SPDX line in every installed header and `reuse lint` in the `lint` job are in place.
- **Steps.**
  - **3.14.8 Hash-pinned Python and npm installs in CI.** Every `pip install` and `npm` step of the workflows installs from a hash-locked file, the wheels' build requirements included ([locked CI requirements](./static_analysis.md#locked-ci-requirements)), checked here by resolving each lock for its platforms and Python versions. The `cli`, `wasm`, `packages`, `notebooks` and `fuzz` workflows have run with them; compile a lock with the `uv` CI uses, because another version writes other markers. Left: a complete `ci.yml` run with them, and what Scorecard still reports on `master` afterwards (it may flag the installs of the project's own checkout, `pip install --no-deps .`, which have nothing to hash).
- **Done when.** `PinnedDependenciesID` has no open alert. ([Details →](./roadmap_details/03_quality_of_implementation.md#supply-chain))

### 3.15 The platform matrix **S**

- **3.15.3 Big-endian.** The C++ tests pass on s390x under `qemu-s390x`; the weekly job that repeats them was cut down after its previous form was cancelled at 90 minutes. Left: its first scheduled run, inside that limit. **S**

Full context and probes: [Details →](./roadmap_details/03_quality_of_implementation.md#platform-matrix).

### 3.16 Documentation checks **S**

- **3.16.1 Links.** `.github/workflows/links.yml` runs `lychee` on docs and is green. Left: make it required, which needs a workflow that always starts (3.35.3, 7.4). **S**

Full context and probes: [Details →](./roadmap_details/03_quality_of_implementation.md#documentation-checks).

### 3.22 The `kahip` wheels from 3.27 on mostly need AVX-512 **S** {#kahip-327}

- **State today.** The `kahip` extra and the `kahip` job of `.github/workflows/ci.yml` hold the wheel below 3.27. Each release's `cp312` `manylinux` x86-64 wheel was imported and partitioned a small graph on an emulated Haswell (`qemu-x86_64 -cpu Haswell`, December 2026): 3.25, 3.26 and 3.28 work; 3.27 and 3.29 to 3.33 die with an illegal instruction. Their disassembly holds AVX-512 instructions, in 3.31 and 3.33 on `xmm`/`ymm` registers with mask registers only, so a count of `zmm` alone misses them.
- **Steps.**
  - **3.22.3 Report it upstream.** File the evidence at `KaHIP/KaHIP`.
  - **3.22.4 Lift the bound.** Once a release ships baseline x86-64 wheels, raise the bound in `pyproject.toml` and `ci.yml` together. Drop the `kahip` ignore rule of `.github/dependabot.yml`, which stops Dependabot from proposing the bump until then.
- **Done when.** A release newer than 3.28 imports and partitions on a CPU without AVX-512, and both bounds allow it. ([Details →](./roadmap_details/03_quality_of_implementation.md#kahip-327))

### 3.27 Operation digests on macOS and Windows **S** {#cross-isa-determinism}

- **State today.** `tools/compare_digests.py` compares two runs of `meshioplusplus_bench_ops --hash --canonical --dump`, and `weekly_quality.yml` compares x86-64 with aarch64 on Linux. MSVC builds rely on `/fp:precise`, and no digest from macOS or Windows exists.
- **Steps.**
  - **3.27.2 Digests of Apple Clang and MSVC.** The advisory `platform-digests` and `platform-differences` jobs of `weekly_quality.yml` hash tier S on `macos-15` and `windows-2025` and compare each with the Linux run of its architecture, in the run's summary; they have not run yet. Left: read the first comparison, explain every differing row that does not call the maths library, record the counts in [Benchmarks](./benchmarks.md#across-architectures), and then require the rows that should be equal (a list per platform, as `benchmark/arch_rows.txt` is).
  - **3.27.3 The mesh backends.** The comparison of MESHIO, NATIVE and KRATOS in the same workflow failed on 27 December 2026. Read which rows differ, and see that the first run after the merge passes: an output that depends on the mesh backend is a correctness debt.
- **Done when.** Every tier S row that differs on macOS or Windows is explained by a maths function, the three mesh backends agree, and the result is in the benchmarks page. ([Details →](./roadmap_details/03_quality_of_implementation.md#cross-isa-determinism))

### 3.30 Compile-time memory-safety spike with Safe C++ (`safec++ -fsyntax-only`) **S** {#safe-cxx-spike}

- **State today.** No `safec++` or `safecc` invocation exists in `tools/` or `.github/workflows/`.
- **Steps.**
  - **3.30.1 Measure check-only feasibility on self-contained parser and detail units.** Install a pinned `safe-c` release binary in a local or scratch environment and run `safec++ -fsyntax-only` (using the `compile_commands.json` flags from `build/configure.sh`) on six small, untrusted-input-facing translation units with minimal third-party coupling: `src/cpp/src/detail/fortran_records.cpp`, `src/cpp/src/detail/zlib_inflate.cpp`, `src/cpp/src/detail/gzip_deflate.cpp`, `src/cpp/src/detail/csg_parser.cpp`, `src/cpp/src/formats/stl.cpp`, and `src/cpp/src/formats/off.cpp` (plus `ply.cpp` if those pass).
  - **3.30.2 Assess header annotations, ABI, and single-header compatibility.** Determine the minimal trusted-code surface (`[[gsl::Owner]]`, `[[gsl::Pointer]]`, `[[clang::lifetimebound]]`, or `__unsafe` guarded behind a macro that expands to nothing on GCC, stock Clang, MSVC, and Emscripten) needed for `NDArray`, `Mesh`, and `CellView` to let format readers compile cleanly under `safec++ -fsyntax-only`.
  - **3.30.3 Go/no-go decision and advisory CI wiring.** Record the measured table in [static analysis](./static_analysis.md) (in the pattern of the [clice spike](./static_analysis.md#clice-spike)).
- **Done when.** The six-unit measurement table and the go/no-go decision are recorded in [static analysis](./static_analysis.md), any real memory/lifetime bug surfaced during 3.30.1 is fixed with a… ([Details →](./roadmap_details/03_quality_of_implementation.md#safe-cxx-spike))

### 3.34 Automated release artifact smoke matrix **S** {#release-artifact-smoke}

- **State today.** `.github/workflows/cli.yml` builds and verifies the static CLI archives and the GUI packages of Linux x86_64, macOS arm64 and Windows x86_64, checks the SBOM against the CycloneDX schema and attaches an attested `SHA256SUMS.txt`. The Linux aarch64 GUI package passed in all 18 of its runs, and the Intel macOS one passes since OpenSSL is linked statically and the disk image step is retried.
- **Steps.**
  - **3.34.1 Stop treating them as optional.** Take `linux-aarch64` and `macos-x86_64` out of `continue-on-error` in the `gui` and `verify-gui` jobs of `.github/workflows/cli.yml`, make their files `required` in the `release` job, and add them to [Download](./download.md) and `tools/gen_gui_manifests.py` (the Homebrew cask is arm64 only).
- **Done when.** Every supported GUI architecture builds and passes its smoke test in `cli.yml`, with none of them allowed to fail. ([Details →](./roadmap_details/03_quality_of_implementation.md#release-artifact-smoke))

### 3.35 CI that finishes **M** {#ci-that-finishes}

- **State today.** On 2 January 2027 none of the last ten `ci.yml` runs on `master` was green, and a complete one takes 82 jobs, about 52 hours of runners and 7 to 10 hours from start to end. On pull request #336 the next push cancelled 16 of 20 runs before anything but `lint` had passed. In twelve jobs the compiler cache is restored before `actions/checkout`, which then deletes it: 2 hits in some 900 compilations.
- **Steps.** (1) `ccache` after checkout, then in the seventeen jobs that compile without it; (2) a `concurrency` group for the six pull request workflows that lack one; (3) a first job that decides what a change can break, with the required checks still reporting; (4) coverage in shards, since it met the limit of six hours, and `ctest -j` where it is serial; (5) every check of `lint` reported after one fails; (6) one `apt` action with retries in place of some 36 copies; (7) scheduled runs that fit their limit and open an issue when they fail: `boolean_corpus` was cancelled three weeks running without anybody noticing; (8) a table of minutes, and what moves from each push to the week.
- **Done when.** A change to the code has all its results within three hours and a change to a page within twenty minutes, a second run of a commit hits the cache above 90%, and five `master` runs in a row are green. ([Details →](./roadmap_details/03_quality_of_implementation.md#ci-that-finishes))

### 3.36 Local checks that match CI **S–M** {#local-preflight}

- **State today.** Most red runs of January 2027 were differences between the machine where a change was checked and CI: another `uv`, `flake8` without its plugin, warnings of one compiler only, and MSVC, which Linux cannot run. Only one job builds with `-k 0`, so each `-Werror` run reports the first failing file.
- **Steps.** (1) `just preflight`: the steps of `lint` with CI's pinned tools, all reported; (2) `-k 0` in every job that makes warnings errors, with the distinct warnings in the summary; (3) try `clang-cl` on Linux for part of what MSVC reports (*verify first*, its headers' licence included); (4) the Linux jobs' container, published.
- **Done when.** A change that passes `preflight` passes `lint`. ([Details →](./roadmap_details/03_quality_of_implementation.md#local-preflight))

### 3.37 Tests that silently do not run **S** {#unexpected-skips}

- **State today.** A skipped test is green: a tree without HDF5 reported 4,547 passes while a CGNS test was broken. There are 72 `GTEST_SKIP` calls and some 1,300 places in `tests/python/` that skip; `MESHIOPLUSPLUS_FAIL_ON_SKIP=1` turns them into failures and only the `crosscheck` job sets it.
- **Steps.** (1) Every test job writes its skips by reason in its summary; (2) a list of the reasons each job may have, and a failure for any other; (3) from all jobs together, an error for a test that none of them runs.
- **Done when.** Removing HDF5 from a job that should have it turns that job red. ([Details →](./roadmap_details/03_quality_of_implementation.md#unexpected-skips))

### 3.38 Fuzz the two engines against each other **S** {#differential-fuzzing}

- **State today.** Every format has two readers that must agree, and the fuzzers only look for crashes. `tools/fuzz/diff_engines.py` compares the two over a corpus; no workflow and no test runs it, although `fuzz.yml` keeps its corpora. The campaign's log shows no stack for a leak or an uninitialised read, and a leak inside HDF5 is suppressed rather than reported.
- **Steps.** (1) Run it once over the kept corpora and group the differences; (2) decide what equal means, with exceptions per format; (3) a weekly job whose new differences become regression inputs; (4) print every sanitizer's stack; (5) report the HDF5 leak.
- **Done when.** The weekly job is green with a list of explained differences, and breaking one twin on purpose turns it red. ([Details →](./roadmap_details/03_quality_of_implementation.md#differential-fuzzing))

### 3.39 The single header in Git **S** {#single-header-in-git}

- **State today.** `src/single_include/meshioplusplus/meshioplusplus.hpp` is 20 MB of generated text that almost every change to the core rewrites: 52 commits of one branch, about 300 MB of objects before packing. It conflicts on every merge and stops `git clang-format`.
- **Steps.** (1) Measure its packed size in a fresh clone; (2) decide: generate it for each release and remove it from the tree (what the numbers favour), let a bot update it on `master` only, or leave it; (3) move the `README.md` link, the xeus-cpp notebooks and the `AGENTS.md` rule with the decision. History is not rewritten.
- **Done when.** The decision is in the non-goals with its numbers, and the rule in `AGENTS.md` matches it. ([Details →](./roadmap_details/03_quality_of_implementation.md#single-header-in-git))

---

## 4. Ecosystem reach {#ecosystem-reach}

Full context, code anchors, and probes: [04_ecosystem_reach.md](./roadmap_details/04_ecosystem_reach.md).

### 4.1 Registration and distribution **M**

| Item | Target | Status today |
| --- | --- | --- |
| 4.1.1 | conda-forge | The recipe is in the tree and built by CI; not submitted. |
| 4.1.2 | CRAN | The package can install the C library of a release; CRAN itself needs a decision. **M** |
| 4.1.3 | Julia General, with a JLL | Not registered; the recipe of its binary package is written for each release, and no BinaryBuilder has run it. **M** |
| 4.1.4 | Blender Extensions Platform | Zips built and attached to every release; only the listing remains. |
| 4.1.5 | ConanCenter, the vcpkg registry | The files for both are written for each release; not submitted. |
| 4.1.6 | A ParaView plugin index | Bundles ship on every release and load in Kitware's binaries; only a listing remains. |
| 4.1.7 | Homebrew, nixpkgs, winget, Scoop | A flake is in the tree and the other three's files are written for each release; no tap or bucket exists and nothing is submitted. |
| 4.1.9 | Octave Packages index, MATLAB File Exchange | Releases carry the package file and the index's entry; not listed yet. |
| 4.1.10 | MCP registries and hosted directories (Glama, the official MCP Registry, Smithery, Docker) | Prepared; [4.18](#hosted-mcp). |
- **4.1.1 conda-forge.** `packages/conda/recipe.yaml` (outputs `libmeshioplusplus` and `meshioplusplus`, MIT, without OpenCASCADE), filled in with the version and the checksum in [the release's manifests](./packaging.md#registry-manifests). Left: the `staged-recipes` pull request, in which every person named under `recipe-maintainers` has to agree, and its macOS and Windows builds, which have never run; then decide whether the add-ons follow as outputs of the feedstock (`meshioplusplus-occt` and the others, as on PyPI).
- **4.1.2 CRAN.** `configure` of `bindings/r/meshioplusplus/` takes an installed `libmeshioplusplus` or, when asked with `MESHIOPLUSPLUS_DOWNLOAD=1`, the C library archive of the release ([R](./r.md)). CRAN's machines have no library and its policy restricts downloads; compiling the core inside the package is out, as its 513 files take 32 CPU minutes and a check has about 10.
- **4.1.3 Julia.** `packages/julia/build_tarballs.jl` builds the C library for 64-bit Linux, macOS and Windows with HDF5, netCDF and the codecs from their JLLs; [the release's manifests](./packaging.md#registry-manifests) hold it filled in. It was run against a stand-in for BinaryBuilder, not BinaryBuilder itself.
- **4.1.4 Blender.** `src/blender/blender_manifest.toml.in` (`id meshioplusplus`, `license ["SPDX:MIT"]`, `blender_version_min 4.2.0`), built per platform by `wheels.yml`'s `blender_extension` job with `cp311` wheels.
- **4.1.5 ConanCenter and vcpkg.** Both are in [the release's manifests](./packaging.md#registry-manifests), derived from `conanfile.py` and `packages/vcpkg/meshioplusplus/` without the options whose library the registry lacks. Left: the two pull requests; the vcpkg port built once with the registry's own `libaec` (this repository's overlay replaces it) and its `versions/` entry (`vcpkg x-add-version`); ConanCenter's review may ask for a static library, which the C API does not build today.
- **4.1.6 ParaView.** `tools/paraview-meshioplusplus-plugin.py` with the bundles of `src/paraview/build_bundle.py`.
- **4.1.7 Homebrew, nixpkgs, winget, Scoop.** The formula, the Scoop and the winget manifests are in [the release's manifests](./packaging.md#registry-manifests); none has been tried with its own tool (`brew audit --new` and `brew install`, `winget validate`, `scoop install`). Left: create the tap (`loumalouomega/homebrew-meshioplusplus`) and the Scoop bucket, a `winget-pkgs` pull request, homebrew-core once it has users, and nixpkgs from `packages/nix/`.
- **4.1.9 Octave and MATLAB.** Each release carries `meshioplusplus-octave-<version>.tar.gz` for `pkg install` (`cli.yml`, from the first tag after v23.1.1). Left: a pull request to `gnu-octave/packages` with the YAML of [the release's manifests](./packaging.md#registry-manifests), and MATLAB itself, which has never been run in CI: add a `matlab-actions/setup-matlab` leg to the `octave` job running the same test directory before listing on File Exchange.

Full context and probes: [Details →](./roadmap_details/04_ecosystem_reach.md#registration-and-distribution).

### 4.7 Split Python packages: Windows **M**

- **State today.** The provider registry, the add-on wheels and the [provider plugins](./c_plugins.md) exist on every platform ([plan](./python_packages_plan.md)); the Windows wheel has no native HDF5, netCDF or compression codecs.
- **Steps.**
  - **4.7.1 The permissive libraries on Windows.** `build/build-permissive-libs.sh` has an MSVC branch (run from Git Bash; zlib and bzip2 included, KaHIP left out because it is POSIX code), and the weekly `windows-native-libs` job builds a wheel with it, runs `tests/wheel_base_smoke.py` with the native libraries required and the HDF5 and netCDF tests under `MESHIOPLUSPLUS_STRICT_CORE=1`. Neither has run yet: it was written without a Windows machine. Left: make that job green; then give `CIBW_ENVIRONMENT_WINDOWS` in `wheels.yml` the job's options, cache the prefix in the Windows leg as the other two do, and drop the `MIO_WHEEL_NATIVE_LIBS` condition from the smoke test.
- **Done when.** The Windows wheel imports `meshioplusplus` with `__has_hdf5__` true and reads and writes `.h5` and `.nc` through the core (the existing HDF5 and netCDF round-trip tests under… ([Details →](./roadmap_details/04_ecosystem_reach.md#split-packages-windows))

### 4.18 Hosted MCP: registries, a container and a public endpoint **S** {#hosted-mcp}

- **State today.** The server's container (`Dockerfile`, target `mcp`), the registry entry (`server.json`), the desktop extension (`packages/mcp/bundle/`), `glama.json` and the `uvx` command are in the tree; `ci.yml`'s `mcp` job probes the image and `uvx` over stdio (`tests/mcp_stdio_probe.py`), and `wheels.yml` publishes them on a release tag, which has not happened yet ([MCP](./mcp.md#in-a-container)).
- **Steps.**
  - **4.18.1 The first published image.** On the first tag after v23.1.1, check that `container_images` and `container_manifest` of `wheels.yml` pushed `ghcr.io/loumalouomega/meshioplusplus-mcp` and `ghcr.io/loumalouomega/meshioplusplus`, and make both packages public once in GitHub's package settings: a new one is private, and the registry (4.18.3) reads it anonymously. **Done when** `docker run -i ghcr.io/loumalouomega/meshioplusplus-mcp:<version>` answers a scripted session from a machine with no login. **S**
  - **4.18.2 Glama.** [glama.ai/mcp/servers](https://glama.ai/mcp/servers) indexes GitHub repositories, builds the repository's `Dockerfile` (whose default target is the server) and introspects it. `glama.json` names the maintainer; claim the listing, check that the build passes and put the badge in `README.md` and [MCP](./mcp.md). **Done when** the Glama page lists the tools and shows a successful build. **S**
  - **4.18.3 The first registry entry.** The `mcp_registry` job of `wheels.yml` publishes `server.json` after the image; it fails until 4.18.1's image is public, and can be run again then. A `remotes` entry joins `server.json` with 4.18.7. **Done when** `registry.modelcontextprotocol.io` returns the entry for the released version. **S**
  - **4.18.4 Directories fed by the above or by a form.** One row each, status "not started":
  - **4.18.7 A hosted, public endpoint.** The server is in the tree: `meshioplusplus-mcp --http --hosted` ([how to run it](./mcp.md#serving-strangers-hosted), [design](./mcp_hosting_plan.md)). Left, for the maintainers: choose the platform and the size, which fixes the monthly cost ([what it needs](./mcp_hosting_plan.md#where-it-can-run)); a domain with TLS, a privacy notice and a contact; whether it is open to anyone or behind a token; then a deploy workflow and the `remotes` entry of 4.18.3. OAuth 2.1 when a directory that asks for it is chosen. **Done when** an agent with no local install fetches a mesh by URL from the public endpoint, calls `quality`, converts it and downloads the result. **S after the decisions**
- **Done when.** All sub-items verified; see [Details →](./roadmap_details/04_ecosystem_reach.md#hosted-mcp). ([Details →](./roadmap_details/04_ecosystem_reach.md#hosted-mcp))

### 4.25 IDE JSON Schema integration for pipeline files **S** {#ide-pipeline-schema}

- **State today.** `doc/public/pipeline.schema.json` (draft 2020-12) is generated from `tools/pipeline_steps.json` and validated in CI, but editors do not auto-discover it for `*.pipeline.json` files without manual `$schema` wiring.
- **Steps.**
  - **4.25.1 SchemaStore submission.** Register `https://meshioplusplus.org/pipeline.schema.json` in SchemaStore for `*.meshioplusplus.json` and `*.pipeline.json` globs so VS Code, JetBrains, and Neovim provide automatic completion and validation.
- **Done when.** Opening a `*.pipeline.json` file in VS Code shows inline step/key completions and flags unknown keys using the published schema. ([Details →](./roadmap_details/04_ecosystem_reach.md#ide-pipeline-schema))

---

## 5. Performance {#performance}

Full context, code anchors, and probes: [05_performance.md](./roadmap_details/05_performance.md).

### 5.35 Volume adaptation on more than four cores **S** {#perf-parallel-tet-sweeps}

- **State today.** `optimize_volume` and `adapt_volume` run every sweep but the commits, the split queue and the wavefronts' levels in parallel, with the serial result; the digests agree at 1, 4 and 8 threads. On a 4-core container (`OPENMP`) four threads are 3.1 to 3.4 times faster than one for `optimize_volume` and 2.6 times for `adapt_volume` at tiers M and L. A simulation of eight workers from the measured chunks, which reproduces the four-thread times within 7%, gives 4.8 to 5.1 and 3.8 to 4.2 ([benchmarks](./benchmarks.md#volume-threads)).
- **Steps.**
  - **5.35.5 Measure on 8 threads.** On one 8-core machine, the median of five warm runs of both rows with `OPENMP` and `THREADS` at 1, 4 and 8 threads, tiers M and L; the octree rows and the THREADS wheel ([its table](./benchmarks.md#a-threads-backend-for-the-linux-wheels)) in the same session. No code is known to be missing: if either row falls short of the simulation, memory bandwidth is the first suspect.
- **Done when.** Both rows are recorded at 8 threads, at 3.5 times one thread or more or with the stage that holds them named. ([Details →](./roadmap_details/05_performance.md#perf-parallel-tet-sweeps))

### 5.56 Loops over chunks that run on one thread **XS** {#perf-chunk-grain}

- **State today.** `parallel_for` runs inline below its grain, 2,048 by default, and some loops over 8 to 64 chunks do not name one: `operations/conservative_interpolate.cpp`, `detail/bcc_octree_tets.cpp`, `operations/tet_poly.cpp`. On four threads `conservative_interpolate` was 2.5 times faster on 13 December 2026 (3.23 and 1.32 s at tier M) and no faster two weeks later (3.39 and 3.38 s). The output is the same, so no gate noticed.
- **Steps.** (1) Grain 1 at those sites, as `detail/slot_runs.hpp` has; (2) judge the other candidates, and a test for the pattern; (3) the weekly benchmark names a row that lost its speed-up.
- **Done when.** `conservative_interpolate` is at least 2.4 times faster on four threads with the same digest, and a speed-up lost on purpose is reported. ([Details →](./roadmap_details/05_performance.md#perf-chunk-grain))

### 5.57 Writing ASCII decks **S–M** {#perf-deck-writers}

- **State today.** Nastran, Radioss, Marc, Patran, UNV, Femap and FLUX build their rows in one loop, though `write_row_chunks` (`detail/row_writer.hpp`) serves eleven other writers: 0.36 to 0.44 s for the first four against 0.06 for Abaqus. Several find the shortest number by printing and parsing it again with one more digit each time.
- **Steps.** (1) Benchmark rows and a profile (5.65); (2) one helper for the shortest number that fits a width; (3) the writers onto `write_row_chunks`, slowest first.
- **Done when.** The same bytes, no slower on one thread and at least twice as fast on four. ([Details →](./roadmap_details/05_performance.md#perf-deck-writers))

### 5.58 Reading ASCII decks **M** {#perf-deck-readers}

- **State today.** `detail/chunked_parse.hpp` lets eight readers parse in parallel. Fluent (0.50 s), Patran (0.41), Radioss (0.28) and Femap (0.26) read line by line.
- **Steps.** (1) Measure and profile; (2) parse regular sections in parallel and go back to the serial loop at the first odd line, as `gmsh22_parallel_elements` does; (3) the four in that order; (4) find why `read_gmsh22_ascii` stopped gaining from threads.
- **Done when.** Each is at least twice as fast on four threads, with the same mesh and the same messages on malformed files. ([Details →](./roadmap_details/05_performance.md#perf-deck-readers))

### 5.59 `.mdpa` files read by Python **S–M** {#perf-mdpa-read}

- **State today.** `read()` uses the Python reader on purpose, because only that one gives the layout its page documents. It is the slowest of the weekly table, 1.19 s against 0.50 for the next.
- **Steps.** (1) Time `_core.mdpa_read_info` with the dictionary it needs; (2) build the documented layout from it; (3) compare on every fixture; (4) keep the Python reader as fallback and reference.
- **Done when.** The same mesh on every fixture in at most twice the core's own time. ([Details →](./roadmap_details/05_performance.md#perf-mdpa-read))

### 5.60 The winding numbers of `wrap` **S–M** {#perf-wrap-windings}

- **State today.** `wrap_close` takes 67 s on one thread and 30 on four at tier L, mostly in winding numbers. `ims_project` (`detail/implicit_surface.cpp`) asks for every point again on each pass, also for those that have settled.
- **Steps.** (1) Count the queries of each phase; (2) ask only for points that moved, which should keep the bits; (3) then weigh fewer bisections, which changes the output.
- **Done when.** Step 2 lands with equal digests and its drop recorded, or the count shows that it cannot help. ([Details →](./roadmap_details/05_performance.md#perf-wrap-windings))

### 5.61 Shape functions that invert a matrix at every call **XS–S** {#perf-shape-functions}

- **State today.** `lagrange_shape_and_ders` (`detail/reference_element.hpp`) builds and inverts a matrix at every quadrature point. `estimate_error_spr`, which uses it, makes 72 allocations per cell, the most of any row.
- **Steps.** (1) Profile the inversion's share; (2) one table per shape and order, made once; (3) scratch kept by the caller.
- **Done when.** The number of allocations no longer grows with the cells, and the digests are equal. ([Details →](./roadmap_details/05_performance.md#perf-shape-functions))

### 5.62 Rows that gain nothing from threads **S–M** {#perf-serial-rows}

- **State today.** At tier L one and four threads take 4.24 and 4.22 s in `tessellate`, 1.47 and 1.41 in `check_conformity`, 1.38 and 1.40 in `poly_to_tet`, 1.27 and 1.30 in `split_interface`.
- **Steps.** (1) Profile `tessellate`; (2) its sort and copies in parallel; (3) keys per chunk, merged in order; (4) profile the others and give each an item or a reason to stay serial.
- **Done when.** `tessellate` is at least twice as fast on four threads with the same digest. ([Details →](./roadmap_details/05_performance.md#perf-serial-rows))

### 5.63 `untangle_curved` visits every cell in every sweep **S** {#perf-untangle-curved}

- **State today.** It is the heaviest row of the instruction gate (13.6 thousand million). `Sweep` (`detail/curved_barrier.cpp`) computes every cell again although only those round a moved node can have changed.
- **Steps.** (1) Profile; (2) only the cells touched since the last sweep; (3) then the Bernstein coefficients of the one node that moves.
- **Done when.** Equal digests and a lower count in `benchmark/instructions_S.csv`. ([Details →](./roadmap_details/05_performance.md#perf-untangle-curved))

### 5.64 The sparse factorisation and `helmholtz_hodge` **M** {#perf-sparse-solver}

- **State today.** `CsrLdlt::FactorOrdered` (`detail/sparse_solve.cpp`) is serial, and deformation, eigenmodes, parameterisation, cross fields and the skeleton rest on it. `helmholtz_hodge` gains nothing from four threads.
- **Steps.** (1) Times of assembly, factor and solve; (2) the independent loops; (3) the separate branches of the elimination tree in parallel; (4) the better preconditioner for `helmholtz_hodge`, which changes digits inside the tolerance.
- **Done when.** The factorisation is at least twice as fast on four threads and identical for any number of them. ([Details →](./roadmap_details/05_performance.md#perf-sparse-solver))

### 5.65 Rows the benchmark lacks **S** {#perf-missing-rows}

- **State today.** The gates see only operations with a row in `bench_ops.cpp`. [Benchmarks](./benchmarks.md#rows-for-every-operation) says five have none; now `skeleton`, `denoise_surface`, `subdivide_surface`, `spectral_descriptors`, `critical_points`, `shortest_path`, `evaluate_cells`, `transfer_operator` and others have none either, nor do the writers of 5.57.
- **Steps.** (1) The rows; (2) the Nastran and Marc writers; (3) a test that compares headers and rows, with reasons for the exempt; (4) two measurements that wait: `interpolate` at tier XL, where two records disagree, and the serial compression of Zarr chunks.
- **Done when.** That test passes, and a new operation without a row fails it. ([Details →](./roadmap_details/05_performance.md#perf-missing-rows))

---

## 7. SonarCloud findings {#sonarcloud-findings}

Full context, code anchors, and probes: [07_sonarcloud.md](./roadmap_details/07_sonarcloud.md).

- **7.1 Confirm the quality gate on a `master` scan.** The scan of 1 January 2027 (`master` at `da609f6`, before this branch) listed 44 open findings, with reliability E and security D on new code; every other condition passed. All 44 are fixed, or closed with a reason, in the tree. Query `https://sonarcloud.io/api/issues/search?componentKeys=loumalouomega_meshioplusplus&resolved=false&ps=500` and `api/qualitygates/project_status?projectKey=loumalouomega_meshioplusplus` after the next `master` scan: both ratings read A and no unrecorded issue remains. **S**
- **7.4 Make the gates required.** *(Repo admin)* One visit to the branch protection settings of `master`, whose list is in [static analysis](./static_analysis.md#required-checks). First remove `test (macos-latest, 3.10)` and `test (windows-latest, 3.10)`: the branch that drops Python 3.10 has no such jobs, and a pull request waits for ever on a required check that never reports, auto-merge included. Then add `tidy-diff` (3.5.3), CodeQL once its alerts are read (3.10.3) and the link check (3.16.1); and `SonarCloud Code Analysis` once 7.1 shows both ratings green. ([Details →](./roadmap_details/07_sonarcloud.md)) **S**

---

## 14. The paper {#paper}

Full context, code anchors, and probes: [14_paper.md](./roadmap_details/14_paper.md).

### 14.1 Decisions to take first **S, calendar-bound** {#paper-decisions}

- **State today.** `paper/DECISIONS.md` has an entry for each with what is known, a recommendation and a proposed text for the disclosure; no decision or consent is recorded. Its notes on third parties come from search results of 1 January 2027, since the pages could not be opened. `paper/` is out of the sdist and of the code scans.
- **Steps.**
  - **14.1.1 What kind of paper.** Recommended: one full software paper (12 to 20 pages) describing design, verification and performance, posted to arXiv and submitted to one journal; and, separately and later, a short JOSS-style note if the authors want a reviewed software citation.
  - **14.1.2 Venue after arXiv.** Candidates and what to check for each†: *Journal of Open Source Software* (a `paper.md` of about 250 to 1,000 words plus the repository itself under review; its scope and substantial-effort criteria; its policy on AI-assisted contributions, which has changed recently: *verify first*, since it may decide eligibility); *SoftwareX* (an original software publication of a few pages on its template, with a code metadata table); *ACM Transactions on Mathematical Software* (a full paper, optionally with a Collected Algorithms submission of the code); *Engineering with Computers*, *Advances in Engineering Software*, *Computer Physics Communications* (its program library); *SIAM Journal on Scientific Computing*'s software section.
  - **14.1.3 arXiv category.** Primary `cs.MS` (Mathematical Software), cross-lists `cs.CE` (Computational Engineering, Finance, and Science) and `cs.CG` (Computational Geometry), possibly `math.NA`†.
  - **14.1.4 Authors.** The list and order; written consent of every person named, including those in `CITATION.cff` who would be authors by virtue of upstream meshio's code (its author is listed there) and anyone whose contribution arrived through the `meshlane` fork; whether upstream authors are authors of *this* paper or are cited and acknowledged, which is theirs to say; affiliations, ORCID identifiers, a corresponding author, funding and competing-interest statements.
  - **14.1.5 Disclosure of AI assistance.** A large part of this repository was written with coding agents, and the commit history says so.
  - **14.1.6 Licence and place.** The manuscript under CC BY 4.0 (arXiv offers it†, and it is what most open-access journals require), its figures included, which is compatible with the diagrams being generated from MIT code.
  - **14.1.7 The version described.** A paper describes one release. Choose it (the release current when 14.4.5 is run), and from then on the text says "version X.Y.Z" where it states a count or…
- **Done when.** `paper/DECISIONS.md` holds each decision with its date and who took it, and the consents are recorded there by name and date. ([Details →](./roadmap_details/14_paper.md#paper-decisions))

### 14.3 Related work and bibliography **S** {#paper-related}

- **State today.** The comparison is `paper/tools.csv` (a source for each cell), the bibliography `paper/references.bib` with 18 entries, nine with a DOI. `tools/check_bib.py` compares them with doi.org and runs in the `paper` workflow; it has not run with network access yet, and the DOIs, titles and years were confirmed from search results only.
- **Steps.**
  - **14.3.2 The bibliography.** Run `tools/check_bib.py` where doi.org can be reached (the `paper` workflow does, for `paper/references.bib` and for [References](./references.md)), correct what it finds, and look for the identifiers of the entries that have none.
  - **14.3.3 Format specifications** are cited as specifications (title, organisation, version, URL, date read), from the [specification index](#specification-index) once its entries have…
- **Done when.** `tools/check_bib.py` passes with every DOI resolved. ([Details →](./roadmap_details/14_paper.md#paper-related))

### 14.4 Experiments **S** {#paper-experiments}

- **State today.** The protocol (`paper/experiments/README.md`), the comparison (`benchmark/compare.py`: reading and writing of eight formats, five operations, scaling over threads with digests) and `paper/experiments/run_all.sh` exist, and the results of tiers S and M for release 23.1.1 on a virtual machine with four cores are committed. The manuscript's numbers and tables are made from them.
- **Steps.**
  - **14.4.5 The final runs.** At the version of 14.1.7, on a machine the authors can name: tiers S and M, and L, which has never run; then archive the results with the tag on Zenodo.
- **Done when.** The committed results are those of the described version on the authors' machine. ([Details →](./roadmap_details/14_paper.md#paper-experiments))

### 14.7 Review and submission **S, calendar-bound** {#paper-submission}

- **State today.** Waits for 14.1 and 14.4.5. The checklist is `paper/REVIEW.md` and what to enter on arXiv `paper/arxiv_metadata.md`; neither has been used.
- **Steps.**
  - **14.7.1 Internal review.** Each author signs the rows of `paper/REVIEW.md`; then one outside reader from the field, if the authors can find one.
  - **14.7.2 Posting to arXiv.** By an author, from their own account: this is not an agent's step.
  - **14.7.3 After the identifier exists.** In one change: `preferred-citation` (type `article`, the arXiv identifier and its DOI `10.48550/arXiv.<id>`†) in `CITATION.cff`, keeping the software…
  - **14.7.4 The journal.** Submission on the journal's class, on a branch of `paper/` with the class applied, with a cover letter, suggested reviewers where asked, and the code and data availability…
  - **14.7.5 The short note** , if 14.1.1 kept it: `paper/joss/paper.md` and `paper.bib` on JOSS's format†, written from the long paper's sections 1, 2 and 11, built by JOSS's own…
- **Done when.** The arXiv identifier is in `CITATION.cff` and resolves, and the repository at the tag of 14.1.7 reproduces the tier S numbers of the posted PDF. ([Details →](./roadmap_details/14_paper.md#paper-submission))

---

## 24. Desktop GUI {#desktop-gui}

Full context, code anchors, and probes: [24_desktop_gui.md](./roadmap_details/24_desktop_gui.md). In the recommended order; controls that fail today are 1.4.

### 24.1 Every action through the logged worker **M** {#gui-logged-actions}

- **State today.** About a dozen docks call `Session` directly, so their actions freeze the window and are missing from the log, the export and the replay. `ToolDock.run` (`ui/dock_kit.py` of the package) is the path the others use.
- **Steps.** (1) A test that lists the calls outside it; (2) move them dock by dock; (3) run the long operations that cannot be cancelled in a child process; (4) split the largest classes on the way.
- **Done when.** That list is empty, every dock action can be replayed from the log, and *Cancel* ends any operation within a second. ([Details →](./roadmap_details/24_desktop_gui.md#gui-logged-actions))

### 24.2 Installers with what the wheel has **S–M** {#gui-installer-features}

- **State today.** `cli.yml` builds the packaged program without HDF5, netCDF and OpenCASCADE and with the serial backend, so whoever downloads it has no CGNS, MED, VTKHDF, Exodus or CAD and uses one core. [Download](./download.md) does not say so.
- **Steps.** (1) Say it; (2) package the released wheels instead of a reduced build (Windows waits for 4.7.1); (3) open one file of each optional format in `verify-gui`.
- **Done when.** The package lists the same readable formats as a `pip` installation on Linux and macOS, and CI fails when it does not. ([Details →](./roadmap_details/24_desktop_gui.md#gui-installer-features))

### 24.3 Import a pipeline, and re-run from an edited step **S–M** {#gui-pipeline-history}

- **State today.** The window exports its operations as a [pipeline](./pipeline.md) and cannot read one. The history keeps each step's parameters and offers no way to change one.
- **Steps.** (1) Open a pipeline as nodes of the Pipeline Graph; (2) *Edit and re-run from here*, as a new branch; (3) stop at the first step that no longer applies; (4) keep unchanged results through 25.1.
- **Done when.** An exported pipeline opens again with the same digest, and changing step 2 of 5 runs steps 2 to 5 only. ([Details →](./roadmap_details/24_desktop_gui.md#gui-pipeline-history))

### 24.4 Large meshes stay responsive **M** {#gui-large-meshes}

- **State today.** The VTK grid is built on the interface thread, the stand-in shown while the camera moves is one cell in *n*, full of holes, and the level of detail never changes.
- **Steps.** (1) Measure at 1, 5 and 20 million cells; (2) draw the skin, extracted away from the interface thread; (3) a decimated skin for the moving camera.
- **Done when.** A mesh of 5 million cells appears with the window still answering and rotates at 20 frames a second. ([Details →](./roadmap_details/24_desktop_gui.md#gui-large-meshes))

### 24.5 Recovery for every session **S** {#gui-recovery}

- **State today.** Recovery copies are written only for projects saved as folders, so a mesh opened and edited without one is lost in a crash, which leaves no trace either.
- **Steps.** (1) A recovery folder per window; (2) offer it at the next start; (3) `faulthandler` and an exception log to paste in an issue; (4) a size limit and a switch.
- **Done when.** Killing the process after an edit, in a session never saved, offers the edit at the next start. ([Details →](./roadmap_details/24_desktop_gui.md#gui-recovery))

### 24.6 Two-mesh operations and generators in the forms **S–M** {#gui-two-mesh-forms}

- **State today.** The forms take the functions whose first parameter is `mesh`, which leaves out booleans, deviation, registration, interfaces, the modes of a series, and every primitive.
- **Steps.** (1) A document picker for each mesh parameter; (2) generators under *New*; (3) series operations; (4) a test that every public name has a form or a reason.
- **Done when.** That test passes, and a boolean of two open documents needs no Python. ([Details →](./roadmap_details/24_desktop_gui.md#gui-two-mesh-forms))

### 24.7 Options in Open and Save, file associations, reload **S–M** {#gui-open-save}

- **State today.** `Session.open` and `save` take reader and writer options and the dialogs offer none. No file manager knows the program, and a file that a solver rewrites has to be opened again.
- **Steps.** (1) Filters and an *Options* button; (2) associations on the three systems; (3) reload a file that changed, asking when there are edits; (4) the options in the logged line.
- **Done when.** A double click opens a `.vtu` on the three systems, and a binary Gmsh file is saved without the console. ([Details →](./roadmap_details/24_desktop_gui.md#gui-open-save))

### 24.8 Show, hide and isolate regions **S–M** {#gui-region-visibility}

- **State today.** Regions are listed, edited and coloured but cannot be hidden. `layers.visible_cell_indices` computes what would stay; the view never asks (1.4).
- **Steps.** (1) Apply it in the view; (2) check boxes, *Isolate* and *Show all* in the model tree; (3) opacity per region; (4) keep the state in the project; (5) hidden cells cannot be picked.
- **Done when.** In a file with ten regions two clicks leave one on screen, and the project keeps it so. ([Details →](./roadmap_details/24_desktop_gui.md#gui-region-visibility))

### 24.9 Smooth playback of time series **S** {#gui-playback}

- **State today.** Every step is read from the file on the interface thread when it is shown. Two frame caches were written for this and no window uses them.
- **Steps.** (1) Keep one, limited in bytes; (2) read ahead in the worker, skipping frames when late; (3) one colour range for the series; (4) show what is cached.
- **Done when.** The second pass over a series that fits reads nothing from the disk. ([Details →](./roadmap_details/24_desktop_gui.md#gui-playback))

### 24.10 Undo by memory, and a history panel **S** {#gui-undo}

- **State today.** Eight steps whatever the mesh: too few for a small one, too much memory for a large one. The history has branches that nothing shows.
- **Steps.** (1) A budget in bytes, sharing what two revisions have in common; (2) the revisions as a tree to look at and return to; (3) compare any two; (4) the place for 24.3's re-run.
- **Done when.** Thirty edits of a small mesh can be undone, and a mesh of 10 million cells stays under the budget. ([Details →](./roadmap_details/24_desktop_gui.md#gui-undo))

### 24.11 GUI tests on Windows and macOS, with reference images **S–M** {#gui-test-matrix}

- **State today.** The Qt tests run on Linux with one Python, and none compares a picture: a view that draws nothing passes.
- **Steps.** (1) The same tests on Windows and macOS; (2) some ten reference pictures with a tolerance; (3) a wide limit on the time to open and draw; (4) a macro in the packaged program.
- **Done when.** A change that stops drawing a field, or breaks the window on Windows only, fails its pull request. ([Details →](./roadmap_details/24_desktop_gui.md#gui-test-matrix))

### 24.12 Connect or remove the modules nothing uses **S** {#gui-unused-modules}

- **State today.** `remote_runner`, `import_review`, `result_catalogue`, `structured_mesh`, `construction`, `adaptation` and `workflow_cache` are imported by tests only, and [the GUI page](./gui.md) presents most of them as features.
- **Steps.** Give each a place in the window or delete it with its paragraph; then a test that every module is reachable from the program.
- **Done when.** That test passes and the page describes only what the window offers. ([Details →](./roadmap_details/24_desktop_gui.md#gui-unused-modules))

### 24.13 Choose what follows **S** {#gui-next}

- **State today.** Wanted and not started: a box clip, the view as glTF or vector graphics, volume rendering, runs through SSH and Slurm, a script editor, other languages, SpaceMouse and touch.
- **Steps.** Find which have a user. The code favours the box clip and glTF first; translation gets dearer with every new dock.
- **Done when.** Each is an item of its own or a [non-goal](#non-goals-and-decisions-taken). ([Details →](./roadmap_details/24_desktop_gui.md#gui-next))

---

## 25. Mesh workflows {#mesh-workflows}

Full context, code anchors, and probes: [25_mesh_workflows.md](./roadmap_details/25_mesh_workflows.md).

### 25.1 A pipeline that repeats only what changed **S–M** {#pipeline-step-cache}

- **State today.** An operation's output is the same for every backend and thread count, so a result can be found again by what produced it; [pipelines](./pipeline.md) run every step each time.
- **Steps.** (1) A key from the input's digest, the step, its options and the version; (2) a store with a size limit that both engines read and write; (3) `--cache DIR`, off by default, with the reason in the report for each step that ran; (4) a test of every step, and of a damaged entry. Time first that reading a result costs less than computing it.
- **Done when.** Changing step 4 of 6 runs steps 4 to 6 only, with the output of a full run, from both engines on one cache. ([Details →](./roadmap_details/25_mesh_workflows.md#pipeline-step-cache))

### 25.2 A language server for solver decks **S–M** {#deck-language-server}

- **State today.** Abaqus, Nastran and LS-DYNA decks are edited in programs that know nothing about them: a misspelt set shows when the solver stops. The GUI's `deck_inspect.py` and `deck_audit.py` already parse keyword decks with line numbers, follow includes and find undefined references.
- **Steps.** (1) Spike: Abaqus errors, definitions and hover over stdio, timed on a deck of 200 MB, with a decision; (2) if it goes ahead, the other two decks, completion and a VS Code extension; (3) the mesh beside the text.
- **Done when.** The spike is in [spikes](./spikes.md); if it is *go*, a misspelt set name is underlined in VS Code. ([Details →](./roadmap_details/25_mesh_workflows.md#deck-language-server))

### 25.3 Meshes in Git **S** {#meshes-in-git}

- **State today.** Git shows `Binary files differ`, or thousands of lines after a renumbering. `meshioplusplus diff` and `check` already compare two meshes and enforce limits, with `--json` and exit codes.
- **Steps.** (1) A driver for `git diff` and a stable text summary; (2) a pre-commit hook; (3) a GitHub Action that checks the meshes of a pull request and writes before and after in its summary.
- **Done when.** `git diff` on a refined `.vtu` names the cells added and the change of the worst quality, and a pull request that inverts an element fails. ([Details →](./roadmap_details/25_mesh_workflows.md#meshes-in-git))

---

## Non-goals and decisions taken {#non-goals-and-decisions-taken}

Decisions already taken (and their reopen conditions) live in [Non-goals and decisions taken](./roadmap_details/non_goals.md) so this page stays focused on open work.

---

## Suggested sequencing

Open work only; what shipped is in `CHANGELOG.md`.

1. **What unblocks the rest** — the required checks of `master` (7.4), since nothing can merge while it waits for two Python 3.10 jobs that no longer exist; the two repairs of a few lines, the compiler cache (3.35.1) and the grain of the chunk loops (5.56); then the rest of a CI that finishes (3.35), because every other item waits for its verdict.
2. **Correctness debts ([§1](#correctness-debts))** — the GUI controls that do nothing (1.4) need no one. Decoding the both-flags `.rst` records (1.1.2) needs a DPF Server and its example files, so it waits on 2.2.3's installation; the diagnostic dumper script and binary hypothesis test harness can be prepared in advance.
3. **Quality and tooling ([§3](#quality-of-implementation))** — the local checks (3.36) and the skips (3.37) while the lessons are fresh, then the two engines against each other (3.38). What only needs a run to be read: the `codeblocks` job (3.11.4), SonarCloud hotspot coverage (3.11.5), digests on macOS and Windows (3.27), the hash-locked installs (3.14.8), the big-endian job (3.15.3) and the new GUI packages (3.34). The single header (3.39) needs a decision, and the `safec++ -fsyntax-only` spike (3.30) can wait.
4. **Calendar-bound: the OSS-Fuzz submission (3.1) and registration ([4.1](#ecosystem-reach))** — start them early. Among the registries, conda-forge (4.1.1) and Blender (4.1.4) need no decision; CRAN (4.1.2) needs the first release with the C library archives, and Julia (4.1.3) a run of its recipe in BinaryBuilder. The hosted MCP server's first steps (4.18.1 the image, 4.18.2 Glama, 4.18.3 the official registry) need no decision and go with them; the public endpoint (4.18.7) waits for a platform and someone to pay for it.
5. **Performance ([§5](#performance))** — after 5.56, the rows the benchmark lacks (5.65) so that the gates see what follows; then the small ones with a known cause (5.61, 5.63), the decks (5.57, 5.58, 5.59), and the three that need a profile first (5.60, 5.62, 5.64). The run of `optimize_volume` and `adapt_volume` on eight cores (5.35.5) goes in whenever such a machine is at hand.
6. **Desktop GUI ([§24](#desktop-gui))** — in the order of its items, 24.1 and 24.2 first: one decides whether the window answers, the other whether the program someone downloads is the one the documentation describes.
7. **Mesh workflows ([§25](#mesh-workflows))** — meshes in Git (25.3) is the smallest and the step cache (25.1) the one other items use (24.3); the language server (25.2) starts with its spike.
8. **Format reach ([§2](#format-reach))** — the checks against the vendor tools, as licences or files the tools wrote appear ([recording a run](#awaiting-a-licensed-run)). Of 2.4, files of the solvers (2.4.3, 2.4.9) and the first release of a wheel (2.4.7) are what is left.
9. **Split Python packages on Windows ([4.7](#ecosystem-reach))** — the MSVC library recipe (4.7.1) needs a Windows machine, and then completes the Windows installer (24.2). IDE pipeline schema registration (4.25) goes with any of these.
10. **SonarCloud findings ([§7](#sonarcloud-findings))** — confirm the ratings on a `master` scan (7.1), then add the quality gate to the required checks (7.4).
11. **The paper ([§14](#paper))** — the decisions (14.1) at once, because consent, endorsement and a venue's policy on AI assistance are calendar-bound and the last can change what kind of paper is possible; the draft, its checks and its build exist. The final runs (14.4.5) are made once, at the release 14.1.7 fixes, and then the review and submission (14.7).

### Dependency overview

An arrow means the item on the right needs the one on the left. Numbers are this file's.

```
2.2.3 Ansys DPF Server ──► 1.1.2 decode both-sparse .rst records
7.1 clean reliability and security ratings ──► 7.4 required gates
4.18.1 MCP image ──► 4.18.2 Glama, 4.18.3 official registry ──► 4.18.4 directories     4.18.1 ──► 4.18.7 public endpoint     4.18.7 public endpoint ──► a Cloudflare Worker, with the embedded server in WASM
14.1 decisions ──► 14.4.5 final runs ──► 14.7 review and submission
4.1 registries ──► the paper's availability section (optional)
3.35.3 workflows that always report ──► 7.4 tidy-diff, CodeQL and links required     3.35 CI that finishes ──► 3.37 skips compared over all jobs
5.65 rows for the writers ──► 5.57 ASCII deck writers     1.4.3 display groups drawn ──► 24.8 show and hide regions
1.4.1 pipeline graph steps, 25.1 step cache ──► 24.3 re-run from an edited step     1.4.4 one owner for old meshes ──► 24.10 undo by memory
4.7.1 native libraries on Windows ──► 24.2 the Windows installer
```

### Milestones

By theme, not by version number: the project bumps its major version on an ABI change, so a version here would be a guess.

| Milestone | Content | Exit criterion |
| --- | --- | --- |
| A green `master` | 7.4, 3.35, 3.5, 3.10, 3.11.4, 3.14.8, 3.15.3, 3.16 | Five `ci.yml` runs in a row green on `master`, a pull request's verdict within three hours |
| Quality and soundness gates | 3.27, 3.34, 3.36, 3.37, 3.38, 7.1, 3.11.5 | SonarCloud quality gate green (A/A); full release smoke matrix green; no test that no job runs |
| A GUI equal to the library | 1.4, 24.1 to 24.12 | The installed program reads what the wheel reads, and every action is in its log |
| Threads that pay | 5.56 to 5.65 | No row of the weekly benchmark loses its speed-up unnoticed; the ASCII decks twice as fast on four threads |
| Performance on eight cores | 5.35 | `optimize_volume` and `adapt_volume` timed at 1, 4 and 8 threads on eight cores |
| Files only their own tools can settle | 1.1.2, 2.2, 2.3.3, 2.4.3, 2.4.9 | Each row has its run recorded, or its file in the test suite |
| A portable binary surface | 4.7, 2.4.7 | Windows core wheels carry native HDF5/netCDF; `meshioplusplus-openvdb` on PyPI |
| Mesh workflows | 25.1 to 25.3 | A cached pipeline equal to a full run; `git diff` that describes a mesh; a recorded decision on the language server |
| Reach and outreach | 3.1, 4.1, 4.18, 4.25, 14.1 to 14.7 | SchemaStore pipeline validation; arXiv identifier in `CITATION.cff` with tier S numbers reproducible from the tag |

### Specification index

Full format and standard bibliography lives in [Specification index](./roadmap_details/spec_index.md).
