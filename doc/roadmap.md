# meshio++ roadmap

Status at time of writing: **v23.0.0**, ABI 51. What ships is listed where it is documented rather than counted here, where counts went stale: the formats in [supported formats](./formats.md) and the [conformance matrix](./conformance.md), the operations in [architecture](./architecture.md#the-operations-layer), the language surfaces in the [C API](./c_api.md), [Fortran](./fortran.md), [Julia](./julia.md), [R](./r.md), [Octave / MATLAB](./octave.md), [Rust](./rust.md) and [WebAssembly](./wasm.md) pages.

This document lists what is *not* built. Nothing here duplicates shipped functionality; where a feature partially exists, the shipped half is named and the gap is stated explicitly. Release history lives in [`CHANGELOG.md`](https://github.com/loumalouomega/meshioplusplus/blob/main/CHANGELOG.md), not here.

Effort key: **XS** = hours, **S** = days, **M** = a couple of weeks, **L** = a month or more, **XL** = a project in its own right. An item names a **probe** — the failing test that proves the gap — wherever one is cheap.

## Sections at a glance

| Section | Focus | Details |
| --- | --- | --- |
| [1. Correctness debts](#correctness-debts) | Data-loss or refusal bugs | [01_correctness_debts.md](./roadmap_details/01_correctness_debts.md) |
| [2. Format reach](#format-reach) | Licensed verification, format depth, new formats | [02_format_reach.md](./roadmap_details/02_format_reach.md) |
| [3. Quality of implementation](#quality-of-implementation) | Fuzzing, coverage, determinism, static analysis | [03_quality_of_implementation.md](./roadmap_details/03_quality_of_implementation.md) |
| [4. Ecosystem reach](#ecosystem-reach) | Packaging, interop, MCP, Arrow, ML graphs | [04_ecosystem_reach.md](./roadmap_details/04_ecosystem_reach.md) |
| [5. Performance](#performance) | Parallel runtimes, streaming I/O, XL memory & speed | [05_performance.md](./roadmap_details/05_performance.md) |
| [7. SonarCloud findings](#sonarcloud-findings) | Duplication and complexity tracking | [07_sonarcloud.md](./roadmap_details/07_sonarcloud.md) |
| [12. Provenance & datasets](#provenance-remote) | Remote datasets and provenance | [12_provenance_remote.md](./roadmap_details/12_provenance_remote.md) |
| [13. Manim animations](#manim) | Educational scenes and CI | [13_manim.md](./roadmap_details/13_manim.md) |
| [14. The paper](#paper) | JOSS/preprint experiments and figures | [14_paper.md](./roadmap_details/14_paper.md) |
| [15. Math on meshes](#math-on-meshes) | Vortex diagnostics, POD/DMD, SPR, mortar, DEC | [15_math_on_meshes.md](./roadmap_details/15_math_on_meshes.md) |
| [16. Curved, hex & swept](#curved-hex-swept) | Curved untangling, sweeping, quad/hex cleanup | [16_curved_hex_swept.md](./roadmap_details/16_curved_hex_swept.md) |
| [17. Intrinsic & deformation](#intrinsic-reconstruction-deformation) | Reconstruction, ARAP, SLIM | [17_intrinsic_reconstruction_deformation.md](./roadmap_details/17_intrinsic_reconstruction_deformation.md) |
| [20. Native GUI](#desktop-review) | Desktop engineering review & workflows | [20_desktop_gui.md](./roadmap_details/20_desktop_gui.md) |
| [23. Mesh generation](#mesh-generation) | Voronoi polyhedra, hexahedra at interfaces and on hard shapes, the limits of the native tetrahedra, `adapt_surface` and dual contouring | [23_mesh_generation.md](./roadmap_details/23_mesh_generation.md) |

## How this file works

Open items are numbered stably (`section.item.subitem`), carry an effort badge (`XS`/`S`/`M`/`L`/`XL`), and link to their full specifications in `doc/roadmap_details/`. Closed items are removed and recorded in `tools/roadmap_retired.txt`. See [How this file works & landing checklists](./roadmap_details/guide_and_checklists.md) for full rules and Checklists F/O.

### Landing checklists {#landing-checklists}

See [Checklist F (formats) and Checklist O (operations)](./roadmap_details/guide_and_checklists.md#landing-checklists).

---

## The map

![The roadmap at a glance: open items grouped by section, shaded by effort, with dependency arrows and the items that need a design pass or a research spike first](/diagrams/roadmap_map.svg)

---

---

## 1. Correctness debts {#correctness-debts}

Full context, code anchors, and probes: [01_correctness_debts.md](./roadmap_details/01_correctness_debts.md).

### 1.1 Ansys `.rst` records flagged both bit-sparse and windowed-sparse are refused, not yet decoded **M**

- **State today.** `src/cpp/src/formats/ansys_rst.cpp` defines `kRstBsparse = 0x08` and `kRstWsparse = 0x10` (lines 67–68), and `RstFile::Record` (lines 118–120) throws `ReadError` when `(flags & kRstBsparse) && (flags & kRstWsparse)` right after the zlib check (`kRstZlib = 0x20`); `src/python/meshioplusplus/ansys_rst/_ansys_rst.py` (`_Reader.record`) mirrors the refusal.
- **Steps.**
  - **1.1.2 Decode it.** Add a reproducible probe helper `contrib/ansys_dpf/dump_sparse_records.py` (run once on the licensed DPF host from 2.2.3): iterate `ansys.dpf.core.examples`, scan every `.rst` file's 64-bit record headers for `(flags & 0x18) == 0x18`, record the file SHA-256, record word offset, uncompressed payload length `n_total`, raw payload words (after optional `kRstZlib` inflation), and the dense nodal/elemental vector returned by `ansys.dpf.core.Model(path).results` for the corresponding result pointer.
- **Done when.** Both engines decode the synthesized clean-room fixture and all three DPF example files to bit-exact parity (`max |Δ| == 0`) with DPF's dense arrays… ([Details →](./roadmap_details/01_correctness_debts.md#11-ansys-rst-records-flagged-both-bit-sparse-and-windowed-sparse-are-refused-not-yet-decoded))

### 1.2 Polyhedra in current VTK files: refused in VTU, corrupted by shared faces in VTKHDF **S–M** {#vtk-shared-polyhedron-faces}

- **State today.** `read_vtu` (`src/cpp/src/formats/vtu_read.cpp`) and `VtuReader` (`src/python/meshioplusplus/vtu/_vtu.py`) take polyhedra from `faces`/`faceoffsets` only. VTK 9.7.3 writes version 2.3 files with `face_connectivity`, `face_offsets`, `polyhedron_to_faces` and `polyhedron_offsets` instead, so the core throws `ReadError` and the twin a bare `KeyError: 'faces'`; `.pvtu` fails with them. The VTKHDF readers have the four arrays, but not the negative face ids of VTKHDF 2.9. On two cubes sharing a face, the core refuses the file, then the default fallback reads it with the twin, which returns a corrupt `polyhedron12` with a 24-node face. In a file of two pieces the core also reads it silently wrong: the second piece takes a face of the first.
- **Steps.**
  - **1.2.1 Stop the silent damage.** Refuse a `PolyhedronToFaces` id outside its piece's faces by name in both VTKHDF engines, before the ids are renumbered.
  - **1.2.2 Decode shared faces in VTKHDF 2.9.** Read `-(n+1)` as face `n` reversed, per piece and per step.
  - **1.2.3 Read the four-array layout in VTU and PVTU.** Versions 2.3 to 2.5 in both engines, with the signed ids of 2.5, and a polyhedral file of a newer minor version refused by name.
  - **1.2.4 Writers.** Keep one copy of a face per cell by default; sharing faces is an option.
- **Done when.** A VTK-written polyhedral `.vtu`, `.pvtu` and `.vtkhdf` read with outward faces in both engines, and a shared-face file gives the volumes of its duplicated-face variant. **P1** ([Details →](./roadmap_details/01_correctness_debts.md#vtk-shared-polyhedron-faces))

### 1.3 Nastran free-format points: an `AssertionError` on ordinary coordinates **S** {#nastran-free-format-assertion}

- **State today.** `_float_to_nastran_string` (`src/python/meshioplusplus/nastran/_nastran.py`) formats 11 decimals and asserts at most 16 characters. A negative value with a full mantissa needs 17, so `nastran.write(path, mesh, point_format="free")` stops on `-0.123456789012345`. The default `fixed-large` is safe in the core, and fails in the same way in the twin.
- **Steps.**
  - **1.3.1 Fit the width.** Lower the precision until the text fits 16 characters, for a negative sign and for two- and three-digit exponents, and drop the `assert`.
  - **1.3.2 Test it.** Round-trip negative, tiny and huge coordinates through every `point_format`, in the twin and through the public `write`.
- **Done when.** Every finite double is written in every `point_format` and reads back within the digits of its field. **P1** ([Details →](./roadmap_details/01_correctness_debts.md#nastran-free-format-assertion))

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
- **Done when.** `grep -rn "†" doc` returns only the legends. **S** ([Details →](./roadmap_details/02_format_reach.md#211-every-link-and-call-marked-or-taken-from-a-reference))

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
- **2.2.15 CalculiX `frd`.** `cgx -b` (CalculiX GraphiX) reading a binary file meshio++ writes; `ccx2paraview` parses the ASCII layout only, so no open tool checks the binary variant beyond meshio++'s…
- **2.2.16 FEBio `.xplt`.** FEBio Studio or `febio4` opening a file meshio++ wrote: the remeshed series (a mesh section per remeshed step), surfaces with per-surface-node variables, and the compressed…
- **2.2.17 Nastran HDF5.** MSC's own post-processors (Patran, Simcenter) reading a file meshio++ wrote: its tables follow the column sets of the six MSC Nastran 2020 files, but the `CBUSH`, `CGAP`…
- **2.2.18 DOLFINx VTX.** ParaView's `ADIOS2VTXReader` (`tools/gen_vtx_reference.py` drives it) and DOLFINx reading a file meshio++ wrote with several cell types or parts (one block per type and part…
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
| 2.2.15 | `frd.cpp` | [CalculiX](./formats/frd.md) *Binary output* | `test_frd.py` |
| 2.2.16 | `xplt.cpp` | [FEBio](./formats/xplt.md) *Notes* | `test_xplt.py` |
| 2.2.17 | `nastran_h5.cpp` | [Nastran HDF5](./formats/nastran_h5.md) *Verification* | `test_nastran_h5.py` |
| 2.2.18 | `vtx.cpp`; `tools/gen_vtx_reference.py` | [VTX](./formats/vtx.md) *Validation* | `test_vtx.py`, `test_vtx.cpp` |

Full context and probes: [Details →](./roadmap_details/02_format_reach.md#awaiting-a-licensed-run).

### 2.3 Depth in formats already read {#format-depth}


#### 2.3.1 CGNS **L**

- **State today.** Two core readers: the raw HDF5 path `cgns.cpp` (reads every zone, reads and writes `NGON_n`/`NFACE_n` since v9.21.0) and the cgnslib path `cgns_mll.cpp` (every zone too, in zone-name order, since 2.3.1's first step closed), tried first when `MESHIOPLUSPLUS_WITH_CGNSLIB=ON` (`cgns.cpp` lines 2141–2158), needed only for ADF containers and the CGNS 3.x inline-length NGON layout (refused by name at `cgns.cpp` lines 389–393).
- **Steps.**
  - **2.3.1.2 What the structured read left open.** `BC_t` nodes are written back (a region with a `cgns:bc_type:` entry, both engines, `cgnscheck`-clean), Families are read and written as `/` region paths ([CGNS](./formats/cgns.md)), and structured-grid dimensions already travel in `field_data["meshio:structured:<block>"]` (`detail/structured_grid.hpp`).
  - **2.3.1.3 Polyhedra checked by CGNS's own tool.** The writer stores a shared face once with signed `NFACE_n` ids, but no CI job runs `cgnscheck`, and no `NGON_n` fixture comes from another CGNS 4 writer.
- **Done when.** `yf17.cgns` and `bump.cgns`-class examples read with their BC regions in both engines, and `meshioplusplus info` lists them. ([Details →](./roadmap_details/02_format_reach.md#231-cgns))

#### 2.3.2 Exodus II **S**

- **State today.** Global variables, set variables (`exodus:nset:`/`exodus:sset:`), `NSIDED` and `NFACED` blocks, the info and QA records (`mesh.info`, `mesh.qa_records`), and assemblies…
- **Steps.**
  - **2.3.2.4 Assemblies: remaining.** Read and verify an upstream SEACAS/Cubit-written assembly fixture against `exodiff`, and expose `ExodusInfo::mAssemblies` on `mio_format_info` across C, Fortran, Julia, R, Octave, Rust, and WASM (`readMetadata` included).
- **Done when.** `ncdump -h` of a file written back lists the same assembly, global, and set variable names as the SEACAS source, `exodiff` reports no difference on round trip, and C/Rust/WASM inspect… ([Details →](./roadmap_details/02_format_reach.md#232-exodus-ii))

#### 2.3.3 EnSight Gold **M**

- **State today.** `ensight.cpp` / `ensight/_ensight.py`. Written and read in both engines: several parts (`ensight:part`), transient geometry with `change_coords_only`, structured `block` parts on read (annotating `field_data["meshio:structured:<block>"]` via `detail/structured_grid.hpp`; the writer still emits them unstructured), complex variables, and `measured:` / `per measured node` in ASCII, C binary, and Fortran binary.
- **Steps.**
  - **2.3.3.5 Measured binary verification.** Verify the C-binary (`80`-char header + `int32` count + `[id, x, y, z]` vs planar `[x..][y..][z..]`) and Fortran-record particle file layout against a binary `measured:` file written by Ansys EnSight itself.
- **Done when.** A structured `block` part round-trips as `block` in `.geo`, multi-time-set `.case` files resolve each variable's own step table, and an EnSight-written binary particle case reads… ([Details →](./roadmap_details/02_format_reach.md#233-ensight-gold))

#### 2.3.5 OpenFOAM **S**

- **State today.** `openfoam.cpp` + `openfoam_parse.cpp` + `openfoam_write.cpp` / `openfoam/_openfoam.py` (single-region `polyMesh` only, `PARTIAL_ENGINE_EXEMPT["openfoam"]`).
- **Steps.**
  - **2.3.5.1 Fixtures.** Commit a `blockMesh` + `simpleFoam` tutorial case written with `writeCompression on`, one with `sets`, one with a `lagrangian` cloud and one collated…
  - **2.3.5.2 Read-equality tests.** In `tests/python/test_openfoam.py` and `tests/cpp/test_openfoam.cpp`, read each compressed case and its uncompressed twin and compare points, faces…
  - **2.3.5.3 `checkMesh` job.** An optional job in `.github/workflows/` running ESI and Foundation containers on a case `write_openfoam` wrote.
- **Done when.** A tutorial case's `sets`, a `lagrangian` cloud, a collated `processors<N>/` case, and a `blockMesh` + `simpleFoam` case written by OpenFOAM with `writeCompression on` read equal to their uncompressed twins (synthetic cases stand in until upstream OpenFOAM fixtures are committed). ([Details →](./roadmap_details/02_format_reach.md#235-openfoam))

#### 2.3.7 The structured VTK family **S**

- **State today.** `.pvts`, `.pvtr`, and `.pvti` are read and written by both engines (splitting by `partition:part` when parts are axis-aligned boxes).
- **Steps.**
  - **2.3.7.1 VTKHDF structured writers and transient reads.** In `formats/vtkhdf.cpp` and `vtkhdf/_vtkhdf.py`, emit `Type = "RectilinearGrid"` (`XCoordinates`, `YCoordinates`, `ZCoordinates` datasets + `WholeExtent`) and `Type = "StructuredGrid"` (`Points` + `WholeExtent`) whenever `rectilinear_from_mesh` / `curvilinear_from_mesh` (`detail/structured_grid.hpp`) recognizes a single annotated block (gated by an `as_structured=True` / `WriteOptions` default for `.vtkhdf` when `meshio:structured:0` is present); add transient `Steps/` offset support for `StructuredGrid` and `RectilinearGrid` once a VTK 9.7+ sample confirms point/coordinate step offsets. Declare 2.7, the version that specifies both types.
  - **2.3.7.2 `OverlappingAMR`: remaining.** Static `OverlappingAMR` reads in both engines as one block per level with `vtkhdf:amr:level` and `vtkhdf:amr:blanked`.
  - **2.3.7.5 Composites with time, and a `pvpython` gate: remaining.** Temporal composites read in both engines (`Steps` group per leaf block).
  - **2.3.7.6 VTKHDF `Table`, and the versions after 2.8.** Read `Table` (2.8), refused by name today, into `field_data`; review the changelog up to 2.10.
- **Done when.** `read("grid.vts") → write("out.vts")` and `read("grid.vtr") → write("out.vtr")` round-trip in both engines, VTKHDF writes `StructuredGrid` and `RectilinearGrid` readable by `vtkHDFReader`… ([Details →](./roadmap_details/02_format_reach.md#237-the-structured-vtk-family))

#### 2.3.8 Decomposed files, read whole without MPI **M**

- **State today.** `detail/merge_by_global_id.{hpp,cpp}` (twin `_merge_by_global_id.py`) merges partitioned pieces by `global:node_id`/`global:cell_id`, used by the Nemesis family reader (`<base>.<N>.<p>`); `pvtu` emits `partition:part` beside `piece_i` regions in both engines; OpenFOAM reconstructs via `*ProcAddressing` (`openfoam.cpp`).
- **Steps.**
  - **2.3.8.1 Move Elmer and MFEM onto `merge_by_global_id`.** Refactor `elm_read_parts` (`elmer.cpp` line 543) to parse each partition `p` into a standalone piece `Mesh` carrying `global:node_id` (from `mesh.nodes` first column) and `global:cell_id` (from `mesh.elements` / `mesh.boundary`), then call `detail::merge_by_global_id`; do the same in `mf_read_parallel` (`mfem.cpp` line 1255) and their Python twins (`elmer/_elmer.py`, `mfem/_mfem.py`), verifying `tools/bench_ops.sh --hash` (`read_elmer`) keeps its exact digest or re-recording if global-id canonical ordering replaces partition-arrival ordering (stating the decision in `CHANGELOG.md`).
  - **2.3.8.2 Nemesis family writer and `decomp` verification.** Emit `<base>.<N>.<p>` partitioned Exodus/Nemesis files from a mesh carrying `partition:part` (computing `node_num_map`, `elem_num_map`, internal/border node and element lists, and shared inter-partition `node_cmap_*` / `elem_cmap_*` communication maps in both engines), and verify reading a 4-rank SEACAS `decomp` family against its serial `.exo` file.
  - **2.3.8.3 CGNS and MED one file per rank.** Revisit only with a real solver-written multi-file case in hand, since neither standardises a single per-rank filename convention.
- **Done when.** Elmer, MFEM, and Nemesis share `detail/merge_by_global_id`, a written 4-part Nemesis family round-trips back to the serial mesh, and a 4-rank SEACAS `decomp` set reads equal (after… ([Details →](./roadmap_details/02_format_reach.md#238-decomposed-files-read-whole-without-mpi))

#### 2.3.9 Smaller losses, one fix each **S–M**

- **2.3.9.8 glTF extensions and compression in release wheels.** Draco (`KHR_draco_mesh_compression`), meshopt (`EXT_meshopt_compression`), `EXT_mesh_features`, and `EXT_structural_metadata` are read by both engines (`MESHIOPLUSPLUS_WITH_DRACO`, `MESHIOPLUSPLUS_WITH_MESHOPT`; `DracoPy` and `meshoptimizer` for the Python twin; [glTF](./formats/gltf.md#reading)). Remaining: the decoders in the release wheels, meshopt writing, and reading the successor `KHR_meshopt_compression`. **S–M**

Full context and probes: [Details →](./roadmap_details/02_format_reach.md#239-smaller-losses-one-fix-each).

#### 2.3.10 MOAB H5M sets, element tags and DAGMC conventions **M**

- **State today.** `src/cpp/src/formats/h5m.cpp` (lines 216–295) and `src/python/meshioplusplus/h5m/_h5m.py` read and write linear and quadratic MOAB element types and dense tags in both engines, and decode…
- **Steps.**
  - **2.3.10.2 Writing `tstt/sets` and DAGMC topology.** Assign contiguous MOAB entity-set handles starting at `max_entity_handle + 1`; build `tstt/sets/list` `(N_sets, 4)` `int64` (`[contents_end_idx, children_end_idx, parents_end_idx, set_flags]`, using `MESHSET_SET = 0x2` and range-compressed `(start_handle, count)` pairs when `MESHSET_COMPACT = 0x8` applies, or flat handles in `tstt/sets/contents`), `tstt/sets/children` and `tstt/sets/parents` from `/` region paths (`detail/region_tree.hpp`) and `dagmc:` volume-to-surface topology; write sparse `tstt/tags/{CATEGORY,NAME,GLOBAL_ID,MATERIAL_SET,NEUMANN_SET,DIRICHLET_SET}/{id_list,values}` datasets and `GEOM_SENSE_2` `(N_surfs, 2)` `[forward_vol_handle, reverse_vol_handle]` from `field_data["dagmc:surface_sense"]`.
- **Done when.** An OpenMC DAGMC `.h5m` model round-trips its material, boundary, surface, and volume sets in both engines, and `mbsize` reports matching entity, tag, and set counts. ([Details →](./roadmap_details/02_format_reach.md#2310-moab-h5m-sets-element-tags-and-dagmc-conventions))

#### 2.3.11 STEP AP242 tessellated geometry and semantic GD&T PMI **M** {#step-ap242-pmi}

- **State today.** `src/cpp/src/formats/step.cpp` and `src/cpp/src/detail/step_brep.{hpp,cpp}` write AP214 faceted/analytic `ADVANCED_FACE` B-reps without OpenCASCADE, while reading STEP delegates unconditionally to `providers.hpp` (`cad_kernel()`, `src/cpp/providers/occt/`).
- **Steps.**
  - **2.3.11.1 Kernel-free AP242 tessellated reader and writer (`faces="ap242_tessellated"`).** Add a lightweight ISO 10303-21 instance scanner in `detail/step_ap242.{hpp,cpp}` and `step/_step.py`: when a STEP file contains `TRIANGULATED_FACE` / `COMPLEX_TRIANGULATED_FACE` / `TESSELLATED_SURFACE_SET` over `COORDINATES_LIST` (and either OpenCASCADE is absent or `ReadOptions` / `prefer_tessellated=True` asks for it), decode vertices, per-vertex normals (`pnindex` / `normals`), triangle lists (`triangles` / `triangle_strips` / `triangle_fans`), and face IDs (`step:face_id` cell regions) directly in both engines with no CAD kernel dependency.
  - **2.3.11.2 Semantic PMI GD&T extraction for `measure`.** Decode AP242 semantic PMI entities (`DATUM_FEATURE`, `DATUM`, `FLATNESS_TOLERANCE`, `CYLINDRICITY_TOLERANCE`, `PERPENDICULARITY_TOLERANCE`, `PARALLELISM_TOLERANCE`, `COAXIALITY_TOLERANCE`, `POSITION_TOLERANCE`, `SURFACE_PROFILE_TOLERANCE`, `PLUS_MINUS_TOLERANCE`) linked via `GEOMETRIC_ITEM_SPECIFIC_USAGE` to face IDs into structured `field_data["step:pmi:*"]` arrays, and add a helper in `measure` to evaluate a registered scan against every PMI callout on the reference STEP mesh automatically.
- **Done when.** An AP242 tessellated STEP model reads and writes in both engines on a build with `-DMESHIOPLUSPLUS_WITH_OCCT=OFF` (and in lean WASM), and NIST MBE PMI callouts decode to the exact tolerance… ([Details →](./roadmap_details/02_format_reach.md#step-ap242-pmi))

### 2.4 New formats {#new-formats}


#### 2.4.1 Fluent case and data **S**

- **State today.** `src/cpp/src/formats/ansys.cpp` (`FluentReader`, `read_ansys`) and `ansys/_ansys.py` read the legacy ASCII `.msh`/`.cas` (sections 10, 12, 13, 2010, 3010 and so on) and attach `.dat` sections (`300`, `2300`, `3300`) as cell and face data on hand-built files only.
- **Steps.**
  - **2.4.1.2 Legacy `.dat`: verify.** Cross-check VTK's `room.cas`/`room.dat` against `vtkFLUENTReader` and complete the Fluent sub-section ID → variable-name table (`1` pressure, `2` x-velocity, `3` y-velocity, `4` z-velocity, `5` temperature, `6` enthalpy, `101` density, `114` turbulent KE, `115` dissipation rate, …).
  - **2.4.1.3 CFF `.cas.h5`/`.dat.h5` (`fluent_h5`).** Read `/meshes/1/nodes/coords/<id>`, `/meshes/1/faces/nodes/<id>` + `c0`/`c1` owner/neighbour topology (inverting into cells/polyhedra via a two-pass CSR helper), zone metadata under `/meshes/1/faces/zoneTopology` and `cells/zoneTopology`, and `/results/1/phase-1/{cells,faces}/<field>/1` in both engines (`MESHIOPLUSPLUS_WITH_HDF5` / `h5py`), referencing VTK's `vtkFLUENTCFFReader` (`BSD-3-Clause`) and PyFluent (`MIT`) for group schemas. Refuse overset and AMR cases by name.
  - **2.4.1.4 Writing.** Emit legacy `.cas`/`.dat` pairs in both engines; emit `.cas.h5`/`.dat.h5` once verified in Fluent (or mark `fluent_h5` in `READ_ONLY` with a 2.2 licensed-run probe until Fluent opens a written file).
- **Done when.** VTK's `room.cas`/`room.dat` and `room.cas.h5`/`room.dat.h5` read to the exact cell counts, zone regions, and field min/max ranges `vtkFLUENTReader` and `vtkFLUENTCFFReader` report in both… ([Details →](./roadmap_details/02_format_reach.md#241-fluent-case-and-data))

#### 2.4.2 PLOT3D: verify **XS**

- **State today.** `src/cpp/src/formats/plot3d.cpp` and `src/python/meshioplusplus/plot3d/_plot3d.py` read and write single- and multi-block ASCII, C-binary, and Fortran-unformatted `.xyz`/`.p3d`/`.p3dfmt`…
- **Steps.** Fetch a public-domain NASA Langley Turbulence Modeling Resource (TMR) multi-block `.p3dfmt` / `.ufmt` grid (e.g. 2-D NACA 0012 or 3-D ONERA M6 wing), commit a small slice under `tests/python/meshes/plot3d/` with a `CITATION.cff` attribution, and verify block dimensions, endianness auto-detection, and byte-equal unformatted round-trip in both engines.
- **Done when.** `MESHIOPLUSPLUS_STRICT_CORE=1 pytest tests/python/test_plot3d.py` reads the committed TMR slice in both engines to the published block dimensions, and rewrites it byte-equal through the… ([Details →](./roadmap_details/02_format_reach.md#242-plot3d-verify))

#### 2.4.3 Coastal and ocean meshes **XS**

- **State today.** `formats/adcirc.cpp`, `formats/ugrid_nc.cpp` and `formats/selafin.cpp` with their Python twins read and write meshes, nodal and elemental fields and time series, tested on inline-built files (`tests/python/test_adcirc.py`, `test_ugrid_nc.py`, `test_selafin.py`).
- **Steps.**
  - **2.4.3.2 UGRID-conventions NetCDF: verify.** Test `ugrid_nc` on an upstream Delft3D-FM `_map.nc` (mixed triangles/quads/pentagons with `mesh2d_face_nodes` `_FillValue` padding and face/edge velocity variables).
  - **2.4.3.3 ADCIRC: verify.** Test `adcirc` on ADCIRC's public quarter-annular tidal harbour benchmark (`fort.14`, `fort.63`, `fort.64`), add weir/barrier pair columns (`IBTYPE = 4, 24` front/back node pairs and crest heights in `field_data`), and verify NetCDF `fort.63.nc` delegates cleanly through `ugrid_nc`.
  - **2.4.3.4 TELEMAC Selafin: verify.** Cross-check `selafin` single/double-precision 2-D and 3-D sigma-layer (`NPLAN > 1` prisms) outputs against Blue Kenue / QGIS `MDAL` (`MIT`/`LGPL` via subprocess) or a local TELEMAC run.
- **Done when.** Upstream Delft3D-FM `_map.nc` and ADCIRC quarter-annular fixtures pass in `test_ugrid_nc.py`/`test_adcirc.py` (`MESHIOPLUSPLUS_STRICT_CORE=1`), and `selafin` 3-D prism extrusion matches `MDAL`. ([Details →](./roadmap_details/02_format_reach.md#243-coastal-and-ocean-meshes))

#### 2.4.5 3MF: verify **XS**

- **State today.** Read and written in both engines (`src/cpp/src/formats/threemf.cpp` over `detail/zip_archive.hpp`, twin `threemf/_threemf.py`, [3MF](./formats/3mf.md)), cross-checked against `lib3mf` both…
- **Steps.** Run the 3MF Consortium's permissive core specification sample suite (`github.com/3MFConsortium/3mf-samples`, `BSD-2-Clause`†) through both engines (verifying multi-object `<build>` transforms and `<components>` hierarchies) and verify a written multi-part colour/material `.3mf` imports cleanly into PrusaSlicer CLI (`prusa-slicer --info`).
- **Done when.** `pytest tests/python/test_threemf.py` runs the Consortium sample files through both engines with the expected object, component and build-item counts and transforms, and a written… ([Details →](./roadmap_details/02_format_reach.md#245-3mf-verify))

#### 2.4.7 OpenVDB (`.vdb`): release wheels and Blender verification **S**

- **State today.** The `meshioplusplus-openvdb` provider add-on (`OpenVdbProvider` in `providers.hpp` line 294, `formats/openvdb.{hpp,cpp}`, `src/cpp/providers/openvdb/openvdb_provider.cpp`…
- **Steps.** (1) Add a `wheels-openvdb` matrix job in `.github/workflows/wheels.yml` running `build/build-openvdb.sh` (static `zlib` + `blosc` + `imath`/`half` + `onetbb` + `openvdb` with `-fPIC`, matching the `wheels-occt` / `wheels-netgen` add-on wheel jobs) to build and test `meshioplusplus-openvdb` wheels on Linux, macOS, and Windows, updating `LICENSE-BINARIES.md`; (2) import a meshio++-written narrow-band `GRID_LEVEL_SET` and fog `.vdb` into headless Blender (`blender -b --python` importing `bpy.ops.object.volume_import`) to confirm voxel transforms and active tiles match Blender's OpenVDB loader.
- **Done when.** `wheels.yml` builds and tests `meshioplusplus-openvdb` wheels on Linux, macOS and Windows, a written narrow-band `GRID_LEVEL_SET` and a fog volume import into headless Blender with matching… ([Details →](./roadmap_details/02_format_reach.md#247-openvdb-vdb-release-wheels-and-blender-verification))

#### 2.4.8 Materials and textures: validator and Blender verification **XS**

- **State today.** `field_data["texture:png"]` round-trips through glTF/GLB (`baseColorTexture` + `TEXCOORD_0` `uv`) and OBJ (`.mtl` `Kd` + `map_Kd` sidecar, `usemtl` regions), and…
- **Steps.** The Khronos validator already runs in CI: the `gltf-validator` job of `.github/workflows/ci.yml` (`gltf-validator@2.0.0-dev.3.10`, `MESHIOPLUSPLUS_REQUIRE_GLTF_VALIDATOR=1`) runs `test_the_khronos_validator_accepts_the_output` in `tests/python/test_gltf.py`, but only on geometry and field output, not on a textured file.
- **Done when.** `.github/workflows/ci.yml`'s `gltf-validator` job also validates a textured `.glb` written after `bake_texture` (zero errors, zero warnings with `--max-issues 0`), and the Blender import… ([Details →](./roadmap_details/02_format_reach.md#248-materials-and-textures-validator-and-blender-verification))

#### 2.4.9 High-order spectral-element and flux-reconstruction formats (PyFR and Nek5000/NekRS) **S**

- **State today.** Both readers and writers ship in both engines (`src/cpp/src/formats/pyfr.cpp` + `pyfr/_pyfr.py`, [PyFR](./formats/pyfr.md); `src/cpp/src/formats/nek5000.cpp` + `nek5000/_nek5000.py`…
- **Steps.** Cross-check against upstream `BSD-3-Clause` solver cases: (1) install `pyfr` in an optional-readers CI step (or generate a frozen `.npz` reference from `pyfr import` + `pyfr export` on PyFR's `inc_cylinder_2d` / `euler_vortex_2d` curved `.pyfrm`/`.pyfrs`) and verify element node permutations and conservative field values match to 10⁻¹²; (2) cross-check Nek5000's `turbChannel` / `eddy_uv` `.re2` + `#std` `.f00001` against VTK's `vtkNek5000Reader` (`pvpython` / `vtk` Python wheel), and add `#v004` double-precision `.re2` writing (`WriteOptions`) alongside `#v002`.
- **Done when.** Upstream curved PyFR `.pyfrm`/`.pyfrs` and Nek5000 `.re2`/`.f00001` fixtures pass parity against `pyfr export` and `vtkNek5000Reader` in both engines (`MESHIOPLUSPLUS_STRICT_CORE=1`). ([Details →](./roadmap_details/02_format_reach.md#249-high-order-spectral-element-and-flux-reconstruction-formats-pyfr-and-nek5000nekrs))

#### 2.4.10 VTK `PartitionedDataSet` and `PartitionedDataSetCollection` XML (`.vtpd`, `.vtpc`) **S–M** {#vtk-vtpc}

- **State today.** `src/cpp/src/formats/vtm.cpp` (`vtm_parse_index`, `write_vtm_codec`, lines 119–250) and `vtm/_vtm.py` read and write `.vtm` only (`ReadError` on `type="vtkPartitionedDataSetCollection"` at…
- **Steps.**
  - **2.4.10.2 `.vtpc` reader and writer with `<DataAssembly>` hierarchy (`formats/vtpc.{hpp,cpp}`, `vtpc/_vtpc.py`).** Parse `<Partition index="i" name="…">` groups and the embedded `<DataAssembly>` XML attribute/child tree (`id`, `label`/`name`, `<DataSetIndices>`), mapping assembly paths onto `/` hierarchical `Cell` regions and `field_data["meshio:tree"]` (`detail/region_tree.hpp`); on write, carve partitions by top-level region or `vtpc:partition` and serialize the `<DataAssembly>` hierarchy so ParaView's *Multiblock Inspector / Data Assembly* tree matches `Exodus` and `CGNS` assembly trees 1-to-1.
- **Done when.** A multi-assembly Exodus II file converted `exo → vtpc → exo` preserves its nested assembly hierarchy in both engines, and ParaView / `vtkXMLPartitionedDataSetCollectionReader` reads… ([Details →](./roadmap_details/02_format_reach.md#vtk-vtpc))

#### 2.4.11 Subsurface and reservoir corner-point grids (Eclipse / OPM Flow `.grdecl` and `.egrid`) **M** {#eclipse-corner-point}

- **State today.** No `grdecl` or `egrid` format exists: `ls src/cpp/src/formats | grep -E 'grdecl|egrid'` is empty and `detect` does not know the extensions.
- **Steps.**
  - **2.4.11.1 ASCII `.grdecl` (`formats/grdecl.{hpp,cpp}`, `grdecl/_grdecl.py`).** Parse `SPECGRID` / `DIMENS` `(nx, ny, nz)`, `MAPAXES` coordinate frame transform, `COORD` `6 * (nx + 1) * (ny + 1)` pillar top/bottom endpoints, `ZCORN` `8 * nx * ny * nz` corner z-values (interpolating `(x, y)` linearly along each pillar `(x_top, y_top, z_top) → (x_bot, y_bot, z_bot)` at `z_corner`, deduplicating coincident corners along unbroken pillars within `mPinchTolerance` while keeping fault-throw split nodes distinct), `ACTNUM` (`cell_data["eclipse:actnum"]`, with an option `drop_inactive=False` keeping the full `nx*ny*nz` logical indexing by default), and arbitrary scalar property keywords (`PORO`, `PERMX`, `PERMY`, `PERMZ`, `SATNUM`, `FIPNUM`) as `cell_data`.
  - **2.4.11.2 Binary `.egrid` + `.init`/`.unrst` properties.** Parse Eclipse binary Fortran-record `.EGRID` (`FILEHEAD`, `GRIDHEAD`, `MAPAXES`, `COORD`, `ZCORN`, `ACTNUM`, `NNC1`/`NNC2` fault pairs stored in `field_data["eclipse:nnc"]`), optionally attaching static `.INIT` and transient `.X000n`/`.UNRST` step fields (`PRESSURE`, `SWAT`, `SGAS`, `RS`) through the sequence reader.
- **Done when.** A faulted 3-layer corner-point grid with `MAPAXES`, `ACTNUM` pinch-outs, `PORO`/`PERMX`, and fault `NNC`s round-trips `.grdecl ↔ .egrid` and converts to `.vtu` with positive cell volumes… ([Details →](./roadmap_details/02_format_reach.md#eclipse-corner-point))

#### 2.4.12 Block-structured AMR plotfiles (AMReX / BoxLib directories) **M** {#amrex-plotfile}

- **State today.** No AMReX reader exists: `ls src/cpp/src/formats | grep -i amrex` is empty and `registry.cpp` has no directory sniff for `Header` files.
- **Steps.**
  - **2.4.12.1 Multi-level reader (`formats/amrex.{hpp,cpp}`, `amrex/_amrex.py`).** Parse `Header` (variable names, spatial dimension `2` or `3`, `time` → `field_data["meshio:time"]`, `finest_level`, domain `[prob_lo, prob_hi]`, refinement ratios `r_l`, per-level box index bounds, and relative `Level_<l>/Cell` paths), read each `Level_<l>/Cell_H` (`VisMF` box array + byte offsets into `Cell_D_%05d` multi-FAB files), emit one `quad`/`hexahedron` cell block per AMR box (or per level, tagging `amrex:level`, `amrex:box_id`, and `vtkhdf:amr:blanked = 1` on coarse cells covered by refined level l+1 boxes via integer box-intersection arithmetic), and read Fortran column-major `(nx, ny, nz, ncomp)` FAB slabs into `cell_data` in `parallel_for`.
  - **2.4.12.2 Writer.** Emit `HyperCLaw-V1.1` `Header` + `Level_<l>/Cell_H` + `Cell_D_00000` from any single-level uniform grid (`grid` / `voxelize` / `meshio:structured:0`) or…
- **Done when.** Upstream AMReX `BSD-3-Clause` 2-D/3-D multi-level plotfile fixtures read in both engines to the exact cell counts, `vtkhdf:amr:blanked` coarse-fine masks, and conserved field integrals… ([Details →](./roadmap_details/02_format_reach.md#amrex-plotfile))

---

## 3. Quality of implementation {#quality-of-implementation}

Full context, code anchors, and probes: [03_quality_of_implementation.md](./roadmap_details/03_quality_of_implementation.md).

### 3.1 OSS-Fuzz submission **S**

- **State today.** The maintainer's Google-account contact is confirmed, the submission files pass OSS-Fuzz's presubmit checks, and the helper-container image and external-engine ASan build pass.
- **Steps.**
  - **3.1.1** In a checkout of `google/oss-fuzz` with the four files under `projects/meshioplusplus/`: run `python3 infra/helper.py build_image meshioplusplus`, then…
  - **3.1.2** Run `build_fuzzers --clean --sanitizer coverage`, unpack one seed corpus, run…
  - **3.1.4** Open the pull request in `google/oss-fuzz`, answer review, and replace the command block in [Fuzzing](./fuzzing.md#oss-fuzz) with the record of what ran…
  - **3.1.6 Keep a corpus here either way.** Acceptance is not certain. `fuzz.yml` runs weekly but starts from the seeds each time: persist each format's corpus between runs and lengthen the scheduled campaign.
- **Done when.** The project builds on oss-fuzz.com and its first reports arrive, and the weekly run here starts from the corpus of the run before. ([Details →](./roadmap_details/03_quality_of_implementation.md#31-oss-fuzz-submission))

### 3.3 The meshing corpora: sources and first numbers **S**

- **State today.** `tools/cad_corpus.py` and `tools/tet_corpus.py` fetch, measure and (`--record`) hash their archives; `.github/workflows/cad_corpus.yml` and `tet_corpus.yml` run them weekly, and `fetch_https` takes `archive: "7z"`.
- **Steps.**
  - **3.3.1 NIST MBE PMI CTC/FTC archives.** Record the downloaded archive SHA-256 hashes from a scheduled `cad_corpus.yml` run (`tools/cad_corpus.py fetch --record`) and commit them to the CAD…
  - **3.3.2 ABC chunk sample.** Record the SHA-256 hashes of the selected ABC STEP chunk from a scheduled `cad_corpus.yml` run and commit them to the manifest.
  - **3.3.3 The scheduled Thingi10K run.** The hashes and the table are in; get a green scheduled run of `tet_corpus.yml` (run `46777557604` failed in the `Tetrahedralize and measure every model` step).
- **Done when.** Both `cad_corpus.yml` and `tet_corpus.yml` finish green with pinned SHA-256 hashes in their manifests. ([Details →](./roadmap_details/03_quality_of_implementation.md#33-the-meshing-corpora-sources-and-first-numbers))

### 3.5 Clang-Tidy beyond includes **S–M**

- **State today.** `.clang-tidy` enables the families named above; `tools/tidy/{bugprone,cert,cppcoreguidelines,misc,modernize,performance,readability}.json` hold the baselines (`tools/tidy_baseline.py`), `tidy-diff` in `.github/workflows/ci.yml` gates changed lines and `tidy-report` runs on `master`.
- **Steps.**
  - **3.5.1** Exclude `bindings/c/include/` from C++-only checks in `.clang-tidy` / `tools/tidy_baseline.py` and re-record `modernize.json` and `readability.json`…
  - **3.5.2** Add `NATIVE` and `KRATOS` mesh-backend compile-db runs in `tools/tidy_report.py` / `tools/tidy/` (`build/configure.sh --mesh-backend NATIVE` and `KRATOS`…
  - **3.5.3** *(Repo admin)* Mark `tidy-diff` as a required status check in GitHub branch-protection settings for `master`.
- **Done when.** All per-family baselines reach zero (or documented `NOLINT(<check>): <reason>`), `NATIVE` and `KRATOS` baselines exist, and `tidy-diff` is required on `master`. ([Details →](./roadmap_details/03_quality_of_implementation.md#35-clang-tidy-beyond-includes))

### 3.10 More analyzers, triaged once **S**

- **State today.** `.github/workflows/codeql.yml` runs CodeQL, `.github/workflows/weekly_quality.yml` runs GCC `-fanalyzer`, `src/cpp/src/detail/thread_annotations.hpp` carries the thread-safety annotations, and [static analysis](./static_analysis.md#rule-family-ownership) has the rule-family table.
- **Steps.**
  - **3.10.1 Read the alerts.** With a token that has `security-events: read`, run `gh api 'repos/loumalouomega/meshioplusplus/code-scanning/alerts?state=open&severity=high'` and list…
  - **3.10.2 Triage once.** Fix each high-severity alert, or dismiss it in the Security tab with a stated reason; add the reason beside the rule family in [static…
  - **3.10.3 Require it.** *(Repo admin)* Add the CodeQL check to `master`'s branch-protection rules.
- **Done when.** Zero high-severity CodeQL alerts are confirmed in the repository Security tab and CodeQL is marked as a required status check in GitHub branch-protection settings. ([Details →](./roadmap_details/03_quality_of_implementation.md#310-more-analyzers-triaged-once))

### 3.11 Coverage and test depth **S**

- **3.11.4 Examples that run.** Python notebooks (`example/python/*.ipynb`), `pytest --codeblocks README.md doc/` (`codeblocks` job), and advisory `notebooks-julia`, `notebooks-r`, and `notebooks-octave` jobs are wired in `.github/workflows/notebooks.yml`. **S**
- **3.11.5 Low-coverage production hotspots ranked by SonarCloud.** Direct in-process `_vtx.py` tests (`tests/python/test_vtx_python_twin.py`) are landed using mock `adios2` stand-ins so `_vtx.py` is covered even when `_core` carries ADIOS2. **S**

Full context and probes: [Details →](./roadmap_details/03_quality_of_implementation.md#311-coverage-and-test-depth).

### 3.14 Supply chain **S**

- **State today.** `SECURITY.md`, `.github/dependabot.yml`, SHA-pinned actions, `.github/workflows/scorecard.yml`, the weekly `deps-pins-check`, build-provenance attestation, `tools/gen_sbom.py` (CycloneDX), `REUSE.toml` and `LICENSES/` are in place.
- **Steps.**
  - **3.14.1 A script.** `tools/add_spdx_headers.py` inserts the line into the banner comment of every installed header that lacks one and is idempotent; `--check` fails on a…
  - **3.14.2 Land it in an ABI-reviewed release.** Run the script in the release's pull request together with its [ABI review](./abi_reviews.md) row, regenerate the single header (`tools/amalgamate.sh`)…
  - **3.14.3 Guard it.** Call `tools/add_spdx_headers.py --check` from the `lint` job so a new header cannot omit the line.
  - **3.14.8 Hash-pinned Python and npm installs in CI.** OpenSSF Scorecard's `PinnedDependencies` check raises 78 open code-scanning alerts: 75 `pip install` commands, 2 `npm` commands and 1 download-then-run step in `.github/workflows/{ci,notebooks,weekly_quality,wheels,wasm,tet_corpus,boolean_corpus,sonarcloud,packages,fuzz,docs}.yml` (`ci.yml` holds 55) install packages by name, so a compromised upload would reach a job unchecked.
  - **3.14.9 Document the PyPI attestations.** Releases already publish [PEP 740](https://peps.python.org/pep-0740/) attestations through Trusted Publishing; [installation](./installation.md) explains `gh attestation verify` only. Add `pypi-attestations verify pypi`.
- **Done when.** All 328 installed headers carry SPDX headers (audited in an ABI review) and `reuse lint` passes cleanly. ([Details →](./roadmap_details/03_quality_of_implementation.md#314-supply-chain))

### 3.15 The platform matrix **S**

- **3.15.1 Free-threaded CPython.** `py::mod_gil_not_used()`, `cp314t-*` wheel targets (cibuildwheel 4.x dropped `cp313t-*`, commit `97909db`) in `.github/workflows/wheels.yml`, registry/cache locks, and the `ubuntu-24.04` `3.14t` leg (asserting `not sys._is_gil_enabled()`) in `.github/workflows/ci.yml` are landed, and PyPI has carried `cp314t` base wheels since 21.3.0. Remaining: test those wheels with `PYTHON_GIL=0`, and build `cp314t` for the add-ons. **S**
- **3.15.2 musllinux.** All five `CIBW_SKIP` entries in `.github/workflows/wheels.yml` (lines 113, 248, 345, 445, 533) currently skip `*-musllinux*`. **S–M**
- **3.15.3 Big-endian.** The weekly `s390x-big-endian` job in `.github/workflows/weekly_quality.yml` now cross-compiles natively on `x86_64` with `g++-s390x-linux-gnu` and executes `ctest` under `qemu-s390x -L /usr/s390x-linux-gnu` (eliminating the 180-minute QEMU compilation timeout). **S**
- **3.15.5 A Python support policy, and 3.15 wheels.** `pyproject.toml` has `requires-python = ">=3.10"`, but 3.10 reached end of life on 1 October 2026, and no wheel is built for 3.15, released on 9 October 2026. State the policy, raise the floor to 3.11, and add `cp315` and `cp315t`. **M**, **P1**

Full context and probes: [Details →](./roadmap_details/03_quality_of_implementation.md#315-the-platform-matrix).

### 3.16 Documentation checks **S**

- **3.16.1 Links.** `.github/workflows/links.yml` runs `lychee` on docs and is green. **S**
- **3.16.5 README and page contradictions, and stray root files.** The README says both that the native CLI has `convert -s/-d` and that it is "still Python-only", and three test or viewer outputs are tracked at the repository root. **S**, **P3**

Full context and probes: [Details →](./roadmap_details/03_quality_of_implementation.md#316-documentation-checks).

### 3.17 Build ergonomics **S**

- **3.17.1 CMake presets.** `CMakePresets.json` (including `msan`), `build/configure.sh --preset`, and eight CI jobs (`cpp-tests`, `coverage`, `cpp-sanitize`, `cpp-tsan`, `fuzz-msan`, `notebooks-julia`, `notebooks-r`, `notebooks-octave`) use `--preset`. **S**
- **3.17.3 Compile time.** Optional precompiled headers (`MESHIOPLUSPLUS_USE_PCH`) are landed for `meshioplusplus_tests` in `CMakeLists.txt`, and `CMAKE_UNITY_BUILD=ON` is verified end-to-end on `meshioplusplus_core_obj`, `meshioplusplus_cli`, and `meshioplusplus_c_obj` (`libmeshioplusplus.so`). **M**

Full context and probes: [Details →](./roadmap_details/03_quality_of_implementation.md#317-build-ergonomics).

### 3.22 The `kahip` 3.27 wheel crashes on import **S** {#kahip-327}

- **State today.** `pyproject.toml` has `kahip = ["kahip<3.31"]` (line 61); the `kahip` job of `.github/workflows/ci.yml` builds KaHIP v3.25 from source (cache key `kahip-v3.25`) and also installs `pip install "kahip<3.27"` (line 1307).
- **Steps.**
  - **3.22.1 Test the later wheels.** For each of 3.28, 3.29 and 3.30: `pip download kahip==<v> --no-deps`, unzip, and `objdump -d kahip*.so | grep -c zmm`; a non-zero count is a SIGILL risk…
  - **3.22.2 Tighten the extra.** Set `kahip = ["kahip<3.27"]` (or the highest version step 1 clears) in `pyproject.toml` and add a test (a new `tests/python/test_extras_pins.py`) that the…
  - **3.22.3 Report it upstream.** File the `objdump` evidence at `KaHIP/KaHIP`.
  - **3.22.4 Lift the bound.** Once a baseline x86-64 wheel ships, raise the bound in `pyproject.toml` and `ci.yml` together.
- **Done when.** `pip install "meshioplusplus[kahip]"` on an `ubuntu-24.04` runner followed by `python -c "import kahip; import meshioplusplus"` exits 0, and… ([Details →](./roadmap_details/03_quality_of_implementation.md#kahip-327))

### 3.24 Structural decomposition of high-cognitive-complexity translation units **M** {#cognitive-complexity}

- **State today.** Eight monoliths are split (the *Completed* line in the details); `nastran_h5.cpp` is still whole.
- **Steps.**
  - **3.24.3 Split `nastran_h5.cpp`.** Into `nastran_h5_internal.hpp` and the three units named below on a build with HDF5; `ctest -R NastranH5` and `tests/python/test_nastran_h5.py` unchanged.
  - **3.24.4 Measure.** Re-run SonarCloud's `cognitive_complexity` on the units of `fit_cad_occt` and `nastran_h5` and record the per-unit numbers here.
- **Done when.** `nastran_h5.cpp` is split under 1,600 ncloc / 1,200 cognitive complexity per unit in SonarCloud (and post-split SonarCloud confirms all 8 already-split monoliths… ([Details →](./roadmap_details/03_quality_of_implementation.md#cognitive-complexity))

### 3.26 Metamorphic property-based testing across the operations layer **S–M** {#metamorphic-properties}

- **State today.** `tests/python/test_properties.py` tests basic volume conservation and determinism on selected operations; there is no systematic table mapping every operation in `__all__` to its required…
- **Steps.**
  - **3.26.1 Operation invariance matrix (`tests/python/test_metamorphic_ops.py` & `tests/cpp/test_metamorphic_ops.cpp`).** Classify every geometry/field operation into checked families tested over multi-block mixed meshes (`tetra` + `wedge` + `hexahedron` + `polyhedron`, with…
- **Done when.** Every operation in `meshioplusplus.__all__` belongs to at least one automated metamorphic relation in `test_metamorphic_ops.py` (or a documented exemption list with reason), and runs in… ([Details →](./roadmap_details/03_quality_of_implementation.md#metamorphic-properties))

### 3.27 Cross-ISA floating-point determinism audit (`x86_64`, `aarch64`, `wasm32`) **S** {#cross-isa-determinism}

- **State today.** The core's compile options carry `-ffp-contract=off` for GNU and Clang (`_mio_core_copts`, `CMakeLists.txt` lines 836–845); MSVC's default `/fp:precise` never contracts.
- **Steps.**
  - **3.27.2 Cross-runner digest comparison (`x86_64` vs `aarch64` vs `wasm32`).** Run `meshioplusplus_bench_ops --hash --tier S` on `ubuntu-24.04` (`x86_64`), `ubuntu-24.04-arm` (`aarch64`), `macos-14` (`arm64`), `windows-latest`, and…
- **Done when.** No unintended FMA contraction difference exists across Linux/macOS/Windows/WASM builds for pure-algebraic operations, and an `aarch64` determinism check runs in… ([Details →](./roadmap_details/03_quality_of_implementation.md#cross-isa-determinism))

### 3.28 Mesh-backend digest parity (`MESHIO`, `NATIVE`, `KRATOS`) **M** {#mesh-backend-parity}

- **State today.** The matrix legs `{ mesh: NATIVE, parallel: OPENMP }` and `{ mesh: KRATOS, parallel: OPENMP }` of the `cpp-tests` job in `.github/workflows/ci.yml` run `ctest` per backend; `tests/cpp/test_native_backend.cpp`, `test_kratos_backend.cpp` and `test_kratos_bridge.cpp` test the backends themselves.
- **Steps.**
  - **3.28.2 Classify the differences.** Run tier S once and sort each differing row into a defect (fix it in the operation), an input-ordering difference of the backend (document it in [mesh…
- **Done when.** `tools/bench_ops.sh … --hash` with the three mesh backends exits 0 on tier S, or every remaining difference is a documented row of [mesh backends](./cpp_backends.md) with its cause. ([Details →](./roadmap_details/03_quality_of_implementation.md#mesh-backend-parity))

### 3.30 Compile-time memory-safety spike with Safe C++ (`safec++ -fsyntax-only`) **S** {#safe-cxx-spike}

- **State today.** No `safec++` or `safecc` invocation exists in `tools/` or `.github/workflows/`.
- **Steps.**
  - **3.30.1 Measure check-only feasibility on self-contained parser and detail units.** Install a pinned `safe-c` release binary in a local or scratch environment and run `safec++ -fsyntax-only` (using the `compile_commands.json` flags from `build/configure.sh`) on six small, untrusted-input-facing translation units with minimal third-party coupling: `src/cpp/src/detail/fortran_records.cpp`, `src/cpp/src/detail/zlib_inflate.cpp`, `src/cpp/src/detail/gzip_deflate.cpp`, `src/cpp/src/detail/csg_parser.cpp`, `src/cpp/src/formats/stl.cpp`, and `src/cpp/src/formats/off.cpp` (plus `ply.cpp` if those pass).
  - **3.30.2 Assess header annotations, ABI, and single-header compatibility.** Determine the minimal trusted-code surface (`[[gsl::Owner]]`, `[[gsl::Pointer]]`, `[[clang::lifetimebound]]`, or `__unsafe` guarded behind a macro that expands to nothing on GCC, stock Clang, MSVC, and Emscripten) needed for `NDArray`, `Mesh`, and `CellView` to let format readers compile cleanly under `safec++ -fsyntax-only`.
  - **3.30.3 Go/no-go decision and advisory CI wiring.** Record the measured table in [static analysis](./static_analysis.md) (in the pattern of the [clice spike](./static_analysis.md#clice-spike)).
- **Done when.** The six-unit measurement table and the go/no-go decision are recorded in [static analysis](./static_analysis.md), any real memory/lifetime bug surfaced during 3.30.1 is fixed with a… ([Details →](./roadmap_details/03_quality_of_implementation.md#safe-cxx-spike))

### 3.34 Automated release artifact smoke matrix **S** {#release-artifact-smoke}

- **State today.** `.github/workflows/cli.yml` verifies Linux x86_64 `.AppImage`, macOS arm64 `.dmg`, and Windows x86_64 `.exe`, plus four static CLI archives, but does not yet test Linux arm64 AppImage, macOS x86_64 DMG, or end-to-end SBOM and provenance verification on downloaded release assets.
- **Steps.**
  - **3.34.1 Expand GUI architecture coverage.** Add Linux `aarch64` `.AppImage` and macOS `x86_64` `.dmg` legs (or universal `.app` bundle) to `cli.yml`'s `gui` and `verify-gui` matrices.
  - **3.34.2 Verify SBOM and provenance attestations.** Add a post-build check validating `meshioplusplus-cli.cdx.json` against the CycloneDX schema and asserting SHA-256 checksums for every CLI archive and native GUI package.
  - **3.34.3 Guard every Linux wheel against [#306](https://github.com/loumalouomega/meshioplusplus/issues/306).** `tests/wheel_base_smoke.py` already refuses a base core that exports libstdc++ facets, as the 21.3.0 wheel did. Check the add-on wheels too, and re-read a written XDMF outside the manylinux container. **P1**
- **Done when.** Every supported desktop OS/architecture produces a verified native GUI package and CLI archive with validated CycloneDX SBOM and checksums on tag builds, and the wheel job fails on the 21.3.0 wheel. ([Details →](./roadmap_details/03_quality_of_implementation.md#release-artifact-smoke))

---

## 4. Ecosystem reach {#ecosystem-reach}

Full context, code anchors, and probes: [04_ecosystem_reach.md](./roadmap_details/04_ecosystem_reach.md).

### 4.1 Registration and distribution **M**

| Item | Target | Status today |
| --- | --- | --- |
| 4.1.1 | conda-forge | No recipe exists. |
| 4.1.2 | CRAN | Not submittable as it stands: the package needs a C library CRAN's builders do not have. **M** |
| 4.1.3 | Julia General, with a JLL | Not registered; no binary package, so `Pkg.add` would give a package that cannot load its library. **M** |
| 4.1.4 | Blender Extensions Platform | Zips built and attached to every release; only the listing remains. |
| 4.1.5 | ConanCenter, the vcpkg registry | Recipes are CI-validated but in self-hosted shape, not upstream shape. |
| 4.1.6 | A ParaView plugin index | Bundles ship on every release and load in Kitware's binaries; only a listing remains. |
| 4.1.7 | Homebrew, Nix, winget, Scoop | Not started. |
| 4.1.8 | A container image | Not started. |
| 4.1.9 | Octave Packages index, MATLAB File Exchange | Not started. |
| 4.1.10 | MCP registries and hosted directories (Glama, the official MCP Registry, Smithery, Docker) | Not started; [4.18](#hosted-mcp). |
- **4.1.1 conda-forge.** A `staged-recipes` pull request with one recipe, two outputs (`libmeshioplusplus`: the C and C++ libraries and the native CLI; `meshioplusplus`: the Python package).
- **4.1.2 CRAN.** `bindings/r/meshioplusplus/DESCRIPTION` says `SystemRequirements: meshio++ C library (libmeshioplusplus), C99`, and `configure` finds an installed library (`MESHIOPLUSPLUS_CFLAGS`/`LIBS`, `MESHIOPLUSPLUS_HOME`, then `pkg-config`) or exits; `R CMD check --as-cran` passes in CI only because the `r` job builds the C API first (`ci.yml` lines 2640–2663).
- **4.1.3 Julia.** `bindings/julia/MeshioPlusPlus/Project.toml` has `[compat] julia = "1.9"` only, and `src/libmio.jl` loads `ENV["MESHIOPLUSPLUS_LIB"]` or whatever `Libdl.find_library` finds (lines 35–53); [Julia](./julia.md) says "deliberately no JLL".
- **4.1.4 Blender.** `src/blender/blender_manifest.toml.in` (`id meshioplusplus`, `license ["SPDX:MIT"]`, `blender_version_min 4.2.0`), built per platform by `wheels.yml`'s `blender_extension` job with `cp311` wheels.
- **4.1.5 ConanCenter and vcpkg.** Conan: the real recipe is the root `conanfile.py`, which uses `exports_sources` with local paths; `packages/conan/` is the test package.
- **4.1.6 ParaView.** `tools/paraview-meshioplusplus-plugin.py` with the bundles of `src/paraview/build_bundle.py`.
- **4.1.7 Homebrew, Nix.** A formula in a tap first (`loumalouomega/homebrew-meshioplusplus`: the native CLI and the C and C++ libraries, `depends_on "hdf5"`, `"netcdf"`, `"cmake" => :build`), homebrew-core once it has users; a `flake.nix` at the repository root exposing the CLI and the Python package, then nixpkgs.
- **4.1.8 A container image.** `ghcr.io/loumalouomega/meshioplusplus:<version>`: a slim Python base with `pip install "meshioplusplus[all,addons]"` and the native CLI archive, built and pushed by a job in `wheels.yml` after publishing, with build-provenance attestation (`actions/attest-build-provenance`); for CI pipelines and HPC (Apptainer pulls it).
- **4.1.9 Octave and MATLAB.** `pkg install` takes a tarball built by hand ([Octave / MATLAB](./octave.md)).

Full context and probes: [Details →](./roadmap_details/04_ecosystem_reach.md#41-registration-and-distribution).

### 4.3 Interop phase 2: Open3D and DOLFINx **S**

- **State today.** `src/python/meshioplusplus/_interop.py`: `to_open3d` (lines 1662–1668) and `to_dolfinx` (1671–1678) call `_phase_two`, which raises `NotImplementedError`; neither is in `__all__`; `has_open3d` and `has_dolfinx` (1025–1032) return a hard-coded `False`.
- **Steps.**
  - **4.3.1 Open3D.** `to_open3d(mesh, kind="auto")` from `_to_triangles_payload` to `o3d.geometry.TriangleMesh` (or `PointCloud` for a vertex-only mesh, `TetraMesh` through a new `_to_tetra_payload`), using the tensor API (`o3d.t.geometry`, which takes numpy without the `Vector3dVector` copy the stub's message cites) where present; `from_open3d`; colours and normals as point data.
  - **4.3.2 DOLFINx.** `to_dolfinx(mesh, comm=MPI.COMM_SELF)`: one cell type only (refuse a mixed mesh by name), the coordinate element from `basix.ufl.element("Lagrange", cell, degree, shape=(gdim,))`, connectivity permuted from VTK to DOLFINx order with `dolfinx.io.utils.cell_perm_vtk`, `dolfinx.mesh.create_mesh`; cell regions to `meshtags`.
- **Done when.** `test_phase_two_targets_are_not_implemented` (line 481) is deleted because both are. ([Details →](./roadmap_details/04_ecosystem_reach.md#43-interop-phase-2-open3d-and-dolfinx))

### 4.4 A CLI chatbot **S–M**

- **State today.** `TOOL_REGISTRY` (`src/python/meshioplusplus/mcp/_tools.py` line 7665) maps 203 names to `{"fn", "wraps", "gated"}` with no schemas; `call_tool(name, kwargs)` (8517) dispatches and `guard` (8507) turns exceptions into `{"error", "error_type"}`; the sandbox is `_resolve` (325–349) under `_ROOT` (`set_root`, 269); results pass `_sanitize`/`_json_safe` (352–391).
- **Steps.**
  - **4.4.1 Reuse, not reimplementation.** The loop calls `_tools.call_tool` in-process: never a second dispatch, sandbox or sanitizer.
  - **4.4.2 Tool schemas without the MCP SDK.** The provider needs a JSON schema per tool, and the `chat` extra must not require `mcp`.
  - **4.4.3 v1 scope.** A stateless-per-turn loop (history and tool schemas out, tool calls executed, results fed back until a plain-text reply) over files under the working…
  - **4.4.4 Packaging.** A `chat` extra carrying the provider's SDK, kept out of `[all]`; a new `_cli/_chat.py` with `chat_cmd` and one `_Verb("chat", "_chat", "chat_cmd", …)` row in `_cli/_main.py`'s `_VERBS`; `test_one_verb_imports_its_module_alone` (`tests/python/test_cli.py` line 300) guards that nothing else imports it.
  - **4.4.5 Docs.** `doc/chat.md` on the section layout of [MCP](./mcp.md) (installation with the named error, running, the sandbox, what it can call), the sidebar…
- **Done when.** `meshioplusplus chat --root examples "what cell types does bracket.vtu hold?"` answers by calling `info`, with a fake provider in CI and a real one by hand. ([Details →](./roadmap_details/04_ecosystem_reach.md#44-a-cli-chatbot))

### 4.6 The dataset manager shows the stored thumbnail **S**

- **State today.** A manifest entry's `Thumbnail` is a PNG path the Python API writes and reads (`src/python/meshioplusplus/_dataset.py`: key at line 49, `thumbnail_path` 278, `set_thumbnail` 715, `render_thumbnail` 721).
- **Steps.** (1) A `thumbnailUrl(entry)` resolver: the companion's `fileUrl` when connected, else a Blob URL from the workspace file, else none.
- **Done when.** Opening a dataset written by `render_thumbnail` shows its pictures without opening any case. **S** ([Details →](./roadmap_details/04_ecosystem_reach.md#46-the-dataset-manager-shows-the-stored-thumbnail))

### 4.7 Split Python packages: Windows **M**

- **State today.** The provider registry, the add-on wheels and plugin loading work on Linux and macOS ([plan](./python_packages_plan.md)).
- **Steps.**
  - **4.7.1 The permissive libraries on Windows.** `build/build-permissive-libs.sh` refuses MSYS and Cygwin (lines 30–36) and builds with `-fPIC -fvisibility=hidden` and `make`, so the Windows wheel sets `WITH_HDF5=OFF WITH_NETCDF=OFF` (`wheels.yml` lines 166–167) and Python falls back to h5py and netCDF4 (the `__has_hdf5__`-style flags, `bindings/python/_core.cpp` lines 2005–2057).
  - **4.7.2 Plugins on Windows.** A DLL binds its imports at link time against a named import library, so a plugin cannot borrow its host's symbols as an ELF or Mach-O one does (`ENABLE_EXPORTS`, `CMakeLists.txt` line 2254; `cmake/plugins.cmake` stops with a fatal error on `WIN32`, lines 13–15).
- **Done when.** The Windows wheel imports `meshioplusplus` with `__has_hdf5__` true and reads and writes `.h5` and `.nc` through the core (the existing HDF5 and netCDF round-trip tests under… ([Details →](./roadmap_details/04_ecosystem_reach.md#47-split-python-packages-windows))

### 4.8 Provider plugins beside the native CLI release **S–M**

- **State today.** `src/cpp/cli/polyscope_view.cpp` (`view_mesh` line 252, `screenshot_mesh` 263) is linked `PRIVATE` when `MESHIOPLUSPLUS_WITH_POLYSCOPE` is on (`CMakeLists.txt` lines 2264–2275).
- **Steps.**
  - **4.8.1 MMG and Netgen plugins.**
  - **4.8.1.2 Measure the risk.** The executable links `-static-libgcc -static-libstdc++` (`CMakeLists.txt` line 2278) with `ENABLE_EXPORTS`, a plugin needs the host's C++ runtime (`providers.hpp`), and no test loads a plugin into that configuration.
  - **4.8.1.3 Build and ship.** `-DMESHIOPLUSPLUS_BUILD_PLUGINS=ON` with Netgen and MMG prefixes in the Linux and macOS legs of `cli.yml`, in the same container and toolchain; `meshioplusplus_plugin_mmg` and `meshioplusplus_plugin_netgen` (`cmake/plugins.cmake` lines 21–43) into `meshioplusplus-cli-plugins-<version>-<os>.tar.gz` with the add-on wheels' `COPYING.LESSER` and `RELINKING.md` (they ship in the wheels now); MMG built without ELAS, as the wheel.
  - **4.8.2 Polyscope as a viewer plugin.** The executable stays free of OpenGL, GLFW and X11.
- **Done when.** A release's `meshioplusplus-cli-plugins-<version>-<os>.tar.gz` exists for Linux and macOS, `MESHIOPLUSPLUS_PLUGIN_PATH=plugins ./meshioplusplus --version | grep -E 'Netgen yes, MMG yes'`… ([Details →](./roadmap_details/04_ecosystem_reach.md#48-provider-plugins-beside-the-native-cli-release))

### 4.9 An MCP server for programs that embed meshio++ **L, design pass first**

- **State today.** Native pieces that exist: `detail/json_value.hpp` (core-private: `JsonValue`, `parse_json`, `write_json`, non-finite numbers written as `null`), which the single header and WASM can carry, unlike the pipeline's JSON front end and `pipeline_report_json`, which need the optional nlohmann; `src/cpp/cli/json_out.hpp` (`JsonOut`, a streaming writer with no truncation and no non-finite count); the registry; `apply_pipeline_step` and `run_pipeline_steps` (`include/meshioplusplus/operations/pipeline.hpp` lines 191 and 198) over `PipelineStep {mOp, mParams}`, with the step table generated from `tools/pipeline_steps.json` (111 steps with each key's kind and default).
- **Steps.**
  - **4.9.1 Design pass.** Decide and write down in a `doc/mcp_native_plan.md`:
  - **4.9.2 The core server.** An installed header `meshioplusplus/mcp.hpp`: `McpServer` with `HandleMessage(std::string_view json) -> std::string` (JSON-RPC 2.0: `initialize`, `tools/list`, `tools/call`, `ping`), so the host owns its transport; `ServeStdio()` for the common case; `McpOptions` (sandbox root, read-cache budget, tool allow-list, host name and version); `AddTool(name, schema, callback)` for host tools.
  - **4.9.3 Surfaces.** C: an opaque `mio_mcp_server` with `mio_mcp_server_create(const mio_mcp_opts*)`, `_handle(server, json, out, out_len)` in the `snprintf` convention, `_serve_stdio`, `_free`, and `mio_mcp_server_add_tool` taking a callback with a user pointer: the header's first callback typedef, so state its threading and re-entrancy rules there.
  - **4.9.4 Tests and docs.** A parity guard beside `test_every_operation_has_a_tool`: every native tool is a Python tool of the same name and schema, every Python tool is native or a…
- **Done when.** A scripted JSON-RPC session (`initialize`, `tools/list`, `tools/call` of `info` and one pipeline step) against `meshioplusplus mcp` passes in the `mcp` job without Python… ([Details →](./roadmap_details/04_ecosystem_reach.md#49-an-mcp-server-for-programs-that-embed-meshio))

### 4.12 A Jupyter widget **S–M**

- **State today.** `view()` in a notebook embeds a self-contained page per cell: `build_page` (`src/python/meshioplusplus/_viewer_browser.py` line 170) fills three payload slots of `_viewer_assets/viewer.html` (a base64 VTP, stats, the view configuration) and `view_browser` (255) shows it as a `data:` URL iframe (303–310).
- **Steps.** An anywidget `MeshWidget` (`src/python/meshioplusplus/_widget.py`, a `widget` extra): the front end is an ES module built from `src/viewer` by a third Vite target (`build:widget`, beside `build:web` and `build:embed`) exporting `render({model, el})`; traitlets for `color_by`, `time_step`, `clip`, `camera` (Python to JS) and `picked`, `selection` (JS to Python, wired where `__viewerState` is written); the mesh crosses as a binary buffer (the VTP bytes, not base64 in JSON), re-sent only when it changes.
- **Done when.** Picking a cell in JupyterLab sets `widget.picked` in the kernel. **S–M** ([Details →](./roadmap_details/04_ecosystem_reach.md#412-a-jupyter-widget))

### 4.14 A C++20 named module **M, design pass first**

- **State today.** 328 installed headers under `src/cpp/include/meshioplusplus/` with no umbrella header; the only single entry point is the amalgamation (`src/single_include/meshioplusplus/meshioplusplus.hpp`).
- **Steps.** An umbrella header `meshioplusplus/meshioplusplus_all.hpp` (generated; useful on its own); `option(MESHIOPLUSPLUS_BUILD_MODULE)` guarded by `CMAKE_VERSION >= 3.28` and a scanning-capable…
- **Done when.** A translation unit with `import meshioplusplus;` reads a `.vtu`, calls `clean`, writes a `.msh`, and builds on GCC 14, Clang 18 and MSVC 19.38 in a CI leg with… ([Details →](./roadmap_details/04_ecosystem_reach.md#414-a-c20-named-module))

### 4.15 The training-set stores in the core **M, design pass first**

- **State today.** `zarr/_zarr.py` writes the PhysicsNeMo layout with zarr-python 3 only (Zarr v3): root attributes (`physicsnemo_mesh_type`, `__tensordict__`, provenance), arrays `points` and `cells`, groups `point_data`, `cell_data`, `global_data`, chunks of at most 200,000 rows, Zstandard level 3 or none (lines 81–166).
- **Steps.** By [checklist F](#landing-checklists): `formats/pmsh.{hpp,cpp}` and `formats/zarr.{hpp,cpp}` (directory formats: the registry's directory sniffing, as OpenFOAM and Elmer); the Python…
- **Done when.** `meshioplusplus info store.zarr` and `meshioplusplus info store.pmsh` answer in the native CLI, the dataset manager opens a `.pmsh` entry, and a store `write_dataset` wrote reads… ([Details →](./roadmap_details/04_ecosystem_reach.md#415-the-training-set-stores-in-the-core))

### 4.16 Solver adapters beyond DOLFINx **L, design pass first** {#solver-adapters}

- **State today.** Open3D and DOLFINx are 4.3; scikit-fem and xarray have landed ([interop](./interop.md)); deal.II is a [non-goal](#format-reach) (it reads and writes formats meshio++ reads).
- **Steps.**
  - **PETSc DMPlex (`to_petsc_dmplex` / `from_petsc_dmplex`)**: pure payload `_to_dmplex_payload` permuting VTK hexahedron/prism/tet corner ordering into PETSc's…
  - **4.16.1 PETSc DMPlex first.** `to_petsc_dmplex` and `from_petsc_dmplex` in `_interop.py` with the corner-ordering permutation tested as a pure payload function, then the gated…
  - **4.16.2 PyMFEM and Kratos next.** Each with its payload test and a gated test in its own CI job, `_NOT_TOOLS` entries in `tests/python/test_mcp.py`.
  - **4.16.3 preCICE last.** Vertex registration and the ID map, tested against `pyprecice`'s mock participant.
  - **4.16.4 Document.** One section per adapter in [interop](./interop.md).
- **Done when.** Each landed adapter solves a reference 2-D/3-D Poisson or interface-transfer problem on a mesh meshio++ read in a conda/pip CI job, with `_NOT_TOOLS` entries in `test_mcp.py` and… ([Details →](./roadmap_details/04_ecosystem_reach.md#solver-adapters))

### 4.17 A nanobind spike **M, spike** {#nanobind-spike}

- **State today.** pybind11 is the only binding layer: `bindings/python/_core.cpp` (12,353 lines), `bindings/python/np_conversions.hpp` and the five add-on modules under `packages/python/`.
- **Steps.**
  - **4.17.1 Measure the baseline.** Record the five measurements of the paragraph above for the pybind11 build on `ubuntu-24.04`, with `python -X importtime`, `size` on the stripped…
  - **4.17.2 Port one slice.** After 3.17.3 splits `_core.cpp`, port one domain unit to nanobind on a branch and repeat the five measurements, including the capsule lifetime tests of… Build it in linked mode and in split mode, the one that can target `abi3t`.
  - **4.17.3 Decide.** Write the numbers into [spikes](./spikes.md) and either add a *Non-goals* entry or open a phased migration with the `NB_DOMAIN` question answered.
- **Done when.** [Spikes](./spikes.md) has an entry with the five before-and-after numbers and a decision, and the branch is deleted or merged by it. ([Details →](./roadmap_details/04_ecosystem_reach.md#nanobind-spike))

### 4.18 Hosted MCP: registries, a container and a public endpoint **S** {#hosted-mcp}

- **State today.** `pyproject.toml` has `mcp = ["mcp>=1.2,<3"]` and `dashboard` (adds Starlette and uvicorn), neither in `[all]`; `_server.py` is the only module importing the SDK and supports both majors.
- **Steps.**
  - **4.18.1 A container image of the server.** `Dockerfile.mcp`: a slim Python 3.12 base, `pip install "meshioplusplus[mcp,dashboard]"` plus the HDF5 and netCDF Python packages, a non-root user, `WORKDIR /data` with `MESHIOPLUSPLUS_MCP_ROOT=/data`, `ENTRYPOINT ["meshioplusplus-mcp"]` (stdio, which is what registries introspect) and a documented `--http --host 0.0.0.0 --token "$MESHIOPLUSPLUS_MCP_TOKEN"` form with a `HEALTHCHECK` on `/api/health`.
  - **4.18.2 Glama.** [glama.ai/mcp/servers](https://glama.ai/mcp/servers) indexes GitHub repositories, builds the repository's `Dockerfile` and introspects the server.
  - **4.18.3 The official MCP Registry.** `registry.modelcontextprotocol.io` is what Smithery-like aggregators, PulseMCP and clients ingest.
  - **4.18.4 Directories fed by the above or by a form.** One row each, status "not started":
  - **4.18.5 A desktop extension.** A `manifest.json` for an `.mcpb` bundle (stdio, launching through `uv`, with a `user_config` field for the workspace root passed as `--root`), built and attached to each release in `wheels.yml`: Claude Desktop installs it by opening the file, with no JSON editing and no Python on the user's path.
  - **4.18.6 A zero-install launcher.** Confirm `uvx --from "meshioplusplus[mcp]" meshioplusplus-mcp --root .` starts on a machine with only `uv` (CI step in the `mcp` job, `ci.yml` lines 1972–2031), and document it in [MCP](./mcp.md) and in `server.json`.
  - **4.18.7 A hosted, public endpoint.** The design pass writes `doc/mcp_hosting_plan.md` and decides:
- **Done when.** All sub-items verified; see [Details →](./roadmap_details/04_ecosystem_reach.md#hosted-mcp). ([Details →](./roadmap_details/04_ecosystem_reach.md#hosted-mcp))

### 4.19 A C-ABI plugin contract for providers **M–L, design pass first** {#c-abi-plugins}

- **State today.** `src/cpp/include/meshioplusplus/providers.hpp` (lines 65–310) defines **eight** provider structs with C++ STL members: `CadKernelProvider` (line 65), `TetMesherProvider` (line 104), `QuadRemesherProvider` (line 146), `RemesherProvider` (line 154), `GraphPartitionerProvider` (line 220, METIS/Scotch), `BooleanProvider` (line 253, Manifold), `CrsProvider` (line 278, PROJ), and `OpenVdbProvider` (line 294).
- **Steps.**
  - **4.19.1 Header and host loader.** Land `bindings/c/include/meshioplusplus/plugin_api.h` (`static_assert` layout tests in `test_abi_layout.cpp`), extend `providers.cpp` to probe `mio_plugin_init_v1` first, and translate `mio_status` + `err_buf` into `Unsupported` / `ReadError` / `std::runtime_error` on the host side.
  - **4.19.2 Reference C99 plugin and cross-runtime test.** Add `tests/cpp/plugin/fake_c_plugin.c` compiled as pure C99 with an incompatible C++/CRT configuration (`/MT` host + `/MD` plugin on Windows; `-static-libstdc++` host + `-fvisibility=hidden` C plugin on Linux) and assert clean registration, execution, and structured error propagation.
  - **4.19.3 Migrate CLI plugin archives (4.8.1, 4.8.2)** onto `mio_plugin_init_v1` so release plugins survive minor/major C++ ABI bumps and static-runtime CLIs on Linux, macOS, and Windows. **M**
- **Done when.** A pure-C99 plugin and a Rust `cdylib` plugin compiled independently load into the statically linked Linux and Windows CLI executables and return structured errors without crossing C++… ([Details →](./roadmap_details/04_ecosystem_reach.md#c-abi-plugins))

### 4.20 Zero-copy Apache Arrow C Data Interface in the core **S–M** {#arrow-c-data}

- **State today.** `to_arrow` and `from_arrow` exist in Python only (`src/python/meshioplusplus/_interop.py` lines 1302–1450) and require `pyarrow`.
- **Steps.**
  - **4.20.1 `NDArray` and ragged CSR ↔ Arrow C Data Interface.** Installed header `include/meshioplusplus/arrow_c_data.hpp` (embedding the standard ABI-stable `struct ArrowSchema` and `struct ArrowArray` guarded by `#ifndef ARROW_C_DATA_INTERFACE`†): `export_ndarray_to_arrow(const NDArray&, ArrowSchema*, ArrowArray*)` maps 1-D scalars to primitive formats (`"g"` Float64, `"f"` Float32, `"l"` Int64, `"i"` Int32, `"C"` UInt8) and 2-D `(N, K)` vectors/connectivity to fixed-size list `"+w:K"` with one child `ArrowArray` pointing at the **exact** `NDArray::Data()` address, holding a heap-allocated `std::shared_ptr<void>` copy in `private_data` freed by `ArrowArray::release`; `export_ragged_block_to_arrow` exports 64-bit CSR `offsets` + `nodes` as large-list `"+L"` (`int64` offsets, zero copy); `import_ndarray_from_arrow` wraps an incoming `ArrowArray` buffer inside `NDArray`'s custom deleter calling the producer's `release`.
  - **4.20.2 C API and flat bindings.** `mio_mesh_export_points_arrow`, `mio_mesh_export_cells_arrow`, `mio_mesh_export_data_arrow`, and `mio_mesh_import_data_arrow` in `bindings/c/include/meshioplusplus/meshioplusplus.h` and `c_api.cpp`; expose Python's PyCapsule `__arrow_c_array__` protocol on thin array wrappers so `pyarrow.array(x)`, `polars.from_arrow(x)`, and `duckdb` ingest without importing `pyarrow`, and add zero-copy tests in Rust (`arrow-array` FFI), R (`nanoarrow`†), Julia (`Arrow.jl`†), and Python.
- **Done when.** Exporting a 10⁶-point coordinate and field array from C++ / C / Python / Rust into PyArrow or DuckDB copies zero payload bytes (verified by base-pointer equality) and passes ASan/LSan with… ([Details →](./roadmap_details/04_ecosystem_reach.md#arrow-c-data))

### 4.21 Native multi-scale graph-hierarchy builder (`multiscale_graph`) for physics-ML neural operators **M** {#multiscale-ml-graph}

- **State today.** `src/python/meshioplusplus/_ml.py` builds single-level PyTorch Geometric `Data` objects (`to_pyg`, calling `operations/neighbors.hpp` for k-NN / radius / mesh-edge CSR graphs), `operations/decimate.hpp` and `operations/agglomerate.hpp` coarsen surface and volume meshes, and `operations/transfer_operator.hpp` builds two-level sparse CSR prolongation/restriction matrices (`TransferOperatorResult`).
- **Steps.**
  - **4.21.1 Core `multiscale_graph` operation (`include/meshioplusplus/operations/multiscale_graph.hpp`).** `MultiscaleGraphOptions` (`mNumLevels = 3`, `mCoarsenMethod = BiStrideBfs|GeometricDecimate|Agglomerate`, `mCoarsenRatio = 0.25`, `mIncludeWorldEdges = false`, `mWorldRadius = 0.0`, `mComputeEdgeFeatures = true`).
  - **4.21.2 Zero-copy PyG / PhysicsNeMo / Arrow / DLPack handoff.** Expose `to_multiscale_pyg(mesh, levels=3, ...)` in `_ml.py` (wrapping the native `NDArray` buffers via DLPack / `torch.from_dlpack` with zero copies on…
- **Done when.** Building a 4-level hierarchy on a 250k-node mixed aerodynamic surface+volume mesh completes in < 80 ms in C++ (`BiStrideBfs`, > 25× faster than Python NetworkX/SciPy preprocessing)… ([Details →](./roadmap_details/04_ecosystem_reach.md#multiscale-ml-graph))

### 4.22 Out-of-core hierarchical LOD and OGC 3D Tiles (`3DTILES_content_gltf`) streaming in the browser viewer **M–L, design pass first** {#viewer-3d-tiles}

- **State today.** `formats/gltf.cpp` writes `.glb` with embedded fields/textures (`2.4.8`) and reads `EXT_meshopt_compression` / `EXT_structural_metadata` (`2.3.9.8`); `operations/octree.hpp` partitions…
- **Steps.**
  - **4.22.1 Design pass.** Write `doc/viewer_3d_tiles_plan.md` (it does not exist yet) taking the decisions above; the code favours octree leaves of at most 65,536 triangles…
  - **4.22.2 The `tile` operation.** `operations/tile.hpp` by [checklist O](#landing-checklists), writing `tileset.json` and one `.glb` per tile.
  - **4.22.3 The viewer loader.** A traversal in `src/viewer/` that fetches tiles by screen-space error and keeps the resident set under a budget, with a Playwright test in `tests/viewer/`.
  - **4.22.4 Validate.** Run `3d-tiles-validator` on the output of a 10⁶-triangle surface in CI.
- **Done when.** `meshioplusplus tile` converts a 2 × 10⁷-triangle surface into a 3D Tiles 1.1 directory that passes `3d-tiles-validator`† and renders first-frame overview in `src/viewer/` in < 400 ms while… ([Details →](./roadmap_details/04_ecosystem_reach.md#viewer-3d-tiles))

### 4.24 A round-trip matrix for PyVista and upstream meshio **S–M** {#interop-roundtrip-matrix}

- **State today.** `_interop.py` has `to_pyvista`/`from_pyvista`, `to_trimesh`/`from_trimesh` and the table bridges; `grep -n "import meshio" tests/python/*.py` finds no use of upstream meshio.
- **Steps.**
  - **4.24.1 A PyVista sweep.** For every cell type PyVista can hold, build a one-cell mesh with point and cell data, round-trip it through `to_pyvista` and `from_pyvista` and compare…
  - **4.24.3 The badge.** Generate the supported-types table of 4.24.1 into [interop](./interop.md) and let the README link it; nothing in the README is typed by hand.
- **Done when.** `pytest tests/python/test_interop.py -k roundtrip` runs the sweep and the gated `meshio` test passes in the `interop` CI job. ([Details →](./roadmap_details/04_ecosystem_reach.md#interop-roundtrip-matrix))

### 4.25 IDE JSON Schema integration for pipeline files **S** {#ide-pipeline-schema}

- **State today.** `doc/public/pipeline.schema.json` (draft 2020-12) is generated from `tools/pipeline_steps.json` and validated in CI, but editors do not auto-discover it for `*.pipeline.json` files without manual `$schema` wiring.
- **Steps.**
  - **4.25.1 SchemaStore submission.** Register `https://meshioplusplus.org/pipeline.schema.json` in SchemaStore for `*.meshioplusplus.json` and `*.pipeline.json` globs so VS Code, JetBrains, and Neovim provide automatic completion and validation.
- **Done when.** Opening a `*.pipeline.json` file in VS Code shows inline step/key completions and flags unknown keys using the published schema. ([Details →](./roadmap_details/04_ecosystem_reach.md#ide-pipeline-schema))

---

## 5. Performance {#performance}

Full context, code anchors, and probes: [05_performance.md](./roadmap_details/05_performance.md).

### 5.2 The wheels' parallel runtimes **S**

- **State today.** `.github/workflows/wheels.yml` builds the `THREADS` backend into the Linux wheels (lines 143–147, [installation](./installation.md)); the macOS wheel installs Homebrew's libomp in `CIBW_BEFORE_ALL_MACOS` and keeps cibuildwheel's default `delocate`.
- **Steps.**
  - **5.2.1 The measurement.** One manylinux wheel from a `wheels.yml` dispatch against the last SEQ wheel (v18): `python benchmark/bench.py --sizes L --formats vtu,xdmf` and…
  - **5.2.2 macOS.** The base wheel installs Homebrew's libomp (`CIBW_BEFORE_ALL_MACOS`, line 112), sets no backend (so `AUTO` picks OpenMP) and no repair command, leaving cibuildwheel's default `delocate`.
- **Done when.** [Benchmarks](./benchmarks.md#a-threads-backend-for-the-linux-wheels) has a table of the v19 manylinux wheel against v18 at 1, 4 and 8 threads for `bench.py --sizes L --formats vtu,xdmf` and… ([Details →](./roadmap_details/05_performance.md#52-the-wheels-parallel-runtimes))

### 5.8 HDF5 **S–M**

- **State today.** `src/cpp/src/detail/library_lock.hpp`: `LibraryLock` (RAII over a recursive mutex) and `LibraryUnlock`, which gives the lock up for a scope and retakes it; used by the parallel deflate (`detail/hdf5_util.cpp` lines 231 and 321) and the VTKHDF reader's assembly (`formats/vtkhdf.cpp` lines 1100, 1120, 1654).
- **Steps.**
  - **5.8.2 The library lock around library calls only.**
- **Done when.** Either a profile is recorded showing nothing to gain, and the item closes into the non-goals, or four concurrent uncompressed writes scale. **S–M** ([Details →](./roadmap_details/05_performance.md#58-hdf5))

### 5.13 Browser memory: a 64-bit build **M, verify first**

- **State today.** Lengths cross embind as `std::size_t` (`arr["length"].as<std::size_t>()`, `js_bindings.cpp`) and `-sWASM_BIGINT` is set.
- **Steps.**
  - **5.13.2 Memory64.** Verified in part (November 2026, emsdk 6.0.3: `-sMEMORY64=1` on the core, with no HDF5, netCDF or zlib).
  - **5.13.3 Measure the caching decision again** on the 4 GB heap: the [non-goal](#non-goals-and-decisions-taken) on caching between the viewer's applies cites the shared 32-bit heap, which is now twice…
- **Done when.** `node tests/wasm/memory.mjs` against a `--target=wasm64` build on Node 24 passes at the sizes the 32-bit 4 GB build passes, `src/wasm/index.d.ts` is unchanged, the 64-bit slowdown is… ([Details →](./roadmap_details/05_performance.md#513-browser-memory-a-64-bit-build))

### 5.16 Streaming writers for one large mesh **L, design pass first** {#streaming-writers}

- **State today.** `write` takes a whole `Mesh`. Since roadmap 6.1.1 closed ([spikes](./spikes.md#what-landed)), `vtu` binary/appended streams 8 MiB chunks from an in-memory `Mesh` (+178 MB extra RSS on the 10.37M-tet XL cube), and `vtkhdf`/`xdmf` write chunked HDF5 datasets under `detail::LibraryLock`.
- **Steps.**
  - *Format capability tiers*: (a) **True single-pass HDF5 append** (`vtkhdf`, `xdmf` with HDF5 heavy data): `H5Dcreate2` with unlimited/known `maxdims` and 1 MiB…
  - **5.16.1 Core `BlockWriter` for `vtkhdf` and raw-appended `vtu`.** Implement hyperslab HDF5 chunk streaming (releasing `LibraryLock` during parallel chunk deflate via `LibraryUnlock`) and deterministic offset-precomputed raw-appended VTU; verify that feeding an in-memory `Mesh` in 64K-row slices writes **byte-identical** files to `write_vtkhdf` and `write_vtu(..., appended=True, codec=None)`.
  - **5.16.2 Compressed-appended `vtu`, `xdmf`, and `exodus`, plus C/Python/Rust surfaces.** Add `seekp`-patched XML offset slots for compressed appended VTU, `H5Sselect_hyperslab` heavy-data streaming for XDMF, and `nc_put_vara` slab streaming for Exodus; expose Python context manager `with meshioplusplus.open_block_writer(...) as w:` and C API entry points.
- **Done when.** Streaming a synthetic 10⁸-tetrahedron grid in 10⁶-cell chunks peaks at ≤ 2 × one chunk's byte footprint (under 250 MB resident RSS, verified via `/proc/self/status` `VmHWM` in a standalone… ([Details →](./roadmap_details/05_performance.md#streaming-writers))

### 5.30 Flat point KD-tree and hoisted block views in `interpolate` (`interpolate_cells` XL 268 s) **S** {#perf-interpolate}

- **State today.** The nearest searches (point data with `method="nearest"`, extrapolation, and the `cell_data` centroids) use `detail/point_kdtree.hpp` (`PointKdTree`, exact tie-break to the lowest id), and the `cell_data` gather resolves source blocks once and finds the block by binary search.
- **Steps.**
  - **5.30.3 Measure.** Record tier L and XL timings and peak RSS of `interpolate` and `interpolate_cells` against `before.csv`.
- **Done when.** `interpolate_cells` at tier L/XL speeds up by `> 5×` (XL under 30 s, `interpolate` XL extra RSS cut by `> 1.5 GB`), and all `bench_ops --hash` digests match `before.csv` bit-for-bit across… ([Details →](./roadmap_details/05_performance.md#perf-interpolate))

### 5.32 XL peak-memory and scratch reduction in `feature_edges`, `agglomerate`, and `region_adjacency` **M** {#perf-xl-peak-rss}

- **State today.** `feature_edges.cpp`: `fe_rings` now moves `SelectionSkin::mFaceStart`/`mFaceNodes` directly into `rStart`/`rNodes` with in-place reversal when valid, and `ring_unit_normal` borrows `rMesh.Points().As<double>()` when `Float64` `(N, 3)` instead of allocating `surface_xyz` (tier-S `feature_edges` instructions 24.89 M -> 24.62 M, allocs 69 -> 66, digests unchanged).
- **Steps.**
  - **5.32.1 Chunked/radix skin extraction and XL measurement for `feature_edges`.** Replace the full-mesh face sort in `detail/face_skin.cpp` (`build_selection_skin`) with chunked/radix extraction and record tier-L/XL peak RSS.
  - **5.32.2 Remaining `agglomerate` allocations and `region_adjacency` XL RSS profile.** Profile the remaining `64,009` tier-S allocations in `agglomerate` (`valgrind --tool=dhat`) and profile `region_adjacency` (`operations/interfaces.cpp`)…
- **Done when.** Extra RSS above setup at tier L and XL drops by `> 45%` across `feature_edges`, `agglomerate`, and `region_adjacency` (bringing all three under 8.8 GB at XL) with identical… ([Details →](./roadmap_details/05_performance.md#perf-xl-peak-rss))

### 5.35 Parallel sweeps in `optimize_volume` and `adapt_volume`: the remaining serial passes **M–L** {#perf-parallel-tet-sweeps}

- **State today.** Worst-cell smoothing (`detail/tet_flips.cpp`, `tet_flip_smooth_worst`) runs as a wavefront; 2-3 and edge-removal passes judge candidates in `parallel_for` and commit serially; `tet_flip_pass_multi_face` now also evaluates disc candidates speculatively in `parallel_for` (recording consulted tets and reusing verdicts when all consulted tets remain alive, verified bit-identical across SEQ and OpenMP at 1 and 4 threads at tier S).
- **Steps.**
  - **5.35.4 Profile the 4-thread run.** Record where `optimize_volume` and `adapt_volume` spend their serial time at tier L (stage timers in `adapt_volume.cpp`, `perf` for `optimize_volume`) before choosing between the ODT rollback, `adapt_volume`'s queues, or the sorts.
  - **5.35.5 Measure on 8 threads.** Repeat the timings with `OPENMP` and `THREADS` on the same 8-core machine.
- **Done when.** On 8 threads (`OPENMP` and `THREADS`), `optimize_volume` and `adapt_volume` achieve `>= 3.5×` wall-clock speedup over one thread at tiers M and L, `SEQ` is no slower than today, and digests… ([Details →](./roadmap_details/05_performance.md#perf-parallel-tet-sweeps))

### 5.38 Chunked parallel number parsing for the remaining large ASCII readers **S–M, measure first** {#perf-ascii-chunked}

- **State today.** `grep -ln chunked_parse src/cpp/src/formats/*.cpp src/cpp/src/detail/*.cpp` lists the five above and `vtk_xml.cpp`; `read_row(op, format, ext, mesh)` in `src/cpp/benchmark/bench_ops.cpp` times a reader per format.
- **Steps.**
  - **5.38.1 Measure `obj`, `tecplot` and `ensight`.** Record the tier-L read time and the share spent in number parsing (`perf record` or `tools/bench_instructions.py`) for `obj.cpp`, `tecplot.cpp` and…
  - **5.38.2 Adopt where it pays.** Call `parse_tokens` first in each reader whose number runs are long (OBJ's `v` lines are not a contiguous run of blank-separated numbers, so its gain may…
  - **5.38.3 Check.** `tools/bench_ops.sh … --hash` digests unchanged across backends and thread counts, and the reader fuzz regressions replayed.
- **Done when.** Each adopting reader reads a tier-L file at least 1.5 times faster on 4 threads with equal digests, and each reader that was measured and not changed is listed here with its number. ([Details →](./roadmap_details/05_performance.md#perf-ascii-chunked))

### 5.39 Remaining allocation hotspots after the December 2026 pass (octrees, `mesh_cad_surface_*`) **S–M** {#perf-alloc-tail}

- **State today.** `orient_rings` sorts with a tie-break instead of a buffered `std::stable_sort` and `clean` keeps per-thread polyhedron scratch (`clean_ragged` 166,090 -> 202; `simplexify_ragged`, `quality_ragged`, `feature_edges_ragged`, `poly_to_tet`, `subdivide_ragged`, `thicken` fall with it).
- **Steps.**
  - **5.39.1 Remaining `mesh_cad_surface_*` allocations (2,189 to 100,939).** Profile trimmed, quads and untangle separately (2,189, 100,939 and 97,028 allocations).
  - **5.39.2 Remaining octree allocations (`octree_mesh_tet` 227,260, `tetrahedralize_octree` 323,777, `octree_mesh_hex_graded` 193,206, `octree_mesh_hex` 101,494, `octree_mesh_castellated` 27,123).** The December 2026 audit moved the named sites into their own items: the optimizer's incidence and buffers to 5.46, the stuffing pieces and lattice to 5.48, manifold repair, the dual construction and the projector to 5.50.
  - **5.39.4 Multi-core and tier-L/XL verification.** Tier-S digest sweeps ran SEQ and OpenMP at 1 and 4 threads (206/206 bit-identical); `benchmark/instructions_S.csv` and `benchmark/allocs_S.csv` were re-recorded on Ubuntu 24.04 (`g++ 13.3.0`, `valgrind 3.22.0`).
- **Done when.** Each site above is either reduced with identical digests and no gate row slower than 1%, or recorded here with the reason it was left. ([Details →](./roadmap_details/05_performance.md#perf-alloc-tail))

### 5.43 Isolate boundary-layer cost and bound distance-query scratch **S–M** {#perf-sdf-and-bl}

- **State today.** The tier-S rows in `benchmark/{allocs,instructions}_S.csv` include setup.
- **Steps.**
  - **5.43.2 Separate meshing from extrusion.** The `boundary_layer` row costs 25,565 allocations and 1,081,561,461 instructions.
  - **5.43.3 Stream `sample_distance` inputs.** In `operations/sdf.cpp` this path still materializes both `queries(n)` and `hits(n)`.
- **Done when.** Record peak live bytes separately from RSS, compare tier S and M, and match the original hashes across SEQ, OPENMP, TBB and THREADS. Keep both changes core-private. ([Details →](./roadmap_details/05_performance.md#perf-sdf-and-bl))

### 5.45 Separate streamline tracing from frame rendering **M** {#perf-streamline-render}

- **State today.** The tier-S `render_streamlines_320x192` row records 727,040,563 instructions, 9,520 allocations and 12,003,828 peak live bytes.
- **Steps.**
  - **5.45.1 Measure the stages.** Keep the same `with_flow` mesh and camera in `src/cpp/benchmark/bench_ops.cpp`.
  - **5.45.2 Optimise the measured cost.** If tracing dominates, try caching tetrahedron edge vectors and determinants in `detail/streamlines.cpp`.
  - **5.45.3 Check the complete frame.** `frame_of` hashes pixels and cell IDs only.
- **Done when.** Cut tier-S instructions by 15% or allocations by half without increasing peak live bytes by more than 5%. ([Details →](./roadmap_details/05_performance.md#perf-streamline-render))

### 5.46 The octree tetrahedral optimizer: flip passes without `optimize_volume`, persistent buffers **S–M** {#perf-octree-optimizer}

- **State today.** `octree_mesh_optimize` (`operations/octree_mesh_optimize.cpp` lines 296–323) runs once per fit round (5 by default).
- **Steps.**
  - **5.46.1 Profile.** Record DHAT and Callgrind call stacks for `octree_mesh_tet` and `tetrahedralize_octree`, and split the cost by fit round into smoothing, sliders, floor…
  - **5.46.2 Call the flip passes directly.** With `mRelocate=false` the pin mask is never read, so call `tet_flip_pass_23` and `tet_flip_pass_32` (`detail/tet_flips.hpp`) on the optimizer's own coordinates and tets.
  - **5.46.3 Persistent buffers.** One coordinate buffer for all rounds; a `detail/vertex_cell_csr.hpp` incidence rebuilt only when a flip is accepted; an overload of `smooth_odt_pass` that…
- **Done when.** The `octree_mesh_tet` and `tetrahedralize_octree` digests and goldens are unchanged on SEQ, OPENMP and THREADS at 1, 4 and 8 threads, and instructions fall by at least 15% and allocations… ([Details →](./roadmap_details/05_performance.md#perf-octree-optimizer))

### 5.47 Octree prepare and flood: tree build, balance and surface marking **M** {#perf-octree-prepare}

- **State today.** **Refresh.** `octree_adaptive_refresh` (`detail/octree_size_field.cpp` lines 447–468) runs twice in `octm_prepare` and once per castellated iteration.
- **Steps.**
  - **5.47.1 Reuse unchanged leaves.** When a new leaf's key and level equal its origin's, move the old candidate list instead of retesting it: it is the same `octree_prim_hits` call on the…
  - **5.47.2 Mark each blocked leaf once per triangle.** Descend aligned cubes from the roots, test each leaf with the same `tri_box_overlap` call, and set flags with an idempotent atomic OR.
  - **5.47.3 Parallel loops that do not change the result.** Balance by parallel mark-then-compact per level; dilate by count, prefix-sum and fill (the requests are sorted afterwards anyway); rebalance only the leaves just split in `pair`; allocate children only for leaves that split; `thread_local` neighbour buffers; `parallel_for` over the per-triangle setup loops.
- **Done when.** The `octree` row and the prepare stage of the `octree_mesh_*` rows fall in instructions and allocations with identical digests, and the flood time of the uniform cases in… ([Details →](./roadmap_details/05_performance.md#perf-octree-prepare))

### 5.48 BCC lattice and isosurface stuffing: allocations, peak memory and bounded skin queries **M** {#perf-octree-stuffing}

- **State today.** **Pieces.** `isosurface_stuff` (`detail/isosurface_stuffing.cpp` lines 239–259) builds heap `near` and `far` vectors for every tet it splits; its output assembly (lines 261–293) copies…
- **Steps.**
  - **5.48.1 Fixed piece buffers.** Each side of a cut yields at most three tets: a fixed array and a count per side (or count, prefix-sum and fill flat arrays), then reserve, move and fill…
  - **5.48.2 Lattice peak memory.** Sort and deduplicate the keys per chunk, keeping the lowest type per key as the pair sort does today, then k-way merge; free each chunk's tets once its…
  - **5.48.3 Bounded queries.** A core-private `query_closest_points_within` with a per-point squared limit, and a scalar single-point query beside it.
- **Done when.** Digests unchanged, tier-S peak live bytes of `tetrahedralize_octree` down by at least 30%, the stuffing stage's allocations halved, and tier-L peak RSS recorded before and after. ([Details →](./roadmap_details/05_performance.md#perf-octree-stuffing))

### 5.49 Octree tetrahedral repair passes: volume fix, chain gaps, feature snap and Hausdorff **M** {#perf-octree-repair}

- **State today.** **Volume fix.** In `octree_mesh_fix_volumes` (`octree_mesh_tetra.cpp`), `any_tet` (lines 656–665) is a serial full scan run up to 17 times; `faces_of` (lines 822–831) is a `std::map` from a…
- **Steps.**
  - **5.49.1 Volume fix.** A parallel any-of (a max-reduction over a flag), a sorted vector of (key, tet) in place of `faces_of`, and fixed arrays for edges and shells (at most 12…
  - **5.49.2 Chain gaps.** Update `triangles` and `incident` locally around each filled pocket, assigning ids in the same sorted-face order.
  - **5.49.3 Feature snap.** Allocate the arrays once and reset only the touched entries; memoize the distance to each chain; find corner candidates through a spatial grid, then sort…
  - **5.49.4 Hausdorff.** Reuse the skin query for the output-to-skin direction. It must reproduce `hausdorff_distance`'s sampling (`mFaceSamples = 2`) exactly; the goldens decide.
- **Done when.** The new rows are at least twice as fast with identical digests, and the cube rows do not get slower. ([Details →](./roadmap_details/05_performance.md#perf-octree-repair))

### 5.50 Octree hexahedral outputs: manifold repair, dual construction and the projector **M** {#perf-octree-hex}

- **State today.** **Manifold repair.** `hexfit_star_repair` (`detail/hex_fit.cpp` lines 148–264), run through `hex_make_manifold` in `octmh_graded` and twice per material level in `octmh_nest`, re-examines…
- **Steps.**
  - **5.50.1 Manifold repair.** Skip stars whose hexes are all kept or all removed; re-check only nodes whose star changed since they were last checked, in ascending order within a pass…
  - **5.50.2 Dual construction.** Face ids are internal: key faces on a fixed four-integer key in a flat hash table and keep poly insertion order; CSR adjacency tables; centroids and…
  - **5.50.3 Projector.** The scalar queries of 5.48.3, with the projector a template parameter of `hex_untangle`.
  - **5.50.4 Fallback.** Run the two fits concurrently; they only read the shared setup.
- **Done when.** Allocations of `octree_mesh_hex` and `octree_mesh_hex_graded` fall by at least two thirds and instructions by 20%, with identical digests and goldens. ([Details →](./roadmap_details/05_performance.md#perf-octree-hex))

### 5.51 `adapt_volume`: the envelope test and rejected collapses **M** {#perf-adapt-envelope}

- **State today.** **Envelope.** `InEnvelope` (`adapt_volume.cpp` lines 1458–1495) reads only `mFound` (lines 1491–1493) but runs a full nearest search with `sqrt` and `sd_feature_normal` through `query_surface_projections_filtered` (`surface_distance.cpp` lines 767–795) for every sample before checking any.
- **Steps.**
  - **5.51.1 An existence query.** A core-private `any_triangle_within_filtered` that stops at the first accepted triangle within the limit, with the kernel and box bound of…
  - **5.51.2 Deduplicate samples.** Sort and deduplicate the envelope samples by (point bits, patch) before querying.
  - **5.51.3 Cheaper guards.** A `QualityUnchecked`; checks ordered inversion, length, quality (the same reject order, so the same counters); a per-tet quality cache (NaN for unknown)…
  - **5.51.4 Per-vertex boundary rows.** Keep each vertex's boundary faces in a sorted row, as `decimate_volume`'s `vboundary` does, updated in `Build`, `CommitSplit` and `CommitBoundaryCollapse`.
  - **5.51.5 Remember rejected collapses.** Compute the link verdict once per edge; keep a per-vertex stamp bumped by any topology or position change in its star (including the ring vertices `CommitCollapse` does not bump today); cache `(A, B, direction) → (reason, stamp)` and replay `CountReject` so the report's counters are unchanged.
- **Done when.** `adapt_volume` instructions fall by at least 30% at tier S with identical digests and report counters on SEQ, OPENMP and THREADS at 1, 4 and 8 threads, and a new profile shows 5.51.1 and… ([Details →](./roadmap_details/05_performance.md#perf-adapt-envelope))

### 5.52 `adapt_volume`: allocations and the interior-smoothing rollback **S–M** {#perf-adapt-alloc}

- **State today.** **Boundary allocations.** `BoundarySmoothPass` allocates `nb` (line 1657), `s` (1683), `around` (1699), `FaceGeometry` (1704) and the `ReverseCovered` result (1418) per surface vertex per…
- **Steps.**
  - **5.52.1 Scratch buffers.** Member scratch buffers, `_into` variants of `FaceGeometry`, `ProjectToPatch` and the queries, and moves in the commits.
  - **5.52.2 Keep row capacity.** Clear each row instead of reassigning in `BuildVertexTets`.
  - **5.52.3 Parallel judging for the rollback.** In the first sweep compute every candidate tet's sign in `parallel_for`; the serial pass re-evaluates only tets touching a vertex reverted earlier in that…
  - **5.52.4 Small fixes.** A live-tet counter; order-preserving tombstone compaction above a dead fraction; `e += 1.0 / q` in `StarAmips`; one `Measure` call.
- **Done when.** `adapt_volume` allocations fall by at least 60% at tier S with identical digests, and peak live bytes do not rise. ([Details →](./roadmap_details/05_performance.md#perf-adapt-alloc))

### 5.53 The shared flip kernels: quality cache, merged tables and 32-bit corners **M** {#perf-tet-flip-kernels}

- **State today.** **Quality recomputed.** `tet_flip_pass_23` (`tet_flips.hpp` line 204), `tet_flip_pass_edge_removal` (`tet_flips.cpp` lines 472–473), `tet_flip_pass_multi_face` (lines 601–602)…
- **Steps.**
  - **5.53.1 A quality cache.** A per-tet quality array (NaN for unknown) passed through the passes, compacted with `rTets`, and invalidated for the tets of moved vertices after ODT and…
  - **5.53.2 Merge instead of re-sort.** Surviving records keep their order under a monotone renumbering: sort only the new tets' records and `std::merge`; new tets come last, so ties still break by ascending tet.
  - **5.53.3 Small fixes.** The first round's star minima of `tet_flip_guarded_odt` in parallel; one vertex-to-tet table per sweep; the edge-removal triangulation stored from the…
  - **5.53.4 32-bit corners.** `uint32` corners in the stores and records, halving tet storage and sort traffic; `optimize_volume` takes the same cap.
- **Done when.** `optimize_volume` instructions fall by at least 15% at tier S, and tier-L peak RSS by at least 25% after 5.53.4, with identical digests across backends and thread counts. ([Details →](./roadmap_details/05_performance.md#perf-tet-flip-kernels))

### 5.55 Volume stop rules and vertex order: decisions that change output **S, design pass first** {#perf-volume-decisions}

- **State today.** The stop rule of `optimize_volume` (`optimize_volume.cpp` line 283) needs `moved == 0`, and guarded ODT nearly always moves something, so a run takes all 10 sweeps of `mMaxIterations`.
- **Steps.** Measure each first and record the decision in [benchmarks](./benchmarks.md):
- **Done when.** Each idea is either adopted, with re-recorded goldens, `CHANGELOG.md` lines and its quality distribution compared with today's, or recorded in the… ([Details →](./roadmap_details/05_performance.md#perf-volume-decisions))

---

## 7. SonarCloud findings {#sonarcloud-findings}

Full context, code anchors, and probes: [07_sonarcloud.md](./roadmap_details/07_sonarcloud.md).

- **7.1 Confirm the 45 fixes on the next `master` SonarCloud scan.** Query `https://sonarcloud.io/api/issues/search?componentKeys=loumalouomega_meshioplusplus&resolved=false&ps=500` and `api/qualitygates/project_status?projectKey=loumalouomega_meshioplusplus` after the next `master` scan and verify that `new_reliability_rating` and `new_security_rating` read A and 0 unrecorded issues remain (unblocking 7.4). **S**
- **7.2 Keep the coverage condition measured.** `sonarcloud.yml` now fails (rather than warning) when no `coverage-reports` artifact is found on a `master` push; confirm on the next `master` run. **S**
- **7.3 The viewer's built page is stale.** `src/viewer/src/features/shell.ts` line 39 sets the splitter's `aria-valuenow` when it moves, but the committed `src/python/meshioplusplus/_viewer_assets/viewer.html` holds the attribute once, the static one: its minified `setWidth` predates the change. Rebuilding needs the WebAssembly package (`npm run build:embed` in `src/viewer`, then copy `dist-embed/index.html` over the asset, `src/viewer/README.md` lines 44–108). CI's only check is a size drift of at most 10% (`ci.yml` lines 2171–2190), which cannot see this: add to the `viewer-web` job, which builds the package anyway, a step that runs `build:embed` and fails when the result differs from the committed asset (or commits it from a scheduled job), so the embedded page cannot fall behind again. 4.6 and 4.12 need the rebuild too. **S**
- **7.4 Make the gates required.** *Verify first* in the repository settings (not readable from the tree): the quality gate of `sonarcloud.yml` and the `tools/dup_report.py` ratchet are advisory until named as required status checks on `master`; 3.5 and 3.10 already say "required" for their own gates. List the gates that are required today in [static analysis](./static_analysis.md) and make the Sonar gate and the duplication ratchet required once 7.1 confirms the two failing ratings are green (the other conditions already pass). **S**

---

## 12. Provenance, remote data and dataset interop {#provenance-remote}

Full context, code anchors, and probes: [12_provenance_remote.md](./roadmap_details/12_provenance_remote.md).

### 12.4 A resource-limit audit of every reader **M** {#resource-limits}

  - **12.4.1 Shared guard primitives (`detail/parse_guard.hpp` & `_common.py`).** Add `guard_single_alloc_bytes(bytes, limit = 2 GiB)` (overridable via environment `MESHIOPLUSPLUS_MAX_READ_ALLOC_MB` for HPC runs without changing `ReadOptions` ABI layout)…
  - **12.4.2 XML and HDF5 external-reference lockdown.** Audit every `pugi::xml_document::load_*` call to confirm `pugi::parse_minimal` / `parse_default` never expands external DTD entities or deep recursive entity chains, and…
  - **12.4.3 Per-reader matrix and regression corpus.** Publish a complete 84-row audit table in [fuzzing](./fuzzing.md) (…

Full context and probes: [Details →](./roadmap_details/12_provenance_remote.md#resource-limits).

### 12.5 A checksummed read cache for remote URLs **S–M** {#remote-read-cache}

  - **12.5.1 A cache layer.** `read(url, cache=dir)` stores the download under `<dir>/<sha256 of the bytes>` with a sidecar of the URL, `ETag`, `Last-Modified` and size, and revalidates with a conditional…
  - **12.5.2 Verify against a manifest.** When the URL belongs to a dataset manifest entry, compare the SHA-256 and raise a named error on a mismatch instead of reading.
  - **12.5.3 Tests.** A local HTTP server fixture (`http.server` in a thread): a changed body is refetched, a truncated body is rejected, an unchanged one is served from the cache with no body…

Full context and probes: [Details →](./roadmap_details/12_provenance_remote.md#remote-read-cache).

---

## 13. Educational animation with manim {#manim}

Full context, code anchors, and probes: [13_manim.md](./roadmap_details/13_manim.md).

### 13.1 Decisions to take first **S, design pass first** {#manim-decisions}

- **State today.** Nothing of the manim work exists: there is no `example/manim/`, no `doc/manim.md`, no `manim` extra in `pyproject.toml` and no `to_manim` in `_interop.py`.
- **Steps.**
  - **13.1.1 Which manim.** ManimCommunity, because it is what `pip install manim` installs, it is documented, and its Cairo renderer works headless.
  - **13.1.2 Where each piece lives.** The payload and `to_manim` in meshio++ (`_interop.py`, Python-only, lazy, in the pattern of 4.3), because they are mesh code and the payload tests with no manim installed; `to_manim` returns a plain `manim.VGroup` of `Polygon`s, so the library defines no manim subclass and pins no private manim API.
  - **13.1.3 Installation.** `pip install "meshioplusplus[manim]"`, a new extra left out of `all` as the other interop-sized extras are (the rule is in the comments of `pyproject.toml` lines 67 to 140), and the hint of `_require` (`_interop.py` line 1035) names it.
  - **13.1.4 Where videos live.** Never in git, and not in LFS (a re-render replaces every byte).
  - **13.1.5 Sound and language.** Recommended for v1: no voice, on-screen captions in English drawn by the scene and a WebVTT file generated from the same strings, so a translation is a string table and not a re-render of the picture.
  - **13.1.6 What a video may claim.** Every number shown on screen (a cell count, a quality value, a timing) is computed by the scene from the mesh at render time, never typed, the rule 14.5.3…
- **Done when.** The six decisions are on the page with their dates, and 13.2 to 13.6 are edited to match any that went the other way. ([Details →](./roadmap_details/13_manim.md#manim-decisions))

### 13.2 The payload layer **S–M** {#manim-payload}

- **State today.** `_to_triangles_payload(mesh, zero_copy_only=False)` (`_interop.py` line 698) returns a `TrianglesPayload` (line 645: `vertices` `(V, 3)` float64, `faces` `(F, 3)` int64, `vertex_data`, `face_data`, region masks, `ops`, `notes`), composing `extract_surface`, `convert_cells("linearize")` and `convert_cells("simplexify")` in `_triangulate` (line 665), never a reimplementation.
- **Steps.**
  - **13.2.1 The dataclass.** `ManimPayload` beside the three payloads there, frozen: `vertices` `(V, 3)` float64 (ManimCommunity takes double-precision arrays, so there is no float32…
  - **13.2.2 The builder.** `_to_manim_payload(mesh, *, color_by=None, cmap="viridis", vmin=None, vmax=None, symmetric=False, steps=0, component=None, color="#808080", opacity=1.0, edges="cell", feature_angle=30.0, fit_height=6.0, fit=None, max_faces=None, shrink=None, triangulate=False)`.
  - **13.2.3 Edges.** `edges="cell"`: the outline of each face, which is the outline of the *input* cell's face and not of the triangles a quad was split into, and which a Cairo polygon draws with its stroke, so no separate edge list exists for a skin of polygons (a hexahedral mesh shows quads without any work).
  - **13.2.4 High order and volume interiors.** A higher-order skin is tessellated rather than linearized when `curved=True` (default for meshes that hold such cells), so a `triangle6` shows its curvature.
  - **13.2.5 Size.** The cost is per face, not per byte: each face becomes a `Polygon`, a Python object and a Cairo path, and the faces of a 3D scene are depth-sorted on the CPU every frame†.
  - **13.2.6 Precision.** Subtract the centre and scale in float64, the arrays staying float64, so a mesh in UTM coordinates does not lose its shape.
- **Done when.** `python -c "from meshioplusplus._interop import _to_manim_payload"` builds a payload for `example/data/hook.mdpa` whose `face_cell` has one entry per face, with no manim importable. ([Details →](./roadmap_details/13_manim.md#manim-payload))

### 13.3 The bridge and the helpers **M** {#manim-mobjects}

- **State today.** As the section's first paragraph. Mobject calls this section relies on and that are to be probed against the pinned release†: `Polygon(*points)` for a planar face, `VGroup`, `set_fill(color, opacity)` and `set_stroke(color, width, opacity)`, `set_shade_in_3d(True)` (which darkens a face by its normal and the camera's light source†), `Line3D`, `Dot3D`, and in a `ThreeDScene` `set_camera_orientation(phi, theta)`, `begin_ambient_camera_rotation`, `add_fixed_in_frame_mobjects` and `ValueTracker`.
- **Steps.**
  - **13.3.1 `to_manim` in meshio++.** `to_manim(mesh, **payload_options)` in `_interop.py`: `_require("manim", …)` with the extra's hint of 13.1.3, then a `VGroup` with one `Polygon` per face of `_to_manim_payload` (`set_fill` from `face_rgba`, `set_stroke` from the edge style, `set_shade_in_3d(True)`), the submobject order equal to the face order so an index is a face, the payload attached as `group.meshio_payload` so a scene reaches `fit`, `scalar_range` and the maps.
  - **13.3.2 Helpers on that group.** In `meshio_scenes/mesh.py`, functions of a group and its payload, addressing faces through `face_cell`: `highlight_cells(group, cell_ids, color)` and…
  - **13.3.3 Edges that no face outlines, and points.** Line cells and feature edges as one `Line3D` each, or as the subpaths of a single `VMobject` (`set_points_as_corners` per edge, or the subpath constructor the class has†): measure both at 10², 10³ and 10⁴ edges and keep the one that renders faster at equal quality.
  - **13.3.4 Shading.** Flat, one colour and one lighting factor per face, and no smooth shading in the Cairo path: a sphere looks faceted.
  - **13.3.5 Large meshes: a raster path.** For a mesh above `max_faces` (the bunny, a CAD skin), draw it with meshio++'s own [`render`](./tui.md) and bring the frames in as pictures: a turntable as an image sequence, or a field playback as one frame per step, shown with `ImageMobject` and updated by an updater.
  - **13.3.6 Beyond Cairo.** *Verify first, S–M.* Whether ManimCommunity's OpenGL renderer† (`--renderer=opengl`, with `OpenGLSurface` and custom shaders) can draw an indexed triangle list with a colour per vertex and a normal for smooth shading, and whether it is maintained enough to depend on; and whether a ManimGL (`manimgl`) target, a second set of helpers over the same payload, is worth the maintenance.
- **Done when.** `meshioplusplus.to_manim(meshioplusplus.read("example/data/hook.mdpa"))` returns a `VGroup` that a three-line `ThreeDScene` renders with `manim -ql -s`. ([Details →](./roadmap_details/13_manim.md#manim-mobjects))

### 13.4 Animations **M** {#manim-animations}

- **State today.** No animation classes exist (see 13.1). The data they read is shipped: `TimeSeries` (`_sequence.py` line 712), `geodesic_distance`, `adjacency` and `colorize`.
- **Steps.**
  - **13.4.1 A field over time.** `FieldPlayback(group, series, field, run_time, *, cmap, vmin, vmax)`: an `Animation` whose `interpolate_mobject(alpha)` picks the step from a [`TimeSeries`](./sequences.md) (`_sequence.py` line 712: indexable, holds the plan and never a mesh) and recolours the faces through `set_field`.
  - **13.4.2 Warping.** `WarpByVector(group, displacement, factor)`: vertices moved by a point vector field times an animatable factor (a `ValueTracker`), for mode shapes ([eigenmodes](./eigenmodes.md)) and deformations; with 13.4.1 for a transient.
  - **13.4.3 Before and after an operation.** Topology changes, so `Transform` between the two meshes is wrong by construction (it would align faces by index).
  - **13.4.4 Building and taking apart.** `GrowCells(group, order)`: faces revealed in a given cell order (by index, by distance from a seed through [`geodesic_distance`](./geodesic.md), by an…
  - **13.4.5 Annotations.** `ColorBar(scalar_range, cmap, label, steps)` fixed in frame (`add_fixed_in_frame_mobjects` in a `ThreeDScene`†), its ticks computed, with the same colour…
  - **13.4.6 Camera helpers.** `frame_mesh(scene, group, margin)` and an orbit through `begin_ambient_camera_rotation`, with a fixed default view (the 70°/110° of `diaglib/project.py`…
- **Done when.** A scene of under 40 lines shows `hook.mdpa` coloured by a field over a series with a colour bar, then wipes to its refined version. ([Details →](./roadmap_details/13_manim.md#manim-animations))

### 13.5 The scene library and the series **L** {#manim-series}

- **State today.** No `example/manim/` directory exists; the episodes below are the plan, and the documentation pages they point to exist.
- **Steps.**
  - **13.5.13 Pilot first.** Write and render episode 13.5.1 end to end (storyboard, scenes, `-ql` render in CI) before scripting any other episode, so the pipeline's problems surface…
  - **13.5.14 Then in table order.** One pull request per episode, each adding its storyboard, its scene file and its row in the shot-list test.
- **Done when.** `example/manim/render_all.sh --quality l` renders all twelve from a clean checkout with `pip install "meshioplusplus[manim]"`, each storyboard's shot list matches the scene classes of its… ([Details →](./roadmap_details/13_manim.md#manim-series))

### 13.6 Tests, CI and documentation **S–M** {#manim-ci}

- **State today.** No `manim` CI job, `example/manim/tests/` or `bench_frames.py` exists. The pattern for the job is the `interop` job of `.github/workflows/ci.yml` (line 2702).
- **Steps.**
  - **13.6.1 Gated tests in meshio++.** The manim block of 13.3's tests, skipped by `has_manim()`, plus the payload tests of 13.2 that run everywhere.
  - **13.6.2 A `manim` CI job.** In `.github/workflows/ci.yml`, in the pattern of `interop` (line 2702: `needs: [lint]`, Python 3.12, the submodule action): `apt-get install ffmpeg libcairo2-dev libpango1.0-dev pkg-config`, `pip install ".[interop,manim]"`, then the frame tests of 13.4 and one episode at `-ql`, uploading the video as an artifact.
  - **13.6.3 A ManimGL leg** , allowed to fail, recording whether the helpers of 13.3 and 13.4 port to `manimgl`; its result is an input to 13.3.6.
  - **13.6.4 Measurements.** `example/manim/bench_frames.py`: time per frame against face count (10², 10³, 5·10³, 10⁴) for an opaque mesh, a transparent one, a field update per frame…
  - **13.6.5 Documentation.** `doc/manim.md` (the decisions; installation with the named hint; the payload and what forces a copy, on the layout of [interop](./interop.md); the…
- **Done when.** The `manim` job is green on a pull request that touches `_interop.py`, and `doc/manim.md` embeds the pilot episode. ([Details →](./roadmap_details/13_manim.md#manim-ci))

---

## 14. The paper {#paper}

Full context, code anchors, and probes: [14_paper.md](./roadmap_details/14_paper.md).

### 14.1 Decisions to take first **S, calendar-bound** {#paper-decisions}

- **State today.** No `paper/` directory exists. `CITATION.cff` carries the software citation and the upstream meshio acknowledgements that 14.1.4 and 14.1.6 refer to.
- **Steps.**
  - **14.1.1 What kind of paper.** Recommended: one full software paper (12 to 20 pages) describing design, verification and performance, posted to arXiv and submitted to one journal; and, separately and later, a short JOSS-style note if the authors want a reviewed software citation.
  - **14.1.2 Venue after arXiv.** Candidates and what to check for each†: *Journal of Open Source Software* (a `paper.md` of about 250 to 1,000 words plus the repository itself under review; its scope and substantial-effort criteria; its policy on AI-assisted contributions, which has changed recently: *verify first*, since it may decide eligibility); *SoftwareX* (an original software publication of a few pages on its template, with a code metadata table); *ACM Transactions on Mathematical Software* (a full paper, optionally with a Collected Algorithms submission of the code); *Engineering with Computers*, *Advances in Engineering Software*, *Computer Physics Communications* (its program library); *SIAM Journal on Scientific Computing*'s software section.
  - **14.1.3 arXiv category.** Primary `cs.MS` (Mathematical Software), cross-lists `cs.CE` (Computational Engineering, Finance, and Science) and `cs.CG` (Computational Geometry), possibly `math.NA`†.
  - **14.1.4 Authors.** The list and order; written consent of every person named, including those in `CITATION.cff` who would be authors by virtue of upstream meshio's code (its author is listed there) and anyone whose contribution arrived through the `meshlane` fork; whether upstream authors are authors of *this* paper or are cited and acknowledged, which is theirs to say; affiliations, ORCID identifiers, a corresponding author, funding and competing-interest statements.
  - **14.1.5 Disclosure of AI assistance.** A large part of this repository was written with coding agents, and the commit history says so.
  - **14.1.6 Licence and place.** The manuscript under CC BY 4.0 (arXiv offers it†, and it is what most open-access journals require), its figures included, which is compatible with the diagrams being generated from MIT code.
  - **14.1.7 The version described.** A paper describes one release. Choose it (the release current when 14.4 is run), and from then on the text says "version X.Y.Z" where it states a count or…
- **Done when.** `paper/DECISIONS.md` holds each decision with its date and who took it, and the consents are recorded there by name and date. ([Details →](./roadmap_details/14_paper.md#paper-decisions))

### 14.2 Claims and outline **M** {#paper-outline}

- **State today.** No `paper/CLAIMS.md` exists. The evidence a claim would cite is in the repository: `doc/conformance.md`, `doc/benchmarks.md`, `benchmark/*.csv`, `tests/python/` and the registry.
- **Steps.**
  - **14.2.1 The claims table.** `paper/CLAIMS.md`: one row per claim the paper will make, with the evidence (a `doc/` page, a test, a CSV), how a reader reproduces it (a command), and its limitation.
  - **14.2.2 What is inherited.** A paragraph and a table stating what comes from upstream meshio (the Python `Mesh` model, the readers and writers that began as its code, its test meshes) and from `meshlane`, and what is new here, measured and not estimated: by file, from `git log --follow` and the licence headers, with the method stated.
  - **14.2.3 The outline** , with a page budget (for a 16-page target) and the page each section is written from: 1 Introduction and statement of need: who converts meshes and why a library, 1.5 pages.
  - **14.2.4 Title, abstract, keywords.** Three candidate titles; an abstract within arXiv's limit (1,920 characters†) that states what the software is, what is new, one measured result and where…
- **Done when.** Every section of the outline lists the claims it carries, every claim appears in exactly one section, and no claim lacks an evidence cell. ([Details →](./roadmap_details/14_paper.md#paper-outline))

### 14.3 Related work and bibliography **S–M** {#paper-related}

- **State today.** No bibliography or comparison table exists. The only citations in the repository are those of `doc/*.md` pages and the specification index below.
- **Steps.**
  - **14.3.1 The comparison.** A table of meshio++ against the tools a reader would otherwise use, on axes that can be checked: formats read and written (counted from each tool's own documentation at a stated version), languages, mesh operations beyond I/O, parallel execution, licence.
  - **14.3.2 `paper/references.bib`.** BibLaTeX or BibTeX as the template decides.
  - **14.3.3 Format specifications** are cited as specifications (title, organisation, version, URL, date read), from the [specification index](#specification-index) once its entries have…
- **Done when.** `tools/check_bib.py` passes, and the comparison table has no unsourced cell. ([Details →](./roadmap_details/14_paper.md#paper-related))

### 14.4 Experiments **M–L** {#paper-experiments}

- **State today.** `benchmark/bench.py` (the curated comparison with upstream meshio that `benchmark/01_benchmark.ipynb` plots into `benchmark/plots/`, and a sweep over every format with `--sizes S,M,L --formats … --memory`), `benchmark/inputs.py` (the `example.msh` bracket and a generated tetrahedral cube), `tools/bench_ops.sh` over `src/cpp/benchmark/bench_ops.cpp` (the operation rows by tier and backend, with `--hash` digests), `tools/bench_instructions.py` (instruction counts, `benchmark/instructions_S.csv`), `benchmark/bench_backends.sh`.
- **Steps.**
  - **14.4.1 The protocol** , in `paper/experiments/README.md` before any run: the machine (CPU model, cores, memory, storage, operating system, compiler and flags, the wheel or the…
  - **14.4.2 Reading and writing against other libraries.** For the formats two tools share: meshio++ (core, and its Python twin with `MESHIOPLUSPLUS_STRICT_CORE` unset, as two rows), upstream meshio, PyVista/VTK, trimesh for the surface formats; three sizes (about 10⁴, 10⁶ and 10⁷ cells: tier names of the harness); time and peak memory (`--memory`).
  - **14.4.3 Operations.** A selection of rows from `bench_ops.cpp` that have a counterpart elsewhere (surface extraction, normals, decimation, smoothing, partitioning, a distance query against VTK's or trimesh's), with the same care; where there is no counterpart, strong scaling over threads on the three parallel backends, from `tools/bench_ops.sh`.
  - **14.4.4 Correctness as an experiment.** Counts, not anecdotes, each produced by a command: formats by conformance class from `tools/gen_conformance_table.py`; fuzzing hours and the regression inputs under `tests/fuzz/regressions/`; the determinism matrix (backends times thread counts with equal digests); the upstream-meshio compatibility run from `tools/run_upstream_meshio_tests.py`.
  - **14.4.5 Reproduction.** `paper/experiments/run_all.sh`: from a tagged release and a lock file of the compared tools' versions to every CSV under `paper/experiments/results/`, with the machine description written beside them; a container recipe (4.1.8's image as the base, once it exists) so a reviewer can run tier S in minutes.
- **Done when.** `run_all.sh --tier S` regenerates every tier S number of the manuscript on a clean machine, and each figure and table of section 8 names the CSV it was drawn from. ([Details →](./roadmap_details/14_paper.md#paper-experiments))

### 14.5 Figures and generated numbers **M** {#paper-figures}

- **State today.** `doc/diagrams/gen_diagrams.py` writes SVG and PNG figures from `figures/REGISTRY`; no PDF output, no `paper/figures/` and no `tools/gen_paper_numbers.py` exist.
- **Steps.**
  - **14.5.1 Diagrams.** The architecture, layering and flow figures come from `doc/diagrams/gen_diagrams.py` (`figures/REGISTRY`), which writes SVG: add a `--pdf` output (through `rsvg-convert -f pdf`, the tool the PNG twins already use, so the text stays vector) into `paper/figures/`, and a paper-specific figure only by adding a function there, so the paper and the documentation never show two versions of one diagram.
  - **14.5.2 Plots.** One script per plot under `paper/figures/` reading only the CSVs of 14.4.5 and writing PDF: no number typed into a script.
  - **14.5.3 Generated numbers.** `tools/gen_paper_numbers.py` writes `paper/numbers.tex`, one `\newcommand` per count the text states, each computed: formats read and written from the registry (the table `tools/gen_format_table.py` generates), conformance classes, operations (the operations table of [architecture](./architecture.md#the-operations-layer)), pipeline steps (`tools/pipeline_steps.json`), C API functions (parsed from `bindings/c/include/meshioplusplus/meshioplusplus.h`), MCP tools (`TOOL_REGISTRY`), bindings, tests collected (`pytest --collect-only -q`, `ctest -N`), lines of code by language (a pinned counter, generated files and vendored code excluded and the exclusions listed).
  - **14.5.4 A gallery.** One composed figure of what the library handles (a volume mesh cut open, a high-order surface, a CAD model meshed, a result field), rendered off-screen by `screenshot` or the software rasteriser from meshes built by a script, at 300 dpi; or stills from the episodes of 13.5 if they exist by then.
- **Done when.** `make -C paper figures numbers` regenerates every figure and `numbers.tex` from a clean checkout plus the results directory, and `git status` is clean afterwards. ([Details →](./roadmap_details/14_paper.md#paper-figures))

### 14.6 Build and checks **S** {#paper-build}

- **State today.** No `paper/main.tex`, `Makefile` or `paper` CI job exists.
- **Steps.**
  - **14.6.1 The source.** `paper/main.tex` on the plain `article` class (arXiv needs no template; the chosen journal's class is applied on a branch when 14.1.2 is decided), one file per section under `paper/sections/`, `numbers.tex`, `references.bib`, `figures/`.
  - **14.6.2 Building.** `paper/Makefile` (`latexmk -pdf`), and a `paper` job in `.github/workflows/` triggered by changes under `paper/` and on demand, in a TeX Live container…
  - **14.6.3 The arXiv tarball.** `make -C paper arxiv` writes `arxiv.tar.gz` holding only what arXiv needs: the `.tex` files, the generated `.bbl` (arXiv has not always run BibTeX or Biber: *verify first* what it does now and include the `.bbl` either way†), figures as PDF or PNG, no auxiliary files, no absolute paths, a `00README` only if the build needs directions†; and compiles it in an empty directory to prove it is self-contained.
  - **14.6.4 Text checks** , advisory first: `chktex`; a spell check with a project word list; a check that every `\ref` and `\cite` resolves (warnings as errors); every figure and…
  - **14.6.5 Accessibility and metadata.** PDF title, authors and keywords set through `hyperref`; alt text for figures where the class supports it; links coloured, not boxed.
- **Done when.** The `paper` job builds the PDF and the arXiv tarball from a clean checkout and the tarball compiles alone. ([Details →](./roadmap_details/14_paper.md#paper-build))

### 14.7 Review and submission **S, calendar-bound** {#paper-submission}

- **State today.** Depends on 14.1 to 14.6, none of which has started; no `paper/REVIEW.md` exists.
- **Steps.**
  - **14.7.1 Internal review.** A checklist in `paper/REVIEW.md`, signed off by each author: every claim of 14.2.1 is in the text as worded there and no stronger; every number regenerates (14.5.3, 14.4.5); 14.2.2's attribution has been read by someone who knows upstream meshio; limitations are in the paper and not only here; the disclosure of 14.1.5 is present; each comparison has been run at the compared tool's current release; no fixture or figure is used beyond its licence.
  - **14.7.2 Posting to arXiv.** By an author, from their own account: this is not an agent's step.
  - **14.7.3 After the identifier exists.** In one change: `preferred-citation` (type `article`, the arXiv identifier and its DOI `10.48550/arXiv.<id>`†) in `CITATION.cff`, keeping the software…
  - **14.7.4 The journal.** Submission on the journal's class from the branch of 14.6.1, with a cover letter, suggested reviewers where asked, and the code and data availability…
  - **14.7.5 The short note** , if 14.1.1 kept it: `paper/joss/paper.md` and `paper.bib` on JOSS's format†, written from the long paper's sections 1, 2 and 11, built by JOSS's own…
- **Done when.** The arXiv identifier is in `CITATION.cff` and resolves, and the repository at the tag of 14.1.7 reproduces the tier S numbers of the posted PDF. ([Details →](./roadmap_details/14_paper.md#paper-submission))

---

## 15. Math on meshes {#math-on-meshes}

Full context, code anchors, and probes: [15_math_on_meshes.md](./roadmap_details/15_math_on_meshes.md).

### 15.4 Streamlines (optional) **S, optional**

- **State today.** The public `streamlines` operation ships ([streamlines](./streamlines.md); changelog entry of v21.0.0) with `StreamlineIntegrator::RK4` and `RK45`, `StreamlineDirection` and `StreamlineStop` over `detail/streamlines.hpp`.
- **Steps.**
  - **15.4.3 `render` and the public tracer share one header already.** `operations/render.cpp` (line 1578) calls `detail::trace_streamlines` from `detail/streamlines.hpp`, which traces by arc length with fixed-step RK4 from seeds ranked on a golden-ratio sequence, while the public `streamlines` operation (`operations/streamlines.cpp`, line 97) calls `detail::trace_streamlines_timed` of the same header, which integrates in time and offers Dormand–Prince 5(4) (`mAdaptive`).
  - **15.4.1 Decide.** Recommended: close 15.4.3 into *Considered, not queued* with the reason above, since nothing user-visible changes.
  - **15.4.2 If unified: re-record.** Re-record the `render_streamlines_320x192` golden and `benchmark/instructions_S.csv` with the reason in `CHANGELOG.md`, and run the determinism check of…
- **Done when.** Either the item is closed into *Considered, not queued*, or `grep -n trace_streamlines src/cpp/src/operations/render.cpp` finds only the timed entry point and `tools/bench_ops.sh … --hash`… ([Details →](./roadmap_details/15_math_on_meshes.md#154-streamlines-optional))

### 15.7 Vortex and coherent-structure diagnostics (`vortex_criteria`) **S–M** {#vortex-criteria}

- **State today.** `GradientOperator` in `operations/gradient.hpp` has `VorticityMagnitude`, `QCriterion`, `Lambda2`, `StrainRate`, `Helicity`, `Divergence`, `Curl` and the 9-component Jacobian, each written under a `k*Suffix` constant (`:q_criterion`, `:lambda2`, `:helicity`, `:vorticity_magnitude`); `src/cpp/src/detail/field_recovery.hpp` exposes the clone-free array entry point `gradient_array`, and `detail/sym3_eigen.hpp` the closed-form eigenvalues of a symmetric 3 × 3 tensor.
- **Steps.**
  - **15.7.1 Core kernel and bitmask options.** `include/meshioplusplus/operations/vortex_criteria.hpp`: `VortexCriterion` bitmask (`Q` and `Lambda2` delegating to the shipped `gradient` kernels, plus `Delta`, `Enstrophy`, `NormalizedHelicity`, `WallShear`), `VortexCriteriaOptions` (`mVelocityField`, `mCriteria`, `mGradientMethod`, `mDynamicViscosity = 1.0`, `mWallRegions`), returning the input mesh cloned once (`detail::clone_mesh`) with requested arrays added (`vortex:q`, `vortex:lambda2`, `vortex:delta`, `vortex:helicity`, `vortex:enstrophy`, and on wall facets/nodes `vortex:wall_shear` and `vortex:tau_w`).
  - **15.7.2 Wall shear stress on `Side` regions.** For each facet `(cell, local_facet)` in `mWallRegions` (or every exterior boundary facet when empty and `WallShear` is requested), compute unit…
  - **15.7.3 Surfaces and parity.** Land across all language surfaces, CLIs, pipeline (`tools/pipeline_steps.json`), and MCP by [checklist O](#landing-checklists), with a numpy twin…
- **Done when.** On an analytical Burgers vortex and Poiseuille channel flow, `vortex:q`, `vortex:lambda2 < 0` core radius, and integrated `vortex:wall_shear` match exact analytical formulas to O(h²) and… ([Details →](./roadmap_details/15_math_on_meshes.md#vortex-criteria))

### 15.8 Streaming Proper Orthogonal Decomposition (`sequence_pod`) and Dynamic Mode Decomposition (`sequence_dmd`) **M** {#pod-dmd}

- **State today.** `operations/sequence.hpp` (`TimeSeries`, `SeqSink`, `sequence_statistics`) streams one step at a time with selective array reads (`ReadOptions::mArrays`), and `operations/mesh_operator.hpp` builds the lumped or consistent mass matrix M on surfaces and tetrahedral volumes (`detail/tet_fem.hpp`).
- **Steps.**
  - **15.8.1 Mass-weighted method-of-snapshots and streaming randomized POD.** `include/meshioplusplus/operations/modal_decomposition.hpp`: `SequencePodOptions` (`mField`, `mNumModes = 10`, `mSubtractMean = true`, `mMassWeighted = true`, `mMethod = Auto|Snapshots|Randomized`, `mOversampling = 10`, `mSeed = 0`).
  - **15.8.2 Exact and randomized Dynamic Mode Decomposition (`sequence_dmd`).** From consecutive snapshot pairs (X, X') accumulated in the r-dimensional POD subspace (`Ã = U_r^T M^(1/2) X' V_r Σ_r^(-1)`, Tu et al. 2014; randomized…
  - **15.8.3 Surfaces and tests.** Expose on Python, C, Fortran, Julia, R, Octave, Rust, WASM, both CLIs (`meshioplusplus pod`, `meshioplusplus dmd`), and MCP by [checklist…
- **Done when.** On a synthetic 200-step travelling+decaying cylinder-wake benchmark `u(x, t) = u_0(x) + e^(-σ_1 t)cos(ω_1 t)f_1(x) + e^(-σ_2 t)sin(ω_1 t)f_2(x)`, `sequence_pod` recovers ⟨ φᵢ, Mφⱼ ⟩ = δᵢⱼ… ([Details →](./roadmap_details/15_math_on_meshes.md#pod-dmd))

### 15.9 Vector-field critical points and topological skeleton (`vector_field_topology`) **M** {#vector-field-topology}

- **State today.** `critical_points.hpp` finds ∇ f = 0 of a scalar field; `streamlines.hpp` integrates integral curves from caller-supplied seeds.
- **Steps.**
  - **15.9.1 Zero location in linear and curved cells.** On each 2-D triangle/quad (in-tangent-plane components) or 3-D volume cell, filter candidate cells whose nodal vector components span zero on every axis…
  - **15.9.2 Unsymmetric Jacobian classification and separatrices.** Evaluate J = ∂ v / ∂ x at each zero, solve the cubic/quadratic characteristic polynomial + real Schur / eigenvector basis, and classify into `AttractingNode`, `RepellingNode`, `AttractingFocus`, `RepellingFocus`, `Saddle` (1D/2D unstable manifold), or `Center`.
- **Done when.** On a 3-D ABC flow and a 2-D double-gyre field, every analytical stagnation point is found once (even when placed exactly on a shared face or vertex), classified identically across backends… ([Details →](./roadmap_details/15_math_on_meshes.md#vector-field-topology))

### 15.10 Superconvergent Patch Recovery (`ErrorMethod::Spr`) and anisotropic Hessian-metric adaptation **S–M** {#spr-anisotropic-error}

- **State today.** `ErrorMethod` (`include/meshioplusplus/operations/error.hpp`) has one enumerator, `Zz`, the Zienkiewicz–Zhu indicator over a gradient recovered by area/volume averaging (`estimate_error`…
- **Steps.**
  - **15.10.1 `ErrorMethod::Spr`.** Append `Spr` to `ErrorMethod` (check enum underlying width and ABI policy: if `ErrorMethod` is an unfixed `enum class`, adding an enumerator without layout change is reviewed under [ABI policy](./abi.md), or exposed via a new `spr_recover` / extended options struct if Tier A applies).
  - **15.10.2 Anisotropic metric generation (`error_metric`).** Combine recovered Hessian H (`hessian` or derivative of the SPR polynomial patch) into the Lᵖ-optimal continuous mesh metric…
- **Done when.** On an irregular perturbed-node P1 mesh with a quadratic field u(x, y, z) = x² - 2xy + 3z², `ErrorMethod::Spr` recovers the exact linear gradient to machine precision (< 10⁻¹², whereas `Zz`… ([Details →](./roadmap_details/15_math_on_meshes.md#spr-anisotropic-error))

### 15.11 Non-conforming mortar interface quadrature and sparse coupling operator (`mortar_interface`) **M** {#mortar-interface}

- **State today.** `find_interface` (`operations/interfaces.hpp`) pairs conforming or proximity facets across two `Cell` regions, and `transfer_operator` (`operations/transfer_operator.hpp`) builds nodal point-location prolongation/restriction CSR matrices (`TransferOperatorResult`), which are not L²-conservative across non-nested curved or mismatched interfaces.
- **Steps.**
  - **15.11.1 Shared polygon clipper and tangent-plane projection.** Extract `cons_clip_ring` into `detail/polygon_clip.hpp` (verifying `conservative_interpolate` keeps its exact `instructions_S.csv` count and `bench_ops --hash` digest).
  - **15.11.2 Dual and standard mortar CSR matrices.** Assemble `D_sm[i, j] = ∑_q w_q ψ_i^(s)(ξ_s) φ_j^(m)(ξ_m)` and slave mass `M_ss[i, k] = ∑_q w_q ψ_i^(s) φ_k^(s)` using Wohlmuth (2000) biorthogonal dual Lagrange multiplier basis `ψ_i^(s)` on P1 triangles/quads so Mₛₛ is strictly diagonal and Pₘₒᵣₜₐᵣ = Mₛₛ⁻¹Dₛₘ stays sparse CSR with row sums equal to 1 on fully covered slave nodes.
- **Done when.** Across a 37°-rotated sliding cylindrical/annular interface between mismatched coarse hex and fine tet skins, Pₘₒᵣₜₐᵣ reproduces constant and linear fields to 10⁻¹³, preserves the surface… ([Details →](./roadmap_details/15_math_on_meshes.md#mortar-interface))

### 15.12 Discrete exterior calculus (DEC) Hodge star and curl/div operators **M** {#dec-hodge-star}

- **State today.** `mesh_operator` already builds cotangent Laplacians and mass matrices on triangle and tet meshes, while exterior derivatives (`d0`, `d1`, `d2`) and diagonal/circumcentric Hodge star operators (`*0`, `*1`, `*2`) are not exposed as reusable sparse CSR matrices.
- **Steps.**
  - **15.12.1 Simplicial incidence and Hodge star matrices.** Expose `d0`, `d1`, `d2` coboundary matrices and barycentric/circumcentric Hodge stars in `operations/dec_operators.hpp` (reusing `detail/fem_kernels.hpp` and `CsrMatrix`).
  - **15.12.2 Discrete curl, divergence, and Helmholtz–Hodge decomposition.** Build divergence-free / curl-free projection on triangle and tet meshes using `CsrLdlt`, feeding `15.7` vortex diagnostics and `15.9` topology.
- **Done when.** `d1 * d0 == 0` and `d2 * d1 == 0` identically on closed/open simplicial meshes, and Helmholtz–Hodge decomposition recovers exact harmonic/curl/grad components on an analytical torus field within 1e-6. ([Details →](./roadmap_details/15_math_on_meshes.md#dec-hodge-star))

---

## 16. Curved, hex-dominant, and swept mesh processing {#curved-hex-swept}

Full context, code anchors, and probes: [16_curved_hex_swept.md](./roadmap_details/16_curved_hex_swept.md).

### 16.1 High-order curved element untangling and Jacobian positivity optimization (`untangle_curved`) **L, design pass first** {#untangle-curved}

- **State today.** `operations/untangle.hpp` supports linear `tetra` and `hexahedron` only (coloured parallel Gauss–Seidel log-barrier optimization since 5.26).
- **Steps.**
  - *Cell scope for v1*: `triangle6`, `quad8`/`quad9`, `tetra10`, `hexahedron20`/`hexahedron27`, `wedge15`/`wedge18`, plus arbitrary-order…
  - **16.1.1 Continuous Jacobian certifier (`check_curved_jacobian`).** Core-private `detail/bernstein_jacobian.{hpp,cpp}` + public inspection option in `compute_quality` / `untangle_curved` reporting exact certified `[min_bernstein_J, min_sampled_J]` and the count of elements with uncertified or negative J(ξ).
  - **16.1.2 Coloured parallel high-order untangler (`untangle_curved`).** Optimize high-order edge, face, and interior nodes first (cheapest, local to 1–2 elements or small edge rings), then jointly with interior vertices in deterministic graph-coloured `parallel_for` sweeps until minᵢ Bᵢ > 0 on every element or `mMaxIterations` is reached.
  - **16.1.3 Wire into `mesh_cad_surface --order >= 2` and curved `boundary_layer`.** Replace straight fallback demotions where `untangle_curved` certifies Bₘᵢₙ > 0, and allow `boundary_layer` to emit `wedge15`/`18` and `hexahedron20`/`27` directly from quadratic skins.
- **Done when.** `untangle_curved` untangles synthetically folded `tetra10` and `hexahedron27` benchmarks to certified Bₘᵢₙ > 0 across all backends (`bench_ops --hash` identical), reduces straightened… ([Details →](./roadmap_details/16_curved_hex_swept.md#untangle-curved))

### 16.2 3-D rail sweeping with parallel-transport frames and multi-section lofting (`sweep_path`, `loft`) **M** {#sweep-path-loft}

- **State today.** `include/meshioplusplus/operations/extrude.hpp` provides `extrude` and `revolve` only (`vertex` → `line`, `line` → `quad`, `triangle` → `wedge`, `quad` → `hexahedron`, `polygon` → `polyhedron`, preserving `Side` and `Cell` regions onto `bottom`, `top`, and lateral walls).
- **Steps.**
  - **16.2.1 `sweep_path` with twist-free Bishop frames.** `SweepPathOptions` (`mRailPoints` or a second 1-D `line` rail `Mesh`, `mSmoothRailBspline = false`, `mSubdivisions = 0`, `mScaleStart = 1.0`, `mScaleEnd = 1.0`, `mTwistDeg = 0.0`, `mClosed = false`, `mCapEnds = true`).
  - **16.2.2 `loft` across K ≥ 2 compatible cross-section meshes.** `LoftOptions` (`mSubdivisionsPerSpan = 4`, `mInterpolation = Linear|CubicCatmullRom|ClampedBspline`, `mClosed = false`, `mCapEnds = true`).
- **Done when.** Sweeping a multi-region disk (`triangle` core + `quad` boundary-layer ring) along a 3-D trefoil knot (`mClosed = true`) and S-bend with inflection points produces a watertight conformal… ([Details →](./roadmap_details/16_curved_hex_swept.md#sweep-path-loft))

### 16.3 Topological source-to-target swept hexahedral and prismatic meshing (`sweep_hex`) **M–L, design pass first** {#sweep-hex}

- **State today.** `mesh_cad_surface` (`operations/mesh_cad.hpp`) already produces quad/tri surface skins with structured quad transfinite patches on 4-sided CAD faces, `parameterize` (`operations/parameterize.hpp`) flattens topological discs to (u, v), and `untangle` (`operations/untangle.hpp`) untangles linear hexahedra.
- **Steps.**
  - *Input contract*: a closed 2-D surface skin `Mesh` with named regions `mSourceRegion` and `mTargetRegion` (the remaining faces forming the structured linking…
  - **16.3.1 Topological wall-layer walker and loop correspondence.** Trace the L quad rings from `source` boundary loops (outer + inner holes for multiply connected cross-sections) to `target` boundary loops using `EdgeUseTable` (`detail/edge_use_table.hpp`), refusing non-sweepable side walls with a clear diagnostic naming the offending non-quad or irregular wall vertex.
  - **16.3.2 Multiply connected harmonic/TFI layer solver and volume assembly.** Solve the 2-D harmonic coordinates of `source` interior vertices on [0, 1]² (with inner holes mapped by harmonic boundary values), evaluate interior layer positions by 3-D transfinite blending between `source`, `target`, and the L wall rings, assemble `hexahedron` (from `quad`) and `wedge` (from `triangle`) blocks preserving outer surface regions as `RegionKind::Side`, and run `untangle` if any cell has scaled Jacobian ≤ 0.
- **Done when.** A curved, tapered, twisted structural C-channel with two bolt holes (`quad`+`triangle` source cap, curved non-parallel target cap, L = 12 quad wall layers) meshes into conformal… ([Details →](./roadmap_details/16_curved_hex_swept.md#sweep-hex))

### 16.4 Quad and hex topological cleanup and boundary sheet pillowing (`clean_quads`, `pillow_hex`) **M** {#quad-cleanup-pillowing}

- **State today.** `octree_mesh` (`src/cpp/src/operations/octree_mesh_hex.cpp`) has an internal dual-hex buffer layer specialized to octree grids, and `detail/quad_layout.hpp` is `fit_cad`'s private patch-network builder.
- **Steps.**
  - **16.4.1 `clean_quads`.** Iterative deterministic local moves on `quad` blocks (keeping `feature_edges` creases and region boundaries locked): doublet collapse (two quads sharing…
  - **16.4.2 `pillow_hex`.** Given a `hexahedron` mesh and a target `Cell` region (default: all hexes) or boundary `Side` region, shrink the selected hex set topological boundary…
- **Done when.** Running `pillow_hex` on a raw voxelized/castellated hex cylinder (`octree_mesh_castellated`) eliminates 100% of multi-boundary-face corner hexes and raises the minimum hex scaled Jacobian… ([Details →](./roadmap_details/16_curved_hex_swept.md#quad-cleanup-pillowing))

---

## 17. Intrinsic geometry, surface reconstruction, and deformation {#intrinsic-reconstruction-deformation}

Full context, code anchors, and probes: [17_intrinsic_reconstruction_deformation.md](./roadmap_details/17_intrinsic_reconstruction_deformation.md).

### 17.2 Screened Poisson and interpolatory Ball-Pivoting surface reconstruction (`ReconstructMethod::ScreenedPoisson`, `BallPivoting`) **M–L** {#screened-poisson-bpa}

- **State today.** `operations/reconstruct_surface.hpp` contours Hoppe's tangent-plane SDF on a uniform lattice (`mResolution` / `mCellSize`), evaluated only in a band of about two sample spacings around the samples (`mMaxCells` caps it), blends the planes of the `k` nearest samples (`k = 1` is Hoppe's field exactly, the default `k = 8` smooths it), trims undefined nodes beyond `max_distance` so open scans stay open, and cuts with the marching-tetrahedra cutter of `isosurface` ([surface reconstruction](./reconstruct_surface.md)).
- **Steps.**
  - **17.2.1 Adaptive-octree Screened Poisson (`ReconstructMethod::ScreenedPoisson`).** Splat oriented point samples (pᵢ, nᵢ) with local density weights into a 2:1-balanced octree of depth `mDepth` (default 8), assemble the symmetric positive-definite screened Poisson finite-element system (L + α Wₚₒᵢₙₜ)χ = ∇ · V across levels (multigrid V-cycle or level-by-level coarse-to-fine `csr_ic0_pcg` warm starts), extract the isovalue χ₀ = 1/N∑ᵢ χ(pᵢ) via dual octree marching, and populate `point_data["reconstruct:density"]` so low-sampling extrapolations can be trimmed cleanly.
  - **17.2.2 Interpolatory multi-radius Ball-Pivoting (`ReconstructMethod::BallPivoting`).** Given ball radii `mRadii` (auto-estimated from median k-NN spacing via `PointKnn` when empty), find a seed triangle whose circumsphere of radius ρ is empty of other points (`PointKnn::WithinRadius`) with outward normal matching the point normals, and advance an active front loop (`EdgeUseTable` + circular active-edge queue) pivoting the ρ-ball around each boundary edge to the first hit point, handling `NotUsed` / `Active` / `Boundary` / `Internal` vertex states to guarantee a 2-manifold triangulation whose vertices are the exact input scan points (`points` bit-identical to input).
- **Done when.** Screened Poisson reconstructs a noisy Stanford-bunny-class point cloud with missing bottom region into a watertight genus-0 manifold at depth 9 in < 2 s (4 threads) using 15× less memory… ([Details →](./roadmap_details/17_intrinsic_reconstruction_deformation.md#screened-poisson-bpa))

### 17.3 As-Rigid-As-Possible (`deform_arap`) and cage-based (`deform_cage`) mesh deformation **M** {#arap-cage-deform}

- **State today.** `detail/sparse_solve.hpp` already ships a deterministic Nested-Dissection direct sparse Cholesky/LDLᵀ solver (`CsrLdlt`: `Factor` once, `SolveBlock` for 3 RHS coordinates in milliseconds — landed in 5.24) and `detail/fem_kernels.hpp` / `detail/tet_fem.hpp` assemble cotangent surface and P1 tetrahedral stiffness matrices.
- **Steps.**
  - **17.3.1 Surface and tetrahedral volume `deform_arap`.** `ArapOptions` (`mFixedRegion` / `mFixedPoints`, `mHandlePoints`, `mHandlePositions`, `mMaxIterations = 25`, `mTolerance = 1e-5`, `mSpokesAndRims = true`).
  - **17.3.2 Closed-form cage deformation (`deform_cage`).** Given an undeformed closed triangular `cage` mesh, a deformed `cage_deformed` mesh with matching connectivity, and any target `Mesh` (surface, volume…
- **Done when.** Bending a bar mesh by 90° with `deform_arap` preserves cross-section thickness and cell volumes within 2% (where linear harmonic `morph` collapses the elbow cross-section by > 29%) with… ([Details →](./roadmap_details/17_intrinsic_reconstruction_deformation.md#arap-cage-deform))

### 17.4 Flip-free Symmetric-Dirichlet UV optimization (`ParameterizeMethod::Slim`) and parallel chart flattening **M** {#slim-parameterize}

- **State today.** `include/meshioplusplus/operations/parameterize.hpp` lines 27–57 document the three-stage serial LSCM/MVC + shelf-packer pipeline. `detail/sparse_solve.hpp` now has `CsrLdlt` and `CsrIc0`.
- **Steps.**
  - **17.4.1 Flip-free SLIM chart solver (`ParameterizeMethod::Slim`).** Initialize each topological-disc chart onto a convex unit polygon via Tutte/Floater harmonic embedding (guaranteed 100% flip-free by Tutte's theorem), then run `mSlimIterations` (default 20) of Scalable Locally Injective Mappings (Rabinovich et al. 2017): per-triangle 2 × 2 Jacobian SVD (σ₁, σ₂) in `parallel_for`, local rotation + Symmetric-Dirichlet proxy weights wₜ minimizing `E_SD = ∑_t A_t (σ_1^2 + σ_1^(-2) + σ_2^2 + σ_2^(-2))`, global weighted 2 × 2-block SPD solve via `CsrLdlt`, and exact quadratic determinant root-finding line search `α_max = 0.8 min_t α_t^flip` guaranteeing **zero triangle flips at every step** on a free boundary.
  - **17.4.2 Parallel chart solving and skyline/guillotine packing.** Solve independent charts concurrently across `parallel_for` (writing into pre-indexed per-chart result slots so vertex splitting and chart numbering…
- **Done when.** On a high-relief hemisphere-with-ears and CAD bracket skin where `Lscm` splits into ≥ 8 sub-charts or falls back to circle-MVC with L2 stretch > 4.0, `parameterize(method="slim")` flattens… ([Details →](./roadmap_details/17_intrinsic_reconstruction_deformation.md#slim-parameterize))

---

## 20. Native GUI and desktop engineering review {#desktop-review}

Full context, code anchors, and probes: [20_desktop_gui.md](./roadmap_details/20_desktop_gui.md).

### 20.2 CAD revision review **L**

- **State today.** `design_handoff.py` (`compare_geometry_revisions`, `build_correspondence`, `CorrespondenceTable`) compares bounding boxes and region correspondence.
- **Steps.**
  - **20.2.1** Sample old and new faces in both directions (reusing core `hausdorff_distance` / `compute_sdf`).
  - **20.2.2** List affected mesh sizes, dimensions and assignments under each changed face in `CorrespondenceTable`.
- **Done when.** Moving a bore without changing the outside box highlights both walls. Splitting a loaded face requires approval before its load transfers and undo restores the old mapping. ([Details →](./roadmap_details/20_desktop_gui.md#202-cad-revision-review-l))

### 20.3 Boundary and contact coverage **M**

- **State today.** `interfaces.py` (`preview_interface_pairing`, `validate_constraints`) previews region pairs and checks MPC constraints.
- **Steps.**
  - **20.3.1** Classify exterior facets (via core `extract_surface`) by active load case, including intentionally free, conflicting and unassigned facets.
  - **20.3.2** Overlay paired contact normals, gaps, penetrations and unmatched area (reusing core `find_interface` / `region_adjacency`) in a section view.
- **Done when.** A unit cube with one unassigned side reports area 1, selecting that row highlights only that side, and flipping one contact partner identifies the reversed normal. ([Details →](./roadmap_details/20_desktop_gui.md#203-boundary-and-contact-coverage-m))

### 20.6 Layered result scenes **M**

- **State today.** `layers.py` (`DisplayGroup`, `ModelTreeNode`, `visible_cell_indices`, `build_model_tree`) manages visibility groups and the model tree, while `ViewState` still holds a single field filter per document.
- **Steps.**
  - **20.6.1** Give each contour, threshold, slice and glyph layer its own source field, colour field, range, opacity and clipping scope.
  - **20.6.2** Extend [saved scenes](./gui.md#saved-scenes-and-layers) (`reports.SceneSpec`) and document solo to individual derived layers.
- **Done when.** A temperature isosurface coloured by speed reopens beside a pressure cut with independent legends. Hiding either layer preserves the other and a removed source is identified by name. ([Details →](./roadmap_details/20_desktop_gui.md#206-layered-result-scenes-m))

### Native GUI pre- and post-processing workflows {#native-gui}

| Workflow | Open groups | First useful result |
| --- | --- | --- |
| Workspace and selection | [20.9](#gui-accessible-navigation-and-visual-consistency) · [20.10](#gui-precise-viewport-selection) | Recover a project and select the intended face without losing the previous view. |
| CAD and assemblies | [20.12](#gui-sketch-planes-and-geometric-construction) · [20.13](#gui-constraint-solving-and-design-parameters) · [20.14](#gui-feature-dependencies-and-solid-editing) · [20.15](#gui-surface-preparation-and-idealisation) · [20.16](#gui-assembly-placement-and-interference) · [20.17](#gui-fluid-domains-and-shared-topology) · [20.18](#gui-section-drawings-and-manufacturing-references) | Rebuild a constrained plate, inspect its fit and prepare a simulation copy. |
| Mesh preparation | [20.19](#gui-mesh-size-field-editor) · [20.20](#gui-structured-blocking-and-swept-mesh-setup) · [20.21](#gui-boundary-layer-design-and-inspection) · [20.22](#gui-mesh-surgery-and-repair-history) · [20.23](#gui-mesh-acceptance-and-adaptation-cycles) | Compare local sizes and repair a failed patch while preserving boundary sets. |
| Physics and assignments | [20.24](#gui-problem-type-and-solver-capability-editor) · [20.25](#gui-material-curves-and-orientation-fields) · [20.26](#gui-beams-shells-and-laminate-layups) · [20.27](#gui-load-paths-time-functions-and-combinations) · [20.28](#gui-connections-and-fastener-definitions) · [20.29](#gui-thermal-and-flow-case-preparation) | Inspect the physical effect of a section, a load schedule and a connection. |
| Solvers and studies | [20.30](#gui-solver-deck-inspection-and-round-trips) · [20.31](#gui-run-orchestration-and-diagnostic-navigation) · [20.32](#gui-design-exploration-and-uncertainty) | Trace a solver warning to its model object and retry only affected cases. |
| Field and spatial analysis | [20.33](#gui-field-expressions-and-derived-data-dependencies) · [20.34](#gui-integration-points-and-stress-recovery) · [20.36](#gui-flow-exploration-and-transport) | Resolve a discontinuity or interrogate a moving probe at its source. |
| Scale and maintainability | [20.42](#gui-large-models-and-progressive-loading) · [20.43](#gui-reusable-workflows-and-guided-automation) | Replay a large case with bounded resources, then teach the same workflow offline. |

### 20.9 Accessible navigation and visual consistency **M** {#gui-accessible-navigation-and-visual-consistency}

- **State today.** The [desktop workspace](./gui.md#keyboard-inspection) has numbered ribbon shortcuts, focus return for modal dialogs, lookup by ID or coordinates, keyboard activation of entity rows and a navigable chart sample table.
- **Steps.**
  - **20.9.3** Extend shape and text status cues to the remaining docks. Check annotations against the underlying rendered geometry when their background is translucent.
  - **20.9.5** Exercise long translations, right-to-left labels, large text, fractional monitor scaling and reduced motion.
- **Done when.** Using only the keyboard at 200% scaling, open a field, select an element, inspect a plotted peak and export it. ([Details →](./roadmap_details/20_desktop_gui.md#gui-accessible-navigation-and-visual-consistency))

### 20.10 Precise viewport selection **L** {#gui-precise-viewport-selection}

- **State today.** `ui/main_window.py` and `selection_ops.py` already implement screen rectangle (containment and crossing), lasso, and brush pick modes with throttled live preview (10 Hz, counting in the status bar and highlighting without changing the working selection until release), plus cell-type, named-region, block-number, and CAD B-rep face/edge filters (`filter_cell_types`, `face 3, edge 1`), [growth by rings or angle](./gui.md#selection-growth) with stops at seams, material changes and non-manifold junctions, shrink, invert, selection-only undo, promotion to named sets and temporary isolation of a working selection.
- **Steps.**
  - **20.10.1** Unify node, edge, face, element, part and CAD selection filters. Show the effective filter at the pointer and in the status bar.
  - **20.10.2** Check direction-dependent containment and crossing on partially visible elements across window, lasso, and brush picks.
  - **20.10.3** Separate visible-only from through selection. Cycle coincident candidates with a depth-ordered list that identifies document, block and original ID.
- **Done when.** On two overlapping plates with a folded flange, a front-only lasso selects one plate. Through selection finds both, growth stops at the fold and undo restores exactly the previous IDs. ([Details →](./roadmap_details/20_desktop_gui.md#gui-precise-viewport-selection))

### 20.12 Sketch planes and geometric construction **L** {#gui-sketch-planes-and-geometric-construction}

- **State today.** `ui/profile_dialog.py` — The polygon and revolve editors accept coordinate pairs.
- **Steps.**
  - **20.12.1** Start sketches on datum planes, planar faces or three picked points. Display local axes, normal direction and the transform back to model space.
  - **20.12.2** Draw construction lines, centre marks, circles, tangent arcs, slots and interpolating splines. Support typed relative, polar and absolute coordinates.
  - **20.12.3** Snap to projected vertices, intersections, midpoints, tangencies and the grid. Allow temporary snap overrides and show which relation will be recorded.
  - **20.12.4** Trim, extend, offset, split and mirror chains. Preview tiny segments, overlapping curves and open endpoints with a zoom-to-error list.
  - **20.12.5** Classify nested loops into islands and holes. Offer a section preview and select the intended domains before extrusion or revolution.
- **Done when.** Sketch a rounded slot with an inner island on a tilted face. The preview reports the correct loop nesting and area, and a deliberately open endpoint is selectable before a solid is built. ([Details →](./roadmap_details/20_desktop_gui.md#gui-sketch-planes-and-geometric-construction))

### 20.13 Constraint solving and design parameters **XL** {#gui-constraint-solving-and-design-parameters}

- **State today.** `solid.py` — Numeric feature parameters and ordered rebuilds already work.
- **Steps.**
  - **20.13.1** Add named variables, expressions and a dimension table that distinguishes driving values from measured references. Reuse the quantity rules of §20.1.
  - **20.13.2** Implement coincidence, horizontal, vertical, parallel, perpendicular, equal length, concentricity, tangency, symmetry and dimensional constraints in small…
  - **20.13.3** Show remaining degrees of freedom by sketch and entity. Drag an underconstrained sketch to illustrate its allowed motion.
  - **20.13.4** Identify a minimal conflicting subset where practical. Offer suppression of one relation, a solve preview and restoration of the last valid solution.
  - **20.13.5** Create named design configurations with per-configuration overrides. Show affected features, sets and downstream mesh recipes before switching.
- **Done when.** Constrain a rectangle with a centred hole, change its width through an expression and verify the centre remains fixed relative to the edges. ([Details →](./roadmap_details/20_desktop_gui.md#gui-constraint-solving-and-design-parameters))

### 20.14 Feature dependencies and solid editing **L** {#gui-feature-dependencies-and-solid-editing}

- **State today.** `ui/cad_dock.py` — Feature suppression, reorder and rebuild are available.
- **Steps.**
  - **20.14.1** Add an adjustable history marker and a parent/child graph. Highlight the geometry contributed by a feature at the selected point in the history.
  - **20.14.2** Offer symmetric, up-to-face, through-all and offset termination for additive and subtractive features. Preview the retained side and direction.
  - **20.14.3** Add shell, draft, rib, countersink and variable-radius fillet editors where the configured CAD kernel supports them.
  - **20.14.4** Pattern selected features along a path with spacing, orientation and skipped instances. Keep the pattern editable as one operation.
  - **20.14.5** Preview dependency-safe reorder and deletion. Offer replacement references for a lost edge or face and explain cycles before rebuild.
- **Done when.** Roll a housing back before its mounting ribs, alter wall thickness and rebuild. The hole pattern remains editable, and deleting its support lists every dependent operation before commit. ([Details →](./roadmap_details/20_desktop_gui.md#gui-feature-dependencies-and-solid-editing))

### 20.15 Surface preparation and idealisation **L** {#gui-surface-preparation-and-idealisation}

- **State today.** `diagnostics.py` — Mesh defect groups and protected openings are available.
- **Steps.**
  - **20.15.1** Inventory small holes, short edges, sliver faces, narrow channels and blends relative to a target mesh size.
  - **20.15.2** Allow keep rules for load faces, sealing surfaces, bolt seats and named ports. Show the reason a candidate is protected.
  - **20.15.3** Preview face removal with local healing, hole closure or virtual edge merging separately. Preserve the exact source for rollback.
  - **20.15.4** Add midsurface extraction for paired thin walls with thickness and offset maps. Mark ambiguous branches and transitions for manual trimming.
  - **20.15.5** Compare volume, wetted area, centroid and minimum clearance before and after each batch.
- **Done when.** On a thin enclosure with vent holes and a pressure port, remove only approved holes, leave the port open and recover the known wall thickness away from bends. ([Details →](./roadmap_details/20_desktop_gui.md#gui-surface-preparation-and-idealisation))

### 20.16 Assembly placement and interference **XL** {#gui-assembly-placement-and-interference}

- **State today.** `import_review.py` — AssemblyManager handles repeated parts and exploded offsets.
- **Steps.**
  - **20.16.1** Add a component browser for definitions, occurrences, local transforms, visibility and suppression.
  - **20.16.2** Provide a translation and rotation manipulator with numeric increments, datum snapping and a selectable pivot.
  - **20.16.3** Support grounded parts, coincident planes, concentric axes, offsets and angular mates. Show free motion and redundant relationships.
  - **20.16.4** Run broad-phase bounding checks followed by exact or tolerance-labelled interference tests. Report touching, positive clearance and penetration separately.
  - **20.16.5** Drive a permitted motion over a range and list the first sampled collision with a resumable refinement of the critical interval.
- **Done when.** Mate a pin to a clevis, sweep the hinge and find a known stop angle within the requested tolerance. Moving one washer leaves its sibling and source definition unchanged. ([Details →](./roadmap_details/20_desktop_gui.md#gui-assembly-placement-and-interference))

### 20.17 Fluid domains and shared topology **L** {#gui-fluid-domains-and-shared-topology}

- **State today.** `construction.py` — An enclosing flow domain can be constructed.
- **Steps.**
  - **20.17.1** Cap selected ports temporarily and place interior or exterior seeds. Preview connected cavities, trapped voids and the domain that will be kept.
  - **20.17.2** Trace a leak from a seed to the outside and zoom to the smallest suspect opening. Offer local repair while preserving physical ports.
  - **20.17.3** Specify far-field extents in body lengths and align an enclosure with a chosen flow direction. Show blockage ratio as dimensions change.
  - **20.17.4** Imprint compatible interfaces between fluid and solid volumes with a preview of slivers and duplicate walls. Keep an explicit separate-interface option.
  - **20.17.5** Name inlet, outlet, wall and coupled patches from source faces. Export a patch inventory with orientation, area and source lineage.
- **Done when.** Extract a bent pipe with two ports and a sealed void. A deliberate seam shows a leak path, closing it recovers only the passage and each cap keeps its assigned name. ([Details →](./roadmap_details/20_desktop_gui.md#gui-fluid-domains-and-shared-topology))

### 20.18 Section drawings and manufacturing references **M** {#gui-section-drawings-and-manufacturing-references}

- **State today.** `measurements.py` — The measurement helpers export geometry and dimensions.
- **Steps.**
  - **20.18.1** Place front, side, auxiliary and isometric views at declared scales. Align projections and choose first-angle or third-angle conventions.
  - **20.18.2** Draw section arrows, break lines and detail bubbles linked to the source cut. Hatch separate parts with independent orientations.
  - **20.18.3** Add ordinate dimensions, hole callouts, centrelines, fit notes and datum tags. Mark detached references after a geometry change.
  - **20.18.4** Provide reusable title blocks with revision, units, author-supplied notes and a parts list linked to assembly occurrences.
  - **20.18.5** Export vector sheets to PDF and SVG and model-space curves to DXF. Check page bounds, scale and unsupported annotations before writing.
- **Done when.** Print a two-view plate at 1:2 with a magnified hole detail. A 40 mm reference spans 20 mm on the sheet, the DXF retains 40 model units and a removed hole flags its callout. ([Details →](./roadmap_details/20_desktop_gui.md#gui-section-drawings-and-manufacturing-references))

### 20.19 Mesh size field editor **L** {#gui-mesh-size-field-editor}

- **State today.** `meshing.py` — MeshingRecipe and cell-count estimates provide a starting point for interactive spatial sizing.
- **Steps.**
  - **20.19.1** Paint target lengths on faces and volumes, place distance sources around points and curves, and define boxes or cylinders of influence.
  - **20.19.2** Derive candidate sizes from curvature, gap width and requested elements across a thickness. Expose lower bounds and growth limits.
  - **20.19.3** Combine sources by minimum, maximum, priority or smooth transition. Inspect the rule that controls the value at a picked location.
  - **20.19.4** Display size contours and section samples before meshing. Estimate cell count, memory and the change from the previous recipe.
  - **20.19.5** Translate supported controls into each provider's options. List approximations and unsupported fields before submitting a job.
- **Done when.** On two nearby bores, a gap rule wins in the ligament and curvature controls the outer arc. Moving one source updates its influence and the exported recipe reproduces the sampled sizes. ([Details →](./roadmap_details/20_desktop_gui.md#gui-mesh-size-field-editor))

### 20.20 Structured blocking and swept mesh setup **XL** {#gui-structured-blocking-and-swept-mesh-setup}

- **State today.** `structured_mesh.py` — Mapped blocks, edge compatibility checks and order elevation exist.
- **Steps.**
  - **20.20.1** Create a block from corners, opposite faces or a section stack. Split, merge and collapse blocks with a live connectivity diagram.
  - **20.20.2** Assign edge counts, one-sided bias, symmetric bias or spacing tables. Propagate equality constraints and show the shortest chain behind a count conflict.
  - **20.20.3** Offer O-grid and C-grid templates around holes and channels. Preview corner ordering, singular edges and seam placement.
  - **20.20.4** Map source loops to target loops, orient guide edges and preview intermediate sweep sections.
  - **20.20.5** Inspect block interfaces for duplicate points, hanging nodes and inconsistent periodic counts. Export a diagram of block IDs and edge distributions.
- **Done when.** Block an annulus into four sectors. Editing one circumferential count propagates to its opposite, a locked conflict is localised and shared interfaces have identical node coordinates and… ([Details →](./roadmap_details/20_desktop_gui.md#gui-structured-blocking-and-swept-mesh-setup))

### 20.21 Boundary layer design and inspection **M** {#gui-boundary-layer-design-and-inspection}

- **State today.** `boundary_layers.py`, `bl_design.py`, and Window → Boundary layer solve the layer stack for any one of first height, total thickness, growth ratio, or layer count from the other three (reporting flat-plate Reynolds/skin-friction assumptions behind y+); preview collision rays in red with gap and clearance (`collision_rays`) and wall-normal growth sides; compare truncation, reduced growth, and exclusion strategies in a channel and explain transitions at neighbouring patches (`explain_neighbours`); assign wall/exclude/symmetry roles by name or viewport pick (`assign_roles`); grow layers into `<name>-layers` via the library's `boundary_layer` with optional `hold_on_plane` symmetry constraint; and inspect achieved first height, `achieved_y_plus` (`first_layer_y_plus`), `survival`, and wedge/hex `layer_thickness` by patch.
- **Steps.**
  - **20.21.1** Pass painted wall-normal growth directions and exclusion/symmetry roles directly to external mesh providers (beyond the native `boundary_layer`…
  - **20.21.3** Add section-ribbon previews through tight corners alongside the existing collision rays.
  - **20.21.4** Wire provider-specific local truncation, reduced growth, and exclusion options for supported volume meshers.
  - **20.21.5** Overlay solver-supplied wall y-plus results against the original target and extend `layer_thickness` beyond wedge/hex stacks.
- **Done when.** In a narrowing channel the preview locates the first collision. A local change preserves unaffected layers, and a section through the generated mesh verifies the surviving count and height. ([Details →](./roadmap_details/20_desktop_gui.md#gui-boundary-layer-design-and-inspection))

### 20.22 Mesh surgery and repair history **L** {#gui-mesh-surgery-and-repair-history}

- **State today.** `local_edit.py` — Vertex moves, edge swaps, splits, capping and brush operations run individually.
- **Steps.**
  - **20.22.1** Create a repair patch from a quality failure, seed element or free-edge loop. Lock its perimeter, CAD projections and assigned features independently.
  - **20.22.2** Drag vertices along a surface, an edge or a custom axis with a local Jacobian and minimum-angle preview.
  - **20.22.3** Preview collapse, reconnect, fill and local remesh alternatives on disposable copies.
  - **20.22.4** Display field, set and boundary-transfer effects for every affected ID.
  - **20.22.5** Commit a repair sequence as one transaction with a before-and-after cut, changed entity list and an option to replay on an equivalent patch.
- **Done when.** Repair a distorted patch beside a fixed port. No protected node moves, the minimum quality improves and one undo restores original connectivity, labels and field values. ([Details →](./roadmap_details/20_desktop_gui.md#gui-mesh-surgery-and-repair-history))

### 20.23 Mesh acceptance and adaptation cycles **L** {#gui-mesh-acceptance-and-adaptation-cycles}

- **State today.** `quality.py` — Quality profiles and adaptation helpers exist.
- **Steps.**
  - **20.23.1** Build a pass matrix by element family, region and metric.
  - **20.23.2** Cluster failed cells by shared faces and classify isolated outliers, thin bands and interface concentrations. Jump between clusters in severity order.
  - **20.23.3** Brush a histogram interval and inspect its connected components in a clipped view.
  - **20.23.4** Create refinement and coarsening requests from a selected cluster or error field with a protected zone, cell budget and maximum iteration count.
  - **20.23.5** Replay each candidate through the same quality checks.
- **Done when.** A mesh with two disjoint bad patches reports two clusters. Repair one, exhaust the budget on the other and recover the last acceptable mesh with its failure set intact. ([Details →](./roadmap_details/20_desktop_gui.md#gui-mesh-acceptance-and-adaptation-cycles))

### 20.24 Problem type and solver capability editor **L** {#gui-problem-type-and-solver-capability-editor}

- **State today.** `problem.py` — ProblemTypeSpec and the problem tree expose built-in analyses.
- **Steps.**
  - **20.24.1** Define typed inputs, defaults, ranges, enumerations, conditional visibility and help text in a versioned declarative schema.
  - **20.24.2** Preview the generated form on a small model. Explain why a control is hidden or disabled and link each required field to the relevant entity type.
  - **20.24.3** Show a matrix of solver versions, element families, constitutive laws, stages and output requests with supported, approximate and unavailable states.
  - **20.24.4** Map approved options to exporter keys and inspect a dry-run deck diff. Keep unknown imported settings separate for explicit review.
  - **20.24.5** Provide a schema migration preview, sample case and compatibility tests for each published problem type.
- **Done when.** Define a heat case with a conditional convection coefficient. ([Details →](./roadmap_details/20_desktop_gui.md#gui-problem-type-and-solver-capability-editor))

### 20.25 Material curves and orientation fields **L** {#gui-material-curves-and-orientation-fields}

- **State today.** `problem.py` — MaterialLibrary copies properties into cases and LocalFrame stores directions.
- **Steps.**
  - **20.25.1** Import temperature, strain or frequency tables with named axes, unit mapping, source revision and validity limits.
  - **20.25.2** Detect duplicate abscissae, gaps and extrapolation. Let users choose rejection, clamping or an explicitly supported extension and record the choice.
  - **20.25.3** Validate elastic symmetry, admissible constants and positive definiteness where applicable. Explain an invalid entry in terms of its row and component.
  - **20.25.4** Construct material frames from a cylindrical axis, a reference edge, a surface tangent or a supplied direction field.
  - **20.25.5** Compare library revisions against case copies and update selected assignments with an impact preview. Mark affected runs for regeneration.
- **Done when.** Wrap an orthotropic material around a cylinder. ([Details →](./roadmap_details/20_desktop_gui.md#gui-material-curves-and-orientation-fields))

### 20.26 Beams, shells and laminate layups **L** {#gui-beams-shells-and-laminate-layups}

- **State today.** `problem.py` — SectionAssignment supports structural sections.
- **Steps.**
  - **20.26.1** Edit common and custom beam profiles with a scaled cross-section preview, centroid, principal axes and section properties from the existing geometry…
  - **20.26.2** Show beam roll, insertion points, releases and offsets along chains. Propagate a start frame and flag abrupt twists or reversed members.
  - **20.26.3** Draw shell top and bottom surfaces at physical thickness. Compare mid-plane offsets and offer a connected-patch normal reversal preview.
  - **20.26.4** Create ply stacks with material, angle, thickness, symmetry, repetition and local drop regions.
  - **20.26.5** Map section points and ply identifiers to imported stresses. Keep unsupported laminate exports explicit and preserve the original stack with the case.
- **Done when.** A symmetric four-ply coupon displays the expected thickness and ply order on both sides. ([Details →](./roadmap_details/20_desktop_gui.md#gui-beams-shells-and-laminate-layups))

### 20.27 Load paths, time functions and combinations **L** {#gui-load-paths-time-functions-and-combinations}

- **State today.** `ui/problem_dock.py` — Conditions, stage editing, time functions and load glyphs exist.
- **Steps.**
  - **20.27.1** Edit ramp, step, cyclic and tabulated functions with draggable knots, typed values, continuity flags and explicit behaviour outside the table.
  - **20.27.2** Arrange stage activation, imposed motion and output intervals on a shared time axis. Scrub directly to a stage boundary and inspect values on either side.
  - **20.27.3** Distribute a specified resultant across a selected edge or surface using a user-defined spatial profile. Display nodal equivalents and the recovered total.
  - **20.27.4** Build a combination matrix with named factors and mutually exclusive actions. Restrict superposition to explicitly compatible linear cases.
  - **20.27.5** Animate load directions and magnitudes independently of result playback. Export a time-sampled audit table and compare it with the generated deck.
- **Done when.** Ramp a load to 100 N, hold and unload it over three stages. Scrubbing reproduces the corner values, the distributed total stays within tolerance and a nonlinear combination is flagged. ([Details →](./roadmap_details/20_desktop_gui.md#gui-load-paths-time-functions-and-combinations))

### 20.28 Connections and fastener definitions **L** {#gui-connections-and-fastener-definitions}

- **State today.** `interfaces.py` — Pair previews and dependency-cycle checks cover parts of interface setup.
- **Steps.**
  - **20.28.1** Recognise candidate coaxial holes and opposed pads. Show diameter, separation and axis mismatch before grouping a bolt pattern.
  - **20.28.2** Place springs, dampers, rigid links and reference points with an explicit local basis and released degrees of freedom.
  - **20.28.3** Specify fastener preload, activation stage and load distribution over a chosen footprint. Show how a solver represents each connector.
  - **20.28.4** Preview dependent degrees of freedom as a graph. Trace a conflicting release or restraint to its source and highlight duplicate attachments.
  - **20.28.5** Associate connector result channels with the original definition. Plot axial force, shear and relative motion in the same local basis after a run.
- **Done when.** On a two-plate model, identify four aligned holes and exclude a fifth offset hole. ([Details →](./roadmap_details/20_desktop_gui.md#gui-connections-and-fastener-definitions))

### 20.29 Thermal and flow case preparation **XL** {#gui-thermal-and-flow-case-preparation}

- **State today.** `ui/problem_dock.py` — Heat stages and solver adapters provide a base for guided setup of supported thermal and flow boundary data.
- **Steps.**
  - **20.29.1** Offer a patch editor for inlet profiles, outlets, walls and symmetry. Filter controls by the selected solver and show local normal conventions.
  - **20.29.2** Map tabulated inlet data to patch coordinates. Preview interpolation coverage, unmapped points and the change in integrated flow before accepting.
  - **20.29.3** Define volumetric heat generation, convection films and ambient schedules with separate unit checks for temperature differences and absolute temperatures.
  - **20.29.4** Build a thermal-to-structural handoff between recorded stages.
  - **20.29.5** Provide a balance worksheet for supplied mass and energy fluxes.
- **Done when.** A heated channel with recorded inlet and outlet data reproduces its imposed flow and heat balance. ([Details →](./roadmap_details/20_desktop_gui.md#gui-thermal-and-flow-case-preparation))

### 20.30 Solver deck inspection and round trips **L** {#gui-solver-deck-inspection-and-round-trips}

- **State today.** `solver_import.py` — Solver import and export adapters stage cases.
- **Steps.**
  - **20.30.1** Display a tree of include files and a searchable text view with paths relative to the case root. Preserve the source location of each mapped record.
  - **20.30.2** Synchronise selection between a deck line, mesh entities and problem tree objects. Show original and exported numbering side by side.
  - **20.30.3** Classify records as editable, preserved verbatim, expanded or unsupported. Explain any information loss before a rewritten deck is saved.
  - **20.30.4** Compare two staged decks by semantic changes in sets, material tables, conditions and controls. Make whitespace and renumbering differences optional.
  - **20.30.5** Offer an isolated export and re-import check with counts, connectivity, quantities and region membership. Link each discrepancy to its originating form.
- **Done when.** Round-trip a small deck with a nested include, renumbered nodes and an unknown card. ([Details →](./roadmap_details/20_desktop_gui.md#gui-solver-deck-inspection-and-round-trips))

### 20.31 Run orchestration and diagnostic navigation **L** {#gui-run-orchestration-and-diagnostic-navigation}

- **State today.** `ui/run_monitor_dock.py` — LocalRunManager and RemoteJobManager already keep run records and support cancellation and reconnection.
- **Steps.**
  - **20.31.1** Represent mesh generation, validation, solver stages, transfer and report generation as a directed job graph.
  - **20.31.2** Schedule independent cases within CPU, memory, scratch space and optional licence limits. Explain the resource or dependency holding a queued job.
  - **20.31.3** Link recognised warning messages to deck lines, element IDs, boundary sets and time increments. Keep the unparsed log accessible alongside explanations.
  - **20.31.4** Add a restart chooser that checks solver version, model checksum, checkpoint completeness and changed controls.
  - **20.31.5** Compare estimated and actual resource use by stage.
- **Done when.** A simulated three-stage run fails during transfer. Independent work continues, the dependent solve stays blocked and retrying the repaired stage launches the remaining job exactly once. ([Details →](./roadmap_details/20_desktop_gui.md#gui-run-orchestration-and-diagnostic-navigation))

### 20.32 Design exploration and uncertainty **XL** {#gui-design-exploration-and-uncertainty}

- **State today.** `studies.py` — ParameterStudy runs a sweep and retries failed rows.
- **Steps.**
  - **20.32.1** Bind parameters to sketch dimensions, material entries, mesh settings and solver controls with declared ranges, categorical choices and feasibility rules.
  - **20.32.2** Generate factorial, Latin hypercube and seeded random designs. Show projected sample coverage, repeated points and resource estimates before submission.
  - **20.32.3** Define response expressions, admissibility limits and objectives.
  - **20.32.4** Link scatter plots, parallel coordinates and a Pareto front to the case table and corresponding model views.
  - **20.32.5** Add sensitivity rankings and percentile bands with sample counts, method assumptions and repeatable seeds. Flag undersampled or strongly correlated inputs.
- **Done when.** Use a recorded two-parameter response with a known optimum. The same seed reproduces the design, failed rows stay visible and a dominated case never enters the feasible Pareto set. ([Details →](./roadmap_details/20_desktop_gui.md#gui-design-exploration-and-uncertainty))

### 20.33 Field expressions and derived data dependencies **L** {#gui-field-expressions-and-derived-data-dependencies}

- **State today.** `calculator.py` — The typed calculator evaluates expressions and attaches arrays.
- **Steps.**
  - **20.33.1** Build an expression editor with field completion, tensor component hints, dimensional checks and a preview for the picked entity.
  - **20.33.2** Display the association and frame of each operand. Require an explicit projection or averaging rule when mixing nodes, cells and integration points.
  - **20.33.3** Save named expressions as a dependency graph. Detect cycles, invalidate affected results on edits and defer evaluation of hidden fields.
  - **20.33.4** Support rolling differences, rates and cumulative integrals on physical times with declared gap and restart policies.
  - **20.33.5** Add a provenance panel and a command to freeze a derived field into an independent array. Preserve both the recipe and the chosen revision.
- **Done when.** Differentiate a quadratic history at irregular times using a quadratic stencil. ([Details →](./roadmap_details/20_desktop_gui.md#gui-field-expressions-and-derived-data-dependencies))

### 20.34 Integration points and stress recovery **L** {#gui-integration-points-and-stress-recovery}

- **State today.** `result_catalogue.py` — The catalogue distinguishes field associations and material interfaces.
- **Steps.**
  - **20.34.1** Show quadrature points at their mapped locations with parent element, local coordinates, weights, section point and original component conventions.
  - **20.34.2** Compare raw, element-averaged, extrapolated and nodally averaged values in linked panes. Identify the selected method on legends and exports.
  - **20.34.3** Control averaging across parts, materials, sharp features and discontinuities. Inspect contributing cells, weights and excluded neighbours at a node.
  - **20.34.4** Plot through-thickness results at a picked shell or a path of solids. Preserve side, layer, ply and normal direction when switching cases.
  - **20.34.5** When available, consume the recovery estimator in §15.10 to map differences and mark unsupported element families.
- **Done when.** Two adjacent materials with different constant stresses retain the jump by default. ([Details →](./roadmap_details/20_desktop_gui.md#gui-integration-points-and-stress-recovery))

### 20.36 Flow exploration and transport **L** {#gui-flow-exploration-and-transport}

- **State today.** [Streamlines](./gui.md#inspect-flow-trajectories) previews dragged and clipped seed sets, integrates steady and transient tracks, samples a second scalar, colours tubes and ribbons, and inspects samples and exit groups.
- **Steps.**
  - **20.36.5** Add linked vorticity and vortex-criterion views when §15.7 is available. Preserve the velocity association, derivative method and missing boundary support.
- **Done when.** A uniform flow produces straight tracks with known transit times. ([Details →](./roadmap_details/20_desktop_gui.md#gui-flow-exploration-and-transport))

### 20.42 Large models and progressive loading **XL** {#gui-large-models-and-progressive-loading}

- **State today.** `reliability.py` — DecimatedProxy and BoundedFrameCache provide building blocks.
- **Steps.**
  - **20.42.1** Show a pre-open estimate for geometry, connectivity, fields, GPU copies and transient caches.
  - **20.42.2** Display coarse geometry first with a persistent resolution badge. Refine visible blocks after camera motion and retain source IDs for precise picking.
  - **20.42.3** Prioritise the current frame over speculative reads.
  - **20.42.4** Run exact measurements, selections, reductions and exports against original data. Explain when a missing source prevents an exact answer.
  - **20.42.5** Add a reproducible benchmark panel for first image, interaction latency, peak memory and read volume.
- **Done when.** On a generated multi-block sequence, scrub backwards while reads complete out of order. ([Details →](./roadmap_details/20_desktop_gui.md#gui-large-models-and-progressive-loading))

### 20.43 Reusable workflows and guided automation **L** {#gui-reusable-workflows-and-guided-automation}

- **State today.** `ui/pipeline_graph_dock.py` — The command log, operation queue and pipeline graph capture individual steps.
- **Steps.**
  - **20.43.1** Promote selected commands into typed inputs, intermediate results and outputs. Replace hard-coded document names with explicit source roles.
  - **20.43.2** Provide a dependency preview, input validation and dry-run estimates.
  - **20.43.3** Add conditional branches for declared checks, per-part iteration and explicit stop or continue policies. Show the resolved execution order before a batch.
  - **20.43.4** Cache deterministic steps by input checksum, parameters and provider version. Expose why a cache entry is invalid and allow rerunning only downstream work.
  - **20.43.5** Export the supported subset as a headless recipe with test inputs and expected outputs. Report any steps that still need the desktop.
- **Done when.** Record a repair, mesh check and export on one part and replay it on ten fixtures. A bad input stops only its own branch and changing an export option leaves the meshing cache intact. ([Details →](./roadmap_details/20_desktop_gui.md#gui-reusable-workflows-and-guided-automation))

### 20.46 Native desktop installers, code signing, and update channels **M** {#gui-native-installers-and-signing}

- **State today.** `.github/workflows/cli.yml` packages the desktop GUI as a Linux `.AppImage`, macOS `.dmg` (`.app` bundle), and Windows standalone `.exe`, all unsigned and without OS package-manager manifests or delta-update metadata.
- **Steps.**
  - **20.46.1 Code signing and notarization.** Sign Windows `.exe` with Authenticode (or SignPath OSS) and sign/notarize the macOS `.app` and `.dmg` with Developer ID certificates in `cli.yml`.
  - **20.46.2 Package-manager manifests and update metadata.** Publish winget/Chocolatey manifests for Windows, Homebrew Cask for macOS `.dmg`, and `.zsync` update info for Linux `.AppImage` releases.
- **Done when.** Downloaded `.dmg` opens on macOS without Gatekeeper quarantine warnings, Windows SmartScreen recognizes the signed `.exe`, and `brew install --cask` / `winget install` resolve the tagged release. ([Details →](./roadmap_details/20_desktop_gui.md#gui-native-installers-and-signing))

---

## Non-goals and decisions taken {#non-goals-and-decisions-taken}

Decisions already taken (and their reopen conditions) live in [Non-goals and decisions taken](./roadmap_details/non_goals.md) so this page stays focused on open work.

---

## Suggested sequencing

Open work only; what shipped is in `CHANGELOG.md`.

1. **Correctness debts ([§1](#correctness-debts))** — the VTKHDF face-id check (1.2.1) first, since it ends silent damage in a few lines; then the VTK shared-face and four-array polyhedra (1.2.2, 1.2.3) and the Nastran free-format assertion (1.3), none of which waits on anything. Decoding the both-flags `.rst` records (1.1.2) needs a DPF Server and its example files, so it waits on 2.2.3's installation; the diagnostic dumper script and binary hypothesis test harness can be prepared in advance.
2. **Format reach ([§2](#format-reach))** — the checks against the vendor tools, as licences or files the tools wrote appear ([recording a run](#awaiting-a-licensed-run)). Unblocked depth work comes first: writing structured `vts`/`vtr`, EnSight `block` parts, and VTKHDF `StructuredGrid`/`RectilinearGrid` using the landed `detail/structured_grid.hpp` annotations (2.3.3, 2.3.7.1, 2.3.7.4), sizing binary MSH 4.1 verbatim sections (2.3.6.3), moving Elmer and MFEM parallel reads onto `detail/merge_by_global_id.hpp` (2.3.8.1), Exodus assemblies in the flat bindings (2.3.2.4), MOAB `tstt/sets` writing (2.3.10.2), and kernel-free STEP AP242 tessellated geometry with PMI tolerances (2.3.11). Of 2.4, upstream solver fixture checks (2.4.1, 2.4.2, 2.4.3, 2.4.5, 2.4.7, 2.4.8, 2.4.9) run alongside the three new interchange formats: VTK `.vtpd`/`.vtpc` composites (2.4.10), Eclipse/OPM `.grdecl`/`.egrid` corner-point grids (2.4.11), and AMReX block-structured AMR plotfiles (2.4.12).
3. **The OSS-Fuzz submission (3.1) and registration ([4.1](#ecosystem-reach))** — calendar-bound, so start them early. Among the registries, conda-forge (4.1.1), Blender (4.1.4) and the container image (4.1.8) need no decision; CRAN (4.1.2) and Julia (4.1.3) need the build question settled first. The dataset manager's thumbnails (4.6) can run beside them. The hosted MCP server's first steps (4.18.1 the image, 4.18.2 Glama, 4.18.3 the official registry) need no decision and go with them; the public endpoint (4.18.7) waits on its design pass.
4. **Quality and tooling ([§3](#quality-of-implementation))** — the two P1 items first, both for the next release: the wheel guard against the libstdc++ crash (3.34.3), and the Python floor with the 3.15 wheels (3.15.5). Then the C99 `meshioplusplus.h` filter and Clang-Tidy baseline paydown (3.5), structural decomposition of the remaining monoliths (`_core.cpp` and `js_bindings.cpp` in 3.17.3; `nastran_h5.cpp` in 3.24), C++ notebook execution (3.11.4), SonarCloud hotspot coverage confirmation (3.11.5), musllinux static-dep validation (3.15.2), cross-ISA float parity (3.27), the metamorphic property suite (3.26), per-file SPDX headers in an ABI-reviewed release (3.14.7), CodeQL branch-protection promotion (3.10), release artifact smoke expansion (3.34), mesh-backend digest classification (3.28), and the `safec++ -fsyntax-only` compile-time memory-safety spike (3.30).
5. **Performance ([§5](#performance))** — profile CAD meshing (5.39.1) before attributing the boundary-layer row (5.43.2). Measure point batches (5.43.3) independently. Separate tracing from drawing before changing the renderer (5.45). Recheck interpolation and topology memory at L/XL (5.30, 5.32). For octree meshing and volume adaptation, take the cheapest large wins first: the envelope existence query and sample deduplication (5.51.1, 5.51.2) and the octree optimizer's direct flip passes (5.46.2); then the rest of 5.46 to 5.53, with the octree prepare (5.47) and stuffing (5.48) before the repair passes (5.49) and hex outputs (5.50), and the shared flip kernels (5.53) before serial tet sweeps (5.35). The output-changing decisions (5.55) come last, once the byte-identical items have been measured. ASCII parsing (5.38) and the remaining octree allocations (5.39.2) follow. Re-record both gates after digest parity. Wheel runtime checks (5.2), `wasm64` (5.13) and streaming writes (5.16) follow.
6. **Split Python packages on Windows ([4.7](#ecosystem-reach)) and the CLI plugins (4.8)** — weigh the C-ABI plugin contract (4.19) alongside the static-runtime measurement (4.8.1.2), since a C99 plugin boundary resolves both the static Linux CLI and the Windows `/MT` CLI (4.7.2) in one design; the MSVC library recipe (4.7.1) is independent.
7. **Bindings, physics-ML, and front ends** — Zero-copy Arrow C Data Interface (4.20) first, because it serves Python, C, C++, R, Julia and Rust at once and feeds the native multi-scale physics-ML graph builder (4.21); then interop phase 2 (4.3), solver adapters (4.16), the Jupyter widget (4.12), out-of-core 3D Tiles viewer LOD streaming (4.22, paired with 2.3.9.8 and 5.13), IDE pipeline schema registration (4.25), and the PyVista round-trip matrix (4.24).
8. **The chatbot (4.4) and the embeddable MCP server (4.9)** — the schema generator (4.4.2) first, since both need it; then 4.9's design pass before any native code, since it decides whether the Python server's sandbox and sanitizer move into the core.
9. **SonarCloud findings ([§7](#sonarcloud-findings)) and reader limits ([§12](#provenance-remote))** — confirm the 45 fixes and the coverage path on the next `master` scan (7.1, 7.2), make the quality and duplication gates required (7.4), add the viewer's embedded-page rebuild check (7.3), and complete the per-reader resource-limit table and decompression-ratio guards (12.4); the checksummed remote read cache (12.5) after them.
10. **Math on meshes ([§15](#math-on-meshes))** — the three missing pieces of `vortex_criteria` (15.7: Δ, enstrophy and wall shear on `Side` regions; Q and λ₂ already ship in `gradient`) and `ErrorMethod::Spr` with Hessian-metric adaptation (15.10) first (smallest surface, immediate CFD/FEM payoff); then streaming `sequence_pod` / `sequence_dmd` over `TimeSeries` (15.8), `vector_field_topology` over `streamlines` (15.9), non-conforming `mortar_interface` CSR coupling operators (15.11), and DEC Hodge star / Helmholtz–Hodge operators (15.12).
11. **Curved, hex-dominant, and swept mesh processing ([§16](#curved-hex-swept))** — 3-D rail sweeping with parallel-transport frames and multi-section lofting (16.2) and quad cleanup / hex sheet pillowing (16.4) need no ABI design pass beyond Checklist O; `untangle_curved` over Bernstein–Bézier Jacobian bounds (16.1, unblocking curved `mesh_cad_surface` elements and curved `boundary_layer`) and topological `sweep_hex` / Cooper submapping (16.3) start with their design passes.
12. **Intrinsic geometry, reconstruction, and deformation ([§17](#intrinsic-reconstruction-deformation))** — `deform_arap` and `deform_cage` reusing `CsrLdlt` (17.3) first, then SLIM flip-free UV parameterization with parallel chart solves (17.4), and adaptive-octree Screened Poisson + interpolatory Ball-Pivoting surface reconstruction (17.2).
13. **Educational animation ([§13](#manim))** — the frame-stability and version check of 13.6.2 first, since every later step is rendered in CI or not at all, and the decisions of 13.1 with it; then the payload (13.2), which needs no manim, and `to_manim` with the helpers (13.3.1, 13.3.2) on top. The animations (13.4) are written as the pilot episode (13.5.1) asks for them, not ahead of it; the remaining episodes follow in the table's order, each alone. Independent of every other section, so it runs beside any of the above.
14. **The paper ([§14](#paper))** — the decisions (14.1) at once, because consent, endorsement and a venue's policy on AI assistance are calendar-bound and the last can change what kind of paper is possible; the claims table and the attribution (14.2.1, 14.2.2) next, since they say what the experiments must show; the bibliography (14.3) and the build (14.6) can start the same day. The experiments (14.4) are run once, at the release 14.1.7 fixes, after which the generated numbers (14.5.3) are frozen at that tag. Posting (14.7.2) is an author's act.
15. **[Native GUI and desktop engineering review](#desktop-review)** — wire remaining Qt/VTK viewport overlays for CAD revision review (20.2), boundary coverage (20.3), layered scenes (20.6), and precise selection (20.10), expand interactive CAD/mesh/solver workflows (20.12–20.34, 20.42–20.43), and add signed native installers and update channels (20.46).

### Dependency overview

An arrow means the item on the right needs the one on the left. Numbers are this file's.

```
20.10 picking ──► 20.12 sketch planes ──► 20.13 constraints ──► 20.14 feature dependencies
20.19 sizing + 20.21 layers ──► 20.23 acceptance cycles on a channel
20.24 problem schema ──► 20.30 deck inspection ──► 20.31 run graph ──► 20.32 design studies
2.2.3 Ansys DPF Server ──► 1.1.2 decode both-sparse .rst records
2.3.8.1 Elmer/MFEM on merge_by_global_id ──► 2.3.8.2 Nemesis writer     2.3.7.1 VTKHDF structured write ──► 2.3.7.5 temporal composites
7.1 clean reliability and security ratings ──► 7.4 required gates     3.17.3 compile-time trace ──► 3.24 monolith splits
4.19 C-ABI plugin contract ──► 4.7.2 Windows static-CLI plugins, 4.8.1, 4.8.2
4.20 Arrow C Data Interface ──► 4.21 native multiscale ML graph builder     2.3.9.8 glTF wheels + 5.13 wasm64 ──► 4.22 viewer 3D Tiles LOD
5.53 shared flip kernels ──► 5.35 remaining serial tet passes     5.48.3 bounded skin queries ──► 5.50.3 hex projector     5.51.5 collapse stamps ──► 5.55 dirty-region schedule     5.30..5.53 alloc & peak-RSS cleanups ──► re-recorded allocs_S.csv / instructions_S.csv
4.18.1 MCP image ──► 4.18.2 Glama, 4.18.3 official registry ──► 4.18.4 directories     4.1.8 container image ──► 4.18.1 ──► 4.18.7 public endpoint     4.9 native server in WASM ──► a Cloudflare Worker (4.18.7)
4.3 DOLFINx ──► 4.16 solver adapters                      3.34 release smoke matrix ──► 20.46 signed desktop installers
15.12 DEC Hodge star ──► 15.7 vortex_criteria / 15.9 vector_field_topology     16.3 sweep_hex ──► 16.4 pillow_hex boundary sheets
16.1 untangle_curved ──► curved mesh_cad_surface & curved boundary_layer
13.6.2 frame stability and versions ──► 13.4's frame tests, 13.5     13.2 payload ──► 13.3.1 to_manim ──► 13.3.2 helpers ──► 13.4 ──► 13.5.1 pilot ──► 13.5.2 to 13.5.12     13.6.4 measurements ──► 13.2.5 max_faces, 13.3.6
14.1 decisions ──► everything in §14     14.2.1 claims ──► 14.4 experiments ──► 14.5 figures and numbers ──► 14.7
4.1.8 container image ──► 14.4.5 (the reviewer's container)
13.5 episodes ──► 14.5.4 gallery (optional)     4.1 registries ──► 14.2.3's availability section (optional)
```

### Milestones

By theme, not by version number: the project bumps its major version on an ABI change, so a version here would be a guess.

| Milestone | Content | Exit criterion |
| --- | --- | --- |
| Format depth and new domains | 1.1.2, 1.2, 1.3, 2.3.1 to 2.3.11, 2.4.9 to 2.4.12 | `cgnscheck`, `exodiff`, `mbsize` and `checkMesh` clean on written files; `.vtpc`, `.grdecl`/`.egrid`, AMReX and STEP AP242 tessellated round-trip in both engines |
| Quality and soundness gates | 3.5, 3.26, 3.27, 3.28, 3.34, 7.1, 7.2, 7.4, 3.11.5 | SonarCloud quality gate green (A/A); metamorphic suite green across all operations; tier S digests equal across `MESHIO`, `NATIVE` and `KRATOS`; full release smoke matrix green |
| Performance and allocation ratchet | 5.30 to 5.55 | `interpolate_cells` XL under 30 s, `boundary_layer` below 5,000 allocations, bounded distance scratch and half the WKT and volume-decimation allocations with unchanged digests; `adapt_volume` 30% and `octree_mesh_tet` 15% fewer instructions with identical digests |
| A portable binary surface | 4.19, 4.7, 4.8 | pure-C99 plugin loads into static Linux and Windows `/MT` CLIs; Windows core wheels carry native HDF5/netCDF |
| Large data and physics-ML | 2.3.7.5, 4.20, 4.21, 4.22, 5.16, 12.4, 12.5 | Arrow C Data zero-copy verified; `multiscale_graph` feeds PyG/DLPack zero-copy; a 10⁸-cell streamed write stays under its memory bound; all readers pass decompression-bomb caps |
| Math and reduced-order analysis | 15.7 to 15.12 | `vortex_criteria`, streaming `sequence_pod`/`sequence_dmd`, `vector_field_topology`, `ErrorMethod::Spr`, `mortar_interface` and DEC operators match analytical/VTK references |
| Curved, hex and swept meshes | 16.1 to 16.4 | `untangle_curved` eliminates inverted curved elements on the CAD corpus (`order=2`); `sweep_path`, `loft`, `sweep_hex` and `pillow_hex` produce positive-Jacobian volume blocks |
| Intrinsic geometry and deformation | 17.2 to 17.4 | Screened Poisson, BPA, `deform_arap`/`deform_cage` and SLIM UV parameterization pass parity and injectivity gates. |
| Mesh generators | 23.8, 23.11 to 23.17 | no cell of non-positive volume at a cleaved interface; the native tetrahedra refuse no surface of the Thingi10K sample for a limit of their own; Voronoi cells pass `check_conformity` |
| Desktop engineering review | 20.2, 20.3, 20.6, 20.9 to 20.36, 20.42, 20.43, 20.46 | Full Qt/VTK viewport integration for review workflows, large-model budgets, and signed native desktop installers (`.AppImage`, `.dmg`, `.exe`) |
| Reach and outreach | 4.1, 4.16, 4.24, 4.25, 13.1 to 13.6, 14.1 to 14.7 | a Poisson solve per landed solver adapter; SchemaStore pipeline validation; pilot episode embedded on the docs site; arXiv identifier in `CITATION.cff` with tier S numbers reproducible from the tag |

### Specification index

Full format and standard bibliography lives in [Specification index](./roadmap_details/spec_index.md).

## 23. Mesh generation {#mesh-generation}

Full context, code anchors, and probes: [23_mesh_generation.md](./roadmap_details/23_mesh_generation.md).

### 23.8 Voronoi polyhedra (`tet_to_poly(dual="voronoi")`) **L** {#voronoi-polyhedra}

- **State today.** `tet_to_poly` builds the median dual, whose interior faces are not planar in general. The [design](./voronoi_plan.md) compares clipping Voronoi cells at the skin with VoroCrust and recommends clipping; `detail/dt3d.hpp` gives the Delaunay tetrahedra it starts from.
- **Steps.**
  - **23.8.1** Interior cells from the Delaunay tetrahedra of the mesh's vertices, with exact ties merged. **S**
  - **23.8.2** Clip the cells that reach the skin, by exact predicates on circumcentres. **L**
  - **23.8.3** Split cells in several parts, and report the cells that are not convex and the angle between each face and the line of its centres. **M**
  - **23.8.4** Collapse short edges, off by default. **S**
- **Done when.** `check_conformity` is clean, the volume equals the tetrahedra's to rounding, and every face without a collapse is orthogonal to its centres' line to rounding, on the shapes of `104_meshing_strategies.ipynb`. ([Details →](./roadmap_details/23_mesh_generation.md#voronoi-polyhedra))

### 23.11 `octree_mesh`: positive cells between cleaved, graded hexahedra **M** {#hex-graded-cleaving}

- **State today.** `output="hex"` with `hex_grading="graded"` and `conformity="cleaving"` can leave cells of no volume at an interface with corners: 6 on a cube of side 1 in a ball of radius 1 at `min_size=0.1`. A warning counts them, and the uniform grid gives none.
- **Steps.**
  - **23.11.1** Find which layer the cells belong to (the pillow of the interface, or the dual cells between two levels), with the 6 as a test. **S**
  - **23.11.2** Let the retry on another grid (`hex_retries`) see the corners at interfaces, and refine around them. **M**
- **Done when.** The cube in the ball and the nested shapes of the tests have no cell of non-positive volume, and hexahedra without interfaces keep their digests. ([Details →](./roadmap_details/23_mesh_generation.md#hex-graded-cleaving))

### 23.12 `octree_mesh`: hexahedra that stay poor on every grid **L** {#hex-connectivity}

- **State today.** `hex_retries` tries other grids while a corner's scaled Jacobian is below 0.2. Some shapes stay below it: the Stanford bunny graded at `min_size=2` ends at 0.129 after four retries, and a cylinder graded at 0.027 stays below even with eight. The grid's connectivity holds them, not the fit ([measured](./octree_mesh.md#measured-and-parked)).
- **Steps.**
  - **23.12.1** Measure on those two shapes what a sheet inserted through the bad cells gives. **M**
  - **23.12.2** Compare with the MCHex templates, and keep the one with the higher least corner at the same cell count. **M**
- **Done when.** Both shapes pass 0.2 without a global refinement, or the measurement is written under *Measured and parked*. ([Details →](./roadmap_details/23_mesh_generation.md#hex-connectivity))

### 23.13 The angle bound where the outside or an interface is kept **M** {#stuffing-bound-both-sides}

- **State today.** A tetrahedron with all four vertices on the skin can miss the angle bound. Under uniform grading it is left out, but with `keep_outside=True` or `conformity="cleaving"` it has to stay in the mesh, and `guarantee_applies` is false.
- **Steps.**
  - **23.13.1** Keep one of the four vertices off the skin, by refusing the warp that completes such a tetrahedron, and see whether the cut it leaves keeps the bound. **S**
  - **23.13.2** Otherwise remove it by a flip with its neighbours, in one fixed order. **M**
- **Done when.** 240 random closed shapes with the outside kept stay between 10.7 and 164.8 degrees where no warp is refused, and the default output keeps its digests. ([Details →](./roadmap_details/23_mesh_generation.md#stuffing-bound-both-sides))

### 23.14 `remesh_volume`: `stuffing` as the default, and shells inside others **S** {#remesh-volume-default}

- **State today.** `method="cut"` stays the default so that released output does not move, although `method="stuffing"` has bounded angles and a manifold boundary. With either, a shell inside another one that faces outwards leaves a gap around itself, half way to the outer shell, because the sign comes from the nearest triangle.
- **Steps.**
  - **23.14.1** Make `stuffing` the default in a major release, with a **Breaking:** line. **S**
  - **23.14.2** Leave out a shell that bounds nothing, as `octree_mesh` does (`octm_drop_buried_shells`, moved to `detail/`), or refuse it by name. **S**
- **Done when.** The default has bounded angles on every binding, and a box in a box gives the volume of the outer box. ([Details →](./roadmap_details/23_mesh_generation.md#remesh-volume-default))

### 23.15 Native tetrahedra: the surfaces still refused, and the flat cells **L** {#native-tetrahedra-limits}

- **State today.** `tetrahedralize(backend="native")` meshes 204 of the 300 surfaces of the Thingi10K sample. Of the 96 it refuses, 63 cross themselves, 29 are not closed, manifold and oriented, and 4 (135077, 186559, 518035, 1504272) reach its own limits. 106 of the 204 meshes hold a tetrahedron flatter than 0.01 degrees, and TetGen is several times faster ([gate](./tetrahedralize_native_plan.md#the-gate)).
- **Steps.**
  - **23.15.1** Mesh the four, mostly fans of several hundred needles, or say sooner that they are refused. **M**
  - **23.15.2** An opt-in that runs `resolve_self_intersections` on a surface that crosses itself first, and reports that the skin changed. **M**
  - **23.15.3** Count how many of the flat tetrahedra the surface's own triangles force, and remove the others. **M**
  - **23.15.4** Profile the recovery and the insertion of the inner points on the ten slowest models. **M**
- **Done when.** The weekly sample shows no refusal for the mesher's own limits, a flat tetrahedron is left only where the surface forces it, and the median time on the models both mesh is at most twice that of TetGen (0.4 s against 0.12 s today). ([Details →](./roadmap_details/23_mesh_generation.md#native-tetrahedra-limits))

### 23.16 `adapt_surface`: speed, and sheets that touch **M** {#adapt-surface-speed}

- **State today.** It costs 1 to 12 times the time of `mmgs` (23 s against 2 s on the bunny), since every edit asks for the distance both ways, and every pass is serial. Two sheets closer than twice `hausd` may end up crossing, which only [`find_intersections`](./find_intersections.md) tells.
- **Steps.**
  - **23.16.1** Reject an edit by a bound on its distance before the exact query, as 5.51 plans for `adapt_volume`, in one shared helper. **M**
  - **23.16.2** An opt-in check that refuses an edit whose triangles cross others. **M**
- **Done when.** The bunny takes at most a third of the time with the same digest, and two sheets one `hausd` apart come out without a crossing under the option. ([Details →](./roadmap_details/23_mesh_generation.md#adapt-surface-speed))

### 23.17 Dual contouring: creases, and faces that cross **M** {#dual-contouring-creases}

- **State today.** `isosurface(method="dual")` finds the crossings by linear interpolation along each edge. A field with a crease is not linear there, so the corners of a cube are missed by up to 0.017 even with the exact gradient. Where one cell holds a corner sharper than itself, faces can pass through each other.
- **Steps.**
  - **23.17.1** Place each crossing from the values and the gradients at both ends of its edge when `gradient` is given. **S**
  - **23.17.2** Find the crossing faces, and pull their vertices back to the crossings' mean until none is left, counted in the report. **M**
- **Done when.** The turned cube at n = 48 is met within 1e-3 with its gradient, and `find_intersections` finds nothing on the shapes of the tests. ([Details →](./roadmap_details/23_mesh_generation.md#dual-contouring-creases))
