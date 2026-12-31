<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 2. Format reach {#format-reach}

*Admission: a format a simulation or physics-ML workflow actually exchanges; a shipped format's missing half is not a roadmap item, because every registered format reads and writes ([decisions](#non-goals-and-decisions-taken)). "Exchanges" means a file that crosses a tool boundary in a real pipeline (mesher → solver, solver → post-processor, solver → training set), not a format that merely exists. Every item names the consumer on the other side of the file.*

Sizes: **S** ≈ days, **M** ≈ two weeks, **L** ≈ a month or more, including tests, docs page and CLI wiring. They assume a new format reuses the shared components rather than growing its own: the card tokenizer (`detail/keyword_card.hpp`), the [node-ordering registry](../node_ordering.md), the Fortran record reader (`detail/fortran_records.hpp`) and the directory sniffing that sequence globs share.

Link legend: unmarked links were opened or returned by a search while this section was written (September 2026; the specification index and its bibliographic entries were re-checked by search on 10 December 2026); links marked † are quoted from memory and must be checked before relying on them. Vendor documentation portals move often — when a link is dead, search the document title.

---

Every format this section queued is read and written. What they still lack is a check against a run of the vendor tool, listed under [Awaiting a licensed run](#awaiting-a-licensed-run): take each as soon as a licence, or a file the tool wrote, is in hand.

### Considered, not queued

- **Graphics, CAD, VFX or lab-specific rather than simulation interchange:** X3D, VRML, Alembic, Silo, FBX, COLLADA, AMF, BYU, Rhino `.3dm`, Parasolid, OpenCASCADE `.brep`. DXF, once listed here, was reopened for sketches and outlines measured from a scan and ships as a drawing format ([DXF](../formats/dxf.md)); 3MF, E57, LAS/LAZ, OpenVDB and OBJ materials, listed here until November 2026, were reopened the same way, because the operations that produce or consume them have shipped since (2.4.5 to 2.4.8).
- **Building and city models, and GIS vector layers:** IFC, CityGML and CityJSON, GeoJSON, Shapefile, GeoPackage. Their consumers want semantics (storeys, attributes, layers) a `Mesh` does not carry, and GDAL and IfcOpenShell serve them; [WKT](../formats/wkt.md) stays the one geometry exchange. Revisit if georeferenced meshes ([units and CRS](../units.md)) become a workflow.
- **Medical image volumes:** NIfTI, NRRD and DICOM are voxel images, not meshes; an array from nibabel or SimpleITK reaches [`isosurface`](../isosurface.md) through `grid` today. The surface formats of the same pipelines are 2.4.4.
- **Closed CFD databases:** STAR-CCM+ `.ccm` (libccmio is not redistributable) and `.sim`; FUN3D and FAST grids beyond what [UGRID](../formats/ugrid.md) already reads.
- **Closed FEM databases with no route worth shipping:** Altair `.h3d` (undisclosed format, SDK not redistributable — Altair's own advice for OpenRadioss is ANIM → VTK, see the [OpenRadioss discussion](https://github.com/orgs/OpenRadioss/discussions/552)); HyperMesh `.hm`; Abaqus `.sim`.
- **No native format to implement:** deal.II (reads and writes UCD, VTK, Gmsh, Abaqus, Exodus — all reachable today); MOOSE (Exodus).
- **Nastran OP4 matrices and punch `.pch`:** matrix and card dumps, not mesh/field exchange; pyNastran serves them.
- **Non-MSC Nastran HDF5 dialects:** incompatible schemas; revisit with a file in hand.
- **Partitioning niche:** gmsh `$PartitionedEntities` (Kratos partitions through MDPA).
- **CalculiX `.dat` print files:** `frd.read_dat` stays a Python helper that returns a list of table dictionaries; it is not a `Mesh`, it has no writer, and `.dat` already belongs to Tecplot and Marc ([CalculiX results](../formats/frd.md)).
- **Operators, not formats** (listed only because they came up in the same review): mesh duals other than the tetrahedral median dual (now [`tet_to_poly`](../tet_poly.md)). ICP registration, the cylindrical and spherical transforms and the shell completions, listed here with them, shipped as [`register_rigid`](../registration.md), [`convert_coordinates`](../coordinates.md) and `meshioplusplus completion`.

Revisit any of them when a consumer asks with a file in hand — a real deck or result file, the tool version that wrote it, and the tool that needs the converted output.

### 2.1 Open verification items before coding

#### 2.1.1 Every link and call marked † or taken from a reference

- **State today.** The bibliographic entries of the specification index were re-checked by search on 10 December 2026 (see its legend). Still marked †: the vendor and project documentation portals (docs.vtk.org class pages, gmsh.info, cgns.github.io, SEACAS, openfoam.com, MOAB and DAGMC, nek5000, cax-if.org, opm-project.org, AMReX, Khronos, OpenUSD, Conduit/Catalyst/Ascent, ADIOS2/Fides, Zarr, Arrow, W3C, cppreference, ManimCommunity and ManimGL, arXiv and journal policies, CFF, MSC, ACM CCS, Creative Commons), none of which the CI sandbox can reach, and the two vendor calls named below.
- **Where they are.** Verified earlier: all twelve DOIs in [mesh generation's further reading](../mesh_cad.md#further-reading), WCAG 2.2 SC 2.3.1 in `doc/tui.md`, and the §2 upstream licence claims (VTK, SEACAS, PyFR and Nek5000 `BSD-3-Clause`, PyFluent `MIT`, OpenVDB and NanoVDB `Apache-2.0` since v12.0.0). Marked † inside items today: 2.3.1, 2.3.6.3, 2.3.7.5, 2.3.11, 2.4.5, 4.15, 4.16, 4.17, 4.20, §13 (ManimCommunity API claims), §14 (arXiv, JOSS and journal policies), 15 (the *Math on Meshes* post), and the specification index.
- **Blocker.** The two vendor calls require licensed Femap 2301+ on Windows (2.2.4) and Tecplot 360 2023+ (2.2.5); the §14 arXiv/JOSS items are submission-time checks.
- **Steps.**
  - **2.1.1.1 Open the portal links in a browser.** For each † row of the [specification index](#specification-index), open the link, remove the † if the page says what the row claims, correct the link if it moved, and keep the † otherwise. Close the row-by-row list in the same commit that edits the table. **S**
  - **2.1.1.2 Re-check the policy rows at submission time.** The arXiv, JOSS and journal rows of §14 change; they are checked when 14.7 starts, not before.
  - **2.1.1.3 Close the two vendor calls with 2.2.4 and 2.2.5.** `femap.feFileWriteNeutral(` in `contrib/femap/export_neutral.py` and `$!READDATASET` in `contrib/tecplot/szplt_to_plt.mcr` are confirmed by those licensed runs.
- **Done when.** `grep -rn "†" doc` returns only the legends. **S**

### 2.2 Awaiting a licensed run {#awaiting-a-licensed-run}

Checks that need the vendor tool itself, or a file it wrote that no public source has. Each reader works from the vendor's documentation and every public file found (September 2026); what remains is one probe per line. The procedure is the same for all of them, so it is stated once.

**Recording a run.**

1. Run the probe the item names, on the vendor version it names or a later one.
2. If the run produces a file worth keeping and its licence allows redistribution: put it under `tests/python/meshes/<format>/` with a `README.md` in the form of `tests/python/meshes/szplt/README.md` (a `<!--pytest-codeblocks:skipfile-->` first line, who wrote the file with which tool and version, a table of files, the licence), add the directory's rule to `.gitattributes` (`filter=lfs` for large binaries as for `nastran_op2/*.op2`, or `binary -filter` to keep small ones out of LFS as for `frd` and `szplt`), and add a paragraph to the comment block at the top of `CITATION.cff` (source, copyright, licence, "redistributed unmodified") and a line to `CHANGELOG.md`. A file that cannot be redistributed is described on the page, with its hash, and a reference `.npz` of what the vendor tool reads from it is frozen by a `tools/gen_<format>_reference.py` in the pattern of `tools/gen_vtx_reference.py`.
3. Turn the stand-in test into a real one beside it (the table names both), skipped when the fixture is absent, never deleted: the stand-in still guards the script's calls.
4. Write the vendor version and the date into the page section the table names; where the table says *add*, create a `## Checked against` section as [Abaqus `.odb`](../routes/abaqus_odb.md) has.
5. Fix what the run finds in both engines, with the minimized input as a fuzz regression if it was a crash, then remove the item here and its clause in the [non-goals](#non-goals-and-decisions-taken)' *facts of the format* if the run turned a fact into a feature.

The [vendor-runtime routes](../vendor_routes.md) of v16.13.0 are tested against stand-ins of the vendor APIs only (`tests/python/test_contrib_routes.py`, run by the `optional-readers` job of `ci.yml`). Each needs one recorded run; what to install for it:

- **Blocker.** All 19 probes (2.2.1–2.2.19) require commercial vendor licences, vendor-only binary files not publicly redistributable, or external post-processor binaries (`abaqus python`, Marc/Mentat PyPost, Ansys DPF Server, Windows Femap, Tecplot 360/`preplot`, ANSA/HyperMesh, OpenRadioss `anim_to_vtk`, LS-PrePost, Patran/Simcenter, Ansys Fluent, `cgx -b`, `febio4`, or ParaView's `ADIOS2VTXReader` / DOLFINx). Locally, all route wrappers are verified with stand-ins (`pytest tests/python/test_contrib_routes.py -v`).

- **2.2.1 Abaqus `.odb`.** Abaqus 2020 or later (its `abaqus python`, whose bundled numpy the script needs; 2023 and before run Python 2.7, 2024 and later Python 3). Run `contrib/abaqus_odb/odb_to_vtu.py` on a job with shells, C3D20R and an assembly-level set, and compare its nodal `U` and centroidal `S` against the same job's `.fil` read natively ([route](../routes/abaqus_odb.md)).
- **2.2.2 Marc `.t16`.** Marc/Mentat 2020 or later with PyPost (`py_post`, run with Mentat's Python). Run `contrib/marc_t16/t16_to_vtu.py` on a job that writes both `.t16` and `.t19`, and compare against the `.t19` read natively; confirm that post file position 0 holds the model ([route](../routes/marc_t16.md)).
- **2.2.3 Ansys results via PyDPF.** A DPF Server (Ansys 2021 R1 or later, or the standalone DPF Server 2024 R2 or later) and `pip install ansys-dpf-core pyvista meshioplusplus[h5py]`. Run `contrib/ansys_dpf/rst_to_vtkhdf.py` on a structural `.rst` and compare against the native `.rst` reader; then on a `/FCOMP,RST,1` file, which the native reader refuses ([route](../routes/ansys_dpf.md)).
- **2.2.4 Femap `.modfem`.** Femap 2301 or later on Windows, and `pip install pywin32`. Run `contrib/femap/export_neutral.py`, check `feFileWriteNeutral`'s argument list against that version's API help, and read the neutral file back ([route](../routes/femap_modfem.md)).
- **2.2.5 Tecplot `.szplt`.** Tecplot 360 2023 or later, and `pip install pytecplot`. Save a data set as `.szplt` and as `.plt` from Tecplot itself and read both (the TecIO-backed reader against the native one); run `contrib/tecplot/szplt_to_plt.py` and the macro `contrib/tecplot/szplt_to_plt.mcr`; and point `MESHIOPLUSPLUS_TECIO_LIBRARY` at Tecplot's own shared `libtecio` for the ctypes reader ([route](../routes/tecplot_szplt.md)). Also open in Tecplot 360 a file meshio++ wrote with single-precision, 16-bit and byte variables and one with partitioned zones; and, with a TecIO newer than 2018.3 (which refuses to write polygon and polyhedral zones in an SZL file), write such a zone, read it back, and check the written face map against Tecplot's reading, which would turn the refusal of those zones into a reader and a writer.

The readers:

- **2.2.6 Tecplot.** A `.plt` written by `preplot` from the ASCII fixtures (`#!TDV112`), read identically to its `.dat`, and the `.plt` meshio++ now writes opened in Tecplot or checked by `preplot`; binary files of versions 100–105 and 109–111, of which no sample was found (the VisIt suite covers 71, 75, 106–108).
- **2.2.7 Femap.** Element (404) and group (408) records written by Femap 10 and by 12 or later (the public 2401 files hold none); the slot layout of the 13-node pyramid (topology 19); a file meshio++ writes, a multi-set series included, imported into Femap.
- **2.2.8 Patran.** A neutral file exported by ANSA or HyperMesh.
- **2.2.9 Abaqus `.fil`.** A binary run with shells and C3D20R, checked against its `.dat` printout (the truss run TenBarArea is checked), with `ip_to_points` on a C3D8 run checked against the printout's nodal averages; a binary file of a single-precision build (4-byte words), of which no layout description or sample was found, which decides whether the reader and the writer take that width; and a file meshio++ writes, opened in Abaqus.
- **2.2.10 Radioss.** Animation files of the layouts before OpenRadioss (magic numbers `0x5426` to `0x542B`): neither OpenRadioss's tools nor its readers document them. The 16-bit encoding of the nodal normals (the writer leaves them zero: `anim_to_vtk` ignores them and the encoding is undocumented), and a run of OpenRadioss's `anim_to_vtk` on a file meshio++ wrote, time-history lists included.
- **2.2.11 Marc.** A run of Marc itself, including on a deck or a `.t19` post file (a remeshing series included) meshio++ writes (`SIZING`'s fields, one type per `ELEMENTS` line, and the shell and plane-strain default types follow Volume C and Mentat's decks); post files before revision 9 (Marc K7 and earlier, Volume D 2000's PLDUMP layout); Volume A's edge and face numbering, to map edge and face sets (kept as `(cell, number)` field data) onto facets, which also decides whether side regions can be written to decks and post files; the binary `.t16`, read or written natively, which needs Volume D's PLDUMP description of it or a sample file (today it is read only through Marc's PyPost, by the [route](../routes/marc_t16.md)).
- **2.2.12 Ansys `.rst`.** A file written with `/FCOMP,RST,1` or higher (zlib records): `detail/zlib_inflate` is ready, the record framing needs a sample. A harmonic (complex) result file, which no public sample or open reader covers (pymapdl-reader takes cyclic mode pairs only and only DPF reads complex sets), so complex results are neither read nor written; and a file meshio++ writes with element rotations and nodal coordinate systems, read by DPF (pymapdl-reader applies the three nodal rotations in the opposite order, so it agrees only on single-axis angles).
- **2.2.13 LS-DYNA.** A family from LS-DYNA with adaptive remeshing (`NADAPT`), the `d3thdt` time-history database, the cubic and bubble solids (21P, 15T, 20T, 40P, 64), airbag particles and rigid roads (read and written from the manual and lasso-python only: the airbag variable names of a real file, and rigid roads with the full rigid-body velocities, `NDIM = 9`, which the writer leaves out), a real `d3part`, thick shells, and the whole reader against LS-PrePost, with the families and `binout` files (links included) meshio++ writes opened there; whether LS-DYNA writes a ten-node solid's extra nodes once or twice.
- **2.2.14 Nastran OP2.** Random element tables, complex SORT2 nodal tables, CBUSH and CGAP forces, CBUSH real stresses, and NX's solid types 300–303 (read from pyNastran's layouts; no sample). Files meshio++ writes, opened in Femap, Patran or an NX/Simcenter post-processor: the writer produces the MSC dialect only, and the element tables it writes beyond pyNastran's reach (the SORT1 PSD, CRM and ATO random tables, the complex layouts pyNastran does not read) follow the reader's layouts.
- **2.2.15 CalculiX `frd`.** `cgx -b` (CalculiX GraphiX) reading a binary file meshio++ writes; `ccx2paraview` parses the ASCII layout only, so no open tool checks the binary variant beyond meshio++'s own reader and the binary files `ccx` wrote.
- **2.2.16 FEBio `.xplt`.** FEBio Studio or `febio4` opening a file meshio++ wrote: the remeshed series (a mesh section per remeshed step), surfaces with per-surface-node variables, and the compressed states.
- **2.2.17 Nastran HDF5.** MSC's own post-processors (Patran, Simcenter) reading a file meshio++ wrote: its tables follow the column sets of the six MSC Nastran 2020 files, but the `CBUSH`, `CGAP`, `CMASS` and `CONM1` element tables and the `MAT5`, `MAT8`, `MAT9`, `PBARL`, `PBEAML` and `PCOMPG` tables have no sample, so they are not written; a file with them would add them.
- **2.2.18 DOLFINx VTX.** ParaView's `ADIOS2VTXReader` (`tools/gen_vtx_reference.py` drives it) and DOLFINx reading a file meshio++ wrote with several cell types or parts (one block per type and part, with `meshio.shared_points`): both read one cell type per file, so this is meshio++'s own extension of the layout; and a `VTXMeshPolicy.reuse` file (ParaView 6.1 aborts on every step after the first of DOLFINx's own).
- **2.2.19 Fluent.** Fluent opening the `.cas`/`.dat` and `.cas.h5`/`.dat.h5` pairs meshio++ writes (`file/read-case-data`), from a solution of its own and from an OpenFOAM one: whether the settings a written case leaves empty get their defaults, and whether an array of a name Fluent does not know is skipped. VTK's two Fluent readers check the layout today.

Where each run lands (sources are under `src/cpp/src/formats/` with a twin under `src/python/meshioplusplus/<format>/`; tests under `tests/python/` and `tests/cpp/`):

| Item | Script or reader | Version recorded in | Stand-in or existing test |
| --- | --- | --- | --- |
| 2.2.1 | `contrib/abaqus_odb/odb_to_vtu.py` (with `contrib/common/mio_vtu_series.py`) | [route](../routes/abaqus_odb.md) *Checked against* | `test_contrib_routes.py::test_abaqus_odb_route`, `::test_abaqus_element_table`; compare with `test_abaqus_fil.py` |
| 2.2.2 | `contrib/marc_t16/t16_to_vtu.py` | [route](../routes/marc_t16.md) *Checked against* | `::test_marc_t16_route` (the `_PyPost` stand-in) |
| 2.2.3 | `contrib/ansys_dpf/rst_to_vtkhdf.py` | [route](../routes/ansys_dpf.md) *Checked against* | `::test_ansys_dpf_route` |
| 2.2.4 | `contrib/femap/export_neutral.py` | [route](../routes/femap_modfem.md): *add* the section | `::test_femap_route_calls` |
| 2.2.5 | `contrib/tecplot/szplt_to_plt.py` and `.mcr`; TecIO paths of `tecplot.cpp` | [route](../routes/tecplot_szplt.md): *add* the section; [szplt](../formats/szplt.md) | `::test_tecplot_route_calls`; `test_szplt.py`, `test_szplt.cpp` |
| 2.2.6 | `tecplot.cpp` | [Tecplot](../formats/tecplot.md) *Older versions* | `test_tecplot_plt.py`, `test_tecplot_plt.cpp`; `tools/gen_tecplot_plt_fixtures.py` |
| 2.2.7 | `femap.cpp` | [Femap](../formats/femap.md) *Verification* | `test_femap.py`, `test_femap.cpp`; `tools/gen_femap_fixtures.py` |
| 2.2.8 | `patran.cpp` | [Patran](../formats/patran.md): *add* a *Verification* section | `test_patran.py` |
| 2.2.9 | `abaqus_fil.cpp` | [Abaqus `.fil`](../formats/abaqus_fil.md) *Validation* | `test_abaqus_fil.py`, `test_abaqus_fil_write.py` |
| 2.2.10 | `radioss_anim.cpp`, `radioss_th.cpp` | [animation](../formats/radioss_anim.md) *Validation*, [time history](../formats/radioss_th.md) *Verification* | `test_radioss_anim.py` |
| 2.2.11 | `marc.cpp` | [Marc](../formats/marc.md) *Validation* and *Not read* | `test_marc.py`, `test_marc.cpp`; `tools/gen_marc_fixtures.py` |
| 2.2.12 | `ansys_rst.cpp` (the zlib refusal is at lines 112–113) | [Ansys `.rst`](../formats/ansys_rst.md) *Not read* and *Notes* | `test_ansys_rst.py`; `tools/gen_ansys_rst_reference.py` |
| 2.2.13 | `lsdyna_d3plot.cpp`, `lsdyna_binout.cpp` (no `d3thdt` reader exists) | [d3plot](../formats/lsdyna_d3plot.md) *What is not read* and *Verification*; [binout](../formats/lsdyna_binout.md) *Verification* | `test_lsdyna_d3plot.py`; `tools/gen_d3plot_reference.py` |
| 2.2.14 | `nastran_op2.cpp` | [OP2](../formats/nastran_op2.md) *Verification* | `test_nastran_op2.py`, `test_nastran_op2_write.py` |
| 2.2.15 | `frd.cpp` | [CalculiX](../formats/frd.md) *Binary output* | `test_frd.py` |
| 2.2.16 | `xplt.cpp` | [FEBio](../formats/xplt.md) *Notes* | `test_xplt.py` |
| 2.2.17 | `nastran_h5.cpp` | [Nastran HDF5](../formats/nastran_h5.md) *Verification* | `test_nastran_h5.py` |
| 2.2.18 | `vtx.cpp`; `tools/gen_vtx_reference.py` | [VTX](../formats/vtx.md) *Validation* | `test_vtx.py`, `test_vtx.cpp` |
| 2.2.19 | `ansys.cpp`, `fluent_h5.cpp` | [Fluent](../formats/ansys.md) *Notes*, [Fluent HDF5](../formats/fluent_h5.md) *Test data and compatibility* | `test_ansys.py`, `test_fluent_h5.py` |

### 2.3 Depth in formats already read {#format-depth}

Constructs a registered format's reader refuses, skips or flattens. Each was located in the code (November 2026), not in a file: **verify each first** against a file the named tool wrote, and add the fixture with the fix. They are neither a missing direction nor an unwritten feature of something read (the [parity decision](#non-goals-and-decisions-taken) covers both), except where an item says so; they are parts of the format nothing in meshio++ reads yet. Each lands in both engines by [checklist F](#landing-checklists), with its *Reading* and *Writing* sections and its conformance declaration; sources are `src/cpp/src/formats/<format>.cpp` and `src/python/meshioplusplus/<format>/`.

#### 2.3.1 CGNS

A CFD mesh arrives without its boundary conditions, its zone interfaces or its structured zones. Consumers: Fluent, STAR-CCM+, Pointwise, SU2 and every CFD post-processor. **L** in all; the sub-items are independent.

- **State today.** Two core readers: the raw HDF5 path `cgns.cpp` (reads every zone, reads and writes `NGON_n`/`NFACE_n` since v9.21.0) and the cgnslib path `cgns_mll.cpp` (every zone too, in zone-name order, since 2.3.1's first step closed), tried first when `MESHIOPLUSPLUS_WITH_CGNSLIB=ON` (`cgns.cpp` lines 2141–2158), needed only for ADF containers and the CGNS 3.x inline-length NGON layout (refused by name at `cgns.cpp` lines 389–393). The h5py twin is `cgns/_cgns.py` and has no NGON (`PARTIAL_ENGINE_EXEMPT["cgns"]` in `tests/python/conformance_spec.py`). Conformance (`SPEC["cgns"]`): cell data missing, regions `cell` and `point`.
- **Reuse.** `h5::` helpers of `src/cpp/include/meshioplusplus/detail/hdf5_util.hpp` (`open_group`, `group_links`, `read_dataset`, `read_attr_string`); `src/cpp/src/detail/structured_grid.hpp` (`get_structured_dims`, `curvilinear_from_mesh`, `meshio:structured:<block>`) and `_grid.py`; the file-local `cgns_find_child_by_label`, `cgns_read_c1`, `cgns_write_node_attrs`, `cgns_write_c1_node`, `cgns_read_iterative_data` (line 1424) and `cgns_read_regions` (line 885); `detail::vtk_structured_cells` (`src/cpp/src/detail/vtk_xml_pieces.hpp` line 20) for the lattice expansion; `Region(name, RegionKind::Side, dim, tag, entries(n,2))`.
- **Steps.**
  - **2.3.1.2 What the structured read left open.** `BC_t` nodes are written back (a region with a `cgns:bc_type:` entry, both engines, `cgnscheck`-clean), Families are read and written as `/` region paths ([CGNS](../formats/cgns.md)), and structured-grid dimensions already travel in `field_data["meshio:structured:<block>"]` (`detail/structured_grid.hpp`). Still open: writing `GridConnectivity1to1_t` / `GridConnectivity_t` interfaces back, writing `FaceCenter`/`EdgeCenter` solutions and `BCDataSet_t` from `meshio:side_of` facet blocks ([facet data](../formats/cgns.md#data-on-faces-and-edges)), mapping structured-zone `PointRange` face BCs onto `(cell, local_facet)` `RegionKind::Side` entries via `structured_grid.hpp`'s `(ni, nj, nk)` stride formula, `clean` / `weld` over a 1-to-1 interface, and a `base` selection argument across C, Fortran, Julia, R, Octave, Rust, and WASM. **M**
- **Blocker.** Validating written `GridConnectivity_t` interfaces, `FaceCenter`/`EdgeCenter` solutions, `BCDataSet_t`, and structured `PointRange` face BCs needs `cgnscheck` (from a built `cgnslib`) and upstream multi-zone structured fixtures (`yf17.cgns`, `bump.cgns` from `cgns.github.io`) to confirm SIDS labels and 1-based `(i, j, k)` range conventions; adding `base` to `mio_read_opts` requires coordinated flat-binding updates.
- **Tests and fixtures.** `tests/python/test_cgns.py`, `tests/cpp/test_cgns.cpp`, `tests/cpp/test_hdf5_formats.cpp`; fixtures in `tests/python/meshes/cgns/`. The CGNS example set (`cgns.github.io` "Example files", public domain†) has multi-zone structured files with BCs: take two, with the README of step 2 of [recording a run](#awaiting-a-licensed-run).
- **Done when.** `yf17.cgns` and `bump.cgns`-class examples read with their BC regions in both engines, and `meshioplusplus info` lists them. `cgnscheck` (CGNS's own checker†) reports no error on a file meshio++ wrote. The layout written for polyhedra is CGNS 4.x's `ElementStartOffset` form; the 3.x inline-length layout stays refused by name, as today.

#### 2.3.3 EnSight Gold

Transient geometry, structured parts on write, multiple time sets, and measured binary particles. Consumers: EnSight and ParaView reading what Fluent, STAR-CCM+, CONVERGE and OpenFOAM's `foamToEnsight` export. **M**

- **State today.** `ensight.cpp` / `ensight/_ensight.py`. Written and read in both engines: several parts (`ensight:part`), transient geometry with `change_coords_only`, structured `block` parts on read (annotating `field_data["meshio:structured:<block>"]` via `detail/structured_grid.hpp`; the writer still emits them unstructured), complex variables, and `measured:` / `per measured node` in ASCII, C binary, and Fortran binary. Still open: structured `block` emission on write (unblocked now that `detail/structured_grid.hpp` and `_grid.py` have landed), honouring multiple `TIME` sets in `.case` files (lines 516–528 currently bind every variable to the first time set), and verifying measured binary framing against an EnSight-authored particle file.
- **Steps.**
  - **2.3.3.5 Measured binary verification.** Verify the C-binary (`80`-char header + `int32` count + `[id, x, y, z]` vs planar `[x..][y..][z..]`) and Fortran-record particle file layout against a binary `measured:` file written by Ansys EnSight itself. **XS**
- **Blocker.** 2.3.3.5 requires a binary particle file written by Ansys EnSight (no public sample exists); multi-time-set pairing should be cross-checked against a ParaView/EnSight case with distinct geometry and particle time sets.
- **Tests and fixtures.** `tests/python/test_ensight.py`, `test_ensight.cpp`; fixtures in `tests/python/meshes/ensight/`.
- **Done when.** A structured `block` part round-trips as `block` in `.geo`, multi-time-set `.case` files resolve each variable's own step table, and an EnSight-written binary particle case reads identically to its ASCII export.

#### 2.3.7 The structured VTK family

- **State today.** `.pvts`, `.pvtr`, and `.pvti` are read and written by both engines (splitting by `partition:part` when parts are axis-aligned boxes). `ImageData`, `RectilinearGrid` and `StructuredGrid` in VTKHDF are read (static and transient) and written (static, by `dataset_type`), and `Table` is read, checked against VTK 9.7's `vtkHDFReader`/`vtkHDFWriter`. `vti`, `vtr`, and `vts` still carry `error` in `tests/python/conformance_spec.py` because the canonical unstructured test mesh has no lattice annotation.
- **Reuse.** `src/cpp/src/detail/structured_grid.hpp` (`get_structured_dims`, `rectilinear_from_mesh`, `curvilinear_from_mesh`) and `_grid.py`; `detail::vtk_xml_read_pieces` and `vtk_structured_cells` (`src/cpp/src/detail/vtk_xml_pieces.hpp`); `detail::lattice_from_mesh` (`detail/grid_lattice.hpp`); `detail/hdf5_util.hpp`.
- **Steps.**
  - **2.3.7.2 Transient `OverlappingAMR`: remaining.** The static type is read and written by both engines, as one block per level with `vtkhdf:amr:level` and `vtkhdf:amr:blanked`. Add transient `Steps/Level<k>` once VTK emits one. `HyperTreeGrid` stays refused by name (tree encoding with no cell list). **S**
  - **2.3.7.5 Composites with time, and a `pvpython` gate: remaining.** Temporal composites read in both engines (`Steps` group per leaf block). Still open: writing temporal composites once upstream VTK fixes `vtkHDFWriter`'s crash on time-varying composite fields, and adding an optional `pvpython` / `vtk` CI verification job† that opens every written XML and VTKHDF variant (`vti`, `vtr`, `vts`, `vtu`, `vtp`, `vtm`, `vtpc`, `vtkhdf`) in VTK. **M**
- **Blocker.** Transient `OverlappingAMR` and written temporal composites wait on upstream VTK 9.7+ `vtkHDFWriter` samples and a `pvpython` CI leg.
- **Done when.** `read("grid.vts") → write("out.vts")` and `read("grid.vtr") → write("out.vtr")` round-trip in both engines, VTKHDF writes `StructuredGrid` and `RectilinearGrid` readable by `vtkHDFReader`, and the `pvpython` CI job validates every written file.

#### 2.3.9 Smaller losses, one fix each

- **2.3.9.8 glTF extensions and compression in release wheels.** Draco (`KHR_draco_mesh_compression`), meshopt (`EXT_meshopt_compression`), `EXT_mesh_features`, and `EXT_structural_metadata` are read by both engines (`MESHIOPLUSPLUS_WITH_DRACO`, `MESHIOPLUSPLUS_WITH_MESHOPT`; `DracoPy` and `meshoptimizer` for the Python twin; [glTF](../formats/gltf.md#reading)). Remaining: (1) add pinned static PIC builds of `meshoptimizer` (`MIT`, small C++ library, about 50 KB) and `draco` (`Apache-2.0`) to `build/deps-pins.sh` and `build/build-permissive-libs.sh` (and `4.7.1`'s Windows script), enable `-DMESHIOPLUSPLUS_WITH_MESHOPT=ON -DMESHIOPLUSPLUS_WITH_DRACO=ON` in `.github/workflows/wheels.yml` and `build-wasm-deps.sh --full`, and record licence notices in `THIRD_PARTY_NOTICES.md` / `LICENSE-BINARIES.md`, including the line meshoptimizer's README asks for, "Uses meshoptimizer."; (2) add `EXT_meshopt_compression` writing (`WriteOptions` `codec="meshopt"`), and use it for the tiles of [`tile`](../tile.md), with the decoder in the viewer's `src/tiles/glb.ts`; (3) read `KHR_meshopt_compression`, the successor of the vendor extension ([glTF#2517](https://github.com/KhronosGroup/glTF/pull/2517), merged in January 2026, a release candidate in December), which is refused by name when a file requires it; (4) compare Khronos sample assets in their Draco and meshopt variants with the uncompressed ones. References: [`KHR_draco_mesh_compression`](https://github.com/KhronosGroup/glTF/blob/main/extensions/2.0/Khronos/KHR_draco_mesh_compression/README.md), [`EXT_meshopt_compression`](https://github.com/KhronosGroup/glTF/blob/main/extensions/2.0/Vendor/EXT_meshopt_compression/README.md). **S–M**

#### 2.3.11 STEP AP242 tessellated geometry and semantic GD&T PMI {#step-ap242-pmi}

Modern MBE (Model-Based Engineering) CAD workflows export ISO 10303-242 (`AP242`) STEP files carrying explicit `TESSELLATED_SOLID` / `TRIANGULATED_FACE` / `COMPLEX_TRIANGULATED_FACE` meshes and machine-readable semantic Product and Manufacturing Information (GD&T tolerances and datum features). Today `read_step` (`formats/step.cpp`) requires the OpenCASCADE add-on even when the STEP file already contains an explicit AP242 triangle mesh, and `measure` (`operations/measure.hpp`) requires users to re-type GD&T tolerances by hand instead of reading them from the CAD file. **M**

- **State today.** `src/cpp/src/formats/step.cpp` and `src/cpp/src/detail/step_brep.{hpp,cpp}` write AP214 faceted/analytic `ADVANCED_FACE` B-reps without OpenCASCADE, while reading STEP delegates unconditionally to `providers.hpp` (`cad_kernel()`, `src/cpp/providers/occt/`). Nothing parses AP242 `COORDINATES_LIST`, `TRIANGULATED_FACE`, `TESSELLATED_SHELL`, `TESSELLATED_SOLID`, or PMI `GEOMETRIC_TOLERANCE` / `DATUM_FEATURE` entities.
- **Reuse.** `detail/text_cursor.hpp` and `detail/fast_number.hpp` for tokenizing ISO 10303-21 `#id = ENTITY(...)` instances without `<regex>`, `detail/step_brep.hpp` for AP242 writer emission, `detail/string_field.hpp` for encoding PMI tables in `field_data`, and `operations/measure.hpp` (`measure_gdt`).
- **Steps.**
  - **2.3.11.1 Kernel-free AP242 tessellated reader and writer (`faces="ap242_tessellated"`).** Add a lightweight ISO 10303-21 instance scanner in `detail/step_ap242.{hpp,cpp}` and `step/_step.py`: when a STEP file contains `TRIANGULATED_FACE` / `COMPLEX_TRIANGULATED_FACE` / `TESSELLATED_SURFACE_SET` over `COORDINATES_LIST` (and either OpenCASCADE is absent or `ReadOptions` / `prefer_tessellated=True` asks for it), decode vertices, per-vertex normals (`pnindex` / `normals`), triangle lists (`triangles` / `triangle_strips` / `triangle_fans`), and face IDs (`step:face_id` cell regions) directly in both engines with no CAD kernel dependency. On write, support `faces="tessellated"` (`AP242` `TESSELLATED_SOLID`, 3–5× smaller and faster to parse than AP214 `EDGE_LOOP` faceted B-rep). **S–M**
  - **2.3.11.2 Semantic PMI GD&T extraction for `measure`.** Decode AP242 semantic PMI entities (`DATUM_FEATURE`, `DATUM`, `FLATNESS_TOLERANCE`, `CYLINDRICITY_TOLERANCE`, `PERPENDICULARITY_TOLERANCE`, `PARALLELISM_TOLERANCE`, `COAXIALITY_TOLERANCE`, `POSITION_TOLERANCE`, `SURFACE_PROFILE_TOLERANCE`, `PLUS_MINUS_TOLERANCE`) linked via `GEOMETRIC_ITEM_SPECIFIC_USAGE` to face IDs into structured `field_data["step:pmi:*"]` arrays, and add a helper in `measure` to evaluate a registered scan against every PMI callout on the reference STEP mesh automatically. **M**
- **Fixtures.** NIST MBE PMI CTC/FTC public-domain STEP AP242 test models (shared with 3.3.1) and CAx-IF AP242 tessellated samples†.
- **Done when.** An AP242 tessellated STEP model reads and writes in both engines on a build with `-DMESHIOPLUSPLUS_WITH_OCCT=OFF` (and in lean WASM), and NIST MBE PMI callouts decode to the exact tolerance values and target face regions documented on the NIST drawings.

### 2.4 New formats {#new-formats}

Each names its consumer, as the admission asks. None was estimated from a file: **verify first** with one in hand, and with the licence of whatever reader the layout is taken from. Each lands by [checklist F](#landing-checklists).

Items 2.4.2–2.4.7 are implemented in the tree and await upstream solver/viewer fixture cross-checks or wheel packaging; 2.4.9 waits for one file.

#### 2.4.2 PLOT3D: verify

- **State today.** `src/cpp/src/formats/plot3d.cpp` and `src/python/meshioplusplus/plot3d/_plot3d.py` read and write single- and multi-block ASCII, C-binary, and Fortran-unformatted `.xyz`/`.p3d`/`.p3dfmt` grids with `iblank` masks, `.q` conservative state vectors, and `.f` function files, preserving `meshio:structured:<block>` ([PLOT3D](../formats/plot3d.md)).
- **Steps & blocker.** Fetch a public-domain NASA Langley Turbulence Modeling Resource (TMR) multi-block `.p3dfmt` / `.ufmt` grid (e.g. 2-D NACA 0012 or 3-D ONERA M6 wing), commit a small slice under `tests/python/meshes/plot3d/` with a `CITATION.cff` attribution, and verify block dimensions, endianness auto-detection, and byte-equal unformatted round-trip in both engines. **XS**
- **Done when.** `MESHIOPLUSPLUS_STRICT_CORE=1 pytest tests/python/test_plot3d.py` reads the committed TMR slice in both engines to the published block dimensions, and rewrites it byte-equal through the Fortran-unformatted writer; the fixture's directory has a `README.md`, a `.gitattributes` rule and a `CITATION.cff` paragraph.

#### 2.4.3 Coastal and ocean meshes

- **State today.** `formats/adcirc.cpp`, `formats/ugrid_nc.cpp` and `formats/selafin.cpp` with their Python twins read and write meshes, nodal and elemental fields and time series, tested on inline-built files (`tests/python/test_adcirc.py`, `test_ugrid_nc.py`, `test_selafin.py`). None has been read against a file an upstream solver wrote.
- **Why.** Triangles and mixed polygons with nodal/elemental shallow-water fields and a timeline. Consumer: Delft3D-FM / ADCIRC / TELEMAC → ParaView, QGIS (`MDAL`), `xugrid`, or flood-surrogate training sets.
- **Blocker.** All three formats read and write in both engines (including multi-step `SeriesWriter` / `write_sequence` for `ugrid_nc` and `selafin`, CF `grid_mapping` CRS on `ugrid_nc`, and shared `meshio:unit:*` on `selafin`); what remains is external-fixture verification against upstream solver outputs (Delft3D-FM `_map.nc`, ADCIRC quarter-annular `fort.14`/`fort.63`/`fort.64`, and local verification against a TELEMAC `r2d_*.slf` without committing GPL TELEMAC data).
- **Steps.**
  - **2.4.3.2 UGRID-conventions NetCDF: verify.** Test `ugrid_nc` (which agrees with `MDAL` both ways) on an upstream Delft3D-FM `_map.nc` (mixed triangles/quads/pentagons with `mesh2d_face_nodes` `_FillValue` padding and face/edge velocity variables). **XS**
  - **2.4.3.3 ADCIRC: verify.** Test `adcirc` on ADCIRC's public quarter-annular tidal harbour benchmark (`fort.14`, `fort.63`, `fort.64`), add weir/barrier pair columns (`IBTYPE = 4, 24` front/back node pairs and crest heights in `field_data`), and verify NetCDF `fort.63.nc` delegates cleanly through `ugrid_nc`. **XS**
  - **2.4.3.4 TELEMAC-3D Selafin: verify.** Read a 3-D file (`NPLAN > 1` prisms) a local TELEMAC-3D run or Blue Kenue wrote. 2-D files agree with `MDAL` in both directions (`tests/python/test_mdal.py`); `MDAL` refuses 3-D ones. **XS**
- **Done when.** Upstream Delft3D-FM `_map.nc` and ADCIRC quarter-annular fixtures pass in `test_ugrid_nc.py`/`test_adcirc.py` (`MESHIOPLUSPLUS_STRICT_CORE=1`), and a TELEMAC-3D `selafin` file reads with its prisms at the elevations of the chosen step. **S**

#### 2.4.5 3MF: verify

- **State today.** Read and written in both engines (`src/cpp/src/formats/threemf.cpp` over `detail/zip_archive.hpp`, twin `threemf/_threemf.py`, [3MF](../formats/3mf.md)), cross-checked against `lib3mf` both ways.
- **Steps & blocker.** Run the 3MF Consortium's permissive core specification sample suite (`github.com/3MFConsortium/3mf-samples`, `BSD-2-Clause`†) through both engines (verifying multi-object `<build>` transforms and `<components>` hierarchies) and verify a written multi-part colour/material `.3mf` imports cleanly into PrusaSlicer CLI (`prusa-slicer --info`). **XS**
- **Done when.** `pytest tests/python/test_threemf.py` runs the Consortium sample files through both engines with the expected object, component and build-item counts and transforms, and a written multi-part colour `.3mf` passes `prusa-slicer --info` in an optional job.

#### 2.4.7 OpenVDB (`.vdb`): release wheels and Blender verification

- **State today.** The `meshioplusplus-openvdb` provider add-on (`OpenVdbProvider` in `providers.hpp` line 294, `formats/openvdb.{hpp,cpp}`, `src/cpp/providers/openvdb/openvdb_provider.cpp`, `packages/python/meshioplusplus-openvdb/`, `build/build-openvdb.sh`, [OpenVDB](../formats/openvdb.md)) reads and writes `.vdb` sparse volumes on uniform 3-D lattices (`sdf:distance` as `GRID_LEVEL_SET`, scalar/vector `FloatGrid`/`Vec3SGrid`, `openvdb:active`), verified in C++ against `libopenvdb` (`Apache-2.0`).
- **Steps & blocker.** (1) Add a `wheels-openvdb` matrix job in `.github/workflows/wheels.yml` running `build/build-openvdb.sh` (static `zlib` + `blosc` + `imath`/`half` + `onetbb` + `openvdb` with `-fPIC`, matching the `wheels-occt` / `wheels-netgen` add-on wheel jobs) to build and test `meshioplusplus-openvdb` wheels on Linux, macOS, and Windows, updating `LICENSE-BINARIES.md`; (2) import a meshio++-written narrow-band `GRID_LEVEL_SET` and fog `.vdb` into headless Blender (`blender -b --python` importing `bpy.ops.object.volume_import`) to confirm voxel transforms and active tiles match Blender's OpenVDB loader. **S**
- **Done when.** `wheels.yml` builds and tests `meshioplusplus-openvdb` wheels on Linux, macOS and Windows, a written narrow-band `GRID_LEVEL_SET` and a fog volume import into headless Blender with matching active-voxel counts, and `LICENSE-BINARIES.md` lists the bundled libraries.

#### 2.4.9 Nek5000 `.re2` files of version `#v004`

- **State today.** Both engines read `.re2` meshes that begin with `#v002` or `#v004` and write `#v002`, whose values are already in double precision. PyFR and the rest of Nek5000 are checked against the solvers' own files and exporters ([PyFR](../formats/pyfr.md#checks), [Nek5000](../formats/nek5000.md)). No public file or specification with `#v004` was found: its reader follows what was described of it.
- **Steps & blocker.** Get a `.re2` with `#v004` from a Nek5000 or NekRS user, or read the layout from the solver's source; correct `_read_re2` and its C++ twin; write it too if a solver needs it. **S**
- **Done when.** A `#v004` file from Nek5000 reads in both engines to the mesh of its `#v002` twin.

---

---

[← Back to Roadmap overview](../roadmap.md)
