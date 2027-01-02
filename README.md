<p align="center">
  <a href="https://github.com/loumalouomega/meshioplusplus"><img alt="meshio++" src="https://raw.githubusercontent.com/loumalouomega/meshioplusplus/master/doc/logo/logo-with-text.svg" width="60%"></a>
  <p align="center">I/O for mesh files.</p>
</p>


[![PyPi Version](https://img.shields.io/pypi/v/meshioplusplus.svg?style=flat-square)](https://pypi.org/project/meshioplusplus/) [![npm Version](https://img.shields.io/npm/v/%40meshioplusplus%2Fwasm.svg?style=flat-square)](https://www.npmjs.com/package/@meshioplusplus/wasm) [![PyPI pyversions](https://img.shields.io/pypi/pyversions/meshioplusplus.svg?style=flat-square)](https://pypi.org/project/meshioplusplus/) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21629061.svg?style=flat-square)](https://doi.org/10.5281/zenodo.21629061)

[![C++][c++-image]][c++standard] [![Python](https://img.shields.io/badge/Python-3.11%2B-3776ab.svg?style=flat-square&logo=python&logoColor=white)](https://pypi.org/project/meshioplusplus/) [![C](https://img.shields.io/badge/C-99-a8b9cc.svg?style=flat-square&logo=c&logoColor=white)](doc/c_api.md) [![Fortran](https://img.shields.io/badge/Fortran-2008-734f96.svg?style=flat-square&logo=fortran&logoColor=white)](doc/fortran.md) [![Julia](https://img.shields.io/badge/Julia-1.9%2B-9558b2.svg?style=flat-square&logo=julia&logoColor=white)](doc/julia.md) [![R](https://img.shields.io/badge/R-4.0%2B-276dc3.svg?style=flat-square&logo=r&logoColor=white)](doc/r.md) [![Octave](https://img.shields.io/badge/Octave%20%2F%20MATLAB-MEX-0076a8.svg?style=flat-square&logo=octave&logoColor=white)](doc/octave.md) [![Rust](https://img.shields.io/badge/Rust-2021-dea584.svg?style=flat-square&logo=rust&logoColor=white)](doc/rust.md) [![WebAssembly](https://img.shields.io/badge/WebAssembly-npm-654ff0.svg?style=flat-square&logo=webassembly&logoColor=white)](https://www.npmjs.com/package/@meshioplusplus/wasm) [![TypeScript](https://img.shields.io/badge/TypeScript-viewer-3178c6.svg?style=flat-square&logo=typescript&logoColor=white)](src/viewer/) [![Spack](https://img.shields.io/badge/spack-meshioplusplus-1f79c2.svg?style=flat-square)](https://packages.spack.io/package.html?name=meshioplusplus) [![Blender](https://img.shields.io/badge/Blender-4.2%2B-ea7600.svg?style=flat-square&logo=blender&logoColor=white)](doc/blender.md)

[![GitHub stars](https://img.shields.io/github/stars/loumalouomega/meshioplusplus.svg?style=flat-square&logo=github&label=Stars&logoColor=white)](https://github.com/loumalouomega/meshioplusplus) [![PyPi downloads](https://img.shields.io/pypi/dm/meshioplusplus.svg?style=flat-square)](https://pypistats.org/packages/meshioplusplus)
[![GitHub release date](https://img.shields.io/github/release-date/loumalouomega/meshioplusplus?style=flat-square&label=release)](https://github.com/loumalouomega/meshioplusplus/releases/latest) [![Commits since latest release](https://img.shields.io/github/commits-since/loumalouomega/meshioplusplus/latest?style=flat-square&label=commits%20since)](https://github.com/loumalouomega/meshioplusplus/compare/v16.22.0...master) [![GitHub last commit](https://img.shields.io/github/last-commit/loumalouomega/meshioplusplus?style=flat-square&label=latest%20commit)](https://github.com/loumalouomega/meshioplusplus/commit/master)

[![gh-actions](https://img.shields.io/github/actions/workflow/status/loumalouomega/meshioplusplus/ci.yml?branch=master&style=flat-square)](https://github.com/loumalouomega/meshioplusplus/actions?query=workflow%3Aci) [![codecov](https://img.shields.io/codecov/c/github/loumalouomega/meshioplusplus.svg?style=flat-square)](https://app.codecov.io/gh/loumalouomega/meshioplusplus) [![Quality gate](https://sonarcloud.io/api/project_badges/measure?project=loumalouomega_meshioplusplus&metric=alert_status)](https://sonarcloud.io/summary/new_code?id=loumalouomega_meshioplusplus) [![Duplicated lines](https://sonarcloud.io/api/project_badges/measure?project=loumalouomega_meshioplusplus&metric=duplicated_lines_density)](https://sonarcloud.io/component_measures?id=loumalouomega_meshioplusplus&metric=duplicated_lines_density) [![Code style: black](https://img.shields.io/badge/code%20style-black-000000.svg?style=flat-square)](https://github.com/psf/black) [![OpenSSF Scorecard](https://api.securityscorecards.dev/projects/github.com/loumalouomega/meshioplusplus/badge)](https://scorecard.dev/viewer/?uri=github.com/loumalouomega/meshioplusplus)

[c++-image]: https://img.shields.io/badge/C++-20-blue.svg?style=flat&logo=c%2B%2B
[c++standard]: https://isocpp.org/std/the-standard

There are various mesh formats available for representing unstructured meshes. meshio++ can read and write all of the following and smoothly converts between them:

Native parity additions: XDMF2/3 and absolute DataItem references; Netgen name/periodic tables, two-line edges and zlib-enabled `.vol.gz`; PCD compressed writes via `MIO_CODEC_LZF` / `codec="lzf"`; and parameterized glTF export in C, Fortran, Julia, R and WASM. See [formats](doc/formats.md), [C API](doc/c_api.md) and [WASM](doc/wasm.md) for options and indexing conventions.

Region-backed point/cell sets now convert to and from scalar integer data in the native core, C/Fortran/Julia/R/WASM bindings and native CLI `convert -s/-d`. Python's mutating `Mesh` methods preserve their ordering and metadata contract; pipelines expose `SetsToData` / `DataToSets`, and MCP exposes `sets_data`. See [sets/data conversions](doc/data_manage.md#sets--integer-data).

Native C/Fortran/Julia/R pipelines also expose owning structured JSON reports (`steps` and `warnings`), without replacing their existing status-only entry points; see [pipeline reports](doc/pipeline.md#structured-reports-on-the-flat-abi).

Exodus writers now preserve node/side sets and expose fixed-grid time-series writers across Python, C++, C, Fortran, Julia, R and WASM; sequence fan-in can write one Exodus file. Pipeline schema Version 2 adds file-backed `Merge`/`Interpolate`/`UndoGreen` and terminal `Split`/`Partition` with `Output.Pattern`. Version 1 remains unchanged. See [Exodus](doc/formats/exodus.md#stateful-series-writing) and [pipeline v2](doc/pipeline.md#version-2-spatial-multi-mesh-steps).

XDMF time-series writers preserve fixed point, cell and side regions alongside the shared topology. Python's array-based writer accepts `regions=` and its series reader exposes `reader.regions`; native writers use the regions already on the mesh. See [XDMF time series](doc/xdmf_time_series.md).

Serial VTK XML readers (`.vtu`, `.vtp`, `.vts`, `.vtr`, `.vti`) accept multiple pieces and appended raw/base64 arrays in both the native core and Python reference, with UInt32/UInt64 headers and either byte order. Pieces concatenate without welding; VTP/VTS/VTR/VTI writers remain inline. Native legacy `.vtk` reads also support structured points, structured grids and rectilinear grids in ASCII and big-endian binary; see the [format documentation](doc/formats.md).

> [Abaqus](https://help.3ds.com/2024/english/dssimulia_established/SIMACAEMODRefMap/simamod-c-inputsyntax.htm) (`.inp`),
> [Abaqus results file](https://ceae-server.colorado.edu/v2016/books/usb/pt02ch05s01afi01.html) (`.fil`, ASCII and binary; every increment is a step, nodal and element results by output location; written too, the model and an increment per step),
> [ANSYS Fluent](https://www.ansys.com/products/fluids/ansys-fluent) mesh (`.msh`; cells rebuilt from faces, written face-based as Fluent reads it, zones as named regions) and its cases with their data (`.cas`/`.dat`, HDF5 `.cas.h5`/`.dat.h5`),
> [Ansys MAPDL](https://www.ansys.com) coded database (`.cdb`, `.inp`; degenerate shapes resolved, components as named regions) and results (`.rst`, `.rth`; nodal solution, reactions and element nodal stresses, strains and forces, every result set is a step; distributed solves merged, the full rotor of a static cyclic model),
> [AVS-UCD](https://lanl.github.io/LaGriT/pages/docs/read_avs.html) (`.avs`),
> [CAE sample layout](https://docs.nvidia.com/physicsnemo/) (`.npz`, what PhysicsNeMo's DoMINO/Transolver datapipes read),
> [CGNS](https://cgns.github.io/) (`.cgns`),
> [DOLFIN XML](https://manpages.ubuntu.com/manpages/jammy/en/man1/dolfin-convert.1.html) (`.xml`),
> [DOLFINx VTX](https://docs.fenicsproject.org/dolfinx/main/python/generated/dolfinx.io.html) (`.bp`, an ADIOS2 directory, read and written; each step a mesh, with an optional ADIOS2 build or the `adios2` package),
> [COMSOL](https://www.comsol.com) mesh (`.mphtxt` text and `.mphbin` binary; Selections as named regions, COMSOL's own node order),
> [Exodus](https://nschloe.github.io/meshio/exodus.pdf) (`.e`, `.exo`),
> [DXF](https://loumalouomega.github.io/meshioplusplus/formats/dxf) (`.dxf`; ASCII R2000: a line mesh as `LINE`s and a `fit_curves` sketch as `LINE`, `ARC` and `CIRCLE` entities, read back from `LINE`, `ARC`, `CIRCLE`, `LWPOLYLINE` and `SPLINE`),
> [LAS](https://loumalouomega.github.io/meshioplusplus/formats/las) (`.las`; ASPRS point clouds, versions 1.2 to 1.4, point formats 0 to 10, checked against laspy),
> [3MF](https://loumalouomega.github.io/meshioplusplus/formats/3mf) (`.3mf`; the core specification's objects, components and build transforms, units and base-material or colour-group colours, checked against lib3mf and PrusaSlicer),
> [GIFTI](https://loumalouomega.github.io/meshioplusplus/formats/gifti) (`.gii`; neuroimaging surfaces with per-vertex arrays and label tables, checked against nibabel),
> [FreeSurfer](https://loumalouomega.github.io/meshioplusplus/formats/freesurfer) surfaces (`lh.pial`, `rh.white`, ...; with `curv` overlays and `annot` parcellations),
> [ADCIRC](https://loumalouomega.github.io/meshioplusplus/formats/adcirc) (`fort.14` grids with their boundaries, `fort.63`/`fort.64` results as steps),
> [TELEMAC Selafin](https://loumalouomega.github.io/meshioplusplus/formats/selafin) (`.slf`; single or double precision, 2-D and 3-D, steps),
> [UGRID NetCDF](https://loumalouomega.github.io/meshioplusplus/formats/ugrid_nc) (`.nc`; the UGRID conventions Delft3D-FM, SCHISM and xugrid write: mixed polygons, edges, data by location, time steps),
> [PLOT3D](https://loumalouomega.github.io/meshioplusplus/formats/plot3d) (`.p3d`, `.x`, `.g`; multi-block structured grids with `.q` solutions and `.f` function files, the ASCII, Fortran-unformatted or raw variant inferred from the file's size),
> [AMReX](https://amrex-codes.github.io/amrex/) plotfiles (a directory, `plt00000`; every AMR level with its covered cells flagged, nodal fields; recognised by content),
> [Eclipse](https://loumalouomega.github.io/meshioplusplus/formats/grdecl) corner-point grids (`.grdecl` decks and binary `.egrid` files with their `.init` and `.unrst` results: faults, pinched layers, inactive cells, each report step a step),
> [Elmer](https://www.elmerfem.org) mesh directory (`mesh.header`/`.nodes`/`.elements`/`.boundary`/`.names`, text or ElmerGrid's binary; bodies and boundaries as named regions, ElmerGrid partitions merged, `partition:part` written as `partitioning.N`, recognised by content),
> [EnSight Gold](https://vis.lbl.gov/archive/NERSC/Software/ensight/doc/OnlineHelp/UM-C11.pdf) (`.case`/`.encas`/`.geo`; C and Fortran binary; EnSight 6 read),
> [FEBio](https://febio.org) input (`.feb`, spec 2.5/3.0/4.0 read, 4.0 written; sets and surfaces as named regions, MeshData read and written) and plot files (`.xplt`; every state is a step, remeshed runs included, surface variables on facet blocks),
> [Femap](https://www.sw.siemens.com/en-US/simcenter/femap/) neutral file (`.neu`, 4.41 to 2020.1 read, 8.2 mesh written; properties and groups as named regions, every output set is a step, a series written as one output set per step),
> [FLAC3D](https://www.itascacg.com/software/flac3d) (`.f3grid`, named cell groups),
> [FLUX](https://www.altair.com/flux/) (mesh `.pf3`, field `.dex`),
> [FreeFem++](https://freefem.org/) (`.msh`),
> [GiD postprocess](https://www.gidsimulation.com/) (`.post.msh`/`.post.res`, `.post.bin`, `.post.h5`; writing via a vendored gidpost, reading is meshio++'s own code),
> [H5M](https://www.mcs.anl.gov/~fathom/moab-docs/h5mmain.html) (`.h5m`),
> [Code_Aster](https://code-aster.org) native mesh (`.mail`; `GROUP_MA`/`GROUP_NO` as named regions, Code_Aster's own node order),
> [CalculiX](http://www.dhondt.de/) results (`.frd`, ASCII or binary written too; every increment is a step, tensors keep the file order, opt-in von Mises and principal values),
> [HMF](https://loumalouomega.github.io/meshioplusplus/formats/hmf) (`.hmf`, experimental, meshio++-specific),
> [IGES](https://loumalouomega.github.io/meshioplusplus/formats/iges) (`.igs`, `.iges`, read-only, through OpenCASCADE; triangulated, with its NURBS B-rep),
> [OpenSCAD](https://loumalouomega.github.io/meshioplusplus/formats/openscad) (`.scad`, `.csg`, read-only, through OpenCASCADE; `.scad` evaluated via external `openscad` binary),
> [I-deas Universal / UNV](https://www.ceas3.uc.edu/sdrluff/) (`.unv`, `.uff`),
> [ANSYS Fluent interpolation](https://github.com/victorsndvg/FEconv) (`.ip`),
> [Kratos/MDPA](https://github.com/KratosMultiphysics/Kratos/wiki/Input-data) (`.mdpa`; tables, geometries, `Mesh` blocks and `Constraints`, including nested sub-model-part geometry/constraint membership, kept in a side channel on every surface; the Kratos IGA geometry beside a deck loaded with it),
> [Kratos CAD JSON](https://loumalouomega.github.io/meshioplusplus/formats/cad_json) (`.cad.json`; trimmed NURBS faces, trimming loops and coupling edges for Kratos IGA, sampled as Lagrange cells and kept exactly in a side channel on every surface, and the `ImportNurbsSbmModeler` dialect),
> [libMesh](https://libmesh.github.io/) (`.xda`, `.xdr`, also gzip/bzip2; active cells of refined meshes, subdomains, side, edge, shell-face and node sets as named regions, written back in the 1.8.0 layout),
> [LS-DYNA](https://lsdyna.ansys.com/manuals-download/) (keyword input `.k`, `.key`, `.dyn`; `*PART` and `*SET_*` as named regions, `*INCLUDE` followed),
> [LS-DYNA d3plot](https://loumalouomega.github.io/meshioplusplus/formats/lsdyna_d3plot) (the binary state database, `d3plot` and its `d3plot01`... family, read and write; every state is a step, parts are regions, deletion flags a mask; SPH, airbag particles, rigid bodies and roads),
> [LS-DYNA binout](https://loumalouomega.github.io/meshioplusplus/formats/lsdyna_binout) (the LSDA binary output; `nodout` outputs are steps, the other databases field data; written too, a `nodout` cloud per step with each database on its own cadence),
> [Medit](https://people.sc.fsu.edu/~jburkardt/data/medit/medit.html) (`.mesh`, `.meshb`) and its solutions (`.sol`, `.solb`; size maps and metrics for MMG, vertex and element fields attached to their mesh),
> [MFEM](https://mfem.org) mesh (`.mesh`, recognised by content; order-2 curved meshes in MFEM's own numbering, attribute sets as named regions, NURBS meshes with their patches kept and written back) and grid functions (`.gf`),
> [MED/Salome](https://docs.salome-platform.org/latest/dev/MEDCoupling/developer/med-file.html) (`.med`; native named multi-mesh access and nodal/element profile expansion),
> [Modulef](https://github.com/victorsndvg/FEconv) (mesh `.mfm`, field `.mff`),
> [Nastran](https://help.autodesk.com/view/NSTRN/2019/ENU/?guid=GUID-42B54ACB-FBE3-47CA-B8FE-475E7AD91A00) and [Altair OptiStruct](https://help.altair.com/hwsolvers/os/index.htm) (bulk data, `.bdf`, `.fem`, `.nas`; HyperMesh components and OptiStruct `SET`s as named regions),
> [MSC Nastran HDF5](https://simulatemore.mscsoftware.com/hdf5-a-useful-enhancement-for-msc-nastran-and-patran/) results (`.h5`; every subcase, mode, time or frequency is a step; coordinate systems applied; corner, ply, station and grid point force values; written too, with nodal results and the centre stress and strain of shells, solids and rods, one step per call or a series),
> [Nastran OP2](https://loumalouomega.github.io/meshioplusplus/formats/nastran_op2) results (`.op2`, MSC and NX, 32- and 64-bit; every subcase, mode, time or frequency is a step; coordinate systems applied; corner, ply, station and grid point force values),
> [Netgen](https://github.com/ngsolve/netgen) (`.vol`, `.vol.gz`),
> [Neuroglancer precomputed format](https://github.com/google/neuroglancer/tree/master/src/datasource/precomputed#mesh-representation-of-segmented-object-surfaces),
> [Gmsh](https://gmsh.info/doc/texinfo/gmsh.html#File-formats) (format versions 2.2, 4.0, 4.1, and 4.2 (Gmsh 5, with polygons and polyhedra), `.msh`; native periodic reads across language bindings via format metadata, periodic writes in 2.2/4.1),
> [glTF 2.0](https://registry.khronos.org/glTF/specs/2.0/glTF-2.0.html) (read as a general glTF 2.0 reader; written as the surface with per-vertex normals, fields as `_NAME` attributes, `color_by` into `COLOR_0`) (`.glb`, `.gltf`),
> [OBJ](https://en.wikipedia.org/wiki/Wavefront_.obj_file) (`.obj`),
> [OFF](https://segeval.cs.princeton.edu/public/off_format.html) (`.off`),
> [OpenFOAM polyMesh](https://www.openfoam.com/) (`.foam`; `writeCompression on` cases read and written),
> [OpenUSD](https://openusd.org/) (`.usd`, `.usda`, `.usdc`),
> [OpenRadioss](https://openradioss.org/) starter deck (`_0000.rad`; parts, subsets, groups, boxes and surfaces as named regions, units applied, `#include` followed; written with optional placeholder materials and properties), animation files (`<run>A001`…; one state per file, a run's files a transient sequence) and time-history files (`<run>T01`; each output a step of field data; written too, from the `radioss_th:*` field data),
> [MSC Marc](https://hexagon.com/products/marc) input deck (`.dat`, written by name) and formatted post file (`.t19`; `DEFINE` sets as named regions, every increment is a step),
> [MSC Patran 2 neutral file](https://hexagon.com/products/patran) (`.pat`, `.out`; named components as regions),
> [PCD](https://pointclouds.org/documentation/tutorials/pcd_file_format.html) (Point Cloud Library point clouds, `ascii`/`binary`/`binary_compressed`) (`.pcd`),
> [PERMAS](https://www.intes.de) (`.post`, `.post.gz`, `.dato`, `.dato.gz`),
> [PhysicsNeMo mesh](https://developer.nvidia.com/physicsnemo) (`.pmsh`, memory-mapped),
> [PLY](<https://en.wikipedia.org/wiki/PLY_(file_format)>) (`.ply`),
> [PVD](https://docs.vtk.org/en/latest/vtk_file_formats/vtkxml_file_format.html) (`.pvd`; a time-indexed collection of serial or parallel VTK XML files, read by ParaView),
> [PVTP](https://docs.vtk.org/en/latest/vtk_file_formats/vtkxml_file_format.html) (`.pvtp`; a parallel index over per-piece `.vtp` files) and
> [PVTU](https://docs.vtk.org/en/latest/vtk_file_formats/vtkxml_file_format.html) (`.pvtu`; a parallel index over per-piece `.vtu` files, ghost cells and `partition` output included),
> [STEP](https://en.wikipedia.org/wiki/ISO_10303-21) (a closed surface written as an AP214 solid that CAD tools open, one face per plane, cylinder, cone, sphere or torus, or as AP242 triangles with `faces="tessellated"`; read through OpenCASCADE as a triangulation plus its NURBS B-rep, healed and sewn on request with `heal=True`, or, without it, as the triangles an AP242 file stores; its datums, tolerances and dimensions come along for `measure` to check a scan against) (`.step`, `.stp`),
> [STL](<https://en.wikipedia.org/wiki/STL_(file_format)>) (`.stl`),
> [Tecplot](http://paulbourke.net/dataformats/tp/) (`.dat`, `.tec`, and binary `.plt`; FE, ordered, polygonal and polyhedral zones; `.szplt` through a TecIO you supply),
> [TetGen .node/.ele](https://wias-berlin.de/software/tetgen/fformats.html),
> [Triangle .node/.ele/.poly](https://www.cs.cmu.edu/~quake/triangle.html),
> [SVG](https://www.w3.org/TR/SVG/) (2D drawing: 2D direct, 3D via skin projection; reads back only what meshio++ wrote, as planar) (`.svg`),
> [TikZ](https://tikz.dev/) (LaTeX 2D drawing: 2D direct, 3D via skin projection; reads back only what meshio++ wrote, as planar) (`.tikz`),
> [SU2](https://su2code.github.io/docs_v7/Mesh-File/) (`.su2`),
> [UGRID](https://www.simcenter.msstate.edu/software/documentation/ug_io/3d_grid_file_type_ugrid.html) (`.ugrid`),
> [VTI](https://docs.vtk.org/en/latest/vtk_file_formats/vtkxml_file_format.html) (VTK XML ImageData; a regular lattice) (`.vti`),
> [VTK](https://vtk.org/wp-content/uploads/2015/04/file-formats.pdf) (`.vtk`),
> [VTKHDF](https://docs.vtk.org/en/latest/vtk_file_formats/vtkhdf_file_format/index.html) (`.vtkhdf`; Kitware's HDF5-based VTK format: time, partitions and fields in one file, read by ParaView),
> [VTM](https://docs.vtk.org/en/latest/vtk_file_formats/vtkxml_file_format.html) (`.vtm`; a VTK XML multiblock index, one piece per cell block),
> [VTPD and VTPC](https://docs.vtk.org/en/latest/vtk_file_formats/vtkxml_file_format.html) (`.vtpd`, `.vtpc`; partitioned datasets and collections of them, with regions as their data assembly),
> [VTP](https://docs.vtk.org/en/latest/vtk_file_formats/vtkxml_file_format.html) (`.vtp`),
> [VTR](https://docs.vtk.org/en/latest/vtk_file_formats/vtkxml_file_format.html) (`.vtr`, VTK XML RectilinearGrid),
> [VTS](https://docs.vtk.org/en/latest/vtk_file_formats/vtkxml_file_format.html) (`.vts`, VTK XML StructuredGrid),
> [VTU](https://vtk.org/Wiki/VTK_XML_Formats) (`.vtu`; `appended=True`/`--appended` writes raw appended binary, VTK's own default layout, about a quarter smaller than inline binary with no base64),
> [WKT](https://en.wikipedia.org/wiki/Well-known_text_representation_of_geometry) ([TIN](https://en.wikipedia.org/wiki/Triangulated_irregular_network)) (`.wkt`),
> [XDMF](https://xdmf.org/index.php/XDMF_Model_and_Format) (`.xdmf`, `.xmf`),
> XYZ point clouds (headerless ASCII: `.xyz`, `.xyzn`, `.xyzrgb`, `.asc`, `.pts`, `.txt`),
> [Z88](https://z88.de/) (`z88i1.txt`, recognised by its file name, with its `z88o2.txt` displacements and `z88o3.txt` stresses),
> [Zarr](https://zarr.dev/) (`.zarr`, the PhysicsNeMo mesh layout).

Files only their vendor's software can read — Abaqus `.odb`, MSC Marc `.t16`, Femap `.modfem`, and Ansys results beyond the native `.rst` reader — have [vendor-runtime routes](https://loumalouomega.github.io/meshioplusplus/vendor_routes): scripts under [`contrib/`](contrib/) that run in the vendor's own Python and write a series meshio++ reads.

<p align="center">
  <img alt="" src="https://raw.githubusercontent.com/loumalouomega/meshioplusplus/master/doc/logo/logo-icon-square.png" width="64">
</p>

<p align="center">
  <a href="https://loumalouomega.github.io/meshioplusplus/architecture"><img alt="meshio++ architecture: one C++ core holding the format registry, the operations layer and one of three mesh backends; the Python, C, Fortran, Julia, R, WebAssembly and C++ surfaces over it; and the CLIs, viewers, MCP server, Blender add-on, ParaView plugin and PhysicsNeMo adapter built on those" src="https://raw.githubusercontent.com/loumalouomega/meshioplusplus/master/doc/public/diagrams/architecture.svg" width="100%"></a>
</p>

One C++ core, the language surfaces over it, and the tools built on them; the [architecture page](https://loumalouomega.github.io/meshioplusplus/architecture) is the map, with every box linked to the page that owns it.

Release v16.32.0 was about performance: the browser viewer renders from typed arrays instead of a VTP file, more readers and operations read through shared cursors and reuse scratch, `import meshioplusplus` loads formats lazily, and `transform` works on ragged meshes. C++ ABI 23 is a bump (`DistanceQuery` layout); see the [changelog](CHANGELOG.md) for details.

meshio++ ships a **C++20 core** (minimum tested compilers: **GCC 11+**, **Clang 16+**, **Apple Clang 15+**, **MSVC 2022+**, built with pybind11 + scikit-build-core) that reads and writes most formats with zero-copy numpy at the I/O boundary, plus optional HDF5/netCDF acceleration and a **selectable parallel backend** (`AUTO` by default — prefers OpenMP, then STL+TBB, then sequential; override with `-DMESHIOPLUSPLUS_PARALLEL_BACKEND=...`, including a bring-your-own [Kokkos](https://kokkos.org) host backend). Every format has a pure-Python fallback, so behaviour and file compatibility are identical whether or not the native libraries are present. For a standalone C++ build use `build/configure.sh` (Linux/macOS) or `build/configure.bat` (Windows). Full docs (install, data model, per-format options, CLI) live at [the documentation site](https://loumalouomega.github.io/meshioplusplus/) (sources under [`doc/`](https://github.com/loumalouomega/meshioplusplus/tree/master/doc)).

Install with

```
pip install meshioplusplus[all]
```

(`[all]` adds the h5py and netCDF4 runtime extras and the polyscope desktop viewer; `[addons]` adds the three LGPL add-on wheels described below. By default, meshio++ uses numpy and rich.) The base wheel is MIT and carries no copyleft code. OpenCASCADE, which STEP/IGES reading and the OpenCASCADE backend of CAD output (`fit_cad`, `to-cad`) need, is the separate `meshioplusplus-occt` wheel: `pip install "meshioplusplus[occt]"`. That wheel is licensed `MIT AND (LGPL-2.1-only WITH OCCT-exception-1.0)`, because that kernel is LGPL-2.1 with the OCCT exception; without it `fit_cad` uses its native backend. See [`LICENSE-BINARIES.md`](LICENSE-BINARIES.md) and [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md). You can then use the command-line tool

<!--pytest-codeblocks:skip-->

```sh
meshioplusplus convert    input.msh output.vtk   # convert between two formats

meshioplusplus info       input.xdmf             # show some info about the mesh

meshioplusplus compress   input.vtu              # compress the mesh file
meshioplusplus decompress input.vtu              # decompress the mesh file

meshioplusplus binary     input.msh              # convert to binary format
meshioplusplus ascii      input.msh              # convert to ASCII format

meshioplusplus merge      a.vtu b.vtu out.vtu    # merge meshes (optional --weld)

meshioplusplus transform  in.vtu out.vtu --translate 1,2,3   # affine transform
meshioplusplus mirror     half.vtu whole.vtu --keep-original  # reflect, cells right side out
meshioplusplus find-intersections skin.stl flags.vtu --segments cuts.vtu  # self-intersections
meshioplusplus thickness  shell.stl measured.vtu --min 1.5   # wall thickness per facet
meshioplusplus deviation  scan.ply nominal.stl dev.vtu --tolerance 0.05  # scan vs nominal
meshioplusplus extrude    profile.vtu slab.vtu --num-layers 4  # sweep a surface into a volume
meshioplusplus sweep-path profile.vtu pipe.vtu --rail axis.vtk  # sweep along a curved rail
meshioplusplus loft       a.vtu b.vtu c.vtu duct.vtu         # join matching sections
meshioplusplus sweep-hex  skin.inp solid.vtu                 # hexahedra between two caps
meshioplusplus untangle-curved p2.vtu valid.vtu              # curved cells, proved valid
meshioplusplus clean-quads quads.vtu cleaned.vtu             # doublets, irregular points
meshioplusplus pillow-hex hexes.vtu mended.vtu --region wall # a sheet under the wall
meshioplusplus clean      in.vtu out.vtu --weld              # weld / prune / de-dup
meshioplusplus crop       in.vtu out.vtu --bbox 0,0,0,1,1,1  # subset by region
meshioplusplus crop       in.vtu out.vtu --where "d<0"       # ... or by a data predicate
meshioplusplus select     in.vtu out.vtu --name inlet --kind side --seed 0,0,-1  # a named BC patch
meshioplusplus split      in.vtu 'out_{key}.vtu' --by type   # split by criterion
meshioplusplus stats      mesh.vtu                           # geometric statistics
meshioplusplus convert-cells in.msh out.vtu --mode simplexify  # hexes -> tetra
meshioplusplus subdivide  in.vtu out.vtu                      # polyhedral refinement, any 3D cell
meshioplusplus refine     in.vtu out.vtu --levels 2          # uniform subdivision
meshioplusplus refine     in.vtu out.vtu --where "q<0.3"     # adaptive, closed conformingly
meshioplusplus partition  in.vtu 'out_{part}.vtu' --nparts 4 # N balanced parts
meshioplusplus remesh-volume in.vtu out.vtu --cell-size 0.5  # retetrahedralize (isosurface stuffing)
meshioplusplus optimize-volume in.vtu out.vtu               # ODT-remesh a tet mesh (relocate + flips)
meshioplusplus adapt-volume in.vtu out.vtu --hgrad 1.5      # remesh a tet mesh to a graded size field
meshioplusplus adapt-surface in.stl out.vtu --hausd 0.01    # remesh a surface to sizes from its curvature
meshioplusplus smooth     in.vtu out.vtu --iterations 20     # relax node positions
meshioplusplus smooth     in.vtu out.vtu --method odt        # ODT smoothing, tet-only
meshioplusplus interpolate src.vtu tgt.vtu out.vtu           # transfer fields across meshes
meshioplusplus slice      in.vtu out.vtu --normal 0,0,1      # planar cross-section
meshioplusplus curvature  in.vtu out.vtu                     # per-vertex mean/Gaussian curvature
meshioplusplus normals    in.vtu out.vtu --split-angle 30    # point/cell normals, split at creases
meshioplusplus feature-edges in.stl edges.vtp --angle 45   # sharp/open/non-manifold edges as lines
meshioplusplus segment    in.stl patches.vtu --method primitive  # one patch per plane/cylinder/... as regions
meshioplusplus fit-primitives patches.vtu fits.vtu --json  # plane/sphere/cylinder/cone/torus per patch
meshioplusplus to-cad part.stl part.step                 # one STEP face per surface (any build; OpenCASCADE trims and checks)
meshioplusplus convert    in.stl part.step               # a closed skin as a CAD solid, coplanar facets merged
meshioplusplus convert    part.step part.cad.json        # a CAD model as Kratos IGA geometry (through OpenCASCADE)
meshioplusplus hausdorff  a.stl b.stl --max 1e-3             # worst-case distance; nonzero exit above it
meshioplusplus check      part.vtu -r "scaled_jacobian >= 0.2"  # quality gate: exit 1 on failure, 2 if unchecked
meshioplusplus regions    in.msh out.msh --union inlet=in_a,in_b --rename "Surface 3=Outlet"  # region algebra
meshioplusplus periodic   in.msh --slave inlet --master outlet --translate 2,0,0  # periodic node pairs
meshioplusplus graph      in.vtu part.graph --kind cell     # dual graph as a METIS file (or .grf: Scotch)
meshioplusplus geodesic   skin.stl dist.vtu --source 0     # surface distance from a point (heat method)
meshioplusplus parameterize bunny.stl bunny.obj             # a UV atlas, written as texture coordinates
meshioplusplus parameterize scan.stl scan.obj --method slim --pack-method skyline  # fewer charts, less stretch
meshioplusplus eigenmodes skin.stl modes.vtu -k 16         # lowest Laplace-Beltrami eigenpairs
meshioplusplus morph      duct.vtu moved.vtu --array d     # move the boundary, carry it into the mesh
meshioplusplus tile       terrain.ply terrain_tiles/          # 3D Tiles: stream a huge surface
meshioplusplus deform-arap skin.vtu bent.vtu --handles "12,0,0,1" --fixed-region clamp  # drag points, the rest turns
meshioplusplus deform-cage part.vtu cage.stl moved.stl bent.vtu  # carry a mesh along with a coarse cage
meshioplusplus untangle   deformed.vtu fixed.vtu          # repair inverted volume cells
meshioplusplus metric     flow.vtu sized.vtu --arrays m_p,m_T --target-vertices 20000  # combine metrics
meshioplusplus coordinates rotor.vtu cyl.vtu --arrays U     # vectors/tensors in cylindrical components
meshioplusplus hull       scan.xyz hull.stl                 # convex hull of a point cloud (--dimension 2: outline)
meshioplusplus point-normals scan.ply scan.pcd             # normals of a point cloud (plane fits, oriented)
meshioplusplus reconstruct scan.ply surface.stl            # a triangle surface through an oriented point cloud
meshioplusplus reconstruct scan.ply solid.stl --method screened_poisson  # closed, through noise and holes
meshioplusplus register   scan.ply design.stl --method point_to_plane --output aligned.vtu  # ICP
meshioplusplus delaunay   survey.pcd terrain.vtu            # Delaunay triangulation in x, y (z kept)
meshioplusplus delaunay-3d scan.xyz tets.vtu --alpha 0.1    # Delaunay tetrahedra, as an alpha shape
meshioplusplus completion bash > ~/.local/share/bash-completion/completions/meshioplusplus  # also zsh, fish
meshioplusplus convert    case.msh.gz case.vtu            # compressed input (.gz .bz2 .xz .zst .zip) read transparently
meshioplusplus convert    s3://bucket/run/out.vtu out.msh # remote input through fsspec (Python CLI, [remote] extra)
meshioplusplus diagnose   scan.stl                           # what is wrong with a mesh; exit 1 unless clean
meshioplusplus repair     in.vtu out.vtu                     # orientation, holes, bowties
meshioplusplus split-non-manifold in.vtu out.vtu            # cut non-manifold edges and bowtie points apart
meshioplusplus fill-holes in.vtu out.vtu                    # close holes with patches that match their rim
meshioplusplus fix-cell-orientation in.vtu out.vtu          # turn mirrored volume cells the right way round
meshioplusplus stitch in.vtu out.vtu                        # join borders that lie on each other, cut T-junctions
meshioplusplus remove-degenerate-faces in.vtu out.vtu       # collapse needles, flip caps
meshioplusplus resolve-self-intersections in.vtu out.vtu    # cut out crossing cells and refill
meshioplusplus wrap in.vtu out.vtu                          # a closed surface round a triangle soup
meshioplusplus wrap in.vtu out.vtu --local                  # the same, only round the defects
meshioplusplus repair-ladder in.vtu out.vtu                 # all of these in order, with a diagnosis before and after
meshioplusplus shrinkwrap in.vtu scan.stl out.vtu           # project onto a target surface
meshioplusplus sobolev-deform in.vtu out.vtu --array d --length-scale 0.5  # filter a displacement
meshioplusplus isosurface in.vtu out.vtu --array T --values 350  # level set of a field
meshioplusplus sdf        skin.stl field.vti --resolution 128,128,128  # signed distance field
meshioplusplus data gradient in.vtu out.vtu --array T           # grad / div / curl of a field
meshioplusplus data hessian  in.vtu out.vtu --array T           # second derivative, gradient's companion
meshioplusplus data estimate-error in.vtu out.vtu --array T --marking dorfler --marking-value 0.6  # ZZ error indicator + marking
meshioplusplus error-metric flow.vtu sized.vtu --array T --target-vertices 20000   # anisotropic metric for adapt
meshioplusplus vortex-criteria flow.vtu vortices.vtu --velocity U                  # Q, lambda2, Delta, ...
meshioplusplus vector-field-topology flow.vtu skeleton.vtu --array U               # critical points, separatrices
meshioplusplus helmholtz-hodge skin.vtu parts.vtu --array U                        # gradient + curl + harmonic
meshioplusplus dmd 'out_*.vtu' modes.vtu --field U --rank 8                        # modes with one frequency each
meshioplusplus data integrate in.vtu --array density            # total / mean, per region

meshioplusplus data info  mesh.vtu                           # summarize data arrays
meshioplusplus data calc  in.vtu out.vtu --point "s = norm(v)"   # derive a field
meshioplusplus data to-cell  in.vtu out.vtu --keys T         # point -> cell average
meshioplusplus data normalize in.vtu out.vtu --cell damage --to 0,1

meshioplusplus pipeline   settings.json                      # run a whole declarative
                                                             # read -> ops -> write chain
```

with any of the supported formats.

The same verbs are available as a **standalone C++ binary** that needs no Python: grab a ready-to-run, statically-linked build for Linux/macOS/Windows from the [GitHub Releases](https://github.com/loumalouomega/meshioplusplus/releases) page, or build it yourself with `build/configure.sh --cli --build` (or `-DMESHIOPLUSPLUS_BUILD_CLI=ON`). It links only the C++ core. Named [regions](https://loumalouomega.github.io/meshioplusplus/regions) — and so point/cell *sets* — are carried there since v8.1.0, so `info` lists them, `diff` compares them and `convert -s/-d` turns them into integer data and back.

A whole *chain* of operations can be described declaratively in one `settings.json` (`Input` → `Operations` → `Output`) and run with `meshioplusplus pipeline settings.json` — or `meshioplusplus.run_pipeline(...)` from Python, and the same engine from C/Fortran/Julia/R/WASM. `meshioplusplus.apply_operations(mesh, operations)` applies the same steps to a mesh in memory and returns `(mesh, report)`. See [the settings pipeline](https://loumalouomega.github.io/meshioplusplus/pipeline).

In Python, simply do

<!--pytest-codeblocks:skip-->

```python
import meshioplusplus

mesh = meshioplusplus.read(
    filename,  # string, os.PathLike, or a buffer/open file
    # file_format="stl",  # optional if filename is a path; inferred from extension
    # see meshioplusplus convert --help for all possible formats
)
# mesh.points, mesh.cells, mesh.cells_dict, ...

# mesh.vtk.read() is also possible
```

to read a mesh. To write, do

```python
import meshioplusplus

# two triangles and one quad
points = [
    [0.0, 0.0],
    [1.0, 0.0],
    [0.0, 1.0],
    [1.0, 1.0],
    [2.0, 0.0],
    [2.0, 1.0],
]
cells = [
    ("triangle", [[0, 1, 2], [1, 3, 2]]),
    ("quad", [[1, 4, 5, 3]]),
]

mesh = meshioplusplus.Mesh(
    points,
    cells,
    # Optionally provide extra data on points, cells, etc.
    point_data={"T": [0.3, -1.2, 0.5, 0.7, 0.0, -3.0]},
    # Each item in cell data must match the cells array
    cell_data={"a": [[0.1, 0.2], [0.4]]},
)
mesh.write(
    "foo.vtk",  # str, os.PathLike, or buffer/open file
    # file_format="vtk",  # optional if first argument is a path; inferred from extension
)

# Alternative with the same options
meshioplusplus.write_points_cells("foo.vtk", points, cells)
```

For both input and output, you can optionally specify the exact `file_format` (in case you would like to enforce ASCII over binary VTK, for example).

<details>
<summary><b>Mesh and data operations</b> — skin/surface extraction, quality, reorder, diff, merge, transform/clean/crop/split/stats, select (named regions), cell conversion, tessellation, subdivide/agglomerate, tet_to_poly/poly_to_tet, refine, undo-green, decimate, partition, remesh, MMG adaptation, smoothing, interpolation, slice, isosurface, derivatives, Hessian, error estimation, field integration, data ops (click to expand)</summary>

#### Skin extraction

`meshioplusplus.extract_skin` derives the boundary surface of a 3D volume mesh (the [Kratos `SkinDetectionProcess`](https://github.com/KratosMultiphysics/Kratos) face-hashing algorithm — faces occurring exactly once are boundary; points are compacted, `point_data` follows):

<!--pytest-codeblocks:skip-->

```python
vol = meshioplusplus.read("part.msh")     # tetra/hexa/wedge/pyramid mesh
skin = meshioplusplus.extract_skin(vol)   # triangle/quad/... surface mesh
```

The **STL and PLY writers do this automatically** for volume meshes (pass `skin=False` for the legacy drop-volume-cells behavior), and the **SVG/TikZ writers render 3D meshes** by projecting the skin through an orthographic camera (`azimuth`/`elevation`/`roll` in degrees, default the classic CAD isometric view) with painter's-algorithm depth ordering — that is exactly how the Stanford-bunny logo above is drawn.

#### Publication-quality vector figures

The SVG and TikZ writers can colour each face by a data array, turning them into figures you can drop straight into a paper — resolution-independent, and with **no extra dependency**: the colormaps are built into the core.

<!--pytest-codeblocks:skip-->

```python
annotated = meshioplusplus.attach_quality(mesh)
meshioplusplus.write(
    "quality.svg", annotated,
    color_by="quality:scaled_jacobian",   # or any point_data / cell_data name
    cmap="viridis",                       # viridis / coolwarm / turbo / magma / … (and *_r)
    colorbar=True,
)
```

<img alt="a bracket coloured by scaled Jacobian" src="https://raw.githubusercontent.com/loumalouomega/meshioplusplus/master/doc/public/images/color_by_quality.svg" width="85%">

*The bundled bracket coloured by element quality — the same figure `tools/gen_doc_images.py` regenerates.*

**Point data** colours a face by the mean of its corner values, **cell data** by its owning cell's value — for a volume mesh, tracked through the extracted skin's parent-cell provenance, so a per-cell material or metric lands on the right facet. Multi-component arrays reduce to a `component` or to their magnitude; `vmin`/`vmax` set the range (default: the drawn faces' finite range), and non-finite values take `nan_color`. From the command line:

<!--pytest-codeblocks:skip-->

```sh
meshioplusplus convert mesh.vtu figure.svg --color-by temperature --colorbar
```

Colouring is available from Python, from C++ directly, and from both CLIs; the flat C/Fortran/WebAssembly bindings reach these writers through the shared registry and always emit the default styling.

#### glTF export

`meshioplusplus.write("model.glb", mesh)` writes the surface of a mesh as [glTF 2.0](https://registry.khronos.org/glTF/specs/2.0/glTF-2.0.html), which three.js, Blender and every web dashboard load directly: the skin of volume cells, 2-D cells, lines and point clouds, one named node per cell region, with normals split at creases and every point field exported raw as an `_NAME` attribute. `color_by` also bakes a field through a colormap into `COLOR_0` with an unlit material. The output is Y-up and `float32`; the axis change, unit scale and recentring offset live on the root node rather than in the coordinates. `compression="meshopt"` writes a smaller file with the same values. See [glTF](https://loumalouomega.github.io/meshioplusplus/formats/gltf.html).

<!--pytest-codeblocks:skip-->

```python
meshioplusplus.write("model.glb", mesh)                                  # defaults
meshioplusplus.write("result.glb", mesh, color_by="temperature", cmap="turbo", scale=0.001)
```

<!--pytest-codeblocks:skip-->

```sh
meshioplusplus convert result.vtu result.glb --color-by temperature --split-angle 45
```

#### Surface extraction

`meshioplusplus.extract_surface` is the general form of skin extraction: it picks the dimension automatically (a volume mesh → boundary faces, a 2D surface mesh → boundary edges) and can record each facet's parent cell id (`record_parent_ids=True`). See the [surface extraction docs](https://meshioplusplus.readthedocs.io) (`doc/extract_surface.md`).

<!--pytest-codeblocks:skip-->

```python
surf = meshioplusplus.extract_surface(vol)                  # faces (or edges for a 2D mesh)
edges = meshioplusplus.extract_surface(sheet, record_parent_ids=True)
```

#### Mesh quality

`meshioplusplus.compute_quality` scores every cell on a set of geometric quality metrics (area/volume, scaled Jacobian, aspect ratio, skewness, interior/dihedral angles, warpage) and flags inverted/degenerate cells; `attach_quality` writes them back as `cell_data`. See `doc/mesh_quality.md`.

<!--pytest-codeblocks:skip-->

```python
report = meshioplusplus.compute_quality(mesh)
print(report["num_inverted"], "inverted cells")
annotated = meshioplusplus.attach_quality(mesh)   # metrics as cell_data
```

`meshioplusplus.check_quality(mesh, "scaled_jacobian >= 0.2; aspect_ratio <= 5 @ 1%")` turns the metrics into a pass/fail gate tested per cell, and the `check` CLI verb exits 1 when it fails and 2 when it could not run — what a CI job over meshes scripts; every report verb of both CLIs also takes `--json` with one shared, strictly valid shape. See `doc/mesh_quality.md` and `doc/cli.md`.

`meshioplusplus.check_conformity(mesh)` reports the hanging nodes, T-junctions and partly overlapping or unwelded facets of a mesh, flags the hanging points in `conformity:hanging`, and says which `find_interface` mode suits it; the `check-conformity` CLI verb exits 1 when the mesh is not conforming. See `doc/check_conformity.md`.

`meshioplusplus.check_tetrahedra(mesh)` counts the inverted, degenerate and overlapping tetrahedra of a mesh (the check behind the volume fix of `octree_mesh`), without changing it; the `check-tetrahedra` CLI verb exits 1 when any is found and 2 when it could not run, and the `CheckTetrahedra` pipeline step gates on it ([tetrahedron check](doc/check_tetrahedra.md)).

`meshioplusplus.find_intersections(mesh)` finds where a surface intersects itself, or with a second surface where two parts interpenetrate, by exact triangle–triangle tests: the cell pairs, the crossing segments as a line mesh and `intersections:count` per cell; the `find-intersections` CLI verb exits 1 when anything intersects. `meshioplusplus.thickness(mesh)` measures the wall thickness (or, outward, the clearance to the same or a second part) at every facet by a ray along its normal, into `thickness:distance`. See `doc/find_intersections.md` and `doc/thickness.md`.

`meshioplusplus.deviation(scan, reference)` measures a scan against its intended geometry: the signed distance of every scan point to a reference surface (positive outside it, excess material), with a far-side rule so a thin wall is not measured to its back face, or to a fitted primitive (`patch=` of a mesh `fit_primitives` wrote), and the report an inspection reads: min, max, mean, RMS, sigma, percentiles, a histogram, the share within a tolerance and a suggested colour range (`register=True` registers the scan first); `deviation_regions` turns the map into the connected regions of excess and missing material, with their areas and volumes, as named cell regions, `exaggerate` displaces the scan along its normals for a figure, and `colorize` bakes any field into PLY and glTF vertex colours, banded or continuous ([deviation](doc/deviation.md), [colorize](doc/colorize.md)).

#### Reordering / renumbering

`meshioplusplus.reorder` renumbers nodes and elements to reduce sparse-matrix bandwidth (Reverse Cuthill–McKee) or improve cache locality (Morton / Hilbert space-filling curves). It is a pure permutation — geometry and all data preserved — and returns the applied node/cell permutations so external arrays can be remapped. `compute_bandwidth` measures the before/after connectivity bandwidth. See `doc/reorder.md`.

<!--pytest-codeblocks:skip-->

```python
out = meshioplusplus.reorder(mesh, method="rcm")            # "morton" / "hilbert" too
out, node_perm, cell_perms = meshioplusplus.reorder(mesh, return_permutation=True)
print(meshioplusplus.compute_bandwidth(mesh), "->", meshioplusplus.compute_bandwidth(out))
```

#### Comparison (diff)

`meshioplusplus.diff` compares two meshes and reports whether they are equivalent within a tolerance (`abs_err <= atol + rtol*|expected|`), with a structured breakdown (points, cells, data, named sets) and an overall verdict (`identical` / `equal within tolerance` / `different`); `meshes_equal` is the boolean wrapper for test suites. An optional `unordered=True` mode matches nodes by spatial proximity, so a shuffled node order still compares equal. See `doc/diff.md`.

<!--pytest-codeblocks:skip-->

```python
assert meshioplusplus.meshes_equal(a, b, atol=1e-8)         # ideal in a regression test
report = meshioplusplus.diff(a, b, unordered=True)          # tolerant to shuffled node order
print(report["verdict"])
```

The `meshioplusplus diff a.vtu b.vtu` CLI verb sets a nonzero exit code when meshes differ, for direct use in CI / Makefiles.

#### Hausdorff distance, feature edges, region algebra and periodic pairs

Four analysis and editing operations (v16.23.0), each on every surface — Python, C++, C, Fortran, Julia, R, WASM, both CLIs and MCP. **`meshioplusplus.hausdorff_distance(a, b)`** is how far apart two surfaces are at their worst, the scalar a remeshing or format round trip is asserted on (`--max D` turns the CLI verb into a CI gate) — `doc/hausdorff.md`. **`meshioplusplus.feature_edges(mesh)`** writes the sharp, open, non-manifold and inconsistently wound edges as a line mesh; it is the one crease test `decimate` and `smooth` pin nodes with — `doc/feature_edges.md`. **`meshioplusplus.edit_regions(mesh, edits)`** unions, intersects, subtracts, renames, retags and deletes named regions — `doc/regions.md`. **`meshioplusplus.match_periodic_nodes(mesh, slave, master, translate=...)`** pairs the nodes two boundary regions share under a translation or rotation, the input of a periodic boundary condition — `doc/periodic.md`.

<!--pytest-codeblocks:skip-->

```python
d = meshioplusplus.hausdorff_distance(before, after, face_samples=4)["distance"]
edges = meshioplusplus.feature_edges(mesh, feature_angle=45)
mesh = meshioplusplus.edit_regions(mesh, [{"op": "union", "inputs": ["a", "b"], "output": "inlet"}])
pairs = meshioplusplus.match_periodic_nodes(mesh, "inlet", "outlet", translate=(2, 0, 0))
```

#### Skin to CAD: segment, fit primitives, STEP, CAD faces

The mesh-side half of reverse engineering a triangle skin into a CAD model, with no CAD kernel in the loop, on every surface — Python, C++, C, Fortran, Julia, R, WASM, both CLIs, MCP and the pipeline. **`meshioplusplus.segment(mesh)`** splits a surface into smooth patches by region growing, bounded by its feature edges, with a curvature test that separates a fillet from the planes it is tangent to, or, with `method="primitive"`, one patch per plane, cylinder, cone, sphere or torus its facets lie on; the patches come back as `segment:patch` cell data, a patch-adjacency table and one cell region each. **`meshioplusplus.fit_primitives(mesh)`** fits a plane, sphere, cylinder, cone or torus to each patch, deterministically, and keeps the simplest within tolerance — a fit outside it is reported as `none` with its residual, never rounded to a neat primitive. The **`step`** writer hands a closed skin to CAD as an AP214 B-rep solid with no CAD kernel, validated against OpenCASCADE: each fitted patch one analytic face (plane, cylinder, cone, sphere, torus) bounded by lines and circles, each flat region one planar face with its holes, not one face per triangle (`faces="facet"` keeps that layout). **`meshioplusplus.fit_cad(mesh, path)`** runs the chain on a raw skin and builds the solid: without a CAD kernel through its native backend (the analytic faces above), and with OpenCASCADE (included in the PyPI wheels and the release binaries, on by default from source; LGPL-2.1 with the OCCT exception) doing the whole CAD half: each fitted patch becomes an analytic face trimmed by its boundary, a rolling-ball fillet (of one radius or a radius varying along it, also between freeform faces) or a helical thread face (straight or rounded, with or without a cylinder beside it) its own face, and any other patch no primitive explains a freeform B-spline face (split first into pieces a plane or an unrolled cylinder parametrises), sewn into a checked solid and written as STEP a CAD tool can edit (or as Kratos CAD JSON), with anything the kernel cannot build demoted to facets, never silently wrong; since v17.2.0 a chamfer, a conic blend, a tapered or variable-pitch thread and a corner where blends meet (a vertex blend) get their own faces too (every surface, WASM through its full artifact; `to-cad` in both CLIs). Since v17.11.0 the loop is iterative and tolerance-driven, each stage off by default: **`meshioplusplus.refine_patches(mesh)`** (or `fit_cad(refine_segmentation=True)`) refines a segmentation by variational shape approximation, splitting by seeded RANSAC, merging and absorbing until the patches stop moving; `freeform_general=True` fits a patch the height-field B-spline cannot hold over a conformal disc parametrisation with parameter correction and knot insertion; and `snap_junctions`, `extend_surfaces`, `sew_tolerance` and `face_deviation` tighten the edges and measure each face's two-sided distance to the skin. `freeform_mode="adaptive"` (unreleased) turns what no primitive or feature explains into B-spline faces even without a CAD kernel, cutting non-discs along their topology, climbing a refine/re-parametrise/split ladder and giving every face it still demotes a reason, with the share of the skin left as facets in the report; `freeform_mode="network"` lays such a region out in quads and fits them as B-spline patches that share their edge curves exactly, G1 across them, in both backends (a topology-optimised hook keeps well under one per cent of its area as facets, from a quarter), and the native solid comes back as trimmed NURBS for Kratos CAD JSON too; `local_refine="thb"` (experimental) refines with truncated hierarchical B-splines; `constrain_primitives=True` (unreleased) fits related primitives together in both backends, so a turned part's cylinders, cones, tori and dome share one axis exactly, its shoulders are exactly perpendicular to it and nearly equal radii are one radius. See [skin to CAD](https://loumalouomega.github.io/meshioplusplus/cad_fit) and [fit CAD](https://loumalouomega.github.io/meshioplusplus/fit_cad).

<!--pytest-codeblocks:skip-->

```python
seg = meshioplusplus.segment(skin, curvature_tolerance=1.0, min_patch_cells=20)
fit, report = meshioplusplus.fit_primitives(seg, tolerance=2e-3, return_report=True)
fit.field_data["fit:patch_params"]   # per patch: point, axis, radii, half-angle
meshioplusplus.write("part.step", fit)                      # analytic faces, no CAD kernel
solid = meshioplusplus.fit_cad(fit, "part_cad.step")         # trimmed and checked (OpenCASCADE)
meshioplusplus.fit_cad(meshioplusplus.read("bracket.stl"), "bracket.step")  # raw skin, one face per surface
```

**`meshioplusplus.face_support(solid, scan)`** says how much of each face of a fitted solid the scan supports (measured, partial or inferred, `repair`'s fills counting as unmeasured), **`fit_cad_iterate(scan)`** segments, fits and builds in rounds towards a target share within tolerance, re-segmenting the worst faces finer, and **`constrain_primitives(skin)`** relates fitted primitives under control (forced and forbidden relations, tolerances, a report of every relation with its residual). See [closing the CAD loop](doc/fit_cad_loop.md) and [constraining primitives](doc/constrain_primitives.md). **`recognize_holes(skin, solid)`** reads the drilled holes off a fitted skin (through, blind, counterbore, or unclassified with a reason) and the rectangular grids and bolt circles they make, with dimensions, empty sites and outliers; the desktop application rebuilds a plate from an edited pattern. See [recognising holes](doc/recognize_holes.md). **`profile_solid(sketch, features)`** extrudes or revolves a `fit_curves` sketch into a solid and fillets, chamfers or shells it, through OpenCASCADE, written as STEP ([profile solids](doc/profile_solid.md)).

<!--pytest-codeblocks:skip-->

```python
solid, rounds = meshioplusplus.fit_cad_iterate(scan, "part.step", part_class="cast", return_report=True)
marked, support = meshioplusplus.face_support(solid, scan, return_report=True)
```

#### Isogeometric layer: evaluate, refine, sample NURBS models

The NURBS model a reader keeps beside its mesh (`mesh.info["nurbs"]` for MFEM NURBS meshes, `mesh.info["brep"]` for Kratos CAD JSON, STEP and IGES) can be acted on directly, on every surface (Python, C++, C, Fortran, Julia, R, WASM, both CLIs, MCP): **`iga_refine`** inserts knots and elevates degrees exactly, with the geometry, the NURBS fields and a trimmed face's trimming loops unchanged; **`iga_evaluate`** returns points, first derivatives, normals and the trimming test at parametric coordinates; **`iga_sample`** samples a model into Lagrange cells again; **`iga_bezier_extract`** cuts one patch into VTK Bezier cells; **`iga_remove_knots`** removes knots within a tolerance. A refined MFEM model writes back as an `MFEM NURBS mesh`. See [isogeometric layer](doc/iga.md).

<!--pytest-codeblocks:skip-->

```python
mesh = meshioplusplus.read("pipe-nurbs.mesh", file_format="mfem")
fine = meshioplusplus.iga_refine(mesh, subdivisions=2, elevate=1)   # exact: same geometry
meshioplusplus.write("fine.mesh", fine, file_format="mfem")         # patches intact
ev = meshioplusplus.iga_evaluate(fine, [[0.3, 0.7, 0.4]], derivatives=1)
```

#### Named regions from geometry (select)

**`meshioplusplus.select(mesh, name, kind)`** writes one named point, cell or side region chosen by a box, half-space or ball, a `cell_data`/`point_data` or quality threshold, a node-connected component, or a smooth patch grown from a seed point across the edges `feature_edges` would not draw — the boundary-condition patch or contact surface a solver deck names, reproducible from a script. Everything else is left bit-identical. See [`doc/select.md`](doc/select.md).

<!--pytest-codeblocks:skip-->

```python
mesh = meshioplusplus.select(mesh, "inlet", "side", seed=(0.0, 0.0, -1.0))
mesh = meshioplusplus.select(mesh, "slivers", quality=("min_dihedral", "<", 10))
```

#### Interfaces and contact

`meshioplusplus.region_adjacency(mesh, regions=None)` extracts conforming facets shared by Cell regions (or by cell blocks when fewer than two Cell regions exist). `find_interface` matches two parts by shared node ids or geometric proximity, `contact_pairs` projects a Point region onto master facets, and `split_interface` duplicates point fans along a Side region with optional cohesive elements. The API and tolerances are documented in [`doc/region_adjacency.md`](doc/region_adjacency.md).

```python
facets, report = meshioplusplus.find_interface(mesh, "part_a", "part_b", return_report=True)
contacts = meshioplusplus.contact_pairs(slave_mesh, "slave_nodes", "master_boundary")
split = meshioplusplus.split_interface(mesh, report["side_a"], add_cohesive=True)
```

The Python CLI provides `region-adjacency`, `find-interface`, `contact-pairs`, and `split-interface`; the native CLI provides `region-adjacency`.

#### Merge / combine

`meshioplusplus.merge` combines two or more meshes into one: it concatenates points (offsetting connectivity so indices stay valid), merges cell blocks by type, concatenates data (per a configurable `data_policy`), and tags each cell's origin. With `weld=True` it fuses coincident nodes across inputs within `atol` using a spatial hash (never O(N²)) — the standard way to stitch adjacent blocks into a watertight mesh. Overlapping set / field-data names are namespaced by source id. See `doc/merge.md`. `meshioplusplus.merge_partitions` is its counterpart for a domain decomposition: it drops each piece's halo and merges the owned cells by global id, so a ghosted `partition` comes back as the serial mesh; see `doc/merge_partitions.md`.

<!--pytest-codeblocks:skip-->

```python
combined = meshioplusplus.merge([a, b, c])                 # concatenate
welded = meshioplusplus.merge([left, right], weld=True, atol=1e-8)  # fuse the shared interface
```

#### Editing (transform / clean / crop / split) and statistics

A bundle of dependency-free mesh-editing utilities:

- **`meshioplusplus.transform`** — apply an affine transform (translate / scale / rotate / 4×4 matrix / unit-scale) to the points; connectivity and data are carried through. See `doc/transform.md`.
- **`meshioplusplus.mirror`** — reflect across a plane with every cell right side out (a reflecting `transform` leaves them inverted); `keep_original=True` makes a whole model from a half, the points on the plane shared. See `doc/mirror.md`.
- **`meshioplusplus.clean`** — weld coincident points (spatial hash), drop degenerate and duplicate cells, and remove orphaned points, in one toggleable pass. See `doc/clean.md`.
- **`meshioplusplus.crop`** — extract the part of a mesh inside a bounding box or half-space, pruning unused points (`mode="all"`/`"any"`). See `doc/crop.md`.
- **`meshioplusplus.split`** — partition a mesh into several by cell type, connected component (flood-fill), region (`cell_sets` / integer tag), or one piece per named Cell region (`by="regions"`, cross-binding, not a partition — overlapping regions overlap). See `doc/split.md`. `meshioplusplus regions` (CLI) / `read_metadata(...)["regions"]` lists a mesh's regions cheaply, without a full read where possible.
- **`meshioplusplus.compute_stats`** — geometric statistics (bounding box, centroid, per-type counts, area, signed/unsigned volume, inverted cells) — the geometric complement to `info`. See `doc/stats.md`.

<!--pytest-codeblocks:skip-->

```python
out = meshioplusplus.transform(mesh, rotate=("z", 90))
out = meshioplusplus.clean(mesh, weld=True, atol=1e-8)
sub = meshioplusplus.crop(mesh, bbox=[0, 0, 0, 1, 1, 1])
pieces = meshioplusplus.split(mesh, by="type")             # {"triangle": ..., ...}
s = meshioplusplus.compute_stats(mesh)                     # dict of measures
```

#### Cell conversion (linearize / simplexify / elevate)

**`meshioplusplus.convert_cells`** converts a mesh's *element representation* — which cell types it is built from — while leaving the object it describes intact. See `doc/convert_cells.md`.

- **`mode="linearize"`** — every higher-order cell becomes its linear base (`tetra10` → `tetra`, `hexahedron27` → `hexahedron`), keeping the corner connectivity verbatim and pruning the nodes that become unreferenced.
- **`mode="simplexify"`** — every cell is decomposed into simplices of the same topological dimension (`quad` → 2 `triangle`, `hexahedron` → 6 `tetra`, `wedge` → 3, `pyramid` → 2, an n-gon into an (n−2)-triangle fan). No points are added, each parent's `cell_data` is replicated to its children, and every emitted simplex is positively oriented with volume conserved.
- **`mode="elevate"`** — every linear cell is promoted to its serendipity quadratic counterpart (`triangle` → `triangle6`, `hexahedron` → `hexahedron20`), adding one node per unique edge at the edge midpoint with `point_data` set to the endpoint mean.

<!--pytest-codeblocks:skip-->

```python
linear = meshioplusplus.convert_cells(mesh, mode="linearize")
tets = meshioplusplus.convert_cells(mesh, mode="simplexify")   # hexes -> tetra
quadratic = meshioplusplus.convert_cells(mesh, mode="elevate")
```

Each mode is idempotent on cells it does not apply to, so it is safe on a mixed-order mesh, and output is byte-identical across mesh backends and thread counts.

#### Curved tessellation

**`meshioplusplus.tessellate`** isoparametrically subdivides the five higher-order cell types (`triangle6`/`quad8`/`quad9`/`tetra10`/`hexahedron27`, deliberately excluding `hexahedron20` — see `doc/tessellation.md`) onto a refinement lattice, using each cell's own shape functions so a curved boundary tessellates onto the curve rather than being chopped straight. Unlike `convert_cells(mode="simplexify")`, it records a full provenance map (`Tessellation.source_point`/`source_cell`) from every synthetic point and tessellated cell back to the higher-order cell it was carved out of, so a prediction made on a tetrahedron is written onto the hexahedron it was carved out of via `Tessellation.gather`/`.scatter`/`.aggregate`. `fields=True` (default) interpolates the input's own `point_data`/`cell_data` onto the tessellated mesh. The kernel is in the C++ core, so the native CLI, every flat binding (C, Fortran, Julia, R, WASM) and the pipeline's `Tessellate` step run it too. See `doc/tessellation.md`.

<!--pytest-codeblocks:skip-->

```python
tess = meshioplusplus.tessellate(mesh, levels=2)
mp.write("curved_bracket_tessellated.vtu", tess.mesh)
```

#### Smooth subdivision, surface booleans, units and surface queries

**`meshioplusplus.subdivide_surface`** applies Loop (triangles) or Catmull-Clark (polygons to quads) subdivision with Hoppe crease and boundary rules, interpolating the point data through the same weights (see `doc/subdivide_surface.md`). **`meshioplusplus.mesh_boolean`** unions, subtracts or intersects two closed triangle surfaces through a registered provider, Manifold (`pip install "meshioplusplus[manifold]"` or `-DMESHIOPLUSPLUS_WITH_MANIFOLD=ON`; see `doc/mesh_boolean.md`). **`set_field_unit`** and **`convert_units`** declare the physical units of the data and convert a mesh to a consistent unit system, and **`set_mesh_crs`** with `convert_coordinates(system="crs")` reprojects georeferenced points through PROJ or pyproj; Selafin, MED and CGNS carry the units and LAS and UGRID netCDF the CRS in their own fields (see `doc/units.md`). **`meshioplusplus.SurfaceQuery`** builds a surface's ray and nearest-point hierarchies once for many batches of `cast_rays` and `closest_points` (see `doc/ray_queries.md`). Every one is on every surface: C++, Python, C, Fortran, Julia, R, Octave/MATLAB, WASM, both CLIs, MCP and the pipeline (SurfaceQuery as an in-memory handle).

#### Polyhedral refinement (subdivide)

**`meshioplusplus.subdivide`** splits every eligible 3D cell into one polyhedral child per face, connected to a new interior point. `refine` and `decimate` both raise by name on a polyhedron, pointing at `convert_cells(mode="simplexify")` — both are built on fixed same-type subdivision templates, and an arbitrary polyhedron has none. `subdivide` needs no per-type table at all: tabulated types (reduced to corners for a quadratic variant) and existing polyhedron blocks are handled uniformly, so the same code covers every 3D cell type the mesh already supports. Automatically conforming (no closure, no hanging nodes), unlike `refine`. See `doc/subdivide.md`.

<!--pytest-codeblocks:skip-->

```python
out = meshioplusplus.subdivide(mesh, record_parent_ids=True)
```

#### Polyhedral coarsening (agglomerate)

**`meshioplusplus.agglomerate`** merges groups of cells into single larger polyhedral cells — the many-to-one counterpart to `subdivide`. `decimate` raises by name on a polyhedron, pointing at `convert_cells(mode="simplexify")` — its fixed-template QEM edge collapse has no analogue for merging arbitrary polyhedral cells. `agglomerate` is a genuinely different algorithm: greedy seed-and-grow over the mesh's shared-face dual, absorbing face-adjacent neighbours by accumulated shared-face area until a target group size; each group emits one polyhedron whose faces are exactly its external boundary, conserving volume exactly. Non-volume blocks pass through unchanged; points are never pruned or renumbered (`clean(mesh, remove_orphans=True)` is the follow-up for a minimal point set). See `doc/agglomerate.md`.

<!--pytest-codeblocks:skip-->

```python
coarse = meshioplusplus.agglomerate(mesh, target_group_size=8)
# fuse coplanar faces and keep groups compact
coarse, report = meshioplusplus.agglomerate(
    mesh, merge_coplanar_faces=True, min_sphericity=0.7, return_report=True
)
```

#### Tetrahedral ⇄ polyhedral conversion

**`meshioplusplus.tet_to_poly`** converts a tetrahedral mesh into its polyhedral (median) dual — the tet-to-poly conversion CFD meshers perform: one polyhedron per vertex, bounded by the ring of tetrahedron and triangle centroids around each edge and, on the boundary, by the boundary triangles' pieces, fused while their normals agree within `feature_angle` so feature edges and corners survive. A vertex on an interface between `tetra` blocks gets one cell per block. **`meshioplusplus.poly_to_tet`** goes back: `convert_cells(mode="simplexify")`, except that a polyhedron that already is a tetrahedron becomes that one `tetra`. See `doc/tet_poly.md`.

<!--pytest-codeblocks:skip-->

```python
poly, report = meshioplusplus.tet_to_poly(tets, return_report=True)
poly = meshioplusplus.tet_to_poly(tets, dual="voronoi")  # flat faces, orthogonal to the cells' lines
tets_again = meshioplusplus.poly_to_tet(poly)  # valid and volume-conserving, not the original
```

#### Refinement

**`meshioplusplus.refine`** subdivides cells into congruent children of the *same* cell type, increasing a mesh's resolution: `line` → 2, `triangle` → 4, `quad` → 4, `tetra` → 8, `wedge` → 8, `hexahedron` → 8, with `levels=n` applying the templates `n` times. Given a **selection** — a cell list, a region name, or a `cell_data` threshold — it refines only those cells and resolves the resulting hanging nodes, so the output is still conforming. See `doc/refine.md`.

New nodes sit at the midpoints of the parent's edges, quad faces and (hexahedron only) body, and carry the mean of that entity's corner values for every `point_data` array — so a linear field is interpolated exactly. Mid-edge and quad-face-centre nodes are **shared** between every cell touching the entity, so the refined mesh has no hanging nodes; each parent's `cell_data` row is replicated to its children.

`record_hierarchy=True` attaches two persistent `cell_data` arrays, `refine:cell_id`/`refine:parent_id`: a stable identity that survives across separate `refine` calls — **a link between two meshes, not a tree inside one**, resolved by a multigrid caller against the sequence of meshes it keeps.

<!--pytest-codeblocks:skip-->

```python
fine = meshioplusplus.refine(mesh)                      # one level
finer = meshioplusplus.refine(mesh, levels=2)           # 64x the cells in 3D
tagged = meshioplusplus.refine(mesh, record_parent_ids=True)

# adaptive: refine the worst cells and close up conformingly around them
graded = meshioplusplus.refine(
    meshioplusplus.attach_quality(mesh),
    where="quality:scaled_jacobian < 0.3",
    record_levels=True,                                 # colour by refine:level
)

# multigrid: keep the coarse mesh, resolve the fine mesh's parent ids against it
fine = meshioplusplus.refine(coarse, cells=[4, 8], record_hierarchy=True)
```

Children inherit the parent's orientation (zero newly-inverted cells for a well-oriented input), and volume is conserved — exactly for `tetra` always, and for `wedge`/`hexahedron` when the parent is affine. Higher-order cells, `pyramid`, and ragged blocks have no same-type subdivision and raise by name.

#### Green-element undo

**`meshioplusplus.undo_green(coarse, fine)`** restores `refine`'s transitional ("green") cells back to their original parent — the standard rule for selective refinement: before a new pass touches a region a prior pass already closed up, restore the transitional cell to its parent and re-split from scratch, rather than refining the transitional children directly (which degrades element quality without bound over repeated passes). It is a **two-mesh** operation, like `interpolate`: `coarse` is the mesh a prior `refine(coarse, ..., record_hierarchy=True, record_levels=True)` call was run on, `fine` is that call's output. Since `refine`'s point map is always the identity, a green parent's exact connectivity and cell_data are already sitting, byte-for-byte, in `coarse` — so this is a lookup and substitution, not a reconstruction. See `doc/undo_green.md`.

<!--pytest-codeblocks:skip-->

```python
fine = meshioplusplus.refine(coarse, cells=[4, 8], record_hierarchy=True, record_levels=True)
# ... later, decide to refine a different region ...
undone = meshioplusplus.undo_green(coarse, fine)
redone = meshioplusplus.refine(undone, cells=[12, 19], record_hierarchy=True, record_levels=True)
```

#### Decimation

**`meshioplusplus.decimate`** is `refine`'s inverse: it *reduces* a surface mesh's face count by greedy quadric-error-metric (Garland–Heckbert) edge collapse, preserving shape, boundaries and features. Exactly one stopping criterion is given — `ratio` (fraction of faces to keep), `target_faces`, or `max_error` — and the output is all-triangle (`quad`/`polygon` blocks are triangulated first, block structure kept 1:1). See `doc/decimate.md`.

<p align="center">
<img alt="a refined sphere before and after decimation to 25% of its faces" src="https://raw.githubusercontent.com/loumalouomega/meshioplusplus/master/doc/public/images/decimate_before_after.png" width="85%">
</p>

<!--pytest-codeblocks:skip-->

```python
coarse = meshioplusplus.decimate(mesh, ratio=0.25)            # keep 25% of the faces
coarse = meshioplusplus.decimate(mesh, target_faces=5000)     # absolute face budget
coarse, report = meshioplusplus.decimate(mesh, max_error=1e-6, return_report=True)
```

Boundary vertices (once-used-edge test) and feature vertices (the endpoints of [feature edges](https://loumalouomega.github.io/meshioplusplus/feature_edges): an edge whose two faces' normals differ by more than `feature_angle`, default 30°) are pinned by default, so an open patch keeps its outline exactly and a cube keeps its corners; the link condition and a normal-flip guard reject any collapse that would change topology, create a non-manifold edge, or fold the surface. Float `point_data` blends along the collapsed edge; integer arrays keep the survivor's value. Volume meshes raise by name — run `extract_surface` first, then decimate the skin.

#### Volume decimation

**`meshioplusplus.decimate_volume`** is `decimate`'s volume-mesh sibling — a separate operation, not a mode on it — reducing a **tetrahedral** mesh's cell count by greedy quadric-error-metric **tet**-edge collapse. Unlike `decimate`, boundary vertices *participate* by default (`preserve_boundary=False`): every vertex accumulates a quadric from its incident boundary-triangle planes only, so a purely interior vertex's quadric is exactly zero and interior-only edges are scored by squared length instead, always ranking behind boundary-touching collapses. See `doc/decimate_volume.md`.

<!--pytest-codeblocks:skip-->

```python
coarse = meshioplusplus.decimate_volume(mesh, ratio=0.25)             # keep 25% of the tets
coarse = meshioplusplus.decimate_volume(mesh, target_cells=5000)      # absolute tet budget
coarse, report = meshioplusplus.decimate_volume(mesh, max_error=1e-6, return_report=True)
```

Validity is guarded by an exact vertex-link set-equality condition, a duplicate-tet check, and a tet-inversion guard, plus — for boundary-touching collapses — `decimate`'s own ring/shared-face link condition and normal-flip check reused over the mesh's own outer skin. Tet-only: any non-tetra 3D block raises by name pointing at `convert_cells(mode="simplexify")`.

#### Partitioning

**`meshioplusplus.partition`** decomposes a mesh into exactly N balanced pieces for domain decomposition — the count-driven complement to the criterion-driven `split`. See `doc/partition.md`.

- **SFC** (the default fallback, always available, dependency-free): cells are cut into contiguous ranges along a Hilbert space-filling curve of their centroids — equal-weight part sizes differ by at most one cell, `weights=<cell_data>` balances a per-cell cost instead, and the assignment is deterministic and byte-identical across mesh backends and thread counts.
- **KaHIP** (the optional quality path): the shared-face dual graph goes through [KaHIP](https://github.com/KaHIP/KaHIP)'s serial `kaffpa()`, which actively minimizes the edge cut. Configure `imbalance` (default 3%), `mode` (`fast`/`eco`/`strong`, default `eco` — eco/strong carry the quality) and `seed`. **KaHIP is MIT-licensed like meshio++ itself, so enabling it changes nothing about licensing**; it is bring-your-own (`-DMESHIOPLUSPLUS_WITH_KAHIP=ON` + `KAHIP_ROOT`, Conan `with_kahip`, vcpkg feature `kahip` — next to the HDF5/zstd-style optional deps), links only the serial interface (no MPI), and `pip install meshioplusplus[kahip]` gives pure-Python installs the same quality path via the MIT `kahip` wheel. Requesting it where absent fails by name — never a silent downgrade.

<!--pytest-codeblocks:skip-->

```python
pieces = meshioplusplus.partition(mesh, 4)                    # list of 4 meshes
labels = meshioplusplus.partition_labels(mesh, 4)             # per-block Int64 part ids
quality = meshioplusplus.partition(mesh, 16, method="kahip", mode="strong")
```

Pieces keep the input's block structure 1:1, so they recombine into the input: every cell lands in exactly one piece. `ghost_layers=N` instead grows each piece by N shared-node layers of its neighbours' cells (an MPI-style halo), tagged `partition:ghost`.

#### Geodesic distance (heat method)

**`meshioplusplus.geodesic_distance(mesh, sources)`** measures the distance along a triangle surface from source points (ids, or a region's points) to every point, as `geodesic:distance` point data, by Crane et al.'s heat method over the surface's own cotangent operators: a heat step, its normalised gradient, a Poisson solve. Deterministic, about 1% accurate on a sphere at `h = 0.04`, on every surface — Python, C++, C, Fortran, Julia, R, WASM, both CLIs (`geodesic`), the pipeline (`GeodesicDistance`) and MCP. See `doc/geodesic.md`.

<!--pytest-codeblocks:skip-->

```python
out = meshioplusplus.geodesic_distance(skin, "inlet")   # the points of a region
d = out.point_data["geodesic:distance"]
```

#### Intrinsic Delaunay triangulation

**`meshioplusplus.intrinsic_delaunay(mesh)`** returns the cotangent Laplacian and lumped mass of a triangle surface over its intrinsic Delaunay triangulation: edges are flipped in the metric of their lengths alone, so needle and cap triangles leave no negative weight on an interior edge while no point moves. `mesh_operator`, `geodesic_distance`, `laplacian_eigenmodes` and `spectral_descriptors` take it as `intrinsic_delaunay=True`. C++ core only, on every binding. See `doc/intrinsic_delaunay.md`.

#### Streamlines

**`meshioplusplus.streamlines(mesh, "U", seeds=200)`** follows a point vector field through the mesh and returns the paths as a mesh of line segments with `IntegrationTime` (the field's own time, negative behind the seed), `Speed`, `SeedId` and the field, by fixed-step RK4 or adaptive Dormand–Prince 5(4), in a volume or on a surface, from a count of seeds or explicit points; the reason each line stopped is in the report. C++ core only. See `doc/streamlines.md`.

#### UV parameterization

**`meshioplusplus.parameterize(mesh)`** gives a triangle surface a UV atlas: it cuts the surface into charts, flattens each without flipping a triangle (least-squares conformal maps, else mean-value coordinates, the kernels `fit_cad` uses), halves a chart that stretches too much, and shelf-packs the charts into the unit square. The result is split at its seams and carries `uv` point data, which the OBJ (`vt`), glTF (`TEXCOORD_0`) and USD (`primvars:st`) writers turn into texture coordinates, and their readers turn back. `method="slim"` keeps in one chart what a conformal map folds, with less stretch, and `pack_method="skyline"` fills the square better. On every surface — Python, C++, C, Fortran, Julia, R, WASM, both CLIs (`parameterize`), the pipeline (`Parameterize`) and MCP. See `doc/parameterize.md`.

**`meshioplusplus.bake_texture(mesh, array)`** draws a point or cell array into an RGBA texture through `uv`, so a field travels as a picture: glTF embeds it as the base-colour texture and OBJ writes it beside the file with a `.mtl` (`usemtl` groups are cell regions both ways). Python, C++, both CLIs (`bake-texture`) and MCP. See `doc/bake_texture.md`.

<!--pytest-codeblocks:skip-->

```python
out, report = meshioplusplus.parameterize(bunny, return_report=True)
meshioplusplus.write("bunny.glb", out)   # TEXCOORD_0 from out.point_data["uv"]
```

#### Metric toolbox

**`meshioplusplus.prepare_metric(mesh, arrays)`** intersects the anisotropic metrics of several fields (so one mesh resolves them all), normalises the result to a target vertex count (continuous-mesh L^p), clamps its sizes and grades it, with no MMG needed: the input `adapt` takes. See [metric toolbox](doc/metric.md).

<!--pytest-codeblocks:skip-->

```python
m = meshioplusplus.prepare_metric(mesh, ["m_p", "m_T"], target_vertices=20000, gradation=1.5)
```

#### Untangling

**`meshioplusplus.untangle(mesh)`** repairs inverted tetrahedra, hexahedra, wedges and pyramids by moving nodes until every corner has a positive signed volume (Escobar et al.'s untangling functional), keeping the connectivity and, by default, the boundary, and moving only the nodes near the tangles. See [untangling](doc/untangle.md).

<!--pytest-codeblocks:skip-->

```python
fixed = meshioplusplus.untangle(meshioplusplus.read("deformed.vtu"))
```

#### Mesh morphing

**`meshioplusplus.morph(mesh, displacement)`** moves the boundary (or chosen points) by a prescribed displacement and carries it into the rest of the mesh by a harmonic extension with Jacobian-based stiffening, in increments for large motions, refusing a result with inverted cells: shape optimisation and fluid–structure mesh motion. See [morphing](doc/morph.md).

<!--pytest-codeblocks:skip-->

```python
moved = meshioplusplus.morph(fluid, "wall_motion", steps=4)
```

**`meshioplusplus.deform_arap(mesh, points, positions)`** drags a few points of a surface or a volume and lets the rest follow by turning rather than by shearing, so a bent bar keeps its section. **`meshioplusplus.deform_cage(mesh, cage, cage_deformed)`** carries a mesh of any kind along with a coarse closed cage around it, by mean value or Green coordinates. See `doc/deform_arap.md` and `doc/deform_cage.md`.

#### Laplacian eigenmodes

**`meshioplusplus.laplacian_eigenmodes(surface, num_modes)`** computes the lowest eigenpairs of a triangle surface's Laplace–Beltrami operator (cotangent stiffness against lumped mass) as `laplacian:modes` point data and `laplacian:eigenvalues` field data: spectral positional encodings for graph networks, and shape descriptors. Repeated eigenvalues come out whole (a sphere's `l (l + 1)`, `2 l + 1` times). See [eigenmodes](doc/eigenmodes.md).

<!--pytest-codeblocks:skip-->

```python
out = meshioplusplus.laplacian_eigenmodes(skin, 16)
encoding = out.point_data["laplacian:modes"]   # (n, 16)
```

#### Cylindrical and spherical coordinates

**`meshioplusplus.convert_coordinates(mesh, system, axis=..., arrays=[...])`** records each point's `(r, θ, z)` or `(r, θ, φ)` about an axis as point data and rewrites the named vector and tensor fields in the local basis of each point (a cell's at its centroid), the components rotating machinery and pressure vessels are read in; `inverse=True` turns them back. The points do not move. See [coordinates](doc/coordinates.md).

<!--pytest-codeblocks:skip-->

```python
out = meshioplusplus.convert_coordinates(rotor, "cylindrical", arrays=["U"])
u_r, u_theta, u_z = out.point_data["U"].T
```

#### Sections to sketches

**`meshioplusplus.sections(scan, direction, offsets)`** cuts a surface at parallel planes and walks each section into ordered polylines (`slice(chain=True)` for one plane), and **`fit_curves`** turns them into lines, arcs and circles within a tolerance, in the section plane's 2-D frame, stored on the mesh as the `sketch:*` data a drawing or a CAD profile reads; the [DXF](doc/formats/dxf.md) writer emits that sketch as the entities every CAD sketcher, laser cutter and CNC post-processor imports. **`silhouette`** outlines a part along a direction, holes included, grown or shrunk by a clearance or extruded into a nest or a foam insert ([silhouette](doc/silhouette.md)). STEP takes a sketch as curves and **`write_step_elements`** writes fitted primitives as exact faces and solids a CAD user can snap to ([STEP](doc/formats/step.md#elements)). See [chained sections](doc/slice.md#chained-sections) and [fit curves](doc/fit_curves.md).

<!--pytest-codeblocks:skip-->

```python
profile = meshioplusplus.sections(scan, direction=(0, 0, 1), offsets=[2.0])
sketch, report = meshioplusplus.fit_curves(profile, tolerance=0.01, return_report=True)
meshioplusplus.write("profile.dxf", sketch)  # LINE, ARC and CIRCLE entities, 1:1

nest = meshioplusplus.silhouette(scan, (0, 0, 1), clearance=0.5)  # the outline, 0.5 of play
meshioplusplus.write("profile.step", sketch)  # the same pieces as STEP curves
meshioplusplus.write_step_elements("datums.step", fitted)  # fitted planes, cylinders, ... as exact CAD
```

#### Measuring a scan: elements, dimensions and GD&T

**`meshioplusplus.measure(scan, spec)`** fits the elements a drawing refers to (planes, bores, spheres, from cell regions or seed points), constructs lines and points from them, and reports distances, angles and the GD&T form, orientation and location tolerances against nominals and limits, PASS or FAIL; **`align_datums`** lays the part on its 3-2-1 datums and `deviation(element=...)` measures against any element. See [measure](doc/measure.md).

<!--pytest-codeblocks:skip-->

```python
measured, report = meshioplusplus.measure(scan, "inspection.json")
aligned, matrix = meshioplusplus.align_datums(measured, "A", "B", origin="C")
```

#### Diagnosing a mesh

**`meshioplusplus.diagnose(mesh)`** reports everything that is wrong with a mesh in one read-only pass and says whether meshio++ can repair it: duplicate points, degenerate and duplicate cells, open and non-manifold edges, bowtie points, inconsistent winding, inside-out components, self-intersections and T-junctions of a surface, and the inverted, tangled, flat and non-conforming cells of a volume. On the command line it is a gate, with exit status 1 unless the mesh is clean. See [diagnose](doc/diagnose.md).

```python
report = meshioplusplus.diagnose(meshioplusplus.read("scan.stl"))
report["verdict"], report["surface"]["num_boundary_edges"]   # ("repairable", 42)
```

#### Repairing a mesh

**`meshioplusplus.repair_ladder(mesh)`** runs every repair operation in order, repeats them while that helps, and says what is left. Each is also an operation of its own: [`split_non_manifold`](doc/split_non_manifold.md), [`fill_holes`](doc/fill_holes.md), [`fix_cell_orientation`](doc/fix_cell_orientation.md), [`stitch`](doc/stitch.md), [`remove_degenerate_faces`](doc/remove_degenerate_faces.md) and [`resolve_self_intersections`](doc/resolve_self_intersections.md). [`wrap`](doc/wrap.md) makes a new closed surface round a soup that is past mending. See [the repair ladder](doc/repair.md#the-repair-ladder).

<!--pytest-codeblocks:skip-->

```python
mesh, report = meshioplusplus.repair_ladder(meshioplusplus.read("scan.stl"), return_report=True)
report["fully_repaired"], report["after"]["surface"]["num_boundary_edges"]
```

#### Scan editing: islands, normals and clipping

**`meshioplusplus.remove_islands(scan)`** drops the crumbs a scanner leaves (the connected components whose diagonal, area or cell count is below a threshold, a fraction of the whole mesh's by default), **`flip_normals`** reverses the winding of every cell or a region's with no point moved, **`clip`** cuts a surface by a plane, keeps a side and caps the cut so a closed part stays closed, and **`offset_surface`**, **`thicken`** and **`hollow`** move a surface along its normals, turn it into a closed shell or give a solid an inner wall. See [remove islands](doc/remove_islands.md), [flip normals](doc/flip_normals.md), [clip](doc/clip.md) and [offset](doc/offset_surface.md).

<!--pytest-codeblocks:skip-->

```python
clean = meshioplusplus.remove_islands(scan)
lower = meshioplusplus.clip(clean, (0, 0, 10), (0, 0, 1))  # closed below z = 10
shell = meshioplusplus.thicken(scan, 2.0)  # a closed shell, the scan outside
```

#### Rigid registration (ICP)

**`meshioplusplus.register_rigid(source, target)`** finds the rotation and translation laying a scan onto its design (or one run's mesh onto another's) by iterative closest points, point-to-point or point-to-plane, and returns the 4 × 4 matrix `transform` applies. `initial="auto"` needs no start (the best of the 24 candidates laying the two principal frames onto each other), `source_region` keeps a fixture out of the fit and `adaptive_trim` drops far pairs. `register_landmarks` solves picked point pairs, `auto_align` poses a scan on its largest flat face or a cylinder on its axis without a nominal, and `find_symmetry_plane` finds the plane a part is symmetric about, which `mirror(plane="auto")` reflects across. See [rigid registration](doc/registration.md).

<!--pytest-codeblocks:skip-->

```python
matrix, report = meshioplusplus.register_rigid(scan, design, method="point_to_plane", initial="auto")
aligned = meshioplusplus.transform(scan, matrix=matrix)
posed = meshioplusplus.auto_align(scan)
plane = meshioplusplus.find_symmetry_plane(design)
```

#### Point-cloud normals

**`meshioplusplus.estimate_normals(points, k=16)`** gives every point of a scan a normal from its `k` nearest neighbours' plane fit, oriented consistently (a spanning tree over the neighbour graph, then outward) or towards a viewpoint, as the `normals` array the PCD and XYZ writers emit. See [point-cloud normals](doc/point_normals.md).

<!--pytest-codeblocks:skip-->

```python
scan = meshioplusplus.estimate_normals(meshioplusplus.read("scan.ply"), k=24)
meshioplusplus.write("scan.pcd", scan)   # with normal_x normal_y normal_z
```

#### Surface reconstruction

**`meshioplusplus.reconstruct_surface(cloud)`** turns an oriented point cloud into a triangle surface: the zero level set of the signed distance to the samples' tangent planes (Hoppe et al. 1992), cut by marching tetrahedra on a band of lattice cells about the samples. Normals come from the cloud's `normals` array or are estimated; an open scan stays open. `method="screened_poisson"` returns a closed surface instead, through noise and holes, and `"ball_pivoting"` makes triangles between the samples themselves. See [surface reconstruction](doc/reconstruct_surface.md).

<!--pytest-codeblocks:skip-->

```python
surface = meshioplusplus.reconstruct_surface(meshioplusplus.read("scan.ply"))
meshioplusplus.write("scan.stl", surface)
```

#### Convex hull and Delaunay triangulation

**`meshioplusplus.convex_hull(points)`** is the closed hull of scattered points (a `triangle` surface, or with `dimension=2` the `x, y` outline as a `line` loop), its vertices the extreme points alone with `hull:point_id`; **`meshioplusplus.delaunay_2d(points)`** triangulates the points' `x, y` coordinates, every point keeping its `z` and data, so survey scatter becomes a terrain, refined to a size and a least angle and through given lines when asked. **`meshioplusplus.delaunay_3d(points)`** fills the hull with Delaunay tetrahedra, or with `alpha` the part where the points are dense. Every decision is an exact predicate: coplanar, cocircular and cospherical points need no tolerance, and the order of the points does not matter. See [hull](doc/hull.md).

<!--pytest-codeblocks:skip-->

```python
hull = meshioplusplus.convex_hull(meshioplusplus.read("scan.xyz"))
terrain = meshioplusplus.delaunay_2d(meshioplusplus.read("survey.pcd"))
tets = meshioplusplus.delaunay_3d(meshioplusplus.read("scan.xyz"), alpha=0.1)
```

#### Adjacency graphs (CSR) and METIS / Scotch files

**`meshioplusplus.adjacency(mesh, kind)`** returns the mesh's graph in compressed-sparse-row form, `(indptr, indices)`: `"node"` (nodes joined by a cell edge), `"clique"` (nodes sharing a cell: the sparsity pattern of an assembled FEM matrix) or `"cell"` (cells sharing a facet: the dual graph partitioners cut), sorted, symmetric and byte-identical on every backend. **`write_graph`** writes it as a METIS `.graph` or a Scotch `.grf` file for an external partitioner. Both are on every surface — Python, C++, C, Fortran, Julia, R, WASM, both CLIs (`graph`) and MCP. See `doc/adjacency.md`.

<!--pytest-codeblocks:skip-->

```python
indptr, indices = meshioplusplus.adjacency(mesh, "clique")   # FEM preallocation pattern
meshioplusplus.write_graph("mesh.graph", mesh, "cell")        # gpmetis mesh.graph 16
```

#### Surface remeshing (ACVD clustering)

**`meshioplusplus.remesh`** replaces a **surface** mesh's own triangulation with a new, near-uniformly-sized, well-shaped one at a caller-chosen vertex count, by approximated centroidal Voronoi diagram (ACVD) clustering — the one resolution-changing operation that does not inherit the input's element shapes, so it can *raise* quality at every target count rather than only remove elements. See `doc/remesh.md`.

<!--pytest-codeblocks:skip-->

```python
out = meshioplusplus.remesh(mesh, num_clusters=5000)
out = meshioplusplus.remesh(mesh, num_clusters=5000, metric="quadric")       # preserves sharp edges/corners
out = meshioplusplus.remesh(mesh, num_clusters=5000, metric="anisotropic", max_anisotropy=4.0)
```

`metric="isotropic"` (default) is fast and rounds sharp features; `"quadric"` (Garland-Heckbert error) pins clusters onto edges/corners instead; `"anisotropic"` shapes clusters with a local curvature tensor, elongating elements along low-curvature directions. The output has entirely **new** points and connectivity — no point/cell map — so `point_data`/`cell_data`/named regions are dropped and `field_data` carries through; transfer a field onto the result with `interpolate`/`conservative_interpolate`.

#### Adaptation with MMG (optional backend)

**`meshioplusplus.adapt`** remeshes a simplicial mesh to a constant size, a size field or an anisotropic metric through [MMG](https://www.mmgtools.org/): `mmg3d` for tetrahedra, `mmg2d` for planar triangles, `mmgs` for surfaces. Cell and side regions come back under their names, required points and regions survive exactly, and `metric_from_hessian` turns a `hessian` into the metric. **`discretize_levelset`** embeds a level set's isovalue conformally between an `inside` and an `outside` region, and **`mesh_domain`** triangulates the planar domain a line mesh bounds, holes left out by a point inside each, and **`move`** moves a mesh by a displacement of part of its boundary with MMG's Lagrangian mode (an MMG built with ELAS, GPL-3.0). MMG is LGPL-3.0 and bring-your-own (`-DMESHIOPLUSPLUS_WITH_MMG=ON`, `build/build-mmg.sh`), so the published wheels do not carry it. See `doc/mmg.md`.

#### Volumetric remeshing (isosurface stuffing)

**`meshioplusplus.remesh_volume`** is `remesh`'s volumetric sibling — the tet-mesh counterpart `decimate_volume` needed but could not itself provide, since QEM edge collapse can only remove elements. It retetrahedralizes a **volume** mesh (or a closed surface, unlike `remesh`) at a caller-chosen resolution by isosurface stuffing over a body-centered cubic (BCC) lattice, generating an entirely new mesh rather than working on the input's own cells. See `doc/remesh_volume.md`.

<!--pytest-codeblocks:skip-->

```python
out = meshioplusplus.remesh_volume(mesh, cell_size=0.5)
out = meshioplusplus.remesh_volume(mesh, resolution=(64, 64, 64))
out, report = meshioplusplus.remesh_volume(mesh, cell_size=0.5, return_report=True)
print(report["num_tets"], report["min_dihedral"], report["max_dihedral"])
```

Every dihedral angle lies between 10.7 and 164.8 degrees, whatever the shape, and the boundary is manifold wherever no two parts of the surface are closer than the cells. `method="cut"`, the default until v24.0.0, warps the lattice and cuts it: its worst angles are not bounded and some boundary edges can be non-manifold (`num_non_manifold_edges`). Implemented from the published description of Labelle and Shewchuk's isosurface stuffing (SIGGRAPH 2007) only.

#### Volume meshes on an octree (graded tetrahedra fitted to a skin)

**`meshioplusplus.octree_mesh`** meshes the inside of any skin (STL, OBJ, a volume mesh's boundary; holes and self-intersections are tolerated through the fast winding number) on a 2:1-balanced octree whose leaves follow a size field (curvature, sharp features, thin gaps, a user array). The default output is a conforming graded tetrahedral mesh: a graded BCC lattice cut to the skin by isosurface stuffing, sharp corners and edges snapped, then optimised under a guard that never worsens the extreme dihedral angles; `skin_grading="uniform"` gives Labelle and Shewchuk's 10.7°–164.8° bound. `output="castellated"` gives the inside leaves as hexahedra with the `surrogate_boundary` side region and `sdf:distance`/`sdf:closest_point`, for embedded and Shifted Boundary Method solvers. `output="hex"` gives hexahedra only, on one grid at the skin's size, or with `hex_grading="graded"` the all-hexahedral dual of the graded octree, conforming through the transition schemes of Livesu, Pitzalis and Cherchi (ported from CinoLib). The same operation is in C++, C, Fortran, Julia, R, WASM, both CLIs (`octree-mesh`), the pipeline (`OctreeMesh`) and MCP. See `doc/octree_mesh.md`.

<!--pytest-codeblocks:skip-->

```python
tets, report = meshioplusplus.octree_mesh(skin, min_size=0.02, max_size=0.2, return_report=True)
print(report["num_tetrahedra"], report["min_dihedral"], report["warnings"])
cells = meshioplusplus.octree_mesh(skin, output="castellated", min_size=0.02)
```

#### Surface meshes from CAD (conforming triangulation of a B-rep)

**`meshioplusplus.mesh_cad_surface`** triangulates the faces of a CAD model (a Kratos CAD JSON read, or STEP and IGES through OpenCASCADE) into one conforming surface mesh at a target edge size, with no CAD kernel: every B-rep edge is sampled once and shared by the faces that use it, so a closed solid comes out watertight, and each face is a constrained Delaunay triangulation of its parameters on Shewchuk's exact predicates, lifted onto the surface. A face that cannot be meshed is reported by index and reason, never meshed wrong, and the output is identical across backends and thread counts. `min_angle` refines each face by Delaunay refinement until its triangles' smallest angles on the surface reach the bound (guaranteed to 20.7 degrees away from small input angles and poles, which are reported), and `smooth_iterations` smooths the inside under a guard that never lowers a star's smallest angle. `order=2` or `3` writes curved `triangle6` or `triangle10` elements whose nodes lie on the exact surfaces and edges, each proved valid everywhere inside by a Bézier bound on its Jacobian or kept straight-sided and reported. `curvature_deviation` and `cells_across_gaps` size the mesh by the model's curvature and its thin parts through one gradation-limited field (`grading`), `pole_rings` grades the triangles around a pole, and a triangle that would lift folded is refined away. Sizes can be given per face (`face_sizes`), per edge (`edge_sizes`) or by a `background` mesh, with the report naming the edges that hold a face finer than asked; `virtual_edges` skips the slivers of edges a model splits its rims into, and `metric="varying"` meshes each face in its surface's own metric, so stretched faces and the sphere's poles meet `min_angle` too. A face whose parameters are unusable (a side collapsed onto a point, a pole) can be meshed in a flattening of its own coarse mesh (`reparam_condition_number`), a sliver face with the neighbour it meets tangentially (`virtual_faces`), and the gaps a STEP or IGES model declares edge by edge are accepted with `model_tolerances` (both on by default since v19.0.0); `lop_corners` lops acute corners (Pav and Walkington 2005) and states, on planar faces, the angle bound that proves; `metric_background` sizes the triangles by an anisotropic metric from a field's Hessian (`R |Λ| Rᵀ / (8 metric_error)`, Loseille and Alauzet 2011), so they stretch along a layer. `untangle` moves the nodes of folded curved elements on the surface and along the CAD edges to keep them curved and valid (Toulorge et al. 2013), and `quads="dominant"` recombines triangle pairs into quads by a maximum-weight matching (Remacle et al. 2012; `quad_pairs="greedy"` pairs best first) while `quads="all"` leaves no triangle at all, curved `quad9` at `order=2` and `quad16` at `order=3`, sized by the same sources; curved meshes work on flattened and merged faces too, and `metric_array` takes a field itself, its Hessian computed on the background. `triangulate_polygon_2d` exposes the planar triangulator, with the same `min_angle`. A settings pipeline carries the model a CAD read returns to a `MeshCadSurface` step, Gmsh 4.1 output gives every CAD face its own physical surface, and `octree_mesh` fills a closed result with tetrahedra whose dihedral angles keep inside the isosurface-stuffing bound, or `tetrahedralize` in one call (its octree backend, or Netgen keeping the triangles). The same operation is in C++, C, Fortran, Julia, R, WASM, both CLIs (`mesh-cad-surface`) and MCP, and a scheduled job measures it on real STEP models beside Gmsh's own meshes (`tools/cad_corpus.py`). See `doc/mesh_cad.md`.

<!--pytest-codeblocks:skip-->

```python
surface, report = meshioplusplus.mesh_cad_surface(meshioplusplus.read("part.cad.json"), 0.1, return_report=True)
print(report["num_failed"], report["num_open_edges"], report["min_angle_deg"])
```

**`meshioplusplus.project_to_cad`** moves a mesh's points back onto the CAD model it was made from, by the `cad:face` and `cad:edge` cell data `mesh_cad_surface` writes, so a smoothing or an adaptation that knows no CAD can be put back on the model; points that land outside their face's trims are reported, never clamped. See `doc/project_to_cad.md`.

**`meshioplusplus.boundary_layer`** grows prismatic layers from a triangle and quad surface: `num_layers` layers of wedges and hexahedra along the most normal normals (Aubry and Löhner 2009), the first `first_height` thick and growing by `growth`, stopped short of the surface across a gap and where the last layer's front would cross itself or the surface (`front_check`), and halved, then collapsed into pyramids and tetrahedra (or, with `collapse="layers"`, grown fewer layers) where a cell would fold. See `doc/boundary_layer.md`.

**`meshioplusplus.extrude`** and **`meshioplusplus.revolve`** sweep a surface into a volume, or a curve into a surface, along a vector (graded layers) or around an axis (the cells on the axis collapsing into pyramids, tetrahedra and wedges): the swept cells only, with `bottom`/`top` (`start`/`end`) and `side` regions, the input's regions and data carried; extruding `rectangle` gives `box` exactly. See `doc/extrude.md`.

**`meshioplusplus.tile`** writes a surface as an OGC 3D Tiles 1.1 directory, a level-of-detail pyramid of `.glb` tiles that meet without cracks and carry the fields and regions as numbers. The [browser viewer](https://loumalouomega.github.io/meshioplusplus/viewer/) and CesiumJS stream it, so tens of millions of triangles open at once. See `doc/tile.md`.

**`meshioplusplus.sweep_path`** carries a surface along a curved rail in frames that do not twist, open or closed, and **`meshioplusplus.loft`** joins sections of the same connectivity through linear, Catmull-Rom or spline paths. **`meshioplusplus.sweep_hex`** fills a solid between two caps with hexahedra and wedges, holes included, from a skin whose wall is layers of quads. See `doc/sweep_path.md` and `doc/sweep_hex.md`.

**`meshioplusplus.check_curved_jacobian`** proves the sign of the Jacobian over the whole of every curved cell of orders 1 to 4, and **`meshioplusplus.untangle_curved`** moves nodes until the cells are proved valid. **`meshioplusplus.clean_quads`** removes doublets and irregular points of a quad surface, and **`meshioplusplus.pillow_hex`** puts a sheet of hexahedra under a skin, so that none is flattened by two of its faces. See `doc/untangle_curved.md`, `doc/clean_quads.md` and `doc/pillow_hex.md`.

**`meshioplusplus.tetrahedralize`** fills a closed triangle surface (a `mesh_cad_surface` result, a boundary layer's cap) with tetrahedra, nested shells becoming regions and `cad:face` side regions: through its octree backend in every build (isosurface stuffing, the boundary fitted within a reported distance), through its `native` backend in every build too (`backend="native"`: constrained Delaunay tetrahedra on exact predicates, the surface's triangles kept), or through Netgen's nglib, an optional backend that also keeps them exactly (LGPL-2.1, linked dynamically when built with `-DMESHIOPLUSPLUS_WITH_NETGEN=ON`; `backend="auto"` takes it when present), or through an installed TetGen or Gmsh program run as a separate process (`backend="tetgen"`, `"gmsh"`), the surface kept too, or through an installed fTetWild (`backend="ftetwild"`), whose boundary is fitted within its envelope and the distance reported. An installed `cdt` or `delmesher` runs the same way. See `doc/tetrahedralize.md`. **`meshioplusplus.remesh_quads`** remeshes a triangle surface into field-aligned quads through an installed QuadriFlow or Instant Meshes, also run as a separate process: a sphere comes out all quads with a mean scaled Jacobian of 0.99 and its worst quad at 0.25 to 0.58 (by seed) where recombining a mesher's triangles leaves 0.12 at its poles. See `doc/remesh_quads.md`.

**`meshioplusplus.cut_level_set`** returns the part of a mesh that one or several level sets select (`point_data` arrays or planes, combined by an expression such as `"wall < 0 and hole > 0"`): the pieces of every cell family they cross, on one side or on the interface, the uncut cells inside, point data interpolated and cell data and regions carried; **`cut_quadrature`** gives quadrature rules on that part, the cut-cell quadrature of unfitted finite elements, quadratic level sets included on `triangle6`/`tetra10`. Both run [CutCells](https://github.com/sclaus2/CutCells) (MIT), an optional dependency (`-DMESHIOPLUSPLUS_WITH_CUTCELLS=ON`, `build/build-cutcells.sh`) the Linux and macOS wheels link. See `doc/cut.md`.

**`meshioplusplus.error_size`** turns `estimate_error`'s per-cell indicator into a per-point size by Zienkiewicz and Zhu's adaptive procedure, a `background` for `mesh_cad_surface`, so an adaptation re-meshes from the CAD model. See `doc/error_size.md`.

<!--pytest-codeblocks:skip-->

```python
layers, report = meshioplusplus.boundary_layer(surface, 1e-3, num_layers=8, growth=1.25, return_report=True)
slab = meshioplusplus.extrude(meshioplusplus.rectangle(dims=(8, 4)), (0.0, 0.0, 0.5), num_layers=6, ratio=1.2)
body = meshioplusplus.revolve(meshioplusplus.rectangle(dims=(4, 8)), angle=270.0, num_layers=12)
back = meshioplusplus.project_to_cad(meshioplusplus.smooth(surface, iterations=10), meshioplusplus.read("part.cad.json"))
volume, report = meshioplusplus.tetrahedralize(surface, max_size=0.1, return_report=True)  # Netgen if built, else octree
```

#### ODT remeshing (relocate + flip connectivity)

**`meshioplusplus.optimize_volume`** raises a tetrahedral mesh's worst element quality by *ODT remeshing* — relocating vertices AND changing connectivity. It is the genuine "ODT remeshing" and the third member of a trio whose other two each do half the job: `smooth(method="odt")` moves points on *fixed* connectivity, `remesh_volume` discards the input's tets for a fresh lattice mesh. It alternates the ODT vertex relocation with quality-improving topological **flips** (2-3 and 3-2), **predicate-free** — a flip is applied only when a pure signed-volume test finds the local configuration convex and the minimum scaled Jacobian strictly improves (no in-sphere/Delaunay predicate). See `doc/optimize_volume.md`.

<!--pytest-codeblocks:skip-->

```python
out = meshioplusplus.optimize_volume(mesh)                       # a tetrahedral mesh
out, report = meshioplusplus.optimize_volume(mesh, return_report=True)
print(report["min_dihedral_before"], report["min_dihedral_after"])  # never lower, by default
```

By default (`objective="worst"`) it raises the least dihedral angle and never lowers it — guarded relocation, 2-3 flips, edge removal, multi-face removal and worst-cell smoothing (Freitag and Ollivier-Gooch 1997; Klingner and Shewchuk 2007), taking Netgen's optimised sphere from 17.4 to 32.4 degrees; `objective="energy"` is the ODT energy with scaled-Jacobian flips it ran alone up to v18.0.0. See [`doc/optimize_volume.md`](doc/optimize_volume.md).

For the tetrahedra still bad after that, `insert_vertices=True` adds vertices and `reconnect=True` searches the best tetrahedra of small cavities; both are off by default. The flips touch only interior faces/edges, so the boundary surface is preserved exactly (watertight in ⇒ watertight out); without `insert_vertices` the point set is invariant, so `point_data`/`field_data` and named Point regions carry through while `cell_data`/Cell/Side regions are dropped. Tet-only, and (like `remesh_volume`) C++-core only.

#### Size-field tetrahedral remeshing

**`meshioplusplus.adapt_volume`** turns a valid but over-refined tetrahedral mesh, typically `octree_mesh`'s graded output, into one with fewer, better-shaped tetrahedra: it collapses, splits, swaps and smooths towards an isotropic size field with a gradation and a bound on how far the boundary moves, keeping corners, ridges, materials, regions and boundary tags. Every edit is guarded by exact orientation tests and a quality floor, and the output is byte-identical across backends and thread counts. It is native and MIT-licensed, an alternative to the LGPL MMG backend's `adapt`. See `doc/adapt_volume.md`.

<!--pytest-codeblocks:skip-->

```python
out, report = meshioplusplus.adapt_volume(tets, hgrad=1.5, return_report=True)
print(report["num_tets_before"], report["num_tets_after"], report["max_boundary_deviation"])
tets = meshioplusplus.octree_mesh(skin, post_adapt=True, adapt_hgrad=1.5)  # the same as a post-stage
```

#### Size-field surface remeshing

**`meshioplusplus.adapt_surface`** does the same for a triangle surface: sizes from its curvature, a gradation, a bound on the distance to the input, and corners, ridges, open borders, materials and regions kept. It aims at triangles of at least 30 degrees, and says how many it left below and why. It is the step between a scan or a CAD export and a mesher that keeps the skin's triangles. See `doc/adapt_surface.md`.

<!--pytest-codeblocks:skip-->

```python
out, report = meshioplusplus.adapt_surface(skin, return_report=True)
print(report["num_triangles_after"], report["min_angle_after"], report["max_deviation"])
```

#### Smoothing

**`meshioplusplus.smooth`** relaxes point coordinates to improve element shape, leaving topology and every data value alone: **only the points move**. See `doc/smooth.md`.

Three methods. **Laplacian** (`x <- x + lambda*L(x)`, the edge-neighbour centroid displacement) smooths strongly per pass but shrinks — over 40 iterations on a jittered 8×8 quad grid it contracts the bounding box by 57%. **Taubin** (the default) follows each `+lambda` pass with a larger-magnitude `-mu` pass that deliberately un-shrinks, leaving the same grid 3.6% smaller. **ODT** (optimal-Delaunay-triangulation smoothing, **tet-only**) instead moves each free interior vertex to the closed-form volume-weighted average of its incident tets' circumcenters — the "ODT" half of the volumetric-remeshing roadmap item, closed as *smoothing on existing connectivity* rather than remeshing. Neighbours for Laplacian/Taubin are the nodes joined by an actual cell *edge*, not the element clique, so a structured hex block is a fixed point rather than being bevelled toward a sphere. Boundary nodes, feature nodes (the endpoints of [feature edges](https://loumalouomega.github.io/meshioplusplus/feature_edges) — on a surface mesh its own creases as well as the corners of its boundary), an optional `frozen` mask, and the nodes of blocks whose edge topology is unknown are all pinned by default, and the inversion guard rejects any move that would turn a valid cell inverted.

<!--pytest-codeblocks:skip-->

```python
relaxed = meshioplusplus.smooth(mesh)                          # 10 Taubin iterations
harder = meshioplusplus.smooth(mesh, iterations=40)            # shrink-free even so
lap = meshioplusplus.smooth(mesh, method="laplacian", lambda_=0.4)  # note the underscore
odt = meshioplusplus.smooth(tet_mesh, method="odt", iterations=10)  # tet-only, C++-core only
out, report = meshioplusplus.smooth(mesh, return_report=True)  # nodes moved, max displacement
```

`lambda_` carries a trailing underscore because `lambda` is a Python keyword, and a negative value means "this method's own default" (0.5 Laplacian, 0.33 Taubin). Point and cell counts, connectivity, `cell_data`, `field_data`, `point_data` values and the points array's dtype all come through unchanged, and output is byte-identical across mesh backends and thread counts.

#### Field transfer (interpolation)

**`meshioplusplus.interpolate`** samples a **source** mesh's data arrays onto a **target** mesh — the first cross-mesh operation that transfers data (diff compares, merge concatenates). The result is a copy of the target, its own geometry/data/sets preserved exactly, with the requested source arrays sampled on: source `point_data` at the target's points, source `cell_data` by nearest source-cell centroid. `method="nearest"` (default) copies the nearest source point's value bit-for-bit; `method="barycentric"` simplexifies the source first and interpolates linearly — exact on a linear field — with `default_value`/`extrapolate` deciding what happens outside the source domain. Both search grids are bucket-grid spatial hashes (never O(N²)), and output is byte-identical across backends, thread counts and the C++/numpy boundary. See `doc/interpolate.md`.

<!--pytest-codeblocks:skip-->

```python
coarse = meshioplusplus.read("solution.vtu")   # carries point_data "T"
fine = meshioplusplus.read("remeshed.vtu")
mapped = meshioplusplus.interpolate(coarse, fine, method="barycentric")
meshioplusplus.write("mapped.vtu", mapped)
```

**`meshioplusplus.conservative_interpolate`** is a separate, mass-preserving sibling: over the region the two meshes share, `sum(target value * target measure)` equals `sum(source value * source measure)`, a property `interpolate`'s pointwise sampling does not have. Both meshes are simplexified first (accepting ragged/polyhedron blocks for free), overlapping simplex pairs are measured with an exact geometric clip (Sutherland-Hodgman in 2D, a bounded tetrahedron-tetrahedron clip in 3D), and a target cell's value is the overlap-measure-weighted mean of every source cell it intersects. Unlike `interpolate`, an unset `arrays` transfers every source `point_data` **and** `cell_data` array. `point_data` is transferred by composition (`point_data_to_cell_data` → the same clip algorithm → `cell_data_to_point_data`), a layered approximation rather than exact nodal conservation. C++-core only, with no pure-Python fallback (the 3D clip's discrete branches could disagree near a degenerate overlap). See `doc/conservative_interpolate.md`.

#### Slicing / cross-sections

**`meshioplusplus.slice`** computes the planar cross-section of a mesh — the actual intersection of the mesh with a plane, one topological dimension below the cut cells: a 3D volume mesh yields a `triangle`/`quad` surface, a 2D surface mesh a `line` mesh. Unlike `crop` (plane mode), which keeps whole cells on one side, `slice` computes the intersection and lowers the dimension. It uses robust marching tetrahedra (the input is simplexified first, so each cell's cross-section is a well-defined convex primitive), deduping crossing points on shared edges into single nodes so the section is watertight, and winding every face consistently toward the `+normal` side. Each section cell inherits its parent's `cell_data`; `record_parent_ids=True` attaches `slice:parent_cell`, and `point_data` is interpolated at the cut. Output is byte-identical across backends, thread counts and the C++/numpy boundary. See `doc/slice.md`.

<!--pytest-codeblocks:skip-->

```python
vol = meshioplusplus.read("part.vtu")                          # a tetra/hex/wedge mesh
section = meshioplusplus.slice(vol, origin=(0, 0, 0.5), normal=(0, 0, 1))
meshioplusplus.write("section.vtu", section)                  # a triangle/quad surface at z=0.5
```

(`slice` shadows the Python built-in only as a module attribute — `meshioplusplus.slice` is intended.)

#### Isosurfaces / contours

**`meshioplusplus.isosurface`** computes the level set of a scalar field — the locus where a `point_data` array equals a given isovalue, as a mesh one topological dimension below the cut cells: a 3D volume mesh yields a `triangle`/`quad` surface, a 2D surface mesh a `line` contour. It is the data-driven sibling of `slice` (which cuts where the distance to a plane is zero) and shares its marching-tetrahedra cutter, so contours are watertight in the same way. On a volume mesh `method="dual"` uses dual contouring instead, with about a fifth of the faces and far fewer slivers. The field must be `point_data` — `cell_data` is piecewise constant and has no level set, so naming one raises and points at `cell_data_to_point_data`. Several isovalues land in one mesh, cut in ascending order and tagged per cell with a Float64 `iso:value` and an Int64 `iso:index` (the ordinal — the integer tag `split(by="region", tag=…)` needs). The contoured field reads back as **exactly** the isovalue on the cut points, faces are wound toward increasing field, and an out-of-range isovalue is an empty contour rather than an error. Output is byte-identical across backends, thread counts and the C++/numpy boundary. See `doc/isosurface.md`.

<!--pytest-codeblocks:skip-->

```python
vol = meshioplusplus.read("part.vtu")                          # carrying point_data["T"]
shells = meshioplusplus.isosurface(vol, "T", [300.0, 350.0, 400.0])
meshioplusplus.write("shells.vtu", shells)                     # three tagged contour surfaces
```

#### Field derivatives (gradient / divergence / curl)

**`meshioplusplus.gradient`** differentiates a `point_data` field: its gradient, divergence or curl. meshio++ could already transform, transfer, summarize and contour a field — this is what lets it *differentiate* one, which is the missing input for contouring a derived quantity (`|∇T|`, vorticity) and for the gradient-based error indicators that drive the selective `refine`. Two methods: **Green-Gauss** (the default) applies the divergence theorem over the cell, fanning each face into triangles about its corner average, which is **exact for a linear field on any cell** — planar faces or not, because the fan surface is closed; **least-squares** fits over the cells sharing a node and falls back to Green-Gauss (counted, never silently wrong) on a degenerate neighbourhood. An `nc`-component input yields `3·nc` gradient components laid out `[component][derivative]`, so a scalar gives `(n, 3)` and a 3-vector `(n, 9)`; divergence gives 1 and curl 3. Output is `Float64`, named `<input>:gradient` / `:divergence` / `:curl`, at either the cell (default) or point location. A `cell_data` input raises by name — a piecewise-constant field has no derivative — and cells that cannot be differentiated yield NaN and are counted rather than approximated. Geometry, regions and existing data pass through bit-identically; output is byte-identical across backends, thread counts and the C++/numpy boundary. See `doc/gradient.md`.

<!--pytest-codeblocks:skip-->

```python
import numpy as np

vol = meshioplusplus.read("solution.vtu")                      # carrying point_data["T"]
g = meshioplusplus.gradient(vol, "T", location="point")        # point_data["T:gradient"], (n, 3)

grad = np.asarray(g.point_data["T:gradient"])
g.point_data["gradT"] = np.sqrt((grad**2).sum(axis=1))
shells = meshioplusplus.isosurface(g, "gradT", [2.0])          # contour where T changes fastest
```

These operations are exposed across every binding surface (Python, C API, Fortran, WASM) and as the CLI verbs `meshioplusplus quality`, `meshioplusplus extract-surface`, `meshioplusplus reorder`, `meshioplusplus diff`, `meshioplusplus merge`, `meshioplusplus merge-partitions`, `meshioplusplus transform`, `meshioplusplus clean`, `meshioplusplus crop`, `meshioplusplus slice`, `meshioplusplus split`, `meshioplusplus stats`, `meshioplusplus convert-cells`, `meshioplusplus tessellate`, `meshioplusplus subdivide`, `meshioplusplus agglomerate`, `meshioplusplus refine`, `meshioplusplus undo-green`, `meshioplusplus partition`, `meshioplusplus remesh`, `meshioplusplus remesh-volume`, `meshioplusplus optimize-volume`, `meshioplusplus smooth`, `meshioplusplus interpolate`, `meshioplusplus conservative-interpolate`, `meshioplusplus isosurface`, `meshioplusplus curvature`, `meshioplusplus normals`, `meshioplusplus repair`, `meshioplusplus shrinkwrap` and `meshioplusplus sobolev-deform` (plus `meshioplusplus data gradient`, `meshioplusplus data hessian`, `meshioplusplus data estimate-error` and `meshioplusplus data integrate`, mesh operations grouped under `data` because that is where a user looks for them).

#### Second derivatives (Hessian)

**`meshioplusplus.hessian`** computes the Hessian (second derivative) of a **scalar** `point_data` field — `gradient`'s companion one order further, for curvature-based adaptive refinement. A **composition** of two `gradient` calls, not a new numerical kernel: the field is differentiated once (point location), then that `(n, 3)` gradient is differentiated again with the default gradient operator, producing `(n, 9)` — the flattened row-major 3x3 Hessian. `method` forwards to both internal passes. A field that is at most linear has an exactly zero Hessian everywhere — the one mesh-shape-independent guarantee; a genuinely quadratic field's composition is exact on a structured/symmetric mesh away from its own boundary and a good, standard, but genuinely approximate curvature estimate on an irregular mesh. Input must have exactly one component. A curvature-driven refinement indicator needs no new code: `data_calc`'s `norm(...)` on the 9-component output is exactly its Frobenius norm, ready for `refine`'s `where` selector. See `doc/hessian.md`.

```python
h = meshioplusplus.hessian(vol, "T")                            # cell_data["T:hessian"], (n, 9)
curv = meshioplusplus.data_calc(h, "norm(`T:hessian`)", location="cell", output="curv")
adapted = meshioplusplus.refine(curv, where="curv > 3.0")       # refine where curvature is largest
```

#### Error estimation (Zienkiewicz-Zhu recovery + marking)

**`meshioplusplus.error_metric(mesh, "T", 20000)`** turns a field's recovered Hessian into the anisotropic metric that spends that many vertices where the interpolation error is, ready for `adapt`; `estimate_error(method="spr")` uses the same patch recovery, exact for quadratic fields. See `doc/error_metric.md`.

**`meshioplusplus.vortex_criteria(mesh, "U")`** adds Q, λ₂, Δ, enstrophy and normalized helicity from one gradient per cell, and on request the wall shear stress with its integral force. **`vector_field_topology(mesh, "U")`** returns the critical points of a vector field, classified by their Jacobian, with the separatrices of its saddles. **`helmholtz_hodge(mesh, "U")`** splits a field into gradient, curl and harmonic parts with the discrete exterior calculus that `dec_operators` returns as sparse matrices. See `doc/vortex_criteria.md`, `doc/vector_field_topology.md` and `doc/dec_operators.md`.

**`meshioplusplus.sequence_pod("out_*.vtu", "U")`** and **`sequence_dmd`** decompose a transient result into energy-ordered modes and into modes with one frequency and growth rate each, reading a few steps at a time. **`mortar_interface(slave, master)`** builds the coupling matrices of two surface meshes that do not match. See `doc/modal_decomposition.md` and `doc/mortar_interface.md`.

```python
out, report = meshioplusplus.vortex_criteria(mesh, "U", criteria=["q", "wall_shear"], return_report=True)
skeleton = meshioplusplus.vector_field_topology(mesh, "U")
modes = meshioplusplus.sequence_dmd("out_*.vtu", "U", rank=8)
```

**`meshioplusplus.estimate_error`** estimates the per-cell recovered-gradient error of a `point_data` field, and can mark cells for refinement — the piece that closes the adaptive loop: `gradient` differentiates and selective `refine`'s `--where` consumes any scalar `cell_data` predicate; this produces one, so estimate → mark → refine is three verbs and no new numerical code. It is a **composition**, not a new kernel: `gradient` (Green-Gauss, cell location) → the measure-weighted point↔cell averaging round trip recovers a smoothed gradient, and `eta_K = sqrt(|measure| · sum((recovered − raw)²))` per cell is the standard ZZ indicator. `marking` turns it into a boolean `error:marked` array: `"absolute"` (threshold), `"fraction"` (top N by indicator), or `"dorfler"` (the smallest indicator-descending prefix covering a bulk fraction of the total — the usual AMR criterion). Cells that cannot be evaluated read NaN in the indicator and 0 (never NaN) in the marking array, counted and excluded from the global error. See `doc/error.md`.

```python
out, report = meshioplusplus.estimate_error(
    vol, "T", marking="dorfler", marking_value=0.6, return_report=True,
)
print(report["global_error"], report["num_marked"])
adapted = meshioplusplus.refine(out, where="error:marked > 0.5")
```

#### Field integration (total / mean, per-region)

**`meshioplusplus.data_integrate`** computes a cell-measure-weighted total and mean of one or more `cell_data` arrays — `gradient`'s integration counterpart (`gradient` differentiates a field, this integrates one), for a density field's total mass, a heat-flux field's total power, or an occupied volume. Every sum is weighted by `|measure(cell)|` (the cell's own length/area/volume); a cell whose measure is not computable, or a component whose value is non-finite, is excluded from that component's numerator **and** denominator — never given a fallback weight of 1, unlike `cell_data_to_point_data`'s own measure weighting, since a silent unit-weight substitution would corrupt a physical total. Reported for the whole mesh and independently for every named `Cell` region — regions are **not a partition**, so a cell in two regions contributes fully to both. A `point_data`-only name raises by name, pointing at `point_data_to_cell_data`. The mesh is never modified; this is a read-only report, like `data_info` and `compute_stats`. See `doc/field_integration.md`.

```python
report = meshioplusplus.data_integrate(mesh, arrays=["density"])
report[0]["domain"]["total_per_component"]   # sum(value * |measure|) -- total mass
report[0]["regions"]                         # the same, independently, per named Cell region
```

#### Geometry helpers (curvature, normals, repair, shrinkwrap, Sobolev deformation, grids and SDF)

Six operations built for the physics-ML surface, each with its own CLI verb, MCP tool, and Python-API and doc page: **`meshioplusplus.compute_curvature`** (per-vertex mean/Gaussian curvature by the angle defect and cotangent Laplace-Beltrami operator — `doc/curvature.md`), **`meshioplusplus.compute_normals`** (point/cell normals with an optional crease split — `doc/normals.md`), **`meshioplusplus.repair`** (fixes a surface's orientation, holes and pinched vertices, the defects `clean` does not touch — `doc/repair.md`), **`meshioplusplus.shrinkwrap`** (projects a mesh's points onto a target surface in one pass — `doc/shrinkwrap.md`), and **`meshioplusplus.sobolev_deform`** (moves points by a raw displacement field filtered through the mesh's own P1 operators — `doc/sobolev_deform.md`). **`meshioplusplus.voxelize`**/**`compute_sdf`** build a regular grid around or over a surface, filled by occupancy or signed distance — `doc/grids.md` and `doc/sdf.md`.

#### Parametric primitives (grids, disks, spheres, tori, cones, balls, shells, curves, point clouds, reference cells)

Thirty-four generators build a shape from parameters, so a test, a notebook or a demo needs no fixture file: `meshioplusplus.rectangle`, `box`, `disk`, `uv_sphere`, `icosa_sphere`, `cylinder`, the planar domains `reference_triangle`, `ngon`, `annulus` (or a sector of one, with a seam pair), `lshape`, `plate_with_hole` and `honeycomb` (a ragged `polygon` block of hexagons), `reference_cells` (one cell of each type in its reference coordinates), the curves and point clouds `line`, `circle`, `helix`, `sphere_points` (a Fibonacci lattice) and `box_points` (seeded, the same cloud on every platform), the surfaces `tetra_sphere`, `octa_sphere`, `cube_sphere`, `geo_sphere`, `torus`, `moebius` (non-orientable), `tube`, `cone`, `capsule`, `box_surface` and `platonic`, and the solids `ball` (the seven-block butterfly), `spherical_shell` and `pipe` (graded walls), `fichera` and `solid_torus`. Surfaces come out oriented outward, volumes positive, the boundary as named side regions (`xmin` … `zmax`, `rim`, `side`/`top`/`bottom`, `inner`/`outer`, `hole`), and `order=2` places the mid-edge nodes on the exact geometry, so a quadratic sphere or cylinder is genuinely curved; `complete=True` gives the full-Lagrange `quad9`, `hexahedron27` and `wedge18`, and `order` 3 to 10 the `VTK_LAGRANGE_*` family, every node on the geometry too. The same generators are on every surface — C, Fortran, Julia, R, WASM, both CLIs (`meshioplusplus generate box block.vtu --dims 8,8,8 --cell-type tetra`), MCP and the pipeline (`{"Op": "Generate", ...}`, which needs no `Input`). See [parametric primitives](doc/primitives.md).

```python
block = meshioplusplus.box(dims=(4, 4, 4), cell_type="tetra", order=2)   # tetra10, six side regions
ball = meshioplusplus.uv_sphere(radius=2.0, nu=24, nv=12, order=2)      # triangle6 on the exact sphere
```

#### Data operations (rename / average / calc / condition / invariants / summarize)

A second bundle operates on the **data arrays** a mesh carries (`point_data` / `cell_data` / `field_data`) rather than on its geometry, which none of them ever modifies:

- **`meshioplusplus.data_rename` / `data_drop` / `data_keep`** — rewrite which arrays a mesh carries and under what names; values, dtypes and shapes are copied verbatim. See `doc/data_manage.md`.
- **`meshioplusplus.point_data_to_cell_data` / `cell_data_to_point_data`** — move data between locations by averaging, optionally weighted by cell area/volume. See `doc/data_average.md`.
- **`meshioplusplus.data_calc`** — derive a new array from an elementwise expression (`+ - * /`, parentheses, `abs`/`sqrt`/`min`/`max`/`norm` and the math functions `exp`/`log`/`sin`/…/`pow`) evaluated by a hand-written parser — no external parser library, no arbitrary-code path. See `doc/data_calc.md`.
- **`meshioplusplus.data_condition`** — clamp, normalize to a target range, or standardize to zero mean / unit standard deviation, per component or by row magnitude. See `doc/data_condition.md`.
- **`meshioplusplus.tensor_invariants`** — von Mises, principal, hydrostatic and deviatoric fields (and, opt-in, trace, determinant, the invariants I1 to I3, the inverse and the eigenvectors) of a symmetric or general 3x3 tensor array. See `doc/tensor_invariants.md`.
- **`meshioplusplus.data_info`** — a read-only per-array summary (dtype, shape, components, min/max/mean, NaN/inf counts) — the data-side complement to `info` and `compute_stats`. See `doc/data_info.md`.

<!--pytest-codeblocks:skip-->

```python
out = meshioplusplus.data_calc(mesh, "norm(velocity)", location="point", output="speed")
out = meshioplusplus.point_data_to_cell_data(out, keys=["speed"], suffix="_c")
out = meshioplusplus.data_condition(out, "cell", ["speed_c"], mode="normalize")
out = meshioplusplus.data_rename(out, "point", "T", "temperature")
arrays = meshioplusplus.data_info(out)                     # list of per-array dicts
```

These are likewise exposed across every binding surface, and as the ten CLI verbs under the `meshioplusplus data` group (`info`, `rename`, `drop`, `keep`, `to-cell`, `to-point`, `calc`, `clamp`, `normalize`, `invariants`). See `doc/data_operations.md`. A second nested group, `meshioplusplus dataset` (`add`, `list`, `split`, `tag`, `annotate`), curates the hand-editable [dataset manifests](https://loumalouomega.github.io/meshioplusplus/datasets.html) used for ML training collections (Python CLI only, like `data export`).

</details>

<details>
<summary><b>Time series and transient / multi-file datasets</b> (click to expand)</summary>

#### Time series

The [XDMF format](https://xdmf.org/index.php/XDMF_Model_and_Format) supports time series with a shared mesh. You can write times series data using meshio++ with

<!--pytest-codeblocks:skip-->

```python
with meshioplusplus.xdmf.TimeSeriesWriter(filename) as writer:
    writer.write_points_cells(points, cells)
    for t in [0.0, 0.1, 0.21]:
        writer.write_data(t, point_data={"phi": data})
```

and read it with

<!--pytest-codeblocks:skip-->

```python
with meshioplusplus.xdmf.TimeSeriesReader(filename) as reader:
    points, cells = reader.read_points_cells()
    for k in range(reader.num_steps):
        t, point_data, cell_data = reader.read_data(k)
```

#### Transient / multi-file datasets

Most formats cannot express time at all, so transient output usually arrives as
a *set* of files (`out_0000.vtu … out_0500.vtu`). meshio++ treats such a set as
one ordered dataset:

```bash
meshioplusplus convert 'out_*.vtu' series.xdmf         # fan-in (quote the glob!)
meshioplusplus convert series.xdmf 'step_{step}.vtu'   # fan-out
meshioplusplus pipeline transient.json                 # chain applied per step
```

<!--pytest-codeblocks:skip-->

```python
for time, mesh in meshioplusplus.read_sequence("out_*.vtu"):  # lazy
    ...
meshioplusplus.write_sequence("series.xdmf",
                              meshioplusplus.read_sequence("out_*.vtu"))
```

Ordering is **natural-numeric**, so `out_10.vtu` follows `out_9.vtu`; each step's
time comes from an explicit list, the file, its filename or its index, and which
one applied is reported. Fan-in and fan-out **stream** — one mesh is alive at a
time, whatever the step count — and a multi-step input aimed at a single-step
output is an error naming `{step}`, never a silent write of step 0.
`meshioplusplus.resample_sequence("out_*.vtu", "u_{index}.vtu", times="0:2:0.1")`
puts a run on new times (a linear blend, nearest or previous step, or
another run's own times with `times_from`) holding at most two steps in memory,
which aligns two solvers before a `diff`. Available from Python, both CLIs, C,
Fortran, Julia and R. See [`doc/sequences.md`](doc/sequences.md).

One mesh too large to hold is written in slices, to `vtkhdf`, `vtu`, `xdmf` or `exodus`: 100 million tetrahedra take under 90 MB of memory. See [`doc/streaming_writer.md`](doc/streaming_writer.md).

<!--pytest-codeblocks:skip-->

```python
with meshioplusplus.BlockWriter("big.vtkhdf", n_points, [("tetra", n_tets)],
                                point_data={"T": "float64"}) as w:
    for xyz in point_slices():
        w.write_points(xyz)
    for conn in tet_slices():
        w.write_cells(0, conn)
    for values in temperature_slices():
        w.write_point_data("T", values)
```

</details>

<details>
<summary><b>Interactive viewer</b> — desktop (Polyscope) and browser (vtk.js) backends, screenshots, dataset manager (click to expand)</summary>

### Interactive viewer

[![Try it in your browser](https://img.shields.io/badge/try%20it-in%20your%20browser-4c9ffe?logo=webassembly&logoColor=white)](https://loumalouomega.github.io/meshioplusplus/viewer/)

<img alt="the meshio++ browser viewer" src="https://loumalouomega.github.io/meshioplusplus/viewer/browser-viewer.png" width="85%">

*The browser viewer — reading, rendering and converting entirely client-side.*

One call, several backends:

```python
import meshioplusplus

mesh = meshioplusplus.read("part.msh")
meshioplusplus.view(mesh)                      # pick a backend automatically
meshioplusplus.view(mesh, backend="polyscope") # a native desktop window
meshioplusplus.view(mesh, backend="browser")   # vtk.js, in a browser or notebook
meshioplusplus.view(mesh, backend="widget")    # a Jupyter widget: picks come back to Python
```

For a native PySide6 ribbon, a VTK viewport with layer visibility and camera bookmarks, searchable operations, an IPython console and replayable macros, see the [desktop GUI](doc/gui.md) section below.

The **desktop** backend is [Polyscope](https://polyscope.run), an optional Python-only extra (`pip install meshioplusplus[viewer]`). It draws solids you can slice into, colours by any point or cell array, and renders headless screenshots for CI and docs:

```python
meshioplusplus.screenshot(mesh, "part.png", color_by="temperature")
```

<img alt="the example bracket in Polyscope, coloured by scaled Jacobian" src="https://loumalouomega.github.io/meshioplusplus/viewer/desktop-viewer.png" width="70%">

*The bundled `data/example.msh` bracket coloured by element quality — this image is generated by `screenshot()` itself.*

The **[browser](https://loumalouomega.github.io/meshioplusplus/viewer/)** backend needs nothing extra. The same app is hosted as a live demo: drag in any supported format, colour by point or cell data, and convert and download to another format — all client-side, with no server and no upload. Since it runs the WebAssembly build, every format meshio++ reads works there too.

A second page, the **[dataset manager](https://loumalouomega.github.io/meshioplusplus/viewer/dataset.html)**, curates the [dataset manifests](https://loumalouomega.github.io/meshioplusplus/datasets.html) used for ML training collections visually — an overview of every manifest in a directory (cards with split balance, health badges and thumbnails, plus a manifest diff view, and — with an optional local companion process — server-side scans and PhysicsNeMo training launched, followed, compared and previewed from the page; see [the dashboard page](https://loumalouomega.github.io/meshioplusplus/dashboard.html)), directory picking with in-place manifest save (Chromium), per-entry previews with a time-series scrubber, and NaN/Inf/quality scanning — against the same hand-editable JSON the CLI and Python API use:

<img alt="the meshio++ dataset manager, previewing a transient case with a step scrubber and a per-array NaN/Inf summary table" src="https://loumalouomega.github.io/meshioplusplus/viewer/dataset-manager.png" width="85%">

*Splits, tags and groups on the left; a live preview and per-array summary on the right — all against the manifest JSON the CLI and Python API read and write.*

From the command line:

```sh
meshioplusplus view part.msh
meshioplusplus screenshot part.msh part.png --size 1600 1200
```

See [the viewer docs](https://loumalouomega.github.io/meshioplusplus/viewer.html) for how volume meshes are handled and what each backend can and cannot do.

</details>

<details>
<summary><b>Desktop GUI</b> — a PySide6 + VTK application with FEM post-processing, model inspection, result comparison, split views, problem set-up, selection sets, solver-case export and an assistant (click to expand)</summary>

`meshioplusplus-gui` is a desktop application over the Python API. Every action it takes is a logged `session.*` line, so a session can be replayed as a macro or run without a window.

```sh
pip install "meshioplusplus[gui]"                 # or: pip install meshioplusplus-gui
meshioplusplus-gui part.vtu result.vtu
```

<img alt="The desktop GUI with a displacement field, viewport controls and the Model Tree" src="https://raw.githubusercontent.com/loumalouomega/meshioplusplus/master/doc/public/images/desktop-gui.png" width="85%">

- **[Desktop workspace](doc/gui.md#desktop-workspace)**. Start on Home and use CAD, Mesh, Solve, Results, Inspect and Tools for each task. Switch documents, pick entities and change the displayed field above the viewport, even with the ribbon folded. Use [keyboard inspection](doc/gui.md#keyboard-inspection) to find a node by coordinates, inspect plotted samples and locate extrema. Review selections, progress and warnings with **Ctrl+Shift+H**. Use [Settings → Preferences](doc/gui.md#desktop-preferences) for appearance, interaction and files. [File → Macros](doc/gui.md#macros) runs and exports Python scripts and CLI JSON pipelines. Use [Selection Sets → Growth options](doc/gui.md#selection-growth) to stop at material changes or non-manifold junctions, then **Isolate selection** to inspect the chosen cells. Open panels from Window. **Help → Documentation** opens the [bundled manual](doc/gui.md#offline-documentation) with offline search. Find commands and keyboard shortcuts under Help.
- **[Entity data table](doc/gui.md#entity-data-table)**. Open Inspect → Data to filter node and element fields, locate rows in the viewport, create selection sets and plot histories. Export the filtered table as CSV or install `meshioplusplus-gui[excel]` for XLSX.
- **[Desktop workflow gallery](doc/gui-gallery.md).** Use the ribbon’s task-specific Panels menu to explore sketch constraints, mesh sizing, boundary layers, case preparation, solver diagnostics and post-processing in the native PySide6 application. Filter ribbon groups and shortcuts by typing a name. Click the circled **i** beside a parameter or press **F1** in its editor for guidance on units, formats and effects.
- **[Limit events](doc/gui.md#limit-episodes-and-events).** Check a cell selection against thresholds, inspect the governing frame and source, then copy the occurrence into an engineering report.
- **[Compare simulation and measurements](doc/gui.md#compare-simulation-and-measurements).** Overlay CSV or TSV readings, inspect prediction errors at sensor times and export matched values and residuals.
- **[Group histories](doc/gui.md#track-a-group-over-time).** Plot the minimum, mean, maximum or sum for a fixed set of nodes or elements. Jump from a peak to the exact frame and responsible entity.
- **[Compare curves](doc/gui.md#compare-curves).** Plot several nodes or elements over time in one pass. Find peaks in the mesh or timeline, copy statistics and save PNG, SVG or PDF charts.
- **[Signal histories](doc/gui.md#preview-and-calibrate-signal-histories).** Preview clock alignment, filtering and calibration revisions, then compare channel gain, phase and coherence.
- **[Restart envelopes](doc/gui.md#result-envelopes).** Merge overlapping series, transfer results across changed meshes and inspect gaps and round-trip error.
- **[Field units and axes](doc/gui.md#resolve-field-units-and-axes).** Compare pressures across unit systems, rotate local components and export path samples in a chosen unit.
- **[Section loads](doc/gui.md#check-section-loads).** Integrate oriented tractions, sweep a path and export signed force and moment balances for each frame.
- **[Mesh convergence](doc/gui.md#track-mesh-convergence).** Track a surface average across three grids, check solver uncertainty and export the convergence plot with coverage and cost data.
- **[Review packages](doc/gui.md#review-a-result-or-limit-occurrence).** Pin a result or transient event, review its evidence offline and compare the same sample after a rerun.
- **[Offline tutorials](doc/gui.md#replay-an-offline-tutorial).** Complete four guided exercises and inspect recorded CalculiX heat transfer and cantilever results without a solver.
- **[Extension manager](doc/gui.md#inspect-desktop-extensions).** Preview workspace changes, inspect startup timings and reopen a saved project without extensions.
- **[Presentation plan](doc/gui.md#render-a-transient-presentation).** Preview moving sections, attach captions to mesh entities, and resume verified frame exports.
- **[Linked plots](doc/gui.md#compare-histories-in-linked-plots).** Brush time intervals across panels, compare samples, and reuse figure layouts on another study.
- **[Frequency analysis](doc/gui.md#inspect-the-frequency-content-of-a-history).** Check the sample clock, compare amplitude and power density, and locate frequency changes in a spectrogram.
- **[Modal correlation](doc/gui.md#compare-mode-shapes-and-harmonic-responses).** Compare reordered mode shapes with optional mass weighting, loop a normalised displacement and inspect phase gaps in a complex response. Select a resonance to map its operating shape and export the sensor cycle.
- **[Flow trajectories](doc/gui.md#inspect-flow-trajectories).** Preview seed placements, follow particles forward or backward through recorded frames and inspect scalar samples, transit times and exit patches.
- **[Path probes](doc/gui.md#edit-a-probe-path-in-the-viewport).** Drag vertices on the mesh to update scalar, vector and gauge plots while keeping closed paths joined.
- **[Interactive line probes](doc/gui.md#pick-a-line-on-the-mesh).** Pick two nodes on the model or in the data table. Click a profile to track a sample on the mesh during playback. Reverse, resample or remove individual lines.
- **[Transient results](doc/gui.md#transient-results)**. Play a selected interval forwards or backwards, click a history curve to seek by time and pin line profiles for comparison across steps. Save pinned samples with the project or export the curves to CSV.
- **[Saved scenes and layers](doc/gui.md#saved-scenes-and-layers)**. Open Home → Scenes to isolate a part, adjust opacity and colours, or save a section view with its result field and time step. Press F to frame the active document or CAD selection.
- **[CAD modeling](doc/gui.md#cad-modeling)** in the native ribbon. Install `meshioplusplus-gui[cad]` for primitives, sketch extrusion and revolution, Boolean operations, fillets, chamfers, patterns and editable STEP or BREP imports. Save the feature history as `.mppcad` or export a solid to STEP.
- **Post-processing:** colour by any field (rainbow by default), a vector component, or von Mises and principal values of a tensor; the deformed shape with its undeformed outline, min / max markers with IDs, and colour ranges fitted over every step. Black edges are drawn by default on meshes of up to 20,000 cells, and screenshots render at any scale.
- **[Result envelopes](doc/gui.md#result-envelopes):** find the worst load case or time step at each node or element, inspect the ten most extreme locations, jump to the governing source and measure time above a limit.
- **[Field explorer](doc/gui.md#field-explorer):** click a histogram interval, isolate cells by value, preview several isotherms and extract them as a new mesh. Pick nodes to check distances, angles and radii against tolerances saved with the project.
- **Model inspection:** colour by block, cell type, region or material with a legend, node and element ID labels in the file's own numbering, find by ID, shrunk cells and free-edge checks.
- **Probing and comparison:** time histories at a node or cell with CSV export, a slice plane coloured by the field, a per-part results table, and A − B comparisons of two results or two steps in four linked panes with a shared colour range.
- **Split view:** 1, 2 or 4 linked VTK panes, each limited to one document or showing every visible one.
- **Problem set-up and solver cases:** materials, sections and conditions on regions; a preflight *Check*; and export to Kratos, CalculiX, Abaqus, OpenFOAM, Elmer, SU2 or FEBio.
- **Selection sets:** queries by box, field range, material, region or feature angle. Sets combine with boolean algebra, highlight in the viewport and promote to regions.
- **Navigation cube:** click a face, edge or corner to look from there, drag it to orbit, or use its arrows to turn and roll. Views are Z-up.
- **[Assistant](doc/gui.md#the-assistant):** a chat about the open meshes that checks quality, reads field ranges and proposes `session.*` lines to allow or deny. It runs on Claude or any OpenAI-compatible endpoint with the `assistant` extra, or on offline rules, and takes pictures, PDFs and your own MCP servers.
- **Workflow:** a start page and recent files, portable `.zip` projects, autosave and an unsaved-changes guard, a persisted layout, a command queue, an IPython console and replayable macros.

| | |
| --- | --- |
| <img alt="Two linked panes: a temperature field on a hexahedral bar beside a tetrahedral cube" src="https://raw.githubusercontent.com/loumalouomega/meshioplusplus/master/doc/public/images/desktop-gui-split2.png"> | <img alt="Four linked panes" src="https://raw.githubusercontent.com/loumalouomega/meshioplusplus/master/doc/public/images/desktop-gui-split4.png"> |
| *Split view, 2 panes* | *Split view, 4 panes* |
| <img alt="The Problem and Selection Sets docks, with the hot set highlighted on the bar" src="https://raw.githubusercontent.com/loumalouomega/meshioplusplus/master/doc/public/images/desktop-gui-selection-problem.png"> | <img alt="The Assistant dock proposing a clean-up" src="https://raw.githubusercontent.com/loumalouomega/meshioplusplus/master/doc/public/images/desktop-gui-assistant.png"> |
| *Problem and Selection Sets docks* | *Assistant* |
| <img alt="A deformed cantilever coloured by von Mises stress with min / max markers" src="https://raw.githubusercontent.com/loumalouomega/meshioplusplus/master/doc/public/images/desktop-gui-results.png"> | <img alt="Two parts coloured by region with element IDs" src="https://raw.githubusercontent.com/loumalouomega/meshioplusplus/master/doc/public/images/desktop-gui-inspection.png"> |
| *Deformed shape, von Mises, min / max* | *Colour by region, element IDs* |
| <img alt="A slice, the results table and time histories" src="https://raw.githubusercontent.com/loumalouomega/meshioplusplus/master/doc/public/images/desktop-gui-probing.png"> | <img alt="Four linked panes comparing two results" src="https://raw.githubusercontent.com/loumalouomega/meshioplusplus/master/doc/public/images/desktop-gui-compare.png"> |
| *Slice, results table, time histories* | *Compare: A, B, A − B and relative difference* |
| <img alt="The Export solver case dialog after Check" src="https://raw.githubusercontent.com/loumalouomega/meshioplusplus/master/doc/public/images/desktop-gui-solver-case.png"> | |
| *Export solver case, after Check* | |

See [the desktop GUI docs](https://loumalouomega.github.io/meshioplusplus/gui.html) for every dock and command.

</details>

<details>
<summary><b>Terminal rendering</b> — a deterministic software rasterizer: draw a mesh in a terminal, a PNG, HTML or asciinema recording with no display or GPU (click to expand)</summary>

### Terminal rendering

Where there is no window, browser or GPU — an SSH session on a login node, a container, a CI log — `snapshot` draws the mesh anyway. A dependency-free software rasterizer (depth buffer, flat or smooth shading, element or feature edges, a mapped data field with a colour bar) turns it into pixels, and the pixels into Unicode block characters with terminal colours, a PNG, an HTML page or an [asciinema](https://asciinema.org) orbit. The output is the same bytes on every platform, thread count and CLI.

```sh
meshioplusplus snapshot part.vtu -                                    # draw it in this terminal
meshioplusplus snapshot result.vtu - --color-by temperature --colorbar --encoding braille
meshioplusplus snapshot part.vtu part.png --edges feature --axes      # a PNG, no display needed
meshioplusplus tui part.vtu                                           # orbit and zoom it right here
```

```python
print(meshioplusplus.render_text(mesh, color_by="temperature"))      # ANSI text for this terminal
image = meshioplusplus.render_image(mesh, 800, 600, supersample=2)   # an (H, W, 4) uint8 array
meshioplusplus.snapshot(mesh, "part.png", edges="all")               # .png .txt .ansi .html .cast
meshioplusplus.tui(mesh)                                             # the interactive viewer
```

Field rendering colours by an array, a `data_calc` expression or a tensor invariant on a linear, log or symlog scale with percentile clipping and a legend, draws categories, regions, isolines, vector arrows, streamlines that follow a vector field and a warp with its undeformed outline, and offers quality, orientation and free-edge diagnostic views. The same options reach C, Fortran, Julia, R, WebAssembly and the settings pipeline's `Snapshot` step.

`tui` is the interactive viewer for a machine with no display: drag to orbit, wheel to zoom, click to probe a cell, `x`/`y`/`z` to cut the model open, `[` `]` to step through a time series (`--follow` watches a run that is still writing), `--compare` to put two meshes side by side, a `:` command line that takes the flags of `snapshot`, and sessions saved as JSON; only the changed cells are sent, and the terminal is restored however it ends. `view()` picks it by itself when there is no display but a terminal. For fun, `--theme synthwave` puts a banded sunset and a grid floor behind the model in neon, and `--music` plays a generated loop on whichever audio player the system has (off unless asked for, and silent in CI and over SSH).

![The interactive terminal viewer](doc/public/images/tui_loop.svg)

It is a preview, not a replacement for the viewers above; `screenshot()` falls back to it when Polyscope is not installed, and the MCP server's `render_mesh` tool lets an agent look at a mesh. See [`doc/tui.md`](doc/tui.md).

</details>

<details>
<summary><b>Interoperability</b> — PyVista/trimesh, Arrow/Parquet/pandas/polars, GPU handoff, ML graphs/features/datasets, PhysicsNeMo, grids, point clouds, proximity graphs (click to expand)</summary>

### Interoperability

Hand a mesh straight to the tools you reach for next — no file round-trip, and the numpy buffers are **shared**, not copied, wherever the target accepts them as they are:

<!--pytest-codeblocks:skip-->

```python
import meshioplusplus

mesh = meshioplusplus.read("bracket.msh")

grid = meshioplusplus.to_pyvista(mesh)      # a pyvista.UnstructuredGrid
tm = meshioplusplus.to_trimesh(mesh)        # a trimesh.Trimesh (triangles only)
surface = meshioplusplus.to_open3d(mesh)    # an open3d.t.geometry.TriangleMesh
group = meshioplusplus.to_manim(mesh)       # a manim.VGroup, one polygon per face
fem = meshioplusplus.to_dolfinx(mesh)       # a dolfinx mesh, its tags and functions
dm = meshioplusplus.to_petsc_dmplex(mesh)   # a PETSc DMPlex, its labels and vectors
fes = meshioplusplus.to_mfem(mesh)          # an MFEM mesh, its attributes and functions
```

Both directions exist (`from_pyvista`, `from_trimesh`, `from_open3d`, `from_dolfinx`, `from_petsc_dmplex`, `from_mfem`). `to_kratos_model_part` fills a Kratos model part and `to_precice_mesh` registers a region as a preCICE coupling mesh ([solvers](https://loumalouomega.github.io/meshioplusplus/interop#solvers)). [Which cell types survive the PyVista round trip](https://loumalouomega.github.io/meshioplusplus/interop#cell-types) is a generated, tested table. Mixed-type meshes are the normal case, and named regions ride along as `region:<name>` mask arrays plus a metadata sidecar, so even a gmsh physical group's integer tag survives a PyVista round-trip. `zero_copy_only=True` turns any step that would copy into a named error instead of a silent one.

Data arrays also export to Apache Arrow and Parquet for the analytics stack, or straight to a pandas / polars frame with no Parquet detour:

<!--pytest-codeblocks:skip-->

```python
df = meshioplusplus.to_pandas(mesh, location="cell")    # a pandas.DataFrame
pf = meshioplusplus.to_polars(mesh, location="point")   # a polars.DataFrame

meshioplusplus.write_parquet(mesh, "cells.parquet", location="cell")

import pandas
pandas.read_parquet("cells.parquet").head()
```

<!--pytest-codeblocks:skip-->

```sh
meshioplusplus data export bracket.msh cells.parquet --location cell
```

Multi-component arrays keep their shape wherever the target can hold it — Arrow `fixed_size_list` columns, polars `pl.Array` columns — while `to_pandas` (whose columns are one-dimensional) flattens them into suffixed columns `v_0`/`v_1`/`v_2` with the grouping recorded in `df.attrs`. The mesh's counts, cell types and region names travel in the Arrow schema metadata / `df.attrs`. `arrow_view(mesh)` hands the same tables, and points and connectivity, to anything that speaks the [Arrow C Data Interface](https://loumalouomega.github.io/meshioplusplus/interop#arrow-c-data) (pyarrow, polars, DuckDB, and from C, Rust and R too) without copying a value or importing pyarrow. This is a **data** export, not a mesh format — it does not round-trip geometry and is deliberately not in the format registry.

PyVista, trimesh, pyarrow, pandas and polars are Python-only optional extras (`pip install meshioplusplus[interop]`, or one at a time with `[pyvista]` / `[trimesh]` / `[arrow]` / `[pandas]` / `[polars]`). They are kept out of `[all]`, which means "the optional dependencies the *formats* need". None of them reaches the C++/WebAssembly/C/Fortran core, which stays dependency-free.

Meshes also hand off to the GPU through the standard exchange protocols — DLPack as the primary export (which covers host arrays too), `__cuda_array_interface__` consumed on the way back:

<!--pytest-codeblocks:skip-->

```python
gpu = meshioplusplus.to_cupy(mesh)            # one host→device transfer per array
gpu.point_data["T"] *= 2.0                    # any CuPy / RAPIDS kernel
meshioplusplus.write("out.vtu", meshioplusplus.from_cupy(gpu))
```

The host→device move is always a bus transfer — what this removes is the file round-trip and every *extra* copy around it. `to_dlpack(mesh)` exports host arrays any DLPack consumer (PyTorch, JAX, Numba, …) adopts in place. There is deliberately no `[gpu]` extra: CuPy wheels are CUDA-version-specific, so install the one matching your toolkit (e.g. `pip install cupy-cuda13x` for CUDA 13.x, `cupy-cuda12x` for 12.x).

And for machine-learning pipelines, meshes become graphs, feature matrices, datasets and framework tensors directly:

<!--pytest-codeblocks:skip-->

```python
ei = meshioplusplus.edge_index(mesh)                  # (2, E) int64 — PyG/DGL layout
fm = meshioplusplus.feature_matrix(mesh, "point")     # (N, F) float64 + recorded columns
meshioplusplus.write_dataset("out_*.vtu", "dataset/") # mesh_id-keyed partitioned Parquet
t = meshioplusplus.to_torch(mesh)                     # torch tensors, adopted zero-copy
```

`feature_matrix`'s column order is a stated, versioned contract recorded in the returned schema, so training and inference cannot silently disagree; `write_dataset` streams a glob / directory / transient series into hive-partitioned Parquet (or chunked zarr/hdf5 groups, `[zarr]`/h5py) with a strict shared schema and a JSON manifest; `to_torch`/`to_jax` adopt the DLPack payload per framework (no `[torch]`/`[jax]` extra, deliberately — the CuPy precedent). See [the ML docs](https://loumalouomega.github.io/meshioplusplus/ml.html).

A *collection* of solution outputs is catalogued by a hand-editable [dataset manifest](https://loumalouomega.github.io/meshioplusplus/datasets.html) (`DatasetManifest` — sources, train/valid/test splits, tags, groups, notes; curated in Python, by the `meshioplusplus dataset` CLI group, over MCP, or with a text editor, all against the same JSON; `dataset add --stats --resume` records each file's counts, bounds and digest from its header and resumes an interrupted run), a written file's provenance exports as W3C PROV-JSON or an RO-Crate (`provenance_to_prov`, `write_ro_crate`), and the [PhysicsNeMo adapter](https://loumalouomega.github.io/meshioplusplus/physicsnemo.html) (`meshioplusplus.physicsnemo`) trains straight off it: `graph_sample` builds the MeshGraphNet tensor set per mesh, `field_stats`/`edge_stats` stream normalization stats in PhysicsNeMo's own convention, `make_dataset` yields a PyTorch Geometric dataset and `make_reader` a Gen-2 `Reader`, and `run_training`/`predict` (also `python -m meshioplusplus.physicsnemo.train --spec`, and the dashboard's *Start training*) run the loop and write predictions back onto the mesh — for five model families (MeshGraphNet on the mesh graph; SRResNet, FNO and AFNO on [regular grids](https://loumalouomega.github.io/meshioplusplus/grids.html), the operators 2-D through a thin-axis squeeze; and DeepONet for parameters-in/field-out over each entry's `Metadata`) — with worked, GPU-executed end-to-end examples in [`example/physicsnemo/`](example/physicsnemo/).

See [the interoperability docs](https://loumalouomega.github.io/meshioplusplus/interop.html) for the full mapping tables, the zero-copy contract, and the Open3D and DOLFINx bridges, and [the GPU docs](https://loumalouomega.github.io/meshioplusplus/gpu.html) for the device handoff.

For a **grid-shaped** model — a 3-D CNN, or a superresolution network taking a coarse grid to a fine one — the shape a mesh has to become is a dense array, and `sample_grid` is that step:

```python
spec  = mio.GridSpec.from_mesh(mesh, resolution=(64, 64, 64))
array = mio.sample_grid(mesh, spec, fields=["T", "vel"])   # (C, D, H, W), channels first then z,y,x
array.coverage                                             # how much of the grid is actually inside the mesh
result = mio.scatter_grid(prediction, mesh)                # and back onto the mesh, trilinearly
```

Grids are ordinary hexahedron meshes, so `view`, `crop` and every writer work on one; cache them as `.vti`, which stores the lattice exactly. `power_spectrum` reports whether a super-resolved field carries the right small-scale content, which a pointwise error cannot see. See [mesh and regular grids](https://loumalouomega.github.io/meshioplusplus/grids.html).

For a **point-cloud** model — Transolver, FLARE, DoMINO, anything whose cost is quadratic in its token count — the shape is a fixed number of points, and `select_points` is that step:

```python
budget = mio.select_points(mesh, 4096)                     # farthest-point sampling; method="grid" scales to millions
tokens = budget.take(mio.feature_matrix(mesh).matrix)      # (4096, F), the column contract intact
cloud  = mio.subsample_points(mesh, budget)                # a vertex-block point cloud every writer accepts
```

The selection is kept in selection order, so one farthest-point budget at 8192 serves 4096 and 2048 by slicing. See [point-cloud budgets](https://loumalouomega.github.io/meshioplusplus/point_budgets.html).

For a **particle** method there is no connectivity to build a graph from at all — a smoothed-particle or discrete-element state is a cloud of positions, and what makes two particles interact is the interaction radius:

```python
edges = mio.proximity_graph(cloud, radius=0.015)                    # or method="knn", max_neighbors=16
edges = mio.proximity_graph(cloud, radius=0.015, box_size=[2, 2, 2])  # periodic: minimum image
attrs = mio.edge_vectors(cloud.points, edges)                       # displacement, then its norm
```

For a **transient** surrogate the shape is a window — the last K states of every node, oldest first — and `iter_windows` builds them in three schemes over a manifest, while `rollout` feeds a model its own predictions back and reports how the error grows, which a one-step validation loss cannot show. `Augmentation` randomizes each case's pose per epoch, drawn deterministically from `(seed, epoch, index)` and replayed coherently across a paired input and target.

A trained model answers any mesh it is given, and the answer for a part unlike anything it saw is finite, plausible and wrong. `GeometryGuard` is the check it cannot make for itself — fit a description of the shapes a dataset contains, score a new one against it, and get back the descriptors that put it there. The descriptors are deliberately not scale- or position-invariant, because a scaled part is a different part.

Once a model is trained, applying it to one mesh needs no manifest at all — `meshioplusplus predict model.mdlus part.vtu part_pred.vtu`, or `predict_file` from Python. Everything comes from the checkpoint's own model card, and a mesh carrying no truth predicts anyway rather than reporting an error against itself.

The same call adds *world* edges beside a mesh's own — contact between surfaces that are near but not connected — and `bistride_hierarchy` coarsens a graph so a signal crosses the mesh in logarithmically many message-passing steps. **`multiscale_graph(mesh)`** builds the whole hierarchy in the C++ core, by bistride pooling, surface decimation or cell agglomeration, with edge features and the interpolation between levels, and `to_multiscale_pyg` hands it to PyTorch Geometric without copying. See [proximity graphs](https://loumalouomega.github.io/meshioplusplus/proximity_graphs.html).

If PhysicsNeMo itself is unfamiliar, [**PhysicsNeMo basics**](https://loumalouomega.github.io/meshioplusplus/physicsnemo/overview.html) is a fourteen-page map of the framework — what a `Module` and a `.mdlus` checkpoint are, which of the 25 architecture families fits the shape of your data, how simulation output becomes batched tensors, and where meshio++ ends and the framework begins. Each page closes by naming what meshio++ supplies, or by saying plainly that nothing does.

</details>

<details>
<summary><b>MCP server</b> — expose every operation to AI agents over the Model Context Protocol (click to expand)</summary>

### MCP server

Every operation in this README is also exposed to AI agents as a tool over the [Model Context Protocol](https://modelcontextprotocol.io/) — reading/writing all the formats, conversion, and the full mesh- and data-operation suite:

```sh
pip install "meshioplusplus[mcp]"
claude mcp add meshioplusplus -- meshioplusplus-mcp
```

Then ask the agent to convert, inspect, slice, partition, … and it drives the 273 tools itself. Tools are file-path based (optionally sandboxed with `--root DIR`), parsed inputs are cached between calls and re-read when a file changes, and every report is strict JSON. `meshioplusplus-mcp --http` (`pip install "meshioplusplus[dashboard]"`) serves the same tools over HTTP — MCP over streamable HTTP for agents, plus the JSON API the browser [dataset dashboard](https://loumalouomega.github.io/meshioplusplus/dashboard.html) uses as its local companion process. With `--hosted` it serves people who have no files there, each in a [workspace of their own](https://loumalouomega.github.io/meshioplusplus/mcp.html#serving-strangers-hosted). See [the MCP docs](https://loumalouomega.github.io/meshioplusplus/mcp.html) for the tool table and client setup.

A program that links meshio++ can [embed the server](https://loumalouomega.github.io/meshioplusplus/mcp.html#embedding-the-server) instead, from C++, C, Fortran, Julia, R, Octave / MATLAB, Rust or JavaScript, with no Python and with tools of its own beside 179 of these; `meshioplusplus mcp` is the same server in the native command line.

</details>

<details>
<summary><b>Chat</b> — ask about mesh files in words, from the terminal (click to expand)</summary>

### Chat

Without an MCP host, `meshioplusplus chat` lets a Claude model call the same tools and answer in the terminal:

```sh
pip install "meshioplusplus[chat]"
ant auth login   # or set ANTHROPIC_API_KEY, ant CLI: https://platform.claude.com/docs/en/cli-sdks-libraries/cli/quickstart
meshioplusplus chat --read-only "which of the .vtu files here has inverted cells?"
```

The meshes stay on your machine: the model sees your question and the tools' JSON reports. It reaches only the working directory (or `--root DIR`). See [the chat docs](https://loumalouomega.github.io/meshioplusplus/chat.html).

</details>

<details>
<summary><b>Blender add-on</b> (click to expand)</summary>

### Blender add-on

Blender ships Python and reads almost no FEA formats. The add-on puts all 43 of meshio++'s behind `File > Import`.

It is a Blender 4.2+ **extension**, so the meshio++ wheel travels inside the zip — no pip step, no network at install time, nothing to configure. Download `meshioplusplus-<version>-<platform>.zip` from the [latest release](https://github.com/loumalouomega/meshioplusplus/releases) and drag it into a Blender window, or use _Edit / Preferences / Add-ons / Install from Disk_.

Volume meshes arrive as their boundary surface — Blender has no tetrahedron — with each `cell_data` array carried through to the faces of the cell that owned it, so a solid can still be coloured by its material. **Quads and n-gons are kept, not triangulated.** `point_data`, `cell_data` and named regions land as Blender attributes on the right domain.

The same bridge is two public functions, usable from Blender's scripting console: `to_blender(mesh)` and `from_blender(obj)`. See [the Blender docs](https://loumalouomega.github.io/meshioplusplus/blender.html).

</details>

<details>
<summary><b>ParaView plugin</b> (click to expand)</summary>

### ParaView plugin

<img alt="gmsh paraview" src="https://nschloe.github.io/meshio/gmsh-paraview.png" width="60%">
*A Gmsh file opened with ParaView.*

The ParaView plugin opens every format meshio++ reads and saves to every format it writes, with time steps, array selection, named regions (as arrays or as blocks), polyhedra and higher-order cells; and it brings the meshing and analysis operations ParaView has no equivalent for as filters under *Filters → meshio++*, plus one filter that runs any [settings pipeline](https://loumalouomega.github.io/meshioplusplus/pipeline).

- **The self-contained bundle** (any ParaView, Kitware's binaries included): download `meshioplusplus-paraview-<version>-<platform>-cp<XY>.zip` from the [release](https://github.com/loumalouomega/meshioplusplus/releases) matching your ParaView's Python (`pvpython -c "import sys; print(sys.version)"`), unzip it anywhere, and load `paraview-meshioplusplus-plugin.py` from it under _Tools / Manage Plugins / Load New_ (tick _Auto Load_). Nothing is installed.
- **Into ParaView's own Python** (a conda-forge or system ParaView): `pip install "meshioplusplus[all]"` for that Python, then load `<prefix>/share/meshioplusplus/paraview/paraview-meshioplusplus-plugin.py`.

See [the ParaView plugin docs](https://loumalouomega.github.io/meshioplusplus/paraview_plugin).

</details>

<details>
<summary><b>Benchmarks</b> — C++ core vs pure-Python meshio (click to expand)</summary>

### Benchmarks

How much does the C++ core help? The [`benchmark/`](https://github.com/loumalouomega/meshioplusplus/tree/master/benchmark) folder times read/write conversions against the original pure-Python [meshio](https://github.com/nschloe/meshio) on the formats both support (same in-memory mesh, same machine). The headline input is the bundled [`example.msh`](https://github.com/loumalouomega/meshioplusplus/blob/master/example/example.msh) — a real Gmsh bracket (~52k nodes, ~293k cells).

<img alt="meshio vs meshio++ speedup on example.msh" src="https://raw.githubusercontent.com/loumalouomega/meshioplusplus/master/benchmark/plots/benchmark_speedup.svg" width="85%">

meshio++'s biggest wins are the parallel and text paths: **VTU binary+zlib ~16× write** (the zlib blocks run across cores via an OpenMP backend with dynamic scheduling — hybrid P+E-core CPUs load-balance too), **VTU ASCII ~7× write / ~5× read**, and mixed-topology **XDMF read ~10×**. The binary and HDF5 formats that used to be *slower* — VTK/Gmsh binary, UGRID, and MED — are now at or above parity after an optimisation pass (bulk-buffered binary I/O, single-instruction `bswap` endianness conversion, a real parallel backend, an Eigen-backed MED transpose, **zero-copy cell reconstruction** that moves the connectivity buffer straight into the mesh, and uninitialised reader buffers + thread-parallel block copies so nothing is written twice); binary **reads** now match or beat numpy's `fromfile` — Gmsh ~1.7×, single-type VTK ~1.45×, and even mixed-topology VTK ~1.1×. Output stays byte-identical throughout.

The speedup is per-element: text/parallel formats climb out of the small-mesh regime and plateau (large meshes realise the full speedup):

<img alt="speedup vs mesh size" src="https://raw.githubusercontent.com/loumalouomega/meshioplusplus/master/benchmark/plots/benchmark_scaling.svg" width="85%">

Full methodology and a reproducible notebook are on the [Benchmarks](https://loumalouomega.github.io/meshioplusplus/benchmarks) doc page (source: [`benchmark/01_benchmark.ipynb`](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/01_benchmark.ipynb)). The [benchmark trends page](https://loumalouomega.github.io/meshioplusplus/benchmark_trends) keeps weekly history with raw measurements and environment metadata; timings remain informational. See [fuzzing and sanitizers](https://loumalouomega.github.io/meshioplusplus/fuzzing) for the POSIX fuzz tooling, instrumented HDF5/netCDF campaign and the XDMF-bundle and optional-runtime (ADIOS2, CGNS MLL, TecIO) production-path campaigns, including fault-injection checks for mutator isolation. The [OSS-Fuzz integration](https://loumalouomega.github.io/meshioplusplus/fuzzing#oss-fuzz) includes the confirmed maintainer contact and reproducible container checks for both declared sanitizers; upstream acceptance remains a separate onboarding step.

</details>

<details>
<summary><b>Reading only what you need</b> — selective reads, time steps, memory mapping, codecs (click to expand)</summary>

Contributors can audit the native core with `tools/performance-tidy.sh --jobs 4`: it runs Clang-Tidy's built-in `performance-*` checks separately from the include-hygiene gate, records deduplicated findings and actual build capabilities, and fails on incomplete scans without applying fixes. See the [performance-audit workflow](doc/benchmarks.md#clang-tidy-performance-audit) for ABI review and before/after validation.

The I/O sweep includes the single-type MFM tetrahedral input: `python benchmark/bench.py --sizes M,L --formats mfm --repeats 7`. Its native reader now uses bounded token views, with matching before/after file and mesh digests and substantially fewer allocation requests; see the [measured comparison](doc/benchmarks.md#mfm-bounded-token-views). MFM's mixed-cell conformance rejection and writer bytes are unchanged.

The [measured text-I/O batches](doc/benchmarks.md#off-medit-xyz-and-unv-second-reader-batch) extend bounded token/source-line views across point clouds, scientific mesh formats and solver decks, preserving writer bytes and parsed data across SEQ/OpenMP/TBB. Evidence includes separate timing/allocation measurements, both SEQ measurement orders and retained unfavorable observations. Ownership tests cover source replacement, nested Marc includes and mapped/buffered paths. DEX's sweep input supplies its required scalar nodal field without mutating the shared input; Tecplot's removed unused helper has no runtime-speedup claim.

The [shared-card pass](doc/benchmarks.md#shared-card-views-and-bounded-fortran-numbers) retains the installed owning API while native readers use private views and bounded Fortran-number parsing. Fixed/free-record scope and neutral results are documented alongside the improvements; C++ ABI 22 is unchanged.

Eight format-private adapters also [share bounded byte/record cursors](doc/benchmarks.md#shared-byte-and-record-cursors), preserving grammar and binary positioning. Evidence explicitly exercises native MDPA (whose public Python reader remains the reference) and Gmsh 4.1's tested single-type input, without changing mixed-cell conformance.

The [remaining deck-token pass](doc/benchmarks.md#remaining-deck-token-views) extends views to Abaqus comma/data rows, Nastran logical cards, Netgen whitespace fields and FLAC3D ASCII tokens, with stable ownership for noncontiguous joins and include/gzip sources. Both SEQ orders confirm reader gains; writer bytes and ABI 22 are unchanged.

[DEX normalization and source-copy removal](doc/benchmarks.md#source-copy-removal-and-temporary-ownership-guards) preserve temporary-string ownership and add sanitizer-tested cursor guards. The evidence distinguishes measured text paths from PLY's binary timing input and retains unfavorable writer observations rather than claiming universal speedups.

### Reading only what you need

```python
import meshioplusplus

mesh = meshioplusplus.read("big.vtu", points_only=True)   # geometry, no data arrays
mesh = meshioplusplus.read("big.vtu", arrays=["u", "p"])  # only these arrays
meta = meshioplusplus.read_metadata("big.vtu")            # counts/names, no heavy arrays

mesh = meshioplusplus.read("run.exo", time_step=-1)       # the last step of a time series
meta["time_values"]                                       # how many steps there are
```

VTU, VTP, XDMF and Gmsh skip the unwanted array bodies outright; other formats are read in full and filtered, and `meta["fell_back_to_full_read"]` says which happened. `time_step` picks one step of a multi-step file (`0` = the first, negative counts from the end); out of range is an error naming the available count rather than a silent fallback to step 0. Currently honoured by Exodus. A `lenient` option downgrades "this reader cannot represent construct X" errors to a warning plus a skip (currently MDPA's `Table`/`Geometries`/`Mesh`/`Constraints` blocks) — not "ignore all errors": a malformed file still fails. Large files can also be memory-mapped (automatic above 16 MiB), which roughly halves peak memory during a read. See [selective reads](doc/selective_read.md) and [memory-mapped reading](doc/mmap.md).

VTK XML output can additionally use **lz4** (ParaView-readable) or **zstd** (a meshio++ extension) instead of zlib, when built with `-DMESHIOPLUSPLUS_WITH_LZ4=ON` / `-DMESHIOPLUSPLUS_WITH_ZSTD=ON`. zlib remains the default. See [compression codecs](doc/codecs.md).

The native reads, writes and operations release the GIL, so a batch of files converts in a thread pool:

```python
from concurrent.futures import ThreadPoolExecutor

def convert(path):
    meshioplusplus.write(path.replace(".msh", ".vtu"), meshioplusplus.read(path))

with ThreadPoolExecutor() as pool:
    list(pool.map(convert, paths))  # list() re-raises any worker's exception
```

The HDF5, netCDF, ADIOS2, TecIO and gidpost formats release it too, but those libraries are not thread-safe, so the core serialises them on one lock: their threads queue instead of running in parallel. See [threads and the GIL](doc/architecture.md#threads-and-the-gil).

</details>

<details>
<summary><b>Installation</b> — PyPI, WebAssembly, Spack (click to expand)</summary>

### Installation

meshio++ is [available from the Python Package Index](https://pypi.org/project/meshioplusplus/), so simply run

```
pip install meshioplusplus
```

to install.

Additional dependencies (`netcdf4`, `h5py`) are required for some of the output formats and can be pulled in by

```
pip install meshioplusplus[all]
```

For JavaScript / browser use, the C++ core also ships as a WebAssembly npm package covering every format above — including the HDF5- and netCDF-backed ones (CGNS, H5M, HMF, MED, Exodus), as of v8.0.0:

```
npm install @meshioplusplus/wasm
```

See the [WebAssembly / JavaScript](https://loumalouomega.github.io/meshioplusplus/wasm) doc page for usage and the format-support table. Beside that lean artifact (MIT; Eigen is MPL-2.0) the package carries a full one (v17.2.0), loaded with `loadMeshioPlusPlus({}, {full: true})`: it links OpenCASCADE (STEP and IGES reading, `fitCad`), zstd, lz4 and bzip2, and is LGPL-2.1 with the OCCT exception for its OpenCASCADE part ([lean and full builds](https://loumalouomega.github.io/meshioplusplus/wasm#lean-and-full-builds)).

meshio++ is also on [Spack](https://spack.io), upstream in [`spack/spack-packages`](https://github.com/spack/spack-packages/pull/5624) — no checkout of this repo required:

```
spack install py-meshioplusplus +hdf5 +netcdf +zlib
```

With [Nix](https://nixos.org), the flake of this repository builds the command line with its libraries, and the Python package:

```
nix run github:loumalouomega/meshioplusplus -- info mesh.vtu
```

[Packaging](https://loumalouomega.github.io/meshioplusplus/packaging) lists every package manager and what each release provides for it.

See [Installation → Spack](https://loumalouomega.github.io/meshioplusplus/installation#spack) for the standalone C API package and the full variant list.

</details>

<details>
<summary><b>C++ API</b> — installable CMake package, mesh backends, ABI pinning (click to expand)</summary>

### C++ API

The full C++ core installs as a normal CMake package — the real `Mesh`, the format registry, every mesh/data operation, and the header-only Kratos bridge, none of which fit through a C ABI:

```
cmake -S . -B build -DMESHIOPLUSPLUS_BUILD_PYTHON=OFF -DMESHIOPLUSPLUS_INSTALL_CPP=ON
cmake --build build && cmake --install build --prefix /opt/meshioplusplus
```

```cmake
find_package(meshioplusplus 23.1.1 EXACT CONFIG REQUIRED COMPONENTS CXX)
target_link_libraries(my_solver PRIVATE meshioplusplus::core)
```

With `-DMESHIOPLUSPLUS_BUILD_MODULE=ON` the package also carries a C++20 module: [`import meshioplusplus;`](https://loumalouomega.github.io/meshioplusplus/cpp_api#import-meshioplusplus).

`EXACT` is the conservative pin: the C++ API makes **no ABI promise** (`Mesh`,
`ModelPart` and `GeometricalEntity` are header-defined types whose layout moves
with the headers), so library and consumer must be built from compatible
headers. The finer pin is `MESHIOPLUSPLUS_ABI_VERSION`, which moves only when a
change really would break an already-compiled consumer — so a release that
cannot affect you costs no rebuild. Either way a mismatch now fails at **link**
time rather than corrupting memory, and the C API is the stable one — pin
`find_package(meshioplusplus 16 … COMPONENTS C)` there. See
[ABI compatibility](https://loumalouomega.github.io/meshioplusplus/abi).

```cpp
#include "meshioplusplus/registry.hpp"
#include "meshioplusplus/operations/partition.hpp"

auto mesh  = meshioplusplus::registry_read("bracket.msh", "", {});
auto parts = meshioplusplus::partition(mesh, {.mNParts = 8});
```

All three [mesh backends](#c-mesh-backends) install side by side (`meshioplusplus::core_meshio`, `::core_native`, `::core_kratos`), so one prefix serves consumers that disagree about the backend; each carries its own backend macro, making a mismatch a compile or link error rather than silent UB. Kratos consumers get the whole `ModelPart` surface: application entity names such as `SmallDisplacementElement3D4N` are preserved end to end (file → `Mesh` → `ModelPart` → file), material data crosses as `Properties` key/value pairs, and nested SubModelParts round-trip as `parent/child` region names. meshio++ itself is **serial** — there is no MPI anywhere in the API; `partition(mesh, {nparts, ghost_layers})` produces the shared-node halo an MPI assembly needs (with `partition:ghost` and `partition:owner` on each piece) and each rank takes its own piece. `try_read`/`try_write`/`try_sniff` return a `Result` instead of throwing, `MeshView` hands a solver the mesh's own buffers as spans, and any class meeting the `MeshLike` concept is written by `meshioplusplus::write` without converting it first. See the [C++ API](https://loumalouomega.github.io/meshioplusplus/cpp_api) doc page.

</details>

<details>
<summary><b>C / Fortran API</b> — shared library, OO module, Conan/vcpkg/Spack (click to expand)</summary>

### C / Fortran API

For HPC codes written in C or Fortran, the C++ core also builds as an installable shared library (`libmeshioplusplus`, pure-C99 header, pkg-config + `find_package` support) with a modern OO Fortran 2008 module on top:

```
./build/configure.sh --fortran --tests --build     # --c-api for the C API alone
cmake --install build/cpp-release --prefix /opt/meshioplusplus
```

```c
mio_mesh* m = mio_read("in.msh", NULL);
printf("%lld points\n", (long long)mio_mesh_num_points(m));
mio_write("out.vtu", m, NULL);
mio_mesh_free(m);
```

```fortran
use meshioplusplus
type(mio_mesh) :: m
call m%read("in.msh")
call m%write("out.vtu")
call m%free()
```

The C API is also packaged for **Conan** (root [`conanfile.py`](conanfile.py)) and **vcpkg** (overlay port under [`packages/vcpkg/meshioplusplus/`](packages/vcpkg/meshioplusplus)), both driving the same install/`find_package` path, plus **Spack** (upstream in [`spack/spack-packages`](https://github.com/spack/spack-packages/pull/5624), no checkout needed):

```
conan create . -o meshioplusplus/*:with_hdf5=True
vcpkg install meshioplusplus --overlay-ports=ports
spack install meshioplusplus +fortran +hdf5
```

Full mesh access (build meshes from raw arrays, zero-copy readback) is covered on the [C API](https://loumalouomega.github.io/meshioplusplus/c_api) and [Fortran](https://loumalouomega.github.io/meshioplusplus/fortran) doc pages.

</details>

<details>
<summary><b>Julia / R bindings</b> (click to expand)</summary>

### Julia / R bindings

The same installed C library also carries bindings for **Julia** and **R**, the two remaining languages of the scientific-computing audience. Both are layered on `libmeshioplusplus` exactly as the Fortran module is — no new C++, and the core stays untouched:

```julia
import MeshioPlusPlus as mio
m = mio.read("bracket.msh")
mio.write(mio.extract_surface(m), "surface.vtu")
```

```r
library(meshioplusplus)
m <- mio_read("bracket.msh")
mio_write(mio_extract_surface(m), "surface.vtu")
```

Julia and R are both **column-major**, so — as in Fortran — points shaped `(dim, n)` and connectivity `(nodes_per_cell, n)` are the *same memory* as the C API's row-major shapes, and nothing is ever transposed. Node indices are **1-based**, with the shift applied inside the copying accessors only; Julia additionally exposes genuine zero-copy borrows (`points_ptr`, `connectivity_ptr`) whose validity window is enforced rather than merely documented. R is **copy-only** — R vectors are R-managed, so a borrow cannot survive into R — and says so plainly instead of implying parity.

> [!IMPORTANT]
> **The Julia binding is not MIT.** [`bindings/julia/`](bindings/julia) is released under the **GNU General Public License, version 3 (GPL-3.0)** — a copyleft license, not a permission-required one: anyone may use, modify or sell it commercially with no permission needed, but distributing it or a modified version of it must be under GPL-3.0 too, with source available; purely private use carries no obligation. Everything else in this repository, including the C API it calls and the R binding, remains MIT.

See the [Julia](https://loumalouomega.github.io/meshioplusplus/julia) and [R](https://loumalouomega.github.io/meshioplusplus/r) doc pages.

</details>

<details>
<summary><b>Octave / MATLAB binding</b> (click to expand)</summary>

### Octave / MATLAB binding

[`bindings/octave/meshioplusplus`](bindings/octave/meshioplusplus) binds the same installed C library for **GNU Octave** and **MATLAB**, with every function of the R binding under the `mio.` package namespace. It is plain C over the MEX API, so one set of sources builds with Octave's `pkg install` (or `mkoctfile --mex`) and with MATLAB's `mex` (`mio_build`):

```matlab
m = mio.read('bracket.msh');
mio.write(mio.extract_surface(m), 'surface.vtu');
p = mio.points(m);              % num_points x 3, one point per row
c = mio.connectivity(m, 1);     % num_cells x nodes_per_cell, 1-based
```

Arrays follow the MATLAB convention of **one entity per row**, so `trisurf(c, p(:,1), p(:,2), p(:,3))` works directly. Indices are **1-based**, data arrays keep their stored class (`int32`, `single`, ...), and meshes are `handle` objects that free the native mesh when their last reference goes. Development and CI use GNU Octave. See the [Octave / MATLAB](https://loumalouomega.github.io/meshioplusplus/octave) doc page.

</details>

<details>
<summary><b>Rust binding</b> (click to expand)</summary>

### Rust binding

[`bindings/rust/`](bindings/rust) is a two-crate MIT workspace (`meshioplusplus-sys` + `meshioplusplus`) layered on the same installed C library via `bindgen`:

```rust
use meshioplusplus::{ops, read, write};

let m = read("bracket.msh", None)?;
let surf = ops::extract_surface(&m, true)?;
write("surface.vtu", &surf, None)?;
let pts = m.points_f64()?;          // zero-copy &[f64] borrow tied to &m
```

Arrays are **row-major** and **0-based** (with optional `ndarray` `ArrayView2` support), `Drop` frees every native handle automatically, and Rust's borrow checker enforces the C API's borrow window (`&self` getters vs `&mut self` mutators) at compile time. See the [Rust](https://loumalouomega.github.io/meshioplusplus/rust) doc page.

</details>

<details>
<summary><b>Single-header C++</b> — STB-style amalgamation, examples (click to expand)</summary>

### Single-header C++

The whole C++ core is also amalgamated into one self-contained, [STB](https://github.com/nothings/stb)-style header — [`src/single_include/meshioplusplus/meshioplusplus.hpp`](src/single_include/meshioplusplus/meshioplusplus.hpp) — with pugixml bundled and no external dependencies by default. Drop it in, no CMake or linking required:

```cpp
// in exactly ONE .cpp:
#define MESHIOPLUSPLUS_IMPLEMENTATION
#include "meshioplusplus/meshioplusplus.hpp"
// elsewhere: just #include it (declarations only)
```

```
g++ -std=c++20 -I src/single_include main.cpp
```

It is generated by `./tools/amalgamate.sh` and kept in sync by CI. See the [single-header](https://loumalouomega.github.io/meshioplusplus/single_header) doc page (optional HDF5/netCDF/zlib formats via `MESHIOPLUSPLUS_HAS_*` macros).

[`example/cpp/`](example/cpp/) is the C++ counterpart of [`example/python/`](example/python/): the same tour of meshio++, called directly against this single header instead of the Python bindings, on the [xeus-cpp](https://github.com/compiler-research/xeus-cpp) Jupyter kernel — no PyVista either, renders go through meshio++'s own SVG writer. [`example/julia/`](example/julia/) and [`example/r/`](example/r/) are the same tour again, called through the Julia and R bindings on their own Jupyter kernels ([IJulia](https://github.com/JuliaLang/IJulia.jl) / [IRkernel](https://irkernel.github.io/)) — since those flat-ABI bindings can't drive the SVG writer's data-driven colouring either, quality/field renders are small charts instead of colour.

</details>

<details>
<summary><b>C++ mesh backends</b> — MESHIO / NATIVE / KRATOS (click to expand)</summary>

### C++ mesh backends

Standalone C++ builds (no Python) can swap the in-memory mesh structure at compile time via `MESHIOPLUSPLUS_MESH_BACKEND` — every format works identically under each backend:

- **MESHIO** (default; the Python extension and PyPI wheels always use it) — mirrors the Python `meshio.Mesh`;
- **NATIVE** — the fastest pure-C++ structure (canonical Float64/Int64 storage, cell-type enum, CSR ragged blocks); the WebAssembly build uses it;
- **KRATOS** — a [Kratos Multiphysics](https://github.com/KratosMultiphysics/Kratos)-style `ModelPart` (Nodes/Elements/Conditions/SubModelParts) plus a header-only templated bridge that populates a real `Kratos::ModelPart` with no Kratos build dependency.

```
./build/configure.sh --mesh-backend NATIVE --tests --build
```

All three also install side by side from a single prefix (`MESHIOPLUSPLUS_INSTALL_CPP=ON`), as `meshioplusplus::core_meshio` / `::core_native` / `::core_kratos` — see the [C++ API](https://loumalouomega.github.io/meshioplusplus/cpp_api) page. See the [C++ mesh backends](https://loumalouomega.github.io/meshioplusplus/cpp_backends) doc page.

</details>

### Testing

To run just the Python suite, check out this repository, install it with the test extras, and type

```
pytest tests/python/
```

To run *everything* — the Python suite alongside the C++ [GoogleTest](https://github.com/google/googletest) suite (and, when configured, the Fortran API test) — with a single command, `pip install -e .` first so `meshioplusplus` and `pytest` are importable, then configure with `-DMESHIOPLUSPLUS_BUILD_TESTS=ON` and let CTest discover both:

```
pip install -e .
cmake -S . -B build -DMESHIOPLUSPLUS_BUILD_TESTS=ON
cmake --build build
ctest --test-dir build --output-on-failure
```

`ctest` picks up the GoogleTest cases (via `gtest_discover_tests`) plus a `python_suite` entry that runs `pytest tests/python/` — the latter is only added when `meshioplusplus`/`pytest` are importable by the Python CMake found, so a tree built without the editable install still runs the C++ suite alone.

### Security

meshio++ parses files from sources you may not control. Report a vulnerability privately through GitHub's security advisories, as described in [`SECURITY.md`](SECURITY.md); the readers are fuzzed continuously ([fuzzing](doc/fuzzing.md)).

### License

meshio++ is published under the [MIT license](https://en.wikipedia.org/wiki/MIT_License), with **one exception**: the Julia binding in [`bindings/julia/`](bindings/julia) is released under the [GNU General Public License, version 3](bindings/julia/LICENSE) (GPL-3.0). GPL-3.0 is copyleft, not permission-required: anyone may use, modify or sell it commercially without asking, but distributing it (or a modified version) must be under GPL-3.0 too, with source available; purely private/internal use carries no obligation at all. Nothing else is affected at the source level: the C++ core, the C API that binding calls, and the R binding are all MIT. The PyPI wheels, the release command-line binaries, the Blender extension zip (which carries the wheel) and the Conan and vcpkg packages built with OpenCASCADE, which is their default, contain LGPL-2.1 code, so they are licensed `MIT AND (LGPL-2.1-only WITH OCCT-exception-1.0)`, as [`LICENSE-BINARIES.md`](LICENSE-BINARIES.md) and [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md) state. A build from source without OpenCASCADE is MIT.

### Powered by meshio++

If your project uses meshio++, you can [add a static or animated badge to your README](doc/logo/README.md#powered-by-meshio-badge).

### Acknowledgements

**meshio++ is a fork of [meshio](https://github.com/nschloe/meshio)** by [Nico Schlömer](https://github.com/nschloe) and its contributors (MIT). meshio is where the `Mesh` data model, the cell-type naming, and the great majority of the format readers and writers come from; this fork adds a C++20 core, an operations layer, and the C/Fortran/WebAssembly bindings on top of that foundation. The original copyright is retained in [`LICENSE`](LICENSE).

Some code and test fixtures also come from [Simvia's `meshlane` fork](https://github.com/simvia-tech/meshlane) of meshio (MIT), credited per-change in [`CITATION.cff`](CITATION.cff) and [`CHANGELOG.md`](CHANGELOG.md).

The C++ core has no mandatory dependency. Everything below is either optional, bundled, or confined to one binding or tool; the PyPI base wheel links zlib, gidpost and pugixml statically (OpenCASCADE is the `meshioplusplus-occt` add-on wheel) and the release CLI binaries link OpenCASCADE as well ([`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md)).

<details>
<summary><b>Dependency and credit tables</b> (click to expand)</summary>

#### Runtime dependencies (Python)

| Project | Used for | License |
| --- | --- | --- |
| [NumPy](https://numpy.org/) | the array type the whole data model is built on | BSD-3-Clause |
| [Rich](https://github.com/Textualize/rich) | CLI output formatting | MIT |

#### Optional dependencies

| Project | Extra | Used for | License |
| --- | --- | --- | --- |
| [Polyscope](https://polyscope.run/) | `[viewer]`, `[all]` | the desktop viewer and `screenshot()` | MIT |
| [anywidget](https://anywidget.dev/) | `[widget]` | the Jupyter widget, `mesh_widget()` | MIT |
| [PyVista](https://pyvista.org/) | `[pyvista]` / `[interop]` | `to_pyvista()` / `from_pyvista()` | BSD-3-Clause |
| [trimesh](https://trimesh.org/) | `[trimesh]` / `[interop]` | `to_trimesh()` / `from_trimesh()` | MIT |
| [Open3D](https://www.open3d.org/) | `[open3d]` | `to_open3d()` / `from_open3d()` | MIT |
| [ManimCommunity](https://www.manim.community/) | `[manim]` | `to_manim()`, for [animations](doc/manim.md) | MIT |
| [DOLFINx](https://github.com/FEniCS/dolfinx) | — (conda-forge `fenics-dolfinx`, or apt) | `to_dolfinx()` / `from_dolfinx()` | LGPL-3.0-or-later |
| [PETSc](https://petsc.org/) | — (conda-forge `petsc4py`) | `to_petsc_dmplex()` / `from_petsc_dmplex()` | BSD-2-Clause |
| [PyMFEM](https://github.com/mfem/PyMFEM) | — (`pip install mfem`) | `to_mfem()` / `from_mfem()` | BSD-3-Clause |
| [Kratos Multiphysics](https://github.com/KratosMultiphysics/Kratos) | — (`pip install KratosMultiphysics`) | `to_kratos_model_part()` / `from_kratos_model_part()` | BSD-4-Clause |
| [preCICE](https://precice.org/) | — (conda-forge `pyprecice`) | `to_precice_mesh()` | LGPL-3.0 |
| [pyarrow](https://arrow.apache.org/) | `[arrow]` / `[interop]` | the Arrow/Parquet data export | Apache-2.0 |
| [pandas](https://pandas.pydata.org/) | `[pandas]` / `[interop]` | `to_pandas()` | BSD-3-Clause |
| [polars](https://pola.rs/) | `[polars]` / `[interop]` | `to_polars()` | MIT |
| [zarr](https://zarr.dev/) | `[zarr]` | the `write_dataset(format="zarr")` chunked-dataset backend | MIT |
| [CuPy](https://cupy.dev/) | — (wheels are CUDA-version-specific, e.g. `cupy-cuda13x` — see the GPU docs) | `to_cupy()` / `from_cupy()` | MIT |
| [MCP Python SDK](https://github.com/modelcontextprotocol/python-sdk) | `[mcp]` | the `meshioplusplus-mcp` server exposing every operation to AI agents | MIT |
| [Anthropic Python SDK](https://github.com/anthropics/anthropic-sdk-python) | `[chat]` | `meshioplusplus chat` | MIT |
| [h5py](https://www.h5py.org/) | `[all]` | the Python fallback for CGNS, H5M, MED, XDMF | BSD-3-Clause |
| [netCDF4](https://unidata.github.io/netcdf4-python/) | `[all]` | the Python fallback for Exodus | MIT |
| [KaHIP](https://kahip.github.io/) | `[kahip]` / CMake | the quality graph-partitioning backend | MIT |
| [Open CASCADE Technology](https://github.com/Open-Cascade-SAS/OCCT) | CMake (`-DMESHIOPLUSPLUS_WITH_OCCT=ON`) | `fit_cad`: analytic, freeform, fillet and thread CAD faces sewn into a STEP solid; STEP/IGES reading; on by default and auto-detected, linked statically into the PyPI wheels, the release CLI binaries, the Blender extension, the Conan and vcpkg packages (by default) and the full WASM artifact (`build/build-occt.sh`, [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md)) | LGPL-2.1 with the OCCT exception |
| [zstandard](https://github.com/indygreg/python-zstandard), [lz4](https://github.com/python-lz4/python-lz4) | `[codecs]` | the Python fallback for the optional VTK block codecs, and `.zst` input before Python 3.14 | BSD-3-Clause / BSD-2-Clause |
| [fsspec](https://filesystem-spec.readthedocs.io), [aiohttp](https://docs.aiohttp.org) | `[remote]` | reading meshes from URLs (`https://`, `s3://`, `gs://`...; object stores add `s3fs`/`gcsfs`/`adlfs`) | BSD-3-Clause / Apache-2.0 |

#### Bundled and build-time

| Project | Used for | License |
| --- | --- | --- |
| [pugixml](https://pugixml.org/) (vendored, 1.14) | XML parsing in the C++ core (vendored in `src/cpp/third_party/`); statically linked into the wheels and CLI binaries | MIT |
| [gidpost](https://www.gidsimulation.com/) (vendored, 2.14) | the GiD postprocess writer; statically linked into the wheels, the CLI binaries and both WASM pairs | BSD-2-Clause-Views |
| [Eigen](https://eigen.tuxfamily.org/) | the MED Fortran↔C transpose (git submodule, optional); compiled only where HDF5 is built, so only into the lean WASM build | MPL-2.0 |
| [pybind11](https://github.com/pybind/pybind11) | the Python bindings | BSD-3-Clause |
| [scikit-build-core](https://github.com/scikit-build/scikit-build-core) | the CMake-driven build backend | Apache-2.0 |
| [Emscripten](https://emscripten.org/) | the WebAssembly build | MIT / NCSA |
| [GoogleTest](https://github.com/google/googletest) | the C++ test suite | BSD-3-Clause |
| [zlib](https://zlib.net/) (vendored, 1.3.1) | statically linked into the wheels and CLI binaries, where it backs VTU compression and the GiD writer; a source build uses the system zlib | Zlib |
| [Zstandard](https://facebook.github.io/zstd/), [LZ4](https://lz4.org/) | optional compression codecs | BSD-3-Clause / BSD-2-Clause |
| [HDF5](https://www.hdfgroup.org/solutions/hdf5/), [netCDF](https://www.unidata.ucar.edu/software/netcdf/) | optional native paths for HDF5/netCDF-backed formats | BSD-3-Clause / MIT-like |

#### Browser viewer (isolated under [`src/viewer/`](src/viewer/))

| Project | Used for | License |
| --- | --- | --- |
| [vtk.js](https://kitware.github.io/vtk-js/) | all rendering, colour maps and the scalar bar | BSD-3-Clause |
| [Vite](https://vite.dev/) | the app build | MIT |
| [vite-plugin-singlefile](https://github.com/richardtallent/vite-plugin-singlefile) | the self-contained wheel-bundled build | MIT |
| [Playwright](https://playwright.dev/) | the end-to-end tests and the documentation screenshots | Apache-2.0 |

#### Also

[Kratos Multiphysics](https://github.com/KratosMultiphysics/Kratos) (BSD-3-Clause) is the source of the skin-detection algorithm, the EnSight writer logic, the KaHIP partitioning approach and the `FindKaHIP.cmake` module, all these 3 implementation are from the original author of this project as well. Also thanks to its `ModelPart` design informs the KRATOS mesh backend. [VTK](https://vtk.org/) and [Verdict](https://github.com/sandialabs/verdict) (both BSD-3-Clause) define the mesh-quality formulas. The documentation is built with [VitePress](https://vitepress.dev/) (MIT) and [Doxygen](https://www.doxygen.nl/) (GPL-2.0, used as a tool only). The logo renders the [Stanford Bunny](https://www.thingiverse.com/thing:88208) ("Stanford Bunny — Digitized!" by MakerBot, CC-BY).

Thank you to all of them.

</details>

<!-- The MCP registry reads this from the PyPI description to check who owns the package. -->
<!-- mcp-name: io.github.loumalouomega/meshioplusplus -->
