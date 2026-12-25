<!-- Detailed roadmap specification split from doc/roadmap.md -->

# Specification index

### Specification index

Entries unmarked below were checked against a search result for the title, authors and venue on 10 December 2026; entries marked † could not be opened or matched and must be checked before relying on them (the legend of [format reach](#format-reach)). Most hosts behind the † links are not reachable from the CI sandbox, so a reader with a browser closes the rest.

| Topic | Where to read |
| --- | --- |
| meshio (upstream) | github.com/nschloe/meshio † |
| VTK legacy and XML, VTKHDF, `.vtpd`/`.vtpc` | docs.vtk.org: *VTK File Formats* (`design_documents/VTKFileFormats.html`) and *VTKHDF File Format* (`vtk_file_formats/vtkhdf_file_format/`, whose changelog adds `PartitionedDataSetCollection` in version 2.1, `StructuredGrid` and `RectilinearGrid` in 2.7, `Table` in 2.8 and shared polyhedron faces in 2.9); *VTK XML* (`vtk_file_formats/vtkxml_file_format.html`), for the polyhedron arrays of versions 2.3 and 2.5; the class page of `vtkXMLPartitionedDataSetCollectionReader` was not opened † |
| Gmsh MSH 2.2 and 4.1 | gmsh.info, *Gmsh file formats* † |
| CGNS SIDS and MLL | cgns.github.io †; cgns.org, *SIDS*, *Grid* (`standard/SIDS/grid.html`: `NGON_n`, `NFACE_n`) |
| Fluent Common Fluids Format (`.cas.h5`, `.dat.h5`) | docs.vtk.org, `IO/FLUENTCFF`, and the `vtkFLUENTCFFReader` class page |
| Exodus, Nemesis, `exodiff` | SEACAS documentation (sandialabs.github.io/seacas-docs) † |
| OpenFOAM mesh and collated I/O | openfoam.com and cfd.direct user guides † |
| MOAB H5M and DAGMC | sigma.mcs.anl.gov/moab-library and svalinn.github.io/DAGMC † |
| PyFR `.pyfrm` / `.pyfrs` | pyfr.org and github.com/PyFR/PyFR (`BSD-3-Clause`, verified) |
| Nek5000 / NekRS `.re2` / `.fld` | nek5000.github.io/NekDoc and github.com/Nek5000/nekRS (`BSD-3-Clause`, verified) |
| STEP AP242 tessellated & PMI | ISO 10303-242 (*Managed model-based 3D engineering*), CAx-IF Recommended Practices for Tessellated Geometry and PMI (cax-if.org) † |
| Eclipse / OPM corner-point grids (`.grdecl`, `.egrid`) | OPM Flow manual and `opm-common` deck/EGRID format documentation (opm-project.org) † |
| AMReX plotfiles | amrex-codes.github.io/amrex/docs_html/Visualization.html † |
| libMeshb (`.meshb`) | github.com/LoicMarechal/libMeshb † |
| glTF, Draco, meshopt, 3D Tiles | github.com/KhronosGroup/glTF (`KHR_draco_mesh_compression`, `EXT_meshopt_compression`, `KHR_meshopt_compression`); registry.khronos.org/glTF and github.com/CesiumGS/3d-tiles (`3DTILES_content_gltf`) † |
| OpenUSD | openusd.org † |
| Conduit Blueprint, Catalyst, Ascent | llnl-conduit.readthedocs.io, catalyst-in-situ.readthedocs.io, ascent.readthedocs.io † |
| ADIOS2 and Fides | adios2.readthedocs.io, fides.readthedocs.io † |
| Zarr v3 | zarr-specs.readthedocs.io † |
| Apache Arrow C Data Interface | arrow.apache.org/docs/format/CDataInterface.html † |
| W3C PROV, RO-Crate | w3.org/TR/prov-overview, researchobject.org/ro-crate † |
| `std::expected`, `std::mdspan` | en.cppreference.com † |
| nanobind | github.com/wjakob/nanobind, nanobind.readthedocs.io (*Packaging*, *Split mode*) |
| Python packaging and versions | PEP 619 and 790 (3.10 and 3.15 schedules), PEP 740 (attestations), PEP 779 (free-threading), PEP 803 (`abi3t`), at peps.python.org |
| OSS-Fuzz | google.github.io/oss-fuzz (*Accepting new projects*, *New project guide*, *Continuous integration*) |
| ManimCommunity, ManimGL | github.com/ManimCommunity/manim and docs.manim.community; github.com/3b1b/manim and 3b1b.github.io/manim (the second backend of 13.3.6) † |
| WebVTT | w3.org/TR/webvtt1 † |
| arXiv: submission, TeX, categories, licences, endorsement, AI policy | info.arxiv.org/help (*submit*, *submit_tex*, *endorsement*, *license*), arxiv.org/category_taxonomy, info.arxiv.org/help/moderation † |
| Journal author guidelines | joss.readthedocs.io (JOSS); the *Guide for authors* of SoftwareX, Advances in Engineering Software and Computer Physics Communications at sciencedirect.com; dl.acm.org/journal/toms (ACM TOMS); link.springer.com/journal/366 (Engineering with Computers) † |
| Citation File Format (`preferred-citation`) | citation-file-format.github.io † |
| MSC 2020, ACM CCS | msc2020.org, dl.acm.org/ccs † |
| Creative Commons BY 4.0 | creativecommons.org/licenses/by/4.0 † |
| VTK mesh-aware math | Kitware's *Math on Meshes* (kitware.com/math-on-meshes); docs.vtk.org, `vtkmodules.numpy_interface.algorithms`, `vtkCellDerivatives`, `vtkMatrixMathFilter`, `vtkGradientFilter`, the CellGrid filters † |
| Verdict quality metrics | Stimpson et al., *The Verdict Geometric Quality Library*, Sandia report SAND2007-1751 |
| Vortex criteria | Hunt, Wray and Moin 1988 (Q); Chong, Perry and Cantwell 1990 (Δ), *Phys. Fluids A* 2; Jeong and Hussain 1995 (λ2), *J. Fluid Mech.* 285, `10.1017/S0022112095000462` |
| POD and Dynamic Mode Decomposition | Jovanović, Schmid and Nichols 2014, *Sparsity-promoting dynamic mode decomposition*, *Phys. Fluids* 26, `10.1063/1.4863670` (`arXiv:1309.4165`); Erichson, Mathelin, Brunton and Kutz 2019, *Randomized Dynamic Mode Decomposition*, *SIAM J. Appl. Dyn. Syst.* 18(4), `10.1137/18M1215013` (`arXiv:1702.02912`) |
| Superconvergent Patch Recovery (SPR) | Zienkiewicz and Zhu 1992, *The superconvergent patch recovery and a posteriori error estimates. Part 1: The recovery technique*, *Int. J. Numer. Methods Eng.* 33(7), `10.1002/nme.1620330702` |
| Multi-scale Physics-ML Mesh Graphs | Fortunato, Pfaff, Wirnsberger, Pritzel and Battaglia 2022, *MultiScale MeshGraphNets*, `arXiv:2210.00612`; Cao, Chai, Li and Jiang 2023, *Efficient Learning of Mesh-Based Physical Simulation with Bi-Stride Multi-Scale Graph Neural Network*, *ICML* (PMLR 202), `arXiv:2210.02573` |
| High-order curvilinear mesh untangling and accuracy | Toulorge, Geuzaine, Remacle and Lambrechts 2013, *Robust untangling of curvilinear meshes*, *J. Comput. Phys.* 254, `10.1016/j.jcp.2013.07.022` (volume and pages not opened: †); Toulorge, Lambrechts and Remacle 2016, *Optimizing the geometrical accuracy of curvilinear meshes*, *J. Comput. Phys.* 310, `10.1016/j.jcp.2016.01.023` (`arXiv:1507.04052`); Gargallo-Peiró, Roca, Peraire and Sarrate 2015, *Optimization of a regularized distortion measure to generate curved high-order unstructured tetrahedral meshes*, *Int. J. Numer. Methods Eng.* 103 † |
| Parallel-transport frames and swept hex meshing | Hanson and Ma 1995, *Parallel Transport Approach to Curve Framing*; Staten, Canann and Owen 1999, *BMSweep: Locating Interior Nodes During Sweeping*, *Eng. Comput.* 15; Mitchell 1996 / Shepherd and Johnson 2008 (hexahedral sheet pillowing) † |
| Intrinsic triangulations | Sharp, Soliman and Crane 2019, *Navigating Intrinsic Triangulations*, *ACM Trans. Graph.* 38(4), article 55, `10.1145/3306346.3322979` |
| Screened Poisson and Ball-Pivoting surface reconstruction | Kazhdan and Hoppe 2013, *Screened Poisson Surface Reconstruction*, *ACM Trans. Graph.* 32(3), `10.1145/2487228.2487237`; Bernardini, Mittleman, Rushmeier, Silva and Taubin 1999, *The Ball-Pivoting Algorithm for Surface Reconstruction*, *IEEE Trans. Vis. Comput. Graph.* 5(4), `10.1109/2945.817351` |
| ARAP and cage-based mesh deformation | Sorkine and Alexa 2007, *As-Rigid-As-Possible Surface Modeling*, *SGP*; Chao, Pinkall, Sanan and Schröder 2010, *A Simple Geometric Model for Elastic Deformations*, *ACM Trans. Graph.* 29(4); Ju, Schaefer and Warren 2005, *Mean Value Coordinates for Closed Triangular Meshes*, *ACM Trans. Graph.* 24(3); Lipman, Levin and Cohen-Or 2008 (Green Coordinates) † |
| Flip-free UV parameterization (SLIM) | Rabinovich, Poranne, Panozzo and Sorkine-Hornung 2017, *Scalable Locally Injective Mappings*, *ACM Trans. Graph.* 36(2), article 16 |
| Aggressive tetrahedral improvement | Klingner and Shewchuk 2007, *Aggressive Tetrahedral Mesh Improvement*, *Proc. 16th Int. Meshing Roundtable*; Freitag and Ollivier-Gooch 1997, *Tetrahedral mesh improvement using swapping and smoothing*, *Int. J. Numer. Methods Eng.* 40 † |
| Discrete exterior calculus, heat method | Desbrun, Hirani, Leok and Marsden, *Discrete Exterior Calculus* (`arXiv:math/0508341`) †; Crane, *Discrete Differential Geometry: An Applied Introduction* †; Crane, Weischedel and Wardetzky 2013 (heat method) † |
| Bilateral / guided mesh denoising | Fleishman, Drori and Cohen-Or 2003 (*SIGGRAPH*); Sun et al. 2007 (*IEEE TVCG*); Zheng et al. 2011 (*IEEE TVCG*); Zhang et al. 2015 (*IEEE TVCG*) † |
| Mean-curvature flow skeletonization | Au et al. 2008 (*SIGGRAPH*); Tagliasacchi et al. 2012 (*SGP*) † |
| Exact geodesic paths and flip-based geodesics | Sharp and Crane 2020 (*ACM Trans. Graph.* 39(6), *SIGGRAPH Asia*, *You Can Find Geodesic Paths in Triangle Meshes by Just Flipping Edges*, `10.1145/3414685.3417839`) |
| FFD and RBF mesh morphing | Sederberg and Parry 1986 (*SIGGRAPH*); de Boer, van der Schoot and Bijl 2007 (*Computers & Structures* 85) † |
| Preconditioned LOBPCG | Knyazev 2001 (*SIAM J. Sci. Comput.* 23(2), `10.1137/S1064827500366124`) |
| Spectral shape descriptors (HKS, WKS) | Sun, Ovsjanikov and Guibas 2009 (*SGP*); Aubry, Schlickewei and Cremers 2011 (*ICCV Workshops*) |
| Runge–Kutta step control | Dormand and Prince 1980, *J. Comput. Appl. Math.* 6(1), `10.1016/0771-050X(80)90013-3` |
| Safe C / Safe C++ (`safec++`, `safecc`) | safe-c-project.github.io and github.com/safe-c-project/safe-c (`Apache-2.0 WITH LLVM-exception`, verified) |

---

[← Back to Roadmap overview](../roadmap.md)
