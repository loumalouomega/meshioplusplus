# Third-party components in the meshio++ binaries

meshio++ itself is MIT ([LICENSE](LICENSE)). The binaries the project publishes — the PyPI wheels (the `meshioplusplus._core` extension), the release command-line executables, the Blender extension and the Conan and vcpkg packages built with OpenCASCADE — link the libraries below statically. [What the wheels contain](doc/installation.md#what-the-pypi-wheels-contain) lists what they leave out. A build from source links whichever of the optional native libraries it finds (see [installation](doc/installation.md)); the WebAssembly package lists its own in [`src/wasm/THIRD_PARTY_NOTICES.md`](src/wasm/THIRD_PARTY_NOTICES.md).

| Component | Version | Licence | Wheels | CLI binaries |
| --- | --- | --- | --- | --- |
| [Open CASCADE Technology](https://github.com/Open-Cascade-SAS/OCCT) | 7.6.3 | LGPL-2.1-only WITH OCCT-exception-1.0 | add-on wheel only (shared) | yes |
| [zlib](https://zlib.net/) | 1.3.1 | Zlib | yes | yes |
| [gidpost](https://www.gidsimulation.com/) (vendored) | 2.14 | BSD-2-Clause-Views | yes | yes |
| [pugixml](https://pugixml.org/) (vendored) | 1.14 | MIT | yes | yes |
| [nlohmann/json](https://github.com/nlohmann/json) (submodule) | 3.12.0 | MIT | yes | yes |
| [Polyscope](https://polyscope.run/) (submodule, with GLFW, glad, GLM, Dear ImGui, ImPlot, ImGuizmo, nlohmann/json, stb and MarchingCubeCpp) | `0c3dd68b` | MIT, and for its parts Zlib, MIT or public domain | CLI plugins only | no |
| [Netgen](https://ngsolve.org/) (nglib) | 6.2.2401 | LGPL-2.1-only | add-on wheel and CLI plugins only (shared) | no |
| [MMG](https://www.mmgtools.org/) | 5.8.0 | LGPL-3.0-or-later | add-on wheel and CLI plugins only (shared, without ELAS) | no |
| [HDF5](https://www.hdfgroup.org/solutions/hdf5/) | 1.14.6 | BSD-3-Clause | yes (Linux, macOS; static, symbols hidden) | no |
| [netCDF-C](https://www.unidata.ucar.edu/software/netcdf/) | 4.9.3 | BSD-3-Clause | yes (Linux, macOS, Windows; static) | no |
| [CGNS](https://cgns.github.io/) (cgnslib) | 4.5.2 | Zlib | yes (Linux, macOS; static) | no |
| [zstd](https://facebook.github.io/zstd/) | 1.5.7 | BSD-3-Clause (the library is dual-licensed BSD/GPL-2.0; the BSD option is used) | yes (Linux, macOS; static) | no |
| [LZ4](https://lz4.org/) | 1.10.0 | BSD-2-Clause (the library) | yes (Linux, macOS; static) | no |
| [meshoptimizer](https://github.com/zeux/meshoptimizer) | 1.3 | MIT (Uses meshoptimizer. Copyright (c) 2016-2026 Arseny Kapoulkine) | yes (Linux, macOS; static) | no |
| [Draco](https://github.com/google/draco) | 1.5.9 | Apache-2.0 | yes (Linux, macOS; static) | no |
| [bzip2](https://sourceware.org/bzip2/) | 1.0.8 | bzip2-1.0.6 (BSD-style) | yes (Linux, macOS; static) | no |
| [KaHIP](https://kahip.github.io/) | 3.25 | MIT | yes (Linux, macOS; static) | no |
| [CutCells](https://github.com/sclaus2/CutCells) | 0.5.0 (commit `3ccd9b0`, `build/deps-pins.sh`) | MIT (ships VTK-derived clip tables under BSD-3-Clause) | yes (Linux, macOS; static) | no |
| [Manifold](https://github.com/elalish/manifold) | 3.5.5 (`build/deps-pins.sh`) | Apache-2.0 | add-on wheel only (`meshioplusplus-manifold`, static) | no |
| [OpenVDB](https://www.openvdb.org/) | 12.0.1 (`build/deps-pins.sh`) | Apache-2.0 | add-on wheel only (`meshioplusplus-openvdb`, static) | no |
| [oneTBB](https://github.com/uxlfoundation/oneTBB) (for OpenVDB) | 2023.2.0 (`build/deps-pins.sh`) | Apache-2.0 | add-on wheel only (`meshioplusplus-openvdb`, static) | no |
| [Blosc](https://www.blosc.org/) (for OpenVDB, with its LZ4 1.10.0, zstd 1.5.6 and zlib 1.3.1) | 1.21.7 (`build/deps-pins.sh`) | BSD-3-Clause (its parts: BSD-2-Clause, BSD-3-Clause, MIT, Zlib) | add-on wheel only (`meshioplusplus-openvdb`, static) | no |
| [PROJ](https://proj.org/) | system (bring-your-own, `-DMESHIOPLUSPLUS_WITH_PROJ=ON`) | MIT | no | no |
| [METIS](https://github.com/KarypisLab/METIS) | system (bring-your-own, `-DMESHIOPLUSPLUS_WITH_METIS=ON`) | Apache-2.0 | no | no |
| [Scotch](https://gitlab.inria.fr/scotch/scotch) | system (bring-your-own, `-DMESHIOPLUSPLUS_WITH_SCOTCH=ON`) | CeCILL-C | no | no |
| [GCC runtime](https://gcc.gnu.org/onlinedocs/libstdc++/manual/license.html) (`libstdc++`, `libgcc_s`) | the build image's | GPL-3.0-or-later WITH GCC-exception-3.1 | musllinux wheels only (shared) | no |
| [Eigen](https://eigen.tuxfamily.org/) (submodule; header-only) | 3.4-dev | MPL-2.0 | yes (Linux, macOS) | no |

**OpenCASCADE is LGPL-2.1 with the OCCT exception**, so the published binaries are not plain MIT: their licence is `MIT AND (LGPL-2.1-only WITH OCCT-exception-1.0)`, as [`LICENSE-BINARIES.md`](LICENSE-BINARIES.md) states in every artifact. The meshio++ sources, and a build from source that does not link OpenCASCADE (`-DMESHIOPLUSPLUS_WITH_OCCT=OFF`, or no OpenCASCADE found), are MIT.

## Robust geometric predicates

The exact `orient2d`, `incircle`, `orient3d` and `insphere` tests of `mesh_cad_surface`'s triangulator (`src/cpp/src/detail/predicates.cpp`) implement the method of J. R. Shewchuk, *Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric Predicates* (Discrete & Computational Geometry 18, 1997), whose reference code Shewchuk placed in the public domain. They are written from the paper, are MIT like the rest of meshio++, and add no component to the table above; the attribution is recorded here and in `CITATION.cff`. No code from Triangle, TetGen, Gmsh, CGAL or the CDT library is used. `tetrahedralize(backend="tetgen")` and `backend="gmsh"` run a TetGen (AGPL-3.0) or Gmsh (GPL-2.0-or-later) program the user installed, as a separate process that exchanges files with meshio++ (`src/cpp/src/detail/external_mesher.cpp`); neither is linked, vendored or shipped, so neither adds a component to the table. `backend="ftetwild"` runs an fTetWild (MPL-2.0) program the user installed the same way, and adds no component either. `remesh_quads` runs a QuadriFlow (MIT) or Instant Meshes (BSD-3) program the user installed the same way, and adds no component either.

## Hexahedral transition schemes (CinoLib)

`octree_mesh`'s graded hexahedra (`hex_grading="graded"`) port code from [CinoLib](https://github.com/mlivesu/cinolib) (MIT, Copyright (C) 2016 Marco Livesu; authors Luca Pitzalis, Marco Livesu and Gianmarco Cherchi): the thirteen transition schemes (eight for strongly balanced grids, five more for weakly balanced ones) of `include/cinolib/hex_transition_schemes.h`, as integer tables generated by `tools/gen_hex_dual_schemes.py` into `src/cpp/src/detail/hex_dual_scheme_tables.cpp`, and the scheme detection, marking and orientation of `hex_transition_install.cpp` and `hex_transition_orient.cpp` and the dual of `dual_mesh.cpp`, rewritten in `src/cpp/src/detail/hex_dual_schemes.cpp`. Both files carry CinoLib's MIT notice. The method is Livesu, Pitzalis and Cherchi, *Optimal Dual Schemes for Adaptive Grid Based Hexmeshing* (ACM Transactions on Graphics 41(2), 2022), with the pairing of Pitzalis, Livesu, Cherchi, Gobbetti and Scateni, *Generalized Adaptive Refinement for Grid-based Hexahedral Meshing* (ACM Transactions on Graphics 40(6), 2021). MIT like meshio++, it adds no component to the table above.

## OpenCASCADE and the LGPL

OpenCASCADE's licence is the GNU Lesser General Public License 2.1 (`LICENSE_LGPL_21.txt`) with the additional exception in `OCCT_LGPL_EXCEPTION.txt`, which permits using its headers' inline code and templates without the resulting object code becoming a "work based on the library". Both texts ship beside this notice in the add-on wheel (its `.dist-info/licenses`), every CLI archive and the Blender extension, which carries the wheel.

The CLI binaries link OpenCASCADE statically, as the CAD kernel of `fit_cad` and of STEP and IGES reading. The PyPI base wheel contains none of it; the `meshioplusplus-occt` add-on wheel ships it as shared libraries beside its extension, so a recipient can replace them in place, and the relink recipe below (`build/build-occt.sh PREFIX --shared`) rebuilds them. To let a recipient exercise the LGPL's right to relink against a modified OpenCASCADE, every binary is reproducible from source:

1. The OpenCASCADE source is the upstream tag `V7_6_3`, commit `b079fb9877ef64d4a8158a60fa157f59b096debb`, unmodified (no patches are applied).
2. `build/build-occt.sh PREFIX` fetches that commit, verifies it, and builds the static libraries (`build/occt-recipe.sh` holds the pin and the configuration). Configuring meshio++ with `OpenCASCADE_ROOT=PREFIX` (or `-DOpenCASCADE_DIR=PREFIX/lib/cmake/opencascade`) links them: `pip install .` for the wheel, `build/configure.sh --cli --build` for the executable. The workflows that build the published binaries, `.github/workflows/wheels.yml` and `.github/workflows/cli.yml`, run exactly these steps. All of it is in the meshio++ repository at the tag of the binary's version.
3. Replacing the OpenCASCADE checkout with a modified one (or pointing `OpenCASCADE_ROOT` at any compatible OpenCASCADE 7.6 or later, static or shared) and rebuilding produces a binary linked against it.

## Netgen

[`tetrahedralize`](doc/tetrahedralize.md)'s backend is [Netgen](https://github.com/NGSolve/netgen)'s nglib (J. Schöberl; LGPL-2.1-only). It is never vendored, never in the base wheel or the command-line executables, and shipped as shared libraries only in the `meshioplusplus-netgen` wheel and the `meshioplusplus-cli-plugins` archives (the full WebAssembly artifact links it statically; see [`src/wasm/THIRD_PARTY_NOTICES.md`](src/wasm/THIRD_PARTY_NOTICES.md)): a build from source links it only when configured with `-DMESHIOPLUSPLUS_WITH_NETGEN=ON` (`build/configure.sh --with-netgen`), and then only dynamically, against the shared `libnglib` and `libngcore` of a Netgen install (`NETGEN_ROOT`, or the distribution's `libnglib-dev`), so a recipient can replace them without rebuilding meshio++. A binary built that way carries Netgen's licence beside meshio++'s MIT; without the option no Netgen code is built or linked, and `tetrahedralize` uses its native octree backend instead (asked for Netgen by name, it throws `Unsupported` naming the flag).

## MMG

The MMG operations ([`adapt`, `discretize_levelset`, `mesh_domain` and `move`](doc/mmg.md)) run [MMG](https://www.mmgtools.org/) (Bordeaux INP, Inria, Sorbonne Université and the MMG contributors; LGPL-3.0-or-later). It is never vendored, never in the base wheel or the command-line executables, and shipped as shared libraries, without ELAS, only in the `meshioplusplus-mmg` wheel and the `meshioplusplus-cli-plugins` archives (the full WebAssembly artifact links it statically, without ELAS; see [`src/wasm/THIRD_PARTY_NOTICES.md`](src/wasm/THIRD_PARTY_NOTICES.md)): a build from source links it only when configured with `-DMESHIOPLUSPLUS_WITH_MMG=ON` (`build/configure.sh --with-mmg`), and then only dynamically, against the shared `libmmg` of an install (`build/build-mmg.sh` builds MMG 5.8.0), so a recipient can replace it without rebuilding meshio++. A binary built that way carries MMG's licence beside meshio++'s MIT, and whoever distributes it owes the LGPL-3.0's obligations for MMG: its licence text, its source or an offer of it, and the freedom to swap in a modified `libmmg`. Without the option no MMG code is built and its operations throw `Unsupported` naming the flag.

`move` needs an MMG built with [ELAS](https://github.com/ISCDtoolbox/LinearElasticity), the ISCD linear-elasticity library, and its [Commons](https://github.com/ISCDtoolbox/Commons) (`build/build-mmg.sh --with-elas`). **Both are GPL-3.0**, not LGPL: an MMG linked to them, and a meshio++ linked to that MMG, form a GPL-3.0 work when distributed. A build without ELAS keeps MMG's LGPL terms and refuses `move` by name.

## Licence texts

OpenCASCADE's are named above. zlib's is in the header of its source distribution at the version above (the pin is in `CMakeLists.txt`, `MESHIOPLUSPLUS_ZLIB_STATIC`); the vendored gidpost's is `src/cpp/third_party/gidpost/LICENSE` in the meshio++ repository. pugixml's MIT notice is in the header of `src/cpp/third_party/pugixml/pugixml.hpp`, nlohmann/json's is in its own header.
