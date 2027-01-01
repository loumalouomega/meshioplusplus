//  ██████   ██████ ██████████  █████████  █████   █████ █████    ███████
// ░░██████ ██████ ░░███░░░░░█ ███░░░░░███░░███   ░░███ ░░███   ███░░░░░███      ███         ███
//  ░███░█████░███  ░███  █ ░ ░███    ░░░  ░███    ░███  ░███  ███     ░░███    ░███        ░███
//  ░███░░███ ░███  ░██████   ░░█████████  ░███████████  ░███ ░███      ░███ ███████████ ███████████
//  ░███ ░░░  ░███  ░███░░█    ░░░░░░░░███ ░███░░░░░███  ░███ ░███      ░███░░░░░███░░░ ░░░░░███░░░
//  ░███      ░███  ░███ ░   █ ███    ░███ ░███    ░███  ░███ ░░███     ███     ░███        ░███
//  █████     █████ ██████████░░█████████  █████   █████ █████ ░░░███████░      ░░░         ░░░
// ░░░░░     ░░░░░ ░░░░░░░░░░  ░░░░░░░░░  ░░░░░   ░░░░░ ░░░░░    ░░░░░░░
//
//
//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE
//
//  Main authors:    Vicente Mataix Ferrandiz
//
//
/**
 * @file test_abi_layout.cpp
 * @brief The layout half of the ABI gate: a committed snapshot of the size and
 * alignment of every type that crosses the installed-library boundary.
 *
 * `doc/abi.md` splits ABI-relevant changes into three tiers. This file makes
 * **Tier A** (layout) fail mechanically and objectively: add, remove, reorder or
 * retype a data member of any type below and this test stops compiling, naming
 * the type. The reviewer then either reverts it or bumps
 * `MESHIOPLUSPLUS_ABI_VERSION` in `abi_version.hpp` and updates the number here.
 *
 * It is deliberately only half the gate. **Tier B** -- editing the body of an
 * existing inline function or template -- changes no size at all and is
 * invisible here; `tools/check-abi-version.sh` is what catches that, by diffing
 * the installed headers against the previous release tag. Neither tool alone is
 * sufficient, which is why both exist.
 *
 * ### Why the numbers are pinned on one configuration only
 *
 * `sizeof(std::string)` is 32 with libstdc++ and 24 with libc++; `std::vector`
 * and `std::unordered_map` differ likewise, and MSVC differs from both. Hard
 * numbers are therefore only meaningful against a named reference
 * configuration -- Linux x86_64 + libstdc++ + LP64, which is what CI's
 * `cpp-tests` matrix runs on every backend. Everywhere else the test reports the
 * layout and skips rather than failing for a reason that has nothing to do with
 * meshio++. That is not a loophole: the gate runs on every PR in CI, and a
 * developer on macOS seeing a skip has lost nothing, whereas a hard failure
 * there would train people to ignore this file.
 *
 * A snapshot mismatch is NOT automatically a bug -- it is a question. "Did you
 * mean to change the ABI?" The answer is often yes.
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <string>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "meshioplusplus/abi_version.hpp"
#include "meshioplusplus/plugin_api.h"
#include "meshioplusplus/formats/exodus.hpp"

#ifdef MESHIOPLUSPLUS_HAS_NETCDF
static_assert(sizeof(meshioplusplus::ExodusTimeSeriesWriter) == sizeof(void*));
static_assert(alignof(meshioplusplus::ExodusTimeSeriesWriter) == alignof(void*));
#endif
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/mcp.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/properties.hpp"
#include "meshioplusplus/nurbs.hpp"
#include "meshioplusplus/brep.hpp"
#include "meshioplusplus/formats/block_writer.hpp"
#include "meshioplusplus/formats/cad_json.hpp"
#include "meshioplusplus/read_options.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/write_options.hpp"
#include "meshioplusplus/detail/keyword_card.hpp"
#include "meshioplusplus/formats/femap.hpp"
#include "meshioplusplus/formats/frd.hpp"
#include "meshioplusplus/formats/pyfr.hpp"
#include "meshioplusplus/formats/pmsh.hpp"
#include "meshioplusplus/formats/zarr.hpp"
#include "meshioplusplus/formats/xplt.hpp"
#ifdef MESHIOPLUSPLUS_HAS_ADIOS2
#include "meshioplusplus/formats/vtx.hpp"
#endif
#include "meshioplusplus/formats/gmsh.hpp"
#include "meshioplusplus/formats/abaqus_fil.hpp"
#include "meshioplusplus/formats/lsdyna_binout.hpp"
#include "meshioplusplus/formats/mdpa.hpp"
#include "meshioplusplus/formats/openfoam.hpp"
#include "meshioplusplus/formats/nastran_op2.hpp"
#include "meshioplusplus/formats/patran.hpp"
#include "meshioplusplus/formats/pcd.hpp"
#include "meshioplusplus/formats/pvd.hpp"
#include "meshioplusplus/formats/pvtu.hpp"
#include "meshioplusplus/formats/step.hpp"
#include "meshioplusplus/formats/radioss_th.hpp"
#include "meshioplusplus/formats/xyz.hpp"
#include "meshioplusplus/formats/svg.hpp"
#include "meshioplusplus/formats/tikz.hpp"
#include "meshioplusplus/formats/time_series_common.hpp"
#include "meshioplusplus/operations/check_conformity.hpp"
#include "meshioplusplus/operations/check_tetrahedra.hpp"
#include "meshioplusplus/operations/extrude.hpp"
#include "meshioplusplus/operations/mirror.hpp"
#include "meshioplusplus/operations/clean_quads.hpp"
#include "meshioplusplus/operations/pillow_hex.hpp"
#include "meshioplusplus/operations/sweep_hex.hpp"
#include "meshioplusplus/operations/sweep_path.hpp"
#include "meshioplusplus/operations/untangle_curved.hpp"
#include "meshioplusplus/operations/find_intersections.hpp"
#include "meshioplusplus/operations/thickness.hpp"
#include "meshioplusplus/operations/deviation.hpp"
#include "meshioplusplus/operations/pipeline.hpp"
#include "meshioplusplus/operations/refine.hpp"
#include "meshioplusplus/mesh_view.hpp"
#include "meshioplusplus/result.hpp"
#include "meshioplusplus/operations/mmg.hpp"
#include "meshioplusplus/operations/remesh.hpp"
#include "meshioplusplus/operations/remesh_volume.hpp"
#include "meshioplusplus/operations/optimize_volume.hpp"
#include "meshioplusplus/operations/adapt_volume.hpp"
#include "meshioplusplus/formats/gltf.hpp"
#include "meshioplusplus/operations/curvature.hpp"
#include "meshioplusplus/operations/multiscale_graph.hpp"
#include "meshioplusplus/operations/neighbors.hpp"
#include "meshioplusplus/operations/normals.hpp"
#include "meshioplusplus/operations/repair.hpp"
#include "meshioplusplus/operations/shrinkwrap.hpp"
#include "meshioplusplus/operations/sobolev_deform.hpp"
#include "meshioplusplus/operations/smooth.hpp"
#include "meshioplusplus/operations/voxelize.hpp"
#include "meshioplusplus/operations/octree.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "meshioplusplus/operations/octree_mesh.hpp"
#include "meshioplusplus/detail/face_mesh.hpp"
#include "meshioplusplus/detail/facet_index.hpp"
#include "meshioplusplus/detail/grid_lattice.hpp"
#include "meshioplusplus/detail/bucket_table.hpp"
#include "meshioplusplus/detail/surface_distance.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "meshioplusplus/operations/agglomerate.hpp"
#include "meshioplusplus/operations/feature_edges.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/providers.hpp"
#include "meshioplusplus/operations/fit_primitives.hpp"
#include "meshioplusplus/operations/iga.hpp"
#include "meshioplusplus/operations/segment.hpp"
#include "meshioplusplus/operations/tessellate.hpp"
#include "meshioplusplus/operations/hausdorff.hpp"
#include "meshioplusplus/operations/periodic.hpp"
#include "meshioplusplus/operations/render.hpp"
#include "meshioplusplus/operations/region_ops.hpp"
#include "meshioplusplus/operations/interfaces.hpp"
#include "meshioplusplus/operations/select.hpp"
#include "meshioplusplus/operations/adjacency.hpp"
#include "meshioplusplus/operations/coordinates.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/operations/mesh_boolean.hpp"
#include "meshioplusplus/operations/partition.hpp"
#include "meshioplusplus/operations/subdivide_surface.hpp"
#include "meshioplusplus/operations/surface_query.hpp"
#include "meshioplusplus/operations/units.hpp"
#include "meshioplusplus/providers.hpp"
#include "meshioplusplus/operations/eigenmodes.hpp"
#include "meshioplusplus/operations/geodesic.hpp"
#include "meshioplusplus/operations/intrinsic_delaunay.hpp"
#include "meshioplusplus/operations/recognize_holes.hpp"
#include "meshioplusplus/operations/clean.hpp"
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/mesh_operator.hpp"
#include "meshioplusplus/operations/streamlines.hpp"
#include "meshioplusplus/operations/parameterize.hpp"
#include "meshioplusplus/operations/hull.hpp"
#include "meshioplusplus/operations/metric.hpp"
#include "meshioplusplus/operations/morph.hpp"
#include "meshioplusplus/operations/untangle.hpp"
#include "meshioplusplus/operations/cast_rays.hpp"
#include "meshioplusplus/operations/filter_points.hpp"
#include "meshioplusplus/operations/subsample_points.hpp"
#include "meshioplusplus/progress.hpp"
#include "meshioplusplus/operations/locate_points.hpp"
#include "meshioplusplus/operations/mass_properties.hpp"
#include "meshioplusplus/operations/point_normals.hpp"
#include "meshioplusplus/operations/reconstruct_surface.hpp"
#include "meshioplusplus/operations/remesh_quads.hpp"
#include "meshioplusplus/operations/auto_align.hpp"
#include "meshioplusplus/operations/fit_curves.hpp"
#include "meshioplusplus/operations/silhouette.hpp"
#include "meshioplusplus/operations/slice.hpp"
#include "meshioplusplus/operations/registration.hpp"
#include "meshioplusplus/operations/tet_poly.hpp"
#include "meshioplusplus/operations/adapt_surface.hpp"
#include "meshioplusplus/operations/tetrahedralize.hpp"
#include "meshioplusplus/operations/cut.hpp"
#include "meshioplusplus/operations/fvm_quality.hpp"
#include "meshioplusplus/operations/denoise_surface.hpp"
#include "meshioplusplus/operations/skeleton.hpp"
#include "meshioplusplus/operations/shortest_path.hpp"
#include "meshioplusplus/operations/deform.hpp"
#include "meshioplusplus/operations/deform_arap.hpp"
#include "meshioplusplus/operations/deform_cage.hpp"
#include "meshioplusplus/operations/evaluate_cells.hpp"
#include "meshioplusplus/operations/critical_points.hpp"
#include "meshioplusplus/operations/dec_operators.hpp"
#include "meshioplusplus/operations/error_metric.hpp"
#include "meshioplusplus/operations/modal_decomposition.hpp"
#include "meshioplusplus/operations/merge.hpp"
#include "meshioplusplus/operations/mortar_interface.hpp"
#include "meshioplusplus/operations/vector_field_topology.hpp"
#include "meshioplusplus/operations/vortex_criteria.hpp"
#include "meshioplusplus/operations/transfer_operator.hpp"
#include "meshioplusplus/operations/spectral_descriptors.hpp"
#include "meshioplusplus/operations/merge_partitions.hpp"
#include "meshioplusplus/operations/fill_holes.hpp"
#include "meshioplusplus/operations/fix_cell_orientation.hpp"
#include "meshioplusplus/operations/remove_degenerate_faces.hpp"
#include "meshioplusplus/operations/repair_ladder.hpp"
#include "meshioplusplus/operations/resolve_self_intersections.hpp"
#include "meshioplusplus/operations/split_non_manifold.hpp"
#include "meshioplusplus/operations/stitch.hpp"
#include "meshioplusplus/operations/tile.hpp"
#include "meshioplusplus/operations/wrap.hpp"
#include "meshioplusplus/operations/repair_step.hpp"

namespace {

// The reference configuration the pinned numbers below describe. Anything else
// (libc++, MSVC, 32-bit, non-x86_64) gets the reporting path instead.
#if defined(__linux__) && defined(__x86_64__) && defined(__GLIBCXX__) && !defined(_MSC_VER)
#define MIO_ABI_LAYOUT_PINNED 1
#else
#define MIO_ABI_LAYOUT_PINNED 0
#endif

#if MIO_ABI_LAYOUT_PINNED

// One macro so a failure names the type and both numbers rather than pointing at
// an anonymous static_assert. sizeof AND alignof: a member reordering that
// happens to preserve size can still change alignment, and a change to an
// enum's underlying type changes alignment while size may survive.
#define MIO_ABI_LAYOUT(Type, Size, Align)                                             \
    static_assert(sizeof(Type) == (Size),                                             \
                  "meshio++ ABI: sizeof(" #Type                                       \
                  ") changed. This is a Tier A layout "                               \
                  "break (doc/abi.md). Bump MESHIOPLUSPLUS_ABI_VERSION in "           \
                  "abi_version.hpp and update this snapshot, or revert the member."); \
    static_assert(alignof(Type) == (Align),                                           \
                  "meshio++ ABI: alignof(" #Type                                      \
                  ") changed. This is a Tier A layout "                               \
                  "break (doc/abi.md). Bump MESHIOPLUSPLUS_ABI_VERSION in "           \
                  "abi_version.hpp and update this snapshot, or revert the member.")

// --- Backend-independent boundary types -------------------------------------
// Every one of these is passed by value or reference through an exported
// function, so a consumer and the library must agree on all of them regardless
// of which backend either was built with.

MIO_ABI_LAYOUT(meshioplusplus::NDArray, 72, 8);
MIO_ABI_LAYOUT(meshioplusplus::Region, 120, 8);
// Errors as values and mesh views (roadmap 11.1-11.3): new types, pinned from
// the start. Error: the uint8 code padded to 8, two std::strings, an int64.
MIO_ABI_LAYOUT(meshioplusplus::Error, 80, 8);
MIO_ABI_LAYOUT(meshioplusplus::Strided2D<double>, 32, 8);
MIO_ABI_LAYOUT(meshioplusplus::ArrayView, 8, 8);
MIO_ABI_LAYOUT(meshioplusplus::CellBlockView, 8, 8);
MIO_ABI_LAYOUT(meshioplusplus::MeshView, 8, 8);
MIO_ABI_LAYOUT(meshioplusplus::ReadOptions, 72, 8);
// ReadOptions::mGhosts (v15.0.0, ABI 15) was appended into the tail padding
// after `mPieceSet`: `sizeof` did NOT move, so the pin above -- and the four
// aggregates that embed `ReadOptions` by value -- are unchanged. It is still a
// Tier A change (a consumer compiled against v14 headers leaves those bytes
// indeterminate and a v15 library would read them as the policy), and this
// snapshot cannot see it: the ABI number is the only record. The offset pin
// below at least makes the placement deliberate, so moving the member is a
// compile error rather than a silent second break.
static_assert(offsetof(meshioplusplus::ReadOptions, mPieceSet) == 64,
              "meshio++ ABI: ReadOptions::mPieceSet moved");
static_assert(offsetof(meshioplusplus::ReadOptions, mGhosts) == 65,
              "meshio++ ABI: ReadOptions::mGhosts moved (ABI 15 placed it at offset 65)");
// 48 -> 56 in v24.0.0 (ABI 52): `mShareFaces` appended after `mFloatFormat`.
MIO_ABI_LAYOUT(meshioplusplus::WriteOptions, 56, 8);
// `CellType::Triangle7` (v16.0.0, ABI 16) was appended to the X-macro, which
// sits before `Custom`: `Custom` moved from 76 to 77 and the inline name/count/
// dimension tables grew, so a consumer compiled against v15 headers and a v16
// library disagree on what 76 means. The two pins make the next append a
// deliberate, recorded change instead of a silent one.
static_assert(static_cast<int>(meshioplusplus::CellType::Triangle7) == 76,
              "meshio++ ABI: CellType::Triangle7 moved (ABI 16 appended it at 76)");
// ABI 26 appended the seven VTK Bézier types after it (77-83): `Custom`
// moved again, from 77 to 84.
static_assert(static_cast<int>(meshioplusplus::CellType::VtkBezierCurve) == 77,
              "meshio++ ABI: CellType::VtkBezierCurve moved (ABI 26 appended it at 77)");
static_assert(static_cast<int>(meshioplusplus::CellType::VtkBezierPyramid) == 83,
              "meshio++ ABI: CellType::VtkBezierPyramid moved (ABI 26 appended it at 83)");
static_assert(static_cast<int>(meshioplusplus::CellType::Custom) == 84,
              "meshio++ ABI: CellType::Custom moved (ABI 26 placed it at 84)");
MIO_ABI_LAYOUT(meshioplusplus::PropertyValue, 144, 8);
MIO_ABI_LAYOUT(meshioplusplus::PropertySet, 32, 8);
MIO_ABI_LAYOUT(meshioplusplus::MeshMetadata, 288, 8);

// ProvenanceNote/ProvenanceRecord (v10.16.0, detail/provenance.hpp) -- pinned
// from the release that introduces them, the RefineOptions/RemeshOptions
// "pin in advance" lesson: both are new structs a caller can construct and
// pass across the ABI (ProvenanceScope's constructor takes a ProvenanceRecord
// by value), so a later member addition here is exactly the kind of Tier A
// change this file exists to catch mechanically.
MIO_ABI_LAYOUT(meshioplusplus::detail::ProvenanceNote, 64, 8);
MIO_ABI_LAYOUT(meshioplusplus::detail::ProvenanceRecord, 272, 8);

// The format side-channel structs. NONE of these was pinned before v9.20.0,
// which is exactly what made growing one *look* free: `MedInfo` gained four
// members in v9.9.0 and `OpenFoamInfo` gains one here, and in both cases the
// layout snapshot -- the Tier A guard -- had nothing to say. They travel by
// reference through exported `read_*`/`write_*` functions, so they are as much
// a boundary type as `ReadOptions` is.
//
// Only the three unconditional ones are here: `MedInfo` and `ExodusInfo` exist
// only in an HDF5 / netCDF build, so pinning them would make this snapshot say
// different things in different configurations -- which is the one property a
// layout snapshot must not have.
//
// `OpenFoamInfo` gained `mRegion` (a `std::string`) in v11.4.0 (roadmap §1
// tier B2, multi-region case selection), 96 -> 128 bytes -- a real Tier A
// layout break, unlike v10.35.0's ABI 12, so this bumped
// `MESHIOPLUSPLUS_ABI_VERSION` 12 -> 13 (see abi_version.hpp).
MIO_ABI_LAYOUT(meshioplusplus::OpenFoamInfo, 128, 8);
// ABI 22: periodic links join the bounding-entity vector.
MIO_ABI_LAYOUT(meshioplusplus::GmshInfo, 48, 8);
MIO_ABI_LAYOUT(meshioplusplus::GmshPeriodicLink, 112, 8);
// ABI 26: the NURBS side channel (`nurbs.hpp`), new structs pinned from the start.
// ABI 48: `NurbsInfo` gained optional `mPatchTopology` (`NurbsPatchTopology`).
MIO_ABI_LAYOUT(meshioplusplus::NurbsPatch, 216, 8);
MIO_ABI_LAYOUT(meshioplusplus::NurbsTopology, 376, 8);
MIO_ABI_LAYOUT(meshioplusplus::NurbsPatchTopology, 144, 8);
MIO_ABI_LAYOUT(meshioplusplus::NurbsInfo, 792, 8);
// The B-rep side channel (Kratos CAD JSON, STEP/IGES through OpenCASCADE),
// pinned from the release that introduces it, with the read options passed by
// const-ref through `read_cad_json()`, `read_step()` and `read_iges()`.
MIO_ABI_LAYOUT(meshioplusplus::BrepCurve, 312, 8);
MIO_ABI_LAYOUT(meshioplusplus::BrepTrim, 360, 8);
MIO_ABI_LAYOUT(meshioplusplus::BrepLoop, 88, 8);
MIO_ABI_LAYOUT(meshioplusplus::BrepRef, 112, 8);
MIO_ABI_LAYOUT(meshioplusplus::BrepFace, 240, 8);
MIO_ABI_LAYOUT(meshioplusplus::BrepEdge, 416, 8);
MIO_ABI_LAYOUT(meshioplusplus::BrepVertex, 96, 8);
MIO_ABI_LAYOUT(meshioplusplus::Brep, 144, 8);
MIO_ABI_LAYOUT(meshioplusplus::BrepInfo, 152, 8);
// ABI 42 (roadmap 8.3): the face counts `FitCadResult` and the native STEP
// writer share, nine `int64_t`s, embedded where the nine members were.
MIO_ABI_LAYOUT(meshioplusplus::BrepFaceCounts, 72, 8);
// ABI 42 (roadmap 8.3): `write_svg` and `write_tikz` take one options struct
// each, their camera and colouring the shared `DrawingView`/`DrawingColoring`.
MIO_ABI_LAYOUT(meshioplusplus::DrawingView, 24, 8);
MIO_ABI_LAYOUT(meshioplusplus::DrawingColoring, 144, 8);
MIO_ABI_LAYOUT(meshioplusplus::SvgWriteOptions, 320, 8);
MIO_ABI_LAYOUT(meshioplusplus::TikzWriteOptions, 328, 8);
// ABI 42 (roadmap 8.3): the raw array of the XDMF and VTKHDF series writers.
MIO_ABI_LAYOUT(meshioplusplus::SeriesNamedArray, 64, 8);
// ABI 38 (roadmap 7.7.1): `mHeal` and `mSewTolerance` appended, 16 -> 32 bytes.
MIO_ABI_LAYOUT(meshioplusplus::CadReadOptions, 40, 8);
// v18.0.0 (roadmap 4.7): the CAD kernel a provider registers. Two `std::string`s
// and three `std::function`s, 32 bytes each with libstdc++. The add-on wheels
// pin the base wheel's exact version, so this only has to hold within a release.
// ABI 46 (doc/fit_cad_freeform_plan.md): a fourth `std::function`, `mCheckStep`,
// 160 -> 192, and the `CadStepCheck` it returns (three bools, a double and two
// `int64_t`s). ABI 49: a fifth `std::function`, `mReadCsg` (OpenSCAD `.csg`
// B-rep import), 192 -> 224.
MIO_ABI_LAYOUT(meshioplusplus::CadKernelProvider, 224, 8);
MIO_ABI_LAYOUT(meshioplusplus::CadStepCheck, 32, 8);
// The tetrahedral mesher (two `std::string`s and one `std::function`) and its
// request and result (two vectors and scalars), and the remesher (two strings, a
// bool and an int sharing 8 bytes, four `std::function`s).
MIO_ABI_LAYOUT(meshioplusplus::TetMeshRegionRequest, 72, 8);
MIO_ABI_LAYOUT(meshioplusplus::TetMeshRegionResult, 56, 8);
// ABI 47: `mKeepsBoundary` (`bool`) appended, 96 -> 104, offset 96 pinned.
MIO_ABI_LAYOUT(meshioplusplus::TetMesherProvider, 104, 8);
// TetMesherProvider holds a std::function (non-standard-layout); offsetof is
// conditionally supported there and GCC/Clang/MSVC all honour it.
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Winvalid-offsetof"
#endif
static_assert(
    offsetof(meshioplusplus::TetMesherProvider, mKeepsBoundary) == 96,
    "meshio++ ABI: TetMesherProvider::mKeepsBoundary moved (ABI 47 placed it at offset 96)");
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif
// ABI 38 (roadmap 7.7.3): the quad remesher (two strings and a function), its
// request (two vectors, the target, four flags and the seed) and result (three
// vectors).
MIO_ABI_LAYOUT(meshioplusplus::QuadRemesherProvider, 96, 8);
MIO_ABI_LAYOUT(meshioplusplus::QuadRemeshRequest, 64, 8);
MIO_ABI_LAYOUT(meshioplusplus::QuadRemeshResult, 72, 8);
MIO_ABI_LAYOUT(meshioplusplus::RemesherProvider, 200, 8);
MIO_ABI_LAYOUT(meshioplusplus::CadJsonReadOptions, 12, 4);
// `MdpaInfo` gained six members in v16.27.0 (roadmap §4, the blocks the
// `Mesh` cannot hold: text ModelPartData, top-level tables, geometries, Mesh
// blocks, sub-model-part data and raw blocks), 72 -> 216 bytes, bumping
// `MESHIOPLUSPLUS_ABI_VERSION` 19 -> 20. The four element types it holds are
// pinned from the same release.
MIO_ABI_LAYOUT(meshioplusplus::MdpaInfo, 216, 8);
MIO_ABI_LAYOUT(meshioplusplus::MdpaGeometryBlock, 160, 8);
MIO_ABI_LAYOUT(meshioplusplus::MdpaMeshBlock, 104, 8);
// ABI 21: geometry and constraint membership ids (two vectors).
MIO_ABI_LAYOUT(meshioplusplus::MdpaSubModelPart, 128, 8);
MIO_ABI_LAYOUT(meshioplusplus::MdpaRawBlock, 96, 8);
// `OpenFoamWriteOptions` (v15.5.0, roadmap §1.1) is a pure addition, pinned
// from the release that introduces it -- the `PvdSeriesWriter` precedent
// above. Three POD fields, no pointer/std::string member, so it is 4-aligned
// rather than the 8 most options structs here get.
MIO_ABI_LAYOUT(meshioplusplus::OpenFoamWriteOptions, 12, 4);
// ABI 44 (roadmap 2.3.5.1): `mCompress` fills the padding after `mBinary`, so
// the size holds -- a break all the same (the `ReadOptions::mGhosts` precedent).
static_assert(offsetof(meshioplusplus::OpenFoamWriteOptions, mCompress) == 1,
              "OpenFoamWriteOptions::mCompress moved");
// `OpenFoamRegionGroup` (a `regionProperties` line) is a pure addition, pinned from the release
// that introduces it: a `std::string` family and a `std::vector<std::string>` of regions.
MIO_ABI_LAYOUT(meshioplusplus::OpenFoamRegionGroup, 56, 8);
// `PatranResultFile` (v16.12.0) is a pure addition, pinned from the release
// that introduces it: two `std::string`s (the data name and the file), passed
// in a vector to the new `read_patran` overload.
MIO_ABI_LAYOUT(meshioplusplus::PatranResultFile, 64, 8);

// `PvdSeriesWriter` (v15.0.0) is a pimpl handle, one pointer, pinned from the
// release that introduces it -- the `OpenFoamInfo` lesson above.
MIO_ABI_LAYOUT(meshioplusplus::PvdSeriesWriter, 8, 8);
// `FemapSeriesWriter` (v16.17.0) is a pimpl handle too, pinned from the release
// that introduces it.
MIO_ABI_LAYOUT(meshioplusplus::FemapSeriesWriter, 8, 8);
// `FrdSeriesWriter` (v16.39.0, unreleased) is the same pimpl handle: one `unique_ptr`.
MIO_ABI_LAYOUT(meshioplusplus::FrdSeriesWriter, 8, 8);
// `RadiossThSeriesWriter` is the same shape, pinned from the release that
// introduces it.
MIO_ABI_LAYOUT(meshioplusplus::RadiossThSeriesWriter, 8, 8);
// `NastranOp2SeriesWriter` is the same shape, pinned from the release that
// introduces it.
MIO_ABI_LAYOUT(meshioplusplus::NastranOp2SeriesWriter, 8, 8);
// `LsdynaBinoutSeriesWriter` is the same shape, pinned from the release that
// introduces it.
MIO_ABI_LAYOUT(meshioplusplus::LsdynaBinoutSeriesWriter, 8, 8);
// The binout writers' options: a `std::size_t`, an `int` and a `bool`.
MIO_ABI_LAYOUT(meshioplusplus::LsdynaBinoutWriteOptions, 16, 8);
// `AbaqusFilSeriesWriter` is the same shape, pinned from the release that
// introduces it.
MIO_ABI_LAYOUT(meshioplusplus::AbaqusFilSeriesWriter, 8, 8);
// The `.fil` writers' options: two `bool`s and an `int`.
MIO_ABI_LAYOUT(meshioplusplus::AbaqusFilWriteOptions, 8, 4);

// The pipeline and sequence aggregates. `run_pipeline(const Pipeline&)` and
// `run_sequence_pipeline(const SequencePipeline&)` are exported, and both
// aggregates embed their Input/Output structs BY VALUE -- so adding a member to
// `PipelineInput` silently shifts `Pipeline::mSteps` and `mOutput` under a
// consumer compiled against older headers, which is exactly the Tier A break
// this snapshot exists to make impossible to do by accident. These four went
// unpinned from v9.11.0 (when `operations/pipeline.hpp` shipped) until v9.12.0,
// which is what made growing them *look* free; that gap is what motivated
// adding a whole new header for the sequence types instead.
MIO_ABI_LAYOUT(meshioplusplus::PipelineStep, 80, 8);
MIO_ABI_LAYOUT(meshioplusplus::PipelineInput, 136, 8);
MIO_ABI_LAYOUT(meshioplusplus::PipelineOutput, 120, 8);
MIO_ABI_LAYOUT(meshioplusplus::Pipeline, 288, 8);
MIO_ABI_LAYOUT(meshioplusplus::SequenceEntry, 56, 8);
MIO_ABI_LAYOUT(meshioplusplus::SequenceInput, 192, 8);
MIO_ABI_LAYOUT(meshioplusplus::SequenceOutput, 120, 8);
// ABI 19 (v16.25.0): `mResample`, an optional SequenceResample, appended.
MIO_ABI_LAYOUT(meshioplusplus::SequencePipeline, 432, 8);
// ABI 46: `mPrefetch` took the padding after `mParallel` (offset 341), so the
// size and `mWorkers` (344) did not move.
static_assert(offsetof(meshioplusplus::SequencePipeline, mParallel) == 348,
              "meshio++ ABI: SequencePipeline::mParallel moved");
static_assert(offsetof(meshioplusplus::SequencePipeline, mPrefetch) == 349,
              "meshio++ ABI: SequencePipeline::mPrefetch moved (ABI 46 placed it at offset 341, "
              "ABI 52 at 349)");
static_assert(offsetof(meshioplusplus::SequencePipeline, mWorkers) == 352,
              "meshio++ ABI: SequencePipeline::mWorkers moved");
MIO_ABI_LAYOUT(meshioplusplus::SequenceResample, 64, 8);

// The distance/voxelization aggregates, pinned from the release that introduced
// them (v9.24.0) rather than after the fact -- the pipeline lesson above, applied
// in advance. Both `SdfOptions` and `VoxelOptions` embed `SurfaceDistanceOptions`
// BY VALUE, so growing that one member struct would shift everything after it in
// two outer structs at once. `operations/sdf.hpp` ships the octree fields
// populated-but-reserved for exactly this reason: adding them later would have
// been the same silent Tier A break.
//
// The matching *Result* structs are deliberately NOT pinned: each embeds a
// `Mesh`, whose size is per-backend, so a single number could not describe them
// and three would only restate the `Mesh` lines below.
MIO_ABI_LAYOUT(meshioplusplus::SurfaceQuality, 40, 8);
MIO_ABI_LAYOUT(meshioplusplus::SurfaceDistanceOptions, 80, 8);
MIO_ABI_LAYOUT(meshioplusplus::SdfOptions, 248, 8);
// ABI 36: `mPlane`, the 2-D variant's plane (roadmap 3.1.4.1), appended.
MIO_ABI_LAYOUT(meshioplusplus::VoxelOptions, 224, 8);
static_assert(offsetof(meshioplusplus::VoxelOptions, mPlane) == 216, "VoxelOptions::mPlane moved");
// ABI 36: check_conformity's options (roadmap 3.2.1), pinned from the release
// that introduces them.
MIO_ABI_LAYOUT(meshioplusplus::ConformityOptions, 16, 8);
MIO_ABI_LAYOUT(meshioplusplus::TetrahedraCheckOptions, 8, 8);
MIO_ABI_LAYOUT(meshioplusplus::TetrahedraCheckResult, 80, 8);
// ABI 36: the sweeps' and mirror's options (roadmap 3.1.2, 3.1.3, 3.2.5),
// pinned from the release that introduces them. ExtrudeOptions holds a
// std::vector, whose size is the standard library's, so only the members
// before it are pinned.
static_assert(offsetof(meshioplusplus::ExtrudeOptions, mRatio) == 32,
              "ExtrudeOptions::mRatio moved");
static_assert(offsetof(meshioplusplus::ExtrudeOptions, mOffsets) == 40,
              "ExtrudeOptions::mOffsets moved");
MIO_ABI_LAYOUT(meshioplusplus::RevolveOptions, 88, 8);
MIO_ABI_LAYOUT(meshioplusplus::MirrorOptions, 72, 8);
// Roadmap 16's options, pure additions after v23.1.1 (doc/abi_reviews.md).
MIO_ABI_LAYOUT(meshioplusplus::SweepPathOptions, 104, 8);
MIO_ABI_LAYOUT(meshioplusplus::LoftOptions, 24, 8);
MIO_ABI_LAYOUT(meshioplusplus::SweepHexOptions, 112, 8);
MIO_ABI_LAYOUT(meshioplusplus::CleanQuadsOptions, 40, 8);
MIO_ABI_LAYOUT(meshioplusplus::PillowHexOptions, 56, 8);
MIO_ABI_LAYOUT(meshioplusplus::CheckCurvedJacobianOptions, 16, 8);
MIO_ABI_LAYOUT(meshioplusplus::UntangleCurvedOptions, 64, 8);
// ABI 36: find_intersections' and thickness' options (roadmap 3.1.2,
// 3.1.4), added after v17.23.0 as pure additions (doc/abi_reviews.md).
MIO_ABI_LAYOUT(meshioplusplus::FindIntersectionsOptions, 80, 8);
static_assert(offsetof(meshioplusplus::FindIntersectionsOptions, mMaxPairs) == 72,
              "FindIntersectionsOptions::mMaxPairs moved");
// Unreleased ABI 43 (roadmap 7.5): `mTwoSided` in the padding after
// `mAttach`, then the method and its options, 96 -> 120 bytes.
MIO_ABI_LAYOUT(meshioplusplus::ThicknessOptions, 120, 8);
static_assert(offsetof(meshioplusplus::ThicknessOptions, mRegion) == 24,
              "ThicknessOptions::mRegion moved");
static_assert(offsetof(meshioplusplus::ThicknessOptions, mTwoSided) == 89,
              "ThicknessOptions::mTwoSided moved");
static_assert(offsetof(meshioplusplus::ThicknessOptions, mMethod) == 92,
              "ThicknessOptions::mMethod moved");
static_assert(offsetof(meshioplusplus::ThicknessOptions, mMaxNormalDeviationDeg) == 112,
              "ThicknessOptions::mMaxNormalDeviationDeg moved");
// Unreleased ABI 42: deviation's options (roadmap 7.4), a new header.
MIO_ABI_LAYOUT(meshioplusplus::DeviationOptions, 80, 8);
static_assert(offsetof(meshioplusplus::DeviationOptions, mReferenceRegion) == 40,
              "DeviationOptions::mReferenceRegion moved");
// Unreleased ABI 43: `mRegister` (roadmap 7.4.1) in the padding after `mAttach`.
static_assert(offsetof(meshioplusplus::DeviationOptions, mRegister) == 73,
              "DeviationOptions::mRegister moved");
MIO_ABI_LAYOUT(meshioplusplus::OctreeOptions, 304, 8);
// ABI 36: `mHexGrading` (roadmap 3.1.4.3) in the padding after `mPillow`.
// ABI 45: `mPostAdapt` and `mAdapt` (an AdaptVolumeOptions) appended, 376 -> 576.
// ABI 51: `mHexRetries` and `mHexBalance` appended and AdaptVolumeOptions grown, 576 -> 608.
MIO_ABI_LAYOUT(meshioplusplus::OctreeMeshOptions, 608, 8);
static_assert(offsetof(meshioplusplus::OctreeMeshOptions, mHexGrading) == 308,
              "OctreeMeshOptions::mHexGrading moved");
static_assert(offsetof(meshioplusplus::OctreeMeshOptions, mPostAdapt) == 376,
              "OctreeMeshOptions::mPostAdapt moved");
static_assert(offsetof(meshioplusplus::OctreeMeshOptions, mAdapt) == 384,
              "OctreeMeshOptions::mAdapt moved");
// ABI 34 (v17.15.0): the quality options of roadmap 6.2 and the fields 6.3,
// 6.4 and 6.6 will use, appended in one layout (refused until their items
// land), and the face record's refinement report.
MIO_ABI_LAYOUT(meshioplusplus::MeshCadSurfaceOptions, 120, 8);
static_assert(offsetof(meshioplusplus::MeshCadSurfaceOptions, mMinAngleDeg) == 48,
              "MeshCadSurfaceOptions::mMinAngleDeg moved");
static_assert(offsetof(meshioplusplus::MeshCadSurfaceOptions, mSmoothMethod) == 64,
              "MeshCadSurfaceOptions::mSmoothMethod moved");
static_assert(offsetof(meshioplusplus::MeshCadSurfaceOptions, mGrading) == 72,
              "MeshCadSurfaceOptions::mGrading moved");
static_assert(offsetof(meshioplusplus::MeshCadSurfaceOptions, mMetric) == 96,
              "MeshCadSurfaceOptions::mMetric moved");
static_assert(offsetof(meshioplusplus::MeshCadSurfaceOptions, mReparamConditionNumber) == 104,
              "MeshCadSurfaceOptions::mReparamConditionNumber moved");
static_assert(offsetof(meshioplusplus::MeshCadSurfaceOptions, mOrder) == 112,
              "MeshCadSurfaceOptions::mOrder moved");
MIO_ABI_LAYOUT(meshioplusplus::MeshCadFaceRecord, 176, 8);
MIO_ABI_LAYOUT(meshioplusplus::MeshCadCorner, 88, 8);
// ABI 35: the metric source of roadmap 6.10.2 appended to the sources.
MIO_ABI_LAYOUT(meshioplusplus::MeshCadSizeSources, 144, 8);
static_assert(offsetof(meshioplusplus::MeshCadSizeSources, pMetricBackground) == 96,
              "MeshCadSizeSources::pMetricBackground moved");
MIO_ABI_LAYOUT(meshioplusplus::MeshCadSizeReport, 48, 8);
// v17.20.0 (ABI 34, pure additions): the extras beside the sources and their
// report (roadmap 6.4.4, 6.5.1, 6.5.2; 6.2.3 laid out).
// ABI 36: untangling (6.6.3) and quadrilaterals (6.8) appended to the
// extras, their counts to the report.
// ABI 39 (Tier B, roadmap 7.9.1): `mModelTolerances` and `mVirtualFaces`
// default to true, which changes the implicit constructor and not the layout,
// so nothing here can see it.
MIO_ABI_LAYOUT(meshioplusplus::MeshCadSurfaceExtras, 12, 4);
static_assert(offsetof(meshioplusplus::MeshCadSurfaceExtras, mUntangle) == 3,
              "MeshCadSurfaceExtras::mUntangle moved");
static_assert(offsetof(meshioplusplus::MeshCadSurfaceExtras, mQuads) == 4,
              "MeshCadSurfaceExtras::mQuads moved");
static_assert(offsetof(meshioplusplus::MeshCadSurfaceExtras, mQuadPairs) == 8,
              "MeshCadSurfaceExtras::mQuadPairs moved");
MIO_ABI_LAYOUT(meshioplusplus::MeshCadReparamFace, 64, 8);
MIO_ABI_LAYOUT(meshioplusplus::MeshCadMergedFace, 88, 8);
MIO_ABI_LAYOUT(meshioplusplus::MeshCadToleranceUse, 56, 8);
MIO_ABI_LAYOUT(meshioplusplus::MeshCadLoppedCorner, 112, 8);
MIO_ABI_LAYOUT(meshioplusplus::MeshCadSurfaceExtrasReport, 136, 8);
MIO_ABI_LAYOUT(meshioplusplus::TriangulatePolygon2dOptions, 24, 8);
MIO_ABI_LAYOUT(meshioplusplus::detail::LatticeSpec, 72, 8);

// RefineOptions is passed by const-ref through the exported `refine()`,
// exactly like SdfOptions/VoxelOptions above -- but unlike them it went
// unpinned from v9.0.0 (when this file was introduced) all the way through
// the v9.23.0/v9.24.0 rows that grew it, which is precisely the "unpinned
// aggregate looks free to grow" gap the pipeline/sequence comment above
// warns about. Closed here rather than after a third field is added to it.
MIO_ABI_LAYOUT(meshioplusplus::RefineOptions, 120, 8);

// RemeshOptions is passed by const-ref through the exported `remesh()`,
// the same RefineOptions shape -- pinned from the release that first grew
// it (v10.11.0's mGradation/mPreserveBoundary) rather than left unpinned
// the way RefineOptions was for over twenty releases. RemeshResult is
// deliberately NOT pinned, for the same reason as every other *Result
// struct noted above: it embeds a `Mesh`, whose size is per-backend.
MIO_ABI_LAYOUT(meshioplusplus::RemeshOptions, 64, 8);

// The MMG backend's options (roadmap 3.2, unreleased): passed by const-ref
// through the exported adapt(), discretize_levelset(), mesh_domain(), move()
// and metric_from_hessian(). MmgParameters is embedded by value in each
// operation's options; the *Result structs and MmgReport are not pinned (a
// `Mesh`, and a report returned by value only inside results).
MIO_ABI_LAYOUT(meshioplusplus::MmgLocalParameter, 56, 8);
MIO_ABI_LAYOUT(meshioplusplus::MmgParameters, 144, 8);
MIO_ABI_LAYOUT(meshioplusplus::AdaptOptions, 216, 8);
MIO_ABI_LAYOUT(meshioplusplus::MmgMaterial, 32, 8);
MIO_ABI_LAYOUT(meshioplusplus::DiscretizeLevelsetOptions, 216, 8);
MIO_ABI_LAYOUT(meshioplusplus::MeshDomainOptions, 208, 8);
MIO_ABI_LAYOUT(meshioplusplus::MoveOptions, 208, 8);
MIO_ABI_LAYOUT(meshioplusplus::MetricFromHessianOptions, 88, 8);

// RemeshVolumeOptions is passed by const-ref through the exported
// `remesh_volume()`, and embeds `SurfaceDistanceOptions` BY VALUE exactly as
// SdfOptions/VoxelOptions do above -- pinned from the release that
// introduces it (v10.13.0) rather than after the fact, the RefineOptions
// lesson applied in advance a second time. RemeshVolumeResult is
// deliberately NOT pinned, embedding a `Mesh` like every other *Result.
MIO_ABI_LAYOUT(meshioplusplus::RemeshVolumeOptions, 224, 8);

// OptimizeVolumeOptions is passed by const-ref through the exported
// `optimize_volume()` -- pinned from the release that introduces it, the
// RefineOptions/RemeshOptions "pin in advance" lesson. OptimizeVolumeResult is
// deliberately NOT pinned, embedding a `Mesh` like every other *Result.
// ABI 37 appends mObjective and mMaxRingSize (worst-cell moves): 40 -> 48.
// ABI 51 appends mInsertVertices, mReconnect and mImproveBelow: 48 -> 64.
MIO_ABI_LAYOUT(meshioplusplus::OptimizeVolumeOptions, 64, 8);
// ABI 45: adapt_volume (operations/adapt_volume.hpp, a new header). The result
// embeds a Mesh and is not pinned. ABI 51 appends mInsertVertices, mReconnect
// and mImproveBelow: 192 -> 208.
MIO_ABI_LAYOUT(meshioplusplus::AdaptVolumeOptions, 208, 8);
static_assert(offsetof(meshioplusplus::AdaptVolumeOptions, mFrozen) == 136,
              "meshio++ ABI: AdaptVolumeOptions layout changed (Tier A, doc/abi.md)");
static_assert(offsetof(meshioplusplus::AdaptVolumeOptions, mEnableCollapse) == 184,
              "meshio++ ABI: AdaptVolumeOptions layout changed (Tier A, doc/abi.md)");
static_assert(offsetof(meshioplusplus::AdaptVolumeOptions, mBoundarySizing) == 188,
              "meshio++ ABI: AdaptVolumeOptions layout changed (Tier A, doc/abi.md)");
static_assert(sizeof(meshioplusplus::AdaptVolumeQuality) == 4,
              "meshio++ ABI: AdaptVolumeQuality underlying width changed (Tier A, doc/abi.md)");
static_assert(
    sizeof(meshioplusplus::OptimizeVolumeObjective) == 4,
    "meshio++ ABI: OptimizeVolumeObjective underlying width changed (Tier A, doc/abi.md)");

// CurvatureOptions is passed by const-ref through the exported
// `compute_curvature()`, and is pinned from the release that introduces it --
// the RefineOptions/RemeshOptions "pin in advance" lesson (a struct that goes
// unpinned "looks free" to grow, then does). CurvatureResult is deliberately
// NOT pinned, embedding a `Mesh` like every other *Result.
MIO_ABI_LAYOUT(meshioplusplus::CurvatureOptions, 40, 8);

// NormalsOptions is passed by const-ref through the exported
// `compute_normals()`, pinned from the release that introduces it for the same
// reason. NormalsResult is deliberately NOT pinned, embedding a `Mesh`.
MIO_ABI_LAYOUT(meshioplusplus::NormalsOptions, 64, 8);

// The v16.23.0 analysis-and-editing options, pinned from the release that
// introduces them. HausdorffResult carries no Mesh, so it is pinned too;
// FeatureEdgeResult and PeriodicPairs embed a Mesh / NDArrays and are not.
// AgglomerateOptions is passed by const-ref through the exported
// `agglomerate()`; unpinned until ABI 19 (v16.25.0), when it grew the coplanar
// merge and sphericity-gate fields -- pinned from now on so the next growth is
// caught. AgglomerateResult embeds a Mesh and is not pinned.
MIO_ABI_LAYOUT(meshioplusplus::AgglomerateOptions, 32, 8);
MIO_ABI_LAYOUT(meshioplusplus::FeatureEdgeOptions, 48, 8);
MIO_ABI_LAYOUT(meshioplusplus::HausdorffOptions, 80, 8);
MIO_ABI_LAYOUT(meshioplusplus::HausdorffResult, 120, 8);
MIO_ABI_LAYOUT(meshioplusplus::RegionSelector, 56, 8);
MIO_ABI_LAYOUT(meshioplusplus::RegionEdit, 88, 8);
MIO_ABI_LAYOUT(meshioplusplus::PeriodicOptions, 144, 8);

// The skin-to-CAD options (roadmap §6.3), passed by const-ref through the
// exported `segment()` and `fit_primitives()`, pinned from the release that
// introduces them. Their results embed a Mesh and are not pinned. ABI 31 added
// SegmentOptions::mMethod and mTolerance (primitive segmentation): 96 -> 112.
MIO_ABI_LAYOUT(meshioplusplus::SegmentOptions, 112, 8);
MIO_ABI_LAYOUT(meshioplusplus::TessellateOptions, 16, 8);
// ABI 43 added roadmap 7.1's region and seed modes and sigma trimming
// (mExtendedReport, mRegion, mSeeds, mFeatureAngleDeg, mRimAngleDeg,
// mOutputRegion, mUsedPoints): 72 -> 192.
MIO_ABI_LAYOUT(meshioplusplus::FitPrimitivesOptions, 192, 8);
static_assert(offsetof(meshioplusplus::FitPrimitivesOptions, mSeeds) == 112,
              "FitPrimitivesOptions::mSeeds moved");
static_assert(offsetof(meshioplusplus::FitPrimitivesOptions, mUsedPoints) == 184,
              "FitPrimitivesOptions::mUsedPoints moved");
// fit_cad's options (roadmap 6.3.3), the same rule; FitCadResult embeds a Mesh.
// ABI 27 added the freeform options (roadmap 6.3.2): 32 -> 48 bytes; ABI 28
// added mFreeformSplit, mFillets and mThreads (roadmap 6.3.1, 6.3.2): 48 -> 56.
// ABI 29 grew FitCadResult only (three counts), so the options are unchanged;
// ABI 30 grew it by five more (roadmap 6.3, v17.2.0), the options again unchanged.
// ABI 31 put mMergeFaces and mBackend in the tail padding (same size, new
// members) and grew FitCadResult by mBackend. ABI 32 appended
// mRefineSegmentation and mRefine (a RefinePatchesOptions) and the general
// freeform options: 56 -> 224, and grew FitCadResult by both reports. ABI 33
// appended the freeform modes (mFreeformMode .. mValidateBySurfaceSampling):
// 224 -> 288, grew FitCadResult by their report and added FitCadFaceRecord.
// ABI 36 put mConstrainPrimitives in the tail padding (same size, a new
// member) and grew FitCadResult by its two counts. ABI 46 put
// mValidationReport and mValidationAcceptance in the tail padding (same size,
// new members) and grew FitCadResult by the validation report, then appended
// mFreeformFitSchedule and mFreeformObjective: 288 -> 296, and
// mKinematicSurfaces: 296 -> 304, and mFreeformG1Solve in its tail padding
// (still 304).
MIO_ABI_LAYOUT(meshioplusplus::FitCadOptions, 304, 8);
MIO_ABI_LAYOUT(meshioplusplus::FitCadFaceRecord, 96, 8);
static_assert(offsetof(meshioplusplus::FitCadOptions, mMergeFaces) == 51,
              "FitCadOptions::mMergeFaces moved");
static_assert(offsetof(meshioplusplus::FitCadOptions, mBackend) == 52,
              "FitCadOptions::mBackend moved");
static_assert(offsetof(meshioplusplus::FitCadOptions, mRefineSegmentation) == 56,
              "FitCadOptions::mRefineSegmentation moved");
static_assert(offsetof(meshioplusplus::FitCadOptions, mRefine) == 64,
              "FitCadOptions::mRefine moved");
static_assert(offsetof(meshioplusplus::FitCadOptions, mFreeformGeneral) == 160,
              "FitCadOptions::mFreeformGeneral moved");
static_assert(offsetof(meshioplusplus::FitCadOptions, mMaxFreeformSplits) == 200,
              "FitCadOptions::mMaxFreeformSplits moved");
static_assert(offsetof(meshioplusplus::FitCadOptions, mSewTolerance) == 208,
              "FitCadOptions::mSewTolerance moved");
static_assert(offsetof(meshioplusplus::FitCadOptions, mFaceDeviation) == 218,
              "FitCadOptions::mFaceDeviation moved");
static_assert(offsetof(meshioplusplus::FitCadOptions, mFreeformMode) == 220,
              "FitCadOptions::mFreeformMode moved");
static_assert(offsetof(meshioplusplus::FitCadOptions, mFreeformG1ToleranceDeg) == 240,
              "FitCadOptions::mFreeformG1ToleranceDeg moved");
static_assert(offsetof(meshioplusplus::FitCadOptions, mResegmentRounds) == 272,
              "FitCadOptions::mResegmentRounds moved");
static_assert(offsetof(meshioplusplus::FitCadOptions, mValidateBySurfaceSampling) == 281,
              "FitCadOptions::mValidateBySurfaceSampling moved");
static_assert(offsetof(meshioplusplus::FitCadOptions, mConstrainPrimitives) == 282,
              "FitCadOptions::mConstrainPrimitives moved");
static_assert(offsetof(meshioplusplus::FitCadOptions, mValidationReport) == 283,
              "FitCadOptions::mValidationReport moved");
static_assert(offsetof(meshioplusplus::FitCadOptions, mValidationAcceptance) == 284,
              "FitCadOptions::mValidationAcceptance moved");
static_assert(offsetof(meshioplusplus::FitCadOptions, mFreeformFitSchedule) == 288,
              "FitCadOptions::mFreeformFitSchedule moved");
static_assert(offsetof(meshioplusplus::FitCadOptions, mFreeformObjective) == 292,
              "FitCadOptions::mFreeformObjective moved");
static_assert(offsetof(meshioplusplus::FitCadOptions, mKinematicSurfaces) == 296,
              "FitCadOptions::mKinematicSurfaces moved");
static_assert(offsetof(meshioplusplus::FitCadOptions, mFreeformG1Solve) == 300,
              "FitCadOptions::mFreeformG1Solve moved");
// refine_patches' options (operations/refine_patches.hpp, ABI 32).
MIO_ABI_LAYOUT(meshioplusplus::RefinePatchesOptions, 96, 8);
// The kernel-free STEP writer's options (formats/step.hpp), from ABI 31.
MIO_ABI_LAYOUT(meshioplusplus::StepWriteOptions, 16, 8);
// The isogeometric layer (roadmap 6.2.2, operations/iga.hpp): the options are passed by
// const-ref through the exported `iga_refine()` and `iga_sample()`, pinned from
// the release that introduces them. IgaEvaluation embeds NDArrays and is not pinned.
MIO_ABI_LAYOUT(meshioplusplus::IgaRefineOptions, 24, 4);
MIO_ABI_LAYOUT(meshioplusplus::IgaSampleOptions, 12, 4);

// The v16.33.0 software rasterizer (operations/render.hpp). RenderOptions,
// TextOptions and SnapshotOptions are passed by const-ref through the exported
// `render()`, `encode_text()`, `render_text()` and `write_snapshot()`, and Frame
// is returned by value through `render()`; none embeds a Mesh, so all four are
// pinned from the release that introduces them. Roadmap section 7 grows
// RenderOptions (field rendering in v16.34.0, ABI 24, took it from 320 to 608
// bytes; the v16.36.0 cut-away planes, ABI 25, to 640 and the v16.37.0
// streamlines, still ABI 25 since no release carried it before them, to 696,
// and the v16.38.0 theme, still ABI 25, to 704): each growth bumps the ABI
// unless the version it rides has not shipped.
MIO_ABI_LAYOUT(meshioplusplus::RenderOptions, 704, 8);
MIO_ABI_LAYOUT(meshioplusplus::RenderCutaway, 48, 8);
MIO_ABI_LAYOUT(meshioplusplus::Frame, 104, 8);
MIO_ABI_LAYOUT(meshioplusplus::TextOptions, 40, 8);
MIO_ABI_LAYOUT(meshioplusplus::SnapshotOptions, 24, 8);

// v16.35.0 (the interactive viewer): the prepared-scene handle, and the cell
// grid `encode_cells` returns by value. Neither embeds a Mesh. RenderScene is
// an opaque shared pointer, so its layout is the only contract.
MIO_ABI_LAYOUT(meshioplusplus::RenderScene, 16, 8);
MIO_ABI_LAYOUT(meshioplusplus::TextCell, 32, 4);
MIO_ABI_LAYOUT(meshioplusplus::TextGrid, 32, 8);

// GltfWriteOptions is passed by const-ref through the exported `write_gltf()`,
// pinned from the release that introduces it (the "pin in advance" lesson).
MIO_ABI_LAYOUT(meshioplusplus::GltfWriteOptions, 176, 8);
// GltfReadOptions is passed by const-ref through the exported `read_gltf()`.
MIO_ABI_LAYOUT(meshioplusplus::GltfReadOptions, 1, 1);

// The v10.38.0 trio, pinned from the release that introduces them for the
// same reason. RepairOptions: five bools, an int64, a double, a RepairFillStyle
// (roadmap 7.8.6, ABI 43), then a string, a double and a bool (80/8, ABI 50). ShrinkwrapOptions:
// two doubles, two strings, an enum with NO fixed underlying type (4 bytes -- giving
// SdfPseudonormalWeight one would shrink this and the pin would say so), two bools and a double
// (96/8). SobolevOptions: a string, a double, a vector, a string, two bools, an int and a double
// (112/8). Every *Result is unpinned, embedding a `Mesh`.
MIO_ABI_LAYOUT(meshioplusplus::RepairOptions, 80, 8);
static_assert(offsetof(meshioplusplus::RepairOptions, mFillStyle) == 24, "roadmap 7.8.6");
MIO_ABI_LAYOUT(meshioplusplus::ShrinkwrapOptions, 96, 8);
MIO_ABI_LAYOUT(meshioplusplus::SobolevOptions, 112, 8);

// SmoothOptions is passed by const-ref through the exported `smooth()`, and
// is pinned here for the FIRST time -- not because it grew a member (it
// didn't), but because `SmoothMethod` (its first member) gained an explicit
// `: std::uint8_t` underlying type in the same release, which doc/abi.md's
// own Tier A rule names explicitly ("changing an enum's underlying type").
// A scoped enum with no explicit underlying type defaults to `int`
// [dcl.enum], so this is a genuine 4-byte -> 1-byte narrowing of
// `SmoothMethod` alone, independent of whether padding happens to leave
// `sizeof(SmoothOptions)` unchanged -- exactly the RefineOptions/
// RemeshOptions "pin from the release that first touches it" lesson,
// applied here to a change that is easy to mistake for Tier C (an appended
// enumerator, `Odt`) when it is actually Tier A (the underlying-type
// change that made the appendage narrow-safe going forward). SmoothResult
// is deliberately NOT pinned, for the same reason as every other *Result
// struct above: it embeds a `Mesh`, whose size is per-backend.
MIO_ABI_LAYOUT(meshioplusplus::SmoothOptions, 80, 8);

// The point-cloud option structs (v15.1.0, additions, ABI unchanged). PcdReadOptions is one
// bool; XyzReadOptions is a `std::vector<std::string>` plus a `std::string`. PcdData is an
// `int`-sized scoped enum: appending an enumerator is fine, changing its width is not.
MIO_ABI_LAYOUT(meshioplusplus::PcdReadOptions, 1, 1);
MIO_ABI_LAYOUT(meshioplusplus::XyzReadOptions, 56, 8);
static_assert(sizeof(meshioplusplus::PcdData) == sizeof(int),
              "meshio++ ABI: PcdData's underlying type changed width. Appending "
              "enumerators is safe and expected; changing the underlying type is a "
              "Tier A break (doc/abi.md).");

// The CalculiX reader's option struct (v15.3.0, an addition, ABI unchanged): one `bool`.
MIO_ABI_LAYOUT(meshioplusplus::FrdReadOptions, 1, 1);
// PyfrReadOptions is a `std::string` plus, since ABI 52, the bool `mDiscontinuous`.
MIO_ABI_LAYOUT(meshioplusplus::PyfrReadOptions, 40, 8);
// The CalculiX writer's option struct (v16.39.0, an addition, ABI unchanged): two `bool`s.
MIO_ABI_LAYOUT(meshioplusplus::FrdWriteOptions, 2, 1);
// The FEBio plot writer's option struct (v17.4.0, an addition, ABI unchanged): one `bool`.
MIO_ABI_LAYOUT(meshioplusplus::XpltWriteOptions, 1, 1);
#ifdef MESHIOPLUSPLUS_HAS_ADIOS2
// The VTX series writer's mesh policy (v17.6.0, an addition, ABI unchanged): a `std::uint8_t` enum.
MIO_ABI_LAYOUT(meshioplusplus::VtxMeshPolicy, 1, 1);
#endif

// The keyword-card tokenizer types (v15.2.0, additions, ABI unchanged). CardField is a `char`
// and an `int` (8 bytes, 4-aligned); CardMode is an `int`-sized scoped enum, so appending a
// mode is fine and changing its width is not.
MIO_ABI_LAYOUT(meshioplusplus::detail::CardField, 8, 4);
static_assert(sizeof(meshioplusplus::detail::CardMode) == sizeof(int),
              "meshio++ ABI: CardMode's underlying type changed width. Appending "
              "enumerators is safe and expected; changing the underlying type is a "
              "Tier A break (doc/abi.md).");

// CellType is stored inside cell blocks on the NATIVE and KRATOS backends, so
// its width is structural, not cosmetic. A new cell type moves `Custom` (see
// the Triangle7/Custom pins near the top), and widening the underlying type is
// a second, separate break.
static_assert(sizeof(meshioplusplus::CellType) == 2,
              "meshio++ ABI: CellType's underlying type changed width. Changing "
              "`: std::uint16_t` is a Tier A break (doc/abi.md).");

// RemeshMetric mirrors the same reasoning as CellType above: appending
// `Anisotropic` (v10.12.0) is fine and deliberately not caught here; the
// primary guard lives in remesh.hpp itself (checked by every consumer that
// compiles it, not just this suite) -- this mirror exists for the same
// discoverability CellType's own entry has here.
static_assert(sizeof(meshioplusplus::MmgStatus) == 4,
              "meshio++ ABI: MmgStatus's underlying type changed width; widening "
              "`: std::int32_t` is a Tier A break (doc/abi.md).");

static_assert(sizeof(meshioplusplus::RemeshMetric) == 1,
              "meshio++ ABI: RemeshMetric's underlying type changed width. "
              "Appending enumerators is safe and expected; widening "
              "`: std::uint8_t` is a Tier A break (doc/abi.md).");

// SmoothMethod mirrors the same reasoning: appending `Odt` (v10.13.0) is
// fine and deliberately not caught here; the primary guard lives in
// smooth.hpp itself (checked by every consumer that compiles it), this
// mirror exists for the same discoverability CellType/RemeshMetric have.
static_assert(sizeof(meshioplusplus::SmoothMethod) == 1,
              "meshio++ ABI: SmoothMethod's underlying type changed width. "
              "Appending enumerators is safe and expected; widening "
              "`: std::uint8_t` is a Tier A break (doc/abi.md).");

// The sort-based tables (v16.16.0, ABI 18), pinned from the release that
// changed them from hash maps: `FaceLookup` and `FacetIndex` hold sorted
// vectors, and `DistanceQuery` a per-corner edge-normal index instead of a map.
// `ProvenanceSlotlessWrite` is new and stateless. ABI 23 (roadmap §3.3.1.2):
// `DistanceQuery`'s bucket grid is a `BucketTable` -- keys, offsets, ids and a
// flat index in four vectors -- instead of a `SpatialGrid`'s node map
// (232 -> 272 bytes); `BucketTable` and `BucketView` are new and pinned here.
// ABI 40 (roadmap 5.3): `DistanceQuery`'s accelerator is a `SurfaceBvh`
// (two vectors) in place of the `BucketTable` and its `mCellSize`
// (272 -> 152 bytes); `SurfaceBvh` and `SurfaceBvhNode` are new and pinned
// here. `BucketTable` stays, for the interpolation family's grids.
MIO_ABI_LAYOUT(meshioplusplus::detail::FaceLookup, 24, 8);
MIO_ABI_LAYOUT(meshioplusplus::detail::FacetIndex, 48, 8);
MIO_ABI_LAYOUT(meshioplusplus::detail::BucketTable, 160, 8);
MIO_ABI_LAYOUT(meshioplusplus::detail::BucketView, 16, 8);
MIO_ABI_LAYOUT(meshioplusplus::detail::SurfaceBvhNode, 72, 8);
MIO_ABI_LAYOUT(meshioplusplus::detail::SurfaceBvh, 48, 8);
MIO_ABI_LAYOUT(meshioplusplus::detail::DistanceQuery, 152, 8);
static_assert(offsetof(meshioplusplus::detail::DistanceQuery, mFaceNormal) == 56,
              "DistanceQuery::mFaceNormal moved");
MIO_ABI_LAYOUT(meshioplusplus::detail::TriangleSoup, 96, 8);
MIO_ABI_LAYOUT(meshioplusplus::detail::ProvenanceSlotlessWrite, 1, 1);

// `neighbor_pairs` (v16.18.0) is a pure addition, pinned from the release that
// introduces it.
MIO_ABI_LAYOUT(meshioplusplus::NeighborOptions, 56, 8);
MIO_ABI_LAYOUT(meshioplusplus::NeighborPairs, 144, 8);
static_assert(sizeof(meshioplusplus::NeighborMethod) == 1,
              "meshio++ ABI: NeighborMethod's underlying type changed (Tier A, doc/abi.md)");

// Interfaces/contact operations (roadmap §5.2) are additive in v16.28.0.
MIO_ABI_LAYOUT(meshioplusplus::FindInterfaceOptions, 32, 8);
MIO_ABI_LAYOUT(meshioplusplus::ContactPairsOptions, 16, 8);
MIO_ABI_LAYOUT(meshioplusplus::SplitInterfaceOptions, 1, 1);
MIO_ABI_LAYOUT(meshioplusplus::InterfaceReport, 40, 8);
MIO_ABI_LAYOUT(meshioplusplus::ContactPairsResult, 648, 8);
static_assert(sizeof(meshioplusplus::InterfaceMode) == 4 &&
                  sizeof(meshioplusplus::InterfaceMaster) == 4,
              "meshio++ ABI: interface enum underlying width changed (Tier A, doc/abi.md)");

// Tetrahedral <-> polyhedral conversion is additive; its options are passed by
// const-ref through the exported `tet_to_poly()`/`poly_to_tet()` and pinned
// from the release that introduces them. Both results embed a Mesh.
// ABI 52 appends mDual and mCollapseEdges: 16 -> 24.
MIO_ABI_LAYOUT(meshioplusplus::TetToPolyOptions, 24, 8);
MIO_ABI_LAYOUT(meshioplusplus::MergeOptions, 56, 8);
MIO_ABI_LAYOUT(meshioplusplus::SelectOptions, 352, 8);
MIO_ABI_LAYOUT(meshioplusplus::PolyToTetOptions, 1, 1);

// The adjacency operation is additive: GraphSummary is returned by value from
// the exported write_graph()/graph_summary(), and Adjacency holds two NDArrays.
MIO_ABI_LAYOUT(meshioplusplus::GraphSummary, 24, 8);
MIO_ABI_LAYOUT(meshioplusplus::Adjacency, 144, 8);
// ABI 52 (roadmap 4.15): PhysicsNeMo's stores, two new headers.
MIO_ABI_LAYOUT(meshioplusplus::StoreRetyped, 96, 8);
MIO_ABI_LAYOUT(meshioplusplus::StoreReport, 48, 8);
MIO_ABI_LAYOUT(meshioplusplus::PmshWriteOptions, 8, 4);
MIO_ABI_LAYOUT(meshioplusplus::ZarrWriteOptions, 24, 8);
// ABI 52 (roadmap 4.21): multiscale_graph, a new header.
MIO_ABI_LAYOUT(meshioplusplus::MultiscaleGraphOptions, 40, 8);
MIO_ABI_LAYOUT(meshioplusplus::MultiscaleGraphLevel, 504, 8);
MIO_ABI_LAYOUT(meshioplusplus::MultiscaleGraph, 168, 8);
// ABI 50 (roadmap 17.1): mIntrinsicDelaunay, here and in MeshOperatorOptions,
// EigenmodeOptions and SpectralDescriptorsOptions.
MIO_ABI_LAYOUT(meshioplusplus::GeodesicOptions, 88, 8);
MIO_ABI_LAYOUT(meshioplusplus::IntrinsicDelaunayOptions, 8, 8);
MIO_ABI_LAYOUT(meshioplusplus::StreamlinesOptions, 112, 8);
// ABI 50 (roadmap 17.5): recognize_holes.
MIO_ABI_LAYOUT(meshioplusplus::RecognizeHolesOptions, 48, 8);
MIO_ABI_LAYOUT(meshioplusplus::RecognizedHole, 176, 8);
MIO_ABI_LAYOUT(meshioplusplus::HolePattern, 272, 8);
// ABI 50: diagnose, a new header.
MIO_ABI_LAYOUT(meshioplusplus::DiagnoseOptions, 40, 8);
MIO_ABI_LAYOUT(meshioplusplus::DiagnoseExamples, 64, 8);
MIO_ABI_LAYOUT(meshioplusplus::DiagnoseSkipped, 64, 8);
MIO_ABI_LAYOUT(meshioplusplus::DiagnoseSurface, 264, 8);
MIO_ABI_LAYOUT(meshioplusplus::DiagnoseVolume, 96, 8);
MIO_ABI_LAYOUT(meshioplusplus::DiagnoseReport, 536, 8);
MIO_ABI_LAYOUT(meshioplusplus::DiagnoseVerdict, 4, 4);
// ABI 50: the repair operations, new headers. The results embed a `Mesh`.
MIO_ABI_LAYOUT(meshioplusplus::SplitNonManifoldOptions, 3, 1);
MIO_ABI_LAYOUT(meshioplusplus::FillHolesOptions, 112, 8);
MIO_ABI_LAYOUT(meshioplusplus::FixCellOrientationOptions, 24, 8);
MIO_ABI_LAYOUT(meshioplusplus::StitchOptions, 16, 8);
MIO_ABI_LAYOUT(meshioplusplus::RemoveDegenerateFacesOptions, 40, 8);
MIO_ABI_LAYOUT(meshioplusplus::ResolveSelfIntersectionsOptions, 64, 8);
MIO_ABI_LAYOUT(meshioplusplus::WrapOptions, 112, 8);
MIO_ABI_LAYOUT(meshioplusplus::RepairLadderOptions, 448, 8);
MIO_ABI_LAYOUT(meshioplusplus::RepairSkipped, 64, 8);
MIO_ABI_LAYOUT(meshioplusplus::RepairExamples, 64, 8);
MIO_ABI_LAYOUT(meshioplusplus::RepairStepReport, 104, 8);
MIO_ABI_LAYOUT(meshioplusplus::RepairLadderStep, 144, 8);
MIO_ABI_LAYOUT(meshioplusplus::MeshOperatorOptions, 8, 4);
// ABI 47 (roadmap 9.10.2): CoordinateOptions::mTargetCrs.
MIO_ABI_LAYOUT(meshioplusplus::CoordinateOptions, 144, 8);
MIO_ABI_LAYOUT(meshioplusplus::ConvexHullOptions, 4, 4);
MIO_ABI_LAYOUT(meshioplusplus::PointNormalsOptions, 48, 8);
MIO_ABI_LAYOUT(meshioplusplus::MassPropertiesOptions, 88, 8);
// ABI 47 (roadmap 9.3.1, 9.9.1, 9.9.2, 9.16): mAllHits, mVoxelMode, SubsamplePointsOptions,
// ProgressContext.
MIO_ABI_LAYOUT(meshioplusplus::CastRaysOptions, 48, 8);
MIO_ABI_LAYOUT(meshioplusplus::PointFilterOptions, 56, 8);
MIO_ABI_LAYOUT(meshioplusplus::SubsamplePointsOptions, 104, 8);
MIO_ABI_LAYOUT(meshioplusplus::ProgressContext, 24, 8);
// ABI 47 (roadmap 9.1, 9.2, 9.3.2, 9.5, 9.7, 9.10.1): the tier-9 option structs
// and the SurfaceQuery handle (one unique_ptr to its Impl).
MIO_ABI_LAYOUT(meshioplusplus::SubdivideSurfaceOptions, 24, 8);
MIO_ABI_LAYOUT(meshioplusplus::ConvertUnitsOptions, 40, 8);
MIO_ABI_LAYOUT(meshioplusplus::MeshBooleanOptions, 40, 8);
MIO_ABI_LAYOUT(meshioplusplus::FieldUnit, 64, 8);
MIO_ABI_LAYOUT(meshioplusplus::ConvertCellsOptions, 16, 4);
MIO_ABI_LAYOUT(meshioplusplus::PartitionOptions, 104, 8);
MIO_ABI_LAYOUT(meshioplusplus::SurfaceQuery, 8, 8);
// The declaration of a mesh written in slices and its writer (roadmap 5.16).
MIO_ABI_LAYOUT(meshioplusplus::BlockWriterBlock, 48, 8);
MIO_ABI_LAYOUT(meshioplusplus::BlockWriterArray, 64, 8);
MIO_ABI_LAYOUT(meshioplusplus::BlockWriterHeader, 144, 8);
MIO_ABI_LAYOUT(meshioplusplus::BlockWriterOptions, 40, 8);
MIO_ABI_LAYOUT(meshioplusplus::BlockWriter, 8, 8);
MIO_ABI_LAYOUT(meshioplusplus::SurfaceClosestResult, 72, 8);
MIO_ABI_LAYOUT(meshioplusplus::CrsRequest, 88, 8);
MIO_ABI_LAYOUT(meshioplusplus::LocatePointsOptions, 8, 8);
// ABI 52 (roadmap 17.2): the method, the octree's depth, the two weights and the
// radii appended (88 -> 144).
MIO_ABI_LAYOUT(meshioplusplus::ReconstructSurfaceOptions, 144, 8);
// ABI 38 (roadmap 7.7.3): remesh_quads's options (a string, the target, four
// flags and the seed, the cap).
MIO_ABI_LAYOUT(meshioplusplus::RemeshQuadsOptions, 56, 8);
// ABI 38 (roadmap 7.7.2): `mProvider` (a `std::string`) appended, 80 -> 112 bytes;
// `TetrahedralizeOptions` is passed by const-ref through the exported `tetrahedralize()`.
MIO_ABI_LAYOUT(meshioplusplus::TetrahedralizeOptions, 120, 8);
// ABI 47: `mPostOptimize` took the padding after `mOptimizeSteps` (offset 36).
static_assert(offsetof(meshioplusplus::TetrahedralizeOptions, mPostOptimize) == 36,
              "meshio++ ABI: TetrahedralizeOptions::mPostOptimize moved (ABI 47 placed it at 36)");
// ABI 52: `mResolveIntersections` took the padding after `mStrictBoundary`.
static_assert(
    offsetof(meshioplusplus::TetrahedralizeOptions, mResolveIntersections) == 113,
    "meshio++ ABI: TetrahedralizeOptions::mResolveIntersections moved (ABI 52 placed it at 113)");
static_assert(offsetof(meshioplusplus::TetrahedralizeOptions, mSplitSurface) == 114,
              "meshio++ ABI: TetrahedralizeOptions::mSplitSurface moved (ABI 52 placed it at 114)");
// ABI 52: `mAvoidIntersections` took the padding after `mEnableSmooth`.
MIO_ABI_LAYOUT(meshioplusplus::AdaptSurfaceOptions, 176, 8);
static_assert(
    offsetof(meshioplusplus::AdaptSurfaceOptions, mAvoidIntersections) == 172,
    "meshio++ ABI: AdaptSurfaceOptions::mAvoidIntersections moved (ABI 52 placed it at 172)");
// ABI 38 (doc/cut.md): the level-set cut's options, passed by const-ref through
// the exported cut_level_set() and cut_quadrature().
MIO_ABI_LAYOUT(meshioplusplus::CutPlane, 48, 8);
MIO_ABI_LAYOUT(meshioplusplus::CutOptions, 136, 8);
// Unreleased ABI 43 (roadmap 7.3): the automatic start, regions and adaptive
// trimming appended to the options (160 -> 248), the rejected count, the
// candidates and warnings to the result (168 -> 232); the symmetry plane and
// auto_align are new.
MIO_ABI_LAYOUT(meshioplusplus::RegistrationOptions, 248, 8);
static_assert(offsetof(meshioplusplus::RegistrationOptions, mInitialMode) == 160,
              "RegistrationOptions::mInitialMode moved");
static_assert(offsetof(meshioplusplus::RegistrationOptions, mSourceRegion) == 176,
              "RegistrationOptions::mSourceRegion moved");
static_assert(offsetof(meshioplusplus::RegistrationOptions, mAdaptiveTrim) == 240,
              "RegistrationOptions::mAdaptiveTrim moved");
MIO_ABI_LAYOUT(meshioplusplus::RegistrationResult, 232, 8);
static_assert(offsetof(meshioplusplus::RegistrationResult, mCandidateRms) == 176,
              "RegistrationResult::mCandidateRms moved");
MIO_ABI_LAYOUT(meshioplusplus::SymmetryPlaneOptions, 80, 8);
// Unreleased ABI 43 (roadmap 7.6.1, 7.6.2): `mChain` and `mMinLength` grow
// SliceOptions from 56 to 64 bytes; sections' and fit_curves' structs are new.
MIO_ABI_LAYOUT(meshioplusplus::SliceOptions, 64, 8);
static_assert(offsetof(meshioplusplus::SliceOptions, mChain) == 49, "SliceOptions::mChain moved");
MIO_ABI_LAYOUT(meshioplusplus::SectionsOptions, 64, 8);
MIO_ABI_LAYOUT(meshioplusplus::FitCurvesOptions, 56, 8);
MIO_ABI_LAYOUT(meshioplusplus::SilhouetteOptions, 96, 8);
MIO_ABI_LAYOUT(meshioplusplus::StepElementsOptions, 32, 8);
MIO_ABI_LAYOUT(meshioplusplus::McpOptions, 160, 8);
MIO_ABI_LAYOUT(meshioplusplus::TileOptions, 72, 8);
MIO_ABI_LAYOUT(meshioplusplus::TileReport, 96, 8);
MIO_ABI_LAYOUT(meshioplusplus::TileFile, 64, 8);
MIO_ABI_LAYOUT(meshioplusplus::TileFiles, 120, 8);
MIO_ABI_LAYOUT(meshioplusplus::SketchPiece, 104, 8);
MIO_ABI_LAYOUT(meshioplusplus::SymmetryPlaneResult, 128, 8);
MIO_ABI_LAYOUT(meshioplusplus::LandmarkResult, 160, 8);
MIO_ABI_LAYOUT(meshioplusplus::AutoAlignOptions, 56, 8);
static_assert(offsetof(meshioplusplus::AutoAlignOptions, mRegion) == 16,
              "AutoAlignOptions::mRegion moved");
MIO_ABI_LAYOUT(meshioplusplus::EigenmodeOptions, 32, 8);
// ABI 52 (roadmap 17.4): the method, its steps and the packing appended
// (24 -> 48).
MIO_ABI_LAYOUT(meshioplusplus::ParameterizeOptions, 48, 8);
// ABI 52 (roadmap 17.3): new.
MIO_ABI_LAYOUT(meshioplusplus::ArapOptions, 160, 8);
MIO_ABI_LAYOUT(meshioplusplus::CageOptions, 4, 4);
MIO_ABI_LAYOUT(meshioplusplus::MorphOptions, 136, 8);
MIO_ABI_LAYOUT(meshioplusplus::UntangleOptions, 56, 8);
// ABI 50: rtol, degenerate_area and point_data_merge at the end (24 -> 72).
MIO_ABI_LAYOUT(meshioplusplus::CleanOptions, 72, 8);
MIO_ABI_LAYOUT(meshioplusplus::PrepareMetricOptions, 104, 8);
static_assert(sizeof(meshioplusplus::AdjacencyKind) == 4 &&
                  sizeof(meshioplusplus::GraphFormat) == 4,
              "meshio++ ABI: adjacency enum underlying width changed (Tier A, doc/abi.md)");
MIO_ABI_LAYOUT(meshioplusplus::DenoiseSurfaceOptions, 80, 8);
MIO_ABI_LAYOUT(meshioplusplus::SkeletonOptions, 48, 8);
MIO_ABI_LAYOUT(meshioplusplus::ShortestPathOptions, 96, 8);
MIO_ABI_LAYOUT(meshioplusplus::GeodesicVoronoiOptions, 56, 8);
MIO_ABI_LAYOUT(meshioplusplus::FfdOptions, 160, 8);
MIO_ABI_LAYOUT(meshioplusplus::RbfOptions, 112, 8);
MIO_ABI_LAYOUT(meshioplusplus::EvaluateCellsOptions, 80, 8);
MIO_ABI_LAYOUT(meshioplusplus::ChangeBasisOptions, 8, 4);
MIO_ABI_LAYOUT(meshioplusplus::CriticalPointsOptions, 64, 8);
MIO_ABI_LAYOUT(meshioplusplus::TransferOperatorOptions, 24, 8);
MIO_ABI_LAYOUT(meshioplusplus::SpectralDescriptorsOptions, 96, 8);
// merge_partitions (roadmap 10.4); the result holds a Mesh, whose size is the
// backend's (pinned below), so only the options are pinned.
MIO_ABI_LAYOUT(meshioplusplus::MergePartitionsOptions, 1, 1);
// Math on meshes (roadmap 15.7 to 15.12); the results hold a Mesh or arrays.
MIO_ABI_LAYOUT(meshioplusplus::DecOperatorsOptions, 8, 4);
MIO_ABI_LAYOUT(meshioplusplus::HelmholtzHodgeOptions, 56, 8);
MIO_ABI_LAYOUT(meshioplusplus::ErrorMetricOptions, 112, 8);
MIO_ABI_LAYOUT(meshioplusplus::SequencePodOptions, 72, 8);
MIO_ABI_LAYOUT(meshioplusplus::SequenceDmdOptions, 104, 8);
MIO_ABI_LAYOUT(meshioplusplus::MortarInterfaceOptions, 96, 8);
MIO_ABI_LAYOUT(meshioplusplus::VectorFieldTopologyOptions, 96, 8);
MIO_ABI_LAYOUT(meshioplusplus::VortexCriteriaOptions, 88, 8);
MIO_ABI_LAYOUT(meshioplusplus::SnapshotSource, 64, 8);

// --- The mesh itself, which IS the backend ----------------------------------
// Each backend gets its own line because Mesh is a different type per backend;
// only the one this TU was compiled for is checked, and the cpp-tests matrix
// runs this file once per backend so all three are covered across CI.
#if defined(MESHIOPLUSPLUS_MESH_BACKEND_NATIVE)
MIO_ABI_LAYOUT(meshioplusplus::Mesh, 560, 8);
#elif defined(MESHIOPLUSPLUS_MESH_BACKEND_KRATOS)
MIO_ABI_LAYOUT(meshioplusplus::Mesh, 680, 8);
#else
// ABI 41: the memoized name lists are unused, the names sorted on each call
// (roadmap §9.2.1); the members, `mNamesDirty` included, keep the layout.
MIO_ABI_LAYOUT(meshioplusplus::Mesh, 392, 8);
// A MESHIO cell block stores ragged cells as CSR since v16.16.0 (ABI 18) --
// three flat vectors where two nested ones were -- and is pinned from then on:
// `Mesh` embeds a vector of them, so its own size could not show the change.
MIO_ABI_LAYOUT(meshioplusplus::CellBlock, 200, 8);
#endif

#endif  // MIO_ABI_LAYOUT_PINNED

// --- The C plugin contract (plugin_api.h) -------------------------------------
// Fixed-width members and explicit padding: the same on every 64-bit platform, and
// for good. A later release may append a field to a struct, which moves its size
// here; it must not move, remove or change one.
#if UINTPTR_MAX == UINT64_MAX
#define MIO_PLUGIN_LAYOUT(Type, Size) \
    static_assert(sizeof(Type) == (Size), "plugin_api.h: " #Type " changed")
MIO_PLUGIN_LAYOUT(mio_plugin_cell_block, 40);
MIO_PLUGIN_LAYOUT(mio_plugin_array, 56);
MIO_PLUGIN_LAYOUT(mio_plugin_region, 48);
MIO_PLUGIN_LAYOUT(mio_plugin_mesh, 80);
MIO_PLUGIN_LAYOUT(mio_plugin_tet_request, 64);
MIO_PLUGIN_LAYOUT(mio_plugin_tet_result, 48);
MIO_PLUGIN_LAYOUT(mio_plugin_tet_mesher, 48);
MIO_PLUGIN_LAYOUT(mio_plugin_quad_request, 72);
MIO_PLUGIN_LAYOUT(mio_plugin_quad_result, 56);
MIO_PLUGIN_LAYOUT(mio_plugin_quad_remesher, 40);
MIO_PLUGIN_LAYOUT(mio_plugin_graph_request, 64);
MIO_PLUGIN_LAYOUT(mio_plugin_graph_partitioner, 40);
MIO_PLUGIN_LAYOUT(mio_plugin_boolean_request, 80);
MIO_PLUGIN_LAYOUT(mio_plugin_surface, 40);
MIO_PLUGIN_LAYOUT(mio_plugin_boolean, 40);
MIO_PLUGIN_LAYOUT(mio_plugin_crs, 40);
MIO_PLUGIN_LAYOUT(mio_plugin_local_size, 40);
MIO_PLUGIN_LAYOUT(mio_plugin_remesh_params, 144);
MIO_PLUGIN_LAYOUT(mio_plugin_adapt_opts, 32);
MIO_PLUGIN_LAYOUT(mio_plugin_material, 40);
MIO_PLUGIN_LAYOUT(mio_plugin_levelset_opts, 48);
MIO_PLUGIN_LAYOUT(mio_plugin_domain_opts, 40);
MIO_PLUGIN_LAYOUT(mio_plugin_move_opts, 40);
MIO_PLUGIN_LAYOUT(mio_plugin_remesh_report, 64);
MIO_PLUGIN_LAYOUT(mio_plugin_remesher, 72);
MIO_PLUGIN_LAYOUT(mio_plugin_openvdb, 48);
MIO_PLUGIN_LAYOUT(mio_plugin_view_opts, 48);
MIO_PLUGIN_LAYOUT(mio_plugin_viewer, 48);
MIO_PLUGIN_LAYOUT(mio_plugin_host, 112);
static_assert(offsetof(mio_plugin_host, register_openvdb) == 96 &&
                  offsetof(mio_plugin_remesh_params, local) == 136 &&
                  offsetof(mio_plugin_mesh, regions) == 72 &&
                  offsetof(mio_plugin_remesher, move) == 64,
              "plugin_api.h: a field moved");
#endif

/// Reports one type's layout, so a mismatch on an unpinned platform is
/// actionable rather than merely skipped.
template <class T>
void report(const char* name) {
    std::printf("  %-42s sizeof=%3zu alignof=%2zu\n", name, sizeof(T), alignof(T));
}

}  // namespace

TEST(AbiLayout, SnapshotIsPinnedOnTheReferenceConfiguration) {
    std::printf("meshio++ ABI version %d, layout on this platform:\n", MESHIOPLUSPLUS_ABI_VERSION);
    report<meshioplusplus::NDArray>("NDArray");
    report<meshioplusplus::Region>("Region");
    report<meshioplusplus::ReadOptions>("ReadOptions");
    report<meshioplusplus::WriteOptions>("WriteOptions");
    report<meshioplusplus::PropertyValue>("PropertyValue");
    report<meshioplusplus::PropertySet>("PropertySet");
    report<meshioplusplus::MeshMetadata>("MeshMetadata");
    report<meshioplusplus::OpenFoamInfo>("OpenFoamInfo");
    report<meshioplusplus::OpenFoamWriteOptions>("OpenFoamWriteOptions");
    report<meshioplusplus::OpenFoamRegionGroup>("OpenFoamRegionGroup");
    report<meshioplusplus::PatranResultFile>("PatranResultFile");
    report<meshioplusplus::GmshInfo>("GmshInfo");
    report<meshioplusplus::NurbsPatch>("NurbsPatch");
    report<meshioplusplus::NurbsTopology>("NurbsTopology");
    report<meshioplusplus::NurbsPatchTopology>("NurbsPatchTopology");
    report<meshioplusplus::NurbsInfo>("NurbsInfo");
    report<meshioplusplus::BrepCurve>("BrepCurve");
    report<meshioplusplus::BrepTrim>("BrepTrim");
    report<meshioplusplus::BrepLoop>("BrepLoop");
    report<meshioplusplus::BrepRef>("BrepRef");
    report<meshioplusplus::BrepFace>("BrepFace");
    report<meshioplusplus::BrepEdge>("BrepEdge");
    report<meshioplusplus::BrepVertex>("BrepVertex");
    report<meshioplusplus::Brep>("Brep");
    report<meshioplusplus::BrepInfo>("BrepInfo");
    report<meshioplusplus::BrepFaceCounts>("BrepFaceCounts");
    report<meshioplusplus::DrawingView>("DrawingView");
    report<meshioplusplus::DrawingColoring>("DrawingColoring");
    report<meshioplusplus::SvgWriteOptions>("SvgWriteOptions");
    report<meshioplusplus::TikzWriteOptions>("TikzWriteOptions");
    report<meshioplusplus::SeriesNamedArray>("SeriesNamedArray");
    report<meshioplusplus::CadReadOptions>("CadReadOptions");
    report<meshioplusplus::TetrahedralizeOptions>("TetrahedralizeOptions");
    report<meshioplusplus::CutOptions>("CutOptions");
    report<meshioplusplus::CadJsonReadOptions>("CadJsonReadOptions");
    report<meshioplusplus::MdpaInfo>("MdpaInfo");
    report<meshioplusplus::MdpaGeometryBlock>("MdpaGeometryBlock");
    report<meshioplusplus::MdpaMeshBlock>("MdpaMeshBlock");
    report<meshioplusplus::MdpaSubModelPart>("MdpaSubModelPart");
    report<meshioplusplus::MdpaRawBlock>("MdpaRawBlock");
    report<meshioplusplus::PcdReadOptions>("PcdReadOptions");
    report<meshioplusplus::XyzReadOptions>("XyzReadOptions");
    report<meshioplusplus::detail::CardField>("CardField");
    report<meshioplusplus::FrdReadOptions>("FrdReadOptions");
    report<meshioplusplus::PyfrReadOptions>("PyfrReadOptions");
    report<meshioplusplus::FrdWriteOptions>("FrdWriteOptions");
    report<meshioplusplus::XpltWriteOptions>("XpltWriteOptions");
    report<meshioplusplus::PipelineStep>("PipelineStep");
    report<meshioplusplus::PipelineInput>("PipelineInput");
    report<meshioplusplus::PipelineOutput>("PipelineOutput");
    report<meshioplusplus::Pipeline>("Pipeline");
    report<meshioplusplus::SequenceEntry>("SequenceEntry");
    report<meshioplusplus::SequenceInput>("SequenceInput");
    report<meshioplusplus::SequenceOutput>("SequenceOutput");
    report<meshioplusplus::SequencePipeline>("SequencePipeline");
    report<meshioplusplus::RenderOptions>("RenderOptions");
    report<meshioplusplus::Frame>("Frame");
    report<meshioplusplus::TextOptions>("TextOptions");
    report<meshioplusplus::SnapshotOptions>("SnapshotOptions");
    report<meshioplusplus::Mesh>("Mesh (this backend)");

#if MIO_ABI_LAYOUT_PINNED
    // The static_asserts above already ran at compile time; reaching here means
    // the snapshot held. Nothing further to assert -- this exists so the test
    // reports rather than silently passing.
    SUCCEED() << "layout snapshot pinned for ABI version " << MESHIOPLUSPLUS_ABI_VERSION;
#else
    GTEST_SKIP() << "layout numbers are pinned only on Linux/x86_64/libstdc++ "
                    "(sizeof(std::string) alone differs across standard libraries); "
                    "CI's cpp-tests matrix is that configuration.";
#endif
}

TEST(AbiLayout, GuardSymbolIsReferencedByThisTranslationUnit) {
    // The v9.1.0 lesson in executable form: the backend guard shipped inert for a
    // full release because an unused `inline` variable is emitted lazily, so
    // nothing ever forced the symbol to resolve. This TU links, and it includes
    // mesh.hpp, so both sentinels must have resolved for this binary to exist at
    // all -- taking their addresses here makes that dependency explicit rather
    // than incidental.
    EXPECT_NE(&meshioplusplus::detail::MESHIOPLUSPLUS_ABI_SYM(MESHIOPLUSPLUS_ABI_VERSION), nullptr);
    EXPECT_NE(&meshioplusplus::detail::MESHIOPLUSPLUS_BACKEND_SYM(MESHIOPLUSPLUS_ACTIVE_BACKEND),
              nullptr);
}
