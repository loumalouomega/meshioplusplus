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
// Shared internal declarations for the split C API translation units (roadmap 3.24.1).
#ifndef MESHIOPLUSPLUS_C_API_INTERNAL_HPP
#define MESHIOPLUSPLUS_C_API_INTERNAL_HPP

// System includes
#include <algorithm>
#include <climits>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <array>
#include <memory>
#include <optional>
#include <mutex>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>
#include <vector>

// Project includes
#include "meshioplusplus/meshioplusplus.h"

#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/progress.hpp"
#include "meshioplusplus/formats/mdpa.hpp"
#include "meshioplusplus/formats/gmsh.hpp"
#include "meshioplusplus/formats/mfem.hpp"
#include "meshioplusplus/formats/cad_json.hpp"
#include "meshioplusplus/formats/iges.hpp"
#include "meshioplusplus/formats/openscad.hpp"
#include "meshioplusplus/formats/step.hpp"
#include "meshioplusplus/formats/block_writer.hpp"
#include "meshioplusplus/formats/xdmf_time_series.hpp"
#include "meshioplusplus/formats/exodus.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/providers.hpp"
#include "meshioplusplus/detail/compressed_input.hpp"
#include "../../src/cpp/src/detail/string_field.hpp"
#include "meshioplusplus/operations/adjacency.hpp"
#include "meshioplusplus/operations/coordinates.hpp"
#include "meshioplusplus/operations/hull.hpp"
#include "meshioplusplus/operations/point_normals.hpp"
#include "meshioplusplus/operations/recognize_holes.hpp"
#include "meshioplusplus/operations/reconstruct_surface.hpp"
#include "meshioplusplus/operations/remesh_quads.hpp"
#include "meshioplusplus/operations/cut.hpp"
#include "meshioplusplus/operations/auto_align.hpp"
#include "meshioplusplus/operations/fit_curves.hpp"
#include "meshioplusplus/operations/silhouette.hpp"
#include "meshioplusplus/operations/measure.hpp"
#include "meshioplusplus/operations/remove_islands.hpp"
#include "meshioplusplus/operations/flip_normals.hpp"
#include "meshioplusplus/operations/clip.hpp"
#include "meshioplusplus/operations/offset_surface.hpp"
#include "meshioplusplus/operations/constrain_primitives.hpp"
#include "meshioplusplus/operations/fit_cad_loop.hpp"
#include "meshioplusplus/operations/profile_solid.hpp"
#include "meshioplusplus/operations/registration.hpp"
#include "meshioplusplus/operations/eigenmodes.hpp"
#include "meshioplusplus/operations/morph.hpp"
#include "meshioplusplus/operations/untangle.hpp"
#include "meshioplusplus/operations/metric.hpp"
#include "meshioplusplus/operations/geodesic.hpp"
#include "meshioplusplus/operations/parameterize.hpp"
#include "meshioplusplus/operations/clean.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/operations/curvature.hpp"
#include "meshioplusplus/operations/normals.hpp"
#include "meshioplusplus/operations/repair.hpp"
#include "meshioplusplus/operations/shrinkwrap.hpp"
#include "meshioplusplus/operations/sobolev_deform.hpp"
#include "meshioplusplus/operations/crop.hpp"
#include "meshioplusplus/operations/data_average.hpp"
#include "meshioplusplus/operations/data_calc.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/operations/data_condition.hpp"
#include "meshioplusplus/operations/tensor_invariants.hpp"
#include "meshioplusplus/operations/data_info.hpp"
#include "meshioplusplus/operations/data_integrate.hpp"
#include "meshioplusplus/operations/data_manage.hpp"
#include "meshioplusplus/operations/cast_rays.hpp"
#include "meshioplusplus/operations/filter_points.hpp"
#include "meshioplusplus/operations/subsample_points.hpp"
#include "meshioplusplus/operations/subdivide_surface.hpp"
#include "meshioplusplus/operations/units.hpp"
#include "meshioplusplus/operations/mesh_boolean.hpp"
#include "meshioplusplus/operations/surface_query.hpp"
#include "meshioplusplus/detail/crs.hpp"
#include "meshioplusplus/operations/critical_points.hpp"
#include "meshioplusplus/operations/dec_operators.hpp"
#include "meshioplusplus/operations/deform.hpp"
#include "meshioplusplus/operations/deform_arap.hpp"
#include "meshioplusplus/operations/deform_cage.hpp"
#include "meshioplusplus/operations/error_metric.hpp"
#include "meshioplusplus/operations/modal_decomposition.hpp"
#include "meshioplusplus/operations/mortar_interface.hpp"
#include "meshioplusplus/operations/vector_field_topology.hpp"
#include "meshioplusplus/operations/vortex_criteria.hpp"
#include "meshioplusplus/operations/clean_quads.hpp"
#include "meshioplusplus/operations/pillow_hex.hpp"
#include "meshioplusplus/operations/sweep_hex.hpp"
#include "meshioplusplus/operations/sweep_path.hpp"
#include "meshioplusplus/operations/untangle_curved.hpp"
#include "meshioplusplus/operations/denoise_surface.hpp"
#include "meshioplusplus/operations/evaluate_cells.hpp"
#include "meshioplusplus/operations/fvm_quality.hpp"
#include "meshioplusplus/operations/intrinsic_delaunay.hpp"
#include "meshioplusplus/operations/mesh_operator.hpp"
#include "meshioplusplus/operations/shortest_path.hpp"
#include "meshioplusplus/operations/skeleton.hpp"
#include "meshioplusplus/operations/smooth_field.hpp"
#include "meshioplusplus/operations/spectral_descriptors.hpp"
#include "meshioplusplus/operations/streamlines.hpp"
#include "meshioplusplus/operations/transfer_operator.hpp"
#include "meshioplusplus/operations/locate_points.hpp"
#include "meshioplusplus/operations/mass_properties.hpp"
#include "meshioplusplus/formats/med.hpp"
#include "meshioplusplus/formats/openfoam.hpp"
#include "meshioplusplus/operations/bake_texture.hpp"
#include "meshioplusplus/operations/decimate.hpp"
#include "meshioplusplus/operations/decimate_volume.hpp"
#include "meshioplusplus/operations/conservative_interpolate.hpp"
#include "meshioplusplus/operations/diff.hpp"
#include "meshioplusplus/operations/interpolate.hpp"
#include "meshioplusplus/operations/merge.hpp"
#include "meshioplusplus/operations/merge_partitions.hpp"
#include "meshioplusplus/operations/partition.hpp"
#include "meshioplusplus/operations/pipeline.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "meshioplusplus/operations/quality.hpp"
#include "meshioplusplus/operations/refine.hpp"
#include "meshioplusplus/operations/tessellate.hpp"
#include "meshioplusplus/operations/tet_poly.hpp"
#include "meshioplusplus/operations/reorder.hpp"
#include "meshioplusplus/operations/isosurface.hpp"
#include "meshioplusplus/operations/error.hpp"
#include "meshioplusplus/operations/error_size.hpp"
#include "meshioplusplus/operations/check_conformity.hpp"
#include "meshioplusplus/operations/check_tetrahedra.hpp"
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/gradient.hpp"
#include "meshioplusplus/operations/hessian.hpp"
#include "meshioplusplus/operations/slice.hpp"
#include "meshioplusplus/operations/smooth.hpp"
#include "meshioplusplus/operations/detect.hpp"
#include "meshioplusplus/operations/sniff.hpp"
#include "meshioplusplus/operations/split.hpp"
#include "meshioplusplus/operations/sdf.hpp"
#include "meshioplusplus/operations/stats.hpp"
#include "meshioplusplus/operations/agglomerate.hpp"
#include "meshioplusplus/operations/subdivide.hpp"
#include "meshioplusplus/operations/voxelize.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/octree.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "meshioplusplus/operations/octree_mesh.hpp"
#include "meshioplusplus/operations/surface.hpp"
#include "meshioplusplus/operations/transform.hpp"
#include "meshioplusplus/operations/blend.hpp"
#include "meshioplusplus/operations/feature_edges.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/operations/refine_patches.hpp"
#include "meshioplusplus/operations/fit_primitives.hpp"
#include "meshioplusplus/operations/iga.hpp"
#include "meshioplusplus/operations/segment.hpp"
#include "meshioplusplus/operations/select.hpp"
#include "meshioplusplus/operations/render.hpp"
#include "meshioplusplus/operations/interfaces.hpp"
#include "meshioplusplus/operations/find_intersections.hpp"
#include "meshioplusplus/operations/hausdorff.hpp"
#include "meshioplusplus/operations/periodic.hpp"
#include "meshioplusplus/operations/quality_gate.hpp"
#include "meshioplusplus/operations/region_ops.hpp"
#include "meshioplusplus/operations/boundary_layer.hpp"
#include "meshioplusplus/operations/extrude.hpp"
#include "meshioplusplus/operations/mirror.hpp"
#include "meshioplusplus/operations/tetrahedralize.hpp"
#include "meshioplusplus/operations/thickness.hpp"
#include "meshioplusplus/operations/tile.hpp"
#include "meshioplusplus/operations/deviation.hpp"
#include "meshioplusplus/operations/colorize.hpp"
#include "meshioplusplus/operations/project_to_cad.hpp"
#include "meshioplusplus/operations/undo_green.hpp"
#include "meshioplusplus/operations/mmg.hpp"
#include "meshioplusplus/operations/remesh.hpp"
#include "meshioplusplus/operations/remesh_volume.hpp"
#include "meshioplusplus/operations/optimize_volume.hpp"
#include "meshioplusplus/operations/adapt_surface.hpp"
#include "meshioplusplus/operations/adapt_volume.hpp"
#include "meshioplusplus/read_options.hpp"
#include "meshioplusplus/registry.hpp"
#include "meshioplusplus/result.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/version.hpp"
#include "meshioplusplus/write_options.hpp"
#include "meshioplusplus/formats/gltf.hpp"
#include "meshioplusplus/skin.hpp"
#include "meshioplusplus/detail/data_ops.hpp"

struct mio_mesh {
    meshioplusplus::Mesh mMesh;
    // Set by the first Arrow export, and shared by every one of them: where the
    // mesh goes when the handle is freed, or its arrays replaced, while exported
    // arrays still point at its buffers (which a moved mesh keeps).
    mutable std::shared_ptr<meshioplusplus::Mesh> mpExported;

    mio_mesh() = default;
    mio_mesh(meshioplusplus::Mesh Mesh) : mMesh(std::move(Mesh)) {}  // NOLINT(*-explicit-*)
    mio_mesh(mio_mesh&&) = default;
    mio_mesh& operator=(mio_mesh&& rOther) noexcept {
        if (this != &rOther) {
            KeepForExports();
            mMesh = std::move(rOther.mMesh);
            mpExported = std::move(rOther.mpExported);
        }
        return *this;
    }
    mio_mesh(const mio_mesh&) = delete;
    mio_mesh& operator=(const mio_mesh&) = delete;
    ~mio_mesh() { KeepForExports(); }

    // To call when the mesh goes: live exports take it over.
    void KeepForExports() {
        if (mpExported && mpExported.use_count() > 1)
            *mpExported = std::move(mMesh);
        mpExported.reset();
    }

    // To call before an array the exports may point at is replaced: they keep
    // the mesh as it is, the handle goes on with a copy.
    void BeforeReplace() {
        if (mpExported && mpExported.use_count() > 1) {
            meshioplusplus::Mesh copy = meshioplusplus::detail::clone_mesh(mMesh);
            KeepForExports();
            mMesh = std::move(copy);
        }
    }
};

struct mio_regions {
    // A snapshot, not a borrow: the KRATOS backend serves Region(i) from lazily
    // rebuilt staging, so a pointer into the mesh would not stay valid.
    std::vector<meshioplusplus::Region> mRegions;
};

struct mio_periodic_pairs {
    meshioplusplus::PeriodicPairs mPairs;
};

struct mio_adjacency {
    meshioplusplus::Adjacency mGraph;
};

struct mio_find_interface_result {
    mio_mesh mMesh;
    meshioplusplus::Region mSideA;
    meshioplusplus::Region mSideB;
    meshioplusplus::InterfaceReport mReport;
};

struct mio_contact_pairs_result {
    meshioplusplus::ContactPairsResult mPairs;
};

struct mio_find_intersections_result {
    meshioplusplus::FindIntersectionsResult mResult;
    std::vector<int64_t> mPairs;  // flattened
    bool mHasMesh = true;
    bool mHasMeshB = false;
    bool mHasSegments = false;
};

struct mio_poly_conn {
    // Likewise a snapshot rather than a rule-3 borrow, and for a stronger
    // reason: the MESHIO backend stores ragged blocks as nested vectors, so no
    // offsets array exists inside the mesh to point at, and only NativeMesh
    // keeps real CSR -- which c_api.cpp cannot reach, since it compiles under
    // all three backends. Built from the uniform API's RowSize/Row/NumFaces/
    // Face exactly as bindings/wasm/js_bindings.cpp does.
    bool mIsPolyhedron = false;
    std::int64_t mNumCells = 0;
    std::vector<std::int64_t> mNodes;
    std::vector<std::int64_t> mFaceOffsets;
    std::vector<std::int64_t> mCellOffsets;  // empty for a 1-level block
};

struct mio_reorder_result {
    mio_mesh mMesh;  // owns the renumbered mesh; borrowed via mio_reorder_result_mesh
    meshioplusplus::NDArray mNodePerm;
    std::vector<meshioplusplus::NDArray> mCellPerms;
};

struct mio_diff_result {
    meshioplusplus::DiffReport mReport;
};

struct mio_pipeline_report {
    std::string mJson;
};

struct mio_frame {
    meshioplusplus::Frame mFrame;
};

struct mio_xdmf_series {
    // Held by value: the writer is already move-only and owns its open
    // heavy-data container, so the handle is just the C-side name for it.
    meshioplusplus::XdmfTimeSeriesWriter mWriter;
};

struct mio_block_writer {
    std::string mPath;
    std::string mFormat;
    meshioplusplus::BlockWriterHeader mHeader;
    meshioplusplus::BlockWriterOptions mOptions;
    mio_mesh mExtras;  ///< the regions and field data, declared through a mesh's own setters
    std::optional<meshioplusplus::BlockWriter> mWriter;  ///< once opened
};

struct mio_exodus_series {
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
    meshioplusplus::ExodusTimeSeriesWriter mWriter;
    explicit mio_exodus_series(const std::string& rPath) : mWriter(rPath) {}
#endif
};

/// The PLAN for a sequence -- paths, per-file step indices and times. It owns
/// no mesh, deliberately: caching what it handed out is exactly the
/// accumulation the streaming guarantee forbids, which is why
/// mio_sequence_read returns an OWNED mesh rather than a borrow.
struct mio_sequence {
    std::vector<meshioplusplus::SequenceEntry> mEntries;
    std::string mFormat;
    meshioplusplus::ReadOptions mOptions;
};

struct mio_sparse_operator {
    meshioplusplus::MeshOperatorResult mRes;
};

struct mio_split_result {
    std::vector<mio_mesh> mMeshes;   // owns each piece; borrowed via mio_split_result_mesh
    std::vector<std::string> mKeys;  // per-piece key (type / component / tag value)
};

struct mio_convert_cells_result {
    mio_mesh mMesh;  // owns the converted mesh; borrowed via _result_mesh
    meshioplusplus::NDArray mPointMap;
    std::vector<meshioplusplus::NDArray> mCellMaps;
};

struct mio_subdivide_result {
    mio_mesh mMesh;  // owns the subdivided mesh; borrowed via _result_mesh
    std::vector<meshioplusplus::NDArray> mCellMaps;
};

struct mio_agglomerate_result {
    mio_mesh mMesh;                    // owns the coarsened mesh; borrowed via _result_mesh
    meshioplusplus::NDArray mCellMap;  // flat, unlike mio_subdivide_result's per-block vector
};

struct mio_tet_to_poly_result {
    mio_mesh mMesh;                      // owns the dual mesh; borrowed via _result_mesh
    meshioplusplus::NDArray mVertexMap;  // flat, output global cell -> input vertex
    int64_t mNumNewPoints = 0;
    int64_t mNumBoundaryFaces = 0;
    int64_t mNumSplitVertices = 0;
    int64_t mNumParts = 0;
    int64_t mNumNonConvex = 0;
    int64_t mNumCollapsedEdges = 0;
    double mMaxTiltDeg = 0.0;
};

struct mio_refine_result {
    mio_mesh mMesh;  // owns the refined mesh; borrowed via _result_mesh
    meshioplusplus::NDArray mPointMap;
    std::vector<meshioplusplus::NDArray> mCellMaps;
};

struct mio_decimate_result {
    mio_mesh mMesh;  // owns the decimated mesh; borrowed via _result_mesh
    meshioplusplus::NDArray mPointMap;
    std::vector<meshioplusplus::NDArray> mCellMaps;
    int64_t mFacesRemoved = 0;
    int64_t mPointsRemoved = 0;
    int64_t mCollapsesRejected = 0;
    double mMaxErrorApplied = 0.0;
    double mDeviation = 0.0;
    bool mDeviationMet = true;
    int64_t mRounds = 0;
};

struct mio_decimate_volume_result {
    mio_mesh mMesh;  // owns the decimated mesh; borrowed via _result_mesh
    meshioplusplus::NDArray mPointMap;
    std::vector<meshioplusplus::NDArray> mCellMaps;
    int64_t mTetsRemoved = 0;
    int64_t mPointsRemoved = 0;
    int64_t mCollapsesRejected = 0;
    double mMaxErrorApplied = 0.0;
};

struct mio_partition_result {
    struct Piece {
        mio_mesh mMesh;  // owns the piece; borrowed via _result_mesh
        meshioplusplus::NDArray mPointMap;
        std::vector<meshioplusplus::NDArray> mCellMaps;
    };
    std::vector<Piece> mPieces;  // exactly nparts entries, part id == index
};

struct mio_data_info {
    meshioplusplus::DataInfoReport mReport;
};

struct mio_data_integrate {
    meshioplusplus::DataIntegrateReport mReport;
};

struct mio_mass_report {
    meshioplusplus::MassPropertiesReport mReport;
};

/// Opaque handle behind mio_read_metadata_*; modelled on mio_data_info above,
/// since the summary is variable-length (cell blocks, name lists).
struct mio_read_metadata {
    meshioplusplus::MeshMetadata mMeta;
};

// The flattened lists the B-rep accessors index (loops, trims and topology
// references are nested per face, edge and vertex in BrepInfo), built once
// when a handle is made; the pointers are into the handle's own BrepInfo.
struct CapiBrepIndex {
    struct Loop {
        std::int64_t mFace;
        std::int64_t mFirstTrim;
        const meshioplusplus::BrepLoop* mpLoop;
    };
    struct Trim {
        std::int64_t mFace;
        std::int64_t mLoop;
        const meshioplusplus::BrepTrim* mpTrim;
    };
    std::vector<Loop> mLoops;
    std::vector<Trim> mTrims;
    std::vector<std::array<std::int64_t, 4>> mFaces;  // first loop, loops, first trim, trims
    std::vector<const meshioplusplus::BrepRef*> mRefs;
    std::vector<std::array<std::int64_t, 2>> mEdgeRefs, mVertexRefs;  // first, count
};

// One side channel, tagged by format. Later formats add alternatives; the
// accessors check the alternative they need, so a handle is never misread.
struct mio_format_info {
    std::string mFormat;
    std::variant<std::monostate, meshioplusplus::MdpaInfo, meshioplusplus::GmshInfo,
                 meshioplusplus::NurbsInfo, meshioplusplus::BrepInfo, meshioplusplus::ExodusInfo>
        mInfo;
    std::unique_ptr<CapiBrepIndex> mBrepIndex;
};

// What mio_iga_evaluate returns: the evaluation and whether it came from a B-rep face.
struct mio_iga_evaluation {
    meshioplusplus::IgaEvaluation mEval;
    bool mFace = false;
};

namespace meshioplusplus::capi {

using meshioplusplus::DType;
using meshioplusplus::NDArray;

// The C header's MIO_CELL_TYPES list must mirror the C++ enum exactly; any
// added/removed/reordered entry on either side fails to compile right here.
#define MIO_CELL_TYPE_CHECK(Name)                                                              \
    static_assert(                                                                             \
        static_cast<int>(meshioplusplus::CellType::Name) == static_cast<int>(MIO_CELL_##Name), \
        "meshioplusplus.h cell-type list drifted from cell_type.hpp");
MIO_CELL_TYPES(MIO_CELL_TYPE_CHECK)
#undef MIO_CELL_TYPE_CHECK
static_assert(static_cast<int>(meshioplusplus::CellType::Custom) ==
                  static_cast<int>(MIO_CELL_Custom),
              "meshioplusplus.h cell-type list drifted from cell_type.hpp");

#ifndef MIO_VERSION_STRING
#define MIO_VERSION_STRING "unknown"
#endif

std::string& capi_last_error();
mio_status fail(mio_status code, std::string msg);
void capi_require(const void* pHandle, const char* pMessage);
bool to_dtype(mio_dtype in, DType& rOut);

// AddPointData, once the exports that may point at a replaced array are safe.
void capi_put_point_data(mio_mesh& rMesh, const std::string& rName, meshioplusplus::NDArray Array);
mio_dtype from_dtype(DType in);
bool to_shape(int32_t ndim, const int64_t* pShape, std::vector<std::size_t>& rOut);
NDArray copy_in(DType dt, std::vector<std::size_t> shape, const void* pData);
int64_t copy_string(const std::string& rStr, char* pBuf, int64_t buflen);
/// Warnings one per line, as the `mio_*_warnings` getters give them.
std::string capi_join_lines(const std::vector<std::string>& rLines);
/// An `int` option of the core from its 64-bit field.
int capi_int(int64_t Value);
std::string format_or_empty(const char* pFormat);
std::string unknown_format_message(const std::string& rFormat, bool for_write);
mio_status array_out(const NDArray& rArr, const void** ppData, mio_dtype* pDtype, int32_t* pNdim,
                     int64_t* pShape);
mio_status capi_map_out(const NDArray& rMap, const void** ppData, mio_dtype* pDtype, int64_t* pN);
bool block_in_range(const mio_mesh* pMesh, int64_t block);
meshioplusplus::RegionSelector capi_selector(const mio_region_selector* pSel);
const int64_t* capi_periodic_ids(const meshioplusplus::NDArray& rIds, int64_t* pCount);

#define capi_require_arg(cond, label)                                        \
    do {                                                                     \
        if (!(cond))                                                         \
            return fail(MIO_ERR_INVALID_ARG, "meshio++: " label " is NULL"); \
    } while (0)

// ErrorCode (result.hpp) is mio_status, one to one: the guard below casts.
static_assert(static_cast<int>(meshioplusplus::ErrorCode::Read) == MIO_ERR_READ &&
                  static_cast<int>(meshioplusplus::ErrorCode::Write) == MIO_ERR_WRITE &&
                  static_cast<int>(meshioplusplus::ErrorCode::InvalidArgument) ==
                      MIO_ERR_INVALID_ARG &&
                  static_cast<int>(meshioplusplus::ErrorCode::NotFound) == MIO_ERR_NOT_FOUND &&
                  static_cast<int>(meshioplusplus::ErrorCode::Unsupported) == MIO_ERR_UNSUPPORTED &&
                  static_cast<int>(meshioplusplus::ErrorCode::Internal) == MIO_ERR_INTERNAL &&
                  static_cast<int>(meshioplusplus::ErrorCode::Cancelled) == MIO_ERR_CANCELLED,
              "meshioplusplus::ErrorCode must match mio_status");

// Every fallible extern "C" body runs inside one of these two: no exception
// crosses the ABI, and the thread-local message is always set on failure.
template <class F>
mio_status guarded(F&& f) {
    try {
        return f();
    } catch (...) {
        // One mapping for the C API and the C++ `Result` API (result.hpp):
        // ErrorCode's values are the mio_status codes.
        try {
            meshioplusplus::Error error =
                meshioplusplus::error_from_exception(std::current_exception());
            return fail(static_cast<mio_status>(error.mCode), std::move(error.mMessage));
        } catch (...) {
            return fail(MIO_ERR_INTERNAL, "meshio++: out of memory");
        }
    }
}

// Variant for functions returning a pointer/count instead of a status.
#ifdef _MSC_VER
#pragma warning(push)
#pragma warning(disable : 4702)
#endif
template <class T, class F>
T guarded_ptr(T on_error, F&& f) {
    T result = on_error;
    guarded([&]() -> mio_status {
        result = f();
        return MIO_OK;
    });
    return result;
}
#ifdef _MSC_VER
#pragma warning(pop)
#endif

// Shorthands for guarded_ptr with the usual sentinels: NULL for a new handle,
// -1 for a count, length or index. Same guard, same sentinel, less noise.
template <class F>
mio_mesh* capi_guarded_mesh(F&& f) {
    return guarded_ptr(static_cast<mio_mesh*>(nullptr), std::forward<F>(f));
}

template <class T, class F>
T* capi_guarded_null(F&& f) {
    return guarded_ptr(static_cast<T*>(nullptr), std::forward<F>(f));
}

template <class F>
int64_t capi_guarded_count(F&& f) {
    return guarded_ptr(static_cast<int64_t>(-1), std::forward<F>(f));
}

// The throw-style NULL check: inside a guard it reports MIO_ERR_READ with

/// The body of a `mio_*_warnings` getter over the text @p rText.
inline int64_t capi_copy_warnings(const std::string& rText, char* pBuf, int64_t BufLen) {
    return capi_guarded_count([&]() {
        if (BufLen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(rText, pBuf, BufLen);
    });
}

template <class TResult>
const mio_mesh* capi_result_mesh(const TResult* pResult) {
    return capi_guarded_null<const mio_mesh>([&]() -> const mio_mesh* {
        if (!pResult)
            return nullptr;
        return &pResult->mMesh;
    });
}

// The result's mesh, moved into a new handle the caller owns.
template <class TResult>
mio_mesh* capi_result_take_mesh(TResult* pResult) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(pResult, "meshio++: result is NULL");
        return new mio_mesh{std::move(pResult->mMesh)};
    });
}

template <class TResult>
mio_status capi_result_point_map(const TResult* pResult, const void** ppData, mio_dtype* pDtype,
                                 int64_t* pN) {
    return guarded([&]() -> mio_status {
        capi_require_arg(pResult, "result");
        return capi_map_out(pResult->mPointMap, ppData, pDtype, pN);
    });
}

template <class TResult>
int64_t capi_result_num_cell_maps(const TResult* pResult) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(pResult, "meshio++: result is NULL");
        return static_cast<int64_t>(pResult->mCellMaps.size());
    });
}

template <class TResult>
mio_status capi_result_cell_map(const TResult* pResult, int64_t Block, const void** ppData,
                                mio_dtype* pDtype, int64_t* pN) {
    return guarded([&]() -> mio_status {
        capi_require_arg(pResult, "result");
        if (Block < 0 || static_cast<std::size_t>(Block) >= pResult->mCellMaps.size())
            return fail(MIO_ERR_NOT_FOUND, "meshio++: cell-map block index out of range");
        return capi_map_out(pResult->mCellMaps[static_cast<std::size_t>(Block)], ppData, pDtype,
                            pN);
    });
}

// The mReason of entry Index of rEntries, copied into a caller buffer; an
// out-of-range index throws pRangeMessage. Runs inside capi_guarded_count.
template <class TEntry>
int64_t capi_indexed_reason(const std::vector<TEntry>& rEntries, int64_t Index,
                            const char* pRangeMessage, char* pBuf, int64_t BufLen) {
    if (Index < 0 || static_cast<std::size_t>(Index) >= rEntries.size())
        throw std::invalid_argument(pRangeMessage);
    if (BufLen < 0)
        throw std::invalid_argument("meshio++: negative reason buffer length");
    return copy_string(rEntries[static_cast<std::size_t>(Index)].mReason, pBuf, BufLen);
}

// The edge list rLists(Index) of a mesh_cad_surface report, copied as far as it
// fits into a caller buffer; returns its full length, or -1 (no error) for an
// out-of-range index. TGet maps an entry of rLists to its edge vector. Runs
// inside capi_guarded_count.
template <class TEntry, class TGet>
int64_t capi_copy_indexed_edges(const std::vector<TEntry>& rLists, int64_t Index, int64_t* pEdges,
                                int64_t N, TGet&& rGet) {
    if (Index < 0 || static_cast<std::size_t>(Index) >= rLists.size())
        return -1;
    if (N < 0 || (N > 0 && !pEdges))
        throw std::invalid_argument("meshio++: mesh_cad_surface: bad edges buffer");
    const auto& r_e = rGet(rLists[static_cast<std::size_t>(Index)]);
    const auto count = std::min<std::int64_t>(N, static_cast<std::int64_t>(r_e.size()));
    std::copy(r_e.begin(), r_e.begin() + count, pEdges);
    return static_cast<int64_t>(r_e.size());
}

// Moves a C++ result's mesh, point map and cell maps into a C handle (or a
// partition piece) with the same three members.
template <class THandle, class TResult>
void capi_take_mesh_maps(THandle& rOut, TResult& rR) {
    rOut.mMesh = mio_mesh{std::move(rR.mMesh)};
    rOut.mPointMap = std::move(rR.mPointMap);
    rOut.mCellMaps = std::move(rR.mCellMaps);
}

/// A C enum field checked against its last value and cast to the C++ enum, or
/// "meshio++: <op>: unknown <what> <value>" when it is out of range.
template <class TEnum, class TValue>
TEnum capi_checked_enum(TValue Value, std::int64_t Max, const char* pOp, const char* pWhat) {
    if (Value < 0 || Value > Max)
        throw meshioplusplus::ReadError(std::string("meshio++: ") + pOp + ": unknown " + pWhat +
                                        " " + std::to_string(Value));
    return static_cast<TEnum>(Value);
}

/// A lattice's optional bounds and its padding, from a flat option struct.
template <class TOptions, class TOpts>
void capi_grid_bounds(TOptions& rOptions, const TOpts& rOpts) {
    if (rOpts.bounds != nullptr)
        rOptions.mBounds =
            std::array<double, 6>{{rOpts.bounds[0], rOpts.bounds[1], rOpts.bounds[2],
                                   rOpts.bounds[3], rOpts.bounds[4], rOpts.bounds[5]}};
    rOptions.mPadding = rOpts.padding;
    rOptions.mPaddingRelative = rOpts.padding_relative;
}

/// A lattice's optional resolution and cell size, then its bounds and padding.
template <class TOptions, class TOpts>
void capi_grid_extent(TOptions& rOptions, const TOpts& rOpts) {
    if (rOpts.resolution != nullptr)
        rOptions.mResolution = std::array<std::int64_t, 3>{
            {rOpts.resolution[0], rOpts.resolution[1], rOpts.resolution[2]}};
    if (rOpts.cell_size > 0.0)
        rOptions.mCellSize = rOpts.cell_size;
    capi_grid_bounds(rOptions, rOpts);
}

// Shared body of the three named-data setters (they differ only in the
// leading-dimension check and the uniform-API call).
template <class AddFn>
mio_status add_named_array(mio_mesh* pMesh, const char* pName, mio_dtype dtype, int32_t ndim,
                           const int64_t* pShape, const void* pData, const char* pWhat,
                           std::int64_t required_dim0, AddFn&& add) {
    DType dt = DType::Float64;
    std::vector<std::size_t> shape;
    if (!pMesh || !pName)
        return fail(MIO_ERR_INVALID_ARG,
                    std::string("meshio++: bad ") + pWhat + " argument (NULL mesh/name)");
    if (!to_dtype(dtype, dt))
        return fail(MIO_ERR_INVALID_ARG, std::string("meshio++: bad ") + pWhat + " dtype");
    if (!to_shape(ndim, pShape, shape))
        return fail(MIO_ERR_INVALID_ARG, std::string("meshio++: bad ") + pWhat +
                                             " shape (rank 1.." + std::to_string(MIO_MAX_NDIM) +
                                             ", non-negative extents)");
    if (required_dim0 >= 0 && shape[0] != static_cast<std::size_t>(required_dim0))
        return fail(MIO_ERR_INVALID_ARG, std::string("meshio++: ") + pWhat + " '" + pName +
                                             "' shape[0] is " + std::to_string(shape[0]) +
                                             ", expected " + std::to_string(required_dim0));
    NDArray arr = NDArray::Uninit(dt, std::move(shape));
    if (arr.Nbytes() > 0) {
        if (!pData)
            return fail(MIO_ERR_INVALID_ARG,
                        std::string("meshio++: bad ") + pWhat + " argument (NULL data)");
        std::memcpy(arr.Data(), pData, arr.Nbytes());
    }
    add(std::move(arr));
    return MIO_OK;
}

// Cross-unit helpers (promoted from anonymous namespaces during 3.24.1 split)
struct CapiLoopLast {
    std::vector<meshioplusplus::PrimitiveRelationRecord> mRelations;
    std::vector<meshioplusplus::PrimitiveRelation> mUnmet;
    std::vector<meshioplusplus::FitCadIterateRound> mRounds;
    std::vector<meshioplusplus::RecognizedHole> mHoles;
    std::vector<meshioplusplus::HolePattern> mHolePatterns;
};
struct CapiMeshCadState {
    std::vector<meshioplusplus::MeshCadFaceRecord> mFaces;
    std::string mWarnings;
    std::array<std::int64_t, meshioplusplus::kMeshCadAngleBins> mHistogram{};
    std::vector<meshioplusplus::MeshCadCorner> mCorners;
    meshioplusplus::MeshCadSizeReport mSizes;
    meshioplusplus::MeshCadSurfaceExtrasReport mExtras;
};

meshioplusplus::ReadOptions capi_read_options(const mio_read_opts* pOpts);
mio_status write_opts_to_cxx(const mio_write_opts& rOpts, meshioplusplus::WriteOptions& rOut);
void capi_index_brep(mio_format_info& rHandle);
std::vector<std::uint8_t> capi_frozen_mask(const mio_mesh* pMesh, const int64_t* pFrozen,
                                           int64_t numFrozen, const char* pOp);
meshioplusplus::MmgParameters capi_mmg_params(const mio_mesh* pMesh, const mio_mmg_params& rIn,
                                              const char* pOp);
void capi_mmg_report(const meshioplusplus::MmgReport& rR, mio_mmg_report* pOut);
meshioplusplus::AdaptVolumeOptions capi_adapt_volume_options(const mio_mesh* pMesh,
                                                             const mio_adapt_volume_opts* pOpts);
void capi_adapt_volume_report(const meshioplusplus::AdaptVolumeResult& rR,
                              mio_adapt_volume_report& rOut);
std::string& capi_step_elements_warnings();
CapiLoopLast& capi_loop_last();
meshioplusplus::RefinePatchesOptions capi_refine_patches_options(
    const mio_refine_patches_opts& rOpts);
CapiMeshCadState& capi_mesh_cad_state();
const char* capi_tet_name(const std::string& rName);
void capi_fi_join(const std::vector<std::string>& rFrom, std::string& rInto);

}  // namespace meshioplusplus::capi

#endif  // MESHIOPLUSPLUS_C_API_INTERNAL_HPP
