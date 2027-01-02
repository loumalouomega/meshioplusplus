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
// The plugin's half of the C plugin contract. See c_plugin.hpp.

// System includes
#include <array>
#include <cstring>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "c_plugin.hpp"
#include "detail/plugin_mesh.hpp"

namespace meshioplusplus::providers {

namespace {

/// The host's allocator, the same for every plugin of a process.
detail::PluginAllocFn g_alloc = nullptr;

/// The provider behind a callback's `user_data`.
template <class T>
const T& exported(void* pUser) {
    return *static_cast<const T*>(pUser);
}

/// Keeps @p Provider for the life of the process and fills what every kind has.
template <class TStruct, class T>
TStruct export_common(const mio_plugin_host& rHost, T Provider) {
    g_alloc = rHost.alloc;
    const T* const p_kept = new T(std::move(Provider));  // never freed: a plugin stays loaded
    TStruct out{};
    out.struct_size = sizeof(out);
    out.name = p_kept->mName.c_str();
    out.version = p_kept->mVersion.c_str();
    out.user_data = const_cast<T*>(p_kept);
    return out;
}

template <std::size_t N, class T>
std::vector<std::array<T, N>> import_rows(std::int64_t Count, const T* pValues) {
    std::vector<std::array<T, N>> out(static_cast<std::size_t>(Count));
    if (!out.empty())
        std::memcpy(out.data(), pValues, out.size() * sizeof(out[0]));
    return out;
}

template <std::size_t N, class T>
void export_rows(const std::vector<std::array<T, N>>& rRows, std::int64_t& rCount, T*& rpValues) {
    rpValues = detail::plugin_copy(rRows.empty() ? nullptr : rRows.front().data(), N * rRows.size(),
                                   g_alloc);
    rCount = static_cast<std::int64_t>(rRows.size());
}

std::vector<std::string> import_names(std::int64_t Count, const char* const* pNames) {
    return {pNames, pNames + Count};
}

MmgParameters import_params(const mio_plugin_remesh_params& rIn) {
    MmgParameters out;
    out.mHmin = rIn.hmin;
    out.mHmax = rIn.hmax;
    out.mHausd = rIn.hausd;
    out.mHgrad = rIn.hgrad;
    out.mHgradreq = rIn.hgradreq;
    out.mAngleDetection = rIn.angle_detection;
    out.mOptim = rIn.optim != 0;
    out.mNoInsert = rIn.no_insert != 0;
    out.mNoSwap = rIn.no_swap != 0;
    out.mNoMove = rIn.no_move != 0;
    out.mNoSurf = rIn.no_surf != 0;
    out.mNreg = rIn.nreg != 0;
    out.mOpnbdy = rIn.opnbdy != 0;
    out.mVerbose = rIn.verbose;
    out.mMem = rIn.mem_mb;
    out.mFrozen.assign(rIn.frozen, rIn.frozen + rIn.num_frozen);
    out.mRequired = import_names(rIn.num_required, rIn.required);
    for (std::int64_t i = 0; i < rIn.num_local; ++i) {
        const auto& r_local = *MIO_PLUGIN_AT(const mio_plugin_local_size, rIn.local, i);
        out.mLocal.push_back({r_local.region, r_local.hmin, r_local.hmax, r_local.hausd});
    }
    return out;
}

void export_report(const MmgReport& rIn, mio_plugin_remesh_report& rOut) {
    rOut.low_failure = rIn.mStatus == MmgStatus::LowFailure;
    rOut.num_elements_in = rIn.mNumElementsIn;
    rOut.num_elements_out = rIn.mNumElementsOut;
    rOut.library = detail::plugin_copy(rIn.mLibrary, g_alloc);
    std::string warnings;
    for (const std::string& r_warning : rIn.mWarnings)
        warnings += r_warning + "\n";
    rOut.warnings = detail::plugin_copy(warnings, g_alloc);
}

// The callbacks. Each is a C function: no exception leaves plugin_call.

ViewerOptions import_view_opts(const mio_plugin_view_opts& rOpts) {
    ViewerOptions options;
    options.mKind = rOpts.kind;
    options.mColorBy = rOpts.color_by;
    options.mName = rOpts.name;
    options.mWidth = rOpts.width;
    options.mHeight = rOpts.height;
    options.mTransparent = rOpts.transparent != 0;
    return options;
}

extern "C" {

std::int32_t mio_export_tet(void* pUser, const mio_plugin_tet_request* pIn,
                            mio_plugin_tet_result* pOut, char* pError, std::size_t ErrorSize) {
    return detail::plugin_call(pError, ErrorSize, [&] {
        TetMeshRegionRequest request;
        request.mPoints = import_rows<3>(pIn->num_points, pIn->points);
        request.mTriangles = import_rows<3>(pIn->num_triangles, pIn->triangles);
        request.mMaxSize = pIn->max_size;
        request.mGrading = pIn->grading;
        request.mOptimizeSteps = pIn->optimize_steps;
        const TetMeshRegionResult result = exported<TetMesherProvider>(pUser).mMeshRegion(request);
        export_rows(result.mPoints, pOut->num_points, pOut->points);
        export_rows(result.mTets, pOut->num_tets, pOut->tets);
        pOut->boundary_preserved = result.mBoundaryPreserved;
    });
}

std::int32_t mio_export_quad(void* pUser, const mio_plugin_quad_request* pIn,
                             mio_plugin_quad_result* pOut, char* pError, std::size_t ErrorSize) {
    return detail::plugin_call(pError, ErrorSize, [&] {
        QuadRemeshRequest request;
        request.mPoints = import_rows<3>(pIn->num_points, pIn->points);
        request.mTriangles = import_rows<3>(pIn->num_triangles, pIn->triangles);
        request.mTargetFaces = pIn->target_faces;
        request.mSharp = pIn->sharp != 0;
        request.mBoundary = pIn->boundary != 0;
        request.mAdaptive = pIn->adaptive != 0;
        request.mDominant = pIn->dominant != 0;
        request.mSeed = pIn->seed;
        const QuadRemeshResult result = exported<QuadRemesherProvider>(pUser).mRemesh(request);
        export_rows(result.mPoints, pOut->num_points, pOut->points);
        export_rows(result.mQuads, pOut->num_quads, pOut->quads);
        export_rows(result.mTriangles, pOut->num_triangles, pOut->triangles);
    });
}

std::int32_t mio_export_partition(void* pUser, const mio_plugin_graph_request* pIn,
                                  std::int64_t* pParts, char* pError, std::size_t ErrorSize) {
    return detail::plugin_call(pError, ErrorSize, [&] {
        GraphPartitionerRequest request;
        request.mpXadj = pIn->row_offsets;
        request.mpAdjncy = pIn->neighbours;
        request.mNumVertices = static_cast<std::size_t>(pIn->num_vertices);
        request.mNParts = pIn->num_parts;
        request.mImbalance = pIn->imbalance;
        request.mMode = pIn->mode;
        request.mSeed = pIn->seed;
        request.mpWeights = pIn->weights;
        const auto parts = exported<GraphPartitionerProvider>(pUser).mPartition(request);
        if (parts.size() != request.mNumVertices)
            throw std::runtime_error("the partitioner returned " + std::to_string(parts.size()) +
                                     " parts for " + std::to_string(request.mNumVertices) +
                                     " vertices");
        std::copy(parts.begin(), parts.end(), pParts);
    });
}

std::int32_t mio_export_boolean(void* pUser, const mio_plugin_boolean_request* pIn,
                                mio_plugin_surface* pOut, char* pError, std::size_t ErrorSize) {
    return detail::plugin_call(pError, ErrorSize, [&] {
        BooleanRequest request;
        request.mOp = pIn->op;
        request.mPointsA = import_rows<3>(pIn->num_points_a, pIn->points_a);
        request.mTrianglesA = import_rows<3>(pIn->num_triangles_a, pIn->triangles_a);
        request.mPointsB = import_rows<3>(pIn->num_points_b, pIn->points_b);
        request.mTrianglesB = import_rows<3>(pIn->num_triangles_b, pIn->triangles_b);
        const BooleanReply result = exported<BooleanProvider>(pUser).mBoolean(request);
        export_rows(result.mPoints, pOut->num_points, pOut->points);
        export_rows(result.mTriangles, pOut->num_triangles, pOut->triangles);
    });
}

std::int32_t mio_export_crs(void* pUser, const char* pSource, const char* pTarget,
                            std::int64_t NumPoints, double* pPoints, char* pError,
                            std::size_t ErrorSize) {
    return detail::plugin_call(pError, ErrorSize, [&] {
        const auto points = exported<CrsProvider>(pUser).mTransform(
            {pSource, pTarget, import_rows<3>(NumPoints, static_cast<const double*>(pPoints))});
        if (points.size() != static_cast<std::size_t>(NumPoints))
            throw std::runtime_error("the transformation lost points");
        if (!points.empty())
            std::memcpy(pPoints, points.data(), points.size() * sizeof(points[0]));
    });
}

std::int32_t mio_export_adapt(void* pUser, const mio_plugin_mesh* pMesh,
                              const mio_plugin_remesh_params* pParams,
                              const mio_plugin_adapt_opts* pOpts, mio_plugin_mesh* pOut,
                              mio_plugin_remesh_report* pReport, char* pError,
                              std::size_t ErrorSize) {
    return detail::plugin_call(pError, ErrorSize, [&] {
        AdaptOptions options;
        options.mParameters = import_params(*pParams);
        options.mHsiz = pOpts->hsiz;
        options.mSize = pOpts->size;
        options.mMetric = pOpts->metric;
        const AdaptResult result =
            exported<RemesherProvider>(pUser).mAdapt(detail::mesh_from_plugin(*pMesh), options);
        export_report(result.mReport, *pReport);
        detail::mesh_to_plugin(result.mMesh, g_alloc, *pOut);
    });
}

std::int32_t mio_export_levelset(void* pUser, const mio_plugin_mesh* pMesh,
                                 const mio_plugin_remesh_params* pParams,
                                 const mio_plugin_levelset_opts* pOpts, mio_plugin_mesh* pOut,
                                 mio_plugin_remesh_report* pReport, char* pError,
                                 std::size_t ErrorSize) {
    return detail::plugin_call(pError, ErrorSize, [&] {
        DiscretizeLevelsetOptions options;
        options.mParameters = import_params(*pParams);
        options.mLevelSet = pOpts->level_set;
        options.mIsovalue = pOpts->isovalue;
        options.mRemoveSmallComponents = pOpts->remove_small_components;
        for (std::int64_t i = 0; i < pOpts->num_materials; ++i) {
            const auto& r_in = *MIO_PLUGIN_AT(const mio_plugin_material, pOpts->materials, i);
            options.mMaterials.push_back(
                {r_in.ref, r_in.split != 0, r_in.ref_inside, r_in.ref_outside});
        }
        const DiscretizeLevelsetResult result =
            exported<RemesherProvider>(pUser).mDiscretizeLevelset(detail::mesh_from_plugin(*pMesh),
                                                                  options);
        export_report(result.mReport, *pReport);
        detail::mesh_to_plugin(result.mMesh, g_alloc, *pOut);
    });
}

std::int32_t mio_export_domain(void* pUser, const mio_plugin_mesh* pMesh,
                               const mio_plugin_remesh_params* pParams,
                               const mio_plugin_domain_opts* pOpts, mio_plugin_mesh* pOut,
                               mio_plugin_remesh_report* pReport, char* pError,
                               std::size_t ErrorSize) {
    return detail::plugin_call(pError, ErrorSize, [&] {
        MeshDomainOptions options;
        options.mParameters = import_params(*pParams);
        options.mHsiz = pOpts->hsiz;
        options.mSize = pOpts->size;
        options.mHoles.assign(pOpts->holes, pOpts->holes + 2 * pOpts->num_holes);
        const MeshDomainResult result = exported<RemesherProvider>(pUser).mMeshDomain(
            detail::mesh_from_plugin(*pMesh), options);
        export_report(result.mReport, *pReport);
        pReport->num_subdomains = result.mNumSubdomains;
        pReport->num_holes = result.mNumHoles;
        detail::mesh_to_plugin(result.mMesh, g_alloc, *pOut);
    });
}

std::int32_t mio_export_move(void* pUser, const mio_plugin_mesh* pMesh,
                             const mio_plugin_remesh_params* pParams,
                             const mio_plugin_move_opts* pOpts, mio_plugin_mesh* pOut,
                             mio_plugin_remesh_report* pReport, char* pError,
                             std::size_t ErrorSize) {
    return detail::plugin_call(pError, ErrorSize, [&] {
        MoveOptions options;
        options.mParameters = import_params(*pParams);
        options.mDisplacement = pOpts->displacement;
        options.mMoving = import_names(pOpts->num_moving, pOpts->moving);
        options.mLagrangian = pOpts->lagrangian;
        const AdaptResult result =
            exported<RemesherProvider>(pUser).mMove(detail::mesh_from_plugin(*pMesh), options);
        export_report(result.mReport, *pReport);
        detail::mesh_to_plugin(result.mMesh, g_alloc, *pOut);
    });
}

std::int32_t mio_export_vdb_read(void* pUser, const char* pPath, mio_plugin_mesh* pOut,
                                 char* pError, std::size_t ErrorSize) {
    return detail::plugin_call(pError, ErrorSize, [&] {
        detail::mesh_to_plugin(exported<OpenVdbProvider>(pUser).mRead(pPath), g_alloc, *pOut);
    });
}

std::int32_t mio_export_vdb_write(void* pUser, const char* pPath, const mio_plugin_mesh* pMesh,
                                  char* pError, std::size_t ErrorSize) {
    return detail::plugin_call(pError, ErrorSize, [&] {
        exported<OpenVdbProvider>(pUser).mWrite(pPath, detail::mesh_from_plugin(*pMesh));
    });
}

std::int32_t mio_export_view(void* pUser, const mio_plugin_mesh* pMesh,
                             const mio_plugin_view_opts* pOpts, char* pError,
                             std::size_t ErrorSize) {
    return detail::plugin_call(pError, ErrorSize, [&] {
        exported<ViewerProvider>(pUser).mView(detail::mesh_from_plugin(*pMesh),
                                              import_view_opts(*pOpts));
    });
}

std::int32_t mio_export_screenshot(void* pUser, const mio_plugin_mesh* pMesh,
                                   const mio_plugin_view_opts* pOpts, const char* pPath,
                                   char* pError, std::size_t ErrorSize) {
    return detail::plugin_call(pError, ErrorSize, [&] {
        exported<ViewerProvider>(pUser).mScreenshot(detail::mesh_from_plugin(*pMesh),
                                                    import_view_opts(*pOpts), pPath);
    });
}

}  // extern "C"

}  // namespace

std::int32_t export_provider(const mio_plugin_host& rHost, TetMesherProvider Provider,
                             bool IsDefault) {
    const bool keeps = Provider.mKeepsBoundary;
    auto out = export_common<mio_plugin_tet_mesher>(rHost, std::move(Provider));
    out.keeps_boundary = keeps;
    out.is_default = IsDefault;
    out.mesh_region = mio_export_tet;
    return rHost.register_tet_mesher(&out);
}

std::int32_t export_provider(const mio_plugin_host& rHost, QuadRemesherProvider Provider) {
    auto out = export_common<mio_plugin_quad_remesher>(rHost, std::move(Provider));
    out.remesh = mio_export_quad;
    return rHost.register_quad_remesher(&out);
}

std::int32_t export_provider(const mio_plugin_host& rHost, GraphPartitionerProvider Provider) {
    auto out = export_common<mio_plugin_graph_partitioner>(rHost, std::move(Provider));
    out.partition = mio_export_partition;
    return rHost.register_graph_partitioner(&out);
}

std::int32_t export_provider(const mio_plugin_host& rHost, BooleanProvider Provider) {
    auto out = export_common<mio_plugin_boolean>(rHost, std::move(Provider));
    out.compute = mio_export_boolean;
    return rHost.register_boolean(&out);
}

std::int32_t export_provider(const mio_plugin_host& rHost, CrsProvider Provider) {
    auto out = export_common<mio_plugin_crs>(rHost, std::move(Provider));
    out.transform = mio_export_crs;
    return rHost.register_crs(&out);
}

std::int32_t export_provider(const mio_plugin_host& rHost, RemesherProvider Provider) {
    const bool elas = Provider.mElas;
    const int bits = Provider.mIndexBits;
    auto out = export_common<mio_plugin_remesher>(rHost, std::move(Provider));
    out.index_bits = bits;
    out.adapt = mio_export_adapt;
    out.discretize_levelset = mio_export_levelset;
    out.mesh_domain = mio_export_domain;
    out.move = elas ? mio_export_move : nullptr;
    return rHost.register_remesher(&out);
}

std::int32_t export_provider(const mio_plugin_host& rHost, OpenVdbProvider Provider) {
    auto out = export_common<mio_plugin_openvdb>(rHost, std::move(Provider));
    out.read = mio_export_vdb_read;
    out.write = mio_export_vdb_write;
    return rHost.register_openvdb(&out);
}

std::int32_t export_provider(const mio_plugin_host& rHost, ViewerProvider Provider) {
    const bool draws = static_cast<bool>(Provider.mScreenshot);
    auto out = export_common<mio_plugin_viewer>(rHost, std::move(Provider));
    out.view = mio_export_view;
    out.screenshot = draws ? mio_export_screenshot : nullptr;
    return rHost.register_viewer(&out);
}

}  // namespace meshioplusplus::providers
