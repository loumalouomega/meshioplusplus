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
#include "c_api_internal.hpp"

using namespace meshioplusplus::capi;

extern "C" {
/* ------------------------------------------------------------------ */
/* Mesh operations                                                     */
/* ------------------------------------------------------------------ */

mio_mesh* mio_extract_surface(const mio_mesh* mesh, int record_parent_ids) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        return new mio_mesh{meshioplusplus::extract_surface(mesh->mMesh, record_parent_ids != 0)};
    });
}

mio_mesh* mio_extract_skin(const mio_mesh* mesh, int linearize) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        return new mio_mesh{meshioplusplus::extract_skin(mesh->mMesh, linearize != 0)};
    });
}

mio_mesh* mio_attach_quality(const mio_mesh* mesh) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        return new mio_mesh{meshioplusplus::attach_quality(mesh->mMesh)};
    });
}

mio_mesh* mio_merge(const mio_mesh* const* meshes, int64_t count, int weld, double atol,
                    int source_tag, int data_policy, int drop_duplicate_cells) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!meshes || count < 1)
            throw meshioplusplus::ReadError("meshio++: need at least one input mesh");
        std::vector<const meshioplusplus::Mesh*> ptrs;
        ptrs.reserve(static_cast<std::size_t>(count));
        for (int64_t i = 0; i < count; ++i) {
            if (!meshes[i])
                throw meshioplusplus::ReadError("meshio++: input mesh is NULL");
            ptrs.push_back(&meshes[i]->mMesh);
        }
        meshioplusplus::MergeOptions opts;
        opts.weld = weld != 0;
        opts.atol = atol;
        opts.source_tag = source_tag != 0;
        opts.drop_duplicate_cells = drop_duplicate_cells != 0;
        opts.data_policy = (data_policy == 1) ? meshioplusplus::MergeDataPolicy::Fill
                                              : meshioplusplus::MergeDataPolicy::Intersection;
        return new mio_mesh{meshioplusplus::merge(ptrs, opts).mMesh};
    });
}

mio_mesh* mio_merge_partitions(const mio_mesh* const* pieces, int64_t count, int drop_ghosts,
                               // C API parameter names mirror the header
                               // NOLINTNEXTLINE(readability-identifier-naming)
                               int64_t* num_ghost_cells) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!pieces || count < 1)
            throw std::invalid_argument("meshio++: need at least one piece");
        std::vector<const meshioplusplus::Mesh*> ptrs;
        ptrs.reserve(static_cast<std::size_t>(count));
        for (int64_t i = 0; i < count; ++i) {
            capi_require(pieces[i], "meshio++: piece is NULL");
            ptrs.push_back(&pieces[i]->mMesh);
        }
        meshioplusplus::MergePartitionsOptions opts;
        opts.mDropGhosts = drop_ghosts != 0;
        meshioplusplus::MergePartitionsResult r = meshioplusplus::merge_partitions(ptrs, opts);
        if (num_ghost_cells)
            *num_ghost_cells = r.mNumGhostCells;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_mesh* mio_transform(const mio_mesh* mesh, const double* matrix, int rotate_vector_data) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        capi_require(matrix, "meshio++: matrix is NULL");
        meshioplusplus::AffineTransform xf = meshioplusplus::transform_from_matrix(matrix);
        return new mio_mesh{meshioplusplus::transform(mesh->mMesh, xf, rotate_vector_data != 0)};
    });
}

mio_mesh* mio_clean(const mio_mesh* mesh, int weld, double atol, int remove_orphans,
                    int drop_degenerate, int drop_duplicate_cells, int64_t* points_welded,
                    int64_t* points_removed_orphan, int64_t* cells_dropped_degenerate,
                    int64_t* cells_dropped_duplicate) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::CleanOptions opts;
        opts.weld = weld != 0;
        opts.atol = atol;
        opts.remove_orphans = remove_orphans != 0;
        opts.drop_degenerate = drop_degenerate != 0;
        opts.drop_duplicate_cells = drop_duplicate_cells != 0;
        meshioplusplus::CleanResult r = meshioplusplus::clean(mesh->mMesh, opts);
        if (points_welded)
            *points_welded = r.mPointsWelded;
        if (points_removed_orphan)
            *points_removed_orphan = r.mPointsRemovedOrphan;
        if (cells_dropped_degenerate)
            *cells_dropped_degenerate = r.mCellsDroppedDegenerate;
        if (cells_dropped_duplicate)
            *cells_dropped_duplicate = r.mCellsDroppedDuplicate;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

}  // extern "C"

namespace meshioplusplus::capi {

/// 0-based id list -> a per-point pin mask, range-checked against `pMesh`'s
/// own point count. `pFrozen == nullptr` (or `numFrozen <= 0`) means "no
/// extra pins", the empty-mask case every `mFrozen`-accepting options struct
/// treats as unset. Mirrors bindings/python/_core.cpp's identical id-list ->
/// mask conversion.
std::vector<std::uint8_t> capi_frozen_mask(const mio_mesh* pMesh, const int64_t* pFrozen,
                                           int64_t numFrozen, const char* pOp) {
    std::vector<std::uint8_t> mask;
    if (pFrozen == nullptr || numFrozen <= 0)
        return mask;
    const std::size_t num_points = pMesh->mMesh.NumPoints();
    mask.assign(num_points, 0);
    for (int64_t i = 0; i < numFrozen; ++i) {
        const int64_t id = pFrozen[i];
        if (id < 0 || static_cast<std::size_t>(id) >= num_points)
            throw meshioplusplus::ReadError(std::string("meshio++: ") + pOp + ": frozen node id " +
                                            std::to_string(id) + " is out of range");
        mask[static_cast<std::size_t>(id)] = 1;
    }
    return mask;
}

/// The shared MMG parameters of the C API (roadmap 3.2).
meshioplusplus::MmgParameters capi_mmg_params(const mio_mesh* pMesh, const mio_mmg_params& rIn,
                                              const char* pOp) {
    meshioplusplus::MmgParameters p;
    p.mHmin = rIn.hmin;
    p.mHmax = rIn.hmax;
    p.mHausd = rIn.hausd;
    p.mHgrad = rIn.hgrad;
    p.mHgradreq = rIn.hgradreq;
    p.mAngleDetection = rIn.angle_detection;
    p.mOptim = rIn.optim != 0;
    p.mNoInsert = rIn.noinsert != 0;
    p.mNoSwap = rIn.noswap != 0;
    p.mNoMove = rIn.nomove != 0;
    p.mNoSurf = rIn.nosurf != 0;
    p.mNreg = rIn.nreg != 0;
    p.mOpnbdy = rIn.opnbdy != 0;
    p.mVerbose = rIn.verbose;
    p.mMem = rIn.mem;
    p.mFrozen = capi_frozen_mask(pMesh, rIn.frozen, rIn.num_frozen, pOp);
    for (int64_t i = 0; rIn.required && i < rIn.num_required; ++i)
        if (rIn.required[i])
            p.mRequired.emplace_back(rIn.required[i]);
    for (int64_t i = 0; rIn.local && i < rIn.num_local; ++i) {
        if (!rIn.local[i].region)
            throw std::invalid_argument(std::string("meshio++: ") + pOp +
                                        ": a local parameter names no region");
        p.mLocal.push_back(
            {rIn.local[i].region, rIn.local[i].hmin, rIn.local[i].hmax, rIn.local[i].hausd});
    }
    return p;
}

void capi_mmg_report(const meshioplusplus::MmgReport& rR, mio_mmg_report* pOut) {
    if (!pOut)
        return;
    *pOut = mio_mmg_report{};
    pOut->status = static_cast<int32_t>(rR.mStatus);
    // Bounded, and the zeroed struct keeps the last byte as the terminator.
    std::memcpy(pOut->library, rR.mLibrary.data(),
                std::min(rR.mLibrary.size(), sizeof(pOut->library) - 1));
    pOut->num_points_in = rR.mNumPointsIn;
    pOut->num_points_out = rR.mNumPointsOut;
    pOut->num_elements_in = rR.mNumElementsIn;
    pOut->num_elements_out = rR.mNumElementsOut;
    pOut->quality_min = rR.mQuality.mMin;
    pOut->quality_mean = rR.mQuality.mMean;
    pOut->quality_max = rR.mQuality.mMax;
    for (std::size_t k = 0; k < 10; ++k)
        pOut->quality_histogram[k] = rR.mQuality.mHistogram[k];
    pOut->num_warnings = static_cast<int64_t>(rR.mWarnings.size());
}

static_assert(sizeof(mio_mmg_local) == 32, "C ABI: mio_mmg_local layout changed");
static_assert(sizeof(mio_mmg_params) == 168, "C ABI: mio_mmg_params layout changed");
static_assert(sizeof(mio_mmg_report) == 192, "C ABI: mio_mmg_report layout changed");
static_assert(sizeof(mio_adapt_opts) == 224, "C ABI: mio_adapt_opts layout changed");
static_assert(sizeof(mio_mmg_material) == 32, "C ABI: mio_mmg_material layout changed");
static_assert(sizeof(mio_discretize_levelset_opts) == 240,
              "C ABI: mio_discretize_levelset_opts layout changed");
static_assert(sizeof(mio_mesh_domain_opts) == 232, "C ABI: mio_mesh_domain_opts layout changed");
static_assert(sizeof(mio_move_opts) == 232, "C ABI: mio_move_opts layout changed");

mio_mesh* capi_smooth(const mio_mesh* pMesh, const meshioplusplus::SmoothOptions& rOptions,
                      int64_t* pNodesMoved, double* pMaxDisplacement, int64_t* pSkippedInversion) {
    capi_require(pMesh, "meshio++: mesh is NULL");
    meshioplusplus::SmoothResult r = meshioplusplus::smooth(pMesh->mMesh, rOptions);
    if (pNodesMoved)
        *pNodesMoved = r.mNumNodesMoved;
    if (pMaxDisplacement)
        *pMaxDisplacement = r.mMaxDisplacement;
    if (pSkippedInversion)
        *pSkippedInversion = r.mNumSkippedInversion;
    return new mio_mesh{std::move(r.mMesh)};
}

}  // namespace meshioplusplus::capi

extern "C" {

mio_mesh* mio_smooth(const mio_mesh* mesh, const char* method, int iterations, double lambda,
                     double mu, int fix_boundary, int preserve_features, double feature_angle,
                     int guard_inversion, int64_t* nodes_moved, double* max_displacement,
                     int64_t* skipped_inversion) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::SmoothOptions opts;
        // A negative lambda is the "this method's own default" sentinel and is
        // passed through unchanged.
        opts.mMethod = meshioplusplus::smooth_method_from_name(method ? method : "taubin");
        opts.mIterations = iterations;
        opts.mLambda = lambda;
        opts.mMu = mu;
        opts.mFixBoundary = fix_boundary != 0;
        opts.mPreserveFeatures = preserve_features != 0;
        opts.mFeatureAngleDeg = feature_angle;
        opts.mGuardInversion = guard_inversion != 0;
        return capi_smooth(mesh, opts, nodes_moved, max_displacement, skipped_inversion);
    });
}

void mio_smooth_opts_init(mio_smooth_opts* opts) {
    if (!opts)
        return;
    *opts = mio_smooth_opts{};
    opts->method = nullptr;  // "taubin"
    opts->iterations = 10;
    opts->lambda = -1.0;
    opts->mu = -0.34;
    opts->fix_boundary = 1;
    opts->preserve_features = 1;
    opts->feature_angle = 30.0;
    opts->guard_inversion = 1;
}

mio_mesh* mio_smooth_ex(const mio_mesh* mesh, const mio_smooth_opts* opts, int64_t* nodes_moved,
                        double* max_displacement, int64_t* skipped_inversion) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        mio_smooth_opts defaults;
        mio_smooth_opts_init(&defaults);
        const mio_smooth_opts& o = opts ? *opts : defaults;
        meshioplusplus::SmoothOptions options;
        options.mMethod = meshioplusplus::smooth_method_from_name(o.method ? o.method : "taubin");
        options.mIterations = o.iterations;
        options.mLambda = o.lambda;
        options.mMu = o.mu;
        options.mFixBoundary = o.fix_boundary != 0;
        options.mPreserveFeatures = o.preserve_features != 0;
        options.mFeatureAngleDeg = o.feature_angle;
        options.mGuardInversion = o.guard_inversion != 0;
        options.mFrozen = capi_frozen_mask(mesh, o.frozen, o.num_frozen, "smooth");
        return capi_smooth(mesh, options, nodes_moved, max_displacement, skipped_inversion);
    });
}

static_assert(sizeof(mio_smooth_opts) == 104, "mio_smooth_opts grew outside its reserved tail");

mio_mesh* mio_optimize_volume(const mio_mesh* mesh, int max_iterations, int relocate, int flip,
                              int preserve_boundary, double min_improvement, int64_t* num_flips,
                              int64_t* num_23_flips, int64_t* num_32_flips,
                              int64_t* num_vertices_moved, int64_t* num_tets,
                              double* min_quality_before, double* min_quality_after) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::OptimizeVolumeOptions opts;
        opts.mMaxIterations = max_iterations;
        opts.mRelocate = relocate != 0;
        opts.mFlip = flip != 0;
        opts.mPreserveBoundary = preserve_boundary != 0;
        opts.mMinImprovement = min_improvement;
        meshioplusplus::OptimizeVolumeResult r = meshioplusplus::optimize_volume(mesh->mMesh, opts);
        if (num_flips)
            *num_flips = r.mNumFlips;
        if (num_23_flips)
            *num_23_flips = r.mNum23Flips;
        if (num_32_flips)
            *num_32_flips = r.mNum32Flips;
        if (num_vertices_moved)
            *num_vertices_moved = r.mNumVerticesMoved;
        if (num_tets)
            *num_tets = r.mNumTets;
        if (min_quality_before)
            *min_quality_before = r.mMinQualityBefore;
        if (min_quality_after)
            *min_quality_after = r.mMinQualityAfter;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

static_assert(sizeof(mio_optimize_volume_opts) == 96,
              "mio_optimize_volume_opts grew outside its reserved tail");
static_assert(sizeof(mio_optimize_volume_report) == 128,
              "mio_optimize_volume_report grew outside its reserved tail");
static_assert(static_cast<int>(meshioplusplus::OptimizeVolumeObjective::Energy) ==
                  MIO_OPTIMIZE_VOLUME_ENERGY,
              "mio_optimize_volume_objective must match OptimizeVolumeObjective");

void mio_optimize_volume_opts_init(mio_optimize_volume_opts* opts) {
    if (!opts)
        return;
    *opts = mio_optimize_volume_opts{};
    opts->max_iterations = 10;
    opts->relocate = 1;
    opts->flip = 1;
    opts->preserve_boundary = 1;
    opts->min_improvement = 1e-6;
    opts->objective = MIO_OPTIMIZE_VOLUME_WORST;
    opts->max_ring_size = 7;
    opts->improve_below = 20.0;
}

mio_mesh* mio_optimize_volume_ex(const mio_mesh* mesh, const mio_optimize_volume_opts* opts,
                                 mio_optimize_volume_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        mio_optimize_volume_opts defaults;
        mio_optimize_volume_opts_init(&defaults);
        const mio_optimize_volume_opts& o = opts ? *opts : defaults;
        if (o.objective != MIO_OPTIMIZE_VOLUME_WORST && o.objective != MIO_OPTIMIZE_VOLUME_ENERGY) {
            fail(MIO_ERR_INVALID_ARG, "meshio++: optimize_volume: unknown objective");
            return nullptr;
        }
        meshioplusplus::OptimizeVolumeOptions options;
        options.mMaxIterations = o.max_iterations;
        options.mRelocate = o.relocate != 0;
        options.mFlip = o.flip != 0;
        options.mPreserveBoundary = o.preserve_boundary != 0;
        options.mMinImprovement = o.min_improvement;
        options.mObjective = static_cast<meshioplusplus::OptimizeVolumeObjective>(o.objective);
        options.mMaxRingSize = o.max_ring_size;
        options.mInsertVertices = o.insert_vertices != 0;
        options.mReconnect = o.reconnect != 0;
        options.mImproveBelow = o.improve_below;
        meshioplusplus::OptimizeVolumeResult r =
            meshioplusplus::optimize_volume(mesh->mMesh, options);
        if (report) {
            *report = mio_optimize_volume_report{};
            report->num_flips = r.mNumFlips;
            report->num_23_flips = r.mNum23Flips;
            report->num_32_flips = r.mNum32Flips;
            report->num_edge_removals = r.mNumEdgeRemovals;
            report->num_multi_face_removals = r.mNumMultiFaceRemovals;
            report->num_vertices_moved = r.mNumVerticesMoved;
            report->num_worst_smoothed = r.mNumWorstSmoothed;
            report->num_inserted = r.mNumInserted;
            report->num_reconnected = r.mNumReconnected;
            report->num_tets = r.mNumTets;
            report->min_quality_before = r.mMinQualityBefore;
            report->min_quality_after = r.mMinQualityAfter;
            report->min_dihedral_before = r.mMinDihedralBefore;
            report->min_dihedral_after = r.mMinDihedralAfter;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

static_assert(sizeof(mio_adapt_volume_opts) == 216,
              "mio_adapt_volume_opts grew outside its reserved tail");
static_assert(offsetof(mio_adapt_volume_opts, size_array) == 72 &&
                  offsetof(mio_adapt_volume_opts, hausd_relative) == 112 &&
                  offsetof(mio_adapt_volume_opts, boundary_sizing) == 152 &&
                  offsetof(mio_adapt_volume_opts, insert_vertices) == 160 &&
                  offsetof(mio_adapt_volume_opts, reserved) == 176,
              "mio_adapt_volume_opts layout changed");
static_assert(sizeof(mio_adapt_volume_report) == 320,
              "mio_adapt_volume_report grew outside its reserved tail");
static_assert(static_cast<int>(meshioplusplus::AdaptVolumeQuality::Amips) ==
                      MIO_ADAPT_VOLUME_AMIPS &&
                  static_cast<int>(meshioplusplus::AdaptVolumeQuality::MeanRatio) ==
                      MIO_ADAPT_VOLUME_MEAN_RATIO,
              "mio_adapt_volume_quality must match AdaptVolumeQuality");

void mio_adapt_volume_opts_init(mio_adapt_volume_opts* opts) {
    if (!opts)
        return;
    *opts = mio_adapt_volume_opts{};
    const meshioplusplus::AdaptVolumeOptions d;
    opts->hmin = d.mHmin;
    opts->hmax = d.mHmax;
    opts->hgrad = d.mHgrad;
    opts->hausd = d.mHausd;
    opts->feature_angle = d.mFeatureAngle;
    opts->corner_angle = d.mCornerAngle;
    opts->max_normal_deviation = d.mMaxNormalDeviation;
    opts->quality_min = d.mQualityMin;
    opts->target_min_dihedral = d.mTargetMinDihedral;
    opts->improve_below = d.mImproveBelow;
    opts->preserve_features = 1;
    opts->quality_metric = MIO_ADAPT_VOLUME_MIN_DIHEDRAL;
    opts->max_iterations = d.mMaxIterations;
    opts->collapse = 1;
    opts->split = 1;
    opts->swap = 1;
    opts->smooth = 1;
}

}  // extern "C"

namespace meshioplusplus::capi {

/// The core options of a flat mio_adapt_volume_opts (NULL: the defaults).
meshioplusplus::AdaptVolumeOptions capi_adapt_volume_options(const mio_mesh* pMesh,
                                                             const mio_adapt_volume_opts* pOpts) {
    mio_adapt_volume_opts defaults;
    mio_adapt_volume_opts_init(&defaults);
    const mio_adapt_volume_opts& o = pOpts ? *pOpts : defaults;
    if (o.quality_metric < MIO_ADAPT_VOLUME_MIN_DIHEDRAL ||
        o.quality_metric > MIO_ADAPT_VOLUME_AMIPS)
        throw std::invalid_argument("meshio++: adapt_volume: unknown quality_metric");
    meshioplusplus::AdaptVolumeOptions options;
    options.mHmin = o.hmin;
    options.mHmax = o.hmax;
    options.mHgrad = o.hgrad;
    options.mHausd = o.hausd;
    options.mHausdRelative = o.hausd_relative != 0;
    if (o.size_array)
        options.mSizeArray = o.size_array;
    options.mCurvatureSizing = o.curvature_sizing != 0;
    options.mFeatureAngle = o.feature_angle;
    options.mCornerAngle = o.corner_angle;
    options.mMaxNormalDeviation = o.max_normal_deviation;
    options.mPreserveBoundary = o.preserve_boundary != 0;
    options.mPreserveFeatures = o.preserve_features != 0;
    options.mQualityMetric = static_cast<meshioplusplus::AdaptVolumeQuality>(o.quality_metric);
    options.mQualityMin = o.quality_min;
    options.mMaxIterations = o.max_iterations;
    options.mTargetMinDihedral = o.target_min_dihedral;
    options.mInsertVertices = o.insert_vertices != 0;
    options.mReconnect = o.reconnect != 0;
    options.mImproveBelow = o.improve_below;
    if (!pMesh && o.frozen && o.num_frozen > 0)
        throw std::invalid_argument(
            "meshio++: octree_mesh: adapt.frozen names points of a mesh that does not exist yet");
    if (pMesh)
        options.mFrozen = capi_frozen_mask(pMesh, o.frozen, o.num_frozen, "adapt_volume");
    for (int64_t i = 0; i < o.num_material_arrays && o.material_arrays; ++i)
        if (o.material_arrays[i])
            options.mMaterialArrays.emplace_back(o.material_arrays[i]);
    options.mEnableCollapse = o.collapse != 0;
    options.mEnableSplit = o.split != 0;
    options.mEnableSwap = o.swap != 0;
    options.mEnableSmooth = o.smooth != 0;
    if (o.boundary_sizing != MIO_ADAPT_VOLUME_SIZING_INPUT &&
        o.boundary_sizing != MIO_ADAPT_VOLUME_SIZING_GEOMETRY)
        throw std::invalid_argument("meshio++: adapt_volume: unknown boundary_sizing");
    options.mBoundarySizing =
        static_cast<meshioplusplus::AdaptVolumeBoundarySizing>(o.boundary_sizing);
    return options;
}

void capi_adapt_volume_report(const meshioplusplus::AdaptVolumeResult& rR,
                              mio_adapt_volume_report& rOut) {
    rOut = mio_adapt_volume_report{};
    rOut.num_tets_before = rR.mNumTetsBefore;
    rOut.num_tets_after = rR.mNumTetsAfter;
    rOut.num_points_before = rR.mNumPointsBefore;
    rOut.num_points_after = rR.mNumPointsAfter;
    rOut.num_collapsed = rR.mNumCollapsed;
    rOut.num_split = rR.mNumSplit;
    rOut.num_swapped = rR.mNumSwapped;
    rOut.num_smoothed = rR.mNumSmoothed;
    rOut.num_rejected_by_link = rR.mNumRejectedByLink;
    rOut.num_rejected_by_inversion = rR.mNumRejectedByInversion;
    rOut.num_rejected_by_quality = rR.mNumRejectedByQuality;
    rOut.num_rejected_by_length = rR.mNumRejectedByLength;
    rOut.num_rejected_by_class = rR.mNumRejectedByClass;
    rOut.num_rejected_by_hausdorff = rR.mNumRejectedByHausdorff;
    rOut.num_rejected_by_normal = rR.mNumRejectedByNormal;
    rOut.num_corners = rR.mNumCorners;
    rOut.num_ridge_vertices = rR.mNumRidgeVertices;
    rOut.num_chains = rR.mNumChains;
    rOut.num_patches = rR.mNumPatches;
    rOut.iterations = rR.mIterations;
    rOut.min_dihedral_before = rR.mMinDihedralBefore;
    rOut.min_dihedral_after = rR.mMinDihedralAfter;
    rOut.max_dihedral_before = rR.mMaxDihedralBefore;
    rOut.max_dihedral_after = rR.mMaxDihedralAfter;
    rOut.mean_quality_before = rR.mMeanQualityBefore;
    rOut.mean_quality_after = rR.mMeanQualityAfter;
    rOut.max_boundary_deviation = rR.mMaxBoundaryDeviation;
    rOut.hmin = rR.mHmin;
    rOut.hmax = rR.mHmax;
    rOut.hausd = rR.mHausd;
    rOut.volume_before = rR.mVolumeBefore;
    rOut.volume_after = rR.mVolumeAfter;
    rOut.num_inserted = rR.mNumInserted;
    rOut.num_reconnected = rR.mNumReconnected;
}

}  // namespace meshioplusplus::capi

extern "C" {

mio_mesh* mio_adapt_volume(const mio_mesh* mesh, const mio_adapt_volume_opts* opts,
                           mio_adapt_volume_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        const meshioplusplus::AdaptVolumeOptions options = capi_adapt_volume_options(mesh, opts);
        meshioplusplus::AdaptVolumeResult r = meshioplusplus::adapt_volume(mesh->mMesh, options);
        if (report)
            capi_adapt_volume_report(r, *report);
        return new mio_mesh{std::move(r.mMesh)};
    });
}

static_assert(sizeof(mio_adapt_surface_opts) == 208 &&
                  offsetof(mio_adapt_surface_opts, size_array) == 64 &&
                  offsetof(mio_adapt_surface_opts, sizing) == 104 &&
                  offsetof(mio_adapt_surface_opts, reserved) == 144,
              "mio_adapt_surface_opts layout changed");
static_assert(sizeof(mio_adapt_surface_report) == 352 &&
                  offsetof(mio_adapt_surface_report, min_angle_before) == 184 &&
                  offsetof(mio_adapt_surface_report, reserved) == 288,
              "mio_adapt_surface_report layout changed");
static_assert(static_cast<int>(meshioplusplus::AdaptSurfaceSizing::Input) ==
                  MIO_ADAPT_SURFACE_SIZING_INPUT,
              "mio_adapt_surface_sizing must match AdaptSurfaceSizing");

void mio_adapt_surface_opts_init(mio_adapt_surface_opts* opts) {
    if (!opts)
        return;
    *opts = mio_adapt_surface_opts{};
    const meshioplusplus::AdaptSurfaceOptions d;
    opts->hmin = d.mHmin;
    opts->hmax = d.mHmax;
    opts->hgrad = d.mHgrad;
    opts->hausd = d.mHausd;
    opts->min_angle = d.mMinAngle;
    opts->feature_angle = d.mFeatureAngle;
    opts->corner_angle = d.mCornerAngle;
    opts->max_normal_deviation = d.mMaxNormalDeviation;
    opts->sizing = static_cast<std::int32_t>(d.mSizing);
    opts->preserve_features = 1;
    opts->max_iterations = d.mMaxIterations;
    opts->collapse = 1;
    opts->split = 1;
    opts->swap = 1;
    opts->smooth = 1;
}

mio_mesh* mio_adapt_surface(const mio_mesh* mesh, const mio_adapt_surface_opts* opts,
                            mio_adapt_surface_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        mio_adapt_surface_opts defaults;
        mio_adapt_surface_opts_init(&defaults);
        const mio_adapt_surface_opts& o = opts ? *opts : defaults;
        meshioplusplus::AdaptSurfaceOptions options;
        options.mHmin = o.hmin;
        options.mHmax = o.hmax;
        options.mHgrad = o.hgrad;
        options.mHausd = o.hausd;
        options.mMinAngle = o.min_angle;
        options.mFeatureAngle = o.feature_angle;
        options.mCornerAngle = o.corner_angle;
        options.mMaxNormalDeviation = o.max_normal_deviation;
        options.mHausdRelative = o.hausd_relative != 0;
        if (o.size_array)
            options.mSizeArray = o.size_array;
        options.mSizing = capi_checked_enum<meshioplusplus::AdaptSurfaceSizing>(
            o.sizing, MIO_ADAPT_SURFACE_SIZING_INPUT, "adapt_surface", "sizing");
        options.mPreserveBoundary = o.preserve_boundary != 0;
        options.mPreserveFeatures = o.preserve_features != 0;
        options.mMaxIterations = o.max_iterations;
        options.mFrozen = capi_frozen_mask(mesh, o.frozen, o.num_frozen, "adapt_surface");
        for (int64_t i = 0; i < o.num_material_arrays && o.material_arrays; ++i)
            if (o.material_arrays[i])
                options.mMaterialArrays.emplace_back(o.material_arrays[i]);
        options.mEnableCollapse = o.collapse != 0;
        options.mEnableSplit = o.split != 0;
        options.mEnableSwap = o.swap != 0;
        options.mEnableSmooth = o.smooth != 0;
        options.mAvoidIntersections = o.avoid_intersections != 0;
        meshioplusplus::AdaptSurfaceResult r = meshioplusplus::adapt_surface(mesh->mMesh, options);
        if (report) {
            *report = mio_adapt_surface_report{};
            report->num_triangles_before = r.mNumTrianglesBefore;
            report->num_triangles_after = r.mNumTrianglesAfter;
            report->num_points_before = r.mNumPointsBefore;
            report->num_points_after = r.mNumPointsAfter;
            report->num_collapsed = r.mNumCollapsed;
            report->num_split = r.mNumSplit;
            report->num_swapped = r.mNumSwapped;
            report->num_smoothed = r.mNumSmoothed;
            report->num_rejected_by_link = r.mNumRejectedByLink;
            report->num_rejected_by_inversion = r.mNumRejectedByInversion;
            report->num_rejected_by_quality = r.mNumRejectedByQuality;
            report->num_rejected_by_length = r.mNumRejectedByLength;
            report->num_rejected_by_class = r.mNumRejectedByClass;
            report->num_rejected_by_hausdorff = r.mNumRejectedByHausdorff;
            report->num_rejected_by_normal = r.mNumRejectedByNormal;
            report->num_below_min_angle = r.mNumBelowMinAngle;
            report->num_below_at_sharp_corners = r.mNumBelowAtSharpCorners;
            report->num_corners = r.mNumCorners;
            report->num_ridge_vertices = r.mNumRidgeVertices;
            report->num_chains = r.mNumChains;
            report->num_patches = r.mNumPatches;
            report->iterations = r.mIterations;
            report->min_angle_before = r.mMinAngleBefore;
            report->min_angle_after = r.mMinAngleAfter;
            report->max_angle_before = r.mMaxAngleBefore;
            report->max_angle_after = r.mMaxAngleAfter;
            report->mean_min_angle_before = r.mMeanMinAngleBefore;
            report->mean_min_angle_after = r.mMeanMinAngleAfter;
            report->max_deviation = r.mMaxDeviation;
            report->hmin = r.mHmin;
            report->hmax = r.mHmax;
            report->hausd = r.mHausd;
            report->area_before = r.mAreaBefore;
            report->area_after = r.mAreaAfter;
            report->num_rejected_by_intersection = r.mNumRejectedByIntersection;
            report->num_warnings = static_cast<std::int64_t>(r.mWarnings.size());
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_mesh* mio_undo_green(const mio_mesh* coarse, const mio_mesh* fine, int64_t* num_groups_undone,
                         int64_t* num_cells_removed) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(coarse, "meshio++: coarse mesh is NULL");
        capi_require(fine, "meshio++: fine mesh is NULL");
        meshioplusplus::UndoGreenResult r = meshioplusplus::undo_green(coarse->mMesh, fine->mMesh);
        if (num_groups_undone)
            *num_groups_undone = r.mNumGroupsUndone;
        if (num_cells_removed)
            *num_cells_removed = r.mNumCellsRemoved;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_mesh* mio_undo_green_fine(const mio_mesh* fine, int64_t* num_groups_undone,
                              int64_t* num_cells_removed) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(fine, "meshio++: fine mesh is NULL");
        meshioplusplus::UndoGreenResult r = meshioplusplus::undo_green(fine->mMesh);
        if (num_groups_undone)
            *num_groups_undone = r.mNumGroupsUndone;
        if (num_cells_removed)
            *num_cells_removed = r.mNumCellsRemoved;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_mesh* mio_interpolate(const mio_mesh* source, const mio_mesh* target, const char* method,
                          const char* const* arrays, int64_t arrays_count, int extrapolate,
                          double default_value, const char* on_conflict) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(source, "meshio++: source mesh is NULL");
        capi_require(target, "meshio++: target mesh is NULL");
        meshioplusplus::InterpolateOptions opts;
        opts.mMethod = meshioplusplus::interpolate_method_from_name(method ? method : "nearest");
        // NULL or a non-positive count means "every source point_data array"
        // (deliberately laxer than data_name_list — empty-means-all is the
        // core's own convention for this option).
        if (arrays && arrays_count > 0) {
            opts.mArrays.reserve(static_cast<std::size_t>(arrays_count));
            for (int64_t i = 0; i < arrays_count; ++i) {
                if (!arrays[i])
                    throw meshioplusplus::ReadError("meshio++: arrays[" + std::to_string(i) +
                                                    "] is NULL");
                opts.mArrays.emplace_back(arrays[i]);
            }
        }
        opts.mExtrapolate = extrapolate != 0;
        opts.mDefaultValue = default_value;
        opts.mOnConflict =
            meshioplusplus::interpolate_conflict_from_name(on_conflict ? on_conflict : "error");
        return new mio_mesh{meshioplusplus::interpolate(source->mMesh, target->mMesh, opts)};
    });
}

mio_mesh* mio_conservative_interpolate(const mio_mesh* source, const mio_mesh* target,
                                       const char* const* arrays, int64_t arrays_count,
                                       double default_value, const char* on_conflict) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(source, "meshio++: source mesh is NULL");
        capi_require(target, "meshio++: target mesh is NULL");
        meshioplusplus::ConservativeInterpolateOptions opts;
        // NULL or a non-positive count means "every source point_data and
        // cell_data array" (the interpolate convention, extended: there is
        // one algorithm regardless of location here).
        if (arrays && arrays_count > 0) {
            opts.mArrays.reserve(static_cast<std::size_t>(arrays_count));
            for (int64_t i = 0; i < arrays_count; ++i) {
                if (!arrays[i])
                    throw meshioplusplus::ReadError("meshio++: arrays[" + std::to_string(i) +
                                                    "] is NULL");
                opts.mArrays.emplace_back(arrays[i]);
            }
        }
        opts.mDefaultValue = default_value;
        opts.mOnConflict = meshioplusplus::conservative_interpolate_conflict_from_name(
            on_conflict ? on_conflict : "error");
        return new mio_mesh{
            meshioplusplus::conservative_interpolate(source->mMesh, target->mMesh, opts)};
    });
}

mio_mesh* mio_slice(const mio_mesh* mesh, const double* origin, const double* normal,
                    int record_parent_ids) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh || !origin || !normal)
            throw meshioplusplus::ReadError("meshio++: mesh/origin/normal is NULL");
        meshioplusplus::SliceOptions opts;
        opts.mOrigin = {origin[0], origin[1], origin[2]};
        opts.mNormal = {normal[0], normal[1], normal[2]};
        opts.mRecordParentIds = record_parent_ids != 0;
        return new mio_mesh{meshioplusplus::slice(mesh->mMesh, opts)};
    });
}

mio_mesh* mio_slice_ex(const mio_mesh* mesh, const double* origin, const double* normal,
                       int record_parent_ids, int chain, double min_length) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh || !origin || !normal)
            throw std::invalid_argument("meshio++: mesh/origin/normal is NULL");
        meshioplusplus::SliceOptions opts;
        opts.mOrigin = {origin[0], origin[1], origin[2]};
        opts.mNormal = {normal[0], normal[1], normal[2]};
        opts.mRecordParentIds = record_parent_ids != 0;
        opts.mChain = chain != 0;
        opts.mMinLength = min_length;
        return new mio_mesh{meshioplusplus::slice(mesh->mMesh, opts)};
    });
}

}  // extern "C"

namespace meshioplusplus::capi {

struct CapiFitCurvesLast {
    std::vector<meshioplusplus::SketchPiece> mPieces;
    std::vector<std::array<double, 16>> mFrames;
    std::string mWarnings;
};
CapiFitCurvesLast& capi_fit_curves_last() {
    thread_local CapiFitCurvesLast last;
    return last;
}
std::string& capi_silhouette_warnings() {
    thread_local std::string last;
    return last;
}
std::string& capi_clip_warnings() {
    thread_local std::string last;
    return last;
}
std::string& capi_offset_warnings() {
    thread_local std::string last;
    return last;
}
std::string& capi_step_elements_warnings() {
    thread_local std::string last;
    return last;
}
struct CapiMeasureLast {
    std::string mReport;
    std::string mWarnings;
};
CapiMeasureLast& capi_measure_last() {
    thread_local CapiMeasureLast last;
    return last;
}
// Roadmap 7.7: what the last constrain_primitives and fit_cad_iterate of
// this thread reported, for their indexed getters.

CapiLoopLast& capi_loop_last() {
    thread_local CapiLoopLast last;
    return last;
}

}  // namespace meshioplusplus::capi

extern "C" {

static_assert(sizeof(mio_fit_curves_opts) == 88, "mio_fit_curves_opts layout");
static_assert(sizeof(mio_fit_curves_report) == 96, "mio_fit_curves_report layout");
static_assert(sizeof(mio_sketch_piece) == 104, "mio_sketch_piece layout");

void mio_fit_curves_opts_init(mio_fit_curves_opts* opts) {
    if (!opts)
        return;
    *opts = mio_fit_curves_opts{};
    opts->min_arc_points = 4;
    opts->min_arc_sweep = 5.0;
}

mio_mesh* mio_fit_curves(const mio_mesh* sections, const mio_fit_curves_opts* opts,
                         mio_fit_curves_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_fit_curves_last() = CapiFitCurvesLast{};
        capi_require(sections, "meshio++: fit_curves: sections is NULL");
        mio_fit_curves_opts o;
        mio_fit_curves_opts_init(&o);
        if (opts)
            o = *opts;
        meshioplusplus::FitCurvesOptions options;
        options.mTolerance = o.tolerance;
        options.mSnapAngleDeg = o.snap_angle;
        options.mNormal = {o.normal[0], o.normal[1], o.normal[2]};
        options.mMinArcPoints = o.min_arc_points;
        options.mMinArcSweepDeg = o.min_arc_sweep;
        meshioplusplus::FitCurvesResult r = meshioplusplus::fit_curves(sections->mMesh, options);
        CapiFitCurvesLast& last = capi_fit_curves_last();
        last.mPieces = r.mPieces;
        last.mFrames = r.mFrames;
        for (const std::string& w : r.mWarnings)
            last.mWarnings += (last.mWarnings.empty() ? "" : "\n") + w;
        if (report) {
            *report = mio_fit_curves_report{};
            report->num_pieces = static_cast<int64_t>(r.mPieces.size());
            report->num_lines = r.mNumLines;
            report->num_arcs = r.mNumArcs;
            report->num_circles = r.mNumCircles;
            report->num_frames = static_cast<int64_t>(r.mFrames.size());
            report->max_residual = r.mMaxResidual;
            report->tolerance = r.mTolerance;
            report->num_warnings = static_cast<int64_t>(r.mWarnings.size());
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_status mio_fit_curves_piece(int64_t index, mio_sketch_piece* piece) {
    return guarded([&]() -> mio_status {
        const auto& pieces = capi_fit_curves_last().mPieces;
        if (!piece || index < 0 || static_cast<std::size_t>(index) >= pieces.size())
            return fail(MIO_ERR_INVALID_ARG, "meshio++: fit_curves: piece index out of range");
        const meshioplusplus::SketchPiece& p = pieces[static_cast<std::size_t>(index)];
        *piece = mio_sketch_piece{};
        piece->type = static_cast<int32_t>(p.mType);
        for (std::size_t k = 0; k < 2; ++k) {
            piece->start[k] = p.mStart[k];
            piece->end[k] = p.mEnd[k];
            piece->centre[k] = p.mCentre[k];
        }
        piece->radius = p.mRadius;
        piece->sweep = p.mSweepDeg;
        piece->residual = p.mResidual;
        piece->num_points = p.mNumPoints;
        piece->chain = p.mChain;
        piece->frame = p.mFrame;
        return MIO_OK;
    });
}

mio_status mio_fit_curves_frame(int64_t index, double frame[16]) {
    return guarded([&]() -> mio_status {
        const auto& frames = capi_fit_curves_last().mFrames;
        if (!frame || index < 0 || static_cast<std::size_t>(index) >= frames.size())
            return fail(MIO_ERR_INVALID_ARG, "meshio++: fit_curves: frame index out of range");
        std::copy(frames[static_cast<std::size_t>(index)].begin(),
                  frames[static_cast<std::size_t>(index)].end(), frame);
        return MIO_OK;
    });
}

int64_t mio_fit_curves_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_fit_curves_last().mWarnings, buf, buflen);
    });
}

static_assert(sizeof(mio_silhouette_opts) == 104, "mio_silhouette_opts layout");
static_assert(sizeof(mio_silhouette_report) == 104, "mio_silhouette_report layout");

void mio_silhouette_opts_init(mio_silhouette_opts* opts) {
    if (!opts)
        return;
    *opts = mio_silhouette_opts{};
    opts->normal[2] = 1.0;
    opts->round_angle = 180.0;
    opts->arc_segments = 64;
    opts->merge_tolerance = 1e-9;
}

mio_mesh* mio_silhouette(const mio_mesh* mesh, const mio_silhouette_opts* opts,
                         mio_silhouette_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_silhouette_warnings().clear();
        capi_require(mesh, "meshio++: silhouette: mesh is NULL");
        mio_silhouette_opts o;
        mio_silhouette_opts_init(&o);
        if (opts)
            o = *opts;
        meshioplusplus::SilhouetteOptions options;
        options.mNormal = {o.normal[0], o.normal[1], o.normal[2]};
        options.mClearance = o.clearance;
        options.mRoundAngleDeg = o.round_angle;
        options.mArcSegments = o.arc_segments;
        options.mExtrude = o.extrude != 0;
        options.mMergeTolerance = o.merge_tolerance;
        if (o.region != nullptr)
            options.mRegion = o.region;
        meshioplusplus::SilhouetteResult r = meshioplusplus::silhouette(mesh->mMesh, options);
        for (const std::string& w : r.mWarnings)
            capi_silhouette_warnings() += (capi_silhouette_warnings().empty() ? "" : "\n") + w;
        if (report) {
            *report = mio_silhouette_report{};
            report->num_loops = r.mNumLoops;
            report->num_outer = r.mNumOuter;
            report->num_holes = r.mNumHoles;
            report->num_triangles = r.mNumTriangles;
            report->area = r.mArea;
            report->perimeter = r.mPerimeter;
            report->min_height = r.mMinHeight;
            report->max_height = r.mMaxHeight;
            report->num_warnings = static_cast<int64_t>(r.mWarnings.size());
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_silhouette_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_silhouette_warnings(), buf, buflen);
    });
}

static_assert(sizeof(mio_clip_report) == 72, "mio_clip_report layout");

mio_mesh* mio_clip(const mio_mesh* mesh, const double origin[3], const double normal[3],
                   int32_t keep_below, int32_t cap, mio_clip_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_clip_warnings().clear();
        capi_require(mesh, "meshio++: clip: mesh is NULL");
        capi_require(origin, "meshio++: clip: origin is NULL");
        capi_require(normal, "meshio++: clip: normal is NULL");
        meshioplusplus::ClipOptions o;
        o.mOrigin = {origin[0], origin[1], origin[2]};
        o.mNormal = {normal[0], normal[1], normal[2]};
        o.mKeepBelow = keep_below != 0;
        o.mCap = cap != 0;
        meshioplusplus::ClipResult r = meshioplusplus::clip(mesh->mMesh, o);
        for (const std::string& w : r.mWarnings)
            capi_clip_warnings() += (capi_clip_warnings().empty() ? "" : "\n") + w;
        if (report) {
            *report = mio_clip_report{};
            report->num_kept = r.mNumKept;
            report->num_split = r.mNumSplit;
            report->num_cap_triangles = r.mNumCapTriangles;
            report->num_loops = r.mNumLoops;
            report->num_open_chains = r.mNumOpenChains;
            report->num_warnings = static_cast<int64_t>(r.mWarnings.size());
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_clip_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_clip_warnings(), buf, buflen);
    });
}

static_assert(sizeof(mio_offset_report) == 64, "mio_offset_report layout");
static_assert(offsetof(mio_offset_report, max_move) == 32, "mio_offset_report layout");

}  // extern "C"

namespace {
// The shared tail of mio_offset_surface, mio_thicken and mio_hollow.
mio_mesh* capi_offset_done(meshioplusplus::OffsetSurfaceResult& rR, mio_offset_report* pReport) {
    for (const std::string& w : rR.mWarnings)
        capi_offset_warnings() += (capi_offset_warnings().empty() ? "" : "\n") + w;
    if (pReport) {
        *pReport = mio_offset_report{};
        pReport->num_not_visible = rR.mNumNotVisible;
        pReport->num_clamped = rR.mNumClamped;
        pReport->num_folded = rR.mNumFolded;
        pReport->num_rim_quads = rR.mNumRimQuads;
        pReport->max_move = rR.mMaxMove;
        pReport->num_warnings = static_cast<int64_t>(rR.mWarnings.size());
    }
    return new mio_mesh{std::move(rR.mMesh)};
}
}  // namespace

extern "C" {

mio_mesh* mio_offset_surface(const mio_mesh* mesh, double distance, int32_t smooth_iterations,
                             mio_offset_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_offset_warnings().clear();
        capi_require(mesh, "meshio++: offset_surface: mesh is NULL");
        meshioplusplus::OffsetSurfaceResult r =
            meshioplusplus::offset_surface(mesh->mMesh, {distance, smooth_iterations});
        return capi_offset_done(r, report);
    });
}

mio_mesh* mio_thicken(const mio_mesh* mesh, double thickness, int32_t side,
                      int32_t smooth_iterations, mio_offset_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_offset_warnings().clear();
        capi_require(mesh, "meshio++: thicken: mesh is NULL");
        if (side < MIO_THICKEN_INWARD || side > MIO_THICKEN_BOTH)
            throw std::invalid_argument("meshio++: thicken: side is 0 inward, 1 outward or 2 both");
        meshioplusplus::ThickenOptions o;
        o.mThickness = thickness;
        o.mSide = static_cast<meshioplusplus::ThickenSide>(side);
        o.mSmoothIterations = smooth_iterations;
        meshioplusplus::OffsetSurfaceResult r = meshioplusplus::thicken(mesh->mMesh, o);
        return capi_offset_done(r, report);
    });
}

mio_mesh* mio_hollow(const mio_mesh* mesh, double wall, int32_t smooth_iterations,
                     mio_offset_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_offset_warnings().clear();
        capi_require(mesh, "meshio++: hollow: mesh is NULL");
        meshioplusplus::OffsetSurfaceResult r =
            meshioplusplus::hollow(mesh->mMesh, wall, smooth_iterations);
        return capi_offset_done(r, report);
    });
}

int64_t mio_offset_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_offset_warnings(), buf, buflen);
    });
}

mio_mesh* mio_flip_normals(const mio_mesh* mesh, const char* region, int64_t* num_flipped) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: flip_normals: mesh is NULL");
        meshioplusplus::FlipNormalsResult r =
            meshioplusplus::flip_normals(mesh->mMesh, region ? std::string(region) : std::string());
        if (num_flipped)
            *num_flipped = r.mNumFlipped;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

static_assert(sizeof(mio_remove_islands_opts) == 64, "mio_remove_islands_opts layout");
static_assert(sizeof(mio_remove_islands_report) == 64, "mio_remove_islands_report layout");

void mio_remove_islands_opts_init(mio_remove_islands_opts* opts) {
    if (!opts)
        return;
    *opts = mio_remove_islands_opts{};
    opts->relative = 1;
    opts->min_diagonal = 0.01;
}

mio_mesh* mio_remove_islands(const mio_mesh* mesh, const mio_remove_islands_opts* opts,
                             mio_remove_islands_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: remove_islands: mesh is NULL");
        mio_remove_islands_opts o;
        mio_remove_islands_opts_init(&o);
        if (opts)
            o = *opts;
        meshioplusplus::RemoveIslandsOptions options;
        if (o.connectivity != 0 && o.connectivity != 1)
            throw std::invalid_argument("meshio++: remove_islands: connectivity is 0 or 1");
        options.mConnectivity = static_cast<meshioplusplus::IslandConnectivity>(o.connectivity);
        options.mRelative = o.relative != 0;
        options.mMinDiagonal = o.min_diagonal;
        options.mMinArea = o.min_area;
        options.mMinCells = o.min_cells;
        options.mDryRun = o.dry_run != 0;
        meshioplusplus::RemoveIslandsResult r =
            meshioplusplus::remove_islands(mesh->mMesh, options);
        if (report) {
            *report = mio_remove_islands_report{};
            report->num_components = r.mNumComponents;
            report->num_removed = r.mNumRemoved;
            report->num_cells_removed = r.mNumCellsRemoved;
            report->num_points_removed = r.mNumPointsRemoved;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

static_assert(sizeof(mio_measure_report) == 80, "mio_measure_report layout");

mio_mesh* mio_measure(const mio_mesh* mesh, const char* spec_json, mio_measure_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_measure_last() = CapiMeasureLast{};
        capi_require(mesh, "meshio++: measure: mesh is NULL");
        capi_require(spec_json, "meshio++: measure: spec_json is NULL");
        meshioplusplus::MeasureResult r = meshioplusplus::measure(mesh->mMesh, spec_json);
        CapiMeasureLast& last = capi_measure_last();
        last.mReport = r.mReportJson;
        for (const std::string& w : r.mWarnings)
            last.mWarnings += (last.mWarnings.empty() ? "" : "\n") + w;
        if (report) {
            *report = mio_measure_report{};
            report->num_elements = static_cast<int64_t>(r.mElements.size());
            report->num_dimensions = static_cast<int64_t>(r.mDimensions.size());
            report->num_tolerances = static_cast<int64_t>(r.mTolerances.size());
            report->num_fail = r.mNumFail;
            report->num_warnings = static_cast<int64_t>(r.mWarnings.size());
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_measure_report_json(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative report buffer length");
        return copy_string(capi_measure_last().mReport, buf, buflen);
    });
}

int64_t mio_measure_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_measure_last().mWarnings, buf, buflen);
    });
}

}  // extern "C"
