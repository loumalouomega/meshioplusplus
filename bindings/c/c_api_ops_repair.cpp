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
// The repair operations of the C API: each returns a new mesh and keeps its report
// for mio_repair_report_json.

// System includes
#include <cstddef>

// Project includes
#include "c_api_internal.hpp"
#include "meshioplusplus/operations/clean.hpp"
#include "meshioplusplus/operations/split_non_manifold.hpp"
#include "meshioplusplus/operations/fill_holes.hpp"
#include "meshioplusplus/operations/fix_cell_orientation.hpp"
#include "meshioplusplus/operations/stitch.hpp"
#include "meshioplusplus/operations/remove_degenerate_faces.hpp"
#include "meshioplusplus/operations/resolve_self_intersections.hpp"
#include "meshioplusplus/operations/wrap.hpp"
#include "meshioplusplus/operations/repair_ladder.hpp"

using namespace meshioplusplus::capi;

namespace {

/// The JSON report of this thread's last repair operation.
std::string& capi_repair_report() {
    thread_local std::string report;
    return report;
}

/// The options a caller passed, or the defaults of @p Init.
template <class TOpts, class TInit>
TOpts capi_repair_opts(const TOpts* pOpts, TInit Init) {
    if (pOpts)
        return *pOpts;
    TOpts out{};
    Init(&out);
    return out;
}

/// @p Count names of @p pNames; one that is NULL is refused.
std::vector<std::string> capi_repair_names(const char* const* pNames, std::int64_t Count,
                                           const char* pWhat) {
    std::vector<std::string> out;
    if (Count < 0 || (Count > 0 && !pNames))
        throw std::invalid_argument(std::string("meshio++: bad name list: ") + pWhat);
    for (std::int64_t i = 0; i < Count; ++i) {
        if (!pNames[i])
            throw std::invalid_argument(std::string("meshio++: a NULL name: ") + pWhat);
        out.emplace_back(pNames[i]);
    }
    return out;
}

meshioplusplus::RepairFillStyle capi_repair_style(int32_t Style) {
    if (Style < MIO_REPAIR_FILL_FAN || Style > MIO_REPAIR_FILL_CURVED)
        throw std::invalid_argument("meshio++: fill_style must be a mio_repair_fill_style");
    return static_cast<meshioplusplus::RepairFillStyle>(Style);
}

meshioplusplus::RepairFallback capi_repair_fallback(int32_t Fallback) {
    if (Fallback < MIO_REPAIR_FALLBACK_NONE || Fallback > MIO_REPAIR_FALLBACK_FULL)
        throw std::invalid_argument("meshio++: fallback must be a mio_repair_fallback");
    return static_cast<meshioplusplus::RepairFallback>(Fallback);
}

/// Run one repair operation and keep its report.
template <class TOperation>
mio_mesh* capi_repair_run(const mio_mesh* pMesh, const char* pWhat, TOperation Run) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_repair_report().clear();
        if (!pMesh)
            throw std::invalid_argument(std::string("meshio++: ") + pWhat + " is NULL");
        return Run(pMesh->mMesh);
    });
}

template <class TResult>
mio_mesh* capi_repair_done(TResult&& rR) {
    capi_repair_report() = meshioplusplus::repair_step_report_json(rR);
    return new mio_mesh{std::move(rR.mMesh)};
}

}  // namespace

static_assert(sizeof(mio_split_non_manifold_opts) == 48 &&
                  offsetof(mio_split_non_manifold_opts, reserved) == 16,
              "mio_split_non_manifold_opts layout");
static_assert(sizeof(mio_fill_holes_opts) == 104 && offsetof(mio_fill_holes_opts, reserved) == 72,
              "mio_fill_holes_opts layout");
static_assert(sizeof(mio_fix_cell_orientation_opts) == 48 &&
                  offsetof(mio_fix_cell_orientation_opts, reserved) == 16,
              "mio_fix_cell_orientation_opts layout");
static_assert(sizeof(mio_stitch_opts) == 56 && offsetof(mio_stitch_opts, reserved) == 24,
              "mio_stitch_opts layout");
static_assert(sizeof(mio_remove_degenerate_faces_opts) == 72 &&
                  offsetof(mio_remove_degenerate_faces_opts, reserved) == 40,
              "mio_remove_degenerate_faces_opts layout");
static_assert(sizeof(mio_resolve_self_intersections_opts) == 72 &&
                  offsetof(mio_resolve_self_intersections_opts, reserved) == 40,
              "mio_resolve_self_intersections_opts layout");
static_assert(sizeof(mio_wrap_opts) == 128 && offsetof(mio_wrap_opts, reserved) == 96,
              "mio_wrap_opts layout");
static_assert(sizeof(mio_repair_ladder_opts) == 192 &&
                  offsetof(mio_repair_ladder_opts, reserved) == 160,
              "mio_repair_ladder_opts layout");
static_assert(sizeof(mio_clean_opts) == 80 && sizeof(mio_clean_report) == 64,
              "mio_clean_ex layout");
static_assert(MIO_REPAIR_FILL_CURVED == static_cast<int>(meshioplusplus::RepairFillStyle::Curved),
              "mio_repair_fill_style values");

static_assert(MIO_REPAIR_FALLBACK_FULL == static_cast<int>(meshioplusplus::RepairFallback::Full),
              "mio_repair_fallback values");

extern "C" {

int64_t mio_repair_report_json(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative report buffer length");
        return copy_string(capi_repair_report(), buf, buflen);
    });
}

void mio_split_non_manifold_opts_init(mio_split_non_manifold_opts* opts) {
    if (!opts)
        return;
    const meshioplusplus::SplitNonManifoldOptions defaults;
    *opts = mio_split_non_manifold_opts{};
    opts->vertices = defaults.mVertices ? 1 : 0;
    opts->edges = defaults.mEdges ? 1 : 0;
    opts->record_parent_ids = defaults.mRecordParentIds ? 1 : 0;
}

mio_mesh* mio_split_non_manifold(const mio_mesh* mesh, const mio_split_non_manifold_opts* opts) {
    return capi_repair_run(
        mesh, "split_non_manifold: mesh", [&](const meshioplusplus::Mesh& rMesh) {
            const mio_split_non_manifold_opts o =
                capi_repair_opts(opts, &mio_split_non_manifold_opts_init);
            meshioplusplus::SplitNonManifoldOptions options;
            options.mVertices = o.vertices != 0;
            options.mEdges = o.edges != 0;
            options.mRecordParentIds = o.record_parent_ids != 0;
            return capi_repair_done(meshioplusplus::split_non_manifold(rMesh, options));
        });
}

void mio_fill_holes_opts_init(mio_fill_holes_opts* opts) {
    if (!opts)
        return;
    const meshioplusplus::FillHolesOptions defaults;
    *opts = mio_fill_holes_opts{};
    opts->max_hole_size = defaults.mMaxHoleSize;
    opts->density = defaults.mDensity;
    opts->fill_value = defaults.mFillValue;
    opts->max_hole_edges = defaults.mMaxHoleEdges;
    opts->relative = defaults.mRelative ? 1 : 0;
    opts->fill_style = static_cast<int32_t>(defaults.mFillStyle);
    opts->refine = defaults.mRefine ? 1 : 0;
    opts->record_parent_ids = defaults.mRecordParentIds ? 1 : 0;
}

mio_mesh* mio_fill_holes(const mio_mesh* mesh, const mio_fill_holes_opts* opts) {
    return capi_repair_run(mesh, "fill_holes: mesh", [&](const meshioplusplus::Mesh& rMesh) {
        const mio_fill_holes_opts o = capi_repair_opts(opts, &mio_fill_holes_opts_init);
        meshioplusplus::FillHolesOptions options;
        options.mKeepBoundaries = capi_repair_names(o.keep_boundaries, o.num_keep_boundaries,
                                                    "fill_holes: keep_boundaries");
        if (o.region_for_new_cells)
            options.mRegionForNewCells = o.region_for_new_cells;
        options.mMaxHoleSize = o.max_hole_size;
        options.mDensity = o.density;
        options.mFillValue = o.fill_value;
        options.mMaxHoleEdges = o.max_hole_edges;
        options.mRelative = o.relative != 0;
        options.mFillStyle = capi_repair_style(o.fill_style);
        options.mRefine = o.refine != 0;
        options.mRecordParentIds = o.record_parent_ids != 0;
        return capi_repair_done(meshioplusplus::fill_holes(rMesh, options));
    });
}

void mio_fix_cell_orientation_opts_init(mio_fix_cell_orientation_opts* opts) {
    if (!opts)
        return;
    const meshioplusplus::FixCellOrientationOptions defaults;
    *opts = mio_fix_cell_orientation_opts{};
}

mio_mesh* mio_fix_cell_orientation(const mio_mesh* mesh,
                                   const mio_fix_cell_orientation_opts* opts) {
    return capi_repair_run(
        mesh, "fix_cell_orientation: mesh", [&](const meshioplusplus::Mesh& rMesh) {
            const mio_fix_cell_orientation_opts o =
                capi_repair_opts(opts, &mio_fix_cell_orientation_opts_init);
            meshioplusplus::FixCellOrientationOptions options;
            options.mTypes = capi_repair_names(o.types, o.num_types, "fix_cell_orientation: types");
            return capi_repair_done(meshioplusplus::fix_cell_orientation(rMesh, options));
        });
}

void mio_stitch_opts_init(mio_stitch_opts* opts) {
    if (!opts)
        return;
    const meshioplusplus::StitchOptions defaults;
    *opts = mio_stitch_opts{};
    opts->tolerance = defaults.mTolerance;
    opts->relative = defaults.mRelative ? 1 : 0;
    opts->t_junctions = defaults.mTJunctions ? 1 : 0;
    opts->only_within_component = defaults.mOnlyWithinComponent ? 1 : 0;
    opts->record_parent_ids = defaults.mRecordParentIds ? 1 : 0;
}

mio_mesh* mio_stitch(const mio_mesh* mesh, const mio_stitch_opts* opts) {
    return capi_repair_run(mesh, "stitch: mesh", [&](const meshioplusplus::Mesh& rMesh) {
        const mio_stitch_opts o = capi_repair_opts(opts, &mio_stitch_opts_init);
        meshioplusplus::StitchOptions options;
        options.mTolerance = o.tolerance;
        options.mRelative = o.relative != 0;
        options.mTJunctions = o.t_junctions != 0;
        options.mOnlyWithinComponent = o.only_within_component != 0;
        options.mRecordParentIds = o.record_parent_ids != 0;
        return capi_repair_done(meshioplusplus::stitch(rMesh, options));
    });
}

void mio_remove_degenerate_faces_opts_init(mio_remove_degenerate_faces_opts* opts) {
    if (!opts)
        return;
    const meshioplusplus::RemoveDegenerateFacesOptions defaults;
    *opts = mio_remove_degenerate_faces_opts{};
    opts->needle_ratio = defaults.mNeedleRatio;
    opts->cap_angle = defaults.mCapAngle;
    opts->feature_angle = defaults.mFeatureAngle;
    opts->max_iterations = defaults.mMaxIterations;
    opts->preserve_boundary = defaults.mPreserveBoundary ? 1 : 0;
    opts->preserve_features = defaults.mPreserveFeatures ? 1 : 0;
    opts->record_parent_ids = defaults.mRecordParentIds ? 1 : 0;
}

mio_mesh* mio_remove_degenerate_faces(const mio_mesh* mesh,
                                      const mio_remove_degenerate_faces_opts* opts) {
    return capi_repair_run(
        mesh, "remove_degenerate_faces: mesh", [&](const meshioplusplus::Mesh& rMesh) {
            const mio_remove_degenerate_faces_opts o =
                capi_repair_opts(opts, &mio_remove_degenerate_faces_opts_init);
            meshioplusplus::RemoveDegenerateFacesOptions options;
            options.mNeedleRatio = o.needle_ratio;
            options.mCapAngle = o.cap_angle;
            options.mFeatureAngle = o.feature_angle;
            options.mMaxIterations = o.max_iterations;
            options.mPreserveBoundary = o.preserve_boundary != 0;
            options.mPreserveFeatures = o.preserve_features != 0;
            options.mRecordParentIds = o.record_parent_ids != 0;
            return capi_repair_done(meshioplusplus::remove_degenerate_faces(rMesh, options));
        });
}

void mio_resolve_self_intersections_opts_init(mio_resolve_self_intersections_opts* opts) {
    if (!opts)
        return;
    const meshioplusplus::ResolveSelfIntersectionsOptions defaults;
    *opts = mio_resolve_self_intersections_opts{};
    opts->fill_value = defaults.mFillValue;
    opts->max_hole_edges = defaults.mMaxHoleEdges;
    opts->ring = defaults.mRing;
    opts->max_iterations = defaults.mMaxIterations;
    opts->record_parent_ids = defaults.mRecordParentIds ? 1 : 0;
}

mio_mesh* mio_resolve_self_intersections(const mio_mesh* mesh,
                                         const mio_resolve_self_intersections_opts* opts) {
    return capi_repair_run(
        mesh, "resolve_self_intersections: mesh", [&](const meshioplusplus::Mesh& rMesh) {
            const mio_resolve_self_intersections_opts o =
                capi_repair_opts(opts, &mio_resolve_self_intersections_opts_init);
            meshioplusplus::ResolveSelfIntersectionsOptions options;
            if (o.region_for_new_cells)
                options.mRegionForNewCells = o.region_for_new_cells;
            options.mFillValue = o.fill_value;
            options.mMaxHoleEdges = o.max_hole_edges;
            options.mRing = o.ring;
            options.mMaxIterations = o.max_iterations;
            options.mRecordParentIds = o.record_parent_ids != 0;
            return capi_repair_done(meshioplusplus::resolve_self_intersections(rMesh, options));
        });
}

void mio_wrap_opts_init(mio_wrap_opts* opts) {
    if (!opts)
        return;
    const meshioplusplus::WrapOptions defaults;
    *opts = mio_wrap_opts{};
    opts->cell_size = defaults.mCellSize;
    opts->offset = defaults.mOffset;
    opts->isovalue = defaults.mIsovalue;
    opts->feature_angle = defaults.mFeatureAngle;
    opts->close_gaps = defaults.mCloseGaps;
    opts->max_hole_size = defaults.mMaxHoleSize;
    opts->max_cells = defaults.mMaxCells;
    opts->relative = defaults.mRelative ? 1 : 0;
    opts->project = defaults.mProject ? 1 : 0;
    opts->sharp_edges = defaults.mSharpEdges ? 1 : 0;
    opts->transfer_data = defaults.mTransferData ? 1 : 0;
    opts->local = defaults.mLocal ? 1 : 0;
    opts->rings = defaults.mRings;
}

mio_mesh* mio_wrap(const mio_mesh* mesh, const mio_wrap_opts* opts) {
    return capi_repair_run(mesh, "wrap: mesh", [&](const meshioplusplus::Mesh& rMesh) {
        const mio_wrap_opts o = capi_repair_opts(opts, &mio_wrap_opts_init);
        meshioplusplus::WrapOptions options;
        options.mKeepBoundaries =
            capi_repair_names(o.keep_boundaries, o.num_keep_boundaries, "wrap: keep_boundaries");
        options.mCellSize = o.cell_size;
        options.mOffset = o.offset;
        options.mIsovalue = o.isovalue;
        options.mFeatureAngle = o.feature_angle;
        options.mCloseGaps = o.close_gaps;
        options.mMaxHoleSize = o.max_hole_size;
        options.mMaxCells = o.max_cells;
        options.mRelative = o.relative != 0;
        options.mProject = o.project != 0;
        options.mSharpEdges = o.sharp_edges != 0;
        options.mTransferData = o.transfer_data != 0;
        options.mLocal = o.local != 0;
        options.mRings = o.rings;
        return capi_repair_done(meshioplusplus::wrap(rMesh, options));
    });
}

void mio_repair_ladder_opts_init(mio_repair_ladder_opts* opts) {
    if (!opts)
        return;
    const meshioplusplus::RepairLadderOptions defaults;
    *opts = mio_repair_ladder_opts{};
    opts->weld_tolerance = defaults.mWeldTolerance;
    opts->stitch_tolerance = defaults.mStitch.mTolerance;
    opts->max_hole_size = defaults.mFillHoles.mMaxHoleSize;
    opts->needle_ratio = defaults.mDegenerate.mNeedleRatio;
    opts->cap_angle = defaults.mDegenerate.mCapAngle;
    opts->feature_angle = defaults.mDegenerate.mFeatureAngle;
    opts->min_island_diagonal = defaults.mIslands.mMinDiagonal;
    opts->fill_value = defaults.mFillHoles.mFillValue;
    opts->fallback_cell_size = defaults.mWrap.mCellSize;
    opts->max_hole_edges = defaults.mFillHoles.mMaxHoleEdges;
    opts->max_rounds = defaults.mMaxRounds;
    opts->relative = defaults.mRelative ? 1 : 0;
    opts->check_intersections = defaults.mCheckIntersections ? 1 : 0;
    opts->resolve_self_intersections = defaults.mResolveSelfIntersections ? 1 : 0;
    opts->remove_islands = defaults.mRemoveIslands ? 1 : 0;
    opts->fill_style = static_cast<int32_t>(defaults.mFillHoles.mFillStyle);
    opts->ring = defaults.mIntersections.mRing;
    opts->record_parent_ids = defaults.mRecordParentIds ? 1 : 0;
    opts->fallback = static_cast<int32_t>(defaults.mFallback);
    opts->fallback_sharp_edges = defaults.mWrap.mSharpEdges ? 1 : 0;
}

mio_mesh* mio_repair_ladder(const mio_mesh* mesh, const mio_repair_ladder_opts* opts) {
    return capi_repair_run(mesh, "repair_ladder: mesh", [&](const meshioplusplus::Mesh& rMesh) {
        const mio_repair_ladder_opts o = capi_repair_opts(opts, &mio_repair_ladder_opts_init);
        meshioplusplus::RepairLadderOptions options;
        options.mSteps = capi_repair_names(o.steps, o.num_steps, "repair_ladder: steps");
        options.mFillHoles.mKeepBoundaries = capi_repair_names(
            o.keep_boundaries, o.num_keep_boundaries, "repair_ladder: keep_boundaries");
        if (o.region_for_new_cells)
            options.mFillHoles.mRegionForNewCells = o.region_for_new_cells;
        options.mWeldTolerance = o.weld_tolerance;
        options.mStitch.mTolerance = o.stitch_tolerance;
        options.mFillHoles.mMaxHoleSize = o.max_hole_size;
        options.mDegenerate.mNeedleRatio = o.needle_ratio;
        options.mDegenerate.mCapAngle = o.cap_angle;
        options.mDegenerate.mFeatureAngle = o.feature_angle;
        options.mIslands.mMinDiagonal = o.min_island_diagonal;
        options.mFillHoles.mFillValue = o.fill_value;
        options.mWrap.mCellSize = o.fallback_cell_size;
        options.mFillHoles.mMaxHoleEdges = o.max_hole_edges;
        options.mMaxRounds = o.max_rounds;
        options.mRelative = o.relative != 0;
        options.mCheckIntersections = o.check_intersections != 0;
        options.mResolveSelfIntersections = o.resolve_self_intersections != 0;
        options.mRemoveIslands = o.remove_islands != 0;
        options.mFillHoles.mFillStyle = capi_repair_style(o.fill_style);
        options.mIntersections.mRing = o.ring;
        options.mRecordParentIds = o.record_parent_ids != 0;
        options.mFallback = capi_repair_fallback(o.fallback);
        options.mWrap.mSharpEdges = o.fallback_sharp_edges != 0;
        meshioplusplus::RepairLadderResult r = meshioplusplus::repair_ladder(rMesh, options);
        capi_repair_report() = meshioplusplus::repair_ladder_report_json(r);
        return new mio_mesh{std::move(r.mMesh)};
    });
}

void mio_clean_opts_init(mio_clean_opts* opts) {
    if (!opts)
        return;
    const meshioplusplus::CleanOptions defaults;
    *opts = mio_clean_opts{};
    opts->atol = defaults.atol;
    opts->rtol = defaults.rtol;
    opts->degenerate_area = defaults.degenerate_area;
    opts->weld = defaults.weld ? 1 : 0;
    opts->remove_orphans = defaults.remove_orphans ? 1 : 0;
    opts->drop_degenerate = defaults.drop_degenerate ? 1 : 0;
    opts->drop_duplicate_cells = defaults.drop_duplicate_cells ? 1 : 0;
}

mio_mesh* mio_clean_ex(const mio_mesh* mesh, const mio_clean_opts* opts, mio_clean_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: clean: mesh is NULL");
        const mio_clean_opts o = capi_repair_opts(opts, &mio_clean_opts_init);
        meshioplusplus::CleanOptions options;
        options.atol = o.atol;
        options.rtol = o.rtol;
        options.degenerate_area = o.degenerate_area;
        options.weld = o.weld != 0;
        options.remove_orphans = o.remove_orphans != 0;
        options.drop_degenerate = o.drop_degenerate != 0;
        options.drop_duplicate_cells = o.drop_duplicate_cells != 0;
        options.point_data_merge = o.mean_point_data != 0 ? "mean" : "first";
        meshioplusplus::CleanResult r = meshioplusplus::clean(mesh->mMesh, options);
        if (report) {
            *report = mio_clean_report{};
            report->points_welded = r.mPointsWelded;
            report->points_removed_orphan = r.mPointsRemovedOrphan;
            report->cells_dropped_degenerate = r.mCellsDroppedDegenerate;
            report->cells_dropped_duplicate = r.mCellsDroppedDuplicate;
            report->weld_tolerance = r.mWeldTolerance;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

}  // extern "C"
