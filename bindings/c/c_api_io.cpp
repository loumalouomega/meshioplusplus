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

#include <numbers>

#include "meshioplusplus/types.hpp"

using namespace meshioplusplus::capi;

extern "C" {
/* ------------------------------------------------------------------------- */
/* Regular grids and signed distance                                         */
/* ------------------------------------------------------------------------- */

}  // extern "C"

namespace {

// The C enums duplicate the C++ ones across the ABI, so pin every value: drift
// becomes a compile error rather than a silently wrong argument (the
// mio_region_kind / mio_refine_compare pattern).
static_assert(static_cast<int>(meshioplusplus::VoxelFill::All) == MIO_VOXEL_ALL &&
                  static_cast<int>(meshioplusplus::VoxelFill::Surface) == MIO_VOXEL_SURFACE &&
                  static_cast<int>(meshioplusplus::VoxelFill::Inside) == MIO_VOXEL_INSIDE,
              "mio_voxel_fill drifted from VoxelFill");
static_assert(static_cast<int>(meshioplusplus::SdfSign::Unsigned) == MIO_SDF_UNSIGNED &&
                  static_cast<int>(meshioplusplus::SdfSign::Pseudonormal) == MIO_SDF_PSEUDONORMAL &&
                  static_cast<int>(meshioplusplus::SdfSign::WindingNumber) ==
                      MIO_SDF_WINDING_NUMBER,
              "mio_sdf_sign drifted from SdfSign");
static_assert(static_cast<int>(meshioplusplus::SdfPseudonormalWeight::Angle) ==
                      MIO_SDF_WEIGHT_ANGLE &&
                  static_cast<int>(meshioplusplus::SdfPseudonormalWeight::Area) ==
                      MIO_SDF_WEIGHT_AREA,
              "mio_sdf_weight drifted from SdfPseudonormalWeight");
static_assert(static_cast<int>(meshioplusplus::SdfLocation::Corner) == MIO_SDF_CORNER &&
                  static_cast<int>(meshioplusplus::SdfLocation::Center) == MIO_SDF_CENTER,
              "mio_sdf_location drifted from SdfLocation");
static_assert(static_cast<int>(meshioplusplus::SdfWatertightCheck::Off) == MIO_SDF_WATERTIGHT_OFF &&
                  static_cast<int>(meshioplusplus::SdfWatertightCheck::Warn) ==
                      MIO_SDF_WATERTIGHT_WARN &&
                  static_cast<int>(meshioplusplus::SdfWatertightCheck::Error) ==
                      MIO_SDF_WATERTIGHT_ERROR,
              "mio_sdf_watertight_check drifted from SdfWatertightCheck");

// The sizes are ABI: the Fortran and Julia mirrors of these structs hard-code
// them, and the Julia binding checks them at load. Pinning them here makes a
// field added outside the `reserved` tail a compile error rather than silent
// corruption.
//
// Note mio_voxel_opts carries `sign`/`watertight_check` as its OWN int32 fields
// rather than embedding a mio_sdf_opts. That is deliberate: the C++ VoxelOptions
// does embed SurfaceDistanceOptions by value, and doc/abi.md records that
// growing the inner struct is a Tier A break of the outer one. Not repeating
// that nesting across the ABI keeps the two independently extensible.
static_assert(sizeof(mio_sdf_opts) == 104, "mio_sdf_opts grew outside its reserved tail");
static_assert(sizeof(mio_voxel_opts) == 112, "mio_voxel_opts grew outside its reserved tail");
static_assert(sizeof(mio_gen_opts) == 160, "mio_gen_opts grew outside its reserved tail");
static_assert(offsetof(mio_gen_opts, num_twists) == 128 &&
                  offsetof(mio_gen_opts, complete) == 132 && offsetof(mio_gen_opts, ratio) == 136 &&
                  offsetof(mio_gen_opts, seed) == 144,
              "mio_gen_opts layout changed");
static_assert(sizeof(mio_octree_opts) == 176, "mio_octree_opts grew outside its reserved tail");
static_assert(sizeof(mio_octree_report) == 96, "mio_octree_report layout changed");
static_assert(sizeof(mio_octree_mesh_opts) == 304,
              "mio_octree_mesh_opts grew outside its reserved tail");
// ABI 45: post_adapt in place of reserved32, adapt at the front of the tail.
static_assert(offsetof(mio_octree_mesh_opts, post_adapt) == 268 &&
                  offsetof(mio_octree_mesh_opts, adapt) == 272,
              "mio_octree_mesh_opts layout changed");
static_assert(offsetof(mio_octree_mesh_opts, hex_grading) == 228 &&
                  offsetof(mio_octree_mesh_opts, zero_volume_factor) == 232 &&
                  offsetof(mio_octree_mesh_opts, volume_fix) == 264,
              "mio_octree_mesh_opts layout changed");
static_assert(static_cast<int>(meshioplusplus::OctreeMeshHexGrading::Graded) ==
                  MIO_OCTREE_MESH_HEX_GRADED,
              "mio_octree_mesh_hex_grading drifted from OctreeMeshHexGrading");
static_assert(sizeof(mio_octree_mesh_report) == 440, "mio_octree_mesh_report layout changed");
static_assert(offsetof(mio_octree_mesh_report, num_winding_skipped) == 328,
              "mio_octree_mesh_report layout changed");
static_assert(offsetof(mio_octree_mesh_report, num_gaps_skipped) == 344 &&
                  offsetof(mio_octree_mesh_report, num_collapsed) == 352 &&
                  offsetof(mio_octree_mesh_report, num_overlaps) == 368 &&
                  offsetof(mio_octree_mesh_report, num_caps_removed) == 376 &&
                  offsetof(mio_octree_mesh_report, num_untangled) == 400,
              "mio_octree_mesh_report layout changed");
static_assert(
    static_cast<int>(meshioplusplus::OctreeMeshOutput::Castellated) ==
            MIO_OCTREE_MESH_CASTELLATED &&
        static_cast<int>(meshioplusplus::OctreeMeshOutput::Tetra) == MIO_OCTREE_MESH_TET &&
        static_cast<int>(meshioplusplus::OctreeMeshOutput::Hexa) == MIO_OCTREE_MESH_HEX &&
        static_cast<int>(meshioplusplus::OctreeMeshConformity::Stuffing) ==
            MIO_OCTREE_MESH_STUFFING &&
        static_cast<int>(meshioplusplus::OctreeMeshConformity::Cleaving) ==
            MIO_OCTREE_MESH_CLEAVING &&
        static_cast<int>(meshioplusplus::OctreeMeshSkinGrading::Graded) == MIO_OCTREE_MESH_GRADED &&
        static_cast<int>(meshioplusplus::OctreeMeshSkinGrading::Uniform) ==
            MIO_OCTREE_MESH_UNIFORM &&
        static_cast<int>(meshioplusplus::OctreeMeshFill::All) == MIO_OCTREE_MESH_FILL_ALL &&
        static_cast<int>(meshioplusplus::OctreeMeshFill::Inside) == MIO_OCTREE_MESH_FILL_INSIDE &&
        static_cast<int>(meshioplusplus::OctreeMeshFill::Cover) == MIO_OCTREE_MESH_FILL_COVER,
    "mio_octree_mesh enums drifted from the core's");
static_assert(static_cast<int>(meshioplusplus::OctreeTransition::Hanging) == MIO_OCTREE_HANGING &&
                  static_cast<int>(meshioplusplus::OctreeTransition::Polyhedra) ==
                      MIO_OCTREE_POLYHEDRA &&
                  static_cast<int>(meshioplusplus::OctreeTransition::Templates) ==
                      MIO_OCTREE_TEMPLATES,
              "mio_octree_transition drifted from OctreeTransition");
static_assert(static_cast<int>(meshioplusplus::detail::PlanarPlane::Auto) == MIO_PLANE_AUTO &&
                  static_cast<int>(meshioplusplus::detail::PlanarPlane::XY) == MIO_PLANE_XY &&
                  static_cast<int>(meshioplusplus::detail::PlanarPlane::XZ) == MIO_PLANE_XZ &&
                  static_cast<int>(meshioplusplus::detail::PlanarPlane::YZ) == MIO_PLANE_YZ,
              "mio_planar_plane drifted from PlanarPlane");
static_assert(static_cast<int>(meshioplusplus::OctreeBalance::None) == MIO_OCTREE_BALANCE_NONE &&
                  static_cast<int>(meshioplusplus::OctreeBalance::Face) ==
                      MIO_OCTREE_BALANCE_FACE &&
                  static_cast<int>(meshioplusplus::OctreeBalance::Full) == MIO_OCTREE_BALANCE_FULL,
              "mio_octree_balance drifted from OctreeBalance");
static_assert(sizeof(mio_compute_sdf_opts) == 232,
              "mio_compute_sdf_opts grew outside its reserved tail");
static_assert(sizeof(mio_surface_quality) == 72,
              "mio_surface_quality grew outside its reserved tail");

/// Translate the flat option struct into the core's SurfaceDistanceOptions.
static meshioplusplus::SurfaceDistanceOptions capi_sdf_options(const mio_sdf_opts& rOpts) {
    meshioplusplus::SurfaceDistanceOptions options;
    options.mSign = capi_checked_enum<meshioplusplus::SdfSign>(rOpts.sign, MIO_SDF_WINDING_NUMBER,
                                                               "sdf", "sign");
    options.mWeight = capi_checked_enum<meshioplusplus::SdfPseudonormalWeight>(
        rOpts.weight, MIO_SDF_WEIGHT_AREA, "sdf", "weight");
    options.mLocation = capi_checked_enum<meshioplusplus::SdfLocation>(
        rOpts.location, MIO_SDF_CENTER, "sdf", "location");
    options.mWatertightCheck = capi_checked_enum<meshioplusplus::SdfWatertightCheck>(
        rOpts.watertight_check, MIO_SDF_WATERTIGHT_ERROR, "sdf", "watertight check");
    options.mBand = rOpts.band;
    options.mRecordClosestCell = rOpts.record_closest_cell != 0;
    options.mRecordInside = rOpts.record_inside != 0;
    if (rOpts.surface_region != nullptr)
        options.mSurfaceRegion = rOpts.surface_region;
    options.mGridCellSize = rOpts.grid_cell_size;
    options.mMaxWindingWork = rOpts.max_winding_work;
    return options;
}

/// Translate the flat option struct into the core's VoxelOptions.
static meshioplusplus::VoxelOptions capi_voxel_options(const mio_voxel_opts& rOpts) {
    meshioplusplus::VoxelOptions options;
    capi_grid_extent(options, rOpts);
    options.mFill = capi_checked_enum<meshioplusplus::VoxelFill>(rOpts.fill, MIO_VOXEL_INSIDE,
                                                                 "voxelize", "fill");
    options.mAttachOccupancy = rOpts.attach_occupancy != 0;
    options.mMaxCells = rOpts.max_cells;
    options.mDistance.mSign = capi_checked_enum<meshioplusplus::SdfSign>(
        rOpts.sign, MIO_SDF_WINDING_NUMBER, "voxelize", "sign");
    options.mDistance.mWatertightCheck = capi_checked_enum<meshioplusplus::SdfWatertightCheck>(
        rOpts.watertight_check, MIO_SDF_WATERTIGHT_ERROR, "voxelize", "watertight check");
    options.mPlane = capi_checked_enum<meshioplusplus::detail::PlanarPlane>(
        rOpts.plane, MIO_PLANE_YZ, "voxelize", "plane");
    return options;
}

/// Translate the flat option struct into the core's OctreeOptions.
static meshioplusplus::OctreeOptions capi_octree_options(const mio_octree_opts& rOpts) {
    meshioplusplus::OctreeOptions options;
    if (rOpts.root_cells != nullptr)
        options.mRootCells = std::array<std::int64_t, 3>{
            {rOpts.root_cells[0], rOpts.root_cells[1], rOpts.root_cells[2]}};
    capi_grid_bounds(options, rOpts);
    options.mSampleDistance = rOpts.sample_distance;
    options.mMinLevel = rOpts.min_level;
    options.mMaxLevel = rOpts.max_level;
    options.mDimension = rOpts.dimension;
    options.mMaxCells = rOpts.max_cells;
    options.mBalance = capi_checked_enum<meshioplusplus::OctreeBalance>(
        rOpts.balance, MIO_OCTREE_BALANCE_FULL, "octree", "balance");
    options.mFill = capi_checked_enum<meshioplusplus::VoxelFill>(rOpts.fill, MIO_VOXEL_INSIDE,
                                                                 "octree", "fill");
    options.mAttachDistance = rOpts.attach_distance != 0;
    options.mEvenOdd = rOpts.even_odd != 0;
    options.mDistance.mSign = capi_checked_enum<meshioplusplus::SdfSign>(
        rOpts.sign, MIO_SDF_WINDING_NUMBER, "octree", "sign");
    options.mDistance.mWatertightCheck = capi_checked_enum<meshioplusplus::SdfWatertightCheck>(
        rOpts.watertight_check, MIO_SDF_WATERTIGHT_ERROR, "octree", "watertight check");
    options.mTransition = capi_checked_enum<meshioplusplus::OctreeTransition>(
        rOpts.transition, MIO_OCTREE_TEMPLATES, "octree", "transition");
    options.mSnap = rOpts.snap != 0;
    options.mSurfaceLevel = rOpts.surface_level;
    options.mCurvatureThreshold = rOpts.curvature_threshold;
    options.mFeatureAngle = rOpts.feature_angle;
    if (rOpts.size_array != nullptr)
        options.mSizeArray = rOpts.size_array;
    options.mPlane = capi_checked_enum<meshioplusplus::detail::PlanarPlane>(
        rOpts.plane, MIO_PLANE_YZ, "octree", "plane");
    return options;
}

/// Translate the flat option struct into the core's OctreeMeshOptions.
static meshioplusplus::OctreeMeshOptions capi_octree_mesh_options(
    const mio_octree_mesh_opts& rOpts) {
    meshioplusplus::OctreeMeshOptions options;
    options.mOutput = capi_checked_enum<meshioplusplus::OctreeMeshOutput>(
        rOpts.output, MIO_OCTREE_MESH_HEX, "octree_mesh", "output");
    options.mConformity = capi_checked_enum<meshioplusplus::OctreeMeshConformity>(
        rOpts.conformity, MIO_OCTREE_MESH_CLEAVING, "octree_mesh", "conformity");
    options.mSkinGrading = capi_checked_enum<meshioplusplus::OctreeMeshSkinGrading>(
        rOpts.skin_grading, MIO_OCTREE_MESH_UNIFORM, "octree_mesh", "skin grading");
    options.mFill = capi_checked_enum<meshioplusplus::OctreeMeshFill>(
        rOpts.fill, MIO_OCTREE_MESH_FILL_COVER, "octree_mesh", "fill");
    options.mHexGrading = capi_checked_enum<meshioplusplus::OctreeMeshHexGrading>(
        rOpts.hex_grading, MIO_OCTREE_MESH_HEX_GRADED, "octree_mesh", "hex grading");
    if (rOpts.bounds != nullptr)
        options.mBounds =
            std::array<double, 6>{{rOpts.bounds[0], rOpts.bounds[1], rOpts.bounds[2],
                                   rOpts.bounds[3], rOpts.bounds[4], rOpts.bounds[5]}};
    if (rOpts.size_array != nullptr)
        options.mSizeArray = rOpts.size_array;
    if (rOpts.surface_region != nullptr)
        options.mSurfaceRegion = rOpts.surface_region;
    options.mMinSize = rOpts.min_size;
    options.mMaxSize = rOpts.max_size;
    options.mPadding = rOpts.padding;
    options.mPaddingRelative = rOpts.padding_relative;
    options.mCurvatureAngle = rOpts.curvature_angle;
    options.mFeatureAngle = rOpts.feature_angle;
    options.mCornerAngle = rOpts.corner_angle;
    options.mFeatureSize = rOpts.feature_size;
    options.mGapCells = rOpts.gap_cells;
    options.mSurfaceSize = rOpts.surface_size;
    options.mWindingThreshold = rOpts.winding_threshold;
    options.mWindingBeta = rOpts.winding_beta;
    options.mAlphaLong = rOpts.alpha_long;
    options.mAlphaShort = rOpts.alpha_short;
    options.mMaxLevel = rOpts.max_level;
    options.mGradingLayers = rOpts.grading_layers;
    options.mFitIterations = rOpts.fit_iterations;
    options.mUntangleIterations = rOpts.untangle_iterations;
    options.mMaxCells = rOpts.max_cells;
    options.mMaxTets = rOpts.max_tets;
    options.mGapOutside = rOpts.gap_outside != 0;
    options.mPreserveFeatures = rOpts.preserve_features != 0;
    options.mDihedralFloorGuard = rOpts.dihedral_floor_guard != 0;
    options.mKeepOutside = rOpts.keep_outside != 0;
    options.mAttachDistance = rOpts.attach_distance != 0;
    options.mAttachQuality = rOpts.attach_quality != 0;
    options.mPillow = rOpts.pillow != 0;
    options.mVolumeFix = rOpts.volume_fix != 0;
    options.mZeroVolumeFactor = rOpts.zero_volume_factor;
    options.mCapFlatness = rOpts.cap_flatness;
    options.mCrossingMargin = rOpts.crossing_margin;
    options.mCrossingGap = rOpts.crossing_gap;
    options.mPostAdapt = rOpts.post_adapt != 0;
    options.mHexRetries = rOpts.hex_retries;
    options.mHexBalance = capi_checked_enum<meshioplusplus::OctreeMeshHexBalance>(
        rOpts.hex_balance, MIO_OCTREE_MESH_BALANCE_WEAK, "octree_mesh", "hex balance");
    if (rOpts.adapt)
        options.mAdapt = capi_adapt_volume_options(nullptr, rOpts.adapt);
    return options;
}

/// The warnings of this thread's last mio_octree_mesh call.
static std::string& capi_octree_mesh_warnings() {
    thread_local std::string warnings;
    return warnings;
}

/// The variable-length parts of the report of this thread's last mio_octree_mesh call.
struct CapiOctreeMeshExtras {
    bool mAdapted = false;                     ///< post_adapt ran
    meshioplusplus::AdaptVolumeResult mAdapt;  ///< its report (no mesh)
    std::string mStageNames;                   ///< The stage names, one per line.
    std::vector<double> mStageSeconds;
    std::vector<std::int64_t> mLeavesPerLevel;
};

static CapiOctreeMeshExtras& capi_octree_mesh_extras() {
    thread_local CapiOctreeMeshExtras extras;
    return extras;
}

/// Translate the flat option struct into the core's SdfOptions.
static meshioplusplus::SdfOptions capi_compute_sdf_options(const mio_compute_sdf_opts& rOpts) {
    meshioplusplus::SdfOptions options;
    options.mStructure = capi_checked_enum<meshioplusplus::SdfStructure>(
        rOpts.structure, MIO_SDF_OCTREE, "sdf", "structure");
    capi_grid_extent(options, rOpts);
    options.mRootResolution = rOpts.root_resolution;
    options.mMaxDepth = rOpts.max_depth;
    options.mBandCells = rOpts.band_cells;
    options.mRecordLevels = rOpts.record_levels != 0;
    options.mMaxCells = rOpts.max_cells;
    options.mDistance = capi_sdf_options(rOpts.distance);
    return options;
}

/// Translate the flat option struct into the core's RemeshVolumeOptions.
static meshioplusplus::RemeshVolumeOptions capi_remesh_volume_options(
    const mio_remesh_volume_opts& rOpts) {
    meshioplusplus::RemeshVolumeOptions options;
    capi_grid_extent(options, rOpts);
    // Verbatim, not gated on > 0: mMaxCells/mMaxTets <= 0 means "unlimited"
    // to the C++ checks themselves (sdf.cpp/remesh_volume.cpp's own
    // `> 0 && ...` guards), so passing it through unconditionally is what
    // makes explicitly requesting "unlimited" (0) actually work, rather than
    // silently falling back to the struct's C++-side default of 20000000.
    options.mMaxCells = rOpts.max_cells;
    options.mMaxTets = rOpts.max_tets;
    options.mWarpFraction = rOpts.warp_fraction;
    options.mDistance = capi_sdf_options(rOpts.distance);
    return options;
}

void capi_fill_quality(const meshioplusplus::SurfaceQuality& rQuality, mio_surface_quality* pOut) {
    if (!pOut)
        return;
    *pOut = mio_surface_quality{};
    pOut->boundary_edges = rQuality.mBoundaryEdges;
    pOut->non_manifold_edges = rQuality.mNonManifoldEdges;
    pOut->inconsistent_pairs = rQuality.mInconsistentPairs;
    pOut->degenerate_triangles = rQuality.mDegenerateTriangles;
    pOut->watertight = rQuality.mWatertight ? 1 : 0;
}

}  // namespace

extern "C" {

void mio_sdf_opts_init(mio_sdf_opts* opts) {
    if (!opts)
        return;
    *opts = mio_sdf_opts{};  // value-initialized: all zero == unsigned, full field
    opts->sign = MIO_SDF_PSEUDONORMAL;
    opts->watertight_check = MIO_SDF_WATERTIGHT_WARN;
    opts->max_winding_work = 2.0e9;
}

void mio_voxel_opts_init(mio_voxel_opts* opts) {
    if (!opts)
        return;
    *opts = mio_voxel_opts{};
    opts->max_cells = 20000000;
    opts->sign = MIO_SDF_PSEUDONORMAL;
    opts->watertight_check = MIO_SDF_WATERTIGHT_WARN;
}

void mio_gen_opts_init(mio_gen_opts* opts) {
    if (!opts)
        return;
    *opts = mio_gen_opts{};
    opts->counts[0] = opts->counts[1] = opts->counts[2] = 8;
    opts->size[0] = opts->size[1] = opts->size[2] = 1.0;
    opts->radius = 1.0;
    opts->height = 1.0;
    opts->radius2 = 0.5;
    opts->angle = 6.283185307179586;
    opts->max_cells = 20000000;
    opts->order = 1;
    opts->num_twists = 1;
    opts->ratio = 1.0;
}

void mio_octree_opts_init(mio_octree_opts* opts) {
    if (!opts)
        return;
    *opts = mio_octree_opts{};
    opts->max_level = 4;
    opts->max_cells = 20000000;
    opts->balance = MIO_OCTREE_BALANCE_FACE;
    opts->surface_level = -1;
    opts->sign = MIO_SDF_PSEUDONORMAL;
    opts->watertight_check = MIO_SDF_WATERTIGHT_WARN;
}

void mio_octree_mesh_opts_init(mio_octree_mesh_opts* opts) {
    if (!opts)
        return;
    *opts = mio_octree_mesh_opts{};
    const meshioplusplus::OctreeMeshOptions d;
    opts->padding_relative = d.mPaddingRelative;
    opts->curvature_angle = d.mCurvatureAngle;
    opts->feature_angle = d.mFeatureAngle;
    opts->corner_angle = d.mCornerAngle;
    opts->gap_cells = d.mGapCells;
    opts->winding_threshold = d.mWindingThreshold;
    opts->winding_beta = d.mWindingBeta;
    opts->alpha_long = d.mAlphaLong;
    opts->alpha_short = d.mAlphaShort;
    opts->max_level = d.mMaxLevel;
    opts->grading_layers = d.mGradingLayers;
    opts->fit_iterations = d.mFitIterations;
    opts->untangle_iterations = d.mUntangleIterations;
    opts->max_cells = d.mMaxCells;
    opts->max_tets = d.mMaxTets;
    opts->output = static_cast<std::int32_t>(d.mOutput);
    opts->conformity = static_cast<std::int32_t>(d.mConformity);
    opts->skin_grading = static_cast<std::int32_t>(d.mSkinGrading);
    opts->fill = static_cast<std::int32_t>(d.mFill);
    opts->gap_outside = d.mGapOutside ? 1 : 0;
    opts->preserve_features = d.mPreserveFeatures ? 1 : 0;
    opts->dihedral_floor_guard = d.mDihedralFloorGuard ? 1 : 0;
    opts->keep_outside = d.mKeepOutside ? 1 : 0;
    opts->attach_distance = d.mAttachDistance ? 1 : 0;
    opts->attach_quality = d.mAttachQuality ? 1 : 0;
    opts->pillow = d.mPillow ? 1 : 0;
    opts->hex_grading = static_cast<std::int32_t>(d.mHexGrading);
    opts->volume_fix = d.mVolumeFix ? 1 : 0;
    opts->zero_volume_factor = d.mZeroVolumeFactor;
    opts->cap_flatness = d.mCapFlatness;
    opts->crossing_margin = d.mCrossingMargin;
    opts->crossing_gap = d.mCrossingGap;
    opts->hex_retries = static_cast<std::int32_t>(d.mHexRetries);
    opts->hex_balance = static_cast<std::int32_t>(d.mHexBalance);
}

void mio_compute_sdf_opts_init(mio_compute_sdf_opts* opts) {
    if (!opts)
        return;
    *opts = mio_compute_sdf_opts{};
    opts->padding_relative = 0.1;
    opts->band_cells = 1.0;
    opts->max_cells = 20000000;
    opts->root_resolution = 8;
    opts->max_depth = 4;
    opts->structure = MIO_SDF_VOXEL;
    opts->record_levels = 1;
    mio_sdf_opts_init(&opts->distance);
}

mio_mesh* mio_compute_sdf(const mio_mesh* surface, const mio_compute_sdf_opts* opts,
                          int64_t dims_out[3], double origin_out[3], double spacing_out[3],
                          int64_t* max_depth_out, int64_t* num_banded,
                          mio_surface_quality* quality) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(surface, "meshio++: surface is NULL");
        if (!opts)
            throw meshioplusplus::ReadError(
                "meshio++: sdf: options are NULL, but a grid sizing must be given");
        meshioplusplus::SdfResult r =
            meshioplusplus::compute_sdf(surface->mMesh, capi_compute_sdf_options(*opts));
        for (int k = 0; k < 3; ++k) {
            if (dims_out)
                dims_out[k] = r.mDims[static_cast<std::size_t>(k)];
            if (origin_out)
                origin_out[k] = r.mOrigin[static_cast<std::size_t>(k)];
            if (spacing_out)
                spacing_out[k] = r.mSpacing[static_cast<std::size_t>(k)];
        }
        if (max_depth_out)
            *max_depth_out = r.mMaxDepth;
        if (num_banded)
            *num_banded = r.mNumBanded;
        capi_fill_quality(r.mQuality, quality);
        return new mio_mesh{std::move(r.mMesh)};
    });
}

static_assert(sizeof(mio_remesh_volume_opts) == 216,
              "mio_remesh_volume_opts grew outside its reserved tail");
static_assert(sizeof(mio_remesh_volume_report) == 136,
              "mio_remesh_volume_report grew outside its reserved tail");

void mio_remesh_volume_opts_init(mio_remesh_volume_opts* opts) {
    if (!opts)
        return;
    *opts = mio_remesh_volume_opts{};
    opts->padding_relative = 0.1;
    opts->max_cells = 20000000;
    opts->max_tets = 20000000;
    opts->warp_fraction = 0.35;
    opts->method = MIO_REMESH_VOLUME_STUFFING;
    mio_sdf_opts_init(&opts->distance);
}

mio_mesh* mio_remesh_volume_ex(const mio_mesh* mesh, const mio_remesh_volume_opts* opts,
                               mio_remesh_volume_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        if (!opts)
            throw meshioplusplus::ReadError(
                "meshio++: remesh_volume: options are NULL, but exactly one of resolution and "
                "cell_size must be given");
        const auto method = capi_checked_enum<meshioplusplus::RemeshVolumeMethod>(
            opts->method, MIO_REMESH_VOLUME_STUFFING, "remesh_volume", "method");
        meshioplusplus::RemeshVolumeResult r =
            meshioplusplus::remesh_volume(mesh->mMesh, capi_remesh_volume_options(*opts), method);
        if (report) {
            *report = mio_remesh_volume_report{};
            capi_fill_quality(r.mQuality, &report->input_quality);
            report->num_tets = r.mNumTets;
            report->num_vertices_warped = r.mNumVerticesWarped;
            report->num_tets_rejected = r.mNumTetsRejected;
            report->num_non_manifold_edges = r.mNumNonManifoldEdges;
            report->num_warp_refused = r.mNumWarpRefused;
            report->min_dihedral = r.mMinDihedral;
            report->max_dihedral = r.mMaxDihedral;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_mesh* mio_grid(const int64_t dims[3], const double origin[3], const double spacing[3],
                   int64_t max_cells) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(dims, "meshio++: grid: dims is NULL");
        const std::array<std::int64_t, 3> d{{dims[0], dims[1], dims[2]}};
        const std::array<double, 3> o =
            origin ? std::array<double, 3>{{origin[0], origin[1], origin[2]}}
                   : std::array<double, 3>{{0.0, 0.0, 0.0}};
        const std::array<double, 3> s =
            spacing ? std::array<double, 3>{{spacing[0], spacing[1], spacing[2]}}
                    : std::array<double, 3>{{1.0, 1.0, 1.0}};
        return new mio_mesh{meshioplusplus::grid(d, o, s, max_cells)};
    });
}

}  // extern "C"

namespace {

// The spelling of a generator's cell type, or its default when the options leave
// it unset. A value the shape does not build is an error by name, not a silent
// default.
static std::string capi_gen_cell(const mio_gen_opts& rOpts, const char* pShape,
                                 const char* pDefault,
                                 std::initializer_list<std::pair<int, const char*>> Allowed) {
    if (rOpts.cell_type == MIO_GEN_DEFAULT)
        return pDefault;
    for (const auto& [value, name] : Allowed)
        if (rOpts.cell_type == value)
            return name;
    throw meshioplusplus::ReadError(std::string("meshio++: ") + pShape + ": cell_type " +
                                    std::to_string(rOpts.cell_type) +
                                    " is not built by this shape");
}

mio_gen_opts capi_gen_defaults(const mio_gen_opts* pOpts) {
    mio_gen_opts out;
    if (pOpts) {
        out = *pOpts;
        if (out.pad != 0)
            throw meshioplusplus::ReadError("meshio++: mio_gen_opts: pad must be zero");
        for (int64_t r : out.reserved)
            if (r != 0)
                throw meshioplusplus::ReadError(
                    "meshio++: mio_gen_opts: reserved fields must be zero");
    } else {
        mio_gen_opts_init(&out);
    }
    if (out.order == 0)
        out.order = 1;
    return out;
}

std::array<double, 3> capi_gen_origin(const mio_gen_opts& rOpts) {
    return {{rOpts.origin[0], rOpts.origin[1], rOpts.origin[2]}};
}

// The shared body of every mio_gen_opts generator: guard, resolve the options'
// defaults, then wrap the mesh build() makes from them in a new handle.
extern "C++" {
template <class F>
mio_mesh* capi_gen_build(const mio_gen_opts* pOpts, F&& build) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        const mio_gen_opts o = capi_gen_defaults(pOpts);
        return new mio_mesh{build(o)};
    });
}
}  // extern "C++"

}  // namespace

extern "C" {

mio_mesh* mio_rectangle(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        const std::string type = capi_gen_cell(
            o, "rectangle", "quad", {{MIO_GEN_QUAD, "quad"}, {MIO_GEN_TRIANGLE, "triangle"}});
        static const char* const splits[] = {"zigzag", "up", "down", "center"};
        if (o.split < 0 || o.split > 3)
            throw meshioplusplus::ReadError("meshio++: rectangle: split is not a mio_gen_split");
        return meshioplusplus::rectangle({{o.counts[0], o.counts[1]}}, {{o.size[0], o.size[1]}},
                                         capi_gen_origin(o), type, splits[o.split], o.order,
                                         o.max_cells, o.complete != 0);
    });
}

mio_mesh* mio_box(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        const std::string type = capi_gen_cell(o, "box", "hexahedron",
                                               {{MIO_GEN_HEXAHEDRON, "hexahedron"},
                                                {MIO_GEN_TETRA, "tetra"},
                                                {MIO_GEN_WEDGE, "wedge"}});
        return meshioplusplus::box({{o.counts[0], o.counts[1], o.counts[2]}},
                                   {{o.size[0], o.size[1], o.size[2]}}, capi_gen_origin(o), type,
                                   o.order, o.max_cells, o.complete != 0);
    });
}

mio_mesh* mio_disk(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        const std::string type = capi_gen_cell(
            o, "disk", "quad", {{MIO_GEN_QUAD, "quad"}, {MIO_GEN_TRIANGLE, "triangle"}});
        return meshioplusplus::disk(o.radius, o.counts[0], capi_gen_origin(o), type, o.order,
                                    o.max_cells, o.complete != 0);
    });
}

mio_mesh* mio_uv_sphere(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        const std::string type = capi_gen_cell(
            o, "uv_sphere", "triangle", {{MIO_GEN_TRIANGLE, "triangle"}, {MIO_GEN_QUAD, "quad"}});
        return meshioplusplus::uv_sphere(o.radius, o.counts[0], o.counts[1], capi_gen_origin(o),
                                         type, o.order, o.max_cells, o.complete != 0);
    });
}

mio_mesh* mio_icosa_sphere(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        if (o.cell_type != MIO_GEN_DEFAULT && o.cell_type != MIO_GEN_TRIANGLE)
            throw meshioplusplus::ReadError(
                "meshio++: icosa_sphere: cell_type is not built by this shape");
        return meshioplusplus::icosa_sphere(o.radius, o.counts[0], capi_gen_origin(o), o.order,
                                            o.max_cells, o.complete != 0);
    });
}

mio_mesh* mio_cylinder(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        const std::string type =
            capi_gen_cell(o, "cylinder", "hexahedron",
                          {{MIO_GEN_HEXAHEDRON, "hexahedron"}, {MIO_GEN_WEDGE, "wedge"}});
        return meshioplusplus::cylinder(o.radius, o.height, o.counts[0], o.counts[1],
                                        capi_gen_origin(o), type, o.order, o.max_cells,
                                        o.complete != 0);
    });
}

mio_mesh* mio_reference_triangle(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        if (o.cell_type != MIO_GEN_DEFAULT && o.cell_type != MIO_GEN_TRIANGLE)
            throw meshioplusplus::ReadError(
                "meshio++: reference_triangle: cell_type is not built by this shape");
        return meshioplusplus::reference_triangle(o.counts[0], {{o.size[0], o.size[1]}},
                                                  capi_gen_origin(o), o.order, o.max_cells,
                                                  o.complete != 0);
    });
}

mio_mesh* mio_ngon(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        if (o.cell_type != MIO_GEN_DEFAULT && o.cell_type != MIO_GEN_TRIANGLE)
            throw meshioplusplus::ReadError("meshio++: ngon: cell_type is not built by this shape");
        return meshioplusplus::ngon(o.counts[0], o.radius, o.counts[1], capi_gen_origin(o), o.order,
                                    o.max_cells, o.complete != 0);
    });
}

mio_mesh* mio_annulus(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        const std::string type = capi_gen_cell(
            o, "annulus", "quad", {{MIO_GEN_QUAD, "quad"}, {MIO_GEN_TRIANGLE, "triangle"}});
        return meshioplusplus::annulus(o.radius2 == 0.0 ? 0.5 : o.radius2, o.radius, o.counts[0],
                                       o.counts[1], o.angle == 0.0 ? 6.283185307179586 : o.angle,
                                       capi_gen_origin(o), type, o.order, o.max_cells,
                                       o.complete != 0);
    });
}

mio_mesh* mio_lshape(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        const std::string type = capi_gen_cell(
            o, "lshape", "quad", {{MIO_GEN_QUAD, "quad"}, {MIO_GEN_TRIANGLE, "triangle"}});
        return meshioplusplus::lshape(o.counts[0], o.size[0], capi_gen_origin(o), type, o.order,
                                      o.max_cells, o.complete != 0);
    });
}

mio_mesh* mio_plate_with_hole(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        const std::string type = capi_gen_cell(
            o, "plate_with_hole", "quad", {{MIO_GEN_QUAD, "quad"}, {MIO_GEN_TRIANGLE, "triangle"}});
        return meshioplusplus::plate_with_hole(o.radius, o.size[0], o.counts[0], o.counts[1],
                                               capi_gen_origin(o), type, o.order, o.max_cells,
                                               o.complete != 0);
    });
}

mio_mesh* mio_honeycomb(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        if (o.cell_type != MIO_GEN_DEFAULT)
            throw meshioplusplus::ReadError(
                "meshio++: honeycomb: cell_type is not built by this shape");
        if (o.order != 1)
            throw meshioplusplus::ReadError(
                "meshio++: honeycomb: order must be 1, a hexagon has no quadratic form");
        return meshioplusplus::honeycomb({{o.counts[0], o.counts[1]}}, o.size[0],
                                         capi_gen_origin(o), o.max_cells);
    });
}

}  // extern "C"

namespace {

void capi_gen_linear_only(const mio_gen_opts& rOpts, const char* pShape) {
    if (rOpts.cell_type != MIO_GEN_DEFAULT)
        throw meshioplusplus::ReadError(std::string("meshio++: ") + pShape +
                                        ": cell_type is not built by this shape");
    if (rOpts.order != 1)
        throw meshioplusplus::ReadError(std::string("meshio++: ") + pShape +
                                        ": order must be 1, this shape has no higher order");
}

void capi_gen_no_cell(const mio_gen_opts& rOpts, const char* pShape) {
    if (rOpts.cell_type != MIO_GEN_DEFAULT)
        throw meshioplusplus::ReadError(std::string("meshio++: ") + pShape +
                                        ": cell_type is not built by this shape");
}

double capi_gen_or(double Value, double Default) {
    return Value == 0.0 ? Default : Value;
}

static std::string capi_gen_surface_cell(const mio_gen_opts& rOpts, const char* pShape) {
    return capi_gen_cell(rOpts, pShape, "quad",
                         {{MIO_GEN_QUAD, "quad"}, {MIO_GEN_TRIANGLE, "triangle"}});
}

static std::string capi_gen_solid_cell(const mio_gen_opts& rOpts, const char* pShape) {
    return capi_gen_cell(rOpts, pShape, "hexahedron",
                         {{MIO_GEN_HEXAHEDRON, "hexahedron"}, {MIO_GEN_TETRA, "tetra"}});
}

}  // namespace

extern "C" {

mio_mesh* mio_line(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        capi_gen_no_cell(o, "line");
        return meshioplusplus::line(o.counts[0], capi_gen_origin(o),
                                    {{o.size[0], o.size[1], o.size[2]}}, o.order, o.max_cells,
                                    o.complete != 0);
    });
}

mio_mesh* mio_circle(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        capi_gen_no_cell(o, "circle");
        return meshioplusplus::circle(o.radius, o.counts[0], capi_gen_origin(o), o.order,
                                      o.max_cells, o.complete != 0);
    });
}

mio_mesh* mio_helix(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        capi_gen_no_cell(o, "helix");
        const double turns =
            capi_gen_or(o.angle, 4.0 * std::numbers::pi) / (2.0 * std::numbers::pi);
        return meshioplusplus::helix(o.radius, o.height, turns, o.counts[0], capi_gen_origin(o),
                                     o.order, o.max_cells, o.complete != 0);
    });
}

mio_mesh* mio_sphere_points(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        capi_gen_linear_only(o, "sphere_points");
        return meshioplusplus::sphere_points(o.counts[0], o.radius, capi_gen_origin(o),
                                             o.max_cells);
    });
}

mio_mesh* mio_box_points(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        capi_gen_linear_only(o, "box_points");
        return meshioplusplus::box_points(o.counts[0], {{o.size[0], o.size[1], o.size[2]}},
                                          capi_gen_origin(o), o.seed, o.max_cells);
    });
}

mio_mesh* mio_tetra_sphere(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        if (o.cell_type != MIO_GEN_DEFAULT && o.cell_type != MIO_GEN_TRIANGLE)
            capi_gen_no_cell(o, "tetra_sphere");
        return meshioplusplus::tetra_sphere(o.radius, o.counts[0], capi_gen_origin(o), o.order,
                                            o.max_cells, o.complete != 0);
    });
}

mio_mesh* mio_octa_sphere(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        if (o.cell_type != MIO_GEN_DEFAULT && o.cell_type != MIO_GEN_TRIANGLE)
            capi_gen_no_cell(o, "octa_sphere");
        return meshioplusplus::octa_sphere(o.radius, o.counts[0], capi_gen_origin(o), o.order,
                                           o.max_cells, o.complete != 0);
    });
}

mio_mesh* mio_cube_sphere(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        return meshioplusplus::cube_sphere(o.radius, o.counts[0], capi_gen_origin(o),
                                           capi_gen_surface_cell(o, "cube_sphere"), o.order,
                                           o.max_cells, o.complete != 0);
    });
}

mio_mesh* mio_geo_sphere(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        if (o.cell_type != MIO_GEN_DEFAULT && o.cell_type != MIO_GEN_TRIANGLE)
            capi_gen_no_cell(o, "geo_sphere");
        return meshioplusplus::geo_sphere(o.radius, o.counts[0], capi_gen_origin(o), o.order,
                                          o.max_cells, o.complete != 0);
    });
}

mio_mesh* mio_torus(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        return meshioplusplus::torus(
            o.radius, capi_gen_or(o.radius2, 0.25), o.counts[0], o.counts[1], capi_gen_origin(o),
            capi_gen_surface_cell(o, "torus"), o.order, o.max_cells, o.complete != 0);
    });
}

mio_mesh* mio_moebius(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        return meshioplusplus::moebius(o.radius, capi_gen_or(o.radius2, 0.5), o.counts[0],
                                       o.counts[1], o.num_twists, capi_gen_origin(o),
                                       capi_gen_surface_cell(o, "moebius"), o.order, o.max_cells,
                                       o.complete != 0);
    });
}

mio_mesh* mio_tube(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        return meshioplusplus::tube(o.radius, o.height, o.counts[0], o.counts[1],
                                    capi_gen_origin(o), capi_gen_surface_cell(o, "tube"), o.order,
                                    o.max_cells, o.complete != 0);
    });
}

mio_mesh* mio_cone(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        return meshioplusplus::cone(o.radius, o.height, o.counts[0], o.counts[1],
                                    capi_gen_origin(o), capi_gen_surface_cell(o, "cone"), o.order,
                                    o.max_cells, o.complete != 0);
    });
}

mio_mesh* mio_capsule(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        return meshioplusplus::capsule(o.radius, o.height, o.counts[0], o.counts[1], o.counts[2],
                                       capi_gen_origin(o), capi_gen_surface_cell(o, "capsule"),
                                       o.order, o.max_cells, o.complete != 0);
    });
}

mio_mesh* mio_box_surface(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        return meshioplusplus::box_surface({{o.counts[0], o.counts[1], o.counts[2]}},
                                           {{o.size[0], o.size[1], o.size[2]}}, capi_gen_origin(o),
                                           capi_gen_surface_cell(o, "box_surface"), o.order,
                                           o.max_cells, o.complete != 0);
    });
}

mio_mesh* mio_platonic(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        capi_gen_linear_only(o, "platonic");
        const char* name = nullptr;
        switch (o.counts[0]) {
            case 4:
                name = "tetrahedron";
                break;
            case 6:
                name = "cube";
                break;
            case 8:
                name = "octahedron";
                break;
            case 12:
                name = "dodecahedron";
                break;
            case 20:
                name = "icosahedron";
                break;
            default:
                throw meshioplusplus::ReadError(
                    "meshio++: platonic: counts[0] must be a face count: 4, 6, 8, 12 or 20, got " +
                    std::to_string(o.counts[0]));
        }
        return meshioplusplus::platonic(name, o.radius, capi_gen_origin(o), o.max_cells);
    });
}

mio_mesh* mio_ball(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        return meshioplusplus::ball(o.radius, o.counts[0], capi_gen_origin(o),
                                    capi_gen_solid_cell(o, "ball"), o.order, o.max_cells,
                                    o.complete != 0);
    });
}

mio_mesh* mio_spherical_shell(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        if (o.cell_type != MIO_GEN_DEFAULT && o.cell_type != MIO_GEN_HEXAHEDRON)
            capi_gen_no_cell(o, "spherical_shell");
        return meshioplusplus::spherical_shell(
            capi_gen_or(o.radius2, 0.5), o.radius, o.counts[0], o.counts[1],
            capi_gen_or(o.ratio, 1.0), capi_gen_origin(o), o.order, o.max_cells, o.complete != 0);
    });
}

mio_mesh* mio_pipe(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        if (o.cell_type != MIO_GEN_DEFAULT && o.cell_type != MIO_GEN_HEXAHEDRON)
            capi_gen_no_cell(o, "pipe");
        return meshioplusplus::pipe(capi_gen_or(o.radius2, 0.5), o.radius, o.height, o.counts[0],
                                    o.counts[1], o.counts[2], capi_gen_or(o.ratio, 1.0),
                                    capi_gen_origin(o), o.order, o.max_cells, o.complete != 0);
    });
}

mio_mesh* mio_fichera(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        return meshioplusplus::fichera(o.counts[0], o.size[0], capi_gen_origin(o),
                                       capi_gen_solid_cell(o, "fichera"), o.order, o.max_cells,
                                       o.complete != 0);
    });
}

mio_mesh* mio_solid_torus(const mio_gen_opts* opts) {
    return capi_gen_build(opts, [](const mio_gen_opts& o) {
        if (o.cell_type != MIO_GEN_DEFAULT && o.cell_type != MIO_GEN_HEXAHEDRON)
            capi_gen_no_cell(o, "solid_torus");
        return meshioplusplus::solid_torus(o.radius, capi_gen_or(o.radius2, 0.25), o.counts[0],
                                           o.counts[1], capi_gen_origin(o), o.order, o.max_cells,
                                           o.complete != 0);
    });
}

mio_mesh* mio_reference_cells(const char* types, int32_t pairs) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        std::vector<std::string> names;
        if (types) {
            std::string current;
            for (const char* p = types;; ++p) {
                if (*p == ',' || *p == '\0') {
                    if (!current.empty())
                        names.push_back(current);
                    current.clear();
                    if (*p == '\0')
                        break;
                } else {
                    current.push_back(*p);
                }
            }
        }
        return new mio_mesh{meshioplusplus::reference_cells(names, pairs != 0)};
    });
}

mio_mesh* mio_voxelize(const mio_mesh* mesh, const mio_voxel_opts* opts, int64_t dims_out[3],
                       double origin_out[3], double spacing_out[3], int64_t* num_occupied) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        if (!opts)
            throw meshioplusplus::ReadError(
                "meshio++: voxelize: options are NULL, but exactly one of resolution and "
                "cell_size must be given");
        meshioplusplus::VoxelResult r =
            meshioplusplus::voxelize(mesh->mMesh, capi_voxel_options(*opts));
        for (int k = 0; k < 3; ++k) {
            if (dims_out)
                dims_out[k] = r.mDims[static_cast<std::size_t>(k)];
            if (origin_out)
                origin_out[k] = r.mOrigin[static_cast<std::size_t>(k)];
            if (spacing_out)
                spacing_out[k] = r.mSpacing[static_cast<std::size_t>(k)];
        }
        if (num_occupied)
            *num_occupied = r.mNumOccupied;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_mesh* mio_octree(const mio_mesh* mesh, const mio_octree_opts* opts, mio_octree_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        // A local pointer, not the captured parameter, takes the defaults' address.
        mio_octree_opts defaults;
        const mio_octree_opts* p_opts = opts;
        if (!p_opts) {
            mio_octree_opts_init(&defaults);
            p_opts = &defaults;
        }
        meshioplusplus::OctreeResult r =
            meshioplusplus::octree(mesh->mMesh, capi_octree_options(*p_opts));
        if (report) {
            *report = mio_octree_report{};
            report->dimension = r.mDimension;
            report->num_leaves = r.mNumLeaves;
            report->num_hanging = r.mNumHanging;
            report->finest_level = r.mFinestLevel;
            for (int k = 0; k < 3; ++k)
                report->origin[k] = r.mOrigin[static_cast<std::size_t>(k)];
            report->root_size = r.mRootSize;
            report->num_snapped = r.mNumSnapped;
            report->num_refused = r.mNumRefused;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_mesh* mio_octree_mesh(const mio_mesh* mesh, const mio_octree_mesh_opts* opts,
                          mio_octree_mesh_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_octree_mesh_warnings().clear();
        capi_octree_mesh_extras() = CapiOctreeMeshExtras{};
        capi_require(mesh, "meshio++: mesh is NULL");
        // A local pointer, not the captured parameter, takes the defaults' address.
        mio_octree_mesh_opts defaults;
        const mio_octree_mesh_opts* p_opts = opts;
        if (!p_opts) {
            mio_octree_mesh_opts_init(&defaults);
            p_opts = &defaults;
        }
        meshioplusplus::OctreeMeshResult r =
            meshioplusplus::octree_mesh(mesh->mMesh, capi_octree_mesh_options(*p_opts));
        std::string& warnings = capi_octree_mesh_warnings();
        for (const std::string& w : r.mWarnings) {
            if (!warnings.empty())
                warnings += '\n';
            warnings += w;
        }
        CapiOctreeMeshExtras& extras = capi_octree_mesh_extras();
        for (const auto& [stage, seconds] : r.mTimings) {
            if (!extras.mStageNames.empty())
                extras.mStageNames += '\n';
            extras.mStageNames += stage;
            extras.mStageSeconds.push_back(seconds);
        }
        extras.mLeavesPerLevel = r.mLeavesPerLevel;
        extras.mAdapted = r.mAdapted;
        extras.mAdapt = std::move(r.mAdapt);
        if (report) {
            *report = mio_octree_mesh_report{};
            report->output = static_cast<std::int32_t>(r.mOutput);
            report->guarantee_applies = r.mGuaranteeApplies ? 1 : 0;
            for (std::size_t k = 0; k < 3; ++k) {
                report->origin[k] = r.mOrigin[k];
                report->root_cells[k] = r.mRootCells[k];
            }
            report->root_size = r.mRootSize;
            report->max_level = r.mMaxLevel;
            report->finest_level = r.mFinestLevel;
            report->surface_level = r.mSurfaceLevel;
            report->min_size = r.mMinSize;
            report->max_size = r.mMaxSize;
            report->num_leaves = r.mNumLeaves;
            report->num_points = r.mNumPoints;
            report->num_cells = r.mNumCells;
            report->num_hexahedra = r.mNumHexahedra;
            report->num_tetrahedra = r.mNumTetrahedra;
            report->num_inside = r.mNumInside;
            report->num_boundary_cells = r.mNumBoundaryCells;
            report->num_surrogate_faces = r.mNumSurrogateFaces;
            report->num_hanging = r.mNumHanging;
            report->num_cut_points = r.mNumCutPoints;
            report->num_warped = r.mNumWarped;
            report->num_warp_refused = r.mNumWarpRefused;
            report->min_dihedral = r.mMinDihedral;
            report->max_dihedral = r.mMaxDihedral;
            report->min_scaled_jacobian = r.mMinScaledJacobian;
            report->hausdorff_to_skin = r.mHausdorffToSkin;
            report->num_inverted = r.mNumInverted;
            report->num_boundary_edges_open = r.mNumBoundaryEdgesOpen;
            report->num_non_manifold_boundary_edges = r.mNumNonManifoldBoundaryEdges;
            report->num_corners = r.mNumCorners;
            report->num_corners_snapped = r.mNumCornersSnapped;
            report->num_feature_chains = r.mNumFeatureChains;
            report->num_feature_chains_missed = r.mNumFeatureChainsMissed;
            report->num_feature_moves = r.mNumFeatureMoves;
            report->num_optimized_moves = r.mNumOptimizedMoves;
            report->num_flips = r.mNumFlips;
            report->num_winding_rechecks = r.mNumWindingRechecks;
            report->num_winding_skipped = r.mNumWindingSkipped;
            report->num_gaps_filled = r.mNumGapsFilled;
            report->num_gaps_skipped = r.mNumGapsSkipped;
            report->num_collapsed = r.mNumCollapsed;
            report->num_reordered = r.mNumReordered;
            report->num_overlaps = r.mNumOverlaps;
            report->num_caps_removed = r.mNumCapsRemoved;
            report->num_split = r.mNumSplit;
            report->num_slivers = r.mNumSlivers;
            report->num_untangled = r.mNumUntangled;
            report->num_hex_retries = r.mNumHexRetries;
            report->num_warnings = static_cast<std::int64_t>(r.mWarnings.size());
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int mio_octree_mesh_adapt_report(mio_adapt_volume_report* report) {
    if (!report)
        return -1;
    const CapiOctreeMeshExtras& extras = capi_octree_mesh_extras();
    if (!extras.mAdapted)
        return 0;
    capi_adapt_volume_report(extras.mAdapt, *report);
    return 1;
}

int64_t mio_octree_mesh_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_octree_mesh_warnings(), buf, buflen);
    });
}

int64_t mio_octree_mesh_stage_names(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative stage names buffer length");
        return copy_string(capi_octree_mesh_extras().mStageNames, buf, buflen);
    });
}

int64_t mio_octree_mesh_stage_seconds(double* out, int64_t n) {
    return capi_guarded_count([&]() {
        if (n < 0)
            throw std::invalid_argument("meshio++: negative stage seconds length");
        const std::vector<double>& seconds = capi_octree_mesh_extras().mStageSeconds;
        if (out)
            std::copy_n(seconds.begin(),
                        std::min<std::size_t>(seconds.size(), static_cast<std::size_t>(n)), out);
        return static_cast<std::int64_t>(seconds.size());
    });
}

int64_t mio_octree_mesh_leaves_per_level(int64_t* out, int64_t n) {
    return capi_guarded_count([&]() {
        if (n < 0)
            throw std::invalid_argument("meshio++: negative leaves per level length");
        const std::vector<std::int64_t>& leaves = capi_octree_mesh_extras().mLeavesPerLevel;
        if (out)
            std::copy_n(leaves.begin(),
                        std::min<std::size_t>(leaves.size(), static_cast<std::size_t>(n)), out);
        return static_cast<std::int64_t>(leaves.size());
    });
}

mio_status mio_surface_watertight_check(const mio_mesh* surface, mio_surface_quality* out) {
    return guarded([&]() -> mio_status {
        capi_require_arg(surface, "surface");
        capi_require_arg(out, "out");
        capi_fill_quality(meshioplusplus::surface_watertight_check(surface->mMesh), out);
        return MIO_OK;
    });
}

mio_status mio_sample_distance(const mio_mesh* surface, const double* points, int64_t n_points,
                               const mio_sdf_opts* opts, double* out) {
    return guarded([&]() -> mio_status {
        capi_require_arg(surface, "surface");
        capi_require_arg(points && out, "points/out");
        if (n_points < 0)
            return fail(MIO_ERR_INVALID_ARG, "meshio++: n_points is negative");
        if (n_points == 0)
            return MIO_OK;
        // A view, not a copy: sample_distance only reads the query coordinates,
        // and the buffer is the caller's for the duration of the call.
        const meshioplusplus::NDArray query = meshioplusplus::NDArray::MakeView(
            meshioplusplus::DType::Float64, {static_cast<std::size_t>(n_points), std::size_t{3}},
            const_cast<std::byte*>(reinterpret_cast<const std::byte*>(points)));
        const meshioplusplus::SurfaceDistanceOptions options =
            opts ? capi_sdf_options(*opts) : meshioplusplus::SurfaceDistanceOptions{};
        const meshioplusplus::NDArray values =
            meshioplusplus::sample_distance(surface->mMesh, query, options);
        std::memcpy(out, values.Data(), values.Nbytes());
        return MIO_OK;
    });
}

mio_mesh* mio_distance_to_surface(const mio_mesh* query, const mio_mesh* surface,
                                  const mio_sdf_opts* opts, int64_t* num_banded,
                                  mio_surface_quality* quality) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!query || !surface)
            throw meshioplusplus::ReadError("meshio++: query/surface mesh is NULL");
        const meshioplusplus::SurfaceDistanceOptions options =
            opts ? capi_sdf_options(*opts) : meshioplusplus::SurfaceDistanceOptions{};
        meshioplusplus::SurfaceDistanceResult r =
            meshioplusplus::distance_to_surface(query->mMesh, surface->mMesh, options);
        if (num_banded)
            *num_banded = r.mNumBanded;
        capi_fill_quality(r.mQuality, quality);
        return new mio_mesh{std::move(r.mMesh)};
    });
}

static_assert(sizeof(mio_curvature_opts) == 80,
              "mio_curvature_opts grew outside its reserved tail");
static_assert(sizeof(mio_curvature_report) == 136,
              "mio_curvature_report grew outside its reserved tail");

void mio_curvature_opts_init(mio_curvature_opts* opts) {
    if (!opts)
        return;
    *opts = mio_curvature_opts{};  // value-initialized: every opt-in off
    opts->mean = 1;
    opts->gaussian = 1;
    opts->dual_area = MIO_CURVATURE_MIXED_VORONOI;
}

mio_mesh* mio_compute_curvature(const mio_mesh* mesh, const mio_curvature_opts* opts,
                                mio_curvature_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::CurvatureOptions options;
        if (opts) {
            options.mMean = opts->mean != 0;
            options.mGaussian = opts->gaussian != 0;
            if (opts->dual_area != MIO_CURVATURE_MIXED_VORONOI &&
                opts->dual_area != MIO_CURVATURE_BARYCENTRIC)
                throw std::invalid_argument(
                    "meshio++: curvature: dual_area must be MIO_CURVATURE_MIXED_VORONOI or "
                    "MIO_CURVATURE_BARYCENTRIC");
            options.mDualArea = opts->dual_area == MIO_CURVATURE_BARYCENTRIC
                                    ? meshioplusplus::CurvatureDualArea::Barycentric
                                    : meshioplusplus::CurvatureDualArea::MixedVoronoi;
            options.mIncludeBoundary = opts->include_boundary != 0;
            options.mRecordArea = opts->record_area != 0;
            options.mRecordPrincipal = opts->record_principal != 0;
            if (opts->region)
                options.mRegion = opts->region;
        }
        meshioplusplus::CurvatureResult r = meshioplusplus::compute_curvature(mesh->mMesh, options);
        if (report) {
            *report = mio_curvature_report{};
            capi_fill_quality(r.mQuality, &report->quality);
            report->num_boundary = r.mNumBoundary;
            report->num_isolated = r.mNumIsolated;
            report->num_degenerate = r.mNumDegenerate;
            report->total_angle_defect = r.mTotalAngleDefect;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

static_assert(sizeof(mio_normals_opts) == 88, "mio_normals_opts grew outside its reserved tail");
static_assert(sizeof(mio_normals_report) == 144,
              "mio_normals_report grew outside its reserved tail");

void mio_normals_opts_init(mio_normals_opts* opts) {
    if (!opts)
        return;
    *opts = mio_normals_opts{};
    opts->point_normals = 1;
    opts->weight = MIO_SDF_WEIGHT_ANGLE;
    opts->split_angle = 30.0;
}

mio_mesh* mio_compute_normals(const mio_mesh* mesh, const mio_normals_opts* opts,
                              mio_normals_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::NormalsOptions options;
        if (opts) {
            options.mPointNormals = opts->point_normals != 0;
            options.mCellNormals = opts->cell_normals != 0;
            if (opts->weight != MIO_SDF_WEIGHT_ANGLE && opts->weight != MIO_SDF_WEIGHT_AREA)
                throw std::invalid_argument(
                    "meshio++: normals: weight must be MIO_SDF_WEIGHT_ANGLE or "
                    "MIO_SDF_WEIGHT_AREA");
            options.mWeight = opts->weight == MIO_SDF_WEIGHT_AREA
                                  ? meshioplusplus::SdfPseudonormalWeight::Area
                                  : meshioplusplus::SdfPseudonormalWeight::Angle;
            options.mSplit = opts->split != 0;
            options.mSplitAngle = opts->split_angle;
            options.mRecordParentIds = opts->record_parent_ids != 0;
            if (opts->region)
                options.mRegion = opts->region;
        }
        meshioplusplus::NormalsResult r = meshioplusplus::compute_normals(mesh->mMesh, options);
        if (report) {
            *report = mio_normals_report{};
            capi_fill_quality(r.mQuality, &report->quality);
            report->num_isolated = r.mNumIsolated;
            report->num_undefined = r.mNumUndefined;
            report->num_degenerate = r.mNumDegenerate;
            report->num_split_points = r.mNumSplitPoints;
            report->num_added_points = r.mNumAddedPoints;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

static_assert(sizeof(mio_repair_opts) == 80, "mio_repair_opts grew outside its reserved tail");
static_assert(offsetof(mio_repair_opts, fill_style) == 20, "mio_repair_opts layout");
static_assert(sizeof(mio_repair_report) == 272, "mio_repair_report grew outside its reserved tail");
static_assert(sizeof(mio_shrinkwrap_opts) == 96,
              "mio_shrinkwrap_opts grew outside its reserved tail");
static_assert(sizeof(mio_shrinkwrap_report) == 136,
              "mio_shrinkwrap_report grew outside its reserved tail");
static_assert(sizeof(mio_sobolev_opts) == 88, "mio_sobolev_opts grew outside its reserved tail");
static_assert(sizeof(mio_sobolev_report) == 80,
              "mio_sobolev_report grew outside its reserved tail");

void mio_repair_opts_init(mio_repair_opts* opts) {
    if (!opts)
        return;
    *opts = mio_repair_opts{};
    opts->fix_orientation = 1;
    opts->orient_outward = 1;
    opts->fill_holes = 1;
    opts->split_non_manifold = 1;
    opts->max_hole_edges = 10;
}

mio_mesh* mio_repair(const mio_mesh* mesh, const mio_repair_opts* opts, mio_repair_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::RepairOptions options;
        if (opts) {
            options.mFixOrientation = opts->fix_orientation != 0;
            options.mOrientOutward = opts->orient_outward != 0;
            options.mFillHoles = opts->fill_holes != 0;
            options.mSplitNonManifold = opts->split_non_manifold != 0;
            options.mRecordProvenance = opts->record_provenance != 0;
            options.mMaxHoleEdges = opts->max_hole_edges;
            options.mWeldTolerance = opts->weld_tolerance;
            if (opts->fill_style < MIO_REPAIR_FILL_FAN || opts->fill_style > MIO_REPAIR_FILL_CURVED)
                throw std::invalid_argument(
                    "meshio++: repair: fill_style is 0 fan, 1 flat or 2 curved");
            options.mFillStyle = static_cast<meshioplusplus::RepairFillStyle>(opts->fill_style);
            static const char* const kOrient[] = {"", "none", "consistent", "outward"};
            if (opts->orient < MIO_REPAIR_ORIENT_FLAGS || opts->orient > MIO_REPAIR_ORIENT_OUTWARD)
                throw std::invalid_argument("meshio++: repair: orient must be a mio_repair_orient");
            options.mOrient = kOrient[opts->orient];
            options.mMaxHoleSize = opts->max_hole_size;
            options.mRefineHoles = opts->skip_refine == 0;
        }
        meshioplusplus::RepairResult r = meshioplusplus::repair(mesh->mMesh, options);
        if (report) {
            *report = mio_repair_report{};
            capi_fill_quality(r.mQualityBefore, &report->quality_before);
            capi_fill_quality(r.mQualityAfter, &report->quality_after);
            report->num_flipped = r.mNumFlipped;
            report->num_components = r.mNumComponents;
            report->largest_component = r.mLargestComponent;
            report->num_oriented_outward = r.mNumOrientedOutward;
            report->num_unorientable = r.mNumUnorientable;
            report->num_vertices_split = r.mNumVerticesSplit;
            report->num_holes_detected = r.mNumHolesDetected;
            report->num_holes_filled = r.mNumHolesFilled;
            report->num_holes_skipped = r.mNumHolesSkipped;
            report->num_faces_added = r.mNumFacesAdded;
            report->num_points_added = r.mNumPointsAdded;
            report->points_welded = r.mPointsWelded;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

void mio_shrinkwrap_opts_init(mio_shrinkwrap_opts* opts) {
    if (!opts)
        return;
    *opts = mio_shrinkwrap_opts{};
    opts->normal_weight = MIO_SDF_WEIGHT_ANGLE;
}

mio_mesh* mio_shrinkwrap(const mio_mesh* mesh, const mio_mesh* target,
                         const mio_shrinkwrap_opts* opts, mio_shrinkwrap_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh || !target)
            throw meshioplusplus::ReadError("meshio++: mesh is NULL");
        meshioplusplus::ShrinkwrapOptions options;
        if (opts) {
            if (opts->weights)
                options.mWeights = opts->weights;
            if (opts->target_region)
                options.mTargetRegion = opts->target_region;
            options.mOffset = opts->offset;
            options.mMaxDistance = opts->max_distance;
            options.mGridCellSize = opts->grid_cell_size;
            if (opts->normal_weight < 0 || opts->normal_weight > MIO_SDF_WEIGHT_AREA)
                throw std::invalid_argument(
                    "meshio++: shrinkwrap: normal_weight must be MIO_SDF_WEIGHT_ANGLE or "
                    "MIO_SDF_WEIGHT_AREA");
            options.mNormalWeight = opts->normal_weight == MIO_SDF_WEIGHT_AREA
                                        ? meshioplusplus::SdfPseudonormalWeight::Area
                                        : meshioplusplus::SdfPseudonormalWeight::Angle;
            options.mRecordDistance = opts->record_distance != 0;
            options.mRecordClosestCell = opts->record_closest_cell != 0;
        }
        meshioplusplus::ShrinkwrapResult r =
            meshioplusplus::shrinkwrap(mesh->mMesh, target->mMesh, options);
        if (report) {
            *report = mio_shrinkwrap_report{};
            capi_fill_quality(r.mQuality, &report->quality);
            report->num_projected = r.mNumProjected;
            report->num_missed = r.mNumMissed;
            report->num_skipped = r.mNumSkipped;
            report->max_displacement = r.mMaxDisplacement;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

void mio_sobolev_opts_init(mio_sobolev_opts* opts) {
    if (!opts)
        return;
    *opts = mio_sobolev_opts{};
    opts->max_iterations = 128;
    opts->tolerance = 1e-10;
}

mio_mesh* mio_sobolev_deform(const mio_mesh* mesh, const mio_sobolev_opts* opts,
                             mio_sobolev_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        if (!opts || !opts->array)
            throw std::invalid_argument(
                "meshio++: sobolev_deform: opts->array (the displacement array name) is required");
        meshioplusplus::SobolevOptions options;
        options.mArrayName = opts->array;
        if (opts->fixed_points_array)
            options.mFixedPointsArray = opts->fixed_points_array;
        options.mLengthScale = opts->length_scale;
        options.mTolerance = opts->tolerance;
        options.mMaxIterations = opts->max_iterations;
        options.mFixBoundary = opts->fix_boundary != 0;
        options.mRecordFiltered = opts->record_filtered != 0;
        meshioplusplus::SobolevResult r = meshioplusplus::sobolev_deform(mesh->mMesh, options);
        if (report) {
            *report = mio_sobolev_report{};
            report->num_iterations = r.mNumIterations;
            report->num_fixed = r.mNumFixed;
            report->num_isolated = r.mNumIsolated;
            report->residual = r.mResidual;
            report->max_displacement = r.mMaxDisplacement;
            report->converged = r.mConverged ? 1 : 0;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

}  // extern "C"

/* ------------------------------------------------------------------------- */
/* Writing a mesh a slice at a time                                          */
/* ------------------------------------------------------------------------- */

namespace {

/// `guarded`, with this section's bad arguments reported as such.
template <class F>
mio_status capi_block_guarded(F&& f) {
    return guarded([&]() -> mio_status {
        try {
            return f();
        } catch (const std::invalid_argument& rErr) {
            return fail(MIO_ERR_INVALID_ARG, rErr.what());
        }
    });
}

mio_block_writer& capi_declaring(mio_block_writer* pWriter) {
    if (!pWriter)
        throw std::invalid_argument("meshio++: block writer is NULL");
    if (pWriter->mWriter)
        throw std::invalid_argument("meshio++: the block writer is open; its declaration is fixed");
    return *pWriter;
}

meshioplusplus::BlockWriter& capi_writing(mio_block_writer* pWriter) {
    if (!pWriter)
        throw std::invalid_argument("meshio++: block writer is NULL");
    if (!pWriter->mWriter)
        throw std::invalid_argument("meshio++: the block writer is not open");
    return *pWriter->mWriter;
}

DType capi_block_dtype(mio_dtype Dt) {
    DType out = DType::Float64;
    if (!to_dtype(Dt, out))
        throw std::invalid_argument("meshio++: bad block writer dtype");
    return out;
}

std::size_t capi_block_count(int64_t Count) {
    if (Count < 0)
        throw std::invalid_argument("meshio++: a block writer count is negative");
    return static_cast<std::size_t>(Count);
}

meshioplusplus::BlockWriterArray capi_block_array(const char* pName, mio_dtype Dt, int32_t Ndim,
                                                  const int64_t* pRowShape) {
    if (!pName)
        throw std::invalid_argument("meshio++: array name is NULL");
    if (Ndim < 0 || Ndim >= MIO_MAX_NDIM || (Ndim > 0 && !pRowShape))
        throw std::invalid_argument("meshio++: bad row shape");
    meshioplusplus::BlockWriterArray out;
    out.mName = pName;
    out.mDtype = capi_block_dtype(Dt);
    for (int32_t i = 0; i < Ndim; ++i)
        out.mRowShape.push_back(capi_block_count(pRowShape[i]));
    return out;
}

/// The caller's rows, not copied; the writer only reads them.
NDArray capi_block_rows(DType Dt, int64_t NumRows, const std::vector<std::size_t>& rRowShape,
                        const void* pData) {
    std::vector<std::size_t> shape{capi_block_count(NumRows)};
    shape.insert(shape.end(), rRowShape.begin(), rRowShape.end());
    if (NumRows > 0 && !pData)
        throw std::invalid_argument("meshio++: the rows are NULL");
    return NDArray::MakeView(Dt, std::move(shape),
                             const_cast<std::byte*>(static_cast<const std::byte*>(pData)));
}

const meshioplusplus::BlockWriterArray& capi_block_find(
    const std::vector<meshioplusplus::BlockWriterArray>& rArrays, const char* pName) {
    if (!pName)
        throw std::invalid_argument("meshio++: array name is NULL");
    for (const auto& r_array : rArrays)
        if (r_array.mName == pName)
            return r_array;
    throw std::invalid_argument(std::string("meshio++: block writer: no array '") + pName +
                                "' is declared");
}

}  // namespace

extern "C" {

mio_block_writer* mio_block_writer_create(const char* path, const char* format, int64_t num_points,
                                          int64_t point_dim, mio_dtype dtype) {
    return capi_guarded_null<mio_block_writer>([&]() -> mio_block_writer* {
        if (!path)
            throw std::invalid_argument("meshio++: path is NULL");
        auto out = std::make_unique<mio_block_writer>();
        out->mPath = path;
        out->mFormat = format ? format : "";
        out->mHeader.mNumPoints = capi_block_count(num_points);
        out->mHeader.mPointDim = capi_block_count(point_dim);
        out->mHeader.mPointDtype = capi_block_dtype(dtype);
        return out.release();
    });
}

mio_status mio_block_writer_add_cell_block(mio_block_writer* writer, const char* cell_type,
                                           int64_t num_cells, mio_dtype dtype) {
    return capi_block_guarded([&]() -> mio_status {
        auto& r_header = capi_declaring(writer).mHeader;
        if (!cell_type)
            throw std::invalid_argument("meshio++: cell_type is NULL");
        r_header.mBlocks.push_back(
            {cell_type, capi_block_count(num_cells), capi_block_dtype(dtype)});
        return MIO_OK;
    });
}

mio_status mio_block_writer_add_point_data(mio_block_writer* writer, const char* name,
                                           mio_dtype dtype, int32_t ndim,
                                           const int64_t* row_shape) {
    return capi_block_guarded([&]() -> mio_status {
        capi_declaring(writer).mHeader.mPointData.push_back(
            capi_block_array(name, dtype, ndim, row_shape));
        return MIO_OK;
    });
}

mio_status mio_block_writer_add_cell_data(mio_block_writer* writer, const char* name,
                                          mio_dtype dtype, int32_t ndim, const int64_t* row_shape) {
    return capi_block_guarded([&]() -> mio_status {
        capi_declaring(writer).mHeader.mCellData.push_back(
            capi_block_array(name, dtype, ndim, row_shape));
        return MIO_OK;
    });
}

mio_status mio_block_writer_add_region(mio_block_writer* writer, const char* name,
                                       mio_region_kind kind, int32_t dim, int64_t tag,
                                       const int64_t* entries, int64_t count) {
    return capi_block_guarded([&]() -> mio_status {
        return mio_mesh_add_region(&capi_declaring(writer).mExtras, name, kind, dim, tag, entries,
                                   count);
    });
}

mio_status mio_block_writer_add_field_data(mio_block_writer* writer, const char* name,
                                           mio_dtype dtype, int32_t ndim, const int64_t* shape,
                                           const void* data) {
    return capi_block_guarded([&]() -> mio_status {
        return mio_mesh_add_field_data(&capi_declaring(writer).mExtras, name, dtype, ndim, shape,
                                       data);
    });
}

mio_status mio_block_writer_set_options(mio_block_writer* writer, int32_t codec, int32_t gzip_level,
                                        const char* data_format) {
    return capi_block_guarded([&]() -> mio_status {
        mio_write_opts opts;
        mio_write_opts_init(&opts);
        opts.codec = codec;
        meshioplusplus::WriteOptions parsed;
        if (const mio_status status = write_opts_to_cxx(opts, parsed); status != MIO_OK)
            return status;
        auto& r_options = capi_declaring(writer).mOptions;
        r_options.mCodec =
            parsed.mCodecSet ? parsed.mCodec : meshioplusplus::detail::VtkCodec::None;
        r_options.mGzipLevel = gzip_level;
        r_options.mDataFormat = data_format ? data_format : "";
        return MIO_OK;
    });
}

mio_status mio_block_writer_open(mio_block_writer* writer) {
    return capi_block_guarded([&]() -> mio_status {
        mio_block_writer& r_writer = capi_declaring(writer);
        const meshioplusplus::Mesh& extras = r_writer.mExtras.mMesh;
        meshioplusplus::BlockWriterHeader header = r_writer.mHeader;
        for (std::size_t i = 0; i < extras.NumRegions(); ++i)
            header.mRegions.push_back(extras.Region(i));
        for (const auto& r_name : extras.FieldDataNames())
            header.mFieldData.emplace_back(r_name, extras.FieldData(r_name));
        r_writer.mWriter.emplace(r_writer.mPath, r_writer.mFormat, std::move(header),
                                 r_writer.mOptions);
        return MIO_OK;
    });
}

mio_status mio_block_writer_write_points(mio_block_writer* writer, int64_t num_rows,
                                         const void* xyz) {
    return capi_block_guarded([&]() -> mio_status {
        auto& r_open = capi_writing(writer);
        const auto& header = writer->mHeader;
        r_open.WritePoints(capi_block_rows(header.mPointDtype, num_rows, {header.mPointDim}, xyz));
        return MIO_OK;
    });
}

mio_status mio_block_writer_write_cells(mio_block_writer* writer, int64_t block, int64_t num_rows,
                                        const void* connectivity) {
    return capi_block_guarded([&]() -> mio_status {
        auto& r_open = capi_writing(writer);
        const auto& blocks = writer->mHeader.mBlocks;
        const std::size_t b = capi_block_count(block);
        if (b >= blocks.size())
            throw std::invalid_argument("meshio++: block writer: no cell block " +
                                        std::to_string(b) + " is declared");
        const auto nodes =
            static_cast<std::size_t>(meshioplusplus::num_nodes_per_cell().at(blocks[b].mType));
        r_open.WriteCells(b, capi_block_rows(blocks[b].mDtype, num_rows, {nodes}, connectivity));
        return MIO_OK;
    });
}

mio_status mio_block_writer_write_point_data(mio_block_writer* writer, const char* name,
                                             int64_t num_rows, const void* values) {
    return capi_block_guarded([&]() -> mio_status {
        auto& r_open = capi_writing(writer);
        const auto& array = capi_block_find(writer->mHeader.mPointData, name);
        r_open.WritePointData(name,
                              capi_block_rows(array.mDtype, num_rows, array.mRowShape, values));
        return MIO_OK;
    });
}

mio_status mio_block_writer_write_cell_data(mio_block_writer* writer, const char* name,
                                            int64_t block, int64_t num_rows, const void* values) {
    return capi_block_guarded([&]() -> mio_status {
        auto& r_open = capi_writing(writer);
        const auto& array = capi_block_find(writer->mHeader.mCellData, name);
        r_open.WriteCellData(name, capi_block_count(block),
                             capi_block_rows(array.mDtype, num_rows, array.mRowShape, values));
        return MIO_OK;
    });
}

mio_status mio_block_writer_finish(mio_block_writer* writer) {
    return capi_block_guarded([&]() -> mio_status {
        capi_writing(writer).Finish();
        return MIO_OK;
    });
}

void mio_block_writer_free(mio_block_writer* writer) {
    delete writer;
}

}  // extern "C"
