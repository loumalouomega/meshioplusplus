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

namespace {

std::string& capi_check_curved_jacobian_warnings() {
    thread_local std::string warnings;
    return warnings;
}

std::string& capi_untangle_curved_warnings() {
    thread_local std::string warnings;
    return warnings;
}

std::string& capi_sweep_path_warnings() {
    thread_local std::string warnings;
    return warnings;
}

std::string& capi_loft_warnings() {
    thread_local std::string warnings;
    return warnings;
}

std::string& capi_sweep_hex_warnings() {
    thread_local std::string warnings;
    return warnings;
}

std::string& capi_clean_quads_warnings() {
    thread_local std::string warnings;
    return warnings;
}

std::string& capi_pillow_hex_warnings() {
    thread_local std::string warnings;
    return warnings;
}

}  // namespace

extern "C" {

static_assert(sizeof(mio_check_curved_jacobian_opts) == 48 || sizeof(void*) != 8,
              "mio_check_curved_jacobian_opts layout");
static_assert(sizeof(mio_check_curved_jacobian_report) == 112,
              "mio_check_curved_jacobian_report layout");
static_assert(sizeof(mio_untangle_curved_opts) == 80 || sizeof(void*) != 8,
              "mio_untangle_curved_opts layout");
static_assert(sizeof(mio_untangle_curved_report) == 112, "mio_untangle_curved_report layout");
static_assert(sizeof(mio_sweep_path_opts) == 136 || sizeof(void*) != 8,
              "mio_sweep_path_opts layout");
static_assert(sizeof(mio_sweep_path_report) == 128, "mio_sweep_path_report layout");
static_assert(sizeof(mio_loft_opts) == 72 || sizeof(void*) != 8, "mio_loft_opts layout");
static_assert(sizeof(mio_loft_report) == 120, "mio_loft_report layout");
static_assert(sizeof(mio_sweep_hex_opts) == 80 || sizeof(void*) != 8, "mio_sweep_hex_opts layout");
static_assert(sizeof(mio_sweep_hex_report) == 112, "mio_sweep_hex_report layout");
static_assert(sizeof(mio_clean_quads_opts) == 80 || sizeof(void*) != 8,
              "mio_clean_quads_opts layout");
static_assert(sizeof(mio_clean_quads_report) == 144, "mio_clean_quads_report layout");
static_assert(sizeof(mio_pillow_hex_opts) == 72 || sizeof(void*) != 8,
              "mio_pillow_hex_opts layout");
static_assert(sizeof(mio_pillow_hex_report) == 96, "mio_pillow_hex_report layout");

void mio_check_curved_jacobian_opts_init(mio_check_curved_jacobian_opts* opts) {
    if (!opts)
        return;
    *opts = mio_check_curved_jacobian_opts{};
    const meshioplusplus::CheckCurvedJacobianOptions d;
    opts->attach = d.mAttach ? 1 : 0;
    opts->tighten = d.mTighten ? 1 : 0;
    opts->max_parts = d.mMaxParts;
}

mio_mesh* mio_check_curved_jacobian(const mio_mesh* mesh,
                                    const mio_check_curved_jacobian_opts* opts,
                                    mio_check_curved_jacobian_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_check_curved_jacobian_warnings().clear();
        capi_require(mesh, "meshio++: check_curved_jacobian: mesh is NULL");
        mio_check_curved_jacobian_opts defaults;
        mio_check_curved_jacobian_opts_init(&defaults);
        const mio_check_curved_jacobian_opts& r_opts = opts ? *opts : defaults;
        meshioplusplus::CheckCurvedJacobianOptions o;
        o.mAttach = r_opts.attach != 0;
        o.mTighten = r_opts.tighten != 0;
        o.mMaxParts = r_opts.max_parts;
        meshioplusplus::CheckCurvedJacobianResult r =
            meshioplusplus::check_curved_jacobian(mesh->mMesh, o);
        capi_check_curved_jacobian_warnings() = capi_join_lines(r.mWarnings);
        if (report) {
            *report = mio_check_curved_jacobian_report{};
            report->num_checked = r.mNumChecked;
            report->num_valid = r.mNumValid;
            report->num_invalid = r.mNumInvalid;
            report->num_undecided = r.mNumUndecided;
            report->num_skipped = r.mNumSkipped;
            report->worst_cell = r.mWorstCell;
            report->num_warnings = static_cast<int64_t>(r.mWarnings.size());
            report->min_bound = r.mMinBound;
            report->min_sampled = r.mMinSampled;
            report->min_scaled = r.mMinScaled;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_check_curved_jacobian_warnings(char* buf, int64_t buflen) {
    return capi_copy_warnings(capi_check_curved_jacobian_warnings(), buf, buflen);
}

void mio_untangle_curved_opts_init(mio_untangle_curved_opts* opts) {
    if (!opts)
        return;
    *opts = mio_untangle_curved_opts{};
    const meshioplusplus::UntangleCurvedOptions d;
    opts->fix_boundary = d.mFixBoundary ? 1 : 0;
    opts->move_corners = d.mMoveCorners ? 1 : 0;
    opts->target = d.mTarget;
    opts->max_iterations = d.mMaxIterations;
    opts->rings = d.mRings;
}

mio_mesh* mio_untangle_curved(const mio_mesh* mesh, const mio_untangle_curved_opts* opts,
                              mio_untangle_curved_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_untangle_curved_warnings().clear();
        capi_require(mesh, "meshio++: untangle_curved: mesh is NULL");
        mio_untangle_curved_opts defaults;
        mio_untangle_curved_opts_init(&defaults);
        const mio_untangle_curved_opts& r_opts = opts ? *opts : defaults;
        meshioplusplus::UntangleCurvedOptions o;
        o.mFixBoundary = r_opts.fix_boundary != 0;
        if (r_opts.num_frozen < 0 || (r_opts.num_frozen > 0 && !r_opts.frozen))
            throw std::invalid_argument(
                "meshio++: untangle_curved: frozen is NULL or its count negative");
        o.mFrozen.assign(r_opts.frozen, r_opts.frozen + r_opts.num_frozen);
        o.mMoveCorners = r_opts.move_corners != 0;
        o.mTarget = r_opts.target;
        o.mMaxIterations = r_opts.max_iterations;
        o.mRings = r_opts.rings;
        meshioplusplus::UntangleCurvedResult r = meshioplusplus::untangle_curved(mesh->mMesh, o);
        capi_untangle_curved_warnings() = capi_join_lines(r.mWarnings);
        if (report) {
            *report = mio_untangle_curved_report{};
            report->num_checked = r.mNumChecked;
            report->num_skipped = r.mNumSkipped;
            report->num_invalid_before = r.mNumInvalidBefore;
            report->num_invalid_after = r.mNumInvalidAfter;
            report->num_moved = r.mNumMoved;
            report->iterations = r.mIterations;
            report->num_warnings = static_cast<int64_t>(r.mWarnings.size());
            report->min_scaled_before = r.mMinScaledBefore;
            report->min_scaled_after = r.mMinScaledAfter;
            report->max_displacement = r.mMaxDisplacement;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_untangle_curved_warnings(char* buf, int64_t buflen) {
    return capi_copy_warnings(capi_untangle_curved_warnings(), buf, buflen);
}

void mio_sweep_path_opts_init(mio_sweep_path_opts* opts) {
    if (!opts)
        return;
    *opts = mio_sweep_path_opts{};
    const meshioplusplus::SweepPathOptions d;
    opts->smooth_rail = d.mSmoothRailBspline ? 1 : 0;
    opts->subdivisions = d.mSubdivisions;
    opts->scale_start = d.mScaleStart;
    opts->scale_end = d.mScaleEnd;
    opts->twist = d.mTwistDeg;
    opts->closed = d.mClosed ? 1 : 0;
    opts->cap_ends = d.mCapEnds ? 1 : 0;
    std::copy(d.mUp.begin(), d.mUp.end(), opts->up);
    opts->in_place = d.mInPlace ? 1 : 0;
    opts->allow_folded = d.mAllowFolded ? 1 : 0;
    opts->record_layers = d.mRecordLayers ? 1 : 0;
    opts->max_cells = d.mMaxCells;
}

mio_mesh* mio_sweep_path(const mio_mesh* mesh, const mio_mesh* rail,
                         const mio_sweep_path_opts* opts, mio_sweep_path_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_sweep_path_warnings().clear();
        capi_require(mesh, "meshio++: sweep_path: mesh is NULL");
        mio_sweep_path_opts defaults;
        mio_sweep_path_opts_init(&defaults);
        const mio_sweep_path_opts& r_opts = opts ? *opts : defaults;
        meshioplusplus::SweepPathOptions o;
        if (r_opts.num_rail_points < 0 || (r_opts.num_rail_points > 0 && !r_opts.rail_points))
            throw std::invalid_argument(
                "meshio++: sweep_path: rail_points is NULL or its count negative");
        for (int64_t i = 0; i < r_opts.num_rail_points; ++i)
            o.mRailPoints.push_back({r_opts.rail_points[3 * i], r_opts.rail_points[3 * i + 1],
                                     r_opts.rail_points[3 * i + 2]});
        o.mSmoothRailBspline = r_opts.smooth_rail != 0;
        o.mSubdivisions = capi_int(r_opts.subdivisions);
        o.mScaleStart = r_opts.scale_start;
        o.mScaleEnd = r_opts.scale_end;
        o.mTwistDeg = r_opts.twist;
        o.mClosed = r_opts.closed != 0;
        o.mCapEnds = r_opts.cap_ends != 0;
        std::copy(r_opts.up, r_opts.up + 3, o.mUp.begin());
        o.mInPlace = r_opts.in_place != 0;
        o.mAllowFolded = r_opts.allow_folded != 0;
        o.mRecordLayers = r_opts.record_layers != 0;
        o.mMaxCells = r_opts.max_cells;
        meshioplusplus::SweepPathResult r =
            rail ? meshioplusplus::sweep_path(mesh->mMesh, rail->mMesh, o)
                 : meshioplusplus::sweep_path(mesh->mMesh, o);
        capi_sweep_path_warnings() = capi_join_lines(r.mSweep.mWarnings);
        if (report) {
            *report = mio_sweep_path_report{};
            report->num_layers = r.mNumLayers;
            report->num_cells = r.mSweep.mNumCells;
            report->num_hexahedra = r.mSweep.mNumHexahedra;
            report->num_wedges = r.mSweep.mNumWedges;
            report->num_quads = r.mSweep.mNumQuads;
            report->num_cap_triangles = r.mNumCapTriangles;
            report->num_flipped = r.mSweep.mNumFlipped;
            report->num_folded = r.mNumFolded;
            report->num_warnings = static_cast<int64_t>(r.mSweep.mWarnings.size());
            report->length = r.mLength;
            report->holonomy = r.mHolonomyDeg;
            report->min_scaled_jacobian = r.mSweep.mMinScaledJacobian;
        }
        return new mio_mesh{std::move(r.mSweep.mMesh)};
    });
}

int64_t mio_sweep_path_warnings(char* buf, int64_t buflen) {
    return capi_copy_warnings(capi_sweep_path_warnings(), buf, buflen);
}

void mio_loft_opts_init(mio_loft_opts* opts) {
    if (!opts)
        return;
    *opts = mio_loft_opts{};
    const meshioplusplus::LoftOptions d;
    opts->subdivisions_per_span = d.mSubdivisionsPerSpan;
    opts->interpolation = meshioplusplus::loft_interpolation_name(d.mInterpolation);
    opts->closed = d.mClosed ? 1 : 0;
    opts->cap_ends = d.mCapEnds ? 1 : 0;
    opts->allow_folded = d.mAllowFolded ? 1 : 0;
    opts->record_layers = d.mRecordLayers ? 1 : 0;
    opts->max_cells = d.mMaxCells;
}

mio_mesh* mio_loft(const mio_mesh* const* sections, int64_t num_sections, const mio_loft_opts* opts,
                   mio_loft_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_loft_warnings().clear();
        if (num_sections < 0 || (num_sections > 0 && !sections))
            throw std::invalid_argument("meshio++: loft: sections is NULL or its count negative");
        std::vector<const meshioplusplus::Mesh*> meshes;
        for (int64_t i = 0; i < num_sections; ++i) {
            capi_require(sections[i], "meshio++: loft: a section is NULL");
            meshes.push_back(&sections[i]->mMesh);
        }
        mio_loft_opts defaults;
        mio_loft_opts_init(&defaults);
        const mio_loft_opts& r_opts = opts ? *opts : defaults;
        meshioplusplus::LoftOptions o;
        o.mSubdivisionsPerSpan = capi_int(r_opts.subdivisions_per_span);
        if (r_opts.interpolation)
            o.mInterpolation = meshioplusplus::loft_interpolation_from_name(r_opts.interpolation);
        o.mClosed = r_opts.closed != 0;
        o.mCapEnds = r_opts.cap_ends != 0;
        o.mAllowFolded = r_opts.allow_folded != 0;
        o.mRecordLayers = r_opts.record_layers != 0;
        o.mMaxCells = r_opts.max_cells;
        meshioplusplus::SweepPathResult r = meshioplusplus::loft(meshes, o);
        capi_loft_warnings() = capi_join_lines(r.mSweep.mWarnings);
        if (report) {
            *report = mio_loft_report{};
            report->num_layers = r.mNumLayers;
            report->num_cells = r.mSweep.mNumCells;
            report->num_hexahedra = r.mSweep.mNumHexahedra;
            report->num_wedges = r.mSweep.mNumWedges;
            report->num_quads = r.mSweep.mNumQuads;
            report->num_cap_triangles = r.mNumCapTriangles;
            report->num_flipped = r.mSweep.mNumFlipped;
            report->num_folded = r.mNumFolded;
            report->num_warnings = static_cast<int64_t>(r.mSweep.mWarnings.size());
            report->length = r.mLength;
            report->min_scaled_jacobian = r.mSweep.mMinScaledJacobian;
        }
        return new mio_mesh{std::move(r.mSweep.mMesh)};
    });
}

int64_t mio_loft_warnings(char* buf, int64_t buflen) {
    return capi_copy_warnings(capi_loft_warnings(), buf, buflen);
}

void mio_sweep_hex_opts_init(mio_sweep_hex_opts* opts) {
    if (!opts)
        return;
    *opts = mio_sweep_hex_opts{};
    const meshioplusplus::SweepHexOptions d;
    opts->source = "source";
    opts->target = "target";
    opts->wall = "";
    opts->copy_target = d.mCopyTarget ? 1 : 0;
    opts->untangle = d.mUntangle ? 1 : 0;
    opts->record_layers = d.mRecordLayers ? 1 : 0;
    opts->max_cells = d.mMaxCells;
}

mio_mesh* mio_sweep_hex(const mio_mesh* mesh, const mio_sweep_hex_opts* opts,
                        mio_sweep_hex_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_sweep_hex_warnings().clear();
        capi_require(mesh, "meshio++: sweep_hex: mesh is NULL");
        mio_sweep_hex_opts defaults;
        mio_sweep_hex_opts_init(&defaults);
        const mio_sweep_hex_opts& r_opts = opts ? *opts : defaults;
        meshioplusplus::SweepHexOptions o;
        if (r_opts.source)
            o.mSourceRegion = r_opts.source;
        if (r_opts.target)
            o.mTargetRegion = r_opts.target;
        if (r_opts.wall)
            o.mWallRegion = r_opts.wall;
        o.mCopyTarget = r_opts.copy_target != 0;
        o.mUntangle = r_opts.untangle != 0;
        o.mRecordLayers = r_opts.record_layers != 0;
        o.mMaxCells = r_opts.max_cells;
        meshioplusplus::SweepHexResult r = meshioplusplus::sweep_hex(mesh->mMesh, o);
        capi_sweep_hex_warnings() = capi_join_lines(r.mWarnings);
        if (report) {
            *report = mio_sweep_hex_report{};
            report->num_layers = r.mNumLayers;
            report->num_loops = r.mNumLoops;
            report->num_hexahedra = r.mNumHexahedra;
            report->num_wedges = r.mNumWedges;
            report->num_new_points = r.mNumNewPoints;
            report->num_inverted_placed = r.mNumInvertedPlaced;
            report->num_inverted = r.mNumInverted;
            report->num_warnings = static_cast<int64_t>(r.mWarnings.size());
            report->min_scaled_jacobian = r.mMinScaledJacobian;
            report->target_copied = r.mTargetCopied ? 1 : 0;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_sweep_hex_warnings(char* buf, int64_t buflen) {
    return capi_copy_warnings(capi_sweep_hex_warnings(), buf, buflen);
}

void mio_clean_quads_opts_init(mio_clean_quads_opts* opts) {
    if (!opts)
        return;
    *opts = mio_clean_quads_opts{};
    const meshioplusplus::CleanQuadsOptions d;
    opts->doublets = d.mDoublets ? 1 : 0;
    opts->flat_corners = d.mFlatCorners ? 1 : 0;
    opts->valence = d.mValence ? 1 : 0;
    opts->feature_angle = d.mFeatureAngleDeg;
    opts->flat_corner_angle = d.mFlatCornerDeg;
    opts->min_quality = d.mMinQuality;
    opts->max_iterations = d.mMaxIterations;
}

mio_mesh* mio_clean_quads(const mio_mesh* mesh, const mio_clean_quads_opts* opts,
                          mio_clean_quads_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_clean_quads_warnings().clear();
        capi_require(mesh, "meshio++: clean_quads: mesh is NULL");
        mio_clean_quads_opts defaults;
        mio_clean_quads_opts_init(&defaults);
        const mio_clean_quads_opts& r_opts = opts ? *opts : defaults;
        meshioplusplus::CleanQuadsOptions o;
        o.mDoublets = r_opts.doublets != 0;
        o.mFlatCorners = r_opts.flat_corners != 0;
        o.mValence = r_opts.valence != 0;
        o.mFeatureAngleDeg = r_opts.feature_angle;
        o.mFlatCornerDeg = r_opts.flat_corner_angle;
        o.mMinQuality = r_opts.min_quality;
        o.mMaxIterations = capi_int(r_opts.max_iterations);
        meshioplusplus::CleanQuadsResult r = meshioplusplus::clean_quads(mesh->mMesh, o);
        capi_clean_quads_warnings() = capi_join_lines(r.mWarnings);
        if (report) {
            *report = mio_clean_quads_report{};
            report->num_doublets = r.mNumDoublets;
            report->num_flat_corners = r.mNumFlatCorners;
            report->num_collapsed = r.mNumCollapsed;
            report->num_opened = r.mNumOpened;
            report->num_swapped = r.mNumSwapped;
            report->num_doublets_left = r.mNumDoubletsLeft;
            report->num_irregular_before = r.mNumIrregularBefore;
            report->num_irregular_after = r.mNumIrregularAfter;
            report->defect_before = r.mDefectBefore;
            report->defect_after = r.mDefectAfter;
            report->iterations = r.mIterations;
            report->num_warnings = static_cast<int64_t>(r.mWarnings.size());
            report->min_quality_before = r.mMinQualityBefore;
            report->min_quality_after = r.mMinQualityAfter;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_clean_quads_warnings(char* buf, int64_t buflen) {
    return capi_copy_warnings(capi_clean_quads_warnings(), buf, buflen);
}

void mio_pillow_hex_opts_init(mio_pillow_hex_opts* opts) {
    if (!opts)
        return;
    *opts = mio_pillow_hex_opts{};
    const meshioplusplus::PillowHexOptions d;
    opts->region = "";
    opts->thickness = d.mThickness;
    opts->iterations = d.mIterations;
    opts->rings = d.mRings;
    opts->hold_interfaces = d.mHoldInterfaces ? 1 : 0;
    opts->record_layer = d.mRecordLayer ? 1 : 0;
}

mio_mesh* mio_pillow_hex(const mio_mesh* mesh, const mio_pillow_hex_opts* opts,
                         mio_pillow_hex_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_pillow_hex_warnings().clear();
        capi_require(mesh, "meshio++: pillow_hex: mesh is NULL");
        mio_pillow_hex_opts defaults;
        mio_pillow_hex_opts_init(&defaults);
        const mio_pillow_hex_opts& r_opts = opts ? *opts : defaults;
        meshioplusplus::PillowHexOptions o;
        if (r_opts.region)
            o.mRegion = r_opts.region;
        o.mThickness = r_opts.thickness;
        o.mIterations = capi_int(r_opts.iterations);
        o.mRings = capi_int(r_opts.rings);
        o.mHoldInterfaces = r_opts.hold_interfaces != 0;
        o.mRecordLayer = r_opts.record_layer != 0;
        meshioplusplus::PillowHexResult r = meshioplusplus::pillow_hex(mesh->mMesh, o);
        capi_pillow_hex_warnings() = capi_join_lines(r.mWarnings);
        if (report) {
            *report = mio_pillow_hex_report{};
            report->num_pillows = r.mNumPillows;
            report->num_new_points = r.mNumNewPoints;
            report->num_added = r.mNumAdded;
            report->num_multi_face_before = r.mNumMultiFaceBefore;
            report->num_multi_face_after = r.mNumMultiFaceAfter;
            report->num_warnings = static_cast<int64_t>(r.mWarnings.size());
            report->min_scaled_jacobian_before = r.mMinScaledJacobianBefore;
            report->min_scaled_jacobian_after = r.mMinScaledJacobianAfter;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_pillow_hex_warnings(char* buf, int64_t buflen) {
    return capi_copy_warnings(capi_pillow_hex_warnings(), buf, buflen);
}

}  // extern "C"
