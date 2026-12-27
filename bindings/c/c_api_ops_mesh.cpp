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

static std::vector<std::int64_t>& capi_project_to_cad_outside() {
    thread_local std::vector<std::int64_t> outside;
    return outside;
}

}  // namespace

extern "C" {

void mio_project_to_cad_opts_init(mio_project_to_cad_opts* opts) {
    if (!opts)
        return;
    *opts = mio_project_to_cad_opts{};
    opts->trim_samples = 16;
}

mio_mesh* mio_project_to_cad(const mio_mesh* mesh, const mio_format_info* info,
                             const mio_project_to_cad_opts* opts,
                             mio_project_to_cad_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_project_to_cad_outside().clear();
        if (!mesh)
            throw std::invalid_argument("meshio++: project_to_cad: mesh is NULL");
        if (!info)
            throw std::invalid_argument("meshio++: format info handle is NULL");
        const auto* p_brep = std::get_if<meshioplusplus::BrepInfo>(&info->mInfo);
        if (!p_brep)
            throw std::invalid_argument(
                "meshio++: project_to_cad: the info is not a B-rep (read a CAD JSON, STEP or "
                "IGES file)");
        meshioplusplus::ProjectToCadOptions o;
        if (opts) {
            if (opts->face_array)
                o.mFaceArray = opts->face_array;
            if (opts->edge_array)
                o.mEdgeArray = opts->edge_array;
            o.mMaxDistance = opts->max_distance;
            o.mTrimSamples = opts->trim_samples == 0 ? 16 : opts->trim_samples;
        }
        meshioplusplus::ProjectToCadResult r =
            meshioplusplus::project_to_cad(mesh->mMesh, *p_brep, o);
        if (report) {
            *report = mio_project_to_cad_report{};
            report->num_projected = r.mNumProjected;
            report->num_on_edges = r.mNumOnEdges;
            report->num_corners = r.mNumCorners;
            report->num_ambiguous = r.mNumAmbiguous;
            report->num_too_far = r.mNumTooFar;
            report->num_failed = r.mNumFailed;
            report->num_outside_trim = r.mNumOutsideTrim;
            report->max_move = r.mMaxMove;
            report->num_on_curves = r.mNumOnCurves;
        }
        capi_project_to_cad_outside() = std::move(r.mOutsideTrim);
        return new mio_mesh{std::move(r.mMesh)};
    });
}

static_assert(sizeof(mio_error_size_opts) == 80, "mio_error_size_opts layout");
static_assert(offsetof(mio_error_size_opts, output) == 40, "mio_error_size_opts layout");
static_assert(offsetof(mio_error_size_opts, reserved) == 56, "mio_error_size_opts layout");
static_assert(sizeof(mio_error_size_report) == 64, "mio_error_size_report layout");
static_assert(offsetof(mio_error_size_report, max_size) == 32, "mio_error_size_report layout");

void mio_error_size_opts_init(mio_error_size_opts* opts) {
    if (!opts)
        return;
    *opts = mio_error_size_opts{};
    opts->order = 1.0;
}

mio_mesh* mio_error_size(const mio_mesh* mesh, const mio_error_size_opts* opts,
                         mio_error_size_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh)
            throw std::invalid_argument("meshio++: error_size: mesh is NULL");
        if (!opts)
            throw std::invalid_argument(
                "meshio++: error_size: opts is NULL (a target_error is "
                "required)");
        meshioplusplus::ErrorSizeOptions o;
        if (opts->error_array)
            o.mErrorArray = opts->error_array;
        o.mTargetError = opts->target_error;
        o.mOrder = opts->order;
        o.mMinSize = opts->min_size;
        o.mMaxSize = opts->max_size;
        if (opts->output)
            o.mOutputName = opts->output;
        o.mOverwrite = opts->overwrite != 0;
        meshioplusplus::ErrorSizeResult r = meshioplusplus::error_size(mesh->mMesh, o);
        if (report) {
            *report = mio_error_size_report{};
            report->num_cells = r.mNumCells;
            report->num_skipped = r.mNumSkipped;
            report->num_clamped = r.mNumClamped;
            report->min_size = r.mMinSize;
            report->max_size = r.mMaxSize;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

static_assert(sizeof(mio_conformity_opts) == 48, "mio_conformity_opts layout");
static_assert(offsetof(mio_conformity_opts, reserved) == 16, "mio_conformity_opts layout");
static_assert(sizeof(mio_conformity_report) == 104, "mio_conformity_report layout");
static_assert(offsetof(mio_conformity_report, conforming) == 56, "mio_conformity_report layout");
static_assert(offsetof(mio_conformity_report, num_warnings) == 64, "mio_conformity_report layout");

}  // extern "C"

namespace {

/// The warnings of this thread's last mio_check_conformity call.
std::string& capi_conformity_warnings() {
    thread_local std::string warnings;
    return warnings;
}

}  // namespace

extern "C" {

void mio_conformity_opts_init(mio_conformity_opts* opts) {
    if (!opts)
        return;
    *opts = mio_conformity_opts{};
    opts->tolerance = 1e-9;
    opts->attach_flags = 1;
}

mio_mesh* mio_check_conformity(const mio_mesh* mesh, const mio_conformity_opts* opts,
                               mio_conformity_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_conformity_warnings().clear();
        if (!mesh)
            throw std::invalid_argument("meshio++: check_conformity: mesh is NULL");
        mio_conformity_opts defaults;
        mio_conformity_opts_init(&defaults);
        const mio_conformity_opts& rOpts = opts ? *opts : defaults;
        meshioplusplus::ConformityOptions o;
        o.mTolerance = rOpts.tolerance;
        o.mAttachFlags = rOpts.attach_flags != 0;
        meshioplusplus::ConformityResult r = meshioplusplus::check_conformity(mesh->mMesh, o);
        std::string& warnings = capi_conformity_warnings();
        for (const std::string& w : r.mWarnings) {
            if (!warnings.empty())
                warnings += '\n';
            warnings += w;
        }
        if (report) {
            *report = mio_conformity_report{};
            report->dimension = r.mDimension;
            report->num_hanging_nodes = r.mNumHangingNodes;
            report->num_t_junctions = r.mNumTJunctions;
            report->num_partial_overlaps = r.mNumPartialOverlaps;
            report->num_unwelded_facets = r.mNumUnweldedFacets;
            report->num_boundary_facets = r.mNumBoundaryFacets;
            report->num_non_manifold_facets = r.mNumNonManifoldFacets;
            report->conforming = r.mConforming ? 1 : 0;
            report->interface_mode = r.mInterfaceMode == "weld" ? MIO_CONFORMITY_WELD
                                                                : (r.mInterfaceMode == "proximity"
                                                                       ? MIO_CONFORMITY_PROXIMITY
                                                                       : MIO_CONFORMITY_CONFORMING);
            report->num_warnings = static_cast<int64_t>(r.mWarnings.size());
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_check_conformity_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_conformity_warnings(), buf, buflen);
    });
}

static_assert(sizeof(mio_check_tetrahedra_opts) == 40, "mio_check_tetrahedra_opts layout");
static_assert(sizeof(mio_check_tetrahedra_report) == 96, "mio_check_tetrahedra_report layout");
static_assert(offsetof(mio_check_tetrahedra_report, min_volume) == 32 &&
                  offsetof(mio_check_tetrahedra_report, valid) == 48 &&
                  offsetof(mio_check_tetrahedra_report, num_warnings) == 56,
              "mio_check_tetrahedra_report layout");

}  // extern "C"

namespace {

/// The warnings of this thread's last mio_check_tetrahedra call.
std::string& capi_tetrahedra_warnings() {
    thread_local std::string warnings;
    return warnings;
}

}  // namespace

extern "C" {

void mio_check_tetrahedra_opts_init(mio_check_tetrahedra_opts* opts) {
    if (!opts)
        return;
    *opts = mio_check_tetrahedra_opts{};
    opts->zero_volume_factor = meshioplusplus::TetrahedraCheckOptions{}.mZeroVolumeFactor;
}

mio_status mio_check_tetrahedra(const mio_mesh* mesh, const mio_check_tetrahedra_opts* opts,
                                mio_check_tetrahedra_report* report) {
    return guarded([&]() -> mio_status {
        capi_tetrahedra_warnings().clear();
        capi_require_arg(mesh, "check_tetrahedra: mesh");
        capi_require_arg(report, "check_tetrahedra: report");
        meshioplusplus::TetrahedraCheckOptions o;
        if (opts)
            o.mZeroVolumeFactor = opts->zero_volume_factor;
        const meshioplusplus::TetrahedraCheckResult r =
            meshioplusplus::check_tetrahedra(mesh->mMesh, o);
        std::string& warnings = capi_tetrahedra_warnings();
        for (const std::string& w : r.mWarnings) {
            if (!warnings.empty())
                warnings += '\n';
            warnings += w;
        }
        *report = mio_check_tetrahedra_report{};
        report->num_tetrahedra = r.mNumTetrahedra;
        report->num_inverted = r.mNumInverted;
        report->num_degenerate = r.mNumDegenerate;
        report->num_overlaps = r.mNumOverlaps;
        report->min_volume = r.mMinVolume;
        report->max_volume = r.mMaxVolume;
        report->valid = r.mValid ? 1 : 0;
        report->num_warnings = static_cast<int64_t>(r.mWarnings.size());
        return MIO_OK;
    });
}

int64_t mio_check_tetrahedra_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_tetrahedra_warnings(), buf, buflen);
    });
}

static_assert(sizeof(mio_diagnose_opts) == 64, "mio_diagnose_opts layout");
static_assert(offsetof(mio_diagnose_opts, max_listed) == 24 &&
                  offsetof(mio_diagnose_opts, relative) == 32 &&
                  offsetof(mio_diagnose_opts, reserved) == 48,
              "mio_diagnose_opts layout");
static_assert(MIO_DIAGNOSE_CLEAN == static_cast<int>(meshioplusplus::DiagnoseVerdict::Clean) &&
                  MIO_DIAGNOSE_REPAIRABLE ==
                      static_cast<int>(meshioplusplus::DiagnoseVerdict::Repairable) &&
                  MIO_DIAGNOSE_DEFECTIVE ==
                      static_cast<int>(meshioplusplus::DiagnoseVerdict::Defective),
              "mio_diagnose_verdict values");

}  // extern "C"

namespace {

/// The JSON report of this thread's last mio_diagnose call.
std::string& capi_diagnose_report() {
    thread_local std::string report;
    return report;
}

}  // namespace

extern "C" {

void mio_diagnose_opts_init(mio_diagnose_opts* opts) {
    if (!opts)
        return;
    const meshioplusplus::DiagnoseOptions defaults;
    *opts = mio_diagnose_opts{};
    opts->tolerance = defaults.mTolerance;
    opts->needle_ratio = defaults.mNeedleRatio;
    opts->cap_angle = defaults.mCapAngle;
    opts->max_listed = defaults.mMaxListed;
    opts->relative = defaults.mRelative ? 1 : 0;
    opts->check_intersections = defaults.mCheckIntersections ? 1 : 0;
    opts->quality = defaults.mQuality ? 1 : 0;
}

mio_status mio_diagnose(const mio_mesh* mesh, const mio_diagnose_opts* opts, int32_t* verdict) {
    return guarded([&]() -> mio_status {
        capi_diagnose_report().clear();
        capi_require_arg(mesh, "diagnose: mesh");
        meshioplusplus::DiagnoseOptions o;
        if (opts) {
            o.mTolerance = opts->tolerance;
            o.mNeedleRatio = opts->needle_ratio;
            o.mCapAngle = opts->cap_angle;
            o.mMaxListed = opts->max_listed;
            o.mRelative = opts->relative != 0;
            o.mCheckIntersections = opts->check_intersections != 0;
            o.mQuality = opts->quality != 0;
        }
        const meshioplusplus::DiagnoseReport r = meshioplusplus::diagnose(mesh->mMesh, o);
        capi_diagnose_report() = meshioplusplus::diagnose_report_json(r);
        if (verdict)
            *verdict = static_cast<int32_t>(r.mVerdict);
        return MIO_OK;
    });
}

int64_t mio_diagnose_report_json(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative report buffer length");
        return copy_string(capi_diagnose_report(), buf, buflen);
    });
}

static_assert(sizeof(mio_boundary_layer_opts) == 64, "mio_boundary_layer_opts layout");
static_assert(offsetof(mio_boundary_layer_opts, num_layers) == 24,
              "mio_boundary_layer_opts layout");
static_assert(sizeof(mio_boundary_layer_report) == 128, "mio_boundary_layer_report layout");
static_assert(offsetof(mio_boundary_layer_report, cap_closed) == 88,
              "mio_boundary_layer_report layout");
static_assert(offsetof(mio_boundary_layer_opts, collapse) == 40, "mio_boundary_layer_opts layout");
static_assert(offsetof(mio_boundary_layer_opts, reserved) == 56, "mio_boundary_layer_opts layout");
static_assert(offsetof(mio_boundary_layer_report, num_fewer_layers) == 96,
              "mio_boundary_layer_report layout");
static_assert(offsetof(mio_boundary_layer_report, reserved) == 112,
              "mio_boundary_layer_report layout");

void mio_boundary_layer_opts_init(mio_boundary_layer_opts* opts) {
    if (!opts)
        return;
    *opts = mio_boundary_layer_opts{};
    const meshioplusplus::BoundaryLayerOptions d;
    opts->growth = d.mGrowth;
    opts->collision_fraction = d.mCollisionFraction;
    opts->num_layers = d.mNumLayers;
    opts->smooth_iterations = d.mSmoothIterations;
    opts->max_shrink = d.mMaxShrink;
    opts->collapse = static_cast<int32_t>(d.mCollapse);
    opts->normal_smooth_iterations = d.mNormalSmoothIterations;
    opts->front_check = d.mFrontCheck ? 1 : 0;
}

mio_mesh* mio_boundary_layer(const mio_mesh* mesh, const mio_boundary_layer_opts* opts,
                             mio_boundary_layer_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh)
            throw std::invalid_argument("meshio++: boundary_layer: mesh is NULL");
        if (!opts)
            throw std::invalid_argument("meshio++: boundary_layer: opts is NULL (first_height)");
        meshioplusplus::BoundaryLayerOptions o;
        o.mFirstHeight = opts->first_height;
        o.mGrowth = opts->growth;
        o.mCollisionFraction = opts->collision_fraction;
        o.mNumLayers = opts->num_layers;
        o.mReverse = opts->reverse != 0;
        o.mSmoothIterations = opts->smooth_iterations;
        o.mMaxShrink = opts->max_shrink;
        // Out-of-range values reach the core, which refuses them by name.
        o.mCollapse = static_cast<meshioplusplus::BoundaryLayerCollapse>(opts->collapse);
        o.mNormalSmoothIterations = opts->normal_smooth_iterations;
        o.mFrontCheck = opts->front_check != 0;
        meshioplusplus::BoundaryLayerResult r = meshioplusplus::boundary_layer(mesh->mMesh, o);
        if (report) {
            *report = mio_boundary_layer_report{};
            report->num_cells = r.mNumCells;
            report->num_wedges = r.mNumWedges;
            report->num_hexahedra = r.mNumHexahedra;
            report->num_pyramids = r.mNumPyramids;
            report->num_tetrahedra = r.mNumTetrahedra;
            report->num_shrunk = r.mNumShrunk;
            report->num_collapsed = r.mNumCollapsed;
            report->num_not_visible = r.mNumNotVisible;
            report->min_scaled_jacobian = r.mMinScaledJacobian;
            report->min_thickness = r.mMinThickness;
            report->max_thickness = r.mMaxThickness;
            report->cap_closed = r.mCapClosed ? 1 : 0;
            report->num_fewer_layers = r.mNumFewerLayers;
            report->num_front_crossings = r.mNumFrontCrossings;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

static_assert(sizeof(mio_extrude_opts) == 96, "mio_extrude_opts layout");
static_assert(offsetof(mio_extrude_opts, offsets) == 32, "mio_extrude_opts layout");
static_assert(offsetof(mio_extrude_opts, num_layers) == 56, "mio_extrude_opts layout");
static_assert(offsetof(mio_extrude_opts, reserved) == 64, "mio_extrude_opts layout");
static_assert(sizeof(mio_revolve_opts) == 112, "mio_revolve_opts layout");
static_assert(offsetof(mio_revolve_opts, angle) == 48, "mio_revolve_opts layout");
static_assert(offsetof(mio_revolve_opts, num_layers) == 72, "mio_revolve_opts layout");
static_assert(offsetof(mio_revolve_opts, reserved) == 80, "mio_revolve_opts layout");
static_assert(sizeof(mio_sweep_report) == 128, "mio_sweep_report layout");
static_assert(offsetof(mio_sweep_report, min_scaled_jacobian) == 80, "mio_sweep_report layout");
static_assert(offsetof(mio_sweep_report, full) == 88, "mio_sweep_report layout");
static_assert(offsetof(mio_sweep_report, reserved) == 96, "mio_sweep_report layout");
static_assert(sizeof(mio_mirror_opts) == 104, "mio_mirror_opts layout");
static_assert(offsetof(mio_mirror_opts, keep_original) == 56, "mio_mirror_opts layout");
static_assert(offsetof(mio_mirror_opts, reserved) == 72, "mio_mirror_opts layout");
static_assert(sizeof(mio_mirror_report) == 72, "mio_mirror_report layout");
static_assert(offsetof(mio_mirror_report, num_warnings) == 32, "mio_mirror_report layout");

}  // extern "C"

namespace {

/// The warnings of this thread's last mio_extrude, mio_revolve and mio_mirror calls.
std::string& capi_extrude_warnings() {
    thread_local std::string warnings;
    return warnings;
}
std::string& capi_revolve_warnings() {
    thread_local std::string warnings;
    return warnings;
}
std::string& capi_mirror_warnings() {
    thread_local std::string warnings;
    return warnings;
}

void capi_join_warnings(const std::vector<std::string>& rFrom, std::string& rInto) {
    rInto.clear();
    for (const std::string& w : rFrom) {
        if (!rInto.empty())
            rInto += '\n';
        rInto += w;
    }
}

void capi_sweep_report(const meshioplusplus::SweepResult& rR, mio_sweep_report* pReport) {
    if (!pReport)
        return;
    *pReport = mio_sweep_report{};
    pReport->num_cells = rR.mNumCells;
    pReport->num_hexahedra = rR.mNumHexahedra;
    pReport->num_wedges = rR.mNumWedges;
    pReport->num_pyramids = rR.mNumPyramids;
    pReport->num_tetrahedra = rR.mNumTetrahedra;
    pReport->num_quads = rR.mNumQuads;
    pReport->num_triangles = rR.mNumTriangles;
    pReport->num_flipped = rR.mNumFlipped;
    pReport->num_on_axis = rR.mNumOnAxis;
    pReport->num_warnings = static_cast<int64_t>(rR.mWarnings.size());
    pReport->min_scaled_jacobian = rR.mMinScaledJacobian;
    pReport->full = rR.mFull ? 1 : 0;
}

}  // namespace

extern "C" {

void mio_extrude_opts_init(mio_extrude_opts* opts) {
    if (!opts)
        return;
    *opts = mio_extrude_opts{};
    const meshioplusplus::ExtrudeOptions d;
    for (int i = 0; i < 3; ++i)
        opts->direction[i] = d.mDirection[static_cast<std::size_t>(i)];
    opts->ratio = d.mRatio;
    opts->max_cells = d.mMaxCells;
    opts->num_layers = d.mNumLayers;
}

void mio_revolve_opts_init(mio_revolve_opts* opts) {
    if (!opts)
        return;
    *opts = mio_revolve_opts{};
    const meshioplusplus::RevolveOptions d;
    for (int i = 0; i < 3; ++i) {
        opts->axis_point[i] = d.mAxisPoint[static_cast<std::size_t>(i)];
        opts->axis[i] = d.mAxis[static_cast<std::size_t>(i)];
    }
    opts->angle = d.mAngle;
    opts->tolerance = d.mTolerance;
    opts->max_cells = d.mMaxCells;
    opts->num_layers = d.mNumLayers;
}

mio_mesh* mio_extrude(const mio_mesh* mesh, const mio_extrude_opts* opts,
                      mio_sweep_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_extrude_warnings().clear();
        if (!mesh)
            throw std::invalid_argument("meshio++: extrude: mesh is NULL");
        mio_extrude_opts defaults;
        mio_extrude_opts_init(&defaults);
        const mio_extrude_opts& rOpts = opts ? *opts : defaults;
        if (rOpts.num_offsets < 0 || (rOpts.num_offsets > 0 && !rOpts.offsets))
            throw std::invalid_argument("meshio++: extrude: offsets is NULL or its count negative");
        meshioplusplus::ExtrudeOptions o;
        for (int i = 0; i < 3; ++i)
            o.mDirection[static_cast<std::size_t>(i)] = rOpts.direction[i];
        o.mRatio = rOpts.ratio;
        o.mOffsets.assign(rOpts.offsets, rOpts.offsets + rOpts.num_offsets);
        o.mMaxCells = rOpts.max_cells;
        o.mNumLayers = rOpts.num_layers;
        o.mRecordLayers = rOpts.record_layers != 0;
        meshioplusplus::SweepResult r = meshioplusplus::extrude(mesh->mMesh, o);
        capi_join_warnings(r.mWarnings, capi_extrude_warnings());
        capi_sweep_report(r, report);
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_mesh* mio_revolve(const mio_mesh* mesh, const mio_revolve_opts* opts,
                      mio_sweep_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_revolve_warnings().clear();
        if (!mesh)
            throw std::invalid_argument("meshio++: revolve: mesh is NULL");
        mio_revolve_opts defaults;
        mio_revolve_opts_init(&defaults);
        const mio_revolve_opts& rOpts = opts ? *opts : defaults;
        meshioplusplus::RevolveOptions o;
        for (int i = 0; i < 3; ++i) {
            o.mAxisPoint[static_cast<std::size_t>(i)] = rOpts.axis_point[i];
            o.mAxis[static_cast<std::size_t>(i)] = rOpts.axis[i];
        }
        o.mAngle = rOpts.angle;
        o.mTolerance = rOpts.tolerance;
        o.mMaxCells = rOpts.max_cells;
        o.mNumLayers = rOpts.num_layers;
        o.mRecordLayers = rOpts.record_layers != 0;
        meshioplusplus::SweepResult r = meshioplusplus::revolve(mesh->mMesh, o);
        capi_join_warnings(r.mWarnings, capi_revolve_warnings());
        capi_sweep_report(r, report);
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_extrude_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_extrude_warnings(), buf, buflen);
    });
}

int64_t mio_revolve_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_revolve_warnings(), buf, buflen);
    });
}

void mio_mirror_opts_init(mio_mirror_opts* opts) {
    if (!opts)
        return;
    *opts = mio_mirror_opts{};
    const meshioplusplus::MirrorOptions d;
    for (int i = 0; i < 3; ++i) {
        opts->origin[i] = d.mOrigin[static_cast<std::size_t>(i)];
        opts->normal[i] = d.mNormal[static_cast<std::size_t>(i)];
    }
    opts->tolerance = d.mTolerance;
    opts->weld = d.mWeld ? 1 : 0;
}

mio_mesh* mio_mirror(const mio_mesh* mesh, const mio_mirror_opts* opts, mio_mirror_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_mirror_warnings().clear();
        if (!mesh)
            throw std::invalid_argument("meshio++: mirror: mesh is NULL");
        mio_mirror_opts defaults;
        mio_mirror_opts_init(&defaults);
        const mio_mirror_opts& rOpts = opts ? *opts : defaults;
        meshioplusplus::MirrorOptions o;
        for (int i = 0; i < 3; ++i) {
            o.mOrigin[static_cast<std::size_t>(i)] = rOpts.origin[i];
            o.mNormal[static_cast<std::size_t>(i)] = rOpts.normal[i];
        }
        o.mTolerance = rOpts.tolerance;
        o.mKeepOriginal = rOpts.keep_original != 0;
        o.mWeld = rOpts.weld != 0;
        o.mReflectVectorData = rOpts.reflect_vector_data != 0;
        meshioplusplus::MirrorResult r = meshioplusplus::mirror(mesh->mMesh, o);
        capi_join_warnings(r.mWarnings, capi_mirror_warnings());
        if (report) {
            *report = mio_mirror_report{};
            report->num_flipped_cells = r.mNumFlippedCells;
            report->num_points_on_plane = r.mNumPointsOnPlane;
            report->num_dropped_cells = r.mNumDroppedCells;
            report->num_dropped_sides = r.mNumDroppedSides;
            report->num_warnings = static_cast<int64_t>(r.mWarnings.size());
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_mirror_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_mirror_warnings(), buf, buflen);
    });
}

static_assert(sizeof(mio_tetrahedralize_opts) == 80, "mio_tetrahedralize_opts layout");
static_assert(offsetof(mio_tetrahedralize_opts, face_array) == 32,
              "mio_tetrahedralize_opts layout");
static_assert(offsetof(mio_tetrahedralize_opts, backend) == 40, "mio_tetrahedralize_opts layout");
static_assert(offsetof(mio_tetrahedralize_opts, provider) == 48, "mio_tetrahedralize_opts layout");
static_assert(offsetof(mio_tetrahedralize_opts, post_optimize) == 56,
              "mio_tetrahedralize_opts layout");
static_assert(offsetof(mio_tetrahedralize_opts, resolve_intersections) == 64 &&
                  offsetof(mio_tetrahedralize_opts, reserved) == 72,
              "mio_tetrahedralize_opts layout");
static_assert(sizeof(mio_tetrahedralize_report) == 128, "mio_tetrahedralize_report layout");
static_assert(offsetof(mio_tetrahedralize_report, boundary_preserved) == 72,
              "mio_tetrahedralize_report layout");
static_assert(offsetof(mio_tetrahedralize_report, backend_name) == 80,
              "mio_tetrahedralize_report layout");
static_assert(offsetof(mio_tetrahedralize_report, num_boundary_points_added) == 88 &&
                  offsetof(mio_tetrahedralize_report, surface_deviation) == 104,
              "mio_tetrahedralize_report layout");
static_assert(static_cast<int>(meshioplusplus::TetrahedralizeBackend::Netgen) ==
                      MIO_TETRAHEDRALIZE_BACKEND_NETGEN &&
                  static_cast<int>(meshioplusplus::TetrahedralizeBackend::Octree) ==
                      MIO_TETRAHEDRALIZE_BACKEND_OCTREE &&
                  static_cast<int>(meshioplusplus::TetrahedralizeBackend::Named) ==
                      MIO_TETRAHEDRALIZE_BACKEND_NAMED &&
                  static_cast<int>(meshioplusplus::TetrahedralizeBackend::Native) ==
                      MIO_TETRAHEDRALIZE_BACKEND_NATIVE,
              "mio_tetrahedralize_backend drifted from TetrahedralizeBackend");

}  // extern "C"

namespace meshioplusplus::capi {

// A backend name kept for the library's lifetime, for the `const char*` the
// report and mio_tet_mesher_name() hand out. The set and its mutex are
// allocated and never freed, so a pointer handed out stays valid, and a call
// still works, during static destruction.
const char* capi_tet_name(const std::string& rName) {
    static std::mutex* const s_mutex = new std::mutex;  // NOSONAR(cpp:S8474): see above
    static std::set<std::string>* const s_names = new std::set<std::string>;
    const std::lock_guard<std::mutex> lock(*s_mutex);
    return s_names->insert(rName).first->c_str();
}

}  // namespace meshioplusplus::capi

extern "C" {

int64_t mio_tet_mesher_count(void) {
    return capi_guarded_count([]() -> int64_t {
        return static_cast<int64_t>(meshioplusplus::tetrahedralize_backends().size());
    });
}

const char* mio_tet_mesher_name(int64_t index) {
    return capi_guarded_null<const char>([&]() -> const char* {
        const std::vector<std::string> names = meshioplusplus::tetrahedralize_backends();
        if (index < 0 || static_cast<std::size_t>(index) >= names.size())
            return nullptr;
        return capi_tet_name(names[static_cast<std::size_t>(index)]);
    });
}

void mio_tetrahedralize_opts_init(mio_tetrahedralize_opts* opts) {
    if (!opts)
        return;
    *opts = mio_tetrahedralize_opts{};
    const meshioplusplus::TetrahedralizeOptions d;
    opts->max_size = d.mMaxSize;
    opts->max_volume = d.mMaxVolume;
    opts->grading = d.mGrading;
    opts->max_cells = d.mMaxCells;
    opts->backend = static_cast<int32_t>(d.mBackend);
    opts->optimize_steps = d.mOptimizeSteps;
}

int mio_has_netgen(void) {
    return meshioplusplus::tetrahedralize_has_netgen() ? 1 : 0;
}

mio_mesh* mio_tetrahedralize(const mio_mesh* mesh, const mio_tetrahedralize_opts* opts,
                             mio_tetrahedralize_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh)
            throw std::invalid_argument("meshio++: tetrahedralize: mesh is NULL");
        mio_tetrahedralize_opts defaults;
        mio_tetrahedralize_opts_init(&defaults);
        const mio_tetrahedralize_opts& r_in = opts ? *opts : defaults;
        meshioplusplus::TetrahedralizeOptions o;
        // Out-of-range values reach the core, which refuses them by name.
        o.mBackend = static_cast<meshioplusplus::TetrahedralizeBackend>(r_in.backend);
        o.mMaxSize = r_in.max_size;
        o.mMaxVolume = r_in.max_volume;
        o.mGrading = r_in.grading;
        o.mOptimizeSteps = r_in.optimize_steps;
        o.mMaxCells = r_in.max_cells;
        o.mPostOptimize = r_in.post_optimize != 0;
        o.mStrictBoundary = r_in.strict_boundary != 0;
        o.mResolveIntersections = r_in.resolve_intersections != 0;
        if (r_in.face_array)
            o.mFaceArray = r_in.face_array;
        if (r_in.backend == MIO_TETRAHEDRALIZE_BACKEND_NAMED && r_in.provider)
            o.mProvider = r_in.provider;
        meshioplusplus::TetrahedralizeResult r = meshioplusplus::tetrahedralize(mesh->mMesh, o);
        if (report) {
            *report = mio_tetrahedralize_report{};
            report->num_tetrahedra = r.mNumTetrahedra;
            report->num_points = r.mNumPoints;
            report->num_new_points = r.mNumNewPoints;
            report->num_regions = r.mNumRegions;
            report->num_boundary_triangles = r.mNumBoundaryTriangles;
            report->hausdorff_to_surface = r.mHausdorffToSurface;
            report->min_dihedral_deg = r.mMinDihedralDeg;
            report->max_dihedral_deg = r.mMaxDihedralDeg;
            report->volume = r.mVolume;
            report->boundary_preserved = r.mBoundaryPreserved ? 1 : 0;
            report->boundary_subdivided = r.mBoundarySubdivided ? 1 : 0;
            report->num_boundary_points_added = r.mNumBoundaryPointsAdded;
            report->num_intersections_resolved = static_cast<int32_t>(
                std::min<std::int64_t>(r.mNumIntersectionsResolved, INT32_MAX));
            report->surface_deviation = r.mSurfaceDeviation;
            report->num_flat_tetrahedra = r.mNumFlatTetrahedra;
            report->num_forced_flat_tetrahedra = r.mNumForcedFlatTetrahedra;
            // The enum names the built-in backends; any other mesher is NAMED,
            // its name in backend_name.
            report->backend = r.mBackend == "octree"   ? MIO_TETRAHEDRALIZE_BACKEND_OCTREE
                              : r.mBackend == "netgen" ? MIO_TETRAHEDRALIZE_BACKEND_NETGEN
                              : r.mBackend == "native" ? MIO_TETRAHEDRALIZE_BACKEND_NATIVE
                                                       : MIO_TETRAHEDRALIZE_BACKEND_NAMED;
            report->backend_name = capi_tet_name(r.mBackend);
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_project_to_cad_outside_trim(int64_t* points, int64_t n) {
    return capi_guarded_count([&]() -> int64_t {
        if (n < 0 || (n > 0 && !points))
            throw std::invalid_argument("meshio++: project_to_cad: bad points buffer");
        const auto& r_o = capi_project_to_cad_outside();
        const auto count = std::min<std::int64_t>(n, static_cast<std::int64_t>(r_o.size()));
        std::copy(r_o.begin(), r_o.begin() + count, points);
        return static_cast<int64_t>(r_o.size());
    });
}

int64_t mio_mesh_cad_surface_num_untangled(void) {
    return capi_mesh_cad_state().mExtras.mNumUntangled;
}

mio_status mio_mesh_cad_surface_quad_stats(int64_t* num_quads, int64_t* num_leftover_triangles,
                                           double* min_scaled_jacobian) {
    return guarded([&]() -> mio_status {
        const auto& r_x = capi_mesh_cad_state().mExtras;
        if (num_quads)
            *num_quads = r_x.mNumQuads;
        if (num_leftover_triangles)
            *num_leftover_triangles = r_x.mNumLeftoverTriangles;
        if (min_scaled_jacobian)
            *min_scaled_jacobian = r_x.mMinQuadScaledJacobian;
        return MIO_OK;
    });
}

double mio_mesh_cad_surface_min_metric_angle(void) {
    return capi_mesh_cad_state().mExtras.mMinMetricAngleDeg;
}

int64_t mio_mesh_cad_surface_num_lopped_corners(void) {
    return static_cast<int64_t>(capi_mesh_cad_state().mExtras.mLoppedCorners.size());
}

mio_status mio_mesh_cad_surface_lopped_corner(int64_t index, int64_t* face, int64_t* point,
                                              double* angle_deg, double* lfs0, double* radius,
                                              double* turning_deg, double* stated_bound_deg,
                                              int64_t* num_forced, double* min_forced_deg,
                                              int32_t* within_two_radii, int32_t* guaranteed) {
    return guarded([&]() -> mio_status {
        const auto& r_v = capi_mesh_cad_state().mExtras.mLoppedCorners;
        if (index < 0 || static_cast<std::size_t>(index) >= r_v.size())
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: mesh_cad_surface: lopped corner index out of range");
        const auto& r_c = r_v[static_cast<std::size_t>(index)];
        if (face)
            *face = r_c.mFace;
        if (point)
            *point = r_c.mPoint;
        if (angle_deg)
            *angle_deg = r_c.mAngleDeg;
        if (lfs0)
            *lfs0 = r_c.mLfs0;
        if (radius)
            *radius = r_c.mLopRadius;
        if (turning_deg)
            *turning_deg = r_c.mTurningDeg;
        if (stated_bound_deg)
            *stated_bound_deg = r_c.mStatedBoundDeg;
        if (num_forced)
            *num_forced = r_c.mNumForced;
        if (min_forced_deg)
            *min_forced_deg = r_c.mMinForcedDeg;
        if (within_two_radii)
            *within_two_radii = r_c.mWithinTwoRadii ? 1 : 0;
        if (guaranteed)
            *guaranteed = r_c.mGuaranteed ? 1 : 0;
        return MIO_OK;
    });
}

int64_t mio_mesh_cad_surface_lopped_corner_reason(int64_t index, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        return capi_indexed_reason(capi_mesh_cad_state().mExtras.mLoppedCorners, index,
                                   "meshio++: mesh_cad_surface: lopped corner index out of range",
                                   buf, buflen);
    });
}

int64_t mio_mesh_cad_surface_num_corners(void) {
    return static_cast<int64_t>(capi_mesh_cad_state().mCorners.size());
}

mio_status mio_mesh_cad_surface_corner(int64_t index, mio_mesh_cad_corner* corner) {
    return guarded([&]() -> mio_status {
        const auto& corners = capi_mesh_cad_state().mCorners;
        capi_require_arg(corner, "mesh_cad_surface: corner");
        if (index < 0 || static_cast<std::size_t>(index) >= corners.size())
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: mesh_cad_surface: corner index out of range");
        const meshioplusplus::MeshCadCorner& c = corners[static_cast<std::size_t>(index)];
        *corner = mio_mesh_cad_corner{};
        corner->face = c.mFace;
        corner->point = c.mPoint;
        corner->u = c.mU;
        corner->v = c.mV;
        for (int k = 0; k < 3; ++k)
            corner->x[k] = c.mX[static_cast<std::size_t>(k)];
        corner->angle_deg = c.mAngleDeg;
        corner->min_forced_deg = c.mMinForcedDeg;
        corner->reach = c.mReach;
        corner->pole = c.mPole ? 1 : 0;
        return MIO_OK;
    });
}

int mio_has_occt(void) {
    return meshioplusplus::fit_cad_has_occt() ? 1 : 0;
}

mio_mesh* mio_fit_cad(const mio_mesh* mesh, const char* step_path, const mio_fit_cad_opts* opts,
                      mio_fit_cad_report* report) {
    return mio_fit_cad2(mesh, step_path, opts, nullptr, report, nullptr, nullptr);
}

mio_mesh* mio_fit_cad_ex(const mio_mesh* mesh, const char* step_path, const mio_fit_cad_opts* opts,
                         mio_fit_cad_report* report, mio_fit_cad_report_ex* report_ex) {
    return mio_fit_cad2(mesh, step_path, opts, nullptr, report, report_ex, nullptr);
}

mio_mesh* mio_fit_cad2(const mio_mesh* mesh, const char* step_path, const mio_fit_cad_opts* opts,
                       const mio_fit_cad_opts_ex* opts_ex, mio_fit_cad_report* report,
                       mio_fit_cad_report_ex* report_ex, mio_fit_cad_report_ex2* report_ex2) {
    return mio_fit_cad3(mesh, step_path, opts, opts_ex, nullptr, report, report_ex, report_ex2,
                        nullptr);
}

mio_mesh* mio_fit_cad3(const mio_mesh* mesh, const char* step_path, const mio_fit_cad_opts* opts,
                       const mio_fit_cad_opts_ex* opts_ex, const mio_fit_cad_opts_ex2* opts_ex2,
                       mio_fit_cad_report* report, mio_fit_cad_report_ex* report_ex,
                       mio_fit_cad_report_ex2* report_ex2, mio_fit_cad_report_ex3* report_ex3) {
    return mio_fit_cad4(mesh, step_path, opts, opts_ex, opts_ex2, report, report_ex, report_ex2,
                        report_ex3, nullptr);
}

mio_mesh* mio_fit_cad4(const mio_mesh* mesh, const char* step_path, const mio_fit_cad_opts* opts,
                       const mio_fit_cad_opts_ex* opts_ex, const mio_fit_cad_opts_ex2* opts_ex2,
                       mio_fit_cad_report* report, mio_fit_cad_report_ex* report_ex,
                       mio_fit_cad_report_ex2* report_ex2, mio_fit_cad_report_ex3* report_ex3,
                       mio_fit_cad_report_ex4* report_ex4) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::FitCadOptions options;
        if (opts) {
            options.mTolerance = opts->tolerance;
            options.mMeshDeflection = opts->mesh_deflection;
            options.mMaxDemotionRounds = opts->max_demotion_rounds;
            options.mExactEdges = opts->exact_edges != 0;
            options.mTypes = opts->types;
            // A struct zero-filled before these fields existed keeps freeform,
            // splitting, fillets and threads off and the defaults for the rest.
            options.mFreeform = opts->freeform != 0;
            options.mFreeformDegree = opts->freeform_degree ? opts->freeform_degree : 3;
            options.mFreeformMaxControl =
                opts->freeform_max_control ? opts->freeform_max_control : 64;
            options.mFreeformSplit = opts->freeform_split != 0;
            options.mFillets = opts->fillets != 0;
            options.mThreads = opts->threads != 0;
            options.mMergeFaces = opts->merge_faces != 0;
            if (opts->backend != MIO_FIT_CAD_AUTO && opts->backend != MIO_FIT_CAD_OCCT &&
                opts->backend != MIO_FIT_CAD_NATIVE) {
                fail(MIO_ERR_INVALID_ARG,
                     "meshio++: fit_cad: backend must be MIO_FIT_CAD_AUTO, "
                     "MIO_FIT_CAD_OCCT or MIO_FIT_CAD_NATIVE");
                return nullptr;
            }
            options.mBackend = static_cast<meshioplusplus::FitCadBackend>(opts->backend);
        }
        if (opts_ex) {
            options.mRefineSegmentation = opts_ex->refine_segmentation != 0;
            options.mRefine = capi_refine_patches_options(opts_ex->refine);
            options.mFreeformGeneral = opts_ex->freeform_general != 0;
            options.mFreeformTolerance = opts_ex->freeform_tolerance;
            options.mFreeformSmoothing = opts_ex->freeform_smoothing;
            // Zero, from a struct filled before these fields existed, reads as
            // the default; any other value is taken as given.
            if (opts_ex->max_freeform_poles != 0)
                options.mMaxFreeformPoles = opts_ex->max_freeform_poles;
            if (opts_ex->max_freeform_iterations != 0)
                options.mMaxFreeformIterations = opts_ex->max_freeform_iterations;
            options.mMaxFreeformSplits = opts_ex->max_freeform_splits;
            options.mSewTolerance = opts_ex->sew_tolerance;
            options.mExtendSurfaces = opts_ex->extend_surfaces != 0;
            options.mSnapJunctions = opts_ex->snap_junctions != 0;
            options.mFaceDeviation = opts_ex->face_deviation != 0;
        }
        if (opts_ex2) {
            // Enumerations out of range are refused by fit_cad, naming them.
            options.mFreeformMode =
                static_cast<meshioplusplus::FitCadFreeformMode>(opts_ex2->freeform_mode);
            options.mFreeformParameterization = static_cast<meshioplusplus::FitCadParameterization>(
                opts_ex2->freeform_parameterization);
            options.mExtraordinaryVertex = static_cast<meshioplusplus::FitCadExtraordinaryVertex>(
                opts_ex2->extraordinary_vertex);
            options.mLocalRefine =
                static_cast<meshioplusplus::FitCadLocalRefine>(opts_ex2->local_refine);
            // Zero reads as the default for the tolerances, budgets and sizes.
            if (opts_ex2->freeform_g1_tolerance_deg != 0.0)
                options.mFreeformG1ToleranceDeg = opts_ex2->freeform_g1_tolerance_deg;
            if (opts_ex2->freeform_max_control_points != 0)
                options.mFreeformMaxControlPoints = opts_ex2->freeform_max_control_points;
            if (opts_ex2->layout_target_patch_size != 0.0)
                options.mLayoutTargetPatchSize = opts_ex2->layout_target_patch_size;
            if (opts_ex2->layout_max_valence_deviation != 0)
                options.mLayoutMaxValenceDeviation = opts_ex2->layout_max_valence_deviation;
            options.mResegmentRounds = opts_ex2->resegment_rounds;
            options.mLayoutSnapToFeatures = opts_ex2->layout_snap_to_features != 0;
            options.mValidateBySurfaceSampling = opts_ex2->validate_by_surface_sampling != 0;
            options.mConstrainPrimitives = opts_ex2->constrain_primitives != 0;
            options.mValidationReport = opts_ex2->validation_report != 0;
            options.mValidationAcceptance = opts_ex2->validation_acceptance != 0;
            // Out of range is refused by fit_cad, naming the option.
            options.mFreeformFitSchedule = static_cast<meshioplusplus::FitCadFreeformFitSchedule>(
                opts_ex2->freeform_fit_schedule);
            options.mFreeformObjective =
                static_cast<meshioplusplus::FitCadFreeformObjective>(opts_ex2->freeform_objective);
            options.mKinematicSurfaces = opts_ex2->kinematic_surfaces != 0;
            // Out of range is refused by fit_cad, naming the option.
            options.mFreeformG1Solve =
                static_cast<meshioplusplus::FitCadNetworkG1Solve>(opts_ex2->freeform_g1_solve);
        }
        meshioplusplus::FitCadResult r =
            meshioplusplus::fit_cad(mesh->mMesh, step_path ? step_path : "", options);
        if (report) {
            *report = mio_fit_cad_report{};
            report->tolerance = r.mTolerance;
            report->volume = r.mVolume;
            report->skin_volume = r.mSkinVolume;
            report->volume_ratio = r.mVolumeRatio;
            report->max_deviation = r.mMaxDeviation;
            report->num_faces = r.mCounts.mNumFaces;
            report->num_plane = r.mCounts.mNumPlane;
            report->num_sphere = r.mCounts.mNumSphere;
            report->num_cylinder = r.mCounts.mNumCylinder;
            report->num_cone = r.mCounts.mNumCone;
            report->num_torus = r.mCounts.mNumTorus;
            report->num_faceted_faces = r.mCounts.mNumFacetedFaces;
            report->num_patches = r.mCounts.mNumPatches;
            report->num_demoted = r.mCounts.mNumDemoted;
            report->num_exact_edges = r.mNumExactEdges;
            report->num_approx_edges = r.mNumApproxEdges;
            report->num_solids = r.mNumSolids;
            report->valid = r.mValid ? 1 : 0;
            report->num_bspline = r.mNumBspline;
            report->num_split_patches = r.mNumSplitPatches;
            report->num_fillet = r.mNumFillet;
            report->num_helical = r.mNumHelical;
            report->num_variable_fillet = r.mNumVariableFillet;
            report->num_blend = r.mNumBlend;
            report->num_rounded_thread =
                static_cast<std::int32_t>(std::min<std::int64_t>(r.mNumRoundedThread, INT32_MAX));
        }
        if (report_ex) {
            *report_ex = mio_fit_cad_report_ex{};
            report_ex->num_vertex_blend = r.mNumVertexBlend;
            report_ex->num_chamfer = r.mNumChamfer;
            report_ex->num_conic_blend = r.mNumConicBlend;
            report_ex->num_tapered_thread = r.mNumTaperedThread;
            report_ex->num_variable_pitch_thread = r.mNumVariablePitchThread;
            report_ex->backend = r.mBackend == meshioplusplus::FitCadBackend::Native
                                     ? MIO_FIT_CAD_NATIVE
                                     : MIO_FIT_CAD_OCCT;
        }
        if (report_ex2) {
            *report_ex2 = mio_fit_cad_report_ex2{};
            report_ex2->refined = r.mRefined ? 1 : 0;
            report_ex2->refine_iterations = r.mRefineIterations;
            report_ex2->num_refine_splits = r.mNumRefineSplits;
            report_ex2->num_refine_merges = r.mNumRefineMerges;
            report_ex2->initial_explained_area_fraction = r.mInitialExplainedAreaFraction;
            report_ex2->explained_area_fraction = r.mExplainedAreaFraction;
            report_ex2->num_freeform_general = r.mNumFreeformGeneral;
            report_ex2->num_freeform_refinements = r.mNumFreeformRefinements;
            report_ex2->avg_freeform_poles = r.mAvgFreeformPoles;
            report_ex2->num_extended_edges = r.mNumExtendedEdges;
            report_ex2->num_snapped_junctions = r.mNumSnappedJunctions;
            report_ex2->hausdorff_max = r.mHausdorffMax;
            report_ex2->hausdorff_rms = r.mHausdorffRms;
            report_ex2->closed = r.mClosed ? 1 : 0;
            report_ex2->refinement_kept = r.mRefinementKept ? 1 : 0;
        }
        if (report_ex3) {
            *report_ex3 = mio_fit_cad_report_ex3{};
            report_ex3->brep_checked = r.mBrepChecked ? 1 : 0;
            report_ex3->freeform_mode = static_cast<std::int32_t>(r.mFreeformMode);
            report_ex3->num_freeform_adaptive = r.mNumFreeformAdaptive;
            report_ex3->num_network_patches = r.mNumNetworkPatches;
            report_ex3->num_network_edges = r.mNumNetworkEdges;
            report_ex3->num_extraordinary_vertices = r.mNumExtraordinaryVertices;
            report_ex3->num_resegmented = r.mNumResegmented;
            report_ex3->num_escalations = r.mNumEscalations;
            report_ex3->facet_area_fraction = r.mFacetAreaFraction;
            report_ex3->max_g1_angle_deg = r.mMaxG1AngleDeg;
            report_ex3->max_freeform_distance = r.mMaxFreeformDistance;
            report_ex3->rms_freeform_distance = r.mRmsFreeformDistance;
            report_ex3->num_face_records = static_cast<std::int64_t>(r.mFaces.size());
            report_ex3->num_constrained_primitives = r.mNumConstrainedPrimitives;
            report_ex3->num_constraint_groups = r.mNumConstraintGroups;
        }
        if (report_ex4) {
            *report_ex4 = mio_fit_cad_report_ex4{};
            report_ex4->validation_reported = r.mValidationReported ? 1 : 0;
            report_ex4->step_round_trip_checked = r.mStepRoundTripChecked ? 1 : 0;
            report_ex4->step_round_trip_valid = r.mStepRoundTripValid ? 1 : 0;
            report_ex4->cad_to_mesh_max = r.mCadToMeshMax;
            report_ex4->cad_to_mesh_p95 = r.mCadToMeshP95;
            report_ex4->cad_to_mesh_p99 = r.mCadToMeshP99;
            report_ex4->mesh_to_cad_max = r.mMeshToCadMax;
            report_ex4->mesh_to_cad_p95 = r.mMeshToCadP95;
            report_ex4->mesh_to_cad_p99 = r.mMeshToCadP99;
            report_ex4->normal_deviation_max_deg = r.mNormalDeviationMaxDeg;
            report_ex4->normal_deviation_p95_deg = r.mNormalDeviationP95Deg;
            report_ex4->step_round_trip_volume_ratio = r.mStepRoundTripVolumeRatio;
            report_ex4->total_freeform_control_points = r.mTotalFreeformControlPoints;
            report_ex4->num_extrusion = r.mNumExtrusion;
            report_ex4->num_revolution = r.mNumRevolution;
            report_ex4->num_kinematic_helical = r.mNumKinematicHelical;
            report_ex4->max_g1_angle_away_deg = r.mMaxG1AngleAwayDeg;
            report_ex4->max_g1_angle_at_ev_deg = r.mMaxG1AngleAtEvDeg;
            report_ex4->num_coupled_regions = r.mNumCoupledRegions;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

void mio_hausdorff_opts_init(mio_hausdorff_opts* opts) {
    if (opts)
        *opts = mio_hausdorff_opts{};
}

mio_status mio_hausdorff_distance(const mio_mesh* a, const mio_mesh* b,
                                  const mio_hausdorff_opts* opts, mio_hausdorff_report* report) {
    return guarded([&]() -> mio_status {
        capi_require_arg(a && b && report, "hausdorff_distance: a/b/report");
        meshioplusplus::HausdorffOptions options;
        if (opts) {
            options.mFaceSamples = opts->face_samples;
            options.mGridCellSize = opts->grid_cell_size;
            if (opts->region_a)
                options.mRegionA = opts->region_a;
            if (opts->region_b)
                options.mRegionB = opts->region_b;
        }
        const meshioplusplus::HausdorffResult r =
            meshioplusplus::hausdorff_distance(a->mMesh, b->mMesh, options);
        *report = mio_hausdorff_report{};
        report->distance = r.mDistance;
        report->a_to_b = r.mAtoB;
        report->b_to_a = r.mBtoA;
        report->mean_a_to_b = r.mMeanAtoB;
        report->rms_a_to_b = r.mRmsAtoB;
        report->mean_b_to_a = r.mMeanBtoA;
        report->rms_b_to_a = r.mRmsBtoA;
        report->num_samples_a = r.mNumSamplesA;
        report->num_samples_b = r.mNumSamplesB;
        for (int k = 0; k < 3; ++k) {
            report->worst_point_a[k] = r.mWorstPointA[static_cast<std::size_t>(k)];
            report->worst_point_b[k] = r.mWorstPointB[static_cast<std::size_t>(k)];
        }
        return MIO_OK;
    });
}

}  // extern "C"

namespace {

/// The warnings of this thread's last mio_find_intersections and mio_thickness calls.
std::string& capi_find_intersections_warnings() {
    thread_local std::string warnings;
    return warnings;
}
std::string& capi_thickness_warnings() {
    thread_local std::string warnings;
    return warnings;
}

}  // namespace

namespace meshioplusplus::capi {

void capi_fi_join(const std::vector<std::string>& rFrom, std::string& rInto) {
    rInto.clear();
    for (const std::string& w : rFrom) {
        if (!rInto.empty())
            rInto += '\n';
        rInto += w;
    }
}

}  // namespace meshioplusplus::capi

extern "C" {

static_assert(sizeof(mio_find_intersections_opts) == 64, "mio_find_intersections_opts layout");
static_assert(offsetof(mio_find_intersections_opts, reserved) == 32,
              "mio_find_intersections_opts layout");
static_assert(sizeof(mio_find_intersections_report) == 96, "mio_find_intersections_report layout");
static_assert(offsetof(mio_find_intersections_report, num_warnings) == 56,
              "mio_find_intersections_report layout");
static_assert(sizeof(mio_thickness_opts) == 72, "mio_thickness_opts layout");
static_assert(offsetof(mio_thickness_opts, method) == 40, "mio_thickness_opts layout");
static_assert(offsetof(mio_thickness_opts, max_normal_deviation) == 64,
              "mio_thickness_opts layout");
static_assert(sizeof(mio_thickness_report) == 144, "mio_thickness_report layout");
static_assert(offsetof(mio_thickness_report, num_warnings) == 104, "mio_thickness_report layout");
static_assert(offsetof(mio_thickness_report, p2) == 112, "mio_thickness_report layout");

void mio_find_intersections_opts_init(mio_find_intersections_opts* opts) {
    if (!opts)
        return;
    *opts = mio_find_intersections_opts{};
    opts->attach_flags = 1;
    opts->segments = 1;
}

mio_find_intersections_result* mio_find_intersections(const mio_mesh* a, const mio_mesh* b,
                                                      const mio_find_intersections_opts* opts,
                                                      mio_find_intersections_report* report) {
    return capi_guarded_null<mio_find_intersections_result>(
        [&]() -> mio_find_intersections_result* {
            capi_find_intersections_warnings().clear();
            if (!a)
                throw std::invalid_argument("meshio++: find_intersections: mesh a is NULL");
            mio_find_intersections_opts defaults;
            mio_find_intersections_opts_init(&defaults);
            const mio_find_intersections_opts& rOpts = opts ? *opts : defaults;
            meshioplusplus::FindIntersectionsOptions o;
            if (rOpts.region)
                o.mRegion = rOpts.region;
            if (rOpts.region_b)
                o.mRegionB = rOpts.region_b;
            o.mMaxPairs = rOpts.max_pairs;
            o.mAttachFlags = rOpts.attach_flags != 0;
            o.mSegments = rOpts.segments != 0;
            auto out = std::make_unique<mio_find_intersections_result>();
            out->mResult = b ? meshioplusplus::find_intersections(a->mMesh, b->mMesh, o)
                             : meshioplusplus::find_intersections(a->mMesh, o);
            const meshioplusplus::FindIntersectionsResult& r = out->mResult;
            out->mHasMeshB = b != nullptr;
            out->mHasSegments = o.mSegments;
            out->mPairs.reserve(2 * r.mPairs.size());
            for (const auto& r_pair : r.mPairs) {
                out->mPairs.push_back(r_pair[0]);
                out->mPairs.push_back(r_pair[1]);
            }
            capi_fi_join(r.mWarnings, capi_find_intersections_warnings());
            if (report) {
                *report = mio_find_intersections_report{};
                report->num_pairs = r.mNumPairs;
                report->num_triangle_pairs = r.mNumTrianglePairs;
                report->num_coplanar = r.mNumCoplanar;
                report->num_segments = r.mNumSegments;
                report->num_cells_a = r.mNumCellsA;
                report->num_cells_b = r.mNumCellsB;
                report->truncated = r.mTruncated ? 1 : 0;
                report->clean = r.mClean ? 1 : 0;
                report->num_warnings = static_cast<int64_t>(r.mWarnings.size());
            }
            return out.release();
        });
}

mio_mesh* mio_find_intersections_result_take_mesh(mio_find_intersections_result* result) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!result)
            throw std::invalid_argument("meshio++: find_intersections result is NULL");
        if (!result->mHasMesh)
            return nullptr;
        result->mHasMesh = false;
        return new mio_mesh{std::move(result->mResult.mMesh)};
    });
}

mio_mesh* mio_find_intersections_result_take_mesh_b(mio_find_intersections_result* result) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!result)
            throw std::invalid_argument("meshio++: find_intersections result is NULL");
        if (!result->mHasMeshB)
            return nullptr;
        result->mHasMeshB = false;
        return new mio_mesh{std::move(result->mResult.mMeshB)};
    });
}

mio_mesh* mio_find_intersections_result_take_segments(mio_find_intersections_result* result) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!result)
            throw std::invalid_argument("meshio++: find_intersections result is NULL");
        if (!result->mHasSegments)
            return nullptr;
        result->mHasSegments = false;
        return new mio_mesh{std::move(result->mResult.mSegments)};
    });
}

const int64_t* mio_find_intersections_result_pairs(const mio_find_intersections_result* result,
                                                   int64_t* count) {
    if (count)
        *count = result ? static_cast<int64_t>(result->mPairs.size() / 2) : 0;
    return result && !result->mPairs.empty() ? result->mPairs.data() : nullptr;
}

void mio_find_intersections_result_free(mio_find_intersections_result* result) {
    delete result;
}

int64_t mio_find_intersections_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_find_intersections_warnings(), buf, buflen);
    });
}

void mio_thickness_opts_init(mio_thickness_opts* opts) {
    if (!opts)
        return;
    *opts = mio_thickness_opts{};
    opts->direction = MIO_THICKNESS_AUTO;
    opts->attach = 1;
    opts->method = MIO_THICKNESS_RAY;
    opts->cone_angle = 15.0;
    opts->cone_rays = 16;
    opts->max_normal_deviation = 90.0;
}

mio_mesh* mio_thickness(const mio_mesh* mesh, const mio_mesh* target,
                        const mio_thickness_opts* opts, mio_thickness_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_thickness_warnings().clear();
        if (!mesh)
            throw std::invalid_argument("meshio++: thickness: mesh is NULL");
        mio_thickness_opts defaults;
        mio_thickness_opts_init(&defaults);
        const mio_thickness_opts& rOpts = opts ? *opts : defaults;
        meshioplusplus::ThicknessOptions o;
        if (rOpts.direction < MIO_THICKNESS_AUTO || rOpts.direction > MIO_THICKNESS_OUTWARD)
            throw std::invalid_argument("meshio++: thickness: unknown direction " +
                                        std::to_string(rOpts.direction));
        o.mDirection = static_cast<meshioplusplus::ThicknessDirection>(rOpts.direction);
        o.mMaxDistance = rOpts.max_distance;
        o.mThreshold = rOpts.threshold;
        if (rOpts.region)
            o.mRegion = rOpts.region;
        if (rOpts.region_target)
            o.mRegionTarget = rOpts.region_target;
        o.mAttach = rOpts.attach != 0;
        if (rOpts.method < MIO_THICKNESS_RAY || rOpts.method > MIO_THICKNESS_CONE)
            throw std::invalid_argument("meshio++: thickness: unknown method " +
                                        std::to_string(rOpts.method));
        o.mMethod = static_cast<meshioplusplus::ThicknessMethod>(rOpts.method);
        o.mTwoSided = rOpts.two_sided != 0;
        o.mConeAngleDeg = rOpts.cone_angle;
        o.mConeRays = rOpts.cone_rays;
        o.mMaxNormalDeviationDeg = rOpts.max_normal_deviation;
        meshioplusplus::ThicknessResult r =
            target ? meshioplusplus::thickness(mesh->mMesh, target->mMesh, o)
                   : meshioplusplus::thickness(mesh->mMesh, o);
        capi_fi_join(r.mWarnings, capi_thickness_warnings());
        if (report) {
            *report = mio_thickness_report{};
            report->direction = static_cast<int32_t>(r.mDirection);
            report->num_cells = r.mNumCells;
            report->num_hit = r.mNumHit;
            report->num_missed = r.mNumMissed;
            report->num_below = r.mNumBelow;
            report->min = r.mMin;
            report->max = r.mMax;
            report->mean = r.mMean;
            report->min_cell = r.mMinCell;
            for (int k = 0; k < 3; ++k)
                report->min_point[k] = r.mMinPoint[static_cast<std::size_t>(k)];
            report->max_distance = r.mMaxDistance;
            report->num_warnings = static_cast<int64_t>(r.mWarnings.size());
            report->method = static_cast<int32_t>(r.mMethod);
            report->p2 = r.mP2;
            report->p95 = r.mP95;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_thickness_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_thickness_warnings(), buf, buflen);
    });
}

}  // extern "C"

namespace {

/// The histogram and warnings of this thread's last deviation call.
struct CapiDeviationLast {
    std::vector<std::int64_t> mCounts;
    std::vector<double> mEdges;
    std::string mWarnings;
    bool mRegistered = false;
    std::array<double, 16> mMatrix{{1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1}};
};
CapiDeviationLast& capi_deviation_last() {
    thread_local CapiDeviationLast last;
    return last;
}

meshioplusplus::DeviationOptions capi_deviation_options(const mio_deviation_opts* pOpts) {
    mio_deviation_opts defaults;
    mio_deviation_opts_init(&defaults);
    const mio_deviation_opts& r = pOpts ? *pOpts : defaults;
    meshioplusplus::DeviationOptions o;
    o.mTolerance = r.tolerance;
    o.mBins = r.bins;
    o.mRangeMin = r.range_min;
    o.mRangeMax = r.range_max;
    o.mMaxNormalAngleDeg = r.max_normal_angle;
    if (r.reference_region)
        o.mReferenceRegion = r.reference_region;
    o.mAttach = r.attach != 0;
    o.mRegister = r.register_first != 0;
    return o;
}

mio_mesh* capi_deviation_finish(meshioplusplus::DeviationResult&& rR,
                                mio_deviation_report* pReport) {
    CapiDeviationLast& last = capi_deviation_last();
    last.mCounts = rR.mHistogramCounts;
    last.mEdges = rR.mHistogramEdges;
    last.mRegistered = rR.mRegistered;
    last.mMatrix = rR.mMatrix;
    capi_fi_join(rR.mWarnings, last.mWarnings);
    if (pReport) {
        *pReport = mio_deviation_report{};
        pReport->num_points = rR.mNumPoints;
        pReport->num_measured = rR.mNumMeasured;
        pReport->num_outside_range = rR.mNumOutsideRange;
        pReport->num_without_normal = rR.mNumWithoutNormal;
        pReport->min = rR.mMin;
        pReport->max = rR.mMax;
        pReport->mean = rR.mMean;
        pReport->rms = rR.mRms;
        pReport->sigma = rR.mSigma;
        for (std::size_t k = 0; k < 5; ++k)
            pReport->percentiles[k] = rR.mPercentiles[k];
        pReport->share_within = rR.mShareWithin;
        pReport->suggested_range = rR.mSuggestedRange;
        pReport->num_bins = static_cast<int64_t>(rR.mHistogramCounts.size());
        pReport->num_warnings = static_cast<int64_t>(rR.mWarnings.size());
        pReport->registered = rR.mRegistered ? 1 : 0;
        pReport->registration_rms = rR.mRegistrationRms;
    }
    return new mio_mesh{std::move(rR.mMesh)};
}

}  // namespace

extern "C" {

static_assert(offsetof(mio_deviation_opts, register_first) == 52, "mio_deviation_opts layout");
static_assert(offsetof(mio_deviation_report, registered) == 144, "mio_deviation_report layout");
static_assert(sizeof(mio_deviation_opts) == 88, "mio_deviation_opts layout");
static_assert(offsetof(mio_deviation_opts, reserved) == 56, "mio_deviation_opts layout");
static_assert(sizeof(mio_deviation_report) == 176, "mio_deviation_report layout");
static_assert(offsetof(mio_deviation_report, num_warnings) == 136, "mio_deviation_report layout");

void mio_deviation_opts_init(mio_deviation_opts* opts) {
    if (!opts)
        return;
    *opts = mio_deviation_opts{};
    opts->bins = 20;
    opts->max_normal_angle = 90.0;
    opts->attach = 1;
}

mio_mesh* mio_deviation(const mio_mesh* scan, const mio_mesh* reference,
                        const mio_deviation_opts* opts, mio_deviation_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_deviation_last() = CapiDeviationLast{};
        if (!scan || !reference)
            throw std::invalid_argument("meshio++: deviation: scan or reference is NULL");
        return capi_deviation_finish(
            meshioplusplus::deviation(scan->mMesh, reference->mMesh, capi_deviation_options(opts)),
            report);
    });
}

mio_mesh* mio_deviation_primitive(const mio_mesh* scan, int32_t type, const double params[10],
                                  const mio_deviation_opts* opts, mio_deviation_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_deviation_last() = CapiDeviationLast{};
        if (!scan || !params)
            throw std::invalid_argument("meshio++: deviation: scan or params is NULL");
        std::array<double, 10> p{};
        std::copy(params, params + 10, p.begin());
        return capi_deviation_finish(meshioplusplus::deviation_to_primitive(
                                         scan->mMesh, type, p, capi_deviation_options(opts)),
                                     report);
    });
}

int64_t mio_deviation_histogram(int64_t* counts, double* edges, int64_t capacity) {
    return capi_guarded_count([&]() -> int64_t {
        if (capacity < 0)
            throw std::invalid_argument("meshio++: negative histogram capacity");
        const CapiDeviationLast& last = capi_deviation_last();
        const std::size_t n = last.mCounts.size();
        const std::size_t take = std::min(n, static_cast<std::size_t>(capacity));
        if (counts)
            std::copy(last.mCounts.begin(),
                      last.mCounts.begin() + static_cast<std::ptrdiff_t>(take), counts);
        if (edges && !last.mEdges.empty())
            std::copy(last.mEdges.begin(),
                      last.mEdges.begin() + static_cast<std::ptrdiff_t>(take + (take > 0 ? 1 : 0)),
                      edges);
        return static_cast<int64_t>(n);
    });
}

int64_t mio_deviation_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_deviation_last().mWarnings, buf, buflen);
    });
}

int64_t mio_deviation_matrix(double matrix[16]) {
    return capi_guarded_count([&]() -> int64_t {
        if (!matrix)
            throw std::invalid_argument("meshio++: deviation: matrix is NULL");
        const CapiDeviationLast& last = capi_deviation_last();
        std::copy(last.mMatrix.begin(), last.mMatrix.end(), matrix);
        return last.mRegistered ? 1 : 0;
    });
}

}  // extern "C"

namespace {

/// The regions and warnings of this thread's last mio_deviation_regions call.
struct CapiDeviationRegionsLast {
    std::vector<meshioplusplus::DeviationRegionRecord> mRegions;
    std::string mWarnings;
};
CapiDeviationRegionsLast& capi_deviation_regions_last() {
    thread_local CapiDeviationRegionsLast last;
    return last;
}
std::string& capi_exaggerate_warnings() {
    thread_local std::string warnings;
    return warnings;
}

const meshioplusplus::DeviationRegionRecord& capi_deviation_region(int64_t Index) {
    const auto& regions = capi_deviation_regions_last().mRegions;
    if (Index < 0 || static_cast<std::size_t>(Index) >= regions.size())
        throw std::invalid_argument("meshio++: deviation_regions: region index " +
                                    std::to_string(Index) + " out of range");
    return regions[static_cast<std::size_t>(Index)];
}

}  // namespace

extern "C" {

static_assert(sizeof(mio_deviation_regions_opts) == 64, "mio_deviation_regions_opts layout");
static_assert(sizeof(mio_deviation_regions_report) == 72, "mio_deviation_regions_report layout");
static_assert(sizeof(mio_deviation_region_info) == 136, "mio_deviation_region_info layout");
static_assert(offsetof(mio_deviation_region_info, bounds) == 72,
              "mio_deviation_region_info layout");

void mio_deviation_regions_opts_init(mio_deviation_regions_opts* opts) {
    if (!opts)
        return;
    *opts = mio_deviation_regions_opts{};
}

mio_mesh* mio_deviation_regions(const mio_mesh* mesh, const mio_deviation_regions_opts* opts,
                                mio_deviation_regions_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_deviation_regions_last() = CapiDeviationRegionsLast{};
        if (!mesh || !opts)
            throw std::invalid_argument("meshio++: deviation_regions: mesh or opts is NULL");
        meshioplusplus::DeviationRegionsOptions o;
        o.mTolerance = opts->tolerance;
        o.mMinArea = opts->min_area;
        if (opts->field)
            o.mField = opts->field;
        if (opts->prefix)
            o.mPrefix = opts->prefix;
        meshioplusplus::DeviationRegionsResult r =
            meshioplusplus::deviation_regions(mesh->mMesh, o);
        CapiDeviationRegionsLast& last = capi_deviation_regions_last();
        capi_fi_join(r.mWarnings, last.mWarnings);
        if (report) {
            *report = mio_deviation_regions_report{};
            report->num_regions = static_cast<int64_t>(r.mRegions.size());
            report->num_excess = r.mNumExcess;
            report->num_missing = r.mNumMissing;
            report->num_dropped = r.mNumDropped;
            report->num_warnings = static_cast<int64_t>(r.mWarnings.size());
        }
        last.mRegions = std::move(r.mRegions);
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_status mio_deviation_region_get(int64_t index, mio_deviation_region_info* info) {
    return guarded([&]() -> mio_status {
        capi_require_arg(info, "deviation_regions: info");
        const meshioplusplus::DeviationRegionRecord& g = capi_deviation_region(index);
        *info = mio_deviation_region_info{};
        info->sign = g.mSign;
        info->num_cells = g.mNumCells;
        info->area = g.mArea;
        info->extreme = g.mExtreme;
        info->mean = g.mMean;
        info->volume = g.mVolume;
        for (std::size_t k = 0; k < 3; ++k)
            info->centroid[k] = g.mCentroid[k];
        for (std::size_t k = 0; k < 6; ++k)
            info->bounds[k] = g.mBounds[k];
        return MIO_OK;
    });
}

int64_t mio_deviation_region_name(int64_t index, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative name buffer length");
        return copy_string(capi_deviation_region(index).mName, buf, buflen);
    });
}

static_assert(sizeof(mio_exaggerate_opts) == 64, "mio_exaggerate_opts layout");
static_assert(sizeof(mio_exaggerate_report) == 64, "mio_exaggerate_report layout");
static_assert(sizeof(mio_colorize_opts) == 96, "mio_colorize_opts layout");
static_assert(offsetof(mio_colorize_opts, symmetric) == 56, "mio_colorize_opts layout");
static_assert(sizeof(mio_colorize_report) == 56, "mio_colorize_report layout");

void mio_exaggerate_opts_init(mio_exaggerate_opts* opts) {
    if (!opts)
        return;
    *opts = mio_exaggerate_opts{};
    opts->scale = 10.0;
    opts->smooth_fraction = 0.01;
}

mio_mesh* mio_exaggerate(const mio_mesh* mesh, const mio_exaggerate_opts* opts,
                         mio_exaggerate_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_exaggerate_warnings().clear();
        if (!mesh)
            throw std::invalid_argument("meshio++: exaggerate: mesh is NULL");
        mio_exaggerate_opts defaults;
        mio_exaggerate_opts_init(&defaults);
        const mio_exaggerate_opts& r = opts ? *opts : defaults;
        meshioplusplus::ExaggerateOptions o;
        if (r.field)
            o.mField = r.field;
        o.mScale = r.scale;
        o.mClamp = r.clamp;
        o.mSmoothFraction = r.smooth_fraction;
        meshioplusplus::ExaggerateResult res = meshioplusplus::exaggerate(mesh->mMesh, o);
        capi_fi_join(res.mWarnings, capi_exaggerate_warnings());
        if (report) {
            *report = mio_exaggerate_report{};
            report->clamp = res.mClamp;
            report->radius = res.mRadius;
            report->num_moved = res.mNumMoved;
            report->num_warnings = static_cast<int64_t>(res.mWarnings.size());
        }
        return new mio_mesh{std::move(res.mMesh)};
    });
}

int64_t mio_exaggerate_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_exaggerate_warnings(), buf, buflen);
    });
}

void mio_colorize_opts_init(mio_colorize_opts* opts) {
    if (!opts)
        return;
    *opts = mio_colorize_opts{};
    opts->component = -1;
}

mio_mesh* mio_colorize(const mio_mesh* mesh, const mio_colorize_opts* opts,
                       mio_colorize_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh || !opts || !opts->field)
            throw std::invalid_argument("meshio++: colorize: mesh, opts or opts->field is NULL");
        meshioplusplus::ColorizeOptions o;
        o.mField = opts->field;
        if (opts->cmap)
            o.mCmap = opts->cmap;
        o.mVMin = opts->vmin;
        o.mVMax = opts->vmax;
        if (opts->nan_color)
            o.mNanColor = opts->nan_color;
        o.mSteps = opts->steps;
        o.mComponent = opts->component;
        o.mSymmetric = opts->symmetric != 0;
        meshioplusplus::ColorizeResult r = meshioplusplus::colorize(mesh->mMesh, o);
        if (report) {
            *report = mio_colorize_report{};
            report->vmin = r.mVMin;
            report->vmax = r.mVMax;
            report->location = r.mLocation == "cell" ? 1 : 0;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_deviation_regions_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_deviation_regions_last().mWarnings, buf, buflen);
    });
}

void mio_region_selector_init(mio_region_selector* sel, const char* name) {
    if (!sel)
        return;
    *sel = mio_region_selector{};
    sel->name = name;
    sel->kind = -1;
    sel->dim = MIO_REGION_ANY;
    sel->tag = MIO_REGION_ANY;
}

mio_mesh* mio_edit_regions(const mio_mesh* mesh, int32_t op, const mio_region_selector* inputs,
                           int64_t num_inputs, const char* output, int64_t dim, int64_t tag,
                           int32_t keep_inputs) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        if (op < MIO_REGION_UNION || op > MIO_REGION_DELETE)
            throw std::invalid_argument("meshio++: edit_regions: op is not a mio_region_op");
        if (num_inputs < 0 || (num_inputs > 0 && !inputs))
            throw std::invalid_argument("meshio++: edit_regions: inputs is NULL");
        meshioplusplus::RegionEdit e;
        e.mOp = static_cast<meshioplusplus::RegionOp>(op);
        for (int64_t i = 0; i < num_inputs; ++i)
            e.mInputs.push_back(capi_selector(inputs + i));
        if (output)
            e.mOutputName = output;
        e.mOutputDim = dim;
        e.mOutputTag = tag;
        e.mKeepInputs = keep_inputs != 0;
        return new mio_mesh{meshioplusplus::edit_regions(mesh->mMesh, {e})};
    });
}

mio_mesh* mio_region_adjacency(const mio_mesh* mesh, const mio_region_selector* regions,
                               int64_t num_regions) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        if (num_regions < 0 || (num_regions > 0 && !regions))
            throw std::invalid_argument(
                "meshio++: region_adjacency: invalid selectors pointer/count");
        std::vector<meshioplusplus::RegionSelector> selectors;
        selectors.reserve(static_cast<std::size_t>(num_regions));
        for (int64_t i = 0; i < num_regions; ++i)
            selectors.push_back(capi_selector(regions + i));
        return new mio_mesh{meshioplusplus::region_adjacency(mesh->mMesh, selectors)};
    });
}

void mio_find_interface_opts_init(mio_find_interface_opts* opts) {
    if (opts) {
        *opts = mio_find_interface_opts{};
        opts->angle_tolerance = 30.0;
    }
}

void mio_contact_pairs_opts_init(mio_contact_pairs_opts* opts) {
    if (opts)
        *opts = mio_contact_pairs_opts{};
}

void mio_split_interface_opts_init(mio_split_interface_opts* opts) {
    if (opts)
        *opts = mio_split_interface_opts{};
}

mio_find_interface_result* mio_find_interface(const mio_mesh* mesh_a,
                                              const mio_region_selector* region_a,
                                              const mio_mesh* mesh_b,
                                              const mio_region_selector* region_b,
                                              const mio_find_interface_opts* opts) {
    return capi_guarded_null<mio_find_interface_result>([&]() {
        capi_require(mesh_a, "meshio++: find_interface: mesh_a is NULL");
        meshioplusplus::FindInterfaceOptions options;
        if (opts) {
            if (opts->mode != MIO_INTERFACE_CONFORMING && opts->mode != MIO_INTERFACE_PROXIMITY)
                throw std::invalid_argument("meshio++: find_interface: invalid mode");
            if (opts->master != MIO_INTERFACE_MASTER_A && opts->master != MIO_INTERFACE_MASTER_B)
                throw std::invalid_argument("meshio++: find_interface: invalid master side");
            options.mMode = static_cast<meshioplusplus::InterfaceMode>(opts->mode);
            options.mMaster = static_cast<meshioplusplus::InterfaceMaster>(opts->master);
            options.mGapTolerance = opts->gap_tolerance;
            options.mAngleTolerance = opts->angle_tolerance;
            options.mOverlapTolerance = opts->overlap_tolerance;
        }
        const meshioplusplus::RegionSelector selector_a = capi_selector(region_a);
        const meshioplusplus::RegionSelector selector_b = capi_selector(region_b);
        meshioplusplus::FindInterfaceResult result =
            mesh_b ? meshioplusplus::find_interface(mesh_a->mMesh, selector_a, mesh_b->mMesh,
                                                    selector_b, options)
                   : meshioplusplus::find_interface(mesh_a->mMesh, selector_a, selector_b, options);
        return new mio_find_interface_result{mio_mesh{std::move(result.mMesh)},
                                             std::move(result.mSideA), std::move(result.mSideB),
                                             result.mReport};
    });
}

const mio_mesh* mio_find_interface_result_mesh(const mio_find_interface_result* result) {
    return result ? &result->mMesh : nullptr;
}

mio_mesh* mio_find_interface_result_take_mesh(mio_find_interface_result* result) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(result, "meshio++: find_interface result is NULL");
        return new mio_mesh{std::move(result->mMesh.mMesh)};
    });
}

mio_status mio_find_interface_result_report(const mio_find_interface_result* result,
                                            int64_t* num_pairs, double* area, double* max_gap,
                                            int64_t* unmatched_a, int64_t* unmatched_b) {
    return guarded([&]() -> mio_status {
        capi_require_arg(result, "find_interface result");
        if (num_pairs)
            *num_pairs = result->mReport.mNumPairs;
        if (area)
            *area = result->mReport.mArea;
        if (max_gap)
            *max_gap = result->mReport.mMaxGap;
        if (unmatched_a)
            *unmatched_a = result->mReport.mUnmatchedA;
        if (unmatched_b)
            *unmatched_b = result->mReport.mUnmatchedB;
        return MIO_OK;
    });
}

const int64_t* mio_find_interface_result_side_a(const mio_find_interface_result* result,
                                                int64_t* count) {
    if (count)
        *count = result ? static_cast<int64_t>(result->mSideA.mEntries.Shape()[0]) : 0;
    return result && result->mSideA.mEntries.Size() > 0 ? result->mSideA.mEntries.As<std::int64_t>()
                                                        : nullptr;
}

const int64_t* mio_find_interface_result_side_b(const mio_find_interface_result* result,
                                                int64_t* count) {
    if (count)
        *count = result ? static_cast<int64_t>(result->mSideB.mEntries.Shape()[0]) : 0;
    return result && result->mSideB.mEntries.Size() > 0 ? result->mSideB.mEntries.As<std::int64_t>()
                                                        : nullptr;
}

void mio_find_interface_result_free(mio_find_interface_result* result) {
    delete result;
}

mio_contact_pairs_result* mio_contact_pairs(const mio_mesh* slave_mesh,
                                            const mio_region_selector* slave_points,
                                            const mio_mesh* master_mesh,
                                            const mio_region_selector* master_cells,
                                            const mio_contact_pairs_opts* opts) {
    return capi_guarded_null<mio_contact_pairs_result>([&]() {
        capi_require(slave_mesh, "meshio++: contact_pairs: slave mesh is NULL");
        meshioplusplus::ContactPairsOptions options;
        if (opts) {
            options.mTolerance = opts->tolerance;
            options.mRequireComplete = opts->require_complete != 0;
        }
        const meshioplusplus::RegionSelector point_selector = capi_selector(slave_points);
        const meshioplusplus::RegionSelector cell_selector = capi_selector(master_cells);
        const meshioplusplus::Mesh& master = master_mesh ? master_mesh->mMesh : slave_mesh->mMesh;
        return new mio_contact_pairs_result{meshioplusplus::contact_pairs(
            slave_mesh->mMesh, point_selector, master, cell_selector, options)};
    });
}

mio_status mio_contact_pairs_result_info(const mio_contact_pairs_result* result, int64_t* count,
                                         int64_t* unmatched_count) {
    return guarded([&]() -> mio_status {
        capi_require_arg(result, "contact_pairs result");
        if (count)
            *count = static_cast<int64_t>(result->mPairs.mSlavePoint.Size());
        if (unmatched_count)
            *unmatched_count = static_cast<int64_t>(result->mPairs.mUnmatched.Size());
        return MIO_OK;
    });
}

const int64_t* mio_contact_pairs_slave_point(const mio_contact_pairs_result* result) {
    return result && result->mPairs.mSlavePoint.Size() > 0
               ? result->mPairs.mSlavePoint.As<std::int64_t>()
               : nullptr;
}
const int64_t* mio_contact_pairs_master_cell(const mio_contact_pairs_result* result) {
    return result && result->mPairs.mMasterCell.Size() > 0
               ? result->mPairs.mMasterCell.As<std::int64_t>()
               : nullptr;
}
const int64_t* mio_contact_pairs_master_facet(const mio_contact_pairs_result* result) {
    return result && result->mPairs.mMasterFacet.Size() > 0
               ? result->mPairs.mMasterFacet.As<std::int64_t>()
               : nullptr;
}
const int64_t* mio_contact_pairs_master_subfacet(const mio_contact_pairs_result* result) {
    return result && result->mPairs.mMasterSubfacet.Size() > 0
               ? result->mPairs.mMasterSubfacet.As<std::int64_t>()
               : nullptr;
}
const double* mio_contact_pairs_local_coordinates(const mio_contact_pairs_result* result) {
    return result && result->mPairs.mLocalCoordinates.Size() > 0
               ? result->mPairs.mLocalCoordinates.As<double>()
               : nullptr;
}
const double* mio_contact_pairs_closest_point(const mio_contact_pairs_result* result) {
    return result && result->mPairs.mClosestPoint.Size() > 0
               ? result->mPairs.mClosestPoint.As<double>()
               : nullptr;
}
const double* mio_contact_pairs_gap(const mio_contact_pairs_result* result) {
    return result && result->mPairs.mGap.Size() > 0 ? result->mPairs.mGap.As<double>() : nullptr;
}
const double* mio_contact_pairs_normal(const mio_contact_pairs_result* result) {
    return result && result->mPairs.mNormal.Size() > 0 ? result->mPairs.mNormal.As<double>()
                                                       : nullptr;
}
const int64_t* mio_contact_pairs_unmatched(const mio_contact_pairs_result* result) {
    return result && result->mPairs.mUnmatched.Size() > 0
               ? result->mPairs.mUnmatched.As<std::int64_t>()
               : nullptr;
}

void mio_contact_pairs_result_free(mio_contact_pairs_result* result) {
    delete result;
}

mio_mesh* mio_split_interface(const mio_mesh* mesh, const mio_region_selector* side,
                              const mio_split_interface_opts* opts, int64_t* num_duplicated_points,
                              int64_t* num_cohesive_cells) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: split_interface: mesh is NULL");
        meshioplusplus::SplitInterfaceOptions options;
        if (opts)
            options.mAddCohesive = opts->add_cohesive != 0;
        meshioplusplus::SplitInterfaceResult result =
            meshioplusplus::split_interface(mesh->mMesh, capi_selector(side), options);
        if (num_duplicated_points)
            *num_duplicated_points = result.mNumDuplicatedPoints;
        if (num_cohesive_cells)
            *num_cohesive_cells = result.mNumCohesiveCells;
        return new mio_mesh{std::move(result.mMesh)};
    });
}

mio_status mio_mesh_remove_region(mio_mesh* mesh, int64_t index) {
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh, "mesh");
        if (index < 0 || static_cast<std::size_t>(index) >= mesh->mMesh.NumRegions())
            return fail(MIO_ERR_INVALID_ARG, "meshio++: region index out of range");
        mesh->mMesh.RemoveRegion(static_cast<std::size_t>(index));
        return MIO_OK;
    });
}

void mio_periodic_opts_init(mio_periodic_opts* opts) {
    if (!opts)
        return;
    *opts = mio_periodic_opts{};
    for (std::size_t k = 0; k < 4; ++k)
        opts->matrix[k * 5] = 1.0;
    opts->atol = 1e-8;
    opts->require_complete = 1;
}

mio_periodic_pairs* mio_match_periodic_nodes(const mio_mesh* mesh, const mio_region_selector* slave,
                                             const mio_region_selector* master,
                                             const mio_periodic_opts* opts) {
    return capi_guarded_null<mio_periodic_pairs>([&]() -> mio_periodic_pairs* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::PeriodicOptions options;
        if (opts) {
            options.mTransform = meshioplusplus::transform_from_matrix(opts->matrix);
            options.mAtol = opts->atol;
            options.mRequireComplete = opts->require_complete != 0;
        }
        return new mio_periodic_pairs{meshioplusplus::match_periodic_nodes(
            mesh->mMesh, capi_selector(slave), capi_selector(master), options)};
    });
}

mio_status mio_periodic_pairs_info(const mio_periodic_pairs* pairs, int64_t* num_pairs,
                                   int64_t* num_unmatched, int64_t* num_fixed,
                                   double* max_residual) {
    return guarded([&]() -> mio_status {
        capi_require_arg(pairs, "pairs");
        if (num_pairs)
            *num_pairs = static_cast<int64_t>(pairs->mPairs.mSlave.Size());
        if (num_unmatched)
            *num_unmatched = static_cast<int64_t>(pairs->mPairs.mUnmatched.Size());
        if (num_fixed)
            *num_fixed = pairs->mPairs.mNumFixed;
        if (max_residual)
            *max_residual = pairs->mPairs.mMaxResidual;
        return MIO_OK;
    });
}

const int64_t* mio_periodic_pairs_slave(const mio_periodic_pairs* pairs, int64_t* count) {
    if (count)
        *count = 0;
    return pairs ? capi_periodic_ids(pairs->mPairs.mSlave, count) : nullptr;
}

const int64_t* mio_periodic_pairs_master(const mio_periodic_pairs* pairs, int64_t* count) {
    if (count)
        *count = 0;
    return pairs ? capi_periodic_ids(pairs->mPairs.mMaster, count) : nullptr;
}

const int64_t* mio_periodic_pairs_unmatched(const mio_periodic_pairs* pairs, int64_t* count) {
    if (count)
        *count = 0;
    return pairs ? capi_periodic_ids(pairs->mPairs.mUnmatched, count) : nullptr;
}

void mio_periodic_pairs_free(mio_periodic_pairs* pairs) {
    delete pairs;
}

}  // extern "C"
