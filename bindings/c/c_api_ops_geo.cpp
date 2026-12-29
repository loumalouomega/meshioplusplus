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
// --- the metric toolbox (roadmap 7.4.3) ---------------------------------------

static_assert(sizeof(mio_metric_opts) == 104, "mio_metric_opts grew outside its reserved tail");
static_assert(sizeof(mio_metric_report) == 64, "mio_metric_report grew outside its reserved tail");

void mio_metric_opts_init(mio_metric_opts* opts) {
    if (!opts)
        return;
    *opts = mio_metric_opts{};
    opts->norm = 2.0;
    opts->max_sweeps = 100;
}

mio_mesh* mio_prepare_metric(const mio_mesh* mesh, const mio_metric_opts* opts,
                             mio_metric_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        if (!opts)
            throw std::invalid_argument("meshio++: prepare_metric: opts is NULL");
        if (opts->num_arrays < 0 || (opts->num_arrays > 0 && !opts->arrays))
            throw std::invalid_argument(
                "meshio++: prepare_metric: arrays is NULL or num_arrays negative");
        meshioplusplus::PrepareMetricOptions options;
        for (int64_t i = 0; i < opts->num_arrays; ++i) {
            if (!opts->arrays[i])
                throw std::invalid_argument("meshio++: prepare_metric: an array name is NULL");
            options.mArrays.emplace_back(opts->arrays[i]);
        }
        if (opts->output)
            options.mOutput = opts->output;
        options.mTargetVertices = opts->target_vertices;
        options.mNorm = opts->norm;
        options.mHmin = opts->hmin;
        options.mHmax = opts->hmax;
        options.mGradation = opts->gradation;
        options.mMaxSweeps = opts->max_sweeps;
        meshioplusplus::PrepareMetricResult r =
            meshioplusplus::prepare_metric(mesh->mMesh, options);
        if (report) {
            *report = mio_metric_report{};
            report->complexity_before = r.mComplexityBefore;
            report->complexity_after = r.mComplexityAfter;
            report->num_graded = r.mNumGraded;
            report->sweeps = r.mSweeps;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

// --- untangling (roadmap 7.4.2) -------------------------------------------------

static_assert(sizeof(mio_untangle_opts) == 72, "mio_untangle_opts grew outside its reserved tail");
static_assert(sizeof(mio_untangle_report) == 80,
              "mio_untangle_report grew outside its reserved tail");

void mio_untangle_opts_init(mio_untangle_opts* opts) {
    if (!opts)
        return;
    *opts = mio_untangle_opts{};
    opts->rings = 2;
    opts->max_sweeps = 100;
    opts->fix_boundary = 1;
}

mio_mesh* mio_untangle(const mio_mesh* mesh, const mio_untangle_opts* opts,
                       mio_untangle_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        mio_untangle_opts o;
        mio_untangle_opts_init(&o);
        if (opts)
            o = *opts;
        if (o.num_frozen < 0 || (o.num_frozen > 0 && !o.frozen))
            throw std::invalid_argument(
                "meshio++: untangle: frozen is NULL or num_frozen negative");
        meshioplusplus::UntangleOptions options;
        options.mFrozen.assign(o.frozen, o.frozen + static_cast<std::size_t>(o.num_frozen));
        options.mRings = o.rings;
        options.mMaxSweeps = o.max_sweeps;
        options.mFixBoundary = o.fix_boundary != 0;
        options.mSmooth = o.smooth != 0;
        meshioplusplus::UntangleResult r = meshioplusplus::untangle(mesh->mMesh, options);
        if (report) {
            *report = mio_untangle_report{};
            report->num_inverted_before = r.mNumInvertedBefore;
            report->num_inverted_after = r.mNumInvertedAfter;
            report->min_quality_before = r.mMinQualityBefore;
            report->min_quality_after = r.mMinQualityAfter;
            report->sweeps = r.mSweeps;
            report->moves = r.mMoves;
            report->num_quadratic_checked = r.mNumQuadraticChecked;
            report->num_quadratic_invalid = r.mNumQuadraticInvalid;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

// --- boundary-driven morphing (roadmap 7.4.1) ----------------------------------

static_assert(sizeof(mio_morph_opts) == 104, "mio_morph_opts grew outside its reserved tail");
static_assert(sizeof(mio_morph_report) == 80, "mio_morph_report grew outside its reserved tail");

void mio_morph_opts_init(mio_morph_opts* opts) {
    if (!opts)
        return;
    *opts = mio_morph_opts{};
    opts->stiffening = 1.0;
    opts->steps = 1;
    opts->tolerance = 1e-10;
    opts->fix_boundary = 1;
}

mio_mesh* mio_morph(const mio_mesh* mesh, const mio_morph_opts* opts, mio_morph_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        if (!opts || !opts->array)
            throw std::invalid_argument("meshio++: morph: opts->array is NULL");
        meshioplusplus::MorphOptions options;
        options.mArray = opts->array;
        if (opts->constrained_array)
            options.mConstrainedArray = opts->constrained_array;
        if (opts->num_constrained < 0 || (opts->num_constrained > 0 && !opts->constrained))
            throw std::invalid_argument(
                "meshio++: morph: constrained is NULL or num_constrained negative");
        options.mConstrained.assign(
            opts->constrained, opts->constrained + static_cast<std::size_t>(opts->num_constrained));
        options.mStiffening = opts->stiffening;
        options.mSteps = opts->steps;
        options.mTolerance = opts->tolerance;
        options.mMaxIterations = opts->max_iterations;
        options.mFixBoundary = opts->fix_boundary != 0;
        options.mAllowInverted = opts->allow_inverted != 0;
        meshioplusplus::MorphResult r = meshioplusplus::morph(mesh->mMesh, options);
        if (report) {
            *report = mio_morph_report{};
            report->num_constrained = r.mNumConstrained;
            report->num_free = r.mNumFree;
            report->num_inverted = r.mNumInverted;
            report->iterations = r.mIterations;
            report->max_displacement = r.mMaxDisplacement;
            report->converged = r.mConverged ? 1 : 0;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

// --- Laplacian eigenmodes (roadmap 7.3.2) --------------------------------------

static_assert(sizeof(mio_eigenmode_opts) == 56,
              "mio_eigenmode_opts grew outside its reserved tail");
static_assert(sizeof(mio_eigenmode_report) == 64,
              "mio_eigenmode_report grew outside its reserved tail");

void mio_eigenmode_opts_init(mio_eigenmode_opts* opts) {
    if (!opts)
        return;
    *opts = mio_eigenmode_opts{};
    opts->num_modes = 10;
    opts->tolerance = 1e-8;
}

mio_mesh* mio_laplacian_eigenmodes(const mio_mesh* mesh, const mio_eigenmode_opts* opts,
                                   mio_eigenmode_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        mio_eigenmode_opts o;
        mio_eigenmode_opts_init(&o);
        if (opts)
            o = *opts;
        meshioplusplus::EigenmodeOptions options;
        options.mNumModes = o.num_modes;
        options.mTolerance = o.tolerance;
        options.mMaxIterations = o.max_iterations;
        options.mIntrinsicDelaunay = o.intrinsic_delaunay != 0;
        meshioplusplus::EigenmodeResult r =
            meshioplusplus::laplacian_eigenmodes(mesh->mMesh, options);
        if (report) {
            *report = mio_eigenmode_report{};
            report->iterations = r.mIterations;
            report->max_residual = r.mMaxResidual;
            report->converged = r.mConverged ? 1 : 0;
            report->num_degenerate = r.mNumDegenerate;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

// --- rigid registration (roadmap 7.5.3, 7.3) ----------------------------------

static_assert(sizeof(mio_registration_opts) == 192,
              "mio_registration_opts grew outside its reserved tail");
static_assert(sizeof(mio_registration_report) == 200,
              "mio_registration_report grew outside its reserved tail");
static_assert(sizeof(mio_registration_ex_opts) == 264, "mio_registration_ex_opts layout");
static_assert(offsetof(mio_registration_ex_opts, source_region) == 216,
              "mio_registration_ex_opts layout");
static_assert(sizeof(mio_symmetry_plane_opts) == 112, "mio_symmetry_plane_opts layout");
static_assert(sizeof(mio_symmetry_plane_report) == 128, "mio_symmetry_plane_report layout");
static_assert(sizeof(mio_auto_align_opts) == 64, "mio_auto_align_opts layout");
static_assert(sizeof(mio_auto_align_report) == 256, "mio_auto_align_report layout");
static_assert(offsetof(mio_auto_align_report, primary) == 136, "mio_auto_align_report layout");

}  // extern "C"

namespace {

struct CapiRegisterLast {
    std::vector<double> mCandidates;
    std::string mWarnings;
};
CapiRegisterLast& capi_register_last() {
    thread_local CapiRegisterLast last;
    return last;
}
std::string& capi_symmetry_warnings() {
    thread_local std::string warnings;
    return warnings;
}
std::string& capi_auto_align_warnings() {
    thread_local std::string warnings;
    return warnings;
}

/// False (the caller fails with MIO_ERR_INVALID_ARG) on an unknown method.
bool capi_register_base(const mio_registration_opts& rO,
                        meshioplusplus::RegistrationOptions& rOptions) {
    if (rO.method == MIO_REGISTER_POINT_TO_POINT)
        rOptions.mMethod = meshioplusplus::RegistrationMethod::PointToPoint;
    else if (rO.method == MIO_REGISTER_POINT_TO_PLANE)
        rOptions.mMethod = meshioplusplus::RegistrationMethod::PointToPlane;
    else
        return false;
    rOptions.mMaxIterations = rO.max_iterations;
    rOptions.mTolerance = rO.tolerance;
    rOptions.mMaxDistance = rO.max_distance;
    for (std::size_t k = 0; k < 16; ++k)
        rOptions.mInitial[k] = rO.initial[k];
    return true;
}

constexpr const char* kCapiRegisterMethodError =
    "meshio++: register_rigid: method must be MIO_REGISTER_POINT_TO_POINT or "
    "MIO_REGISTER_POINT_TO_PLANE";

void capi_register_run(const mio_mesh* pSource, const mio_mesh* pTarget,
                       const meshioplusplus::RegistrationOptions& rOptions,
                       mio_registration_report* pReport) {
    const meshioplusplus::RegistrationResult r =
        meshioplusplus::register_rigid(pSource->mMesh, pTarget->mMesh, rOptions);
    CapiRegisterLast& last = capi_register_last();
    last.mCandidates = r.mCandidateRms;
    capi_fi_join(r.mWarnings, last.mWarnings);
    *pReport = mio_registration_report{};
    for (std::size_t k = 0; k < 16; ++k)
        pReport->matrix[k] = r.mMatrix[k];
    pReport->initial_rms = r.mInitialRms;
    pReport->rms = r.mRms;
    pReport->iterations = r.mIterations;
    pReport->num_pairs = r.mNumPairs;
    pReport->converged = r.mConverged ? 1 : 0;
    pReport->num_rejected = r.mNumRejected;
    pReport->chosen_candidate = r.mChosenCandidate;
    pReport->num_candidates = static_cast<int64_t>(r.mCandidateRms.size());
    pReport->num_warnings = static_cast<int64_t>(r.mWarnings.size());
}

}  // namespace

extern "C" {

void mio_registration_opts_init(mio_registration_opts* opts) {
    if (!opts)
        return;
    *opts = mio_registration_opts{};
    opts->method = MIO_REGISTER_POINT_TO_POINT;
    opts->max_iterations = 50;
    opts->tolerance = 1e-10;
    for (std::size_t k = 0; k < 4; ++k)
        opts->initial[5 * k] = 1.0;
}

mio_status mio_register_rigid(const mio_mesh* source, const mio_mesh* target,
                              const mio_registration_opts* opts, mio_registration_report* report) {
    return guarded([&]() -> mio_status {
        capi_register_last() = CapiRegisterLast{};
        capi_require_arg(source && target && report, "register_rigid: source/target/report");
        mio_registration_opts o;
        mio_registration_opts_init(&o);
        if (opts)
            o = *opts;
        meshioplusplus::RegistrationOptions options;
        if (!capi_register_base(o, options))
            return fail(MIO_ERR_INVALID_ARG, kCapiRegisterMethodError);
        capi_register_run(source, target, options, report);
        return MIO_OK;
    });
}

void mio_registration_ex_opts_init(mio_registration_ex_opts* opts) {
    if (!opts)
        return;
    *opts = mio_registration_ex_opts{};
    mio_registration_opts_init(&opts->base);
    opts->initial_mode = MIO_REGISTER_INITIAL_MATRIX;
    opts->symmetric_tolerance = 0.05;
}

mio_status mio_register_rigid_ex(const mio_mesh* source, const mio_mesh* target,
                                 const mio_registration_ex_opts* opts,
                                 mio_registration_report* report) {
    return guarded([&]() -> mio_status {
        capi_register_last() = CapiRegisterLast{};
        capi_require_arg(source && target && report, "register_rigid: source/target/report");
        mio_registration_ex_opts o;
        mio_registration_ex_opts_init(&o);
        if (opts)
            o = *opts;
        meshioplusplus::RegistrationOptions options;
        if (!capi_register_base(o.base, options))
            return fail(MIO_ERR_INVALID_ARG, kCapiRegisterMethodError);
        if (o.initial_mode != MIO_REGISTER_INITIAL_MATRIX &&
            o.initial_mode != MIO_REGISTER_INITIAL_AUTO)
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: register_rigid: initial_mode must be "
                        "MIO_REGISTER_INITIAL_MATRIX or MIO_REGISTER_INITIAL_AUTO");
        options.mInitialMode = static_cast<meshioplusplus::RegistrationInitial>(o.initial_mode);
        options.mSymmetricCheck = o.symmetric_check != 0;
        options.mSymmetricTolerance = o.symmetric_tolerance;
        options.mAdaptiveTrim = o.adaptive_trim;
        if (o.source_region)
            options.mSourceRegion = o.source_region;
        if (o.target_region)
            options.mTargetRegion = o.target_region;
        capi_register_run(source, target, options, report);
        return MIO_OK;
    });
}

int64_t mio_register_rigid_candidates(double* out, int64_t capacity) {
    return capi_guarded_count([&]() -> int64_t {
        if (capacity < 0)
            throw std::invalid_argument("meshio++: negative candidate capacity");
        const std::vector<double>& c = capi_register_last().mCandidates;
        const std::size_t take = std::min(c.size(), static_cast<std::size_t>(capacity));
        if (out)
            std::copy(c.begin(), c.begin() + static_cast<std::ptrdiff_t>(take), out);
        return static_cast<int64_t>(c.size());
    });
}

int64_t mio_register_rigid_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_register_last().mWarnings, buf, buflen);
    });
}

mio_status mio_register_landmarks(const double* source, const double* target, const double* weights,
                                  int64_t n, double matrix[16], double* residuals, double* rms) {
    return guarded([&]() -> mio_status {
        capi_require_arg(source && target && matrix, "register_landmarks: source/target/matrix");
        if (n < 3)
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: register_landmarks: needs at least three pairs, got " +
                            std::to_string(n));
        std::vector<std::array<double, 3>> src(static_cast<std::size_t>(n)),
            dst(static_cast<std::size_t>(n));
        for (std::size_t i = 0; i < src.size(); ++i)
            for (std::size_t k = 0; k < 3; ++k) {
                src[i][k] = source[3 * i + k];
                dst[i][k] = target[3 * i + k];
            }
        std::vector<double> w;
        if (weights)
            w.assign(weights, weights + n);
        const meshioplusplus::LandmarkResult r = meshioplusplus::register_landmarks(src, dst, w);
        std::copy(r.mMatrix.begin(), r.mMatrix.end(), matrix);
        if (residuals)
            std::copy(r.mResiduals.begin(), r.mResiduals.end(), residuals);
        if (rms)
            *rms = r.mRms;
        return MIO_OK;
    });
}

void mio_symmetry_plane_opts_init(mio_symmetry_plane_opts* opts) {
    if (!opts)
        return;
    *opts = mio_symmetry_plane_opts{};
    opts->min_share = 0.9;
    opts->max_samples = 4000;
    opts->max_iterations = 50;
}

mio_status mio_find_symmetry_plane(const mio_mesh* mesh, const mio_symmetry_plane_opts* opts,
                                   mio_symmetry_plane_report* report) {
    return guarded([&]() -> mio_status {
        capi_symmetry_warnings().clear();
        capi_require_arg(mesh && report, "find_symmetry_plane: mesh/report");
        mio_symmetry_plane_opts o;
        mio_symmetry_plane_opts_init(&o);
        if (opts)
            o = *opts;
        meshioplusplus::SymmetryPlaneOptions options;
        for (std::size_t k = 0; k < 3; ++k) {
            options.mSeedOrigin[k] = o.seed_origin[k];
            options.mSeedNormal[k] = o.seed_normal[k];
        }
        options.mTolerance = o.tolerance;
        options.mMinShare = o.min_share;
        options.mMaxSamples = o.max_samples;
        options.mMaxIterations = o.max_iterations;
        const meshioplusplus::SymmetryPlaneResult r =
            meshioplusplus::find_symmetry_plane(mesh->mMesh, options);
        capi_fi_join(r.mWarnings, capi_symmetry_warnings());
        *report = mio_symmetry_plane_report{};
        for (std::size_t k = 0; k < 3; ++k) {
            report->origin[k] = r.mOrigin[k];
            report->normal[k] = r.mNormal[k];
        }
        report->rms = r.mRms;
        report->share = r.mShare;
        report->tolerance = r.mTolerance;
        report->chosen_candidate = r.mChosenCandidate;
        report->num_candidates = static_cast<int64_t>(r.mCandidateRms.size());
        report->num_warnings = static_cast<int64_t>(r.mWarnings.size());
        return MIO_OK;
    });
}

int64_t mio_find_symmetry_plane_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_symmetry_warnings(), buf, buflen);
    });
}

void mio_auto_align_opts_init(mio_auto_align_opts* opts) {
    if (!opts)
        return;
    *opts = mio_auto_align_opts{};
    opts->angle_tolerance = 10.0;
    opts->subdivisions = 3;
}

mio_mesh* mio_auto_align(const mio_mesh* mesh, const mio_auto_align_opts* opts,
                         mio_auto_align_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_auto_align_warnings().clear();
        capi_require(mesh, "meshio++: mesh is NULL");
        mio_auto_align_opts o;
        mio_auto_align_opts_init(&o);
        if (opts)
            o = *opts;
        meshioplusplus::AutoAlignOptions options;
        options.mAngleToleranceDeg = o.angle_tolerance;
        options.mSubdivisions = o.subdivisions;
        if (o.region)
            options.mRegion = o.region;
        options.mRotateVectorData = o.rotate_vector_data != 0;
        meshioplusplus::AutoAlignResult r = meshioplusplus::auto_align(mesh->mMesh, options);
        capi_fi_join(r.mWarnings, capi_auto_align_warnings());
        if (report) {
            *report = mio_auto_align_report{};
            std::copy(r.mMatrix.begin(), r.mMatrix.end(), report->matrix);
            report->mode = r.mMode == "axis" ? MIO_AUTO_ALIGN_AXIS : MIO_AUTO_ALIGN_FACE;
            for (std::size_t k = 0; k < 3; ++k) {
                report->primary[k] = r.mPrimary[k];
                report->secondary[k] = r.mSecondary[k];
            }
            report->share = r.mShare;
            report->face_share = r.mFaceShare;
            report->axis_share = r.mAxisShare;
            report->opening_area = r.mOpeningArea;
            report->num_warnings = static_cast<int64_t>(r.mWarnings.size());
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_auto_align_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_auto_align_warnings(), buf, buflen);
    });
}

// --- point-cloud normals (roadmap 7.5.2) ---------------------------------------

static_assert(sizeof(mio_point_normals_opts) == 72,
              "mio_point_normals_opts grew outside its reserved tail");

void mio_point_normals_opts_init(mio_point_normals_opts* opts) {
    if (!opts)
        return;
    *opts = mio_point_normals_opts{};
    opts->k = 16;
    opts->orientation = MIO_NORMALS_CONSISTENT;
}

mio_mesh* mio_estimate_normals(const mio_mesh* mesh, const mio_point_normals_opts* opts,
                               int64_t* num_degenerate, int64_t* num_components) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        mio_point_normals_opts o;
        mio_point_normals_opts_init(&o);
        if (opts)
            o = *opts;
        meshioplusplus::PointNormalsOptions options;
        options.mK = o.k;
        switch (o.orientation) {
            case MIO_NORMALS_CONSISTENT:
                options.mOrientation = meshioplusplus::NormalOrientation::Consistent;
                break;
            case MIO_NORMALS_VIEWPOINT:
                options.mOrientation = meshioplusplus::NormalOrientation::Viewpoint;
                break;
            case MIO_NORMALS_NONE:
                options.mOrientation = meshioplusplus::NormalOrientation::None;
                break;
            default:
                throw std::invalid_argument(
                    "meshio++: estimate_normals: orientation must be MIO_NORMALS_CONSISTENT, "
                    "MIO_NORMALS_VIEWPOINT or MIO_NORMALS_NONE");
        }
        for (int a = 0; a < 3; ++a)
            options.mViewpoint[static_cast<std::size_t>(a)] = o.viewpoint[a];
        options.mRecordVariation = o.record_variation != 0;
        meshioplusplus::PointNormalsResult r =
            meshioplusplus::estimate_normals(mesh->mMesh, options);
        if (num_degenerate)
            *num_degenerate = r.mNumDegenerate;
        if (num_components)
            *num_components = r.mNumComponents;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

// --- surface reconstruction (roadmap 7.5.2) -----------------------------------

static_assert(sizeof(mio_reconstruct_surface_opts) == 96,
              "mio_reconstruct_surface_opts grew outside its reserved tail");
static_assert(sizeof(mio_reconstruct_surface_report) == 104,
              "mio_reconstruct_surface_report grew outside its reserved tail");

void mio_reconstruct_surface_opts_init(mio_reconstruct_surface_opts* opts) {
    if (!opts)
        return;
    *opts = mio_reconstruct_surface_opts{};
    const meshioplusplus::ReconstructSurfaceOptions d;
    opts->k = d.mK;
    opts->estimate_normals = d.mEstimateNormals ? 1 : 0;
    opts->normals_k = d.mNormalsK;
    opts->max_cells = d.mMaxCells;
    opts->method = static_cast<int32_t>(d.mMethod);
    opts->depth = static_cast<int32_t>(d.mDepth);
    opts->point_weight = d.mPointWeight;
    opts->samples_per_node = d.mSamplesPerNode;
}

mio_mesh* mio_reconstruct_surface(const mio_mesh* mesh, const mio_reconstruct_surface_opts* opts,
                                  mio_reconstruct_surface_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        mio_reconstruct_surface_opts o;
        mio_reconstruct_surface_opts_init(&o);
        if (opts)
            o = *opts;
        meshioplusplus::ReconstructSurfaceOptions options;
        if (o.normals)
            options.mNormalsName = o.normals;
        options.mK = o.k;
        options.mCellSize = o.cell_size;
        options.mResolution = o.resolution;
        options.mMaxDistance = o.max_distance;
        options.mEstimateNormals = o.estimate_normals != 0;
        options.mNormalsK = o.normals_k;
        options.mMaxCells = o.max_cells;
        if (o.method < 0 || o.method > 2)
            throw std::invalid_argument("meshio++: reconstruct_surface: method must be 0, 1 or 2");
        options.mMethod = static_cast<meshioplusplus::ReconstructMethod>(o.method);
        // A caller that zeroed the words these fields took over means the
        // defaults.
        if (o.depth != 0)
            options.mDepth = o.depth;
        options.mPointWeight = o.point_weight;
        if (o.samples_per_node != 0.0)
            options.mSamplesPerNode = o.samples_per_node;
        if (o.radii && o.num_radii > 0)
            options.mRadii.assign(o.radii, o.radii + o.num_radii);
        meshioplusplus::ReconstructSurfaceResult r =
            meshioplusplus::reconstruct_surface(mesh->mMesh, options);
        if (report) {
            *report = mio_reconstruct_surface_report{};
            report->num_samples = r.mNumSamples;
            report->spacing = r.mSpacing;
            report->cell_size = r.mCellSize;
            report->max_distance = r.mMaxDistance;
            report->num_lattice_points = r.mNumLatticePoints;
            report->num_undefined = r.mNumUndefined;
            report->num_triangles = r.mNumTriangles;
            report->num_components = r.mNumComponents;
            report->estimated_normals = r.mEstimatedNormals ? 1 : 0;
            report->depth = static_cast<int32_t>(r.mDepth);
            report->num_leaves = r.mNumLeaves;
            report->num_unused = r.mNumUnused;
            report->iso_value = r.mIsoValue;
            report->largest_radius = r.mRadii.empty() ? 0.0 : r.mRadii.back();
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

// --- field-aligned quad remeshing (roadmap 7.7.3) -----------------------------

}  // extern "C"

extern "C" {

static_assert(sizeof(mio_remesh_quads_opts) == 80,
              "mio_remesh_quads_opts grew outside its reserved tail");
static_assert(offsetof(mio_remesh_quads_opts, seed) == 40, "mio_remesh_quads_opts layout");
static_assert(sizeof(mio_remesh_quads_report) == 88,
              "mio_remesh_quads_report grew outside its reserved tail");
static_assert(offsetof(mio_remesh_quads_report, backend_name) == 48,
              "mio_remesh_quads_report layout");

void mio_remesh_quads_opts_init(mio_remesh_quads_opts* opts) {
    if (!opts)
        return;
    *opts = mio_remesh_quads_opts{};
    const meshioplusplus::RemeshQuadsOptions d;
    opts->target_faces = d.mTargetFaces;
    opts->max_cells = d.mMaxCells;
    opts->sharp = d.mSharp ? 1 : 0;
    opts->boundary = d.mBoundary ? 1 : 0;
    opts->adaptive = d.mAdaptive ? 1 : 0;
    opts->dominant = d.mDominant ? 1 : 0;
    opts->seed = d.mSeed;
}

mio_mesh* mio_remesh_quads(const mio_mesh* mesh, const mio_remesh_quads_opts* opts,
                           mio_remesh_quads_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh)
            throw std::invalid_argument("meshio++: remesh_quads: mesh is NULL");
        mio_remesh_quads_opts o;
        mio_remesh_quads_opts_init(&o);
        if (opts)
            o = *opts;
        meshioplusplus::RemeshQuadsOptions options;
        if (o.backend)
            options.mBackend = o.backend;
        options.mTargetFaces = o.target_faces;
        options.mMaxCells = o.max_cells;
        options.mSharp = o.sharp != 0;
        options.mBoundary = o.boundary != 0;
        options.mAdaptive = o.adaptive != 0;
        options.mDominant = o.dominant != 0;
        options.mSeed = o.seed;
        meshioplusplus::RemeshQuadsResult r = meshioplusplus::remesh_quads(mesh->mMesh, options);
        if (report) {
            *report = mio_remesh_quads_report{};
            report->num_quads = r.mNumQuads;
            report->num_triangles = r.mNumTriangles;
            report->num_points = r.mNumPoints;
            report->min_scaled_jacobian = r.mMinScaledJacobian;
            report->mean_scaled_jacobian = r.mMeanScaledJacobian;
            report->hausdorff_to_surface = r.mHausdorffToSurface;
            report->backend_name = capi_tet_name(r.mBackend);
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_quad_remesher_count(void) {
    return capi_guarded_count([]() -> int64_t {
        return static_cast<int64_t>(meshioplusplus::remesh_quads_backends().size());
    });
}

const char* mio_quad_remesher_name(int64_t index) {
    return capi_guarded_null<const char>([&]() -> const char* {
        const std::vector<std::string> names = meshioplusplus::remesh_quads_backends();
        if (index < 0 || static_cast<std::size_t>(index) >= names.size())
            return nullptr;
        return capi_tet_name(names[static_cast<std::size_t>(index)]);
    });
}

// --- level-set cutting (CutCells, doc/cut.md) --------------------------------

static_assert(sizeof(mio_cut_opts) == 104, "mio_cut_opts grew outside its reserved tail");
static_assert(sizeof(mio_cut_report) == 104, "mio_cut_report grew outside its reserved tail");
static_assert(offsetof(mio_cut_report, backend_name) == 64, "mio_cut_report layout");

void mio_cut_opts_init(mio_cut_opts* opts) {
    if (!opts)
        return;
    *opts = mio_cut_opts{};
    const meshioplusplus::CutOptions d;
    opts->include_uncut = d.mIncludeUncut ? 1 : 0;
    opts->degree = d.mDegree;
    opts->triangulate = d.mTriangulate ? 1 : 0;
    opts->order = d.mOrder;
    opts->record_parent_ids = d.mRecordParentIds ? 1 : 0;
}

}  // extern "C"

namespace {
// C API parameter names mirror the header
// NOLINTNEXTLINE(readability-identifier-naming)
static meshioplusplus::CutOptions capi_cut_options(const mio_cut_opts* opts) {
    mio_cut_opts o;
    mio_cut_opts_init(&o);
    if (opts)
        o = *opts;
    if (o.num_level_sets < 0 || o.num_planes < 0)
        throw std::invalid_argument("meshio++: cut: negative level-set or plane count");
    if ((o.num_level_sets > 0 && !o.level_sets) || (o.num_planes > 0 && !o.planes))
        throw std::invalid_argument("meshio++: cut: a level-set or plane array is NULL");
    meshioplusplus::CutOptions options;
    for (int64_t i = 0; i < o.num_level_sets; ++i) {
        if (!o.level_sets[i])
            throw std::invalid_argument("meshio++: cut: level set " + std::to_string(i) +
                                        " is NULL");
        options.mLevelSets.emplace_back(o.level_sets[i]);
    }
    for (int64_t i = 0; i < o.num_planes; ++i) {
        meshioplusplus::CutPlane pl;
        const double* p = o.planes + 6 * i;
        pl.mOrigin = {p[0], p[1], p[2]};
        pl.mNormal = {p[3], p[4], p[5]};
        options.mPlanes.push_back(pl);
    }
    if (o.selection)
        options.mSelection = o.selection;
    if (o.backend)
        options.mBackend = o.backend;
    options.mIncludeUncut = o.include_uncut != 0;
    options.mDegree = o.degree;
    options.mTriangulate = o.triangulate != 0;
    options.mOrder = o.order;
    options.mRecordParentIds = o.record_parent_ids != 0;
    return options;
}
}  // namespace

extern "C" {

mio_mesh* mio_cut_level_set(const mio_mesh* mesh, const mio_cut_opts* opts,
                            mio_cut_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh)
            throw std::invalid_argument("meshio++: cut: mesh is NULL");
        meshioplusplus::CutLevelSetResult r =
            meshioplusplus::cut_level_set(mesh->mMesh, capi_cut_options(opts));
        if (report) {
            *report = mio_cut_report{};
            report->num_cells = r.mNumCells;
            report->num_cut_cells = r.mNumCutCells;
            report->num_uncut_cells = r.mNumUncutCells;
            report->num_pieces = r.mNumPieces;
            report->measure = r.mMeasure;
            report->dimension = r.mDimension;
            report->backend_name = capi_tet_name(r.mBackend);
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_mesh* mio_cut_quadrature(const mio_mesh* mesh, const mio_cut_opts* opts,
                             mio_cut_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh)
            throw std::invalid_argument("meshio++: cut: mesh is NULL");
        meshioplusplus::CutQuadratureResult r =
            meshioplusplus::cut_quadrature(mesh->mMesh, capi_cut_options(opts));
        if (report) {
            *report = mio_cut_report{};
            report->num_rules = r.mNumRules;
            report->num_points = r.mNumPoints;
            report->measure = r.mSumWeights;
            report->dimension = r.mDimension;
            report->backend_name = capi_tet_name(r.mBackend);
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int32_t mio_has_cutcells(void) {
    return meshioplusplus::cut_has_cutcells() ? 1 : 0;
}

// --- convex hull and planar Delaunay (roadmap 7.5.1) --------------------------

static_assert(sizeof(mio_hull_report) == 80, "mio_hull_report grew outside its reserved tail");

mio_mesh* mio_convex_hull(const mio_mesh* mesh, int32_t dimension, mio_hull_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::ConvexHullOptions options;
        options.mDimension = dimension;
        meshioplusplus::ConvexHullResult r = meshioplusplus::convex_hull(mesh->mMesh, options);
        if (report) {
            *report = mio_hull_report{};
            report->dimension = r.mDimension;
            report->num_vertices = r.mNumVertices;
            report->num_facets = r.mNumFacets;
            report->area = r.mArea;
            report->volume = r.mVolume;
            report->perimeter = r.mPerimeter;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_mesh* mio_delaunay_2d(const mio_mesh* mesh, int64_t* num_triangles, int64_t* num_duplicates,
                          int64_t* num_boundary) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::Delaunay2dResult r = meshioplusplus::delaunay_2d(mesh->mMesh);
        if (num_triangles)
            *num_triangles = r.mNumTriangles;
        if (num_duplicates)
            *num_duplicates = r.mNumDuplicates;
        if (num_boundary)
            *num_boundary = r.mNumBoundary;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

static_assert(sizeof(mio_delaunay_2d_opts) == 72, "mio_delaunay_2d_opts layout changed");
static_assert(sizeof(mio_delaunay_2d_report) == 128, "mio_delaunay_2d_report layout changed");
static_assert(sizeof(mio_delaunay_3d_report) == 128, "mio_delaunay_3d_report layout changed");

void mio_delaunay_2d_opts_init(mio_delaunay_2d_opts* opts) {
    if (!opts)
        return;
    *opts = mio_delaunay_2d_opts{};
    opts->max_points = meshioplusplus::Delaunay2dOptions{}.mMaxPoints;
}

mio_mesh* mio_delaunay_2d_ex(const mio_mesh* mesh, const mio_delaunay_2d_opts* opts,
                             mio_delaunay_2d_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::Delaunay2dOptions options;
        if (opts) {
            options.mMaxSize = opts->max_size;
            options.mMinAngle = opts->min_angle;
            options.mAlpha = opts->alpha;
            options.mMaxPoints = opts->max_points;
            options.mConstraints = opts->constraints != 0;
        }
        meshioplusplus::Delaunay2dOptionsResult r =
            meshioplusplus::delaunay_2d(mesh->mMesh, options);
        if (report) {
            *report = mio_delaunay_2d_report{};
            report->num_triangles = r.mNumTriangles;
            report->num_duplicates = r.mNumDuplicates;
            report->num_boundary = r.mNumBoundary;
            report->num_trimmed = r.mNumTrimmed;
            report->num_unused = r.mNumUnused;
            report->num_constraint_edges = r.mNumConstraintEdges;
            report->num_added = r.mNumAdded;
            report->num_forced = r.mNumForced;
            report->num_unresolved = r.mNumUnresolved;
            report->least_angle = r.mLeastAngle;
            report->longest_edge = r.mLongestEdge;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_mesh* mio_delaunay_3d(const mio_mesh* mesh, double alpha, mio_delaunay_3d_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::Delaunay3dOptions options;
        options.mAlpha = alpha;
        meshioplusplus::Delaunay3dResult r = meshioplusplus::delaunay_3d(mesh->mMesh, options);
        if (report) {
            *report = mio_delaunay_3d_report{};
            report->num_tetrahedra = r.mNumTetrahedra;
            report->num_duplicates = r.mNumDuplicates;
            report->num_trimmed = r.mNumTrimmed;
            report->num_unused = r.mNumUnused;
            report->num_hull_facets = r.mNumHullFacets;
            report->num_boundary_facets = r.mNumBoundaryFacets;
            report->num_open_edges = r.mNumOpenEdges;
            report->num_non_manifold_edges = r.mNumNonManifoldEdges;
            report->volume = r.mVolume;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

// --- cylindrical / spherical components (roadmap 7.6.1) ----------------------

static_assert(sizeof(mio_coordinate_opts) == 136,
              "mio_coordinate_opts grew outside its reserved tail");

void mio_coordinate_opts_init(mio_coordinate_opts* opts) {
    if (!opts)
        return;
    *opts = mio_coordinate_opts{};
    opts->system = MIO_COORDS_CYLINDRICAL;
    opts->axis[2] = 1.0;
    opts->reference[0] = 1.0;
    opts->record_coordinates = 1;
}

mio_mesh* mio_convert_coordinates(const mio_mesh* mesh, const mio_coordinate_opts* opts,
                                  int64_t* num_arrays, int64_t* num_singular) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        if (!opts)
            throw std::invalid_argument("meshio++: convert_coordinates: opts is NULL");
        if (opts->system != MIO_COORDS_CYLINDRICAL && opts->system != MIO_COORDS_SPHERICAL)
            throw std::invalid_argument(
                "meshio++: convert_coordinates: system must be MIO_COORDS_CYLINDRICAL or "
                "MIO_COORDS_SPHERICAL");
        if (opts->num_arrays < 0 || (opts->num_arrays > 0 && !opts->arrays))
            throw std::invalid_argument(
                "meshio++: convert_coordinates: arrays is NULL or num_arrays negative");
        meshioplusplus::CoordinateOptions options;
        options.mSystem = opts->system == MIO_COORDS_SPHERICAL
                              ? meshioplusplus::CoordinateSystem::Spherical
                              : meshioplusplus::CoordinateSystem::Cylindrical;
        for (int k = 0; k < 3; ++k) {
            options.mAxis[static_cast<std::size_t>(k)] = opts->axis[k];
            options.mOrigin[static_cast<std::size_t>(k)] = opts->origin[k];
            options.mReference[static_cast<std::size_t>(k)] = opts->reference[k];
        }
        for (int64_t i = 0; i < opts->num_arrays; ++i) {
            if (!opts->arrays[i])
                throw std::invalid_argument("meshio++: convert_coordinates: an array name is NULL");
            options.mArrays.emplace_back(opts->arrays[i]);
        }
        options.mInverse = opts->inverse != 0;
        options.mRecordCoordinates = opts->record_coordinates != 0;
        meshioplusplus::CoordinateResult r =
            meshioplusplus::convert_coordinates(mesh->mMesh, options);
        if (num_arrays)
            *num_arrays = r.mNumArrays;
        if (num_singular)
            *num_singular = r.mNumSingular;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

// --- geodesic distance (roadmap 7.3.1) ---------------------------------------

static_assert(sizeof(mio_geodesic_opts) == 96, "mio_geodesic_opts grew outside its reserved tail");
static_assert(sizeof(mio_geodesic_report) == 96,
              "mio_geodesic_report grew outside its reserved tail");

void mio_geodesic_opts_init(mio_geodesic_opts* opts) {
    if (!opts)
        return;
    *opts = mio_geodesic_opts{};
    opts->time_factor = 1.0;
    opts->tolerance = 1e-10;
}

mio_mesh* mio_geodesic_distance(const mio_mesh* mesh, const mio_geodesic_opts* opts,
                                mio_geodesic_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        if (!opts)
            throw std::invalid_argument("meshio++: geodesic_distance: opts is NULL");
        if (opts->num_sources < 0 || (opts->num_sources > 0 && !opts->sources))
            throw std::invalid_argument(
                "meshio++: geodesic_distance: sources is NULL or num_sources negative");
        meshioplusplus::GeodesicOptions options;
        if (opts->num_sources > 0)
            options.mSources.assign(opts->sources, opts->sources + opts->num_sources);
        if (opts->source_region)
            options.mSourceRegion = opts->source_region;
        options.mTimeFactor = opts->time_factor;
        options.mTolerance = opts->tolerance;
        options.mMaxIterations = opts->max_iterations;
        options.mIntrinsicDelaunay = opts->intrinsic_delaunay != 0;
        meshioplusplus::GeodesicResult r = meshioplusplus::geodesic_distance(mesh->mMesh, options);
        if (report) {
            *report = mio_geodesic_report{};
            report->num_sources = r.mNumSources;
            report->num_unreached = r.mNumUnreached;
            report->num_degenerate = r.mNumDegenerate;
            report->heat_iterations = r.mHeatIterations;
            report->poisson_iterations = r.mPoissonIterations;
            report->max_distance = r.mMaxDistance;
            report->time_step = r.mTimeStep;
            report->converged = r.mConverged ? 1 : 0;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

// --- parameterize (roadmap 7.3.3) ---------------------------------------------

static_assert(sizeof(mio_parameterize_opts) == 64,
              "mio_parameterize_opts grew outside its reserved tail");
static_assert(sizeof(mio_parameterize_report) == 64,
              "mio_parameterize_report grew outside its reserved tail");

void mio_parameterize_opts_init(mio_parameterize_opts* opts) {
    if (!opts)
        return;
    *opts = mio_parameterize_opts{};
    opts->padding = 0.02;
    opts->max_depth = 8;
    opts->max_stretch = 2.0;
    opts->slim_iterations = 20;
}

mio_mesh* mio_parameterize(const mio_mesh* mesh, const mio_parameterize_opts* opts,
                           mio_parameterize_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        if (!opts)
            throw std::invalid_argument("meshio++: parameterize: opts is NULL");
        for (const int64_t word : opts->reserved)
            if (word != 0)
                throw std::invalid_argument("meshio++: parameterize: reserved must be zero");
        meshioplusplus::ParameterizeOptions options;
        options.mPadding = opts->padding;
        options.mMaxDepth = opts->max_depth;
        options.mMaxStretch = opts->max_stretch;
        if (opts->method < 0 || opts->method > 1)
            throw std::invalid_argument("meshio++: parameterize: method must be 0 or 1");
        if (opts->pack_method < 0 || opts->pack_method > 1)
            throw std::invalid_argument("meshio++: parameterize: pack_method must be 0 or 1");
        options.mMethod = static_cast<meshioplusplus::ParameterizeMethod>(opts->method);
        options.mPackMethod = static_cast<meshioplusplus::PackMethod>(opts->pack_method);
        if (opts->slim_iterations != 0)
            options.mSlimIterations = opts->slim_iterations;
        meshioplusplus::ParameterizeResult r = meshioplusplus::parameterize(mesh->mMesh, options);
        if (report) {
            *report = mio_parameterize_report{};
            report->num_charts = r.mNumCharts;
            report->num_flipped = r.mNumFlipped;
            report->num_seam_points = r.mNumSeamPoints;
            report->stretch = r.mStretch;
            report->packing_efficiency = r.mPackingEfficiency;
            report->distortion = r.mDistortion;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int32_t mio_pipeline_has_json(void) {
    return meshioplusplus::pipeline_has_json() ? 1 : 0;
}

// --- analysis and editing (v16.23.0) ----------------------------------------

static_assert(sizeof(mio_feature_edges_opts) == 80,
              "mio_feature_edges_opts grew outside its reserved tail");
static_assert(sizeof(mio_feature_edges_report) == 64,
              "mio_feature_edges_report grew outside its reserved tail");
static_assert(sizeof(mio_segment_opts) == 96, "mio_segment_opts grew outside its reserved tail");
static_assert(sizeof(mio_segment_report) == 64,
              "mio_segment_report grew outside its reserved tail");
static_assert(sizeof(void*) != 8 || sizeof(mio_select_opts) == 328,
              "mio_select_opts grew outside its reserved tail");
static_assert(sizeof(mio_select_report) == 64, "mio_select_report grew outside its reserved tail");
static_assert(static_cast<int>(meshioplusplus::SelectMode::Centroid) == MIO_SELECT_CENTROID,
              "mio_select_mode must match SelectMode");
static_assert(sizeof(mio_fit_primitives_opts) == 88,
              "mio_fit_primitives_opts grew outside its reserved tail");
static_assert(sizeof(mio_fit_primitives_report) == 96,
              "mio_fit_primitives_report grew outside its reserved tail");
static_assert(sizeof(mio_fit_cad_opts) == 80, "mio_fit_cad_opts grew outside its reserved tail");
static_assert(sizeof(mio_iga_opts) == 96, "mio_iga_opts grew outside its reserved tail");
static_assert(sizeof(mio_mesh_cad_surface_opts) == 104,
              "mio_mesh_cad_surface_opts grew outside its reserved tail");
static_assert(sizeof(mio_mesh_cad_surface_report) == 200,
              "mio_mesh_cad_surface_report grew outside its reserved tail");
static_assert(static_cast<int>(MIO_MESH_CAD_OTHER) ==
                  static_cast<int>(meshioplusplus::MeshCadFaceStatus::Other),
              "mio_mesh_cad_face_status drifted from MeshCadFaceStatus");
static_assert(sizeof(mio_mesh_cad_corner) == 120,
              "mio_mesh_cad_corner grew outside its reserved tail");
static_assert(offsetof(mio_mesh_cad_surface_opts, min_angle_deg) == 56,
              "mio_mesh_cad_surface_opts::min_angle_deg moved");
static_assert(offsetof(mio_mesh_cad_surface_report, num_refinement_points) == 136,
              "mio_mesh_cad_surface_report::num_refinement_points moved");
static_assert(offsetof(mio_mesh_cad_surface_opts, order) == 72,
              "mio_mesh_cad_surface_opts::order moved");
static_assert(offsetof(mio_mesh_cad_surface_opts, pole_rings) == 76 &&
                  offsetof(mio_mesh_cad_surface_opts, grading) == 80 &&
                  offsetof(mio_mesh_cad_surface_opts, curvature_deviation) == 88 &&
                  offsetof(mio_mesh_cad_surface_opts, cells_across_gaps) == 96,
              "mio_mesh_cad_surface_opts: the v17.18.0 fields left their reserved slots");
static_assert(offsetof(mio_mesh_cad_surface_report, num_curved_straightened) == 168,
              "mio_mesh_cad_surface_report::num_curved_straightened moved");
static_assert(sizeof(void*) != 8 ||
                  (sizeof(mio_mesh_cad_surface_opts_ex) == 136 &&
                   offsetof(mio_mesh_cad_surface_opts_ex, background) == 56 &&
                   offsetof(mio_mesh_cad_surface_opts_ex, reparam_condition_number) == 72 &&
                   offsetof(mio_mesh_cad_surface_opts_ex, model_tolerances) == 80 &&
                   offsetof(mio_mesh_cad_surface_opts_ex, virtual_faces) == 84 &&
                   offsetof(mio_mesh_cad_surface_opts_ex, lop_corners) == 88 &&
                   offsetof(mio_mesh_cad_surface_opts_ex, metric_background) == 96 &&
                   offsetof(mio_mesh_cad_surface_opts_ex, metric_array) == 104 &&
                   offsetof(mio_mesh_cad_surface_opts_ex, metric_error) == 112 &&
                   offsetof(mio_mesh_cad_surface_opts_ex, untangle) == 92 &&
                   offsetof(mio_mesh_cad_surface_opts_ex, quads) == 120 &&
                   offsetof(mio_mesh_cad_surface_opts_ex, quad_pairs) == 124 &&
                   offsetof(mio_mesh_cad_surface_opts_ex, reserved) == 128),
              "mio_mesh_cad_surface_opts_ex's layout moved (v17.20.0 took 24 bytes of its "
              "tail, the metric source 24 more)");
static_assert(static_cast<int>(MIO_MESH_CAD_SMOOTH_ODT) ==
                  static_cast<int>(meshioplusplus::MeshCadSmoothing::Odt),
              "mio_mesh_cad_smoothing drifted from MeshCadSmoothing");
static_assert(MIO_MESH_CAD_ANGLE_BINS == meshioplusplus::kMeshCadAngleBins,
              "MIO_MESH_CAD_ANGLE_BINS drifted from kMeshCadAngleBins");
static_assert(sizeof(mio_fit_cad_report) == 192,
              "mio_fit_cad_report grew outside its reserved tail");
static_assert(sizeof(mio_fit_cad_report_ex) == 128,
              "mio_fit_cad_report_ex grew outside its reserved tail");
static_assert(sizeof(mio_refine_patches_opts) == 144,
              "mio_refine_patches_opts grew outside its reserved tail");
static_assert(sizeof(mio_refine_patches_report) == 192,
              "mio_refine_patches_report grew outside its reserved tail");
static_assert(sizeof(mio_fit_cad_opts_ex) == 280,
              "mio_fit_cad_opts_ex grew outside its reserved tail");
static_assert(sizeof(mio_fit_cad_report_ex2) == 176,
              "mio_fit_cad_report_ex2 grew outside its reserved tail");
// The v17.11.0 Phase 3 fields were carved from the front of the reserved tails.
static_assert(offsetof(mio_fit_cad_opts_ex, freeform_general) == 4,
              "mio_fit_cad_opts_ex: freeform_general replaced reserved32");
static_assert(offsetof(mio_fit_cad_opts_ex, freeform_tolerance) == 152,
              "mio_fit_cad_opts_ex: the Phase 3 options start where reserved[16] did");
static_assert(offsetof(mio_fit_cad_opts_ex, sew_tolerance) == 192,
              "mio_fit_cad_opts_ex: sew_tolerance moved");
static_assert(offsetof(mio_fit_cad_opts_ex, reserved) == 216,
              "mio_fit_cad_opts_ex: the reserved tail moved");
static_assert(offsetof(mio_fit_cad_report_ex2, num_freeform_general) == 48,
              "mio_fit_cad_report_ex2: the Phase 3 fields start where reserved[16] did");
static_assert(offsetof(mio_fit_cad_report_ex2, closed) == 104,
              "mio_fit_cad_report_ex2: closed moved");
static_assert(offsetof(mio_fit_cad_report_ex2, refinement_kept) == 112,
              "mio_fit_cad_report_ex2: refinement_kept moved");
static_assert(offsetof(mio_fit_cad_report_ex2, reserved) == 120,
              "mio_fit_cad_report_ex2: the reserved tail moved");
static_assert(sizeof(mio_fit_cad_opts_ex2) == 128,
              "mio_fit_cad_opts_ex2 grew outside its reserved tail");
static_assert(sizeof(mio_fit_cad_report_ex3) == 184,
              "mio_fit_cad_report_ex3 grew outside its reserved tail");
// The constrained primitives (unreleased) were carved from the front of the
// reserved tails.
static_assert(offsetof(mio_fit_cad_opts_ex2, constrain_primitives) == 64,
              "mio_fit_cad_opts_ex2: constrain_primitives left the reserved tail's start");
static_assert(offsetof(mio_fit_cad_opts_ex2, validation_report) == 68,
              "mio_fit_cad_opts_ex2: validation_report left the former reserved32");
static_assert(offsetof(mio_fit_cad_opts_ex2, validation_acceptance) == 72,
              "mio_fit_cad_opts_ex2: validation_acceptance left the reserved tail's start");
static_assert(offsetof(mio_fit_cad_opts_ex2, freeform_fit_schedule) == 76,
              "mio_fit_cad_opts_ex2: freeform_fit_schedule left the former reserved32");
static_assert(offsetof(mio_fit_cad_opts_ex2, freeform_objective) == 80,
              "mio_fit_cad_opts_ex2: freeform_objective left the reserved tail's start");
static_assert(offsetof(mio_fit_cad_opts_ex2, kinematic_surfaces) == 84,
              "mio_fit_cad_opts_ex2: kinematic_surfaces left the former reserved32");
static_assert(offsetof(mio_fit_cad_opts_ex2, freeform_g1_solve) == 88,
              "mio_fit_cad_opts_ex2: freeform_g1_solve left the reserved tail's start");
static_assert(offsetof(mio_fit_cad_opts_ex2, reserved) == 96,
              "mio_fit_cad_opts_ex2: the reserved tail moved");
static_assert(MIO_G1_SOLVE_COUPLED ==
                  static_cast<int>(meshioplusplus::FitCadNetworkG1Solve::Coupled),
              "mio_fit_cad_g1_solve must match FitCadNetworkG1Solve");
static_assert(MIO_OBJECTIVE_SDM == static_cast<int>(meshioplusplus::FitCadFreeformObjective::Sdm),
              "mio_fit_cad_objective must match FitCadFreeformObjective");
static_assert(MIO_FIT_SCHEDULE_CONTINUATION ==
                  static_cast<int>(meshioplusplus::FitCadFreeformFitSchedule::Continuation),
              "mio_fit_cad_fit_schedule must match FitCadFreeformFitSchedule");
static_assert(sizeof(mio_fit_cad_report_ex4) == 272,
              "mio_fit_cad_report_ex4 grew outside its reserved tail");
static_assert(offsetof(mio_fit_cad_report_ex4, num_extrusion) == 96,
              "mio_fit_cad_report_ex4: the kinematic counts left the reserved tail's start");
static_assert(offsetof(mio_fit_cad_report_ex4, max_g1_angle_away_deg) == 120,
              "mio_fit_cad_report_ex4: the G1 measures left the reserved tail's start");
static_assert(offsetof(mio_fit_cad_report_ex4, reserved) == 144,
              "mio_fit_cad_report_ex4: the reserved tail moved");
static_assert(offsetof(mio_fit_cad_report_ex3, num_constrained_primitives) == 104,
              "mio_fit_cad_report_ex3: the counts left the reserved tail's start");
static_assert(offsetof(mio_fit_cad_report_ex3, reserved) == 120,
              "mio_fit_cad_report_ex3: the reserved tail moved");
static_assert(MIO_FREEFORM_AUTO == static_cast<int>(meshioplusplus::FitCadFreeformMode::Auto),
              "mio_fit_cad_freeform_mode must match FitCadFreeformMode");
static_assert(MIO_PARAM_HARMONIC ==
                  static_cast<int>(meshioplusplus::FitCadParameterization::Harmonic),
              "mio_fit_cad_parameterization must match FitCadParameterization");
static_assert(MIO_EV_G1XX == static_cast<int>(meshioplusplus::FitCadExtraordinaryVertex::G1xx),
              "mio_fit_cad_extraordinary_vertex must match FitCadExtraordinaryVertex");
static_assert(MIO_LOCAL_REFINE_THB == static_cast<int>(meshioplusplus::FitCadLocalRefine::Thb),
              "mio_fit_cad_local_refine must match FitCadLocalRefine");
static_assert(MIO_DEMOTION_OTHER == static_cast<int>(meshioplusplus::FitCadDemotionReason::Other),
              "mio_fit_cad_demotion_reason must match FitCadDemotionReason");
static_assert(MIO_REFINE_DEFAULT_SEED == meshioplusplus::kRefineDefaultSeed,
              "MIO_REFINE_DEFAULT_SEED must match kRefineDefaultSeed");
static_assert(MIO_REFINE_ENERGY_ROSE == static_cast<int>(meshioplusplus::RefineStop::EnergyRose),
              "mio_refine_stop must match RefineStop");
static_assert(MIO_FIT_ALL_TYPES == meshioplusplus::kFitAllTypes,
              "MIO_FIT_ALL_TYPES must match kFitAllTypes");
static_assert(MIO_FIT_TORUS == static_cast<int>(meshioplusplus::FitPrimitiveType::Torus),
              "mio_fit_type must match FitPrimitiveType");
static_assert(sizeof(mio_hausdorff_opts) == 80,
              "mio_hausdorff_opts grew outside its reserved tail");
static_assert(sizeof(mio_hausdorff_report) == 152,
              "mio_hausdorff_report grew outside its reserved tail");
static_assert(sizeof(mio_region_selector) == 48,
              "mio_region_selector grew outside its reserved tail");
static_assert(sizeof(mio_periodic_opts) == 192, "mio_periodic_opts grew outside its reserved tail");
static_assert(sizeof(mio_find_interface_opts) == 64,
              "mio_find_interface_opts grew outside its reserved tail");
static_assert(sizeof(mio_contact_pairs_opts) == 48,
              "mio_contact_pairs_opts grew outside its reserved tail");
static_assert(sizeof(mio_split_interface_opts) == 40,
              "mio_split_interface_opts grew outside its reserved tail");

void mio_feature_edges_opts_init(mio_feature_edges_opts* opts) {
    if (!opts)
        return;
    *opts = mio_feature_edges_opts{};
    opts->feature_angle = 30.0;
    opts->feature = 1;
    opts->boundary = 1;
    opts->non_manifold = 1;
    opts->inconsistent = 1;
}

mio_mesh* mio_feature_edges(const mio_mesh* mesh, const mio_feature_edges_opts* opts,
                            mio_feature_edges_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::FeatureEdgeOptions options;
        if (opts) {
            options.mFeatureAngleDeg = opts->feature_angle;
            options.mFeature = opts->feature != 0;
            options.mBoundary = opts->boundary != 0;
            options.mNonManifold = opts->non_manifold != 0;
            options.mInconsistent = opts->inconsistent != 0;
            if (opts->region)
                options.mRegion = opts->region;
        }
        meshioplusplus::FeatureEdgeResult r = meshioplusplus::feature_edges(mesh->mMesh, options);
        if (report) {
            *report = mio_feature_edges_report{};
            report->num_feature = r.mNumFeature;
            report->num_boundary = r.mNumBoundary;
            report->num_non_manifold = r.mNumNonManifold;
            report->num_inconsistent = r.mNumInconsistent;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

void mio_segment_opts_init(mio_segment_opts* opts) {
    if (!opts)
        return;
    *opts = mio_segment_opts{};
    opts->feature_angle = 30.0;
    opts->min_patch_cells = 1;
    opts->method = MIO_SEGMENT_ANGLE;
    opts->tolerance = 1e-3;
}

mio_mesh* mio_segment(const mio_mesh* mesh, const mio_segment_opts* opts,
                      mio_segment_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::SegmentOptions options;
        if (opts) {
            options.mFeatureAngleDeg = opts->feature_angle;
            options.mNormalToleranceDeg = opts->normal_tolerance;
            options.mCurvatureTolerance = opts->curvature_tolerance;
            options.mMinPatchCells = opts->min_patch_cells;
            if (opts->region)
                options.mRegion = opts->region;
            if (opts->prefix && opts->prefix[0] != '\0')
                options.mPrefix = opts->prefix;
            if (opts->method != MIO_SEGMENT_ANGLE && opts->method != MIO_SEGMENT_PRIMITIVE) {
                fail(MIO_ERR_INVALID_ARG,
                     "meshio++: segment: method must be MIO_SEGMENT_ANGLE or "
                     "MIO_SEGMENT_PRIMITIVE");
                return nullptr;
            }
            options.mMethod = static_cast<meshioplusplus::SegmentMethod>(opts->method);
            // A struct zero-filled before the field existed takes the default.
            if (opts->tolerance > 0.0)
                options.mTolerance = opts->tolerance;
        }
        meshioplusplus::SegmentResult r = meshioplusplus::segment(mesh->mMesh, options);
        if (report) {
            *report = mio_segment_report{};
            report->num_patches = r.mNumPatches;
            report->num_merged = r.mNumMerged;
            report->num_feature_edges = r.mNumFeatureEdges;
            report->num_boundary_edges = r.mNumBoundaryEdges;
            report->num_non_manifold_edges = r.mNumNonManifoldEdges;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

void mio_select_opts_init(mio_select_opts* opts) {
    if (!opts)
        return;
    *opts = mio_select_opts{};
    opts->kind = MIO_REGION_CELL;
    opts->mode = MIO_SELECT_ALL;
    opts->tag = -1;
    opts->boundary_only = 1;
    opts->plane_normal[2] = 1.0;
    opts->component = -1;
    opts->feature_angle = 30.0;
}

mio_mesh* mio_select(const mio_mesh* mesh, const mio_select_opts* opts, mio_select_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        if (!opts || !opts->name) {
            fail(MIO_ERR_INVALID_ARG, "meshio++: select: the options and their name are required");
            return nullptr;
        }
        if (opts->kind < MIO_REGION_POINT || opts->kind > MIO_REGION_SIDE ||
            opts->mode < MIO_SELECT_ALL || opts->mode > MIO_SELECT_CENTROID) {
            fail(MIO_ERR_INVALID_ARG, "meshio++: select: unknown kind or mode");
            return nullptr;
        }
        const bool where = opts->where_array && opts->where_array[0] != '\0';
        const bool quality = opts->quality_metric && opts->quality_metric[0] != '\0';
        if ((where &&
             (opts->where_compare < MIO_REFINE_LT || opts->where_compare > MIO_REFINE_NE)) ||
            (quality &&
             (opts->quality_compare < MIO_REFINE_LT || opts->quality_compare > MIO_REFINE_NE))) {
            fail(MIO_ERR_INVALID_ARG, "meshio++: select: unknown comparison");
            return nullptr;
        }
        meshioplusplus::SelectOptions o;
        o.mName = opts->name;
        o.mKind = static_cast<meshioplusplus::RegionKind>(opts->kind);
        o.mMode = static_cast<meshioplusplus::SelectMode>(opts->mode);
        o.mTag = opts->tag;
        o.mBoundaryOnly = opts->boundary_only != 0;
        const auto vec3 = [](const double* pV) {
            return std::array<double, 3>{pV[0], pV[1], pV[2]};
        };
        o.mBox = opts->use_box != 0;
        o.mBoxLo = vec3(opts->box_lo);
        o.mBoxHi = vec3(opts->box_hi);
        o.mPlane = opts->use_plane != 0;
        o.mPlanePoint = vec3(opts->plane_point);
        o.mPlaneNormal = vec3(opts->plane_normal);
        o.mSphere = opts->use_sphere != 0;
        o.mSphereCenter = vec3(opts->sphere_center);
        o.mSphereRadius = opts->sphere_radius;
        if (where) {
            o.mWhereArray = opts->where_array;
            o.mWhereOp = static_cast<meshioplusplus::RefineCompare>(opts->where_compare);
            o.mWhereValue = opts->where_value;
        }
        if (quality) {
            o.mQualityMetric = opts->quality_metric;
            o.mQualityOp = static_cast<meshioplusplus::RefineCompare>(opts->quality_compare);
            o.mQualityValue = opts->quality_value;
        }
        o.mComponent = opts->component;
        o.mSeed = opts->use_seed != 0;
        o.mSeedPoint = vec3(opts->seed);
        o.mFeatureAngleDeg = opts->feature_angle;
        o.mNormalToleranceDeg = opts->normal_tolerance;
        meshioplusplus::SelectResult r = meshioplusplus::select_region(mesh->mMesh, o);
        if (report) {
            *report = mio_select_report{};
            report->num_candidates = r.mNumCandidates;
            report->num_selected = r.mNumSelected;
            report->num_grown = r.mNumGrown;
            report->num_components = r.mNumComponents;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

void mio_fit_primitives_opts_init(mio_fit_primitives_opts* opts) {
    if (!opts)
        return;
    *opts = mio_fit_primitives_opts{};
    opts->tolerance = 1e-3;
    opts->min_inlier_fraction = 0.9;
    opts->relative = 1;
    opts->types = MIO_FIT_ALL_TYPES;
    opts->max_iterations = 50;
}

}  // extern "C"

namespace {

std::string& capi_fit_primitives_warnings() {
    thread_local std::string warnings;
    return warnings;
}

void capi_fit_primitives_base(const mio_fit_primitives_opts* pOpts,
                              meshioplusplus::FitPrimitivesOptions& rOptions) {
    if (!pOpts)
        return;
    if (pOpts->patch_data)
        rOptions.mPatchData = pOpts->patch_data;
    rOptions.mTolerance = pOpts->tolerance;
    rOptions.mMinInlierFraction = pOpts->min_inlier_fraction;
    rOptions.mRelative = pOpts->relative != 0;
    rOptions.mTypes = pOpts->types;
    rOptions.mMaxIterations = pOpts->max_iterations;
}

mio_mesh* capi_fit_primitives_run(const mio_mesh* pMesh,
                                  const meshioplusplus::FitPrimitivesOptions& rOptions,
                                  mio_fit_primitives_report* pReport) {
    meshioplusplus::FitPrimitivesResult r = meshioplusplus::fit_primitives(pMesh->mMesh, rOptions);
    std::string& warnings = capi_fit_primitives_warnings();
    for (const std::string& w : r.mWarnings)
        warnings += (warnings.empty() ? "" : "\n") + w;
    if (pReport) {
        *pReport = mio_fit_primitives_report{};
        pReport->num_patches = r.mNumPatches;
        pReport->num_plane = r.mNumPlane;
        pReport->num_sphere = r.mNumSphere;
        pReport->num_cylinder = r.mNumCylinder;
        pReport->num_cone = r.mNumCone;
        pReport->num_torus = r.mNumTorus;
        pReport->num_unfitted = r.mNumUnfitted;
        pReport->num_feature_cells = r.mNumFeatureCells;
        pReport->num_warnings = static_cast<int64_t>(r.mWarnings.size());
    }
    return new mio_mesh{std::move(r.mMesh)};
}

}  // namespace

extern "C" {

static_assert(sizeof(mio_fit_primitives_ex_opts) == 192, "mio_fit_primitives_ex_opts layout");
static_assert(offsetof(mio_fit_primitives_ex_opts, used_points) == 136,
              "mio_fit_primitives_ex_opts layout");
static_assert(offsetof(mio_fit_primitives_ex_opts, criterion) == 140,
              "mio_fit_primitives_ex_opts layout");

mio_mesh* mio_fit_primitives(const mio_mesh* mesh, const mio_fit_primitives_opts* opts,
                             mio_fit_primitives_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_fit_primitives_warnings().clear();
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::FitPrimitivesOptions options;
        capi_fit_primitives_base(opts, options);
        return capi_fit_primitives_run(mesh, options, report);
    });
}

void mio_fit_primitives_ex_opts_init(mio_fit_primitives_ex_opts* opts) {
    if (!opts)
        return;
    *opts = mio_fit_primitives_ex_opts{};
    mio_fit_primitives_opts_init(&opts->base);
    opts->feature_angle = 30.0;
    opts->rim_angle = 15.0;
    opts->used_points = MIO_FIT_USED_AUTO;
}

mio_mesh* mio_fit_primitives_ex(const mio_mesh* mesh, const mio_fit_primitives_ex_opts* opts,
                                mio_fit_primitives_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_fit_primitives_warnings().clear();
        capi_require(mesh, "meshio++: mesh is NULL");
        mio_fit_primitives_ex_opts defaults;
        mio_fit_primitives_ex_opts_init(&defaults);
        const mio_fit_primitives_ex_opts& r = opts ? *opts : defaults;
        meshioplusplus::FitPrimitivesOptions options;
        capi_fit_primitives_base(&r.base, options);
        if (r.region)
            options.mRegion = r.region;
        if (r.num_seeds < 0 || (r.num_seeds > 0 && !r.seeds))
            throw std::invalid_argument("meshio++: fit_primitives: bad seeds");
        for (int64_t k = 0; k < r.num_seeds; ++k)
            options.mSeeds.push_back({r.seeds[3 * k], r.seeds[3 * k + 1], r.seeds[3 * k + 2]});
        options.mFeatureAngleDeg = r.feature_angle;
        options.mRimAngleDeg = r.rim_angle;
        if (r.output_region)
            options.mOutputRegion = r.output_region;
        if (r.used_points < MIO_FIT_USED_AUTO || r.used_points > MIO_FIT_USED_SIGMA1)
            throw std::invalid_argument("meshio++: fit_primitives: unknown used_points " +
                                        std::to_string(r.used_points));
        options.mUsedPoints = static_cast<meshioplusplus::FitUsedPoints>(r.used_points);
        if (r.criterion < MIO_FIT_LEAST_SQUARES || r.criterion > MIO_FIT_MAX_INSCRIBED)
            throw std::invalid_argument("meshio++: fit_primitives: unknown criterion " +
                                        std::to_string(r.criterion));
        options.mCriterion = static_cast<meshioplusplus::FitCriterion>(r.criterion);
        return capi_fit_primitives_run(mesh, options, report);
    });
}

int64_t mio_fit_primitives_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_fit_primitives_warnings(), buf, buflen);
    });
}

void mio_refine_patches_opts_init(mio_refine_patches_opts* opts) {
    if (!opts)
        return;
    *opts = mio_refine_patches_opts{};
    const meshioplusplus::RefinePatchesOptions d;
    opts->tolerance = d.mTolerance;
    opts->normal_weight = d.mNormalWeight;
    opts->epsilon = d.mEpsilon;
    opts->feature_angle = d.mFeatureAngleDeg;
    opts->max_iterations = d.mMaxIterations;
    opts->min_patch_cells = d.mMinPatchCells;
    opts->ransac_seed = d.mRansacSeed;
    opts->types = d.mTypes;
    opts->relative = d.mRelative ? 1 : 0;
    opts->allow_split = d.mAllowSplit ? 1 : 0;
    opts->allow_merge = d.mAllowMerge ? 1 : 0;
    opts->prefix = nullptr;  // "patch"
}

}  // extern "C"

namespace meshioplusplus::capi {

// The C refine options as the C++ ones; a NULL or "" prefix keeps "patch".
meshioplusplus::RefinePatchesOptions capi_refine_patches_options(
    const mio_refine_patches_opts& rOpts) {
    meshioplusplus::RefinePatchesOptions options;
    options.mTolerance = rOpts.tolerance;
    options.mNormalWeight = rOpts.normal_weight;
    options.mEpsilon = rOpts.epsilon;
    options.mFeatureAngleDeg = rOpts.feature_angle;
    options.mMaxIterations = rOpts.max_iterations;
    options.mMinPatchCells = rOpts.min_patch_cells;
    options.mRansacSeed = rOpts.ransac_seed;
    options.mTypes = rOpts.types;
    options.mRelative = rOpts.relative != 0;
    options.mAllowSplit = rOpts.allow_split != 0;
    options.mAllowMerge = rOpts.allow_merge != 0;
    if (rOpts.prefix && rOpts.prefix[0] != '\0')
        options.mPrefix = rOpts.prefix;
    return options;
}

}  // namespace meshioplusplus::capi

extern "C" {

mio_mesh* mio_refine_patches(const mio_mesh* mesh, const mio_refine_patches_opts* opts,
                             mio_refine_patches_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        const meshioplusplus::RefinePatchesOptions options =
            opts ? capi_refine_patches_options(*opts) : meshioplusplus::RefinePatchesOptions{};
        meshioplusplus::RefinePatchesResult r =
            meshioplusplus::refine_patches(mesh->mMesh, options);
        if (report) {
            *report = mio_refine_patches_report{};
            report->num_patches = r.mNumPatches;
            report->num_iterations = r.mNumIterations;
            report->num_splits = r.mNumSplits;
            report->num_merges = r.mNumMerges;
            report->num_absorbed = r.mNumAbsorbed;
            report->num_primitive = r.mNumPrimitive;
            report->num_freeform = r.mNumFreeform;
            report->num_facets = r.mNumFacets;
            report->tolerance = r.mTolerance;
            report->explained_area_fraction = r.mExplainedAreaFraction;
            report->initial_explained_area_fraction = r.mInitialExplainedAreaFraction;
            report->hausdorff_max = r.mHausdorffMax;
            report->hausdorff_rms = r.mHausdorffRms;
            report->initial_energy = r.mInitialEnergy;
            report->energy = r.mEnergy;
            report->stop = static_cast<std::int32_t>(r.mStop);
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

void mio_fit_cad_opts_init(mio_fit_cad_opts* opts) {
    if (!opts)
        return;
    *opts = mio_fit_cad_opts{};
    opts->max_demotion_rounds = 8;
    opts->exact_edges = 1;
    opts->types = MIO_FIT_ALL_TYPES;
    opts->freeform = 1;
    opts->freeform_degree = 3;
    opts->freeform_max_control = 64;
    opts->freeform_split = 1;
    opts->fillets = 1;
    opts->threads = 1;
    opts->merge_faces = 1;
    opts->backend = MIO_FIT_CAD_AUTO;
}

void mio_fit_cad_opts_ex_init(mio_fit_cad_opts_ex* opts) {
    if (!opts)
        return;
    *opts = mio_fit_cad_opts_ex{};
    opts->refine_segmentation = 0;
    mio_refine_patches_opts_init(&opts->refine);
    const meshioplusplus::FitCadOptions defaults;
    opts->freeform_general = defaults.mFreeformGeneral ? 1 : 0;
    opts->freeform_tolerance = defaults.mFreeformTolerance;
    opts->freeform_smoothing = defaults.mFreeformSmoothing;
    opts->max_freeform_poles = defaults.mMaxFreeformPoles;
    opts->max_freeform_iterations = defaults.mMaxFreeformIterations;
    opts->max_freeform_splits = defaults.mMaxFreeformSplits;
    opts->sew_tolerance = defaults.mSewTolerance;
    opts->extend_surfaces = defaults.mExtendSurfaces ? 1 : 0;
    opts->snap_junctions = defaults.mSnapJunctions ? 1 : 0;
    opts->face_deviation = defaults.mFaceDeviation ? 1 : 0;
}

void mio_fit_cad_opts_ex2_init(mio_fit_cad_opts_ex2* opts) {
    if (!opts)
        return;
    *opts = mio_fit_cad_opts_ex2{};
    const meshioplusplus::FitCadOptions defaults;
    opts->freeform_mode = static_cast<std::int32_t>(defaults.mFreeformMode);
    opts->freeform_parameterization = static_cast<std::int32_t>(defaults.mFreeformParameterization);
    opts->extraordinary_vertex = static_cast<std::int32_t>(defaults.mExtraordinaryVertex);
    opts->local_refine = static_cast<std::int32_t>(defaults.mLocalRefine);
    opts->freeform_g1_tolerance_deg = defaults.mFreeformG1ToleranceDeg;
    opts->freeform_max_control_points = defaults.mFreeformMaxControlPoints;
    opts->layout_target_patch_size = defaults.mLayoutTargetPatchSize;
    opts->layout_max_valence_deviation = defaults.mLayoutMaxValenceDeviation;
    opts->resegment_rounds = defaults.mResegmentRounds;
    opts->layout_snap_to_features = defaults.mLayoutSnapToFeatures ? 1 : 0;
    opts->validate_by_surface_sampling = defaults.mValidateBySurfaceSampling ? 1 : 0;
    opts->constrain_primitives = defaults.mConstrainPrimitives ? 1 : 0;
}

void mio_iga_opts_init(mio_iga_opts* opts) {
    if (!opts)
        return;
    *opts = mio_iga_opts{};
    for (int32_t& s : opts->subdivisions)
        s = 1;
    opts->trim_samples = 16;
    opts->edges = 1;
    opts->trim = 1;
}

}  // extern "C"

namespace meshioplusplus::capi {

meshioplusplus::IgaRefineOptions capi_iga_refine_options(const mio_iga_opts* pOpts) {
    mio_iga_opts o;
    mio_iga_opts_init(&o);
    if (pOpts)
        o = *pOpts;
    meshioplusplus::IgaRefineOptions r;
    for (std::size_t d = 0; d < 3; ++d) {
        r.mSubdivisions[d] = o.subdivisions[d];
        r.mElevate[d] = o.elevate[d];
    }
    return r;
}

meshioplusplus::IgaSampleOptions capi_iga_sample_options(const mio_iga_opts* pOpts) {
    mio_iga_opts o;
    mio_iga_opts_init(&o);
    if (pOpts)
        o = *pOpts;
    meshioplusplus::IgaSampleOptions s;
    s.mSubdivisions = o.sample_subdivisions;
    s.mTrimSamples = o.trim_samples;
    s.mEdges = o.edges != 0;
    s.mTrim = o.trim != 0;
    return s;
}

// A new handle of `rFormat` holding `rInfo`.
template <class Info>
mio_format_info* capi_iga_handle(const std::string& rFormat, Info&& rInfo) {
    auto handle = std::make_unique<mio_format_info>();
    handle->mFormat = rFormat;
    handle->mInfo = std::forward<Info>(rInfo);
    if (std::holds_alternative<meshioplusplus::BrepInfo>(handle->mInfo))
        capi_index_brep(*handle);
    return handle.release();
}

const char* const kCapiIgaNotNurbs = "meshio++: iga: the side channel is not a NURBS model";

// This thread's last mesh_cad_surface call: its per-face records and warnings.
CapiMeshCadState& capi_mesh_cad_state() {
    thread_local CapiMeshCadState state;
    return state;
}

}  // namespace meshioplusplus::capi

extern "C" {

mio_mesh* mio_iga_refine(const mio_format_info* info, const mio_iga_opts* opts,
                         mio_format_info** refined) {
    if (refined)
        *refined = nullptr;
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!info)
            throw std::invalid_argument("meshio++: format info handle is NULL");
        const meshioplusplus::IgaRefineOptions ro = capi_iga_refine_options(opts);
        const meshioplusplus::IgaSampleOptions so = capi_iga_sample_options(opts);
        if (const auto* p_nurbs = std::get_if<meshioplusplus::NurbsInfo>(&info->mInfo)) {
            const meshioplusplus::NurbsInfo r = meshioplusplus::iga_refine(*p_nurbs, ro);
            meshioplusplus::NurbsInfo mapped;
            auto mesh =
                std::make_unique<mio_mesh>(mio_mesh{meshioplusplus::iga_sample(r, so, &mapped)});
            if (refined)
                *refined = capi_iga_handle(info->mFormat, std::move(mapped));
            return mesh.release();
        }
        if (const auto* p_brep = std::get_if<meshioplusplus::BrepInfo>(&info->mInfo)) {
            meshioplusplus::BrepInfo r = meshioplusplus::iga_refine(*p_brep, ro);
            auto mesh = std::make_unique<mio_mesh>(mio_mesh{meshioplusplus::iga_sample(r, so)});
            if (refined)
                *refined = capi_iga_handle(info->mFormat, std::move(r));
            return mesh.release();
        }
        throw std::invalid_argument(kCapiIgaNotNurbs);
    });
}

mio_mesh* mio_iga_sample(const mio_format_info* info, const mio_iga_opts* opts,
                         mio_format_info** mapped) {
    if (mapped)
        *mapped = nullptr;
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!info)
            throw std::invalid_argument("meshio++: format info handle is NULL");
        const meshioplusplus::IgaSampleOptions so = capi_iga_sample_options(opts);
        if (const auto* p_nurbs = std::get_if<meshioplusplus::NurbsInfo>(&info->mInfo)) {
            meshioplusplus::NurbsInfo with_map;
            auto mesh = std::make_unique<mio_mesh>(
                mio_mesh{meshioplusplus::iga_sample(*p_nurbs, so, &with_map)});
            if (mapped)
                *mapped = capi_iga_handle(info->mFormat, std::move(with_map));
            return mesh.release();
        }
        if (const auto* p_brep = std::get_if<meshioplusplus::BrepInfo>(&info->mInfo)) {
            auto mesh =
                std::make_unique<mio_mesh>(mio_mesh{meshioplusplus::iga_sample(*p_brep, so)});
            if (mapped)
                *mapped = capi_iga_handle(info->mFormat, meshioplusplus::BrepInfo(*p_brep));
            return mesh.release();
        }
        throw std::invalid_argument(kCapiIgaNotNurbs);
    });
}

mio_status mio_iga_closest_point(const mio_format_info* info, int64_t patch, const double* points,
                                 int64_t num_points, double* params, double* closest,
                                 double* distances, int32_t* param_dim) {
    return guarded([&]() -> mio_status {
        if (!info || num_points < 0 || (num_points > 0 && !points) || patch < 0)
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: iga_closest_point: info/points is NULL, or the patch or the "
                        "point count is negative");
        const auto* p_nurbs = std::get_if<meshioplusplus::NurbsInfo>(&info->mInfo);
        const auto* p_brep = std::get_if<meshioplusplus::BrepInfo>(&info->mInfo);
        if (!p_nurbs && !p_brep)
            return fail(MIO_ERR_INVALID_ARG, kCapiIgaNotNurbs);
        const auto pi = static_cast<std::size_t>(patch);
        std::size_t sdim = 0;
        if (p_nurbs) {
            if (pi >= p_nurbs->mPatches.size())
                return fail(MIO_ERR_INVALID_ARG,
                            "meshio++: iga: patch " + std::to_string(patch) + " is out of range");
            sdim = p_nurbs->mPatches[pi].mControlPoints.Shape().size() == 2
                       ? p_nurbs->mPatches[pi].mControlPoints.Shape()[1]
                       : 0;
        } else {
            if (pi >= p_brep->mFaces.size())
                return fail(MIO_ERR_INVALID_ARG,
                            "meshio++: iga: face " + std::to_string(patch) + " is out of range");
            const std::int64_t pid = p_brep->mFaces[pi].mPatch;
            if (pid < 0 || static_cast<std::size_t>(pid) >= p_brep->mPatches.size())
                return fail(MIO_ERR_INVALID_ARG,
                            "meshio++: iga: face " + std::to_string(patch) + " names no patch");
            const auto& p = p_brep->mPatches[static_cast<std::size_t>(pid)];
            sdim = p.mControlPoints.Shape().size() == 2 ? p.mControlPoints.Shape()[1] : 0;
        }
        meshioplusplus::NDArray q(meshioplusplus::DType::Float64,
                                  {static_cast<std::size_t>(num_points), sdim});
        if (sdim > 0 && num_points > 0)
            std::copy(points, points + static_cast<std::size_t>(num_points) * sdim, q.As<double>());
        try {
            const meshioplusplus::IgaClosestPoint r =
                p_nurbs ? meshioplusplus::iga_closest_point(*p_nurbs, pi, q)
                        : meshioplusplus::iga_closest_point(*p_brep, pi, q);
            const auto n = static_cast<std::size_t>(num_points);
            const std::size_t dim = r.mParams.Shape()[1];
            if (param_dim)
                *param_dim = static_cast<int32_t>(dim);
            if (params)
                std::copy(r.mParams.As<double>(), r.mParams.As<double>() + n * dim, params);
            if (closest)
                std::copy(r.mPoints.As<double>(), r.mPoints.As<double>() + n * sdim, closest);
            if (distances)
                std::copy(r.mDistances.As<double>(), r.mDistances.As<double>() + n, distances);
        } catch (const std::invalid_argument& e) {
            return fail(MIO_ERR_INVALID_ARG, e.what());
        }
        return MIO_OK;
    });
}

static_assert(sizeof(mio_iga_remove_opts) == 72, "mio_iga_remove_opts layout changed");
static_assert(offsetof(mio_iga_remove_opts, reserved) == 40,
              "mio_iga_remove_opts: the reserved tail moved");

void mio_iga_remove_opts_init(mio_iga_remove_opts* opts) {
    if (opts)
        *opts = mio_iga_remove_opts{};
}

mio_mesh* mio_iga_remove_knots(const mio_format_info* info, const mio_iga_remove_opts* opts,
                               mio_format_info** reduced, int64_t capacity, double* report_knots,
                               int32_t* report_requested, int32_t* report_removed,
                               int64_t* num_report) {
    if (reduced)
        *reduced = nullptr;
    if (num_report)
        *num_report = 0;
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!info)
            throw std::invalid_argument("meshio++: format info handle is NULL");
        const auto* p_nurbs = std::get_if<meshioplusplus::NurbsInfo>(&info->mInfo);
        const auto* p_brep = std::get_if<meshioplusplus::BrepInfo>(&info->mInfo);
        if (!p_nurbs && !p_brep)
            throw std::invalid_argument(kCapiIgaNotNurbs);
        mio_iga_remove_opts o;
        mio_iga_remove_opts_init(&o);
        if (opts)
            o = *opts;
        if (o.patch < 0)
            throw std::invalid_argument("meshio++: iga: the patch index is negative");
        if (o.direction < 0)
            throw std::invalid_argument("meshio++: iga: the direction is negative");
        if (o.num_knots < 0 || (o.num_knots > 0 && !o.knots))
            throw std::invalid_argument("meshio++: iga: the knot list is NULL or negative");
        std::vector<double> knots;
        if (o.num_knots > 0)
            knots.assign(o.knots, o.knots + o.num_knots);
        meshioplusplus::IgaSampleOptions so;
        so.mSubdivisions = o.sample_subdivisions;
        meshioplusplus::IgaRemoveKnotsReport report;
        std::unique_ptr<mio_mesh> mesh;
        if (p_nurbs) {
            const meshioplusplus::NurbsInfo r =
                meshioplusplus::iga_remove_knots(*p_nurbs, static_cast<std::size_t>(o.patch),
                                                 o.direction, knots, o.tolerance, &report);
            meshioplusplus::NurbsInfo mapped;
            mesh = std::make_unique<mio_mesh>(mio_mesh{meshioplusplus::iga_sample(r, so, &mapped)});
            if (reduced)
                *reduced = capi_iga_handle(info->mFormat, std::move(mapped));
        } else {
            meshioplusplus::BrepInfo r =
                meshioplusplus::iga_remove_knots(*p_brep, static_cast<std::size_t>(o.patch),
                                                 o.direction, knots, o.tolerance, &report);
            mesh = std::make_unique<mio_mesh>(mio_mesh{meshioplusplus::iga_sample(r, so)});
            if (reduced)
                *reduced = capi_iga_handle(info->mFormat, std::move(r));
        }
        const auto n = static_cast<int64_t>(report.mKnots.size());
        for (int64_t i = 0; i < std::min(n, capacity); ++i) {
            const auto k = static_cast<std::size_t>(i);
            if (report_knots)
                report_knots[i] = report.mKnots[k];
            if (report_requested)
                report_requested[i] = report.mRequested[k];
            if (report_removed)
                report_removed[i] = report.mRemoved[k];
        }
        if (num_report)
            *num_report = n;
        return mesh.release();
    });
}

mio_mesh* mio_iga_bezier_extract(const mio_format_info* info, int64_t patch) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!info)
            throw std::invalid_argument("meshio++: format info handle is NULL");
        const auto* p_nurbs = std::get_if<meshioplusplus::NurbsInfo>(&info->mInfo);
        const auto* p_brep = std::get_if<meshioplusplus::BrepInfo>(&info->mInfo);
        if (!p_nurbs && !p_brep)
            throw std::invalid_argument(kCapiIgaNotNurbs);
        if (patch < 0)
            throw std::invalid_argument("meshio++: iga: the patch index is negative");
        if (p_nurbs)
            return new mio_mesh{
                meshioplusplus::iga_bezier_extract(*p_nurbs, static_cast<std::size_t>(patch))};
        return new mio_mesh{
            meshioplusplus::iga_bezier_extract(*p_brep, static_cast<std::size_t>(patch))};
    });
}

mio_iga_evaluation* mio_iga_evaluate(const mio_format_info* info, int64_t patch,
                                     const double* params, int64_t num_points, int32_t derivatives,
                                     int32_t trim_samples) {
    return capi_guarded_null<mio_iga_evaluation>([&]() -> mio_iga_evaluation* {
        if (!info)
            throw std::invalid_argument("meshio++: format info handle is NULL");
        if (!params && num_points > 0)
            throw std::invalid_argument("meshio++: params is NULL");
        if (patch < 0 || num_points < 0)
            throw std::invalid_argument("meshio++: negative patch or point count");
        const auto index = static_cast<std::size_t>(patch);
        const auto n = static_cast<std::size_t>(num_points);
        const auto make_params = [&](std::size_t Dim) {
            meshioplusplus::NDArray a(meshioplusplus::DType::Float64, {n, Dim});
            if (n)
                std::copy(params, params + n * Dim, a.As<double>());
            return a;
        };
        auto out = std::make_unique<mio_iga_evaluation>();
        if (const auto* p_nurbs = std::get_if<meshioplusplus::NurbsInfo>(&info->mInfo)) {
            if (index >= p_nurbs->mPatches.size())
                throw std::invalid_argument("meshio++: iga: patch out of range");
            out->mEval = meshioplusplus::iga_evaluate(
                *p_nurbs, index, make_params(p_nurbs->mPatches[index].mDegrees.size()),
                derivatives);
            return out.release();
        }
        if (const auto* p_brep = std::get_if<meshioplusplus::BrepInfo>(&info->mInfo)) {
            out->mFace = true;
            out->mEval = meshioplusplus::iga_evaluate(*p_brep, index, make_params(2), derivatives,
                                                      trim_samples);
            return out.release();
        }
        throw std::invalid_argument(kCapiIgaNotNurbs);
    });
}

int64_t mio_iga_evaluation_num_fields(const mio_iga_evaluation* evaluation) {
    if (!evaluation)
        return -1;
    return static_cast<int64_t>(evaluation->mEval.mFields.size());
}

mio_status mio_iga_evaluation_array(const mio_iga_evaluation* evaluation, int32_t which,
                                    int64_t index, const void** data, mio_dtype* dtype,
                                    int32_t* ndim, int64_t* shape) {
    return guarded([&]() -> mio_status {
        capi_require_arg(evaluation, "evaluation handle");
        const meshioplusplus::IgaEvaluation& e = evaluation->mEval;
        const meshioplusplus::NDArray* a = nullptr;
        switch (which) {
            case MIO_IGA_POINTS:
                a = &e.mPoints;
                break;
            case MIO_IGA_DERIVATIVES:
                a = e.mDerivatives.Size() ? &e.mDerivatives : nullptr;
                break;
            case MIO_IGA_NORMALS:
                a = e.mNormals.Size() ? &e.mNormals : nullptr;
                break;
            case MIO_IGA_SECOND_DERIVATIVES:
                a = e.mSecondDerivatives.Size() ? &e.mSecondDerivatives : nullptr;
                break;
            case MIO_IGA_INSIDE:
                a = evaluation->mFace ? &e.mInside : nullptr;
                break;
            case MIO_IGA_FIELD:
                if (index >= 0 && static_cast<std::size_t>(index) < e.mFields.size())
                    a = &e.mFields[static_cast<std::size_t>(index)];
                break;
            default:
                break;
        }
        if (!a)
            return fail(MIO_ERR_INVALID_ARG, "meshio++: iga: the evaluation holds no such array");
        return array_out(*a, data, dtype, ndim, shape);
    });
}

void mio_iga_evaluation_free(mio_iga_evaluation* evaluation) {
    delete evaluation;
}

void mio_mesh_cad_surface_opts_init(mio_mesh_cad_surface_opts* opts) {
    if (!opts)
        return;
    const meshioplusplus::MeshCadSurfaceOptions d;
    *opts = mio_mesh_cad_surface_opts{};
    opts->target_size = d.mTargetSize;
    opts->max_chordal_deviation = d.mMaxChordalDeviation;
    opts->tolerance = d.mGeometricTolerance;
    opts->min_points_per_edge = d.mMinPointsPerEdge;
    opts->max_points = d.mMaxPoints;
    opts->record_face_ids = d.mRecordFaceIds ? 1 : 0;
    opts->edges = d.mEdges ? 1 : 0;
    opts->match_unreferenced_trims = d.mMatchUnreferencedTrims ? 1 : 0;
    opts->strict = d.mStrict ? 1 : 0;
    opts->min_angle_deg = d.mMinAngleDeg;
    opts->smooth_iterations = static_cast<int32_t>(d.mSmoothIterations);
    opts->smooth_method = static_cast<int32_t>(d.mSmoothMethod);
    opts->order = d.mOrder;
    opts->pole_rings = d.mPoleRings;
    opts->grading = d.mGrading;
    opts->curvature_deviation = d.mCurvatureDeviation;
    opts->cells_across_gaps = d.mCellsAcrossGaps;
}

void mio_mesh_cad_surface_opts_ex_init(mio_mesh_cad_surface_opts_ex* opts) {
    if (!opts)
        return;
    *opts = mio_mesh_cad_surface_opts_ex{};
    opts->metric = MIO_MESH_CAD_METRIC_MEAN;
    // On by default since v19.0.0, as MeshCadSurfaceExtras is.
    const meshioplusplus::MeshCadSurfaceExtras d;
    opts->model_tolerances = d.mModelTolerances ? 1 : 0;
    opts->virtual_faces = d.mVirtualFaces ? 1 : 0;
}

mio_mesh* mio_mesh_cad_surface(const mio_format_info* info, const mio_mesh_cad_surface_opts* opts,
                               mio_mesh_cad_surface_report* report) {
    return mio_mesh_cad_surface2(info, opts, nullptr, report);
}

mio_mesh* mio_mesh_cad_surface2(const mio_format_info* info, const mio_mesh_cad_surface_opts* opts,
                                const mio_mesh_cad_surface_opts_ex* opts_ex,
                                mio_mesh_cad_surface_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        CapiMeshCadState& state = capi_mesh_cad_state();
        state.mFaces.clear();
        state.mWarnings.clear();
        state.mHistogram.fill(0);
        state.mCorners.clear();
        state.mSizes = meshioplusplus::MeshCadSizeReport{};
        state.mExtras = meshioplusplus::MeshCadSurfaceExtrasReport{};
        if (!info)
            throw std::invalid_argument("meshio++: format info handle is NULL");
        if (!opts)
            throw std::invalid_argument(
                "meshio++: mesh_cad_surface: options are required (target_size)");
        const auto* p_brep = std::get_if<meshioplusplus::BrepInfo>(&info->mInfo);
        if (!p_brep)
            throw std::invalid_argument(
                "meshio++: mesh_cad_surface: the side channel is not a B-rep (read a "
                "\"cad_json\", \"step\" or \"iges\" file)");
        meshioplusplus::MeshCadSurfaceOptions o;
        o.mTargetSize = opts->target_size;
        o.mMaxChordalDeviation = opts->max_chordal_deviation;
        o.mGeometricTolerance = opts->tolerance;
        o.mMinPointsPerEdge = opts->min_points_per_edge;
        o.mMaxPoints = opts->max_points;
        o.mRecordFaceIds = opts->record_face_ids != 0;
        o.mEdges = opts->edges != 0;
        o.mMatchUnreferencedTrims = opts->match_unreferenced_trims != 0;
        o.mStrict = opts->strict != 0;
        if (opts->smooth_method != MIO_MESH_CAD_SMOOTH_LAPLACIAN &&
            opts->smooth_method != MIO_MESH_CAD_SMOOTH_ODT)
            throw std::invalid_argument(
                "meshio++: mesh_cad_surface: smooth_method must be MIO_MESH_CAD_SMOOTH_LAPLACIAN "
                "or MIO_MESH_CAD_SMOOTH_ODT");
        o.mMinAngleDeg = opts->min_angle_deg;
        o.mSmoothIterations = opts->smooth_iterations;
        o.mSmoothMethod = static_cast<meshioplusplus::MeshCadSmoothing>(opts->smooth_method);
        o.mOrder = opts->order == 0 ? 1 : opts->order;
        o.mPoleRings = opts->pole_rings;
        o.mGrading = opts->grading;
        o.mCurvatureDeviation = opts->curvature_deviation;
        o.mCellsAcrossGaps = opts->cells_across_gaps;
        meshioplusplus::MeshCadSizeSources sources;
        meshioplusplus::MeshCadSurfaceExtras extras;
        if (opts_ex) {
            o.mReparamConditionNumber = opts_ex->reparam_condition_number;
            extras.mModelTolerances = opts_ex->model_tolerances != 0;
            extras.mVirtualFaces = opts_ex->virtual_faces != 0;
            extras.mLopCorners = opts_ex->lop_corners != 0;
            extras.mUntangle = opts_ex->untangle != 0;
            // The core refuses a value out of range by name.
            extras.mQuads = static_cast<meshioplusplus::MeshCadQuads>(opts_ex->quads);
            extras.mQuadPairs = static_cast<meshioplusplus::MeshCadQuadPairs>(opts_ex->quad_pairs);
            if (opts_ex->metric != MIO_MESH_CAD_METRIC_MEAN &&
                opts_ex->metric != MIO_MESH_CAD_METRIC_VARYING)
                throw std::invalid_argument(
                    "meshio++: mesh_cad_surface: metric must be MIO_MESH_CAD_METRIC_MEAN or "
                    "MIO_MESH_CAD_METRIC_VARYING");
            o.mMetric = static_cast<meshioplusplus::MeshCadMetric>(opts_ex->metric);
            sources.mVirtualEdges = opts_ex->virtual_edges != 0;
            const auto pairs = [](const int64_t* pIndex, const double* pSize, int64_t N,
                                  const char* pName) {
                std::vector<std::pair<std::int64_t, double>> v;
                if (N < 0 || (N > 0 && (!pIndex || !pSize)))
                    throw std::invalid_argument(std::string("meshio++: mesh_cad_surface: ") +
                                                pName + ": bad arrays");
                for (int64_t i = 0; i < N; ++i)
                    v.emplace_back(pIndex[i], pSize[i]);
                return v;
            };
            sources.mFaceSizes = pairs(opts_ex->face_size_faces, opts_ex->face_sizes,
                                       opts_ex->num_face_sizes, "face_sizes");
            sources.mEdgeSizes = pairs(opts_ex->edge_size_edges, opts_ex->edge_sizes,
                                       opts_ex->num_edge_sizes, "edge_sizes");
            if (opts_ex->background) {
                sources.pBackground = &opts_ex->background->mMesh;
                sources.mBackgroundArray = opts_ex->background_array && *opts_ex->background_array
                                               ? opts_ex->background_array
                                               : "size";
            }
            if (opts_ex->metric_background)
                sources.pMetricBackground = &opts_ex->metric_background->mMesh;
            if (opts_ex->metric_array)
                sources.mMetricArray = opts_ex->metric_array;
            sources.mMetricError = opts_ex->metric_error;
        }
        meshioplusplus::MeshCadSurfaceResult r = meshioplusplus::mesh_cad_surface(
            *p_brep, o, sources, extras, &state.mSizes, &state.mExtras);
        for (const std::string& w : r.mWarnings) {
            if (!state.mWarnings.empty())
                state.mWarnings += '\n';
            state.mWarnings += w;
        }
        state.mFaces = r.mFaces;
        state.mHistogram = r.mAngleHistogram;
        double min_input = 180.0;
        for (const auto& r_f : r.mFaces) {
            min_input = std::min(min_input, r_f.mMinInputAngleDeg);
            state.mCorners.insert(state.mCorners.end(), r_f.mSmallAngleCorners.begin(),
                                  r_f.mSmallAngleCorners.end());
        }
        if (report) {
            *report = mio_mesh_cad_surface_report{};
            report->num_points = r.mNumPoints;
            report->num_triangles = r.mNumTriangles;
            report->num_edge_segments = r.mNumEdgeSegments;
            report->num_faces = r.mNumFaces;
            report->num_failed = r.mNumFailed;
            report->num_edges = r.mNumEdges;
            report->num_open_edges = r.mNumOpenEdges;
            report->num_non_manifold_edges = r.mNumNonManifoldEdges;
            report->num_misoriented_edges = r.mNumMisorientedEdges;
            report->num_degenerate_dropped = r.mNumDegenerateDropped;
            report->tolerance = r.mTolerance;
            report->min_angle_deg = r.mMinAngleDeg;
            report->max_angle_deg = r.mMaxAngleDeg;
            report->min_edge = r.mMinEdge;
            report->max_edge = r.mMaxEdge;
            report->max_edge_gap = r.mMaxEdgeGap;
            report->num_warnings = static_cast<std::int64_t>(r.mWarnings.size());
            report->num_refinement_points = r.mNumRefinementPoints;
            report->num_faces_below_bound = r.mNumFacesBelowBound;
            report->num_smoothed = r.mNumSmoothed;
            report->min_input_angle_deg = min_input;
            report->num_curved_straightened = r.mNumCurvedStraightened;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int32_t mio_mesh_cad_surface_face_status(int64_t face) {
    const auto& faces = capi_mesh_cad_state().mFaces;
    if (face < 0 || static_cast<std::size_t>(face) >= faces.size())
        return -1;
    return static_cast<int32_t>(faces[static_cast<std::size_t>(face)].mStatus);
}

int64_t mio_mesh_cad_surface_face_reason(int64_t face, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        return capi_indexed_reason(capi_mesh_cad_state().mFaces, face,
                                   "meshio++: mesh_cad_surface: face index out of range", buf,
                                   buflen);
    });
}

int64_t mio_mesh_cad_surface_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_mesh_cad_state().mWarnings, buf, buflen);
    });
}

int64_t mio_mesh_cad_surface_angle_histogram(int64_t* bins, int64_t n) {
    return capi_guarded_count([&]() {
        if (n < 0 || (n > 0 && !bins))
            throw std::invalid_argument("meshio++: mesh_cad_surface: bad histogram buffer");
        const auto& r_h = capi_mesh_cad_state().mHistogram;
        const auto count = std::min<std::int64_t>(n, static_cast<std::int64_t>(r_h.size()));
        for (std::int64_t b = 0; b < count; ++b)
            bins[b] = r_h[static_cast<std::size_t>(b)];
        return static_cast<int64_t>(r_h.size());
    });
}

int64_t mio_mesh_cad_surface_face_size_limits(int64_t face, int64_t* edges, int64_t n) {
    return capi_guarded_count([&]() -> int64_t {
        return capi_copy_indexed_edges(capi_mesh_cad_state().mSizes.mLimitedByEdges, face, edges, n,
                                       [](const auto& rEntry) -> const auto& { return rEntry; });
    });
}

int64_t mio_mesh_cad_surface_num_virtual_edges(void) {
    return static_cast<int64_t>(capi_mesh_cad_state().mSizes.mVirtualEdges.size());
}

int64_t mio_mesh_cad_surface_virtual_edge(int64_t index, int64_t* edges, int64_t n) {
    return capi_guarded_count([&]() -> int64_t {
        return capi_copy_indexed_edges(capi_mesh_cad_state().mSizes.mVirtualEdges, index, edges, n,
                                       [](const auto& rEntry) -> const auto& { return rEntry; });
    });
}

int64_t mio_mesh_cad_surface_num_reparametrised(void) {
    return static_cast<int64_t>(capi_mesh_cad_state().mExtras.mReparametrised.size());
}

mio_status mio_mesh_cad_surface_reparametrised(int64_t index, int64_t* face,
                                               double* condition_number,
                                               double* condition_number_disc, int32_t* method) {
    return guarded([&]() -> mio_status {
        const auto& r_v = capi_mesh_cad_state().mExtras.mReparametrised;
        if (index < 0 || static_cast<std::size_t>(index) >= r_v.size())
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: mesh_cad_surface: reparametrised index out of range");
        const auto& r_f = r_v[static_cast<std::size_t>(index)];
        if (face)
            *face = r_f.mFace;
        if (condition_number)
            *condition_number = r_f.mConditionNumber;
        if (condition_number_disc)
            *condition_number_disc = r_f.mConditionNumberDisc;
        if (method)
            *method = r_f.mTaken ? r_f.mMethod : 0;
        return MIO_OK;
    });
}

int64_t mio_mesh_cad_surface_reparam_reason(int64_t index, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        return capi_indexed_reason(capi_mesh_cad_state().mExtras.mReparametrised, index,
                                   "meshio++: mesh_cad_surface: reparametrised index out of range",
                                   buf, buflen);
    });
}

int64_t mio_mesh_cad_surface_num_merged_faces(void) {
    return static_cast<int64_t>(capi_mesh_cad_state().mExtras.mMergedFaces.size());
}

mio_status mio_mesh_cad_surface_merged_face(int64_t index, int64_t* sliver, int64_t* host,
                                            double* width, int32_t* merged) {
    return guarded([&]() -> mio_status {
        const auto& r_v = capi_mesh_cad_state().mExtras.mMergedFaces;
        if (index < 0 || static_cast<std::size_t>(index) >= r_v.size())
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: mesh_cad_surface: merged face index out of range");
        const auto& r_m = r_v[static_cast<std::size_t>(index)];
        if (sliver)
            *sliver = r_m.mSliver;
        if (host)
            *host = r_m.mHost;
        if (width)
            *width = r_m.mWidth;
        if (merged)
            *merged = r_m.mMerged ? 1 : 0;
        return MIO_OK;
    });
}

int64_t mio_mesh_cad_surface_merged_face_edges(int64_t index, int64_t* edges, int64_t n) {
    return capi_guarded_count([&]() -> int64_t {
        return capi_copy_indexed_edges(
            capi_mesh_cad_state().mExtras.mMergedFaces, index, edges, n,
            [](const auto& rEntry) -> const auto& { return rEntry.mEdges; });
    });
}

int64_t mio_mesh_cad_surface_merged_face_reason(int64_t index, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        return capi_indexed_reason(capi_mesh_cad_state().mExtras.mMergedFaces, index,
                                   "meshio++: mesh_cad_surface: merged face index out of range",
                                   buf, buflen);
    });
}

int64_t mio_mesh_cad_surface_num_tolerance_uses(void) {
    return static_cast<int64_t>(capi_mesh_cad_state().mExtras.mToleranceUses.size());
}

mio_status mio_mesh_cad_surface_tolerance_use(int64_t index, int64_t* edge, double* declared,
                                              double* gap, int32_t* where) {
    return guarded([&]() -> mio_status {
        const auto& r_v = capi_mesh_cad_state().mExtras.mToleranceUses;
        if (index < 0 || static_cast<std::size_t>(index) >= r_v.size())
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: mesh_cad_surface: tolerance use index out of range");
        const auto& r_t = r_v[static_cast<std::size_t>(index)];
        if (edge)
            *edge = r_t.mEdge;
        if (declared)
            *declared = r_t.mDeclared;
        if (gap)
            *gap = r_t.mGap;
        if (where)
            *where = r_t.mWhere == "closed_start" ? MIO_MESH_CAD_TOLERANCE_CLOSED_START
                     : r_t.mWhere == "corner"     ? MIO_MESH_CAD_TOLERANCE_CORNER
                     : r_t.mWhere == "pairing"    ? MIO_MESH_CAD_TOLERANCE_PAIRING
                                                  : MIO_MESH_CAD_TOLERANCE_PROJECTION;
        return MIO_OK;
    });
}

static_assert(sizeof(mio_project_to_cad_opts) == 64, "mio_project_to_cad_opts layout");
static_assert(offsetof(mio_project_to_cad_opts, trim_samples) == 24,
              "mio_project_to_cad_opts layout");
static_assert(offsetof(mio_project_to_cad_opts, reserved) == 32, "mio_project_to_cad_opts layout");
static_assert(sizeof(mio_project_to_cad_report) == 96, "mio_project_to_cad_report layout");
static_assert(offsetof(mio_project_to_cad_report, max_move) == 56,
              "mio_project_to_cad_report layout");
static_assert(offsetof(mio_project_to_cad_report, num_on_curves) == 64,
              "mio_project_to_cad_report layout");

}  // extern "C"
