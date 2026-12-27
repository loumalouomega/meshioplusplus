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

/// A `char**` option as strings; NULL with a positive count throws.
std::vector<std::string> capi_strings(const char* const* pNames, int64_t Count, const char* pWhat) {
    if (Count < 0 || (Count > 0 && !pNames))
        throw std::invalid_argument(std::string("meshio++: ") + pWhat +
                                    " is NULL or its count negative");
    std::vector<std::string> out;
    for (int64_t i = 0; i < Count; ++i) {
        if (!pNames[i])
            throw std::invalid_argument(std::string("meshio++: a name in ") + pWhat + " is NULL");
        out.emplace_back(pNames[i]);
    }
    return out;
}

/// The steps of an open sequence, reading only the array @p rField.
meshioplusplus::SnapshotSource capi_snapshots(const mio_sequence* pSequence,
                                              const std::string& rField) {
    meshioplusplus::SnapshotSource out;
    out.mNumSteps = pSequence->mEntries.size();
    for (const meshioplusplus::SequenceEntry& entry : pSequence->mEntries)
        out.mTimes.push_back(entry.mTime);
    meshioplusplus::ReadOptions options = pSequence->mOptions;
    options.mDataArrays = std::vector<std::string>{rField};
    out.mVisit = [pSequence, options](
                     std::size_t Index,
                     const std::function<void(const meshioplusplus::Mesh&)>& rUse) {
        rUse(meshioplusplus::sequence_read_step(pSequence->mEntries, Index, pSequence->mFormat,
                                                options));
    };
    return out;
}

/// An `int` option of the core from its 64-bit field.
int capi_int(int64_t Value) {
    if (Value < INT_MIN || Value > INT_MAX)
        throw std::invalid_argument("meshio++: an integer option is out of range");
    return static_cast<int>(Value);
}

mio_sparse_operator* capi_sparse(meshioplusplus::MeshOperatorResult&& rOp) {
    return new mio_sparse_operator{std::move(rOp)};
}

}  // namespace

struct mio_dec {
    meshioplusplus::DecOperatorsResult mRes;
};

extern "C" {

static_assert(sizeof(mio_error_metric_opts) == 112,
              "mio_error_metric_opts grew outside its reserved tail");
static_assert(sizeof(mio_error_metric_report) == 80,
              "mio_error_metric_report grew outside its reserved tail");

void mio_error_metric_opts_init(mio_error_metric_opts* opts) {
    if (!opts)
        return;
    *opts = mio_error_metric_opts{};
    opts->norm = 2.0;
}

mio_mesh* mio_error_metric(const mio_mesh* mesh, const mio_error_metric_opts* opts,
                           mio_error_metric_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: error_metric: mesh is NULL");
        capi_require(opts, "meshio++: error_metric: opts is NULL");
        meshioplusplus::ErrorMetricOptions options;
        capi_require(opts->array, "meshio++: error_metric: array is required");
        options.mArrayName = opts->array;
        options.mTargetVertices = opts->target_vertices;
        options.mNorm = opts->norm;
        options.mHmin = opts->hmin;
        options.mHmax = opts->hmax;
        options.mGradation = opts->gradation;
        if (opts->output)
            options.mOutput = opts->output;
        options.mOverwrite = opts->overwrite != 0;
        meshioplusplus::ErrorMetricResult r = meshioplusplus::error_metric(mesh->mMesh, options);
        if (report) {
            *report = mio_error_metric_report{};
            report->complexity = r.mComplexity;
            report->max_anisotropy = r.mMaxAnisotropy;
            report->num_graded = r.mNumGraded;
            report->num_unrecovered = r.mNumUnrecovered;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

static_assert(sizeof(mio_vortex_criteria_opts) == 120,
              "mio_vortex_criteria_opts grew outside its reserved tail");
static_assert(sizeof(mio_vortex_criteria_report) == 112,
              "mio_vortex_criteria_report grew outside its reserved tail");

void mio_vortex_criteria_opts_init(mio_vortex_criteria_opts* opts) {
    if (!opts)
        return;
    *opts = mio_vortex_criteria_opts{};
    opts->viscosity = 1.0;
}

mio_mesh* mio_vortex_criteria(const mio_mesh* mesh, const mio_vortex_criteria_opts* opts,
                              mio_vortex_criteria_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: vortex_criteria: mesh is NULL");
        capi_require(opts, "meshio++: vortex_criteria: opts is NULL");
        meshioplusplus::VortexCriteriaOptions options;
        capi_require(opts->velocity, "meshio++: vortex_criteria: velocity is required");
        options.mVelocityField = opts->velocity;
        if (opts->num_criteria > 0)
            options.mCriteria = 0;
        for (const std::string& name : capi_strings(opts->criteria, opts->num_criteria, "criteria"))
            options.mCriteria |= meshioplusplus::vortex_criterion_from_name(name);
        if (opts->method)
            options.mGradientMethod = meshioplusplus::gradient_method_from_name(opts->method);
        if (opts->location)
            options.mLocation = meshioplusplus::data_location_from_name(opts->location);
        options.mDynamicViscosity = opts->viscosity;
        options.mWallRegions =
            capi_strings(opts->wall_regions, opts->num_wall_regions, "wall_regions");
        options.mWallFacets = opts->wall_facets != 0;
        options.mOverwrite = opts->overwrite != 0;
        meshioplusplus::VortexCriteriaResult r =
            meshioplusplus::vortex_criteria(mesh->mMesh, options);
        if (report) {
            *report = mio_vortex_criteria_report{};
            report->num_skipped = r.mNumSkipped;
            report->num_fallback = r.mNumFallback;
            report->num_wall_facets = r.mNumWallFacets;
            report->num_wall_skipped = r.mNumWallSkipped;
            report->wall_area = r.mWallArea;
            std::copy(r.mWallForce.begin(), r.mWallForce.end(), report->wall_force);
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

static_assert(sizeof(mio_vector_field_topology_opts) == 120,
              "mio_vector_field_topology_opts grew outside its reserved tail");
static_assert(sizeof(mio_vector_field_topology_report) == 128,
              "mio_vector_field_topology_report grew outside its reserved tail");

void mio_vector_field_topology_opts_init(mio_vector_field_topology_opts* opts) {
    if (!opts)
        return;
    *opts = mio_vector_field_topology_opts{};
    opts->tolerance = 1e-10;
    opts->max_iterations = 50;
    opts->merge_tolerance = 1e-06;
    opts->center_tolerance = 0.01;
    opts->offset = 0.001;
    opts->max_length = 2.0;
    opts->separatrices = 1;
}

mio_mesh* mio_vector_field_topology(const mio_mesh* mesh,
                                    const mio_vector_field_topology_opts* opts,
                                    mio_vector_field_topology_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: vector_field_topology: mesh is NULL");
        capi_require(opts, "meshio++: vector_field_topology: opts is NULL");
        meshioplusplus::VectorFieldTopologyOptions options;
        capi_require(opts->array, "meshio++: vector_field_topology: array is required");
        options.mArray = opts->array;
        options.mTolerance = opts->tolerance;
        options.mMaxIterations = opts->max_iterations;
        options.mMergeTolerance = opts->merge_tolerance;
        options.mCenterTolerance = opts->center_tolerance;
        options.mOffset = opts->offset;
        options.mMaxLength = opts->max_length;
        options.mMaxSteps = opts->max_steps;
        options.mTraceSeparatrices = opts->separatrices != 0;
        meshioplusplus::VectorFieldTopologyResult r =
            meshioplusplus::vector_field_topology(mesh->mMesh, options);
        if (report) {
            *report = mio_vector_field_topology_report{};
            report->num_attracting_nodes = r.mNumAttractingNodes;
            report->num_repelling_nodes = r.mNumRepellingNodes;
            report->num_attracting_foci = r.mNumAttractingFoci;
            report->num_repelling_foci = r.mNumRepellingFoci;
            report->num_saddles = r.mNumSaddles;
            report->num_centers = r.mNumCenters;
            report->num_degenerate = r.mNumDegenerate;
            report->num_separatrices = r.mNumSeparatrices;
            report->num_connected = r.mNumConnected;
            report->num_skipped = r.mNumSkipped;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

static_assert(sizeof(mio_helmholtz_hodge_opts) == 88,
              "mio_helmholtz_hodge_opts grew outside its reserved tail");
static_assert(sizeof(mio_helmholtz_hodge_report) == 96,
              "mio_helmholtz_hodge_report grew outside its reserved tail");

void mio_helmholtz_hodge_opts_init(mio_helmholtz_hodge_opts* opts) {
    if (!opts)
        return;
    *opts = mio_helmholtz_hodge_opts{};
    opts->tolerance = 1e-13;
}

mio_mesh* mio_helmholtz_hodge(const mio_mesh* mesh, const mio_helmholtz_hodge_opts* opts,
                              mio_helmholtz_hodge_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: helmholtz_hodge: mesh is NULL");
        capi_require(opts, "meshio++: helmholtz_hodge: opts is NULL");
        meshioplusplus::HelmholtzHodgeOptions options;
        capi_require(opts->array, "meshio++: helmholtz_hodge: array is required");
        options.mArray = opts->array;
        if (opts->location)
            options.mLocation = meshioplusplus::data_location_from_name(opts->location);
        if (opts->star)
            options.mStar = meshioplusplus::dec_star_from_name(opts->star);
        options.mTolerance = opts->tolerance;
        options.mOverwrite = opts->overwrite != 0;
        meshioplusplus::HelmholtzHodgeResult r =
            meshioplusplus::helmholtz_hodge(mesh->mMesh, options);
        if (report) {
            *report = mio_helmholtz_hodge_report{};
            report->energy = r.mEnergy;
            report->energy_exact = r.mEnergyExact;
            report->energy_coexact = r.mEnergyCoexact;
            report->energy_harmonic = r.mEnergyHarmonic;
            report->num_edges = r.mNumEdges;
            report->num_clamped = r.mNumClamped;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

static_assert(sizeof(mio_sequence_pod_opts) == 120,
              "mio_sequence_pod_opts grew outside its reserved tail");
static_assert(sizeof(mio_sequence_pod_report) == 96,
              "mio_sequence_pod_report grew outside its reserved tail");

void mio_sequence_pod_opts_init(mio_sequence_pod_opts* opts) {
    if (!opts)
        return;
    *opts = mio_sequence_pod_opts{};
    opts->num_modes = 10;
    opts->oversampling = 10;
    opts->power_iterations = 1;
    opts->max_snapshots = 64;
    opts->subtract_mean = 1;
    opts->mass_weighted = 1;
}

mio_mesh* mio_sequence_pod(mio_sequence* seq, const mio_sequence_pod_opts* opts,
                           mio_sequence_pod_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(seq, "meshio++: sequence_pod: seq is NULL");
        capi_require(opts, "meshio++: sequence_pod: opts is NULL");
        meshioplusplus::SequencePodOptions options;
        capi_require(opts->field, "meshio++: sequence_pod: field is required");
        options.mField = opts->field;
        if (opts->location)
            options.mLocation = meshioplusplus::data_location_from_name(opts->location);
        options.mNumModes = capi_int(opts->num_modes);
        if (opts->method)
            options.mMethod = meshioplusplus::pod_method_from_name(opts->method);
        options.mOversampling = capi_int(opts->oversampling);
        options.mPowerIterations = capi_int(opts->power_iterations);
        options.mSeed = static_cast<std::uint64_t>(opts->seed);
        options.mMaxSnapshots = capi_int(opts->max_snapshots);
        options.mSubtractMean = opts->subtract_mean != 0;
        options.mMassWeighted = opts->mass_weighted != 0;
        meshioplusplus::SequencePodResult r =
            meshioplusplus::sequence_pod(capi_snapshots(seq, options.mField), options);
        if (report) {
            *report = mio_sequence_pod_report{};
            report->num_steps = r.mNumSteps;
            report->num_modes = r.mNumModes;
            report->num_reads = r.mNumReads;
            report->total_energy = r.mTotalEnergy;
            report->captured_energy = r.mCapturedEnergy;
            report->randomized = r.mMethod == meshioplusplus::PodMethod::Randomized ? 1 : 0;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

static_assert(sizeof(mio_sequence_dmd_opts) == 160,
              "mio_sequence_dmd_opts grew outside its reserved tail");
static_assert(sizeof(mio_sequence_dmd_report) == 96,
              "mio_sequence_dmd_report grew outside its reserved tail");

void mio_sequence_dmd_opts_init(mio_sequence_dmd_opts* opts) {
    if (!opts)
        return;
    *opts = mio_sequence_dmd_opts{};
    opts->tolerance = 1e-10;
    opts->delays = 1;
    opts->oversampling = 10;
    opts->power_iterations = 1;
    opts->max_snapshots = 64;
    opts->max_directions = 64;
    opts->mass_weighted = 1;
}

mio_mesh* mio_sequence_dmd(mio_sequence* seq, const mio_sequence_dmd_opts* opts,
                           mio_sequence_dmd_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(seq, "meshio++: sequence_dmd: seq is NULL");
        capi_require(opts, "meshio++: sequence_dmd: opts is NULL");
        meshioplusplus::SequenceDmdOptions options;
        capi_require(opts->field, "meshio++: sequence_dmd: field is required");
        options.mField = opts->field;
        if (opts->location)
            options.mLocation = meshioplusplus::data_location_from_name(opts->location);
        options.mRank = capi_int(opts->rank);
        options.mTolerance = opts->tolerance;
        options.mDelays = capi_int(opts->delays);
        options.mSparsity = opts->sparsity;
        options.mTimeStep = opts->time_step;
        if (opts->method)
            options.mMethod = meshioplusplus::pod_method_from_name(opts->method);
        options.mOversampling = capi_int(opts->oversampling);
        options.mPowerIterations = capi_int(opts->power_iterations);
        options.mSeed = static_cast<std::uint64_t>(opts->seed);
        options.mMaxSnapshots = capi_int(opts->max_snapshots);
        options.mMaxDirections = capi_int(opts->max_directions);
        options.mSubtractMean = opts->subtract_mean != 0;
        options.mMassWeighted = opts->mass_weighted != 0;
        meshioplusplus::SequenceDmdResult r =
            meshioplusplus::sequence_dmd(capi_snapshots(seq, options.mField), options);
        if (report) {
            *report = mio_sequence_dmd_report{};
            report->num_steps = r.mNumSteps;
            report->rank = r.mRank;
            report->num_modes = r.mNumModes;
            report->num_reads = r.mNumReads;
            report->time_step = r.mTimeStep;
            report->residual = r.mResidual;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

static_assert(sizeof(mio_mortar_interface_opts) == 104,
              "mio_mortar_interface_opts grew outside its reserved tail");
static_assert(sizeof(mio_mortar_interface_report) == 144,
              "mio_mortar_interface_report grew outside its reserved tail");

void mio_mortar_interface_opts_init(mio_mortar_interface_opts* opts) {
    if (!opts)
        return;
    *opts = mio_mortar_interface_opts{};
    opts->normal_angle = 45.0;
}

mio_status mio_mortar_interface(const mio_mesh* slave, const mio_mesh* master,
                                const mio_mortar_interface_opts* opts, mio_sparse_operator** d,
                                mio_sparse_operator** m, mio_sparse_operator** p,
                                mio_mesh** quadrature, mio_mortar_interface_report* report) {
    return guarded([&]() -> mio_status {
        capi_require(slave, "meshio++: mortar_interface: slave is NULL");
        capi_require(master, "meshio++: mortar_interface: master is NULL");
        mio_mortar_interface_opts defaults;
        mio_mortar_interface_opts_init(&defaults);
        if (!opts)
            opts = &defaults;
        meshioplusplus::MortarInterfaceOptions options;
        if (opts->slave_region)
            options.mSlaveRegion = opts->slave_region;
        if (opts->master_region)
            options.mMasterRegion = opts->master_region;
        if (opts->basis)
            options.mBasis = meshioplusplus::mortar_basis_from_name(opts->basis);
        options.mMaxGap = opts->max_gap;
        options.mNormalAngle = opts->normal_angle;
        options.mOrder = capi_int(opts->order);
        options.mReturnQuadrature = opts->return_quadrature != 0;
        meshioplusplus::MortarInterfaceResult r =
            meshioplusplus::mortar_interface(slave->mMesh, master->mMesh, options);
        if (report) {
            *report = mio_mortar_interface_report{};
            report->num_slave_facets = r.mNumSlaveFacets;
            report->num_master_facets = r.mNumMasterFacets;
            report->num_pairs = r.mNumPairs;
            report->num_quadrature = r.mNumQuadrature;
            report->num_partial = r.mNumPartial;
            report->num_uncovered = r.mNumUncovered;
            report->num_lumped = r.mNumLumped;
            report->slave_area = r.mSlaveArea;
            report->master_area = r.mMasterArea;
            report->overlap_area = r.mOverlapArea;
            report->gap = r.mGap;
            report->max_gap = r.mMaxGap;
        }
        if (d)
            *d = capi_sparse(std::move(r.mD));
        if (m)
            *m = capi_sparse(std::move(r.mM));
        if (p)
            *p = capi_sparse(std::move(r.mP));
        if (quadrature)
            *quadrature =
                options.mReturnQuadrature ? new mio_mesh{std::move(r.mQuadrature)} : nullptr;
        return MIO_OK;
    });
}

static_assert(sizeof(mio_dec_operators_opts) == 64,
              "mio_dec_operators_opts grew outside its reserved tail");

void mio_dec_operators_opts_init(mio_dec_operators_opts* opts) {
    if (opts)
        *opts = mio_dec_operators_opts{};
}

mio_dec* mio_dec_operators(const mio_mesh* mesh, const mio_dec_operators_opts* opts) {
    return capi_guarded_null<mio_dec>([&]() -> mio_dec* {
        capi_require(mesh, "meshio++: dec_operators: mesh is NULL");
        meshioplusplus::DecOperatorsOptions options;
        if (opts && opts->star)
            options.mStar = meshioplusplus::dec_star_from_name(opts->star);
        if (opts)
            options.mPositive = opts->positive != 0;
        return new mio_dec{meshioplusplus::dec_operators(mesh->mMesh, options)};
    });
}

void mio_dec_free(mio_dec* dec) {
    delete dec;
}

int64_t mio_dec_dim(const mio_dec* dec) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(dec, "meshio++: dec is NULL");
        return dec->mRes.mDim;
    });
}

int64_t mio_dec_num_clamped(const mio_dec* dec) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(dec, "meshio++: dec is NULL");
        return dec->mRes.mNumClamped;
    });
}

int64_t mio_dec_num_degenerate(const mio_dec* dec) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(dec, "meshio++: dec is NULL");
        return dec->mRes.mNumDegenerate;
    });
}

const int64_t* mio_dec_edges(const mio_dec* dec, int64_t* count) {
    if (count)
        *count = dec ? static_cast<int64_t>(dec->mRes.mEdges.size() / 2) : 0;
    return dec ? dec->mRes.mEdges.data() : nullptr;
}

const int64_t* mio_dec_faces(const mio_dec* dec, int64_t* count) {
    if (count)
        *count = dec ? static_cast<int64_t>(dec->mRes.mFaces.size() / 3) : 0;
    return dec ? dec->mRes.mFaces.data() : nullptr;
}

mio_sparse_operator* mio_dec_derivative(const mio_dec* dec, int32_t degree) {
    return capi_guarded_null<mio_sparse_operator>([&]() -> mio_sparse_operator* {
        capi_require(dec, "meshio++: dec is NULL");
        if (degree < 0 || degree > 2)
            throw std::invalid_argument("meshio++: dec_derivative: degree must be 0, 1 or 2");
        const meshioplusplus::DecOperatorsResult& r = dec->mRes;
        return new mio_sparse_operator{degree == 0 ? r.mD0 : degree == 1 ? r.mD1 : r.mD2};
    });
}

const double* mio_dec_star(const mio_dec* dec, int32_t degree, int64_t* count) {
    if (count)
        *count = 0;
    if (!dec || degree < 0 || degree > 3)
        return nullptr;
    const meshioplusplus::DecOperatorsResult& r = dec->mRes;
    const std::vector<double>* stars[4] = {&r.mStar0, &r.mStar1, &r.mStar2, &r.mStar3};
    if (count)
        *count = static_cast<int64_t>(stars[degree]->size());
    return stars[degree]->data();
}

}  // extern "C"
