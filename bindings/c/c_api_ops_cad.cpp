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
// ---- roadmap 7.7 -----------------------------------------------------------

static_assert(sizeof(mio_constrain_primitives_opts) == 96, "mio_constrain_primitives_opts layout");
static_assert(sizeof(mio_constrain_primitives_report) == 64,
              "mio_constrain_primitives_report layout");
static_assert(sizeof(mio_face_support_opts) == 64, "mio_face_support_opts layout");
static_assert(sizeof(mio_face_support_report) == 64, "mio_face_support_report layout");
static_assert(sizeof(mio_recognize_holes_opts) == 64, "mio_recognize_holes_opts layout");
static_assert(sizeof(mio_recognize_holes_report) == 64, "mio_recognize_holes_report layout");
static_assert(sizeof(mio_hole) == 160, "mio_hole layout");
static_assert(sizeof(mio_hole_pattern) == 256, "mio_hole_pattern layout");
static_assert(sizeof(mio_fit_cad_iterate_opts) == 112, "mio_fit_cad_iterate_opts layout");
static_assert(sizeof(mio_fit_cad_iterate_report) == 96, "mio_fit_cad_iterate_report layout");

static_assert(sizeof(mio_profile_feature) == 96, "mio_profile_feature layout");
static_assert(sizeof(mio_profile_solid_report) == 64, "mio_profile_solid_report layout");

}  // extern "C"

namespace {
std::string& capi_profile_warnings() {
    thread_local std::string last;
    return last;
}
}  // namespace

extern "C" {

void mio_profile_feature_init(mio_profile_feature* feature) {
    if (!feature)
        return;
    *feature = mio_profile_feature{};
    feature->angle_deg = 360.0;
    feature->axis_direction[2] = 1.0;
}

int64_t mio_profile_features_from_text(const char* text, mio_profile_feature* out,
                                       int64_t capacity) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(text, "meshio++: profile_solid: text is NULL");
        const std::vector<meshioplusplus::ProfileFeature> feats =
            meshioplusplus::profile_features_from_text(text);
        for (std::size_t k = 0; k < feats.size() && static_cast<int64_t>(k) < capacity && out;
             ++k) {
            mio_profile_feature& r_o = out[k];
            mio_profile_feature_init(&r_o);
            r_o.kind = static_cast<int32_t>(feats[k].mKind);
            r_o.symmetric = feats[k].mSymmetric ? 1 : 0;
            r_o.distance = feats[k].mDistance;
            r_o.angle_deg = feats[k].mAngleDeg;
            r_o.radius = feats[k].mRadius;
            for (int c = 0; c < 3; ++c) {
                r_o.axis_origin[c] = feats[k].mAxisOrigin[static_cast<std::size_t>(c)];
                r_o.axis_direction[c] = feats[k].mAxisDirection[static_cast<std::size_t>(c)];
            }
        }
        return static_cast<int64_t>(feats.size());
    });
}

mio_mesh* mio_profile_solid(const mio_mesh* sketch, const mio_profile_feature* features,
                            int64_t num_features, const char* step_path, const char* provider,
                            double deflection, const mio_mesh* scan,
                            mio_profile_solid_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_profile_warnings().clear();
        capi_require(sketch, "meshio++: profile_solid: sketch is NULL");
        if (num_features < 0 || (num_features > 0 && !features))
            throw std::invalid_argument("meshio++: profile_solid: features is NULL");
        meshioplusplus::ProfileSolidOptions o;
        o.mProvider = provider ? provider : "";
        o.mDeflection = deflection;
        for (int64_t k = 0; k < num_features; ++k) {
            const mio_profile_feature& r_f = features[k];
            if (r_f.kind < MIO_PROFILE_EXTRUDE || r_f.kind > MIO_PROFILE_SHELL)
                throw std::invalid_argument("meshio++: profile_solid: a feature kind is 0 to 4");
            meshioplusplus::ProfileFeature f;
            f.mKind = static_cast<meshioplusplus::ProfileFeatureKind>(r_f.kind);
            f.mSymmetric = r_f.symmetric != 0;
            f.mDistance = r_f.distance;
            f.mAngleDeg = r_f.angle_deg;
            f.mRadius = r_f.radius;
            for (int c = 0; c < 3; ++c) {
                f.mAxisOrigin[static_cast<std::size_t>(c)] = r_f.axis_origin[c];
                f.mAxisDirection[static_cast<std::size_t>(c)] = r_f.axis_direction[c];
            }
            o.mFeatures.push_back(f);
        }
        meshioplusplus::ProfileSolidResult r = meshioplusplus::profile_solid(
            sketch->mMesh, step_path ? step_path : "", o, scan ? &scan->mMesh : nullptr);
        for (const std::string& w : r.mWarnings)
            capi_profile_warnings() += (capi_profile_warnings().empty() ? "" : "\n") + w;
        if (report) {
            *report = mio_profile_solid_report{};
            report->volume = r.mVolume;
            report->area = r.mArea;
            report->num_faces = r.mNumFaces;
            report->valid = r.mValid ? 1 : 0;
            report->num_warnings = static_cast<int32_t>(r.mWarnings.size());
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_profile_solid_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_profile_warnings(), buf, buflen);
    });
}

int32_t mio_has_profile_solid_provider(void) {
    return meshioplusplus::profile_solid_provider() ? 1 : 0;
}

void mio_constrain_primitives_opts_init(mio_constrain_primitives_opts* opts) {
    if (!opts)
        return;
    *opts = mio_constrain_primitives_opts{};
    opts->angle_tolerance_deg = -1.0;
    opts->distance_tolerance = -1.0;
    opts->min_fraction = -1.0;
}

}  // extern "C"

namespace {
// Triples (a, b, kind) as relations.
std::vector<meshioplusplus::PrimitiveRelation> capi_relations(const int64_t* pTriples, int64_t N) {
    std::vector<meshioplusplus::PrimitiveRelation> out;
    if (N < 0 || (N > 0 && !pTriples))
        throw std::invalid_argument("meshio++: constrain_primitives: a relation list is NULL");
    for (int64_t k = 0; k < N; ++k) {
        const int64_t kind = pTriples[3 * k + 2];
        if (kind < MIO_RELATION_COAXIAL || kind > MIO_RELATION_EQUAL_RADIUS)
            throw std::invalid_argument(
                "meshio++: constrain_primitives: a relation kind is 0 "
                "coaxial, 1 parallel, 2 perpendicular or 3 equal_radius");
        out.push_back({pTriples[3 * k], pTriples[3 * k + 1],
                       static_cast<meshioplusplus::PrimitiveRelationKind>(kind)});
    }
    return out;
}
}  // namespace

extern "C" {

mio_mesh* mio_constrain_primitives(const mio_mesh* mesh, const mio_constrain_primitives_opts* opts,
                                   mio_constrain_primitives_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_loop_last().mRelations.clear();
        capi_loop_last().mUnmet.clear();
        capi_require(mesh, "meshio++: constrain_primitives: mesh is NULL");
        meshioplusplus::ConstrainPrimitivesOptions o;
        if (opts) {
            o.mFaceTolerance = opts->face_tolerance;
            o.mAngleToleranceDeg = opts->angle_tolerance_deg;
            o.mDistanceTolerance = opts->distance_tolerance;
            o.mMinFraction = opts->min_fraction;
            o.mForce = capi_relations(opts->force, opts->num_force);
            o.mForbid = capi_relations(opts->forbid, opts->num_forbid);
        }
        meshioplusplus::ConstrainPrimitivesResult r =
            meshioplusplus::constrain_primitives(mesh->mMesh, o);
        if (report) {
            *report = mio_constrain_primitives_report{};
            report->num_constrained = r.mNumConstrained;
            report->num_groups = r.mNumGroups;
            report->num_relations = static_cast<int64_t>(r.mRelations.size());
            report->num_unmet = static_cast<int64_t>(r.mUnmet.size());
            report->face_tolerance = r.mFaceTolerance;
        }
        capi_loop_last().mRelations = r.mRelations;
        capi_loop_last().mUnmet = r.mUnmet;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_status mio_constrain_primitives_relation(int64_t k, int64_t* patch_a, int64_t* patch_b,
                                             int32_t* kind, double* angle_deg, double* distance,
                                             int32_t* forced) {
    return guarded([&]() -> mio_status {
        const auto& r_list = capi_loop_last().mRelations;
        if (k < 0 || k >= static_cast<int64_t>(r_list.size()))
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: constrain_primitives: relation index "
                        "out of range");
        const meshioplusplus::PrimitiveRelationRecord& r_rec = r_list[static_cast<std::size_t>(k)];
        if (patch_a)
            *patch_a = r_rec.mPatchA;
        if (patch_b)
            *patch_b = r_rec.mPatchB;
        if (kind)
            *kind = static_cast<int32_t>(r_rec.mKind);
        if (angle_deg)
            *angle_deg = r_rec.mAngleDeg;
        if (distance)
            *distance = r_rec.mDistance;
        if (forced)
            *forced = r_rec.mForced ? 1 : 0;
        return MIO_OK;
    });
}

mio_status mio_constrain_primitives_unmet(int64_t k, int64_t* patch_a, int64_t* patch_b,
                                          int32_t* kind) {
    return guarded([&]() -> mio_status {
        const auto& r_list = capi_loop_last().mUnmet;
        if (k < 0 || k >= static_cast<int64_t>(r_list.size()))
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: constrain_primitives: unmet index out of range");
        const meshioplusplus::PrimitiveRelation& r_rel = r_list[static_cast<std::size_t>(k)];
        if (patch_a)
            *patch_a = r_rel.mPatchA;
        if (patch_b)
            *patch_b = r_rel.mPatchB;
        if (kind)
            *kind = static_cast<int32_t>(r_rel.mKind);
        return MIO_OK;
    });
}

void mio_face_support_opts_init(mio_face_support_opts* opts) {
    if (!opts)
        return;
    *opts = mio_face_support_opts{};
    opts->measured_share = 0.9;
    opts->inferred_share = 0.1;
}

}  // extern "C"

namespace {
// The C options as FaceSupportOptions (NULL: the defaults).
meshioplusplus::FaceSupportOptions capi_face_support_options(const mio_face_support_opts* pOpts) {
    meshioplusplus::FaceSupportOptions o;
    if (pOpts) {
        o.mTolerance = pOpts->tolerance;
        o.mMeasuredShare = pOpts->measured_share;
        o.mInferredShare = pOpts->inferred_share;
        if (pOpts->hole_data)
            o.mHoleData = pOpts->hole_data;
    }
    return o;
}
}  // namespace

extern "C" {

mio_mesh* mio_face_support(const mio_mesh* solid, const mio_mesh* scan,
                           const mio_face_support_opts* opts, mio_face_support_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(solid, "meshio++: face_support: solid is NULL");
        capi_require(scan, "meshio++: face_support: scan is NULL");
        meshioplusplus::FaceSupportResult r = meshioplusplus::face_support(
            solid->mMesh, scan->mMesh, capi_face_support_options(opts));
        if (report) {
            *report = mio_face_support_report{};
            report->num_measured = r.mNumMeasured;
            report->num_partial = r.mNumPartial;
            report->num_inferred = r.mNumInferred;
            report->num_faces = static_cast<int64_t>(r.mFaceClass.size());
            report->share_within = r.mShareWithin;
            report->tolerance = r.mTolerance;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

}  // extern "C"

namespace {
// The K-th hole or pattern of this thread's last recognize_holes.
template <class T>
const T& capi_hole_item(const std::vector<T>& rList, int64_t K, const char* pWhat) {
    if (K < 0 || K >= static_cast<int64_t>(rList.size()))
        throw std::invalid_argument(std::string("meshio++: recognize_holes: ") + pWhat +
                                    " index out of range");
    return rList[static_cast<std::size_t>(K)];
}
}  // namespace

extern "C" {

void mio_recognize_holes_opts_init(mio_recognize_holes_opts* opts) {
    if (!opts)
        return;
    *opts = mio_recognize_holes_opts{};
    opts->angle_tolerance_deg = 1.0;
}

mio_mesh* mio_recognize_holes(const mio_mesh* skin, const mio_mesh* solid,
                              const mio_recognize_holes_opts* opts,
                              mio_recognize_holes_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_loop_last().mHoles.clear();
        capi_loop_last().mHolePatterns.clear();
        capi_require(skin, "meshio++: recognize_holes: skin is NULL");
        meshioplusplus::RecognizeHolesOptions o;
        if (opts) {
            o.mTolerance = opts->tolerance;
            o.mAngleToleranceDeg = opts->angle_tolerance_deg;
        }
        meshioplusplus::RecognizeHolesResult r =
            solid ? meshioplusplus::recognize_holes(skin->mMesh, solid->mMesh, o)
                  : meshioplusplus::recognize_holes(skin->mMesh, o);
        if (report) {
            *report = mio_recognize_holes_report{};
            report->num_holes = static_cast<int64_t>(r.mHoles.size());
            report->num_classified = r.mNumClassified;
            report->num_patterns = static_cast<int64_t>(r.mPatterns.size());
            report->num_bosses = r.mNumBosses;
            report->tolerance = r.mTolerance;
        }
        capi_loop_last().mHoles = std::move(r.mHoles);
        capi_loop_last().mHolePatterns = std::move(r.mPatterns);
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_status mio_recognize_holes_hole(int64_t k, mio_hole* out) {
    return guarded([&]() -> mio_status {
        capi_require(out, "meshio++: recognize_holes: out is NULL");
        const meshioplusplus::RecognizedHole& h =
            capi_hole_item(capi_loop_last().mHoles, k, "hole");
        *out = mio_hole{};
        out->kind = static_cast<int32_t>(h.mKind);
        out->reason = static_cast<int32_t>(h.mReason);
        out->support = static_cast<int32_t>(h.mSupport);
        out->through = h.mThrough ? 1 : 0;
        std::copy(h.mAxis.begin(), h.mAxis.end(), out->axis);
        std::copy(h.mCentre.begin(), h.mCentre.end(), out->centre);
        out->diameter = h.mDiameter;
        out->depth = h.mDepth;
        out->residual = h.mResidual;
        out->pattern = h.mPattern;
        out->num_steps = static_cast<int64_t>(h.mSteps.size());
        out->num_patches = static_cast<int64_t>(h.mPatches.size());
        out->num_faces = static_cast<int64_t>(h.mFaces.size());
        return MIO_OK;
    });
}

mio_status mio_recognize_holes_hole_lists(int64_t k, double* diameters, double* depths,
                                          int64_t* patches, int64_t* faces) {
    return guarded([&]() -> mio_status {
        const meshioplusplus::RecognizedHole& h =
            capi_hole_item(capi_loop_last().mHoles, k, "hole");
        for (std::size_t s = 0; s < h.mSteps.size(); ++s) {
            if (diameters)
                diameters[s] = h.mSteps[s].mDiameter;
            if (depths)
                depths[s] = h.mSteps[s].mDepth;
        }
        if (patches)
            std::copy(h.mPatches.begin(), h.mPatches.end(), patches);
        if (faces)
            std::copy(h.mFaces.begin(), h.mFaces.end(), faces);
        return MIO_OK;
    });
}

mio_status mio_recognize_holes_pattern(int64_t k, mio_hole_pattern* out) {
    return guarded([&]() -> mio_status {
        capi_require(out, "meshio++: recognize_holes: out is NULL");
        const meshioplusplus::HolePattern& p =
            capi_hole_item(capi_loop_last().mHolePatterns, k, "pattern");
        *out = mio_hole_pattern{};
        out->model = static_cast<int32_t>(p.mModel);
        std::copy(p.mAxis.begin(), p.mAxis.end(), out->axis);
        out->diameter = p.mDiameter;
        out->depth = p.mDepth;
        out->residual = p.mResidual;
        out->num_members = static_cast<int64_t>(p.mMembers.size());
        out->num_missing = static_cast<int64_t>(p.mMissing.size());
        out->num_outliers = static_cast<int64_t>(p.mOutliers.size());
        std::copy(p.mGridCount.begin(), p.mGridCount.end(), out->grid_count);
        std::copy(p.mGridPitch.begin(), p.mGridPitch.end(), out->grid_pitch);
        std::copy(p.mGridOrigin.begin(), p.mGridOrigin.end(), out->grid_origin);
        std::copy(p.mGridDirection.begin(), p.mGridDirection.end(), out->grid_direction);
        out->circle_count = p.mCircleCount;
        out->circle_radius = p.mCircleRadius;
        std::copy(p.mCircleCentre.begin(), p.mCircleCentre.end(), out->circle_centre);
        std::copy(p.mCircleStart.begin(), p.mCircleStart.end(), out->circle_start);
        return MIO_OK;
    });
}

mio_status mio_recognize_holes_pattern_lists(int64_t k, int64_t* members, double* missing,
                                             int64_t* outlier_holes, double* outlier_distances,
                                             double* outlier_sites) {
    return guarded([&]() -> mio_status {
        const meshioplusplus::HolePattern& p =
            capi_hole_item(capi_loop_last().mHolePatterns, k, "pattern");
        if (members)
            std::copy(p.mMembers.begin(), p.mMembers.end(), members);
        for (std::size_t s = 0; missing && s < p.mMissing.size(); ++s)
            std::copy(p.mMissing[s].begin(), p.mMissing[s].end(), missing + 3 * s);
        for (std::size_t s = 0; s < p.mOutliers.size(); ++s) {
            if (outlier_holes)
                outlier_holes[s] = p.mOutliers[s].mHole;
            if (outlier_distances)
                outlier_distances[s] = p.mOutliers[s].mDistance;
            if (outlier_sites)
                std::copy(p.mOutliers[s].mSite.begin(), p.mOutliers[s].mSite.end(),
                          outlier_sites + 3 * s);
        }
        return MIO_OK;
    });
}

void mio_fit_cad_iterate_opts_init(mio_fit_cad_iterate_opts* opts) {
    if (!opts)
        return;
    *opts = mio_fit_cad_iterate_opts{};
    opts->refine_factor = 0.25;
    opts->max_rounds = 4;
    opts->worst_faces = 3;
    opts->min_patch_cells = 1;
}

mio_mesh* mio_fit_cad_iterate(const mio_mesh* scan, const char* step_path,
                              const mio_fit_cad_iterate_opts* opts,
                              mio_fit_cad_iterate_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_loop_last().mRounds.clear();
        capi_require(scan, "meshio++: fit_cad_iterate: scan is NULL");
        meshioplusplus::FitCadIterateOptions o;
        if (opts) {
            o.mSegmentTolerance = opts->segment_tolerance;
            o.mFitTolerance = opts->fit_tolerance;
            o.mTargetWithin = opts->target_within;
            o.mTargetExplained = opts->target_explained;
            o.mRefineFactor = opts->refine_factor;
            if (opts->part_class < MIO_PART_ANY || opts->part_class > MIO_PART_FREEFORM)
                throw std::invalid_argument(
                    "meshio++: fit_cad_iterate: part_class is 0 any, 1 "
                    "analytic, 2 cast or 3 freeform");
            o.mPartClass = static_cast<meshioplusplus::FitCadPartClass>(opts->part_class);
            if (opts->backend < 0 || opts->backend > 2)
                throw std::invalid_argument(
                    "meshio++: fit_cad_iterate: backend is 0 auto, 1 occt or 2 native");
            o.mFitCad.mBackend = static_cast<meshioplusplus::FitCadBackend>(opts->backend);
            o.mMaxRounds = opts->max_rounds;
            o.mWorstFaces = opts->worst_faces;
            o.mMinPatchCells = opts->min_patch_cells;
        }
        meshioplusplus::FitCadIterateResult r =
            meshioplusplus::fit_cad_iterate(scan->mMesh, step_path ? step_path : "", o);
        const meshioplusplus::FitCadIterateRound& best =
            r.mRounds[static_cast<std::size_t>(r.mBestRound)];
        if (report) {
            *report = mio_fit_cad_iterate_report{};
            report->num_rounds = static_cast<int64_t>(r.mRounds.size());
            report->best_round = r.mBestRound;
            report->target_met = r.mTargetMet ? 1 : 0;
            report->stop_reason = r.mStopReason == "target"           ? 0
                                  : r.mStopReason == "no improvement" ? 1
                                  : r.mStopReason == "rounds"         ? 2
                                                                      : 3;
            report->target_within = r.mTargetWithin;
            report->share_within = best.mShareWithin;
            report->explained = best.mExplained;
            report->hausdorff_max = best.mHausdorffMax;
            report->num_faces = best.mNumFaces;
        }
        capi_loop_last().mRounds = r.mRounds;
        return new mio_mesh{std::move(r.mSupport.mMesh)};
    });
}

mio_status mio_fit_cad_iterate_round(int64_t k, double* share_within, double* explained,
                                     double* hausdorff_max, int64_t* num_faces,
                                     int64_t* num_resegmented) {
    return guarded([&]() -> mio_status {
        const auto& r_rounds = capi_loop_last().mRounds;
        if (k < 0 || k >= static_cast<int64_t>(r_rounds.size()))
            return fail(MIO_ERR_INVALID_ARG, "meshio++: fit_cad_iterate: round index out of range");
        const meshioplusplus::FitCadIterateRound& r_r = r_rounds[static_cast<std::size_t>(k)];
        if (share_within)
            *share_within = r_r.mShareWithin;
        if (explained)
            *explained = r_r.mExplained;
        if (hausdorff_max)
            *hausdorff_max = r_r.mHausdorffMax;
        if (num_faces)
            *num_faces = r_r.mNumFaces;
        if (num_resegmented)
            *num_resegmented = static_cast<int64_t>(r_r.mResegmented.size());
        return MIO_OK;
    });
}

mio_mesh* mio_align_datums(const mio_mesh* mesh, const char* primary, const char* secondary,
                           const char* origin, double matrix[16]) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: align_datums: mesh is NULL");
        capi_require(primary, "meshio++: align_datums: primary is NULL");
        capi_require(secondary, "meshio++: align_datums: secondary is NULL");
        meshioplusplus::AlignDatumsResult r = meshioplusplus::align_datums(
            mesh->mMesh, primary, secondary, origin ? std::string(origin) : std::string());
        if (matrix)
            std::copy(r.mMatrix.begin(), r.mMatrix.end(), matrix);
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_status mio_measure_element_primitive(const mio_mesh* mesh, const char* name, int32_t* type,
                                         double params[10]) {
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh && name && type && params, "measure_element_primitive: an argument");
        const auto [t, p] = meshioplusplus::measure_element_primitive(
            meshioplusplus::measure_element(mesh->mMesh, name));
        *type = static_cast<int32_t>(t);
        std::copy(p.begin(), p.end(), params);
        return MIO_OK;
    });
}

static_assert(sizeof(mio_step_elements_report) == 88, "mio_step_elements_report layout");

mio_status mio_write_step_elements(const char* path, const mio_mesh* mesh, const int64_t* patches,
                                   int64_t n, int64_t segments, mio_step_elements_report* report) {
    return guarded([&]() -> mio_status {
        capi_step_elements_warnings().clear();
        if (!path || !mesh || n < 0 || (n > 0 && !patches))
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: write_step_elements: path, mesh or patches is NULL");
        meshioplusplus::StepElementsOptions options;
        if (n > 0)
            options.mPatches.assign(patches, patches + n);
        if (segments != 0)
            options.mSegments = segments;
        const meshioplusplus::StepElementsResult r =
            meshioplusplus::write_step_elements(path, mesh->mMesh, options);
        for (const std::string& w : r.mWarnings)
            capi_step_elements_warnings() +=
                (capi_step_elements_warnings().empty() ? "" : "\n") + w;
        if (report) {
            *report = mio_step_elements_report{};
            report->num_planes = r.mNumPlanes;
            report->num_spheres = r.mNumSpheres;
            report->num_cylinders = r.mNumCylinders;
            report->num_cones = r.mNumCones;
            report->num_tori = r.mNumTori;
            report->num_skipped = r.mNumSkipped;
            report->num_warnings = static_cast<int64_t>(r.mWarnings.size());
        }
        return MIO_OK;
    });
}

int64_t mio_write_step_elements_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_step_elements_warnings(), buf, buflen);
    });
}

mio_mesh* mio_sections(const mio_mesh* mesh, const double* direction, const double* offsets,
                       int64_t n_offsets, double min_length, int record_parent_ids) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh || !direction || (n_offsets > 0 && !offsets) || n_offsets < 0)
            throw std::invalid_argument("meshio++: sections: mesh/direction/offsets is NULL");
        meshioplusplus::SectionsOptions o;
        o.mDirection = {direction[0], direction[1], direction[2]};
        o.mOffsets.assign(offsets, offsets + n_offsets);
        o.mMinLength = min_length;
        o.mRecordParentIds = record_parent_ids != 0;
        return new mio_mesh{meshioplusplus::sections(mesh->mMesh, o)};
    });
}

mio_mesh* mio_isosurface(const mio_mesh* mesh, const char* array_name, const double* isovalues,
                         int n_isovalues, int component, int record_parent_ids) {
    return mio_isosurface_ex(mesh, array_name, isovalues, n_isovalues, component, record_parent_ids,
                             MIO_ISOSURFACE_TETRA, nullptr);
}

mio_mesh* mio_isosurface_ex(const mio_mesh* mesh, const char* array_name, const double* isovalues,
                            int n_isovalues, int component, int record_parent_ids, int32_t method,
                            const char* gradient) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh || !array_name || !isovalues)
            throw meshioplusplus::ReadError("meshio++: mesh/array_name/isovalues is NULL");
        if (n_isovalues <= 0)
            throw meshioplusplus::ReadError("meshio++: at least one isovalue is required");
        meshioplusplus::IsosurfaceOptions opts;
        opts.mArrayName = array_name;
        opts.mIsovalues.assign(isovalues, isovalues + n_isovalues);
        if (component >= 0)
            opts.mComponent = component;
        opts.mRecordParentIds = record_parent_ids != 0;
        const auto how = capi_checked_enum<meshioplusplus::IsosurfaceMethod>(
            method, MIO_ISOSURFACE_DUAL, "isosurface", "method");
        return new mio_mesh{
            meshioplusplus::isosurface(mesh->mMesh, opts, how, gradient ? gradient : "")};
    });
}

mio_mesh* mio_gradient(const mio_mesh* mesh, const char* array_name, const char* op,
                       const char* method, const char* location, const char* output_name,
                       int component, int overwrite, int64_t* num_skipped, int64_t* num_fallback) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh || !array_name)
            throw meshioplusplus::ReadError("meshio++: mesh/array_name is NULL");
        meshioplusplus::GradientOptions opts;
        opts.mArrayName = array_name;
        opts.mOperator = meshioplusplus::gradient_operator_from_name(op ? op : "");
        opts.mMethod = meshioplusplus::gradient_method_from_name(method ? method : "");
        opts.mLocation =
            meshioplusplus::data_location_from_name((location && *location) ? location : "cell");
        if (output_name)
            opts.mOutputName = output_name;
        // A negative component means EVERY component here -- deliberately the
        // opposite of mio_isosurface, where it means the row magnitude.
        if (component >= 0)
            opts.mComponent = component;
        opts.mOverwrite = overwrite != 0;
        meshioplusplus::GradientResult r = meshioplusplus::gradient(mesh->mMesh, opts);
        if (num_skipped)
            *num_skipped = r.mNumSkipped;
        if (num_fallback)
            *num_fallback = r.mNumFallback;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_mesh* mio_hessian(const mio_mesh* mesh, const char* array_name, const char* method,
                      const char* location, const char* output_name, int overwrite,
                      int64_t* num_skipped, int64_t* num_fallback) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh || !array_name)
            throw meshioplusplus::ReadError("meshio++: mesh/array_name is NULL");
        meshioplusplus::HessianOptions opts;
        opts.mArrayName = array_name;
        opts.mMethod = meshioplusplus::gradient_method_from_name(method ? method : "");
        opts.mLocation =
            meshioplusplus::data_location_from_name((location && *location) ? location : "cell");
        if (output_name)
            opts.mOutputName = output_name;
        opts.mOverwrite = overwrite != 0;
        meshioplusplus::HessianResult r = meshioplusplus::hessian(mesh->mMesh, opts);
        if (num_skipped)
            *num_skipped = r.mNumSkipped;
        if (num_fallback)
            *num_fallback = r.mNumFallback;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_mesh* mio_estimate_error(const mio_mesh* mesh, const char* array_name, const char* method,
                             const char* marking, double marking_value, const char* output_name,
                             const char* marked_name, int overwrite, double* global_error,
                             int64_t* num_skipped, int64_t* num_marked) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh || !array_name)
            throw meshioplusplus::ReadError("meshio++: mesh/array_name is NULL");
        meshioplusplus::ErrorOptions opts;
        opts.mArrayName = array_name;
        opts.mMethod = meshioplusplus::error_method_from_name(method ? method : "");
        opts.mMarking = meshioplusplus::error_marking_from_name(marking ? marking : "");
        opts.mMarkingValue = marking_value;
        if (output_name)
            opts.mOutputName = output_name;
        if (marked_name)
            opts.mMarkedName = marked_name;
        opts.mOverwrite = overwrite != 0;
        meshioplusplus::ErrorResult r = meshioplusplus::estimate_error(mesh->mMesh, opts);
        if (global_error)
            *global_error = r.mGlobalError;
        if (num_skipped)
            *num_skipped = r.mNumSkipped;
        if (num_marked)
            *num_marked = r.mNumMarked;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

}  // extern "C"

namespace {

/// Translate the flat option struct into the core's RemeshOptions -- the
/// mio_refine_opts precedent (capi_refine_options).
static meshioplusplus::RemeshOptions capi_remesh_options(const mio_remesh_opts& rOpts) {
    meshioplusplus::RemeshOptions options;
    options.mNumClusters = rOpts.num_clusters;
    options.mSubdivide = rOpts.subdivide;
    options.mSubsampleRatio = rOpts.subsample_ratio;
    options.mMaxSubdivide = rOpts.max_subdivide;
    options.mMaxIterations = rOpts.max_iterations;
    options.mMaxRepairPasses = rOpts.max_repair_passes;
    options.mMetric =
        meshioplusplus::remesh_metric_from_name(rOpts.metric ? rOpts.metric : "isotropic");
    options.mGradation = rOpts.gradation;
    options.mPreserveBoundary = rOpts.preserve_boundary != 0;
    options.mMaxAnisotropy = rOpts.max_anisotropy;
    return options;
}

mio_mesh* capi_remesh(const mio_mesh* pMesh, const meshioplusplus::RemeshOptions& rOptions,
                      mio_remesh_report* pReport) {
    capi_require(pMesh, "meshio++: mesh is NULL");
    meshioplusplus::RemeshResult r = meshioplusplus::remesh(pMesh->mMesh, rOptions);
    if (pReport) {
        *pReport = mio_remesh_report{};
        pReport->num_clusters = r.mNumClusters;
        pReport->num_iterations = r.mNumIterations;
        pReport->subdivide_applied = r.mSubdivideApplied;
        pReport->num_isolated_clusters = r.mNumIsolatedClusters;
        pReport->num_non_manifold_vertices = r.mNumNonManifoldVertices;
    }
    return new mio_mesh{std::move(r.mMesh)};
}

}  // namespace

extern "C" {

static_assert(sizeof(mio_remesh_opts) == 120, "mio_remesh_opts grew outside its reserved tail");
static_assert(sizeof(mio_remesh_report) == 72, "mio_remesh_report grew outside its reserved tail");

void mio_remesh_opts_init(mio_remesh_opts* opts) {
    if (!opts)
        return;
    *opts = mio_remesh_opts{};  // value-initialized: zero every field first
    opts->subdivide = -1;
    opts->max_subdivide = 4;
    opts->subsample_ratio = 10.0;
    opts->max_iterations = 100;
    opts->max_repair_passes = 10;
    opts->preserve_boundary = 1;
    opts->max_anisotropy = meshioplusplus::kRemeshDefaultMaxAnisotropy;
}

mio_mesh* mio_remesh(const mio_mesh* mesh, int64_t num_clusters, int subdivide,
                     double subsample_ratio, int max_subdivide, int max_iterations,
                     int max_repair_passes, const char* metric, double gradation,
                     int preserve_boundary, int64_t* num_clusters_out, int64_t* num_iterations,
                     int* subdivide_applied, int64_t* num_isolated_clusters,
                     int64_t* num_non_manifold_vertices) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        meshioplusplus::RemeshOptions opts;
        opts.mNumClusters = num_clusters;
        opts.mSubdivide = subdivide;
        opts.mSubsampleRatio = subsample_ratio;
        opts.mMaxSubdivide = max_subdivide;
        opts.mMaxIterations = max_iterations;
        opts.mMaxRepairPasses = max_repair_passes;
        opts.mMetric = meshioplusplus::remesh_metric_from_name(metric ? metric : "isotropic");
        opts.mGradation = gradation;
        opts.mPreserveBoundary = preserve_boundary != 0;
        // max_anisotropy has no flat parameter here -- mio_remesh_ex is
        // required to move it away from the default (RemeshOptions's own
        // member-initializer default, inherited unchanged above).
        mio_remesh_report report{};
        mio_mesh* out = capi_remesh(mesh, opts, &report);
        if (num_clusters_out)
            *num_clusters_out = report.num_clusters;
        if (num_iterations)
            *num_iterations = report.num_iterations;
        if (subdivide_applied)
            *subdivide_applied = report.subdivide_applied;
        if (num_isolated_clusters)
            *num_isolated_clusters = report.num_isolated_clusters;
        if (num_non_manifold_vertices)
            *num_non_manifold_vertices = report.num_non_manifold_vertices;
        return out;
    });
}

mio_mesh* mio_remesh_ex(const mio_mesh* mesh, const mio_remesh_opts* opts,
                        mio_remesh_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (opts == nullptr) {
            mio_remesh_opts defaults;
            mio_remesh_opts_init(&defaults);
            return capi_remesh(mesh, capi_remesh_options(defaults), report);
        }
        return capi_remesh(mesh, capi_remesh_options(*opts), report);
    });
}

mio_mesh* mio_crop_bbox(const mio_mesh* mesh, const double* lo, const double* hi, int mode,
                        int record_ids) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh || !lo || !hi)
            throw meshioplusplus::ReadError("meshio++: mesh/lo/hi is NULL");
        meshioplusplus::CropMode m =
            (mode == 1) ? meshioplusplus::CropMode::Any : meshioplusplus::CropMode::All;
        return new mio_mesh{
            meshioplusplus::crop_bbox(mesh->mMesh, lo, hi, m, record_ids != 0).mMesh};
    });
}

mio_mesh* mio_crop_plane(const mio_mesh* mesh, const double* point, const double* normal, int mode,
                         int record_ids) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh || !point || !normal)
            throw meshioplusplus::ReadError("meshio++: mesh/point/normal is NULL");
        meshioplusplus::CropMode m =
            (mode == 1) ? meshioplusplus::CropMode::Any : meshioplusplus::CropMode::All;
        return new mio_mesh{
            meshioplusplus::crop_halfspace(mesh->mMesh, point, normal, m, record_ids != 0).mMesh};
    });
}

mio_mesh* mio_crop_predicate(const mio_mesh* mesh, const char* array, int compare, double value,
                             int record_ids) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh || !array)
            throw meshioplusplus::ReadError("meshio++: mesh/array is NULL");
        if (compare < 0 || compare > MIO_REFINE_NE)
            throw meshioplusplus::ReadError("meshio++: crop: unknown comparison " +
                                            std::to_string(compare));
        return new mio_mesh{
            meshioplusplus::crop_predicate(mesh->mMesh, array,
                                           static_cast<meshioplusplus::RefineCompare>(compare),
                                           value, record_ids != 0)
                .mMesh};
    });
}

mio_split_result* mio_split(const mio_mesh* mesh, const char* by, const char* tag_name) {
    return capi_guarded_null<mio_split_result>([&]() -> mio_split_result* {
        if (!mesh || !by)
            throw meshioplusplus::ReadError("meshio++: mesh/by is NULL");
        meshioplusplus::SplitResult r = meshioplusplus::split(
            mesh->mMesh, meshioplusplus::split_by_from_name(by), tag_name ? tag_name : "");
        auto* out = new mio_split_result{};
        out->mMeshes.reserve(r.mPieces.size());
        out->mKeys.reserve(r.mPieces.size());
        for (meshioplusplus::SplitPiece& p : r.mPieces) {
            out->mMeshes.push_back(mio_mesh{std::move(p.mMesh)});
            out->mKeys.push_back(std::move(p.mKey));
        }
        return out;
    });
}

int64_t mio_split_result_count(const mio_split_result* result) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(result, "meshio++: result is NULL");
        return static_cast<int64_t>(result->mMeshes.size());
    });
}

int64_t mio_split_result_key(const mio_split_result* result, int64_t index, char* buf,
                             int64_t buflen) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(result, "meshio++: result is NULL");
        if (index < 0 || static_cast<std::size_t>(index) >= result->mKeys.size())
            throw meshioplusplus::ReadError("meshio++: split piece index out of range");
        return copy_string(result->mKeys[static_cast<std::size_t>(index)], buf, buflen);
    });
}

const mio_mesh* mio_split_result_mesh(const mio_split_result* result, int64_t index) {
    return capi_guarded_null<const mio_mesh>([&]() -> const mio_mesh* {
        if (!result || index < 0 || static_cast<std::size_t>(index) >= result->mMeshes.size())
            return nullptr;
        return &result->mMeshes[static_cast<std::size_t>(index)];
    });
}

mio_mesh* mio_split_result_take_mesh(mio_split_result* result, int64_t index) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!result || index < 0 || static_cast<std::size_t>(index) >= result->mMeshes.size())
            throw meshioplusplus::ReadError("meshio++: split piece index out of range");
        return new mio_mesh{std::move(result->mMeshes[static_cast<std::size_t>(index)].mMesh)};
    });
}

void mio_split_result_free(mio_split_result* result) {
    delete result;
}

mio_convert_cells_result* mio_convert_cells(const mio_mesh* mesh, const char* mode,
                                            int record_parent_ids) {
    return capi_guarded_null<mio_convert_cells_result>([&]() -> mio_convert_cells_result* {
        if (!mesh || !mode)
            throw meshioplusplus::ReadError("meshio++: mesh/mode is NULL");
        meshioplusplus::ConvertCellsOptions options;
        options.mMode = meshioplusplus::convert_cells_mode_from_name(mode);
        options.mRecordParentIds = record_parent_ids != 0;
        meshioplusplus::ConvertCellsResult r = meshioplusplus::convert_cells(mesh->mMesh, options);
        auto* out = new mio_convert_cells_result{};
        capi_take_mesh_maps(*out, r);
        return out;
    });
}

mio_convert_cells_result* mio_convert_cells_ex(const mio_mesh* mesh, const char* mode,
                                               int record_parent_ids, int order, int full) {
    return capi_guarded_null<mio_convert_cells_result>([&]() -> mio_convert_cells_result* {
        if (!mesh || !mode)
            throw meshioplusplus::ReadError("meshio++: mesh/mode is NULL");
        meshioplusplus::ConvertCellsOptions options;
        options.mMode = meshioplusplus::convert_cells_mode_from_name(mode);
        options.mRecordParentIds = record_parent_ids != 0;
        if (order > 0)
            options.mOrder = order;
        else if (options.mMode == meshioplusplus::ConvertCellsMode::Reduce)
            options.mOrder = 1;
        options.mFull = full != 0;
        meshioplusplus::ConvertCellsResult r = meshioplusplus::convert_cells(mesh->mMesh, options);
        auto* out = new mio_convert_cells_result{};
        capi_take_mesh_maps(*out, r);
        return out;
    });
}

const mio_mesh* mio_convert_cells_result_mesh(const mio_convert_cells_result* result) {
    return capi_result_mesh(result);
}

mio_mesh* mio_convert_cells_result_take_mesh(mio_convert_cells_result* result) {
    return capi_result_take_mesh(result);
}

mio_status mio_convert_cells_result_point_map(const mio_convert_cells_result* result,
                                              const void** data, mio_dtype* dtype, int64_t* n) {
    return capi_result_point_map(result, data, dtype, n);
}

int64_t mio_convert_cells_result_num_cell_maps(const mio_convert_cells_result* result) {
    return capi_result_num_cell_maps(result);
}

mio_status mio_convert_cells_result_cell_map(const mio_convert_cells_result* result, int64_t block,
                                             const void** data, mio_dtype* dtype, int64_t* n) {
    return capi_result_cell_map(result, block, data, dtype, n);
}

void mio_convert_cells_result_free(mio_convert_cells_result* result) {
    delete result;
}

mio_subdivide_result* mio_subdivide(const mio_mesh* mesh, int record_parent_ids) {
    return capi_guarded_null<mio_subdivide_result>([&]() -> mio_subdivide_result* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::SubdivideOptions options;
        options.mRecordParentIds = record_parent_ids != 0;
        meshioplusplus::SubdivideResult r = meshioplusplus::subdivide(mesh->mMesh, options);
        auto* out = new mio_subdivide_result{};
        out->mMesh = mio_mesh{std::move(r.mMesh)};
        out->mCellMaps = std::move(r.mCellMaps);
        return out;
    });
}

const mio_mesh* mio_subdivide_result_mesh(const mio_subdivide_result* result) {
    return capi_result_mesh(result);
}

mio_mesh* mio_subdivide_result_take_mesh(mio_subdivide_result* result) {
    return capi_result_take_mesh(result);
}

int64_t mio_subdivide_result_num_cell_maps(const mio_subdivide_result* result) {
    return capi_result_num_cell_maps(result);
}

mio_status mio_subdivide_result_cell_map(const mio_subdivide_result* result, int64_t block,
                                         const void** data, mio_dtype* dtype, int64_t* n) {
    return capi_result_cell_map(result, block, data, dtype, n);
}

void mio_subdivide_result_free(mio_subdivide_result* result) {
    delete result;
}

mio_agglomerate_result* mio_agglomerate(const mio_mesh* mesh, int64_t target_group_size) {
    return capi_guarded_null<mio_agglomerate_result>([&]() -> mio_agglomerate_result* {
        capi_require(mesh, "meshio++: mesh is NULL");
        if (target_group_size < 0)
            throw std::invalid_argument("meshio++: agglomerate: target_group_size must be >= 1");
        meshioplusplus::AgglomerateOptions options;
        options.mTargetGroupSize = static_cast<std::size_t>(target_group_size);
        meshioplusplus::AgglomerateResult r = meshioplusplus::agglomerate(mesh->mMesh, options);
        auto* out = new mio_agglomerate_result{};
        out->mMesh = mio_mesh{std::move(r.mMesh)};
        out->mCellMap = std::move(r.mCellMap);
        return out;
    });
}

void mio_agglomerate_opts_init(mio_agglomerate_opts* opts) {
    if (!opts)
        return;
    *opts = mio_agglomerate_opts{};
    opts->target_group_size = 8;
    opts->coplanar_angle = 1.0;
}

mio_agglomerate_result* mio_agglomerate_ex(const mio_mesh* mesh, const mio_agglomerate_opts* opts,
                                           int64_t* num_faces_merged, int64_t* num_rejected) {
    return capi_guarded_null<mio_agglomerate_result>([&]() -> mio_agglomerate_result* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::AgglomerateOptions options;
        if (opts) {
            if (opts->target_group_size < 1)
                throw std::invalid_argument(
                    "meshio++: agglomerate: target_group_size must be >= 1");
            options.mTargetGroupSize = static_cast<std::size_t>(opts->target_group_size);
            options.mMergeCoplanarFaces = opts->merge_coplanar_faces != 0;
            options.mCoplanarAngleDeg = opts->coplanar_angle;
            options.mMinSphericity = opts->min_sphericity;
        }
        meshioplusplus::AgglomerateResult r = meshioplusplus::agglomerate(mesh->mMesh, options);
        if (num_faces_merged)
            *num_faces_merged = r.mNumFacesMerged;
        if (num_rejected)
            *num_rejected = r.mNumRejected;
        auto* out = new mio_agglomerate_result{};
        out->mMesh = mio_mesh{std::move(r.mMesh)};
        out->mCellMap = std::move(r.mCellMap);
        return out;
    });
}

const mio_mesh* mio_agglomerate_result_mesh(const mio_agglomerate_result* result) {
    return capi_result_mesh(result);
}

mio_mesh* mio_agglomerate_result_take_mesh(mio_agglomerate_result* result) {
    return capi_result_take_mesh(result);
}

mio_status mio_agglomerate_result_cell_map(const mio_agglomerate_result* result, const void** data,
                                           mio_dtype* dtype, int64_t* n) {
    return guarded([&]() -> mio_status {
        capi_require_arg(result, "result");
        const NDArray& a = result->mCellMap;
        if (data)
            *data = a.Data();
        if (dtype)
            *dtype = from_dtype(a.Dtype());
        if (n)
            *n = a.Shape().empty() ? 0 : static_cast<int64_t>(a.Shape()[0]);
        return MIO_OK;
    });
}

void mio_agglomerate_result_free(mio_agglomerate_result* result) {
    delete result;
}

void mio_tet_to_poly_opts_init(mio_tet_to_poly_opts* opts) {
    if (!opts)
        return;
    *opts = mio_tet_to_poly_opts{};
    opts->feature_angle = 1.0;
}

mio_tet_to_poly_result* mio_tet_to_poly(const mio_mesh* mesh, const mio_tet_to_poly_opts* opts) {
    return capi_guarded_null<mio_tet_to_poly_result>([&]() -> mio_tet_to_poly_result* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::TetToPolyOptions options;
        if (opts) {
            options.mFeatureAngleDeg = opts->feature_angle;
            options.mPointDataToCellData = opts->point_data_to_cell_data != 0;
            options.mRecordVertexIds = opts->record_vertex_ids != 0;
            options.mDual = capi_checked_enum<meshioplusplus::TetToPolyDual>(
                opts->dual, MIO_TET_TO_POLY_VORONOI, "tet_to_poly", "dual");
            options.mCollapseEdges = opts->collapse_edges;
        }
        meshioplusplus::TetToPolyResult r = meshioplusplus::tet_to_poly(mesh->mMesh, options);
        auto* out = new mio_tet_to_poly_result{};
        out->mMesh = mio_mesh{std::move(r.mMesh)};
        out->mVertexMap = std::move(r.mVertexMap);
        out->mNumNewPoints = r.mNumNewPoints;
        out->mNumBoundaryFaces = r.mNumBoundaryFaces;
        out->mNumSplitVertices = r.mNumSplitVertices;
        out->mNumParts = r.mNumParts;
        out->mNumNonConvex = r.mNumNonConvex;
        out->mNumCollapsedEdges = r.mNumCollapsedEdges;
        out->mMaxTiltDeg = r.mMaxTiltDeg;
        return out;
    });
}

const mio_mesh* mio_tet_to_poly_result_mesh(const mio_tet_to_poly_result* result) {
    return capi_result_mesh(result);
}

mio_mesh* mio_tet_to_poly_result_take_mesh(mio_tet_to_poly_result* result) {
    return capi_result_take_mesh(result);
}

mio_status mio_tet_to_poly_result_vertex_map(const mio_tet_to_poly_result* result,
                                             const void** data, mio_dtype* dtype, int64_t* n) {
    return guarded([&]() -> mio_status {
        capi_require_arg(result, "result");
        const NDArray& a = result->mVertexMap;
        if (data)
            *data = a.Data();
        if (dtype)
            *dtype = from_dtype(a.Dtype());
        if (n)
            *n = a.Shape().empty() ? 0 : static_cast<int64_t>(a.Shape()[0]);
        return MIO_OK;
    });
}

mio_status mio_tet_to_poly_result_counts(const mio_tet_to_poly_result* result,
                                         int64_t* num_new_points, int64_t* num_boundary_faces,
                                         int64_t* num_split_vertices) {
    return guarded([&]() -> mio_status {
        capi_require_arg(result, "result");
        if (num_new_points)
            *num_new_points = result->mNumNewPoints;
        if (num_boundary_faces)
            *num_boundary_faces = result->mNumBoundaryFaces;
        if (num_split_vertices)
            *num_split_vertices = result->mNumSplitVertices;
        return MIO_OK;
    });
}

mio_status mio_tet_to_poly_result_voronoi(const mio_tet_to_poly_result* result, int64_t* num_parts,
                                          int64_t* num_non_convex, int64_t* num_collapsed_edges,
                                          double* max_tilt_deg) {
    return guarded([&]() -> mio_status {
        capi_require_arg(result, "result");
        if (num_parts)
            *num_parts = result->mNumParts;
        if (num_non_convex)
            *num_non_convex = result->mNumNonConvex;
        if (num_collapsed_edges)
            *num_collapsed_edges = result->mNumCollapsedEdges;
        if (max_tilt_deg)
            *max_tilt_deg = result->mMaxTiltDeg;
        return MIO_OK;
    });
}

void mio_tet_to_poly_result_free(mio_tet_to_poly_result* result) {
    delete result;
}

mio_convert_cells_result* mio_poly_to_tet(const mio_mesh* mesh, int record_parent_ids,
                                          int64_t* num_exact_tets, int64_t* num_fanned_cells) {
    return capi_guarded_null<mio_convert_cells_result>([&]() -> mio_convert_cells_result* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::PolyToTetOptions options;
        options.mRecordParentIds = record_parent_ids != 0;
        meshioplusplus::PolyToTetResult r = meshioplusplus::poly_to_tet(mesh->mMesh, options);
        if (num_exact_tets)
            *num_exact_tets = r.mNumExactTets;
        if (num_fanned_cells)
            *num_fanned_cells = r.mNumFannedCells;
        auto* out = new mio_convert_cells_result{};
        capi_take_mesh_maps(*out, r);
        return out;
    });
}

// The two flat enums duplicate the C++ ones across the ABI, so drift is a
// compile error rather than a wrong answer -- the mio_region_kind pattern.
static_assert(static_cast<int>(meshioplusplus::RefineClosure::RedGreen) ==
                  MIO_REFINE_CLOSURE_REDGREEN,
              "mio_refine_closure drifted from RefineClosure");
static_assert(static_cast<int>(meshioplusplus::RefineClosure::Propagate) ==
                  MIO_REFINE_CLOSURE_PROPAGATE,
              "mio_refine_closure drifted from RefineClosure");
static_assert(static_cast<int>(meshioplusplus::RefineClosure::Balanced) ==
                  MIO_REFINE_CLOSURE_BALANCED,
              "mio_refine_closure drifted from RefineClosure");
static_assert(static_cast<int>(meshioplusplus::RefineCompare::Less) == MIO_REFINE_LT &&
                  static_cast<int>(meshioplusplus::RefineCompare::LessEqual) == MIO_REFINE_LE &&
                  static_cast<int>(meshioplusplus::RefineCompare::Greater) == MIO_REFINE_GT &&
                  static_cast<int>(meshioplusplus::RefineCompare::GreaterEqual) == MIO_REFINE_GE &&
                  static_cast<int>(meshioplusplus::RefineCompare::Equal) == MIO_REFINE_EQ &&
                  static_cast<int>(meshioplusplus::RefineCompare::NotEqual) == MIO_REFINE_NE,
              "mio_refine_compare drifted from RefineCompare");

// The size is ABI: the Fortran and Julia mirrors of this struct hard-code it,
// and the Julia binding checks it at load. Pinning it here makes a field added
// outside the `reserved` tail a compile error rather than silent corruption.
static_assert(sizeof(mio_refine_opts) == 112, "mio_refine_opts grew outside its reserved tail");

void mio_refine_opts_init(mio_refine_opts* opts) {
    if (!opts)
        return;
    *opts = mio_refine_opts{};  // value-initialized: all zero == refine everything once
    opts->levels = 1;
}

}  // extern "C"

namespace {

/// Translate the flat option struct into the core's RefineOptions.
static meshioplusplus::RefineOptions capi_refine_options(const mio_refine_opts& rOpts) {
    meshioplusplus::RefineOptions options;
    options.mLevels = rOpts.levels;
    options.mRecordParentIds = rOpts.record_parent_ids != 0;
    options.mRecordLevels = rOpts.record_levels != 0;
    options.mRecordHierarchy = rOpts.record_hierarchy != 0;
    options.mUndoGreenFirst = rOpts.undo_green_first != 0;
    if (rOpts.cells != nullptr && rOpts.num_cells > 0)
        options.mCells.assign(rOpts.cells, rOpts.cells + rOpts.num_cells);
    if (rOpts.region != nullptr)
        options.mRegion = rOpts.region;
    if (rOpts.predicate_array != nullptr)
        options.mPredicateArray = rOpts.predicate_array;
    options.mPredicateValue = rOpts.predicate_value;
    options.mClosure = capi_checked_enum<meshioplusplus::RefineClosure>(
        rOpts.closure, MIO_REFINE_CLOSURE_MIXED_GREEN, "refine", "closure");
    options.mPredicateOp = capi_checked_enum<meshioplusplus::RefineCompare>(
        rOpts.predicate_op, MIO_REFINE_NE, "refine", "comparison");
    return options;
}

mio_refine_result* capi_refine(const mio_mesh* pMesh,
                               const meshioplusplus::RefineOptions& rOptions) {
    capi_require(pMesh, "meshio++: mesh is NULL");
    meshioplusplus::RefineResult r = meshioplusplus::refine(pMesh->mMesh, rOptions);
    auto* out = new mio_refine_result{};
    capi_take_mesh_maps(*out, r);
    return out;
}

}  // namespace

extern "C" {

mio_refine_result* mio_refine(const mio_mesh* mesh, int levels, int record_parent_ids) {
    return capi_guarded_null<mio_refine_result>([&]() -> mio_refine_result* {
        meshioplusplus::RefineOptions options;
        options.mLevels = levels;
        options.mRecordParentIds = record_parent_ids != 0;
        return capi_refine(mesh, options);
    });
}

mio_refine_result* mio_refine_ex(const mio_mesh* mesh, const mio_refine_opts* opts) {
    return capi_guarded_null<mio_refine_result>([&]() -> mio_refine_result* {
        if (opts == nullptr)
            return capi_refine(mesh, meshioplusplus::RefineOptions{});
        return capi_refine(mesh, capi_refine_options(*opts));
    });
}

const mio_mesh* mio_refine_result_mesh(const mio_refine_result* result) {
    return capi_result_mesh(result);
}

mio_mesh* mio_refine_result_take_mesh(mio_refine_result* result) {
    return capi_result_take_mesh(result);
}

mio_status mio_refine_result_point_map(const mio_refine_result* result, const void** data,
                                       mio_dtype* dtype, int64_t* n) {
    return capi_result_point_map(result, data, dtype, n);
}

int64_t mio_refine_result_num_cell_maps(const mio_refine_result* result) {
    return capi_result_num_cell_maps(result);
}

mio_status mio_refine_result_cell_map(const mio_refine_result* result, int64_t block,
                                      const void** data, mio_dtype* dtype, int64_t* n) {
    return capi_result_cell_map(result, block, data, dtype, n);
}

void mio_refine_result_free(mio_refine_result* result) {
    delete result;
}

static_assert(sizeof(mio_tessellate_opts) == 72,
              "mio_tessellate_opts grew outside its reserved tail");
static_assert(sizeof(mio_tessellate_report) == 112,
              "mio_tessellate_report grew outside its reserved tail");

void mio_tessellate_opts_init(mio_tessellate_opts* opts) {
    if (!opts)
        return;
    *opts = mio_tessellate_opts{};
    opts->levels = 2;
    opts->curved = 1;
    opts->fields = 1;
}

mio_mesh* mio_tessellate(const mio_mesh* mesh, const mio_tessellate_opts* opts,
                         mio_tessellate_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::TessellateOptions options;
        if (opts) {
            options.mLevels = opts->levels;
            options.mCurved = opts->curved != 0;
            options.mFields = opts->fields != 0;
            options.mRecordStencil = opts->record_stencil != 0;
        }
        meshioplusplus::TessellateResult r = meshioplusplus::tessellate(mesh->mMesh, options);
        if (report) {
            *report = mio_tessellate_report{};
            report->num_source_points = r.mNumSourcePoints;
            report->num_source_cells = r.mNumSourceCells;
            report->num_curved_source_cells = r.mNumCurvedSourceCells;
            report->num_pass_through_source_cells = r.mNumPassThroughSourceCells;
            report->num_points = r.mNumPoints;
            report->num_cells = r.mNumCells;
            report->num_boundary_facets = r.mNumBoundaryFacets;
            report->num_interior_facets = r.mNumInteriorFacets;
            report->num_facets_with_bad_count = r.mNumFacetsWithBadCount;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

}  // extern "C"

namespace {

// The options of decimate and decimate_volume, from either the positional
// arguments or the fields of their _opts struct: the count is mTargetFaces or
// mTargetCells, and a NULL placement is "optimal".
extern "C++" {
template <class TOptions>
TOptions capi_decimate_options(double TargetRatio, std::int64_t TOptions::*pCount,
                               std::int64_t TargetCount, double MaxError, const char* pPlacement,
                               int PreserveBoundary, int PreserveFeatures, double FeatureAngle) {
    TOptions options;
    options.mTargetRatio = TargetRatio;
    options.*pCount = TargetCount;
    options.mMaxError = MaxError;
    options.mPlacement =
        meshioplusplus::decimate_placement_from_name(pPlacement ? pPlacement : "optimal");
    options.mPreserveBoundary = PreserveBoundary != 0;
    options.mPreserveFeatures = PreserveFeatures != 0;
    options.mFeatureAngleDeg = FeatureAngle;
    return options;
}
}  // extern "C++"

mio_decimate_result* capi_decimate(const mio_mesh* pMesh,
                                   const meshioplusplus::DecimateOptions& rOptions) {
    capi_require(pMesh, "meshio++: mesh is NULL");
    meshioplusplus::DecimateResult r = meshioplusplus::decimate(pMesh->mMesh, rOptions);
    auto* out = new mio_decimate_result{};
    capi_take_mesh_maps(*out, r);
    out->mFacesRemoved = r.mFacesRemoved;
    out->mPointsRemoved = r.mPointsRemoved;
    out->mCollapsesRejected = r.mCollapsesRejected;
    out->mMaxErrorApplied = r.mMaxErrorApplied;
    out->mDeviation = r.mDeviation;
    out->mDeviationMet = r.mDeviationMet;
    out->mRounds = r.mRounds;
    return out;
}

}  // namespace

extern "C" {

mio_decimate_result* mio_decimate(const mio_mesh* mesh, double target_ratio, int64_t target_faces,
                                  double max_error, const char* placement, int preserve_boundary,
                                  int preserve_features, double feature_angle) {
    return capi_guarded_null<mio_decimate_result>([&]() -> mio_decimate_result* {
        return capi_decimate(
            mesh, capi_decimate_options(
                      target_ratio, &meshioplusplus::DecimateOptions::mTargetFaces, target_faces,
                      max_error, placement, preserve_boundary, preserve_features, feature_angle));
    });
}

void mio_decimate_opts_init(mio_decimate_opts* opts) {
    if (!opts)
        return;
    *opts = mio_decimate_opts{};
    opts->target_ratio = -1.0;
    opts->target_faces = -1;
    opts->max_error = -1.0;
    opts->placement = nullptr;  // "optimal"
    opts->preserve_boundary = 1;
    opts->preserve_features = 1;
    opts->feature_angle = 30.0;
}

mio_decimate_result* mio_decimate_ex(const mio_mesh* mesh, const mio_decimate_opts* opts) {
    return capi_guarded_null<mio_decimate_result>([&]() -> mio_decimate_result* {
        capi_require(opts, "meshio++: opts is NULL");
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::DecimateOptions options = capi_decimate_options(
            opts->target_ratio, &meshioplusplus::DecimateOptions::mTargetFaces, opts->target_faces,
            opts->max_error, opts->placement, opts->preserve_boundary, opts->preserve_features,
            opts->feature_angle);
        options.mFrozen = capi_frozen_mask(mesh, opts->frozen, opts->num_frozen, "decimate");
        // The roadmap 7.8.5 fields read zero as unset, as the reserved tail was.
        if (opts->max_deviation != 0.0)
            options.mMaxDeviation = opts->max_deviation;
        if (opts->coverage != 0.0)
            options.mCoverage = opts->coverage;
        if (opts->max_faces > 0)
            options.mMaxFaces = opts->max_faces;
        return capi_decimate(mesh, options);
    });
}

static_assert(sizeof(mio_decimate_opts) == 96, "mio_decimate_opts grew outside its reserved tail");
static_assert(offsetof(mio_decimate_opts, max_deviation) == 64 &&
                  offsetof(mio_decimate_opts, coverage) == 72 &&
                  offsetof(mio_decimate_opts, max_faces) == 80,
              "mio_decimate_opts layout");

const mio_mesh* mio_decimate_result_mesh(const mio_decimate_result* result) {
    return capi_result_mesh(result);
}

mio_mesh* mio_decimate_result_take_mesh(mio_decimate_result* result) {
    return capi_result_take_mesh(result);
}

mio_status mio_decimate_result_point_map(const mio_decimate_result* result, const void** data,
                                         mio_dtype* dtype, int64_t* n) {
    return capi_result_point_map(result, data, dtype, n);
}

int64_t mio_decimate_result_num_cell_maps(const mio_decimate_result* result) {
    return capi_result_num_cell_maps(result);
}

mio_status mio_decimate_result_cell_map(const mio_decimate_result* result, int64_t block,
                                        const void** data, mio_dtype* dtype, int64_t* n) {
    return capi_result_cell_map(result, block, data, dtype, n);
}

int64_t mio_decimate_result_faces_removed(const mio_decimate_result* result) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(result, "meshio++: result is NULL");
        return result->mFacesRemoved;
    });
}

int64_t mio_decimate_result_points_removed(const mio_decimate_result* result) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(result, "meshio++: result is NULL");
        return result->mPointsRemoved;
    });
}

int64_t mio_decimate_result_collapses_rejected(const mio_decimate_result* result) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(result, "meshio++: result is NULL");
        return result->mCollapsesRejected;
    });
}

double mio_decimate_result_max_error_applied(const mio_decimate_result* result) {
    return guarded_ptr(-1.0, [&]() -> double {
        capi_require(result, "meshio++: result is NULL");
        return result->mMaxErrorApplied;
    });
}

double mio_decimate_result_deviation(const mio_decimate_result* result, int32_t* met,
                                     int64_t* rounds) {
    return guarded_ptr(-1.0, [&]() -> double {
        capi_require(result, "meshio++: result is NULL");
        if (met)
            *met = result->mDeviationMet ? 1 : 0;
        if (rounds)
            *rounds = result->mRounds;
        return result->mDeviation;
    });
}

void mio_decimate_result_free(mio_decimate_result* result) {
    delete result;
}

}  // extern "C"

namespace {

mio_decimate_volume_result* capi_decimate_volume(
    const mio_mesh* pMesh, const meshioplusplus::DecimateVolumeOptions& rOptions) {
    capi_require(pMesh, "meshio++: mesh is NULL");
    meshioplusplus::DecimateVolumeResult r =
        meshioplusplus::decimate_volume(pMesh->mMesh, rOptions);
    auto* out = new mio_decimate_volume_result{};
    capi_take_mesh_maps(*out, r);
    out->mTetsRemoved = r.mTetsRemoved;
    out->mPointsRemoved = r.mPointsRemoved;
    out->mCollapsesRejected = r.mCollapsesRejected;
    out->mMaxErrorApplied = r.mMaxErrorApplied;
    return out;
}

}  // namespace

extern "C" {

mio_decimate_volume_result* mio_decimate_volume(const mio_mesh* mesh, double target_ratio,
                                                int64_t target_cells, double max_error,
                                                const char* placement, int preserve_boundary,
                                                int preserve_features, double feature_angle) {
    return capi_guarded_null<mio_decimate_volume_result>([&]() -> mio_decimate_volume_result* {
        return capi_decimate_volume(
            mesh, capi_decimate_options(target_ratio,
                                        &meshioplusplus::DecimateVolumeOptions::mTargetCells,
                                        target_cells, max_error, placement, preserve_boundary,
                                        preserve_features, feature_angle));
    });
}

void mio_decimate_volume_opts_init(mio_decimate_volume_opts* opts) {
    if (!opts)
        return;
    *opts = mio_decimate_volume_opts{};
    opts->target_ratio = -1.0;
    opts->target_cells = -1;
    opts->max_error = -1.0;
    opts->placement = nullptr;  // "optimal"
    opts->preserve_boundary = 0;
    opts->preserve_features = 1;
    opts->feature_angle = 30.0;
}

mio_decimate_volume_result* mio_decimate_volume_ex(const mio_mesh* mesh,
                                                   const mio_decimate_volume_opts* opts) {
    return capi_guarded_null<mio_decimate_volume_result>([&]() -> mio_decimate_volume_result* {
        capi_require(opts, "meshio++: opts is NULL");
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::DecimateVolumeOptions options = capi_decimate_options(
            opts->target_ratio, &meshioplusplus::DecimateVolumeOptions::mTargetCells,
            opts->target_cells, opts->max_error, opts->placement, opts->preserve_boundary,
            opts->preserve_features, opts->feature_angle);
        options.mFrozen = capi_frozen_mask(mesh, opts->frozen, opts->num_frozen, "decimate_volume");
        return capi_decimate_volume(mesh, options);
    });
}

static_assert(sizeof(mio_decimate_volume_opts) == 96,
              "mio_decimate_volume_opts grew outside its reserved tail");

const mio_mesh* mio_decimate_volume_result_mesh(const mio_decimate_volume_result* result) {
    return capi_result_mesh(result);
}

mio_mesh* mio_decimate_volume_result_take_mesh(mio_decimate_volume_result* result) {
    return capi_result_take_mesh(result);
}

mio_status mio_decimate_volume_result_point_map(const mio_decimate_volume_result* result,
                                                const void** data, mio_dtype* dtype, int64_t* n) {
    return capi_result_point_map(result, data, dtype, n);
}

int64_t mio_decimate_volume_result_num_cell_maps(const mio_decimate_volume_result* result) {
    return capi_result_num_cell_maps(result);
}

mio_status mio_decimate_volume_result_cell_map(const mio_decimate_volume_result* result,
                                               int64_t block, const void** data, mio_dtype* dtype,
                                               int64_t* n) {
    return capi_result_cell_map(result, block, data, dtype, n);
}

int64_t mio_decimate_volume_result_tets_removed(const mio_decimate_volume_result* result) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(result, "meshio++: result is NULL");
        return result->mTetsRemoved;
    });
}

int64_t mio_decimate_volume_result_points_removed(const mio_decimate_volume_result* result) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(result, "meshio++: result is NULL");
        return result->mPointsRemoved;
    });
}

int64_t mio_decimate_volume_result_collapses_rejected(const mio_decimate_volume_result* result) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(result, "meshio++: result is NULL");
        return result->mCollapsesRejected;
    });
}

double mio_decimate_volume_result_max_error_applied(const mio_decimate_volume_result* result) {
    return guarded_ptr(-1.0, [&]() -> double {
        capi_require(result, "meshio++: result is NULL");
        return result->mMaxErrorApplied;
    });
}

void mio_decimate_volume_result_free(mio_decimate_volume_result* result) {
    delete result;
}

}  // extern "C"

namespace {

// Shared option assembly for mio_partition / mio_partition_labels. NULL strings
// mean "auto" / "eco" / unweighted (the *_from_name parsers accept "").
static meshioplusplus::PartitionOptions partition_options_from_c(
    // C API parameter names mirror the header
    // NOLINTNEXTLINE(readability-identifier-naming)
    int nparts, const char* method,
    // C API parameter names mirror the header
    // NOLINTNEXTLINE(readability-identifier-naming)
    double imbalance, const char* mode, int seed, int record_ids, int ghost_layers,
    // C API parameter names mirror the header
    // NOLINTNEXTLINE(readability-identifier-naming)
    const char* weights_key) {
    meshioplusplus::PartitionOptions options;
    options.mNParts = nparts;
    // By name, as Python does: a registered graph partitioner ("metis",
    // "scotch") resolves as well as the builtin "sfc", "kahip" and "auto".
    options.mMethodName = (method && *method) ? method : "auto";
    options.mImbalance = imbalance;
    options.mMode = meshioplusplus::partition_mode_from_name(mode ? mode : "");
    options.mSeed = seed;
    options.mRecordIds = record_ids != 0;
    options.mGhostLayers = ghost_layers;
    options.mWeightsKey = weights_key ? weights_key : "";
    return options;
}

}  // namespace

extern "C" {

mio_partition_result* mio_partition(const mio_mesh* mesh, int nparts, const char* method,
                                    double imbalance, const char* mode, int seed, int record_ids,
                                    int ghost_layers, const char* weights_key) {
    return capi_guarded_null<mio_partition_result>([&]() -> mio_partition_result* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::PartitionOptions options = partition_options_from_c(
            nparts, method, imbalance, mode, seed, record_ids, ghost_layers, weights_key);
        meshioplusplus::PartitionResult r = meshioplusplus::partition(mesh->mMesh, options);
        auto* out = new mio_partition_result{};
        out->mPieces.reserve(r.mPieces.size());
        for (meshioplusplus::PartitionPiece& p : r.mPieces) {
            mio_partition_result::Piece piece;
            capi_take_mesh_maps(piece, p);
            out->mPieces.push_back(std::move(piece));
        }
        return out;
    });
}

mio_partition_result* mio_partition_ex(const mio_mesh* mesh, int nparts, const char* method,
                                       double imbalance, const char* mode, int seed, int record_ids,
                                       int ghost_layers, const char* weights_key,
                                       int connected_parts) {
    return capi_guarded_null<mio_partition_result>([&]() -> mio_partition_result* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::PartitionOptions options = partition_options_from_c(
            nparts, method, imbalance, mode, seed, record_ids, ghost_layers, weights_key);
        options.mConnectedParts = connected_parts != 0;
        meshioplusplus::PartitionResult r = meshioplusplus::partition(mesh->mMesh, options);
        auto* out = new mio_partition_result{};
        out->mPieces.reserve(r.mPieces.size());
        for (meshioplusplus::PartitionPiece& p : r.mPieces) {
            mio_partition_result::Piece piece;
            capi_take_mesh_maps(piece, p);
            out->mPieces.push_back(std::move(piece));
        }
        return out;
    });
}

int64_t mio_graph_partitioner_names(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() -> int64_t {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative buffer length");
        std::string joined;
        for (const std::string& r_name : meshioplusplus::graph_partitioner_names())
            joined += (joined.empty() ? "" : "\n") + r_name;
        return copy_string(joined, buf, buflen);
    });
}

int64_t mio_partition_result_num_pieces(const mio_partition_result* result) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(result, "meshio++: result is NULL");
        return static_cast<int64_t>(result->mPieces.size());
    });
}

int mio_partition_result_part_id(const mio_partition_result* result, int64_t index) {
    return guarded_ptr(-1, [&]() -> int {
        capi_require(result, "meshio++: result is NULL");
        if (index < 0 || static_cast<std::size_t>(index) >= result->mPieces.size())
            throw meshioplusplus::ReadError("meshio++: piece index out of range");
        return static_cast<int>(index);
    });
}

const mio_mesh* mio_partition_result_mesh(const mio_partition_result* result, int64_t index) {
    return capi_guarded_null<const mio_mesh>([&]() -> const mio_mesh* {
        if (!result)
            return nullptr;
        if (index < 0 || static_cast<std::size_t>(index) >= result->mPieces.size())
            return nullptr;
        return &result->mPieces[static_cast<std::size_t>(index)].mMesh;
    });
}

mio_mesh* mio_partition_result_take_mesh(mio_partition_result* result, int64_t index) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(result, "meshio++: result is NULL");
        if (index < 0 || static_cast<std::size_t>(index) >= result->mPieces.size())
            throw meshioplusplus::ReadError("meshio++: piece index out of range");
        return new mio_mesh{
            std::move(result->mPieces[static_cast<std::size_t>(index)].mMesh.mMesh)};
    });
}

mio_status mio_partition_result_point_map(const mio_partition_result* result, int64_t index,
                                          const void** data, mio_dtype* dtype, int64_t* n) {
    return guarded([&]() -> mio_status {
        capi_require_arg(result, "result");
        if (index < 0 || static_cast<std::size_t>(index) >= result->mPieces.size())
            return fail(MIO_ERR_NOT_FOUND, "meshio++: piece index out of range");
        const NDArray& a = result->mPieces[static_cast<std::size_t>(index)].mPointMap;
        if (data)
            *data = a.Data();
        if (dtype)
            *dtype = from_dtype(a.Dtype());
        if (n)
            *n = a.Shape().empty() ? 0 : static_cast<int64_t>(a.Shape()[0]);
        return MIO_OK;
    });
}

int64_t mio_partition_result_num_cell_maps(const mio_partition_result* result) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(result, "meshio++: result is NULL");
        if (result->mPieces.empty())
            return 0;
        return static_cast<int64_t>(result->mPieces.front().mCellMaps.size());
    });
}

mio_status mio_partition_result_cell_map(const mio_partition_result* result, int64_t index,
                                         int64_t block, const void** data, mio_dtype* dtype,
                                         int64_t* n) {
    return guarded([&]() -> mio_status {
        capi_require_arg(result, "result");
        if (index < 0 || static_cast<std::size_t>(index) >= result->mPieces.size())
            return fail(MIO_ERR_NOT_FOUND, "meshio++: piece index out of range");
        const mio_partition_result::Piece& piece = result->mPieces[static_cast<std::size_t>(index)];
        if (block < 0 || static_cast<std::size_t>(block) >= piece.mCellMaps.size())
            return fail(MIO_ERR_NOT_FOUND, "meshio++: cell-map block index out of range");
        const NDArray& a = piece.mCellMaps[static_cast<std::size_t>(block)];
        if (data)
            *data = a.Data();
        if (dtype)
            *dtype = from_dtype(a.Dtype());
        if (n)
            *n = a.Shape().empty() ? 0 : static_cast<int64_t>(a.Shape()[0]);
        return MIO_OK;
    });
}

void mio_partition_result_free(mio_partition_result* result) {
    delete result;
}

mio_status mio_partition_labels(const mio_mesh* mesh, int nparts, const char* method,
                                double imbalance, const char* mode, int seed,
                                const char* weights_key, int64_t* labels, int64_t labels_size) {
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh, "mesh");
        capi_require_arg(labels, "labels");
        meshioplusplus::PartitionOptions options =
            partition_options_from_c(nparts, method, imbalance, mode, seed, /*record_ids=*/0,
                                     /*ghost_layers=*/0, weights_key);
        std::vector<NDArray> per_block = meshioplusplus::partition_labels(mesh->mMesh, options);
        int64_t total = 0;
        for (const NDArray& a : per_block)
            total += a.Shape().empty() ? 0 : static_cast<int64_t>(a.Shape()[0]);
        if (labels_size != total)
            return fail(MIO_ERR_INVALID_ARG, "meshio++: labels_size (" +
                                                 std::to_string(labels_size) +
                                                 ") does not equal the mesh's total cell count (" +
                                                 std::to_string(total) + ")");
        int64_t offset = 0;
        for (const NDArray& a : per_block) {
            const int64_t rows = a.Shape().empty() ? 0 : static_cast<int64_t>(a.Shape()[0]);
            std::memcpy(labels + offset, a.Data(),
                        static_cast<std::size_t>(rows) * sizeof(int64_t));
            offset += rows;
        }
        return MIO_OK;
    });
}

mio_status mio_stats(const mio_mesh* mesh, mio_stats_report* out) {
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh, "mesh");
        capi_require_arg(out, "out");
        meshioplusplus::StatsReport r = meshioplusplus::compute_stats(mesh->mMesh);
        out->num_points = r.mNumPoints;
        out->num_cells = r.mNumCells;
        for (int d = 0; d < 3; ++d) {
            out->bbox_min[d] = r.mBBoxMin[d];
            out->bbox_max[d] = r.mBBoxMax[d];
            out->extent[d] = r.mExtent[d];
            out->centroid[d] = r.mCentroid[d];
        }
        out->total_area = r.mTotalArea;
        out->signed_volume = r.mSignedVolume;
        out->unsigned_volume = r.mUnsignedVolume;
        out->num_inverted = r.mNumInverted;
        return MIO_OK;
    });
}

}  // extern "C"
