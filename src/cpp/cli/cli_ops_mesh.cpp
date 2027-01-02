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
#include "cli_internal.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"

namespace meshioplusplus::cli_verbs {

int cmd_profile_solid(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"features", {}, true},
                                          {"step", {}, true},
                                          {"scan", {}, true},
                                          {"provider", {}, true},
                                          {"deflection", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("profile-solid requires SKETCH and OUTFILE");
    if (!has_opt(p, "features"))
        throw std::runtime_error("profile-solid requires --features, e.g. 'extrude:10;fillet:0.5'");
    meshioplusplus::ProfileSolidOptions o;
    o.mFeatures = meshioplusplus::profile_features_from_text(opt_value(p, "features"));
    o.mProvider = opt_value(p, "provider");
    cli_opt_double(p, "deflection", o.mDeflection);
    const std::string fmt = opt_value(p, "input-format");
    const Mesh sketch = read_mesh_cli(p.positionals[0], fmt);
    Mesh scan;
    const bool has_scan = has_opt(p, "scan");
    if (has_scan)
        scan = read_mesh_cli(opt_value(p, "scan"), fmt);
    meshioplusplus::ProfileSolidResult r =
        meshioplusplus::profile_solid(sketch, opt_value(p, "step"), o, has_scan ? &scan : nullptr);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("volume", r.mVolume);
        json.Field("area", r.mArea);
        json.Field("num_faces", r.mNumFaces);
        json.Field("valid", r.mValid);
        json.Field("provider", r.mProvider);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        return 0;
    }
    std::cout << r.mNumFaces << " face(s), volume " << r.mVolume
              << (r.mValid ? "" : " (not a valid solid)") << " [" << r.mProvider << "]\n";
    for (const std::string& w : r.mWarnings)
        std::cout << "warning: " << w << "\n";
    return 0;
}

// constrain-primitives: fitted primitives under control (roadmap 7.7.3).
int cmd_constrain_primitives(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"face-tolerance", {}, true},
                                          {"angle-tolerance", {}, true},
                                          {"distance-tolerance", {}, true},
                                          {"min-fraction", {}, true},
                                          {"force", {}, true},
                                          {"forbid", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("constrain-primitives requires INFILE and OUTFILE");
    meshioplusplus::ConstrainPrimitivesOptions o;
    cli_opt_double(p, "face-tolerance", o.mFaceTolerance);
    cli_opt_double(p, "angle-tolerance", o.mAngleToleranceDeg);
    cli_opt_double(p, "distance-tolerance", o.mDistanceTolerance);
    cli_opt_double(p, "min-fraction", o.mMinFraction);
    for (const std::string& r_v : opt_values(p, "force"))
        o.mForce.push_back(cli_relation(r_v));
    for (const std::string& r_v : opt_values(p, "forbid"))
        o.mForbid.push_back(cli_relation(r_v));
    meshioplusplus::ConstrainPrimitivesResult r = meshioplusplus::constrain_primitives(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_constrained", r.mNumConstrained);
        json.Field("num_groups", r.mNumGroups);
        json.Field("face_tolerance", r.mFaceTolerance);
        json.Key("relations");
        json.BeginArray();
        for (const auto& r_rec : r.mRelations) {
            json.BeginObject();
            json.Field("patch_a", r_rec.mPatchA);
            json.Field("patch_b", r_rec.mPatchB);
            json.Field("relation", meshioplusplus::primitive_relation_name(r_rec.mKind));
            json.Field("angle_deg", r_rec.mAngleDeg);
            json.Field("distance", r_rec.mDistance);
            json.Field("forced", r_rec.mForced);
            json.EndObject();
        }
        json.EndArray();
        json.Key("unmet");
        json.BeginArray();
        for (const auto& r_rel : r.mUnmet) {
            json.BeginArray();
            json.Int(r_rel.mPatchA);
            json.Int(r_rel.mPatchB);
            json.String(meshioplusplus::primitive_relation_name(r_rel.mKind));
            json.EndArray();
        }
        json.EndArray();
        json.EndObject();
        return 0;
    }
    std::cout << r.mNumConstrained << " primitive(s) constrained in " << r.mNumGroups
              << " group(s); " << r.mRelations.size() << " relation(s), " << r.mUnmet.size()
              << " forced relation(s) unmet\n";
    return 0;
}

namespace {

// The report of recognize-holes, in the Python API's shape.
template <class TList>
void cli_json_numbers(meshioplusplus::cli::JsonOut& rJson, const char* pKey, const TList& rList) {
    rJson.Key(pKey);
    rJson.BeginArray();
    for (const auto v : rList) {
        if constexpr (std::is_floating_point_v<std::decay_t<decltype(v)>>)
            rJson.Number(v);
        else
            rJson.Int(v);
    }
    rJson.EndArray();
}

void cli_holes_json(meshioplusplus::cli::JsonOut& rJson,
                    const meshioplusplus::RecognizeHolesResult& rR) {
    rJson.BeginObject();
    rJson.Key("holes");
    rJson.BeginArray();
    for (const meshioplusplus::RecognizedHole& r_hole : rR.mHoles) {
        rJson.BeginObject();
        rJson.Field("kind", hole_kind_name(r_hole.mKind));
        rJson.Field("reason", hole_reason_name(r_hole.mReason));
        rJson.Field("through", r_hole.mThrough);
        cli_json_numbers(rJson, "axis", r_hole.mAxis);
        cli_json_numbers(rJson, "centre", r_hole.mCentre);
        rJson.Field("diameter", r_hole.mDiameter);
        rJson.Field("depth", r_hole.mDepth);
        rJson.Key("steps");
        rJson.BeginArray();
        for (const meshioplusplus::HoleStep& r_step : r_hole.mSteps) {
            rJson.BeginObject();
            rJson.Field("diameter", r_step.mDiameter);
            rJson.Field("depth", r_step.mDepth);
            rJson.EndObject();
        }
        rJson.EndArray();
        rJson.Field("residual", r_hole.mResidual);
        rJson.Field("support", hole_support_name(r_hole.mSupport));
        rJson.Field("pattern", r_hole.mPattern);
        cli_json_numbers(rJson, "patches", r_hole.mPatches);
        cli_json_numbers(rJson, "faces", r_hole.mFaces);
        rJson.EndObject();
    }
    rJson.EndArray();
    rJson.Key("patterns");
    rJson.BeginArray();
    for (const meshioplusplus::HolePattern& r_pat : rR.mPatterns) {
        rJson.BeginObject();
        rJson.Field("model", hole_pattern_model_name(r_pat.mModel));
        cli_json_numbers(rJson, "axis", r_pat.mAxis);
        rJson.Field("diameter", r_pat.mDiameter);
        rJson.Field("depth", r_pat.mDepth);
        rJson.Field("residual", r_pat.mResidual);
        cli_json_numbers(rJson, "members", r_pat.mMembers);
        rJson.Key("missing");
        rJson.BeginArray();
        for (const auto& r_site : r_pat.mMissing) {
            rJson.BeginArray();
            for (const double v : r_site)
                rJson.Number(v);
            rJson.EndArray();
        }
        rJson.EndArray();
        rJson.Key("outliers");
        rJson.BeginArray();
        for (const meshioplusplus::HoleOutlier& r_out : r_pat.mOutliers) {
            rJson.BeginObject();
            rJson.Field("hole", r_out.mHole);
            rJson.Field("distance", r_out.mDistance);
            cli_json_numbers(rJson, "site", r_out.mSite);
            rJson.EndObject();
        }
        rJson.EndArray();
        rJson.Key("grid");
        if (r_pat.mModel == meshioplusplus::HolePatternModel::Circle) {
            rJson.Null();
        } else {
            rJson.BeginObject();
            cli_json_numbers(rJson, "count", r_pat.mGridCount);
            cli_json_numbers(rJson, "pitch", r_pat.mGridPitch);
            cli_json_numbers(rJson, "origin", r_pat.mGridOrigin);
            cli_json_numbers(rJson, "direction", r_pat.mGridDirection);
            rJson.EndObject();
        }
        rJson.Key("circle");
        if (r_pat.mModel == meshioplusplus::HolePatternModel::Grid) {
            rJson.Null();
        } else {
            rJson.BeginObject();
            rJson.Field("count", r_pat.mCircleCount);
            rJson.Field("radius", r_pat.mCircleRadius);
            cli_json_numbers(rJson, "centre", r_pat.mCircleCentre);
            cli_json_numbers(rJson, "start", r_pat.mCircleStart);
            rJson.EndObject();
        }
        rJson.EndObject();
    }
    rJson.EndArray();
    rJson.Field("num_classified", rR.mNumClassified);
    rJson.Field("num_bosses", rR.mNumBosses);
    rJson.Field("tolerance", rR.mTolerance);
    rJson.Field("units", rR.mUnits);
    rJson.EndObject();
}

}  // namespace

// recognize-holes: the holes of a fitted skin and their patterns (roadmap 17.5).
int cmd_recognize_holes(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"solid", {}, true},
                                          {"tolerance", {}, true},
                                          {"angle-tolerance", {}, true},
                                          {"units", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.empty() || p.positionals.size() > 2)
        throw std::runtime_error("recognize-holes requires INFILE and an optional OUTFILE");
    meshioplusplus::RecognizeHolesOptions o;
    cli_opt_double(p, "tolerance", o.mTolerance);
    cli_opt_double(p, "angle-tolerance", o.mAngleToleranceDeg);
    if (has_opt(p, "units"))
        o.mUnits = opt_value(p, "units");
    const std::string fmt = opt_value(p, "input-format");
    const meshioplusplus::Mesh skin = read_mesh_cli(p.positionals[0], fmt);
    const meshioplusplus::RecognizeHolesResult r =
        has_opt(p, "solid")
            ? meshioplusplus::recognize_holes(skin, read_mesh_cli(opt_value(p, "solid"), fmt), o)
            : meshioplusplus::recognize_holes(skin, o);
    if (p.positionals.size() == 2)
        write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        cli_holes_json(json, r);
        return 0;
    }
    std::cout << r.mHoles.size() << " hole(s), " << r.mNumClassified << " classified; "
              << r.mNumBosses << " boss(es)\n";
    for (std::size_t k = 0; k < r.mPatterns.size(); ++k) {
        const meshioplusplus::HolePattern& r_pat = r.mPatterns[k];
        std::cout << "pattern " << k << ": " << hole_pattern_model_name(r_pat.mModel) << ", "
                  << r_pat.mMembers.size() << " hole(s) of diameter " << r_pat.mDiameter;
        if (r_pat.mGridCount[0] > 0)
            std::cout << ", " << r_pat.mGridCount[0] << " x " << r_pat.mGridCount[1] << " at "
                      << r_pat.mGridPitch[0] << " x " << r_pat.mGridPitch[1];
        if (r_pat.mCircleCount > 0)
            std::cout << ", " << r_pat.mCircleCount << " on radius " << r_pat.mCircleRadius;
        std::cout << "; " << r_pat.mMissing.size() << " missing\n";
    }
    return 0;
}

// face-support: the scan's support of each face of a fit_cad solid (roadmap 7.7.1).
int cmd_face_support(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"tolerance", {}, true},
                                          {"measured-share", {}, true},
                                          {"inferred-share", {}, true},
                                          {"hole-data", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() < 2 || p.positionals.size() > 3)
        throw std::runtime_error("face-support requires SOLID SCAN and an optional OUTFILE");
    meshioplusplus::FaceSupportOptions o;
    cli_opt_double(p, "tolerance", o.mTolerance);
    cli_opt_double(p, "measured-share", o.mMeasuredShare);
    cli_opt_double(p, "inferred-share", o.mInferredShare);
    if (has_opt(p, "hole-data"))
        o.mHoleData = opt_value(p, "hole-data");
    const std::string fmt = opt_value(p, "input-format");
    meshioplusplus::FaceSupportResult r = meshioplusplus::face_support(
        read_mesh_cli(p.positionals[0], fmt), read_mesh_cli(p.positionals[1], fmt), o);
    if (p.positionals.size() == 3)
        write_mesh_cli(p.positionals[2], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Key("face_share");
        json.BeginArray();
        for (const double v : r.mFaceShare)
            json.Number(v);
        json.EndArray();
        json.Key("face_class");
        json.BeginArray();
        for (const std::int64_t v : r.mFaceClass)
            json.Int(v);
        json.EndArray();
        json.Field("num_measured", r.mNumMeasured);
        json.Field("num_partial", r.mNumPartial);
        json.Field("num_inferred", r.mNumInferred);
        json.Field("share_within", r.mShareWithin);
        json.Field("tolerance", r.mTolerance);
        json.EndObject();
        return 0;
    }
    std::cout << r.mNumMeasured << " measured, " << r.mNumPartial << " partial, " << r.mNumInferred
              << " inferred face(s)\n";
    return 0;
}

// fit-cad-iterate: segment, fit and build in rounds towards a target (roadmap 7.7.2).
int cmd_fit_cad_iterate(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"step", {}, true},
                                          {"part-class", {}, true},
                                          {"target-within", {}, true},
                                          {"target-explained", {}, true},
                                          {"segment-tolerance", {}, true},
                                          {"fit-tolerance", {}, true},
                                          {"max-rounds", {}, true},
                                          {"worst-faces", {}, true},
                                          {"refine-factor", {}, true},
                                          {"backend", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("fit-cad-iterate requires SCAN and OUTFILE");
    meshioplusplus::FitCadIterateOptions o;
    if (has_opt(p, "part-class"))
        o.mPartClass = meshioplusplus::fit_cad_part_class_from_name(opt_value(p, "part-class"));
    cli_opt_double(p, "target-within", o.mTargetWithin);
    cli_opt_double(p, "target-explained", o.mTargetExplained);
    cli_opt_double(p, "segment-tolerance", o.mSegmentTolerance);
    cli_opt_double(p, "fit-tolerance", o.mFitTolerance);
    cli_opt_int64(p, "max-rounds", o.mMaxRounds);
    cli_opt_int64(p, "worst-faces", o.mWorstFaces);
    cli_opt_double(p, "refine-factor", o.mRefineFactor);
    const std::string backend = opt_value(p, "backend", "auto");
    if (backend == "native")
        o.mFitCad.mBackend = meshioplusplus::FitCadBackend::Native;
    else if (backend == "occt")
        o.mFitCad.mBackend = meshioplusplus::FitCadBackend::Occt;
    else if (backend != "auto")
        throw std::runtime_error("fit-cad-iterate: --backend is auto, occt or native");
    meshioplusplus::FitCadIterateResult r = meshioplusplus::fit_cad_iterate(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), opt_value(p, "step"), o);
    write_mesh_cli(p.positionals[1], r.mSupport.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Key("rounds");
        json.BeginArray();
        for (const auto& r_r : r.mRounds) {
            json.BeginObject();
            json.Field("share_within", r_r.mShareWithin);
            json.Field("explained", r_r.mExplained);
            json.Field("hausdorff_max", r_r.mHausdorffMax);
            json.Field("segment_tolerance", r_r.mSegmentTolerance);
            json.Field("num_patches", r_r.mNumPatches);
            json.Field("num_faces", r_r.mNumFaces);
            json.Key("resegmented");
            json.BeginArray();
            for (const std::int64_t v : r_r.mResegmented)
                json.Int(v);
            json.EndArray();
            json.EndObject();
        }
        json.EndArray();
        json.Field("best_round", r.mBestRound);
        json.Field("target_within", r.mTargetWithin);
        json.Field("target_met", r.mTargetMet);
        json.Field("stop_reason", r.mStopReason);
        json.Field("num_measured", r.mSupport.mNumMeasured);
        json.Field("num_partial", r.mSupport.mNumPartial);
        json.Field("num_inferred", r.mSupport.mNumInferred);
        json.Field("valid", r.mFit.mValid);
        json.Field("num_faces", r.mFit.mCounts.mNumFaces);
        json.EndObject();
        return 0;
    }
    std::cout << r.mRounds.size() << " round(s), best " << r.mBestRound << " (" << r.mStopReason
              << "); target " << (r.mTargetMet ? "met" : "not met") << "\n";
    return 0;
}

// measure: elements, dimensions and GD&T tolerances by a JSON spec (roadmap 7.2).
int cmd_measure(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(), {{"json", {}, false}}}));
    if (p.positionals.size() < 2 || p.positionals.size() > 3)
        throw std::runtime_error("measure requires INFILE SPEC.json and an optional OUTFILE");
    auto in = meshioplusplus::detail::make_classic_ifstream(p.positionals[1]);
    if (!in)
        throw std::runtime_error("measure: cannot open the spec '" + p.positionals[1] + "'");
    const std::string spec((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    meshioplusplus::MeasureResult r = meshioplusplus::measure(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), spec);
    if (p.positionals.size() == 3)
        write_mesh_cli(p.positionals[2], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        std::cout << r.mReportJson << "\n";
        return r.mNumFail > 0 ? 1 : 0;
    }
    char line[512];
    for (const meshioplusplus::MeasureElement& e : r.mElements) {
        meshioplusplus::detail::snprintf_c(line, sizeof(line), "element %-12s (%.9g, %.9g, %.9g)",
                                           e.mName.c_str(), e.mPoint[0], e.mPoint[1], e.mPoint[2]);
        std::cout << line << " " << e.mSource << "\n";
    }
    for (const auto* p_list : {&r.mDimensions, &r.mTolerances})
        for (const meshioplusplus::MeasureCheck& c : *p_list) {
            meshioplusplus::detail::snprintf_c(line, sizeof(line), "%-16s %-16s %.9g",
                                               c.mName.c_str(), c.mType.c_str(), c.mValue);
            std::cout << line;
            if (c.mHasTolerance)
                std::cout << (c.mPass ? "  PASS" : "  FAIL");
            std::cout << "\n";
        }
    for (const auto& [name, reason] : r.mSkipped)
        std::cout << "skipped: " << name << ": " << reason << "\n";
    for (const std::string& w : r.mWarnings)
        std::cout << "warning: " << w << "\n";
    return r.mNumFail > 0 ? 1 : 0;
}

// align-datums: the 3-2-1 datum alignment of a measured mesh (roadmap 7.3.4).
int cmd_align_datums(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"primary", {}, true},
                                          {"secondary", {}, true},
                                          {"origin", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2 || !has_opt(p, "primary") || !has_opt(p, "secondary"))
        throw std::runtime_error(
            "align-datums requires INFILE OUTFILE --primary NAME --secondary NAME");
    meshioplusplus::AlignDatumsResult r = meshioplusplus::align_datums(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), opt_value(p, "primary"),
        opt_value(p, "secondary"), opt_value(p, "origin"));
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Key("matrix");
        json.BeginArray();
        for (int row = 0; row < 4; ++row) {
            json.BeginArray();
            for (int col = 0; col < 4; ++col)
                json.Number(r.mMatrix[static_cast<std::size_t>(4 * row + col)]);
            json.EndArray();
        }
        json.EndArray();
        json.EndObject();
        return 0;
    }
    char line[256];
    for (int row = 0; row < 4; ++row) {
        meshioplusplus::detail::snprintf_c(line, sizeof(line), "%.17g %.17g %.17g %.17g\n",
                                           r.mMatrix[static_cast<std::size_t>(row) * 4],
                                           r.mMatrix[static_cast<std::size_t>(row) * 4 + 1],
                                           r.mMatrix[static_cast<std::size_t>(row) * 4 + 2],
                                           r.mMatrix[static_cast<std::size_t>(row) * 4 + 3]);
        std::cout << line;
    }
    return 0;
}

// tile: a surface as an OGC 3D Tiles tileset (roadmap 4.22).
int cmd_tile(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"max-triangles", {}, true},
                                          {"max-depth", {}, true},
                                          {"feature-angle", {}, true},
                                          {"scale", {}, true},
                                          {"up-axis", {}, true},
                                          {"array", {}, true},
                                          {"compression", {}, true},
                                          {"no-fields", {}, false},
                                          {"no-normals", {}, false},
                                          {"overwrite", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("tile requires INFILE and OUTDIR");
    meshioplusplus::TileOptions o;
    cli_opt_int64(p, "max-triangles", o.mMaxTriangles);
    cli_opt_int64(p, "max-depth", o.mMaxDepth);
    cli_opt_double(p, "feature-angle", o.mFeatureAngle);
    cli_opt_double(p, "scale", o.mScale);
    if (has_opt(p, "up-axis"))
        o.mUpAxis = meshioplusplus::tile_up_axis_from_name(opt_value(p, "up-axis"));
    if (has_opt(p, "compression"))
        o.mCompression = meshioplusplus::gltf_compression_from_name(opt_value(p, "compression"));
    o.mArrays = opt_values(p, "array");
    o.mFields = !has_flag(p, "no-fields");
    o.mNormals = !has_flag(p, "no-normals");
    o.mOverwrite = has_flag(p, "overwrite");
    const meshioplusplus::TileReport r = meshioplusplus::tile(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), p.positionals[1], o);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_tiles", r.mNumTiles);
        json.Field("num_leaves", r.mNumLeaves);
        json.Field("num_levels", r.mNumLevels);
        json.Field("num_triangles", r.mNumTriangles);
        json.Field("num_tile_triangles", r.mNumTileTriangles);
        json.Field("num_root_triangles", r.mNumRootTriangles);
        json.Field("num_oversized", r.mNumOversized);
        json.Field("num_bytes", r.mNumBytes);
        json.Field("root_error", r.mRootError);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        return 0;
    }
    char line[256];
    meshioplusplus::detail::snprintf_c(
        line, sizeof(line),
        "%lld triangle(s) in %lld tile(s) on %lld level(s), %lld bytes; the root holds %lld "
        "within %.6g\n",
        static_cast<long long>(r.mNumTriangles), static_cast<long long>(r.mNumTiles),
        static_cast<long long>(r.mNumLevels), static_cast<long long>(r.mNumBytes),
        static_cast<long long>(r.mNumRootTriangles), r.mRootError);
    std::cout << line;
    for (const std::string& w : r.mWarnings)
        std::cout << "warning: " << w << "\n";
    return 0;
}

// step-elements: fitted primitives as exact STEP geometry (roadmap 7.6.5).
int cmd_step_elements(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({io_flag_specs(),
                          {{"patches", {}, true}, {"segments", {}, true}, {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("step-elements requires INFILE and OUTFILE (.step)");
    meshioplusplus::StepElementsOptions o;
    if (has_opt(p, "patches"))
        for (const double v : parse_doubles(opt_value(p, "patches")))
            o.mPatches.push_back(static_cast<std::int64_t>(v));
    cli_opt_int64(p, "segments", o.mSegments);
    const meshioplusplus::StepElementsResult r = meshioplusplus::write_step_elements(
        p.positionals[1], read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_planes", r.mNumPlanes);
        json.Field("num_spheres", r.mNumSpheres);
        json.Field("num_cylinders", r.mNumCylinders);
        json.Field("num_cones", r.mNumCones);
        json.Field("num_tori", r.mNumTori);
        json.Field("num_skipped", r.mNumSkipped);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        return 0;
    }
    char line[256];
    meshioplusplus::detail::snprintf_c(
        line, sizeof(line),
        "%lld plane(s), %lld sphere(s), %lld cylinder(s), %lld cone(s), %lld torus/tori; %lld "
        "skipped\n",
        static_cast<long long>(r.mNumPlanes), static_cast<long long>(r.mNumSpheres),
        static_cast<long long>(r.mNumCylinders), static_cast<long long>(r.mNumCones),
        static_cast<long long>(r.mNumTori), static_cast<long long>(r.mNumSkipped));
    std::cout << line;
    for (const std::string& w : r.mWarnings)
        std::cout << "warning: " << w << "\n";
    return 0;
}

// silhouette: the outline of a part along a direction (roadmap 7.6.3).
int cmd_silhouette(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"normal", {}, true},
                                          {"clearance", {}, true},
                                          {"round-angle", {}, true},
                                          {"arc-segments", {}, true},
                                          {"extrude", {}, false},
                                          {"region", {}, true},
                                          {"merge-tolerance", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.empty() || p.positionals.size() > 2)
        throw std::runtime_error("silhouette requires INFILE and an optional OUTFILE");
    meshioplusplus::SilhouetteOptions o;
    if (has_opt(p, "normal")) {
        const auto n = parse_doubles(opt_value(p, "normal"));
        if (n.size() != 3)
            throw std::runtime_error("silhouette: --normal expects 'x,y,z'");
        o.mNormal = {n[0], n[1], n[2]};
    }
    cli_opt_double(p, "clearance", o.mClearance);
    cli_opt_double(p, "round-angle", o.mRoundAngleDeg);
    cli_opt_int64(p, "arc-segments", o.mArcSegments);
    o.mExtrude = has_flag(p, "extrude");
    cli_opt_string(p, "region", o.mRegion);
    cli_opt_double(p, "merge-tolerance", o.mMergeTolerance);
    meshioplusplus::SilhouetteResult r = meshioplusplus::silhouette(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    if (p.positionals.size() == 2)
        write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_loops", r.mNumLoops);
        json.Field("num_outer", r.mNumOuter);
        json.Field("num_holes", r.mNumHoles);
        json.Field("num_triangles", r.mNumTriangles);
        json.Field("area", r.mArea);
        json.Field("perimeter", r.mPerimeter);
        json.Field("min_height", r.mMinHeight);
        json.Field("max_height", r.mMaxHeight);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        return 0;
    }
    char line[256];
    meshioplusplus::detail::snprintf_c(
        line, sizeof(line),
        "%lld loop(s): %lld outer, %lld hole(s); area %.9g, perimeter %.9g; heights %.9g to "
        "%.9g\n",
        static_cast<long long>(r.mNumLoops), static_cast<long long>(r.mNumOuter),
        static_cast<long long>(r.mNumHoles), r.mArea, r.mPerimeter, r.mMinHeight, r.mMaxHeight);
    std::cout << line;
    for (const std::string& w : r.mWarnings)
        std::cout << "warning: " << w << "\n";
    return 0;
}

// fit-curves: lines, arcs and circles from chained sections (roadmap 7.6.2).
int cmd_fit_curves(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"tolerance", {}, true},
                                          {"snap-angle", {}, true},
                                          {"normal", {}, true},
                                          {"min-arc-points", {}, true},
                                          {"min-arc-sweep", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.empty() || p.positionals.size() > 2)
        throw std::runtime_error("fit-curves requires INFILE and an optional OUTFILE");
    meshioplusplus::FitCurvesOptions o;
    cli_opt_double(p, "tolerance", o.mTolerance);
    cli_opt_double(p, "snap-angle", o.mSnapAngleDeg);
    if (has_opt(p, "normal")) {
        const auto n = parse_doubles(opt_value(p, "normal"));
        if (n.size() != 3)
            throw std::runtime_error("fit-curves: --normal expects 'x,y,z'");
        o.mNormal = {n[0], n[1], n[2]};
    }
    cli_opt_int64(p, "min-arc-points", o.mMinArcPoints);
    cli_opt_double(p, "min-arc-sweep", o.mMinArcSweepDeg);
    meshioplusplus::FitCurvesResult r = meshioplusplus::fit_curves(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    if (p.positionals.size() == 2)
        write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Key("pieces");
        json.BeginArray();
        for (const meshioplusplus::SketchPiece& s : r.mPieces) {
            json.BeginObject();
            json.Field("type", std::string(meshioplusplus::sketch_piece_type_name(s.mType)));
            cli_numbers_json(json, "start", {s.mStart[0], s.mStart[1]});
            cli_numbers_json(json, "end", {s.mEnd[0], s.mEnd[1]});
            cli_numbers_json(json, "centre", {s.mCentre[0], s.mCentre[1]});
            json.Field("radius", s.mRadius);
            json.Field("sweep", s.mSweepDeg);
            json.Field("residual", s.mResidual);
            json.Field("num_points", s.mNumPoints);
            json.Field("chain", s.mChain);
            json.Field("frame", s.mFrame);
            json.EndObject();
        }
        json.EndArray();
        json.Key("frames");
        json.BeginArray();
        for (const auto& f : r.mFrames) {
            json.BeginArray();
            for (int row = 0; row < 4; ++row) {
                json.BeginArray();
                for (int col = 0; col < 4; ++col)
                    json.Number(f[static_cast<std::size_t>(4 * row + col)]);
                json.EndArray();
            }
            json.EndArray();
        }
        json.EndArray();
        cli_names_json(json, "warnings", r.mWarnings);
        json.Field("num_lines", r.mNumLines);
        json.Field("num_arcs", r.mNumArcs);
        json.Field("num_circles", r.mNumCircles);
        json.Field("max_residual", r.mMaxResidual);
        json.Field("tolerance", r.mTolerance);
        json.EndObject();
        return 0;
    }
    char line[256];
    meshioplusplus::detail::snprintf_c(
        line, sizeof(line),
        "%lld line(s), %lld arc(s), %lld circle(s); max residual %.6g (tolerance %.6g)\n",
        static_cast<long long>(r.mNumLines), static_cast<long long>(r.mNumArcs),
        static_cast<long long>(r.mNumCircles), r.mMaxResidual, r.mTolerance);
    std::cout << line;
    for (const meshioplusplus::SketchPiece& s : r.mPieces) {
        meshioplusplus::detail::snprintf_c(
            line, sizeof(line), "  chain %lld %s: (%.9g, %.9g) -> (%.9g, %.9g)",
            static_cast<long long>(s.mChain), meshioplusplus::sketch_piece_type_name(s.mType),
            s.mStart[0], s.mStart[1], s.mEnd[0], s.mEnd[1]);
        std::cout << line;
        if (s.mType != meshioplusplus::SketchPieceType::Line) {
            meshioplusplus::detail::snprintf_c(line, sizeof(line),
                                               " centre (%.9g, %.9g) radius %.9g sweep %.6g",
                                               s.mCentre[0], s.mCentre[1], s.mRadius, s.mSweepDeg);
            std::cout << line;
        }
        std::cout << "\n";
    }
    for (const std::string& w : r.mWarnings)
        std::cout << "warning: " << w << "\n";
    return 0;
}

// sections: chained line sections of a surface at parallel planes (roadmap 7.6.1).
int cmd_sections(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"direction", {}, true},
                                          {"offsets", {}, true},
                                          {"min-length", {}, true},
                                          {"record-parent-ids", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("sections requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "offsets"))
        throw std::runtime_error("sections: --offsets is required");
    const auto d = parse_doubles(opt_value(p, "direction", "0,0,1"));
    if (d.size() != 3)
        throw std::runtime_error("sections: --direction expects 'x,y,z'");
    meshioplusplus::SectionsOptions o;
    o.mDirection = {d[0], d[1], d[2]};
    o.mOffsets = parse_doubles(opt_value(p, "offsets"));
    cli_opt_double(p, "min-length", o.mMinLength);
    o.mRecordParentIds = has_flag(p, "record-parent-ids");
    Mesh out =
        meshioplusplus::sections(read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    write_mesh_cli(p.positionals[1], out, opt_value(p, "output-format"));
    return 0;
}

int cmd_voxelize(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"resolution", {}, true},
                                          {"cell-size", {}, true},
                                          {"bounds", {}, true},
                                          {"padding", {}, true},
                                          {"padding-relative", {}, true},
                                          {"fill", {}, true},
                                          {"sign", {}, true},
                                          {"plane", {}, true},
                                          {"attach-occupancy", {}, false},
                                          {"max-cells", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("voxelize requires exactly INFILE and OUTFILE");

    const bool has_res = p.values.count("resolution") != 0;
    const bool has_cell = p.values.count("cell-size") != 0;
    if (has_res == has_cell)
        throw std::runtime_error("voxelize: give exactly one of --resolution and --cell-size");

    meshioplusplus::VoxelOptions options;
    if (has_res) {
        // parse_doubles rather than the int64 parser, which is defined further
        // down this file; the values are small counts either way.
        auto v = parse_doubles(opt_value(p, "resolution"));
        if (v.size() == 2)
            v.push_back(0.0);  // two entries select the 2-D pixels
        if (v.size() != 3)
            throw std::runtime_error("voxelize: --resolution expects 'nx,ny,nz' (or 'nx,ny')");
        options.mResolution = std::array<std::int64_t, 3>{{static_cast<std::int64_t>(v[0]),
                                                           static_cast<std::int64_t>(v[1]),
                                                           static_cast<std::int64_t>(v[2])}};
    } else {
        options.mCellSize = meshioplusplus::detail::stod_c(opt_value(p, "cell-size"));
    }
    // Negatives need the --bounds= form (the parser rule shared with --bbox).
    cli_grid_bounds(p, "voxelize", options);
    options.mFill = meshioplusplus::voxel_fill_from_name(opt_value(p, "fill", "all"));
    options.mDistance.mSign =
        meshioplusplus::sdf_sign_from_name(opt_value(p, "sign", "pseudonormal"));
    options.mPlane = meshioplusplus::detail::planar_plane_from_name(opt_value(p, "plane", "auto"));
    options.mAttachOccupancy = has_flag(p, "attach-occupancy");
    cli_opt_int64(p, "max-cells", options.mMaxCells);
    // Only the inside fill depends on the surface being closed, so only it warns.
    options.mDistance.mWatertightCheck = options.mFill == meshioplusplus::VoxelFill::Inside
                                             ? meshioplusplus::SdfWatertightCheck::Warn
                                             : meshioplusplus::SdfWatertightCheck::Off;

    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::VoxelResult r = meshioplusplus::voxelize(mesh, options);

    if (!has_flag(p, "quiet")) {
        std::cout << "voxelized (" << opt_value(p, "fill", "all") << ")\n";
        std::cout << "  grid:           " << r.mDims[0] << " x " << r.mDims[1] << " x "
                  << r.mDims[2] << "\n";
        std::cout << "  cell size:      " << r.mSpacing[0] << ", " << r.mSpacing[1] << ", "
                  << r.mSpacing[2] << "\n";
        std::cout << "  cells kept:     " << r.mNumOccupied << "\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_generate(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, {
                                  {"output-format", {"-o"}, true},
                                  {"dims", {}, true},
                                  {"size", {}, true},
                                  {"origin", {}, true},
                                  {"center", {}, true},
                                  {"radius", {}, true},
                                  {"height", {}, true},
                                  {"n", {}, true},
                                  {"nu", {}, true},
                                  {"nv", {}, true},
                                  {"nxy", {}, true},
                                  {"nz", {}, true},
                                  {"subdivisions", {}, true},
                                  {"sides", {}, true},
                                  {"rings", {}, true},
                                  {"inner-radius", {}, true},
                                  {"outer-radius", {}, true},
                                  {"ntheta", {}, true},
                                  {"nr", {}, true},
                                  {"nt", {}, true},
                                  {"angle", {}, true},
                                  {"edge", {}, true},
                                  {"cell-type", {}, true},
                                  {"split", {}, true},
                                  {"order", {}, true},
                                  {"max-cells", {}, true},
                                  {"types", {}, true},
                                  {"pairs", {}, false},
                                  {"complete", {}, false},
                                  {"start", {}, true},
                                  {"end", {}, true},
                                  {"pitch", {}, true},
                                  {"turns", {}, true},
                                  {"seed", {}, true},
                                  {"major-radius", {}, true},
                                  {"minor-radius", {}, true},
                                  {"width", {}, true},
                                  {"num-twists", {}, true},
                                  {"ncap", {}, true},
                                  {"ratio", {}, true},
                                  {"name", {}, true},
                                  {"quiet", {"-q"}, false},
                              });
    if (p.positionals.size() != 2)
        throw std::runtime_error("generate requires exactly SHAPE and OUTFILE");
    const std::string& shape = p.positionals[0];

    // Which options each shape reads: an option a shape ignores is an error
    // rather than a silently dropped request.
    static const std::map<std::string, std::set<std::string>> allowed_map = {
        {"rectangle", {"dims", "size", "origin", "cell-type", "split", "order", "max-cells"}},
        {"box", {"dims", "size", "origin", "cell-type", "order", "max-cells"}},
        {"disk", {"radius", "n", "center", "cell-type", "order", "max-cells"}},
        {"uv-sphere", {"radius", "nu", "nv", "center", "cell-type", "order", "max-cells"}},
        {"icosa-sphere", {"radius", "subdivisions", "center", "order", "max-cells"}},
        {"cylinder",
         {"radius", "height", "nxy", "nz", "center", "cell-type", "order", "max-cells"}},
        {"reference-triangle", {"n", "size", "origin", "order", "max-cells"}},
        {"ngon", {"sides", "radius", "rings", "center", "order", "max-cells"}},
        {"annulus",
         {"inner-radius", "outer-radius", "ntheta", "nr", "angle", "center", "cell-type", "order",
          "max-cells"}},
        {"lshape", {"n", "size", "center", "cell-type", "order", "max-cells"}},
        {"plate-with-hole",
         {"radius", "size", "nt", "nr", "center", "cell-type", "order", "max-cells"}},
        {"honeycomb", {"dims", "edge", "origin", "max-cells"}},
        {"reference-cells", {"types", "pairs"}},
        {"line", {"n", "start", "end", "order", "max-cells"}},
        {"circle", {"radius", "n", "center", "order", "max-cells"}},
        {"helix", {"radius", "pitch", "turns", "n", "center", "order", "max-cells"}},
        {"sphere-points", {"n", "radius", "center", "max-cells"}},
        {"box-points", {"n", "size", "origin", "seed", "max-cells"}},
        {"tetra-sphere", {"radius", "subdivisions", "center", "order", "max-cells"}},
        {"octa-sphere", {"radius", "subdivisions", "center", "order", "max-cells"}},
        {"cube-sphere", {"radius", "n", "center", "cell-type", "order", "max-cells"}},
        {"geo-sphere", {"radius", "n", "center", "order", "max-cells"}},
        {"torus",
         {"major-radius", "minor-radius", "nu", "nv", "center", "cell-type", "order", "max-cells"}},
        {"moebius",
         {"radius", "width", "nu", "nv", "num-twists", "center", "cell-type", "order",
          "max-cells"}},
        {"tube", {"radius", "height", "ntheta", "nz", "center", "cell-type", "order", "max-cells"}},
        {"cone", {"radius", "height", "ntheta", "nz", "center", "cell-type", "order", "max-cells"}},
        {"capsule",
         {"radius", "height", "ntheta", "nz", "ncap", "center", "cell-type", "order", "max-cells"}},
        {"box-surface", {"dims", "size", "origin", "cell-type", "order", "max-cells"}},
        {"platonic", {"name", "radius", "center", "max-cells"}},
        {"ball", {"radius", "n", "center", "cell-type", "order", "max-cells"}},
        {"spherical-shell",
         {"inner-radius", "outer-radius", "n", "nr", "ratio", "center", "order", "max-cells"}},
        {"pipe",
         {"inner-radius", "outer-radius", "height", "ntheta", "nr", "nz", "ratio", "center",
          "order", "max-cells"}},
        {"fichera", {"n", "size", "center", "cell-type", "order", "max-cells"}},
        {"solid-torus",
         {"major-radius", "minor-radius", "n", "nu", "center", "order", "max-cells"}},
    };
    const auto allowed = allowed_map.find(shape);
    if (allowed == allowed_map.end())
        throw std::runtime_error(
            "generate: unknown shape '" + shape +
            "' (expected one of: rectangle, box, disk, uv-sphere, icosa-sphere, cylinder, "
            "reference-triangle, ngon, annulus, lshape, plate-with-hole, honeycomb, "
            "reference-cells, line, circle, helix, sphere-points, box-points, tetra-sphere, "
            "octa-sphere, cube-sphere, geo-sphere, torus, moebius, tube, cone, capsule, "
            "box-surface, platonic, ball, spherical-shell, pipe, fichera, solid-torus)");
    for (const auto& kv : p.values)
        if (kv.first != "output-format" && kv.first != "quiet" && !allowed->second.count(kv.first))
            throw std::runtime_error("generate " + shape + ": --" + kv.first + " does not apply");
    if (p.flags.count("pairs") && shape != "reference-cells")
        throw std::runtime_error("generate " + shape + ": --pairs does not apply");
    if (p.flags.count("complete") && !allowed->second.count("order"))
        throw std::runtime_error("generate " + shape + ": --complete does not apply");

    auto number = [&](const char* pName, double Default) {
        return p.values.count(pName) ? meshioplusplus::detail::stod_c(opt_value(p, pName))
                                     : Default;
    };
    auto count = [&](const char* pName, std::int64_t Default) {
        return p.values.count(pName) ? static_cast<std::int64_t>(std::stoll(opt_value(p, pName)))
                                     : Default;
    };
    auto vec3 = [&](const char* pName, std::array<double, 3> Default, bool PadZero) {
        if (!p.values.count(pName))
            return Default;
        auto v = parse_doubles(opt_value(p, pName));
        if (v.size() == 2 && PadZero)
            v.push_back(0.0);
        if (v.size() != 3)
            throw std::runtime_error(std::string("generate: --") + pName +
                                     " expects three comma-separated values");
        return std::array<double, 3>{{v[0], v[1], v[2]}};
    };
    auto vec2 = [&](const char* pName, std::array<double, 2> Default) {
        if (!p.values.count(pName))
            return Default;
        auto v = parse_doubles(opt_value(p, pName));
        if (v.size() != 2)
            throw std::runtime_error(std::string("generate: --") + pName +
                                     " expects two comma-separated values");
        return std::array<double, 2>{{v[0], v[1]}};
    };
    auto dims = [&](std::size_t N, std::int64_t Default) {
        std::vector<std::int64_t> out(N, Default);
        if (p.values.count("dims")) {
            const auto v = parse_doubles(opt_value(p, "dims"));
            if (v.size() != N)
                throw std::runtime_error("generate: --dims expects " + std::to_string(N) +
                                         " comma-separated counts");
            for (std::size_t k = 0; k < N; ++k)
                out[k] = static_cast<std::int64_t>(v[k]);
        }
        return out;
    };
    const int order = static_cast<int>(count("order", 1));
    const std::int64_t max_cells = count("max-cells", 20000000);
    const bool complete = has_flag(p, "complete");
    const std::array<double, 3> zero = {{0.0, 0.0, 0.0}};
    const std::array<double, 3> ones = {{1.0, 1.0, 1.0}};

    Mesh mesh;
    if (shape == "rectangle") {
        const auto d = dims(2, 1);
        mesh =
            meshioplusplus::rectangle({{d[0], d[1]}}, vec2("size", {{1.0, 1.0}}),
                                      vec3("origin", zero, true), opt_value(p, "cell-type", "quad"),
                                      opt_value(p, "split", "zigzag"), order, max_cells, complete);
    } else if (shape == "box") {
        const auto d = dims(3, 1);
        mesh = meshioplusplus::box({{d[0], d[1], d[2]}}, vec3("size", {{1.0, 1.0, 1.0}}, false),
                                   vec3("origin", zero, false),
                                   opt_value(p, "cell-type", "hexahedron"), order, max_cells,
                                   complete);
    } else if (shape == "disk") {
        mesh =
            meshioplusplus::disk(number("radius", 1.0), count("n", 8), vec3("center", zero, false),
                                 opt_value(p, "cell-type", "quad"), order, max_cells, complete);
    } else if (shape == "uv-sphere") {
        mesh = meshioplusplus::uv_sphere(
            number("radius", 1.0), count("nu", 16), count("nv", 8), vec3("center", zero, false),
            opt_value(p, "cell-type", "triangle"), order, max_cells, complete);
    } else if (shape == "icosa-sphere") {
        mesh =
            meshioplusplus::icosa_sphere(number("radius", 1.0), count("subdivisions", 2),
                                         vec3("center", zero, false), order, max_cells, complete);
    } else if (shape == "cylinder") {
        mesh = meshioplusplus::cylinder(
            number("radius", 1.0), number("height", 1.0), count("nxy", 8), count("nz", 8),
            vec3("center", zero, false), opt_value(p, "cell-type", "hexahedron"), order, max_cells,
            complete);
    } else if (shape == "reference-triangle") {
        mesh = meshioplusplus::reference_triangle(count("n", 4), vec2("size", {{1.0, 1.0}}),
                                                  vec3("origin", zero, true), order, max_cells,
                                                  complete);
    } else if (shape == "ngon") {
        mesh = meshioplusplus::ngon(count("sides", 6), number("radius", 1.0), count("rings", 1),
                                    vec3("center", zero, false), order, max_cells, complete);
    } else if (shape == "annulus") {
        mesh = meshioplusplus::annulus(
            number("inner-radius", 0.5), number("outer-radius", 1.0), count("ntheta", 16),
            count("nr", 4), number("angle", 6.283185307179586), vec3("center", zero, false),
            opt_value(p, "cell-type", "quad"), order, max_cells, complete);
    } else if (shape == "lshape") {
        mesh =
            meshioplusplus::lshape(count("n", 4), number("size", 2.0), vec3("center", zero, false),
                                   opt_value(p, "cell-type", "quad"), order, max_cells, complete);
    } else if (shape == "plate-with-hole") {
        mesh = meshioplusplus::plate_with_hole(
            number("radius", 0.25), number("size", 1.0), count("nt", 8), count("nr", 4),
            vec3("center", zero, false), opt_value(p, "cell-type", "quad"), order, max_cells,
            complete);
    } else if (shape == "line") {
        mesh =
            meshioplusplus::line(count("n", 8), vec3("start", zero, false),
                                 vec3("end", {{1.0, 0.0, 0.0}}, false), order, max_cells, complete);
    } else if (shape == "circle") {
        mesh = meshioplusplus::circle(number("radius", 1.0), count("n", 16),
                                      vec3("center", zero, false), order, max_cells, complete);
    } else if (shape == "helix") {
        mesh = meshioplusplus::helix(number("radius", 1.0), number("pitch", 1.0),
                                     number("turns", 2.0), count("n", 32),
                                     vec3("center", zero, false), order, max_cells, complete);
    } else if (shape == "sphere-points") {
        mesh = meshioplusplus::sphere_points(count("n", 100), number("radius", 1.0),
                                             vec3("center", zero, false), max_cells);
    } else if (shape == "box-points") {
        mesh = meshioplusplus::box_points(
            count("n", 100), vec3("size", ones, false), vec3("origin", zero, false),
            p.values.count("seed") ? std::stoull(opt_value(p, "seed")) : 0ULL, max_cells);
    } else if (shape == "tetra-sphere") {
        mesh =
            meshioplusplus::tetra_sphere(number("radius", 1.0), count("subdivisions", 3),
                                         vec3("center", zero, false), order, max_cells, complete);
    } else if (shape == "octa-sphere") {
        mesh = meshioplusplus::octa_sphere(number("radius", 1.0), count("subdivisions", 2),
                                           vec3("center", zero, false), order, max_cells, complete);
    } else if (shape == "cube-sphere") {
        mesh = meshioplusplus::cube_sphere(
            number("radius", 1.0), count("n", 4), vec3("center", zero, false),
            opt_value(p, "cell-type", "quad"), order, max_cells, complete);
    } else if (shape == "geo-sphere") {
        mesh = meshioplusplus::geo_sphere(number("radius", 1.0), count("n", 4),
                                          vec3("center", zero, false), order, max_cells, complete);
    } else if (shape == "torus") {
        mesh = meshioplusplus::torus(number("major-radius", 1.0), number("minor-radius", 0.25),
                                     count("nu", 32), count("nv", 16), vec3("center", zero, false),
                                     opt_value(p, "cell-type", "quad"), order, max_cells, complete);
    } else if (shape == "moebius") {
        mesh = meshioplusplus::moebius(
            number("radius", 1.0), number("width", 0.5), count("nu", 32), count("nv", 4),
            count("num-twists", 1), vec3("center", zero, false), opt_value(p, "cell-type", "quad"),
            order, max_cells, complete);
    } else if (shape == "tube" || shape == "cone") {
        const auto make = shape == "tube" ? &meshioplusplus::tube : &meshioplusplus::cone;
        mesh = make(number("radius", 1.0), number("height", 1.0), count("ntheta", 16),
                    count("nz", 4), vec3("center", zero, false), opt_value(p, "cell-type", "quad"),
                    order, max_cells, complete);
    } else if (shape == "capsule") {
        mesh = meshioplusplus::capsule(
            number("radius", 0.5), number("height", 1.0), count("ntheta", 16), count("nz", 4),
            count("ncap", 4), vec3("center", zero, false), opt_value(p, "cell-type", "quad"), order,
            max_cells, complete);
    } else if (shape == "box-surface") {
        const auto d = dims(3, 1);
        mesh = meshioplusplus::box_surface(
            {{d[0], d[1], d[2]}}, vec3("size", ones, false), vec3("origin", zero, false),
            opt_value(p, "cell-type", "quad"), order, max_cells, complete);
    } else if (shape == "platonic") {
        mesh = meshioplusplus::platonic(opt_value(p, "name", "icosahedron"), number("radius", 1.0),
                                        vec3("center", zero, false), max_cells);
    } else if (shape == "ball") {
        mesh = meshioplusplus::ball(
            number("radius", 1.0), count("n", 4), vec3("center", zero, false),
            opt_value(p, "cell-type", "hexahedron"), order, max_cells, complete);
    } else if (shape == "spherical-shell") {
        mesh = meshioplusplus::spherical_shell(
            number("inner-radius", 0.5), number("outer-radius", 1.0), count("n", 4), count("nr", 2),
            number("ratio", 1.0), vec3("center", zero, false), order, max_cells, complete);
    } else if (shape == "pipe") {
        mesh = meshioplusplus::pipe(number("inner-radius", 0.5), number("outer-radius", 1.0),
                                    number("height", 1.0), count("ntheta", 16), count("nr", 2),
                                    count("nz", 4), number("ratio", 1.0),
                                    vec3("center", zero, false), order, max_cells, complete);
    } else if (shape == "fichera") {
        mesh = meshioplusplus::fichera(
            count("n", 2), number("size", 2.0), vec3("center", zero, false),
            opt_value(p, "cell-type", "hexahedron"), order, max_cells, complete);
    } else if (shape == "solid-torus") {
        mesh = meshioplusplus::solid_torus(
            number("major-radius", 1.0), number("minor-radius", 0.25), count("n", 4),
            count("nu", 32), vec3("center", zero, false), order, max_cells, complete);
    } else if (shape == "honeycomb") {
        const auto d = dims(2, 4);
        mesh = meshioplusplus::honeycomb({{d[0], d[1]}}, number("edge", 1.0),
                                         vec3("origin", zero, true), max_cells);
    } else {
        std::vector<std::string> types;
        if (p.values.count("types")) {
            std::string current;
            for (char c : opt_value(p, "types") + ",") {
                if (c == ',') {
                    if (!current.empty())
                        types.push_back(current);
                    current.clear();
                } else {
                    current.push_back(c);
                }
            }
        }
        mesh = meshioplusplus::reference_cells(types, has_flag(p, "pairs"));
    }

    if (!has_flag(p, "quiet")) {
        std::cout << "generated " << shape << "\n";
        std::cout << "  points: " << mesh.NumPoints() << "\n";
        for (std::size_t b = 0; b < mesh.NumCellBlocks(); ++b)
            std::cout << "  " << mesh.Cells(b).Type() << ": " << mesh.Cells(b).NumCells() << "\n";
        for (std::size_t r = 0; r < mesh.NumRegions(); ++r)
            std::cout << "  region " << mesh.Region(r).mName << ": " << mesh.Region(r).NumEntries()
                      << "\n";
    }
    write_mesh_cli(p.positionals[1], mesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_octree(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs,
        cli_specs({io_flag_specs(), {{"root-cells", {}, true},    {"min-level", {}, true},
                                     {"max-level", {}, true},     {"bounds", {}, true},
                                     {"padding", {}, true},       {"padding-relative", {}, true},
                                     {"dimension", {}, true},     {"sample-distance", {}, true},
                                     {"balance", {}, true},       {"fill", {}, true},
                                     {"sign", {}, true},          {"attach-distance", {}, false},
                                     {"even-odd", {}, false},     {"max-cells", {}, true},
                                     {"transition", {}, true},    {"snap", {}, false},
                                     {"surface-level", {}, true}, {"curvature-threshold", {}, true},
                                     {"feature-angle", {}, true}, {"size-array", {}, true},
                                     {"plane", {}, true},         {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("octree requires exactly INFILE and OUTFILE");

    meshioplusplus::OctreeOptions options;
    if (p.values.count("root-cells")) {
        auto v = parse_doubles(opt_value(p, "root-cells"));
        if (v.size() == 1)
            v = {v[0], v[0], v[0]};
        else if (v.size() == 2)
            v.push_back(1.0);
        if (v.size() != 3)
            throw std::runtime_error("octree: --root-cells expects 'nx,ny,nz'");
        options.mRootCells = std::array<std::int64_t, 3>{{static_cast<std::int64_t>(v[0]),
                                                          static_cast<std::int64_t>(v[1]),
                                                          static_cast<std::int64_t>(v[2])}};
    }
    cli_opt_int64(p, "min-level", options.mMinLevel);
    cli_opt_int64(p, "max-level", options.mMaxLevel);
    // Negatives need the --bounds= form (the parser rule shared with --bbox).
    cli_grid_bounds(p, "octree", options);
    cli_opt_int64(p, "dimension", options.mDimension);
    cli_opt_double(p, "sample-distance", options.mSampleDistance);
    options.mBalance = meshioplusplus::octree_balance_from_name(opt_value(p, "balance", "face"));
    options.mFill = meshioplusplus::voxel_fill_from_name(opt_value(p, "fill", "all"));
    options.mDistance.mSign =
        meshioplusplus::sdf_sign_from_name(opt_value(p, "sign", "pseudonormal"));
    options.mAttachDistance = has_flag(p, "attach-distance");
    options.mEvenOdd = has_flag(p, "even-odd");
    cli_opt_int64(p, "max-cells", options.mMaxCells);
    options.mTransition =
        meshioplusplus::octree_transition_from_name(opt_value(p, "transition", "hanging"));
    options.mSnap = has_flag(p, "snap");
    cli_opt_int64(p, "surface-level", options.mSurfaceLevel);
    cli_opt_double(p, "curvature-threshold", options.mCurvatureThreshold);
    cli_opt_double(p, "feature-angle", options.mFeatureAngle);
    options.mSizeArray = opt_value(p, "size-array", "");
    options.mPlane = meshioplusplus::detail::planar_plane_from_name(opt_value(p, "plane", "auto"));
    options.mDistance.mWatertightCheck = options.mFill == meshioplusplus::VoxelFill::Inside
                                             ? meshioplusplus::SdfWatertightCheck::Warn
                                             : meshioplusplus::SdfWatertightCheck::Off;

    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::OctreeResult r = meshioplusplus::octree(mesh, options);

    if (!has_flag(p, "quiet")) {
        std::cout << (r.mDimension == 2 ? "quadtree" : "octree") << " ("
                  << opt_value(p, "fill", "all") << ")\n";
        std::cout << "  root size:      " << r.mRootSize << "\n";
        std::cout << "  finest level:   " << r.mFinestLevel << "\n";
        std::cout << "  leaves kept:    " << r.mNumLeaves << "\n";
        std::cout << "  hanging nodes:  " << r.mNumHanging << "\n";
        if (options.mSnap)
            std::cout << "  snapped nodes:  " << r.mNumSnapped << " (" << r.mNumRefused
                      << " refused)\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_octree_mesh(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"output", {}, true},
                                          {"min-size", {}, true},
                                          {"max-size", {}, true},
                                          {"max-level", {}, true},
                                          {"bounds", {}, true},
                                          {"padding", {}, true},
                                          {"padding-relative", {}, true},
                                          {"curvature-angle", {}, true},
                                          {"feature-angle", {}, true},
                                          {"corner-angle", {}, true},
                                          {"feature-size", {}, true},
                                          {"gap-cells", {}, true},
                                          {"gap-outside", {}, false},
                                          {"size-array", {}, true},
                                          {"surface-region", {}, true},
                                          {"grading-layers", {}, true},
                                          {"skin-grading", {}, true},
                                          {"surface-size", {}, true},
                                          {"winding-threshold", {}, true},
                                          {"winding-beta", {}, true},
                                          {"conformity", {}, true},
                                          {"alpha-long", {}, true},
                                          {"alpha-short", {}, true},
                                          {"no-preserve-features", {}, false},
                                          {"fit-iterations", {}, true},
                                          {"no-dihedral-floor-guard", {}, false},
                                          {"fill", {}, true},
                                          {"keep-outside", {}, false},
                                          {"no-distance", {}, false},
                                          {"attach-quality", {}, false},
                                          {"no-pillow", {}, false},
                                          {"hex-grading", {}, true},
                                          {"untangle-iterations", {}, true},
                                          {"max-cells", {}, true},
                                          {"max-tets", {}, true},
                                          {"no-volume-fix", {}, false},
                                          {"zero-volume-factor", {}, true},
                                          {"cap-flatness", {}, true},
                                          {"crossing-margin", {}, true},
                                          {"crossing-gap", {}, true},
                                          {"hex-retries", {}, true},
                                          {"hex-balance", {}, true},
                                          {"post-adapt", {}, false},
                                          {"adapt-hmin", {}, true},
                                          {"adapt-hmax", {}, true},
                                          {"adapt-hgrad", {}, true},
                                          {"adapt-hausd", {}, true},
                                          {"adapt-max-iterations", {}, true},
                                          {"adapt-preserve-boundary", {}, false},
                                          {"adapt-boundary-sizing", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("octree-mesh requires exactly INFILE and OUTFILE");
    namespace mio = meshioplusplus;
    auto num = [&](const char* pName, double Default) {
        return p.values.count(pName) ? mio::detail::stod_c(opt_value(p, pName)) : Default;
    };
    auto integer = [&](const char* pName, std::int64_t Default) {
        return p.values.count(pName) ? std::stoll(opt_value(p, pName)) : Default;
    };
    mio::OctreeMeshOptions o;
    o.mOutput = mio::octree_mesh_output_from_name(opt_value(p, "output", "tet"));
    o.mMinSize = num("min-size", o.mMinSize);
    o.mMaxSize = num("max-size", o.mMaxSize);
    o.mMaxLevel = integer("max-level", o.mMaxLevel);
    // Negatives need the --bounds= form (the parser rule shared with --bbox).
    cli_grid_bounds(p, "octree-mesh", o);
    o.mCurvatureAngle = num("curvature-angle", o.mCurvatureAngle);
    o.mFeatureAngle = num("feature-angle", o.mFeatureAngle);
    o.mCornerAngle = num("corner-angle", o.mCornerAngle);
    o.mFeatureSize = num("feature-size", o.mFeatureSize);
    o.mGapCells = num("gap-cells", o.mGapCells);
    o.mGapOutside = has_flag(p, "gap-outside");
    o.mSizeArray = opt_value(p, "size-array", "");
    o.mSurfaceRegion = opt_value(p, "surface-region", "");
    o.mGradingLayers = integer("grading-layers", o.mGradingLayers);
    o.mSkinGrading =
        mio::octree_mesh_skin_grading_from_name(opt_value(p, "skin-grading", "graded"));
    o.mSurfaceSize = num("surface-size", o.mSurfaceSize);
    o.mWindingThreshold = num("winding-threshold", o.mWindingThreshold);
    o.mWindingBeta = num("winding-beta", o.mWindingBeta);
    o.mConformity = mio::octree_mesh_conformity_from_name(opt_value(p, "conformity", "stuffing"));
    o.mAlphaLong = num("alpha-long", o.mAlphaLong);
    o.mAlphaShort = num("alpha-short", o.mAlphaShort);
    o.mPreserveFeatures = !has_flag(p, "no-preserve-features");
    o.mFitIterations = integer("fit-iterations", o.mFitIterations);
    o.mDihedralFloorGuard = !has_flag(p, "no-dihedral-floor-guard");
    o.mFill = mio::octree_mesh_fill_from_name(opt_value(p, "fill", "inside"));
    o.mKeepOutside = has_flag(p, "keep-outside");
    o.mAttachDistance = !has_flag(p, "no-distance");
    o.mAttachQuality = has_flag(p, "attach-quality");
    o.mPillow = !has_flag(p, "no-pillow");
    o.mHexGrading = mio::octree_mesh_hex_grading_from_name(opt_value(p, "hex-grading", "uniform"));
    o.mUntangleIterations = integer("untangle-iterations", o.mUntangleIterations);
    o.mMaxCells = integer("max-cells", o.mMaxCells);
    o.mMaxTets = integer("max-tets", o.mMaxTets);
    o.mVolumeFix = !has_flag(p, "no-volume-fix");
    o.mZeroVolumeFactor = num("zero-volume-factor", o.mZeroVolumeFactor);
    o.mCapFlatness = num("cap-flatness", o.mCapFlatness);
    o.mCrossingMargin = num("crossing-margin", o.mCrossingMargin);
    o.mCrossingGap = num("crossing-gap", o.mCrossingGap);
    o.mHexRetries = integer("hex-retries", o.mHexRetries);
    o.mHexBalance = mio::octree_mesh_hex_balance_from_name(opt_value(p, "hex-balance", "strong"));
    o.mPostAdapt = has_flag(p, "post-adapt");
    o.mAdapt.mHmin = num("adapt-hmin", o.mAdapt.mHmin);
    o.mAdapt.mHmax = num("adapt-hmax", o.mAdapt.mHmax);
    o.mAdapt.mHgrad = num("adapt-hgrad", o.mAdapt.mHgrad);
    o.mAdapt.mHausd = num("adapt-hausd", o.mAdapt.mHausd);
    o.mAdapt.mMaxIterations =
        static_cast<int>(integer("adapt-max-iterations", o.mAdapt.mMaxIterations));
    o.mAdapt.mPreserveBoundary = has_flag(p, "adapt-preserve-boundary");
    o.mAdapt.mBoundarySizing =
        mio::adapt_volume_boundary_sizing_from_name(opt_value(p, "adapt-boundary-sizing", "input"));

    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    mio::OctreeMeshResult r = mio::octree_mesh(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));

    if (has_flag(p, "json")) {
        // Timings differ from run to run; the JSON holds what is reproducible.
        mio::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", mio::octree_mesh_output_name(r.mOutput));
        json.Key("origin");
        json.BeginArray();
        for (double v : r.mOrigin)
            json.Number(v);
        json.EndArray();
        json.Key("root_cells");
        json.BeginArray();
        for (std::int64_t v : r.mRootCells)
            json.Int(v);
        json.EndArray();
        json.Field("max_level", r.mMaxLevel);
        json.Field("finest_level", r.mFinestLevel);
        json.Field("surface_level", r.mSurfaceLevel);
        json.Field("num_leaves", r.mNumLeaves);
        json.Field("num_points", r.mNumPoints);
        json.Field("num_cells", r.mNumCells);
        json.Field("num_hexahedra", r.mNumHexahedra);
        json.Field("num_tetrahedra", r.mNumTetrahedra);
        json.Field("num_inside", r.mNumInside);
        json.Field("num_boundary_cells", r.mNumBoundaryCells);
        json.Field("num_surrogate_faces", r.mNumSurrogateFaces);
        json.Field("num_hanging", r.mNumHanging);
        json.Field("num_cut_points", r.mNumCutPoints);
        json.Field("num_warped", r.mNumWarped);
        json.Field("num_warp_refused", r.mNumWarpRefused);
        json.Field("num_inverted", r.mNumInverted);
        json.Field("num_boundary_edges_open", r.mNumBoundaryEdgesOpen);
        json.Field("num_non_manifold_boundary_edges", r.mNumNonManifoldBoundaryEdges);
        json.Field("num_corners", r.mNumCorners);
        json.Field("num_corners_snapped", r.mNumCornersSnapped);
        json.Field("num_feature_chains", r.mNumFeatureChains);
        json.Field("num_feature_chains_missed", r.mNumFeatureChainsMissed);
        json.Field("num_feature_moves", r.mNumFeatureMoves);
        json.Field("num_optimized_moves", r.mNumOptimizedMoves);
        json.Field("num_flips", r.mNumFlips);
        json.Field("num_winding_rechecks", r.mNumWindingRechecks);
        json.Field("num_winding_skipped", r.mNumWindingSkipped);
        json.Field("num_gaps_filled", r.mNumGapsFilled);
        json.Field("num_gaps_skipped", r.mNumGapsSkipped);
        json.Field("num_collapsed", r.mNumCollapsed);
        json.Field("num_reordered", r.mNumReordered);
        json.Field("num_overlaps", r.mNumOverlaps);
        json.Field("num_caps_removed", r.mNumCapsRemoved);
        json.Field("num_split", r.mNumSplit);
        json.Field("num_slivers", r.mNumSlivers);
        json.Field("num_untangled", r.mNumUntangled);
        json.Field("num_hex_retries", r.mNumHexRetries);
        json.Field("root_size", r.mRootSize);
        json.Field("min_size", r.mMinSize);
        json.Field("max_size", r.mMaxSize);
        json.Field("min_dihedral", r.mMinDihedral);
        json.Field("max_dihedral", r.mMaxDihedral);
        json.Field("min_scaled_jacobian", r.mMinScaledJacobian);
        json.Field("hausdorff_to_skin", r.mHausdorffToSkin);
        json.Key("leaves_per_level");
        json.BeginArray();
        for (std::int64_t v : r.mLeavesPerLevel)
            json.Int(v);
        json.EndArray();
        json.Field("guarantee_applies", r.mGuaranteeApplies);
        json.Key("quality");
        json.BeginObject();
        json.Field("num_cells", r.mQuality.mNumCells);
        json.Field("num_inverted", r.mQuality.mNumInverted);
        json.Field("num_degenerate", r.mQuality.mNumDegenerate);
        json.Key("metrics");
        json.BeginObject();
        for (const auto& [name, s] : r.mQuality.mMetrics) {
            json.Key(name);
            json.BeginObject();
            json.Field("min", s.mMin);
            json.Field("max", s.mMax);
            json.Field("mean", s.mMean);
            json.Field("count", s.mCount);
            json.Key("histogram");
            json.BeginArray();
            for (std::int64_t h : s.mHistogram)
                json.Int(h);
            json.EndArray();
            json.EndObject();
        }
        json.EndObject();
        json.EndObject();
        cli_names_json(json, "warnings", r.mWarnings);
        if (r.mAdapted) {
            json.Key("adapt");
            json.BeginObject();
            cli_adapt_volume_json(json, r.mAdapt);
            json.EndObject();
        }
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        std::cout << "octree mesh (" << mio::octree_mesh_output_name(r.mOutput) << ")\n";
        std::cout << "  root size:      " << r.mRootSize << "\n";
        std::cout << "  levels:         " << r.mFinestLevel << " of " << r.mMaxLevel << "\n";
        std::cout << "  leaves:         " << r.mNumLeaves << "\n";
        std::cout << "  cells:          " << r.mNumCells << "\n";
        if (r.mOutput == mio::OctreeMeshOutput::Castellated) {
            std::cout << "  inside:         " << r.mNumInside << "\n";
            std::cout << "  surrogate faces:" << r.mNumSurrogateFaces << "\n";
            std::cout << "  hanging nodes:  " << r.mNumHanging << "\n";
        } else {
            std::cout << "  dihedral:       " << r.mMinDihedral << " .. " << r.mMaxDihedral
                      << " deg\n";
        }
        std::cout << "  min scaled Jacobian: " << r.mMinScaledJacobian << "\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    return 0;
}

int cmd_sdf(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"structure", {}, true},
                                          {"resolution", {}, true},
                                          {"cell-size", {}, true},
                                          {"bounds", {}, true},
                                          {"padding", {}, true},
                                          {"padding-relative", {}, true},
                                          {"root-resolution", {}, true},
                                          {"max-depth", {}, true},
                                          {"band-cells", {}, true},
                                          {"sign", {}, true},
                                          {"location", {}, true},
                                          {"band", {}, true},
                                          {"watertight-check", {}, true},
                                          {"max-cells", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("sdf requires exactly INFILE and OUTFILE");

    meshioplusplus::SdfOptions options;
    const std::string structure = opt_value(p, "structure", "voxel");
    options.mStructure = meshioplusplus::sdf_structure_from_name(structure);
    // resolution/cell_size size a voxel grid; the octree's finest cell is
    // root/2^depth and is therefore already determined. The core refuses the
    // combination by name, so this verb just forwards whatever was given.
    if (p.values.count("resolution")) {
        auto v = parse_doubles(opt_value(p, "resolution"));
        if (v.size() != 3)
            throw std::runtime_error("sdf: --resolution expects 'nx,ny,nz'");
        options.mResolution = std::array<std::int64_t, 3>{{static_cast<std::int64_t>(v[0]),
                                                           static_cast<std::int64_t>(v[1]),
                                                           static_cast<std::int64_t>(v[2])}};
    }
    cli_opt_double(p, "cell-size", options.mCellSize);
    // Negatives need the --bounds= form (the parser rule shared with --bbox).
    cli_grid_bounds(p, "sdf", options);
    cli_opt_int64(p, "root-resolution", options.mRootResolution);
    cli_opt_int64(p, "max-depth", options.mMaxDepth);
    cli_opt_double(p, "band-cells", options.mBandCells);
    cli_opt_int64(p, "max-cells", options.mMaxCells);
    options.mDistance.mSign =
        meshioplusplus::sdf_sign_from_name(opt_value(p, "sign", "pseudonormal"));
    options.mDistance.mLocation =
        meshioplusplus::sdf_location_from_name(opt_value(p, "location", "corner"));
    cli_opt_double(p, "band", options.mDistance.mBand);
    options.mDistance.mWatertightCheck =
        meshioplusplus::sdf_watertight_check_from_name(opt_value(p, "watertight-check", "warn"));

    Mesh surface = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::SdfResult r = meshioplusplus::compute_sdf(surface, options);

    if (!has_flag(p, "quiet")) {
        std::size_t cells = 0;
        for (const auto cb : r.mMesh.CellRange())
            cells += cb.NumCells();
        std::cout << "signed distance field (" << structure << ")\n";
        std::cout << "  root grid:      " << r.mDims[0] << " x " << r.mDims[1] << " x "
                  << r.mDims[2] << "\n";
        std::cout << "  finest cell:    " << r.mSpacing[0] << ", " << r.mSpacing[1] << ", "
                  << r.mSpacing[2] << "\n";
        if (r.mMaxDepth != 0)
            std::cout << "  octree depth:   " << r.mMaxDepth << "\n";
        std::cout << "  cells:          " << cells << "\n";
        if (options.mDistance.mBand > 0.0)
            std::cout << "  banded:         " << r.mNumBanded << "\n";
        if (!r.mQuality.mWatertight)
            std::cout << "  surface:        NOT watertight (" << r.mQuality.mBoundaryEdges
                      << " boundary, " << r.mQuality.mNonManifoldEdges << " non-manifold, "
                      << r.mQuality.mInconsistentPairs << " inconsistent, "
                      << r.mQuality.mDegenerateTriangles << " degenerate)\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_isosurface(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"array", {}, true},
                                          {"values", {}, true},
                                          {"component", {}, true},
                                          {"record-parent-ids", {}, false},
                                          {"method", {}, true},
                                          {"gradient", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("isosurface requires exactly INFILE and OUTFILE");
    const std::string array = opt_value(p, "array");
    if (array.empty())
        throw std::runtime_error("isosurface: --array NAME is required");
    const std::string values = opt_value(p, "values");
    if (values.empty())
        throw std::runtime_error("isosurface: --values 'v1,v2,...' is required");

    // Negatives need the --values= form (the parser rule shared with --bbox /
    // --origin / --mu).
    auto vals = parse_doubles(values);
    if (vals.empty())
        throw std::runtime_error("isosurface: --values expects at least one isovalue");

    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::IsosurfaceOptions options;
    options.mArrayName = array;
    options.mIsovalues = std::move(vals);
    const std::string comp = opt_value(p, "component");
    if (!comp.empty()) {
        const int c = std::stoi(comp);
        if (c >= 0)
            options.mComponent = c;
    }
    options.mRecordParentIds = has_flag(p, "record-parent-ids");
    const meshioplusplus::IsosurfaceMethod method =
        meshioplusplus::isosurface_method_from_name(opt_value(p, "method", "tetra"));
    meshioplusplus::IsosurfaceReport report;
    Mesh out = meshioplusplus::isosurface(mesh, options, method, opt_value(p, "gradient"), report);

    write_mesh_cli(p.positionals[1], out, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("cells_out", total_cells(out));
        json.Field("num_vertices_pulled", report.mNumVerticesPulled);
        json.Field("num_crossing_faces", report.mNumCrossingFaces);
        json.EndObject();
    }
    return 0;
}

std::string replace_key(const std::string& rPattern, const std::string& rKey) {
    const std::string token = "{key}";
    std::string out = rPattern;
    std::size_t pos = out.find(token);
    while (pos != std::string::npos) {
        out.replace(pos, token.size(), rKey);
        pos = out.find(token, pos + rKey.size());
    }
    return out;
}

int cmd_split(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({io_flag_specs(),
                          {{"by", {}, true}, {"tag", {}, true}, {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("split requires exactly INFILE and OUTPATTERN (with {key})");
    if (p.positionals[1].find("{key}") == std::string::npos)
        throw std::runtime_error("split: output pattern must contain '{key}' (e.g. out_{key}.vtu)");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    std::string by = opt_value(p, "by", "type");
    auto crit = meshioplusplus::split_by_from_name(by);
    auto result = meshioplusplus::split(mesh, crit, opt_value(p, "tag"));

    std::string out_fmt = opt_value(p, "output-format");
    if (!has_flag(p, "quiet"))
        std::cout << "split into " << result.mPieces.size() << " piece(s) by " << by << "\n";
    for (auto& piece : result.mPieces) {
        std::string path = replace_key(p.positionals[1], piece.mKey);
        std::int64_t ncells = 0;
        for (const auto cb : piece.mMesh.CellRange())
            ncells += static_cast<std::int64_t>(cb.NumCells());
        if (!has_flag(p, "quiet"))
            std::cout << "  " << piece.mKey << ": " << piece.mMesh.NumPoints() << " points, "
                      << ncells << " cells -> " << path << "\n";
        write_mesh_cli(path, piece.mMesh, out_fmt);
    }
    return 0;
}

int cmd_convert_cells(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"mode", {}, true},
                                          {"record-parent-ids", {}, false},
                                          {"order", {}, true},
                                          {"full", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("convert-cells requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::ConvertCellsOptions options;
    options.mMode = meshioplusplus::convert_cells_mode_from_name(opt_value(p, "mode", "linearize"));
    options.mRecordParentIds = has_flag(p, "record-parent-ids");
    if (options.mMode == meshioplusplus::ConvertCellsMode::Reduce)
        options.mOrder = 1;
    cli_opt_int(p, "order", options.mOrder);
    options.mFull = has_flag(p, "full");

    auto result = meshioplusplus::convert_cells(mesh, options);
    write_mesh_cli(p.positionals[1], result.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_tessellate(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"levels", {}, true},
                                          {"no-curved", {}, false},
                                          {"no-fields", {}, false},
                                          {"record-stencil", {}, false}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("tessellate requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::TessellateOptions options;
    cli_opt_int64(p, "levels", options.mLevels);
    options.mCurved = !has_flag(p, "no-curved");
    options.mFields = !has_flag(p, "no-fields");
    options.mRecordStencil = has_flag(p, "record-stencil");

    meshioplusplus::TessellateResult r = meshioplusplus::tessellate(mesh, options);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        // The same keys as the Python CLI's report (`Tessellation.schema`
        // without its `version`).
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("levels", options.mLevels);
        json.Field("curved", options.mCurved);
        json.Field("num_source_points", r.mNumSourcePoints);
        json.Field("num_source_cells", r.mNumSourceCells);
        json.Field("num_curved_source_cells", r.mNumCurvedSourceCells);
        json.Field("num_pass_through_source_cells", r.mNumPassThroughSourceCells);
        json.Field("num_points", r.mNumPoints);
        json.Field("num_cells", r.mNumCells);
        json.Field("stencil_width", meshioplusplus::kTessellateStencilWidth);
        json.Key("watertight");
        json.BeginObject();
        json.Field("num_boundary_facets", r.mNumBoundaryFacets);
        json.Field("num_interior_facets", r.mNumInteriorFacets);
        json.Field("num_facets_with_bad_count", r.mNumFacetsWithBadCount);
        json.EndObject();
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        std::cout << "tessellated " << r.mNumSourcePoints << " points to " << r.mNumPoints << "\n";
        std::cout << "  curved source cells:  " << r.mNumCurvedSourceCells << "\n";
        std::cout << "  pass-through cells:   " << r.mNumPassThroughSourceCells << "\n";
        std::cout << "  output cells:         " << r.mNumCells << "\n";
        std::cout << "  watertight: ";
        if (r.mNumFacetsWithBadCount == 0)
            std::cout << "yes\n";
        else
            std::cout << "NO (" << r.mNumFacetsWithBadCount << " bad facet(s))\n";
    }
    return 0;
}

int cmd_subdivide(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(), {{"record-parent-ids", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("subdivide requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::SubdivideOptions options;
    options.mRecordParentIds = has_flag(p, "record-parent-ids");

    auto result = meshioplusplus::subdivide(mesh, options);
    write_mesh_cli(p.positionals[1], result.mMesh, opt_value(p, "output-format"));
    return 0;
}

std::int64_t total_cells(const Mesh& rMesh) {
    std::int64_t n = 0;
    for (const auto cb : rMesh.CellRange())
        n += static_cast<std::int64_t>(cb.NumCells());
    return n;
}

int cmd_agglomerate(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"target-group-size", {}, true},
                                          {"merge-coplanar-faces", {}, false},
                                          {"coplanar-angle", {}, true},
                                          {"min-sphericity", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("agglomerate requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::AgglomerateOptions options;
    options.mTargetGroupSize =
        static_cast<std::size_t>(std::stoull(opt_value(p, "target-group-size", "8")));
    options.mMergeCoplanarFaces = has_flag(p, "merge-coplanar-faces");
    cli_opt_double(p, "coplanar-angle", options.mCoplanarAngleDeg);
    cli_opt_double(p, "min-sphericity", options.mMinSphericity);

    auto result = meshioplusplus::agglomerate(mesh, options);
    write_mesh_cli(p.positionals[1], result.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("cells_in", total_cells(mesh));
        json.Field("cells_out", total_cells(result.mMesh));
        json.Field("num_faces_merged", result.mNumFacesMerged);
        json.Field("num_rejected", result.mNumRejected);
        json.EndObject();
    }
    return 0;
}

int cmd_tet_to_poly(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"feature-angle", {}, true},
                                          {"point-data-to-cell-data", {}, false},
                                          {"record-vertex-ids", {}, false},
                                          {"dual", {}, true},
                                          {"collapse-edges", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("tet-to-poly requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::TetToPolyOptions options;
    cli_opt_double(p, "feature-angle", options.mFeatureAngleDeg);
    options.mPointDataToCellData = has_flag(p, "point-data-to-cell-data");
    options.mRecordVertexIds = has_flag(p, "record-vertex-ids");
    if (const std::string dual = opt_value(p, "dual"); !dual.empty())
        options.mDual = meshioplusplus::tet_to_poly_dual_from_name(dual);
    cli_opt_double(p, "collapse-edges", options.mCollapseEdges);

    auto result = meshioplusplus::tet_to_poly(mesh, options);
    write_mesh_cli(p.positionals[1], result.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("cells_in", total_cells(mesh));
        json.Field("cells_out", total_cells(result.mMesh));
        json.Field("num_new_points", result.mNumNewPoints);
        json.Field("num_boundary_faces", result.mNumBoundaryFaces);
        json.Field("num_split_vertices", result.mNumSplitVertices);
        json.Field("num_parts", result.mNumParts);
        json.Field("num_non_convex", result.mNumNonConvex);
        json.Field("num_collapsed_edges", result.mNumCollapsedEdges);
        json.Field("max_tilt_deg", result.mMaxTiltDeg);
        json.EndObject();
    }
    return 0;
}

int cmd_poly_to_tet(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"record-parent-ids", {}, false}, {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("poly-to-tet requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::PolyToTetOptions options;
    options.mRecordParentIds = has_flag(p, "record-parent-ids");

    auto result = meshioplusplus::poly_to_tet(mesh, options);
    write_mesh_cli(p.positionals[1], result.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("cells_in", total_cells(mesh));
        json.Field("cells_out", total_cells(result.mMesh));
        json.Field("num_exact_tets", result.mNumExactTets);
        json.Field("num_fanned_cells", result.mNumFannedCells);
        json.EndObject();
    }
    return 0;
}

int cmd_resample(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, {
                                  {"input", {}, true},
                                  {"input-format", {"-i"}, true},
                                  {"time-from", {}, true},
                                  {"times", {}, true},
                                  {"times-from", {}, true},
                                  {"method", {}, true},
                                  {"clamp", {}, false},
                                  {"blend-points", {}, false},
                                  {"json", {}, false},
                              });
    if (p.positionals.size() != 2)
        throw std::runtime_error("resample requires exactly INFILE and OUTFILE");
    if (has_opt(p, "times") == has_opt(p, "times-from"))
        throw std::runtime_error("resample needs exactly one of --times and --times-from");
    meshioplusplus::SequencePipeline pipeline;
    meshioplusplus::SequenceInput& in = pipeline.mInput;
    const std::string& infile = p.positionals[0];
    const std::vector<std::string>& extra_inputs = opt_values(p, "input");
    if (!extra_inputs.empty()) {
        in.mPaths.push_back(infile);
        for (const std::string& extra : extra_inputs)
            in.mPaths.push_back(extra);
    } else if (infile.find('*') != std::string::npos || infile.find('?') != std::string::npos) {
        in.mPattern = infile;
    } else {
        in.mPaths.push_back(infile);
    }
    in.mFormat = opt_value(p, "input-format");
    in.mTimeFrom = meshioplusplus::sequence_time_from_name(opt_value(p, "time-from"));
    pipeline.mOutput.mPath = p.positionals[1];

    // The targets: START:STOP:STEP or a comma list, or another sequence's times.
    meshioplusplus::SequenceResample rs;
    if (has_opt(p, "times")) {
        const std::string spec = opt_value(p, "times");
        if (std::count(spec.begin(), spec.end(), ':') == 2) {
            const std::size_t a = spec.find(':');
            const std::size_t b = spec.find(':', a + 1);
            rs.mTimes = meshioplusplus::resample_times_range(
                meshioplusplus::detail::stod_c(spec.substr(0, a)),
                meshioplusplus::detail::stod_c(spec.substr(a + 1, b - a - 1)),
                meshioplusplus::detail::stod_c(spec.substr(b + 1)));
        } else {
            for (const std::string& t : data_split_names(spec))
                rs.mTimes.push_back(meshioplusplus::detail::stod_c(t));
        }
    } else {
        meshioplusplus::SequenceInput other;
        other.mPattern = opt_value(p, "times-from");
        other.mTimeFrom = in.mTimeFrom;  // as the pipeline's TimesFrom resolves it
        rs.mTimes = meshioplusplus::sequence_times(other);
    }
    const std::string method = opt_value(p, "method", "linear");
    rs.mMethod = meshioplusplus::resample_method_from_name(method);
    if (has_flag(p, "clamp"))
        rs.mExtrapolate = meshioplusplus::ResampleExtrapolate::Clamp;
    rs.mBlendPoints = has_flag(p, "blend-points");
    const std::vector<double> targets = rs.mTimes;
    pipeline.mResample = rs;
    meshioplusplus::run_sequence_pipeline(pipeline);

    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("method", method);
        json.Field("num_steps", targets.size());
        json.Key("times");
        json.BeginArray();
        for (double t : targets)
            json.Number(t);
        json.EndArray();
        json.EndObject();
    } else {
        std::cout << "resample (" << method << "): " << targets.size() << " step(s) -> "
                  << pipeline.mOutput.mPath << "\n";
    }
    return 0;
}

// The comma-separated Int64 list `--cells` takes; parse_doubles' twin.
std::vector<std::int64_t> refine_parse_int64s(const std::string& rText) {
    std::vector<std::int64_t> out;
    std::size_t start = 0;
    while (start <= rText.size()) {
        const std::size_t comma = rText.find(',', start);
        const std::string tok =
            rText.substr(start, comma == std::string::npos ? std::string::npos : comma - start);
        if (!tok.empty())
            out.push_back(static_cast<std::int64_t>(std::stoll(tok)));
        if (comma == std::string::npos)
            break;
        start = comma + 1;
    }
    return out;
}

std::string refine_trim(const std::string& rText) {
    const std::size_t first = rText.find_first_not_of(" \t");
    if (first == std::string::npos)
        return "";
    return rText.substr(first, rText.find_last_not_of(" \t") - first + 1);
}

int cmd_refine(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"levels", {}, true},
                                          {"record-parent-ids", {}, false},
                                          {"cells", {}, true},
                                          {"region", {}, true},
                                          {"where", {}, true},
                                          {"closure", {}, true},
                                          {"record-levels", {}, false},
                                          {"record-hierarchy", {}, false},
                                          {"undo-green-first", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("refine requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::RefineOptions options;
    options.mLevels = std::stoi(opt_value(p, "levels", "1"));
    options.mRecordParentIds = has_flag(p, "record-parent-ids");
    options.mRecordLevels = has_flag(p, "record-levels");
    options.mRecordHierarchy = has_flag(p, "record-hierarchy");
    options.mUndoGreenFirst = has_flag(p, "undo-green-first");
    options.mClosure = meshioplusplus::refine_closure_from_name(opt_value(p, "closure"));
    if (has_opt(p, "cells"))
        options.mCells = refine_parse_int64s(opt_value(p, "cells"));
    options.mRegion = opt_value(p, "region");
    if (has_opt(p, "where")) {
        // The operator is the maximal run of <>=! characters, located from the
        // first of them: array names routinely contain ':' and '.' but never a
        // comparison character. Deliberately not a second data_calc grammar.
        const std::string where = opt_value(p, "where");
        const std::size_t start = where.find_first_of("<>=!");
        std::size_t end = start;
        while (end != std::string::npos && end < where.size() &&
               std::string("<>=!").find(where[end]) != std::string::npos)
            ++end;
        if (start == std::string::npos || start == 0 || end >= where.size())
            throw std::runtime_error("refine: cannot parse --where '" + where +
                                     "' (expected 'NAME OP VALUE', e.g. "
                                     "'quality:scaled_jacobian < 0.3')");
        options.mPredicateArray = refine_trim(where.substr(0, start));
        options.mPredicateOp =
            meshioplusplus::refine_compare_from_name(where.substr(start, end - start));
        options.mPredicateValue = meshioplusplus::detail::stod_c(refine_trim(where.substr(end)));
    }

    auto result = meshioplusplus::refine(mesh, options);
    write_mesh_cli(p.positionals[1], result.mMesh, opt_value(p, "output-format"));
    return 0;
}

}  // namespace meshioplusplus::cli_verbs
