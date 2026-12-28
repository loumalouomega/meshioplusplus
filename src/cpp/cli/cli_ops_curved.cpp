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
#include "meshioplusplus/operations/clean_quads.hpp"
#include "meshioplusplus/operations/pillow_hex.hpp"
#include "meshioplusplus/operations/sweep_hex.hpp"
#include "meshioplusplus/operations/sweep_path.hpp"
#include "meshioplusplus/operations/untangle_curved.hpp"

namespace meshioplusplus::cli_verbs {

namespace {

/// "x,y,z;x,y,z;..." as points.
std::vector<std::array<double, 3>> cli_rail_points(const std::string& rText) {
    std::vector<std::array<double, 3>> out;
    std::size_t at = 0;
    while (at <= rText.size()) {
        const std::size_t end = std::min(rText.find(';', at), rText.size());
        const std::vector<double> p = parse_doubles(rText.substr(at, end - at));
        if (p.size() != 3)
            throw std::invalid_argument("sweep-path: --points expects 'x,y,z;x,y,z;...'");
        out.push_back({p[0], p[1], p[2]});
        at = end + 1;
    }
    return out;
}

/// Writes the mesh, then the report: as JSON, or @p rSummary and the warnings.
template <class F>
void cli_curved_finish(const cli_parsed& rP, const Mesh& rMesh, const std::string& rSummary,
                       const std::vector<std::string>& rWarnings, F&& rFields) {
    write_mesh_cli(rP.positionals.back(), rMesh, opt_value(rP, "output-format"));
    if (has_flag(rP, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        rFields(json);
        json.Key("warnings");
        json.BeginArray();
        for (const std::string& w : rWarnings)
            json.String(w);
        json.EndArray();
        json.EndObject();
    } else if (!has_flag(rP, "quiet")) {
        std::cout << rSummary << "\n";
        cli_print_warnings(std::cerr, "warning: ", rWarnings);
    }
}

template <class... TArgs>
std::string cli_curved_text(const char* pFormat, TArgs... Args) {
    char buf[256];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), pFormat, Args...);
    return buf;
}

}  // namespace

// Prove that curved cells are valid everywhere. See operations/untangle_curved.hpp.
int cmd_check_curved_jacobian(const std::vector<std::string>& rArgs) {
    const auto p = cli_parse(
        rArgs,
        cli_specs({io_flag_specs(),
                   {{"no-attach", {}, false}, {"tighten", {}, false}, {"max-parts", {}, true}},
                   report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("check-curved-jacobian requires exactly INFILE and OUTFILE");
    meshioplusplus::CheckCurvedJacobianOptions o;
    o.mAttach = !has_flag(p, "no-attach");
    o.mTighten = has_flag(p, "tighten");
    cli_opt_int64(p, "max-parts", o.mMaxParts);
    const Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const auto r = meshioplusplus::check_curved_jacobian(mesh, o);
    cli_curved_finish(
        p, r.mMesh,
        cli_curved_text("%lld of %lld cells valid everywhere, %lld folded, %lld undecided; least "
                        "scaled Jacobian %.4g",
                        static_cast<long long>(r.mNumValid), static_cast<long long>(r.mNumChecked),
                        static_cast<long long>(r.mNumInvalid),
                        static_cast<long long>(r.mNumUndecided), r.mMinScaled),
        r.mWarnings, [&](meshioplusplus::cli::JsonOut& rJson) {
            rJson.Field("num_checked", r.mNumChecked);
            rJson.Field("num_valid", r.mNumValid);
            rJson.Field("num_invalid", r.mNumInvalid);
            rJson.Field("num_undecided", r.mNumUndecided);
            rJson.Field("num_skipped", r.mNumSkipped);
            rJson.Field("worst_cell", r.mWorstCell);
            rJson.Field("min_bound", r.mMinBound);
            rJson.Field("min_sampled", r.mMinSampled);
            rJson.Field("min_scaled", r.mMinScaled);
        });
    return 0;
}

// Untangle curved cells until they are proved valid. See operations/untangle_curved.hpp.
int cmd_untangle_curved(const std::vector<std::string>& rArgs) {
    const auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                               {{"no-fix-boundary", {}, false},
                                                {"frozen", {}, true},
                                                {"no-move-corners", {}, false},
                                                {"target", {}, true},
                                                {"max-iterations", {}, true},
                                                {"rings", {}, true}},
                                               report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("untangle-curved requires exactly INFILE and OUTFILE");
    meshioplusplus::UntangleCurvedOptions o;
    o.mFixBoundary = !has_flag(p, "no-fix-boundary");
    const Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    if (has_opt(p, "frozen")) {
        const std::string name = opt_value(p, "frozen");
        if (!mesh.HasPointData(name) || mesh.PointData(name).Size() != mesh.NumPoints())
            throw std::invalid_argument(
                "untangle-curved: --frozen names one-component point data; '" + name + "' is not");
        const NDArray& r_mask = mesh.PointData(name);
        for (std::size_t i = 0; i < mesh.NumPoints(); ++i)
            o.mFrozen.push_back(meshioplusplus::detail::read_double(r_mask, i) != 0.0 ? 1 : 0);
    }
    o.mMoveCorners = !has_flag(p, "no-move-corners");
    cli_opt_double(p, "target", o.mTarget);
    cli_opt_int64(p, "max-iterations", o.mMaxIterations);
    cli_opt_int64(p, "rings", o.mRings);
    const auto r = meshioplusplus::untangle_curved(mesh, o);
    cli_curved_finish(
        p, r.mMesh,
        cli_curved_text(
            "%lld cells not proved valid before, %lld after; %lld points moved in %lld sweeps",
            static_cast<long long>(r.mNumInvalidBefore), static_cast<long long>(r.mNumInvalidAfter),
            static_cast<long long>(r.mNumMoved), static_cast<long long>(r.mIterations)),
        r.mWarnings, [&](meshioplusplus::cli::JsonOut& rJson) {
            rJson.Field("num_checked", r.mNumChecked);
            rJson.Field("num_skipped", r.mNumSkipped);
            rJson.Field("num_invalid_before", r.mNumInvalidBefore);
            rJson.Field("num_invalid_after", r.mNumInvalidAfter);
            rJson.Field("num_moved", r.mNumMoved);
            rJson.Field("iterations", r.mIterations);
            rJson.Field("min_scaled_before", r.mMinScaledBefore);
            rJson.Field("min_scaled_after", r.mMinScaledAfter);
            rJson.Field("max_displacement", r.mMaxDisplacement);
        });
    return 0;
}

// Sweep a surface or a curve along a curved rail. See operations/sweep_path.hpp.
int cmd_sweep_path(const std::vector<std::string>& rArgs) {
    const auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                               {{"rail", {}, true},
                                                {"points", {}, true},
                                                {"smooth-rail", {}, false},
                                                {"subdivisions", {}, true},
                                                {"scale-start", {}, true},
                                                {"scale-end", {}, true},
                                                {"twist", {}, true},
                                                {"closed", {}, false},
                                                {"no-cap-ends", {}, false},
                                                {"up", {}, true},
                                                {"in-place", {}, false},
                                                {"allow-folded", {}, false},
                                                {"record-layers", {}, false},
                                                {"max-cells", {}, true}},
                                               report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("sweep-path requires exactly INFILE and OUTFILE");
    meshioplusplus::SweepPathOptions o;
    o.mSmoothRailBspline = has_flag(p, "smooth-rail");
    cli_opt_int(p, "subdivisions", o.mSubdivisions);
    cli_opt_double(p, "scale-start", o.mScaleStart);
    cli_opt_double(p, "scale-end", o.mScaleEnd);
    cli_opt_double(p, "twist", o.mTwistDeg);
    o.mClosed = has_flag(p, "closed");
    o.mCapEnds = !has_flag(p, "no-cap-ends");
    o.mUp = cli_vec3(p, "up", "sweep-path", o.mUp);
    o.mInPlace = has_flag(p, "in-place");
    o.mAllowFolded = has_flag(p, "allow-folded");
    o.mRecordLayers = has_flag(p, "record-layers");
    cli_opt_int64(p, "max-cells", o.mMaxCells);
    const Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    if (has_opt(p, "rail") == has_opt(p, "points"))
        throw std::runtime_error("sweep-path needs either --rail FILE or --points 'x,y,z;...'");
    if (has_opt(p, "points"))
        o.mRailPoints = cli_rail_points(opt_value(p, "points"));
    const auto r = has_opt(p, "rail") ? meshioplusplus::sweep_path(
                                            mesh, read_mesh_cli(opt_value(p, "rail"), ""), o)
                                      : meshioplusplus::sweep_path(mesh, o);
    cli_curved_finish(
        p, r.mSweep.mMesh,
        cli_curved_text("%lld cells in %lld layers along %.6g; least scaled Jacobian %.3f",
                        static_cast<long long>(r.mSweep.mNumCells),
                        static_cast<long long>(r.mNumLayers), r.mLength,
                        r.mSweep.mMinScaledJacobian),
        r.mSweep.mWarnings, [&](meshioplusplus::cli::JsonOut& rJson) {
            rJson.Field("num_layers", r.mNumLayers);
            rJson.Field("num_cells", r.mSweep.mNumCells);
            rJson.Field("num_hexahedra", r.mSweep.mNumHexahedra);
            rJson.Field("num_wedges", r.mSweep.mNumWedges);
            rJson.Field("num_quads", r.mSweep.mNumQuads);
            rJson.Field("num_cap_triangles", r.mNumCapTriangles);
            rJson.Field("num_flipped", r.mSweep.mNumFlipped);
            rJson.Field("num_folded", r.mNumFolded);
            rJson.Field("length", r.mLength);
            rJson.Field("holonomy", r.mHolonomyDeg);
            rJson.Field("min_scaled_jacobian", r.mSweep.mMinScaledJacobian);
        });
    return 0;
}

// Join matching sections into a volume. See operations/sweep_path.hpp.
int cmd_loft(const std::vector<std::string>& rArgs) {
    const auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                               {{"subdivisions-per-span", {}, true},
                                                {"interpolation", {}, true},
                                                {"closed", {}, false},
                                                {"no-cap-ends", {}, false},
                                                {"allow-folded", {}, false},
                                                {"record-layers", {}, false},
                                                {"max-cells", {}, true}},
                                               report_flag_specs()}));
    if (p.positionals.size() < 3)
        throw std::runtime_error("loft requires two or more sections and OUTFILE");
    meshioplusplus::LoftOptions o;
    cli_opt_int(p, "subdivisions-per-span", o.mSubdivisionsPerSpan);
    if (has_opt(p, "interpolation"))
        o.mInterpolation =
            meshioplusplus::loft_interpolation_from_name(opt_value(p, "interpolation"));
    o.mClosed = has_flag(p, "closed");
    o.mCapEnds = !has_flag(p, "no-cap-ends");
    o.mAllowFolded = has_flag(p, "allow-folded");
    o.mRecordLayers = has_flag(p, "record-layers");
    cli_opt_int64(p, "max-cells", o.mMaxCells);
    std::vector<Mesh> meshes;
    for (std::size_t i = 0; i + 1 < p.positionals.size(); ++i)
        meshes.push_back(read_mesh_cli(p.positionals[i], opt_value(p, "input-format")));
    std::vector<const Mesh*> sections;
    sections.reserve(meshes.size());
    for (const Mesh& r_mesh : meshes)
        sections.push_back(&r_mesh);
    const auto r = meshioplusplus::loft(sections, o);
    cli_curved_finish(
        p, r.mSweep.mMesh,
        cli_curved_text("%lld cells in %lld layers; least scaled Jacobian %.3f",
                        static_cast<long long>(r.mSweep.mNumCells),
                        static_cast<long long>(r.mNumLayers), r.mSweep.mMinScaledJacobian),
        r.mSweep.mWarnings, [&](meshioplusplus::cli::JsonOut& rJson) {
            rJson.Field("num_layers", r.mNumLayers);
            rJson.Field("num_cells", r.mSweep.mNumCells);
            rJson.Field("num_hexahedra", r.mSweep.mNumHexahedra);
            rJson.Field("num_wedges", r.mSweep.mNumWedges);
            rJson.Field("num_quads", r.mSweep.mNumQuads);
            rJson.Field("num_cap_triangles", r.mNumCapTriangles);
            rJson.Field("num_flipped", r.mSweep.mNumFlipped);
            rJson.Field("num_folded", r.mNumFolded);
            rJson.Field("length", r.mLength);
            rJson.Field("min_scaled_jacobian", r.mSweep.mMinScaledJacobian);
        });
    return 0;
}

// Fill a sweepable solid with hexahedra and wedges. See operations/sweep_hex.hpp.
int cmd_sweep_hex(const std::vector<std::string>& rArgs) {
    const auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                               {{"source", {}, true},
                                                {"target", {}, true},
                                                {"wall", {}, true},
                                                {"copy-target", {}, false},
                                                {"no-untangle", {}, false},
                                                {"record-layers", {}, false},
                                                {"max-cells", {}, true}},
                                               report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("sweep-hex requires exactly INFILE and OUTFILE");
    meshioplusplus::SweepHexOptions o;
    cli_opt_string(p, "source", o.mSourceRegion);
    cli_opt_string(p, "target", o.mTargetRegion);
    cli_opt_string(p, "wall", o.mWallRegion);
    o.mCopyTarget = has_flag(p, "copy-target");
    o.mUntangle = !has_flag(p, "no-untangle");
    o.mRecordLayers = has_flag(p, "record-layers");
    cli_opt_int64(p, "max-cells", o.mMaxCells);
    const Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const auto r = meshioplusplus::sweep_hex(mesh, o);
    cli_curved_finish(
        p, r.mMesh,
        cli_curved_text("%lld hexahedra and %lld wedges in %lld layers; least scaled Jacobian %.3f",
                        static_cast<long long>(r.mNumHexahedra),
                        static_cast<long long>(r.mNumWedges), static_cast<long long>(r.mNumLayers),
                        r.mMinScaledJacobian),
        r.mWarnings, [&](meshioplusplus::cli::JsonOut& rJson) {
            rJson.Field("num_layers", r.mNumLayers);
            rJson.Field("num_loops", r.mNumLoops);
            rJson.Field("num_hexahedra", r.mNumHexahedra);
            rJson.Field("num_wedges", r.mNumWedges);
            rJson.Field("num_new_points", r.mNumNewPoints);
            rJson.Field("num_inverted_placed", r.mNumInvertedPlaced);
            rJson.Field("num_inverted", r.mNumInverted);
            rJson.Field("min_scaled_jacobian", r.mMinScaledJacobian);
            rJson.Field("target_copied", r.mTargetCopied);
        });
    return 0;
}

// Mend the connectivity of a quad surface. See operations/clean_quads.hpp.
int cmd_clean_quads(const std::vector<std::string>& rArgs) {
    const auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                               {{"no-doublets", {}, false},
                                                {"no-flat-corners", {}, false},
                                                {"no-valence", {}, false},
                                                {"feature-angle", {}, true},
                                                {"flat-corner-angle", {}, true},
                                                {"min-quality", {}, true},
                                                {"max-iterations", {}, true}},
                                               report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("clean-quads requires exactly INFILE and OUTFILE");
    meshioplusplus::CleanQuadsOptions o;
    o.mDoublets = !has_flag(p, "no-doublets");
    o.mFlatCorners = !has_flag(p, "no-flat-corners");
    o.mValence = !has_flag(p, "no-valence");
    cli_opt_double(p, "feature-angle", o.mFeatureAngleDeg);
    cli_opt_double(p, "flat-corner-angle", o.mFlatCornerDeg);
    cli_opt_double(p, "min-quality", o.mMinQuality);
    cli_opt_int(p, "max-iterations", o.mMaxIterations);
    const Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const auto r = meshioplusplus::clean_quads(mesh, o);
    cli_curved_finish(
        p, r.mMesh,
        cli_curved_text("%lld irregular points before, %lld after; %lld doublets merged, %lld left",
                        static_cast<long long>(r.mNumIrregularBefore),
                        static_cast<long long>(r.mNumIrregularAfter),
                        static_cast<long long>(r.mNumDoublets),
                        static_cast<long long>(r.mNumDoubletsLeft)),
        r.mWarnings, [&](meshioplusplus::cli::JsonOut& rJson) {
            rJson.Field("num_doublets", r.mNumDoublets);
            rJson.Field("num_flat_corners", r.mNumFlatCorners);
            rJson.Field("num_collapsed", r.mNumCollapsed);
            rJson.Field("num_opened", r.mNumOpened);
            rJson.Field("num_swapped", r.mNumSwapped);
            rJson.Field("num_doublets_left", r.mNumDoubletsLeft);
            rJson.Field("num_irregular_before", r.mNumIrregularBefore);
            rJson.Field("num_irregular_after", r.mNumIrregularAfter);
            rJson.Field("defect_before", r.mDefectBefore);
            rJson.Field("defect_after", r.mDefectAfter);
            rJson.Field("iterations", r.mIterations);
            rJson.Field("min_quality_before", r.mMinQualityBefore);
            rJson.Field("min_quality_after", r.mMinQualityAfter);
        });
    return 0;
}

// Insert a sheet of hexahedra under a skin. See operations/pillow_hex.hpp.
int cmd_pillow_hex(const std::vector<std::string>& rArgs) {
    const auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                               {{"region", {}, true},
                                                {"thickness", {}, true},
                                                {"iterations", {}, true},
                                                {"rings", {}, true},
                                                {"no-hold-interfaces", {}, false},
                                                {"record-layer", {}, false}},
                                               report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("pillow-hex requires exactly INFILE and OUTFILE");
    meshioplusplus::PillowHexOptions o;
    cli_opt_string(p, "region", o.mRegion);
    cli_opt_double(p, "thickness", o.mThickness);
    cli_opt_int(p, "iterations", o.mIterations);
    cli_opt_int(p, "rings", o.mRings);
    o.mHoldInterfaces = !has_flag(p, "no-hold-interfaces");
    o.mRecordLayer = has_flag(p, "record-layer");
    const Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const auto r = meshioplusplus::pillow_hex(mesh, o);
    cli_curved_finish(
        p, r.mMesh,
        cli_curved_text("%lld hexahedra inserted; least scaled Jacobian %.3f before, %.3f after",
                        static_cast<long long>(r.mNumPillows), r.mMinScaledJacobianBefore,
                        r.mMinScaledJacobianAfter),
        r.mWarnings, [&](meshioplusplus::cli::JsonOut& rJson) {
            rJson.Field("num_pillows", r.mNumPillows);
            rJson.Field("num_new_points", r.mNumNewPoints);
            rJson.Field("num_added", r.mNumAdded);
            rJson.Field("num_multi_face_before", r.mNumMultiFaceBefore);
            rJson.Field("num_multi_face_after", r.mNumMultiFaceAfter);
            rJson.Field("min_scaled_jacobian_before", r.mMinScaledJacobianBefore);
            rJson.Field("min_scaled_jacobian_after", r.mMinScaledJacobianAfter);
        });
    return 0;
}

}  // namespace meshioplusplus::cli_verbs
