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

int cmd_segment(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"angle", {}, true},
                                          {"normal-tolerance", {}, true},
                                          {"curvature-tolerance", {}, true},
                                          {"min-patch-cells", {}, true},
                                          {"region", {}, true},
                                          {"prefix", {}, true},
                                          {"method", {}, true},
                                          {"tolerance", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("segment requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::SegmentOptions options;
    cli_opt_double(p, "angle", options.mFeatureAngleDeg);
    cli_opt_double(p, "normal-tolerance", options.mNormalToleranceDeg);
    cli_opt_double(p, "curvature-tolerance", options.mCurvatureTolerance);
    cli_opt_int64(p, "min-patch-cells", options.mMinPatchCells);
    options.mRegion = opt_value(p, "region");
    cli_opt_string(p, "prefix", options.mPrefix);
    if (has_opt(p, "method"))
        options.mMethod = cli_segment_method(opt_value(p, "method"), "segment");
    cli_opt_double(p, "tolerance", options.mTolerance);
    meshioplusplus::SegmentResult r = meshioplusplus::segment(mesh, options);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_patches", r.mNumPatches);
        json.Field("num_merged", r.mNumMerged);
        json.Field("num_feature_edges", r.mNumFeatureEdges);
        json.Field("num_boundary_edges", r.mNumBoundaryEdges);
        json.Field("num_non_manifold_edges", r.mNumNonManifoldEdges);
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        char deg[32];
        meshioplusplus::detail::snprintf_c(deg, sizeof(deg), "%g", options.mFeatureAngleDeg);
        std::cout << "segment ("
                  << (options.mMethod == meshioplusplus::SegmentMethod::Primitive
                          ? std::string("primitive")
                          : std::string(deg) + " degrees")
                  << "): " << r.mNumPatches << " patch(es)\n";
        std::cout << "  merged:        " << r.mNumMerged << "\n";
        std::cout << "  feature edges: " << r.mNumFeatureEdges << "\n";
        std::cout << "  open edges:    " << r.mNumBoundaryEdges << "\n";
    }
    return 0;
}

// The `1 << type` mask of a comma-separated list of primitive names.
std::uint32_t cli_fit_types(const std::string& rList, const char* pCommand) {
    static const char* const names[] = {"plane", "sphere", "cylinder", "cone", "torus"};
    std::uint32_t mask = 0;
    for (std::size_t at = 0; at <= rList.size();) {
        const std::size_t comma = std::min(rList.find(',', at), rList.size());
        const std::string name = rList.substr(at, comma - at);
        at = comma + 1;
        if (name.empty())
            continue;
        bool found = false;
        for (int t = 0; t < 5; ++t)
            if (name == names[t]) {
                mask |= 1u << (t + 1);
                found = true;
            }
        if (!found)
            throw std::runtime_error(std::string(pCommand) + ": unknown primitive type '" + name +
                                     "'");
    }
    return mask;
}

std::vector<double> parse_doubles(const std::string& rText);  // below

int cmd_fit_primitives(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"patch-data", {}, true},
                                          {"tolerance", {}, true},
                                          {"absolute", {}, false},
                                          {"min-inlier-fraction", {}, true},
                                          {"types", {}, true},
                                          {"max-iterations", {}, true},
                                          {"region", {}, true},
                                          {"seed", {}, true},
                                          {"feature-angle", {}, true},
                                          {"rim-angle", {}, true},
                                          {"output-region", {}, true},
                                          {"used-points", {}, true},
                                          {"criterion", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("fit-primitives requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::FitPrimitivesOptions options;
    cli_opt_string(p, "patch-data", options.mPatchData);
    cli_opt_double(p, "tolerance", options.mTolerance);
    options.mRelative = !has_flag(p, "absolute");
    cli_opt_double(p, "min-inlier-fraction", options.mMinInlierFraction);
    cli_opt_int64(p, "max-iterations", options.mMaxIterations);
    if (has_opt(p, "types"))
        options.mTypes = cli_fit_types(opt_value(p, "types"), "fit-primitives");
    cli_opt_string(p, "region", options.mRegion);
    for (const std::string& seed : opt_values(p, "seed")) {
        const std::vector<double> xyz = parse_doubles(seed);
        if (xyz.size() != 3)
            throw std::runtime_error("fit-primitives: --seed takes X,Y,Z");
        options.mSeeds.push_back({xyz[0], xyz[1], xyz[2]});
    }
    cli_opt_double(p, "feature-angle", options.mFeatureAngleDeg);
    cli_opt_double(p, "rim-angle", options.mRimAngleDeg);
    cli_opt_string(p, "output-region", options.mOutputRegion);
    if (has_opt(p, "used-points")) {
        const std::string u = opt_value(p, "used-points");
        using meshioplusplus::FitUsedPoints;
        if (u == "auto")
            options.mUsedPoints = FitUsedPoints::Auto;
        else if (u == "all")
            options.mUsedPoints = FitUsedPoints::All;
        else if (u == "3sigma")
            options.mUsedPoints = FitUsedPoints::Sigma3;
        else if (u == "2sigma")
            options.mUsedPoints = FitUsedPoints::Sigma2;
        else if (u == "1sigma")
            options.mUsedPoints = FitUsedPoints::Sigma1;
        else
            throw std::runtime_error(
                "fit-primitives: --used-points must be auto, all, 3sigma, 2sigma or 1sigma");
    }
    if (has_opt(p, "criterion"))
        options.mCriterion = meshioplusplus::fit_criterion_from_name(opt_value(p, "criterion"));
    meshioplusplus::FitPrimitivesResult r = meshioplusplus::fit_primitives(mesh, options);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_patches", r.mNumPatches);
        json.Field("num_plane", r.mNumPlane);
        json.Field("num_sphere", r.mNumSphere);
        json.Field("num_cylinder", r.mNumCylinder);
        json.Field("num_cone", r.mNumCone);
        json.Field("num_torus", r.mNumTorus);
        json.Field("num_unfitted", r.mNumUnfitted);
        json.Field("num_feature_cells", r.mNumFeatureCells);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        std::cout << "fit_primitives: " << r.mNumPatches << " patch(es)\n";
        std::cout << "  plane:     " << r.mNumPlane << "\n";
        std::cout << "  sphere:    " << r.mNumSphere << "\n";
        std::cout << "  cylinder:  " << r.mNumCylinder << "\n";
        std::cout << "  cone:      " << r.mNumCone << "\n";
        std::cout << "  torus:     " << r.mNumTorus << "\n";
        std::cout << "  unfitted:  " << r.mNumUnfitted << "\n";
        if (r.mNumFeatureCells)
            std::cout << "  feature:   " << r.mNumFeatureCells << " cells\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    return 0;
}

// --- the isogeometric layer: iga-refine, iga-sample, iga-evaluate -----------------------

CliIgaModel cli_iga_read(const std::string& rPath, const std::string& rFormat,
                         const meshioplusplus::CadReadOptions& rCad) {
    CliIgaModel m;
    m.mFormat = meshioplusplus::resolve_format(rPath, rFormat);
    if (m.mFormat == "mfem") {
        m.mNurbs.emplace();
        m.mMesh = meshioplusplus::read_mfem(rPath, {}, meshioplusplus::ReadOptions{}, *m.mNurbs);
        if (m.mNurbs->mPatches.empty())
            throw std::runtime_error("'" + rPath + "' is not an MFEM NURBS mesh");
    } else if (m.mFormat == "cad_json" || m.mFormat == "step" || m.mFormat == "iges" ||
               m.mFormat == "openscad") {
        m.mBrep.emplace();
        if (m.mFormat == "cad_json") {
            m.mMesh = meshioplusplus::read_cad_json(rPath, *m.mBrep);
        } else if (m.mFormat == "step") {
            meshioplusplus::CadReadOptions cad = rCad;
            cad.mGeometry = meshioplusplus::CadGeometry::Brep;
            m.mMesh = meshioplusplus::read_step(rPath, *m.mBrep, cad);
        } else if (m.mFormat == "iges") {
            m.mMesh = meshioplusplus::read_iges(rPath, *m.mBrep, rCad);
        } else {
            meshioplusplus::OpenScadReadOptions scad_opts;
            scad_opts.mCad = rCad;
            m.mMesh = meshioplusplus::read_openscad(rPath, *m.mBrep, scad_opts);
        }
    } else {
        throw std::runtime_error(
            "'" + m.mFormat +
            "' carries no NURBS model (use an MFEM NURBS mesh, CAD JSON, STEP or "
            "IGES)");
    }
    return m;
}

std::array<std::int32_t, 3> cli_iga_triple(const std::string& rText, const char* pName) {
    std::vector<std::int32_t> values;
    for (std::size_t at = 0; at <= rText.size();) {
        const std::size_t comma = std::min(rText.find(',', at), rText.size());
        const std::string part = rText.substr(at, comma - at);
        at = comma + 1;
        if (!part.empty())
            values.push_back(static_cast<std::int32_t>(std::stol(part)));
    }
    if (values.empty() || values.size() > 3)
        throw std::runtime_error(std::string("--") + pName + " takes one to three integers");
    return {values[0], values[std::min<std::size_t>(1, values.size() - 1)],
            values[std::min<std::size_t>(2, values.size() - 1)]};
}

meshioplusplus::IgaSampleOptions cli_iga_sample_options(const CliParsed& rP,
                                                        const char* pSubdivisionsOption) {
    meshioplusplus::IgaSampleOptions so;
    if (has_opt(rP, pSubdivisionsOption))
        so.mSubdivisions = static_cast<std::int32_t>(std::stol(opt_value(rP, pSubdivisionsOption)));
    if (has_opt(rP, "trim-samples"))
        so.mTrimSamples = static_cast<std::int32_t>(std::stol(opt_value(rP, "trim-samples")));
    so.mEdges = !has_flag(rP, "no-edges");
    so.mTrim = !has_flag(rP, "no-trim");
    return so;
}

// Write the (sampled) mesh; a model goes back as MFEM NURBS or CAD JSON when the
// output is that format, anything else gets the cells.
void cli_iga_write(const std::string& rPath, const std::string& rFormat, const Mesh& rMesh,
                   const std::optional<meshioplusplus::NurbsInfo>& rNurbs,
                   const std::optional<meshioplusplus::BrepInfo>& rBrep) {
    const std::string to = meshioplusplus::resolve_write_format(rPath, rFormat);
    if (to == "mfem" && rNurbs)
        meshioplusplus::write_mfem(rPath, rMesh, false, *rNurbs);
    else if (to == "cad_json" && rBrep)
        meshioplusplus::write_cad_json(rPath, rMesh, *rBrep);
    else
        write_mesh_cli(rPath, rMesh, rFormat);
}

void cli_iga_summary(const CliParsed& rP, const char* pName, const char* pModel, const Mesh& rMesh,
                     std::size_t Patches,
                     const meshioplusplus::IgaRemoveKnotsReport* pRemoved = nullptr) {
    std::size_t ncells = 0;
    for (const auto cb : rMesh.CellRange())
        ncells += cb.NumCells();
    if (has_flag(rP, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("operation", pName);
        json.Field("model", pModel);
        json.Field("num_patches", Patches);
        json.Field("num_points", rMesh.NumPoints());
        json.Field("num_cells", ncells);
        json.Key("cell_blocks");
        json.BeginArray();
        for (const auto cb : rMesh.CellRange()) {
            json.BeginObject();
            json.Field("type", std::string(cb.Type()));
            json.Field("num_cells", cb.NumCells());
            json.EndObject();
        }
        json.EndArray();
        if (pRemoved) {
            json.Key("knots");
            json.BeginArray();
            for (const double u : pRemoved->mKnots)
                json.Number(u);
            json.EndArray();
            json.Key("requested");
            json.BeginArray();
            for (const auto n : pRemoved->mRequested)
                json.Int(n);
            json.EndArray();
            json.Key("removed");
            json.BeginArray();
            for (const auto n : pRemoved->mRemoved)
                json.Int(n);
            json.EndArray();
            json.Field("num_removed", pRemoved->mNumRemoved);
        }
        json.EndObject();
    } else if (!has_flag(rP, "quiet")) {
        std::cout << pName << ": " << Patches << " patch(es), " << rMesh.NumPoints() << " points, "
                  << ncells << " cells";
        if (pRemoved)
            std::cout << ", " << pRemoved->mNumRemoved << " knot(s) removed";
        std::cout << "\n";
    }
}

int cmd_iga_refine(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"subdivisions", {"-s"}, true},
                                          {"elevate", {"-e"}, true},
                                          {"sample-subdivisions", {}, true},
                                          {"trim-samples", {}, true},
                                          {"no-edges", {}, false},
                                          {"no-trim", {}, false}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("iga-refine requires exactly INFILE and OUTFILE");
    CliIgaModel model = cli_iga_read(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::IgaRefineOptions ro;
    if (has_opt(p, "subdivisions"))
        ro.mSubdivisions = cli_iga_triple(opt_value(p, "subdivisions"), "subdivisions");
    if (has_opt(p, "elevate"))
        ro.mElevate = cli_iga_triple(opt_value(p, "elevate"), "elevate");
    const meshioplusplus::IgaSampleOptions so = cli_iga_sample_options(p, "sample-subdivisions");
    Mesh mesh;
    std::size_t patches = 0;
    std::optional<meshioplusplus::NurbsInfo> mapped;
    std::optional<meshioplusplus::BrepInfo> refined;
    if (model.mNurbs) {
        const meshioplusplus::NurbsInfo r = meshioplusplus::iga_refine(*model.mNurbs, ro);
        mapped.emplace();
        mesh = meshioplusplus::iga_sample(r, so, &*mapped);
        patches = r.mPatches.size();
    } else if (!model.mBrep) {
        throw std::logic_error("iga: the model holds neither NURBS nor a B-rep");
    } else {
        refined = meshioplusplus::iga_refine(*model.mBrep, ro);
        mesh = meshioplusplus::iga_sample(*refined, so);
        patches = refined->mPatches.size();
    }
    cli_iga_write(p.positionals[1], opt_value(p, "output-format"), mesh, mapped, refined);
    cli_iga_summary(p, "iga_refine", model.mNurbs ? "nurbs" : "brep", mesh, patches);
    return 0;
}

int cmd_iga_sample(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"subdivisions", {"-s"}, true},
                                          {"trim-samples", {}, true},
                                          {"no-edges", {}, false},
                                          {"no-trim", {}, false}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("iga-sample requires exactly INFILE and OUTFILE");
    CliIgaModel model = cli_iga_read(p.positionals[0], opt_value(p, "input-format"));
    const meshioplusplus::IgaSampleOptions so = cli_iga_sample_options(p, "subdivisions");
    Mesh mesh;
    std::size_t patches = 0;
    std::optional<meshioplusplus::NurbsInfo> mapped;
    if (model.mNurbs) {
        mapped.emplace();
        mesh = meshioplusplus::iga_sample(*model.mNurbs, so, &*mapped);
        patches = model.mNurbs->mPatches.size();
    } else {
        const auto& r_brep = model.mBrep.value();  // NOLINT(bugprone-unchecked-optional-access):
                                                   // cli_iga_read sets mNurbs or mBrep
        mesh = meshioplusplus::iga_sample(r_brep, so);
        patches = r_brep.mPatches.size();
    }
    cli_iga_write(p.positionals[1], opt_value(p, "output-format"), mesh, mapped, model.mBrep);
    cli_iga_summary(p, "iga_sample", model.mNurbs ? "nurbs" : "brep", mesh, patches);
    return 0;
}

int cmd_iga_closest_point(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({input_flag_specs(),
                          {{"point", {"-p"}, true}, {"patch", {}, true}, {"json", {}, false}}}));
    if (p.positionals.size() != 1)
        throw std::runtime_error("iga-closest-point requires exactly INFILE");
    if (!has_opt(p, "point"))
        throw std::runtime_error("iga-closest-point requires at least one --point x[,y[,z]]");
    CliIgaModel model = cli_iga_read(p.positionals[0], opt_value(p, "input-format"));
    if (!model.mNurbs)
        throw std::runtime_error(
            "iga-closest-point takes a NURBS model (an MFEM NURBS mesh), not a B-rep");
    const auto patch =
        static_cast<std::size_t>(has_opt(p, "patch") ? std::stoll(opt_value(p, "patch")) : 0);
    const std::size_t sdim = patch < model.mNurbs->mPatches.size()
                                 ? model.mNurbs->mPatches[patch].mControlPoints.Shape()[1]
                                 : 0;
    std::vector<double> flat;
    for (const std::string& text : opt_values(p, "point")) {
        std::size_t n = 0;
        for (std::size_t at = 0; at <= text.size();) {
            const std::size_t comma = std::min(text.find(',', at), text.size());
            flat.push_back(meshioplusplus::detail::stod_c(text.substr(at, comma - at)));
            at = comma + 1;
            ++n;
        }
        if (sdim && n != sdim)
            throw std::runtime_error("--point needs " + std::to_string(sdim) +
                                     " numbers per point");
    }
    const std::size_t d = sdim ? sdim : 3;
    NDArray points(meshioplusplus::DType::Float64, {flat.size() / d, d});
    std::copy(flat.begin(), flat.end(), points.As<double>());
    const meshioplusplus::IgaClosestPoint r =
        meshioplusplus::iga_closest_point(*model.mNurbs, patch, points);
    meshioplusplus::cli::JsonOut json(std::cout);
    const auto array = [&](const char* pName, const NDArray& rA) {
        json.Key(pName);
        json.BeginArray();
        for (std::size_t i = 0; i < rA.Size(); ++i)
            json.Number(rA.As<double>()[i]);
        json.EndArray();
    };
    json.BeginObject();
    json.Field("num_points", points.Shape()[0]);
    json.Field("space_dim", r.mPoints.Shape()[1]);
    array("params", r.mParams);
    array("points", r.mPoints);
    array("distances", r.mDistances);
    json.EndObject();
    std::cout << "\n";
    return 0;
}

int cmd_iga_remove_knots(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"direction", {"-d"}, true},
                                          {"knot", {"-k"}, true},
                                          {"tolerance", {"-t"}, true},
                                          {"patch", {}, true},
                                          {"sample-subdivisions", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("iga-remove-knots requires exactly INFILE and OUTFILE");
    CliIgaModel model = cli_iga_read(p.positionals[0], opt_value(p, "input-format"));
    if (!model.mNurbs)
        throw std::runtime_error(
            "iga-remove-knots takes a NURBS model (an MFEM NURBS mesh), not a B-rep");
    const auto patch =
        static_cast<std::size_t>(has_opt(p, "patch") ? std::stoll(opt_value(p, "patch")) : 0);
    const auto direction = static_cast<std::int32_t>(
        has_opt(p, "direction") ? std::stol(opt_value(p, "direction")) : 0);
    double tolerance = 0.0;
    if (has_opt(p, "tolerance"))
        tolerance = meshioplusplus::detail::stod_c(opt_value(p, "tolerance"));
    std::vector<double> knots;
    for (const std::string& text : opt_values(p, "knot"))
        knots.push_back(meshioplusplus::detail::stod_c(text));
    const meshioplusplus::IgaSampleOptions so = cli_iga_sample_options(p, "sample-subdivisions");
    meshioplusplus::IgaRemoveKnotsReport report;
    const meshioplusplus::NurbsInfo reduced = meshioplusplus::iga_remove_knots(
        *model.mNurbs, patch, direction, knots, tolerance, &report);
    std::optional<meshioplusplus::NurbsInfo> mapped;
    mapped.emplace();
    const Mesh mesh = meshioplusplus::iga_sample(reduced, so, &*mapped);
    cli_iga_write(p.positionals[1], opt_value(p, "output-format"), mesh, mapped, std::nullopt);
    cli_iga_summary(p, "iga_remove_knots", "nurbs", mesh, reduced.mPatches.size(), &report);
    return 0;
}

int cmd_iga_bezier(const std::vector<std::string>& rArgs) {
    auto p =
        cli_parse(rArgs, cli_specs({io_flag_specs(), {{"patch", {}, true}}, report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("iga-bezier requires exactly INFILE and OUTFILE");
    CliIgaModel model = cli_iga_read(p.positionals[0], opt_value(p, "input-format"));
    if (!model.mNurbs)
        throw std::runtime_error(
            "iga-bezier takes a NURBS model (an MFEM NURBS mesh), not a B-rep");
    const auto patch =
        static_cast<std::size_t>(has_opt(p, "patch") ? std::stoll(opt_value(p, "patch")) : 0);
    const Mesh mesh = meshioplusplus::iga_bezier_extract(*model.mNurbs, patch);
    write_mesh_cli(p.positionals[1], mesh, opt_value(p, "output-format"));
    cli_iga_summary(p, "iga_bezier_extract", "nurbs", mesh, 1);
    return 0;
}

// --- mesh generation from CAD: mesh-cad-surface ----------------------------------------

int cmd_mesh_cad_surface(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"size", {"-s"}, true},
                                          {"deflection", {}, true},
                                          {"min-points-per-edge", {}, true},
                                          {"tolerance", {}, true},
                                          {"no-face-ids", {}, false},
                                          {"no-edges", {}, false},
                                          {"no-match", {}, false},
                                          {"strict", {}, false},
                                          {"max-points", {}, true},
                                          {"min-angle", {}, true},
                                          {"smooth", {}, true},
                                          {"smooth-method", {}, true},
                                          {"order", {}, true},
                                          {"curvature-deviation", {}, true},
                                          {"cells-across-gaps", {}, true},
                                          {"grading", {}, true},
                                          {"pole-rings", {}, true},
                                          {"face-sizes", {}, true},
                                          {"edge-sizes", {}, true},
                                          {"background", {}, true},
                                          {"background-array", {}, true},
                                          {"metric-background", {}, true},
                                          {"metric-array", {}, true},
                                          {"metric-error", {}, true},
                                          {"metric", {}, true},
                                          {"virtual-edges", {}, false},
                                          {"reparam-condition-number", {}, true},
                                          {"no-model-tolerances", {}, false},
                                          {"no-virtual-faces", {}, false},
                                          // On by default since v19.0.0: still accepted.
                                          {"model-tolerances", {}, false},
                                          {"virtual-faces", {}, false},
                                          {"lop-corners", {}, false},
                                          {"untangle", {}, false},
                                          {"quads", {}, true},
                                          {"quad-pairs", {}, true},
                                          {"heal", {}, false},
                                          {"sew-tolerance", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("mesh-cad-surface requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "size"))
        throw std::runtime_error("mesh-cad-surface requires --size H");
    CliIgaModel model =
        cli_iga_read(p.positionals[0], opt_value(p, "input-format"), cli_cad_read_options(p));
    if (!model.mBrep)
        throw std::runtime_error("mesh-cad-surface needs a B-rep (CAD JSON, STEP or IGES), not '" +
                                 model.mFormat + "'");
    meshioplusplus::MeshCadSurfaceOptions o;
    o.mTargetSize = meshioplusplus::detail::stod_c(opt_value(p, "size"));
    cli_opt_double(p, "deflection", o.mMaxChordalDeviation);
    cli_opt_int64(p, "min-points-per-edge", o.mMinPointsPerEdge);
    cli_opt_double(p, "tolerance", o.mGeometricTolerance);
    o.mRecordFaceIds = !has_flag(p, "no-face-ids");
    o.mEdges = !has_flag(p, "no-edges");
    o.mMatchUnreferencedTrims = !has_flag(p, "no-match");
    o.mStrict = has_flag(p, "strict");
    cli_opt_int64(p, "max-points", o.mMaxPoints);
    cli_opt_double(p, "min-angle", o.mMinAngleDeg);
    cli_opt_int64(p, "smooth", o.mSmoothIterations);
    if (has_opt(p, "smooth-method")) {
        const std::string m = opt_value(p, "smooth-method");
        if (m == "laplacian")
            o.mSmoothMethod = meshioplusplus::MeshCadSmoothing::Laplacian;
        else if (m == "odt")
            o.mSmoothMethod = meshioplusplus::MeshCadSmoothing::Odt;
        else
            throw std::runtime_error("mesh-cad-surface: --smooth-method must be laplacian or odt");
    }
    if (has_opt(p, "order"))
        o.mOrder = static_cast<std::int32_t>(std::stoi(opt_value(p, "order")));
    cli_opt_double(p, "curvature-deviation", o.mCurvatureDeviation);
    cli_opt_double(p, "cells-across-gaps", o.mCellsAcrossGaps);
    cli_opt_double(p, "grading", o.mGrading);
    if (has_opt(p, "pole-rings"))
        o.mPoleRings = static_cast<std::int32_t>(std::stoi(opt_value(p, "pole-rings")));
    if (has_opt(p, "metric")) {
        const std::string m = opt_value(p, "metric");
        if (m == "mean")
            o.mMetric = meshioplusplus::MeshCadMetric::Mean;
        else if (m == "varying")
            o.mMetric = meshioplusplus::MeshCadMetric::Varying;
        else
            throw std::runtime_error("mesh-cad-surface: --metric must be mean or varying");
    }
    // Given sizes (v17.19.0): "K=H,K=H" with 0-based indices.
    meshioplusplus::MeshCadSizeSources sources;
    const auto pairs = [&](const char* pName) {
        std::vector<std::pair<std::int64_t, double>> v;
        if (!has_opt(p, pName))
            return v;
        auto list = meshioplusplus::detail::make_classic_istringstream(opt_value(p, pName));
        std::string item;
        while (std::getline(list, item, ',')) {
            const auto eq = item.find('=');
            if (eq == std::string::npos)
                throw std::runtime_error(std::string("mesh-cad-surface: --") + pName +
                                         " takes K=H pairs, comma-separated");
            v.emplace_back(std::stoll(item.substr(0, eq)),
                           meshioplusplus::detail::stod_c(item.substr(eq + 1)));
        }
        return v;
    };
    sources.mFaceSizes = pairs("face-sizes");
    sources.mEdgeSizes = pairs("edge-sizes");
    sources.mVirtualEdges = has_flag(p, "virtual-edges");
    meshioplusplus::Mesh background;
    if (has_opt(p, "background")) {
        background = read_mesh_cli(opt_value(p, "background"), "");
        sources.pBackground = &background;
        sources.mBackgroundArray = opt_value(p, "background-array", "size");
    }
    // A metric from a Hessian (roadmap 6.10.2).
    meshioplusplus::Mesh metric_background;
    if (has_opt(p, "metric-background")) {
        metric_background = read_mesh_cli(opt_value(p, "metric-background"), "");
        sources.pMetricBackground = &metric_background;
    }
    cli_opt_string(p, "metric-array", sources.mMetricArray);
    cli_opt_double(p, "metric-error", sources.mMetricError);
    // v17.20.0: the reparametrisation, model tolerances and virtual faces.
    cli_opt_double(p, "reparam-condition-number", o.mReparamConditionNumber);
    meshioplusplus::MeshCadSurfaceExtras extras;
    // On by default since v19.0.0; `--model-tolerances`/`--virtual-faces`
    // are still accepted and change nothing.
    extras.mModelTolerances = !has_flag(p, "no-model-tolerances");
    extras.mVirtualFaces = !has_flag(p, "no-virtual-faces");
    extras.mLopCorners = has_flag(p, "lop-corners");
    extras.mUntangle = has_flag(p, "untangle");
    if (has_opt(p, "quads")) {
        const std::string q = opt_value(p, "quads");
        if (q == "none")
            extras.mQuads = meshioplusplus::MeshCadQuads::None;
        else if (q == "dominant")
            extras.mQuads = meshioplusplus::MeshCadQuads::Dominant;
        else if (q == "all")
            extras.mQuads = meshioplusplus::MeshCadQuads::All;
        else
            throw std::runtime_error("mesh-cad-surface: --quads must be none, dominant or all");
    }
    if (has_opt(p, "quad-pairs")) {
        const std::string q = opt_value(p, "quad-pairs");
        if (q == "matching")
            extras.mQuadPairs = meshioplusplus::MeshCadQuadPairs::Matching;
        else if (q == "greedy")
            extras.mQuadPairs = meshioplusplus::MeshCadQuadPairs::Greedy;
        else
            throw std::runtime_error("mesh-cad-surface: --quad-pairs must be matching or greedy");
    }
    meshioplusplus::MeshCadSizeReport size_report;
    meshioplusplus::MeshCadSurfaceExtrasReport extras_report;
    const meshioplusplus::MeshCadSurfaceResult r = meshioplusplus::mesh_cad_surface(
        *model.mBrep, o, sources, extras, &size_report, &extras_report);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_points", r.mNumPoints);
        json.Field("num_triangles", r.mNumTriangles);
        json.Field("num_edge_segments", r.mNumEdgeSegments);
        json.Field("num_faces", r.mNumFaces);
        json.Field("num_failed", r.mNumFailed);
        json.Field("num_edges", r.mNumEdges);
        json.Field("num_open_edges", r.mNumOpenEdges);
        json.Field("num_non_manifold_edges", r.mNumNonManifoldEdges);
        json.Field("num_misoriented_edges", r.mNumMisorientedEdges);
        json.Field("num_degenerate_dropped", r.mNumDegenerateDropped);
        json.Field("tolerance", r.mTolerance);
        json.Field("min_angle_deg", r.mMinAngleDeg);
        json.Field("max_angle_deg", r.mMaxAngleDeg);
        json.Field("min_edge", r.mMinEdge);
        json.Field("max_edge", r.mMaxEdge);
        json.Field("max_edge_gap", r.mMaxEdgeGap);
        json.Key("faces");
        json.BeginArray();
        for (const meshioplusplus::MeshCadFaceRecord& f : r.mFaces) {
            json.BeginObject();
            json.Field("face", f.mFace);
            json.Field("id", f.mId);
            json.Field("status", meshioplusplus::mesh_cad_face_status_name(f.mStatus));
            json.Field("reason", f.mReason);
            json.Field("num_triangles", f.mNumTriangles);
            json.Field("num_interior_points", f.mNumInteriorPoints);
            json.Field("num_degenerate_dropped", f.mNumDegenerateDropped);
            json.Field("min_angle_deg", f.mMinAngleDeg);
            json.Field("max_angle_deg", f.mMaxAngleDeg);
            json.Field("min_edge", f.mMinEdge);
            json.Field("max_edge", f.mMaxEdge);
            json.Field("num_refinement_points", f.mNumRefinementPoints);
            json.Field("num_smoothed", f.mNumSmoothed);
            json.Field("min_input_angle_deg", f.mMinInputAngleDeg);
            json.Field("below_bound", f.mBelowBound);
            json.Field("bound_deg", f.mBoundDeg);
            json.Key("corners");
            json.BeginArray();
            for (const meshioplusplus::MeshCadCorner& c : f.mSmallAngleCorners) {
                json.BeginObject();
                json.Field("face", c.mFace);
                json.Field("point", c.mPoint);
                json.Field("u", c.mU);
                json.Field("v", c.mV);
                json.Key("x");
                json.BeginArray();
                for (const double x : c.mX)
                    json.Number(x);
                json.EndArray();
                json.Field("angle_deg", c.mAngleDeg);
                json.Field("min_forced_deg", c.mMinForcedDeg);
                json.Field("reach", c.mReach);
                json.Field("pole", c.mPole);
                json.EndObject();
            }
            json.EndArray();
            json.Key("limited_by_edges");
            json.BeginArray();
            const auto face = static_cast<std::size_t>(f.mFace);
            if (face < size_report.mLimitedByEdges.size())
                for (const std::int64_t e : size_report.mLimitedByEdges[face])
                    json.Int(e);
            json.EndArray();
            json.EndObject();
        }
        json.EndArray();
        cli_names_json(json, "warnings", r.mWarnings);
        json.Field("num_refinement_points", r.mNumRefinementPoints);
        json.Field("num_faces_below_bound", r.mNumFacesBelowBound);
        json.Field("num_smoothed", r.mNumSmoothed);
        json.Key("angle_histogram");
        json.BeginArray();
        for (const std::int64_t b : r.mAngleHistogram)
            json.Int(b);
        json.EndArray();
        json.Field("num_curved_straightened", r.mNumCurvedStraightened);
        json.Key("virtual_edges");
        json.BeginArray();
        for (const auto& r_chain : size_report.mVirtualEdges) {
            json.BeginArray();
            for (const std::int64_t e : r_chain)
                json.Int(e);
            json.EndArray();
        }
        json.EndArray();
        json.Key("reparametrised");
        json.BeginArray();
        for (const auto& r_f : extras_report.mReparametrised) {
            json.BeginObject();
            json.Field("face", r_f.mFace);
            json.Field("condition_number", r_f.mConditionNumber);
            json.Field("condition_number_disc", r_f.mConditionNumberDisc);
            json.Field("taken", r_f.mTaken);
            json.Field("method", std::string(r_f.mMethod == 1   ? "conformal"
                                             : r_f.mMethod == 2 ? "mean_value"
                                             : r_f.mMethod == 3 ? "annulus"
                                                                : "none"));
            json.Field("reason", r_f.mReason);
            json.EndObject();
        }
        json.EndArray();
        json.Key("merged_faces");
        json.BeginArray();
        for (const auto& r_m : extras_report.mMergedFaces) {
            json.BeginObject();
            json.Field("sliver", r_m.mSliver);
            json.Field("host", r_m.mHost);
            json.Field("width", r_m.mWidth);
            json.Key("edges");
            json.BeginArray();
            for (const std::int64_t e : r_m.mEdges)
                json.Int(e);
            json.EndArray();
            json.Field("merged", r_m.mMerged);
            json.Field("reason", r_m.mReason);
            json.EndObject();
        }
        json.EndArray();
        json.Key("tolerance_uses");
        json.BeginArray();
        for (const auto& r_t : extras_report.mToleranceUses) {
            json.BeginObject();
            json.Field("edge", r_t.mEdge);
            json.Field("declared", r_t.mDeclared);
            json.Field("gap", r_t.mGap);
            json.Field("where", r_t.mWhere);
            json.EndObject();
        }
        json.EndArray();
        json.Key("lopped_corners");
        json.BeginArray();
        for (const auto& r_c : extras_report.mLoppedCorners) {
            json.BeginObject();
            json.Field("face", r_c.mFace);
            json.Field("point", r_c.mPoint);
            json.Field("angle_deg", r_c.mAngleDeg);
            json.Field("lfs0", r_c.mLfs0);
            json.Field("lop_radius", r_c.mLopRadius);
            json.Field("turning_deg", r_c.mTurningDeg);
            json.Field("stated_bound_deg", r_c.mStatedBoundDeg);
            json.Field("num_forced", r_c.mNumForced);
            json.Field("min_forced_deg", r_c.mMinForcedDeg);
            json.Field("within_two_radii", r_c.mWithinTwoRadii);
            json.Field("guaranteed", r_c.mGuaranteed);
            json.Field("reason", r_c.mReason);
            json.EndObject();
        }
        json.EndArray();
        json.Field("num_untangled", extras_report.mNumUntangled);
        json.Field("num_quads", extras_report.mNumQuads);
        json.Field("num_leftover_triangles", extras_report.mNumLeftoverTriangles);
        json.Field("min_quad_scaled_jacobian", extras_report.mMinQuadScaledJacobian);
        json.Field("min_metric_angle", extras_report.mMinMetricAngleDeg);
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        std::cout << "mesh_cad_surface\n"
                  << "  faces:          " << r.mNumFaces << " (" << r.mNumFailed << " failed)\n"
                  << "  points:         " << r.mNumPoints << "\n"
                  << "  triangles:      " << r.mNumTriangles << "\n"
                  << "  edge segments:  " << r.mNumEdgeSegments << "\n"
                  << "  open edges:     " << r.mNumOpenEdges << "\n";
        if (o.mMinAngleDeg > 0.0 || o.mSmoothIterations > 0)
            std::cout << "  refinement:     " << r.mNumRefinementPoints << " points, "
                      << r.mNumSmoothed << " smoothing moves, " << r.mNumFacesBelowBound
                      << " faces below the bound\n";
        if (o.mOrder > 1)
            std::cout << "  curved:         order " << o.mOrder << ", " << r.mNumCurvedStraightened
                      << " kept straight-sided"
                      << (extras.mUntangle
                              ? ", " + std::to_string(extras_report.mNumUntangled) + " untangled"
                              : std::string())
                      << "\n";
        if (extras.mQuads != meshioplusplus::MeshCadQuads::None) {
            char sj[32];
            meshioplusplus::detail::snprintf_c(sj, sizeof(sj), "%.3f",
                                               extras_report.mMinQuadScaledJacobian);
            std::cout << "  quads:          " << extras_report.mNumQuads << " ("
                      << extras_report.mNumLeftoverTriangles
                      << " triangles left), least scaled Jacobian " << sj << "\n";
        }
        if (sources.pMetricBackground) {
            char ma[32];
            meshioplusplus::detail::snprintf_c(ma, sizeof(ma), "%.2f",
                                               extras_report.mMinMetricAngleDeg);
            std::cout << "  metric angles:  from " << ma << " degrees\n";
        }
        for (const meshioplusplus::MeshCadFaceRecord& f : r.mFaces) {
            if (f.mStatus != meshioplusplus::MeshCadFaceStatus::Ok)
                std::cout << "  face " << f.mFace << ": "
                          << meshioplusplus::mesh_cad_face_status_name(f.mStatus) << ": "
                          << f.mReason << "\n";
            for (const meshioplusplus::MeshCadCorner& c : f.mSmallAngleCorners) {
                char angle[32];
                char forced[32];
                meshioplusplus::detail::snprintf_c(angle, sizeof(angle), "%.2f", c.mAngleDeg);
                meshioplusplus::detail::snprintf_c(forced, sizeof(forced), "%.2f", c.mMinForcedDeg);
                std::cout << "  face " << f.mFace << ": "
                          << (c.mPole ? std::string("pole")
                                      : std::string("corner of ") + angle + " degrees")
                          << " at point " << c.mPoint
                          << (c.mMinForcedDeg < 180.0
                                  ? std::string(" keeps triangles down to ") + forced + " degrees"
                                  : std::string(" forces no triangle"))
                          << "\n";
            }
        }
        for (const auto& r_c : extras_report.mLoppedCorners) {
            char angle[32];
            char radius[32];
            char bound[32];
            meshioplusplus::detail::snprintf_c(angle, sizeof(angle), "%.2f", r_c.mAngleDeg);
            meshioplusplus::detail::snprintf_c(radius, sizeof(radius), "%g", r_c.mLopRadius);
            meshioplusplus::detail::snprintf_c(bound, sizeof(bound), "%.2f", r_c.mStatedBoundDeg);
            std::cout << "  face " << r_c.mFace << ": corner of " << angle << " degrees at point "
                      << r_c.mPoint << " lopped at radius " << radius << "; bound " << bound
                      << " degrees "
                      << (r_c.mGuaranteed ? std::string("guaranteed")
                                          : "not stated: " + r_c.mReason)
                      << "\n";
        }
    }
    return 0;
}

int cmd_iga_evaluate(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({input_flag_specs(),
                                         {{"param", {"-p"}, true},
                                          {"patch", {}, true},
                                          {"derivatives", {}, true},
                                          {"trim-samples", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 1)
        throw std::runtime_error("iga-evaluate requires exactly INFILE");
    if (!has_opt(p, "param"))
        throw std::runtime_error("iga-evaluate requires at least one --param u[,v[,w]]");
    CliIgaModel model = cli_iga_read(p.positionals[0], opt_value(p, "input-format"));
    const auto patch =
        static_cast<std::size_t>(has_opt(p, "patch") ? std::stoll(opt_value(p, "patch")) : 0);
    const auto derivatives = static_cast<std::int32_t>(
        has_opt(p, "derivatives") ? std::stol(opt_value(p, "derivatives")) : 0);
    const auto trim_samples = static_cast<std::int32_t>(
        has_opt(p, "trim-samples") ? std::stol(opt_value(p, "trim-samples")) : 16);
    const std::size_t dim = model.mNurbs ? (patch < model.mNurbs->mPatches.size()
                                                ? model.mNurbs->mPatches[patch].mDegrees.size()
                                                : 0)
                                         : 2;
    // Every --param, point after point (the parser keeps the values of a repeated option).
    std::vector<double> flat;
    for (const std::string& text : opt_values(p, "param")) {
        std::size_t n = 0;
        for (std::size_t at = 0; at <= text.size();) {
            const std::size_t comma = std::min(text.find(',', at), text.size());
            flat.push_back(meshioplusplus::detail::stod_c(text.substr(at, comma - at)));
            at = comma + 1;
            ++n;
        }
        if (dim && n != dim)
            throw std::runtime_error("--param needs " + std::to_string(dim) + " numbers per point");
    }
    const std::size_t d = dim ? dim : 2;
    NDArray params(meshioplusplus::DType::Float64, {flat.size() / d, d});
    std::copy(flat.begin(), flat.end(), params.As<double>());
    const meshioplusplus::IgaEvaluation e = [&]() {
        if (model.mNurbs)
            return meshioplusplus::iga_evaluate(*model.mNurbs, patch, params, derivatives);
        if (!model.mBrep)
            throw std::logic_error("iga: the model holds neither NURBS nor a B-rep");
        return meshioplusplus::iga_evaluate(*model.mBrep, patch, params, derivatives, trim_samples);
    }();
    meshioplusplus::cli::JsonOut json(std::cout);
    const auto array = [&](const char* pName, const NDArray& rA) {
        json.Key(pName);
        json.BeginArray();
        for (std::size_t i = 0; i < rA.Size(); ++i) {
            if (rA.Dtype() == meshioplusplus::DType::UInt8)
                json.Bool(rA.As<std::uint8_t>()[i] != 0);
            else
                json.Number(rA.As<double>()[i]);
        }
        json.EndArray();
    };
    json.BeginObject();
    json.Field("num_points", params.Shape()[0]);
    json.Field("space_dim", e.mPoints.Shape()[1]);
    array("points", e.mPoints);
    json.Key("fields");
    json.BeginArray();
    for (const NDArray& f : e.mFields) {
        json.BeginObject();
        json.Field("components", f.Shape()[1]);
        array("values", f);
        json.EndObject();
    }
    json.EndArray();
    if (e.mDerivatives.Size())
        array("derivatives", e.mDerivatives);
    if (e.mNormals.Size())
        array("normals", e.mNormals);
    if (e.mSecondDerivatives.Size())
        array("second_derivatives", e.mSecondDerivatives);
    if (model.mBrep)
        array("inside", e.mInside);
    json.EndObject();
    std::cout << "\n";
    return 0;
}

// A RANSAC seed: a decimal or `0x` hexadecimal integer in [0, 2^64).
std::uint64_t cli_ransac_seed(const std::string& rText, const char* pCommand) {
    const bool hex = rText.size() > 2 && rText[0] == '0' && (rText[1] == 'x' || rText[1] == 'X');
    const std::string digits = hex ? rText.substr(2) : rText;
    const char* valid = hex ? "0123456789abcdefABCDEF" : "0123456789";
    if (digits.empty() || digits.find_first_not_of(valid) != std::string::npos)
        throw std::runtime_error(std::string(pCommand) +
                                 ": --ransac-seed must be a non-negative integer, got '" + rText +
                                 "'");
    try {
        return static_cast<std::uint64_t>(std::stoull(digits, nullptr, hex ? 16 : 10));
    } catch (const std::out_of_range&) {
        throw std::runtime_error(std::string(pCommand) + ": --ransac-seed must lie in [0, 2^64)");
    }
}

// Why refinement stopped, as the reports name it.
const char* cli_refine_stop_name(meshioplusplus::RefineStop Stop) {
    switch (Stop) {
        case meshioplusplus::RefineStop::Unchanged:
            return "unchanged";
        case meshioplusplus::RefineStop::SmallGain:
            return "small_gain";
        case meshioplusplus::RefineStop::IterationCap:
            return "iteration_cap";
        case meshioplusplus::RefineStop::EnergyRose:
            return "energy_rose";
    }
    return "unchanged";
}

int cmd_refine_patches(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({input_flag_specs(),
                                         {{"tolerance", {}, true},
                                          {"absolute", {}, false},
                                          {"normal-weight", {}, true},
                                          {"epsilon", {}, true},
                                          {"feature-angle", {}, true},
                                          {"max-iterations", {}, true},
                                          {"min-patch-cells", {}, true},
                                          {"ransac-seed", {}, true},
                                          {"types", {}, true},
                                          {"no-split", {}, false},
                                          {"no-merge", {}, false},
                                          {"prefix", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("refine-patches requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::RefinePatchesOptions options;
    cli_opt_double(p, "tolerance", options.mTolerance);
    options.mRelative = !has_flag(p, "absolute");
    cli_opt_double(p, "normal-weight", options.mNormalWeight);
    cli_opt_double(p, "epsilon", options.mEpsilon);
    cli_opt_double(p, "feature-angle", options.mFeatureAngleDeg);
    cli_opt_int64(p, "max-iterations", options.mMaxIterations);
    cli_opt_int64(p, "min-patch-cells", options.mMinPatchCells);
    if (has_opt(p, "ransac-seed"))
        options.mRansacSeed = cli_ransac_seed(opt_value(p, "ransac-seed"), "refine-patches");
    if (has_opt(p, "types"))
        options.mTypes = cli_fit_types(opt_value(p, "types"), "refine-patches");
    options.mAllowSplit = !has_flag(p, "no-split");
    options.mAllowMerge = !has_flag(p, "no-merge");
    cli_opt_string(p, "prefix", options.mPrefix);
    // An unsegmented surface is segmented first, at the same feature angle.
    if (!mesh.HasCellData("segment:patch")) {
        meshioplusplus::SegmentOptions so;
        so.mFeatureAngleDeg = options.mFeatureAngleDeg;
        mesh = meshioplusplus::segment(mesh, so).mMesh;
    }
    meshioplusplus::RefinePatchesResult r = meshioplusplus::refine_patches(mesh, options);
    write_mesh_cli(p.positionals[1], r.mMesh, "");
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_patches", r.mNumPatches);
        json.Field("num_iterations", r.mNumIterations);
        json.Field("num_splits", r.mNumSplits);
        json.Field("num_merges", r.mNumMerges);
        json.Field("num_absorbed", r.mNumAbsorbed);
        json.Field("num_primitive", r.mNumPrimitive);
        json.Field("num_freeform", r.mNumFreeform);
        json.Field("num_facets", r.mNumFacets);
        json.Field("tolerance", r.mTolerance);
        json.Field("explained_area_fraction", r.mExplainedAreaFraction);
        json.Field("initial_explained_area_fraction", r.mInitialExplainedAreaFraction);
        json.Field("hausdorff_max", r.mHausdorffMax);
        json.Field("hausdorff_rms", r.mHausdorffRms);
        json.Field("initial_energy", r.mInitialEnergy);
        json.Field("energy", r.mEnergy);
        json.Field("stop", cli_refine_stop_name(r.mStop));
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        std::cout << "refine_patches: " << r.mNumPatches << " patch(es) after " << r.mNumIterations
                  << " iteration(s) (" << cli_refine_stop_name(r.mStop) << ")\n";
        std::cout << "  primitive: " << r.mNumPrimitive << "\n";
        std::cout << "  freeform:  " << r.mNumFreeform << "\n";
        std::cout << "  facets:    " << r.mNumFacets << "\n";
        std::cout << "  splits " << r.mNumSplits << ", merges " << r.mNumMerges << ", absorbed "
                  << r.mNumAbsorbed << "\n";
        std::cout << "  explained area " << r.mInitialExplainedAreaFraction << " -> "
                  << r.mExplainedAreaFraction << ", Hausdorff " << r.mHausdorffMax << " (tolerance "
                  << r.mTolerance << ")\n";
    }
    return 0;
}

int cmd_to_cad(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({input_flag_specs(),
                                         {{"segment-method", {}, true},
                                          {"segment-tolerance", {}, true},
                                          {"curvature-tolerance", {}, true},
                                          {"min-patch-cells", {}, true},
                                          {"fit-tolerance", {}, true},
                                          {"tolerance", {}, true},
                                          {"no-exact-edges", {}, false},
                                          {"types", {}, true},
                                          {"mesh-deflection", {}, true},
                                          {"max-demotion-rounds", {}, true},
                                          {"no-freeform", {}, false},
                                          {"freeform-degree", {}, true},
                                          {"freeform-max-control", {}, true},
                                          {"no-freeform-split", {}, false},
                                          {"no-fillets", {}, false},
                                          {"no-threads", {}, false},
                                          {"no-merge-faces", {}, false},
                                          {"backend", {}, true},
                                          {"refine", {}, false},
                                          {"max-refine-iterations", {}, true},
                                          {"refine-epsilon", {}, true},
                                          {"normal-weight", {}, true},
                                          {"no-refine-merge", {}, false},
                                          {"no-refine-split", {}, false},
                                          {"ransac-seed", {}, true},
                                          {"refine-tolerance", {}, true},
                                          {"freeform-general", {}, false},
                                          {"freeform-tolerance", {}, true},
                                          {"freeform-smoothing", {}, true},
                                          {"max-freeform-poles", {}, true},
                                          {"max-freeform-iterations", {}, true},
                                          {"max-freeform-splits", {}, true},
                                          {"sew-tolerance", {}, true},
                                          {"extend-surfaces", {}, false},
                                          {"snap-junctions", {}, false},
                                          {"face-deviation", {}, false},
                                          {"freeform-mode", {}, true},
                                          {"freeform-parameterization", {}, true},
                                          {"g1-tolerance", {}, true},
                                          {"extraordinary-vertex", {}, true},
                                          {"local-refine", {}, true},
                                          {"freeform-fit-schedule", {}, true},
                                          {"freeform-objective", {}, true},
                                          {"freeform-max-control-points", {}, true},
                                          {"layout-target-patch-size", {}, true},
                                          {"layout-max-valence-deviation", {}, true},
                                          {"resegment-rounds", {}, true},
                                          {"no-layout-snap-to-features", {}, false},
                                          {"no-validate-by-surface-sampling", {}, false},
                                          {"constrain-primitives", {}, false},
                                          {"validation-report", {}, false},
                                          {"validation-acceptance", {}, false},
                                          {"kinematic-surfaces", {}, false},
                                          {"freeform-g1-solve", {}, true},
                                          {"mesh-out", {}, true},
                                          {"cad-json", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("to-cad requires exactly INFILE and OUTFILE.step");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    // An unlabelled skin is segmented and fitted here, so the tolerances that
    // matter most for a scan are reachable from the command line. The
    // primitive method (the default) fits at its own tolerance, as a length.
    meshioplusplus::FitPrimitivesOptions fo;
    if (!mesh.HasCellData("segment:patch")) {
        meshioplusplus::SegmentOptions so;
        so.mMethod = cli_segment_method(
            has_opt(p, "segment-method") ? opt_value(p, "segment-method") : "primitive", "to-cad");
        cli_opt_double(p, "segment-tolerance", so.mTolerance);
        cli_opt_double(p, "curvature-tolerance", so.mCurvatureTolerance);
        cli_opt_int64(p, "min-patch-cells", so.mMinPatchCells);
        mesh = meshioplusplus::segment(mesh, so).mMesh;
        if (so.mMethod == meshioplusplus::SegmentMethod::Primitive) {
            double lo[3] = {0.0, 0.0, 0.0}, hi[3] = {0.0, 0.0, 0.0};
            const NDArray& pts = mesh.Points();
            const std::size_t dim = mesh.PointDim();
            for (std::size_t i = 0; i < mesh.NumPoints(); ++i)
                for (std::size_t k = 0; k < dim && k < 3; ++k) {
                    const double v = meshioplusplus::detail::read_double(pts, i * dim + k);
                    lo[k] = i == 0 ? v : std::min(lo[k], v);
                    hi[k] = i == 0 ? v : std::max(hi[k], v);
                }
            const double diag =
                std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) +
                          (hi[2] - lo[2]) * (hi[2] - lo[2]));
            if (diag > 0.0) {
                fo.mTolerance = so.mTolerance * diag;
                fo.mRelative = false;
            }
        }
    }
    if (!mesh.HasFieldData("fit:patch_id")) {
        if (has_opt(p, "fit-tolerance")) {
            fo.mTolerance = meshioplusplus::detail::stod_c(opt_value(p, "fit-tolerance"));
            fo.mRelative = true;
        }
        mesh = meshioplusplus::fit_primitives(mesh, fo).mMesh;
    }
    meshioplusplus::FitCadOptions options;
    cli_opt_double(p, "tolerance", options.mTolerance);
    options.mExactEdges = !has_flag(p, "no-exact-edges");
    if (has_opt(p, "types"))
        options.mTypes = cli_fit_types(opt_value(p, "types"), "to-cad");
    cli_opt_double(p, "mesh-deflection", options.mMeshDeflection);
    cli_opt_int64(p, "max-demotion-rounds", options.mMaxDemotionRounds);
    options.mFreeform = !has_flag(p, "no-freeform");
    if (has_opt(p, "freeform-degree"))
        options.mFreeformDegree =
            static_cast<std::int32_t>(std::stoi(opt_value(p, "freeform-degree")));
    cli_opt_int64(p, "freeform-max-control", options.mFreeformMaxControl);
    options.mFreeformSplit = !has_flag(p, "no-freeform-split");
    options.mFillets = !has_flag(p, "no-fillets");
    options.mThreads = !has_flag(p, "no-threads");
    options.mMergeFaces = !has_flag(p, "no-merge-faces");
    if (has_opt(p, "backend")) {
        const std::string backend = opt_value(p, "backend");
        if (backend == "auto")
            options.mBackend = meshioplusplus::FitCadBackend::Auto;
        else if (backend == "occt")
            options.mBackend = meshioplusplus::FitCadBackend::Occt;
        else if (backend == "native")
            options.mBackend = meshioplusplus::FitCadBackend::Native;
        else
            throw std::runtime_error("to-cad: the backend must be 'auto', 'occt' or 'native'");
    }
    options.mRefineSegmentation = has_flag(p, "refine");
    cli_opt_int64(p, "max-refine-iterations", options.mRefine.mMaxIterations);
    cli_opt_double(p, "refine-epsilon", options.mRefine.mEpsilon);
    cli_opt_double(p, "normal-weight", options.mRefine.mNormalWeight);
    options.mRefine.mAllowMerge = !has_flag(p, "no-refine-merge");
    options.mRefine.mAllowSplit = !has_flag(p, "no-refine-split");
    if (has_opt(p, "ransac-seed"))
        options.mRefine.mRansacSeed = cli_ransac_seed(opt_value(p, "ransac-seed"), "to-cad");
    cli_opt_double(p, "refine-tolerance", options.mRefine.mTolerance);
    options.mFreeformGeneral = has_flag(p, "freeform-general");
    cli_opt_double(p, "freeform-tolerance", options.mFreeformTolerance);
    cli_opt_double(p, "freeform-smoothing", options.mFreeformSmoothing);
    cli_opt_int64(p, "max-freeform-poles", options.mMaxFreeformPoles);
    cli_opt_int64(p, "max-freeform-iterations", options.mMaxFreeformIterations);
    cli_opt_int64(p, "max-freeform-splits", options.mMaxFreeformSplits);
    cli_opt_double(p, "sew-tolerance", options.mSewTolerance);
    options.mExtendSurfaces = has_flag(p, "extend-surfaces");
    options.mSnapJunctions = has_flag(p, "snap-junctions");
    options.mFaceDeviation = has_flag(p, "face-deviation");
    // The freeform modes (v17.12.0): a keyword's position in its list.
    const auto keyword = [&](const char* pFlag, std::initializer_list<const char*> Words) {
        const std::string v = opt_value(p, pFlag);
        std::int32_t i = 0;
        std::string list;
        for (const char* w : Words) {
            if (v == w)
                return i;
            list += (i ? ", " : "") + std::string(w);
            ++i;
        }
        throw std::runtime_error(std::string("to-cad: --") + pFlag + " must be one of " + list);
    };
    if (has_opt(p, "freeform-mode"))
        options.mFreeformMode = static_cast<meshioplusplus::FitCadFreeformMode>(
            keyword("freeform-mode", {"legacy", "adaptive", "network", "auto"}));
    if (has_opt(p, "freeform-parameterization"))
        options.mFreeformParameterization = static_cast<meshioplusplus::FitCadParameterization>(
            keyword("freeform-parameterization", {"auto", "projection", "lscm", "harmonic"}));
    if (has_opt(p, "extraordinary-vertex"))
        options.mExtraordinaryVertex = static_cast<meshioplusplus::FitCadExtraordinaryVertex>(
            keyword("extraordinary-vertex", {"g0", "g1", "g1x", "g1xx"}));
    if (has_opt(p, "local-refine"))
        options.mLocalRefine = static_cast<meshioplusplus::FitCadLocalRefine>(
            keyword("local-refine", {"knots", "thb"}));
    if (has_opt(p, "freeform-fit-schedule"))
        options.mFreeformFitSchedule = static_cast<meshioplusplus::FitCadFreeformFitSchedule>(
            keyword("freeform-fit-schedule", {"legacy", "continuation"}));
    if (has_opt(p, "freeform-objective"))
        options.mFreeformObjective = static_cast<meshioplusplus::FitCadFreeformObjective>(
            keyword("freeform-objective", {"default", "pdm", "tdm", "sdm"}));
    if (has_opt(p, "freeform-g1-solve"))
        options.mFreeformG1Solve = static_cast<meshioplusplus::FitCadNetworkG1Solve>(
            keyword("freeform-g1-solve", {"sweeps", "coupled"}));
    cli_opt_double(p, "g1-tolerance", options.mFreeformG1ToleranceDeg);
    cli_opt_int64(p, "freeform-max-control-points", options.mFreeformMaxControlPoints);
    cli_opt_double(p, "layout-target-patch-size", options.mLayoutTargetPatchSize);
    cli_opt_int64(p, "layout-max-valence-deviation", options.mLayoutMaxValenceDeviation);
    cli_opt_int64(p, "resegment-rounds", options.mResegmentRounds);
    options.mLayoutSnapToFeatures = !has_flag(p, "no-layout-snap-to-features");
    options.mValidateBySurfaceSampling = !has_flag(p, "no-validate-by-surface-sampling");
    options.mConstrainPrimitives = has_flag(p, "constrain-primitives");
    options.mValidationReport = has_flag(p, "validation-report");
    options.mValidationAcceptance = has_flag(p, "validation-acceptance");
    options.mKinematicSurfaces = has_flag(p, "kinematic-surfaces");
    const bool modes = options.mFreeformMode != meshioplusplus::FitCadFreeformMode::Legacy;
    static const char* const mode_names[] = {"legacy", "adaptive", "network", "auto"};
    meshioplusplus::FitCadResult r = meshioplusplus::fit_cad(mesh, p.positionals[1], options);
    const char* engine = r.mBackend == meshioplusplus::FitCadBackend::Native ? "native" : "occt";
    if (has_opt(p, "mesh-out"))
        write_mesh_cli(opt_value(p, "mesh-out"), r.mMesh, "");
    if (has_opt(p, "cad-json"))
        meshioplusplus::write_cad_json(opt_value(p, "cad-json"), r.mMesh, r.mBrep);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("valid", r.mValid);
        json.Field("backend", std::string(engine));
        json.Field("closed", r.mClosed);
        json.Field("tolerance", r.mTolerance);
        json.Field("volume", r.mVolume);
        json.Field("skin_volume", r.mSkinVolume);
        json.Field("volume_ratio", r.mVolumeRatio);
        json.Field("max_deviation", r.mMaxDeviation);
        json.Field("num_faces", r.mCounts.mNumFaces);
        json.Field("num_plane", r.mCounts.mNumPlane);
        json.Field("num_sphere", r.mCounts.mNumSphere);
        json.Field("num_cylinder", r.mCounts.mNumCylinder);
        json.Field("num_cone", r.mCounts.mNumCone);
        json.Field("num_torus", r.mCounts.mNumTorus);
        json.Field("num_faceted_faces", r.mCounts.mNumFacetedFaces);
        json.Field("num_patches", r.mCounts.mNumPatches);
        json.Field("num_demoted", r.mCounts.mNumDemoted);
        json.Field("num_exact_edges", r.mNumExactEdges);
        json.Field("num_approx_edges", r.mNumApproxEdges);
        json.Field("num_solids", r.mNumSolids);
        json.Field("num_bspline", r.mNumBspline);
        json.Field("num_split_patches", r.mNumSplitPatches);
        json.Field("num_fillet", r.mNumFillet);
        json.Field("num_helical", r.mNumHelical);
        json.Field("num_variable_fillet", r.mNumVariableFillet);
        json.Field("num_blend", r.mNumBlend);
        json.Field("num_rounded_thread", r.mNumRoundedThread);
        json.Field("num_vertex_blend", r.mNumVertexBlend);
        json.Field("num_chamfer", r.mNumChamfer);
        json.Field("num_conic_blend", r.mNumConicBlend);
        json.Field("num_tapered_thread", r.mNumTaperedThread);
        json.Field("num_variable_pitch_thread", r.mNumVariablePitchThread);
        // Only a run that refined reports it, so the shape is otherwise unchanged.
        if (r.mRefined) {
            json.Field("refined", true);
            json.Field("refine_iterations", r.mRefineIterations);
            json.Field("num_refine_splits", r.mNumRefineSplits);
            json.Field("num_refine_merges", r.mNumRefineMerges);
            json.Field("initial_explained_area_fraction", r.mInitialExplainedAreaFraction);
            json.Field("explained_area_fraction", r.mExplainedAreaFraction);
            json.Field("refinement_kept", r.mRefinementKept);
        }
        // Likewise each Phase 3 option reports only when it is set.
        if (options.mFreeformGeneral) {
            json.Field("num_freeform_general", r.mNumFreeformGeneral);
            json.Field("num_freeform_refinements", r.mNumFreeformRefinements);
            json.Field("avg_freeform_poles", r.mAvgFreeformPoles);
        }
        if (options.mExtendSurfaces)
            json.Field("num_extended_edges", r.mNumExtendedEdges);
        if (options.mSnapJunctions)
            json.Field("num_snapped_junctions", r.mNumSnappedJunctions);
        if (options.mFaceDeviation) {
            json.Field("hausdorff_max", r.mHausdorffMax);
            json.Field("hausdorff_rms", r.mHausdorffRms);
        }
        if (options.mConstrainPrimitives) {
            json.Field("num_constrained_primitives", r.mNumConstrainedPrimitives);
            json.Field("num_constraint_groups", r.mNumConstraintGroups);
        }
        if (options.mValidationReport) {
            json.Field("validation_reported", r.mValidationReported);
            json.Field("cad_to_mesh_max", r.mCadToMeshMax);
            json.Field("cad_to_mesh_p95", r.mCadToMeshP95);
            json.Field("cad_to_mesh_p99", r.mCadToMeshP99);
            json.Field("mesh_to_cad_max", r.mMeshToCadMax);
            json.Field("mesh_to_cad_p95", r.mMeshToCadP95);
            json.Field("mesh_to_cad_p99", r.mMeshToCadP99);
            json.Field("normal_deviation_max_deg", r.mNormalDeviationMaxDeg);
            json.Field("normal_deviation_p95_deg", r.mNormalDeviationP95Deg);
            json.Field("step_round_trip_checked", r.mStepRoundTripChecked);
            json.Field("step_round_trip_valid", r.mStepRoundTripValid);
            json.Field("step_round_trip_volume_ratio", r.mStepRoundTripVolumeRatio);
            json.Field("total_freeform_control_points", r.mTotalFreeformControlPoints);
        }
        if (options.mKinematicSurfaces) {
            json.Field("num_extrusion", r.mNumExtrusion);
            json.Field("num_revolution", r.mNumRevolution);
            json.Field("num_kinematic_helical", r.mNumKinematicHelical);
        }
        // The freeform modes report only outside the legacy mode.
        if (modes) {
            static const char* const param_names[] = {"none", "plane",      "cylinder",
                                                      "lscm", "mean_value", "square"};
            static const char* const reason_names[] = {"none",
                                                       "param_not_injective",
                                                       "hausdorff_exceeded",
                                                       "trim_failed",
                                                       "sew_failed",
                                                       "brep_check_failed",
                                                       "too_small",
                                                       "non_disc",
                                                       "kernel_mesh_coarse",
                                                       "budget_exceeded",
                                                       "other"};
            json.Field("freeform_mode",
                       std::string(mode_names[static_cast<int>(r.mFreeformMode) & 3]));
            json.Field("brep_checked", r.mBrepChecked);
            json.Field("num_freeform_adaptive", r.mNumFreeformAdaptive);
            json.Field("num_network_patches", r.mNumNetworkPatches);
            json.Field("num_network_edges", r.mNumNetworkEdges);
            json.Field("num_extraordinary_vertices", r.mNumExtraordinaryVertices);
            json.Field("num_resegmented", r.mNumResegmented);
            json.Field("num_escalations", r.mNumEscalations);
            json.Field("facet_area_fraction", r.mFacetAreaFraction);
            json.Field("max_g1_angle_deg", r.mMaxG1AngleDeg);
            json.Field("max_g1_angle_away_deg", r.mMaxG1AngleAwayDeg);
            json.Field("max_g1_angle_at_ev_deg", r.mMaxG1AngleAtEvDeg);
            json.Field("num_coupled_regions", r.mNumCoupledRegions);
            json.Field("max_freeform_distance", r.mMaxFreeformDistance);
            json.Field("rms_freeform_distance", r.mRmsFreeformDistance);
            json.Key("faces");
            json.BeginArray();
            for (const meshioplusplus::FitCadFaceRecord& f : r.mFaces) {
                json.BeginObject();
                json.Field("patch", f.mPatch);
                json.Field("face", f.mFace);
                json.Field("kind", f.mKind);
                json.Field("param_method", param_names[static_cast<int>(f.mParamMethod)]);
                json.Field("num_ctrl", f.mNumControl);
                json.Field("iterations", f.mIterations);
                json.Field("refinements", f.mRefinements);
                json.Field("max_dist", f.mMaxDist);
                json.Field("rms_dist", f.mRmsDist);
                json.Field("reverse_max_dist", f.mReverseMaxDist);
                json.Field("max_g1_angle_deg", f.mMaxG1AngleDeg);
                json.Field("escalation_steps", f.mEscalationSteps);
                json.Field("demotion_reason", reason_names[static_cast<int>(f.mDemotionReason)]);
                json.EndObject();
            }
            json.EndArray();
        }
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        std::cout << "to-cad (" << engine << "): " << r.mCounts.mNumFaces << " face(s) in "
                  << r.mNumSolids << " solid(s), " << (r.mValid ? "valid" : "NOT valid") << ", "
                  << (r.mClosed ? "closed" : "NOT closed") << "\n";
        std::cout << "  plane:     " << r.mCounts.mNumPlane << "\n";
        std::cout << "  sphere:    " << r.mCounts.mNumSphere << "\n";
        std::cout << "  cylinder:  " << r.mCounts.mNumCylinder << "\n";
        std::cout << "  cone:      " << r.mCounts.mNumCone << "\n";
        std::cout << "  torus:     " << r.mCounts.mNumTorus << "\n";
        std::cout << "  bspline:   " << r.mNumBspline;
        if (r.mNumSplitPatches > 0)
            std::cout << " (" << r.mNumSplitPatches << " split piece(s))";
        std::cout << "\n";
        std::cout << "  fillet:    " << r.mNumFillet;
        if (r.mNumVariableFillet > 0 || r.mNumBlend > 0)
            std::cout << " (" << r.mNumVariableFillet << " of varying radius, " << r.mNumBlend
                      << " blend(s))";
        if (r.mNumConicBlend > 0)
            std::cout << " (" << r.mNumConicBlend << " conic)";
        std::cout << "\n";
        std::cout << "  helical:   " << r.mNumHelical;
        if (r.mNumRoundedThread > 0)
            std::cout << " (" << r.mNumRoundedThread << " rounded)";
        if (r.mNumTaperedThread > 0 || r.mNumVariablePitchThread > 0)
            std::cout << " (" << r.mNumTaperedThread << " tapered, " << r.mNumVariablePitchThread
                      << " of varying pitch)";
        std::cout << "\n";
        std::cout << "  chamfer:   " << r.mNumChamfer << "\n";
        std::cout << "  vertex:    " << r.mNumVertexBlend << " vertex blend(s)\n";
        std::cout << "  facets:    " << r.mCounts.mNumFacetedFaces << "\n";
        std::cout << "  demoted:   " << r.mCounts.mNumDemoted << " patch(es)\n";
        if (r.mRefined)
            std::cout << "  refined: " << r.mNumRefineSplits << " split(s), " << r.mNumRefineMerges
                      << " merge(s) in " << r.mRefineIterations << " iteration(s); explained area "
                      << r.mInitialExplainedAreaFraction << " -> " << r.mExplainedAreaFraction
                      << (r.mRefinementKept ? "; refined patches kept" : "; original patches kept")
                      << "\n";
        if (options.mFreeformGeneral)
            std::cout << "  general freeform: " << r.mNumFreeformGeneral << " face(s), "
                      << r.mNumFreeformRefinements << " knot insertion round(s), "
                      << r.mAvgFreeformPoles << " pole(s) on average\n";
        if (options.mExtendSurfaces)
            std::cout << "  extended: " << r.mNumExtendedEdges << " surface(s)\n";
        if (options.mSnapJunctions)
            std::cout << "  snapped:  " << r.mNumSnappedJunctions << " junction(s)\n";
        if (options.mFaceDeviation)
            std::cout << "  face deviation: Hausdorff " << r.mHausdorffMax << ", RMS "
                      << r.mHausdorffRms << "\n";
        if (options.mConstrainPrimitives)
            std::cout << "  constrained: " << r.mNumConstrainedPrimitives << " primitive(s) in "
                      << r.mNumConstraintGroups << " group(s)\n";
        if (options.mValidationReport)
            std::cout << "  validation: CAD to mesh " << r.mCadToMeshMax << " (P95 "
                      << r.mCadToMeshP95 << "), mesh to CAD " << r.mMeshToCadMax << " (P95 "
                      << r.mMeshToCadP95 << "), normals " << r.mNormalDeviationMaxDeg
                      << " deg; STEP read back: "
                      << (r.mStepRoundTripChecked ? (r.mStepRoundTripValid ? "valid" : "NOT valid")
                                                  : "not checked")
                      << "\n";
        if (options.mKinematicSurfaces)
            std::cout << "  kinematic: " << r.mNumExtrusion << " extrusion(s), " << r.mNumRevolution
                      << " revolution(s), " << r.mNumKinematicHelical << " helical face(s)\n";
        if (modes)
            std::cout << "  freeform (" << mode_names[static_cast<int>(r.mFreeformMode) & 3]
                      << "): " << r.mNumFreeformAdaptive << " adaptive face(s), "
                      << r.mNumNetworkPatches << " network patch(es), " << r.mNumEscalations
                      << " escalation(s), facet area " << r.mFacetAreaFraction << "\n";
        std::cout << "  volume ratio " << r.mVolumeRatio << ", max deviation " << r.mMaxDeviation
                  << " (tolerance " << r.mTolerance << ")\n";
    }
    return r.mValid ? 0 : 2;
}

int cmd_region_adjacency(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs,
                       cli_specs({io_flag_specs(), {{"regions", {}, true}}, report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("region-adjacency requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    std::vector<meshioplusplus::RegionSelector> selectors;
    for (const std::string& value : opt_values(p, "regions")) {
        std::size_t start = 0;
        while (start <= value.size()) {
            const std::size_t comma = value.find(',', start);
            const std::string name = value.substr(start, comma - start);
            if (!name.empty()) {
                meshioplusplus::RegionSelector selector;
                selector.mName = name;
                selector.mKind = static_cast<std::int32_t>(meshioplusplus::RegionKind::Cell);
                selectors.push_back(std::move(selector));
            }
            if (comma == std::string::npos)
                break;
            start = comma + 1;
        }
    }
    const Mesh out = meshioplusplus::region_adjacency(mesh, selectors);
    write_mesh_cli(p.positionals[1], out, opt_value(p, "output-format"));
    std::int64_t facets = 0;
    double area = 0.0;
    for (std::size_t b = 0; b < out.NumCellBlocks(); ++b) {
        const NDArray& measures = out.CellData("interface:measure", b);
        facets += static_cast<std::int64_t>(out.Cells(b).NumCells());
        for (std::size_t i = 0; i < measures.Size(); ++i)
            area += meshioplusplus::detail::read_double(measures, i);
    }
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("facets", facets);
        json.Field("measure", area);
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        char measure[64];
        meshioplusplus::detail::snprintf_c(measure, sizeof(measure), "%g", area);
        std::cout << "region adjacency: " << facets << " shared facets, measure " << measure
                  << " written\n";
    }
    return 0;
}

void cli_json_side_entries(meshioplusplus::cli::JsonOut& rJson, const NDArray& rEntries) {
    rJson.BeginArray();
    const std::size_t count = rEntries.Shape().empty() ? 0 : rEntries.Shape()[0];
    for (std::size_t i = 0; i < count; ++i) {
        rJson.BeginArray();
        rJson.Int(meshioplusplus::detail::read_int(rEntries, 2 * i));
        rJson.Int(meshioplusplus::detail::read_int(rEntries, 2 * i + 1));
        rJson.EndArray();
    }
    rJson.EndArray();
}

int cmd_find_interface(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({input_flag_specs(),
                                         {{"format-b", {}, true},
                                          {"output-format", {"-o"}, true},
                                          {"region-a", {}, true},
                                          {"region-b", {}, true},
                                          {"mesh-b", {}, true},
                                          {"mode", {}, true},
                                          {"master", {}, true},
                                          {"gap-tolerance", {}, true},
                                          {"angle-tolerance", {}, true},
                                          {"overlap-tolerance", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("find-interface requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "region-a") || !has_opt(p, "region-b"))
        throw std::runtime_error("find-interface requires --region-a and --region-b");
    Mesh mesh_a = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const std::string mesh_b_path = opt_value(p, "mesh-b");
    Mesh mesh_b;
    if (!mesh_b_path.empty())
        mesh_b = read_mesh_cli(mesh_b_path, opt_value(p, "format-b"));
    meshioplusplus::RegionSelector region_a, region_b;
    region_a.mName = opt_value(p, "region-a");
    region_a.mKind = static_cast<std::int32_t>(meshioplusplus::RegionKind::Cell);
    region_b.mName = opt_value(p, "region-b");
    region_b.mKind = static_cast<std::int32_t>(meshioplusplus::RegionKind::Cell);
    meshioplusplus::FindInterfaceOptions options;
    const std::string mode = opt_value(p, "mode", "conforming");
    if (mode == "conforming")
        options.mMode = meshioplusplus::InterfaceMode::Conforming;
    else if (mode == "proximity")
        options.mMode = meshioplusplus::InterfaceMode::Proximity;
    else
        throw std::runtime_error("find-interface: --mode must be conforming or proximity");
    const std::string master = opt_value(p, "master", "a");
    if (master == "a")
        options.mMaster = meshioplusplus::InterfaceMaster::A;
    else if (master == "b")
        options.mMaster = meshioplusplus::InterfaceMaster::B;
    else
        throw std::runtime_error("find-interface: --master must be a or b");
    cli_opt_double(p, "gap-tolerance", options.mGapTolerance);
    cli_opt_double(p, "angle-tolerance", options.mAngleTolerance);
    cli_opt_double(p, "overlap-tolerance", options.mOverlapTolerance);
    auto result = mesh_b_path.empty()
                      ? meshioplusplus::find_interface(mesh_a, region_a, region_b, options)
                      : meshioplusplus::find_interface(mesh_a, region_a, mesh_b, region_b, options);
    write_mesh_cli(p.positionals[1], result.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_pairs", result.mReport.mNumPairs);
        json.Field("area", result.mReport.mArea);
        json.Field("max_gap", result.mReport.mMaxGap);
        json.Field("unmatched_a", result.mReport.mUnmatchedA);
        json.Field("unmatched_b", result.mReport.mUnmatchedB);
        json.Key("side_a");
        cli_json_side_entries(json, result.mSideA.mEntries);
        json.Key("side_b");
        cli_json_side_entries(json, result.mSideB.mEntries);
        json.EndObject();
    } else {
        char area[40], gap[40];
        meshioplusplus::detail::snprintf_c(area, sizeof(area), "%g", result.mReport.mArea);
        meshioplusplus::detail::snprintf_c(gap, sizeof(gap), "%g", result.mReport.mMaxGap);
        std::cout << "find interface: " << result.mReport.mNumPairs << " facet pair(s), area "
                  << area << ", max gap " << gap << " written\n";
    }
    return 0;
}

void cli_json_xyz(meshioplusplus::cli::JsonOut& rJson, const NDArray& rValues, std::size_t Row) {
    rJson.BeginArray();
    for (std::size_t d = 0; d < 3; ++d)
        rJson.Number(meshioplusplus::detail::read_double(rValues, 3 * Row + d));
    rJson.EndArray();
}

std::string cli_csv_number(double Value) {
    char buffer[48];
    meshioplusplus::detail::snprintf_c(buffer, sizeof(buffer), "%g", Value);
    return buffer;
}

void cli_contact_pairs_json(meshioplusplus::cli::JsonOut& rJson,
                            const meshioplusplus::ContactPairsResult& rResult) {
    const std::size_t count = rResult.mSlavePoint.Shape()[0];
    rJson.BeginObject();
    rJson.Field("num_pairs", count);
    rJson.Key("pairs");
    rJson.BeginArray();
    for (std::size_t i = 0; i < count; ++i) {
        rJson.BeginObject();
        rJson.Field("slave_point", meshioplusplus::detail::read_int(rResult.mSlavePoint, i));
        rJson.Field("master_cell", meshioplusplus::detail::read_int(rResult.mMasterCell, i));
        rJson.Field("master_facet", meshioplusplus::detail::read_int(rResult.mMasterFacet, i));
        rJson.Field("master_subfacet",
                    meshioplusplus::detail::read_int(rResult.mMasterSubfacet, i));
        rJson.Key("local_coordinates");
        cli_json_xyz(rJson, rResult.mLocalCoordinates, i);
        rJson.Key("closest_point");
        cli_json_xyz(rJson, rResult.mClosestPoint, i);
        rJson.Field("gap", meshioplusplus::detail::read_double(rResult.mGap, i));
        rJson.Key("normal");
        cli_json_xyz(rJson, rResult.mNormal, i);
        rJson.EndObject();
    }
    rJson.EndArray();
    rJson.Key("unmatched");
    rJson.BeginArray();
    for (std::size_t i = 0; i < rResult.mUnmatched.Size(); ++i)
        rJson.Int(meshioplusplus::detail::read_int(rResult.mUnmatched, i));
    rJson.EndArray();
    rJson.EndObject();
}

void cli_contact_pairs_csv(std::ostream& rStream, const meshioplusplus::ContactPairsResult& rResult,
                           bool Full) {
    if (Full)
        rStream
            << "slave_point,master_cell,master_facet,master_subfacet,u,v,w,x,y,z,gap,nx,ny,nz\n";
    else
        rStream << "slave_point,master_cell,master_facet,master_subfacet,gap\n";
    const std::size_t count = rResult.mSlavePoint.Shape()[0];
    for (std::size_t i = 0; i < count; ++i) {
        rStream << std::to_string(meshioplusplus::detail::read_int(rResult.mSlavePoint, i)) << ','
                << std::to_string(meshioplusplus::detail::read_int(rResult.mMasterCell, i)) << ','
                << std::to_string(meshioplusplus::detail::read_int(rResult.mMasterFacet, i)) << ','
                << std::to_string(meshioplusplus::detail::read_int(rResult.mMasterSubfacet, i));
        if (Full) {
            for (const NDArray* array : {&rResult.mLocalCoordinates, &rResult.mClosestPoint})
                for (std::size_t d = 0; d < 3; ++d)
                    rStream << ','
                            << cli_csv_number(
                                   meshioplusplus::detail::read_double(*array, 3 * i + d));
            rStream << ',' << cli_csv_number(meshioplusplus::detail::read_double(rResult.mGap, i));
            for (std::size_t d = 0; d < 3; ++d)
                rStream << ','
                        << cli_csv_number(
                               meshioplusplus::detail::read_double(rResult.mNormal, 3 * i + d));
        } else {
            rStream << ',' << cli_csv_number(meshioplusplus::detail::read_double(rResult.mGap, i));
        }
        rStream << '\n';
    }
}

int cmd_contact_pairs(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, {
                                  {"slave-region", {}, true},
                                  {"master-region", {}, true},
                                  {"slave-format", {}, true},
                                  {"master-format", {}, true},
                                  {"output", {"-o"}, true},
                                  {"tolerance", {}, true},
                                  {"require-complete", {}, false},
                                  {"json", {}, false},
                              });
    if (p.positionals.size() != 2)
        throw std::runtime_error("contact-pairs requires exactly SLAVE_FILE and MASTER_FILE");
    if (!has_opt(p, "slave-region") || !has_opt(p, "master-region"))
        throw std::runtime_error("contact-pairs requires --slave-region and --master-region");
    Mesh slave = read_mesh_cli(p.positionals[0], opt_value(p, "slave-format"));
    Mesh master = read_mesh_cli(p.positionals[1], opt_value(p, "master-format"));
    meshioplusplus::RegionSelector slave_region, master_region;
    slave_region.mName = opt_value(p, "slave-region");
    slave_region.mKind = static_cast<std::int32_t>(meshioplusplus::RegionKind::Point);
    master_region.mName = opt_value(p, "master-region");
    master_region.mKind = static_cast<std::int32_t>(meshioplusplus::RegionKind::Cell);
    meshioplusplus::ContactPairsOptions options;
    cli_opt_double(p, "tolerance", options.mTolerance);
    options.mRequireComplete = has_flag(p, "require-complete");
    const auto result =
        meshioplusplus::contact_pairs(slave, slave_region, master, master_region, options);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        cli_contact_pairs_json(json, result);
        return 0;
    }
    const std::string output = opt_value(p, "output");
    if (output.empty()) {
        cli_contact_pairs_csv(std::cout, result, false);
    } else {
        auto file = meshioplusplus::detail::make_classic_ofstream(output);
        if (!file)
            throw WriteError("meshio++: contact-pairs: cannot open output '" + output + "'");
        cli_contact_pairs_csv(file, result, true);
    }
    return 0;
}

int cmd_split_interface(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"side-region", {}, true},
                                          {"side-entries", {}, true},
                                          {"add-cohesive", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("split-interface requires exactly INFILE and OUTFILE");
    if (has_opt(p, "side-region") == has_opt(p, "side-entries"))
        throw std::runtime_error(
            "split-interface requires exactly one of --side-region and --side-entries");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::RegionSelector side;
    side.mKind = static_cast<std::int32_t>(meshioplusplus::RegionKind::Side);
    if (has_opt(p, "side-entries")) {
        const std::string& text = opt_value(p, "side-entries");
        std::vector<std::int64_t> values;
        std::size_t pos = 0;
        auto skip_space = [&]() {
            while (pos < text.size() && std::isspace(static_cast<unsigned char>(text[pos])))
                ++pos;
        };
        auto expect = [&](char c) {
            skip_space();
            if (pos >= text.size() || text[pos] != c)
                throw std::runtime_error(
                    "split-interface: --side-entries must be a JSON list of [cell, facet] pairs");
            ++pos;
        };
        auto integer = [&]() {
            skip_space();
            const std::size_t start = pos;
            if (pos < text.size() && (text[pos] == '-' || text[pos] == '+'))
                ++pos;
            const std::size_t digits = pos;
            while (pos < text.size() && text[pos] >= '0' && text[pos] <= '9')
                ++pos;
            if (digits == pos)
                throw std::runtime_error(
                    "split-interface: --side-entries contains a non-integer entry");
            return std::stoll(text.substr(start, pos - start));
        };
        expect('[');
        skip_space();
        if (pos < text.size() && text[pos] != ']') {
            while (true) {
                expect('[');
                values.push_back(integer());
                expect(',');
                values.push_back(integer());
                expect(']');
                skip_space();
                if (pos < text.size() && text[pos] == ',') {
                    ++pos;
                    continue;
                }
                break;
            }
        }
        expect(']');
        skip_space();
        if (pos != text.size())
            throw std::runtime_error("split-interface: trailing text in --side-entries");
        Mesh with_side = meshioplusplus::detail::clone_mesh(mesh);
        NDArray entries = NDArray::Uninit(DType::Int64, {values.size() / 2, 2});
        std::copy(values.begin(), values.end(), entries.As<std::int64_t>());
        with_side.AddRegion(meshioplusplus::Region(
            "cli:interface", meshioplusplus::RegionKind::Side, std::move(entries)));
        mesh = std::move(with_side);
        side.mName = "cli:interface";
    } else {
        side.mName = opt_value(p, "side-region");
    }
    meshioplusplus::SplitInterfaceOptions options;
    options.mAddCohesive = has_flag(p, "add-cohesive");
    const auto result = meshioplusplus::split_interface(mesh, side, options);
    write_mesh_cli(p.positionals[1], result.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_duplicated_points", result.mNumDuplicatedPoints);
        json.Field("num_cohesive_cells", result.mNumCohesiveCells);
        json.EndObject();
    } else {
        std::cout << "split interface: duplicated " << result.mNumDuplicatedPoints
                  << " point(s), added " << result.mNumCohesiveCells << " cohesive cell(s)\n";
    }
    return 0;
}

int cmd_hausdorff(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, {
                                  {"input-format-a", {}, true},
                                  {"input-format-b", {}, true},
                                  {"region-a", {}, true},
                                  {"region-b", {}, true},
                                  {"face-samples", {}, true},
                                  {"max", {}, true},
                                  {"json", {}, false},
                              });
    if (p.positionals.size() != 2)
        throw std::runtime_error("hausdorff requires exactly INFILE_A and INFILE_B");
    Mesh a = read_mesh_cli(p.positionals[0], opt_value(p, "input-format-a"));
    Mesh b = read_mesh_cli(p.positionals[1], opt_value(p, "input-format-b"));
    meshioplusplus::HausdorffOptions options;
    options.mRegionA = opt_value(p, "region-a");
    options.mRegionB = opt_value(p, "region-b");
    cli_opt_int64(p, "face-samples", options.mFaceSamples);
    const meshioplusplus::HausdorffResult r = meshioplusplus::hausdorff_distance(a, b, options);
    const bool has_max = has_opt(p, "max");
    const double limit = has_max ? meshioplusplus::detail::stod_c(opt_value(p, "max")) : 0.0;
    const bool failed = has_max && r.mDistance > limit;
    // "%.9g" / "%g", the Python CLI's own formats.
    auto g = [](double v) {
        char buf[32];
        meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.9g", v);
        return std::string(buf);
    };
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("distance", r.mDistance);
        json.Field("a_to_b", r.mAtoB);
        json.Field("b_to_a", r.mBtoA);
        json.Field("mean_a_to_b", r.mMeanAtoB);
        json.Field("rms_a_to_b", r.mRmsAtoB);
        json.Field("mean_b_to_a", r.mMeanBtoA);
        json.Field("rms_b_to_a", r.mRmsBtoA);
        json.Field("num_samples_a", r.mNumSamplesA);
        json.Field("num_samples_b", r.mNumSamplesB);
        json.Key("worst_point_a");
        json.BeginArray();
        for (double v : r.mWorstPointA)
            json.Number(v);
        json.EndArray();
        json.Key("worst_point_b");
        json.BeginArray();
        for (double v : r.mWorstPointB)
            json.Number(v);
        json.EndArray();
        if (has_max) {
            json.Field("max", limit);
            json.Field("passed", !failed);
        }
        json.EndObject();
    } else {
        std::cout << "Hausdorff distance: " << g(r.mDistance) << "\n";
        std::cout << "  A -> B: max " << g(r.mAtoB) << ", mean " << g(r.mMeanAtoB) << ", rms "
                  << g(r.mRmsAtoB) << " (" << r.mNumSamplesA << " samples)\n";
        std::cout << "  B -> A: max " << g(r.mBtoA) << ", mean " << g(r.mMeanBtoA) << ", rms "
                  << g(r.mRmsBtoA) << " (" << r.mNumSamplesB << " samples)\n";
        if (has_max) {
            char lim[32];
            meshioplusplus::detail::snprintf_c(lim, sizeof(lim), "%g", limit);
            std::cout << "  " << (failed ? "FAIL" : "pass") << ": limit " << lim << "\n";
        }
    }
    return failed ? 1 : 0;
}

// Comma-separated numbers, exactly `Count` of them (any count when 0).
std::vector<double> cli_numbers(const std::string& rText, std::size_t Count, const char* pFlag) {
    std::vector<double> out;
    std::size_t start = 0;
    while (true) {
        const auto comma = rText.find(',', start);
        out.push_back(meshioplusplus::detail::stod_c(rText.substr(start, comma - start)));
        if (comma == std::string::npos)
            break;
        start = comma + 1;
    }
    if (Count != 0 && out.size() != Count)
        throw std::runtime_error(std::string("periodic: ") + pFlag + " expects " +
                                 std::to_string(Count) + " numbers, got " +
                                 std::to_string(out.size()));
    return out;
}

// metric: intersect, normalise, clamp and grade metric fields. See
// operations/metric.hpp.
int cmd_metric(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"arrays", {}, true},
                                          {"output", {}, true},
                                          {"target-vertices", {}, true},
                                          {"norm", {}, true},
                                          {"hmin", {}, true},
                                          {"hmax", {}, true},
                                          {"gradation", {}, true},
                                          {"max-sweeps", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("metric requires INFILE OUTFILE");
    meshioplusplus::PrepareMetricOptions o;
    {
        auto in = meshioplusplus::detail::make_classic_istringstream(opt_value(p, "arrays"));
        std::string name;
        while (std::getline(in, name, ','))
            if (!name.empty())
                o.mArrays.push_back(name);
    }
    cli_opt_string(p, "output", o.mOutput);
    const auto number = [&](const char* pName, double& rOut) {
        if (has_opt(p, pName))
            rOut = meshioplusplus::detail::stod_c(opt_value(p, pName));
    };
    number("target-vertices", o.mTargetVertices);
    number("norm", o.mNorm);
    number("hmin", o.mHmin);
    number("hmax", o.mHmax);
    number("gradation", o.mGradation);
    cli_opt_int64(p, "max-sweeps", o.mMaxSweeps);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::PrepareMetricResult r = meshioplusplus::prepare_metric(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("complexity_before", r.mComplexityBefore);
        json.Field("complexity_after", r.mComplexityAfter);
        json.Field("num_graded", r.mNumGraded);
        json.Field("sweeps", r.mSweeps);
        json.EndObject();
        return 0;
    }
    char buf[96];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.6g -> %.6g", r.mComplexityBefore,
                                       r.mComplexityAfter);
    std::cout << "metric complexity " << buf << "; " << r.mNumGraded << " point(s) graded\n";
    return 0;
}

// untangle: move nodes until no tetrahedron or hexahedron corner is inverted.
// See operations/untangle.hpp.
int cmd_untangle(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"no-fix-boundary", {}, false},
                                          {"rings", {}, true},
                                          {"smooth", {}, false},
                                          {"max-sweeps", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("untangle requires INFILE OUTFILE");
    meshioplusplus::UntangleOptions o;
    o.mFixBoundary = !has_flag(p, "no-fix-boundary");
    o.mSmooth = has_flag(p, "smooth");
    cli_opt_int64(p, "rings", o.mRings);
    cli_opt_int64(p, "max-sweeps", o.mMaxSweeps);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::UntangleResult r = meshioplusplus::untangle(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_inverted_before", r.mNumInvertedBefore);
        json.Field("num_inverted_after", r.mNumInvertedAfter);
        json.Field("min_quality_before", r.mMinQualityBefore);
        json.Field("min_quality_after", r.mMinQualityAfter);
        json.Field("sweeps", r.mSweeps);
        json.Field("moves", r.mMoves);
        json.Field("num_quadratic_checked", r.mNumQuadraticChecked);
        json.Field("num_quadratic_invalid", r.mNumQuadraticInvalid);
        json.EndObject();
        return 0;
    }
    char buf[96];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.4g -> %.4g", r.mMinQualityBefore,
                                       r.mMinQualityAfter);
    std::cout << "inverted cells " << r.mNumInvertedBefore << " -> " << r.mNumInvertedAfter
              << "; least corner scaled Jacobian " << buf << " (" << r.mSweeps << " sweep(s))\n";
    if (r.mNumQuadraticChecked > 0)
        std::cout << "quadratic cells " << r.mNumQuadraticChecked << " checked, "
                  << r.mNumQuadraticInvalid << " invalid (not moved)\n";
    return 0;
}

// morph: move the boundary (or chosen points) by a displacement, harmonically
// extended into the mesh. See operations/morph.hpp.
int cmd_morph(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"array", {}, true},
                                          {"no-fix-boundary", {}, false},
                                          {"constrained-array", {}, true},
                                          {"stiffening", {}, true},
                                          {"steps", {}, true},
                                          {"allow-inverted", {}, false},
                                          {"tolerance", {}, true},
                                          {"max-iterations", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("morph requires INFILE OUTFILE");
    meshioplusplus::MorphOptions o;
    o.mArray = opt_value(p, "array");
    o.mFixBoundary = !has_flag(p, "no-fix-boundary");
    o.mConstrainedArray = opt_value(p, "constrained-array");
    cli_opt_double(p, "stiffening", o.mStiffening);
    cli_opt_int64(p, "steps", o.mSteps);
    o.mAllowInverted = has_flag(p, "allow-inverted");
    cli_opt_double(p, "tolerance", o.mTolerance);
    cli_opt_int64(p, "max-iterations", o.mMaxIterations);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::MorphResult r = meshioplusplus::morph(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_constrained", r.mNumConstrained);
        json.Field("num_free", r.mNumFree);
        json.Field("num_inverted", r.mNumInverted);
        json.Field("iterations", r.mIterations);
        json.Field("max_displacement", r.mMaxDisplacement);
        json.Field("converged", r.mConverged);
        json.EndObject();
        return 0;
    }
    char buf[64];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.9g", r.mMaxDisplacement);
    std::cout << "morphed: " << r.mNumConstrained << " constrained, " << r.mNumFree
              << " free point(s); largest displacement " << buf;
    if (r.mNumInverted > 0)
        std::cout << "; " << r.mNumInverted << " inverted cell(s)";
    std::cout << "\n";
    return 0;
}

// deform-arap: some points moved, the rest following as rigidly as it can. See
// operations/deform_arap.hpp.
int cmd_deform_arap(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"handle-array", {}, true},
                                          {"handles", {}, true},
                                          {"fixed-region", {}, true},
                                          {"fixed-points", {}, true},
                                          {"max-iterations", {}, true},
                                          {"tolerance", {}, true},
                                          {"spokes-only", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("deform-arap requires INFILE OUTFILE");
    meshioplusplus::ArapOptions o;
    o.mHandleArray = opt_value(p, "handle-array");
    if (has_opt(p, "handles")) {
        // "ID,x,y,z;ID,x,y,z": one point and where it goes per semicolon.
        auto in = meshioplusplus::detail::make_classic_istringstream(opt_value(p, "handles"));
        std::string item;
        while (std::getline(in, item, ';')) {
            if (item.find_first_not_of(" \t") == std::string::npos)
                continue;
            std::vector<double> v = parse_doubles(item);
            if (v.size() == 3)
                v.push_back(0.0);
            if (v.size() != 4 || v[0] != std::floor(v[0]))
                throw std::runtime_error("deform-arap: --handles expects ID,x,y,z;ID,x,y,z");
            o.mHandlePoints.push_back(static_cast<std::int64_t>(v[0]));
            o.mHandlePositions.insert(o.mHandlePositions.end(), v.begin() + 1, v.end());
        }
    }
    o.mFixedRegion = opt_value(p, "fixed-region");
    if (has_opt(p, "fixed-points"))
        for (const double v : parse_doubles(opt_value(p, "fixed-points"))) {
            if (v != std::floor(v))
                throw std::runtime_error(
                    "deform-arap: --fixed-points expects comma-separated integers");
            o.mFixedPoints.push_back(static_cast<std::int64_t>(v));
        }
    cli_opt_int64(p, "max-iterations", o.mMaxIterations);
    cli_opt_double(p, "tolerance", o.mTolerance);
    o.mSpokesAndRims = !has_flag(p, "spokes-only");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const meshioplusplus::ArapResult r = meshioplusplus::deform_arap(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_nodes_moved", r.mNumNodesMoved);
        json.Field("max_displacement", r.mMaxDisplacement);
        json.Field("num_inverted", r.mNumInverted);
        json.Field("num_handles", r.mNumHandles);
        json.Field("num_fixed", r.mNumFixed);
        json.Field("num_free", r.mNumFree);
        json.Field("iterations", r.mIterations);
        json.Field("converged", r.mConverged);
        json.Field("energy", r.mEnergy);
        json.EndObject();
        return 0;
    }
    char buf[64];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.6g", r.mMaxDisplacement);
    std::cout << "deformed: " << r.mNumHandles << " handle(s), " << r.mNumFixed << " held, "
              << r.mNumFree << " free point(s); largest displacement " << buf << " in "
              << r.mIterations << " step(s)" << (r.mConverged ? "" : ", not converged");
    if (r.mNumInverted > 0)
        std::cout << "; " << r.mNumInverted << " inverted cell(s)";
    std::cout << "\n";
    return 0;
}

// deform-cage: a mesh carried along from a cage to its deformed twin. See
// operations/deform_cage.hpp.
int cmd_deform_cage(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({io_flag_specs(), {{"coordinates", {}, true}, {"json", {}, false}}}));
    if (p.positionals.size() != 4)
        throw std::runtime_error("deform-cage requires INFILE CAGE CAGE_DEFORMED OUTFILE");
    meshioplusplus::CageOptions o;
    if (has_opt(p, "coordinates"))
        o.mCoordinates = meshioplusplus::cage_coordinates_from_name(opt_value(p, "coordinates"));
    const Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const Mesh cage = read_mesh_cli(p.positionals[1], "");
    const Mesh deformed = read_mesh_cli(p.positionals[2], "");
    const meshioplusplus::CageResult r = meshioplusplus::deform_cage(mesh, cage, deformed, o);
    write_mesh_cli(p.positionals[3], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[3]);
        json.Field("num_nodes_moved", r.mNumNodesMoved);
        json.Field("max_displacement", r.mMaxDisplacement);
        json.Field("num_inverted", r.mNumInverted);
        json.Field("num_outside", r.mNumOutside);
        json.EndObject();
        return 0;
    }
    char buf[64];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.6g", r.mMaxDisplacement);
    std::cout << r.mNumNodesMoved << " point(s) moved, the farthest by " << buf;
    if (r.mNumOutside > 0)
        std::cout << "; " << r.mNumOutside << " outside the cage";
    if (r.mNumInverted > 0)
        std::cout << "; " << r.mNumInverted << " inverted cell(s)";
    std::cout << "\n";
    return 0;
}

}  // namespace meshioplusplus::cli_verbs
