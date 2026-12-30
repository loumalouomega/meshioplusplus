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

int cmd_boundary_layer(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"first-height", {}, true},
                                          {"num-layers", {}, true},
                                          {"growth", {}, true},
                                          {"reverse", {}, false},
                                          {"collision-fraction", {}, true},
                                          {"smooth", {}, true},
                                          {"max-shrink", {}, true},
                                          {"collapse", {}, true},
                                          {"normal-smooth", {}, true},
                                          {"no-front-check", {}, false}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("boundary-layer requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "first-height"))
        throw std::runtime_error("boundary-layer requires --first-height H");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::BoundaryLayerOptions o;
    o.mFirstHeight = meshioplusplus::detail::stod_c(opt_value(p, "first-height"));
    cli_opt_int(p, "num-layers", o.mNumLayers);
    cli_opt_double(p, "growth", o.mGrowth);
    o.mReverse = has_flag(p, "reverse");
    cli_opt_double(p, "collision-fraction", o.mCollisionFraction);
    cli_opt_int(p, "smooth", o.mSmoothIterations);
    cli_opt_int(p, "max-shrink", o.mMaxShrink);
    if (has_opt(p, "collapse")) {
        const std::string c = opt_value(p, "collapse");
        if (c == "points")
            o.mCollapse = meshioplusplus::BoundaryLayerCollapse::Points;
        else if (c == "layers")
            o.mCollapse = meshioplusplus::BoundaryLayerCollapse::Layers;
        else
            throw std::runtime_error("boundary-layer: --collapse must be points or layers, not '" +
                                     c + "'");
    }
    cli_opt_int(p, "normal-smooth", o.mNormalSmoothIterations);
    o.mFrontCheck = !has_flag(p, "no-front-check");
    auto r = meshioplusplus::boundary_layer(mesh, o);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_cells", r.mNumCells);
        json.Field("num_wedges", r.mNumWedges);
        json.Field("num_hexahedra", r.mNumHexahedra);
        json.Field("num_pyramids", r.mNumPyramids);
        json.Field("num_tetrahedra", r.mNumTetrahedra);
        json.Field("num_shrunk", r.mNumShrunk);
        json.Field("num_collapsed", r.mNumCollapsed);
        json.Field("num_not_visible", r.mNumNotVisible);
        json.Field("num_fewer_layers", r.mNumFewerLayers);
        json.Field("num_front_crossings", r.mNumFrontCrossings);
        json.Field("min_scaled_jacobian", r.mMinScaledJacobian);
        json.Field("min_thickness", r.mMinThickness);
        json.Field("max_thickness", r.mMaxThickness);
        json.Field("cap_closed", r.mCapClosed);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        std::cout << "\n";
    } else if (!has_flag(p, "quiet")) {
        char sj[32], t0[32], t1[32];
        meshioplusplus::detail::snprintf_c(sj, sizeof(sj), "%.3f", r.mMinScaledJacobian);
        meshioplusplus::detail::snprintf_c(t0, sizeof(t0), "%.6g", r.mMinThickness);
        meshioplusplus::detail::snprintf_c(t1, sizeof(t1), "%.6g", r.mMaxThickness);
        std::cout << r.mNumCells << " cells (" << r.mNumWedges << " wedges, " << r.mNumHexahedra
                  << " hexahedra, " << r.mNumPyramids << " pyramids, " << r.mNumTetrahedra
                  << " tetrahedra), least scaled Jacobian " << sj << "; thickness " << t0 << " to "
                  << t1 << ", " << r.mNumShrunk << " points thinner, " << r.mNumCollapsed
                  << " collapsed, " << r.mNumFewerLayers << " with fewer layers; "
                  << r.mNumFrontCrossings << " front crossings; cap "
                  << (r.mCapClosed ? "closed" : "open") << "\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

// The --name=x,y,z vector of a sweep or mirror verb, or its default.
std::array<double, 3> cli_vec3(const cli_parsed& rP, const char* pName, const char* pVerb,
                               const std::array<double, 3>& rDefault) {
    if (!has_opt(rP, pName))
        return rDefault;
    const auto v = parse_doubles(opt_value(rP, pName));
    if (v.size() != 3)
        throw std::runtime_error(std::string(pVerb) + ": --" + pName + " expects 'x,y,z'");
    return {v[0], v[1], v[2]};
}

void cli_sweep_report(const meshioplusplus::SweepResult& rR, const cli_parsed& rP, bool Revolve) {
    if (has_flag(rP, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_cells", rR.mNumCells);
        json.Field("num_hexahedra", rR.mNumHexahedra);
        json.Field("num_wedges", rR.mNumWedges);
        json.Field("num_pyramids", rR.mNumPyramids);
        json.Field("num_tetrahedra", rR.mNumTetrahedra);
        json.Field("num_quads", rR.mNumQuads);
        json.Field("num_triangles", rR.mNumTriangles);
        json.Field("num_flipped", rR.mNumFlipped);
        if (Revolve)
            json.Field("num_on_axis", rR.mNumOnAxis);
        json.Field("min_scaled_jacobian", rR.mMinScaledJacobian);
        if (Revolve)
            json.Field("full", rR.mFull);
        cli_names_json(json, "warnings", rR.mWarnings);
        json.EndObject();
        std::cout << "\n";
    } else if (!has_flag(rP, "quiet")) {
        char sj[32];
        meshioplusplus::detail::snprintf_c(sj, sizeof(sj), "%.3f", rR.mMinScaledJacobian);
        std::cout << rR.mNumCells << " cells (" << rR.mNumHexahedra << " hexahedra, "
                  << rR.mNumWedges << " wedges, " << rR.mNumPyramids << " pyramids, "
                  << rR.mNumTetrahedra << " tetrahedra, " << rR.mNumQuads << " quads, "
                  << rR.mNumTriangles << " triangles), " << rR.mNumFlipped
                  << " profile cells turned";
        if (Revolve)
            std::cout << ", " << rR.mNumOnAxis << " points on the axis"
                      << (rR.mFull ? ", a full turn" : "");
        std::cout << "; least scaled Jacobian " << sj << "\n";
        cli_print_warnings(std::cerr, "warning: ", rR.mWarnings);
    }
}

int cmd_extrude(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"direction", {}, true},
                                          {"num-layers", {}, true},
                                          {"ratio", {}, true},
                                          {"offsets", {}, true},
                                          {"record-layers", {}, false},
                                          {"max-cells", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("extrude requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::ExtrudeOptions o;
    o.mDirection = cli_vec3(p, "direction", "extrude", o.mDirection);
    cli_opt_int(p, "num-layers", o.mNumLayers);
    cli_opt_double(p, "ratio", o.mRatio);
    if (has_opt(p, "offsets"))
        o.mOffsets = parse_doubles(opt_value(p, "offsets"));
    o.mRecordLayers = has_flag(p, "record-layers");
    cli_opt_int64(p, "max-cells", o.mMaxCells);
    auto r = meshioplusplus::extrude(mesh, o);
    cli_sweep_report(r, p, false);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_revolve(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"axis", {}, true},
                                          {"axis-point", {}, true},
                                          {"angle", {}, true},
                                          {"num-layers", {}, true},
                                          {"tolerance", {}, true},
                                          {"record-layers", {}, false},
                                          {"max-cells", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("revolve requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::RevolveOptions o;
    o.mAxis = cli_vec3(p, "axis", "revolve", o.mAxis);
    o.mAxisPoint = cli_vec3(p, "axis-point", "revolve", o.mAxisPoint);
    cli_opt_double(p, "angle", o.mAngle);
    cli_opt_int(p, "num-layers", o.mNumLayers);
    cli_opt_double(p, "tolerance", o.mTolerance);
    o.mRecordLayers = has_flag(p, "record-layers");
    cli_opt_int64(p, "max-cells", o.mMaxCells);
    auto r = meshioplusplus::revolve(mesh, o);
    cli_sweep_report(r, p, true);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_mirror(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"origin", {}, true},
                                          {"normal", {}, true},
                                          {"keep-original", {}, false},
                                          {"no-weld", {}, false},
                                          {"tolerance", {}, true},
                                          {"reflect-data", {}, false},
                                          {"plane", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("mirror requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::MirrorOptions o;
    o.mOrigin = cli_vec3(p, "origin", "mirror", o.mOrigin);
    o.mNormal = cli_vec3(p, "normal", "mirror", o.mNormal);
    std::optional<meshioplusplus::SymmetryPlaneResult> plane;
    if (has_opt(p, "plane")) {
        if (opt_value(p, "plane") != "auto")
            throw std::runtime_error("mirror: --plane takes 'auto'");
        plane = meshioplusplus::find_symmetry_plane(mesh);
        o.mOrigin = plane->mOrigin;
        o.mNormal = plane->mNormal;
    }
    o.mKeepOriginal = has_flag(p, "keep-original");
    o.mWeld = !has_flag(p, "no-weld");
    cli_opt_double(p, "tolerance", o.mTolerance);
    o.mReflectVectorData = has_flag(p, "reflect-data");
    auto r = meshioplusplus::mirror(mesh, o);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_flipped_cells", r.mNumFlippedCells);
        json.Field("num_points_on_plane", r.mNumPointsOnPlane);
        json.Field("num_dropped_cells", r.mNumDroppedCells);
        json.Field("num_dropped_sides", r.mNumDroppedSides);
        cli_names_json(json, "warnings", r.mWarnings);
        if (plane) {
            json.Key("plane");
            cli_symmetry_json(json, *plane);
        }
        json.EndObject();
        std::cout << "\n";
    } else if (!has_flag(p, "quiet")) {
        std::cout << r.mNumFlippedCells << " cells reflected, " << r.mNumPointsOnPlane
                  << " points on the plane, " << r.mNumDroppedCells << " cells and "
                  << r.mNumDroppedSides << " side entries dropped\n";
        cli_print_warnings(std::cerr, "warning: ", r.mWarnings);
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_tetrahedralize(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"backend", {}, true},
                                          {"max-size", {}, true},
                                          {"max-volume", {}, true},
                                          {"grading", {}, true},
                                          {"optimize-steps", {}, true},
                                          {"max-cells", {}, true},
                                          {"face-array", {}, true},
                                          {"post-optimize", {}, false},
                                          {"strict-boundary", {}, false},
                                          {"resolve-intersections", {}, false},
                                          {"split-surface", {}, false}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("tetrahedralize requires exactly INFILE and OUTFILE");
    meshioplusplus::TetrahedralizeOptions o;
    if (has_opt(p, "backend")) {
        const std::string b = opt_value(p, "backend");
        if (b == "auto")
            o.mBackend = meshioplusplus::TetrahedralizeBackend::Auto;
        else if (b == "netgen")
            o.mBackend = meshioplusplus::TetrahedralizeBackend::Netgen;
        else if (b == "octree")
            o.mBackend = meshioplusplus::TetrahedralizeBackend::Octree;
        else if (!b.empty()) {
            // A named mesher (roadmap 7.7.2): the installed tetgen or gmsh,
            // a plugin's; an unknown name is refused listing the others.
            o.mBackend = meshioplusplus::TetrahedralizeBackend::Named;
            o.mProvider = b;
        } else
            throw std::runtime_error("tetrahedralize: --backend needs a name");
    }
    cli_opt_double(p, "max-size", o.mMaxSize);
    cli_opt_double(p, "max-volume", o.mMaxVolume);
    cli_opt_double(p, "grading", o.mGrading);
    cli_opt_int(p, "optimize-steps", o.mOptimizeSteps);
    cli_opt_int64(p, "max-cells", o.mMaxCells);
    cli_opt_string(p, "face-array", o.mFaceArray);
    o.mPostOptimize = has_flag(p, "post-optimize");
    o.mStrictBoundary = has_flag(p, "strict-boundary");
    o.mResolveIntersections = has_flag(p, "resolve-intersections");
    o.mSplitSurface = has_flag(p, "split-surface");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    auto r = meshioplusplus::tetrahedralize(mesh, o);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_tetrahedra", r.mNumTetrahedra);
        json.Field("num_points", r.mNumPoints);
        json.Field("num_new_points", r.mNumNewPoints);
        json.Field("num_regions", r.mNumRegions);
        json.Field("num_boundary_triangles", r.mNumBoundaryTriangles);
        json.Field("num_boundary_points_added", r.mNumBoundaryPointsAdded);
        json.Field("boundary_preserved", r.mBoundaryPreserved);
        json.Field("boundary_subdivided", r.mBoundarySubdivided);
        json.Field("surface_changed", r.mSurfaceChanged);
        json.Field("num_intersections_resolved", r.mNumIntersectionsResolved);
        json.Field("surface_deviation", r.mSurfaceDeviation);
        json.Field("num_flat_tetrahedra", r.mNumFlatTetrahedra);
        json.Field("num_forced_flat_tetrahedra", r.mNumForcedFlatTetrahedra);
        json.Field("hausdorff_to_surface", r.mHausdorffToSurface);
        json.Field("min_dihedral_deg", r.mMinDihedralDeg);
        json.Field("max_dihedral_deg", r.mMaxDihedralDeg);
        json.Field("volume", r.mVolume);
        json.Field("backend", r.mBackend);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        std::cout << "\n";
    } else if (!has_flag(p, "quiet")) {
        char d0[32], d1[32], vol[32];
        meshioplusplus::detail::snprintf_c(d0, sizeof(d0), "%.2f", r.mMinDihedralDeg);
        meshioplusplus::detail::snprintf_c(d1, sizeof(d1), "%.2f", r.mMaxDihedralDeg);
        meshioplusplus::detail::snprintf_c(vol, sizeof(vol), "%.6g", r.mVolume);
        std::cout << r.mNumTetrahedra << " tetrahedra in " << r.mNumRegions << " region(s), "
                  << r.mNumNewPoints << " new points (" << r.mNumPoints << " in all); dihedral "
                  << d0 << " to " << d1 << " deg, volume " << vol << "; " << r.mBackend
                  << ", boundary " << (r.mBoundaryPreserved ? "preserved" : "NOT preserved") << " ("
                  << r.mNumBoundaryTriangles << " triangles)\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_remesh_quads(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"faces", {"-f"}, true},
                                          {"backend", {}, true},
                                          {"sharp", {}, false},
                                          {"no-boundary", {}, false},
                                          {"adaptive", {}, false},
                                          {"dominant", {}, false},
                                          {"seed", {}, true},
                                          {"max-cells", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("remesh-quads requires exactly INFILE and OUTFILE");
    meshioplusplus::RemeshQuadsOptions o;
    cli_opt_int64(p, "faces", o.mTargetFaces);
    cli_opt_string(p, "backend", o.mBackend);
    o.mSharp = has_flag(p, "sharp");
    o.mBoundary = !has_flag(p, "no-boundary");
    o.mAdaptive = has_flag(p, "adaptive");
    o.mDominant = has_flag(p, "dominant");
    cli_opt_int(p, "seed", o.mSeed);
    cli_opt_int64(p, "max-cells", o.mMaxCells);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    auto r = meshioplusplus::remesh_quads(mesh, o);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_quads", r.mNumQuads);
        json.Field("num_triangles", r.mNumTriangles);
        json.Field("num_points", r.mNumPoints);
        json.Field("min_scaled_jacobian", r.mMinScaledJacobian);
        json.Field("mean_scaled_jacobian", r.mMeanScaledJacobian);
        json.Field("hausdorff_to_surface", r.mHausdorffToSurface);
        json.Field("backend", r.mBackend);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        std::cout << "\n";
    } else if (!has_flag(p, "quiet")) {
        char j0[32], j1[32], h[32];
        meshioplusplus::detail::snprintf_c(j0, sizeof(j0), "%.3f", r.mMinScaledJacobian);
        meshioplusplus::detail::snprintf_c(j1, sizeof(j1), "%.3f", r.mMeanScaledJacobian);
        meshioplusplus::detail::snprintf_c(h, sizeof(h), "%.6g", r.mHausdorffToSurface);
        std::cout << r.mNumQuads << " quads, " << r.mNumTriangles << " triangles, " << r.mNumPoints
                  << " points; scaled Jacobian " << j0 << " (mean " << j1 << "), " << h
                  << " from the surface; " << r.mBackend << "\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_cut(const std::vector<std::string>& rArgs, bool Quadrature) {
    const char* p_name = Quadrature ? "cut-quadrature" : "cut";
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"level-set", {"-l"}, true},
                                          {"plane", {}, true},
                                          {"selection", {"-s"}, true},
                                          {"cut-only", {}, false},
                                          {"backend", {}, true},
                                          {"degree", {}, true},
                                          {"order", {}, true},
                                          {"triangulate", {}, false},
                                          {"no-parent-ids", {}, false}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error(std::string(p_name) + " requires exactly INFILE and OUTFILE");
    meshioplusplus::CutOptions o;
    o.mLevelSets = opt_values(p, "level-set");
    for (const std::string& r_text : opt_values(p, "plane")) {
        const std::vector<double> v = parse_doubles(r_text);
        if (v.size() != 6)
            throw std::runtime_error(
                std::string(p_name) +
                ": a plane is six comma-separated numbers, origin then normal");
        meshioplusplus::CutPlane pl;
        pl.mOrigin = {v[0], v[1], v[2]};
        pl.mNormal = {v[3], v[4], v[5]};
        o.mPlanes.push_back(pl);
    }
    o.mSelection = opt_value(p, "selection");
    o.mIncludeUncut = !has_flag(p, "cut-only");
    cli_opt_string(p, "backend", o.mBackend);
    cli_opt_int(p, "degree", o.mDegree);
    cli_opt_int(p, "order", o.mOrder);
    o.mTriangulate = has_flag(p, "triangulate");
    o.mRecordParentIds = !has_flag(p, "no-parent-ids");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    if (Quadrature) {
        auto r = meshioplusplus::cut_quadrature(mesh, o);
        if (has_flag(p, "json")) {
            meshioplusplus::cli::JsonOut json(std::cout);
            json.BeginObject();
            json.Field("num_rules", r.mNumRules);
            json.Field("num_points", r.mNumPoints);
            json.Field("sum_weights", r.mSumWeights);
            json.Field("dimension", static_cast<std::int64_t>(r.mDimension));
            json.Field("selection", r.mSelection);
            json.Field("backend", r.mBackend);
            cli_names_json(json, "warnings", r.mWarnings);
            json.EndObject();
            std::cout << "\n";
        } else if (!has_flag(p, "quiet")) {
            char s[32];
            meshioplusplus::detail::snprintf_c(s, sizeof(s), "%.10g", r.mSumWeights);
            std::cout << "'" << r.mSelection << "': " << r.mNumPoints << " points in "
                      << r.mNumRules << " rules, weights sum " << s << " (dimension "
                      << r.mDimension << "); " << r.mBackend << "\n";
            cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
        }
        write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
        return 0;
    }
    auto r = meshioplusplus::cut_level_set(mesh, o);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_cells", r.mNumCells);
        json.Field("num_cut_cells", r.mNumCutCells);
        json.Field("num_uncut_cells", r.mNumUncutCells);
        json.Field("num_pieces", r.mNumPieces);
        json.Field("dimension", static_cast<std::int64_t>(r.mDimension));
        json.Field("measure", r.mMeasure);
        json.Field("selection", r.mSelection);
        json.Field("backend", r.mBackend);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        std::cout << "\n";
    } else if (!has_flag(p, "quiet")) {
        char m[32];
        meshioplusplus::detail::snprintf_c(m, sizeof(m), "%.10g", r.mMeasure);
        std::cout << "'" << r.mSelection << "': " << r.mNumPieces << " cells (" << r.mNumCutCells
                  << " of " << r.mNumCells << " cut), measure " << m << " (dimension "
                  << r.mDimension << "); " << r.mBackend << "\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_project_to_cad(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"face-array", {}, true},
                                          {"edge-array", {}, true},
                                          {"max-distance", {}, true},
                                          {"trim-samples", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 3)
        throw std::runtime_error("project-to-cad requires exactly INFILE MODEL and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    CliIgaModel model = cli_iga_read(p.positionals[1], "");
    if (!model.mBrep)
        throw std::runtime_error("project-to-cad needs a B-rep (CAD JSON, STEP or IGES), not '" +
                                 model.mFormat + "'");
    meshioplusplus::ProjectToCadOptions o;
    cli_opt_string(p, "face-array", o.mFaceArray);
    cli_opt_string(p, "edge-array", o.mEdgeArray);
    cli_opt_double(p, "max-distance", o.mMaxDistance);
    cli_opt_int(p, "trim-samples", o.mTrimSamples);
    auto r = meshioplusplus::project_to_cad(mesh, *model.mBrep, o);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_projected", r.mNumProjected);
        json.Field("num_on_edges", r.mNumOnEdges);
        json.Field("num_on_curves", r.mNumOnCurves);
        json.Field("num_corners", r.mNumCorners);
        json.Field("num_ambiguous", r.mNumAmbiguous);
        json.Field("num_too_far", r.mNumTooFar);
        json.Field("num_failed", r.mNumFailed);
        json.Field("num_outside_trim", r.mNumOutsideTrim);
        json.Field("max_move", r.mMaxMove);
        json.Key("outside_trim");
        json.BeginArray();
        for (const std::int64_t i : r.mOutsideTrim)
            json.Int(i);
        json.EndArray();
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        std::cout << "\n";
    } else if (!has_flag(p, "quiet")) {
        char move[32];
        meshioplusplus::detail::snprintf_c(move, sizeof(move), "%.6g", r.mMaxMove);
        std::cout << "projected " << r.mNumProjected << " point(s) (" << r.mNumOnEdges
                  << " on edges, " << r.mNumOnCurves << " onto their curves, " << r.mNumCorners
                  << " at corners), largest move " << move << "; " << r.mNumAmbiguous
                  << " ambiguous, " << r.mNumTooFar << " too far, " << r.mNumFailed << " failed, "
                  << r.mNumOutsideTrim << " outside their trims\n";
    }
    write_mesh_cli(p.positionals[2], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_undo_green(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(), {{"quiet", {"-q"}, false}}}));
    // COARSE FINE OUTFILE, or FINE OUTFILE for the single-mesh form (roadmap
    // 9.6.1), which reads the groups from FINE's refine:cell_id/parent_id.
    if (p.positionals.size() != 2 && p.positionals.size() != 3)
        throw std::runtime_error("undo-green requires COARSE FINE OUTFILE or FINE OUTFILE");
    const bool single = p.positionals.size() == 2;
    meshioplusplus::UndoGreenResult result;
    if (single) {
        Mesh fine = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
        result = meshioplusplus::undo_green(fine);
    } else {
        Mesh coarse = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
        Mesh fine = read_mesh_cli(p.positionals[1], opt_value(p, "input-format"));
        result = meshioplusplus::undo_green(coarse, fine);
    }
    if (!has_flag(p, "quiet"))
        std::cout << "undid " << result.mNumGroupsUndone << " green group(s), removing "
                  << result.mNumCellsRemoved << " cell(s)\n";
    write_mesh_cli(p.positionals.back(), result.mMesh, opt_value(p, "output-format"));
    return 0;
}

// `decimate` and `decimate-volume`: the same options and summary, apart from
// the count option and member (`--target-faces` / `--target-cells`), the
// boundary flag (`--no-preserve-boundary`, negated, against
// `--preserve-boundary`), the unit, the removed count's label and member, and
// the operation.
template <class TOptions, class TOp, class TRemoved>
int cli_decimate(const std::vector<std::string>& rArgs, const char* pVerb, const char* pCountOpt,
                 std::int64_t TOptions::*pCount, const char* pBoundaryFlag, bool BoundaryNegated,
                 const char* pUnit, const char* pRemovedLabel, TOp&& rOp, TRemoved&& rRemoved) {
    // decimate alone takes max_deviation, coverage and max_faces (roadmap 7.8.5).
    constexpr bool is_bounded = std::is_same_v<TOptions, meshioplusplus::DecimateOptions>;
    std::vector<cli_opt_spec> bounded;
    if constexpr (is_bounded)
        bounded = {{"max-deviation", {}, true}, {"coverage", {}, true}, {"max-faces", {}, true}};
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"ratio", {}, true},
                                          {pCountOpt, {}, true},
                                          {"max-error", {}, true},
                                          {"placement", {}, true},
                                          {"feature-angle", {}, true},
                                          {pBoundaryFlag, {}, false},
                                          {"no-preserve-features", {}, false},
                                          {"quiet", {"-q"}, false}},
                                         bounded}));
    if (p.positionals.size() != 2)
        throw std::runtime_error(std::string(pVerb) + " requires exactly INFILE and OUTFILE");
    const int num_set = (has_opt(p, "ratio") ? 1 : 0) + (has_opt(p, pCountOpt) ? 1 : 0) +
                        (has_opt(p, "max-error") ? 1 : 0) + (has_opt(p, "max-deviation") ? 1 : 0);
    if (num_set != 1 && !(num_set == 0 && has_opt(p, "max-faces")))
        throw std::runtime_error(std::string(pVerb) + ": give exactly one of --ratio, --" +
                                 pCountOpt + " or --max-error" +
                                 (is_bounded ? " or --max-deviation (or --max-faces alone)" : ""));
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    TOptions options;
    // Negative values are the "unset" sentinels the operation validates.
    options.mTargetRatio = meshioplusplus::detail::stod_c(opt_value(p, "ratio", "-1"));
    options.*pCount = std::stoll(opt_value(p, pCountOpt, "-1"));
    options.mMaxError = meshioplusplus::detail::stod_c(opt_value(p, "max-error", "-1"));
    options.mPlacement =
        meshioplusplus::decimate_placement_from_name(opt_value(p, "placement", "optimal"));
    options.mFeatureAngleDeg = meshioplusplus::detail::stod_c(opt_value(p, "feature-angle", "30"));
    options.mPreserveBoundary = has_flag(p, pBoundaryFlag) != BoundaryNegated;
    options.mPreserveFeatures = !has_flag(p, "no-preserve-features");
    if constexpr (is_bounded) {
        cli_opt_double(p, "max-deviation", options.mMaxDeviation);
        cli_opt_double(p, "coverage", options.mCoverage);
        cli_opt_int64(p, "max-faces", options.mMaxFaces);
    }

    auto r = rOp(mesh, options);
    if (!has_flag(p, "quiet")) {
        std::size_t cells_out = 0;
        for (const auto cb : r.mMesh.CellRange())
            cells_out += cb.NumCells();
        std::cout << "decimated to " << cells_out << " " << pUnit << "\n";
        std::cout << pRemovedLabel << rRemoved(r) << "\n";
        std::cout << "  points removed:           " << r.mPointsRemoved << "\n";
        std::cout << "  collapses rejected:       " << r.mCollapsesRejected << "\n";
        std::cout << "  max error applied:        " << r.mMaxErrorApplied << "\n";
        if constexpr (is_bounded) {
            if (has_opt(p, "max-deviation") || has_opt(p, "max-faces")) {
                std::cout << "  deviation:                " << r.mDeviation
                          << (r.mDeviationMet ? "" : " (max-faces forbids max-deviation)") << "\n";
                std::cout << "  rounds:                   " << r.mRounds << "\n";
            }
        }
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_decimate(const std::vector<std::string>& rArgs) {
    return cli_decimate(
        rArgs, "decimate", "target-faces", &meshioplusplus::DecimateOptions::mTargetFaces,
        "no-preserve-boundary", /*BoundaryNegated=*/true, "faces", "  faces removed:            ",
        [](const Mesh& rMesh, const meshioplusplus::DecimateOptions& rOptions) {
            return meshioplusplus::decimate(rMesh, rOptions);
        },
        [](const meshioplusplus::DecimateResult& rR) { return rR.mFacesRemoved; });
}
int cmd_decimate_volume(const std::vector<std::string>& rArgs) {
    // Unlike decimate, boundary vertices participate by default here.
    return cli_decimate(
        rArgs, "decimate-volume", "target-cells",
        &meshioplusplus::DecimateVolumeOptions::mTargetCells, "preserve-boundary",
        /*BoundaryNegated=*/false, "tets", "  tets removed:             ",
        [](const Mesh& rMesh, const meshioplusplus::DecimateVolumeOptions& rOptions) {
            return meshioplusplus::decimate_volume(rMesh, rOptions);
        },
        [](const meshioplusplus::DecimateVolumeResult& rR) { return rR.mTetsRemoved; });
}

// The options every MMG subcommand takes (roadmap 3.2).
std::vector<cli_opt_spec> cli_mmg_options(std::vector<cli_opt_spec> Extra) {
    return cli_specs({io_flag_specs(),
                      {
                          {"hmin", {}, true},
                          {"hmax", {}, true},
                          {"hausd", {}, true},
                          {"hgrad", {}, true},
                          {"hgradreq", {}, true},
                          {"angle-detection", {}, true},
                          {"optim", {}, false},
                          {"noinsert", {}, false},
                          {"noswap", {}, false},
                          {"nomove", {}, false},
                          {"nosurf", {}, false},
                          {"nreg", {}, false},
                          {"opnbdy", {}, false},
                          {"frozen", {}, true},
                          {"required", {}, true},
                          {"verbose-mmg", {}, true},
                          {"quiet", {"-q"}, false},
                      },
                      std::move(Extra)});
}

meshioplusplus::MmgParameters cli_mmg_parameters(const cli_parsed& rP, const Mesh& rMesh) {
    meshioplusplus::MmgParameters o;
    cli_opt_double(rP, "hmin", o.mHmin);
    cli_opt_double(rP, "hmax", o.mHmax);
    cli_opt_double(rP, "hausd", o.mHausd);
    cli_opt_double(rP, "hgrad", o.mHgrad);
    cli_opt_double(rP, "hgradreq", o.mHgradreq);
    cli_opt_double(rP, "angle-detection", o.mAngleDetection);
    o.mOptim = has_flag(rP, "optim");
    o.mNoInsert = has_flag(rP, "noinsert");
    o.mNoSwap = has_flag(rP, "noswap");
    o.mNoMove = has_flag(rP, "nomove");
    o.mNoSurf = has_flag(rP, "nosurf");
    o.mNreg = has_flag(rP, "nreg");
    o.mOpnbdy = has_flag(rP, "opnbdy");
    o.mVerbose = std::stoi(opt_value(rP, "verbose-mmg", "-1"));
    for (const std::string& name : meshioplusplus::cli::opt_values(rP, "required"))
        o.mRequired.push_back(name);
    if (has_opt(rP, "frozen")) {
        // A point region's name: its points are frozen.
        const std::string name = opt_value(rP, "frozen");
        const std::size_t r = rMesh.FindRegion(name, meshioplusplus::RegionKind::Point);
        if (r == Mesh::npos)
            throw std::runtime_error("--frozen: no point region named '" + name + "'");
        const meshioplusplus::Region& region = rMesh.Region(r);
        o.mFrozen.assign(rMesh.NumPoints(), 0);
        for (std::size_t k = 0; k < region.NumEntries(); ++k)
            o.mFrozen[static_cast<std::size_t>(region.Entries()[k])] = 1;
    }
    return o;
}

void cli_mmg_summary(const char* pWhat, const meshioplusplus::MmgReport& rR) {
    std::cout << pWhat << " with " << rR.mLibrary
              << (rR.mStatus == meshioplusplus::MmgStatus::Success ? " (success)"
                                                                   : " (low failure)")
              << ": " << rR.mNumPointsIn << " -> " << rR.mNumPointsOut << " points, "
              << rR.mNumElementsIn << " -> " << rR.mNumElementsOut << " elements\n";
    cli_print_warnings(std::cout, "  warning: ", rR.mWarnings);
}

int cmd_adapt(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_mmg_options({
                                  {"hsiz", {}, true},
                                  {"size", {}, true},
                                  {"metric", {}, true},
                              }));
    if (p.positionals.size() != 2)
        throw std::runtime_error("adapt requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::AdaptOptions options;
    options.mParameters = cli_mmg_parameters(p, mesh);
    cli_opt_double(p, "hsiz", options.mHsiz);
    options.mSize = opt_value(p, "size", "");
    options.mMetric = opt_value(p, "metric", "");
    auto r = meshioplusplus::adapt(mesh, options);
    if (!has_flag(p, "quiet"))
        cli_mmg_summary("adapted", r.mReport);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_discretize_levelset(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_mmg_options({
                                  {"level-set", {}, true},
                                  {"isovalue", {}, true},
                                  {"rmc", {}, true},
                                  {"material", {}, true},
                              }));
    if (p.positionals.size() != 2)
        throw std::runtime_error("discretize-levelset requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "level-set"))
        throw std::runtime_error("discretize-levelset: --level-set is required");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::DiscretizeLevelsetOptions options;
    options.mParameters = cli_mmg_parameters(p, mesh);
    options.mLevelSet = opt_value(p, "level-set");
    options.mIsovalue = meshioplusplus::detail::stod_c(opt_value(p, "isovalue", "0"));
    cli_opt_double(p, "rmc", options.mRemoveSmallComponents);
    for (const std::string& text : meshioplusplus::cli::opt_values(p, "material")) {
        const std::vector<double> v = parse_doubles(text);
        if (v.size() != 4)
            throw std::runtime_error("--material expects REF,SPLIT,IN,OUT, got '" + text + "'");
        options.mMaterials.push_back(meshioplusplus::MmgMaterial{
            static_cast<std::int64_t>(v[0]), v[1] != 0.0, static_cast<std::int64_t>(v[2]),
            static_cast<std::int64_t>(v[3])});
    }
    auto r = meshioplusplus::discretize_levelset(mesh, options);
    if (!has_flag(p, "quiet"))
        cli_mmg_summary("cut", r.mReport);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_mesh_2d(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_mmg_options({
                                  {"hsiz", {}, true},
                                  {"size", {}, true},
                                  {"hole", {}, true},
                              }));
    if (p.positionals.size() != 2)
        throw std::runtime_error("mesh-2d requires exactly INFILE and OUTFILE");
    Mesh boundary = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::MeshDomainOptions options;
    options.mParameters = cli_mmg_parameters(p, boundary);
    cli_opt_double(p, "hsiz", options.mHsiz);
    options.mSize = opt_value(p, "size", "");
    for (const std::string& text : meshioplusplus::cli::opt_values(p, "hole")) {
        const std::vector<double> v = parse_doubles(text);
        if (v.size() != 2)
            throw std::runtime_error("--hole expects X,Y, got '" + text + "'");
        options.mHoles.insert(options.mHoles.end(), v.begin(), v.end());
    }
    auto r = meshioplusplus::mesh_domain(boundary, options);
    if (!has_flag(p, "quiet")) {
        cli_mmg_summary("triangulated", r.mReport);
        std::cout << "  " << r.mNumSubdomains << " subdomain(s), " << r.mNumHoles << " hole(s)\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_move(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_mmg_options({
                                  {"displacement", {}, true},
                                  {"moving", {}, true},
                                  {"lagrangian", {}, true},
                              }));
    if (p.positionals.size() != 2)
        throw std::runtime_error("move requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "displacement") || !has_opt(p, "moving"))
        throw std::runtime_error("move: --displacement and --moving are required");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::MoveOptions options;
    options.mParameters = cli_mmg_parameters(p, mesh);
    options.mDisplacement = opt_value(p, "displacement");
    for (const std::string& name : meshioplusplus::cli::opt_values(p, "moving"))
        options.mMoving.push_back(name);
    options.mLagrangian = std::stoi(opt_value(p, "lagrangian", "1"));
    auto r = meshioplusplus::move(mesh, options);
    if (!has_flag(p, "quiet"))
        cli_mmg_summary("moved", r.mReport);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_remesh(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"num-clusters", {}, true},
                                          {"subdivide", {}, true},
                                          {"subsample-ratio", {}, true},
                                          {"max-subdivide", {}, true},
                                          {"iterations", {}, true},
                                          {"repair-passes", {}, true},
                                          {"metric", {}, true},
                                          {"gradation", {}, true},
                                          {"no-preserve-boundary", {}, false},
                                          {"max-anisotropy", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("remesh requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "num-clusters"))
        throw std::runtime_error("remesh: --num-clusters is required");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::RemeshOptions options;
    options.mNumClusters = std::stoll(opt_value(p, "num-clusters"));
    options.mSubdivide = std::stoi(opt_value(p, "subdivide", "-1"));
    options.mSubsampleRatio = meshioplusplus::detail::stod_c(opt_value(p, "subsample-ratio", "10"));
    options.mMaxSubdivide = std::stoi(opt_value(p, "max-subdivide", "4"));
    options.mMaxIterations = std::stoi(opt_value(p, "iterations", "100"));
    options.mMaxRepairPasses = std::stoi(opt_value(p, "repair-passes", "10"));
    options.mMetric = meshioplusplus::remesh_metric_from_name(opt_value(p, "metric", "isotropic"));
    options.mGradation = meshioplusplus::detail::stod_c(opt_value(p, "gradation", "0"));
    options.mPreserveBoundary = !has_flag(p, "no-preserve-boundary");
    options.mMaxAnisotropy = meshioplusplus::detail::stod_c(opt_value(
        p, "max-anisotropy", std::to_string(meshioplusplus::kRemeshDefaultMaxAnisotropy)));

    auto r = meshioplusplus::remesh(mesh, options);
    if (!has_flag(p, "quiet")) {
        std::cout << "remeshed to " << r.mNumClusters << " clusters\n";
        std::cout << "  iterations:               " << r.mNumIterations << "\n";
        std::cout << "  subdivide passes applied: " << r.mSubdivideApplied << "\n";
        std::cout << "  isolated clusters:        " << r.mNumIsolatedClusters << "\n";
        std::cout << "  non-manifold vertices:    " << r.mNumNonManifoldVertices << "\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_remesh_volume(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"resolution", {}, true},
                                          {"cell-size", {}, true},
                                          {"bounds", {}, true},
                                          {"padding", {}, true},
                                          {"padding-relative", {}, true},
                                          {"max-cells", {}, true},
                                          {"max-tets", {}, true},
                                          {"warp-fraction", {}, true},
                                          {"method", {}, true},
                                          {"sign", {}, true},
                                          {"watertight-check", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("remesh-volume requires exactly INFILE and OUTFILE");

    const bool has_res = p.values.count("resolution") != 0;
    const bool has_cell = p.values.count("cell-size") != 0;
    if (has_res == has_cell)
        throw std::runtime_error("remesh-volume: give exactly one of --resolution and --cell-size");

    meshioplusplus::RemeshVolumeOptions options;
    if (has_res) {
        auto v = parse_doubles(opt_value(p, "resolution"));
        if (v.size() != 3)
            throw std::runtime_error("remesh-volume: --resolution expects 'nx,ny,nz'");
        options.mResolution = std::array<std::int64_t, 3>{{static_cast<std::int64_t>(v[0]),
                                                           static_cast<std::int64_t>(v[1]),
                                                           static_cast<std::int64_t>(v[2])}};
    } else {
        options.mCellSize = meshioplusplus::detail::stod_c(opt_value(p, "cell-size"));
    }
    // Negatives need the --bounds= form, voxelize's own parser rule.
    cli_grid_bounds(p, "remesh-volume", options);
    cli_opt_int64(p, "max-cells", options.mMaxCells);
    cli_opt_int64(p, "max-tets", options.mMaxTets);
    // A negative value is rejected by the operation itself, naming the
    // option; --warp-fraction=-0.1 form is needed for a caller to trigger it.
    options.mWarpFraction = meshioplusplus::detail::stod_c(opt_value(p, "warp-fraction", "0.35"));
    options.mDistance.mSign =
        meshioplusplus::sdf_sign_from_name(opt_value(p, "sign", "pseudonormal"));
    options.mDistance.mWatertightCheck =
        meshioplusplus::sdf_watertight_check_from_name(opt_value(p, "watertight-check", "warn"));

    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const meshioplusplus::RemeshVolumeMethod method =
        meshioplusplus::remesh_volume_method_from_name(opt_value(p, "method", "stuffing"));
    meshioplusplus::RemeshVolumeResult r = meshioplusplus::remesh_volume(mesh, options, method);

    if (!has_flag(p, "quiet")) {
        std::cout << "retetrahedralized\n";
        std::cout << "  tets emitted:             " << r.mNumTets << "\n";
        std::cout << "  vertices warped:          " << r.mNumVerticesWarped << "\n";
        std::cout << "  tets rejected (degen.):   " << r.mNumTetsRejected << "\n";
        std::cout << "  non-manifold edges:       " << r.mNumNonManifoldEdges << "\n";
        std::cout << "  dihedral angles:          " << r.mMinDihedral << " .. " << r.mMaxDihedral
                  << " degrees\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

// adapt-volume: size-field tetrahedral remeshing. See operations/adapt_volume.hpp.
int cmd_adapt_volume(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"hmin", {}, true},
                                          {"hmax", {}, true},
                                          {"hgrad", {}, true},
                                          {"hausd", {}, true},
                                          {"hausd-relative", {}, false},
                                          {"size-array", {}, true},
                                          {"curvature-sizing", {}, false},
                                          {"feature-angle", {}, true},
                                          {"corner-angle", {}, true},
                                          {"max-normal-deviation", {}, true},
                                          {"preserve-boundary", {}, false},
                                          {"no-preserve-features", {}, false},
                                          {"quality-metric", {}, true},
                                          {"quality-min", {}, true},
                                          {"max-iterations", {}, true},
                                          {"target-min-dihedral", {}, true},
                                          {"no-collapse", {}, false},
                                          {"no-split", {}, false},
                                          {"no-swap", {}, false},
                                          {"no-smooth", {}, false},
                                          {"boundary-sizing", {}, true},
                                          {"insert-vertices", {}, false},
                                          {"reconnect", {}, false},
                                          {"improve-below", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("adapt-volume requires INFILE OUTFILE");
    namespace mio = meshioplusplus;
    mio::AdaptVolumeOptions o;
    const auto number = [&](const char* pName, double& rOut) {
        if (has_opt(p, pName))
            rOut = mio::detail::stod_c(opt_value(p, pName));
    };
    number("hmin", o.mHmin);
    number("hmax", o.mHmax);
    number("hgrad", o.mHgrad);
    number("hausd", o.mHausd);
    o.mHausdRelative = has_flag(p, "hausd-relative");
    cli_opt_string(p, "size-array", o.mSizeArray);
    o.mCurvatureSizing = has_flag(p, "curvature-sizing");
    number("feature-angle", o.mFeatureAngle);
    number("corner-angle", o.mCornerAngle);
    number("max-normal-deviation", o.mMaxNormalDeviation);
    o.mPreserveBoundary = has_flag(p, "preserve-boundary");
    o.mPreserveFeatures = !has_flag(p, "no-preserve-features");
    o.mQualityMetric =
        mio::adapt_volume_quality_from_name(opt_value(p, "quality-metric", "min_dihedral"));
    number("quality-min", o.mQualityMin);
    if (has_opt(p, "max-iterations"))
        o.mMaxIterations = std::stoi(opt_value(p, "max-iterations"));
    number("target-min-dihedral", o.mTargetMinDihedral);
    o.mEnableCollapse = !has_flag(p, "no-collapse");
    o.mEnableSplit = !has_flag(p, "no-split");
    o.mEnableSwap = !has_flag(p, "no-swap");
    o.mEnableSmooth = !has_flag(p, "no-smooth");
    o.mBoundarySizing =
        mio::adapt_volume_boundary_sizing_from_name(opt_value(p, "boundary-sizing", "input"));
    o.mInsertVertices = has_flag(p, "insert-vertices");
    o.mReconnect = has_flag(p, "reconnect");
    cli_opt_double(p, "improve-below", o.mImproveBelow);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    mio::AdaptVolumeResult r = mio::adapt_volume(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        mio::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        cli_adapt_volume_json(json, r);
        json.EndObject();
        return 0;
    }
    std::cout << "tets " << r.mNumTetsBefore << " -> " << r.mNumTetsAfter << ", points "
              << r.mNumPointsBefore << " -> " << r.mNumPointsAfter << "\n";
    std::cout << "collapsed " << r.mNumCollapsed << ", split " << r.mNumSplit << ", swapped "
              << r.mNumSwapped << ", smoothed " << r.mNumSmoothed << " in " << r.mIterations
              << " iteration(s)\n";
    if (o.mInsertVertices || o.mReconnect)
        std::cout << "inserted " << r.mNumInserted << " vertices, reconnected " << r.mNumReconnected
                  << " cavities\n";
    char buf[160];
    mio::detail::snprintf_c(buf, sizeof(buf),
                            "dihedral [%.2f, %.2f] -> [%.2f, %.2f] degrees; boundary within "
                            "%.4g (hausd %.4g)",
                            r.mMinDihedralBefore, r.mMaxDihedralBefore, r.mMinDihedralAfter,
                            r.mMaxDihedralAfter, r.mMaxBoundaryDeviation, r.mHausd);
    std::cout << buf << "\n";
    return 0;
}

// adapt-surface: size-field surface remeshing within a distance of the input.
// See operations/adapt_surface.hpp.
int cmd_adapt_surface(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"hmin", {}, true},
                                          {"hmax", {}, true},
                                          {"hgrad", {}, true},
                                          {"hausd", {}, true},
                                          {"hausd-relative", {}, false},
                                          {"size-array", {}, true},
                                          {"sizing", {}, true},
                                          {"min-angle", {}, true},
                                          {"feature-angle", {}, true},
                                          {"corner-angle", {}, true},
                                          {"max-normal-deviation", {}, true},
                                          {"preserve-boundary", {}, false},
                                          {"no-preserve-features", {}, false},
                                          {"max-iterations", {}, true},
                                          {"material-arrays", {}, true},
                                          {"no-collapse", {}, false},
                                          {"no-split", {}, false},
                                          {"no-swap", {}, false},
                                          {"no-smooth", {}, false},
                                          {"avoid-intersections", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("adapt-surface requires INFILE OUTFILE");
    namespace mio = meshioplusplus;
    mio::AdaptSurfaceOptions o;
    cli_opt_double(p, "hmin", o.mHmin);
    cli_opt_double(p, "hmax", o.mHmax);
    cli_opt_double(p, "hgrad", o.mHgrad);
    cli_opt_double(p, "hausd", o.mHausd);
    o.mHausdRelative = has_flag(p, "hausd-relative");
    cli_opt_string(p, "size-array", o.mSizeArray);
    o.mSizing = mio::adapt_surface_sizing_from_name(opt_value(p, "sizing", "geometry"));
    cli_opt_double(p, "min-angle", o.mMinAngle);
    cli_opt_double(p, "feature-angle", o.mFeatureAngle);
    cli_opt_double(p, "corner-angle", o.mCornerAngle);
    cli_opt_double(p, "max-normal-deviation", o.mMaxNormalDeviation);
    o.mPreserveBoundary = has_flag(p, "preserve-boundary");
    o.mPreserveFeatures = !has_flag(p, "no-preserve-features");
    cli_opt_int(p, "max-iterations", o.mMaxIterations);
    o.mMaterialArrays = data_split_names(opt_value(p, "material-arrays"));
    o.mEnableCollapse = !has_flag(p, "no-collapse");
    o.mEnableSplit = !has_flag(p, "no-split");
    o.mEnableSwap = !has_flag(p, "no-swap");
    o.mEnableSmooth = !has_flag(p, "no-smooth");
    o.mAvoidIntersections = has_flag(p, "avoid-intersections");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    mio::AdaptSurfaceResult r = mio::adapt_surface(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        // Timings differ from run to run; the JSON holds what is reproducible.
        mio::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_triangles_before", r.mNumTrianglesBefore);
        json.Field("num_triangles_after", r.mNumTrianglesAfter);
        json.Field("num_points_before", r.mNumPointsBefore);
        json.Field("num_points_after", r.mNumPointsAfter);
        json.Field("num_collapsed", r.mNumCollapsed);
        json.Field("num_split", r.mNumSplit);
        json.Field("num_swapped", r.mNumSwapped);
        json.Field("num_smoothed", r.mNumSmoothed);
        json.Field("num_rejected_by_link", r.mNumRejectedByLink);
        json.Field("num_rejected_by_inversion", r.mNumRejectedByInversion);
        json.Field("num_rejected_by_quality", r.mNumRejectedByQuality);
        json.Field("num_rejected_by_length", r.mNumRejectedByLength);
        json.Field("num_rejected_by_class", r.mNumRejectedByClass);
        json.Field("num_rejected_by_hausdorff", r.mNumRejectedByHausdorff);
        json.Field("num_rejected_by_normal", r.mNumRejectedByNormal);
        json.Field("num_rejected_by_intersection", r.mNumRejectedByIntersection);
        json.Field("num_below_min_angle", r.mNumBelowMinAngle);
        json.Field("num_below_at_sharp_corners", r.mNumBelowAtSharpCorners);
        json.Field("num_corners", r.mNumCorners);
        json.Field("num_ridge_vertices", r.mNumRidgeVertices);
        json.Field("num_chains", r.mNumChains);
        json.Field("num_patches", r.mNumPatches);
        json.Field("iterations", r.mIterations);
        json.Field("min_angle_before", r.mMinAngleBefore);
        json.Field("min_angle_after", r.mMinAngleAfter);
        json.Field("max_angle_before", r.mMaxAngleBefore);
        json.Field("max_angle_after", r.mMaxAngleAfter);
        json.Field("mean_min_angle_before", r.mMeanMinAngleBefore);
        json.Field("mean_min_angle_after", r.mMeanMinAngleAfter);
        json.Field("max_deviation", r.mMaxDeviation);
        json.Field("hmin", r.mHmin);
        json.Field("hmax", r.mHmax);
        json.Field("hausd", r.mHausd);
        json.Field("area_before", r.mAreaBefore);
        json.Field("area_after", r.mAreaAfter);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        return 0;
    }
    std::cout << "triangles " << r.mNumTrianglesBefore << " -> " << r.mNumTrianglesAfter
              << ", points " << r.mNumPointsBefore << " -> " << r.mNumPointsAfter << "\n";
    std::cout << "collapsed " << r.mNumCollapsed << ", split " << r.mNumSplit << ", swapped "
              << r.mNumSwapped << ", smoothed " << r.mNumSmoothed << " in " << r.mIterations
              << " iteration(s)\n";
    char buf[160];
    mio::detail::snprintf_c(buf, sizeof(buf),
                            "least angle %.2f -> %.2f degrees; surface within %.4g (hausd %.4g)",
                            r.mMinAngleBefore, r.mMinAngleAfter, r.mMaxDeviation, r.mHausd);
    std::cout << buf << "\n";
    cli_print_warnings(std::cout, "warning: ", r.mWarnings);
    return 0;
}

int cmd_optimize_volume(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"max-iterations", {}, true},
                                          {"no-relocate", {}, false},
                                          {"no-flip", {}, false},
                                          {"no-preserve-boundary", {}, false},
                                          {"min-improvement", {}, true},
                                          {"objective", {}, true},
                                          {"max-ring-size", {}, true},
                                          {"insert-vertices", {}, false},
                                          {"reconnect", {}, false},
                                          {"improve-below", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("optimize-volume requires exactly INFILE and OUTFILE");

    meshioplusplus::OptimizeVolumeOptions options;
    if (p.values.count("max-iterations"))
        options.mMaxIterations = static_cast<int>(std::stoll(opt_value(p, "max-iterations")));
    options.mRelocate = !has_flag(p, "no-relocate");
    options.mFlip = !has_flag(p, "no-flip");
    options.mPreserveBoundary = !has_flag(p, "no-preserve-boundary");
    // A negative value is rejected/ignored by the operation; --min-improvement=
    // form is needed for a caller to pass one.
    options.mMinImprovement =
        meshioplusplus::detail::stod_c(opt_value(p, "min-improvement", "0.000001"));
    options.mObjective =
        meshioplusplus::optimize_volume_objective_from_name(opt_value(p, "objective", "worst"));
    if (p.values.count("max-ring-size"))
        options.mMaxRingSize = static_cast<std::int32_t>(std::stoll(opt_value(p, "max-ring-size")));
    options.mInsertVertices = has_flag(p, "insert-vertices");
    options.mReconnect = has_flag(p, "reconnect");
    cli_opt_double(p, "improve-below", options.mImproveBelow);

    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::OptimizeVolumeResult r = meshioplusplus::optimize_volume(mesh, options);

    if (!has_flag(p, "quiet")) {
        std::cout << "ODT-remeshed\n";
        std::cout << "  flips (2-3 / 3-2):        " << r.mNumFlips << " (" << r.mNum23Flips << " / "
                  << r.mNum32Flips << ")\n";
        if (options.mObjective == meshioplusplus::OptimizeVolumeObjective::Worst) {
            std::cout << "  edge / multi-face removals: " << r.mNumEdgeRemovals << " / "
                      << r.mNumMultiFaceRemovals << "\n";
            std::cout << "  worst-cell smoothing moves: " << r.mNumWorstSmoothed << "\n";
        }
        if (options.mInsertVertices)
            std::cout << "  vertices inserted:        " << r.mNumInserted << "\n";
        if (options.mReconnect)
            std::cout << "  cavities reconnected:     " << r.mNumReconnected << "\n";
        std::cout << "  vertices moved:           " << r.mNumVerticesMoved << "\n";
        std::cout << "  tets:                     " << r.mNumTets << "\n";
        std::cout << "  min quality before/after: " << r.mMinQualityBefore << " / "
                  << r.mMinQualityAfter << "\n";
        std::cout << "  min dihedral before/after: " << r.mMinDihedralBefore << " / "
                  << r.mMinDihedralAfter << " degrees\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_smooth(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"method", {}, true},
                                          {"iterations", {}, true},
                                          {"lambda", {}, true},
                                          {"mu", {}, true},
                                          {"feature-angle", {}, true},
                                          {"no-fix-boundary", {}, false},
                                          {"no-preserve-features", {}, false},
                                          {"no-guard-inversion", {}, false},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("smooth requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::SmoothOptions options;
    options.mMethod = meshioplusplus::smooth_method_from_name(opt_value(p, "method", "taubin"));
    options.mIterations = std::stoi(opt_value(p, "iterations", "10"));
    // Negative lambda is the sentinel for "this method's own default"
    // (0.5 Laplacian / 0.33 Taubin), so it is what we pass when unset.
    options.mLambda = meshioplusplus::detail::stod_c(opt_value(p, "lambda", "-1"));
    options.mMu = meshioplusplus::detail::stod_c(opt_value(p, "mu", "-0.34"));
    options.mFeatureAngleDeg = meshioplusplus::detail::stod_c(opt_value(p, "feature-angle", "30"));
    options.mFixBoundary = !has_flag(p, "no-fix-boundary");
    options.mPreserveFeatures = !has_flag(p, "no-preserve-features");
    options.mGuardInversion = !has_flag(p, "no-guard-inversion");

    auto r = meshioplusplus::smooth(mesh, options);
    if (!has_flag(p, "quiet")) {
        std::cout << "smoothed mesh\n";
        std::cout << "  nodes moved:              " << r.mNumNodesMoved << "\n";
        std::cout << "  max displacement:         " << r.mMaxDisplacement << "\n";
        std::cout << "  skipped (inversion):      " << r.mNumSkippedInversion << "\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_interpolate(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"method", {}, true},
                                          {"arrays", {}, true},
                                          {"extrapolate", {}, false},
                                          {"default-value", {}, true},
                                          {"on-conflict", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 3)
        throw std::runtime_error("interpolate requires exactly SOURCE TARGET and OUTFILE");
    Mesh source = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    Mesh target = read_mesh_cli(p.positionals[1], opt_value(p, "input-format"));

    meshioplusplus::InterpolateOptions options;
    options.mMethod =
        meshioplusplus::interpolate_method_from_name(opt_value(p, "method", "nearest"));
    if (has_opt(p, "arrays"))
        options.mArrays = data_split_names(opt_value(p, "arrays"));
    options.mExtrapolate = has_flag(p, "extrapolate");
    // A negative value needs the --default-value=-1 form (the parser rule
    // shared with --mu and --bbox).
    options.mDefaultValue = meshioplusplus::detail::stod_c(opt_value(p, "default-value", "0"));
    options.mOnConflict =
        meshioplusplus::interpolate_conflict_from_name(opt_value(p, "on-conflict", "error"));

    Mesh out = meshioplusplus::interpolate(source, target, options);
    if (!has_flag(p, "quiet")) {
        const std::size_t n =
            options.mArrays.empty() ? source.PointDataNames().size() : options.mArrays.size();
        std::cout << "interpolated " << n << " array(s) onto " << out.NumPoints()
                  << " target points\n";
    }
    write_mesh_cli(p.positionals[2], out, opt_value(p, "output-format"));
    return 0;
}

int cmd_conservative_interpolate(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"arrays", {}, true},
                                          {"default-value", {}, true},
                                          {"on-conflict", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 3)
        throw std::runtime_error(
            "conservative-interpolate requires exactly SOURCE TARGET and OUTFILE");
    Mesh source = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    Mesh target = read_mesh_cli(p.positionals[1], opt_value(p, "input-format"));

    meshioplusplus::ConservativeInterpolateOptions options;
    if (has_opt(p, "arrays"))
        options.mArrays = data_split_names(opt_value(p, "arrays"));
    // A negative value needs the --default-value=-1 form (the parser rule
    // shared with --mu and --bbox).
    options.mDefaultValue = meshioplusplus::detail::stod_c(opt_value(p, "default-value", "0"));
    options.mOnConflict = meshioplusplus::conservative_interpolate_conflict_from_name(
        opt_value(p, "on-conflict", "error"));

    Mesh out = meshioplusplus::conservative_interpolate(source, target, options);
    if (!has_flag(p, "quiet")) {
        const std::size_t n = options.mArrays.empty()
                                  ? source.PointDataNames().size() + source.CellDataNames().size()
                                  : options.mArrays.size();
        std::cout << "conservatively interpolated " << n << " array(s) onto " << out.NumPoints()
                  << " target points\n";
    }
    write_mesh_cli(p.positionals[2], out, opt_value(p, "output-format"));
    return 0;
}

// The {part} analogue of replace_key (kept separate so split stays untouched).
std::string partition_replace_part(const std::string& rPattern, int part) {
    const std::string token = "{part}";
    const std::string value = std::to_string(part);
    std::string out = rPattern;
    std::size_t pos = out.find(token);
    while (pos != std::string::npos) {
        out.replace(pos, token.size(), value);
        pos = out.find(token, pos + value.size());
    }
    return out;
}

/// `"pvtu"` / `"pvtp"` when the output (an explicit `--output-format`, else the
/// path's extension) is a parallel index, otherwise empty.
std::string partition_index_kind(const std::string& rPath, const std::string& rFormat) {
    if (!rFormat.empty())
        return rFormat == "pvtu" || rFormat == "pvtp" ? rFormat : std::string();
    std::string ext = std::filesystem::path(rPath).extension().string();
    std::transform(ext.begin(), ext.end(), ext.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (ext == ".pvtu")
        return "pvtu";
    if (ext == ".pvtp")
        return "pvtp";
    return {};
}

int cmd_partition(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"nparts", {"-n"}, true},
                                          {"method", {}, true},
                                          {"imbalance", {}, true},
                                          {"mode", {}, true},
                                          {"seed", {}, true},
                                          {"weights", {}, true},
                                          {"ghost-layers", {}, true},
                                          {"record-ids", {}, false},
                                          {"connected-parts", {}, false},
                                          {"labels-only", {}, false},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error(
            "partition requires exactly INFILE and OUTPATTERN (with {part}, a .pvtu/.pvtp "
            "index, or a plain path with --labels-only)");
    if (opt_value(p, "nparts").empty())
        throw std::runtime_error("partition: --nparts N is required");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::PartitionOptions options;
    options.mNParts = std::stoi(opt_value(p, "nparts"));
    // By name: a registered graph partitioner ("metis", "scotch") resolves too.
    options.mMethodName = opt_value(p, "method", "auto");
    options.mImbalance = meshioplusplus::detail::stod_c(opt_value(p, "imbalance", "0.03"));
    options.mMode = meshioplusplus::partition_mode_from_name(opt_value(p, "mode", "eco"));
    options.mSeed = std::stoi(opt_value(p, "seed", "0"));
    options.mRecordIds = has_flag(p, "record-ids");
    options.mConnectedParts = has_flag(p, "connected-parts");
    options.mGhostLayers = std::stoi(opt_value(p, "ghost-layers", "0"));
    options.mWeightsKey = opt_value(p, "weights");

    std::string out_fmt = opt_value(p, "output-format");
    if (has_flag(p, "labels-only")) {
        std::vector<meshioplusplus::NDArray> labels =
            meshioplusplus::partition_labels(mesh, options);
        mesh.AddCellData("partition:part", std::move(labels));
        write_mesh_cli(p.positionals[1], mesh, out_fmt);
        return 0;
    }

    const bool has_token = p.positionals[1].find("{part}") != std::string::npos;
    const std::string index_kind = partition_index_kind(p.positionals[1], out_fmt);
    if (!has_token && index_kind.empty())
        throw std::runtime_error(
            "partition: output pattern must contain '{part}' (e.g. out_{part}.vtu), or be a "
            ".pvtu/.pvtp index (one file per part plus an index), or pass --labels-only");
    auto result = meshioplusplus::partition(mesh, options);
    if (!has_flag(p, "quiet"))
        std::cout << "partitioned into " << result.mPieces.size() << " piece(s)\n";
    if (!has_token) {
        // One index over every piece, so the halo layers survive as vtkGhostType.
        std::vector<const Mesh*> ptrs;
        ptrs.reserve(result.mPieces.size());
        for (const auto& piece : result.mPieces)
            ptrs.push_back(&piece.mMesh);
        const auto codec =
            meshioplusplus::detail::vtk_codec_available(meshioplusplus::detail::VtkCodec::Zlib)
                ? meshioplusplus::detail::VtkCodec::Zlib
                : meshioplusplus::detail::VtkCodec::None;
        if (index_kind == "pvtu")
            meshioplusplus::write_pvtu_pieces_codec(p.positionals[1], ptrs, /*binary=*/true, codec);
        else
            meshioplusplus::write_pvtp_pieces_codec(p.positionals[1], ptrs, /*binary=*/true, codec);
        if (!has_flag(p, "quiet"))
            std::cout << "  " << ptrs.size() << " pieces -> " << p.positionals[1] << "\n";
        return 0;
    }
    for (auto& piece : result.mPieces) {
        std::string path = partition_replace_part(p.positionals[1], piece.mPartId);
        std::int64_t ncells = 0;
        for (const auto cb : piece.mMesh.CellRange())
            ncells += static_cast<std::int64_t>(cb.NumCells());
        if (!has_flag(p, "quiet"))
            std::cout << "  " << piece.mPartId << ": " << piece.mMesh.NumPoints() << " points, "
                      << ncells << " cells -> " << path << "\n";
        write_mesh_cli(path, piece.mMesh, out_fmt);
    }
    return 0;
}

std::string stats_g6(double v) {
    char buf[32];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.6g", v);
    return buf;
}

/// Shared options for `view` and `screenshot`, which differ only in output.
std::vector<cli_opt_spec> view_common_specs() {
    return cli_specs({input_flag_specs(),
                      {
                          {"kind", {}, true},
                          {"color-by", {}, true},
                          {"name", {}, true},
                      }});
}

int cmd_tui(const std::vector<std::string>& rArgs);

int cmd_view(const std::vector<std::string>& rArgs) {
    auto specs = view_common_specs();
    specs.push_back({"backend", {}, true});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 1)
        throw std::runtime_error("view requires exactly INFILE");

    // auto: the Polyscope window when this build has one, else the terminal
    // viewer when standard input and output are terminals, else Polyscope's
    // "built without it" error (which points at `snapshot`). The native CLI has
    // no browser backend.
    std::string backend = opt_value(p, "backend", "auto");
    if (backend != "auto" && backend != "polyscope" && backend != "terminal")
        throw std::runtime_error("view: unknown backend '" + backend +
                                 "' (expected auto, polyscope or terminal)");
    if (backend == "auto")
        backend = !meshioplusplus::cli::has_polyscope() &&
                          meshioplusplus::cli::stdin_is_terminal() &&
                          meshioplusplus::cli::stdout_is_terminal()
                      ? "terminal"
                      : "polyscope";
    if (backend == "terminal") {
        std::vector<std::string> targs = {p.positionals[0]};
        if (has_opt(p, "input-format")) {
            targs.emplace_back("--input-format");
            targs.push_back(opt_value(p, "input-format"));
        }
        if (has_opt(p, "color-by")) {
            targs.emplace_back("--color-by");
            targs.push_back(opt_value(p, "color-by"));
        }
        return cmd_tui(targs);
    }

    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::cli::view_mesh(
        mesh, meshioplusplus::cli::view_kind_from_name(opt_value(p, "kind", "auto")),
        opt_value(p, "color-by"), opt_value(p, "name", "mesh"));
    return 0;
}

int cmd_screenshot(const std::vector<std::string>& rArgs) {
    auto specs = view_common_specs();
    specs.push_back({"size", {}, true});
    specs.push_back({"transparent", {}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("screenshot requires exactly INFILE and OUTFILE");

    // WxH rather than two positionals, so the parser needs no multi-value
    // option and OUTFILE stays unambiguous.
    int width = 1280;
    int height = 960;
    const std::string size = opt_value(p, "size");
    if (!size.empty()) {
        const auto x = size.find('x');
        if (x == std::string::npos)
            throw std::runtime_error("--size expects WIDTHxHEIGHT, e.g. --size 1600x1200");
        width = std::stoi(size.substr(0, x));
        height = std::stoi(size.substr(x + 1));
    }

    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    if (!meshioplusplus::cli::has_polyscope()) {
        // No window system in this build: the software rasterizer draws the
        // PNG instead (what `snapshot` does), rather than failing.
        meshioplusplus::RenderOptions render;
        render.mWidth = width;
        render.mHeight = height;
        render.mSupersample = 2;
        render.mColorBy = opt_value(p, "color-by");
        render.mBackground = has_flag(p, "transparent")
                                 ? meshioplusplus::RenderColor{0, 0, 0, 0}
                                 : meshioplusplus::RenderColor{255, 255, 255, 255};
        meshioplusplus::log::info(
            "screenshot: no Polyscope in this build; drawing with the software "
            "rasterizer (see `snapshot` for its options)");
        meshioplusplus::write_snapshot(p.positionals[1], mesh, render);
        return 0;
    }
    meshioplusplus::cli::screenshot_mesh(
        mesh, meshioplusplus::cli::view_kind_from_name(opt_value(p, "kind", "auto")),
        opt_value(p, "color-by"), opt_value(p, "name", "mesh"), p.positionals[1], width, height,
        has_flag(p, "transparent"));
    return 0;
}

// --------------------------------------------------------------------------
// snapshot: the software rasterizer (operations/render.hpp)
// --------------------------------------------------------------------------

int cmd_snapshot(const std::vector<std::string>& rArgs) {
    const std::vector<cli_opt_spec> specs = cli_specs({render_flag_specs(),
                                                       input_flag_specs(),
                                                       {
                                                           {"width", {}, true},
                                                           {"height", {}, true},
                                                           {"cols", {}, true},
                                                           {"rows", {}, true},
                                                           {"encoding", {}, true},
                                                           {"color-depth", {}, true},
                                                           {"cell-aspect", {}, true},
                                                           {"tmux", {}, false},
                                                           {"no-notes", {}, false},
                                                           {"png-compress", {}, true},
                                                           {"cast-frames", {}, true},
                                                           {"cast-fps", {}, true},
                                                           {"cast-degrees", {}, true},
                                                       }});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error(
            "snapshot requires exactly INFILE and OUTFILE (- for this terminal)");
    const std::string& outfile = p.positionals[1];
    const bool to_stdout = outfile == "-";

    meshioplusplus::RenderOptions render = cli_render_options(p);
    if (has_opt(p, "width"))
        render.mWidth = std::stoi(opt_value(p, "width"));
    else
        render.mWidth = 800;
    if (has_opt(p, "height"))
        render.mHeight = std::stoi(opt_value(p, "height"));
    else
        render.mHeight = 600;

    meshioplusplus::TextOptions text;
    text.mEncoding = cli_text_encoding(opt_value(p, "encoding", "halfblock"));
    text.mDepth = cli_color_depth(opt_value(p, "color-depth", to_stdout ? "auto" : "truecolor"));
    text.mNotes = !has_flag(p, "no-notes");
    text.mTmuxPassthrough = has_flag(p, "tmux");
    cli_opt_double(p, "cell-aspect", text.mCellAspect);
    // Fit the terminal this goes to (one row kept for the prompt, one per note),
    // or 100 x 40 cells for a file or a pipe.
    meshioplusplus::cli::TerminalSize term;
    const bool sized = to_stdout && meshioplusplus::cli::stdout_is_terminal() &&
                       meshioplusplus::cli::terminal_size(term);
    text.mCols = sized ? term.mCols : 100;
    text.mRows = sized ? std::max(1, term.mRows - 1 - (render.mColorBy.empty() ? 0 : 1)) : 40;
    if (sized && term.mPixelWidth > 0 && term.mPixelHeight > 0) {
        text.mCellPixelWidth = term.mPixelWidth / term.mCols;
        text.mCellPixelHeight = term.mPixelHeight / term.mRows;
        text.mCellAspect = static_cast<double>(term.mPixelHeight * term.mCols) /
                           static_cast<double>(term.mPixelWidth * term.mRows);
    }
    cli_opt_int(p, "cols", text.mCols);
    cli_opt_int(p, "rows", text.mRows);
    const bool graphics = text.mEncoding == meshioplusplus::TextEncoding::Kitty ||
                          text.mEncoding == meshioplusplus::TextEncoding::ITerm2 ||
                          text.mEncoding == meshioplusplus::TextEncoding::Sixel;
    if (graphics && meshioplusplus::cli::inside_tmux() && !text.mTmuxPassthrough)
        throw std::runtime_error(
            "snapshot: inside tmux the " + opt_value(p, "encoding") +
            " protocol needs --tmux (and `set -g allow-passthrough on`, tmux 3.3+); "
            "a cell encoding works without it");

    meshioplusplus::SnapshotOptions snap;
    cli_opt_int(p, "png-compress", snap.mPngCompress);
    cli_opt_int(p, "cast-frames", snap.mCastFrames);
    cli_opt_double(p, "cast-fps", snap.mCastFps);
    cli_opt_double(p, "cast-degrees", snap.mCastDegrees);

    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    if (to_stdout) {
        text.mFormat = meshioplusplus::TextFormat::Ansi;
        if (!meshioplusplus::cli::enable_terminal_output())
            text.mDepth = meshioplusplus::ColorDepth::Mono;
        const std::string out = meshioplusplus::render_text(mesh, render, text);
        std::cout.write(out.data(), static_cast<std::streamsize>(out.size()));
        std::cout.flush();
        return 0;
    }
    meshioplusplus::write_snapshot(outfile, mesh, render, text, snap);
    return 0;
}

// The tonic of the soundtrack: a semitone above C (0 to 11) or a note name (C, C#, Db, A, ...).
int parse_music_key(const std::string& rText) {
    static const std::vector<std::pair<std::string, int>> names = {
        {"C", 0},  {"C#", 1}, {"Db", 1},  {"D", 2},   {"D#", 3}, {"Eb", 3},
        {"E", 4},  {"F", 5},  {"F#", 6},  {"Gb", 6},  {"G", 7},  {"G#", 8},
        {"Ab", 8}, {"A", 9},  {"A#", 10}, {"Bb", 10}, {"B", 11}};
    for (const auto& [name, semitone] : names)
        if (rText == name)
            return semitone;
    try {
        std::size_t used = 0;
        const int v = std::stoi(rText, &used);
        if (used == rText.size() && v >= 0 && v <= 11)
            return v;
    } catch (const std::exception&) {  // NOLINT(bugprone-empty-catch): falls through to error
    }
    throw std::runtime_error(
        "--music-key expects a note name (C, C#, Db, ..., B) or 0 to 11, not '" + rText + "'");
}

int cmd_tui(const std::vector<std::string>& rArgs) {
    const std::vector<cli_opt_spec> specs =
        cli_specs({render_flag_specs(),
                   input_flag_specs(),
                   {
                       {"encoding", {}, true},    {"color-depth", {}, true},
                       {"cell-aspect", {}, true}, {"tmux", {}, false},
                       {"replay", {}, true},      {"cols", {}, true},
                       {"rows", {}, true},        {"compare", {}, true},
                       {"diff", {}, false},       {"separate-ranges", {}, false},
                       {"follow", {}, false},     {"follow-interval", {}, true},
                       {"settle", {}, true},      {"fps", {}, true},
                       {"session", {}, true},     {"music", {}, false},
                       {"music-out", {}, true},   {"volume", {}, true},
                       {"tempo", {}, true},       {"music-seed", {}, true},
                       {"music-key", {}, true},   {"music-over-ssh", {}, false},
                       {"pulse", {}, false},      {"reduced-motion", {}, false},
                   }});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.empty())
        throw std::runtime_error(
            "tui requires an INFILE (or several files, or a quoted glob, for a time series)");

    meshioplusplus::cli::tui::TuiOptions options;
    options.mRender = cli_render_options(p);
    options.mTitle = std::filesystem::path(p.positionals[0]).filename().string();
    meshioplusplus::TextOptions& text = options.mText;
    text.mEncoding = cli_text_encoding(opt_value(p, "encoding", "halfblock"));
    text.mDepth = cli_color_depth(opt_value(p, "color-depth", "auto"));
    text.mTmuxPassthrough = has_flag(p, "tmux");
    text.mNotes = false;  // the loop draws the notes itself
    if (has_opt(p, "cell-aspect")) {
        text.mCellAspect = meshioplusplus::detail::stod_c(opt_value(p, "cell-aspect"));
        options.mCellAspectFromTerminal = false;
    }
    const bool graphics = text.mEncoding == meshioplusplus::TextEncoding::Kitty ||
                          text.mEncoding == meshioplusplus::TextEncoding::ITerm2 ||
                          text.mEncoding == meshioplusplus::TextEncoding::Sixel;
    if (graphics && meshioplusplus::cli::inside_tmux() && !text.mTmuxPassthrough)
        throw std::runtime_error(
            "tui: inside tmux the " + opt_value(p, "encoding") +
            " protocol needs --tmux (and `set -g allow-passthrough on`, tmux 3.3+); "
            "a cell encoding works without it");
    options.mSessionPath = opt_value(p, "session");
    options.mDiff = has_flag(p, "diff");
    options.mSharedRange = !has_flag(p, "separate-ranges");
    if (has_flag(p, "follow")) {
        options.mFollowMs =
            has_opt(p, "follow-interval") ? std::stoi(opt_value(p, "follow-interval")) : 500;
        if (options.mFollowMs < 10)
            throw std::runtime_error("--follow-interval must be at least 10 (milliseconds)");
    } else if (has_opt(p, "follow-interval")) {
        throw std::runtime_error("--follow-interval requires --follow");
    }
    cli_opt_int(p, "settle", options.mFollowSettleMs);
    cli_opt_double(p, "fps", options.mPlayFps);
    if (options.mDiff && !has_opt(p, "compare"))
        throw std::runtime_error("--diff requires --compare FILE");

    // The optional soundtrack (--music, --music-out) and the theme's beat.
    meshioplusplus::detail::SynthOptions synth;
    cli_opt_double(p, "tempo", synth.mTempo);
    if (has_opt(p, "music-seed"))
        synth.mSeed = static_cast<std::uint32_t>(std::stoul(opt_value(p, "music-seed")));
    if (has_opt(p, "music-key"))
        synth.mKey = parse_music_key(opt_value(p, "music-key"));
    double volume = 0.3;
    if (has_opt(p, "volume")) {
        volume = meshioplusplus::detail::stod_c(opt_value(p, "volume"));
        if (!(volume >= 0.05 && volume <= 0.9))
            throw std::runtime_error("--volume must lie in [0.05, 0.9] (the default is 0.3)");
    }
    synth.mGain = volume;
    for (const char* flag : {"volume", "tempo", "music-seed", "music-key", "music-over-ssh"})
        if ((has_opt(p, flag) || has_flag(p, flag)) && !has_flag(p, "music") &&
            !has_opt(p, "music-out") && !(std::string(flag) == "tempo" && has_flag(p, "pulse")))
            throw std::runtime_error(std::string("--") + flag +
                                     " needs --music, --music-out or --pulse");
    meshioplusplus::detail::synth_synthwave(synth);  // refuses a tempo or key out of range
    if (has_opt(p, "music-out")) {
        meshioplusplus::cli::tui::music_write_wav(opt_value(p, "music-out"), synth);
        std::cerr << "wrote " << opt_value(p, "music-out") << " (a generated loop, "
                  << meshioplusplus::detail::synth_length(synth) / synth.mSampleRate
                  << " s; play it with your own player)\n";
    }
    const bool reduced_motion =
        has_flag(p, "reduced-motion") || meshioplusplus::cli::tui::reduced_motion_requested();
    if (options.mRender.mTheme != meshioplusplus::RenderTheme::None && !reduced_motion &&
        (has_flag(p, "pulse") || has_flag(p, "music")))
        options.mPulseTempo = synth.mTempo;
    meshioplusplus::cli::tui::MusicPlayer player(synth, volume);

    // One mesh, or a time series: several files, a quoted glob, or --follow
    // (which watches the file for being rewritten).
    const std::string format = opt_value(p, "input-format");
    Mesh mesh;  // the single mesh; unused when a series is shown
    const bool glob =
        p.positionals.size() == 1 && p.positionals[0].find_first_of("*?") != std::string::npos;
    if (glob || p.positionals.size() > 1 || options.mFollowMs > 0) {
        options.mpSeries = glob ? std::make_shared<meshioplusplus::cli::tui::PathSeries>(
                                      std::vector<std::string>{}, p.positionals[0], format)
                                : std::make_shared<meshioplusplus::cli::tui::PathSeries>(
                                      p.positionals, std::string(), format);
    } else {
        mesh = read_mesh_cli(p.positionals[0], format);
    }
    Mesh other;
    if (has_opt(p, "compare")) {
        other = read_mesh_cli(opt_value(p, "compare"), format);
        options.mpCompare = &other;
        options.mCompareTitle = std::filesystem::path(opt_value(p, "compare")).filename().string();
    }

    if (has_opt(p, "replay")) {
        // A recorded byte stream on a screen of a stated size: what the loop
        // would write is printed, for tests and for the documentation figures.
        std::string script;
        {
            auto in = meshioplusplus::detail::make_classic_ifstream(
                opt_value(p, "replay"), std::ios_base::in | std::ios_base::binary);
            if (!in)
                throw std::runtime_error("cannot open replay file '" + opt_value(p, "replay") +
                                         "'");
            script.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
        }
        meshioplusplus::cli::tui::ScriptedIo io(
            script, has_opt(p, "cols") ? std::stoi(opt_value(p, "cols")) : 100,
            has_opt(p, "rows") ? std::stoi(opt_value(p, "rows")) : 40);
        meshioplusplus::cli::tui::TuiSession session(mesh, options);
        const auto report = session.Run(io);
        std::cout.write(io.Output().data(), static_cast<std::streamsize>(io.Output().size()));
        std::cout.flush();
        if (!report.mError.empty())
            std::cerr << "error: " << report.mError << "\n";
        return report.mExit;
    }

    if (!meshioplusplus::cli::stdin_is_terminal() || !meshioplusplus::cli::stdout_is_terminal())
        throw std::runtime_error(
            "tui needs a terminal on standard input and output; use `snapshot` for one frame to "
            "a file or a pipe");
    if (!meshioplusplus::cli::enable_terminal_output())
        throw std::runtime_error(
            "this console does not take escape sequences (SetConsoleMode refused "
            "ENABLE_VIRTUAL_TERMINAL_PROCESSING, as an older Windows does); use `snapshot "
            "--color-depth mono` for plain text");
    if (has_flag(p, "music")) {
        std::string why;
        std::string message;
        if (!meshioplusplus::cli::tui::music_allowed(has_flag(p, "music-over-ssh"), why))
            std::cerr << "music: " << why << "; the viewer goes on silently\n";
        else if (player.Start(message))
            options.mpMusic = &player;
        else
            std::cerr << message << "\n";
    }
    const auto report = meshioplusplus::cli::tui::run_on_terminal(mesh, options);
    player.Stop();
    if (!report.mError.empty())
        throw std::runtime_error(report.mError);
    return report.mExit;
}

}  // namespace meshioplusplus::cli_verbs
