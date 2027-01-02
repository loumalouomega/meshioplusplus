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
// System includes
#include <numbers>

// Project includes
#include "cli_internal.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"

namespace meshioplusplus::cli_verbs {

int cmd_eigenmodes(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"num-modes", {"-k"}, true},
                                          {"tolerance", {}, true},
                                          {"max-iterations", {}, true},
                                          {"intrinsic-delaunay", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("eigenmodes requires INFILE OUTFILE");
    meshioplusplus::EigenmodeOptions o;
    cli_opt_int64(p, "num-modes", o.mNumModes);
    cli_opt_double(p, "tolerance", o.mTolerance);
    cli_opt_int64(p, "max-iterations", o.mMaxIterations);
    o.mIntrinsicDelaunay = has_flag(p, "intrinsic-delaunay");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::EigenmodeResult r = meshioplusplus::laplacian_eigenmodes(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Key("eigenvalues");
        json.BeginArray();
        for (const double v : r.mEigenvalues)
            json.Number(v);
        json.EndArray();
        json.Field("iterations", r.mIterations);
        json.Field("max_residual", r.mMaxResidual);
        json.Field("converged", r.mConverged);
        json.Field("num_degenerate", r.mNumDegenerate);
        json.EndObject();
        return 0;
    }
    std::cout << "eigenvalues:";
    char buf[32];
    for (const double v : r.mEigenvalues) {
        meshioplusplus::detail::snprintf_c(buf, sizeof(buf), " %.9g", v);
        std::cout << buf;
    }
    std::cout << "\n"
              << r.mIterations << " iteration(s)" << (r.mConverged ? "" : ", not converged")
              << "\n";
    return 0;
}

// register: the rigid motion laying SOURCE onto TARGET, by iterative closest
// points. See operations/registration.hpp.
int cmd_register(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, {
                                  {"input-format-source", {}, true},
                                  {"input-format-target", {}, true},
                                  {"output", {}, true},
                                  {"output-format", {"-o"}, true},
                                  {"method", {}, true},
                                  {"max-iterations", {}, true},
                                  {"tolerance", {}, true},
                                  {"max-distance", {}, true},
                                  {"initial", {}, true},
                                  {"symmetric-check", {}, false},
                                  {"source-region", {}, true},
                                  {"target-region", {}, true},
                                  {"adaptive-trim", {}, true},
                                  {"rotate-data", {}, false},
                                  {"json", {}, false},
                              });
    if (p.positionals.size() != 2)
        throw std::runtime_error("register requires SOURCE TARGET");
    meshioplusplus::RegistrationOptions o;
    if (has_opt(p, "initial")) {
        const std::string initial = opt_value(p, "initial");
        if (initial == "auto")
            o.mInitialMode = meshioplusplus::RegistrationInitial::Auto;
        else if (initial != "identity")
            throw std::runtime_error("register: --initial takes 'identity' or 'auto'");
    }
    o.mSymmetricCheck = has_flag(p, "symmetric-check");
    o.mSourceRegion = opt_value(p, "source-region");
    o.mTargetRegion = opt_value(p, "target-region");
    cli_opt_double(p, "adaptive-trim", o.mAdaptiveTrim);
    if (has_opt(p, "method"))
        o.mMethod = meshioplusplus::registration_method_from_name(opt_value(p, "method"));
    cli_opt_int64(p, "max-iterations", o.mMaxIterations);
    cli_opt_double(p, "tolerance", o.mTolerance);
    cli_opt_double(p, "max-distance", o.mMaxDistance);
    Mesh source = read_mesh_cli(p.positionals[0], opt_value(p, "input-format-source"));
    Mesh target = read_mesh_cli(p.positionals[1], opt_value(p, "input-format-target"));
    const meshioplusplus::RegistrationResult r = meshioplusplus::register_rigid(source, target, o);
    const std::string output = opt_value(p, "output");
    if (!output.empty())
        write_mesh_cli(output,
                       meshioplusplus::transform(
                           source, meshioplusplus::transform_from_matrix(r.mMatrix.data()),
                           has_flag(p, "rotate-data")),
                       opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        if (!output.empty())
            json.Field("output", output);
        json.Key("matrix");
        json.BeginArray();
        for (int row = 0; row < 4; ++row) {
            json.BeginArray();
            for (int col = 0; col < 4; ++col)
                json.Number(r.mMatrix[static_cast<std::size_t>(4 * row + col)]);
            json.EndArray();
        }
        json.EndArray();
        json.Field("initial_rms", r.mInitialRms);
        json.Field("rms", r.mRms);
        json.Field("iterations", r.mIterations);
        json.Field("num_pairs", r.mNumPairs);
        json.Field("converged", r.mConverged);
        json.Field("num_rejected", r.mNumRejected);
        cli_numbers_json(json, "candidate_rms", r.mCandidateRms);
        json.Field("chosen_candidate", r.mChosenCandidate);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        return 0;
    }
    char line[160];
    for (int row = 0; row < 4; ++row) {
        meshioplusplus::detail::snprintf_c(line, sizeof(line), "%14.9g %14.9g %14.9g %14.9g\n",
                                           r.mMatrix[static_cast<std::size_t>(row) * 4],
                                           r.mMatrix[static_cast<std::size_t>(row) * 4 + 1],
                                           r.mMatrix[static_cast<std::size_t>(row) * 4 + 2],
                                           r.mMatrix[static_cast<std::size_t>(row) * 4 + 3]);
        std::cout << line;
    }
    meshioplusplus::detail::snprintf_c(line, sizeof(line),
                                       "rms %.9g (from %.9g) after %lld iteration(s)%s\n", r.mRms,
                                       r.mInitialRms, static_cast<long long>(r.mIterations),
                                       r.mConverged ? "" : ", not converged");
    std::cout << line;
    for (const std::string& w : r.mWarnings)
        std::cout << "warning: " << w << "\n";
    return 0;
}

/// "x,y,z;x,y,z;..." as points.
std::vector<std::array<double, 3>> cli_triples(const std::string& rText, const char* pWhat) {
    std::vector<std::array<double, 3>> out;
    auto in = meshioplusplus::detail::make_classic_istringstream(rText);
    std::string item;
    while (std::getline(in, item, ';')) {
        if (item.find_first_not_of(" \t") == std::string::npos)
            continue;
        std::vector<double> v;
        auto row = meshioplusplus::detail::make_classic_istringstream(item);
        std::string tok;
        while (std::getline(row, tok, ','))
            v.push_back(meshioplusplus::detail::stod_c(tok));
        if (v.size() != 3)
            throw std::runtime_error(std::string("register-landmarks: ") + pWhat +
                                     " takes x,y,z;x,y,z;...");
        out.push_back({v[0], v[1], v[2]});
    }
    return out;
}

std::array<double, 3> cli_vec3(const CliParsed& rP, const char* pName, const char* pVerb,
                               const std::array<double, 3>& rDefault);  // below

// register-landmarks: the rigid motion laying picked points onto their
// targets (roadmap 7.3.2).
int cmd_register_landmarks(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, {
                                  {"weights", {}, true},
                                  {"mesh", {}, true},
                                  {"output", {}, true},
                                  {"output-format", {"-o"}, true},
                                  {"json", {}, false},
                              });
    if (p.positionals.size() != 2)
        throw std::runtime_error("register-landmarks requires SOURCE_POINTS TARGET_POINTS");
    std::vector<double> weights;
    if (has_opt(p, "weights")) {
        auto in = meshioplusplus::detail::make_classic_istringstream(opt_value(p, "weights"));
        std::string tok;
        while (std::getline(in, tok, ','))
            if (tok.find_first_not_of(" \t") != std::string::npos)
                weights.push_back(meshioplusplus::detail::stod_c(tok));
    }
    const meshioplusplus::LandmarkResult r =
        meshioplusplus::register_landmarks(cli_triples(p.positionals[0], "the source"),
                                           cli_triples(p.positionals[1], "the target"), weights);
    const std::string mesh = opt_value(p, "mesh"), output = opt_value(p, "output");
    const bool moved = !mesh.empty() && !output.empty();
    if (moved)
        write_mesh_cli(
            output,
            meshioplusplus::transform(read_mesh_cli(mesh, ""),
                                      meshioplusplus::transform_from_matrix(r.mMatrix.data())),
            opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        if (moved)
            json.Field("output", output);
        cli_matrix_json(json, "matrix", r.mMatrix);
        cli_numbers_json(json, "residuals", r.mResiduals);
        json.Field("rms", r.mRms);
        json.EndObject();
        return 0;
    }
    char line[160];
    for (int row = 0; row < 4; ++row) {
        meshioplusplus::detail::snprintf_c(line, sizeof(line), "%14.9g %14.9g %14.9g %14.9g\n",
                                           r.mMatrix[static_cast<std::size_t>(row) * 4],
                                           r.mMatrix[static_cast<std::size_t>(row) * 4 + 1],
                                           r.mMatrix[static_cast<std::size_t>(row) * 4 + 2],
                                           r.mMatrix[static_cast<std::size_t>(row) * 4 + 3]);
        std::cout << line;
    }
    meshioplusplus::detail::snprintf_c(line, sizeof(line), "rms %.9g over %zu pair(s)\n", r.mRms,
                                       r.mResiduals.size());
    std::cout << line;
    return 0;
}

// auto-align: pose a scan on its largest flat face, or a cylinder on its axis
// (roadmap 7.3.5).
int cmd_auto_align(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"angle-tolerance", {}, true},
                                          {"subdivisions", {}, true},
                                          {"region", {}, true},
                                          {"rotate-data", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("auto-align requires INFILE OUTFILE");
    meshioplusplus::AutoAlignOptions o;
    cli_opt_double(p, "angle-tolerance", o.mAngleToleranceDeg);
    cli_opt_int64(p, "subdivisions", o.mSubdivisions);
    o.mRegion = opt_value(p, "region");
    o.mRotateVectorData = has_flag(p, "rotate-data");
    meshioplusplus::AutoAlignResult r = meshioplusplus::auto_align(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        cli_matrix_json(json, "matrix", r.mMatrix);
        json.Field("mode", r.mMode);
        cli_numbers_json(json, "primary", {r.mPrimary.begin(), r.mPrimary.end()});
        cli_numbers_json(json, "secondary", {r.mSecondary.begin(), r.mSecondary.end()});
        cli_names_json(json, "warnings", r.mWarnings);
        json.Field("share", r.mShare);
        json.Field("face_share", r.mFaceShare);
        json.Field("axis_share", r.mAxisShare);
        json.Field("opening_area", r.mOpeningArea);
        json.EndObject();
        return 0;
    }
    char line[200];
    meshioplusplus::detail::snprintf_c(
        line, sizeof(line), "posed on its %s: %.4g of the area agrees (face %.4g, axis %.4g)\n",
        r.mMode == "face" ? "largest face" : "axis", r.mShare, r.mFaceShare, r.mAxisShare);
    std::cout << line;
    for (const std::string& w : r.mWarnings)
        std::cout << "warning: " << w << "\n";
    return 0;
}

// symmetry-plane: the plane a mesh is most nearly symmetric about (roadmap 7.3.6).
int cmd_symmetry_plane(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, {
                                  {"input-format", {"-i"}, true},
                                  {"seed-origin", {}, true},
                                  {"seed-normal", {}, true},
                                  {"tolerance", {}, true},
                                  {"min-share", {}, true},
                                  {"max-samples", {}, true},
                                  {"json", {}, false},
                              });
    if (p.positionals.size() != 1)
        throw std::runtime_error("symmetry-plane requires INFILE");
    if (has_opt(p, "seed-origin") != has_opt(p, "seed-normal"))
        throw std::runtime_error("symmetry-plane: --seed-origin and --seed-normal go together");
    meshioplusplus::SymmetryPlaneOptions o;
    o.mSeedOrigin = cli_vec3(p, "seed-origin", "symmetry-plane", o.mSeedOrigin);
    o.mSeedNormal = cli_vec3(p, "seed-normal", "symmetry-plane", o.mSeedNormal);
    cli_opt_double(p, "tolerance", o.mTolerance);
    cli_opt_double(p, "min-share", o.mMinShare);
    cli_opt_int64(p, "max-samples", o.mMaxSamples);
    const meshioplusplus::SymmetryPlaneResult r = meshioplusplus::find_symmetry_plane(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        cli_symmetry_json(json, r);
        return 0;
    }
    char line[240];
    meshioplusplus::detail::snprintf_c(
        line, sizeof(line), "plane through (%.9g, %.9g, %.9g) normal (%.9g, %.9g, %.9g)\n",
        r.mOrigin[0], r.mOrigin[1], r.mOrigin[2], r.mNormal[0], r.mNormal[1], r.mNormal[2]);
    std::cout << line;
    meshioplusplus::detail::snprintf_c(line, sizeof(line),
                                       "rms %.9g, %.4g of the samples within %.6g\n", r.mRms,
                                       r.mShare, r.mTolerance);
    std::cout << line;
    return 0;
}

// point-normals: normals of a point cloud by local plane fits. See
// operations/point_normals.hpp.
/// A mesh's points as flat `[x, y, z, ...]` (a planar mesh's `z` is 0).
std::vector<double> cli_flat_points(const Mesh& rMesh) {
    std::vector<double> out;
    const std::size_t n = rMesh.NumPoints();
    out.reserve(3 * n);
    for (std::size_t i = 0; i < n; ++i) {
        const meshioplusplus::detail::Vec3 p = meshioplusplus::detail::read_point(
            rMesh.Points(), rMesh.PointDim(), static_cast<std::int64_t>(i));
        out.insert(out.end(), {p[0], p[1], p[2]});
    }
    return out;
}

/// A vertex mesh of `rXyz` (flat triples) carrying the given point arrays.
Mesh cli_vertex_mesh(const std::vector<double>& rXyz,
                     const std::vector<std::pair<std::string, NDArray>>& rArrays) {
    const std::size_t n = rXyz.size() / 3;
    Mesh out;
    NDArray pts =
        meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Float64, {n, std::size_t{3}});
    std::copy(rXyz.begin(), rXyz.end(), pts.As<double>());
    out.AssignPoints(std::move(pts));
    NDArray conn =
        meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Int64, {n, std::size_t{1}});
    for (std::size_t i = 0; i < n; ++i)
        conn.As<std::int64_t>()[i] = static_cast<std::int64_t>(i);
    out.AddCellBlock("vertex", std::move(conn));
    for (const auto& kv : rArrays)
        out.AddPointData(kv.first, kv.second);
    return out;
}

NDArray cli_i64_array(const std::vector<std::int64_t>& rV) {
    NDArray a = meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Int64, {rV.size()});
    std::copy(rV.begin(), rV.end(), a.As<std::int64_t>());
    return a;
}

NDArray cli_f64_array(const std::vector<double>& rV, std::size_t Cols) {
    std::vector<std::size_t> shape = {rV.size() / Cols};
    if (Cols > 1)
        shape.push_back(Cols);
    NDArray a = meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Float64, shape);
    std::copy(rV.begin(), rV.end(), a.As<double>());
    return a;
}

int cmd_filter_points(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"outliers", {}, true},
                                          {"k", {}, true},
                                          {"std-ratio", {}, true},
                                          {"radius", {}, true},
                                          {"min-neighbors", {}, true},
                                          {"voxel", {}, true},
                                          {"voxel-mode", {}, true},
                                          {"poisson", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("filter-points requires INFILE OUTFILE");
    meshioplusplus::PointFilterOptions o;
    if (has_opt(p, "outliers")) {
        if (opt_value(p, "outliers") != "statistical")
            throw std::runtime_error("filter-points: --outliers must be 'statistical'");
        o.mStatisticalK = 16;
        cli_opt_int64(p, "k", o.mStatisticalK);
    }
    cli_opt_double(p, "std-ratio", o.mStdRatio);
    cli_opt_double(p, "radius", o.mRadius);
    cli_opt_int64(p, "min-neighbors", o.mMinNeighbors);
    cli_opt_double(p, "voxel", o.mVoxelSize);
    if (has_opt(p, "voxel-mode")) {
        const std::string vm = opt_value(p, "voxel-mode");
        if (vm == "nearest")
            o.mVoxelMode = meshioplusplus::VoxelMode::Nearest;
        else if (vm == "average")
            o.mVoxelMode = meshioplusplus::VoxelMode::Average;
        else
            throw std::runtime_error("filter-points: --voxel-mode must be 'nearest' or 'average'");
    }
    cli_opt_double(p, "poisson", o.mMinDistance);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::PointFilterResult r = meshioplusplus::filter_points(mesh, o);
    const std::int64_t kept = static_cast<std::int64_t>(r.mMesh.NumPoints());
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_kept", kept);
        json.Field("num_input", r.mNumInput);
        json.Field("num_removed_statistical", r.mNumRemovedStatistical);
        json.Field("num_removed_radius", r.mNumRemovedRadius);
        json.Field("num_removed_voxel", r.mNumRemovedVoxel);
        json.Field("num_removed_poisson", r.mNumRemovedPoisson);
        json.Key("warnings");
        json.BeginArray();
        for (const std::string& w : r.mWarnings)
            json.String(w);
        json.EndArray();
        json.EndObject();
        return 0;
    }
    std::cout << "kept " << kept << " of " << r.mNumInput << " points (statistical "
              << r.mNumRemovedStatistical << ", radius " << r.mNumRemovedRadius << ", voxel "
              << r.mNumRemovedVoxel << ", poisson " << r.mNumRemovedPoisson << " removed)\n";
    for (const std::string& w : r.mWarnings)
        std::cout << "  warning: " << w << "\n";
    return 0;
}

int cmd_cast_rays(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"direction", {}, true},
                                          {"max-distance", {}, true},
                                          {"region", {}, true},
                                          {"all-hits", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 3)
        throw std::runtime_error("cast-rays requires SURFACE RAYS and OUTFILE");
    const Mesh surface = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const Mesh rays = read_mesh_cli(p.positionals[1], opt_value(p, "input-format"));
    std::vector<double> directions;
    if (has_opt(p, "direction")) {
        auto in = meshioplusplus::detail::make_classic_istringstream(opt_value(p, "direction"));
        std::string item;
        while (std::getline(in, item, ','))
            directions.push_back(meshioplusplus::detail::stod_c(item));
        if (directions.size() != 3)
            throw std::runtime_error("cast-rays: --direction expects three numbers");
    } else if (rays.HasPointData("directions")) {
        const NDArray& d = rays.PointData("directions");
        for (std::size_t i = 0; i < d.Size(); ++i)
            directions.push_back(meshioplusplus::detail::read_double(d, i));
    } else {
        throw std::runtime_error(
            "cast-rays: give --direction X,Y,Z or a point array 'directions' in the rays file");
    }
    meshioplusplus::CastRaysOptions options;
    cli_opt_double(p, "max-distance", options.mMaxDistance);
    if (has_opt(p, "region"))
        options.mRegion = opt_value(p, "region");
    options.mAllHits = has_flag(p, "all-hits");
    const std::vector<double> origins = cli_flat_points(rays);
    const meshioplusplus::CastRaysResult r =
        meshioplusplus::cast_rays(surface, origins, directions, options);

    std::vector<double> xyz, distance, normal;
    std::vector<std::int64_t> index, cell;
    if (options.mAllHits) {
        xyz = r.mPoint;
        normal = r.mNormal;
        distance = r.mDistance;
        cell = r.mCell;
        index.reserve(r.mDistance.size());
        for (std::size_t i = 0; i < r.mHit.size(); ++i) {
            const std::int64_t count = r.mRayOffset[i + 1] - r.mRayOffset[i];
            for (std::int64_t k = 0; k < count; ++k)
                index.push_back(static_cast<std::int64_t>(i));
        }
    } else {
        for (std::size_t i = 0; i < r.mHit.size(); ++i) {
            if (!r.mHit[i])
                continue;
            xyz.insert(xyz.end(), r.mPoint.begin() + static_cast<std::ptrdiff_t>(3 * i),
                       r.mPoint.begin() + static_cast<std::ptrdiff_t>(3 * i + 3));
            normal.insert(normal.end(), r.mNormal.begin() + static_cast<std::ptrdiff_t>(3 * i),
                          r.mNormal.begin() + static_cast<std::ptrdiff_t>(3 * i + 3));
            distance.push_back(r.mDistance[i]);
            index.push_back(static_cast<std::int64_t>(i));
            cell.push_back(r.mCell[i]);
        }
    }
    const Mesh out = cli_vertex_mesh(xyz, {{"ray:index", cli_i64_array(index)},
                                           {"ray:distance", cli_f64_array(distance, 1)},
                                           {"ray:cell", cli_i64_array(cell)},
                                           {"ray:normal", cli_f64_array(normal, 3)}});
    write_mesh_cli(p.positionals[2], out, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[2]);
        json.Field("num_rays", static_cast<std::int64_t>(r.mHit.size()));
        json.Field("num_hits", r.mNumHits);
        json.EndObject();
        return 0;
    }
    std::cout << r.mNumHits << " of " << r.mHit.size() << " rays hit the surface\n";
    return 0;
}

int cmd_locate(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({io_flag_specs(), {{"tolerance", {}, true}, {"json", {}, false}}}));
    if (p.positionals.size() != 3)
        throw std::runtime_error("locate requires MESH POINTS and OUTFILE");
    const Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const Mesh points = read_mesh_cli(p.positionals[1], opt_value(p, "input-format"));
    meshioplusplus::LocatePointsOptions options;
    cli_opt_double(p, "tolerance", options.mTolerance);
    const std::vector<double> xyz_in = cli_flat_points(points);
    const meshioplusplus::LocatePointsResult r =
        meshioplusplus::locate_points(mesh, xyz_in, options);

    std::vector<double> xyz, bary;
    std::vector<std::int64_t> cell, nodes, index;
    for (std::size_t i = 0; i < r.mCell.size(); ++i) {
        if (r.mCell[i] < 0)
            continue;
        xyz.insert(xyz.end(), xyz_in.begin() + static_cast<std::ptrdiff_t>(3 * i),
                   xyz_in.begin() + static_cast<std::ptrdiff_t>(3 * i + 3));
        bary.insert(bary.end(), r.mBarycentric.begin() + static_cast<std::ptrdiff_t>(4 * i),
                    r.mBarycentric.begin() + static_cast<std::ptrdiff_t>(4 * i + 4));
        nodes.insert(nodes.end(), r.mNodes.begin() + static_cast<std::ptrdiff_t>(4 * i),
                     r.mNodes.begin() + static_cast<std::ptrdiff_t>(4 * i + 4));
        cell.push_back(r.mCell[i]);
        index.push_back(static_cast<std::int64_t>(i));
    }
    NDArray node_array = meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Int64,
                                                         {cell.size(), std::size_t{4}});
    std::copy(nodes.begin(), nodes.end(), node_array.As<std::int64_t>());
    const Mesh out = cli_vertex_mesh(xyz, {{"locate:cell", cli_i64_array(cell)},
                                           {"locate:nodes", node_array},
                                           {"locate:barycentric", cli_f64_array(bary, 4)}});
    write_mesh_cli(p.positionals[2], out, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[2]);
        json.Field("num_points", static_cast<std::int64_t>(r.mCell.size()));
        json.Field("num_located", r.mNumLocated);
        json.EndObject();
        return 0;
    }
    std::cout << r.mNumLocated << " of " << r.mCell.size() << " points lie inside the mesh\n";
    return 0;
}

std::string stats_g6(double v);  // defined with `cmd_stats` below

int cmd_mass(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({input_flag_specs(),
                                         {{"density", {}, true},
                                          {"density-array", {}, true},
                                          {"region", {}, true},
                                          {"thickness", {}, true},
                                          {"about", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 1)
        throw std::runtime_error("mass requires exactly INFILE");
    meshioplusplus::MassPropertiesOptions o;
    cli_opt_double(p, "density", o.mDensity);
    cli_opt_double(p, "thickness", o.mThickness);
    if (has_opt(p, "density-array"))
        o.mDensityArray = opt_value(p, "density-array");
    if (has_opt(p, "region"))
        o.mRegion = opt_value(p, "region");
    if (has_opt(p, "about"))
        o.mAbout = meshioplusplus::mass_about_from_name(opt_value(p, "about"));
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const meshioplusplus::MassPropertiesReport r = meshioplusplus::mass_properties(mesh, o);

    const auto vec = [](const double* pV, std::size_t N) {
        std::string t = "[";
        for (std::size_t k = 0; k < N; ++k)
            t += (k ? ", " : "") + stats_g6(pV[k]);
        return t + "]";
    };
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        const auto array = [&](const char* pKey, const double* pV, std::size_t N) {
            json.Key(pKey);
            json.BeginArray();
            for (std::size_t k = 0; k < N; ++k)
                json.Number(pV[k]);
            json.EndArray();
        };
        const auto entry = [&](const meshioplusplus::MassProperties& rP) {
            json.BeginObject();
            json.Field("name", rP.mName);
            json.Field("num_cells", rP.mNumCells);
            json.Field("measure", rP.mMeasure);
            json.Field("mass", rP.mMass);
            array("centre", rP.mCentre.data(), 3);
            array("inertia", rP.mInertia.data(), 6);
            array("principal_moments", rP.mPrincipalMoments.data(), 3);
            array("principal_axes", rP.mPrincipalAxes.data(), 9);
            array("gyration_radii", rP.mGyrationRadii.data(), 3);
            json.EndObject();
        };
        json.BeginObject();
        json.Field("kind", r.mKind);
        json.Key("total");
        entry(r.mTotal);
        json.Key("regions");
        json.BeginArray();
        for (const auto& rp : r.mRegions)
            entry(rp);
        json.EndArray();
        json.Key("warnings");
        json.BeginArray();
        for (const std::string& w : r.mWarnings)
            json.String(w);
        json.EndArray();
        json.EndObject();
        return 0;
    }
    const auto print = [&](const meshioplusplus::MassProperties& rP, const char* pIndent) {
        std::cout << pIndent << "cells:              " << rP.mNumCells << "\n";
        std::cout << pIndent
                  << (r.mKind == "shell" ? "area:               " : "volume:             ")
                  << stats_g6(rP.mMeasure) << "\n";
        std::cout << pIndent << "mass:               " << stats_g6(rP.mMass) << "\n";
        std::cout << pIndent << "centre of mass:     " << vec(rP.mCentre.data(), 3) << "\n";
        std::cout << pIndent << "inertia xx yy zz xy yz zx: " << vec(rP.mInertia.data(), 6) << "\n";
        std::cout << pIndent << "principal moments:  " << vec(rP.mPrincipalMoments.data(), 3)
                  << "\n";
        std::cout << pIndent << "gyration radii:     " << vec(rP.mGyrationRadii.data(), 3) << "\n";
    };
    std::cout << "<meshio++ mass properties: " << r.mKind << ">\n";
    print(r.mTotal, "  ");
    for (const auto& rp : r.mRegions) {
        std::cout << "  region '" << rp.mName << "':\n";
        print(rp, "    ");
    }
    for (const std::string& w : r.mWarnings)
        std::cout << "  warning: " << w << "\n";
    return 0;
}

int cmd_point_normals(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"k", {}, true},
                                          {"orientation", {}, true},
                                          {"viewpoint", {}, true},
                                          {"variation", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("point-normals requires INFILE OUTFILE");
    meshioplusplus::PointNormalsOptions o;
    cli_opt_int64(p, "k", o.mK);
    if (has_opt(p, "orientation"))
        o.mOrientation = meshioplusplus::normal_orientation_from_name(opt_value(p, "orientation"));
    if (has_opt(p, "viewpoint")) {
        std::vector<double> v;
        auto in = meshioplusplus::detail::make_classic_istringstream(opt_value(p, "viewpoint"));
        std::string item;
        while (std::getline(in, item, ','))
            v.push_back(meshioplusplus::detail::stod_c(item));
        if (v.size() != 3)
            throw std::runtime_error("point-normals: --viewpoint expects three numbers");
        o.mViewpoint = {v[0], v[1], v[2]};
    }
    o.mRecordVariation = has_flag(p, "variation");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::PointNormalsResult r = meshioplusplus::estimate_normals(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_degenerate", r.mNumDegenerate);
        json.Field("num_components", r.mNumComponents);
        json.EndObject();
        return 0;
    }
    std::cout << "normals of " << mesh.NumPoints() << " points";
    if (r.mNumComponents > 0)
        std::cout << " in " << r.mNumComponents << " piece(s)";
    if (r.mNumDegenerate > 0)
        std::cout << ", " << r.mNumDegenerate << " degenerate (NaN)";
    std::cout << "\n";
    return 0;
}

// reconstruct: a triangle surface through an oriented point cloud. See
// operations/reconstruct_surface.hpp.
int cmd_reconstruct(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"normals", {}, true},
                                          {"k", {}, true},
                                          {"cell-size", {}, true},
                                          {"resolution", {}, true},
                                          {"max-distance", {}, true},
                                          {"no-estimate", {}, false},
                                          {"normals-k", {}, true},
                                          {"max-cells", {}, true},
                                          {"method", {}, true},
                                          {"depth", {}, true},
                                          {"point-weight", {}, true},
                                          {"samples-per-node", {}, true},
                                          {"radii", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("reconstruct requires INFILE OUTFILE");
    meshioplusplus::ReconstructSurfaceOptions o;
    cli_opt_string(p, "normals", o.mNormalsName);
    cli_opt_int64(p, "k", o.mK);
    cli_opt_double(p, "cell-size", o.mCellSize);
    cli_opt_int64(p, "resolution", o.mResolution);
    cli_opt_double(p, "max-distance", o.mMaxDistance);
    o.mEstimateNormals = !has_flag(p, "no-estimate");
    cli_opt_int64(p, "normals-k", o.mNormalsK);
    cli_opt_int64(p, "max-cells", o.mMaxCells);
    if (has_opt(p, "method"))
        o.mMethod = meshioplusplus::reconstruct_method_from_name(opt_value(p, "method"));
    cli_opt_int64(p, "depth", o.mDepth);
    cli_opt_double(p, "point-weight", o.mPointWeight);
    cli_opt_double(p, "samples-per-node", o.mSamplesPerNode);
    if (has_opt(p, "radii"))
        o.mRadii = parse_doubles(opt_value(p, "radii"));
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::ReconstructSurfaceResult r = meshioplusplus::reconstruct_surface(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_samples", r.mNumSamples);
        json.Field("spacing", r.mSpacing);
        json.Field("cell_size", r.mCellSize);
        json.Field("max_distance", r.mMaxDistance);
        json.Field("num_lattice_points", r.mNumLatticePoints);
        json.Field("num_undefined", r.mNumUndefined);
        json.Field("num_triangles", r.mNumTriangles);
        json.Field("num_components", r.mNumComponents);
        json.Field("estimated_normals", r.mEstimatedNormals);
        json.Field("depth", r.mDepth);
        json.Field("num_leaves", r.mNumLeaves);
        json.Field("iso_value", r.mIsoValue);
        cli_numbers_json(json, "radii", r.mRadii);
        json.Field("num_unused", r.mNumUnused);
        json.EndObject();
        return 0;
    }
    std::cout << r.mNumTriangles << " triangles in " << r.mNumComponents << " piece(s) through "
              << r.mNumSamples << " samples" << (r.mEstimatedNormals ? " (normals estimated)" : "");
    if (r.mNumUnused > 0)
        std::cout << ", " << r.mNumUnused << " of them unused";
    std::cout << "\n";
    return 0;
}

// hull: the convex hull of a mesh's points. See operations/hull.hpp.
int cmd_hull(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({io_flag_specs(), {{"dimension", {}, true}, {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("hull requires INFILE OUTFILE");
    meshioplusplus::ConvexHullOptions o;
    if (has_opt(p, "dimension")) {
        const std::string d = opt_value(p, "dimension");
        if (d != "0" && d != "2" && d != "3")
            throw std::runtime_error("hull: --dimension must be 0, 2 or 3");
        o.mDimension = d[0] - '0';
    }
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::ConvexHullResult r = meshioplusplus::convex_hull(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("dimension", static_cast<std::int64_t>(r.mDimension));
        json.Field("num_vertices", r.mNumVertices);
        json.Field("num_facets", r.mNumFacets);
        json.Field("area", r.mArea);
        json.Field("volume", r.mVolume);
        json.Field("perimeter", r.mPerimeter);
        json.EndObject();
        return 0;
    }
    std::cout << r.mDimension << "-D hull: " << r.mNumVertices << " vertices, " << r.mNumFacets
              << (r.mDimension == 3 ? " triangles" : " edges") << "\n";
    return 0;
}

// delaunay: the Delaunay triangulation of a mesh's points in the x, y plane.
// See operations/hull.hpp.
int cmd_delaunay(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"max-size", {}, true},
                                          {"min-angle", {}, true},
                                          {"alpha", {}, true},
                                          {"constraints", {}, false},
                                          {"max-points", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("delaunay requires INFILE OUTFILE");
    meshioplusplus::Delaunay2dOptions o;
    cli_opt_double(p, "max-size", o.mMaxSize);
    cli_opt_double(p, "min-angle", o.mMinAngle);
    cli_opt_double(p, "alpha", o.mAlpha);
    o.mConstraints = has_flag(p, "constraints");
    cli_opt_int64(p, "max-points", o.mMaxPoints);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::Delaunay2dOptionsResult r = meshioplusplus::delaunay_2d(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_triangles", r.mNumTriangles);
        json.Field("num_duplicates", r.mNumDuplicates);
        json.Field("num_boundary", r.mNumBoundary);
        json.Field("num_trimmed", r.mNumTrimmed);
        json.Field("num_unused", r.mNumUnused);
        json.Field("num_constraint_edges", r.mNumConstraintEdges);
        json.Field("num_added", r.mNumAdded);
        json.Field("num_forced", r.mNumForced);
        json.Field("num_unresolved", r.mNumUnresolved);
        json.Field("least_angle", r.mLeastAngle);
        json.Field("longest_edge", r.mLongestEdge);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        return 0;
    }
    std::cout << "Delaunay triangulation: " << r.mNumTriangles << " triangles";
    if (r.mNumDuplicates > 0)
        std::cout << ", " << r.mNumDuplicates << " duplicate point(s) left out";
    if (r.mNumAdded > 0)
        std::cout << ", " << r.mNumAdded << " point(s) added";
    std::cout << "\n";
    cli_print_warnings(std::cout, "warning: ", r.mWarnings);
    return 0;
}

// delaunay-3d: the Delaunay tetrahedra of a mesh's points. See operations/hull.hpp.
int cmd_delaunay_3d(const std::vector<std::string>& rArgs) {
    auto p =
        cli_parse(rArgs, cli_specs({io_flag_specs(), {{"alpha", {}, true}, {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("delaunay-3d requires INFILE OUTFILE");
    meshioplusplus::Delaunay3dOptions o;
    cli_opt_double(p, "alpha", o.mAlpha);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::Delaunay3dResult r = meshioplusplus::delaunay_3d(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_tetrahedra", r.mNumTetrahedra);
        json.Field("num_duplicates", r.mNumDuplicates);
        json.Field("num_trimmed", r.mNumTrimmed);
        json.Field("num_unused", r.mNumUnused);
        json.Field("num_hull_facets", r.mNumHullFacets);
        json.Field("num_boundary_facets", r.mNumBoundaryFacets);
        json.Field("num_open_edges", r.mNumOpenEdges);
        json.Field("num_non_manifold_edges", r.mNumNonManifoldEdges);
        json.Field("volume", r.mVolume);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        return 0;
    }
    std::cout << "Delaunay tetrahedra: " << r.mNumTetrahedra;
    if (r.mNumDuplicates > 0)
        std::cout << ", " << r.mNumDuplicates << " duplicate point(s) left out";
    std::cout << "; volume " << r.mVolume << "\n";
    cli_print_warnings(std::cout, "warning: ", r.mWarnings);
    return 0;
}

// coordinates: positions, vector and tensor fields in cylindrical or spherical
// components about an axis. See operations/coordinates.hpp.
// subdivide-surface: Loop or Catmull-Clark subdivision with Hoppe crease and
// boundary rules. See operations/subdivide_surface.hpp and doc/subdivide_surface.md.
int cmd_subdivide_surface(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"scheme", {}, true},
                                          {"levels", {}, true},
                                          {"crease-angle", {}, true},
                                          {"no-preserve-boundary", {}, false},
                                          {"no-interpolate", {}, false},
                                          {"record-parent-ids", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("subdivide-surface requires INFILE OUTFILE");
    meshioplusplus::SubdivideSurfaceOptions o;
    if (has_opt(p, "scheme"))
        o.mScheme = meshioplusplus::subdivision_scheme_from_name(opt_value(p, "scheme"));
    cli_opt_int(p, "levels", o.mLevels);
    cli_opt_double(p, "crease-angle", o.mCreaseAngle);
    o.mPreserveBoundary = !has_flag(p, "no-preserve-boundary");
    o.mInterpolatePointData = !has_flag(p, "no-interpolate");
    o.mRecordParentIds = has_flag(p, "record-parent-ids");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::SubdivideSurfaceResult r = meshioplusplus::subdivide_surface(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        std::int64_t num_cells = 0;
        for (std::size_t b = 0; b < r.mMesh.NumCellBlocks(); ++b)
            num_cells += static_cast<std::int64_t>(r.mMesh.Cells(b).NumCells());
        json.Field("num_cells", num_cells);
        json.Field("num_crease_edges", r.mNumCreaseEdges);
        json.Field("num_boundary_edges", r.mNumBoundaryEdges);
        json.EndObject();
        return 0;
    }
    for (const std::string& r_w : r.mWarnings)
        std::cerr << "warning: " << r_w << "\n";
    std::cout << "subdivided: " << r.mNumCreaseEdges << " crease edge(s), " << r.mNumBoundaryEdges
              << " boundary edge(s)\n";
    return 0;
}

// convert-units: every declared field (field_data "meshio:unit:<array>") and
// the points to a consistent unit system. See operations/units.hpp and doc/units.md.
int cmd_convert_units(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({io_flag_specs(),
                          {{"system", {}, true}, {"lenient", {}, false}, {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("convert-units requires INFILE OUTFILE");
    meshioplusplus::ConvertUnitsOptions o;
    o.mSystem = opt_value(p, "system", "SI");
    o.mStrict = !has_flag(p, "lenient");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::ConvertUnitsResult r = meshioplusplus::convert_units(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("system", o.mSystem);
        json.Field("num_arrays_converted", r.mNumArraysConverted);
        json.EndObject();
        return 0;
    }
    for (const std::string& r_w : r.mWarnings)
        std::cerr << "warning: " << r_w << "\n";
    std::cout << o.mSystem << ": " << r.mNumArraysConverted << " array(s) converted\n";
    return 0;
}

// mesh-boolean: A op B of two closed, oriented triangle surfaces through the
// registered boolean provider. See operations/mesh_boolean.hpp and doc/mesh_boolean.md.
int cmd_mesh_boolean(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs,
                       cli_specs({io_flag_specs(),
                                  {{"op", {}, true}, {"backend", {}, true}, {"json", {}, false}}}));
    if (p.positionals.size() != 3)
        throw std::runtime_error("mesh-boolean requires A B OUTFILE");
    meshioplusplus::MeshBooleanOptions o;
    o.mOp = meshioplusplus::boolean_op_from_name(opt_value(p, "op", "union"));
    o.mBackend = opt_value(p, "backend");
    Mesh a = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    Mesh b = read_mesh_cli(p.positionals[1], opt_value(p, "input-format"));
    meshioplusplus::MeshBooleanResult r = meshioplusplus::mesh_boolean(a, b, o);
    write_mesh_cli(p.positionals[2], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[2]);
        json.Field("backend", r.mBackend);
        json.Field("num_triangles", r.mNumTriangles);
        json.EndObject();
        return 0;
    }
    std::cout << r.mBackend << ": " << r.mNumTriangles << " triangle(s)\n";
    return 0;
}

int cmd_coordinates(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"system", {}, true},
                                          {"axis", {}, true},
                                          {"origin", {}, true},
                                          {"reference", {}, true},
                                          {"arrays", {}, true},
                                          {"inverse", {}, false},
                                          {"no-record", {}, false},
                                          {"target-crs", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("coordinates requires INFILE OUTFILE");
    meshioplusplus::CoordinateOptions o;
    const std::string system = has_opt(p, "system") ? opt_value(p, "system") : "cylindrical";
    o.mSystem = meshioplusplus::coordinate_system_from_name(system);
    const auto vec3 = [&](const char* pName, std::array<double, 3>& rOut) {
        if (!has_opt(p, pName))
            return;
        std::vector<double> v;
        auto in = meshioplusplus::detail::make_classic_istringstream(opt_value(p, pName));
        std::string item;
        while (std::getline(in, item, ','))
            v.push_back(meshioplusplus::detail::stod_c(item));
        if (v.size() != 3)
            throw std::runtime_error(std::string("coordinates: --") + pName +
                                     " expects three numbers");
        rOut = {v[0], v[1], v[2]};
    };
    vec3("axis", o.mAxis);
    vec3("origin", o.mOrigin);
    vec3("reference", o.mReference);
    if (has_opt(p, "arrays")) {
        auto in = meshioplusplus::detail::make_classic_istringstream(opt_value(p, "arrays"));
        std::string name;
        while (std::getline(in, name, ','))
            if (!name.empty())
                o.mArrays.push_back(name);
    }
    o.mInverse = has_flag(p, "inverse");
    o.mRecordCoordinates = !has_flag(p, "no-record");
    o.mTargetCrs = opt_value(p, "target-crs");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::CoordinateResult r = meshioplusplus::convert_coordinates(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("system", system);
        json.Field("num_arrays", r.mNumArrays);
        json.Field("num_singular", r.mNumSingular);
        json.EndObject();
        return 0;
    }
    std::cout << system << " components: " << r.mNumArrays << " array(s) rewritten, "
              << r.mNumSingular << " point(s) on the axis\n";
    return 0;
}

// geodesic: the surface distance from source points by the heat method. See
// operations/geodesic.hpp and doc/geodesic.md.
int cmd_geodesic(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"source", {}, true},
                                          {"source-region", {}, true},
                                          {"time-factor", {}, true},
                                          {"tolerance", {}, true},
                                          {"max-iterations", {}, true},
                                          {"intrinsic-delaunay", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("geodesic requires INFILE OUTFILE");
    meshioplusplus::GeodesicOptions o;
    if (has_opt(p, "source")) {
        const std::string text = opt_value(p, "source");
        std::size_t at = 0;
        while (at <= text.size()) {
            const std::size_t comma = std::min(text.find(',', at), text.size());
            const std::string item = text.substr(at, comma - at);
            if (item.find_first_not_of(" \t") != std::string::npos) {
                try {
                    o.mSources.push_back(std::stoll(item));
                } catch (const std::exception&) {
                    throw std::runtime_error("geodesic: --source expects comma-separated integers");
                }
            }
            at = comma + 1;
        }
    }
    o.mSourceRegion = opt_value(p, "source-region");
    cli_opt_double(p, "time-factor", o.mTimeFactor);
    cli_opt_double(p, "tolerance", o.mTolerance);
    cli_opt_int64(p, "max-iterations", o.mMaxIterations);
    o.mIntrinsicDelaunay = has_flag(p, "intrinsic-delaunay");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::GeodesicResult r = meshioplusplus::geodesic_distance(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_sources", r.mNumSources);
        json.Field("num_unreached", r.mNumUnreached);
        json.Field("num_degenerate", r.mNumDegenerate);
        json.Field("max_distance", r.mMaxDistance);
        json.Field("time_step", r.mTimeStep);
        json.Field("heat_iterations", r.mHeatIterations);
        json.Field("poisson_iterations", r.mPoissonIterations);
        json.Field("converged", r.mConverged);
        json.EndObject();
        return 0;
    }
    char buf[64];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.6g", r.mMaxDistance);
    std::cout << "geodesic distance from " << r.mNumSources << " source(s): max " << buf << ", "
              << r.mNumUnreached << " unreached point(s)\n";
    return 0;
}

// streamlines: lines along a point vector field, as a mesh of segments. See
// operations/streamlines.hpp and doc/streamlines.md.
int cmd_streamlines(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"array", {}, true},
                                          {"seeds", {}, true},
                                          {"seed-points", {}, true},
                                          {"direction", {}, true},
                                          {"integrator", {}, true},
                                          {"step", {}, true},
                                          {"max-length", {}, true},
                                          {"max-steps", {}, true},
                                          {"terminal-speed", {}, true},
                                          {"tolerance", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("streamlines requires INFILE OUTFILE");
    if (!has_opt(p, "array"))
        throw std::runtime_error("streamlines requires --array NAME");
    meshioplusplus::StreamlinesOptions o;
    o.mArray = opt_value(p, "array");
    cli_opt_int64(p, "seeds", o.mSeeds);
    if (has_opt(p, "seed-points")) {
        // "x,y,z;x,y,z": one seed per semicolon-separated triple.
        const std::string text = opt_value(p, "seed-points");
        std::size_t at = 0;
        while (at <= text.size()) {
            const std::size_t semi = std::min(text.find(';', at), text.size());
            const std::string triple = text.substr(at, semi - at);
            at = semi + 1;
            if (triple.find_first_not_of(" \t") == std::string::npos)
                continue;
            std::size_t from = 0;
            std::vector<double> v;
            while (from <= triple.size()) {
                const std::size_t comma = std::min(triple.find(',', from), triple.size());
                try {
                    v.push_back(meshioplusplus::detail::stod_c(triple.substr(from, comma - from)));
                } catch (const std::exception&) {
                    throw std::runtime_error("streamlines: --seed-points expects x,y,z;x,y,z");
                }
                from = comma + 1;
            }
            if (v.size() == 2)
                v.push_back(0.0);
            if (v.size() != 3)
                throw std::runtime_error("streamlines: --seed-points expects x,y,z;x,y,z");
            o.mSeedPoints.insert(o.mSeedPoints.end(), v.begin(), v.end());
        }
    }
    const std::string direction = opt_value(p, "direction", "both");
    if (direction == "both")
        o.mDirection = meshioplusplus::StreamlineDirection::Both;
    else if (direction == "forward")
        o.mDirection = meshioplusplus::StreamlineDirection::Forward;
    else if (direction == "backward")
        o.mDirection = meshioplusplus::StreamlineDirection::Backward;
    else
        throw std::runtime_error("streamlines: --direction is both, forward or backward");
    const std::string integrator = opt_value(p, "integrator", "rk4");
    if (integrator == "rk4")
        o.mIntegrator = meshioplusplus::StreamlineIntegrator::RK4;
    else if (integrator == "rk45")
        o.mIntegrator = meshioplusplus::StreamlineIntegrator::RK45;
    else
        throw std::runtime_error("streamlines: --integrator is rk4 or rk45");
    cli_opt_double(p, "step", o.mStep);
    cli_opt_double(p, "max-length", o.mMaxLength);
    cli_opt_int64(p, "max-steps", o.mMaxSteps);
    cli_opt_double(p, "terminal-speed", o.mTerminalSpeed);
    cli_opt_double(p, "tolerance", o.mTolerance);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::StreamlinesResult r = meshioplusplus::streamlines(mesh, o);
    const std::int64_t num_points = static_cast<std::int64_t>(r.mMesh.NumPoints());
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_lines", r.mNumLines);
        json.Field("num_points", num_points);
        json.Field("num_seeds_outside", r.mNumSeedsOutside);
        json.Field("dim", static_cast<std::int64_t>(r.mDim));
        json.EndObject();
        return 0;
    }
    std::cout << "traced " << r.mNumLines << " streamline(s), " << num_points << " point(s)";
    if (r.mNumSeedsOutside > 0)
        std::cout << ", " << r.mNumSeedsOutside << " seed(s) outside the mesh";
    std::cout << "\n";
    return 0;
}

// parameterize: a UV atlas of a triangle surface. See operations/parameterize.hpp
// and doc/parameterize.md.
// bake-texture: a point or cell array baked into a texture through uv. See
// operations/bake_texture.hpp and doc/bake_texture.md.
int cmd_bake_texture(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"array", {}, true},
                                          {"width", {}, true},
                                          {"height", {}, true},
                                          {"cmap", {}, true},
                                          {"vmin", {}, true},
                                          {"vmax", {}, true},
                                          {"component", {}, true},
                                          {"image", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("bake-texture requires INFILE OUTFILE");
    if (!has_opt(p, "array"))
        throw std::runtime_error("bake-texture requires --array NAME");
    meshioplusplus::BakeTextureOptions o;
    o.mArray = opt_value(p, "array");
    cli_opt_int64(p, "width", o.mWidth);
    cli_opt_int64(p, "height", o.mHeight);
    if (has_opt(p, "cmap"))
        o.mCmap = opt_value(p, "cmap");
    if (has_opt(p, "vmin")) {
        double v = 0.0;
        cli_opt_double(p, "vmin", v);
        o.mVMin = v;
    }
    if (has_opt(p, "vmax")) {
        double v = 0.0;
        cli_opt_double(p, "vmax", v);
        o.mVMax = v;
    }
    cli_opt_int64(p, "component", o.mComponent);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const meshioplusplus::BakeTextureResult r = meshioplusplus::bake_texture(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_opt(p, "image")) {
        const meshioplusplus::NDArray& png = r.mMesh.FieldData("texture:png");
        auto os =
            meshioplusplus::detail::make_classic_ofstream(opt_value(p, "image"), std::ios::binary);
        if (!os)
            throw std::runtime_error("cannot write " + opt_value(p, "image"));
        os.write(reinterpret_cast<const char*>(png.Data()),
                 static_cast<std::streamsize>(png.Size()));
    }
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("vmin", r.mVMin);
        json.Field("vmax", r.mVMax);
        json.Field("covered_pixels", r.mCoveredPixels);
        json.EndObject();
        return 0;
    }
    char lo[64], hi[64];
    meshioplusplus::detail::snprintf_c(lo, sizeof(lo), "%.6g", r.mVMin);
    meshioplusplus::detail::snprintf_c(hi, sizeof(hi), "%.6g", r.mVMax);
    std::cout << r.mCoveredPixels << " pixel(s) covered, range [" << lo << ", " << hi << "]\n";
    return 0;
}

int cmd_parameterize(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"padding", {}, true},
                                          {"max-depth", {}, true},
                                          {"max-stretch", {}, true},
                                          {"method", {}, true},
                                          {"slim-iterations", {}, true},
                                          {"pack-method", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("parameterize requires INFILE OUTFILE");
    meshioplusplus::ParameterizeOptions o;
    cli_opt_double(p, "padding", o.mPadding);
    cli_opt_int64(p, "max-depth", o.mMaxDepth);
    cli_opt_double(p, "max-stretch", o.mMaxStretch);
    if (has_opt(p, "method"))
        o.mMethod = meshioplusplus::parameterize_method_from_name(opt_value(p, "method"));
    cli_opt_int64(p, "slim-iterations", o.mSlimIterations);
    if (has_opt(p, "pack-method"))
        o.mPackMethod = meshioplusplus::pack_method_from_name(opt_value(p, "pack-method"));
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::ParameterizeResult r = meshioplusplus::parameterize(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_charts", r.mNumCharts);
        json.Field("num_flipped", r.mNumFlipped);
        json.Field("stretch", r.mStretch);
        json.Field("packing_efficiency", r.mPackingEfficiency);
        json.Field("num_seam_points", r.mNumSeamPoints);
        json.Field("distortion", r.mDistortion);
        json.EndObject();
        return 0;
    }
    char stretch[64], packing[64];
    meshioplusplus::detail::snprintf_c(stretch, sizeof(stretch), "%.6g", r.mStretch);
    meshioplusplus::detail::snprintf_c(packing, sizeof(packing), "%.3g", r.mPackingEfficiency);
    std::cout << r.mNumCharts << " chart(s), " << r.mNumFlipped << " flipped triangle(s), stretch "
              << stretch << ", packing " << packing << ", " << r.mNumSeamPoints
              << " seam point(s)\n";
    return 0;
}

// graph: the node / clique / cell graph as a METIS or Scotch graph file. See
// operations/adjacency.hpp and doc/adjacency.md.
int cmd_graph(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({input_flag_specs(),
                          {{"kind", {}, true}, {"format", {}, true}, {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("graph requires INFILE OUTFILE");
    const std::string kind = has_opt(p, "kind") ? opt_value(p, "kind") : "node";
    const meshioplusplus::AdjacencyKind k = meshioplusplus::adjacency_kind_from_name(kind);
    const std::string& out_path = p.positionals[1];
    const meshioplusplus::GraphFormat f =
        has_opt(p, "format") ? meshioplusplus::graph_format_from_name(opt_value(p, "format"))
                             : meshioplusplus::graph_format_for_path(out_path);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const meshioplusplus::GraphSummary s =
        meshioplusplus::write_graph(out_path, meshioplusplus::adjacency(mesh, k), f);
    const char* format_name = f == meshioplusplus::GraphFormat::Metis ? "metis" : "scotch";
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", out_path);
        json.Field("kind", kind);
        json.Field("format", std::string(format_name));
        json.Field("num_vertices", s.mNumVertices);
        json.Field("num_edges", s.mNumEdges);
        json.Field("max_degree", s.mMaxDegree);
        json.EndObject();
        return 0;
    }
    std::cout << kind << " graph -> " << out_path << " (" << format_name << "): " << s.mNumVertices
              << " vertices, " << s.mNumEdges << " edges, max degree " << s.mMaxDegree << "\n";
    return 0;
}

int cmd_periodic(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({input_flag_specs(),
                                         {{"slave", {}, true},
                                          {"master", {}, true},
                                          {"translate", {}, true},
                                          {"rotate", {}, true},
                                          {"origin", {}, true},
                                          {"matrix", {}, true},
                                          {"atol", {}, true},
                                          {"allow-incomplete", {}, false},
                                          {"output", {"-o"}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 1)
        throw std::runtime_error("periodic requires exactly INFILE");
    if (!has_opt(p, "slave") || !has_opt(p, "master"))
        throw std::runtime_error("periodic requires --slave and --master");
    if (!has_opt(p, "matrix") && !has_opt(p, "translate") && !has_opt(p, "rotate"))
        throw std::runtime_error("periodic: give a transform: --translate, --rotate or --matrix");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::PeriodicOptions options;
    if (has_opt(p, "matrix")) {
        const std::vector<double> m = cli_numbers(opt_value(p, "matrix"), 16, "--matrix");
        options.mTransform = meshioplusplus::transform_from_matrix(m.data());
    } else {
        meshioplusplus::AffineTransform xf;
        if (has_opt(p, "rotate")) {
            const std::string text = opt_value(p, "rotate");
            double ax = 0.0, ay = 0.0, az = 0.0, deg = 0.0;
            const auto comma = text.find(',');
            const std::string head = text.substr(0, comma);
            if (comma != std::string::npos && (head == "x" || head == "y" || head == "z")) {
                (head == "x" ? ax : head == "y" ? ay : az) = 1.0;
                deg = meshioplusplus::detail::stod_c(text.substr(comma + 1));
            } else {
                const std::vector<double> v = cli_numbers(text, 4, "--rotate");
                ax = v[0];
                ay = v[1];
                az = v[2];
                deg = v[3];
            }
            std::vector<double> o = {0.0, 0.0, 0.0};
            if (has_opt(p, "origin"))
                o = cli_numbers(opt_value(p, "origin"), 3, "--origin");
            const double rad = deg * std::numbers::pi / 180.0;
            xf = meshioplusplus::transform_compose(
                meshioplusplus::transform_translation(o[0], o[1], o[2]),
                meshioplusplus::transform_compose(
                    meshioplusplus::transform_rotation(ax, ay, az, rad),
                    meshioplusplus::transform_translation(-o[0], -o[1], -o[2])));
        }
        if (has_opt(p, "translate")) {
            const std::vector<double> t = cli_numbers(opt_value(p, "translate"), 3, "--translate");
            xf = meshioplusplus::transform_compose(
                meshioplusplus::transform_translation(t[0], t[1], t[2]), xf);
        }
        options.mTransform = xf;
    }
    cli_opt_double(p, "atol", options.mAtol);
    options.mRequireComplete = !has_flag(p, "allow-incomplete");
    meshioplusplus::RegionSelector slave;
    slave.mName = opt_value(p, "slave");
    meshioplusplus::RegionSelector master;
    master.mName = opt_value(p, "master");
    const meshioplusplus::PeriodicPairs r =
        meshioplusplus::match_periodic_nodes(mesh, slave, master, options);
    const std::size_t n = r.mSlave.Size();
    const std::int64_t* ps = n ? r.mSlave.As<std::int64_t>() : nullptr;
    const std::int64_t* pm = n ? r.mMaster.As<std::int64_t>() : nullptr;

    if (has_opt(p, "output")) {
        auto out = meshioplusplus::detail::make_classic_ofstream(opt_value(p, "output"));
        if (!out)
            throw std::runtime_error("periodic: cannot open '" + opt_value(p, "output") + "'");
        out << "# slave,master\n";
        for (std::size_t i = 0; i < n; ++i)
            out << ps[i] << "," << pm[i] << "\n";
    }
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_pairs", n);
        json.Key("pairs");
        json.BeginArray();
        for (std::size_t i = 0; i < n; ++i) {
            json.BeginArray();
            json.Int(ps[i]);
            json.Int(pm[i]);
            json.EndArray();
        }
        json.EndArray();
        json.Key("unmatched");
        json.BeginArray();
        for (std::size_t i = 0; i < r.mUnmatched.Size(); ++i)
            json.Int(r.mUnmatched.As<std::int64_t>()[i]);
        json.EndArray();
        json.Field("num_fixed", r.mNumFixed);
        json.Field("max_residual", r.mMaxResidual);
        json.EndObject();
        return 0;
    }
    std::cout << "periodic pairs " << slave.mName << " -> " << master.mName << ": " << n << "\n";
    std::cout << "  unmatched slave nodes: " << r.mUnmatched.Size() << "\n";
    std::cout << "  fixed points:          " << r.mNumFixed << "\n";
    char res[32];
    meshioplusplus::detail::snprintf_c(res, sizeof(res), "%.3g", r.mMaxResidual);
    std::cout << "  max residual:          " << res << "\n";
    if (!has_opt(p, "output")) {
        for (std::size_t i = 0; i < n && i < 20; ++i)
            std::cout << "  " << ps[i] << " -> " << pm[i] << "\n";
        if (n > 20)
            std::cout << "  ... (" << n - 20 << " more; use --output or --json)\n";
    }
    return 0;
}

int cmd_repair(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"no-fix-orientation", {}, false},
                                          {"no-orient-outward", {}, false},
                                          {"no-fill-holes", {}, false},
                                          {"no-split-non-manifold", {}, false},
                                          {"max-hole-edges", {}, true},
                                          {"weld-tolerance", {}, true},
                                          {"record-provenance", {}, false},
                                          {"fill-style", {}, true},
                                          {"orient", {}, true},
                                          {"max-hole-size", {}, true},
                                          {"no-refine", {}, false},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("repair requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::RepairOptions options;
    options.mFixOrientation = !has_flag(p, "no-fix-orientation");
    options.mOrientOutward = !has_flag(p, "no-orient-outward");
    options.mFillHoles = !has_flag(p, "no-fill-holes");
    options.mSplitNonManifold = !has_flag(p, "no-split-non-manifold");
    cli_opt_int64(p, "max-hole-edges", options.mMaxHoleEdges);
    cli_opt_double(p, "weld-tolerance", options.mWeldTolerance);
    options.mRecordProvenance = has_flag(p, "record-provenance");
    if (has_opt(p, "fill-style"))
        options.mFillStyle =
            meshioplusplus::repair_fill_style_from_name(opt_value(p, "fill-style"));

    cli_opt_string(p, "orient", options.mOrient);
    cli_opt_double(p, "max-hole-size", options.mMaxHoleSize);
    options.mRefineHoles = !has_flag(p, "no-refine");

    meshioplusplus::RepairResult r = meshioplusplus::repair(mesh, options);

    if (!has_flag(p, "quiet")) {
        auto quality_line = [](const meshioplusplus::SurfaceQuality& q) {
            if (q.mWatertight)
                return std::string("watertight");
            return std::to_string(q.mBoundaryEdges) + " boundary / " +
                   std::to_string(q.mNonManifoldEdges) + " non-manifold / " +
                   std::to_string(q.mInconsistentPairs) + " inconsistent edge(s), " +
                   std::to_string(q.mDegenerateTriangles) + " degenerate triangle(s)";
        };
        std::cout << "repair\n";
        std::cout << "  before:              " << quality_line(r.mQualityBefore) << "\n";
        std::cout << "  after:               " << quality_line(r.mQualityAfter) << "\n";
        std::cout << "  triangles rewound:   " << r.mNumFlipped << "\n";
        std::cout << "  components:          " << r.mNumComponents << " (largest "
                  << r.mLargestComponent << ", " << r.mNumOrientedOutward << " oriented outward, "
                  << r.mNumUnorientable << " unorientable)\n";
        std::cout << "  vertices split:      " << r.mNumVerticesSplit << "\n";
        std::cout << "  holes:               " << r.mNumHolesFilled << " filled, "
                  << r.mNumHolesSkipped << " skipped (of " << r.mNumHolesDetected << " detected)\n";
        std::cout << "  added:               " << r.mNumFacesAdded << " face(s), "
                  << r.mNumPointsAdded << " point(s)\n";
        if (r.mPointsWelded > 0)
            std::cout << "  points welded:       " << r.mPointsWelded << "\n";
    }

    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

// The repair verbs exit with 0 when nothing of what they mend is left, 1 when some
// is (the output is written all the same) and 2 when they could not run.

/// What a repair verb hands to `cli_repair_verb`.
struct CliRepairOutcome {
    Mesh mMesh;
    std::string mJson;
    std::string mSummary;
    bool mDefectsRemain = false;
};

template <class TResult>
CliRepairOutcome cli_repair_outcome(TResult&& rR) {
    return {std::move(rR.mMesh), meshioplusplus::repair_step_report_json(rR),
            meshioplusplus::repair_step_summary(rR), rR.mDefectsRemain};
}

template <class TOperation>
int cli_repair_verb(const std::vector<std::string>& rArgs, const char* pVerb,
                    const std::vector<CliOptSpec>& rSpecs, TOperation Run) {
    try {
        auto p = cli_parse(
            rArgs,
            cli_specs({io_flag_specs(), rSpecs, {{"json", {}, false}, {"quiet", {"-q"}, false}}}));
        if (p.positionals.size() != 2)
            throw std::runtime_error(std::string(pVerb) + " requires INFILE and OUTFILE");
        const Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
        const CliRepairOutcome r = Run(mesh, p);
        write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
        if (has_flag(p, "json"))
            std::cout << r.mJson << "\n";
        else if (!has_flag(p, "quiet"))
            std::cout << pVerb << "\n" << r.mSummary;
        return r.mDefectsRemain ? 1 : 0;
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 2;
    }
}

int cmd_split_non_manifold(const std::vector<std::string>& rArgs) {
    return cli_repair_verb(
        rArgs, "split-non-manifold",
        {{"no-vertices", {}, false}, {"no-edges", {}, false}, {"record-parent-ids", {}, false}},
        [](const Mesh& rMesh, const CliParsed& rP) {
            meshioplusplus::SplitNonManifoldOptions options;
            options.mVertices = !has_flag(rP, "no-vertices");
            options.mEdges = !has_flag(rP, "no-edges");
            options.mRecordParentIds = has_flag(rP, "record-parent-ids");
            return cli_repair_outcome(meshioplusplus::split_non_manifold(rMesh, options));
        });
}

int cmd_fill_holes(const std::vector<std::string>& rArgs) {
    return cli_repair_verb(
        rArgs, "fill-holes",
        {{"max-hole-edges", {}, true},
         {"max-hole-size", {}, true},
         {"absolute", {}, false},
         {"fill-style", {}, true},
         {"no-refine", {}, false},
         {"density", {}, true},
         {"keep-boundaries", {}, true},
         {"fill-value", {}, true},
         {"region-for-new-cells", {}, true},
         {"record-parent-ids", {}, false}},
        [](const Mesh& rMesh, const CliParsed& rP) {
            meshioplusplus::FillHolesOptions options;
            cli_opt_int64(rP, "max-hole-edges", options.mMaxHoleEdges);
            cli_opt_double(rP, "max-hole-size", options.mMaxHoleSize);
            options.mRelative = !has_flag(rP, "absolute");
            if (has_opt(rP, "fill-style"))
                options.mFillStyle =
                    meshioplusplus::repair_fill_style_from_name(opt_value(rP, "fill-style"));
            options.mRefine = !has_flag(rP, "no-refine");
            cli_opt_double(rP, "density", options.mDensity);
            options.mKeepBoundaries = data_split_names(opt_value(rP, "keep-boundaries"));
            cli_opt_double(rP, "fill-value", options.mFillValue);
            cli_opt_string(rP, "region-for-new-cells", options.mRegionForNewCells);
            options.mRecordParentIds = has_flag(rP, "record-parent-ids");
            return cli_repair_outcome(meshioplusplus::fill_holes(rMesh, options));
        });
}

int cmd_fix_cell_orientation(const std::vector<std::string>& rArgs) {
    return cli_repair_verb(
        rArgs, "fix-cell-orientation", {{"types", {}, true}},
        [](const Mesh& rMesh, const CliParsed& rP) {
            meshioplusplus::FixCellOrientationOptions options;
            options.mTypes = data_split_names(opt_value(rP, "types"));
            return cli_repair_outcome(meshioplusplus::fix_cell_orientation(rMesh, options));
        });
}

int cmd_stitch(const std::vector<std::string>& rArgs) {
    return cli_repair_verb(rArgs, "stitch",
                           {{"tolerance", {}, true},
                            {"absolute", {}, false},
                            {"no-t-junctions", {}, false},
                            {"only-within-component", {}, false},
                            {"record-parent-ids", {}, false}},
                           [](const Mesh& rMesh, const CliParsed& rP) {
                               meshioplusplus::StitchOptions options;
                               cli_opt_double(rP, "tolerance", options.mTolerance);
                               options.mRelative = !has_flag(rP, "absolute");
                               options.mTJunctions = !has_flag(rP, "no-t-junctions");
                               options.mOnlyWithinComponent = has_flag(rP, "only-within-component");
                               options.mRecordParentIds = has_flag(rP, "record-parent-ids");
                               return cli_repair_outcome(meshioplusplus::stitch(rMesh, options));
                           });
}

int cmd_remove_degenerate_faces(const std::vector<std::string>& rArgs) {
    return cli_repair_verb(
        rArgs, "remove-degenerate-faces",
        {{"needle-ratio", {}, true},
         {"cap-angle", {}, true},
         {"max-iterations", {}, true},
         {"no-preserve-boundary", {}, false},
         {"no-preserve-features", {}, false},
         {"feature-angle", {}, true},
         {"record-parent-ids", {}, false}},
        [](const Mesh& rMesh, const CliParsed& rP) {
            meshioplusplus::RemoveDegenerateFacesOptions options;
            cli_opt_double(rP, "needle-ratio", options.mNeedleRatio);
            cli_opt_double(rP, "cap-angle", options.mCapAngle);
            cli_opt_int(rP, "max-iterations", options.mMaxIterations);
            options.mPreserveBoundary = !has_flag(rP, "no-preserve-boundary");
            options.mPreserveFeatures = !has_flag(rP, "no-preserve-features");
            cli_opt_double(rP, "feature-angle", options.mFeatureAngle);
            options.mRecordParentIds = has_flag(rP, "record-parent-ids");
            return cli_repair_outcome(meshioplusplus::remove_degenerate_faces(rMesh, options));
        });
}

int cmd_resolve_self_intersections(const std::vector<std::string>& rArgs) {
    return cli_repair_verb(
        rArgs, "resolve-self-intersections",
        {{"ring", {}, true},
         {"max-iterations", {}, true},
         {"max-hole-edges", {}, true},
         {"fill-value", {}, true},
         {"region-for-new-cells", {}, true},
         {"record-parent-ids", {}, false}},
        [](const Mesh& rMesh, const CliParsed& rP) {
            meshioplusplus::ResolveSelfIntersectionsOptions options;
            cli_opt_int(rP, "ring", options.mRing);
            cli_opt_int(rP, "max-iterations", options.mMaxIterations);
            cli_opt_int64(rP, "max-hole-edges", options.mMaxHoleEdges);
            cli_opt_double(rP, "fill-value", options.mFillValue);
            cli_opt_string(rP, "region-for-new-cells", options.mRegionForNewCells);
            options.mRecordParentIds = has_flag(rP, "record-parent-ids");
            return cli_repair_outcome(meshioplusplus::resolve_self_intersections(rMesh, options));
        });
}

int cmd_wrap(const std::vector<std::string>& rArgs) {
    return cli_repair_verb(rArgs, "wrap",
                           {{"cell-size", {}, true},
                            {"offset", {}, true},
                            {"absolute", {}, false},
                            {"isovalue", {}, true},
                            {"no-project", {}, false},
                            {"max-cells", {}, true},
                            {"sharp-edges", {}, false},
                            {"feature-angle", {}, true},
                            {"close-gaps", {}, true},
                            {"transfer-data", {}, false},
                            {"local", {}, false},
                            {"rings", {}, true},
                            {"max-hole-size", {}, true},
                            {"keep-boundaries", {}, true}},
                           [](const Mesh& rMesh, const CliParsed& rP) {
                               meshioplusplus::WrapOptions options;
                               cli_opt_double(rP, "cell-size", options.mCellSize);
                               cli_opt_double(rP, "offset", options.mOffset);
                               options.mRelative = !has_flag(rP, "absolute");
                               cli_opt_double(rP, "isovalue", options.mIsovalue);
                               options.mProject = !has_flag(rP, "no-project");
                               cli_opt_int64(rP, "max-cells", options.mMaxCells);
                               options.mSharpEdges = has_flag(rP, "sharp-edges");
                               cli_opt_double(rP, "feature-angle", options.mFeatureAngle);
                               cli_opt_double(rP, "close-gaps", options.mCloseGaps);
                               options.mTransferData = has_flag(rP, "transfer-data");
                               options.mLocal = has_flag(rP, "local");
                               cli_opt_int(rP, "rings", options.mRings);
                               cli_opt_double(rP, "max-hole-size", options.mMaxHoleSize);
                               options.mKeepBoundaries =
                                   data_split_names(opt_value(rP, "keep-boundaries"));
                               return cli_repair_outcome(meshioplusplus::wrap(rMesh, options));
                           });
}

int cmd_repair_ladder(const std::vector<std::string>& rArgs) {
    return cli_repair_verb(
        rArgs, "repair-ladder",
        {{"steps", {}, true},
         {"max-rounds", {}, true},
         {"weld-tolerance", {}, true},
         {"absolute", {}, false},
         {"no-check-intersections", {}, false},
         {"resolve-self-intersections", {}, false},
         {"remove-islands", {}, false},
         {"stitch-tolerance", {}, true},
         {"max-hole-edges", {}, true},
         {"max-hole-size", {}, true},
         {"fill-style", {}, true},
         {"keep-boundaries", {}, true},
         {"needle-ratio", {}, true},
         {"cap-angle", {}, true},
         {"feature-angle", {}, true},
         {"ring", {}, true},
         {"min-island-diagonal", {}, true},
         {"fill-value", {}, true},
         {"region-for-new-cells", {}, true},
         {"record-parent-ids", {}, false},
         {"fallback", {}, true},
         {"fallback-cell-size", {}, true},
         {"fallback-sharp-edges", {}, false}},
        [](const Mesh& rMesh, const CliParsed& rP) {
            meshioplusplus::RepairLadderOptions options;
            options.mSteps = data_split_names(opt_value(rP, "steps"));
            cli_opt_int(rP, "max-rounds", options.mMaxRounds);
            cli_opt_double(rP, "weld-tolerance", options.mWeldTolerance);
            options.mRelative = !has_flag(rP, "absolute");
            options.mCheckIntersections = !has_flag(rP, "no-check-intersections");
            options.mResolveSelfIntersections = has_flag(rP, "resolve-self-intersections");
            options.mRemoveIslands = has_flag(rP, "remove-islands");
            cli_opt_double(rP, "stitch-tolerance", options.mStitch.mTolerance);
            cli_opt_int64(rP, "max-hole-edges", options.mFillHoles.mMaxHoleEdges);
            cli_opt_double(rP, "max-hole-size", options.mFillHoles.mMaxHoleSize);
            if (has_opt(rP, "fill-style"))
                options.mFillHoles.mFillStyle =
                    meshioplusplus::repair_fill_style_from_name(opt_value(rP, "fill-style"));
            options.mFillHoles.mKeepBoundaries = data_split_names(opt_value(rP, "keep-boundaries"));
            cli_opt_double(rP, "needle-ratio", options.mDegenerate.mNeedleRatio);
            cli_opt_double(rP, "cap-angle", options.mDegenerate.mCapAngle);
            cli_opt_double(rP, "feature-angle", options.mDegenerate.mFeatureAngle);
            cli_opt_int(rP, "ring", options.mIntersections.mRing);
            cli_opt_double(rP, "min-island-diagonal", options.mIslands.mMinDiagonal);
            cli_opt_double(rP, "fill-value", options.mFillHoles.mFillValue);
            cli_opt_string(rP, "region-for-new-cells", options.mFillHoles.mRegionForNewCells);
            options.mRecordParentIds = has_flag(rP, "record-parent-ids");
            if (has_opt(rP, "fallback"))
                options.mFallback =
                    meshioplusplus::repair_fallback_from_name(opt_value(rP, "fallback"));
            cli_opt_double(rP, "fallback-cell-size", options.mWrap.mCellSize);
            options.mWrap.mSharpEdges = has_flag(rP, "fallback-sharp-edges");
            meshioplusplus::RepairLadderResult r = meshioplusplus::repair_ladder(rMesh, options);
            return CliRepairOutcome{std::move(r.mMesh),
                                    meshioplusplus::repair_ladder_report_json(r),
                                    meshioplusplus::repair_ladder_summary(r), !r.mFullyRepaired};
        });
}

int cmd_shrinkwrap(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"target-format", {}, true},
                                          {"offset", {}, true},
                                          {"max-distance", {}, true},
                                          {"weights", {}, true},
                                          {"target-region", {}, true},
                                          {"normal-weight", {}, true},
                                          {"record-distance", {}, false},
                                          {"record-closest-cell", {}, false},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 3)
        throw std::runtime_error("shrinkwrap requires exactly INFILE TARGET and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    Mesh target = read_mesh_cli(p.positionals[1], opt_value(p, "target-format"));

    meshioplusplus::ShrinkwrapOptions options;
    cli_opt_double(p, "offset", options.mOffset);
    cli_opt_double(p, "max-distance", options.mMaxDistance);
    options.mWeights = opt_value(p, "weights");
    options.mTargetRegion = opt_value(p, "target-region");
    const std::string weight = opt_value(p, "normal-weight");
    options.mNormalWeight = meshioplusplus::sdf_weight_from_name(weight.empty() ? "angle" : weight);
    options.mRecordDistance = has_flag(p, "record-distance");
    options.mRecordClosestCell = has_flag(p, "record-closest-cell");

    meshioplusplus::ShrinkwrapResult r = meshioplusplus::shrinkwrap(mesh, target, options);

    if (!has_flag(p, "quiet")) {
        std::cout << "shrinkwrap\n";
        std::cout << "  points projected:    " << r.mNumProjected << "\n";
        std::cout << "  points missed:       " << r.mNumMissed << "\n";
        std::cout << "  points skipped:      " << r.mNumSkipped << "\n";
        std::cout << "  max displacement:    " << r.mMaxDisplacement << "\n";
        std::cout << "  target: ";
        if (r.mQuality.mWatertight)
            std::cout << "watertight\n";
        else
            std::cout << r.mQuality.mBoundaryEdges << " boundary / " << r.mQuality.mNonManifoldEdges
                      << " non-manifold / " << r.mQuality.mInconsistentPairs
                      << " inconsistent edge(s)\n";
    }

    write_mesh_cli(p.positionals[2], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_sobolev_deform(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"array", {}, true},
                                          {"length-scale", {}, true},
                                          {"fixed-points-array", {}, true},
                                          {"fix-boundary", {}, false},
                                          {"record-filtered", {}, false},
                                          {"max-iterations", {}, true},
                                          {"tolerance", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("sobolev-deform requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "array"))
        throw std::runtime_error("sobolev-deform requires --array NAME");
    if (!has_opt(p, "length-scale"))
        throw std::runtime_error("sobolev-deform requires --length-scale L");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::SobolevOptions options;
    options.mArrayName = opt_value(p, "array");
    options.mLengthScale = meshioplusplus::detail::stod_c(opt_value(p, "length-scale"));
    options.mFixedPointsArray = opt_value(p, "fixed-points-array");
    options.mFixBoundary = has_flag(p, "fix-boundary");
    options.mRecordFiltered = has_flag(p, "record-filtered");
    cli_opt_int(p, "max-iterations", options.mMaxIterations);
    cli_opt_double(p, "tolerance", options.mTolerance);

    meshioplusplus::SobolevResult r = meshioplusplus::sobolev_deform(mesh, options);

    if (!has_flag(p, "quiet")) {
        std::cout << "sobolev_deform\n";
        std::cout << "  iterations:          " << r.mNumIterations
                  << (r.mConverged ? " (converged)" : " (NOT converged)") << "\n";
        std::cout << "  relative residual:   " << r.mResidual << "\n";
        std::cout << "  points fixed:        " << r.mNumFixed << "\n";
        std::cout << "  points isolated:     " << r.mNumIsolated << "\n";
        std::cout << "  max displacement:    " << r.mMaxDisplacement << "\n";
    }

    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_extract_surface(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(), {{"parent-ids", {"-p"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("extract-surface requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    Mesh surface =
        meshioplusplus::extract_surface(mesh, /*recordParentIds=*/has_flag(p, "parent-ids"));
    write_mesh_cli(p.positionals[1], surface, opt_value(p, "output-format"));
    return 0;
}

std::vector<double> parse_doubles(const std::string& rText) {
    std::vector<double> out;
    std::size_t start = 0;
    while (start <= rText.size()) {
        std::size_t comma = rText.find(',', start);
        std::string tok =
            rText.substr(start, comma == std::string::npos ? std::string::npos : comma - start);
        if (!tok.empty())
            out.push_back(meshioplusplus::detail::stod_c(tok));
        if (comma == std::string::npos)
            break;
        start = comma + 1;
    }
    return out;
}

// `--bounds 'xlo,ylo,zlo,xhi,yhi,zhi'`, `--padding` and `--padding-relative`,
// the lattice extent the grid verbs share; @p pVerb names the verb in the error.
int cmd_transform(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"translate", {}, true},
                                          {"scale", {}, true},
                                          {"rotate", {}, true},
                                          {"matrix", {}, true},
                                          {"scale-units", {}, true},
                                          {"rotate-data", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("transform requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::AffineTransform xf;
    int given = 0;
    if (p.values.count("translate")) {
        auto v = parse_doubles(opt_value(p, "translate"));
        if (v.size() != 3)
            throw std::runtime_error("transform: --translate expects 'x,y,z'");
        xf = meshioplusplus::transform_translation(v[0], v[1], v[2]);
        ++given;
    }
    if (p.values.count("scale")) {
        auto v = parse_doubles(opt_value(p, "scale"));
        if (v.size() == 1)
            xf = meshioplusplus::transform_scale(v[0], v[0], v[0]);
        else if (v.size() == 3)
            xf = meshioplusplus::transform_scale(v[0], v[1], v[2]);
        else
            throw std::runtime_error("transform: --scale expects 's' or 'sx,sy,sz'");
        ++given;
    }
    if (p.values.count("rotate")) {
        auto v = parse_doubles(opt_value(p, "rotate"));
        const std::string& raw = opt_value(p, "rotate");
        double ax = 0, ay = 0, az = 0, deg = 0;
        if (v.size() == 4) {
            ax = v[0];
            ay = v[1];
            az = v[2];
            deg = v[3];
        } else if (v.size() == 2 && !raw.empty() &&
                   (raw[0] == 'x' || raw[0] == 'y' || raw[0] == 'z')) {
            ax = raw[0] == 'x' ? 1 : 0;
            ay = raw[0] == 'y' ? 1 : 0;
            az = raw[0] == 'z' ? 1 : 0;
            deg = v[0];  // parse_doubles skips the non-numeric axis token
        } else {
            throw std::runtime_error(
                "transform: --rotate expects 'axis,deg' (x|y|z) or "
                "'nx,ny,nz,deg'");
        }
        xf = meshioplusplus::transform_rotation(ax, ay, az, deg * std::numbers::pi / 180.0);
        ++given;
    }
    if (p.values.count("matrix")) {
        auto v = parse_doubles(opt_value(p, "matrix"));
        if (v.size() != 16)
            throw std::runtime_error("transform: --matrix expects 16 values (row-major 4x4)");
        xf = meshioplusplus::transform_from_matrix(v.data());
        ++given;
    }
    double unit_scale = 0.0;
    if (p.values.count("scale-units")) {
        unit_scale = meshioplusplus::detail::stod_c(opt_value(p, "scale-units"));
        xf = meshioplusplus::transform_units(unit_scale);
        ++given;
    }
    if (given != 1)
        throw std::runtime_error(
            "transform: give exactly one of "
            "--translate/--scale/--rotate/--matrix/--scale-units");

    Mesh out = meshioplusplus::transform(mesh, xf, has_flag(p, "rotate-data"));
    // A unit conversion changes the unit a mesh states it is in (roadmap 7.1.4).
    if (unit_scale > 0.0)
        meshioplusplus::detail::rescale_mesh_length_unit(out, unit_scale);
    write_mesh_cli(p.positionals[1], out, opt_value(p, "output-format"));
    return 0;
}

int cmd_clean(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"atol", {}, true},
                                          {"rtol", {}, true},
                                          {"degenerate-area", {}, true},
                                          {"point-data-merge", {}, true},
                                          {"weld", {}, false},
                                          {"remove-orphans", {}, false},
                                          {"drop-degenerate", {}, false},
                                          {"drop-duplicates", {}, false},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("clean requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::CleanOptions opts;
    const bool any_flag = has_flag(p, "weld") || has_flag(p, "remove-orphans") ||
                          has_flag(p, "drop-degenerate") || has_flag(p, "drop-duplicates");
    if (any_flag) {
        opts.weld = has_flag(p, "weld");
        opts.remove_orphans = has_flag(p, "remove-orphans");
        opts.drop_degenerate = has_flag(p, "drop-degenerate");
        opts.drop_duplicate_cells = has_flag(p, "drop-duplicates");
    } else {
        opts.weld = false;
        opts.remove_orphans = true;
        opts.drop_degenerate = true;
        opts.drop_duplicate_cells = true;
    }
    cli_opt_double(p, "atol", opts.atol);
    cli_opt_double(p, "rtol", opts.rtol);
    cli_opt_double(p, "degenerate-area", opts.degenerate_area);
    if (has_flag(p, "point-data-merge"))
        opts.point_data_merge = opt_value(p, "point-data-merge");

    auto r = meshioplusplus::clean(mesh, opts);
    if (!has_flag(p, "quiet")) {
        std::cout << "cleaned mesh\n";
        std::cout << "  points welded:             " << r.mPointsWelded << "\n";
        std::cout << "  points removed (orphan):   " << r.mPointsRemovedOrphan << "\n";
        std::cout << "  cells dropped (degenerate): " << r.mCellsDroppedDegenerate << "\n";
        std::cout << "  cells dropped (duplicate):  " << r.mCellsDroppedDuplicate << "\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

// `NAME OP VALUE`, the spelling `crop --where` takes.
//
// Scanned longest-operator-first so "<=" is not read as "<" plus a stray "=",
// and from the start of the string, because array names routinely contain a
// colon (`sdf:distance`, `quality:scaled_jacobian`) but never an operator. The
// Python CLI's `_parse_where` implements the identical rule.
struct CliWhere {
    std::string mName;
    meshioplusplus::RefineCompare mOp = meshioplusplus::RefineCompare::Less;
    double mValue = 0.0;
};

CliWhere cli_parse_where(const std::string& rText, const char* pVerb) {
    static const char* ops[] = {"<=", ">=", "==", "!=", "<", ">"};
    for (const char* op : ops) {
        const std::size_t idx = rText.find(op);
        if (idx == std::string::npos || idx == 0)
            continue;
        std::string name = rText.substr(0, idx);
        std::string value = rText.substr(idx + std::strlen(op));
        const auto trim = [](std::string& s) {
            while (!s.empty() && std::isspace(static_cast<unsigned char>(s.front())))
                s.erase(s.begin());
            while (!s.empty() && std::isspace(static_cast<unsigned char>(s.back())))
                s.pop_back();
        };
        trim(name);
        trim(value);
        if (name.empty() || value.empty())
            continue;
        CliWhere out;
        out.mName = name;
        out.mOp = meshioplusplus::refine_compare_from_name(op);
        out.mValue = meshioplusplus::detail::stod_c(value);
        return out;
    }
    throw std::runtime_error(std::string(pVerb) +
                             ": --where expects 'NAME OP VALUE', with OP one of "
                             "<=, >=, ==, !=, <, >");
}

int cmd_crop(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"bbox", {}, true},
                                          {"plane", {}, true},
                                          {"where", {}, true},
                                          {"mode", {}, true},
                                          {"record-ids", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("crop requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    const bool has_bbox = p.values.count("bbox") != 0;
    const bool has_plane = p.values.count("plane") != 0;
    const bool has_where = p.values.count("where") != 0;
    if (static_cast<int>(has_bbox) + static_cast<int>(has_plane) + static_cast<int>(has_where) != 1)
        throw std::runtime_error("crop: give exactly one of --bbox, --plane or --where");
    if (has_where && p.values.count("mode"))
        throw std::runtime_error(
            "crop: --mode applies to --bbox and --plane, which test points; a --where "
            "predicate is already one value per cell and has nothing to reduce");
    std::string mode_s = opt_value(p, "mode", "all");
    if (mode_s != "all" && mode_s != "any")
        throw std::runtime_error("crop: --mode must be 'all' or 'any'");
    meshioplusplus::CropMode mode =
        mode_s == "any" ? meshioplusplus::CropMode::Any : meshioplusplus::CropMode::All;
    const bool record_ids = has_flag(p, "record-ids");

    meshioplusplus::CropResult r;
    if (has_bbox) {
        auto v = parse_doubles(opt_value(p, "bbox"));
        if (v.size() != 6)
            throw std::runtime_error("crop: --bbox expects 'xmin,ymin,zmin,xmax,ymax,zmax'");
        double lo[3] = {v[0], v[1], v[2]}, hi[3] = {v[3], v[4], v[5]};
        r = meshioplusplus::crop_bbox(mesh, lo, hi, mode, record_ids);
    } else if (has_plane) {
        auto v = parse_doubles(opt_value(p, "plane"));
        if (v.size() != 6)
            throw std::runtime_error("crop: --plane expects 'px,py,pz,nx,ny,nz'");
        double point[3] = {v[0], v[1], v[2]}, normal[3] = {v[3], v[4], v[5]};
        r = meshioplusplus::crop_halfspace(mesh, point, normal, mode, record_ids);
    } else {
        const auto pred = cli_parse_where(opt_value(p, "where"), "crop");
        r = meshioplusplus::crop_predicate(mesh, pred.mName, pred.mOp, pred.mValue, record_ids);
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

// `select`: one named region from geometry, data, quality, component or a
// grown patch; see operations/select.hpp.
int cmd_select(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"name", {"-n"}, true},
                                          {"kind", {}, true},
                                          {"tag", {}, true},
                                          {"box", {}, true},
                                          {"plane", {}, true},
                                          {"sphere", {}, true},
                                          {"where", {}, true},
                                          {"quality", {}, true},
                                          {"component", {}, true},
                                          {"seed", {}, true},
                                          {"feature-angle", {}, true},
                                          {"normal-tolerance", {}, true},
                                          {"mode", {}, true},
                                          {"all-facets", {}, false}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("select requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "name"))
        throw std::runtime_error("select: --name is required");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::SelectOptions o;
    o.mName = opt_value(p, "name");
    o.mKind = meshioplusplus::region_kind_from_name(opt_value(p, "kind", "cell"));
    cli_opt_int64(p, "tag", o.mTag);
    o.mMode = meshioplusplus::select_mode_from_name(opt_value(p, "mode", "all"));
    o.mBoundaryOnly = !has_flag(p, "all-facets");
    const auto numbers = [&](const char* pKey, std::size_t N) {
        const std::vector<double> v = parse_doubles(opt_value(p, pKey));
        if (v.size() != N)
            throw std::runtime_error(std::string("select: --") + pKey + " expects " +
                                     std::to_string(N) + " comma-separated numbers");
        return v;
    };
    if (has_opt(p, "box")) {
        const auto v = numbers("box", 6);
        o.mBox = true;
        o.mBoxLo = {v[0], v[1], v[2]};
        o.mBoxHi = {v[3], v[4], v[5]};
    }
    if (has_opt(p, "plane")) {
        const auto v = numbers("plane", 6);
        o.mPlane = true;
        o.mPlanePoint = {v[0], v[1], v[2]};
        o.mPlaneNormal = {v[3], v[4], v[5]};
    }
    if (has_opt(p, "sphere")) {
        const auto v = numbers("sphere", 4);
        o.mSphere = true;
        o.mSphereCenter = {v[0], v[1], v[2]};
        o.mSphereRadius = v[3];
    }
    if (has_opt(p, "where")) {
        const auto pred = cli_parse_where(opt_value(p, "where"), "select");
        o.mWhereArray = pred.mName;
        o.mWhereOp = pred.mOp;
        o.mWhereValue = pred.mValue;
    }
    if (has_opt(p, "quality")) {
        const auto pred = cli_parse_where(opt_value(p, "quality"), "select");
        o.mQualityMetric = pred.mName;
        o.mQualityOp = pred.mOp;
        o.mQualityValue = pred.mValue;
    }
    if (has_opt(p, "component")) {
        o.mComponent = std::stoll(opt_value(p, "component"));
        if (o.mComponent < 0)
            throw std::runtime_error("select: --component must be >= 0");
    }
    if (has_opt(p, "seed")) {
        const auto v = numbers("seed", 3);
        o.mSeed = true;
        o.mSeedPoint = {v[0], v[1], v[2]};
    }
    cli_opt_double(p, "feature-angle", o.mFeatureAngleDeg);
    cli_opt_double(p, "normal-tolerance", o.mNormalToleranceDeg);
    meshioplusplus::SelectResult r = meshioplusplus::select_region(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_candidates", r.mNumCandidates);
        json.Field("num_selected", r.mNumSelected);
        json.Field("num_grown", r.mNumGrown);
        json.Field("num_components", r.mNumComponents);
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        std::cout << "select: " << r.mNumSelected << " of " << r.mNumCandidates << " "
                  << meshioplusplus::region_kind_name(o.mKind) << "(s) in region '" << o.mName
                  << "'\n";
        if (r.mNumGrown >= 0)
            std::cout << "  grown patch:  " << r.mNumGrown << " facet(s)\n";
        if (r.mNumComponents >= 0)
            std::cout << "  components:   " << r.mNumComponents << "\n";
    }
    return 0;
}

int cmd_slice(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"origin", {}, true},
                                          {"normal", {}, true},
                                          {"record-parent-ids", {}, false},
                                          {"chain", {}, false},
                                          {"min-length", {}, true}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("slice requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    // Negatives need the --origin=/--normal= form (the parser rule shared with
    // --bbox / --mu).
    auto o = parse_doubles(opt_value(p, "origin", "0,0,0"));
    auto n = parse_doubles(opt_value(p, "normal", "0,0,1"));
    if (o.size() != 3)
        throw std::runtime_error("slice: --origin expects 'x,y,z'");
    if (n.size() != 3)
        throw std::runtime_error("slice: --normal expects 'x,y,z'");

    meshioplusplus::SliceOptions options;
    options.mOrigin = {o[0], o[1], o[2]};
    options.mNormal = {n[0], n[1], n[2]};
    options.mRecordParentIds = has_flag(p, "record-parent-ids");
    options.mChain = has_flag(p, "chain");
    cli_opt_double(p, "min-length", options.mMinLength);
    Mesh out = meshioplusplus::slice(mesh, options);

    write_mesh_cli(p.positionals[1], out, opt_value(p, "output-format"));
    return 0;
}

// clip: cut by a plane, keep a side, cap it (roadmap 7.8.3).
int cmd_clip(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"origin", {}, true},
                                          {"normal", {}, true},
                                          {"keep", {}, true},
                                          {"no-cap", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("clip requires INFILE and OUTFILE");
    meshioplusplus::ClipOptions o;
    for (const char* k : {"origin", "normal"})
        if (has_opt(p, k)) {
            const auto v = parse_doubles(opt_value(p, k));
            if (v.size() != 3)
                throw std::runtime_error(std::string("clip: --") + k + " expects 'x,y,z'");
            std::array<double, 3>& r_target = std::string(k) == "origin" ? o.mOrigin : o.mNormal;
            r_target = {v[0], v[1], v[2]};
        }
    if (has_opt(p, "keep")) {
        const std::string keep = opt_value(p, "keep");
        if (keep != "below" && keep != "above")
            throw std::runtime_error("clip: --keep is below or above");
        o.mKeepBelow = keep == "below";
    }
    o.mCap = !has_flag(p, "no-cap");
    meshioplusplus::ClipResult r =
        meshioplusplus::clip(read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_kept", r.mNumKept);
        json.Field("num_split", r.mNumSplit);
        json.Field("num_cap_triangles", r.mNumCapTriangles);
        json.Field("num_loops", r.mNumLoops);
        json.Field("num_open_chains", r.mNumOpenChains);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        return 0;
    }
    char line[256];
    meshioplusplus::detail::snprintf_c(
        line, sizeof(line), "%lld kept, %lld split; %lld cap triangle(s) over %lld loop(s)\n",
        static_cast<long long>(r.mNumKept), static_cast<long long>(r.mNumSplit),
        static_cast<long long>(r.mNumCapTriangles), static_cast<long long>(r.mNumLoops));
    std::cout << line;
    for (const std::string& w : r.mWarnings)
        std::cout << "warning: " << w << "\n";
    return 0;
}

// flip-normals: reverse the winding of cells (roadmap 7.8.2).
int cmd_flip_normals(const std::vector<std::string>& rArgs) {
    auto p =
        cli_parse(rArgs, cli_specs({io_flag_specs(), {{"region", {}, true}, {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("flip-normals requires INFILE and OUTFILE");
    meshioplusplus::FlipNormalsResult r = meshioplusplus::flip_normals(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), opt_value(p, "region"));
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_flipped", r.mNumFlipped);
        json.EndObject();
        return 0;
    }
    std::cout << r.mNumFlipped << " cell(s) flipped\n";
    return 0;
}

// remove-islands: drop a scan's crumbs (roadmap 7.8.1).
int cmd_remove_islands(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"connectivity", {}, true},
                                          {"min-diagonal", {}, true},
                                          {"min-area", {}, true},
                                          {"min-cells", {}, true},
                                          {"absolute", {}, false},
                                          {"dry-run", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("remove-islands requires INFILE and OUTFILE");
    meshioplusplus::RemoveIslandsOptions o;
    if (has_opt(p, "connectivity"))
        o.mConnectivity =
            meshioplusplus::island_connectivity_from_name(opt_value(p, "connectivity"));
    cli_opt_double(p, "min-diagonal", o.mMinDiagonal);
    cli_opt_double(p, "min-area", o.mMinArea);
    cli_opt_int64(p, "min-cells", o.mMinCells);
    o.mRelative = !has_flag(p, "absolute");
    o.mDryRun = has_flag(p, "dry-run");
    meshioplusplus::RemoveIslandsResult r = meshioplusplus::remove_islands(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_components", r.mNumComponents);
        json.Field("num_removed", r.mNumRemoved);
        json.Field("num_cells_removed", r.mNumCellsRemoved);
        json.Field("num_points_removed", r.mNumPointsRemoved);
        json.EndObject();
        return 0;
    }
    char line[256];
    meshioplusplus::detail::snprintf_c(
        line, sizeof(line), "%lld component(s); %lld removed (%lld cell(s), %lld point(s))%s\n",
        static_cast<long long>(r.mNumComponents), static_cast<long long>(r.mNumRemoved),
        static_cast<long long>(r.mNumCellsRemoved), static_cast<long long>(r.mNumPointsRemoved),
        o.mDryRun ? " [dry run]" : "");
    std::cout << line;
    return 0;
}

// offset-surface, thicken and hollow (roadmap 7.8.4): Kind is the verb.
int cmd_offset_kind(const std::vector<std::string>& rArgs, const std::string& rKind) {
    const char* amount = rKind == "offset-surface" ? "distance"
                         : rKind == "thicken"      ? "thickness"
                                                   : "wall";
    auto p = cli_parse(
        rArgs,
        cli_specs(
            {io_flag_specs(),
             {{amount, {}, true}, {"side", {}, true}, {"smooth", {}, true}, {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error(rKind + " requires INFILE and OUTFILE");
    if (!has_opt(p, amount))
        throw std::runtime_error(rKind + " requires --" + amount);
    double value = 0.0;
    int smooth = 0;
    cli_opt_double(p, amount, value);
    cli_opt_int(p, "smooth", smooth);
    const Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::OffsetSurfaceResult r;
    if (rKind == "offset-surface") {
        r = meshioplusplus::offset_surface(mesh, {value, smooth});
    } else if (rKind == "thicken") {
        meshioplusplus::ThickenOptions o;
        o.mThickness = value;
        o.mSmoothIterations = smooth;
        if (has_opt(p, "side"))
            o.mSide = meshioplusplus::thicken_side_from_name(opt_value(p, "side"));
        r = meshioplusplus::thicken(mesh, o);
    } else {
        r = meshioplusplus::hollow(mesh, value, smooth);
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_not_visible", r.mNumNotVisible);
        json.Field("num_clamped", r.mNumClamped);
        json.Field("num_folded", r.mNumFolded);
        json.Field("num_rim_quads", r.mNumRimQuads);
        json.Field("max_move", r.mMaxMove);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        return 0;
    }
    char line[256];
    meshioplusplus::detail::snprintf_c(
        line, sizeof(line), "max move %.17g; %lld folded face(s), %lld rim quad(s)\n", r.mMaxMove,
        static_cast<long long>(r.mNumFolded), static_cast<long long>(r.mNumRimQuads));
    std::cout << line;
    for (const std::string& w : r.mWarnings)
        std::cout << "warning: " << w << "\n";
    return 0;
}

int cmd_offset_surface(const std::vector<std::string>& rArgs) {
    return cmd_offset_kind(rArgs, "offset-surface");
}

int cmd_thicken(const std::vector<std::string>& rArgs) {
    return cmd_offset_kind(rArgs, "thicken");
}

int cmd_hollow(const std::vector<std::string>& rArgs) {
    return cmd_offset_kind(rArgs, "hollow");
}

// "A:B:REL" -> a relation (roadmap 7.7.3).
meshioplusplus::PrimitiveRelation cli_relation(const std::string& rText) {
    const std::size_t i = rText.find(':');
    const std::size_t j = i == std::string::npos ? i : rText.find(':', i + 1);
    if (j == std::string::npos)
        throw std::runtime_error(
            "constrain-primitives: a relation is PATCH_A:PATCH_B:RELATION, "
            "not '" +
            rText + "'");
    return {std::stoll(rText.substr(0, i)), std::stoll(rText.substr(i + 1, j - i - 1)),
            meshioplusplus::primitive_relation_from_name(rText.substr(j + 1))};
}

// profile-solid: a sketch extruded or revolved, then filleted, chamfered or
// shelled, through a CAD provider (roadmap 7.7.4).

}  // namespace meshioplusplus::cli_verbs
