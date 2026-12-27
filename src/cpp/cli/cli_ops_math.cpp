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
#include <functional>

#include "cli_internal.hpp"
#include "meshioplusplus/operations/dec_operators.hpp"
#include "meshioplusplus/operations/error_metric.hpp"
#include "meshioplusplus/operations/modal_decomposition.hpp"
#include "meshioplusplus/operations/vector_field_topology.hpp"
#include "meshioplusplus/operations/vortex_criteria.hpp"

namespace meshioplusplus::cli_verbs {

namespace {

/// The steps a sequence verb reads: a glob, one file, or a file and `--input`s.
meshioplusplus::SequenceInput cli_math_sequence(const cli_parsed& rP) {
    meshioplusplus::SequenceInput in;
    const std::string& infile = rP.positionals[0];
    const std::vector<std::string>& extra = opt_values(rP, "input");
    if (extra.empty() && infile.find_first_of("*?") != std::string::npos) {
        in.mPattern = infile;
    } else {
        in.mPaths.push_back(infile);
        in.mPaths.insert(in.mPaths.end(), extra.begin(), extra.end());
    }
    in.mFormat = opt_value(rP, "input-format");
    in.mTimeFrom = meshioplusplus::sequence_time_from_name(opt_value(rP, "time-from"));
    if (has_opt(rP, "times"))
        for (const std::string& t : data_split_names(opt_value(rP, "times")))
            in.mTimes.push_back(meshioplusplus::detail::stod_c(t));
    return in;
}

std::vector<cli_opt_spec> cli_math_sequence_specs() {
    return {{"input", {}, true}, {"time-from", {}, true}, {"times", {}, true}};
}

/// Writes the mesh and, with `--json`, the report @p rFields prints.
bool cli_math_write(const cli_parsed& rP, const Mesh& rMesh,
                    const std::function<void(meshioplusplus::cli::JsonOut&)>& rFields) {
    write_mesh_cli(rP.positionals[1], rMesh, opt_value(rP, "output-format"));
    if (!has_flag(rP, "json")) {
        std::cout << "wrote " << rP.positionals[1] << ": ";
        return false;
    }
    meshioplusplus::cli::JsonOut json(std::cout);
    json.BeginObject();
    json.Field("output", rP.positionals[1]);
    rFields(json);
    json.EndObject();
    return true;
}

template <class... TArgs>
void cli_math_print(const char* pFormat, TArgs... Args) {
    char buf[256];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), pFormat, Args...);
    std::cout << buf << "\n";
}

}  // namespace

// Size a mesh from a field's recovered Hessian. See operations/error_metric.hpp.
int cmd_error_metric(const std::vector<std::string>& rArgs) {
    const auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                               {{"array", {}, true},
                                                {"target-vertices", {}, true},
                                                {"norm", {}, true},
                                                {"hmin", {}, true},
                                                {"hmax", {}, true},
                                                {"gradation", {}, true},
                                                {"output", {}, true},
                                                {"overwrite", {}, false},
                                                {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("error-metric requires INFILE OUTFILE");
    meshioplusplus::ErrorMetricOptions o;
    cli_opt_string(p, "array", o.mArrayName);
    cli_opt_double(p, "target-vertices", o.mTargetVertices);
    cli_opt_double(p, "norm", o.mNorm);
    cli_opt_double(p, "hmin", o.mHmin);
    cli_opt_double(p, "hmax", o.mHmax);
    cli_opt_double(p, "gradation", o.mGradation);
    cli_opt_string(p, "output", o.mOutput);
    o.mOverwrite = has_flag(p, "overwrite");
    const auto r = meshioplusplus::error_metric(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    if (cli_math_write(p, r.mMesh, [&](meshioplusplus::cli::JsonOut& rJson) {
            rJson.Field("complexity", r.mComplexity);
            rJson.Field("max_anisotropy", r.mMaxAnisotropy);
            rJson.Field("num_graded", r.mNumGraded);
            rJson.Field("num_unrecovered", r.mNumUnrecovered);
        }))
        return 0;
    cli_math_print("metric of complexity %.6g, anisotropy up to %.4g", r.mComplexity,
                   r.mMaxAnisotropy);
    return 0;
}

// Vortex criteria and wall shear stress. See operations/vortex_criteria.hpp.
int cmd_vortex_criteria(const std::vector<std::string>& rArgs) {
    const auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                               {{"velocity", {}, true},
                                                {"criteria", {}, true},
                                                {"method", {}, true},
                                                {"location", {}, true},
                                                {"viscosity", {}, true},
                                                {"wall-regions", {}, true},
                                                {"wall-facets", {}, false},
                                                {"overwrite", {}, false},
                                                {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("vortex-criteria requires INFILE OUTFILE");
    meshioplusplus::VortexCriteriaOptions o;
    cli_opt_string(p, "velocity", o.mVelocityField);
    if (has_opt(p, "criteria")) {
        o.mCriteria = 0;
        for (const std::string& name : data_split_names(opt_value(p, "criteria")))
            o.mCriteria |= meshioplusplus::vortex_criterion_from_name(name);
    }
    if (has_opt(p, "method"))
        o.mGradientMethod = meshioplusplus::gradient_method_from_name(opt_value(p, "method"));
    if (has_opt(p, "location"))
        o.mLocation = meshioplusplus::data_location_from_name(opt_value(p, "location"));
    cli_opt_double(p, "viscosity", o.mDynamicViscosity);
    if (has_opt(p, "wall-regions"))
        o.mWallRegions = data_split_names(opt_value(p, "wall-regions"));
    o.mWallFacets = has_flag(p, "wall-facets");
    o.mOverwrite = has_flag(p, "overwrite");
    const auto r = meshioplusplus::vortex_criteria(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    if (cli_math_write(p, r.mMesh, [&](meshioplusplus::cli::JsonOut& rJson) {
            rJson.Field("num_skipped", r.mNumSkipped);
            rJson.Field("num_fallback", r.mNumFallback);
            rJson.Field("num_wall_facets", r.mNumWallFacets);
            rJson.Field("num_wall_skipped", r.mNumWallSkipped);
            rJson.Field("wall_area", r.mWallArea);
            rJson.Key("wall_force");
            rJson.BeginArray();
            for (const double v : r.mWallForce)
                rJson.Number(v);
            rJson.EndArray();
        }))
        return 0;
    std::cout << r.mNumSkipped << " cell(s) without a gradient; " << r.mNumWallFacets
              << " wall facet(s) with a stress\n";
    return 0;
}

// Critical points and separatrices of a vector field. See operations/vector_field_topology.hpp.
int cmd_vector_field_topology(const std::vector<std::string>& rArgs) {
    const auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                               {{"array", {}, true},
                                                {"tolerance", {}, true},
                                                {"max-iterations", {}, true},
                                                {"merge-tolerance", {}, true},
                                                {"center-tolerance", {}, true},
                                                {"offset", {}, true},
                                                {"max-length", {}, true},
                                                {"max-steps", {}, true},
                                                {"no-separatrices", {}, false},
                                                {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("vector-field-topology requires INFILE OUTFILE");
    meshioplusplus::VectorFieldTopologyOptions o;
    cli_opt_string(p, "array", o.mArray);
    cli_opt_double(p, "tolerance", o.mTolerance);
    cli_opt_int64(p, "max-iterations", o.mMaxIterations);
    cli_opt_double(p, "merge-tolerance", o.mMergeTolerance);
    cli_opt_double(p, "center-tolerance", o.mCenterTolerance);
    cli_opt_double(p, "offset", o.mOffset);
    cli_opt_double(p, "max-length", o.mMaxLength);
    cli_opt_int64(p, "max-steps", o.mMaxSteps);
    o.mTraceSeparatrices = !has_flag(p, "no-separatrices");
    const auto r = meshioplusplus::vector_field_topology(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    if (cli_math_write(p, r.mMesh, [&](meshioplusplus::cli::JsonOut& rJson) {
            rJson.Field("num_attracting_nodes", r.mNumAttractingNodes);
            rJson.Field("num_repelling_nodes", r.mNumRepellingNodes);
            rJson.Field("num_attracting_foci", r.mNumAttractingFoci);
            rJson.Field("num_repelling_foci", r.mNumRepellingFoci);
            rJson.Field("num_saddles", r.mNumSaddles);
            rJson.Field("num_centers", r.mNumCenters);
            rJson.Field("num_degenerate", r.mNumDegenerate);
            rJson.Field("num_separatrices", r.mNumSeparatrices);
            rJson.Field("num_connected", r.mNumConnected);
            rJson.Field("num_skipped", r.mNumSkipped);
        }))
        return 0;
    std::cout << r.mNumAttractingNodes + r.mNumRepellingNodes + r.mNumAttractingFoci +
                     r.mNumRepellingFoci + r.mNumSaddles + r.mNumCenters + r.mNumDegenerate
              << " critical point(s), " << r.mNumSaddles << " of them saddles; "
              << r.mNumSeparatrices << " separatrices\n";
    return 0;
}

// Helmholtz-Hodge decomposition. See operations/dec_operators.hpp.
int cmd_helmholtz_hodge(const std::vector<std::string>& rArgs) {
    const auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                               {{"array", {}, true},
                                                {"location", {}, true},
                                                {"star", {}, true},
                                                {"tolerance", {}, true},
                                                {"overwrite", {}, false},
                                                {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("helmholtz-hodge requires INFILE OUTFILE");
    meshioplusplus::HelmholtzHodgeOptions o;
    cli_opt_string(p, "array", o.mArray);
    if (has_opt(p, "location"))
        o.mLocation = meshioplusplus::data_location_from_name(opt_value(p, "location"));
    if (has_opt(p, "star"))
        o.mStar = meshioplusplus::dec_star_from_name(opt_value(p, "star"));
    cli_opt_double(p, "tolerance", o.mTolerance);
    o.mOverwrite = has_flag(p, "overwrite");
    const auto r = meshioplusplus::helmholtz_hodge(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    if (cli_math_write(p, r.mMesh, [&](meshioplusplus::cli::JsonOut& rJson) {
            rJson.Field("energy", r.mEnergy);
            rJson.Field("energy_exact", r.mEnergyExact);
            rJson.Field("energy_coexact", r.mEnergyCoexact);
            rJson.Field("energy_harmonic", r.mEnergyHarmonic);
            rJson.Field("num_edges", r.mNumEdges);
            rJson.Field("num_clamped", r.mNumClamped);
        }))
        return 0;
    cli_math_print("energy %.6g: exact %.6g, coexact %.6g, harmonic %.6g", r.mEnergy,
                   r.mEnergyExact, r.mEnergyCoexact, r.mEnergyHarmonic);
    return 0;
}

// Proper orthogonal decomposition of a sequence. See operations/modal_decomposition.hpp.
int cmd_pod(const std::vector<std::string>& rArgs) {
    const auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                               cli_math_sequence_specs(),
                                               {{"field", {}, true},
                                                {"location", {}, true},
                                                {"num-modes", {}, true},
                                                {"method", {}, true},
                                                {"oversampling", {}, true},
                                                {"power-iterations", {}, true},
                                                {"seed", {}, true},
                                                {"max-snapshots", {}, true},
                                                {"no-subtract-mean", {}, false},
                                                {"no-mass-weighted", {}, false},
                                                {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("pod requires INFILE OUTFILE");
    meshioplusplus::SequencePodOptions o;
    cli_opt_string(p, "field", o.mField);
    if (has_opt(p, "location"))
        o.mLocation = meshioplusplus::data_location_from_name(opt_value(p, "location"));
    cli_opt_int(p, "num-modes", o.mNumModes);
    if (has_opt(p, "method"))
        o.mMethod = meshioplusplus::pod_method_from_name(opt_value(p, "method"));
    cli_opt_int(p, "oversampling", o.mOversampling);
    cli_opt_int(p, "power-iterations", o.mPowerIterations);
    cli_opt_int64(p, "seed", o.mSeed);
    cli_opt_int(p, "max-snapshots", o.mMaxSnapshots);
    o.mSubtractMean = !has_flag(p, "no-subtract-mean");
    o.mMassWeighted = !has_flag(p, "no-mass-weighted");
    const auto r = meshioplusplus::sequence_pod(cli_math_sequence(p), o);
    if (cli_math_write(p, r.mMesh, [&](meshioplusplus::cli::JsonOut& rJson) {
            rJson.Field("num_steps", r.mNumSteps);
            rJson.Field("num_modes", r.mNumModes);
            rJson.Field("num_reads", r.mNumReads);
            rJson.Field("total_energy", r.mTotalEnergy);
            rJson.Field("captured_energy", r.mCapturedEnergy);
            rJson.Field("method", meshioplusplus::pod_method_name(r.mMethod));
        }))
        return 0;
    std::cout << r.mNumModes << " mode(s) of " << r.mNumSteps << " step(s) hold ";
    cli_math_print("%.4g%% of the energy", 100.0 * r.mCapturedEnergy);
    return 0;
}

// Dynamic mode decomposition of a sequence. See operations/modal_decomposition.hpp.
int cmd_dmd(const std::vector<std::string>& rArgs) {
    const auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                               cli_math_sequence_specs(),
                                               {{"field", {}, true},
                                                {"location", {}, true},
                                                {"rank", {}, true},
                                                {"tolerance", {}, true},
                                                {"delays", {}, true},
                                                {"sparsity", {}, true},
                                                {"time-step", {}, true},
                                                {"method", {}, true},
                                                {"oversampling", {}, true},
                                                {"power-iterations", {}, true},
                                                {"seed", {}, true},
                                                {"max-snapshots", {}, true},
                                                {"max-directions", {}, true},
                                                {"subtract-mean", {}, false},
                                                {"no-mass-weighted", {}, false},
                                                {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("dmd requires INFILE OUTFILE");
    meshioplusplus::SequenceDmdOptions o;
    cli_opt_string(p, "field", o.mField);
    if (has_opt(p, "location"))
        o.mLocation = meshioplusplus::data_location_from_name(opt_value(p, "location"));
    cli_opt_int(p, "rank", o.mRank);
    cli_opt_double(p, "tolerance", o.mTolerance);
    cli_opt_int(p, "delays", o.mDelays);
    cli_opt_double(p, "sparsity", o.mSparsity);
    cli_opt_double(p, "time-step", o.mTimeStep);
    if (has_opt(p, "method"))
        o.mMethod = meshioplusplus::pod_method_from_name(opt_value(p, "method"));
    cli_opt_int(p, "oversampling", o.mOversampling);
    cli_opt_int(p, "power-iterations", o.mPowerIterations);
    cli_opt_int64(p, "seed", o.mSeed);
    cli_opt_int(p, "max-snapshots", o.mMaxSnapshots);
    cli_opt_int(p, "max-directions", o.mMaxDirections);
    o.mSubtractMean = has_flag(p, "subtract-mean");
    o.mMassWeighted = !has_flag(p, "no-mass-weighted");
    const auto r = meshioplusplus::sequence_dmd(cli_math_sequence(p), o);
    if (cli_math_write(p, r.mMesh, [&](meshioplusplus::cli::JsonOut& rJson) {
            rJson.Field("num_steps", r.mNumSteps);
            rJson.Field("rank", r.mRank);
            rJson.Field("num_modes", r.mNumModes);
            rJson.Field("num_reads", r.mNumReads);
            rJson.Field("time_step", r.mTimeStep);
            rJson.Field("residual", r.mResidual);
        }))
        return 0;
    std::cout << r.mNumModes << " mode(s) of " << r.mNumSteps << " step(s), ";
    cli_math_print("relative error %.3g", r.mResidual);
    return 0;
}

}  // namespace meshioplusplus::cli_verbs
