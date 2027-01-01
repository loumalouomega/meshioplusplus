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

#pragma once

/**
 * @file operations/pipeline_internal.hpp
 * @brief Internal helpers shared across the pipeline implementation units.
 *
 * Operation-private (not installed).
 */

// System includes
#include <cstdint>
#include <functional>
#include <optional>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/mfem.hpp"
#include "meshioplusplus/formats/step.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/mmg.hpp"
#include "meshioplusplus/operations/pipeline.hpp"
#include "meshioplusplus/operations/refine.hpp"
#include "meshioplusplus/operations/refine_patches.hpp"
#include "meshioplusplus/operations/render.hpp"

namespace meshioplusplus::detail {

struct JsonValue;

/// What a caller other than `run_pipeline` (the MCP server) puts in place of
/// the run's file access; an empty hook keeps the engine's own.
struct PipeHooks {
    /// Reads the Input in place of `registry_read`, except for the CAD and NURBS
    /// inputs of a step that needs the model.
    std::function<Mesh(const std::string& rPath, const std::string& rFormat,
                       const ReadOptions& rOptions)>
        mRead;
    /// Resolves each expanded path of a fan-out before anything is written, and
    /// throws to refuse it.
    std::function<std::string(const std::string& rPath)> mOutputPath;
    /// Called after each output is written; @p rKey is the piece's key.
    std::function<void(const std::string& rKey, const std::string& rPath, const Mesh& rMesh)>
        mWritten;
    /// The Output path is taken as it is: braces are not fan-out tokens.
    bool mLiteralOutput = false;
    /// False runs the steps for their report and writes nothing.
    bool mWriteOutput = true;
};

/// `run_pipeline` with @p rHooks.
PipelineReport pipe_run(const Pipeline& rPipeline, const PipeHooks& rHooks);

/// One step-parameter value from JSON: a scalar or a homogeneous array.
/// @p rContext names it in the error.
PipelineValue pipe_value_from_json(const JsonValue& rValue, const std::string& rContext);

struct PipeModel {
    std::optional<NurbsInfo> mNurbs;
    std::optional<BrepInfo> mBrep;
    /// Why there is no model, for the error a model step raises without one.
    std::string mWhy;

    bool Has() const { return mNurbs.has_value() || mBrep.has_value(); }
    void Drop(std::string Why) {
        mNurbs.reset();
        mBrep.reset();
        mWhy = std::move(Why);
    }
};

std::string pipe_err(const PipelineStep& rStep, const std::string& rWhat);
const PipelineValue* pipe_find(const PipelineStep& rStep, const char* pKey);
bool pipe_is_empty_array(const PipelineValue& rValue);
double pipe_number(const PipelineStep& rStep, const char* pKey, double fallback);
/// The integer in @p Value, what `pipe_number` read for @p pKey.
template <class T>
T pipe_integer(const PipelineStep& rStep, const char* pKey, double Value) {
    const T n = static_cast<T>(Value);
    if (static_cast<double>(n) != Value)
        throw std::invalid_argument(
            pipe_err(rStep, std::string("'") + pKey + "' must be an integer"));
    return n;
}
bool pipe_flag(const PipelineStep& rStep, const char* pKey, bool fallback);
std::string pipe_text(const PipelineStep& rStep, const char* pKey, const char* pFallback);
std::vector<double> pipe_dvec(const PipelineStep& rStep, const char* pKey);
std::vector<std::int64_t> pipe_ivec(const PipelineStep& rStep, const char* pKey);
std::vector<std::string> pipe_svec(const PipelineStep& rStep, const char* pKey);
std::uint32_t pipe_fit_types(const PipelineStep& rStep);
std::uint64_t pipe_seed(const PipelineStep& rStep, const char* pKey, std::uint64_t fallback);
double pipe_refine_stop(RefineStop stop);
void pipe_vec3(const PipelineStep& rStep, const char* pKey, double* pOut);
std::string pipe_trim(const std::string& rText);
std::size_t pipe_total_cells(const Mesh& rMesh);
void pipe_push_step(PipelineReport& rReport, const PipelineStep& rStep,
                    std::vector<std::pair<std::string, double>> counters = {});
MmgParameters pipe_mmg_parameters(const PipelineStep& rStep, const Mesh& rMesh);
void pipe_mmg_report(PipelineReport& rReport, const PipelineStep& rStep, const MmgReport& rR,
                     std::vector<std::pair<std::string, double>> extra = {});
Mesh pipe_apply_transform(const Mesh& rMesh, const PipelineStep& rStep, PipelineReport& rReport);
Mesh pipe_apply_data_manage(Mesh mesh, const PipelineStep& rStep, PipelineReport& rReport);
RenderOptions pipe_snap_render_options(const PipelineStep& rStep);
TextOptions pipe_snap_text_options(const PipelineStep& rStep);
Mesh pipe_read_extra(const std::string& rPath);
void pipe_validate_v2(const PipelineStep& rStep);

std::optional<Mesh> pipe_try_dispatch_a(Mesh& mesh, const PipelineStep& rStep,
                                        PipelineReport& rReport, PipeModel* pModel);
std::optional<Mesh> pipe_try_dispatch_b(Mesh& mesh, const PipelineStep& rStep,
                                        PipelineReport& rReport);

}  // namespace meshioplusplus::detail
