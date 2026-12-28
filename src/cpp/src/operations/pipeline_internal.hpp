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
