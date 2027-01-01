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
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <string>
#include <utility>
#include <variant>
#include <vector>
#include <unordered_set>

// Project includes
#include "meshioplusplus/operations/pipeline.hpp"
#include "meshioplusplus/detail/length_unit.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/registry.hpp"
#include "meshioplusplus/skin.hpp"
#include "meshioplusplus/operations/agglomerate.hpp"
#include "meshioplusplus/operations/clean.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/operations/render.hpp"
#include "meshioplusplus/operations/curvature.hpp"
#include "meshioplusplus/operations/feature_edges.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/operations/iga.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "meshioplusplus/operations/boundary_layer.hpp"
#include "meshioplusplus/operations/extrude.hpp"
#include "meshioplusplus/operations/mirror.hpp"
#include "meshioplusplus/operations/tetrahedralize.hpp"
#include "meshioplusplus/operations/project_to_cad.hpp"
#include "meshioplusplus/formats/cad_json.hpp"
#include "meshioplusplus/formats/iges.hpp"
#include "meshioplusplus/formats/openscad.hpp"
#include "meshioplusplus/formats/mfem.hpp"
#include "meshioplusplus/formats/step.hpp"
#include "meshioplusplus/operations/fit_primitives.hpp"
#include "meshioplusplus/operations/refine_patches.hpp"
#include "meshioplusplus/operations/segment.hpp"
#include "meshioplusplus/operations/select.hpp"
#include "meshioplusplus/operations/tessellate.hpp"
#include "meshioplusplus/operations/tet_poly.hpp"
#include "meshioplusplus/operations/interfaces.hpp"
#include "meshioplusplus/operations/normals.hpp"
#include "meshioplusplus/operations/quality_gate.hpp"
#include "meshioplusplus/operations/check_conformity.hpp"
#include "meshioplusplus/operations/check_tetrahedra.hpp"
#include "meshioplusplus/operations/find_intersections.hpp"
#include "meshioplusplus/operations/thickness.hpp"
#include "meshioplusplus/operations/deviation.hpp"
#include "meshioplusplus/operations/bake_texture.hpp"
#include "meshioplusplus/operations/colorize.hpp"
#include "meshioplusplus/operations/region_ops.hpp"
#include "meshioplusplus/operations/repair.hpp"
#include "meshioplusplus/operations/coordinates.hpp"
#include "meshioplusplus/operations/hull.hpp"
#include "meshioplusplus/operations/filter_points.hpp"
#include "meshioplusplus/operations/point_normals.hpp"
#include "meshioplusplus/operations/reconstruct_surface.hpp"
#include "meshioplusplus/operations/remesh_quads.hpp"
#include "meshioplusplus/operations/cut.hpp"
#include "meshioplusplus/operations/streamlines.hpp"
#include "meshioplusplus/operations/registration.hpp"
#include "meshioplusplus/operations/auto_align.hpp"
#include "meshioplusplus/operations/fit_curves.hpp"
#include "meshioplusplus/operations/silhouette.hpp"
#include "meshioplusplus/operations/measure.hpp"
#include "meshioplusplus/operations/remove_islands.hpp"
#include "meshioplusplus/operations/flip_normals.hpp"
#include "meshioplusplus/operations/clip.hpp"
#include "meshioplusplus/operations/offset_surface.hpp"
#include "meshioplusplus/operations/constrain_primitives.hpp"
#include "meshioplusplus/operations/fit_cad_loop.hpp"
#include "meshioplusplus/operations/profile_solid.hpp"
#include "meshioplusplus/operations/eigenmodes.hpp"
#include "meshioplusplus/operations/morph.hpp"
#include "meshioplusplus/operations/untangle.hpp"
#include "meshioplusplus/operations/metric.hpp"
#include "meshioplusplus/operations/geodesic.hpp"
#include "meshioplusplus/operations/parameterize.hpp"
#include "meshioplusplus/operations/sobolev_deform.hpp"
#include "meshioplusplus/operations/crop.hpp"
#include "meshioplusplus/operations/data_average.hpp"
#include "meshioplusplus/operations/data_calc.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/operations/data_condition.hpp"
#include "meshioplusplus/operations/tensor_invariants.hpp"
#include "meshioplusplus/operations/data_manage.hpp"
#include "meshioplusplus/operations/decimate.hpp"
#include "meshioplusplus/operations/decimate_volume.hpp"
#include "meshioplusplus/operations/error.hpp"
#include "meshioplusplus/operations/error_size.hpp"
#include "meshioplusplus/operations/gradient.hpp"
#include "meshioplusplus/operations/hessian.hpp"
#include "meshioplusplus/operations/isosurface.hpp"
#include "meshioplusplus/operations/sdf.hpp"
#include "meshioplusplus/operations/voxelize.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/octree.hpp"
#include "meshioplusplus/operations/octree_mesh.hpp"
#include "meshioplusplus/operations/partition.hpp"
#include "meshioplusplus/operations/merge.hpp"
#include "meshioplusplus/operations/interpolate.hpp"
#include "meshioplusplus/operations/split.hpp"
#include "meshioplusplus/operations/undo_green.hpp"
#include "meshioplusplus/operations/quality.hpp"
#include "meshioplusplus/operations/refine.hpp"
#include "meshioplusplus/operations/reorder.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "meshioplusplus/operations/slice.hpp"
#include "meshioplusplus/operations/smooth.hpp"
#include "meshioplusplus/operations/sniff.hpp"
#include "meshioplusplus/operations/subdivide.hpp"
#include "meshioplusplus/operations/subdivide_surface.hpp"
#include "meshioplusplus/operations/units.hpp"
#include "meshioplusplus/operations/mesh_boolean.hpp"
#include "meshioplusplus/operations/surface.hpp"
#include "meshioplusplus/operations/transform.hpp"
#include "meshioplusplus/operations/mmg.hpp"
#include "meshioplusplus/operations/remesh.hpp"
#include "meshioplusplus/operations/remesh_volume.hpp"
#include "meshioplusplus/operations/optimize_volume.hpp"
#include "meshioplusplus/operations/adapt_volume.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "../detail/ghost_names.hpp"

#include "pipeline_table.hpp"
#include "../detail/text_utils.hpp"

#include "pipeline_internal.hpp"

namespace meshioplusplus {

namespace detail {

// --------------------------------------------------------------------------
// Typed parameter access. Every getter throws std::invalid_argument naming the
// step and the key on a type mismatch -- a mis-typed settings entry must fail
// by name, never coerce silently (beyond the one deliberate int->double
// widening, which mirrors JSON's single number type).
// --------------------------------------------------------------------------

std::string pipe_err(const PipelineStep& rStep, const std::string& rWhat) {
    return "meshio++: pipeline: step '" + rStep.mOp + "': " + rWhat;
}

const PipelineValue* pipe_find(const PipelineStep& rStep, const char* pKey) {
    auto it = rStep.mParams.find(pKey);
    return it == rStep.mParams.end() ? nullptr : &it->second;
}

/// True when the value is an empty array of any element type. An empty JSON
/// array carries no element type, so the parser stores it arbitrarily and the
/// typed getters must all accept it as "empty of my type".
bool pipe_is_empty_array(const PipelineValue& rValue) {
    if (const auto* d = std::get_if<std::vector<double>>(&rValue))
        return d->empty();
    if (const auto* i = std::get_if<std::vector<std::int64_t>>(&rValue))
        return i->empty();
    if (const auto* s = std::get_if<std::vector<std::string>>(&rValue))
        return s->empty();
    return false;
}

double pipe_number(const PipelineStep& rStep, const char* pKey, double fallback) {
    const PipelineValue* v = pipe_find(rStep, pKey);
    if (!v)
        return fallback;
    if (const auto* d = std::get_if<double>(v))
        return *d;
    if (const auto* i = std::get_if<std::int64_t>(v))
        return static_cast<double>(*i);
    throw std::invalid_argument(
        pipe_err(rStep, std::string("parameter '") + pKey + "' must be a number"));
}

bool pipe_flag(const PipelineStep& rStep, const char* pKey, bool fallback) {
    const PipelineValue* v = pipe_find(rStep, pKey);
    if (!v)
        return fallback;
    if (const auto* b = std::get_if<bool>(v))
        return *b;
    throw std::invalid_argument(
        pipe_err(rStep, std::string("parameter '") + pKey + "' must be a boolean"));
}

std::string pipe_text(const PipelineStep& rStep, const char* pKey, const char* pFallback) {
    const PipelineValue* v = pipe_find(rStep, pKey);
    if (!v)
        return pFallback;
    if (const auto* s = std::get_if<std::string>(v))
        return *s;
    throw std::invalid_argument(
        pipe_err(rStep, std::string("parameter '") + pKey + "' must be a string"));
}

/// Numeric array (int entries widened to double). Empty when the key is absent.
std::vector<double> pipe_dvec(const PipelineStep& rStep, const char* pKey) {
    const PipelineValue* v = pipe_find(rStep, pKey);
    if (!v)
        return {};
    if (pipe_is_empty_array(*v))
        return {};
    if (const auto* d = std::get_if<std::vector<double>>(v))
        return *d;
    if (const auto* i = std::get_if<std::vector<std::int64_t>>(v)) {
        std::vector<double> out;
        out.reserve(i->size());
        for (const std::int64_t val : *i)
            out.push_back(static_cast<double>(val));
        return out;
    }
    throw std::invalid_argument(
        pipe_err(rStep, std::string("parameter '") + pKey + "' must be an array of numbers"));
}

/// Integer array. Doubles are accepted only when integral (JSON has one
/// number type, so `[0, 1.0]` is a legitimate spelling of an index list).
std::vector<std::int64_t> pipe_ivec(const PipelineStep& rStep, const char* pKey) {
    const PipelineValue* v = pipe_find(rStep, pKey);
    if (!v)
        return {};
    if (pipe_is_empty_array(*v))
        return {};
    if (const auto* i = std::get_if<std::vector<std::int64_t>>(v))
        return *i;
    if (const auto* d = std::get_if<std::vector<double>>(v)) {
        std::vector<std::int64_t> out;
        out.reserve(d->size());
        for (double x : *d) {
            if (x != std::floor(x))
                throw std::invalid_argument(
                    pipe_err(rStep, std::string("parameter '") + pKey + "' must hold integers"));
            out.push_back(static_cast<std::int64_t>(x));
        }
        return out;
    }
    throw std::invalid_argument(
        pipe_err(rStep, std::string("parameter '") + pKey + "' must be an array of integers"));
}

std::vector<std::string> pipe_svec(const PipelineStep& rStep, const char* pKey) {
    const PipelineValue* v = pipe_find(rStep, pKey);
    if (!v)
        return {};
    if (pipe_is_empty_array(*v))
        return {};
    if (const auto* s = std::get_if<std::vector<std::string>>(v))
        return *s;
    throw std::invalid_argument(
        pipe_err(rStep, std::string("parameter '") + pKey + "' must be an array of strings"));
}

/// The `1 << FitPrimitiveType` mask of a `Types` list of primitive names.
std::uint32_t pipe_fit_types(const PipelineStep& rStep) {
    static const char* const names[] = {"plane", "sphere", "cylinder", "cone", "torus"};
    std::uint32_t mask = 0;
    for (const std::string& t : pipe_svec(rStep, "Types")) {
        bool found = false;
        for (int k = 0; k < 5; ++k)
            if (t == names[k]) {
                mask |= 1u << (k + 1);
                found = true;
            }
        if (!found)
            throw std::invalid_argument(
                pipe_err(rStep, "unknown primitive type '" + t + "' in 'Types'"));
    }
    return mask;
}

/// A `RansacSeed`: a non-negative integer no larger than 2^53, the largest a
/// JSON number (a double) carries exactly; absent, `fallback`.
std::uint64_t pipe_seed(const PipelineStep& rStep, const char* pKey, std::uint64_t fallback) {
    const PipelineValue* v = pipe_find(rStep, pKey);
    if (!v)
        return fallback;
    constexpr double max_seed = 9007199254740992.0;  // 2^53
    const std::string what =
        std::string("parameter '") + pKey + "' must be an integer in [0, 2^53] (9007199254740992)";
    if (const auto* i = std::get_if<std::int64_t>(v)) {
        if (*i < 0 || *i > (std::int64_t{1} << 53))
            throw std::invalid_argument(pipe_err(rStep, what));
        return static_cast<std::uint64_t>(*i);
    }
    if (const auto* d = std::get_if<double>(v)) {
        if (!(*d >= 0.0 && *d <= max_seed) || *d != std::floor(*d))
            throw std::invalid_argument(pipe_err(rStep, what));
        return static_cast<std::uint64_t>(*d);
    }
    throw std::invalid_argument(pipe_err(rStep, what));
}

/// The `RefineStop` code a report carries as `Stop` (counters are numbers):
/// 0 unchanged, 1 small_gain, 2 iteration_cap, 3 energy_rose.
double pipe_refine_stop(RefineStop stop) {
    return static_cast<double>(static_cast<std::int32_t>(stop));
}

/// A required 3-vector (`Point`, `Normal`, `Translate`, ...).
void pipe_vec3(const PipelineStep& rStep, const char* pKey, double* pOut) {
    std::vector<double> v = pipe_dvec(rStep, pKey);
    if (v.size() != 3)
        throw std::invalid_argument(
            pipe_err(rStep, std::string("parameter '") + pKey + "' must be an array of 3 numbers"));
    for (int i = 0; i < 3; ++i)
        pOut[i] = v[static_cast<std::size_t>(i)];
}

std::string pipe_trim(const std::string& rText) {
    return meshioplusplus::detail::TextUtils::Trim(rText, meshioplusplus::detail::TextUtils::kSpaceTab);
}

/// Cells across every block. The uniform mesh API counts per block only.
std::size_t pipe_total_cells(const Mesh& rMesh) {
    std::size_t n = 0;
    for (const auto& block : rMesh.CellRange())
        n += block.NumCells();
    return n;
}

// --------------------------------------------------------------------------
// The step vocabulary. One table, consumed by validate_pipeline_step and by
// the error messages -- the dispatcher itself reads known keys only, so a
// caller-side converter (the WASM binding) may copy every key it was given
// and rely on validation to reject the unknown ones.
// --------------------------------------------------------------------------

// The step table is generated with the Python engine's (pipeline_table.hpp).
using detail::pipe_op_table;
using detail::PipeOpSpec;

const PipeOpSpec* pipe_find_op(const std::string& rOp) {
    for (const auto& spec : pipe_op_table())
        if (rOp == spec.mName)
            return &spec;
    return nullptr;
}

/// The single-mesh-chain scope rule: these exist as operations but cannot be a
/// step, and the error must say where to go instead.
const char* pipe_excluded_hint(const std::string& rOp) {
    if (rOp == "Merge")
        return "'Merge' needs several input meshes and is not a pipeline step; "
               "use the `merge` CLI verb";
    if (rOp == "Interpolate")
        return "'Interpolate' needs a second (source) mesh and is not a pipeline "
               "step; use the `interpolate` CLI verb";
    if (rOp == "Split")
        return "'Split' produces several output meshes and is not a pipeline "
               "step; use the `split` CLI verb";
    if (rOp == "Shrinkwrap")
        return "'Shrinkwrap' needs a second (target) mesh and is not a pipeline "
               "step; use the `shrinkwrap` CLI verb";
    if (rOp == "Diff")
        return "'Diff' compares two meshes and is not a pipeline step; use the "
               "`diff` CLI verb";
    if (rOp == "UndoGreen")
        return "'UndoGreen' needs a second (coarse) mesh and is not a pipeline "
               "step; use the `undo-green` CLI verb";
    if (rOp == "MeshBoolean")
        return "'MeshBoolean' needs a second mesh and is not a pipeline "
               "step; use the `mesh-boolean` CLI verb";
    if (rOp == "ConservativeInterpolate")
        return "'ConservativeInterpolate' needs a second (source) mesh and is not "
               "a pipeline step; use the `conservative-interpolate` CLI verb";
    return nullptr;
}

/// Renders one pipeline step as `Op(Key=value, Key=value, ...)` for the
/// provenance operation chain -- `mParams` is a `std::map`, so key order is
/// already deterministic without a separate sort here.
std::string pipe_render_op(const PipelineStep& rStep) {
    auto out = detail::make_classic_ostringstream();
    out << rStep.mOp << "(";
    bool first = true;
    for (const auto& [key, value] : rStep.mParams) {
        if (!first)
            out << ", ";
        first = false;
        out << key << "=";
        std::visit(
            [&](const auto& v) {
                using T = std::decay_t<decltype(v)>;
                if constexpr (std::is_same_v<T, bool>) {
                    out << (v ? "true" : "false");
                } else if constexpr (std::is_same_v<T, std::vector<double>> ||
                                     std::is_same_v<T, std::vector<std::int64_t>> ||
                                     std::is_same_v<T, std::vector<std::string>>) {
                    out << "[";
                    for (std::size_t i = 0; i < v.size(); ++i) {
                        if (i)
                            out << ", ";
                        out << v[i];
                    }
                    out << "]";
                } else {
                    out << v;
                }
            },
            value);
    }
    out << ")";
    return out.str();
}

void pipe_push_step(PipelineReport& rReport, const PipelineStep& rStep,
                    std::vector<std::pair<std::string, double>> counters) {
    rReport.mSteps.push_back(PipelineStepReport{rStep.mOp, std::move(counters)});
    // A no-op when no provenance scope is open (the common case); when one
    // is, this is what lets a written file's "Operation:" lines match the
    // pipeline's own report instead of drifting from it.
    detail::provenance_add_operation(pipe_render_op(rStep));
}

/// The shared MMG parameters of a step (roadmap 3.2); `Frozen` names a point region.
MmgParameters pipe_mmg_parameters(const PipelineStep& rStep, const Mesh& rMesh) {
    MmgParameters o;
    o.mHmin = pipe_number(rStep, "Hmin", -1.0);
    o.mHmax = pipe_number(rStep, "Hmax", -1.0);
    o.mHausd = pipe_number(rStep, "Hausd", -1.0);
    o.mHgrad = pipe_number(rStep, "Hgrad", -1.0);
    o.mHgradreq = pipe_number(rStep, "Hgradreq", -1.0);
    o.mAngleDetection = pipe_number(rStep, "AngleDetection", 45.0);
    o.mOptim = pipe_flag(rStep, "Optim", false);
    o.mNoInsert = pipe_flag(rStep, "NoInsert", false);
    o.mNoSwap = pipe_flag(rStep, "NoSwap", false);
    o.mNoMove = pipe_flag(rStep, "NoMove", false);
    o.mNoSurf = pipe_flag(rStep, "NoSurf", false);
    o.mNreg = pipe_flag(rStep, "Nreg", false);
    o.mOpnbdy = pipe_flag(rStep, "Opnbdy", false);
    o.mRequired = pipe_svec(rStep, "Required");
    const std::string frozen = pipe_text(rStep, "Frozen", "");
    if (!frozen.empty()) {
        const std::size_t r = rMesh.FindRegion(frozen, RegionKind::Point);
        if (r == Mesh::npos)
            throw std::invalid_argument(
                pipe_err(rStep, "parameter 'Frozen' names no point region '" + frozen + "'"));
        const meshioplusplus::Region& region = rMesh.Region(r);
        o.mFrozen.assign(rMesh.NumPoints(), 0);
        for (std::size_t k = 0; k < region.NumEntries(); ++k)
            o.mFrozen[static_cast<std::size_t>(region.Entries()[k])] = 1;
    }
    return o;
}

/// An MMG step's counters, and its warnings into the run's.
void pipe_mmg_report(PipelineReport& rReport, const PipelineStep& rStep, const MmgReport& rR,
                     std::vector<std::pair<std::string, double>> extra) {
    std::vector<std::pair<std::string, double>> counters{
        {"NumPointsIn", static_cast<double>(rR.mNumPointsIn)},
        {"NumPointsOut", static_cast<double>(rR.mNumPointsOut)},
        {"NumElementsIn", static_cast<double>(rR.mNumElementsIn)},
        {"NumElementsOut", static_cast<double>(rR.mNumElementsOut)},
        {"LowFailure", rR.mStatus == MmgStatus::LowFailure ? 1.0 : 0.0},
        {"QualityMin", rR.mQuality.mMin},
        {"QualityMean", rR.mQuality.mMean}};
    for (auto& counter : extra)
        counters.push_back(std::move(counter));
    pipe_push_step(rReport, rStep, std::move(counters));
    for (const std::string& w : rR.mWarnings)
        rReport.mWarnings.push_back(w);
}

// --------------------------------------------------------------------------
// Per-op appliers. The nine ops the browser viewer's pipeline already had are
// transcriptions of the former wasm `apply_one_op` -- defaults, counters and
// warning strings identical (bindings/wasm/js_bindings.cpp now dispatches
// through here, so drift is structurally impossible).
// --------------------------------------------------------------------------

Mesh pipe_apply_transform(const Mesh& rMesh, const PipelineStep& rStep, PipelineReport& rReport) {
    AffineTransform xf;
    int given = 0;
    if (pipe_find(rStep, "Translate")) {
        double t[3];
        pipe_vec3(rStep, "Translate", t);
        xf = transform_translation(t[0], t[1], t[2]);
        ++given;
    }
    if (pipe_find(rStep, "Scale")) {
        // A bare number is the uniform-scale spelling; `pipe_dvec` refuses a
        // scalar, so read it as a number before it is asked for an array.
        const PipelineValue* scale_value = pipe_find(rStep, "Scale");
        std::vector<double> v;
        if (std::holds_alternative<double>(*scale_value) ||
            std::holds_alternative<std::int64_t>(*scale_value))
            v.assign(1, pipe_number(rStep, "Scale", 1.0));
        else
            v = pipe_dvec(rStep, "Scale");
        if (v.size() == 1)
            xf = transform_scale(v[0], v[0], v[0]);
        else if (v.size() == 3)
            xf = transform_scale(v[0], v[1], v[2]);
        else
            throw std::invalid_argument(
                pipe_err(rStep, "'Scale' expects one number or an array of 3"));
        ++given;
    }
    if (pipe_find(rStep, "RotateAxis") || pipe_find(rStep, "RotateDegrees")) {
        double axis[3];
        pipe_vec3(rStep, "RotateAxis", axis);
        if (!pipe_find(rStep, "RotateDegrees"))
            throw std::invalid_argument(pipe_err(rStep, "'RotateAxis' requires 'RotateDegrees'"));
        const double deg = pipe_number(rStep, "RotateDegrees", 0.0);
        xf = transform_rotation(axis[0], axis[1], axis[2], deg * std::numbers::pi / 180.0);
        ++given;
    }
    if (pipe_find(rStep, "Matrix")) {
        std::vector<double> v = pipe_dvec(rStep, "Matrix");
        if (v.size() != 16)
            throw std::invalid_argument(
                pipe_err(rStep, "'Matrix' expects 16 values (row-major 4x4)"));
        xf = transform_from_matrix(v.data());
        ++given;
    }
    const bool units = pipe_find(rStep, "ScaleUnits");
    if (units) {
        xf = transform_units(pipe_number(rStep, "ScaleUnits", 1.0));
        ++given;
    }
    if (given != 1)
        throw std::invalid_argument(
            pipe_err(rStep,
                     "give exactly one of 'Translate'/'Scale'/'RotateAxis'+'RotateDegrees'/"
                     "'Matrix'/'ScaleUnits'"));
    Mesh out = transform(rMesh, xf, pipe_flag(rStep, "RotateData", false));
    // A unit conversion changes the unit a mesh states it is in (roadmap 7.1.4).
    if (units)
        detail::rescale_mesh_length_unit(out, pipe_number(rStep, "ScaleUnits", 1.0));
    pipe_push_step(rReport, rStep);
    return out;
}

Mesh pipe_apply_data_manage(Mesh mesh, const PipelineStep& rStep, PipelineReport& rReport) {
    // DataDrop / DataKeep / DataRename share the location-keyed shape.
    struct Loc {
        const char* mKey;
        DataLocation mLocation;
    };
    static const Loc locations[] = {{"Point", DataLocation::Point},
                                    {"Cell", DataLocation::Cell},
                                    {"Field", DataLocation::Field}};
    if (rStep.mOp == "DataDrop") {
        const bool ignore_missing = pipe_flag(rStep, "IgnoreMissing", false);
        for (const Loc& loc : locations)
            if (pipe_find(rStep, loc.mKey))
                mesh = data_drop(mesh, loc.mLocation, pipe_svec(rStep, loc.mKey), ignore_missing);
    } else if (rStep.mOp == "DataKeep") {
        // Keep affects only the locations it mentions (the data_manage rule) --
        // an absent key leaves that location alone, an empty list drops it all.
        for (const Loc& loc : locations)
            if (pipe_find(rStep, loc.mKey))
                mesh = data_keep(mesh, loc.mLocation, pipe_svec(rStep, loc.mKey),
                                 /*IgnoreMissing=*/false);
    } else {  // DataRename
        for (const Loc& loc : locations) {
            for (const std::string& entry : pipe_svec(rStep, loc.mKey)) {
                // "OLD:NEW" splits on the LAST colon: data names routinely
                // carry colons (`gmsh:physical`) -- the CLI's documented rule.
                std::size_t pos = entry.rfind(':');
                if (pos == std::string::npos || pos == 0 || pos + 1 == entry.size())
                    throw std::invalid_argument(
                        pipe_err(rStep, "rename entry '" + entry + "' must be 'OLD:NEW'"));
                mesh =
                    data_rename(mesh, loc.mLocation, entry.substr(0, pos), entry.substr(pos + 1));
            }
        }
    }
    pipe_push_step(rReport, rStep);
    return mesh;
}

// --- Snapshot (v16.34.0) ------------------------------------------------------

/// `#rrggbb`, `#rrggbbaa` or `none` (transparent) for the Snapshot colour parameters.
RenderColor pipe_snap_color(const PipelineStep& rStep, const char* pKey,
                            const RenderColor& rFallback) {
    if (!pipe_find(rStep, pKey))
        return rFallback;
    const std::string text = pipe_text(rStep, pKey, "");
    if (text == "none" || text == "transparent")
        return {0, 0, 0, 0};
    auto hex = [&](std::size_t At) {
        int v = 0;
        for (std::size_t k = At; k < At + 2; ++k) {
            const char c = text[k];
            const int d = c >= '0' && c <= '9'   ? c - '0'
                          : c >= 'a' && c <= 'f' ? c - 'a' + 10
                          : c >= 'A' && c <= 'F' ? c - 'A' + 10
                                                 : -1;
            if (d < 0)
                throw std::invalid_argument(pipe_err(
                    rStep,
                    std::string("parameter '") + pKey + "' must be #rrggbb, #rrggbbaa or none"));
            v = v * 16 + d;
        }
        return static_cast<std::uint8_t>(v);
    };
    if ((text.size() != 7 && text.size() != 9) || text[0] != '#')
        throw std::invalid_argument(pipe_err(
            rStep, std::string("parameter '") + pKey + "' must be #rrggbb, #rrggbbaa or none"));
    return {hex(1), hex(3), hex(5), text.size() == 9 ? hex(7) : static_cast<std::uint8_t>(255)};
}

int pipe_snap_choice(const PipelineStep& rStep, const char* pKey,
                     const std::vector<std::string>& rNames, int Fallback) {
    if (!pipe_find(rStep, pKey))
        return Fallback;
    const std::string name = pipe_text(rStep, pKey, "");
    for (std::size_t k = 0; k < rNames.size(); ++k)
        if (rNames[k] == name)
            return static_cast<int>(k);
    std::string all;
    for (const std::string& n : rNames)
        all += (all.empty() ? "" : ", ") + n;
    throw std::invalid_argument(pipe_err(
        rStep,
        std::string("parameter '") + pKey + "' must be one of " + all + ", not '" + name + "'"));
}

RenderOptions pipe_snap_render_options(const PipelineStep& rStep) {
    RenderOptions o;
    o.mWidth = static_cast<int>(pipe_number(rStep, "Width", o.mWidth));
    o.mHeight = static_cast<int>(pipe_number(rStep, "Height", o.mHeight));
    o.mSupersample = static_cast<int>(pipe_number(rStep, "Supersample", o.mSupersample));
    o.mView = pipe_text(rStep, "View", "");
    o.mAzimuth = pipe_number(rStep, "Azimuth", o.mAzimuth);
    o.mElevation = pipe_number(rStep, "Elevation", o.mElevation);
    o.mRoll = pipe_number(rStep, "Roll", o.mRoll);
    if (pipe_flag(rStep, "Perspective", false))
        o.mProjection = RenderProjection::Perspective;
    o.mFovDeg = pipe_number(rStep, "Fov", o.mFovDeg);
    o.mZoom = pipe_number(rStep, "Zoom", o.mZoom);
    o.mShading = static_cast<RenderShading>(
        pipe_snap_choice(rStep, "Shading", {"none", "flat", "smooth"}, 1));
    o.mEdges =
        static_cast<RenderEdges>(pipe_snap_choice(rStep, "Edges", {"none", "all", "feature"}, 0));
    o.mFeatureAngle = pipe_number(rStep, "FeatureAngle", o.mFeatureAngle);
    o.mBackground = pipe_snap_color(rStep, "Background", o.mBackground);
    o.mFillColor = pipe_snap_color(rStep, "FillColor", o.mFillColor);
    o.mColorBy = pipe_text(rStep, "ColorBy", "");
    if (pipe_find(rStep, "Component"))
        o.mComponent = static_cast<int>(pipe_number(rStep, "Component", 0.0));
    o.mTheme = static_cast<RenderTheme>(pipe_snap_choice(rStep, "Theme", {"none", "synthwave"}, 0));
    // The theme brings its own colormap unless one is named.
    o.mCmap =
        pipe_text(rStep, "Cmap", o.mTheme == RenderTheme::Synthwave ? "synthwave" : "viridis");
    o.mScanlines = pipe_flag(rStep, "Scanlines", false);
    o.mBloom = pipe_flag(rStep, "Bloom", false);
    o.mFringe = pipe_flag(rStep, "Fringe", false);
    o.mGridFloor = pipe_flag(rStep, "GridFloor", false);
    if (pipe_find(rStep, "VMin"))
        o.mVMin = pipe_number(rStep, "VMin", 0.0);
    if (pipe_find(rStep, "VMax"))
        o.mVMax = pipe_number(rStep, "VMax", 0.0);
    o.mColorbar = pipe_flag(rStep, "Colorbar", false);
    o.mAxes = pipe_flag(rStep, "Axes", false);
    o.mScaleBar = pipe_flag(rStep, "ScaleBar", false);
    o.mReduce = pipe_text(rStep, "Reduce", "");
    o.mExpr = pipe_text(rStep, "Expr", "");
    if (pipe_find(rStep, "ClipLow"))
        o.mClipLow = pipe_number(rStep, "ClipLow", 0.0);
    if (pipe_find(rStep, "ClipHigh"))
        o.mClipHigh = pipe_number(rStep, "ClipHigh", 100.0);
    o.mSymmetric = pipe_flag(rStep, "Symmetric", false);
    o.mScale =
        static_cast<RenderScale>(pipe_snap_choice(rStep, "Scale", {"linear", "log", "symlog"}, 0));
    o.mScaleThreshold = pipe_number(rStep, "ScaleThreshold", o.mScaleThreshold);
    o.mCategorical = pipe_flag(rStep, "Categorical", false);
    o.mColorRegions = pipe_flag(rStep, "ColorRegions", false);
    o.mCategoryEdges = pipe_flag(rStep, "CategoryEdges", false);
    o.mIsolines = static_cast<std::int32_t>(pipe_number(rStep, "Isolines", 0.0));
    o.mIsoLevels = pipe_dvec(rStep, "IsoLevels");
    o.mVectors = pipe_text(rStep, "Vectors", "");
    o.mVectorCount = static_cast<std::int32_t>(pipe_number(rStep, "VectorCount", o.mVectorCount));
    o.mWarp = pipe_text(rStep, "Warp", "");
    o.mWarpScale = pipe_number(rStep, "WarpScale", o.mWarpScale);
    o.mWarpOutline = pipe_flag(rStep, "WarpOutline", false);
    o.mDiagnostic = static_cast<RenderDiagnostic>(pipe_snap_choice(
        rStep, "Diagnostic",
        {"none", "quality", "inverted", "degenerate", "orientation", "free_edges", "edge_length"},
        0));
    o.mQualityMetric = pipe_text(rStep, "QualityMetric", "");
    // Cut-away planes: a flat list of numbers, six per plane (a point and the
    // normal of the side kept).
    const std::vector<double> cut = pipe_dvec(rStep, "Cutaway");
    if (cut.size() % 6 != 0 || cut.size() > 12)
        throw std::invalid_argument(
            pipe_err(rStep,
                     "parameter 'Cutaway' must be one or two planes of six numbers each "
                     "(a point, then the normal of the side kept)"));
    for (std::size_t i = 0; i + 6 <= cut.size(); i += 6) {
        RenderCutaway plane;
        plane.mPoint = {cut[i], cut[i + 1], cut[i + 2]};
        plane.mNormal = {cut[i + 3], cut[i + 4], cut[i + 5]};
        o.mCutaways.push_back(plane);
    }
    o.mCutawayTint = pipe_snap_color(rStep, "CutawayTint", o.mCutawayTint);
    o.mStreamlines = pipe_text(rStep, "Streamlines", "");
    o.mStreamSeeds = static_cast<std::int32_t>(pipe_number(rStep, "StreamSeeds", o.mStreamSeeds));
    o.mStreamLength = pipe_number(rStep, "StreamLength", o.mStreamLength);
    o.mStreamColor = pipe_snap_color(rStep, "StreamColor", o.mStreamColor);
    return o;
}

TextOptions pipe_snap_text_options(const PipelineStep& rStep) {
    TextOptions t;
    t.mCols = static_cast<int>(pipe_number(rStep, "Cols", 100.0));
    t.mRows = static_cast<int>(pipe_number(rStep, "Rows", 40.0));
    t.mEncoding = static_cast<TextEncoding>(pipe_snap_choice(
        rStep, "Encoding", {"halfblock", "quadrant", "sextant", "braille", "ascii"}, 0));
    t.mDepth = static_cast<ColorDepth>(
        pipe_snap_choice(rStep, "ColorDepth", {"truecolor", "256", "16", "mono"}, 0));
    return t;
}

// --------------------------------------------------------------------------
}  // namespace detail

namespace {

using namespace detail;

// The CAD model a run carries (roadmap 6.1.1). A CAD read returns a B-rep
// (CAD JSON, STEP, IGES) or a NURBS model (MFEM) beside the mesh it samples;
// `run_pipeline` keeps it from Input to the model steps that use it
// (`MeshCadSurface`, `IgaSample`, `IgaRefine`), and `FitCad` hands on the solid
// it fits. Any other step drops it: nothing else keeps a model in step with
// the mesh it changes, so a model step after one fails by name rather than
// meshing a model the mesh no longer matches.
// --------------------------------------------------------------------------

bool pipe_is_model_step(const std::string& rOp) {
    return rOp == "MeshCadSurface" || rOp == "IgaSample" || rOp == "IgaRefine";
}

/// Read the Input as `registry_read` would, keeping the model a CAD read
/// returns beside the mesh (the same readers the CLI's iga and mesh-cad verbs
/// and `mio_read_with_info` use).

Mesh pipe_read_with_model(const std::string& rPath, const std::string& rFormat,
                          const ReadOptions& rOptions, PipeModel& rModel) {
    if (rFormat == "mfem") {
        NurbsInfo nurbs;
        Mesh mesh = read_mfem(rPath, {}, rOptions, nurbs);
        if (nurbs.mPatches.empty())
            rModel.Drop("Input '" + rPath + "' is an MFEM mesh with no NURBS patches");
        else
            rModel.mNurbs = std::move(nurbs);
        return mesh;
    }
    if (rFormat == "cad_json" || rFormat == "step" || rFormat == "iges" || rFormat == "openscad") {
        BrepInfo brep;
        Mesh mesh = rFormat == "cad_json" ? read_cad_json(rPath, brep)
                    : rFormat == "step"   ? read_step(rPath, brep)
                    : rFormat == "iges"   ? read_iges(rPath, brep)
                                          : read_openscad(rPath, brep);
        rModel.mBrep = std::move(brep);
        return mesh;
    }
    rModel.Drop("Input format '" + rFormat +
                "' carries none (read CAD JSON, STEP, IGES, OpenSCAD or an MFEM NURBS mesh)");
    return registry_read(rPath, rFormat, rOptions);
}

/// `Subdivisions` / `Elevate`: a number for every direction, or one to three
/// integers with the missing directions at @p Default (`iga_refine`'s rule).
std::array<std::int32_t, 3> pipe_iga_triple(const PipelineStep& rStep, const char* pKey,
                                            std::int32_t Default) {
    const PipelineValue* v = pipe_find(rStep, pKey);
    if (!v)
        return {Default, Default, Default};
    if (std::holds_alternative<double>(*v) || std::holds_alternative<std::int64_t>(*v)) {
        const auto n = static_cast<std::int32_t>(pipe_number(rStep, pKey, Default));
        return {n, n, n};
    }
    const std::vector<std::int64_t> values = pipe_ivec(rStep, pKey);
    if (values.empty() || values.size() > 3)
        throw std::invalid_argument(
            pipe_err(rStep, std::string("'") + pKey + "' must be a number or 1 to 3 integers"));
    std::array<std::int32_t, 3> out{Default, Default, Default};
    for (std::size_t i = 0; i < values.size(); ++i)
        out[i] = static_cast<std::int32_t>(values[i]);
    return out;
}

Mesh pipe_apply_model_step(const PipelineStep& rStep, PipelineReport& rReport, PipeModel& rModel) {
    const std::string& op = rStep.mOp;
    if (!rModel.Has())
        throw std::invalid_argument(pipe_err(rStep,
                                             "needs a CAD model, and the pipeline carries "
                                             "none: " +
                                                 rModel.mWhy));
    if (op == "MeshCadSurface") {
        if (!rModel.mBrep)
            throw std::invalid_argument(pipe_err(
                rStep, "meshes a B-rep (CAD JSON, STEP or IGES), not an MFEM NURBS model"));
        if (!pipe_find(rStep, "TargetSize"))
            throw std::invalid_argument(pipe_err(rStep, "'TargetSize' is required"));
        MeshCadSurfaceOptions o;
        o.mTargetSize = pipe_number(rStep, "TargetSize", 0.0);
        o.mMaxChordalDeviation = pipe_number(rStep, "MaxChordalDeviation", o.mMaxChordalDeviation);
        o.mMinPointsPerEdge = static_cast<std::int64_t>(
            pipe_number(rStep, "MinPointsPerEdge", static_cast<double>(o.mMinPointsPerEdge)));
        o.mGeometricTolerance = pipe_number(rStep, "Tolerance", o.mGeometricTolerance);
        o.mRecordFaceIds = pipe_flag(rStep, "RecordFaceIds", o.mRecordFaceIds);
        o.mEdges = pipe_flag(rStep, "Edges", o.mEdges);
        o.mMatchUnreferencedTrims =
            pipe_flag(rStep, "MatchUnreferencedTrims", o.mMatchUnreferencedTrims);
        o.mStrict = pipe_flag(rStep, "Strict", o.mStrict);
        o.mMaxPoints = static_cast<std::int64_t>(
            pipe_number(rStep, "MaxPoints", static_cast<double>(o.mMaxPoints)));
        o.mMinAngleDeg = pipe_number(rStep, "MinAngle", o.mMinAngleDeg);
        o.mSmoothIterations = static_cast<std::int64_t>(
            pipe_number(rStep, "SmoothIterations", static_cast<double>(o.mSmoothIterations)));
        const std::string method = pipe_text(rStep, "SmoothMethod", "laplacian");
        if (method == "laplacian")
            o.mSmoothMethod = MeshCadSmoothing::Laplacian;
        else if (method == "odt")
            o.mSmoothMethod = MeshCadSmoothing::Odt;
        else
            throw std::invalid_argument(
                pipe_err(rStep, "'SmoothMethod' must be 'laplacian' or 'odt'"));
        o.mOrder =
            static_cast<std::int32_t>(pipe_number(rStep, "Order", static_cast<double>(o.mOrder)));
        o.mCurvatureDeviation = pipe_number(rStep, "CurvatureDeviation", o.mCurvatureDeviation);
        o.mCellsAcrossGaps = pipe_number(rStep, "CellsAcrossGaps", o.mCellsAcrossGaps);
        o.mGrading = pipe_number(rStep, "Grading", o.mGrading);
        o.mPoleRings = static_cast<std::int32_t>(
            pipe_number(rStep, "PoleRings", static_cast<double>(o.mPoleRings)));
        const std::string metric = pipe_text(rStep, "Metric", "mean");
        if (metric == "mean")
            o.mMetric = MeshCadMetric::Mean;
        else if (metric == "varying")
            o.mMetric = MeshCadMetric::Varying;
        else
            throw std::invalid_argument(pipe_err(rStep, "'Metric' must be 'mean' or 'varying'"));
        // Given sizes (v17.19.0): a flat list of index, size pairs.
        MeshCadSizeSources sources;
        const auto pairs = [&](const char* pKey) {
            const std::vector<double> flat = pipe_dvec(rStep, pKey);
            if (flat.size() % 2 != 0)
                throw std::invalid_argument(
                    pipe_err(rStep, std::string("'") + pKey + "' must list index, size pairs"));
            std::vector<std::pair<std::int64_t, double>> v;
            for (std::size_t i = 0; i < flat.size(); i += 2) {
                if (flat[i] != std::floor(flat[i]))
                    throw std::invalid_argument(pipe_err(
                        rStep, std::string("'") + pKey + "': an index must be an integer"));
                v.emplace_back(static_cast<std::int64_t>(flat[i]), flat[i + 1]);
            }
            return v;
        };
        sources.mFaceSizes = pairs("FaceSizes");
        sources.mEdgeSizes = pairs("EdgeSizes");
        sources.mVirtualEdges = pipe_flag(rStep, "VirtualEdges", false);
        Mesh background;
        if (pipe_find(rStep, "Background")) {
            background = pipe_read_extra(pipe_text(rStep, "Background", ""));
            sources.pBackground = &background;
            sources.mBackgroundArray = pipe_text(rStep, "BackgroundArray", "size");
        }
        // A metric from a field's Hessian (roadmap 6.10.2).
        Mesh metric_background;
        if (pipe_find(rStep, "MetricBackground")) {
            metric_background = pipe_read_extra(pipe_text(rStep, "MetricBackground", ""));
            sources.pMetricBackground = &metric_background;
        }
        sources.mMetricArray = pipe_text(rStep, "MetricArray", "");
        sources.mMetricError = pipe_number(rStep, "MetricError", 0.0);
        // v17.20.0: the reparametrisation, model tolerances, virtual faces and
        // corner lopping.
        o.mReparamConditionNumber =
            pipe_number(rStep, "ReparamConditionNumber", o.mReparamConditionNumber);
        MeshCadSurfaceExtras extras;
        extras.mModelTolerances = pipe_flag(rStep, "ModelTolerances", true);
        extras.mVirtualFaces = pipe_flag(rStep, "VirtualFaces", true);
        extras.mLopCorners = pipe_flag(rStep, "LopCorners", false);
        // Roadmap 6.6.3 and 6.8.
        extras.mUntangle = pipe_flag(rStep, "Untangle", false);
        const std::string quads = pipe_text(rStep, "Quads", "none");
        if (quads == "none")
            extras.mQuads = MeshCadQuads::None;
        else if (quads == "dominant")
            extras.mQuads = MeshCadQuads::Dominant;
        else if (quads == "all")
            extras.mQuads = MeshCadQuads::All;
        else
            throw std::invalid_argument(
                pipe_err(rStep, "'Quads' must be 'none', 'dominant' or 'all'"));
        const std::string quad_pairs = pipe_text(rStep, "QuadPairs", "matching");
        if (quad_pairs == "matching")
            extras.mQuadPairs = MeshCadQuadPairs::Matching;
        else if (quad_pairs == "greedy")
            extras.mQuadPairs = MeshCadQuadPairs::Greedy;
        else
            throw std::invalid_argument(
                pipe_err(rStep, "'QuadPairs' must be 'matching' or 'greedy'"));
        MeshCadSurfaceExtrasReport extras_report;
        MeshCadSurfaceResult r =
            mesh_cad_surface(*rModel.mBrep, o, sources, extras, nullptr, &extras_report);
        const auto count = [](const auto& rRecords, auto Pred) {
            return static_cast<double>(std::count_if(rRecords.begin(), rRecords.end(), Pred));
        };
        for (const std::string& w : r.mWarnings)
            rReport.mWarnings.push_back("MeshCadSurface: " + w);
        pipe_push_step(
            rReport, rStep,
            {{"NumPoints", static_cast<double>(r.mNumPoints)},
             {"NumTriangles", static_cast<double>(r.mNumTriangles)},
             {"NumFaces", static_cast<double>(r.mNumFaces)},
             {"NumFailed", static_cast<double>(r.mNumFailed)},
             {"NumOpenEdges", static_cast<double>(r.mNumOpenEdges)},
             {"NumNonManifoldEdges", static_cast<double>(r.mNumNonManifoldEdges)},
             {"NumRefinementPoints", static_cast<double>(r.mNumRefinementPoints)},
             {"NumCurvedStraightened", static_cast<double>(r.mNumCurvedStraightened)},
             {"NumReparametrised",
              count(extras_report.mReparametrised, [](const auto& rF) { return rF.mTaken; })},
             {"NumMergedFaces",
              count(extras_report.mMergedFaces, [](const auto& rM) { return rM.mMerged; })},
             {"NumLoppedCorners", static_cast<double>(extras_report.mLoppedCorners.size())},
             {"NumUntangled", static_cast<double>(extras_report.mNumUntangled)},
             {"NumQuads", static_cast<double>(extras_report.mNumQuads)},
             {"MinAngleDeg", r.mMinAngleDeg},
             {"MaxAngleDeg", r.mMaxAngleDeg}});
        return std::move(r.mMesh);
    }
    // IgaSample, IgaRefine: the model is sampled (refined first), and the run
    // carries the model the sampling describes on.
    IgaSampleOptions so;
    so.mSubdivisions = static_cast<std::int32_t>(
        pipe_number(rStep, op == "IgaRefine" ? "SampleSubdivisions" : "Subdivisions", 0.0));
    so.mTrimSamples = static_cast<std::int32_t>(pipe_number(rStep, "TrimSamples", 16.0));
    so.mTrim = pipe_flag(rStep, "Trim", true);
    so.mEdges = pipe_flag(rStep, "Edges", true);
    Mesh out;
    if (op == "IgaRefine") {
        IgaRefineOptions ro;
        ro.mSubdivisions = pipe_iga_triple(rStep, "Subdivisions", 1);
        ro.mElevate = pipe_iga_triple(rStep, "Elevate", 0);
        if (rModel.mNurbs) {
            const NurbsInfo refined = iga_refine(*rModel.mNurbs, ro);
            NurbsInfo mapped;
            out = iga_sample(refined, so, &mapped);
            rModel.mNurbs = std::move(mapped);
        } else if (rModel.mBrep) {
            rModel.mBrep = iga_refine(*rModel.mBrep, ro);
            out = iga_sample(*rModel.mBrep, so);
        }
    } else if (rModel.mNurbs) {
        NurbsInfo mapped;
        out = iga_sample(*rModel.mNurbs, so, &mapped);
        rModel.mNurbs = std::move(mapped);
    } else if (rModel.mBrep) {
        out = iga_sample(*rModel.mBrep, so);
    }
    const std::size_t num_patches = rModel.mNurbs  ? rModel.mNurbs->mPatches.size()
                                    : rModel.mBrep ? rModel.mBrep->mPatches.size()
                                                   : 0;
    pipe_push_step(rReport, rStep,
                   {{"NumPatches", static_cast<double>(num_patches)},
                    {"NumPoints", static_cast<double>(out.NumPoints())},
                    {"NumCells", static_cast<double>(pipe_total_cells(out))}});
    return out;
}

}  // namespace

std::vector<std::pair<std::string, std::vector<std::string>>> pipeline_op_table() {
    std::vector<std::pair<std::string, std::vector<std::string>>> out;
    for (const auto& spec : pipe_op_table()) {
        std::vector<std::string> keys(spec.mKeys.begin(), spec.mKeys.end());
        out.emplace_back(spec.mName, std::move(keys));
    }
    return out;
}

void validate_pipeline_step(const PipelineStep& rStep) {
    const PipeOpSpec* spec = detail::pipe_find_op(rStep.mOp);
    if (!spec) {
        if (const char* hint = detail::pipe_excluded_hint(rStep.mOp))
            throw std::invalid_argument("meshio++: pipeline: " + std::string(hint));
        std::string known;
        for (const auto& s : pipe_op_table()) {
            if (!known.empty())
                known += ", ";
            known += s.mName;
        }
        throw std::invalid_argument("meshio++: pipeline: unknown operation '" + rStep.mOp +
                                    "' (known: " + known + ")");
    }
    for (const auto& kv : rStep.mParams) {
        const bool known = std::any_of(spec->mKeys.begin(), spec->mKeys.end(),
                                       [&](const char* pKey) { return kv.first == pKey; });
        if (!known) {
            std::string keys;
            for (const char* k : spec->mKeys) {
                if (!keys.empty())
                    keys += ", ";
                keys += k;
            }
            throw std::invalid_argument(pipe_err(
                rStep,
                "unknown parameter '" + kv.first + "'" +
                    (keys.empty() ? " (the op takes no parameters)" : " (known: " + keys + ")")));
        }
    }
}

namespace {

/// The body of `apply_pipeline_step`; @p pModel is the run's model when the
/// caller is `run_pipeline` (null from every other caller, which carries none).
Mesh pipe_apply_step(Mesh mesh, const PipelineStep& rStep, PipelineReport& rReport,
                     PipeModel* pModel) {
    const std::string& op = rStep.mOp;

    if (pipe_is_model_step(op)) {
        if (!pModel)
            throw std::invalid_argument(detail::pipe_err(
                rStep,
                "needs the CAD model a pipeline's Input reads, which only a whole run "
                "carries (run_pipeline), not a step applied on its own"));
        return pipe_apply_model_step(rStep, rReport, *pModel);
    }

    if (auto out = detail::pipe_try_dispatch_a(mesh, rStep, rReport, pModel))
        return std::move(*out);
    if (auto out = detail::pipe_try_dispatch_b(mesh, rStep, rReport))
        return std::move(*out);

    // validate_pipeline_step() rejects unknown ops with a better message; this
    // is the backstop for a caller that skipped validation.
    if (const char* hint = detail::pipe_excluded_hint(op))
        throw std::invalid_argument("meshio++: pipeline: " + std::string(hint));
    throw std::invalid_argument("meshio++: pipeline: unknown operation '" + op + "'");
}

}  // namespace

Mesh apply_pipeline_step(Mesh mesh, const PipelineStep& rStep, PipelineReport& rReport) {
    return pipe_apply_step(std::move(mesh), rStep, rReport, nullptr);
}

Mesh run_pipeline_steps(Mesh mesh, const std::vector<PipelineStep>& rSteps,
                        PipelineReport& rReport) {
    for (const PipelineStep& step : rSteps) {
        validate_pipeline_step(step);
        mesh = apply_pipeline_step(std::move(mesh), step, rReport);
    }
    return mesh;
}

std::vector<std::pair<std::string, std::vector<std::string>>> pipeline_v2_op_table() {
    auto table = pipeline_op_table();
    for (const PipeOpSpec& r_spec : detail::pipe_v2_steps())
        table.emplace_back(r_spec.mName,
                           std::vector<std::string>(r_spec.mKeys.begin(), r_spec.mKeys.end()));
    for (const auto& [extra_op, extra_keys] : detail::pipe_v2_extra_keys())
        for (auto& [op, keys] : table)
            if (op == extra_op)
                keys.insert(keys.end(), extra_keys.begin(), extra_keys.end());
    return table;
}

namespace detail {

void pipe_validate_v2(const PipelineStep& rStep) {
    const auto table = pipeline_v2_op_table();
    const auto found = std::find_if(table.begin(), table.end(),
                                    [&](const auto& entry) { return entry.first == rStep.mOp; });
    if (found == table.end()) {
        validate_pipeline_step(rStep);
        return;
    }
    for (const auto& [key, value] : rStep.mParams) {
        (void)value;
        if (std::find(found->second.begin(), found->second.end(), key) == found->second.end())
            throw std::invalid_argument(pipe_err(rStep, "unknown key '" + key + "'"));
    }
    if (rStep.mOp == "Merge" || rStep.mOp == "Interpolate" || rStep.mOp == "UndoGreen" ||
        rStep.mOp == "MeshBoolean") {
        const auto inputs = pipe_svec(rStep, "Inputs");
        if (inputs.empty() || (rStep.mOp != "Merge" && inputs.size() != 1))
            throw std::invalid_argument(pipe_err(
                rStep,
                "Inputs requires " +
                    std::string(rStep.mOp == "Merge" ? "at least one path" : "exactly one path")));
        for (const auto& path : inputs)
            if (path.empty())
                throw std::invalid_argument(pipe_err(rStep, "Inputs paths must not be empty"));
    }
}

Mesh pipe_read_extra(const std::string& rPath) {
    std::string fmt;
    try {
        fmt = resolve_format(rPath, "");
    } catch (const ReadError&) {
        fmt = sniff_format(rPath);
        if (fmt.empty())
            throw;
    }
    return registry_read(rPath, fmt, ReadOptions{});
}

Mesh pipe_apply_v2(Mesh mesh, const PipelineStep& rStep, PipelineReport& rReport,
                   PipeModel* pModel) {
    const auto& op = rStep.mOp;
    if (op == "Merge") {
        std::vector<Mesh> owned;
        for (const auto& path : pipe_svec(rStep, "Inputs"))
            owned.push_back(pipe_read_extra(path));
        std::vector<const Mesh*> inputs{&mesh};
        for (const auto& extra : owned)
            inputs.push_back(&extra);
        MergeOptions options;
        options.weld = pipe_flag(rStep, "Weld", false);
        options.atol = pipe_number(rStep, "Atol", 1e-8);
        options.source_tag = pipe_flag(rStep, "SourceTag", true);
        options.drop_duplicate_cells = pipe_flag(rStep, "DropDuplicateCells", false);
        const auto policy = pipe_text(rStep, "DataPolicy", "intersection");
        if (policy != "intersection" && policy != "fill")
            throw std::invalid_argument(
                pipe_err(rStep, "DataPolicy must be 'intersection' or 'fill'"));
        options.data_policy =
            policy == "fill" ? MergeDataPolicy::Fill : MergeDataPolicy::Intersection;
        auto result = merge(inputs, options);
        pipe_push_step(rReport, rStep, {{"NumInputs", static_cast<double>(inputs.size())}});
        return std::move(result.mMesh);
    }
    if (op == "MeshBoolean") {
        Mesh extra = pipe_read_extra(pipe_svec(rStep, "Inputs")[0]);
        // `Operation`, not `Op`: `Op` is the step's own discriminant.
        MeshBooleanOptions options;
        options.mOp = boolean_op_from_name(pipe_text(rStep, "Operation", "union"));
        options.mBackend = pipe_text(rStep, "Backend", "");
        auto result = mesh_boolean(mesh, extra, options);
        pipe_push_step(rReport, rStep,
                       {{"NumTriangles", static_cast<double>(result.mNumTriangles)}});
        return std::move(result.mMesh);
    }
    if (op == "Interpolate" || op == "UndoGreen") {
        Mesh extra = pipe_read_extra(pipe_svec(rStep, "Inputs")[0]);
        if (op == "UndoGreen") {
            auto result = undo_green(extra, mesh);
            pipe_push_step(rReport, rStep,
                           {{"NumGroupsUndone", static_cast<double>(result.mNumGroupsUndone)},
                            {"NumCellsRemoved", static_cast<double>(result.mNumCellsRemoved)}});
            return std::move(result.mMesh);
        }
        InterpolateOptions options;
        options.mMethod = interpolate_method_from_name(pipe_text(rStep, "Method", "nearest"));
        options.mArrays = pipe_svec(rStep, "Arrays");
        options.mExtrapolate = pipe_flag(rStep, "Extrapolate", false);
        options.mDefaultValue = pipe_number(rStep, "DefaultValue", 0.0);
        options.mOnConflict =
            interpolate_conflict_from_name(pipe_text(rStep, "OnConflict", "error"));
        auto result = interpolate(extra, mesh, options);
        pipe_push_step(rReport, rStep);
        return result;
    }
    return pipe_apply_step(std::move(mesh), rStep, rReport, pModel);
}

}  // namespace detail

namespace {

std::string pipe_piece_path(const std::string& rPattern, const std::string& rKey, bool Part) {
    std::string key;
    for (const char raw_char : rKey) {
        unsigned char c = static_cast<unsigned char>(raw_char);
        key += ((c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') ||
                c == '-' || c == '_' || c == '.')
                   ? static_cast<char>(c)
                   : '_';
    }
    if (key.empty() || key == "." || key == "..")
        key = "_";
    const std::string token = Part ? "{part}" : "{key}";
    std::string path = rPattern;
    std::size_t pos = 0;
    while ((pos = path.find(token, pos)) != std::string::npos) {
        path.replace(pos, token.size(), key);
        pos += key.size();
    }
    if (path.find('{') != std::string::npos || path.find('}') != std::string::npos)
        throw std::invalid_argument("meshio++: pipeline: unsupported Output.Pattern token");
    return path;
}

std::string pipe_normal_path(const std::string& rPath) {
    return std::filesystem::weakly_canonical(std::filesystem::absolute(rPath)).string();
}

void pipe_write_pieces(const Pipeline& rPipeline,
                       std::vector<std::pair<std::string, Mesh>>& rPieces, bool Part,
                       const detail::PipeHooks& rHooks) {
    std::vector<std::string> paths;
    std::unordered_set<std::string> unique, inputs{pipe_normal_path(rPipeline.mInput.mPath)};
    for (const auto& step : rPipeline.mSteps)
        if (step.mOp == "Merge" || step.mOp == "Interpolate" || step.mOp == "UndoGreen" ||
            step.mOp == "MeshBoolean")
            for (const auto& path : pipe_svec(step, "Inputs"))
                inputs.insert(pipe_normal_path(path));
    for (const auto& [key, mesh] : rPieces) {
        (void)mesh;
        auto path = pipe_piece_path(rPipeline.mOutput.mPath, key, Part);
        if (rHooks.mOutputPath)
            path = rHooks.mOutputPath(path);
        const auto canonical = pipe_normal_path(path);
        if (!unique.insert(canonical).second || inputs.count(canonical))
            throw std::invalid_argument(
                "meshio++: pipeline: Output.Pattern collides with another output or an input: " +
                path);
        std::string why;
        const auto fmt = resolve_write_format(path, rPipeline.mOutput.mFormat);
        if (!registry_write_supports(fmt, rPipeline.mOutput.mOptions, why))
            throw WriteError(why);
        paths.push_back(path);
    }
    for (std::size_t i = 0; i < paths.size(); ++i) {
        registry_write_ex(paths[i], rPieces[i].second, rPipeline.mOutput.mFormat,
                          rPipeline.mOutput.mOptions);
        if (rHooks.mWritten)
            rHooks.mWritten(rPieces[i].first, paths[i], rPieces[i].second);
    }
}

}  // namespace

PipelineReport run_pipeline(const Pipeline& rPipeline) {
    return detail::pipe_run(rPipeline, {});
}

PipelineReport detail::pipe_run(const Pipeline& rPipeline, const PipeHooks& rHooks) {
    if (rPipeline.mVersion != 1 && rPipeline.mVersion != 2)
        throw std::invalid_argument("meshio++: pipeline: unsupported Version " +
                                    std::to_string(rPipeline.mVersion) +
                                    " (this build knows 1 and 2)");
    const bool generated = !rPipeline.mSteps.empty() && rPipeline.mSteps[0].mOp == "Generate" &&
                           rPipeline.mInput.mPath.empty();
    if (rPipeline.mInput.mPath.empty() && !generated)
        throw std::invalid_argument("meshio++: pipeline: Input.Path is required");
    if (rPipeline.mOutput.mPath.empty() && rHooks.mWriteOutput)
        throw std::invalid_argument("meshio++: pipeline: Output.Path is required");

    // Validate the whole chain before the (possibly expensive) read: a typo in
    // step 7 must not cost reading a 10 GB mesh first.
    const bool fanout =
        !rHooks.mLiteralOutput && (rPipeline.mOutput.mPath.find("{key}") != std::string::npos ||
                                   rPipeline.mOutput.mPath.find("{part}") != std::string::npos);
    if (rPipeline.mVersion == 2 && !fanout && !rHooks.mLiteralOutput &&
        (rPipeline.mOutput.mPath.find('{') != std::string::npos ||
         rPipeline.mOutput.mPath.find('}') != std::string::npos))
        throw std::invalid_argument(
            "meshio++: pipeline: unsupported Version 2 output token; transient sequence schemas "
            "remain Version 1");
    bool wants_model = false;
    for (std::size_t i = 0; i < rPipeline.mSteps.size(); ++i) {
        const auto& step = rPipeline.mSteps[i];
        if (rPipeline.mVersion == 1)
            validate_pipeline_step(step);
        else
            detail::pipe_validate_v2(step);
        wants_model = wants_model || pipe_is_model_step(step.mOp) ||
                      (step.mOp == "ProjectToCad" && !detail::pipe_find(step, "Model"));
        if (step.mOp == "Split" && (!fanout || i + 1 != rPipeline.mSteps.size()))
            throw std::invalid_argument(
                "meshio++: pipeline: Split must be terminal and requires Output.Pattern with "
                "{key}");
        if (step.mOp == "Partition" && !fanout &&
            (detail::pipe_find(step, "RecordIds") || detail::pipe_find(step, "GhostLayers")))
            throw std::invalid_argument(
                "meshio++: pipeline: RecordIds/GhostLayers require partition fan-out");
    }
    if (fanout) {
        if (rPipeline.mVersion != 2 || rPipeline.mSteps.empty())
            throw std::invalid_argument(
                "meshio++: pipeline: Output.Pattern requires Version 2 and a terminal "
                "Split/Partition");
        const auto& last = rPipeline.mSteps.back();
        const auto token = last.mOp == "Split" ? "{key}" : "{part}";
        if ((last.mOp != "Split" && last.mOp != "Partition") ||
            rPipeline.mOutput.mPath.find(token) == std::string::npos)
            throw std::invalid_argument(
                "meshio++: pipeline: Output.Pattern needs {key} for Split or {part} for Partition");
        pipe_piece_path(rPipeline.mOutput.mPath, "probe", last.mOp == "Partition");
    }

    // Read: resolve_format with the sniff_format fallback, the read-path rule
    // everywhere (the CLI, mio_read, the wasm read_mesh). A generated document
    // has nothing to read.
    std::string rfmt;
    if (!generated) {
        try {
            rfmt = resolve_format(rPipeline.mInput.mPath, rPipeline.mInput.mFormat);
        } catch (const ReadError&) {
            rfmt = sniff_format(rPipeline.mInput.mPath);
            if (rfmt.empty())
                throw;
        }
    }
    if (!generated && !registry_readers().count(rfmt) && !registry_reader_supports_options(rfmt)) {
        std::string hint;
        if (const char* dep = registry_compiled_out(rfmt))
            hint = " (format '" + rfmt + "' is not available in this build; requires " +
                   std::string(dep) + ")";
        throw ReadError("meshio++: pipeline: no reader for format '" + rfmt + "'" + hint);
    }

    // A no-op unless the caller opened a provenance scope around this call
    // (see detail/provenance.hpp) -- the pipeline never opens one itself,
    // consistent with the record being opt-in everywhere.
    if (!generated)
        detail::provenance_set_source(rPipeline.mInput.mPath, rfmt);

    PipelineReport report;
    // The model is read only for a chain that uses it, so every other run
    // reads exactly as before.
    PipeModel model;
    model.mWhy = "the pipeline starts from Generate, not a CAD read";
    Mesh mesh;
    if (!generated && wants_model)
        mesh = pipe_read_with_model(rPipeline.mInput.mPath, rfmt, rPipeline.mInput.mOptions, model);
    else if (!generated && rHooks.mRead)
        mesh = rHooks.mRead(rPipeline.mInput.mPath, rfmt, rPipeline.mInput.mOptions);
    else if (!generated)
        mesh = registry_read(rPipeline.mInput.mPath, rfmt, rPipeline.mInput.mOptions);
    for (std::size_t i = 0; i < rPipeline.mSteps.size(); ++i) {
        const auto& step = rPipeline.mSteps[i];
        if (fanout && i + 1 == rPipeline.mSteps.size()) {
            std::vector<std::pair<std::string, Mesh>> pieces;
            if (step.mOp == "Split") {
                auto result = split(mesh, split_by_from_name(detail::pipe_text(step, "By", "type")),
                                    detail::pipe_text(step, "Tag", ""));
                for (auto& piece : result.mPieces)
                    pieces.emplace_back(piece.mKey, std::move(piece.mMesh));
            } else {
                PartitionOptions options;
                options.mNParts = static_cast<int>(detail::pipe_number(step, "Nparts", 2));
                options.mMethod =
                    partition_method_from_name(detail::pipe_text(step, "Method", "auto"));
                options.mMode = partition_mode_from_name(detail::pipe_text(step, "Mode", "eco"));
                options.mImbalance = detail::pipe_number(step, "Imbalance", 0.03);
                options.mSeed = static_cast<int>(detail::pipe_number(step, "Seed", 0));
                options.mWeightsKey = detail::pipe_text(step, "WeightsKey", "");
                options.mRecordIds = detail::pipe_flag(step, "RecordIds", false);
                options.mGhostLayers =
                    static_cast<int>(detail::pipe_number(step, "GhostLayers", 0));
                auto result = partition(mesh, options);
                for (auto& piece : result.mPieces)
                    pieces.emplace_back(std::to_string(piece.mPartId), std::move(piece.mMesh));
            }
            detail::pipe_push_step(report, step,
                                   {{"NumPieces", static_cast<double>(pieces.size())}});
            pipe_write_pieces(rPipeline, pieces, step.mOp == "Partition", rHooks);
            return report;
        }
        mesh = rPipeline.mVersion == 2 ? pipe_apply_v2(std::move(mesh), step, report, &model)
                                       : pipe_apply_step(std::move(mesh), step, report, &model);
        // Strip structured-grid annotations after any step that modifies
        // geometry or topology (keep for data-only steps and rigid Transform).
        auto pipe_preserves_structured = [](const std::string& rOp) {
            return rOp == "DataCalc" || rOp == "DataCondition" || rOp == "DataDrop" ||
                   rOp == "DataKeep" || rOp == "DataRename" || rOp == "DataAverage" ||
                   rOp == "PointDataToCellData" || rOp == "CellDataToPointData" ||
                   rOp == "Gradient" || rOp == "Hessian" || rOp == "TensorInvariants" ||
                   rOp == "SmoothField" || rOp == "Colorize" || rOp == "BakeTexture" ||
                   rOp == "Transform" || rOp == "Regions" || rOp == "Quality" ||
                   rOp == "FvmQuality" || rOp == "CheckConformity" || rOp == "CheckTetrahedra" ||
                   rOp == "Diagnose" || rOp == "EstimateError" || rOp == "ErrorSize" ||
                   rOp == "SurfaceDistance" || rOp == "Deviation" || rOp == "Thickness" ||
                   rOp == "ComputeCurvature" || rOp == "ComputeNormals" ||
                   rOp == "ComputePointNormals" || rOp == "CriticalPoints" || rOp == "Eigenmodes" ||
                   rOp == "SpectralDescriptors";
        };
        if (!pipe_preserves_structured(step.mOp)) {
            std::vector<std::string> drop_keys;
            for (const std::string& fn : mesh.FieldDataNames())
                if (fn.starts_with("meshio:structured:") || fn == "plot3d:dims")
                    drop_keys.push_back(fn);
            if (!drop_keys.empty())
                mesh = data_drop(mesh, DataLocation::Field, drop_keys);
        }
        // Projected onto it, the mesh matches the model again.
        if (model.Has() && !pipe_is_model_step(step.mOp) && step.mOp != "FitCad" &&
            step.mOp != "ProjectToCad")
            model.Drop("step " + std::to_string(i + 1) + " '" + step.mOp +
                       "' changed the mesh, which drops the model");
    }

    if (!rHooks.mWriteOutput)
        return report;

    const std::string out_fmt =
        resolve_write_format(rPipeline.mOutput.mPath, rPipeline.mOutput.mFormat);
    const WriteOptions& wopts = rPipeline.mOutput.mOptions;
    const char* encoding_name = wopts.mEncoding == WriteEncoding::Ascii         ? "ascii"
                                : wopts.mEncoding == WriteEncoding::Binary      ? "binary"
                                : wopts.mEncoding == WriteEncoding::RawAppended ? "raw_appended"
                                                                                : "";
    const char* codec_name = wopts.mCodecSet ? vtk_codec_name(wopts.mCodec) : "";
    detail::provenance_set_target(out_fmt, encoding_name, codec_name, wopts.mFloatFormat);

    // Write through the parameterized single owner: an Output option the
    // format cannot honour is an error, never silently ignored.
    registry_write_ex(rPipeline.mOutput.mPath, mesh, rPipeline.mOutput.mFormat,
                      rPipeline.mOutput.mOptions);
    if (rHooks.mWritten)
        rHooks.mWritten("", rPipeline.mOutput.mPath, mesh);
    return report;
}

WriteEncoding pipeline_encoding_from_name(const std::string& rName) {
    if (rName.empty() || rName == "default")
        return WriteEncoding::Default;
    if (rName == "ascii")
        return WriteEncoding::Ascii;
    if (rName == "binary")
        return WriteEncoding::Binary;
    if (rName == "raw_appended")
        return WriteEncoding::RawAppended;
    throw std::invalid_argument(
        "meshio++: pipeline: Output.Encoding must be 'ascii', 'binary' or "
        "'raw_appended', not '" +
        rName + "'");
}

detail::VtkCodec pipeline_codec_from_name(const std::string& rName) {
    if (rName == "none")
        return detail::VtkCodec::None;
    if (rName == "zlib")
        return detail::VtkCodec::Zlib;
    if (rName == "lz4")
        return detail::VtkCodec::LZ4;
    if (rName == "zstd")
        return detail::VtkCodec::ZSTD;
    if (rName == "lzf")
        return detail::VtkCodec::LZF;
    throw std::invalid_argument(
        "meshio++: pipeline: Output.Codec must be 'none', 'zlib', "
        "'lz4', 'zstd' or 'lzf', not '" +
        rName + "'");
}

MmapMode pipeline_mmap_from_name(const std::string& rName) {
    if (rName.empty() || rName == "auto")
        return MmapMode::Auto;
    if (rName == "on")
        return MmapMode::On;
    if (rName == "off")
        return MmapMode::Off;
    throw std::invalid_argument(
        "meshio++: pipeline: Input.Options.Mmap must be 'auto', "
        "'on' or 'off', not '" +
        rName + "'");
}

}  // namespace meshioplusplus
