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

// External includes
#ifdef MESHIOPLUSPLUS_HAS_JSON
#include <nlohmann/json.hpp>  // IWYU pragma: keep
#endif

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

namespace meshioplusplus {

namespace {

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
    static const char* const kNames[] = {"plane", "sphere", "cylinder", "cone", "torus"};
    std::uint32_t mask = 0;
    for (const std::string& t : pipe_svec(rStep, "Types")) {
        bool found = false;
        for (int k = 0; k < 5; ++k)
            if (t == kNames[k]) {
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
    constexpr double kMaxSeed = 9007199254740992.0;  // 2^53
    const std::string what =
        std::string("parameter '") + pKey + "' must be an integer in [0, 2^53] (9007199254740992)";
    if (const auto* i = std::get_if<std::int64_t>(v)) {
        if (*i < 0 || *i > (std::int64_t{1} << 53))
            throw std::invalid_argument(pipe_err(rStep, what));
        return static_cast<std::uint64_t>(*i);
    }
    if (const auto* d = std::get_if<double>(v)) {
        if (!(*d >= 0.0 && *d <= kMaxSeed) || *d != std::floor(*d))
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
                } else if constexpr (std::is_same_v<T, std::string>) {
                    out << v;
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
                    std::vector<std::pair<std::string, double>> counters = {}) {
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
                     std::vector<std::pair<std::string, double>> extra = {}) {
    std::vector<std::pair<std::string, double>> counters{
        {"NumPointsIn", static_cast<double>(rR.mNumPointsIn)},
        {"NumPointsOut", static_cast<double>(rR.mNumPointsOut)},
        {"NumElementsIn", static_cast<double>(rR.mNumElementsIn)},
        {"NumElementsOut", static_cast<double>(rR.mNumElementsOut)},
        {"LowFailure", rR.mStatus == MmgStatus::LowFailure ? 1.0 : 0.0},
        {"QualityMin", rR.mQuality.mMin},
        {"QualityMean", rR.mQuality.mMean}};
    for (auto& rCounter : extra)
        counters.push_back(std::move(rCounter));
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

Mesh pipe_apply_transform(Mesh mesh, const PipelineStep& rStep, PipelineReport& rReport) {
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
        xf = transform_rotation(axis[0], axis[1], axis[2], deg * 3.14159265358979323846 / 180.0);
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
    Mesh out = transform(mesh, xf, pipe_flag(rStep, "RotateData", false));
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
                                 /*ignore_missing=*/false);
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
// The CAD model a run carries (roadmap 6.1.1). A CAD read returns a B-rep
// (CAD JSON, STEP, IGES) or a NURBS model (MFEM) beside the mesh it samples;
// `run_pipeline` keeps it from Input to the model steps that use it
// (`MeshCadSurface`, `IgaSample`, `IgaRefine`), and `FitCad` hands on the solid
// it fits. Any other step drops it: nothing else keeps a model in step with
// the mesh it changes, so a model step after one fails by name rather than
// meshing a model the mesh no longer matches.
// --------------------------------------------------------------------------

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

bool pipe_is_model_step(const std::string& rOp) {
    return rOp == "MeshCadSurface" || rOp == "IgaSample" || rOp == "IgaRefine";
}

/// Read the Input as `registry_read` would, keeping the model a CAD read
/// returns beside the mesh (the same readers the CLI's iga and mesh-cad verbs
/// and `mio_read_with_info` use).
Mesh pipe_read_extra(const std::string& rPath);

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
    if (rFormat == "cad_json" || rFormat == "step" || rFormat == "iges") {
        BrepInfo brep;
        Mesh mesh = rFormat == "cad_json" ? read_cad_json(rPath, brep)
                    : rFormat == "step"   ? read_step(rPath, brep)
                                          : read_iges(rPath, brep);
        rModel.mBrep = std::move(brep);
        return mesh;
    }
    rModel.Drop("Input format '" + rFormat +
                "' carries none (read CAD JSON, STEP, IGES or an MFEM NURBS mesh)");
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
        } else {
            rModel.mBrep = iga_refine(*rModel.mBrep, ro);
            out = iga_sample(*rModel.mBrep, so);
        }
    } else if (rModel.mNurbs) {
        NurbsInfo mapped;
        out = iga_sample(*rModel.mNurbs, so, &mapped);
        rModel.mNurbs = std::move(mapped);
    } else {
        out = iga_sample(*rModel.mBrep, so);
    }
    pipe_push_step(
        rReport, rStep,
        {{"NumPatches", static_cast<double>(rModel.mNurbs ? rModel.mNurbs->mPatches.size()
                                                          : rModel.mBrep->mPatches.size())},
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
    const PipeOpSpec* spec = pipe_find_op(rStep.mOp);
    if (!spec) {
        if (const char* hint = pipe_excluded_hint(rStep.mOp))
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
                                       [&](const char* k) { return kv.first == k; });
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
            throw std::invalid_argument(
                pipe_err(rStep,
                         "needs the CAD model a pipeline's Input reads, which only a whole run "
                         "carries (run_pipeline), not a step applied on its own"));
        return pipe_apply_model_step(rStep, rReport, *pModel);
    }

    if (op == "BoundaryLayer") {
        if (!pipe_find(rStep, "FirstHeight"))
            throw std::invalid_argument(pipe_err(rStep, "'FirstHeight' is required"));
        BoundaryLayerOptions o;
        o.mFirstHeight = pipe_number(rStep, "FirstHeight", 0.0);
        o.mNumLayers = static_cast<std::int32_t>(
            pipe_number(rStep, "NumLayers", static_cast<double>(o.mNumLayers)));
        o.mGrowth = pipe_number(rStep, "Growth", o.mGrowth);
        o.mReverse = pipe_flag(rStep, "Reverse", o.mReverse);
        o.mCollisionFraction = pipe_number(rStep, "CollisionFraction", o.mCollisionFraction);
        o.mSmoothIterations = static_cast<std::int32_t>(
            pipe_number(rStep, "SmoothIterations", static_cast<double>(o.mSmoothIterations)));
        o.mMaxShrink = static_cast<std::int32_t>(
            pipe_number(rStep, "MaxShrink", static_cast<double>(o.mMaxShrink)));
        const std::string collapse = pipe_text(rStep, "Collapse", "points");
        if (collapse == "points")
            o.mCollapse = BoundaryLayerCollapse::Points;
        else if (collapse == "layers")
            o.mCollapse = BoundaryLayerCollapse::Layers;
        else
            throw std::invalid_argument(
                pipe_err(rStep, "'Collapse' must be 'points' or 'layers', not '" + collapse + "'"));
        o.mNormalSmoothIterations = static_cast<std::int32_t>(pipe_number(
            rStep, "NormalSmoothIterations", static_cast<double>(o.mNormalSmoothIterations)));
        o.mFrontCheck = pipe_flag(rStep, "FrontCheck", o.mFrontCheck);
        BoundaryLayerResult r = boundary_layer(mesh, o);
        pipe_push_step(rReport, rStep,
                       {{"NumCells", static_cast<double>(r.mNumCells)},
                        {"NumShrunk", static_cast<double>(r.mNumShrunk)},
                        {"NumCollapsed", static_cast<double>(r.mNumCollapsed)},
                        {"NumFewerLayers", static_cast<double>(r.mNumFewerLayers)},
                        {"NumFrontCrossings", static_cast<double>(r.mNumFrontCrossings)},
                        {"MinScaledJacobian", r.mMinScaledJacobian}});
        return std::move(r.mMesh);
    }

    if (op == "Extrude") {
        ExtrudeOptions o;
        if (pipe_find(rStep, "Direction"))
            pipe_vec3(rStep, "Direction", o.mDirection.data());
        o.mNumLayers = static_cast<std::int32_t>(
            pipe_number(rStep, "NumLayers", static_cast<double>(o.mNumLayers)));
        o.mRatio = pipe_number(rStep, "Ratio", o.mRatio);
        if (pipe_find(rStep, "Offsets"))
            o.mOffsets = pipe_dvec(rStep, "Offsets");
        o.mRecordLayers = pipe_flag(rStep, "RecordLayers", o.mRecordLayers);
        o.mMaxCells = static_cast<std::int64_t>(
            pipe_number(rStep, "MaxCells", static_cast<double>(o.mMaxCells)));
        SweepResult r = extrude(mesh, o);
        pipe_push_step(rReport, rStep,
                       {{"NumCells", static_cast<double>(r.mNumCells)},
                        {"NumFlipped", static_cast<double>(r.mNumFlipped)},
                        {"MinScaledJacobian", r.mMinScaledJacobian}});
        return std::move(r.mMesh);
    }

    if (op == "Revolve") {
        RevolveOptions o;
        if (pipe_find(rStep, "Axis"))
            pipe_vec3(rStep, "Axis", o.mAxis.data());
        if (pipe_find(rStep, "AxisPoint"))
            pipe_vec3(rStep, "AxisPoint", o.mAxisPoint.data());
        o.mAngle = pipe_number(rStep, "Angle", o.mAngle);
        o.mNumLayers = static_cast<std::int32_t>(
            pipe_number(rStep, "NumLayers", static_cast<double>(o.mNumLayers)));
        o.mTolerance = pipe_number(rStep, "Tolerance", o.mTolerance);
        o.mRecordLayers = pipe_flag(rStep, "RecordLayers", o.mRecordLayers);
        o.mMaxCells = static_cast<std::int64_t>(
            pipe_number(rStep, "MaxCells", static_cast<double>(o.mMaxCells)));
        SweepResult r = revolve(mesh, o);
        pipe_push_step(rReport, rStep,
                       {{"NumCells", static_cast<double>(r.mNumCells)},
                        {"NumOnAxis", static_cast<double>(r.mNumOnAxis)},
                        {"MinScaledJacobian", r.mMinScaledJacobian}});
        return std::move(r.mMesh);
    }

    if (op == "Mirror") {
        MirrorOptions o;
        if (pipe_find(rStep, "Point"))
            pipe_vec3(rStep, "Point", o.mOrigin.data());
        if (pipe_find(rStep, "Normal"))
            pipe_vec3(rStep, "Normal", o.mNormal.data());
        o.mKeepOriginal = pipe_flag(rStep, "KeepOriginal", o.mKeepOriginal);
        o.mWeld = pipe_flag(rStep, "Weld", o.mWeld);
        o.mTolerance = pipe_number(rStep, "Tolerance", o.mTolerance);
        o.mReflectVectorData = pipe_flag(rStep, "ReflectData", o.mReflectVectorData);
        const std::string plane = pipe_text(rStep, "Plane", "");
        if (!plane.empty() && plane != "auto")
            throw std::invalid_argument(pipe_err(rStep, "Plane must be '' or 'auto'"));
        double share = 0.0;
        if (plane == "auto") {
            const SymmetryPlaneResult sp = find_symmetry_plane(mesh);
            o.mOrigin = sp.mOrigin;
            o.mNormal = sp.mNormal;
            share = sp.mShare;
        }
        MirrorResult r = mirror(mesh, o);
        std::vector<std::pair<std::string, double>> counters{
            {"NumFlippedCells", static_cast<double>(r.mNumFlippedCells)},
            {"NumPointsOnPlane", static_cast<double>(r.mNumPointsOnPlane)},
            {"NumDroppedCells", static_cast<double>(r.mNumDroppedCells)}};
        if (plane == "auto")
            counters.emplace_back("SymmetryShare", share);
        pipe_push_step(rReport, rStep, std::move(counters));
        return std::move(r.mMesh);
    }

    if (op == "Tetrahedralize") {
        TetrahedralizeOptions o;
        const std::string backend = pipe_text(rStep, "Backend", "auto");
        if (backend == "auto")
            o.mBackend = TetrahedralizeBackend::Auto;
        else if (backend == "netgen")
            o.mBackend = TetrahedralizeBackend::Netgen;
        else if (backend == "octree")
            o.mBackend = TetrahedralizeBackend::Octree;
        else if (!backend.empty()) {
            // A named mesher (roadmap 7.7.2): the installed tetgen, gmsh or ftetwild.
            o.mBackend = TetrahedralizeBackend::Named;
            o.mProvider = backend;
        } else
            throw std::invalid_argument(
                pipe_err(rStep, "'Backend' must be 'auto', 'netgen', 'octree' or a mesher's name"));
        o.mMaxSize = pipe_number(rStep, "MaxSize", o.mMaxSize);
        o.mMaxVolume = pipe_number(rStep, "MaxVolume", o.mMaxVolume);
        o.mGrading = pipe_number(rStep, "Grading", o.mGrading);
        o.mOptimizeSteps = static_cast<std::int32_t>(
            pipe_number(rStep, "OptimizeSteps", static_cast<double>(o.mOptimizeSteps)));
        o.mMaxCells = static_cast<std::int64_t>(
            pipe_number(rStep, "MaxCells", static_cast<double>(o.mMaxCells)));
        o.mFaceArray = pipe_text(rStep, "FaceArray", o.mFaceArray.c_str());
        o.mPostOptimize = pipe_flag(rStep, "PostOptimize", false);
        TetrahedralizeResult r = tetrahedralize(mesh, o);
        for (const std::string& w : r.mWarnings)
            rReport.mWarnings.push_back("Tetrahedralize: " + w);
        pipe_push_step(rReport, rStep,
                       {{"NumTetrahedra", static_cast<double>(r.mNumTetrahedra)},
                        {"NumPoints", static_cast<double>(r.mNumPoints)},
                        {"NumNewPoints", static_cast<double>(r.mNumNewPoints)},
                        {"NumRegions", static_cast<double>(r.mNumRegions)},
                        {"NumBoundaryTriangles", static_cast<double>(r.mNumBoundaryTriangles)},
                        {"BoundaryPreserved", r.mBoundaryPreserved ? 1.0 : 0.0},
                        {"HausdorffToSurface", r.mHausdorffToSurface},
                        {"MinDihedralDeg", r.mMinDihedralDeg},
                        {"MaxDihedralDeg", r.mMaxDihedralDeg},
                        {"Volume", r.mVolume}});
        return std::move(r.mMesh);
    }

    if (op == "RemeshQuads") {
        // Field-aligned quads through an installed remesher (roadmap 7.7.3).
        RemeshQuadsOptions o;
        o.mTargetFaces = static_cast<std::int64_t>(
            pipe_number(rStep, "TargetFaces", static_cast<double>(o.mTargetFaces)));
        o.mBackend = pipe_text(rStep, "Backend", "auto");
        if (o.mBackend.empty())
            throw std::invalid_argument(
                pipe_err(rStep, "'Backend' must be 'auto' or a quad remesher's name"));
        o.mSharp = pipe_flag(rStep, "Sharp", o.mSharp);
        o.mBoundary = pipe_flag(rStep, "Boundary", o.mBoundary);
        o.mAdaptive = pipe_flag(rStep, "Adaptive", o.mAdaptive);
        o.mDominant = pipe_flag(rStep, "Dominant", o.mDominant);
        o.mSeed =
            static_cast<std::int32_t>(pipe_number(rStep, "Seed", static_cast<double>(o.mSeed)));
        o.mMaxCells = static_cast<std::int64_t>(
            pipe_number(rStep, "MaxCells", static_cast<double>(o.mMaxCells)));
        RemeshQuadsResult r = remesh_quads(mesh, o);
        for (const std::string& w : r.mWarnings)
            rReport.mWarnings.push_back("RemeshQuads: " + w);
        pipe_push_step(rReport, rStep,
                       {{"NumQuads", static_cast<double>(r.mNumQuads)},
                        {"NumTriangles", static_cast<double>(r.mNumTriangles)},
                        {"NumPoints", static_cast<double>(r.mNumPoints)},
                        {"MinScaledJacobian", r.mMinScaledJacobian},
                        {"MeanScaledJacobian", r.mMeanScaledJacobian},
                        {"HausdorffToSurface", r.mHausdorffToSurface}});
        return std::move(r.mMesh);
    }

    if (op == "CutLevelSet") {
        CutOptions o;
        o.mLevelSets = pipe_svec(rStep, "LevelSets");
        const std::vector<double> planes = pipe_dvec(rStep, "Planes");
        if (planes.size() % 6 != 0)
            throw std::invalid_argument(
                pipe_err(rStep, "'Planes' must hold six numbers per plane (origin, then normal)"));
        for (std::size_t i = 0; i < planes.size(); i += 6) {
            CutPlane pl;
            pl.mOrigin = {planes[i], planes[i + 1], planes[i + 2]};
            pl.mNormal = {planes[i + 3], planes[i + 4], planes[i + 5]};
            o.mPlanes.push_back(pl);
        }
        o.mSelection = pipe_text(rStep, "Selection", "");
        o.mIncludeUncut = pipe_flag(rStep, "IncludeUncut", o.mIncludeUncut);
        o.mBackend = pipe_text(rStep, "Backend", "auto");
        o.mDegree =
            static_cast<std::int32_t>(pipe_number(rStep, "Degree", static_cast<double>(o.mDegree)));
        o.mTriangulate = pipe_flag(rStep, "Triangulate", o.mTriangulate);
        o.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", o.mRecordParentIds);
        CutLevelSetResult r = cut_level_set(mesh, o);
        for (const std::string& w : r.mWarnings)
            rReport.mWarnings.push_back("CutLevelSet: " + w);
        pipe_push_step(rReport, rStep,
                       {{"NumCells", static_cast<double>(r.mNumCells)},
                        {"NumCutCells", static_cast<double>(r.mNumCutCells)},
                        {"NumUncutCells", static_cast<double>(r.mNumUncutCells)},
                        {"NumPieces", static_cast<double>(r.mNumPieces)},
                        {"Dimension", static_cast<double>(r.mDimension)},
                        {"Measure", r.mMeasure}});
        return std::move(r.mMesh);
    }

    if (op == "Streamlines") {
        StreamlinesOptions o;
        o.mArray = pipe_text(rStep, "Array", "");
        o.mSeeds = static_cast<std::int64_t>(pipe_number(rStep, "Seeds", 40.0));
        const std::string dir = pipe_text(rStep, "Direction", "both");
        if (dir == "both")
            o.mDirection = StreamlineDirection::Both;
        else if (dir == "forward")
            o.mDirection = StreamlineDirection::Forward;
        else if (dir == "backward")
            o.mDirection = StreamlineDirection::Backward;
        else
            throw std::invalid_argument(
                pipe_err(rStep, "'Direction' must be 'both', 'forward' or 'backward'"));
        const std::string integ = pipe_text(rStep, "Integrator", "rk4");
        if (integ == "rk4")
            o.mIntegrator = StreamlineIntegrator::RK4;
        else if (integ == "rk45")
            o.mIntegrator = StreamlineIntegrator::RK45;
        else
            throw std::invalid_argument(pipe_err(rStep, "'Integrator' must be 'rk4' or 'rk45'"));
        o.mStep = pipe_number(rStep, "Step", 0.0);
        o.mMaxLength = pipe_number(rStep, "MaxLength", 0.5);
        o.mMaxSteps = static_cast<std::int64_t>(pipe_number(rStep, "MaxSteps", 0.0));
        o.mTerminalSpeed = pipe_number(rStep, "TerminalSpeed", 0.0);
        o.mTolerance = pipe_number(rStep, "Tolerance", 1e-6);
        StreamlinesResult r = streamlines(mesh, o);
        pipe_push_step(rReport, rStep,
                       {{"NumLines", static_cast<double>(r.mNumLines)},
                        {"NumSeedsOutside", static_cast<double>(r.mNumSeedsOutside)}});
        return std::move(r.mMesh);
    }

    if (op == "ProjectToCad") {
        BrepInfo owned;
        const BrepInfo* p_brep = nullptr;
        if (pipe_find(rStep, "Model")) {
            const std::string path = pipe_text(rStep, "Model", "");
            const std::string fmt = resolve_format(path, "");
            if (fmt == "cad_json")
                (void)read_cad_json(path, owned);
            else if (fmt == "step")
                (void)read_step(path, owned);
            else if (fmt == "iges")
                (void)read_iges(path, owned);
            else
                throw std::invalid_argument(pipe_err(
                    rStep, "'Model' must be a CAD JSON, STEP or IGES file, not '" + fmt + "'"));
            p_brep = &owned;
        } else if (pModel && pModel->mBrep) {
            p_brep = &*pModel->mBrep;
        } else {
            throw std::invalid_argument(pipe_err(
                rStep,
                "needs 'Model' (a CAD JSON, STEP or IGES file), or the B-rep a CAD Input "
                "carries while no step has changed the mesh" +
                    std::string(pModel && !pModel->mWhy.empty() ? ": " + pModel->mWhy : "")));
        }
        ProjectToCadOptions o;
        o.mFaceArray = pipe_text(rStep, "FaceArray", o.mFaceArray.c_str());
        o.mEdgeArray = pipe_text(rStep, "EdgeArray", o.mEdgeArray.c_str());
        o.mMaxDistance = pipe_number(rStep, "MaxDistance", o.mMaxDistance);
        o.mTrimSamples = static_cast<std::int32_t>(
            pipe_number(rStep, "TrimSamples", static_cast<double>(o.mTrimSamples)));
        ProjectToCadResult r = project_to_cad(mesh, *p_brep, o);
        pipe_push_step(rReport, rStep,
                       {{"NumProjected", static_cast<double>(r.mNumProjected)},
                        {"NumOnEdges", static_cast<double>(r.mNumOnEdges)},
                        {"NumOnCurves", static_cast<double>(r.mNumOnCurves)},
                        {"NumOutsideTrim", static_cast<double>(r.mNumOutsideTrim)},
                        {"MaxMove", r.mMaxMove}});
        return std::move(r.mMesh);
    }

    if (op == "Quality") {
        Mesh out = attach_quality(mesh);
        pipe_push_step(rReport, rStep);
        return out;
    }
    if (op == "Clean") {
        CleanOptions opts;
        opts.weld = pipe_flag(rStep, "Weld", false);
        opts.atol = pipe_number(rStep, "Atol", 1e-8);
        opts.remove_orphans = pipe_flag(rStep, "RemoveOrphans", true);
        opts.drop_degenerate = pipe_flag(rStep, "DropDegenerate", true);
        opts.drop_duplicate_cells = pipe_flag(rStep, "DropDuplicateCells", true);
        auto result = clean(mesh, opts);
        pipe_push_step(
            rReport, rStep,
            {{"PointsWelded", static_cast<double>(result.mPointsWelded)},
             {"PointsRemovedOrphan", static_cast<double>(result.mPointsRemovedOrphan)},
             {"CellsDroppedDegenerate", static_cast<double>(result.mCellsDroppedDegenerate)},
             {"CellsDroppedDuplicate", static_cast<double>(result.mCellsDroppedDuplicate)}});
        return std::move(result.mMesh);
    }
    if (op == "Smooth") {
        SmoothOptions opts;
        opts.mMethod = smooth_method_from_name(pipe_text(rStep, "Method", "taubin"));
        opts.mIterations = static_cast<int>(pipe_number(rStep, "Iterations", 10));
        opts.mLambda = pipe_number(rStep, "Lambda", -1.0);
        opts.mMu = pipe_number(rStep, "Mu", -0.34);
        opts.mFixBoundary = pipe_flag(rStep, "FixBoundary", true);
        opts.mPreserveFeatures = pipe_flag(rStep, "PreserveFeatures", true);
        opts.mFeatureAngleDeg = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mGuardInversion = pipe_flag(rStep, "GuardInversion", true);
        auto result = smooth(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumNodesMoved", static_cast<double>(result.mNumNodesMoved)},
                        {"MaxDisplacement", result.mMaxDisplacement},
                        {"NumSkippedInversion", static_cast<double>(result.mNumSkippedInversion)}});
        return std::move(result.mMesh);
    }
    if (op == "Refine") {
        RefineOptions opts;
        opts.mLevels = static_cast<int>(pipe_number(rStep, "Levels", 1));
        opts.mRecordLevels = pipe_flag(rStep, "RecordLevels", false);
        opts.mRecordHierarchy = pipe_flag(rStep, "RecordHierarchy", false);
        opts.mUndoGreenFirst = pipe_flag(rStep, "UndoGreenFirst", false);
        opts.mClosure = refine_closure_from_name(pipe_text(rStep, "Closure", ""));
        opts.mCells = pipe_ivec(rStep, "Cells");
        opts.mRegion = pipe_text(rStep, "Region", "");
        opts.mPredicateArray = pipe_text(rStep, "Array", "");
        if (!opts.mPredicateArray.empty()) {
            // `Compare`, not `Op`: `Op` is the step's own discriminant.
            opts.mPredicateOp = refine_compare_from_name(pipe_text(rStep, "Compare", "<"));
            opts.mPredicateValue = pipe_number(rStep, "Value", 0.0);
        }
        auto result = refine(mesh, opts);
        pipe_push_step(rReport, rStep);
        return std::move(result.mMesh);
    }
    if (op == "Decimate") {
        DecimateOptions opts;
        opts.mTargetRatio = pipe_number(rStep, "Ratio", -1.0);
        const double faces = pipe_number(rStep, "TargetFaces", -1.0);
        opts.mTargetFaces =
            faces < 0.0 ? static_cast<std::int64_t>(-1) : static_cast<std::int64_t>(faces);
        opts.mMaxError = pipe_number(rStep, "MaxError", -1.0);
        opts.mMaxDeviation = pipe_number(rStep, "MaxDeviation", -1.0);
        opts.mCoverage = pipe_number(rStep, "Coverage", 0.999);
        const double max_faces = pipe_number(rStep, "MaxFaces", -1.0);
        opts.mMaxFaces =
            max_faces < 0.0 ? static_cast<std::int64_t>(-1) : static_cast<std::int64_t>(max_faces);
        const bool bounded = opts.mMaxDeviation >= 0.0 || opts.mMaxFaces >= 0;
        if (opts.mTargetRatio < 0.0 && opts.mTargetFaces < 0 && opts.mMaxError < 0.0 && !bounded)
            opts.mTargetRatio = 0.5;  // a usable pipeline-chip default
        opts.mPlacement = decimate_placement_from_name(pipe_text(rStep, "Placement", "optimal"));
        opts.mPreserveBoundary = pipe_flag(rStep, "PreserveBoundary", true);
        opts.mPreserveFeatures = pipe_flag(rStep, "PreserveFeatures", true);
        opts.mFeatureAngleDeg = pipe_number(rStep, "FeatureAngle", 30.0);
        auto result = decimate(mesh, opts);
        if (!bounded) {
            pipe_push_step(rReport, rStep,
                           {{"FacesRemoved", static_cast<double>(result.mFacesRemoved)},
                            {"CollapsesRejected", static_cast<double>(result.mCollapsesRejected)}});
        } else {
            pipe_push_step(rReport, rStep,
                           {{"FacesRemoved", static_cast<double>(result.mFacesRemoved)},
                            {"CollapsesRejected", static_cast<double>(result.mCollapsesRejected)},
                            {"Deviation", result.mDeviation},
                            {"DeviationMet", result.mDeviationMet ? 1.0 : 0.0},
                            {"Rounds", static_cast<double>(result.mRounds)}});
            if (!result.mDeviationMet)
                rReport.mWarnings.push_back(
                    "decimate: max_faces forbids max_deviation; the step's Deviation is what "
                    "the result keeps");
        }
        return std::move(result.mMesh);
    }
    if (op == "DecimateVolume") {
        DecimateVolumeOptions opts;
        opts.mTargetRatio = pipe_number(rStep, "Ratio", -1.0);
        const double cells = pipe_number(rStep, "TargetCells", -1.0);
        opts.mTargetCells =
            cells < 0.0 ? static_cast<std::int64_t>(-1) : static_cast<std::int64_t>(cells);
        opts.mMaxError = pipe_number(rStep, "MaxError", -1.0);
        if (opts.mTargetRatio < 0.0 && opts.mTargetCells < 0 && opts.mMaxError < 0.0)
            opts.mTargetRatio = 0.5;  // a usable pipeline-chip default
        opts.mPlacement = decimate_placement_from_name(pipe_text(rStep, "Placement", "optimal"));
        opts.mPreserveBoundary = pipe_flag(rStep, "PreserveBoundary", false);
        opts.mPreserveFeatures = pipe_flag(rStep, "PreserveFeatures", true);
        opts.mFeatureAngleDeg = pipe_number(rStep, "FeatureAngle", 30.0);
        auto result = decimate_volume(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"TetsRemoved", static_cast<double>(result.mTetsRemoved)},
                        {"CollapsesRejected", static_cast<double>(result.mCollapsesRejected)}});
        return std::move(result.mMesh);
    }
    if (op == "Partition") {
        PartitionOptions opts;
        opts.mNParts = static_cast<int>(pipe_number(rStep, "Nparts", 2));
        // By name: a registered graph partitioner ("metis", "scotch") resolves too.
        opts.mMethodName = pipe_text(rStep, "Method", "auto");
        opts.mImbalance = pipe_number(rStep, "Imbalance", 0.03);
        opts.mMode = partition_mode_from_name(pipe_text(rStep, "Mode", ""));
        opts.mSeed = static_cast<int>(pipe_number(rStep, "Seed", 0));
        opts.mWeightsKey = pipe_text(rStep, "WeightsKey", "");
        opts.mConnectedParts = pipe_flag(rStep, "ConnectedParts", false);
        // Attach the assignment as cell data rather than splitting into
        // pieces: a pipeline chains one mesh, and colour-by-part is what the
        // browser viewer's partition chip always meant.
        auto labels = partition_labels(mesh, opts);
        mesh.AddCellData(detail::kPartitionPart, std::move(labels));
        pipe_push_step(rReport, rStep, {{"Nparts", pipe_number(rStep, "Nparts", 2)}});
        return mesh;
    }
    if (op == "Slice" || op == "Section") {
        // The planar cross-section: slice() intersects the mesh with the plane
        // and returns a surface (triangle/quad) one dimension lower.
        SliceOptions opts;
        pipe_vec3(rStep, "Point", opts.mOrigin.data());
        pipe_vec3(rStep, "Normal", opts.mNormal.data());
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        opts.mChain = pipe_flag(rStep, "Chain", false);
        opts.mMinLength = pipe_number(rStep, "MinLength", 0.0);
        Mesh section = slice(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"SectionFaces", static_cast<double>(pipe_total_cells(section))}});
        if (pipe_total_cells(section) == 0)
            rReport.mWarnings.push_back(
                "the section is empty; the plane misses the mesh -- move or flip it");
        return section;
    }
    if (op == "RemoveIslands") {
        RemoveIslandsOptions o;
        o.mConnectivity = island_connectivity_from_name(pipe_text(rStep, "Connectivity", "edge"));
        o.mMinDiagonal = pipe_number(rStep, "MinDiagonal", 0.01);
        o.mMinArea = pipe_number(rStep, "MinArea", 0.0);
        o.mMinCells = static_cast<std::int64_t>(pipe_number(rStep, "MinCells", 0.0));
        o.mRelative = pipe_flag(rStep, "Relative", true);
        o.mDryRun = pipe_flag(rStep, "DryRun", false);
        RemoveIslandsResult rr = remove_islands(mesh, o);
        pipe_push_step(rReport, rStep,
                       {{"NumComponents", static_cast<double>(rr.mNumComponents)},
                        {"NumRemoved", static_cast<double>(rr.mNumRemoved)},
                        {"NumCellsRemoved", static_cast<double>(rr.mNumCellsRemoved)}});
        return std::move(rr.mMesh);
    }
    if (op == "FlipNormals") {
        FlipNormalsResult fr = flip_normals(mesh, pipe_text(rStep, "Region", ""));
        pipe_push_step(rReport, rStep, {{"NumFlipped", static_cast<double>(fr.mNumFlipped)}});
        return std::move(fr.mMesh);
    }
    if (op == "Clip") {
        ClipOptions o;
        if (pipe_find(rStep, "Origin"))
            pipe_vec3(rStep, "Origin", o.mOrigin.data());
        if (pipe_find(rStep, "Normal"))
            pipe_vec3(rStep, "Normal", o.mNormal.data());
        const std::string keep = pipe_text(rStep, "Keep", "below");
        if (keep != "below" && keep != "above")
            throw std::invalid_argument(pipe_err(rStep, "Keep is below or above"));
        o.mKeepBelow = keep == "below";
        o.mCap = pipe_flag(rStep, "Cap", true);
        ClipResult cr = clip(mesh, o);
        for (const std::string& w : cr.mWarnings)
            rReport.mWarnings.push_back("clip: " + w);
        pipe_push_step(rReport, rStep,
                       {{"NumSplit", static_cast<double>(cr.mNumSplit)},
                        {"NumCapTriangles", static_cast<double>(cr.mNumCapTriangles)},
                        {"NumLoops", static_cast<double>(cr.mNumLoops)}});
        return std::move(cr.mMesh);
    }
    if (op == "ProfileSolid") {
        ProfileSolidOptions o;
        o.mFeatures = profile_features_from_text(pipe_text(rStep, "Features", ""));
        o.mProvider = pipe_text(rStep, "Provider", "");
        o.mDeflection = pipe_number(rStep, "Deflection", 0.0);
        const std::string scan_path = pipe_text(rStep, "Scan", "");
        Mesh scan;
        if (!scan_path.empty())
            scan = pipe_read_extra(scan_path);
        ProfileSolidResult r = profile_solid(mesh, pipe_text(rStep, "Step", ""), o,
                                             scan_path.empty() ? nullptr : &scan);
        for (const std::string& w : r.mWarnings)
            rReport.mWarnings.push_back("profile_solid: " + w);
        pipe_push_step(rReport, rStep,
                       {{"Volume", r.mVolume},
                        {"NumFaces", static_cast<double>(r.mNumFaces)},
                        {"Valid", r.mValid ? 1.0 : 0.0}});
        return std::move(r.mMesh);
    }
    if (op == "ConstrainPrimitives") {
        ConstrainPrimitivesOptions o;
        o.mFaceTolerance = pipe_number(rStep, "FaceTolerance", 0.0);
        o.mAngleToleranceDeg = pipe_number(rStep, "AngleTolerance", -1.0);
        o.mDistanceTolerance = pipe_number(rStep, "DistanceTolerance", -1.0);
        o.mMinFraction = pipe_number(rStep, "MinFraction", -1.0);
        // "A:B:REL" texts separated by commas.
        const auto relations = [&](const std::string& rText, const char* pKey) {
            std::vector<PrimitiveRelation> out;
            const std::string& text = rText;
            std::size_t at = 0;
            while (at < text.size()) {
                std::size_t end = text.find(',', at);
                if (end == std::string::npos)
                    end = text.size();
                const std::string item = text.substr(at, end - at);
                const std::size_t i = item.find(':');
                const std::size_t j = i == std::string::npos ? i : item.find(':', i + 1);
                if (j == std::string::npos)
                    throw std::invalid_argument(
                        pipe_err(rStep, std::string(pKey) + " is A:B:RELATION, comma-separated"));
                out.push_back({std::stoll(item.substr(0, i)),
                               std::stoll(item.substr(i + 1, j - i - 1)),
                               primitive_relation_from_name(item.substr(j + 1))});
                at = end + 1;
            }
            return out;
        };
        o.mForce = relations(pipe_text(rStep, "Force", ""), "Force");
        o.mForbid = relations(pipe_text(rStep, "Forbid", ""), "Forbid");
        ConstrainPrimitivesResult r = constrain_primitives(mesh, o);
        pipe_push_step(rReport, rStep,
                       {{"NumConstrained", static_cast<double>(r.mNumConstrained)},
                        {"NumGroups", static_cast<double>(r.mNumGroups)},
                        {"NumRelations", static_cast<double>(r.mRelations.size())},
                        {"NumUnmet", static_cast<double>(r.mUnmet.size())}});
        return std::move(r.mMesh);
    }
    if (op == "FaceSupport") {
        const std::string scan_path = pipe_text(rStep, "Scan", "");
        if (scan_path.empty())
            throw std::invalid_argument(pipe_err(rStep, "needs Scan, the scan's path"));
        FaceSupportOptions o;
        o.mTolerance = pipe_number(rStep, "Tolerance", 0.0);
        o.mMeasuredShare = pipe_number(rStep, "MeasuredShare", 0.9);
        o.mInferredShare = pipe_number(rStep, "InferredShare", 0.1);
        o.mHoleData = pipe_text(rStep, "HoleData", "repair:hole");
        FaceSupportResult r = face_support(mesh, pipe_read_extra(scan_path), o);
        pipe_push_step(rReport, rStep,
                       {{"NumMeasured", static_cast<double>(r.mNumMeasured)},
                        {"NumPartial", static_cast<double>(r.mNumPartial)},
                        {"NumInferred", static_cast<double>(r.mNumInferred)},
                        {"ShareWithin", r.mShareWithin}});
        return std::move(r.mMesh);
    }
    if (op == "FitCadIterate") {
        FitCadIterateOptions o;
        o.mPartClass = fit_cad_part_class_from_name(pipe_text(rStep, "PartClass", "any"));
        o.mTargetWithin = pipe_number(rStep, "TargetWithin", 0.0);
        o.mTargetExplained = pipe_number(rStep, "TargetExplained", 0.0);
        o.mSegmentTolerance = pipe_number(rStep, "SegmentTolerance", 0.0);
        o.mFitTolerance = pipe_number(rStep, "FitTolerance", 0.0);
        o.mMaxRounds = static_cast<std::int64_t>(pipe_number(rStep, "MaxRounds", 4));
        o.mWorstFaces = static_cast<std::int64_t>(pipe_number(rStep, "WorstFaces", 3));
        o.mRefineFactor = pipe_number(rStep, "RefineFactor", 0.25);
        const std::string backend = pipe_text(rStep, "Backend", "auto");
        if (backend == "native")
            o.mFitCad.mBackend = FitCadBackend::Native;
        else if (backend == "occt")
            o.mFitCad.mBackend = FitCadBackend::Occt;
        else if (backend != "auto")
            throw std::invalid_argument(pipe_err(rStep, "Backend is auto, occt or native"));
        FitCadIterateResult r = fit_cad_iterate(mesh, pipe_text(rStep, "Step", ""), o);
        pipe_push_step(
            rReport, rStep,
            {{"NumRounds", static_cast<double>(r.mRounds.size())},
             {"BestRound", static_cast<double>(r.mBestRound)},
             {"TargetMet", r.mTargetMet ? 1.0 : 0.0},
             {"ShareWithin", r.mRounds[static_cast<std::size_t>(r.mBestRound)].mShareWithin}});
        return std::move(r.mSupport.mMesh);
    }
    if (op == "OffsetSurface" || op == "Thicken" || op == "Hollow") {
        const char* amount = op == "OffsetSurface" ? "Distance"
                             : op == "Thicken"     ? "Thickness"
                                                   : "Wall";
        if (!pipe_find(rStep, amount))
            throw std::invalid_argument(pipe_err(rStep, std::string("needs ") + amount));
        const double value = pipe_number(rStep, amount, 0.0);
        const int smooth = static_cast<int>(pipe_number(rStep, "SmoothIterations", 0.0));
        OffsetSurfaceResult r;
        if (op == "OffsetSurface") {
            r = offset_surface(mesh, {value, smooth});
        } else if (op == "Thicken") {
            ThickenOptions o;
            o.mThickness = value;
            o.mSide = thicken_side_from_name(pipe_text(rStep, "Side", "inward"));
            o.mSmoothIterations = smooth;
            r = thicken(mesh, o);
        } else {
            r = hollow(mesh, value, smooth);
        }
        for (const std::string& w : r.mWarnings)
            rReport.mWarnings.push_back(w);
        pipe_push_step(rReport, rStep,
                       {{"MaxMove", r.mMaxMove},
                        {"NumFolded", static_cast<double>(r.mNumFolded)},
                        {"NumRimQuads", static_cast<double>(r.mNumRimQuads)}});
        return std::move(r.mMesh);
    }
    if (op == "Measure") {
        std::string spec = pipe_text(rStep, "Spec", "");
        const std::size_t first = spec.find_first_not_of(" \t\r\n");
        if (first == std::string::npos)
            throw std::invalid_argument("meshio++: pipeline: Measure needs a Spec");
        // Inline JSON starts with an opening brace (0x7B); anything else is a path.
        if (spec[first] != 0x7B) {
            auto in = detail::make_classic_ifstream(spec);
            if (!in)
                throw std::invalid_argument("meshio++: pipeline: Measure: cannot open '" + spec +
                                            "'");
            spec.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
        }
        MeasureResult mr = measure(mesh, spec);
        for (const std::string& w : mr.mWarnings)
            rReport.mWarnings.push_back("measure: " + w);
        if (pipe_flag(rStep, "Require", false) && mr.mNumFail > 0)
            throw std::runtime_error(
                "meshio++: pipeline: Measure failed: " + std::to_string(mr.mNumFail) +
                " dimension(s) or tolerance(s) outside their limits");
        pipe_push_step(rReport, rStep,
                       {{"NumElements", static_cast<double>(mr.mElements.size())},
                        {"NumDimensions", static_cast<double>(mr.mDimensions.size())},
                        {"NumTolerances", static_cast<double>(mr.mTolerances.size())},
                        {"NumFail", static_cast<double>(mr.mNumFail)}});
        return std::move(mr.mMesh);
    }
    if (op == "AlignDatums") {
        AlignDatumsResult ar =
            align_datums(mesh, pipe_text(rStep, "Primary", ""), pipe_text(rStep, "Secondary", ""),
                         pipe_text(rStep, "Origin", ""));
        pipe_push_step(rReport, rStep, {});
        return std::move(ar.mMesh);
    }
    if (op == "Silhouette") {
        SilhouetteOptions opts;
        if (pipe_find(rStep, "Normal"))
            pipe_vec3(rStep, "Normal", opts.mNormal.data());
        opts.mClearance = pipe_number(rStep, "Clearance", 0.0);
        opts.mRoundAngleDeg = pipe_number(rStep, "RoundAngle", 180.0);
        const double segs = pipe_number(rStep, "ArcSegments", 64.0);
        opts.mArcSegments = static_cast<std::int64_t>(segs);
        if (static_cast<double>(opts.mArcSegments) != segs)
            throw std::invalid_argument(pipe_err(rStep, "ArcSegments must be an integer"));
        opts.mExtrude = pipe_flag(rStep, "Extrude", false);
        opts.mRegion = pipe_text(rStep, "Region", "");
        opts.mMergeTolerance = pipe_number(rStep, "MergeTolerance", 1e-9);
        SilhouetteResult sr = silhouette(mesh, opts);
        for (const std::string& w : sr.mWarnings)
            rReport.mWarnings.push_back("silhouette: " + w);
        pipe_push_step(rReport, rStep,
                       {{"NumLoops", static_cast<double>(sr.mNumLoops)},
                        {"NumHoles", static_cast<double>(sr.mNumHoles)},
                        {"Area", sr.mArea},
                        {"Perimeter", sr.mPerimeter}});
        return std::move(sr.mMesh);
    }
    if (op == "FitCurves") {
        FitCurvesOptions opts;
        opts.mTolerance = pipe_number(rStep, "Tolerance", 0.0);
        opts.mSnapAngleDeg = pipe_number(rStep, "SnapAngle", 0.0);
        if (pipe_find(rStep, "Normal"))
            pipe_vec3(rStep, "Normal", opts.mNormal.data());
        const double pts = pipe_number(rStep, "MinArcPoints", 4.0);
        opts.mMinArcPoints = static_cast<std::int64_t>(pts);
        if (static_cast<double>(opts.mMinArcPoints) != pts)
            throw std::invalid_argument(pipe_err(rStep, "MinArcPoints must be an integer"));
        opts.mMinArcSweepDeg = pipe_number(rStep, "MinArcSweep", 5.0);
        FitCurvesResult fr = fit_curves(mesh, opts);
        for (const std::string& w : fr.mWarnings)
            rReport.mWarnings.push_back("fit_curves: " + w);
        pipe_push_step(rReport, rStep,
                       {{"NumLines", static_cast<double>(fr.mNumLines)},
                        {"NumArcs", static_cast<double>(fr.mNumArcs)},
                        {"NumCircles", static_cast<double>(fr.mNumCircles)},
                        {"MaxResidual", fr.mMaxResidual}});
        return std::move(fr.mMesh);
    }
    if (op == "Sections") {
        SectionsOptions opts;
        if (pipe_find(rStep, "Direction"))
            pipe_vec3(rStep, "Direction", opts.mDirection.data());
        opts.mOffsets = pipe_dvec(rStep, "Offsets");
        if (opts.mOffsets.empty())
            throw std::invalid_argument(pipe_err(rStep, "needs Offsets, the planes' distances"));
        opts.mMinLength = pipe_number(rStep, "MinLength", 0.0);
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        Mesh out = sections(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"SectionCells", static_cast<double>(pipe_total_cells(out))}});
        if (pipe_total_cells(out) == 0)
            rReport.mWarnings.push_back("the sections are empty; no plane meets the surface");
        return out;
    }
    if (op == "Gradient") {
        // A pure data step: geometry is untouched, so the pipeline carries the
        // mesh straight through with one new array attached.
        GradientOptions opts;
        opts.mArrayName = pipe_text(rStep, "Array", "");
        opts.mOperator = gradient_operator_from_name(pipe_text(rStep, "Operator", ""));
        opts.mMethod = gradient_method_from_name(pipe_text(rStep, "Method", ""));
        opts.mLocation = data_location_from_name(pipe_text(rStep, "Location", "cell"));
        opts.mOutputName = pipe_text(rStep, "Output", "");
        const int gcomp = static_cast<int>(pipe_number(rStep, "Component", -1.0));
        if (gcomp >= 0)
            opts.mComponent = gcomp;
        opts.mOverwrite = true;
        GradientResult gr = gradient(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumSkipped", static_cast<double>(gr.mNumSkipped)},
                        {"NumFallback", static_cast<double>(gr.mNumFallback)}});
        if (gr.mNumSkipped > 0)
            rReport.mWarnings.push_back("gradient: " + std::to_string(gr.mNumSkipped) +
                                        " cell(s) could not be differentiated and are NaN");
        return std::move(gr.mMesh);
    }
    if (op == "Hessian") {
        // A pure data step: geometry is untouched, so the pipeline carries the
        // mesh straight through with one new (n,9) array attached.
        HessianOptions opts;
        opts.mArrayName = pipe_text(rStep, "Array", "");
        opts.mMethod = gradient_method_from_name(pipe_text(rStep, "Method", ""));
        opts.mLocation = data_location_from_name(pipe_text(rStep, "Location", "cell"));
        opts.mOutputName = pipe_text(rStep, "Output", "");
        opts.mOverwrite = true;
        HessianResult hr = hessian(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumSkipped", static_cast<double>(hr.mNumSkipped)},
                        {"NumFallback", static_cast<double>(hr.mNumFallback)}});
        if (hr.mNumSkipped > 0)
            rReport.mWarnings.push_back("hessian: " + std::to_string(hr.mNumSkipped) +
                                        " cell(s) could not be evaluated and are NaN");
        return std::move(hr.mMesh);
    }
    if (op == "Curvature") {
        // A pure data step: geometry is untouched, so the pipeline carries the
        // mesh straight through with the curvature arrays attached.
        CurvatureOptions opts;
        opts.mMean = pipe_flag(rStep, "Mean", true);
        opts.mGaussian = pipe_flag(rStep, "Gaussian", true);
        opts.mDualArea =
            curvature_dual_area_from_name(pipe_text(rStep, "DualArea", "mixed-voronoi"));
        opts.mIncludeBoundary = pipe_flag(rStep, "IncludeBoundary", false);
        opts.mRecordArea = pipe_flag(rStep, "RecordArea", false);
        opts.mRecordPrincipal = pipe_flag(rStep, "RecordPrincipal", false);
        opts.mRegion = pipe_text(rStep, "Region", "");
        CurvatureResult cr = compute_curvature(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumBoundary", static_cast<double>(cr.mNumBoundary)},
                        {"NumIsolated", static_cast<double>(cr.mNumIsolated)},
                        {"NumDegenerate", static_cast<double>(cr.mNumDegenerate)},
                        {"TotalAngleDefect", cr.mTotalAngleDefect}});
        // H's sign comes from the surface's own winding, so a mesh whose facets
        // disagree about which side is out yields sign-flipped patches with no
        // error raised. Say so rather than letting it pass silently.
        if (cr.mQuality.mInconsistentPairs > 0)
            rReport.mWarnings.push_back(
                "curvature: " + std::to_string(cr.mQuality.mInconsistentPairs) +
                " edge pair(s) wind the same way, so the sign of 'curvature:mean' is not "
                "trustworthy");
        return std::move(cr.mMesh);
    }
    if (op == "FeatureEdges") {
        FeatureEdgeOptions opts;
        opts.mFeatureAngleDeg = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mFeature = pipe_flag(rStep, "Feature", true);
        opts.mBoundary = pipe_flag(rStep, "Boundary", true);
        opts.mNonManifold = pipe_flag(rStep, "NonManifold", true);
        opts.mInconsistent = pipe_flag(rStep, "Inconsistent", true);
        opts.mRegion = pipe_text(rStep, "Region", "");
        FeatureEdgeResult fr = feature_edges(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumFeature", static_cast<double>(fr.mNumFeature)},
                        {"NumBoundary", static_cast<double>(fr.mNumBoundary)},
                        {"NumNonManifold", static_cast<double>(fr.mNumNonManifold)},
                        {"NumInconsistent", static_cast<double>(fr.mNumInconsistent)}});
        return std::move(fr.mMesh);
    }
    if (op == "Segment") {
        // A data step: the cells are labelled and grouped, never moved.
        SegmentOptions opts;
        opts.mFeatureAngleDeg = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mNormalToleranceDeg = pipe_number(rStep, "NormalTolerance", 0.0);
        opts.mCurvatureTolerance = pipe_number(rStep, "CurvatureTolerance", 0.0);
        opts.mMinPatchCells = static_cast<std::int64_t>(pipe_number(rStep, "MinPatchCells", 1.0));
        opts.mRegion = pipe_text(rStep, "Region", "");
        opts.mPrefix = pipe_text(rStep, "Prefix", "patch");
        const std::string method = pipe_text(rStep, "Method", "angle");
        if (method == "primitive")
            opts.mMethod = SegmentMethod::Primitive;
        else if (method != "angle")
            throw std::invalid_argument(pipe_err(rStep, "'Method' must be 'angle' or 'primitive'"));
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-3);
        SegmentResult sr = segment(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumPatches", static_cast<double>(sr.mNumPatches)},
                        {"NumMerged", static_cast<double>(sr.mNumMerged)},
                        {"NumFeatureEdges", static_cast<double>(sr.mNumFeatureEdges)},
                        {"NumBoundaryEdges", static_cast<double>(sr.mNumBoundaryEdges)}});
        return std::move(sr.mMesh);
    }
    if (op == "Select") {
        // A data step: one named region is written, nothing moves.
        SelectOptions opts;
        opts.mName = pipe_text(rStep, "Name", "");
        opts.mKind = region_kind_from_name(pipe_text(rStep, "Kind", "cell"));
        opts.mTag = static_cast<std::int64_t>(pipe_number(rStep, "Tag", -1.0));
        opts.mMode = select_mode_from_name(pipe_text(rStep, "Mode", "all"));
        opts.mBoundaryOnly = pipe_flag(rStep, "BoundaryOnly", true);
        if (pipe_find(rStep, "Bbox") != nullptr) {
            const std::vector<double> b = pipe_dvec(rStep, "Bbox");
            if (b.size() != 6)
                throw std::invalid_argument(
                    pipe_err(rStep, "'Bbox' must be [xmin, ymin, zmin, xmax, ymax, zmax]"));
            opts.mBox = true;
            opts.mBoxLo = {b[0], b[1], b[2]};
            opts.mBoxHi = {b[3], b[4], b[5]};
        }
        if (pipe_find(rStep, "Point") != nullptr || pipe_find(rStep, "Normal") != nullptr) {
            opts.mPlane = true;
            pipe_vec3(rStep, "Point", opts.mPlanePoint.data());
            pipe_vec3(rStep, "Normal", opts.mPlaneNormal.data());
        }
        if (pipe_find(rStep, "Center") != nullptr || pipe_find(rStep, "Radius") != nullptr) {
            opts.mSphere = true;
            pipe_vec3(rStep, "Center", opts.mSphereCenter.data());
            opts.mSphereRadius = pipe_number(rStep, "Radius", 0.0);
        }
        if (pipe_find(rStep, "Where") != nullptr) {
            opts.mWhereArray = pipe_text(rStep, "Where", "");
            opts.mWhereOp = refine_compare_from_name(pipe_text(rStep, "Compare", "<"));
            opts.mWhereValue = pipe_number(rStep, "Value", 0.0);
        }
        if (pipe_find(rStep, "Quality") != nullptr) {
            opts.mQualityMetric = pipe_text(rStep, "Quality", "");
            opts.mQualityOp = refine_compare_from_name(pipe_text(rStep, "QualityCompare", "<"));
            opts.mQualityValue = pipe_number(rStep, "QualityValue", 0.0);
        }
        opts.mComponent = static_cast<std::int64_t>(pipe_number(rStep, "Component", -1.0));
        if (pipe_find(rStep, "Seed") != nullptr) {
            opts.mSeed = true;
            pipe_vec3(rStep, "Seed", opts.mSeedPoint.data());
        }
        opts.mFeatureAngleDeg = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mNormalToleranceDeg = pipe_number(rStep, "NormalTolerance", 0.0);
        SelectResult sr = select_region(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumCandidates", static_cast<double>(sr.mNumCandidates)},
                        {"NumSelected", static_cast<double>(sr.mNumSelected)},
                        {"NumGrown", static_cast<double>(sr.mNumGrown)},
                        {"NumComponents", static_cast<double>(sr.mNumComponents)}});
        return std::move(sr.mMesh);
    }
    if (op == "FitPrimitives") {
        FitPrimitivesOptions opts;
        opts.mPatchData = pipe_text(rStep, "PatchData", "segment:patch");
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-3);
        opts.mRelative = pipe_flag(rStep, "Relative", true);
        opts.mMinInlierFraction = pipe_number(rStep, "MinInlierFraction", 0.9);
        opts.mMaxIterations = static_cast<std::int64_t>(pipe_number(rStep, "MaxIterations", 50.0));
        if (!pipe_svec(rStep, "Types").empty())
            opts.mTypes = pipe_fit_types(rStep);
        opts.mRegion = pipe_text(rStep, "Region", "");
        const std::vector<double> seeds = pipe_dvec(rStep, "Seeds");
        if (seeds.size() % 3 != 0)
            throw std::invalid_argument(
                "meshio++: pipeline: FitPrimitives: Seeds holds x, y, z triples");
        for (std::size_t k = 0; k + 2 < seeds.size(); k += 3)
            opts.mSeeds.push_back({seeds[k], seeds[k + 1], seeds[k + 2]});
        opts.mFeatureAngleDeg = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mRimAngleDeg = pipe_number(rStep, "RimAngle", 15.0);
        opts.mOutputRegion = pipe_text(rStep, "OutputRegion", "fit:feature");
        {
            const std::string u = pipe_text(rStep, "UsedPoints", "auto");
            opts.mUsedPoints = u == "all"      ? FitUsedPoints::All
                               : u == "3sigma" ? FitUsedPoints::Sigma3
                               : u == "2sigma" ? FitUsedPoints::Sigma2
                               : u == "1sigma" ? FitUsedPoints::Sigma1
                                               : FitUsedPoints::Auto;
            if (u != "auto" && opts.mUsedPoints == FitUsedPoints::Auto)
                throw std::invalid_argument(
                    "meshio++: pipeline: FitPrimitives: UsedPoints must be auto, all, 3sigma, "
                    "2sigma or 1sigma");
        }
        opts.mCriterion = fit_criterion_from_name(pipe_text(rStep, "Criterion", "least_squares"));
        FitPrimitivesResult fr = fit_primitives(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumPatches", static_cast<double>(fr.mNumPatches)},
                        {"NumPlane", static_cast<double>(fr.mNumPlane)},
                        {"NumSphere", static_cast<double>(fr.mNumSphere)},
                        {"NumCylinder", static_cast<double>(fr.mNumCylinder)},
                        {"NumCone", static_cast<double>(fr.mNumCone)},
                        {"NumTorus", static_cast<double>(fr.mNumTorus)},
                        {"NumUnfitted", static_cast<double>(fr.mNumUnfitted)},
                        {"NumFeatureCells", static_cast<double>(fr.mNumFeatureCells)}});
        return std::move(fr.mMesh);
    }
    if (op == "FitCad") {
        // The fitted skin becomes a CAD solid, written to `Path` when given; the
        // mesh continues as the solid re-meshed.
        FitCadOptions opts;
        opts.mTolerance = pipe_number(rStep, "Tolerance", 0.0);
        opts.mExactEdges = pipe_flag(rStep, "ExactEdges", true);
        opts.mMeshDeflection = pipe_number(rStep, "MeshDeflection", 0.0);
        opts.mMaxDemotionRounds =
            static_cast<std::int64_t>(pipe_number(rStep, "MaxDemotionRounds", 8.0));
        if (pipe_find(rStep, "Types"))
            opts.mTypes = pipe_fit_types(rStep);
        opts.mFreeform = pipe_flag(rStep, "Freeform", true);
        opts.mFreeformDegree = static_cast<std::int32_t>(pipe_number(rStep, "FreeformDegree", 3.0));
        opts.mFreeformMaxControl =
            static_cast<std::int64_t>(pipe_number(rStep, "FreeformMaxControl", 64.0));
        opts.mFreeformSplit = pipe_flag(rStep, "FreeformSplit", true);
        opts.mFillets = pipe_flag(rStep, "Fillets", true);
        opts.mThreads = pipe_flag(rStep, "Threads", true);
        opts.mMergeFaces = pipe_flag(rStep, "MergeFaces", true);
        const std::string backend = pipe_text(rStep, "Backend", "auto");
        if (backend == "occt")
            opts.mBackend = FitCadBackend::Occt;
        else if (backend == "native")
            opts.mBackend = FitCadBackend::Native;
        else if (backend != "auto")
            throw std::invalid_argument(
                pipe_err(rStep, "'Backend' must be 'auto', 'occt' or 'native'"));
        opts.mRefineSegmentation = pipe_flag(rStep, "RefineSegmentation", false);
        opts.mRefine.mMaxIterations =
            static_cast<std::int64_t>(pipe_number(rStep, "MaxRefineIterations", 10.0));
        opts.mRefine.mEpsilon = pipe_number(rStep, "RefineEpsilon", 1e-3);
        opts.mRefine.mNormalWeight = pipe_number(rStep, "NormalWeight", 1.0);
        opts.mRefine.mAllowMerge = pipe_flag(rStep, "AllowMerge", true);
        opts.mRefine.mAllowSplit = pipe_flag(rStep, "AllowSplit", true);
        opts.mRefine.mRansacSeed = pipe_seed(rStep, "RansacSeed", kRefineDefaultSeed);
        opts.mRefine.mTolerance = pipe_number(rStep, "RefineTolerance", 1e-3);
        opts.mRefine.mRelative = pipe_flag(rStep, "RelativeTolerance", true);
        opts.mFreeformGeneral = pipe_flag(rStep, "FreeformGeneral", false);
        opts.mFreeformTolerance = pipe_number(rStep, "FreeformTolerance", 0.0);
        opts.mFreeformSmoothing = pipe_number(rStep, "FreeformSmoothing", 1e-12);
        opts.mMaxFreeformPoles =
            static_cast<std::int64_t>(pipe_number(rStep, "MaxFreeformPoles", 40.0));
        opts.mMaxFreeformIterations =
            static_cast<std::int64_t>(pipe_number(rStep, "MaxFreeformIterations", 30.0));
        opts.mMaxFreeformSplits =
            static_cast<std::int64_t>(pipe_number(rStep, "MaxFreeformSplits", 2.0));
        opts.mSewTolerance = pipe_number(rStep, "SewTolerance", 0.0);
        opts.mExtendSurfaces = pipe_flag(rStep, "ExtendSurfaces", false);
        opts.mSnapJunctions = pipe_flag(rStep, "SnapJunctions", false);
        opts.mFaceDeviation = pipe_flag(rStep, "FaceDeviation", false);
        // The freeform modes (v17.12.0): a keyword's position in its list.
        const auto keyword = [&](const char* pKey, const char* pDefault,
                                 std::initializer_list<const char*> Words) {
            const std::string v = pipe_text(rStep, pKey, pDefault);
            std::int32_t i = 0;
            for (const char* w : Words) {
                if (v == w)
                    return i;
                ++i;
            }
            throw std::invalid_argument(
                pipe_err(rStep, std::string("unknown '") + pKey + "' '" + v + "'"));
        };
        opts.mFreeformMode = static_cast<FitCadFreeformMode>(
            keyword("FreeformMode", "legacy", {"legacy", "adaptive", "network", "auto"}));
        opts.mFreeformParameterization = static_cast<FitCadParameterization>(keyword(
            "FreeformParameterization", "auto", {"auto", "projection", "lscm", "harmonic"}));
        opts.mExtraordinaryVertex = static_cast<FitCadExtraordinaryVertex>(
            keyword("ExtraordinaryVertex", "g1x", {"g0", "g1", "g1x", "g1xx"}));
        opts.mLocalRefine =
            static_cast<FitCadLocalRefine>(keyword("LocalRefine", "knots", {"knots", "thb"}));
        opts.mFreeformFitSchedule = static_cast<FitCadFreeformFitSchedule>(
            keyword("FreeformFitSchedule", "legacy", {"legacy", "continuation"}));
        opts.mFreeformObjective = static_cast<FitCadFreeformObjective>(
            keyword("FreeformObjective", "default", {"default", "pdm", "tdm", "sdm"}));
        opts.mFreeformG1ToleranceDeg = pipe_number(rStep, "FreeformG1ToleranceDeg", 1.0);
        opts.mFreeformMaxControlPoints =
            static_cast<std::int64_t>(pipe_number(rStep, "FreeformMaxControlPoints", 400.0));
        opts.mLayoutTargetPatchSize = pipe_number(rStep, "LayoutTargetPatchSize", 0.1);
        opts.mLayoutMaxValenceDeviation =
            static_cast<std::int64_t>(pipe_number(rStep, "LayoutMaxValenceDeviation", 2.0));
        opts.mResegmentRounds =
            static_cast<std::int64_t>(pipe_number(rStep, "ResegmentRounds", 2.0));
        opts.mLayoutSnapToFeatures = pipe_flag(rStep, "LayoutSnapToFeatures", true);
        opts.mValidateBySurfaceSampling = pipe_flag(rStep, "ValidateBySurfaceSampling", true);
        opts.mConstrainPrimitives = pipe_flag(rStep, "ConstrainPrimitives", false);
        opts.mValidationReport = pipe_flag(rStep, "ValidationReport", false);
        opts.mValidationAcceptance = pipe_flag(rStep, "ValidationAcceptance", false);
        opts.mKinematicSurfaces = pipe_flag(rStep, "KinematicSurfaces", false);
        opts.mFreeformG1Solve = static_cast<FitCadNetworkG1Solve>(
            keyword("FreeformG1Solve", "sweeps", {"sweeps", "coupled"}));
        FitCadResult cr = fit_cad(mesh, pipe_text(rStep, "Path", ""), opts);
        std::vector<std::pair<std::string, double>> counters = {
            {"Valid", cr.mValid ? 1.0 : 0.0},
            {"Native", cr.mBackend == FitCadBackend::Native ? 1.0 : 0.0},
            {"VolumeRatio", cr.mVolumeRatio},
            {"MaxDeviation", cr.mMaxDeviation},
            {"NumFaces", static_cast<double>(cr.mCounts.mNumFaces)},
            {"NumFacetedFaces", static_cast<double>(cr.mCounts.mNumFacetedFaces)},
            {"NumBspline", static_cast<double>(cr.mNumBspline)},
            {"NumSplitPatches", static_cast<double>(cr.mNumSplitPatches)},
            {"NumFillet", static_cast<double>(cr.mNumFillet)},
            {"NumHelical", static_cast<double>(cr.mNumHelical)},
            {"NumVariableFillet", static_cast<double>(cr.mNumVariableFillet)},
            {"NumBlend", static_cast<double>(cr.mNumBlend)},
            {"NumRoundedThread", static_cast<double>(cr.mNumRoundedThread)},
            {"NumVertexBlend", static_cast<double>(cr.mNumVertexBlend)},
            {"NumChamfer", static_cast<double>(cr.mNumChamfer)},
            {"NumConicBlend", static_cast<double>(cr.mNumConicBlend)},
            {"NumTaperedThread", static_cast<double>(cr.mNumTaperedThread)},
            {"NumVariablePitchThread", static_cast<double>(cr.mNumVariablePitchThread)},
            {"NumDemoted", static_cast<double>(cr.mCounts.mNumDemoted)},
            {"Closed", cr.mClosed ? 1.0 : 0.0}};
        // Only a run that refined reports the refinement, so a report without
        // `RefineSegmentation` stays what it was before the option existed.
        if (cr.mRefined) {
            counters.emplace_back("Refined", 1.0);
            counters.emplace_back("NumRefineSplits", static_cast<double>(cr.mNumRefineSplits));
            counters.emplace_back("NumRefineMerges", static_cast<double>(cr.mNumRefineMerges));
            counters.emplace_back("ExplainedAreaFraction", cr.mExplainedAreaFraction);
            counters.emplace_back("RefinementKept", cr.mRefinementKept ? 1.0 : 0.0);
        }
        // Likewise each Phase 3 option reports only when it is set.
        if (opts.mFreeformGeneral) {
            counters.emplace_back("NumFreeformGeneral",
                                  static_cast<double>(cr.mNumFreeformGeneral));
            counters.emplace_back("NumFreeformRefinements",
                                  static_cast<double>(cr.mNumFreeformRefinements));
            counters.emplace_back("AvgFreeformPoles", cr.mAvgFreeformPoles);
        }
        if (opts.mExtendSurfaces)
            counters.emplace_back("NumExtendedEdges", static_cast<double>(cr.mNumExtendedEdges));
        if (opts.mSnapJunctions)
            counters.emplace_back("NumSnappedJunctions",
                                  static_cast<double>(cr.mNumSnappedJunctions));
        if (opts.mFaceDeviation) {
            counters.emplace_back("HausdorffMax", cr.mHausdorffMax);
            counters.emplace_back("HausdorffRms", cr.mHausdorffRms);
        }
        if (opts.mConstrainPrimitives) {
            counters.emplace_back("NumConstrainedPrimitives",
                                  static_cast<double>(cr.mNumConstrainedPrimitives));
            counters.emplace_back("NumConstraintGroups",
                                  static_cast<double>(cr.mNumConstraintGroups));
        }
        if (opts.mValidationReport) {
            counters.emplace_back("CadToMeshMax", cr.mCadToMeshMax);
            counters.emplace_back("CadToMeshP95", cr.mCadToMeshP95);
            counters.emplace_back("MeshToCadMax", cr.mMeshToCadMax);
            counters.emplace_back("MeshToCadP95", cr.mMeshToCadP95);
            counters.emplace_back("NormalDeviationMaxDeg", cr.mNormalDeviationMaxDeg);
            counters.emplace_back("StepRoundTripChecked", cr.mStepRoundTripChecked ? 1.0 : 0.0);
            counters.emplace_back("StepRoundTripValid", cr.mStepRoundTripValid ? 1.0 : 0.0);
        }
        if (opts.mKinematicSurfaces) {
            counters.emplace_back("NumExtrusion", static_cast<double>(cr.mNumExtrusion));
            counters.emplace_back("NumRevolution", static_cast<double>(cr.mNumRevolution));
            counters.emplace_back("NumKinematicHelical",
                                  static_cast<double>(cr.mNumKinematicHelical));
        }
        // The freeform modes (v17.12.0) report only outside the legacy mode.
        if (opts.mFreeformMode != FitCadFreeformMode::Legacy) {
            counters.emplace_back("BrepChecked", cr.mBrepChecked ? 1.0 : 0.0);
            counters.emplace_back("FacetAreaFraction", cr.mFacetAreaFraction);
            counters.emplace_back("NumFreeformAdaptive",
                                  static_cast<double>(cr.mNumFreeformAdaptive));
            counters.emplace_back("NumNetworkPatches", static_cast<double>(cr.mNumNetworkPatches));
            counters.emplace_back("NumNetworkEdges", static_cast<double>(cr.mNumNetworkEdges));
            counters.emplace_back("NumExtraordinaryVertices",
                                  static_cast<double>(cr.mNumExtraordinaryVertices));
            counters.emplace_back("NumResegmented", static_cast<double>(cr.mNumResegmented));
            counters.emplace_back("NumEscalations", static_cast<double>(cr.mNumEscalations));
            counters.emplace_back("MaxG1AngleDeg", cr.mMaxG1AngleDeg);
            counters.emplace_back("MaxG1AngleAwayDeg", cr.mMaxG1AngleAwayDeg);
            counters.emplace_back("MaxG1AngleAtEvDeg", cr.mMaxG1AngleAtEvDeg);
            counters.emplace_back("NumCoupledRegions", static_cast<double>(cr.mNumCoupledRegions));
        }
        pipe_push_step(rReport, rStep, std::move(counters));
        // The fitted solid is the model the rest of the run carries, when the
        // backend gave one (the native legacy mode gives none).
        if (pModel) {
            if (!cr.mBrep.mFaces.empty()) {
                pModel->mNurbs.reset();
                pModel->mBrep = std::move(cr.mBrep);
            } else {
                pModel->Drop("'FitCad' gave no B-rep (its native legacy freeform mode fits none)");
            }
        }
        return std::move(cr.mMesh);
    }
    if (op == "RefinePatches") {
        // A data step: the `segment:patch` labels are refined, the cells never move.
        RefinePatchesOptions opts;
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-3);
        opts.mRelative = pipe_flag(rStep, "Relative", true);
        opts.mNormalWeight = pipe_number(rStep, "NormalWeight", 1.0);
        opts.mEpsilon = pipe_number(rStep, "Epsilon", 1e-3);
        opts.mFeatureAngleDeg = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mMaxIterations = static_cast<std::int64_t>(pipe_number(rStep, "MaxIterations", 10.0));
        opts.mMinPatchCells = static_cast<std::int64_t>(pipe_number(rStep, "MinPatchCells", 3.0));
        opts.mRansacSeed = pipe_seed(rStep, "RansacSeed", kRefineDefaultSeed);
        if (pipe_find(rStep, "Types"))
            opts.mTypes = pipe_fit_types(rStep);
        opts.mAllowSplit = pipe_flag(rStep, "AllowSplit", true);
        opts.mAllowMerge = pipe_flag(rStep, "AllowMerge", true);
        opts.mPrefix = pipe_text(rStep, "Prefix", "patch");
        RefinePatchesResult rr = refine_patches(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumPatches", static_cast<double>(rr.mNumPatches)},
                        {"NumIterations", static_cast<double>(rr.mNumIterations)},
                        {"NumSplits", static_cast<double>(rr.mNumSplits)},
                        {"NumMerges", static_cast<double>(rr.mNumMerges)},
                        {"NumPrimitive", static_cast<double>(rr.mNumPrimitive)},
                        {"NumFreeform", static_cast<double>(rr.mNumFreeform)},
                        {"ExplainedAreaFraction", rr.mExplainedAreaFraction},
                        {"HausdorffMax", rr.mHausdorffMax},
                        {"Stop", pipe_refine_stop(rr.mStop)}});
        return std::move(rr.mMesh);
    }
    if (op == "Snapshot") {
        // A side output, not a transform: the mesh passes through untouched and
        // the frame is written to `Path` (.png, .txt, .ansi, .html or .cast).
        const std::string path = pipe_text(rStep, "Path", "");
        if (path.empty())
            throw std::invalid_argument(pipe_err(rStep, "'Path' is required"));
        const RenderOptions render_options = pipe_snap_render_options(rStep);
        SnapshotOptions snapshot_options;
        snapshot_options.mPngCompress = static_cast<int>(pipe_number(rStep, "PngCompress", 0.0));
        write_snapshot(path, mesh, render_options, pipe_snap_text_options(rStep), snapshot_options);
        pipe_push_step(rReport, rStep,
                       {{"Width", static_cast<double>(render_options.mWidth)},
                        {"Height", static_cast<double>(render_options.mHeight)}});
        return mesh;
    }
    if (op == "QualityGate") {
        // A gate, not a transform: the mesh passes through untouched, and a
        // failed check stops the pipeline with the summary as the error.
        QualityGateOptions opts;
        for (const std::string& spec : pipe_svec(rStep, "Require")) {
            std::vector<QualityThreshold> t = parse_quality_thresholds(spec);
            opts.mThresholds.insert(opts.mThresholds.end(), t.begin(), t.end());
        }
        opts.mMaxInverted = static_cast<std::int64_t>(pipe_number(rStep, "MaxInverted", 0.0));
        opts.mMaxDegenerate = static_cast<std::int64_t>(pipe_number(rStep, "MaxDegenerate", 0.0));
        const QualityGateResult qr = check_quality(mesh, opts);
        std::int64_t failed = 0;
        for (const QualityCheck& c : qr.mChecks)
            failed += c.mPassed ? 0 : 1;
        if (!qr.mPassed)
            throw std::runtime_error("meshio++: pipeline: QualityGate failed\n" +
                                     quality_gate_summary(qr));
        pipe_push_step(rReport, rStep,
                       {{"NumChecks", static_cast<double>(qr.mChecks.size())},
                        {"NumFailed", static_cast<double>(failed)}});
        return mesh;
    }
    if (op == "CheckConformity") {
        // A gate by default: a mesh that is not conforming stops the pipeline;
        // with Require false it only reports. AttachFlags writes
        // conformity:hanging onto the mesh that flows on.
        ConformityOptions opts;
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-9);
        opts.mAttachFlags = pipe_flag(rStep, "AttachFlags", false);
        ConformityResult cr = check_conformity(mesh, opts);
        if (pipe_flag(rStep, "Require", true) && !cr.mConforming)
            throw std::runtime_error(
                "meshio++: pipeline: CheckConformity failed: " +
                std::to_string(cr.mNumHangingNodes) + " hanging node(s), " +
                std::to_string(cr.mNumTJunctions) + " T-junction(s), " +
                std::to_string(cr.mNumPartialOverlaps) + " partial overlap(s), " +
                std::to_string(cr.mNumUnweldedFacets) + " unwelded facet pair(s)");
        pipe_push_step(rReport, rStep,
                       {{"NumHangingNodes", static_cast<double>(cr.mNumHangingNodes)},
                        {"NumTJunctions", static_cast<double>(cr.mNumTJunctions)},
                        {"NumPartialOverlaps", static_cast<double>(cr.mNumPartialOverlaps)},
                        {"NumUnweldedFacets", static_cast<double>(cr.mNumUnweldedFacets)}});
        if (opts.mAttachFlags)
            return std::move(cr.mMesh);
        return mesh;
    }
    if (op == "CheckTetrahedra") {
        // A gate by default: a mesh with an inverted or degenerate tetrahedron or an overlap
        // stops the pipeline; with Require false it only reports. The mesh flows on unchanged.
        TetrahedraCheckOptions opts;
        opts.mZeroVolumeFactor = pipe_number(rStep, "ZeroVolumeFactor", 1e-6);
        const TetrahedraCheckResult tr = check_tetrahedra(mesh, opts);
        if (pipe_flag(rStep, "Require", true) && !tr.mValid)
            throw std::runtime_error(
                "meshio++: pipeline: CheckTetrahedra failed: " + std::to_string(tr.mNumInverted) +
                " inverted, " + std::to_string(tr.mNumDegenerate) + " degenerate and " +
                std::to_string(tr.mNumOverlaps) + " overlapping pair(s)");
        pipe_push_step(rReport, rStep,
                       {{"NumTetrahedra", static_cast<double>(tr.mNumTetrahedra)},
                        {"NumInverted", static_cast<double>(tr.mNumInverted)},
                        {"NumDegenerate", static_cast<double>(tr.mNumDegenerate)},
                        {"NumOverlaps", static_cast<double>(tr.mNumOverlaps)}});
        return mesh;
    }
    if (op == "FindIntersections") {
        // A gate by default, like CheckConformity: a surface that intersects
        // itself (or meets `Other`) stops the pipeline; with Require false it
        // only reports. AttachFlags writes intersections:count onto the mesh.
        FindIntersectionsOptions opts;
        opts.mRegion = pipe_text(rStep, "Region", "");
        opts.mRegionB = pipe_text(rStep, "RegionOther", "");
        opts.mAttachFlags = pipe_flag(rStep, "AttachFlags", false);
        opts.mSegments = false;
        const std::string other_path = pipe_text(rStep, "Other", "");
        FindIntersectionsResult fr =
            other_path.empty() ? find_intersections(mesh, opts)
                               : find_intersections(mesh, pipe_read_extra(other_path), opts);
        if (pipe_flag(rStep, "Require", true) && !fr.mClean)
            throw std::runtime_error("meshio++: pipeline: FindIntersections failed: " +
                                     std::to_string(fr.mNumPairs) + " intersecting cell pair(s)");
        pipe_push_step(rReport, rStep,
                       {{"NumPairs", static_cast<double>(fr.mNumPairs)},
                        {"NumTrianglePairs", static_cast<double>(fr.mNumTrianglePairs)},
                        {"NumCoplanar", static_cast<double>(fr.mNumCoplanar)}});
        if (opts.mAttachFlags)
            return std::move(fr.mMesh);
        return mesh;
    }
    if (op == "Thickness") {
        // thickness:distance and thickness:hit_cell flow on; with Min, a cell
        // below it stops the pipeline unless Require is false.
        ThicknessOptions opts;
        const std::string dir = pipe_text(rStep, "Direction", "auto");
        if (dir == "inward")
            opts.mDirection = ThicknessDirection::Inward;
        else if (dir == "outward")
            opts.mDirection = ThicknessDirection::Outward;
        else if (dir != "auto")
            throw std::invalid_argument(
                "meshio++: pipeline: Thickness: Direction must be auto, inward or outward");
        opts.mMaxDistance = pipe_number(rStep, "MaxDistance", 0.0);
        opts.mThreshold = pipe_number(rStep, "Min", 0.0);
        opts.mRegion = pipe_text(rStep, "Region", "");
        opts.mRegionTarget = pipe_text(rStep, "RegionOther", "");
        opts.mMethod = thickness_method_from_name(pipe_text(rStep, "Method", "ray"));
        opts.mConeAngleDeg = pipe_number(rStep, "ConeAngle", 15.0);
        const double rays = pipe_number(rStep, "ConeRays", 16.0);
        opts.mConeRays = static_cast<std::int64_t>(rays);
        if (static_cast<double>(opts.mConeRays) != rays)
            throw std::invalid_argument(pipe_err(rStep, "ConeRays must be an integer"));
        opts.mTwoSided = pipe_flag(rStep, "TwoSided", false);
        opts.mMaxNormalDeviationDeg = pipe_number(rStep, "MaxNormalDeviation", 90.0);
        const std::string other_path = pipe_text(rStep, "Other", "");
        ThicknessResult tr = other_path.empty()
                                 ? thickness(mesh, opts)
                                 : thickness(mesh, pipe_read_extra(other_path), opts);
        if (opts.mThreshold > 0.0 && pipe_flag(rStep, "Require", true) && tr.mNumBelow > 0)
            throw std::runtime_error("meshio++: pipeline: Thickness failed: " +
                                     std::to_string(tr.mNumBelow) + " cell(s) below Min");
        pipe_push_step(rReport, rStep,
                       {{"NumHit", static_cast<double>(tr.mNumHit)},
                        {"NumMissed", static_cast<double>(tr.mNumMissed)},
                        {"NumBelow", static_cast<double>(tr.mNumBelow)},
                        {"Min", tr.mMin},
                        {"Max", tr.mMax},
                        {"Mean", tr.mMean},
                        {"P2", tr.mP2},
                        {"P95", tr.mP95}});
        return std::move(tr.mMesh);
    }
    if (op == "Deviation") {
        // deviation:distance flows on; with Tolerance and MinShare, a share
        // within tolerance below MinShare stops the pipeline unless Require
        // is false.
        DeviationOptions opts;
        opts.mTolerance = pipe_number(rStep, "Tolerance", 0.0);
        opts.mBins = static_cast<std::int64_t>(pipe_number(rStep, "Bins", 20.0));
        opts.mMaxNormalAngleDeg = pipe_number(rStep, "MaxNormalAngle", 90.0);
        opts.mReferenceRegion = pipe_text(rStep, "ReferenceRegion", "");
        opts.mRegister = pipe_flag(rStep, "Register", false);
        const std::string ref_path = pipe_text(rStep, "Reference", "");
        const std::string element = pipe_text(rStep, "Element", "");
        if (ref_path.empty() && element.empty())
            throw std::invalid_argument("meshio++: pipeline: Deviation needs a Reference");
        // An element of the Reference's table, or of the mesh's own (roadmap 7.4.2).
        const Mesh ref = ref_path.empty() ? Mesh() : pipe_read_extra(ref_path);
        const double patch = pipe_number(rStep, "Patch", -1.0);
        DeviationResult dr;
        if (!element.empty()) {
            const auto [type, params] =
                measure_element_primitive(measure_element(ref_path.empty() ? mesh : ref, element));
            dr = deviation_to_primitive(mesh, type, params, opts);
        } else if (patch >= 0.0) {
            if (!ref.HasFieldData("fit:patch_params") || !ref.HasFieldData("fit:patch_id"))
                throw std::invalid_argument(
                    "meshio++: pipeline: Deviation: the Reference carries no fit:patch_params");
            const NDArray& ids = ref.FieldData("fit:patch_id");
            std::size_t row = ids.Size();
            for (std::size_t r = 0; r < ids.Size(); ++r)
                if (detail::read_int(ids, r) == static_cast<std::int64_t>(patch))
                    row = r;
            if (row == ids.Size())
                throw std::invalid_argument("meshio++: pipeline: Deviation: no fitted patch " +
                                            std::to_string(static_cast<std::int64_t>(patch)));
            std::array<double, 10> params{};
            for (std::size_t k = 0; k < 10; ++k)
                params[k] = detail::read_double(ref.FieldData("fit:patch_params"), row * 10 + k);
            dr = deviation_to_primitive(
                mesh, detail::read_int(ref.FieldData("fit:patch_type"), row), params, opts);
        } else {
            dr = deviation(mesh, ref, opts);
        }
        const double min_share = pipe_number(rStep, "MinShare", 0.0);
        if (opts.mTolerance > 0.0 && min_share > 0.0 && pipe_flag(rStep, "Require", true) &&
            !(dr.mShareWithin >= min_share))
            throw std::runtime_error(
                "meshio++: pipeline: Deviation failed: the share within Tolerance is below "
                "MinShare");
        std::vector<std::pair<std::string, double>> counters{
            {"NumMeasured", static_cast<double>(dr.mNumMeasured)},
            {"Min", dr.mMin},
            {"Max", dr.mMax},
            {"Mean", dr.mMean},
            {"Rms", dr.mRms},
            {"Sigma", dr.mSigma},
            {"ShareWithin", dr.mShareWithin}};
        if (dr.mRegistered)
            counters.emplace_back("RegistrationRms", dr.mRegistrationRms);
        pipe_push_step(rReport, rStep, std::move(counters));
        return std::move(dr.mMesh);
    }
    if (op == "DeviationRegions") {
        DeviationRegionsOptions opts;
        opts.mTolerance = pipe_number(rStep, "Tolerance", 0.0);
        opts.mField = pipe_text(rStep, "Field", kDeviationDistanceName);
        opts.mPrefix = pipe_text(rStep, "Prefix", "deviation:");
        opts.mMinArea = pipe_number(rStep, "MinArea", 0.0);
        DeviationRegionsResult rr = deviation_regions(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumExcess", static_cast<double>(rr.mNumExcess)},
                        {"NumMissing", static_cast<double>(rr.mNumMissing)},
                        {"NumDropped", static_cast<double>(rr.mNumDropped)}});
        return std::move(rr.mMesh);
    }
    if (op == "Exaggerate") {
        ExaggerateOptions opts;
        opts.mField = pipe_text(rStep, "Field", kDeviationDistanceName);
        opts.mScale = pipe_number(rStep, "Scale", 10.0);
        opts.mClamp = pipe_number(rStep, "Clamp", 0.0);
        opts.mSmoothFraction = pipe_number(rStep, "SmoothFraction", 0.01);
        ExaggerateResult er = exaggerate(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumMoved", static_cast<double>(er.mNumMoved)}, {"Clamp", er.mClamp}});
        return std::move(er.mMesh);
    }
    if (op == "Colorize") {
        ColorizeOptions opts;
        opts.mField = pipe_text(rStep, "Field", "");
        opts.mCmap = pipe_text(rStep, "Cmap", "viridis");
        opts.mVMin = pipe_number(rStep, "VMin", 0.0);
        opts.mVMax = pipe_number(rStep, "VMax", 0.0);
        opts.mSymmetric = pipe_flag(rStep, "Symmetric", false);
        opts.mSteps = static_cast<std::int64_t>(pipe_number(rStep, "Steps", 0.0));
        opts.mNanColor = pipe_text(rStep, "NanColor", "#808080");
        opts.mComponent = static_cast<std::int64_t>(pipe_number(rStep, "Component", -1.0));
        ColorizeResult cr = colorize(mesh, opts);
        pipe_push_step(rReport, rStep, {{"VMin", cr.mVMin}, {"VMax", cr.mVMax}});
        return std::move(cr.mMesh);
    }
    if (op == "BakeTexture") {
        BakeTextureOptions opts;
        opts.mArray = pipe_text(rStep, "Array", "");
        opts.mWidth = static_cast<std::int64_t>(pipe_number(rStep, "Width", 512.0));
        opts.mHeight = static_cast<std::int64_t>(pipe_number(rStep, "Height", 512.0));
        opts.mCmap = pipe_text(rStep, "Cmap", "viridis");
        if (pipe_find(rStep, "VMin"))
            opts.mVMin = pipe_number(rStep, "VMin", 0.0);
        if (pipe_find(rStep, "VMax"))
            opts.mVMax = pipe_number(rStep, "VMax", 0.0);
        opts.mComponent = static_cast<std::int64_t>(pipe_number(rStep, "Component", -1.0));
        BakeTextureResult br = bake_texture(mesh, opts);
        for (const std::string& w : br.mWarnings)
            rReport.mWarnings.push_back(w);
        pipe_push_step(rReport, rStep,
                       {{"VMin", br.mVMin},
                        {"VMax", br.mVMax},
                        {"CoveredPixels", static_cast<double>(br.mCoveredPixels)}});
        return std::move(br.mMesh);
    }
    if (op == "EditRegions") {
        // One edit per step: a pipeline value is flat, and a list of edits is
        // just a list of steps.
        RegionEdit edit;
        edit.mOp = region_op_from_name(pipe_text(rStep, "Edit", ""));
        const std::string kind = pipe_text(rStep, "Kind", "");
        for (const std::string& name : pipe_svec(rStep, "Inputs")) {
            RegionSelector sel;
            sel.mName = name;
            if (!kind.empty())
                sel.mKind = static_cast<std::int32_t>(region_kind_from_name(kind));
            edit.mInputs.push_back(sel);
        }
        edit.mOutputName = pipe_text(rStep, "Output", "");
        if (pipe_find(rStep, "Dim"))
            edit.mOutputDim = static_cast<std::int64_t>(pipe_number(rStep, "Dim", -1.0));
        if (pipe_find(rStep, "Tag"))
            edit.mOutputTag = static_cast<std::int64_t>(pipe_number(rStep, "Tag", -1.0));
        edit.mKeepInputs = pipe_flag(rStep, "KeepInputs", true);
        Mesh out = edit_regions(mesh, {edit});
        pipe_push_step(rReport, rStep, {{"NumRegions", static_cast<double>(out.NumRegions())}});
        return out;
    }
    if (op == "RegionAdjacency") {
        std::vector<RegionSelector> selectors;
        for (const std::string& name : pipe_svec(rStep, "Regions")) {
            RegionSelector selector;
            selector.mName = name;
            selector.mKind = static_cast<std::int32_t>(RegionKind::Cell);
            selectors.push_back(std::move(selector));
        }
        Mesh out = region_adjacency(mesh, selectors);
        std::int64_t facets = 0;
        double measure = 0.0;
        for (std::size_t b = 0; b < out.NumCellBlocks(); ++b) {
            facets += static_cast<std::int64_t>(out.Cells(b).NumCells());
            const NDArray& values = out.CellData("interface:measure", b);
            for (std::size_t i = 0; i < values.Size(); ++i)
                measure += detail::read_double(values, i);
        }
        pipe_push_step(rReport, rStep,
                       {{"NumFacets", static_cast<double>(facets)}, {"Measure", measure}});
        return out;
    }
    if (op == "FindInterface") {
        RegionSelector region_a, region_b;
        region_a.mName = pipe_text(rStep, "RegionA", "");
        region_a.mKind = static_cast<std::int32_t>(RegionKind::Cell);
        region_b.mName = pipe_text(rStep, "RegionB", "");
        region_b.mKind = static_cast<std::int32_t>(RegionKind::Cell);
        FindInterfaceOptions options;
        const std::string mode = pipe_text(rStep, "Mode", "conforming");
        if (mode == "conforming")
            options.mMode = InterfaceMode::Conforming;
        else if (mode == "proximity")
            options.mMode = InterfaceMode::Proximity;
        else
            throw std::invalid_argument(
                "meshio++: pipeline: FindInterface Mode must be conforming or proximity");
        const std::string master = pipe_text(rStep, "Master", "a");
        if (master == "a")
            options.mMaster = InterfaceMaster::A;
        else if (master == "b")
            options.mMaster = InterfaceMaster::B;
        else
            throw std::invalid_argument("meshio++: pipeline: FindInterface Master must be a or b");
        options.mGapTolerance = pipe_number(rStep, "GapTolerance", 0.0);
        options.mAngleTolerance = pipe_number(rStep, "AngleTolerance", 30.0);
        options.mOverlapTolerance = pipe_number(rStep, "OverlapTolerance", 0.0);
        FindInterfaceResult result = find_interface(mesh, region_a, region_b, options);
        pipe_push_step(rReport, rStep,
                       {{"NumPairs", static_cast<double>(result.mReport.mNumPairs)},
                        {"Area", result.mReport.mArea},
                        {"MaxGap", result.mReport.mMaxGap},
                        {"UnmatchedA", static_cast<double>(result.mReport.mUnmatchedA)},
                        {"UnmatchedB", static_cast<double>(result.mReport.mUnmatchedB)}});
        return std::move(result.mMesh);
    }
    if (op == "SplitInterface") {
        RegionSelector side;
        side.mName = pipe_text(rStep, "Region", "");
        side.mKind = static_cast<std::int32_t>(RegionKind::Side);
        SplitInterfaceOptions options;
        options.mAddCohesive = pipe_flag(rStep, "AddCohesive", false);
        SplitInterfaceResult result = split_interface(mesh, side, options);
        pipe_push_step(rReport, rStep,
                       {{"NumDuplicatedPoints", static_cast<double>(result.mNumDuplicatedPoints)},
                        {"NumCohesiveCells", static_cast<double>(result.mNumCohesiveCells)}});
        return std::move(result.mMesh);
    }
    if (op == "Normals") {
        // An absent SplitAngle means one smooth normal per point; a number is
        // the crease angle in degrees, and the split appends points.
        NormalsOptions opts;
        opts.mPointNormals = pipe_flag(rStep, "PointNormals", true);
        opts.mCellNormals = pipe_flag(rStep, "CellNormals", false);
        opts.mWeight = sdf_weight_from_name(pipe_text(rStep, "Weight", "angle"));
        if (pipe_find(rStep, "SplitAngle")) {
            opts.mSplit = true;
            opts.mSplitAngle = pipe_number(rStep, "SplitAngle", 30.0);
        }
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        opts.mRegion = pipe_text(rStep, "Region", "");
        NormalsResult nr = compute_normals(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumIsolated", static_cast<double>(nr.mNumIsolated)},
                        {"NumUndefined", static_cast<double>(nr.mNumUndefined)},
                        {"NumDegenerate", static_cast<double>(nr.mNumDegenerate)},
                        {"NumSplitPoints", static_cast<double>(nr.mNumSplitPoints)},
                        {"NumAddedPoints", static_cast<double>(nr.mNumAddedPoints)}});
        if (nr.mQuality.mInconsistentPairs > 0 && !opts.mSplit)
            rReport.mWarnings.push_back(
                "normals: " + std::to_string(nr.mQuality.mInconsistentPairs) +
                " edge pair(s) wind the same way, so the normals there average faces that "
                "disagree about which side is out");
        return std::move(nr.mMesh);
    }
    if (op == "Repair") {
        RepairOptions opts;
        opts.mFixOrientation = pipe_flag(rStep, "FixOrientation", true);
        opts.mOrientOutward = pipe_flag(rStep, "OrientOutward", true);
        opts.mFillHoles = pipe_flag(rStep, "FillHoles", true);
        opts.mSplitNonManifold = pipe_flag(rStep, "SplitNonManifold", true);
        opts.mMaxHoleEdges = static_cast<std::int64_t>(pipe_number(rStep, "MaxHoleEdges", 10));
        opts.mWeldTolerance = pipe_number(rStep, "WeldTolerance", 0.0);
        opts.mRecordProvenance = pipe_flag(rStep, "RecordProvenance", false);
        opts.mFillStyle = repair_fill_style_from_name(pipe_text(rStep, "FillStyle", "fan"));
        RepairResult rr = repair(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumFlipped", static_cast<double>(rr.mNumFlipped)},
                        {"NumComponents", static_cast<double>(rr.mNumComponents)},
                        {"NumVerticesSplit", static_cast<double>(rr.mNumVerticesSplit)},
                        {"NumHolesFilled", static_cast<double>(rr.mNumHolesFilled)},
                        {"NumHolesSkipped", static_cast<double>(rr.mNumHolesSkipped)},
                        {"NumFacesAdded", static_cast<double>(rr.mNumFacesAdded)},
                        {"NumPointsAdded", static_cast<double>(rr.mNumPointsAdded)},
                        {"PointsWelded", static_cast<double>(rr.mPointsWelded)}});
        // What repair could NOT fix is worth saying: a component whose
        // orientation has no consistent assignment, and non-manifold edges,
        // which are counted rather than split.
        if (rr.mNumUnorientable > 0)
            rReport.mWarnings.push_back(
                "repair: " + std::to_string(rr.mNumUnorientable) +
                " component(s) are not orientable; their winding is a best effort");
        if (rr.mQualityAfter.mNonManifoldEdges > 0)
            rReport.mWarnings.push_back(
                "repair: " + std::to_string(rr.mQualityAfter.mNonManifoldEdges) +
                " non-manifold edge(s) remain; repair counts them, it does not split them");
        return std::move(rr.mMesh);
    }
    if (op == "SobolevDeform") {
        SobolevOptions opts;
        opts.mArrayName = pipe_text(rStep, "Array", "");
        opts.mLengthScale = pipe_number(rStep, "LengthScale", 0.0);
        opts.mFixedPointsArray = pipe_text(rStep, "FixedPointsArray", "");
        opts.mFixBoundary = pipe_flag(rStep, "FixBoundary", false);
        opts.mRecordFiltered = pipe_flag(rStep, "RecordFiltered", false);
        opts.mMaxIterations = static_cast<int>(pipe_number(rStep, "MaxIterations", 128));
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-10);
        SobolevResult sr = sobolev_deform(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumIterations", static_cast<double>(sr.mNumIterations)},
                        {"Residual", sr.mResidual},
                        {"Converged", sr.mConverged ? 1.0 : 0.0},
                        {"NumFixed", static_cast<double>(sr.mNumFixed)},
                        {"NumIsolated", static_cast<double>(sr.mNumIsolated)},
                        {"MaxDisplacement", sr.mMaxDisplacement}});
        if (!sr.mConverged)
            rReport.mWarnings.push_back("sobolev_deform: conjugate gradients did not converge in " +
                                        std::to_string(sr.mNumIterations) +
                                        " iteration(s); the last iterate is returned");
        return std::move(sr.mMesh);
    }
    if (op == "ConvexHull") {
        ConvexHullOptions opts;
        const double dimension = pipe_number(rStep, "Dimension", 0.0);
        opts.mDimension = static_cast<std::int32_t>(dimension);
        if (static_cast<double>(opts.mDimension) != dimension)
            throw std::invalid_argument("pipeline: ConvexHull: Dimension must be 0, 2 or 3");
        ConvexHullResult hr = convex_hull(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"Dimension", static_cast<double>(hr.mDimension)},
                        {"NumVertices", static_cast<double>(hr.mNumVertices)},
                        {"NumFacets", static_cast<double>(hr.mNumFacets)},
                        {"Area", hr.mArea},
                        {"Volume", hr.mVolume}});
        return std::move(hr.mMesh);
    }
    if (op == "PrepareMetric") {
        PrepareMetricOptions opts;
        opts.mArrays = pipe_svec(rStep, "Arrays");
        opts.mOutput = pipe_text(rStep, "Output", "metric");
        opts.mTargetVertices = pipe_number(rStep, "TargetVertices", 0.0);
        opts.mNorm = pipe_number(rStep, "Norm", 2.0);
        opts.mHmin = pipe_number(rStep, "Hmin", 0.0);
        opts.mHmax = pipe_number(rStep, "Hmax", 0.0);
        opts.mGradation = pipe_number(rStep, "Gradation", 0.0);
        const double sweeps = pipe_number(rStep, "MaxSweeps", 100.0);
        opts.mMaxSweeps = static_cast<std::int64_t>(sweeps);
        if (static_cast<double>(opts.mMaxSweeps) != sweeps)
            throw std::invalid_argument(pipe_err(rStep, "'MaxSweeps' must be an integer"));
        PrepareMetricResult pr = prepare_metric(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"ComplexityBefore", pr.mComplexityBefore},
                        {"ComplexityAfter", pr.mComplexityAfter},
                        {"NumGraded", static_cast<double>(pr.mNumGraded)}});
        return std::move(pr.mMesh);
    }
    if (op == "Untangle") {
        UntangleOptions opts;
        opts.mFixBoundary = pipe_flag(rStep, "FixBoundary", true);
        opts.mSmooth = pipe_flag(rStep, "Smooth", false);
        const double rings = pipe_number(rStep, "Rings", 2.0);
        const double sweeps = pipe_number(rStep, "MaxSweeps", 100.0);
        opts.mRings = static_cast<std::int64_t>(rings);
        opts.mMaxSweeps = static_cast<std::int64_t>(sweeps);
        if (static_cast<double>(opts.mRings) != rings ||
            static_cast<double>(opts.mMaxSweeps) != sweeps)
            throw std::invalid_argument(
                pipe_err(rStep, "'Rings' and 'MaxSweeps' must be integers"));
        UntangleResult ur = untangle(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumInvertedBefore", static_cast<double>(ur.mNumInvertedBefore)},
                        {"NumInvertedAfter", static_cast<double>(ur.mNumInvertedAfter)},
                        {"MinQualityAfter", ur.mMinQualityAfter},
                        {"Sweeps", static_cast<double>(ur.mSweeps)}});
        if (ur.mNumInvertedAfter > 0)
            rReport.mWarnings.push_back("untangle: cells are still inverted after MaxSweeps");
        return std::move(ur.mMesh);
    }
    if (op == "Morph") {
        MorphOptions opts;
        opts.mArray = pipe_text(rStep, "Array", "");
        opts.mFixBoundary = pipe_flag(rStep, "FixBoundary", true);
        opts.mConstrainedArray = pipe_text(rStep, "ConstrainedArray", "");
        opts.mStiffening = pipe_number(rStep, "Stiffening", 1.0);
        const double steps = pipe_number(rStep, "Steps", 1.0);
        const double iters = pipe_number(rStep, "MaxIterations", 0.0);
        opts.mSteps = static_cast<std::int64_t>(steps);
        opts.mMaxIterations = static_cast<std::int64_t>(iters);
        if (static_cast<double>(opts.mSteps) != steps ||
            static_cast<double>(opts.mMaxIterations) != iters)
            throw std::invalid_argument(
                pipe_err(rStep, "'Steps' and 'MaxIterations' must be integers"));
        opts.mAllowInverted = pipe_flag(rStep, "AllowInverted", false);
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-10);
        MorphResult mr = morph(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumConstrained", static_cast<double>(mr.mNumConstrained)},
                        {"NumInverted", static_cast<double>(mr.mNumInverted)},
                        {"MaxDisplacement", mr.mMaxDisplacement},
                        {"Converged", mr.mConverged ? 1.0 : 0.0}});
        if (!mr.mConverged)
            rReport.mWarnings.push_back(
                "morph: a solve hit its iteration cap; the motion is "
                "approximate");
        return std::move(mr.mMesh);
    }
    if (op == "LaplacianEigenmodes") {
        EigenmodeOptions opts;
        const double modes = pipe_number(rStep, "NumModes", 10.0);
        const double iters = pipe_number(rStep, "MaxIterations", 0.0);
        opts.mNumModes = static_cast<std::int64_t>(modes);
        opts.mMaxIterations = static_cast<std::int64_t>(iters);
        if (static_cast<double>(opts.mNumModes) != modes ||
            static_cast<double>(opts.mMaxIterations) != iters)
            throw std::invalid_argument(
                pipe_err(rStep, "'NumModes' and 'MaxIterations' must be integers"));
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-8);
        EigenmodeResult er = laplacian_eigenmodes(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"Iterations", static_cast<double>(er.mIterations)},
                        {"MaxResidual", er.mMaxResidual},
                        {"Converged", er.mConverged ? 1.0 : 0.0}});
        if (!er.mConverged)
            rReport.mWarnings.push_back(
                "laplacian_eigenmodes: no convergence within MaxIterations; the modes are the "
                "last iterate");
        return std::move(er.mMesh);
    }
    if (op == "RegisterRigid") {
        const std::string target = pipe_text(rStep, "Target", "");
        if (target.empty())
            throw std::invalid_argument(
                pipe_err(rStep, "needs 'Target', the mesh to register onto"));
        RegistrationOptions opts;
        opts.mMethod = registration_method_from_name(pipe_text(rStep, "Method", "point_to_point"));
        const double iters = pipe_number(rStep, "MaxIterations", 50.0);
        opts.mMaxIterations = static_cast<std::int64_t>(iters);
        if (static_cast<double>(opts.mMaxIterations) != iters)
            throw std::invalid_argument(pipe_err(rStep, "'MaxIterations' must be an integer"));
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-10);
        opts.mMaxDistance = pipe_number(rStep, "MaxDistance", 0.0);
        const std::string initial = pipe_text(rStep, "Initial", "identity");
        if (initial == "auto")
            opts.mInitialMode = RegistrationInitial::Auto;
        else if (initial != "identity")
            throw std::invalid_argument(pipe_err(rStep, "Initial must be 'identity' or 'auto'"));
        opts.mSymmetricCheck = pipe_flag(rStep, "SymmetricCheck", false);
        opts.mSourceRegion = pipe_text(rStep, "SourceRegion", "");
        opts.mTargetRegion = pipe_text(rStep, "TargetRegion", "");
        opts.mAdaptiveTrim = pipe_number(rStep, "AdaptiveTrim", 0.0);
        const RegistrationResult rr = register_rigid(mesh, pipe_read_extra(target), opts);
        for (const std::string& w : rr.mWarnings)
            rReport.mWarnings.push_back("register_rigid: " + w);
        if (!rr.mConverged)
            rReport.mWarnings.push_back(
                "register_rigid: no convergence within MaxIterations; the transform is the last "
                "iterate");
        Mesh moved = transform(mesh, transform_from_matrix(rr.mMatrix.data()),
                               pipe_flag(rStep, "RotateData", false));
        pipe_push_step(rReport, rStep,
                       {{"NumRejected", static_cast<double>(rr.mNumRejected)},
                        {"InitialRms", rr.mInitialRms},
                        {"Rms", rr.mRms},
                        {"Iterations", static_cast<double>(rr.mIterations)},
                        {"Converged", rr.mConverged ? 1.0 : 0.0}});
        return moved;
    }
    if (op == "RegisterLandmarks") {
        const std::vector<double> src = pipe_dvec(rStep, "SourcePoints");
        const std::vector<double> dst = pipe_dvec(rStep, "TargetPoints");
        if (src.empty() || src.size() % 3 != 0 || dst.size() != src.size())
            throw std::invalid_argument(
                pipe_err(rStep, "SourcePoints and TargetPoints hold as many x, y, z triples"));
        std::vector<std::array<double, 3>> sp, tp;
        for (std::size_t k = 0; k + 2 < src.size(); k += 3) {
            sp.push_back({src[k], src[k + 1], src[k + 2]});
            tp.push_back({dst[k], dst[k + 1], dst[k + 2]});
        }
        const LandmarkResult lr = register_landmarks(sp, tp, pipe_dvec(rStep, "Weights"));
        Mesh moved = transform(mesh, transform_from_matrix(lr.mMatrix.data()),
                               pipe_flag(rStep, "RotateData", false));
        pipe_push_step(rReport, rStep, {{"Rms", lr.mRms}});
        return moved;
    }
    if (op == "AutoAlign") {
        AutoAlignOptions opts;
        opts.mAngleToleranceDeg = pipe_number(rStep, "AngleTolerance", 10.0);
        const double sub = pipe_number(rStep, "Subdivisions", 3.0);
        opts.mSubdivisions = static_cast<std::int64_t>(sub);
        if (static_cast<double>(opts.mSubdivisions) != sub)
            throw std::invalid_argument(pipe_err(rStep, "Subdivisions must be an integer"));
        opts.mRegion = pipe_text(rStep, "Region", "");
        opts.mRotateVectorData = pipe_flag(rStep, "RotateData", false);
        AutoAlignResult ar = auto_align(mesh, opts);
        for (const std::string& w : ar.mWarnings)
            rReport.mWarnings.push_back("auto_align: " + w);
        pipe_push_step(rReport, rStep,
                       {{"Share", ar.mShare}, {"AxisMode", ar.mMode == "axis" ? 1.0 : 0.0}});
        return std::move(ar.mMesh);
    }
    if (op == "EstimateNormals") {
        PointNormalsOptions opts;
        const double k = pipe_number(rStep, "K", 16.0);
        opts.mK = static_cast<std::int64_t>(k);
        if (static_cast<double>(opts.mK) != k)
            throw std::invalid_argument("pipeline: EstimateNormals: K must be an integer");
        opts.mOrientation =
            normal_orientation_from_name(pipe_text(rStep, "Orientation", "consistent"));
        if (pipe_find(rStep, "Viewpoint"))
            pipe_vec3(rStep, "Viewpoint", opts.mViewpoint.data());
        opts.mRecordVariation = pipe_flag(rStep, "RecordVariation", false);
        PointNormalsResult nr = estimate_normals(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumDegenerate", static_cast<double>(nr.mNumDegenerate)},
                        {"NumComponents", static_cast<double>(nr.mNumComponents)}});
        return std::move(nr.mMesh);
    }
    if (op == "FilterPoints") {
        PointFilterOptions opts;
        const auto integer = [&](const char* pKey, std::int64_t Fallback) {
            const double v = pipe_number(rStep, pKey, static_cast<double>(Fallback));
            const auto i = static_cast<std::int64_t>(v);
            if (static_cast<double>(i) != v)
                throw std::invalid_argument(std::string("pipeline: FilterPoints: ") + pKey +
                                            " must be an integer");
            return i;
        };
        opts.mStatisticalK = integer("StatisticalK", 0);
        opts.mStdRatio = pipe_number(rStep, "StdRatio", 1.0);
        opts.mRadius = pipe_number(rStep, "Radius", 0.0);
        opts.mMinNeighbors = integer("MinNeighbors", 4);
        opts.mVoxelSize = pipe_number(rStep, "VoxelSize", 0.0);
        opts.mMinDistance = pipe_number(rStep, "MinDistance", 0.0);
        const std::string vmode = pipe_text(rStep, "VoxelMode", "nearest");
        if (vmode == "nearest")
            opts.mVoxelMode = VoxelMode::Nearest;
        else if (vmode == "average")
            opts.mVoxelMode = VoxelMode::Average;
        else
            throw std::invalid_argument(
                "pipeline: FilterPoints: VoxelMode must be 'nearest' or 'average'");
        PointFilterResult fr = filter_points(mesh, opts);
        for (const std::string& w : fr.mWarnings)
            rReport.mWarnings.push_back("filter_points: " + w);
        pipe_push_step(rReport, rStep,
                       {{"NumRemovedStatistical", static_cast<double>(fr.mNumRemovedStatistical)},
                        {"NumRemovedRadius", static_cast<double>(fr.mNumRemovedRadius)},
                        {"NumRemovedVoxel", static_cast<double>(fr.mNumRemovedVoxel)},
                        {"NumRemovedPoisson", static_cast<double>(fr.mNumRemovedPoisson)}});
        return std::move(fr.mMesh);
    }
    if (op == "ReconstructSurface") {
        ReconstructSurfaceOptions opts;
        const auto integer = [&](const char* pKey, std::int64_t Fallback) {
            const double v = pipe_number(rStep, pKey, static_cast<double>(Fallback));
            const auto i = static_cast<std::int64_t>(v);
            if (static_cast<double>(i) != v)
                throw std::invalid_argument(std::string("pipeline: ReconstructSurface: ") + pKey +
                                            " must be an integer");
            return i;
        };
        opts.mNormalsName = pipe_text(rStep, "Normals", "normals");
        opts.mK = integer("K", opts.mK);
        opts.mCellSize = pipe_number(rStep, "CellSize", 0.0);
        opts.mResolution = integer("Resolution", 0);
        opts.mMaxDistance = pipe_number(rStep, "MaxDistance", 0.0);
        opts.mEstimateNormals = pipe_flag(rStep, "EstimateNormals", true);
        opts.mNormalsK = integer("NormalsK", opts.mNormalsK);
        opts.mMaxCells = integer("MaxCells", opts.mMaxCells);
        ReconstructSurfaceResult rr = reconstruct_surface(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumSamples", static_cast<double>(rr.mNumSamples)},
                        {"Spacing", rr.mSpacing},
                        {"CellSize", rr.mCellSize},
                        {"MaxDistance", rr.mMaxDistance},
                        {"NumLatticePoints", static_cast<double>(rr.mNumLatticePoints)},
                        {"NumUndefined", static_cast<double>(rr.mNumUndefined)},
                        {"NumTriangles", static_cast<double>(rr.mNumTriangles)},
                        {"NumComponents", static_cast<double>(rr.mNumComponents)},
                        {"EstimatedNormals", rr.mEstimatedNormals ? 1.0 : 0.0}});
        return std::move(rr.mMesh);
    }
    if (op == "Delaunay2D") {
        Delaunay2dResult dr = delaunay_2d(mesh);
        pipe_push_step(rReport, rStep,
                       {{"NumTriangles", static_cast<double>(dr.mNumTriangles)},
                        {"NumDuplicates", static_cast<double>(dr.mNumDuplicates)}});
        return std::move(dr.mMesh);
    }
    if (op == "ConvertCoordinates") {
        CoordinateOptions opts;
        opts.mSystem = coordinate_system_from_name(pipe_text(rStep, "System", "cylindrical"));
        if (pipe_find(rStep, "Axis"))
            pipe_vec3(rStep, "Axis", opts.mAxis.data());
        if (pipe_find(rStep, "Origin"))
            pipe_vec3(rStep, "Origin", opts.mOrigin.data());
        if (pipe_find(rStep, "Reference"))
            pipe_vec3(rStep, "Reference", opts.mReference.data());
        opts.mArrays = pipe_svec(rStep, "Arrays");
        opts.mInverse = pipe_flag(rStep, "Inverse", false);
        opts.mRecordCoordinates = pipe_flag(rStep, "RecordCoordinates", true);
        opts.mTargetCrs = pipe_text(rStep, "TargetCrs", "");
        CoordinateResult cr = convert_coordinates(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumArrays", static_cast<double>(cr.mNumArrays)},
                        {"NumSingular", static_cast<double>(cr.mNumSingular)}});
        return std::move(cr.mMesh);
    }
    if (op == "GeodesicDistance") {
        GeodesicOptions opts;
        opts.mSources = pipe_ivec(rStep, "Sources");
        opts.mSourceRegion = pipe_text(rStep, "SourceRegion", "");
        opts.mTimeFactor = pipe_number(rStep, "TimeFactor", 1.0);
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-10);
        opts.mMaxIterations = static_cast<std::int64_t>(pipe_number(rStep, "MaxIterations", 0));
        GeodesicResult gr = geodesic_distance(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumSources", static_cast<double>(gr.mNumSources)},
                        {"NumUnreached", static_cast<double>(gr.mNumUnreached)},
                        {"MaxDistance", gr.mMaxDistance},
                        {"Converged", gr.mConverged ? 1.0 : 0.0}});
        if (!gr.mConverged)
            rReport.mWarnings.push_back(
                "geodesic_distance: a solve hit its iteration cap; the distance is approximate");
        return std::move(gr.mMesh);
    }
    if (op == "Parameterize") {
        ParameterizeOptions opts;
        opts.mPadding = pipe_number(rStep, "Padding", 0.02);
        opts.mMaxDepth = static_cast<std::int64_t>(pipe_number(rStep, "MaxDepth", 8));
        opts.mMaxStretch = pipe_number(rStep, "MaxStretch", 2.0);
        ParameterizeResult pr = parameterize(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumCharts", static_cast<double>(pr.mNumCharts)},
                        {"NumFlipped", static_cast<double>(pr.mNumFlipped)},
                        {"Stretch", pr.mStretch},
                        {"PackingEfficiency", pr.mPackingEfficiency}});
        return std::move(pr.mMesh);
    }
    if (op == "EstimateError") {
        // A pure data step: geometry is untouched, so the pipeline carries the
        // mesh straight through with the indicator (and, if requested, the
        // marking) array attached.
        ErrorOptions opts;
        opts.mArrayName = pipe_text(rStep, "Array", "");
        opts.mMethod = error_method_from_name(pipe_text(rStep, "Method", ""));
        opts.mMarking = error_marking_from_name(pipe_text(rStep, "Marking", ""));
        opts.mMarkingValue = pipe_number(rStep, "MarkingValue", 0.0);
        opts.mOutputName = pipe_text(rStep, "Output", "");
        opts.mMarkedName = pipe_text(rStep, "Marked", "");
        opts.mOverwrite = true;
        ErrorResult er = estimate_error(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"GlobalError", er.mGlobalError},
                        {"NumSkipped", static_cast<double>(er.mNumSkipped)},
                        {"NumMarked", static_cast<double>(er.mNumMarked)}});
        if (er.mNumSkipped > 0)
            rReport.mWarnings.push_back("estimate_error: " + std::to_string(er.mNumSkipped) +
                                        " cell(s) could not be evaluated and are NaN");
        return std::move(er.mMesh);
    }
    if (op == "ErrorSize") {
        // A pure data step (roadmap 6.10.2): EstimateError's per-cell
        // indicator becomes the per-point size a later mesh_cad_surface's
        // background reads. Geometry is untouched.
        ErrorSizeOptions opts;
        opts.mErrorArray = pipe_text(rStep, "Array", "error:zz");
        opts.mTargetError = pipe_number(rStep, "TargetError", 0.0);
        opts.mOrder = pipe_number(rStep, "Order", 1.0);
        opts.mMinSize = pipe_number(rStep, "MinSize", 0.0);
        opts.mMaxSize = pipe_number(rStep, "MaxSize", 0.0);
        opts.mOutputName = pipe_text(rStep, "Output", kErrorSizeName);
        opts.mOverwrite = true;
        ErrorSizeResult sr = error_size(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumCells", static_cast<double>(sr.mNumCells)},
                        {"NumSkipped", static_cast<double>(sr.mNumSkipped)},
                        {"NumClamped", static_cast<double>(sr.mNumClamped)},
                        {"MinSize", sr.mMinSize},
                        {"MaxSize", sr.mMaxSize}});
        if (sr.mNumSkipped > 0)
            rReport.mWarnings.push_back("error_size: " + std::to_string(sr.mNumSkipped) +
                                        " cell(s) have no finite size and size no point");
        return std::move(sr.mMesh);
    }
    if (op == "Adapt") {
        // MMG (roadmap 3.2.1): new points and connectivity, regions by name.
        AdaptOptions opts;
        opts.mParameters = pipe_mmg_parameters(rStep, mesh);
        opts.mHsiz = pipe_number(rStep, "Hsiz", -1.0);
        opts.mSize = pipe_text(rStep, "Size", "");
        opts.mMetric = pipe_text(rStep, "Metric", "");
        AdaptResult ar = adapt(mesh, opts);
        pipe_mmg_report(rReport, rStep, ar.mReport);
        return std::move(ar.mMesh);
    }
    if (op == "DiscretizeLevelset") {
        // MMG (roadmap 3.2.2): the level set's isovalue becomes a conformal interface.
        DiscretizeLevelsetOptions opts;
        opts.mParameters = pipe_mmg_parameters(rStep, mesh);
        opts.mLevelSet = pipe_text(rStep, "LevelSet", "");
        if (opts.mLevelSet.empty())
            throw std::invalid_argument(pipe_err(rStep, "parameter 'LevelSet' is required"));
        opts.mIsovalue = pipe_number(rStep, "Isovalue", 0.0);
        opts.mRemoveSmallComponents = pipe_number(rStep, "RemoveSmallComponents", -1.0);
        const std::vector<double> mats = pipe_dvec(rStep, "Materials");
        if (mats.size() % 4 != 0)
            throw std::invalid_argument(
                pipe_err(rStep,
                         "parameter 'Materials' must hold Ref, Split, RefInside, RefOutside "
                         "per material"));
        for (std::size_t k = 0; k < mats.size(); k += 4)
            opts.mMaterials.push_back(MmgMaterial{
                static_cast<std::int64_t>(mats[k]), mats[k + 1] != 0.0,
                static_cast<std::int64_t>(mats[k + 2]), static_cast<std::int64_t>(mats[k + 3])});
        DiscretizeLevelsetResult lr = discretize_levelset(mesh, opts);
        pipe_mmg_report(rReport, rStep, lr.mReport);
        return std::move(lr.mMesh);
    }
    if (op == "Move") {
        // MMG (roadmap 3.2.4): the Lagrangian mode, with ELAS.
        MoveOptions opts;
        opts.mParameters = pipe_mmg_parameters(rStep, mesh);
        opts.mDisplacement = pipe_text(rStep, "Displacement", "");
        if (opts.mDisplacement.empty())
            throw std::invalid_argument(pipe_err(rStep, "parameter 'Displacement' is required"));
        opts.mMoving = pipe_svec(rStep, "Moving");
        if (opts.mMoving.empty())
            throw std::invalid_argument(pipe_err(rStep, "parameter 'Moving' is required"));
        opts.mLagrangian = static_cast<int>(pipe_number(rStep, "Lagrangian", 1.0));
        AdaptResult mr = meshioplusplus::move(mesh, opts);
        pipe_mmg_report(rReport, rStep, mr.mReport);
        return std::move(mr.mMesh);
    }
    if (op == "MeshDomain") {
        // MMG (roadmap 3.2.3): the planar domain the line cells bound, triangulated.
        MeshDomainOptions opts;
        opts.mParameters = pipe_mmg_parameters(rStep, mesh);
        opts.mHsiz = pipe_number(rStep, "Hsiz", -1.0);
        opts.mSize = pipe_text(rStep, "Size", "");
        opts.mHoles = pipe_dvec(rStep, "Holes");
        if (opts.mHoles.size() % 2 != 0)
            throw std::invalid_argument(
                pipe_err(rStep, "parameter 'Holes' must hold x, y per hole"));
        MeshDomainResult dr = mesh_domain(mesh, opts);
        pipe_mmg_report(rReport, rStep, dr.mReport,
                        {{"NumSubdomains", static_cast<double>(dr.mNumSubdomains)},
                         {"NumHoles", static_cast<double>(dr.mNumHoles)}});
        return std::move(dr.mMesh);
    }
    if (op == "Remesh") {
        // Unlike every other step, the output has NO correspondence to the
        // input: new points, new connectivity. point_data/cell_data/regions
        // are dropped (remesh's own contract), field_data carries through.
        RemeshOptions opts;
        opts.mNumClusters = static_cast<std::int64_t>(pipe_number(rStep, "NumClusters", 0));
        opts.mSubdivide = static_cast<int>(pipe_number(rStep, "Subdivide", -1));
        opts.mSubsampleRatio = pipe_number(rStep, "SubsampleRatio", 10.0);
        opts.mMaxSubdivide = static_cast<int>(pipe_number(rStep, "MaxSubdivide", 4));
        opts.mMaxIterations = static_cast<int>(pipe_number(rStep, "MaxIterations", 100));
        opts.mMaxRepairPasses = static_cast<int>(pipe_number(rStep, "MaxRepairPasses", 10));
        opts.mMetric = remesh_metric_from_name(pipe_text(rStep, "Metric", "isotropic"));
        opts.mGradation = pipe_number(rStep, "Gradation", 0.0);
        opts.mPreserveBoundary = pipe_flag(rStep, "PreserveBoundary", true);
        opts.mMaxAnisotropy = pipe_number(rStep, "MaxAnisotropy", kRemeshDefaultMaxAnisotropy);
        RemeshResult rr = remesh(mesh, opts);
        pipe_push_step(
            rReport, rStep,
            {{"NumClusters", static_cast<double>(rr.mNumClusters)},
             {"NumIterations", static_cast<double>(rr.mNumIterations)},
             {"SubdivideApplied", static_cast<double>(rr.mSubdivideApplied)},
             {"NumIsolatedClusters", static_cast<double>(rr.mNumIsolatedClusters)},
             {"NumNonManifoldVertices", static_cast<double>(rr.mNumNonManifoldVertices)}});
        if (rr.mNumIsolatedClusters > 0 || rr.mNumNonManifoldVertices > 0)
            rReport.mWarnings.push_back(
                "remesh: " + std::to_string(rr.mNumIsolatedClusters) + " isolated cluster(s), " +
                std::to_string(rr.mNumNonManifoldVertices) +
                " non-manifold vertex/vertices could not be repaired; output may be "
                "non-manifold near them");
        return std::move(rr.mMesh);
    }
    if (op == "RemeshVolume") {
        // Remesh's volumetric sibling: same no-correspondence-with-the-input
        // contract, same lattice-sizing vocabulary as Voxelize/ComputeSdf.
        RemeshVolumeOptions opts;
        const std::vector<std::int64_t> resolution = pipe_ivec(rStep, "Resolution");
        if (resolution.size() == 3)
            opts.mResolution =
                std::array<std::int64_t, 3>{{resolution[0], resolution[1], resolution[2]}};
        if (pipe_find(rStep, "CellSize") != nullptr)
            opts.mCellSize = pipe_number(rStep, "CellSize", 0.0);
        const std::vector<double> bounds = pipe_dvec(rStep, "Bounds");
        if (bounds.size() == 6)
            opts.mBounds = std::array<double, 6>{
                {bounds[0], bounds[1], bounds[2], bounds[3], bounds[4], bounds[5]}};
        opts.mPadding = pipe_number(rStep, "Padding", 0.0);
        opts.mPaddingRelative = pipe_number(rStep, "PaddingRelative", 0.1);
        opts.mMaxCells = static_cast<std::int64_t>(pipe_number(rStep, "MaxCells", 20000000.0));
        opts.mMaxTets = static_cast<std::int64_t>(pipe_number(rStep, "MaxTets", 20000000.0));
        opts.mWarpFraction = pipe_number(rStep, "WarpFraction", 0.35);
        opts.mDistance.mSign = sdf_sign_from_name(pipe_text(rStep, "Sign", "pseudonormal"));
        opts.mDistance.mWatertightCheck =
            sdf_watertight_check_from_name(pipe_text(rStep, "WatertightCheck", "warn"));
        RemeshVolumeResult rv = remesh_volume(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumTets", static_cast<double>(rv.mNumTets)},
                        {"NumVerticesWarped", static_cast<double>(rv.mNumVerticesWarped)},
                        {"NumTetsRejected", static_cast<double>(rv.mNumTetsRejected)},
                        {"NumNonManifoldEdges", static_cast<double>(rv.mNumNonManifoldEdges)}});
        if (rv.mNumNonManifoldEdges > 0)
            rReport.mWarnings.push_back(
                "remesh_volume: " + std::to_string(rv.mNumNonManifoldEdges) +
                " non-manifold boundary edge(s), from warping (see doc/remesh_volume.md)");
        return std::move(rv.mMesh);
    }
    if (op == "OptimizeVolume") {
        // ODT remeshing: relocate vertices AND flip connectivity (2-3/3-2). The
        // point set is invariant, so point_data/field_data and Point regions
        // carry; cell_data + Cell/Side regions are dropped (a flip has no cell
        // map).
        OptimizeVolumeOptions opts;
        opts.mMaxIterations = static_cast<int>(pipe_number(rStep, "MaxIterations", 10.0));
        opts.mRelocate = pipe_flag(rStep, "Relocate", true);
        opts.mFlip = pipe_flag(rStep, "Flip", true);
        opts.mPreserveBoundary = pipe_flag(rStep, "PreserveBoundary", true);
        opts.mMinImprovement = pipe_number(rStep, "MinImprovement", 1e-6);
        opts.mObjective =
            optimize_volume_objective_from_name(pipe_text(rStep, "Objective", "worst"));
        opts.mMaxRingSize = static_cast<std::int32_t>(pipe_number(rStep, "MaxRingSize", 7.0));
        OptimizeVolumeResult ov = optimize_volume(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumFlips", static_cast<double>(ov.mNumFlips)},
                        {"Num23Flips", static_cast<double>(ov.mNum23Flips)},
                        {"Num32Flips", static_cast<double>(ov.mNum32Flips)},
                        {"NumVerticesMoved", static_cast<double>(ov.mNumVerticesMoved)},
                        {"NumTets", static_cast<double>(ov.mNumTets)},
                        {"MinQualityBefore", ov.mMinQualityBefore},
                        {"MinQualityAfter", ov.mMinQualityAfter},
                        {"NumEdgeRemovals", static_cast<double>(ov.mNumEdgeRemovals)},
                        {"NumMultiFaceRemovals", static_cast<double>(ov.mNumMultiFaceRemovals)},
                        {"NumWorstSmoothed", static_cast<double>(ov.mNumWorstSmoothed)},
                        {"MinDihedralBefore", ov.mMinDihedralBefore},
                        {"MinDihedralAfter", ov.mMinDihedralAfter}});
        return std::move(ov.mMesh);
    }
    if (op == "AdaptVolume") {
        // Size-field tetrahedral remeshing: new points and tetrahedra; material
        // cell_data and every region carried, other cell_data dropped.
        AdaptVolumeOptions opts;
        opts.mHmin = pipe_number(rStep, "Hmin", 0.0);
        opts.mHmax = pipe_number(rStep, "Hmax", 0.0);
        opts.mHgrad = pipe_number(rStep, "Hgrad", 1.3);
        opts.mHausd = pipe_number(rStep, "Hausd", 0.0);
        opts.mHausdRelative = pipe_flag(rStep, "HausdRelative", false);
        opts.mSizeArray = pipe_text(rStep, "SizeArray", "");
        opts.mCurvatureSizing = pipe_flag(rStep, "CurvatureSizing", false);
        opts.mFeatureAngle = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mCornerAngle = pipe_number(rStep, "CornerAngle", 30.0);
        opts.mMaxNormalDeviation = pipe_number(rStep, "MaxNormalDeviation", 30.0);
        opts.mPreserveBoundary = pipe_flag(rStep, "PreserveBoundary", false);
        opts.mPreserveFeatures = pipe_flag(rStep, "PreserveFeatures", true);
        opts.mQualityMetric =
            adapt_volume_quality_from_name(pipe_text(rStep, "QualityMetric", "min_dihedral"));
        opts.mQualityMin = pipe_number(rStep, "QualityMin", -1.0);
        opts.mMaxIterations = static_cast<int>(pipe_number(rStep, "MaxIterations", 10.0));
        opts.mTargetMinDihedral = pipe_number(rStep, "TargetMinDihedral", 0.0);
        opts.mEnableCollapse = pipe_flag(rStep, "Collapse", true);
        opts.mEnableSplit = pipe_flag(rStep, "Split", true);
        opts.mEnableSwap = pipe_flag(rStep, "Swap", true);
        opts.mEnableSmooth = pipe_flag(rStep, "Smooth", true);
        opts.mBoundarySizing =
            adapt_volume_boundary_sizing_from_name(pipe_text(rStep, "BoundarySizing", "input"));
        AdaptVolumeResult av = adapt_volume(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumTetsBefore", static_cast<double>(av.mNumTetsBefore)},
                        {"NumTetsAfter", static_cast<double>(av.mNumTetsAfter)},
                        {"NumPointsBefore", static_cast<double>(av.mNumPointsBefore)},
                        {"NumPointsAfter", static_cast<double>(av.mNumPointsAfter)},
                        {"NumCollapsed", static_cast<double>(av.mNumCollapsed)},
                        {"NumSplit", static_cast<double>(av.mNumSplit)},
                        {"NumSwapped", static_cast<double>(av.mNumSwapped)},
                        {"NumSmoothed", static_cast<double>(av.mNumSmoothed)},
                        {"MinDihedralBefore", av.mMinDihedralBefore},
                        {"MinDihedralAfter", av.mMinDihedralAfter},
                        {"MaxDihedralAfter", av.mMaxDihedralAfter},
                        {"MaxBoundaryDeviation", av.mMaxBoundaryDeviation},
                        {"Iterations", static_cast<double>(av.mIterations)}});
        return std::move(av.mMesh);
    }
    if (op == "Generate") {
        // A mesh from parameters (operations/primitives.hpp). Like Voxelize it
        // REPLACES the geometry rather than transforming it; unlike Voxelize it
        // does not read the incoming mesh at all, which is what lets a document
        // omit Input when this is its first step.
        const std::string shape = pipe_text(rStep, "Shape", "");
        const std::int64_t max_cells =
            static_cast<std::int64_t>(pipe_number(rStep, "MaxCells", 20000000.0));
        const int order = static_cast<int>(pipe_number(rStep, "Order", 1.0));
        const bool complete = pipe_flag(rStep, "Complete", false);
        auto triple = [&](const char* pKey, std::array<double, 3> Default, bool PadZero) {
            std::vector<double> v = pipe_dvec(rStep, pKey);
            if (v.empty())
                return Default;
            if (v.size() == 2 && PadZero)
                v.push_back(0.0);
            if (v.size() != 3)
                throw std::invalid_argument(
                    pipe_err(rStep, std::string("'") + pKey + "' expects three values"));
            return std::array<double, 3>{{v[0], v[1], v[2]}};
        };
        auto count = [&](const char* pKey, std::int64_t Default) {
            return static_cast<std::int64_t>(
                pipe_number(rStep, pKey, static_cast<double>(Default)));
        };
        auto dims_of = [&](std::size_t N, std::int64_t Default) {
            std::vector<std::int64_t> v = pipe_ivec(rStep, "Dims");
            if (v.empty())
                return std::vector<std::int64_t>(N, Default);
            if (v.size() != N)
                throw std::invalid_argument(
                    pipe_err(rStep, "'Dims' expects " + std::to_string(N) + " counts"));
            return v;
        };
        const std::array<double, 3> zero = {{0.0, 0.0, 0.0}};
        const std::array<double, 3> ones = {{1.0, 1.0, 1.0}};
        Mesh out;
        if (shape == "rectangle") {
            const auto d = dims_of(2, 1);
            const std::vector<double> size = pipe_dvec(rStep, "Size");
            if (!size.empty() && size.size() != 2)
                throw std::invalid_argument(pipe_err(rStep, "'Size' expects two values"));
            out = rectangle({{d[0], d[1]}},
                            size.empty() ? std::array<double, 2>{{1.0, 1.0}}
                                         : std::array<double, 2>{{size[0], size[1]}},
                            triple("Origin", zero, true), pipe_text(rStep, "CellType", "quad"),
                            pipe_text(rStep, "Split", "zigzag"), order, max_cells, complete);
        } else if (shape == "box") {
            const auto d = dims_of(3, 1);
            out = box({{d[0], d[1], d[2]}}, triple("Size", {{1.0, 1.0, 1.0}}, false),
                      triple("Origin", zero, false), pipe_text(rStep, "CellType", "hexahedron"),
                      order, max_cells, complete);
        } else if (shape == "disk") {
            out = disk(pipe_number(rStep, "Radius", 1.0), count("N", 8),
                       triple("Center", zero, false), pipe_text(rStep, "CellType", "quad"), order,
                       max_cells, complete);
        } else if (shape == "uv_sphere") {
            out = uv_sphere(pipe_number(rStep, "Radius", 1.0), count("Nu", 16), count("Nv", 8),
                            triple("Center", zero, false), pipe_text(rStep, "CellType", "triangle"),
                            order, max_cells, complete);
        } else if (shape == "icosa_sphere") {
            out = icosa_sphere(pipe_number(rStep, "Radius", 1.0), count("Subdivisions", 2),
                               triple("Center", zero, false), order, max_cells, complete);
        } else if (shape == "cylinder") {
            out = cylinder(pipe_number(rStep, "Radius", 1.0), pipe_number(rStep, "Height", 1.0),
                           count("Nxy", 8), count("Nz", 8), triple("Center", zero, false),
                           pipe_text(rStep, "CellType", "hexahedron"), order, max_cells, complete);
        } else if (shape == "reference_triangle") {
            const std::vector<double> size = pipe_dvec(rStep, "Size");
            if (!size.empty() && size.size() != 2)
                throw std::invalid_argument(pipe_err(rStep, "'Size' expects two values"));
            out = reference_triangle(count("N", 4),
                                     size.empty() ? std::array<double, 2>{{1.0, 1.0}}
                                                  : std::array<double, 2>{{size[0], size[1]}},
                                     triple("Origin", zero, true), order, max_cells, complete);
        } else if (shape == "ngon") {
            out = ngon(count("Sides", 6), pipe_number(rStep, "Radius", 1.0), count("Rings", 1),
                       triple("Center", zero, false), order, max_cells, complete);
        } else if (shape == "annulus") {
            out = annulus(pipe_number(rStep, "InnerRadius", 0.5),
                          pipe_number(rStep, "OuterRadius", 1.0), count("Ntheta", 16),
                          count("Nr", 4), pipe_number(rStep, "Angle", 6.283185307179586),
                          triple("Center", zero, false), pipe_text(rStep, "CellType", "quad"),
                          order, max_cells, complete);
        } else if (shape == "lshape") {
            out = lshape(count("N", 4), pipe_number(rStep, "Size", 2.0),
                         triple("Center", zero, false), pipe_text(rStep, "CellType", "quad"), order,
                         max_cells, complete);
        } else if (shape == "plate_with_hole") {
            out =
                plate_with_hole(pipe_number(rStep, "Radius", 0.25), pipe_number(rStep, "Size", 1.0),
                                count("Nt", 8), count("Nr", 4), triple("Center", zero, false),
                                pipe_text(rStep, "CellType", "quad"), order, max_cells, complete);
        } else if (shape == "line") {
            out = line(count("N", 8), triple("Start", zero, false),
                       triple("End", {{1.0, 0.0, 0.0}}, false), order, max_cells, complete);
        } else if (shape == "circle") {
            out = circle(pipe_number(rStep, "Radius", 1.0), count("N", 16),
                         triple("Center", zero, false), order, max_cells, complete);
        } else if (shape == "helix") {
            out = helix(pipe_number(rStep, "Radius", 1.0), pipe_number(rStep, "Pitch", 1.0),
                        pipe_number(rStep, "Turns", 2.0), count("N", 32),
                        triple("Center", zero, false), order, max_cells, complete);
        } else if (shape == "sphere_points") {
            out = sphere_points(count("N", 100), pipe_number(rStep, "Radius", 1.0),
                                triple("Center", zero, false), max_cells);
        } else if (shape == "box_points") {
            out = box_points(
                count("N", 100), triple("Size", ones, false), triple("Origin", zero, false),
                static_cast<std::uint64_t>(pipe_number(rStep, "Seed", 0.0)), max_cells);
        } else if (shape == "tetra_sphere") {
            out = tetra_sphere(pipe_number(rStep, "Radius", 1.0), count("Subdivisions", 3),
                               triple("Center", zero, false), order, max_cells, complete);
        } else if (shape == "octa_sphere") {
            out = octa_sphere(pipe_number(rStep, "Radius", 1.0), count("Subdivisions", 2),
                              triple("Center", zero, false), order, max_cells, complete);
        } else if (shape == "cube_sphere") {
            out = cube_sphere(pipe_number(rStep, "Radius", 1.0), count("N", 4),
                              triple("Center", zero, false), pipe_text(rStep, "CellType", "quad"),
                              order, max_cells, complete);
        } else if (shape == "geo_sphere") {
            out = geo_sphere(pipe_number(rStep, "Radius", 1.0), count("N", 4),
                             triple("Center", zero, false), order, max_cells, complete);
        } else if (shape == "torus") {
            out = torus(pipe_number(rStep, "MajorRadius", 1.0),
                        pipe_number(rStep, "MinorRadius", 0.25), count("Nu", 32), count("Nv", 16),
                        triple("Center", zero, false), pipe_text(rStep, "CellType", "quad"), order,
                        max_cells, complete);
        } else if (shape == "moebius") {
            out = moebius(pipe_number(rStep, "Radius", 1.0), pipe_number(rStep, "Width", 0.5),
                          count("Nu", 32), count("Nv", 4), count("NumTwists", 1),
                          triple("Center", zero, false), pipe_text(rStep, "CellType", "quad"),
                          order, max_cells, complete);
        } else if (shape == "tube" || shape == "cone") {
            out = (shape == "tube" ? &tube : &cone)(
                pipe_number(rStep, "Radius", 1.0), pipe_number(rStep, "Height", 1.0),
                count("Ntheta", 16), count("Nz", 4), triple("Center", zero, false),
                pipe_text(rStep, "CellType", "quad"), order, max_cells, complete);
        } else if (shape == "capsule") {
            out = capsule(pipe_number(rStep, "Radius", 0.5), pipe_number(rStep, "Height", 1.0),
                          count("Ntheta", 16), count("Nz", 4), count("Ncap", 4),
                          triple("Center", zero, false), pipe_text(rStep, "CellType", "quad"),
                          order, max_cells, complete);
        } else if (shape == "box_surface") {
            const auto d = dims_of(3, 1);
            out = box_surface({{d[0], d[1], d[2]}}, triple("Size", ones, false),
                              triple("Origin", zero, false), pipe_text(rStep, "CellType", "quad"),
                              order, max_cells, complete);
        } else if (shape == "platonic") {
            out =
                platonic(pipe_text(rStep, "Name", "icosahedron"), pipe_number(rStep, "Radius", 1.0),
                         triple("Center", zero, false), max_cells);
        } else if (shape == "ball") {
            out = ball(pipe_number(rStep, "Radius", 1.0), count("N", 4),
                       triple("Center", zero, false), pipe_text(rStep, "CellType", "hexahedron"),
                       order, max_cells, complete);
        } else if (shape == "spherical_shell") {
            out = spherical_shell(pipe_number(rStep, "InnerRadius", 0.5),
                                  pipe_number(rStep, "OuterRadius", 1.0), count("N", 4),
                                  count("Nr", 2), pipe_number(rStep, "Ratio", 1.0),
                                  triple("Center", zero, false), order, max_cells, complete);
        } else if (shape == "pipe") {
            out =
                pipe(pipe_number(rStep, "InnerRadius", 0.5), pipe_number(rStep, "OuterRadius", 1.0),
                     pipe_number(rStep, "Height", 1.0), count("Ntheta", 16), count("Nr", 2),
                     count("Nz", 4), pipe_number(rStep, "Ratio", 1.0),
                     triple("Center", zero, false), order, max_cells, complete);
        } else if (shape == "fichera") {
            out = fichera(count("N", 2), pipe_number(rStep, "Size", 2.0),
                          triple("Center", zero, false), pipe_text(rStep, "CellType", "hexahedron"),
                          order, max_cells, complete);
        } else if (shape == "solid_torus") {
            out =
                solid_torus(pipe_number(rStep, "MajorRadius", 1.0),
                            pipe_number(rStep, "MinorRadius", 0.25), count("N", 4), count("Nu", 32),
                            triple("Center", zero, false), order, max_cells, complete);
        } else if (shape == "honeycomb") {
            const auto d = dims_of(2, 4);
            out = honeycomb({{d[0], d[1]}}, pipe_number(rStep, "Edge", 1.0),
                            triple("Origin", zero, true), max_cells);
        } else if (shape == "reference_cells") {
            out = reference_cells(pipe_svec(rStep, "Types"), pipe_flag(rStep, "Pairs", false));
        } else {
            throw std::invalid_argument(
                pipe_err(rStep,
                         "'Shape' must be one of rectangle, box, disk, uv_sphere, icosa_sphere, "
                         "cylinder, reference_triangle, ngon, annulus, lshape, plate_with_hole, "
                         "honeycomb, reference_cells, line, circle, helix, sphere_points, "
                         "box_points, tetra_sphere, octa_sphere, cube_sphere, geo_sphere, torus, "
                         "moebius, tube, cone, capsule, box_surface, platonic, ball, "
                         "spherical_shell, pipe, fichera, solid_torus, not '" +
                             shape + "'"));
        }
        std::size_t cells = 0;
        for (std::size_t b = 0; b < out.NumCellBlocks(); ++b)
            cells += out.Cells(b).NumCells();
        pipe_push_step(rReport, rStep,
                       {{"NumPoints", static_cast<double>(out.NumPoints())},
                        {"NumCells", static_cast<double>(cells)}});
        return out;
    }

    if (op == "Voxelize") {
        // A regular grid around the mesh. Unlike every other step this one does
        // not transform its input's geometry -- it replaces it -- which is
        // exactly why it is useful as a pipeline step: read a skin, voxelize it,
        // write a grid.
        VoxelOptions opts;
        const std::vector<std::int64_t> resolution = pipe_ivec(rStep, "Resolution");
        if (resolution.size() == 3)
            opts.mResolution =
                std::array<std::int64_t, 3>{{resolution[0], resolution[1], resolution[2]}};
        else if (resolution.size() == 2)  // 2-D pixels, as `[nx, ny, 0]` is
            opts.mResolution = std::array<std::int64_t, 3>{{resolution[0], resolution[1], 0}};
        if (pipe_find(rStep, "CellSize") != nullptr)
            opts.mCellSize = pipe_number(rStep, "CellSize", 0.0);
        const std::vector<double> bounds = pipe_dvec(rStep, "Bounds");
        if (bounds.size() == 6)
            opts.mBounds = std::array<double, 6>{
                {bounds[0], bounds[1], bounds[2], bounds[3], bounds[4], bounds[5]}};
        opts.mPadding = pipe_number(rStep, "Padding", 0.0);
        opts.mPaddingRelative = pipe_number(rStep, "PaddingRelative", 0.0);
        opts.mFill = voxel_fill_from_name(pipe_text(rStep, "Fill", "all"));
        opts.mAttachOccupancy = pipe_flag(rStep, "AttachOccupancy", false);
        opts.mMaxCells = static_cast<std::int64_t>(pipe_number(rStep, "MaxCells", 20000000.0));
        opts.mDistance.mSign = sdf_sign_from_name(pipe_text(rStep, "Sign", "pseudonormal"));
        opts.mPlane = detail::planar_plane_from_name(pipe_text(rStep, "Plane", "auto"));
        VoxelResult r = voxelize(mesh, opts);
        pipe_push_step(rReport, rStep, {{"NumOccupied", static_cast<double>(r.mNumOccupied)}});
        return std::move(r.mMesh);
    }

    if (op == "OctreeMesh") {
        // A volume mesh of the skin's inside: it replaces its input's geometry.
        OctreeMeshOptions opts;
        opts.mOutput = octree_mesh_output_from_name(pipe_text(rStep, "Output", "tet"));
        opts.mMinSize = pipe_number(rStep, "MinSize", 0.0);
        opts.mMaxSize = pipe_number(rStep, "MaxSize", 0.0);
        opts.mMaxLevel = static_cast<std::int64_t>(pipe_number(rStep, "MaxLevel", -1.0));
        const std::vector<double> bounds = pipe_dvec(rStep, "Bounds");
        if (bounds.size() == 6)
            opts.mBounds = std::array<double, 6>{
                {bounds[0], bounds[1], bounds[2], bounds[3], bounds[4], bounds[5]}};
        opts.mPadding = pipe_number(rStep, "Padding", 0.0);
        opts.mPaddingRelative = pipe_number(rStep, "PaddingRelative", 0.1);
        opts.mCurvatureAngle = pipe_number(rStep, "CurvatureAngle", 15.0);
        opts.mFeatureAngle = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mCornerAngle = pipe_number(rStep, "CornerAngle", 30.0);
        opts.mFeatureSize = pipe_number(rStep, "FeatureSize", 0.0);
        opts.mGapCells = pipe_number(rStep, "GapCells", 2.0);
        opts.mGapOutside = pipe_flag(rStep, "GapOutside", false);
        opts.mSizeArray = pipe_text(rStep, "SizeArray", "");
        opts.mSurfaceRegion = pipe_text(rStep, "SurfaceRegion", "");
        opts.mGradingLayers = static_cast<std::int64_t>(pipe_number(rStep, "GradingLayers", 1.0));
        opts.mSkinGrading =
            octree_mesh_skin_grading_from_name(pipe_text(rStep, "SkinGrading", "graded"));
        opts.mSurfaceSize = pipe_number(rStep, "SurfaceSize", 0.0);
        opts.mWindingThreshold = pipe_number(rStep, "WindingThreshold", 0.5);
        opts.mWindingBeta = pipe_number(rStep, "WindingBeta", 2.0);
        opts.mConformity =
            octree_mesh_conformity_from_name(pipe_text(rStep, "Conformity", "stuffing"));
        opts.mAlphaLong = pipe_number(rStep, "AlphaLong", 0.24799);
        opts.mAlphaShort = pipe_number(rStep, "AlphaShort", 0.40173);
        opts.mPreserveFeatures = pipe_flag(rStep, "PreserveFeatures", true);
        opts.mFitIterations = static_cast<std::int64_t>(pipe_number(rStep, "FitIterations", 5.0));
        opts.mDihedralFloorGuard = pipe_flag(rStep, "DihedralFloorGuard", true);
        opts.mFill = octree_mesh_fill_from_name(pipe_text(rStep, "Fill", "inside"));
        opts.mKeepOutside = pipe_flag(rStep, "KeepOutside", false);
        opts.mAttachDistance = pipe_flag(rStep, "AttachDistance", true);
        opts.mAttachQuality = pipe_flag(rStep, "AttachQuality", false);
        opts.mPillow = pipe_flag(rStep, "Pillow", true);
        opts.mHexGrading =
            octree_mesh_hex_grading_from_name(pipe_text(rStep, "HexGrading", "uniform"));
        opts.mUntangleIterations =
            static_cast<std::int64_t>(pipe_number(rStep, "UntangleIterations", 50.0));
        opts.mMaxCells = static_cast<std::int64_t>(pipe_number(rStep, "MaxCells", 20000000.0));
        opts.mMaxTets = static_cast<std::int64_t>(pipe_number(rStep, "MaxTets", 100000000.0));
        opts.mVolumeFix = pipe_flag(rStep, "VolumeFix", true);
        opts.mZeroVolumeFactor = pipe_number(rStep, "ZeroVolumeFactor", 1.0e-6);
        opts.mCapFlatness = pipe_number(rStep, "CapFlatness", 0.01);
        opts.mCrossingMargin = pipe_number(rStep, "CrossingMargin", 0.01);
        opts.mCrossingGap = pipe_number(rStep, "CrossingGap", 0.05);
        opts.mPostAdapt = pipe_flag(rStep, "PostAdapt", false);
        opts.mAdapt.mHmin = pipe_number(rStep, "AdaptHmin", 0.0);
        opts.mAdapt.mHmax = pipe_number(rStep, "AdaptHmax", 0.0);
        opts.mAdapt.mHgrad = pipe_number(rStep, "AdaptHgrad", 1.3);
        opts.mAdapt.mHausd = pipe_number(rStep, "AdaptHausd", 0.0);
        opts.mAdapt.mMaxIterations =
            static_cast<int>(pipe_number(rStep, "AdaptMaxIterations", 10.0));
        opts.mAdapt.mPreserveBoundary = pipe_flag(rStep, "AdaptPreserveBoundary", false);
        opts.mAdapt.mBoundarySizing = adapt_volume_boundary_sizing_from_name(
            pipe_text(rStep, "AdaptBoundarySizing", "input"));
        OctreeMeshResult r = octree_mesh(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumLeaves", static_cast<double>(r.mNumLeaves)},
                        {"NumCells", static_cast<double>(r.mNumCells)},
                        {"NumInside", static_cast<double>(r.mNumInside)},
                        {"NumSurrogateFaces", static_cast<double>(r.mNumSurrogateFaces)},
                        {"NumHanging", static_cast<double>(r.mNumHanging)},
                        {"NumInverted", static_cast<double>(r.mNumInverted)},
                        {"MinDihedral", r.mMinDihedral},
                        {"MinScaledJacobian", r.mMinScaledJacobian}});
        return std::move(r.mMesh);
    }
    if (op == "Octree") {
        // Voxelize's adaptive sibling: it likewise replaces its input's geometry.
        OctreeOptions opts;
        const std::vector<std::int64_t> roots = pipe_ivec(rStep, "RootCells");
        if (roots.size() == 3)
            opts.mRootCells = std::array<std::int64_t, 3>{{roots[0], roots[1], roots[2]}};
        opts.mMinLevel = static_cast<std::int64_t>(pipe_number(rStep, "MinLevel", 0.0));
        opts.mMaxLevel = static_cast<std::int64_t>(pipe_number(rStep, "MaxLevel", 4.0));
        const std::vector<double> bounds = pipe_dvec(rStep, "Bounds");
        if (bounds.size() == 6)
            opts.mBounds = std::array<double, 6>{
                {bounds[0], bounds[1], bounds[2], bounds[3], bounds[4], bounds[5]}};
        opts.mPadding = pipe_number(rStep, "Padding", 0.0);
        opts.mPaddingRelative = pipe_number(rStep, "PaddingRelative", 0.0);
        opts.mDimension = static_cast<std::int64_t>(pipe_number(rStep, "Dimension", 0.0));
        opts.mSampleDistance = pipe_number(rStep, "SampleDistance", 0.0);
        opts.mBalance = octree_balance_from_name(pipe_text(rStep, "Balance", "face"));
        opts.mFill = voxel_fill_from_name(pipe_text(rStep, "Fill", "all"));
        opts.mAttachDistance = pipe_flag(rStep, "AttachDistance", false);
        opts.mEvenOdd = pipe_flag(rStep, "EvenOdd", false);
        opts.mMaxCells = static_cast<std::int64_t>(pipe_number(rStep, "MaxCells", 20000000.0));
        opts.mDistance.mSign = sdf_sign_from_name(pipe_text(rStep, "Sign", "pseudonormal"));
        opts.mTransition = octree_transition_from_name(pipe_text(rStep, "Transition", "hanging"));
        opts.mSnap = pipe_flag(rStep, "Snap", false);
        opts.mSurfaceLevel = static_cast<std::int64_t>(pipe_number(rStep, "SurfaceLevel", -1.0));
        opts.mCurvatureThreshold = pipe_number(rStep, "CurvatureThreshold", 0.0);
        opts.mFeatureAngle = pipe_number(rStep, "FeatureAngle", 0.0);
        opts.mSizeArray = pipe_text(rStep, "SizeArray", "");
        opts.mPlane = detail::planar_plane_from_name(pipe_text(rStep, "Plane", "auto"));
        OctreeResult r = octree(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumLeaves", static_cast<double>(r.mNumLeaves)},
                        {"NumHanging", static_cast<double>(r.mNumHanging)},
                        {"NumSnapped", static_cast<double>(r.mNumSnapped)},
                        {"NumRefused", static_cast<double>(r.mNumRefused)}});
        return std::move(r.mMesh);
    }

    if (op == "ComputeSdf") {
        // Voxelize's sibling: it likewise REPLACES the input's geometry, taking
        // a surface in and handing a filled grid back, which is exactly the
        // shape a single-mesh chain wants.
        SdfOptions opts;
        opts.mStructure = sdf_structure_from_name(pipe_text(rStep, "Structure", "voxel"));
        const std::vector<std::int64_t> resolution = pipe_ivec(rStep, "Resolution");
        if (resolution.size() == 3)
            opts.mResolution =
                std::array<std::int64_t, 3>{{resolution[0], resolution[1], resolution[2]}};
        if (pipe_find(rStep, "CellSize") != nullptr)
            opts.mCellSize = pipe_number(rStep, "CellSize", 0.0);
        const std::vector<double> bounds = pipe_dvec(rStep, "Bounds");
        if (bounds.size() == 6)
            opts.mBounds = std::array<double, 6>{
                {bounds[0], bounds[1], bounds[2], bounds[3], bounds[4], bounds[5]}};
        opts.mPadding = pipe_number(rStep, "Padding", 0.0);
        opts.mPaddingRelative = pipe_number(rStep, "PaddingRelative", 0.1);
        opts.mRootResolution = static_cast<std::int64_t>(pipe_number(rStep, "RootResolution", 8.0));
        opts.mMaxDepth = static_cast<std::int64_t>(pipe_number(rStep, "MaxDepth", 4.0));
        opts.mBandCells = pipe_number(rStep, "BandCells", 1.0);
        opts.mRecordLevels = pipe_flag(rStep, "RecordLevels", true);
        opts.mMaxCells = static_cast<std::int64_t>(pipe_number(rStep, "MaxCells", 20000000.0));
        opts.mDistance.mSign = sdf_sign_from_name(pipe_text(rStep, "Sign", "pseudonormal"));
        opts.mDistance.mLocation = sdf_location_from_name(pipe_text(rStep, "Location", "corner"));
        opts.mDistance.mBand = pipe_number(rStep, "Band", 0.0);
        SdfResult r = compute_sdf(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"MaxDepth", static_cast<double>(r.mMaxDepth)},
                        {"NumBanded", static_cast<double>(r.mNumBanded)}});
        return std::move(r.mMesh);
    }

    if (op == "Isosurface") {
        // The level set of a scalar point_data field -- slice's data-driven
        // sibling, a surface one topological dimension lower.
        IsosurfaceOptions opts;
        opts.mArrayName = pipe_text(rStep, "Array", "");
        opts.mIsovalues = pipe_dvec(rStep, "Isovalues");
        if (opts.mIsovalues.empty())
            opts.mIsovalues.push_back(pipe_number(rStep, "Isovalue", 0.0));
        const int comp = static_cast<int>(pipe_number(rStep, "Component", -1.0));
        if (comp >= 0)
            opts.mComponent = comp;
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        Mesh contour = isosurface(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"ContourCells", static_cast<double>(pipe_total_cells(contour))}});
        if (pipe_total_cells(contour) == 0)
            rReport.mWarnings.push_back(
                "the contour is empty; the isovalue lies outside the field's range");
        return contour;
    }
    if (op == "Transform")
        return pipe_apply_transform(std::move(mesh), rStep, rReport);
    if (op == "ConvertCells") {
        ConvertCellsOptions opts;
        opts.mMode = convert_cells_mode_from_name(pipe_text(rStep, "Mode", ""));
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        const int order = static_cast<int>(pipe_number(rStep, "Order", 0));
        opts.mOrder = order > 0 ? order : (opts.mMode == ConvertCellsMode::Reduce ? 1 : 2);
        opts.mFull = pipe_flag(rStep, "Full", false);
        auto result = convert_cells(mesh, opts);
        pipe_push_step(rReport, rStep);
        return std::move(result.mMesh);
    }
    if (op == "SubdivideSurface") {
        SubdivideSurfaceOptions opts;
        opts.mScheme = subdivision_scheme_from_name(pipe_text(rStep, "Scheme", "loop"));
        opts.mLevels = static_cast<int>(pipe_number(rStep, "Levels", 1));
        opts.mCreaseAngle = pipe_number(rStep, "CreaseAngle", 60.0);
        opts.mPreserveBoundary = pipe_flag(rStep, "PreserveBoundary", true);
        opts.mInterpolatePointData = pipe_flag(rStep, "InterpolatePointData", true);
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        SubdivideSurfaceResult sr = subdivide_surface(mesh, opts);
        for (const std::string& r_w : sr.mWarnings)
            rReport.mWarnings.push_back("subdivide_surface: " + r_w);
        pipe_push_step(rReport, rStep,
                       {{"NumCreaseEdges", static_cast<double>(sr.mNumCreaseEdges)},
                        {"NumBoundaryEdges", static_cast<double>(sr.mNumBoundaryEdges)}});
        return std::move(sr.mMesh);
    }
    if (op == "ConvertUnits") {
        ConvertUnitsOptions opts;
        opts.mSystem = pipe_text(rStep, "System", "SI");
        opts.mStrict = pipe_flag(rStep, "Strict", true);
        ConvertUnitsResult ur = convert_units(mesh, opts);
        for (const std::string& r_w : ur.mWarnings)
            rReport.mWarnings.push_back("convert_units: " + r_w);
        pipe_push_step(rReport, rStep,
                       {{"NumArraysConverted", static_cast<double>(ur.mNumArraysConverted)}});
        return std::move(ur.mMesh);
    }
    if (op == "Subdivide") {
        SubdivideOptions opts;
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        auto result = subdivide(mesh, opts);
        pipe_push_step(rReport, rStep);
        return std::move(result.mMesh);
    }
    if (op == "Tessellate") {
        TessellateOptions opts;
        opts.mLevels = static_cast<std::int64_t>(pipe_number(rStep, "Levels", 2.0));
        opts.mCurved = pipe_flag(rStep, "Curved", true);
        opts.mFields = pipe_flag(rStep, "Fields", true);
        opts.mRecordStencil = pipe_flag(rStep, "RecordStencil", false);
        TessellateResult tr = tessellate(mesh, opts);
        pipe_push_step(
            rReport, rStep,
            {{"NumCurvedSourceCells", static_cast<double>(tr.mNumCurvedSourceCells)},
             {"NumPassThroughSourceCells", static_cast<double>(tr.mNumPassThroughSourceCells)},
             {"NumPoints", static_cast<double>(tr.mNumPoints)},
             {"NumCells", static_cast<double>(tr.mNumCells)},
             {"NumFacetsWithBadCount", static_cast<double>(tr.mNumFacetsWithBadCount)}});
        return std::move(tr.mMesh);
    }
    if (op == "Agglomerate") {
        AgglomerateOptions opts;
        opts.mTargetGroupSize =
            static_cast<std::size_t>(pipe_number(rStep, "TargetGroupSize", 8.0));
        opts.mMergeCoplanarFaces = pipe_flag(rStep, "MergeCoplanarFaces", false);
        opts.mCoplanarAngleDeg = pipe_number(rStep, "CoplanarAngle", 1.0);
        opts.mMinSphericity = pipe_number(rStep, "MinSphericity", 0.0);
        auto result = agglomerate(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumFacesMerged", static_cast<double>(result.mNumFacesMerged)},
                        {"NumRejected", static_cast<double>(result.mNumRejected)}});
        return std::move(result.mMesh);
    }
    if (op == "TetToPoly") {
        TetToPolyOptions opts;
        opts.mFeatureAngleDeg = pipe_number(rStep, "FeatureAngle", 1.0);
        opts.mPointDataToCellData = pipe_flag(rStep, "PointDataToCellData", false);
        opts.mRecordVertexIds = pipe_flag(rStep, "RecordVertexIds", false);
        auto result = tet_to_poly(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumNewPoints", static_cast<double>(result.mNumNewPoints)},
                        {"NumBoundaryFaces", static_cast<double>(result.mNumBoundaryFaces)},
                        {"NumSplitVertices", static_cast<double>(result.mNumSplitVertices)}});
        return std::move(result.mMesh);
    }
    if (op == "PolyToTet") {
        PolyToTetOptions opts;
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        auto result = poly_to_tet(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumExactTets", static_cast<double>(result.mNumExactTets)},
                        {"NumFannedCells", static_cast<double>(result.mNumFannedCells)}});
        return std::move(result.mMesh);
    }
    if (op == "Crop") {
        const CropMode mode =
            pipe_text(rStep, "Mode", "all") == "any" ? CropMode::Any : CropMode::All;
        const bool record = pipe_flag(rStep, "RecordIds", false);
        const bool has_bbox = pipe_find(rStep, "Bbox") != nullptr;
        const bool has_plane = pipe_find(rStep, "Point") || pipe_find(rStep, "Normal");
        const bool has_where = pipe_find(rStep, "Where") != nullptr;
        if (static_cast<int>(has_bbox) + static_cast<int>(has_plane) +
                static_cast<int>(has_where) !=
            1)
            throw std::invalid_argument(
                pipe_err(rStep, "give one of 'Bbox', 'Point'+'Normal' or 'Where'"));
        if (has_where && pipe_find(rStep, "Mode") != nullptr)
            throw std::invalid_argument(
                pipe_err(rStep,
                         "'Mode' applies to 'Bbox' and 'Point'+'Normal', which test "
                         "points; a 'Where' predicate is already one value per cell "
                         "and has nothing to reduce"));
        CropResult result = [&] {
            if (has_where)
                return crop_predicate(mesh, pipe_text(rStep, "Where", ""),
                                      refine_compare_from_name(pipe_text(rStep, "Compare", "<")),
                                      pipe_number(rStep, "Value", 0.0), record);
            if (has_bbox) {
                std::vector<double> b = pipe_dvec(rStep, "Bbox");
                if (b.size() != 6)
                    throw std::invalid_argument(
                        pipe_err(rStep, "'Bbox' must be [xmin, ymin, zmin, xmax, ymax, zmax]"));
                const double lo[3] = {b[0], b[1], b[2]};
                const double hi[3] = {b[3], b[4], b[5]};
                return crop_bbox(mesh, lo, hi, mode, record);
            }
            double point[3];
            double normal[3];
            pipe_vec3(rStep, "Point", point);
            pipe_vec3(rStep, "Normal", normal);
            return crop_halfspace(mesh, point, normal, mode, record);
        }();
        pipe_push_step(rReport, rStep,
                       {{"CellsKept", static_cast<double>(pipe_total_cells(result.mMesh))}});
        return std::move(result.mMesh);
    }
    if (op == "ExtractSurface") {
        Mesh out = extract_surface(mesh, pipe_flag(rStep, "RecordParentIds", false));
        pipe_push_step(rReport, rStep);
        return out;
    }
    if (op == "ExtractSkin") {
        Mesh out = extract_skin(mesh, pipe_flag(rStep, "Linearize", false));
        pipe_push_step(rReport, rStep);
        return out;
    }
    if (op == "Reorder") {
        auto result = reorder(mesh, reorder_method_from_name(pipe_text(rStep, "Method", "")));
        pipe_push_step(rReport, rStep);
        return std::move(result.mMesh);
    }
    if (op == "DataDrop" || op == "DataKeep" || op == "DataRename")
        return pipe_apply_data_manage(std::move(mesh), rStep, rReport);
    if (op == "SetsToData" || op == "DataToSets") {
        const auto location = data_location_from_name(pipe_text(rStep, "Location", "cell"));
        Mesh out;
        if (op == "SetsToData") {
            std::optional<std::string> name;
            if (pipe_find(rStep, "Name"))
                name = pipe_text(rStep, "Name", "");
            out = sets_to_data(mesh, location, name, pipe_text(rStep, "Join", "-"),
                               pipe_svec(rStep, "Order"));
        } else {
            if (!pipe_find(rStep, "Key"))
                throw std::invalid_argument(pipe_err(rStep, "'DataToSets' requires 'Key'"));
            out = data_to_sets(mesh, location, pipe_text(rStep, "Key", ""));
        }
        pipe_push_step(rReport, rStep);
        return out;
    }
    if (op == "DataCalc") {
        const std::string spec = pipe_text(rStep, "Expr", "");
        // "NAME = EXPR" splits on the FIRST '=' (the CLI's documented rule):
        // the expression side may itself contain none, and the name side may
        // carry any character but '='.
        const std::size_t pos = spec.find('=');
        if (pos == std::string::npos)
            throw std::invalid_argument(pipe_err(rStep, "'Expr' must be 'NAME = EXPRESSION'"));
        DataCalcOptions opts;
        opts.output = pipe_trim(spec.substr(0, pos));
        opts.location = data_location_from_name(pipe_text(rStep, "Location", "point"));
        opts.overwrite = pipe_flag(rStep, "Overwrite", false);
        if (opts.output.empty())
            throw std::invalid_argument(pipe_err(rStep, "'Expr' has an empty output name"));
        Mesh out = data_calc(mesh, pipe_trim(spec.substr(pos + 1)), opts);
        pipe_push_step(rReport, rStep);
        return out;
    }
    if (op == "DataCondition") {
        DataConditionOptions opts;
        opts.mode = condition_mode_from_name(pipe_text(rStep, "Mode", ""));
        opts.location = data_location_from_name(pipe_text(rStep, "Location", "point"));
        opts.names = pipe_svec(rStep, "Names");
        opts.scope = condition_scope_from_name(pipe_text(rStep, "Scope", ""));
        opts.lo = pipe_number(rStep, "Lo", 0.0);
        opts.hi = pipe_number(rStep, "Hi", 1.0);
        opts.nan_policy = nan_policy_from_name(pipe_text(rStep, "NanPolicy", ""));
        opts.nan_replacement = pipe_number(rStep, "NanReplacement", 0.0);
        opts.suffix = pipe_text(rStep, "Suffix", "");
        Mesh out = data_condition(mesh, opts);
        pipe_push_step(rReport, rStep);
        return out;
    }
    if (op == "TensorInvariants") {
        TensorInvariantsOptions opts;
        opts.location = data_location_from_name(pipe_text(rStep, "Location", "point"));
        opts.names = pipe_svec(rStep, "Names");
        const std::string outputs_str = pipe_text(rStep, "Outputs", "");
        opts.outputs =
            outputs_str.empty() ? TensorInvariant::All : tensor_invariant_from_name(outputs_str);
        opts.prefix = pipe_text(rStep, "Prefix", "");
        opts.suffix = pipe_text(rStep, "Suffix", "");
        opts.overwrite = pipe_flag(rStep, "Overwrite", true);
        Mesh out = tensor_invariants(mesh, opts);
        pipe_push_step(rReport, rStep);
        return out;
    }
    if (op == "ToCell" || op == "ToPoint") {
        DataAverageOptions opts;
        opts.names = pipe_svec(rStep, "Names");
        Mesh out;
        if (op == "ToCell") {
            out = point_data_to_cell_data(mesh, opts);
        } else {
            opts.weight = cell_point_weight_from_name(pipe_text(rStep, "Weight", ""));
            out = cell_data_to_point_data(mesh, opts);
        }
        pipe_push_step(rReport, rStep);
        return out;
    }

    // validate_pipeline_step() rejects unknown ops with a better message; this
    // is the backstop for a caller that skipped validation.
    if (const char* hint = pipe_excluded_hint(op))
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
        table.push_back(
            {r_spec.mName, std::vector<std::string>(r_spec.mKeys.begin(), r_spec.mKeys.end())});
    for (const auto& [extra_op, extra_keys] : detail::pipe_v2_extra_keys())
        for (auto& [op, keys] : table)
            if (op == extra_op)
                keys.insert(keys.end(), extra_keys.begin(), extra_keys.end());
    return table;
}

namespace {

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
                       std::vector<std::pair<std::string, Mesh>>& rPieces, bool Part) {
    std::vector<std::string> paths;
    std::unordered_set<std::string> unique, inputs{pipe_normal_path(rPipeline.mInput.mPath)};
    for (const auto& step : rPipeline.mSteps)
        if (step.mOp == "Merge" || step.mOp == "Interpolate" || step.mOp == "UndoGreen" ||
            step.mOp == "MeshBoolean")
            for (const auto& path : pipe_svec(step, "Inputs"))
                inputs.insert(pipe_normal_path(path));
    for (const auto& [key, mesh] : rPieces) {
        (void)mesh;
        const auto path = pipe_piece_path(rPipeline.mOutput.mPath, key, Part);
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
    for (std::size_t i = 0; i < paths.size(); ++i)
        registry_write_ex(paths[i], rPieces[i].second, rPipeline.mOutput.mFormat,
                          rPipeline.mOutput.mOptions);
}

}  // namespace

PipelineReport run_pipeline(const Pipeline& rPipeline) {
    if (rPipeline.mVersion != 1 && rPipeline.mVersion != 2)
        throw std::invalid_argument("meshio++: pipeline: unsupported Version " +
                                    std::to_string(rPipeline.mVersion) +
                                    " (this build knows 1 and 2)");
    const bool generated = !rPipeline.mSteps.empty() && rPipeline.mSteps[0].mOp == "Generate" &&
                           rPipeline.mInput.mPath.empty();
    if (rPipeline.mInput.mPath.empty() && !generated)
        throw std::invalid_argument("meshio++: pipeline: Input.Path is required");
    if (rPipeline.mOutput.mPath.empty())
        throw std::invalid_argument("meshio++: pipeline: Output.Path is required");

    // Validate the whole chain before the (possibly expensive) read: a typo in
    // step 7 must not cost reading a 10 GB mesh first.
    const bool fanout = rPipeline.mOutput.mPath.find("{key}") != std::string::npos ||
                        rPipeline.mOutput.mPath.find("{part}") != std::string::npos;
    if (rPipeline.mVersion == 2 && !fanout &&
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
            pipe_validate_v2(step);
        wants_model = wants_model || pipe_is_model_step(step.mOp) ||
                      (step.mOp == "ProjectToCad" && !pipe_find(step, "Model"));
        if (step.mOp == "Split" && (!fanout || i + 1 != rPipeline.mSteps.size()))
            throw std::invalid_argument(
                "meshio++: pipeline: Split must be terminal and requires Output.Pattern with "
                "{key}");
        if (step.mOp == "Partition" && !fanout &&
            (pipe_find(step, "RecordIds") || pipe_find(step, "GhostLayers")))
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
    if (!generated)
        mesh = wants_model ? pipe_read_with_model(rPipeline.mInput.mPath, rfmt,
                                                  rPipeline.mInput.mOptions, model)
                           : registry_read(rPipeline.mInput.mPath, rfmt, rPipeline.mInput.mOptions);
    for (std::size_t i = 0; i < rPipeline.mSteps.size(); ++i) {
        const auto& step = rPipeline.mSteps[i];
        if (fanout && i + 1 == rPipeline.mSteps.size()) {
            std::vector<std::pair<std::string, Mesh>> pieces;
            if (step.mOp == "Split") {
                auto result = split(mesh, split_by_from_name(pipe_text(step, "By", "type")),
                                    pipe_text(step, "Tag", ""));
                for (auto& piece : result.mPieces)
                    pieces.emplace_back(piece.mKey, std::move(piece.mMesh));
            } else {
                PartitionOptions options;
                options.mNParts = static_cast<int>(pipe_number(step, "Nparts", 2));
                options.mMethod = partition_method_from_name(pipe_text(step, "Method", "auto"));
                options.mMode = partition_mode_from_name(pipe_text(step, "Mode", "eco"));
                options.mImbalance = pipe_number(step, "Imbalance", 0.03);
                options.mSeed = static_cast<int>(pipe_number(step, "Seed", 0));
                options.mWeightsKey = pipe_text(step, "WeightsKey", "");
                options.mRecordIds = pipe_flag(step, "RecordIds", false);
                options.mGhostLayers = static_cast<int>(pipe_number(step, "GhostLayers", 0));
                auto result = partition(mesh, options);
                for (auto& piece : result.mPieces)
                    pieces.emplace_back(std::to_string(piece.mPartId), std::move(piece.mMesh));
            }
            pipe_push_step(report, step, {{"NumPieces", static_cast<double>(pieces.size())}});
            pipe_write_pieces(rPipeline, pieces, step.mOp == "Partition");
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
                   rOp == "EstimateError" || rOp == "ErrorSize" || rOp == "SurfaceDistance" ||
                   rOp == "Deviation" || rOp == "Thickness" || rOp == "ComputeCurvature" ||
                   rOp == "ComputeNormals" || rOp == "ComputePointNormals" ||
                   rOp == "CriticalPoints" || rOp == "Eigenmodes" || rOp == "SpectralDescriptors";
        };
        if (!pipe_preserves_structured(step.mOp)) {
            std::vector<std::string> drop_keys;
            for (const std::string& fn : mesh.FieldDataNames())
                if (fn.rfind("meshio:structured:", 0) == 0 || fn == "plot3d:dims")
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

// --------------------------------------------------------------------------
// JSON front-end. Everything below is a thin, strict mapping from a
// settings.json document onto the typed model above; the vendored
// nlohmann/json never appears outside this section (or this file).
// --------------------------------------------------------------------------

bool pipeline_has_json() noexcept {
#ifdef MESHIOPLUSPLUS_HAS_JSON
    return true;
#else
    return false;
#endif
}

#ifndef MESHIOPLUSPLUS_HAS_JSON

namespace {
[[noreturn]] void pipe_no_json() {
    throw std::runtime_error(
        "meshio++: pipeline: this build has no JSON parser; rebuild with "
        "-DMESHIOPLUSPLUS_WITH_JSON=ON (after `git submodule update --init "
        "src/cpp/third_party/json`)");
}
}  // namespace

Pipeline parse_pipeline_json(const std::string&) {
    pipe_no_json();
}
Pipeline parse_pipeline_file(const std::string&) {
    pipe_no_json();
}
PipelineReport run_pipeline_json(const std::string&) {
    pipe_no_json();
}
PipelineReport run_pipeline_file(const std::string&) {
    pipe_no_json();
}

std::string pipeline_report_json(const PipelineReport&) {
    pipe_no_json();
}

// The sequence document shares this parser, and therefore this guard: the
// typed sequence driver in operations/sequence.cpp compiles either way, but a
// settings document cannot be read without a JSON parser.
SequencePipeline parse_sequence_json(const std::string&) {
    pipe_no_json();
}
SequencePipeline parse_sequence_file(const std::string&) {
    pipe_no_json();
}
PipelineReport run_sequence_json(const std::string&) {
    pipe_no_json();
}
PipelineReport run_sequence_file(const std::string&) {
    pipe_no_json();
}

#else  // MESHIOPLUSPLUS_HAS_JSON

std::string pipeline_report_json(const PipelineReport& rReport) {
    auto steps = nlohmann::json::array();
    for (const auto& entry : rReport.mSteps) {
        nlohmann::json step = {{"op", entry.mOp}};
        for (const auto& [name, value] : entry.mCounters)
            step[name] = std::isfinite(value) ? nlohmann::json(value) : nlohmann::json(nullptr);
        steps.push_back(std::move(step));
    }
    return nlohmann::json{{"steps", std::move(steps)}, {"warnings", rReport.mWarnings}}.dump();
}

namespace {

using pipe_json = nlohmann::json;

[[noreturn]] void pipe_schema_error(const std::string& rWhat) {
    throw std::invalid_argument("meshio++: pipeline: " + rWhat);
}

/// Strict object-key check: every present key must be in `rAllowed`.
void pipe_check_keys(const pipe_json& rObject, const char* pWhere,
                     std::initializer_list<const char*> rAllowed) {
    for (const auto& item : rObject.items()) {
        const bool known = std::any_of(rAllowed.begin(), rAllowed.end(),
                                       [&](const char* k) { return item.key() == k; });
        if (!known) {
            std::string keys;
            for (const char* k : rAllowed) {
                if (!keys.empty())
                    keys += ", ";
                keys += k;
            }
            pipe_schema_error("unknown key '" + item.key() + "' in " + pWhere + " (known: " + keys +
                              ")");
        }
    }
}

const pipe_json* pipe_get(const pipe_json& rObject, const char* pKey) {
    auto it = rObject.find(pKey);
    return it == rObject.end() ? nullptr : &*it;
}

std::string pipe_get_string(const pipe_json& rObject, const char* pKey, const char* pWhere,
                            bool required = false) {
    const pipe_json* v = pipe_get(rObject, pKey);
    if (!v) {
        if (required)
            pipe_schema_error(std::string(pWhere) + "." + pKey + " is required");
        return "";
    }
    if (!v->is_string())
        pipe_schema_error(std::string(pWhere) + "." + pKey + " must be a string");
    return v->get<std::string>();
}

bool pipe_get_bool(const pipe_json& rObject, const char* pKey, const char* pWhere, bool fallback) {
    const pipe_json* v = pipe_get(rObject, pKey);
    if (!v)
        return fallback;
    if (!v->is_boolean())
        pipe_schema_error(std::string(pWhere) + "." + pKey + " must be a boolean");
    return v->get<bool>();
}

/// One step-parameter value. Arrays must be homogeneous; nested objects have
/// no place in the flat step vocabulary.
PipelineValue pipe_value_from_json(const pipe_json& rValue, const std::string& rContext) {
    if (rValue.is_boolean())
        return rValue.get<bool>();
    if (rValue.is_number_integer() || rValue.is_number_unsigned())
        return rValue.get<std::int64_t>();
    if (rValue.is_number_float())
        return rValue.get<double>();
    if (rValue.is_string())
        return rValue.get<std::string>();
    if (rValue.is_array()) {
        bool all_int = true, all_num = true, all_str = true;
        for (const auto& e : rValue) {
            all_int = all_int && (e.is_number_integer() || e.is_number_unsigned());
            all_num = all_num && e.is_number();
            all_str = all_str && e.is_string();
        }
        // An empty array carries no element type; the typed getters accept any
        // empty vector alternative as "empty of my type".
        if (rValue.empty())
            return std::vector<std::string>{};
        if (all_int)
            return rValue.get<std::vector<std::int64_t>>();
        if (all_num)
            return rValue.get<std::vector<double>>();
        if (all_str)
            return rValue.get<std::vector<std::string>>();
        pipe_schema_error(rContext + " must be a homogeneous array of numbers or strings");
    }
    pipe_schema_error(rContext +
                      " has an unsupported value type (objects and null are "
                      "not step parameters)");
}

/// A parsed document, plus whether it used any of the sequence-only keys.
///
/// There is ONE parser: it always builds a `SequencePipeline`, and
/// `parse_pipeline_json` projects that down to the single-file `Pipeline`,
/// refusing by name if a sequence key was present. Two parsers would drift on
/// the shared two thirds (Version/Operations/Output), and a
/// `parse_pipeline_json` that merely *ignored* `Mode` would silently truncate a
/// transient run to its first step -- exactly the failure this feature exists
/// to prevent.
struct PipeDocument {
    SequencePipeline mSeq;
    bool mSequenceKeys = false;
};

SequenceInput pipe_sequence_input_from_json(const pipe_json& rInput, bool& rSequenceKeys) {
    if (!rInput.is_object())
        pipe_schema_error("Input must be an object");
    pipe_check_keys(rInput, "Input",
                    {"Path", "Format", "Options", "Pattern", "Paths", "Times", "TimeFrom"});
    SequenceInput input;

    const pipe_json* path = pipe_get(rInput, "Path");
    const pipe_json* pattern = pipe_get(rInput, "Pattern");
    const pipe_json* paths = pipe_get(rInput, "Paths");
    const int given = (path ? 1 : 0) + (pattern ? 1 : 0) + (paths ? 1 : 0);
    if (given == 0)
        pipe_schema_error("Input.Path is required (or Input.Pattern / Input.Paths)");
    if (given > 1)
        pipe_schema_error(
            "Input names more than one source; set exactly one of Path, Pattern or Paths");
    if (path) {
        input.mPaths = {pipe_get_string(rInput, "Path", "Input", /*required=*/true)};
    } else if (pattern) {
        rSequenceKeys = true;
        input.mPattern = pipe_get_string(rInput, "Pattern", "Input", /*required=*/true);
        if (input.mPattern.empty())
            pipe_schema_error("Input.Pattern must not be empty");
    } else {
        rSequenceKeys = true;
        if (!paths->is_array() || paths->empty())
            pipe_schema_error("Input.Paths must be a non-empty array of strings");
        for (const auto& e : *paths) {
            if (!e.is_string())
                pipe_schema_error("Input.Paths must be a non-empty array of strings");
            input.mPaths.push_back(e.get<std::string>());
        }
        // An explicit list is a stated order, so it is not re-sorted; the
        // caller asked for these files in this order.
        input.mSortExplicit = false;
    }

    if (const pipe_json* times = pipe_get(rInput, "Times")) {
        rSequenceKeys = true;
        if (!times->is_array())
            pipe_schema_error("Input.Times must be an array of numbers");
        for (const auto& e : *times) {
            if (!e.is_number())
                pipe_schema_error("Input.Times must be an array of numbers");
            input.mTimes.push_back(e.get<double>());
        }
    }
    if (pipe_get(rInput, "TimeFrom")) {
        rSequenceKeys = true;
        input.mTimeFrom = sequence_time_from_name(pipe_get_string(rInput, "TimeFrom", "Input"));
    }

    input.mFormat = pipe_get_string(rInput, "Format", "Input");
    if (const pipe_json* opts = pipe_get(rInput, "Options")) {
        if (!opts->is_object())
            pipe_schema_error("Input.Options must be an object");
        pipe_check_keys(*opts, "Input.Options",
                        {"PointsOnly", "DataArrays", "TimeStep", "Lenient", "Mmap"});
        input.mOptions.mPointsOnly = pipe_get_bool(*opts, "PointsOnly", "Input.Options", false);
        input.mOptions.mLenient = pipe_get_bool(*opts, "Lenient", "Input.Options", false);
        if (const pipe_json* v = pipe_get(*opts, "TimeStep")) {
            if (!v->is_number_integer() && !v->is_number_unsigned())
                pipe_schema_error("Input.Options.TimeStep must be an integer");
            input.mOptions.mTimeStep = v->get<int>();
        }
        if (const pipe_json* v = pipe_get(*opts, "DataArrays")) {
            if (!v->is_array())
                pipe_schema_error("Input.Options.DataArrays must be an array of strings");
            std::vector<std::string> names;
            for (const auto& e : *v) {
                if (!e.is_string())
                    pipe_schema_error("Input.Options.DataArrays must be an array of strings");
                names.push_back(e.get<std::string>());
            }
            input.mOptions.mDataArrays = std::move(names);
        }
        input.mOptions.mMmap =
            pipeline_mmap_from_name(pipe_get_string(*opts, "Mmap", "Input.Options"));
    }
    return input;
}

SequenceOutput pipe_sequence_output_from_json(const pipe_json& rOutput, int Version) {
    if (!rOutput.is_object())
        pipe_schema_error("Output must be an object");
    if (Version == 2)
        pipe_check_keys(rOutput, "Output",
                        {"Path", "Pattern", "Format", "Encoding", "Codec", "FloatFormat"});
    else
        pipe_check_keys(rOutput, "Output", {"Path", "Format", "Encoding", "Codec", "FloatFormat"});
    SequenceOutput output;
    const bool pattern = pipe_get(rOutput, "Pattern") != nullptr;
    if (pattern && pipe_get(rOutput, "Path"))
        pipe_schema_error("Output.Path and Output.Pattern are mutually exclusive");
    output.mPath =
        pipe_get_string(rOutput, pattern ? "Pattern" : "Path", "Output", /*required=*/true);
    if (pattern && output.mPath.find("{key}") == std::string::npos &&
        output.mPath.find("{part}") == std::string::npos)
        pipe_schema_error("Output.Pattern requires {key} or {part}");
    output.mFormat = pipe_get_string(rOutput, "Format", "Output");
    output.mOptions.mEncoding =
        pipeline_encoding_from_name(pipe_get_string(rOutput, "Encoding", "Output"));
    const std::string codec = pipe_get_string(rOutput, "Codec", "Output");
    if (!codec.empty()) {
        output.mOptions.mCodec = pipeline_codec_from_name(codec);
        output.mOptions.mCodecSet = true;
    }
    output.mOptions.mFloatFormat = pipe_get_string(rOutput, "FloatFormat", "Output");
    return output;
}

PipeDocument pipe_document_from_json(const std::string& rText) {
    pipe_json doc;
    try {
        doc = pipe_json::parse(rText);
    } catch (const pipe_json::parse_error& e) {
        throw std::invalid_argument(std::string("meshio++: pipeline: invalid JSON: ") + e.what());
    }
    if (!doc.is_object())
        pipe_schema_error("the settings document must be a JSON object");
    pipe_check_keys(doc, "the settings document",
                    {"Version", "Input", "Operations", "Output", "Mode", "Parallel", "Prefetch",
                     "Workers", "Resample"});

    PipeDocument parsed;
    SequencePipeline& pipeline = parsed.mSeq;
    if (const pipe_json* v = pipe_get(doc, "Version")) {
        if (!v->is_number_integer() && !v->is_number_unsigned())
            pipe_schema_error("Version must be an integer");
        pipeline.mVersion = v->get<int>();
        if (pipeline.mVersion != 1 && pipeline.mVersion != 2)
            pipe_schema_error("unsupported Version " + std::to_string(pipeline.mVersion) +
                              " (this build knows 1 and 2)");
    }

    if (pipe_get(doc, "Mode")) {
        parsed.mSequenceKeys = true;
        pipeline.mMode =
            sequence_mode_from_name(pipe_get_string(doc, "Mode", "the settings document"));
    }
    if (pipe_get(doc, "Parallel")) {
        parsed.mSequenceKeys = true;
        pipeline.mParallel = pipe_get_bool(doc, "Parallel", "the settings document", false);
    }
    if (const pipe_json* v = pipe_get(doc, "Prefetch")) {
        parsed.mSequenceKeys = true;
        // True or false, or the integers 1 and 0 (`"Prefetch": 1`).
        if (v->is_boolean())
            pipeline.mPrefetch = v->get<bool>();
        else if ((v->is_number_integer() || v->is_number_unsigned()) &&
                 (v->get<std::int64_t>() == 0 || v->get<std::int64_t>() == 1))
            pipeline.mPrefetch = v->get<std::int64_t>() == 1;
        else
            pipe_schema_error("the settings document.Prefetch must be true, false, 1 or 0");
    }
    if (const pipe_json* v = pipe_get(doc, "Workers")) {
        parsed.mSequenceKeys = true;
        if (!v->is_number_integer() && !v->is_number_unsigned())
            pipe_schema_error("Workers must be an integer");
        pipeline.mWorkers = v->get<int>();
        if (pipeline.mWorkers < 0)
            pipe_schema_error("Workers must not be negative (0 means one per core)");
    }

    if (const pipe_json* r = pipe_get(doc, "Resample")) {
        parsed.mSequenceKeys = true;
        if (!r->is_object())
            pipe_schema_error("Resample must be an object");
        pipe_check_keys(*r, "Resample",
                        {"Times", "TimesFrom", "Method", "Extrapolate", "BlendPoints"});
        SequenceResample rs;
        if (const pipe_json* t = pipe_get(*r, "Times")) {
            if (t->is_array()) {
                for (const pipe_json& v : *t) {
                    if (!v.is_number())
                        pipe_schema_error("Resample.Times must be numbers");
                    rs.mTimes.push_back(v.get<double>());
                }
            } else if (t->is_object()) {
                pipe_check_keys(*t, "Resample.Times", {"Start", "Stop", "Step"});
                auto num = [&](const char* pKey) {
                    const pipe_json* v = pipe_get(*t, pKey);
                    if (!v || !v->is_number())
                        pipe_schema_error(std::string("Resample.Times.") + pKey +
                                          " must be a number");
                    return v->get<double>();
                };
                rs.mTimes = resample_times_range(num("Start"), num("Stop"), num("Step"));
            } else {
                pipe_schema_error("Resample.Times must be an array or {Start, Stop, Step}");
            }
        }
        rs.mTimesFrom = pipe_get_string(*r, "TimesFrom", "Resample");
        if (rs.mTimes.empty() == rs.mTimesFrom.empty())
            pipe_schema_error("Resample needs exactly one of Times and TimesFrom");
        const std::string method = pipe_get_string(*r, "Method", "Resample");
        if (!method.empty())
            rs.mMethod = resample_method_from_name(method);
        const std::string extrap = pipe_get_string(*r, "Extrapolate", "Resample");
        if (extrap == "clamp")
            rs.mExtrapolate = ResampleExtrapolate::Clamp;
        else if (!extrap.empty() && extrap != "error")
            pipe_schema_error("Resample.Extrapolate must be \"error\" or \"clamp\"");
        rs.mBlendPoints = pipe_get_bool(*r, "BlendPoints", "Resample", false);
        pipeline.mResample = rs;
    }

    const pipe_json* input = pipe_get(doc, "Input");
    if (input) {
        pipeline.mInput = pipe_sequence_input_from_json(*input, parsed.mSequenceKeys);
    } else {
        // A document whose first step is Generate builds its mesh from
        // parameters and needs no Input.
        const pipe_json* first_ops = pipe_get(doc, "Operations");
        const bool generated = first_ops && first_ops->is_array() && !first_ops->empty() &&
                               (*first_ops)[0].is_object() && (*first_ops)[0].contains("Op") &&
                               (*first_ops)[0]["Op"].is_string() &&
                               (*first_ops)[0]["Op"].get<std::string>() == "Generate";
        if (!generated)
            pipe_schema_error("Input is required");
    }

    const pipe_json* output = pipe_get(doc, "Output");
    if (!output)
        pipe_schema_error("Output is required");
    pipeline.mOutput = pipe_sequence_output_from_json(*output, pipeline.mVersion);

    if (const pipe_json* ops = pipe_get(doc, "Operations")) {
        if (!ops->is_array())
            pipe_schema_error("Operations must be an array of steps");
        for (std::size_t i = 0; i < ops->size(); ++i) {
            const pipe_json& spec = (*ops)[i];
            const std::string where = "Operations[" + std::to_string(i) + "]";
            if (!spec.is_object())
                pipe_schema_error(where + " must be an object");
            PipelineStep step;
            step.mOp = pipe_get_string(spec, "Op", where.c_str(), /*required=*/true);
            for (const auto& item : spec.items()) {
                if (item.key() == "Op")
                    continue;
                step.mParams.emplace(item.key(),
                                     pipe_value_from_json(item.value(), where + "." + item.key()));
            }
            if (pipeline.mVersion == 2)
                pipe_validate_v2(step);
            else
                validate_pipeline_step(step);
            pipeline.mSteps.push_back(std::move(step));
        }
    }
    return parsed;
}

std::string pipe_read_file(const std::string& rPath) {
    auto in = detail::make_classic_ifstream(rPath, std::ios::binary);
    if (!in)
        throw ReadError("meshio++: pipeline: cannot open settings file '" + rPath + "'");
    auto buffer = detail::make_classic_ostringstream();
    buffer << in.rdbuf();
    return buffer.str();
}

/// Project a parsed document down to the single-file model, refusing by name
/// if it used a sequence key. Ignoring one instead would quietly run a
/// transient document as its first step.
Pipeline pipe_project_single(const PipeDocument& rParsed) {
    if (rParsed.mSequenceKeys)
        pipe_schema_error(
            "this document uses sequence keys (Mode / Input.Pattern / Input.Paths / "
            "Input.Times / Input.TimeFrom / Parallel / Workers); run it with "
            "run_sequence_file / run_sequence_json (the CLI's `pipeline` verb and Python's "
            "run_pipeline route there automatically)");
    Pipeline out;
    out.mVersion = rParsed.mSeq.mVersion;
    out.mInput.mPath = rParsed.mSeq.mInput.mPaths.empty() ? "" : rParsed.mSeq.mInput.mPaths[0];
    out.mInput.mFormat = rParsed.mSeq.mInput.mFormat;
    out.mInput.mOptions = rParsed.mSeq.mInput.mOptions;
    out.mSteps = rParsed.mSeq.mSteps;
    out.mOutput.mPath = rParsed.mSeq.mOutput.mPath;
    out.mOutput.mFormat = rParsed.mSeq.mOutput.mFormat;
    out.mOutput.mOptions = rParsed.mSeq.mOutput.mOptions;
    return out;
}

}  // namespace

Pipeline parse_pipeline_json(const std::string& rText) {
    return pipe_project_single(pipe_document_from_json(rText));
}

Pipeline parse_pipeline_file(const std::string& rPath) {
    return parse_pipeline_json(pipe_read_file(rPath));
}

PipelineReport run_pipeline_json(const std::string& rText) {
    return run_pipeline(parse_pipeline_json(rText));
}

PipelineReport run_pipeline_file(const std::string& rPath) {
    return run_pipeline(parse_pipeline_file(rPath));
}

SequencePipeline parse_sequence_json(const std::string& rText) {
    return pipe_document_from_json(rText).mSeq;
}

SequencePipeline parse_sequence_file(const std::string& rPath) {
    return parse_sequence_json(pipe_read_file(rPath));
}

PipelineReport run_sequence_json(const std::string& rText) {
    const PipeDocument parsed = pipe_document_from_json(rText);
    // A document using no sequence key, naming a plain output path AND a
    // single-step input IS a single-file run, and takes the physically
    // unchanged v9.11.0 path -- so every existing settings.json still produces
    // byte-identical output, right down to which function wrote it. A
    // multi-step input is routed to the driver even without a sequence key, so
    // it refuses by name rather than quietly writing step 0.
    if (!parsed.mSequenceKeys &&
        !sequence_input_needs_driver(parsed.mSeq.mInput, parsed.mSeq.mOutput))
        return run_pipeline(pipe_project_single(parsed));
    if (parsed.mSeq.mVersion == 2)
        throw std::invalid_argument(
            "meshio++: pipeline: Version 2 spatial steps cannot be combined with transient "
            "sequence input/output");
    return run_sequence_pipeline(parsed.mSeq);
}

PipelineReport run_sequence_file(const std::string& rPath) {
    return run_sequence_json(pipe_read_file(rPath));
}

#endif  // MESHIOPLUSPLUS_HAS_JSON

}  // namespace meshioplusplus
