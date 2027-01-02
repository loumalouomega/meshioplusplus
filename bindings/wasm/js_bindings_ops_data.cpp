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

// The JS API's partitions, data arrays, swept meshes and comparisons.
// System includes
#include <cctype>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// External includes
#include <emscripten/bind.h>
#include <emscripten/val.h>

// Project includes
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/operations/conservative_interpolate.hpp"
#include "meshioplusplus/operations/select.hpp"
#include "meshioplusplus/operations/clean_quads.hpp"
#include "meshioplusplus/operations/pillow_hex.hpp"
#include "meshioplusplus/operations/sweep_hex.hpp"
#include "meshioplusplus/operations/sweep_path.hpp"
#include "meshioplusplus/operations/untangle_curved.hpp"
#include "meshioplusplus/operations/data_average.hpp"
#include "meshioplusplus/operations/data_calc.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/operations/data_condition.hpp"
#include "meshioplusplus/operations/tensor_invariants.hpp"
#include "meshioplusplus/operations/data_info.hpp"
#include "meshioplusplus/operations/data_integrate.hpp"
#include "meshioplusplus/operations/data_manage.hpp"
#include "meshioplusplus/operations/diff.hpp"
#include "meshioplusplus/operations/interpolate.hpp"
#include "meshioplusplus/operations/partition.hpp"
#include "meshioplusplus/operations/refine.hpp"
#include "meshioplusplus/operations/reorder.hpp"
#include "meshioplusplus/operations/stats.hpp"
#include "meshioplusplus/operations/boundary_layer.hpp"
#include "meshioplusplus/operations/extrude.hpp"
#include "meshioplusplus/operations/mirror.hpp"
#include "meshioplusplus/operations/find_intersections.hpp"
#include "meshioplusplus/operations/thickness.hpp"
#include "meshioplusplus/operations/deviation.hpp"
#include "meshioplusplus/operations/bake_texture.hpp"
#include "meshioplusplus/operations/colorize.hpp"
#include "js_bindings_internal.hpp"

namespace meshioplusplus_js {

meshioplusplus::PartitionOptions partition_options_js(int nparts, const std::string& rMethod,
                                                      double imbalance, const std::string& rMode,
                                                      int seed, bool recordIds, int ghostLayers,
                                                      const std::string& rWeightsKey) {
    meshioplusplus::PartitionOptions options;
    options.mNParts = nparts;
    // By name, as Python does: a registered graph partitioner resolves too.
    options.mMethodName = rMethod.empty() ? std::string("auto") : rMethod;
    options.mImbalance = imbalance;
    options.mMode = meshioplusplus::partition_mode_from_name(rMode);
    options.mSeed = seed;
    options.mRecordIds = recordIds;
    options.mGhostLayers = ghostLayers;
    options.mWeightsKey = rWeightsKey;
    return options;
}

/**
 * @brief The per-cell part assignment only: a JS array with one Int32Array-like
 * array per cell block (block-aligned, like a cell_data entry), values in
 * `[0, nparts)`.
 */
val partition_labels_js(const val& rMeshObj, int nparts, const std::string& rMethod,
                        double imbalance, const std::string& rMode, int seed,
                        const std::string& rWeightsKey) {
    return with_js_errors([&]() -> val {
        std::vector<NDArray> labels = meshioplusplus::partition_labels(
            val_to_mesh(rMeshObj),
            partition_options_js(nparts, rMethod, imbalance, rMode, seed,
                                 /*recordIds=*/false, /*ghostLayers=*/0, rWeightsKey));
        val out = val::array();
        for (const NDArray& a : labels)
            out.call<void>("push", ndarray_to_int32_array(a));
        return out;
    });
}

/**
 * @brief Geometric statistics of a mesh (read-only). Returns an object with
 * `numPoints`, `numCells`, `bboxMin`/`bboxMax`/`extent`/`centroid` (3-arrays),
 * `cellTypeCounts` (object), `totalArea`, `signedVolume`, `unsignedVolume`,
 * `numInverted`.
 */
val stats_js(const val& rMeshObj) {
    return with_js_errors([&]() -> val {
        meshioplusplus::StatsReport r = meshioplusplus::compute_stats(val_to_mesh(rMeshObj));
        auto vec3 = [](const double* p) {
            val a = val::array();
            for (int i = 0; i < 3; ++i)
                a.call<void>("push", p[i]);
            return a;
        };
        val out = val::object();
        out.set("numPoints", static_cast<double>(r.mNumPoints));
        out.set("numCells", static_cast<double>(r.mNumCells));
        out.set("bboxMin", vec3(r.mBBoxMin));
        out.set("bboxMax", vec3(r.mBBoxMax));
        out.set("extent", vec3(r.mExtent));
        out.set("centroid", vec3(r.mCentroid));
        val counts = val::object();
        for (const auto& kv : r.mCellTypeCounts)
            counts.set(kv.first, static_cast<double>(kv.second));
        out.set("cellTypeCounts", counts);
        out.set("totalArea", r.mTotalArea);
        out.set("signedVolume", r.mSignedVolume);
        out.set("unsignedVolume", r.mUnsignedVolume);
        out.set("numInverted", static_cast<double>(r.mNumInverted));
        return out;
    });
}

/** @brief Connectivity bandwidth (max |i - j| over node pairs sharing a cell). */
int compute_bandwidth_js(const val& rMeshObj) {
    return with_js_errors([&]() -> int {
        return static_cast<int>(meshioplusplus::compute_bandwidth(val_to_mesh(rMeshObj)));
    });
}

// Convert an ArrayDiff to a JS object.
val array_diff_to_val(const meshioplusplus::ArrayDiff& rAd) {
    val d = val::object();
    d.set("name", rAd.mName);
    d.set("shapeMismatch", rAd.mShapeMismatch);
    d.set("sizeA", static_cast<double>(rAd.mSizeA));
    d.set("sizeB", static_cast<double>(rAd.mSizeB));
    d.set("maxAbsError", rAd.mMaxAbsError);
    d.set("maxRelError", rAd.mMaxRelError);
    d.set("worstIndex", static_cast<double>(rAd.mWorstIndex));
    d.set("numExceeding", static_cast<double>(rAd.mNumExceeding));
    d.set("exact", rAd.mExact);
    return d;
}

val data_diff_to_val(const meshioplusplus::DataDiff& rDd) {
    val d = val::object();
    val only_a = val::array(), only_b = val::array(), shared = val::array();
    for (const std::string& s : rDd.mOnlyInA)
        only_a.call<void>("push", s);
    for (const std::string& s : rDd.mOnlyInB)
        only_b.call<void>("push", s);
    for (const meshioplusplus::ArrayDiff& ad : rDd.mShared)
        shared.call<void>("push", array_diff_to_val(ad));
    d.set("onlyInA", only_a);
    d.set("onlyInB", only_b);
    d.set("shared", shared);
    return d;
}

/**
 * @brief Compare two meshes. Returns a report object with `verdict`
 * ("identical" / "equal within tolerance" / "different"), `points`, `blocks`,
 * `pointData`/`cellData`/`fieldData`, and `messages`. Named point/cell sets are
 * not compared (not visible to the core).
 */
val diff_js(const val& rMeshA, const val& rMeshB, double atol, double rtol, bool unordered) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DiffOptions opts;
        opts.atol = atol;
        opts.rtol = rtol;
        opts.unordered = unordered;
        meshioplusplus::DiffReport rep =
            meshioplusplus::diff(val_to_mesh(rMeshA), val_to_mesh(rMeshB), opts);
        val out = val::object();
        out.set("verdict", meshioplusplus::diff_verdict_name(rep.mVerdict));
        out.set("unordered", rep.mUnordered);
        out.set("correspondenceFailed", rep.mCorrespondenceFailed);
        out.set("pointCountMismatch", rep.mPointCountMismatch);
        out.set("points", array_diff_to_val(rep.mPoints));
        out.set("blockCountMismatch", rep.mBlockCountMismatch);
        val blocks = val::array();
        for (const meshioplusplus::BlockDiff& bd : rep.mBlocks) {
            val d = val::object();
            d.set("block", static_cast<double>(bd.mBlock));
            d.set("typeA", bd.mTypeA);
            d.set("typeB", bd.mTypeB);
            d.set("countA", static_cast<double>(bd.mCountA));
            d.set("countB", static_cast<double>(bd.mCountB));
            d.set("typeMismatch", bd.mTypeMismatch);
            d.set("countMismatch", bd.mCountMismatch);
            d.set("connMismatchCount", static_cast<double>(bd.mConnMismatchCount));
            blocks.call<void>("push", d);
        }
        out.set("blocks", blocks);
        out.set("pointData", data_diff_to_val(rep.mPointData));
        out.set("cellData", data_diff_to_val(rep.mCellData));
        out.set("fieldData", data_diff_to_val(rep.mFieldData));
        val messages = val::array();
        for (const std::string& s : rep.mMessages)
            messages.call<void>("push", s);
        out.set("messages", messages);
        return out;
    });
}

/** @brief Are two meshes equal within tolerance? (verdict != "different") */
bool meshes_equal_js(const val& rMeshA, const val& rMeshB, double atol, double rtol,
                     bool unordered) {
    return with_js_errors([&]() -> bool {
        meshioplusplus::DiffOptions opts;
        opts.atol = atol;
        opts.rtol = rtol;
        opts.unordered = unordered;
        return meshioplusplus::diff(val_to_mesh(rMeshA), val_to_mesh(rMeshB), opts).mVerdict !=
               meshioplusplus::DiffVerdict::Different;
    });
}

// --- data operations -------------------------------------------------------
// These act on a mesh's point/cell/field data arrays; the geometry is never
// modified. Enumerations cross as strings (as `split`'s `by` already does),
// parsed by the same helpers the CLIs use.

/// A JS array of strings -> std::vector. This file deliberately avoids
/// `register_vector`, so the decode is manual.
std::vector<std::string> val_to_string_vector(const val& rArray) {
    std::vector<std::string> out;
    if (rArray.isUndefined() || rArray.isNull())
        return out;
    const unsigned n = rArray["length"].as<unsigned>();
    out.reserve(n);
    for (unsigned i = 0; i < n; ++i)
        out.push_back(rArray[i].as<std::string>());
    return out;
}

/** @brief Drop the named data arrays at `location` ("point"/"cell"/"field"). */
val data_drop_js(const val& rMeshObj, const std::string& rLocation, const val& rNames,
                 bool ignoreMissing) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::data_drop(
            val_to_mesh(rMeshObj), meshioplusplus::data_location_from_name(rLocation),
            val_to_string_vector(rNames), ignoreMissing));
    });
}

/** @brief Keep only the named data arrays at `location`, dropping the rest
 *  there. The other locations are untouched. */
val data_keep_js(const val& rMeshObj, const std::string& rLocation, const val& rNames,
                 bool ignoreMissing) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::data_keep(
            val_to_mesh(rMeshObj), meshioplusplus::data_location_from_name(rLocation),
            val_to_string_vector(rNames), ignoreMissing));
    });
}

/** @brief Rename one data array, preserving values, dtype and shape. */
val data_rename_js(const val& rMeshObj, const std::string& rLocation, const std::string& rFrom,
                   const std::string& rTo) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::data_rename(
            val_to_mesh(rMeshObj), meshioplusplus::data_location_from_name(rLocation), rFrom, rTo));
    });
}

val sets_to_data_js(const val& rMeshObj, const std::string& rLocation, const val& rName,
                    const std::string& rJoin, const val& rOrder) {
    return with_js_errors([&]() -> val {
        std::optional<std::string> name;
        if (!rName.isNull() && !rName.isUndefined())
            name = rName.as<std::string>();
        return mesh_to_val(meshioplusplus::sets_to_data(
            val_to_mesh(rMeshObj), meshioplusplus::data_location_from_name(rLocation), name, rJoin,
            val_to_string_vector(rOrder)));
    });
}

val data_to_sets_js(const val& rMeshObj, const std::string& rLocation, const std::string& rKey) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::data_to_sets(
            val_to_mesh(rMeshObj), meshioplusplus::data_location_from_name(rLocation), rKey));
    });
}

/** @brief Average point_data onto the cells (mean over each cell's nodes).
 *  An empty `names` converts every point_data array. Output is Float64. */
val data_point_to_cell_js(const val& rMeshObj, const val& rNames, const std::string& rSuffix) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DataAverageOptions opts;
        opts.names = val_to_string_vector(rNames);
        opts.suffix = rSuffix;
        return mesh_to_val(meshioplusplus::point_data_to_cell_data(val_to_mesh(rMeshObj), opts));
    });
}

/** @brief Average cell_data onto the points. `weight` is "uniform" or
 *  "measure". Points touched by no cell get NaN. Output is Float64. */
val data_cell_to_point_js(const val& rMeshObj, const val& rNames, const std::string& rWeight,
                          const std::string& rSuffix) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DataAverageOptions opts;
        opts.names = val_to_string_vector(rNames);
        opts.weight = meshioplusplus::cell_point_weight_from_name(rWeight);
        opts.suffix = rSuffix;
        return mesh_to_val(meshioplusplus::cell_data_to_point_data(val_to_mesh(rMeshObj), opts));
    });
}

/** @brief Evaluate an elementwise expression into a new array. The grammar
 *  accepts + - * /, unary minus, parentheses, numbers, array names and the
 *  functions abs/sqrt/min/max/norm -- nothing else is evaluated. */
val data_calc_js(const val& rMeshObj, const std::string& rExpression, const std::string& rLocation,
                 const std::string& rOutputName, bool overwrite) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DataCalcOptions opts;
        opts.location = meshioplusplus::data_location_from_name(rLocation);
        opts.output = rOutputName;
        opts.overwrite = overwrite;
        return mesh_to_val(meshioplusplus::data_calc(val_to_mesh(rMeshObj), rExpression, opts));
    });
}

/** @brief Condition values: `mode` is "clamp"/"normalize"/"standardize",
 *  `scope` is "component"/"magnitude", `nanPolicy` is
 *  "ignore"/"replace"/"fail". */
val data_condition_js(const val& rMeshObj, const std::string& rLocation, const val& rNames,
                      const std::string& rMode, double lo, double hi, const std::string& rScope,
                      const std::string& rNanPolicy, double nanReplacement,
                      const std::string& rSuffix) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DataConditionOptions opts;
        opts.location = meshioplusplus::data_location_from_name(rLocation);
        opts.names = val_to_string_vector(rNames);
        opts.mode = meshioplusplus::condition_mode_from_name(rMode);
        opts.scope = meshioplusplus::condition_scope_from_name(rScope);
        opts.lo = lo;
        opts.hi = hi;
        opts.nan_policy = meshioplusplus::nan_policy_from_name(rNanPolicy);
        opts.nan_replacement = nanReplacement;
        opts.suffix = rSuffix;
        return mesh_to_val(meshioplusplus::data_condition(val_to_mesh(rMeshObj), opts));
    });
}

/** @brief von Mises / principal / hydrostatic / deviatoric fields of a
 *  symmetric (6-component) or general 3x3 (9-component) tensor array.
 *  `outputs` is a JS array of any of "mises"/"principal"/"hydrostatic"/
 *  "deviatoric"; empty means all four. `mises`/`principal` use the symmetric
 *  part of a 9-component input. */
val tensor_invariants_js(const val& rMeshObj, const std::string& rLocation, const val& rNames,
                         const val& rOutputs, const std::string& rPrefix,
                         const std::string& rSuffix, bool overwrite) {
    return with_js_errors([&]() -> val {
        meshioplusplus::TensorInvariantsOptions opts;
        opts.location = meshioplusplus::data_location_from_name(rLocation);
        opts.names = val_to_string_vector(rNames);
        const std::vector<std::string> outputs = val_to_string_vector(rOutputs);
        if (outputs.empty()) {
            opts.outputs = meshioplusplus::TensorInvariant::All;
        } else {
            std::string joined;
            for (std::size_t i = 0; i < outputs.size(); ++i) {
                if (i)
                    joined += ",";
                joined += outputs[i];
            }
            opts.outputs = meshioplusplus::tensor_invariant_from_name(joined);
        }
        opts.prefix = rPrefix;
        opts.suffix = rSuffix;
        opts.overwrite = overwrite;
        return mesh_to_val(meshioplusplus::tensor_invariants(val_to_mesh(rMeshObj), opts));
    });
}

/** @brief Read-only per-array data summary. Returns a JS array of objects with
 *  `location`, `name`, `dtype`, `shape`, `numBlocks`, `numEntries`,
 *  `numComponents`, `numValues`, `min`, `max`, `mean`, the three
 *  `*PerComponent` arrays, `numNan`, `numInf`, `numFinite` and
 *  `inconsistentBlocks`. */
val data_info_js(const val& rMeshObj) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DataInfoReport r = meshioplusplus::data_info(val_to_mesh(rMeshObj));
        auto to_array = [](const std::vector<double>& rValues) {
            val a = val::array();
            for (double v : rValues)
                a.call<void>("push", v);
            return a;
        };
        val out = val::array();
        for (const meshioplusplus::DataArrayInfo& a : r.mArrays) {
            val o = val::object();
            o.set("location", std::string(meshioplusplus::data_location_name(a.mLocation)));
            o.set("name", a.mName);
            o.set("dtype", std::string(meshioplusplus::dtype_numpy_str(a.mDtype)));
            val shape = val::array();
            for (std::size_t d : a.mShape)
                shape.call<void>("push", static_cast<double>(d));
            o.set("shape", shape);
            o.set("numBlocks", static_cast<double>(a.mNumBlocks));
            o.set("numEntries", static_cast<double>(a.mNumEntries));
            o.set("numComponents", static_cast<double>(a.mNumComponents));
            o.set("numValues", static_cast<double>(a.mNumValues));
            o.set("min", a.mMin);
            o.set("max", a.mMax);
            o.set("mean", a.mMean);
            o.set("minPerComponent", to_array(a.mMinPerComponent));
            o.set("maxPerComponent", to_array(a.mMaxPerComponent));
            o.set("meanPerComponent", to_array(a.mMeanPerComponent));
            o.set("numNan", static_cast<double>(a.mNumNan));
            o.set("numInf", static_cast<double>(a.mNumInf));
            o.set("numFinite", static_cast<double>(a.mNumFinite));
            o.set("inconsistentBlocks", a.mInconsistentBlocks);
            out.call<void>("push", o);
        }
        return out;
    });
}

/** @brief Cell-measure-weighted total/mean of one or more cell_data arrays --
 *  gradient's integration counterpart (gradient differentiates a field, this
 *  integrates one). `arrays` is a JS array of names (undefined/null/empty =
 *  every cell_data array). Every sum is weighted by the cell's own
 *  length/area/volume, excluding both a cell with unmeasurable geometry and
 *  a component with a non-finite value from that component's numerator and
 *  denominator. Returns a JS array of objects with `name`, `numComponents`,
 *  `domain` (`numCells`, `numSkipped`, `totalPerComponent`,
 *  `meanPerComponent`, `domainMeasurePerComponent`, `numNanPerComponent`)
 *  and `regions` (the same shape plus `name`, one per named Cell region
 *  present -- a cell in two regions contributes fully to both, one in none
 *  contributes to neither). A point_data-only name throws naming
 *  pointDataToCellData as the fix. */
val data_integrate_js(const val& rMeshObj, const val& rArrays) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DataIntegrateOptions opts;
        opts.mArrayNames = val_to_string_vector(rArrays);
        meshioplusplus::DataIntegrateReport r =
            meshioplusplus::data_integrate(val_to_mesh(rMeshObj), opts);
        auto to_array_d = [](const std::vector<double>& rValues) {
            val a = val::array();
            for (double v : rValues)
                a.call<void>("push", v);
            return a;
        };
        auto to_array_i = [](const std::vector<std::int64_t>& rValues) {
            val a = val::array();
            for (std::int64_t v : rValues)
                a.call<void>("push", static_cast<double>(v));
            return a;
        };
        auto region_to_val = [&](const meshioplusplus::FieldIntegralRegion& rRegion) {
            val o = val::object();
            o.set("numCells", static_cast<double>(rRegion.mNumCells));
            o.set("numSkipped", static_cast<double>(rRegion.mNumSkipped));
            o.set("totalPerComponent", to_array_d(rRegion.mTotalPerComponent));
            o.set("meanPerComponent", to_array_d(rRegion.mMeanPerComponent));
            o.set("domainMeasurePerComponent", to_array_d(rRegion.mDomainMeasurePerComponent));
            o.set("numNanPerComponent", to_array_i(rRegion.mNumNanPerComponent));
            return o;
        };
        val out = val::array();
        for (const meshioplusplus::FieldIntegralArray& a : r.mArrays) {
            val o = val::object();
            o.set("name", a.mName);
            o.set("numComponents", static_cast<double>(a.mNumComponents));
            o.set("domain", region_to_val(a.mDomain));
            val regions = val::array();
            for (const meshioplusplus::FieldIntegralRegion& rr : a.mRegions) {
                val ro = region_to_val(rr);
                ro.set("name", rr.mName);
                regions.call<void>("push", ro);
            }
            o.set("regions", regions);
            out.call<void>("push", o);
        }
        return out;
    });
}

/**
 * @brief Cross-mesh field transfer: sample the source's data arrays onto the
 * target (source point_data at the target's points, source cell_data by
 * nearest source-cell centroid regardless of the method). `method` is
 * "nearest" or "barycentric"; `arrays` is a JS array of source names
 * (undefined/null/empty = every source point_data array; cell_data only when
 * named); `onConflict` is "error", "overwrite" or "suffix" (name + "_interp").
 * Returns the target copy as a plain mesh object.
 */
val interpolate_js(const val& rSourceObj, const val& rTargetObj, const std::string& rMethod,
                   const val& rArrays, bool extrapolate, double defaultValue,
                   const std::string& rOnConflict) {
    return with_js_errors([&]() -> val {
        meshioplusplus::InterpolateOptions options;
        options.mMethod = meshioplusplus::interpolate_method_from_name(rMethod);
        options.mArrays = val_to_string_vector(rArrays);
        options.mExtrapolate = extrapolate;
        options.mDefaultValue = defaultValue;
        options.mOnConflict = meshioplusplus::interpolate_conflict_from_name(rOnConflict);
        return mesh_to_val(
            meshioplusplus::interpolate(val_to_mesh(rSourceObj), val_to_mesh(rTargetObj), options));
    });
}

/**
 * @brief Mass-preserving cross-mesh field transfer: an exact overlap-measure
 * weighted remap, so sum(target value * target measure) equals sum(source
 * value * source measure) over the shared region -- the property
 * `interpolate`'s "barycentric" mode does not have. Both meshes are
 * simplexified (accepting ragged/polyhedron blocks for free). Unlike
 * `interpolate`, `arrays` undefined/null/empty means every source
 * point_data AND cell_data array (one algorithm regardless of location).
 * `onConflict` is "error", "overwrite" or "suffix" (name + "_interp").
 * Returns the target copy as a plain mesh object (always Float64 arrays).
 */
val conservative_interpolate_js(const val& rSourceObj, const val& rTargetObj, const val& rArrays,
                                double defaultValue, const std::string& rOnConflict) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ConservativeInterpolateOptions options;
        options.mArrays = val_to_string_vector(rArrays);
        options.mDefaultValue = defaultValue;
        options.mOnConflict =
            meshioplusplus::conservative_interpolate_conflict_from_name(rOnConflict);
        return mesh_to_val(meshioplusplus::conservative_interpolate(
            val_to_mesh(rSourceObj), val_to_mesh(rTargetObj), options));
    });
}

/**
 * @brief Green-element undo: restore `fine`'s transitional (closure-only)
 * cells back to their original parent, read verbatim from `coarse` -- a
 * lookup, not a reconstruction, since `refine` never renumbers or prunes
 * points. `fine` must carry `refine:cell_id`/`refine:parent_id`/
 * `refine:level` (i.e. must come from `refine(coarse, {recordHierarchy:
 * true, recordLevels: true})`); `coarse` must be the mesh that call was run
 * on. Returns `{ mesh, numGroupsUndone, numCellsRemoved }`.
 */
// boundary_layer (roadmap 6.9): prisms grown from a surface; options
// {firstHeight (required), numLayers, growth, reverse, collisionFraction,
// smoothIterations, maxShrink, collapse ("points" | "layers"),
// normalSmoothIterations, frontCheck}.
val boundary_layer_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        if (rOptions.isUndefined() || rOptions.isNull() || !rOptions.hasOwnProperty("firstHeight"))
            throw std::invalid_argument("meshio++: boundary_layer: the options need 'firstHeight'");
        check_settings_keys(
            rOptions, "the boundaryLayer options",
            {"firstHeight", "numLayers", "growth", "reverse", "collisionFraction",
             "smoothIterations", "maxShrink", "collapse", "normalSmoothIterations", "frontCheck"});
        meshioplusplus::BoundaryLayerOptions o;
        o.mFirstHeight = rOptions["firstHeight"].as<double>();
        if (rOptions.hasOwnProperty("numLayers"))
            o.mNumLayers = rOptions["numLayers"].as<int>();
        if (rOptions.hasOwnProperty("growth"))
            o.mGrowth = rOptions["growth"].as<double>();
        if (rOptions.hasOwnProperty("reverse"))
            o.mReverse = rOptions["reverse"].as<bool>();
        if (rOptions.hasOwnProperty("collisionFraction"))
            o.mCollisionFraction = rOptions["collisionFraction"].as<double>();
        if (rOptions.hasOwnProperty("smoothIterations"))
            o.mSmoothIterations = rOptions["smoothIterations"].as<int>();
        if (rOptions.hasOwnProperty("maxShrink"))
            o.mMaxShrink = rOptions["maxShrink"].as<int>();
        if (rOptions.hasOwnProperty("collapse")) {
            const std::string c = rOptions["collapse"].as<std::string>();
            if (c == "points")
                o.mCollapse = meshioplusplus::BoundaryLayerCollapse::Points;
            else if (c == "layers")
                o.mCollapse = meshioplusplus::BoundaryLayerCollapse::Layers;
            else
                throw std::invalid_argument(
                    "meshio++: boundary_layer: collapse must be 'points' or 'layers', not '" + c +
                    "'");
        }
        if (rOptions.hasOwnProperty("normalSmoothIterations"))
            o.mNormalSmoothIterations = rOptions["normalSmoothIterations"].as<int>();
        if (rOptions.hasOwnProperty("frontCheck"))
            o.mFrontCheck = rOptions["frontCheck"].as<bool>();
        meshioplusplus::BoundaryLayerResult r =
            meshioplusplus::boundary_layer(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numCells", static_cast<double>(r.mNumCells));
        out.set("numWedges", static_cast<double>(r.mNumWedges));
        out.set("numHexahedra", static_cast<double>(r.mNumHexahedra));
        out.set("numPyramids", static_cast<double>(r.mNumPyramids));
        out.set("numTetrahedra", static_cast<double>(r.mNumTetrahedra));
        out.set("numShrunk", static_cast<double>(r.mNumShrunk));
        out.set("numCollapsed", static_cast<double>(r.mNumCollapsed));
        out.set("numNotVisible", static_cast<double>(r.mNumNotVisible));
        out.set("numFewerLayers", static_cast<double>(r.mNumFewerLayers));
        out.set("numFrontCrossings", static_cast<double>(r.mNumFrontCrossings));
        out.set("minScaledJacobian", r.mMinScaledJacobian);
        out.set("minThickness", r.mMinThickness);
        out.set("maxThickness", r.mMaxThickness);
        out.set("capClosed", r.mCapClosed);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

// A JS array of three numbers, for the sweep and mirror options.
std::array<double, 3> js_vec3(const val& rV, const char* pWhat) {
    if (rV["length"].as<unsigned>() != 3)
        throw std::invalid_argument(std::string("meshio++: ") + pWhat + " must have 3 entries");
    return {rV[0].as<double>(), rV[1].as<double>(), rV[2].as<double>()};
}

val sweep_result_js(meshioplusplus::SweepResult& rR, bool Revolve) {
    val out = val::object();
    out.set("mesh", mesh_to_val(rR.mMesh));
    out.set("numCells", static_cast<double>(rR.mNumCells));
    out.set("numHexahedra", static_cast<double>(rR.mNumHexahedra));
    out.set("numWedges", static_cast<double>(rR.mNumWedges));
    out.set("numPyramids", static_cast<double>(rR.mNumPyramids));
    out.set("numTetrahedra", static_cast<double>(rR.mNumTetrahedra));
    out.set("numQuads", static_cast<double>(rR.mNumQuads));
    out.set("numTriangles", static_cast<double>(rR.mNumTriangles));
    out.set("numFlipped", static_cast<double>(rR.mNumFlipped));
    if (Revolve) {
        out.set("numOnAxis", static_cast<double>(rR.mNumOnAxis));
        out.set("full", rR.mFull);
    }
    out.set("minScaledJacobian", rR.mMinScaledJacobian);
    val warnings = val::array();
    for (const std::string& w : rR.mWarnings)
        warnings.call<void>("push", w);
    out.set("warnings", warnings);
    return out;
}

/// Prove that curved cells are valid everywhere. See doc/untangle_curved.md.
val check_curved_jacobian_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::CheckCurvedJacobianOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the checkCurvedJacobian options",
                                {"attach", "tighten", "maxParts"});
            if (rOptions.hasOwnProperty("attach"))
                o.mAttach = rOptions["attach"].as<bool>();
            if (rOptions.hasOwnProperty("tighten"))
                o.mTighten = rOptions["tighten"].as<bool>();
            if (rOptions.hasOwnProperty("maxParts"))
                o.mMaxParts = static_cast<std::int64_t>(rOptions["maxParts"].as<double>());
        }
        const meshioplusplus::CheckCurvedJacobianResult r =
            meshioplusplus::check_curved_jacobian(mesh, o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numChecked", static_cast<double>(r.mNumChecked));
        out.set("numValid", static_cast<double>(r.mNumValid));
        out.set("numInvalid", static_cast<double>(r.mNumInvalid));
        out.set("numUndecided", static_cast<double>(r.mNumUndecided));
        out.set("numSkipped", static_cast<double>(r.mNumSkipped));
        out.set("worstCell", static_cast<double>(r.mWorstCell));
        out.set("minBound", r.mMinBound);
        out.set("minSampled", r.mMinSampled);
        out.set("minScaled", r.mMinScaled);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// Untangle curved cells until they are proved valid. See doc/untangle_curved.md.
val untangle_curved_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::UntangleCurvedOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the untangleCurved options",
                {"fixBoundary", "frozen", "moveCorners", "target", "maxIterations", "rings"});
            if (rOptions.hasOwnProperty("fixBoundary"))
                o.mFixBoundary = rOptions["fixBoundary"].as<bool>();
            if (rOptions.hasOwnProperty("frozen"))
                o.mFrozen =
                    frozen_mask_from_val(rOptions["frozen"], mesh.NumPoints(), "untangleCurved");
            if (rOptions.hasOwnProperty("moveCorners"))
                o.mMoveCorners = rOptions["moveCorners"].as<bool>();
            if (rOptions.hasOwnProperty("target"))
                o.mTarget = rOptions["target"].as<double>();
            if (rOptions.hasOwnProperty("maxIterations"))
                o.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxIterations"].as<double>());
            if (rOptions.hasOwnProperty("rings"))
                o.mRings = static_cast<std::int64_t>(rOptions["rings"].as<double>());
        }
        const meshioplusplus::UntangleCurvedResult r = meshioplusplus::untangle_curved(mesh, o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numChecked", static_cast<double>(r.mNumChecked));
        out.set("numSkipped", static_cast<double>(r.mNumSkipped));
        out.set("numInvalidBefore", static_cast<double>(r.mNumInvalidBefore));
        out.set("numInvalidAfter", static_cast<double>(r.mNumInvalidAfter));
        out.set("numMoved", static_cast<double>(r.mNumMoved));
        out.set("iterations", static_cast<double>(r.mIterations));
        out.set("minScaledBefore", r.mMinScaledBefore);
        out.set("minScaledAfter", r.mMinScaledAfter);
        out.set("maxDisplacement", r.mMaxDisplacement);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// Sweep a surface or a curve along a curved rail. See doc/sweep_path.md.
val sweep_path_js(const val& rMeshObj, const val& rRail, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::SweepPathOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the sweepPath options",
                {"smoothRail", "subdivisions", "scaleStart", "scaleEnd", "twist", "closed",
                 "capEnds", "up", "inPlace", "allowFolded", "recordLayers", "maxCells"});
            if (rOptions.hasOwnProperty("smoothRail"))
                o.mSmoothRailBspline = rOptions["smoothRail"].as<bool>();
            if (rOptions.hasOwnProperty("subdivisions"))
                o.mSubdivisions = rOptions["subdivisions"].as<int>();
            if (rOptions.hasOwnProperty("scaleStart"))
                o.mScaleStart = rOptions["scaleStart"].as<double>();
            if (rOptions.hasOwnProperty("scaleEnd"))
                o.mScaleEnd = rOptions["scaleEnd"].as<double>();
            if (rOptions.hasOwnProperty("twist"))
                o.mTwistDeg = rOptions["twist"].as<double>();
            if (rOptions.hasOwnProperty("closed"))
                o.mClosed = rOptions["closed"].as<bool>();
            if (rOptions.hasOwnProperty("capEnds"))
                o.mCapEnds = rOptions["capEnds"].as<bool>();
            if (rOptions.hasOwnProperty("up"))
                o.mUp = js_vec3(rOptions["up"], "sweepPath: up");
            if (rOptions.hasOwnProperty("inPlace"))
                o.mInPlace = rOptions["inPlace"].as<bool>();
            if (rOptions.hasOwnProperty("allowFolded"))
                o.mAllowFolded = rOptions["allowFolded"].as<bool>();
            if (rOptions.hasOwnProperty("recordLayers"))
                o.mRecordLayers = rOptions["recordLayers"].as<bool>();
            if (rOptions.hasOwnProperty("maxCells"))
                o.mMaxCells = static_cast<std::int64_t>(rOptions["maxCells"].as<double>());
        }
        // An array of points, or a mesh.
        const bool points = rRail["length"].isNumber();
        if (points)
            for (std::size_t i = 0; i < js_size(rRail["length"]); ++i)
                o.mRailPoints.push_back(js_vec3(rRail[js_num(i)], "sweepPath: rail"));
        const meshioplusplus::SweepPathResult r =
            points ? meshioplusplus::sweep_path(mesh, o)
                   : meshioplusplus::sweep_path(mesh, val_to_mesh(rRail), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mSweep.mMesh));
        out.set("numLayers", static_cast<double>(r.mNumLayers));
        out.set("numCells", static_cast<double>(r.mSweep.mNumCells));
        out.set("numHexahedra", static_cast<double>(r.mSweep.mNumHexahedra));
        out.set("numWedges", static_cast<double>(r.mSweep.mNumWedges));
        out.set("numQuads", static_cast<double>(r.mSweep.mNumQuads));
        out.set("numCapTriangles", static_cast<double>(r.mNumCapTriangles));
        out.set("numFlipped", static_cast<double>(r.mSweep.mNumFlipped));
        out.set("numFolded", static_cast<double>(r.mNumFolded));
        out.set("length", r.mLength);
        out.set("holonomy", r.mHolonomyDeg);
        out.set("minScaledJacobian", r.mSweep.mMinScaledJacobian);
        val warnings = val::array();
        for (const std::string& w : r.mSweep.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// Join matching sections into a volume. See doc/sweep_path.md.
val loft_js(const val& rSections, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::LoftOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the loft options",
                                {"subdivisionsPerSpan", "interpolation", "closed", "capEnds",
                                 "allowFolded", "recordLayers", "maxCells"});
            if (rOptions.hasOwnProperty("subdivisionsPerSpan"))
                o.mSubdivisionsPerSpan = rOptions["subdivisionsPerSpan"].as<int>();
            if (rOptions.hasOwnProperty("interpolation"))
                o.mInterpolation = meshioplusplus::loft_interpolation_from_name(
                    rOptions["interpolation"].as<std::string>());
            if (rOptions.hasOwnProperty("closed"))
                o.mClosed = rOptions["closed"].as<bool>();
            if (rOptions.hasOwnProperty("capEnds"))
                o.mCapEnds = rOptions["capEnds"].as<bool>();
            if (rOptions.hasOwnProperty("allowFolded"))
                o.mAllowFolded = rOptions["allowFolded"].as<bool>();
            if (rOptions.hasOwnProperty("recordLayers"))
                o.mRecordLayers = rOptions["recordLayers"].as<bool>();
            if (rOptions.hasOwnProperty("maxCells"))
                o.mMaxCells = static_cast<std::int64_t>(rOptions["maxCells"].as<double>());
        }
        const std::size_t n = js_size(rSections["length"]);
        std::vector<Mesh> meshes;
        for (std::size_t i = 0; i < n; ++i)
            meshes.push_back(val_to_mesh(rSections[js_num(i)]));
        std::vector<const Mesh*> sections;
        for (const Mesh& r_mesh : meshes)
            sections.push_back(&r_mesh);
        const meshioplusplus::SweepPathResult r = meshioplusplus::loft(sections, o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mSweep.mMesh));
        out.set("numLayers", static_cast<double>(r.mNumLayers));
        out.set("numCells", static_cast<double>(r.mSweep.mNumCells));
        out.set("numHexahedra", static_cast<double>(r.mSweep.mNumHexahedra));
        out.set("numWedges", static_cast<double>(r.mSweep.mNumWedges));
        out.set("numQuads", static_cast<double>(r.mSweep.mNumQuads));
        out.set("numCapTriangles", static_cast<double>(r.mNumCapTriangles));
        out.set("numFlipped", static_cast<double>(r.mSweep.mNumFlipped));
        out.set("numFolded", static_cast<double>(r.mNumFolded));
        out.set("length", r.mLength);
        out.set("minScaledJacobian", r.mSweep.mMinScaledJacobian);
        val warnings = val::array();
        for (const std::string& w : r.mSweep.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// Fill a sweepable solid with hexahedra and wedges. See doc/sweep_hex.md.
val sweep_hex_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::SweepHexOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the sweepHex options",
                {"source", "target", "wall", "copyTarget", "untangle", "recordLayers", "maxCells"});
            if (rOptions.hasOwnProperty("source"))
                o.mSourceRegion = rOptions["source"].as<std::string>();
            if (rOptions.hasOwnProperty("target"))
                o.mTargetRegion = rOptions["target"].as<std::string>();
            if (rOptions.hasOwnProperty("wall"))
                o.mWallRegion = rOptions["wall"].as<std::string>();
            if (rOptions.hasOwnProperty("copyTarget"))
                o.mCopyTarget = rOptions["copyTarget"].as<bool>();
            if (rOptions.hasOwnProperty("untangle"))
                o.mUntangle = rOptions["untangle"].as<bool>();
            if (rOptions.hasOwnProperty("recordLayers"))
                o.mRecordLayers = rOptions["recordLayers"].as<bool>();
            if (rOptions.hasOwnProperty("maxCells"))
                o.mMaxCells = static_cast<std::int64_t>(rOptions["maxCells"].as<double>());
        }
        const meshioplusplus::SweepHexResult r = meshioplusplus::sweep_hex(mesh, o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numLayers", static_cast<double>(r.mNumLayers));
        out.set("numLoops", static_cast<double>(r.mNumLoops));
        out.set("numHexahedra", static_cast<double>(r.mNumHexahedra));
        out.set("numWedges", static_cast<double>(r.mNumWedges));
        out.set("numNewPoints", static_cast<double>(r.mNumNewPoints));
        out.set("numInvertedPlaced", static_cast<double>(r.mNumInvertedPlaced));
        out.set("numInverted", static_cast<double>(r.mNumInverted));
        out.set("minScaledJacobian", r.mMinScaledJacobian);
        out.set("targetCopied", r.mTargetCopied);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// Mend the connectivity of a quad surface. See doc/clean_quads.md.
val clean_quads_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::CleanQuadsOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the cleanQuads options",
                                {"doublets", "flatCorners", "valence", "featureAngle",
                                 "flatCornerAngle", "minQuality", "maxIterations"});
            if (rOptions.hasOwnProperty("doublets"))
                o.mDoublets = rOptions["doublets"].as<bool>();
            if (rOptions.hasOwnProperty("flatCorners"))
                o.mFlatCorners = rOptions["flatCorners"].as<bool>();
            if (rOptions.hasOwnProperty("valence"))
                o.mValence = rOptions["valence"].as<bool>();
            if (rOptions.hasOwnProperty("featureAngle"))
                o.mFeatureAngleDeg = rOptions["featureAngle"].as<double>();
            if (rOptions.hasOwnProperty("flatCornerAngle"))
                o.mFlatCornerDeg = rOptions["flatCornerAngle"].as<double>();
            if (rOptions.hasOwnProperty("minQuality"))
                o.mMinQuality = rOptions["minQuality"].as<double>();
            if (rOptions.hasOwnProperty("maxIterations"))
                o.mMaxIterations = rOptions["maxIterations"].as<int>();
        }
        const meshioplusplus::CleanQuadsResult r = meshioplusplus::clean_quads(mesh, o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numDoublets", static_cast<double>(r.mNumDoublets));
        out.set("numFlatCorners", static_cast<double>(r.mNumFlatCorners));
        out.set("numCollapsed", static_cast<double>(r.mNumCollapsed));
        out.set("numOpened", static_cast<double>(r.mNumOpened));
        out.set("numSwapped", static_cast<double>(r.mNumSwapped));
        out.set("numDoubletsLeft", static_cast<double>(r.mNumDoubletsLeft));
        out.set("numIrregularBefore", static_cast<double>(r.mNumIrregularBefore));
        out.set("numIrregularAfter", static_cast<double>(r.mNumIrregularAfter));
        out.set("defectBefore", static_cast<double>(r.mDefectBefore));
        out.set("defectAfter", static_cast<double>(r.mDefectAfter));
        out.set("iterations", static_cast<double>(r.mIterations));
        out.set("minQualityBefore", r.mMinQualityBefore);
        out.set("minQualityAfter", r.mMinQualityAfter);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// Insert a sheet of hexahedra under a skin. See doc/pillow_hex.md.
val pillow_hex_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::PillowHexOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the pillowHex options",
                {"region", "thickness", "iterations", "rings", "holdInterfaces", "recordLayer"});
            if (rOptions.hasOwnProperty("region"))
                o.mRegion = rOptions["region"].as<std::string>();
            if (rOptions.hasOwnProperty("thickness"))
                o.mThickness = rOptions["thickness"].as<double>();
            if (rOptions.hasOwnProperty("iterations"))
                o.mIterations = rOptions["iterations"].as<int>();
            if (rOptions.hasOwnProperty("rings"))
                o.mRings = rOptions["rings"].as<int>();
            if (rOptions.hasOwnProperty("holdInterfaces"))
                o.mHoldInterfaces = rOptions["holdInterfaces"].as<bool>();
            if (rOptions.hasOwnProperty("recordLayer"))
                o.mRecordLayer = rOptions["recordLayer"].as<bool>();
        }
        const meshioplusplus::PillowHexResult r = meshioplusplus::pillow_hex(mesh, o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numPillows", static_cast<double>(r.mNumPillows));
        out.set("numNewPoints", static_cast<double>(r.mNumNewPoints));
        out.set("numAdded", static_cast<double>(r.mNumAdded));
        out.set("numMultiFaceBefore", static_cast<double>(r.mNumMultiFaceBefore));
        out.set("numMultiFaceAfter", static_cast<double>(r.mNumMultiFaceAfter));
        out.set("minScaledJacobianBefore", r.mMinScaledJacobianBefore);
        out.set("minScaledJacobianAfter", r.mMinScaledJacobianAfter);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

// extrude (roadmap 3.1.2): a surface swept into a volume (a curve into a
// surface) along a vector; options {direction, numLayers, ratio, offsets,
// recordLayers, maxCells}, all optional.
val extrude_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ExtrudeOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the extrude options",
                {"direction", "numLayers", "ratio", "offsets", "recordLayers", "maxCells"});
            if (rOptions.hasOwnProperty("direction"))
                o.mDirection = js_vec3(rOptions["direction"], "extrude: direction");
            if (rOptions.hasOwnProperty("numLayers"))
                o.mNumLayers = rOptions["numLayers"].as<int>();
            if (rOptions.hasOwnProperty("ratio"))
                o.mRatio = rOptions["ratio"].as<double>();
            if (rOptions.hasOwnProperty("offsets")) {
                const val offs = rOptions["offsets"];
                const unsigned n = offs["length"].as<unsigned>();
                for (unsigned i = 0; i < n; ++i)
                    o.mOffsets.push_back(offs[i].as<double>());
            }
            if (rOptions.hasOwnProperty("recordLayers"))
                o.mRecordLayers = rOptions["recordLayers"].as<bool>();
            if (rOptions.hasOwnProperty("maxCells"))
                o.mMaxCells = static_cast<std::int64_t>(rOptions["maxCells"].as<double>());
        }
        meshioplusplus::SweepResult r = meshioplusplus::extrude(val_to_mesh(rMeshObj), o);
        return sweep_result_js(r, false);
    });
}

// revolve (roadmap 3.1.3): the same around an axis; options {axis, axisPoint,
// angle (degrees), numLayers, tolerance, recordLayers, maxCells}.
val revolve_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RevolveOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the revolve options",
                                {"axis", "axisPoint", "angle", "numLayers", "tolerance",
                                 "recordLayers", "maxCells"});
            if (rOptions.hasOwnProperty("axis"))
                o.mAxis = js_vec3(rOptions["axis"], "revolve: axis");
            if (rOptions.hasOwnProperty("axisPoint"))
                o.mAxisPoint = js_vec3(rOptions["axisPoint"], "revolve: axisPoint");
            if (rOptions.hasOwnProperty("angle"))
                o.mAngle = rOptions["angle"].as<double>();
            if (rOptions.hasOwnProperty("numLayers"))
                o.mNumLayers = rOptions["numLayers"].as<int>();
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("recordLayers"))
                o.mRecordLayers = rOptions["recordLayers"].as<bool>();
            if (rOptions.hasOwnProperty("maxCells"))
                o.mMaxCells = static_cast<std::int64_t>(rOptions["maxCells"].as<double>());
        }
        meshioplusplus::SweepResult r = meshioplusplus::revolve(val_to_mesh(rMeshObj), o);
        return sweep_result_js(r, true);
    });
}

// mirror (roadmap 3.2.5): reflect across a plane, every cell right side out;
// options {origin, normal, keepOriginal, weld, tolerance, reflectVectorData}.
val mirror_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::MirrorOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the mirror options",
                {"origin", "normal", "keepOriginal", "weld", "tolerance", "reflectVectorData"});
            if (rOptions.hasOwnProperty("origin"))
                o.mOrigin = js_vec3(rOptions["origin"], "mirror: origin");
            if (rOptions.hasOwnProperty("normal"))
                o.mNormal = js_vec3(rOptions["normal"], "mirror: normal");
            if (rOptions.hasOwnProperty("keepOriginal"))
                o.mKeepOriginal = rOptions["keepOriginal"].as<bool>();
            if (rOptions.hasOwnProperty("weld"))
                o.mWeld = rOptions["weld"].as<bool>();
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("reflectVectorData"))
                o.mReflectVectorData = rOptions["reflectVectorData"].as<bool>();
        }
        meshioplusplus::MirrorResult r = meshioplusplus::mirror(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numFlippedCells", static_cast<double>(r.mNumFlippedCells));
        out.set("numPointsOnPlane", static_cast<double>(r.mNumPointsOnPlane));
        out.set("numDroppedCells", static_cast<double>(r.mNumDroppedCells));
        out.set("numDroppedSides", static_cast<double>(r.mNumDroppedSides));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

// select_region: one named region chosen by geometry, data, quality,
// component or a grown patch; see operations/select.hpp. Options {kind, tag,
// mode, boundaryOnly, box: [6], plane: [6], sphere: [4], where: [name, op,
// value], quality: [metric, op, value], component, seed: [3], featureAngle,
// normalTolerance}, all optional; at least one criterion is required.
val select_region_js(const val& rMeshObj, const std::string& rName, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SelectOptions o;
        o.mName = rName;
        const auto numbers = [&](const char* pKey, std::size_t N) {
            const std::vector<double> v = emscripten::vecFromJSArray<double>(rOptions[pKey]);
            if (v.size() != N)
                throw std::invalid_argument(std::string("meshio++: selectRegion: ") + pKey +
                                            " must hold " + std::to_string(N) + " numbers");
            return v;
        };
        const auto comparison = [&](const char* pKey, std::string& rArray,
                                    meshioplusplus::RefineCompare& rOp, double& rValue) {
            const val t = rOptions[pKey];
            if (t["length"].as<int>() != 3)
                throw std::invalid_argument(std::string("meshio++: selectRegion: ") + pKey +
                                            " must be [name, op, value]");
            rArray = t[0].as<std::string>();
            rOp = meshioplusplus::refine_compare_from_name(t[1].as<std::string>());
            rValue = t[2].as<double>();
        };
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the selectRegion options",
                {"kind", "tag", "mode", "boundaryOnly", "box", "plane", "sphere", "where",
                 "quality", "component", "seed", "featureAngle", "normalTolerance"});
            const auto has = [&](const char* pKey) {
                return rOptions.hasOwnProperty(pKey) && !rOptions[pKey].isUndefined() &&
                       !rOptions[pKey].isNull();
            };
            if (has("kind"))
                o.mKind = meshioplusplus::region_kind_from_name(rOptions["kind"].as<std::string>());
            if (has("tag"))
                o.mTag = static_cast<std::int64_t>(rOptions["tag"].as<double>());
            if (has("mode"))
                o.mMode = meshioplusplus::select_mode_from_name(rOptions["mode"].as<std::string>());
            if (has("boundaryOnly"))
                o.mBoundaryOnly = rOptions["boundaryOnly"].as<bool>();
            if (has("box")) {
                const auto v = numbers("box", 6);
                o.mBox = true;
                o.mBoxLo = {v[0], v[1], v[2]};
                o.mBoxHi = {v[3], v[4], v[5]};
            }
            if (has("plane")) {
                const auto v = numbers("plane", 6);
                o.mPlane = true;
                o.mPlanePoint = {v[0], v[1], v[2]};
                o.mPlaneNormal = {v[3], v[4], v[5]};
            }
            if (has("sphere")) {
                const auto v = numbers("sphere", 4);
                o.mSphere = true;
                o.mSphereCenter = {v[0], v[1], v[2]};
                o.mSphereRadius = v[3];
            }
            if (has("where"))
                comparison("where", o.mWhereArray, o.mWhereOp, o.mWhereValue);
            if (has("quality"))
                comparison("quality", o.mQualityMetric, o.mQualityOp, o.mQualityValue);
            if (has("component"))
                o.mComponent = static_cast<std::int64_t>(rOptions["component"].as<double>());
            if (has("seed")) {
                const auto v = numbers("seed", 3);
                o.mSeed = true;
                o.mSeedPoint = {v[0], v[1], v[2]};
            }
            if (has("featureAngle"))
                o.mFeatureAngleDeg = rOptions["featureAngle"].as<double>();
            if (has("normalTolerance"))
                o.mNormalToleranceDeg = rOptions["normalTolerance"].as<double>();
        }
        meshioplusplus::SelectResult r = meshioplusplus::select_region(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numCandidates", static_cast<double>(r.mNumCandidates));
        out.set("numSelected", static_cast<double>(r.mNumSelected));
        out.set("numGrown", static_cast<double>(r.mNumGrown));
        out.set("numComponents", static_cast<double>(r.mNumComponents));
        return out;
    });
}

// find_intersections (roadmap 3.1.2): where a surface intersects itself, or
// (options.other) where two surfaces meet; options {other, region,
// regionOther, segments, maxPairs}, all optional. `pairs` is an Int32Array of
// (cell of mesh, cell of other) global cell ids, two per pair.
val find_intersections_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FindIntersectionsOptions o;
        val other = val::undefined();
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the findIntersections options",
                                {"other", "region", "regionOther", "segments", "maxPairs"});
            if (rOptions.hasOwnProperty("other"))
                other = rOptions["other"];
            if (rOptions.hasOwnProperty("region"))
                o.mRegion = rOptions["region"].as<std::string>();
            if (rOptions.hasOwnProperty("regionOther"))
                o.mRegionB = rOptions["regionOther"].as<std::string>();
            if (rOptions.hasOwnProperty("segments"))
                o.mSegments = rOptions["segments"].as<bool>();
            if (rOptions.hasOwnProperty("maxPairs"))
                o.mMaxPairs = static_cast<std::int64_t>(rOptions["maxPairs"].as<double>());
        }
        const bool two = !other.isUndefined() && !other.isNull();
        const meshioplusplus::Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::FindIntersectionsResult r =
            two ? meshioplusplus::find_intersections(mesh, val_to_mesh(other), o)
                : meshioplusplus::find_intersections(mesh, o);
        std::vector<std::int32_t> pairs;
        pairs.reserve(2 * r.mPairs.size());
        for (const auto& r_pair : r.mPairs)
            for (std::int64_t c : r_pair) {
                if (c > std::numeric_limits<std::int32_t>::max())
                    throw std::runtime_error(
                        "meshio++: findIntersections: a cell id does not fit in an Int32Array");
                pairs.push_back(static_cast<std::int32_t>(c));
            }
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("other", two ? mesh_to_val(r.mMeshB) : val::null());
        out.set("segments", o.mSegments ? mesh_to_val(r.mSegments) : val::null());
        out.set("pairs", int32_array_from(pairs.data(), pairs.size()));
        out.set("numPairs", static_cast<double>(r.mNumPairs));
        out.set("numTrianglePairs", static_cast<double>(r.mNumTrianglePairs));
        out.set("numCoplanar", static_cast<double>(r.mNumCoplanar));
        out.set("numSegments", static_cast<double>(r.mNumSegments));
        out.set("numCellsA", static_cast<double>(r.mNumCellsA));
        out.set("numCellsB", static_cast<double>(r.mNumCellsB));
        out.set("truncated", r.mTruncated);
        out.set("clean", r.mClean);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

// deviation (roadmap 7.4): the signed deviation of every scan point from a
// reference surface ({reference}) or a fitted primitive ({primitive: {type,
// params}}); options {tolerance, bins, range: [lo, hi], maxNormalAngle,
// referenceRegion}, all optional but one of reference and primitive.
val deviation_js(const val& rScanObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DeviationOptions o;
        val reference = val::undefined();
        val primitive = val::undefined();
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the deviation options",
                                {"reference", "primitive", "tolerance", "bins", "range",
                                 "maxNormalAngle", "referenceRegion", "register"});
            if (rOptions.hasOwnProperty("reference"))
                reference = rOptions["reference"];
            if (rOptions.hasOwnProperty("primitive"))
                primitive = rOptions["primitive"];
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("bins"))
                o.mBins = static_cast<std::int64_t>(rOptions["bins"].as<double>());
            if (rOptions.hasOwnProperty("range")) {
                const val rng = rOptions["range"];
                if (rng["length"].as<int>() != 2)
                    throw std::invalid_argument("meshio++: deviation: range is [lo, hi]");
                o.mRangeMin = rng[0].as<double>();
                o.mRangeMax = rng[1].as<double>();
            }
            if (rOptions.hasOwnProperty("maxNormalAngle"))
                o.mMaxNormalAngleDeg = rOptions["maxNormalAngle"].as<double>();
            if (rOptions.hasOwnProperty("referenceRegion"))
                o.mReferenceRegion = rOptions["referenceRegion"].as<std::string>();
            if (rOptions.hasOwnProperty("register"))
                o.mRegister = rOptions["register"].as<bool>();
        }
        const meshioplusplus::Mesh scan = val_to_mesh(rScanObj);
        meshioplusplus::DeviationResult r;
        if (!primitive.isUndefined() && !primitive.isNull()) {
            static const char* const kTypes[] = {"plane", "sphere", "cylinder", "cone", "torus"};
            const std::string t = primitive["type"].as<std::string>();
            std::int64_t type = 0;
            for (std::int64_t k = 0; k < 5; ++k)
                if (t == kTypes[k])
                    type = k + 1;
            if (type == 0)
                throw std::invalid_argument("meshio++: deviation: unknown primitive type '" + t +
                                            "'");
            const val p = primitive["params"];
            if (p["length"].as<int>() != 10)
                throw std::invalid_argument("meshio++: deviation: a primitive takes ten params");
            std::array<double, 10> params{};
            for (int k = 0; k < 10; ++k)
                params[static_cast<std::size_t>(k)] = p[k].as<double>();
            r = meshioplusplus::deviation_to_primitive(scan, type, params, o);
        } else {
            if (reference.isUndefined() || reference.isNull())
                throw std::invalid_argument(
                    "meshio++: deviation: give a reference mesh or a primitive");
            r = meshioplusplus::deviation(scan, val_to_mesh(reference), o);
        }
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numPoints", static_cast<double>(r.mNumPoints));
        out.set("numMeasured", static_cast<double>(r.mNumMeasured));
        out.set("min", r.mMin);
        out.set("max", r.mMax);
        out.set("mean", r.mMean);
        out.set("rms", r.mRms);
        out.set("sigma", r.mSigma);
        val pct = val::object();
        const char* const levels[5] = {"p1", "p5", "p50", "p95", "p99"};
        for (std::size_t k = 0; k < 5; ++k)
            pct.set(levels[k], r.mPercentiles[k]);
        out.set("percentiles", pct);
        out.set("histogramEdges",
                float64_array_from(r.mHistogramEdges.data(), r.mHistogramEdges.size()));
        std::vector<double> counts(r.mHistogramCounts.begin(), r.mHistogramCounts.end());
        out.set("histogramCounts", float64_array_from(counts.data(), counts.size()));
        out.set("numOutsideRange", static_cast<double>(r.mNumOutsideRange));
        out.set("shareWithin", r.mShareWithin);
        out.set("suggestedRange", r.mSuggestedRange);
        out.set("numWithoutNormal", static_cast<double>(r.mNumWithoutNormal));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        out.set("registered", r.mRegistered);
        out.set("matrix", js_reg_matrix(r.mMatrix));
        out.set("registrationRms", r.mRegistrationRms);
        return out;
    });
}

// deviationRegions (roadmap 7.4.3): the connected regions beyond +-tolerance
// of a measured surface; options {tolerance (required), field, prefix,
// minArea}.
val deviation_regions_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DeviationRegionsOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the deviationRegions options",
                                {"tolerance", "field", "prefix", "minArea"});
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("field"))
                o.mField = rOptions["field"].as<std::string>();
            if (rOptions.hasOwnProperty("prefix"))
                o.mPrefix = rOptions["prefix"].as<std::string>();
            if (rOptions.hasOwnProperty("minArea"))
                o.mMinArea = rOptions["minArea"].as<double>();
        }
        meshioplusplus::DeviationRegionsResult r =
            meshioplusplus::deviation_regions(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        val regions = val::array();
        for (const meshioplusplus::DeviationRegionRecord& g : r.mRegions) {
            val e = val::object();
            e.set("name", g.mName);
            e.set("sign", static_cast<double>(g.mSign));
            e.set("numCells", static_cast<double>(g.mNumCells));
            e.set("area", g.mArea);
            e.set("extreme", g.mExtreme);
            e.set("mean", g.mMean);
            e.set("volume", g.mVolume);
            e.set("centroid", float64_array_from(g.mCentroid.data(), 3));
            e.set("bounds", float64_array_from(g.mBounds.data(), 6));
            regions.call<void>("push", e);
        }
        out.set("regions", regions);
        out.set("numExcess", static_cast<double>(r.mNumExcess));
        out.set("numMissing", static_cast<double>(r.mNumMissing));
        out.set("numDropped", static_cast<double>(r.mNumDropped));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

// exaggerate (roadmap 7.4.4): {field, scale, clamp, smoothFraction}.
val exaggerate_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ExaggerateOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the exaggerate options",
                                {"field", "scale", "clamp", "smoothFraction"});
            if (rOptions.hasOwnProperty("field"))
                o.mField = rOptions["field"].as<std::string>();
            if (rOptions.hasOwnProperty("scale"))
                o.mScale = rOptions["scale"].as<double>();
            if (rOptions.hasOwnProperty("clamp"))
                o.mClamp = rOptions["clamp"].as<double>();
            if (rOptions.hasOwnProperty("smoothFraction"))
                o.mSmoothFraction = rOptions["smoothFraction"].as<double>();
        }
        meshioplusplus::ExaggerateResult r = meshioplusplus::exaggerate(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("clamp", r.mClamp);
        out.set("radius", r.mRadius);
        out.set("numMoved", static_cast<double>(r.mNumMoved));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

// colorize (roadmap 7.4.4): {field (required), cmap, vmin, vmax, symmetric,
// steps, nanColor, component}.
val colorize_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ColorizeOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the colorize options",
                {"field", "cmap", "vmin", "vmax", "symmetric", "steps", "nanColor", "component"});
            if (rOptions.hasOwnProperty("field"))
                o.mField = rOptions["field"].as<std::string>();
            if (rOptions.hasOwnProperty("cmap"))
                o.mCmap = rOptions["cmap"].as<std::string>();
            if (rOptions.hasOwnProperty("vmin"))
                o.mVMin = rOptions["vmin"].as<double>();
            if (rOptions.hasOwnProperty("vmax"))
                o.mVMax = rOptions["vmax"].as<double>();
            if (rOptions.hasOwnProperty("symmetric"))
                o.mSymmetric = rOptions["symmetric"].as<bool>();
            if (rOptions.hasOwnProperty("steps"))
                o.mSteps = static_cast<std::int64_t>(rOptions["steps"].as<double>());
            if (rOptions.hasOwnProperty("nanColor"))
                o.mNanColor = rOptions["nanColor"].as<std::string>();
            if (rOptions.hasOwnProperty("component"))
                o.mComponent = static_cast<std::int64_t>(rOptions["component"].as<double>());
        }
        meshioplusplus::ColorizeResult r = meshioplusplus::colorize(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("vmin", r.mVMin);
        out.set("vmax", r.mVMax);
        out.set("location", r.mLocation);
        return out;
    });
}

val bake_texture_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::BakeTextureOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the bakeTexture options",
                                {"array", "width", "height", "cmap", "vmin", "vmax", "component"});
            if (rOptions.hasOwnProperty("array"))
                o.mArray = rOptions["array"].as<std::string>();
            if (rOptions.hasOwnProperty("width"))
                o.mWidth = static_cast<std::int64_t>(rOptions["width"].as<double>());
            if (rOptions.hasOwnProperty("height"))
                o.mHeight = static_cast<std::int64_t>(rOptions["height"].as<double>());
            if (rOptions.hasOwnProperty("cmap"))
                o.mCmap = rOptions["cmap"].as<std::string>();
            if (rOptions.hasOwnProperty("vmin"))
                o.mVMin = rOptions["vmin"].as<double>();
            if (rOptions.hasOwnProperty("vmax"))
                o.mVMax = rOptions["vmax"].as<double>();
            if (rOptions.hasOwnProperty("component"))
                o.mComponent = static_cast<std::int64_t>(rOptions["component"].as<double>());
        }
        meshioplusplus::BakeTextureResult r =
            meshioplusplus::bake_texture(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        val img = val::global("Uint8ClampedArray").new_(js_num(r.mImage.Size()));
        if (r.mImage.Size() > 0) {
            img.call<void>("set", val(emscripten::typed_memory_view(r.mImage.Size(),
                                                                    r.mImage.As<std::uint8_t>())));
        }
        out.set("image", img);
        out.set("width", static_cast<double>(o.mWidth));
        out.set("height", static_cast<double>(o.mHeight));
        out.set("vmin", r.mVMin);
        out.set("vmax", r.mVMax);
        out.set("coveredPixels", static_cast<double>(r.mCoveredPixels));
        val warns = val::array();
        for (const std::string& w : r.mWarnings)
            warns.call<void>("push", w);
        out.set("warnings", warns);
        return out;
    });
}

// thickness (roadmap 3.1.4): wall thickness or clearance per facet by a ray
// along its normal; options {other, direction ("auto" | "inward" |
// "outward"), maxDistance, threshold, region, regionOther}, all optional.
val thickness_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ThicknessOptions o;
        val other = val::undefined();
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the thickness options",
                {"other", "direction", "maxDistance", "threshold", "region", "regionOther",
                 "method", "coneAngle", "coneRays", "twoSided", "maxNormalDeviation"});
            if (rOptions.hasOwnProperty("other"))
                other = rOptions["other"];
            if (rOptions.hasOwnProperty("direction")) {
                const std::string d = rOptions["direction"].as<std::string>();
                if (d == "inward")
                    o.mDirection = meshioplusplus::ThicknessDirection::Inward;
                else if (d == "outward")
                    o.mDirection = meshioplusplus::ThicknessDirection::Outward;
                else if (d != "auto")
                    throw std::invalid_argument(
                        "meshio++: thickness: direction must be 'auto', 'inward' or 'outward'");
            }
            if (rOptions.hasOwnProperty("maxDistance"))
                o.mMaxDistance = rOptions["maxDistance"].as<double>();
            if (rOptions.hasOwnProperty("threshold"))
                o.mThreshold = rOptions["threshold"].as<double>();
            if (rOptions.hasOwnProperty("region"))
                o.mRegion = rOptions["region"].as<std::string>();
            if (rOptions.hasOwnProperty("regionOther"))
                o.mRegionTarget = rOptions["regionOther"].as<std::string>();
            if (rOptions.hasOwnProperty("method"))
                o.mMethod = meshioplusplus::thickness_method_from_name(
                    rOptions["method"].as<std::string>());
            if (rOptions.hasOwnProperty("coneAngle"))
                o.mConeAngleDeg = rOptions["coneAngle"].as<double>();
            if (rOptions.hasOwnProperty("coneRays"))
                o.mConeRays = static_cast<std::int64_t>(rOptions["coneRays"].as<double>());
            if (rOptions.hasOwnProperty("twoSided"))
                o.mTwoSided = rOptions["twoSided"].as<bool>();
            if (rOptions.hasOwnProperty("maxNormalDeviation"))
                o.mMaxNormalDeviationDeg = rOptions["maxNormalDeviation"].as<double>();
        }
        const bool two = !other.isUndefined() && !other.isNull();
        const meshioplusplus::Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::ThicknessResult r =
            two ? meshioplusplus::thickness(mesh, val_to_mesh(other), o)
                : meshioplusplus::thickness(mesh, o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("direction", std::string(r.mDirection == meshioplusplus::ThicknessDirection::Outward
                                             ? "outward"
                                             : "inward"));
        out.set("numCells", static_cast<double>(r.mNumCells));
        out.set("numHit", static_cast<double>(r.mNumHit));
        out.set("numMissed", static_cast<double>(r.mNumMissed));
        out.set("numBelow", static_cast<double>(r.mNumBelow));
        out.set("min", r.mMin);
        out.set("max", r.mMax);
        out.set("mean", r.mMean);
        out.set("minCell", static_cast<double>(r.mMinCell));
        out.set("minPoint", float64_array_from(r.mMinPoint.data(), 3));
        out.set("maxDistance", r.mMaxDistance);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        out.set("method",
                std::string(r.mMethod == meshioplusplus::ThicknessMethod::Sphere ? "sphere"
                            : r.mMethod == meshioplusplus::ThicknessMethod::Cone ? "cone"
                                                                                 : "ray"));
        out.set("p2", r.mP2);
        out.set("p95", r.mP95);
        return out;
    });
}

void init_js_ops_data() {
    emscripten::function("computeBandwidth", &compute_bandwidth_js);
    emscripten::function("diff", &diff_js);
    emscripten::function("meshesEqual", &meshes_equal_js);
    emscripten::function("interpolate", &interpolate_js);
    emscripten::function("conservativeInterpolate", &conservative_interpolate_js);
    emscripten::function("selectRegion", &select_region_js);
    emscripten::function("boundaryLayer", &boundary_layer_js);
    emscripten::function("extrude", &extrude_js);
    emscripten::function("revolve", &revolve_js);
    emscripten::function("mirror", &mirror_js);
    emscripten::function("findIntersections", &find_intersections_js);
    emscripten::function("thickness", &thickness_js);
    emscripten::function("deviation", &deviation_js);
    emscripten::function("deviationRegions", &deviation_regions_js);
    emscripten::function("exaggerate", &exaggerate_js);
    emscripten::function("colorize", &colorize_js);
    emscripten::function("bakeTexture", &bake_texture_js);
    emscripten::function("checkCurvedJacobian", &check_curved_jacobian_js);
    emscripten::function("untangleCurved", &untangle_curved_js);
    emscripten::function("sweepPath", &sweep_path_js);
    emscripten::function("loft", &loft_js);
    emscripten::function("sweepHex", &sweep_hex_js);
    emscripten::function("cleanQuads", &clean_quads_js);
    emscripten::function("pillowHex", &pillow_hex_js);
    emscripten::function("partitionLabels", &partition_labels_js);
    emscripten::function("stats", &stats_js);
    emscripten::function("dataDrop", &data_drop_js);
    emscripten::function("dataKeep", &data_keep_js);
    emscripten::function("dataRename", &data_rename_js);
    emscripten::function("setsToData", &sets_to_data_js);
    emscripten::function("dataToSets", &data_to_sets_js);
    emscripten::function("dataPointToCell", &data_point_to_cell_js);
    emscripten::function("dataCellToPoint", &data_cell_to_point_js);
    emscripten::function("dataCalc", &data_calc_js);
    emscripten::function("dataCondition", &data_condition_js);
    emscripten::function("tensorInvariants", &tensor_invariants_js);
    emscripten::function("dataInfo", &data_info_js);
    emscripten::function("dataIntegrate", &data_integrate_js);
}

}  // namespace meshioplusplus_js
