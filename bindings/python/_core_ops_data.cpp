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

// The `_core` bindings of sequences, partitions, data arrays and comparisons.
#include <cmath>
#include <cstring>
#include <string>
#include <tuple>
#include <vector>

// External includes
#include <pybind11/pybind11.h>

// Project includes
#include "meshioplusplus/operations/data_average.hpp"
#include "meshioplusplus/operations/data_calc.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/operations/data_condition.hpp"
#include "meshioplusplus/operations/tensor_invariants.hpp"
#include "meshioplusplus/operations/data_info.hpp"
#include "meshioplusplus/operations/data_integrate.hpp"
#include "meshioplusplus/operations/data_manage.hpp"
#include "meshioplusplus/operations/diff.hpp"
#include "meshioplusplus/operations/partition.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "meshioplusplus/operations/stats.hpp"
#include "_core_internal.hpp"

namespace meshioplusplus_py {

void bind_core_ops_data(py::module_& m) {
    // The sequence layer's pure units, exposed so the Python twins in
    // `_sequence.py` are pinned against these rather than transcribed and
    // hoped for (the `pipeline_op_table` / `refine_mask_table` / `colormap_table`
    // precedent). A natural-numeric comparator and a glob matcher that disagree
    // across the boundary would order a transient dataset differently depending
    // on which engine ran it -- silently.
    m.def("sequence_natural_less", &meshioplusplus::sequence_natural_less, py::arg("a"),
          py::arg("b"));
    m.def("sequence_glob_match", &meshioplusplus::sequence_glob_match, py::arg("pattern"),
          py::arg("name"));
    m.def("sequence_expand_pattern", &meshioplusplus::sequence_expand_pattern, py::arg("pattern"),
          py::arg("index"), py::arg("count"));

    // The plan for a sequence: the ordered entries with their time values and
    // where each came from. Reads no heavy data.
    m.def(
        "sequence_entries",
        [](const std::vector<std::string>& paths, const std::string& pattern,
           const std::string& file_format, const std::vector<double>& times,
           const std::string& time_from, bool sort) {
            meshioplusplus::SequenceInput in;
            in.mPaths = paths;
            in.mPattern = pattern;
            in.mFormat = file_format;
            in.mTimes = times;
            in.mTimeFrom = meshioplusplus::sequence_time_from_name(time_from);
            in.mSortExplicit = sort;
            py::list out;
            for (const meshioplusplus::SequenceEntry& e : meshioplusplus::sequence_expand(in)) {
                py::dict d;
                d["path"] = e.mPath;
                d["step"] = e.mStep;
                d["time"] = e.mTime;
                d["time_source"] = meshioplusplus::sequence_time_source_name(e.mTimeSource);
                out.append(d);
            }
            return out;
        },
        py::arg("paths") = std::vector<std::string>{}, py::arg("pattern") = "",
        py::arg("file_format") = "", py::arg("times") = std::vector<double>{},
        py::arg("time_from") = "auto", py::arg("sort") = false);

    // Partition into nparts balanced pieces (SFC or KaHIP). Returns a list of
    // dicts {part_id, mesh, point_map, cell_maps}. See operations/partition.hpp.
    m.def(
        "partition",
        [](py::object pymesh, int nparts, const std::string& method, double imbalance,
           const std::string& mode, int seed, bool record_ids, int ghost_layers,
           const std::string& weights_key, bool connected_parts) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::PartitionOptions options;
            options.mNParts = nparts;
            options.mMethodName = method;
            options.mImbalance = imbalance;
            options.mMode = meshioplusplus::partition_mode_from_name(mode);
            options.mSeed = seed;
            options.mRecordIds = record_ids;
            options.mGhostLayers = ghost_layers;
            options.mWeightsKey = weights_key;
            options.mConnectedParts = connected_parts;
            meshioplusplus::PartitionResult r =
                core_nogil([&] { return meshioplusplus::partition(cpp, options); });
            py::list pieces;
            for (meshioplusplus::PartitionPiece& p : r.mPieces) {
                py::dict d;
                d["part_id"] = p.mPartId;
                d["mesh"] = meshioplusplus_py::mesh_to_py(std::move(p.mMesh));
                d["point_map"] = meshioplusplus_py::numpy_from_ndarray(std::move(p.mPointMap));
                py::list cell_maps;
                for (meshioplusplus::NDArray& a : p.mCellMaps)
                    cell_maps.append(meshioplusplus_py::numpy_from_ndarray(std::move(a)));
                d["cell_maps"] = cell_maps;
                pieces.append(d);
            }
            return pieces;
        },
        py::arg("mesh"), py::arg("nparts"), py::arg("method") = "auto", py::arg("imbalance") = 0.03,
        py::arg("mode") = "eco", py::arg("seed") = 0, py::arg("record_ids") = false,
        py::arg("ghost_layers") = 0, py::arg("weights_key") = "",
        py::arg("connected_parts") = false);

    // The per-cell part assignment only (block-aligned Int64 arrays). See
    // operations/partition.hpp.
    m.def(
        "partition_labels",
        [](py::object pymesh, int nparts, const std::string& method, double imbalance,
           const std::string& mode, int seed, const std::string& weights_key,
           bool connected_parts) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::PartitionOptions options;
            options.mNParts = nparts;
            options.mMethodName = method;
            options.mImbalance = imbalance;
            options.mMode = meshioplusplus::partition_mode_from_name(mode);
            options.mSeed = seed;
            options.mWeightsKey = weights_key;
            options.mConnectedParts = connected_parts;
            std::vector<meshioplusplus::NDArray> labels =
                core_nogil([&] { return meshioplusplus::partition_labels(cpp, options); });
            py::list out;
            for (meshioplusplus::NDArray& a : labels)
                out.append(meshioplusplus_py::numpy_from_ndarray(std::move(a)));
            return out;
        },
        py::arg("mesh"), py::arg("nparts"), py::arg("method") = "auto", py::arg("imbalance") = 0.03,
        py::arg("mode") = "eco", py::arg("seed") = 0, py::arg("weights_key") = "",
        py::arg("connected_parts") = false);

    // Geometric statistics (read-only). Returns a dict of the StatsReport fields.
    // See operations/stats.hpp.
    m.def(
        "compute_stats",
        [](py::object pymesh) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::StatsReport r =
                core_nogil([&] { return meshioplusplus::compute_stats(cpp); });
            py::dict out;
            out["num_points"] = r.mNumPoints;
            out["num_cells"] = r.mNumCells;
            out["bbox_min"] = py::make_tuple(r.mBBoxMin[0], r.mBBoxMin[1], r.mBBoxMin[2]);
            out["bbox_max"] = py::make_tuple(r.mBBoxMax[0], r.mBBoxMax[1], r.mBBoxMax[2]);
            out["extent"] = py::make_tuple(r.mExtent[0], r.mExtent[1], r.mExtent[2]);
            out["centroid"] = py::make_tuple(r.mCentroid[0], r.mCentroid[1], r.mCentroid[2]);
            py::dict counts;
            for (const auto& kv : r.mCellTypeCounts)
                counts[py::str(kv.first)] = kv.second;
            out["cell_type_counts"] = counts;
            out["total_area"] = r.mTotalArea;
            out["signed_volume"] = r.mSignedVolume;
            out["unsigned_volume"] = r.mUnsignedVolume;
            out["num_inverted"] = r.mNumInverted;
            return out;
        },
        py::arg("mesh"));

    // --- data operations ---------------------------------------------------
    // Operations on the point_data / cell_data / field_data arrays rather than
    // on the geometry. Enums cross as strings (the same names the CLIs and the
    // WASM binding use). See operations/data_*.hpp.

    // Array management: keep / drop / rename, applied in that order. Returns a
    // dict {mesh, dropped, renamed}. See operations/data_manage.hpp.
    m.def(
        "data_manage",
        [](py::object pymesh, const std::vector<std::pair<std::string, std::string>>& keep,
           const std::vector<std::pair<std::string, std::string>>& drop,
           const std::vector<std::tuple<std::string, std::string, std::string>>& rename,
           bool ignore_missing) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::DataManageOptions opts;
            opts.ignore_missing = ignore_missing;
            for (const auto& kv : keep)
                opts.keep.push_back(meshioplusplus::DataKey{
                    meshioplusplus::data_location_from_name(kv.first), kv.second});
            for (const auto& kv : drop)
                opts.drop.push_back(meshioplusplus::DataKey{
                    meshioplusplus::data_location_from_name(kv.first), kv.second});
            for (const auto& t : rename)
                opts.rename.push_back(meshioplusplus::DataRename{
                    meshioplusplus::data_location_from_name(std::get<0>(t)), std::get<1>(t),
                    std::get<2>(t)});
            meshioplusplus::DataManageResult r =
                core_nogil([&] { return meshioplusplus::data_manage(cpp, opts); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["dropped"] = py::cast(r.mDropped);
            py::list renamed;
            for (const auto& kv : r.mRenamed)
                renamed.append(py::make_tuple(kv.first, kv.second));
            out["renamed"] = renamed;
            return out;
        },
        py::arg("mesh"), py::arg("keep") = std::vector<std::pair<std::string, std::string>>{},
        py::arg("drop") = std::vector<std::pair<std::string, std::string>>{},
        py::arg("rename") = std::vector<std::tuple<std::string, std::string, std::string>>{},
        py::arg("ignore_missing") = false);

    // point_data -> cell_data averaging. See operations/data_average.hpp.
    m.def(
        "point_data_to_cell_data",
        [](py::object pymesh, const std::vector<std::string>& names, const std::string& prefix,
           const std::string& suffix, bool overwrite, const std::string& nan_policy,
           double nan_replacement) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::DataAverageOptions opts;
            opts.names = names;
            opts.prefix = prefix;
            opts.suffix = suffix;
            opts.overwrite = overwrite;
            opts.nan_policy = meshioplusplus::nan_policy_from_name(nan_policy);
            opts.nan_replacement = nan_replacement;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::point_data_to_cell_data(cpp, opts); }));
        },
        py::arg("mesh"), py::arg("names") = std::vector<std::string>{}, py::arg("prefix") = "",
        py::arg("suffix") = "", py::arg("overwrite") = true, py::arg("nan_policy") = "ignore",
        py::arg("nan_replacement") = 0.0);

    // cell_data -> point_data averaging. See operations/data_average.hpp.
    m.def(
        "cell_data_to_point_data",
        [](py::object pymesh, const std::vector<std::string>& names, const std::string& weight,
           const std::string& prefix, const std::string& suffix, bool overwrite,
           const std::string& nan_policy, double nan_replacement) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::DataAverageOptions opts;
            opts.names = names;
            opts.weight = meshioplusplus::cell_point_weight_from_name(weight);
            opts.prefix = prefix;
            opts.suffix = suffix;
            opts.overwrite = overwrite;
            opts.nan_policy = meshioplusplus::nan_policy_from_name(nan_policy);
            opts.nan_replacement = nan_replacement;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::cell_data_to_point_data(cpp, opts); }));
        },
        py::arg("mesh"), py::arg("names") = std::vector<std::string>{},
        py::arg("weight") = "uniform", py::arg("prefix") = "", py::arg("suffix") = "",
        py::arg("overwrite") = true, py::arg("nan_policy") = "ignore",
        py::arg("nan_replacement") = 0.0);

    // Elementwise expression evaluator. See operations/data_calc.hpp.
    m.def(
        "data_calc",
        [](py::object pymesh, const std::string& expression, const std::string& location,
           const std::string& output, bool overwrite) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::DataCalcOptions opts;
            opts.location = meshioplusplus::data_location_from_name(location);
            opts.output = output;
            opts.overwrite = overwrite;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::data_calc(cpp, expression, opts); }));
        },
        py::arg("mesh"), py::arg("expression"), py::arg("location") = "point",
        py::arg("output") = "", py::arg("overwrite") = false);

    // Value conditioning (clamp / normalize / standardize).
    // See operations/data_condition.hpp.
    m.def(
        "data_condition",
        [](py::object pymesh, const std::string& location, const std::vector<std::string>& names,
           const std::string& mode, const std::string& scope, double lo, double hi,
           const std::string& nan_policy, double nan_replacement, const std::string& suffix,
           bool preserve_dtype) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::DataConditionOptions opts;
            opts.location = meshioplusplus::data_location_from_name(location);
            opts.names = names;
            opts.mode = meshioplusplus::condition_mode_from_name(mode);
            opts.scope = meshioplusplus::condition_scope_from_name(scope);
            opts.lo = lo;
            opts.hi = hi;
            opts.nan_policy = meshioplusplus::nan_policy_from_name(nan_policy);
            opts.nan_replacement = nan_replacement;
            opts.suffix = suffix;
            opts.preserve_dtype = preserve_dtype;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::data_condition(cpp, opts); }));
        },
        py::arg("mesh"), py::arg("location") = "point",
        py::arg("names") = std::vector<std::string>{}, py::arg("mode") = "clamp",
        py::arg("scope") = "component", py::arg("lo") = 0.0, py::arg("hi") = 1.0,
        py::arg("nan_policy") = "ignore", py::arg("nan_replacement") = 0.0, py::arg("suffix") = "",
        py::arg("preserve_dtype") = true);

    // von Mises / principal / hydrostatic / deviatoric of a tensor array.
    // See operations/tensor_invariants.hpp.
    m.def(
        "tensor_invariants",
        [](py::object pymesh, const std::string& location, const std::vector<std::string>& names,
           const std::string& outputs, const std::string& prefix, const std::string& suffix,
           bool overwrite) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::TensorInvariantsOptions opts;
            opts.location = meshioplusplus::data_location_from_name(location);
            opts.names = names;
            opts.outputs = outputs.empty() ? meshioplusplus::TensorInvariant::All
                                           : meshioplusplus::tensor_invariant_from_name(outputs);
            opts.prefix = prefix;
            opts.suffix = suffix;
            opts.overwrite = overwrite;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::tensor_invariants(cpp, opts); }));
        },
        py::arg("mesh"), py::arg("location") = "point",
        py::arg("names") = std::vector<std::string>{}, py::arg("outputs") = "",
        py::arg("prefix") = "", py::arg("suffix") = "", py::arg("overwrite") = true);

    // Read-only per-array data summary. Returns a list of dicts, one per array.
    // See operations/data_info.hpp.
    m.def(
        "data_info",
        [](py::object pymesh) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::DataInfoReport r =
                core_nogil([&] { return meshioplusplus::data_info(cpp); });
            py::list arrays;
            for (const meshioplusplus::DataArrayInfo& a : r.mArrays) {
                py::dict d;
                d["location"] = meshioplusplus::data_location_name(a.mLocation);
                d["name"] = a.mName;
                d["dtype"] = meshioplusplus::dtype_numpy_str(a.mDtype);
                d["shape"] = py::cast(a.mShape);
                d["num_blocks"] = a.mNumBlocks;
                d["num_entries"] = a.mNumEntries;
                d["num_components"] = a.mNumComponents;
                d["num_values"] = a.mNumValues;
                d["min"] = a.mMin;
                d["max"] = a.mMax;
                d["mean"] = a.mMean;
                d["min_per_component"] = py::cast(a.mMinPerComponent);
                d["max_per_component"] = py::cast(a.mMaxPerComponent);
                d["mean_per_component"] = py::cast(a.mMeanPerComponent);
                d["num_nan"] = a.mNumNan;
                d["num_inf"] = a.mNumInf;
                d["num_finite"] = a.mNumFinite;
                d["inconsistent_blocks"] = a.mInconsistentBlocks;
                arrays.append(d);
            }
            return arrays;
        },
        py::arg("mesh"));

    // Cell-measure-weighted field integration (total/mean, whole mesh and
    // per named Cell region). Returns a list of dicts, one per array. See
    // operations/data_integrate.hpp.
    m.def(
        "data_integrate",
        [](py::object pymesh, py::object arrays) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::DataIntegrateOptions opts;
            if (!arrays.is_none())
                opts.mArrayNames = py::cast<std::vector<std::string>>(arrays);
            meshioplusplus::DataIntegrateReport r =
                core_nogil([&] { return meshioplusplus::data_integrate(cpp, opts); });

            auto region_dict = [](const meshioplusplus::FieldIntegralRegion& reg) {
                py::dict d;
                d["name"] = reg.mName;
                d["num_cells"] = reg.mNumCells;
                d["num_skipped"] = reg.mNumSkipped;
                d["domain_measure_per_component"] = py::cast(reg.mDomainMeasurePerComponent);
                d["total_per_component"] = py::cast(reg.mTotalPerComponent);
                d["mean_per_component"] = py::cast(reg.mMeanPerComponent);
                d["num_nan_per_component"] = py::cast(reg.mNumNanPerComponent);
                return d;
            };

            py::list out;
            for (const meshioplusplus::FieldIntegralArray& a : r.mArrays) {
                py::dict d;
                d["name"] = a.mName;
                d["num_components"] = a.mNumComponents;
                d["domain"] = region_dict(a.mDomain);
                py::list regions;
                for (const meshioplusplus::FieldIntegralRegion& reg : a.mRegions)
                    regions.append(region_dict(reg));
                d["regions"] = regions;
                out.append(d);
            }
            return out;
        },
        py::arg("mesh"), py::arg("arrays") = py::none());

    // Mesh comparison ("diff"). Returns a nested dict mirroring DiffReport, with
    // an overall verdict string. See operations/diff.hpp.
    m.def(
        "diff",
        [](py::object pymesh_a, py::object pymesh_b, double atol, double rtol, bool unordered,
           std::int64_t max_reported) {
            auto a_in = core_mesh_in(pymesh_a);
            [[maybe_unused]] auto& refs_a = a_in.mRefs;
            auto& a = a_in.mMesh;
            auto b_in = core_mesh_in(pymesh_b);
            [[maybe_unused]] auto& refs_b = b_in.mRefs;
            auto& b = b_in.mMesh;
            meshioplusplus::DiffOptions opts;
            opts.atol = atol;
            opts.rtol = rtol;
            opts.unordered = unordered;
            opts.max_reported = max_reported;
            meshioplusplus::DiffReport rep =
                core_nogil([&] { return meshioplusplus::diff(a, b, opts); });

            auto array_diff = [](const meshioplusplus::ArrayDiff& ad) {
                py::dict d;
                d["name"] = ad.mName;
                d["shape_mismatch"] = ad.mShapeMismatch;
                d["size_a"] = ad.mSizeA;
                d["size_b"] = ad.mSizeB;
                d["max_abs_error"] = ad.mMaxAbsError;
                d["max_rel_error"] = ad.mMaxRelError;
                d["worst_index"] = ad.mWorstIndex;
                d["num_exceeding"] = ad.mNumExceeding;
                d["exact"] = ad.mExact;
                return d;
            };
            auto data_diff = [&](const meshioplusplus::DataDiff& dd) {
                py::dict d;
                py::list only_a, only_b, shared;
                for (const std::string& s : dd.mOnlyInA)
                    only_a.append(s);
                for (const std::string& s : dd.mOnlyInB)
                    only_b.append(s);
                for (const meshioplusplus::ArrayDiff& ad : dd.mShared)
                    shared.append(array_diff(ad));
                d["only_in_a"] = only_a;
                d["only_in_b"] = only_b;
                d["shared"] = shared;
                return d;
            };

            py::dict out;
            out["verdict"] = meshioplusplus::diff_verdict_name(rep.mVerdict);
            out["unordered"] = rep.mUnordered;
            out["correspondence_failed"] = rep.mCorrespondenceFailed;
            out["point_count_mismatch"] = rep.mPointCountMismatch;
            out["num_points_a"] = rep.mNumPointsA;
            out["num_points_b"] = rep.mNumPointsB;
            out["points"] = array_diff(rep.mPoints);
            out["block_count_mismatch"] = rep.mBlockCountMismatch;
            out["num_blocks_a"] = rep.mNumBlocksA;
            out["num_blocks_b"] = rep.mNumBlocksB;
            py::list blocks;
            for (const meshioplusplus::BlockDiff& bd : rep.mBlocks) {
                py::dict d;
                d["block"] = bd.mBlock;
                d["type_a"] = bd.mTypeA;
                d["type_b"] = bd.mTypeB;
                d["count_a"] = bd.mCountA;
                d["count_b"] = bd.mCountB;
                d["type_mismatch"] = bd.mTypeMismatch;
                d["count_mismatch"] = bd.mCountMismatch;
                d["conn_mismatch_count"] = bd.mConnMismatchCount;
                py::list firsts;
                for (std::int64_t f : bd.mFirstMismatches)
                    firsts.append(f);
                d["first_mismatches"] = firsts;
                blocks.append(d);
            }
            out["blocks"] = blocks;
            out["point_data"] = data_diff(rep.mPointData);
            out["cell_data"] = data_diff(rep.mCellData);
            out["field_data"] = data_diff(rep.mFieldData);
            py::dict regions;
            regions["only_in_a"] = py::cast(rep.mRegions.mOnlyInA);
            regions["only_in_b"] = py::cast(rep.mRegions.mOnlyInB);
            regions["changed"] = py::cast(rep.mRegions.mChanged);
            out["regions"] = regions;
            py::list messages;
            for (const std::string& s : rep.mMessages)
                messages.append(s);
            out["messages"] = messages;
            return out;
        },
        py::arg("mesh_a"), py::arg("mesh_b"), py::arg("atol") = 1e-12, py::arg("rtol") = 1e-9,
        py::arg("unordered") = false, py::arg("max_reported") = 10);

    // Convenience boolean: are two meshes equal within tolerance (ordered)?
    m.def(
        "meshes_equal",
        [](py::object pymesh_a, py::object pymesh_b, double atol, double rtol) {
            auto a_in = core_mesh_in(pymesh_a);
            [[maybe_unused]] auto& refs_a = a_in.mRefs;
            auto& a = a_in.mMesh;
            auto b_in = core_mesh_in(pymesh_b);
            [[maybe_unused]] auto& refs_b = b_in.mRefs;
            auto& b = b_in.mMesh;
            return core_nogil([&] { return meshioplusplus::meshes_equal(a, b, atol, rtol); });
        },
        py::arg("mesh_a"), py::arg("mesh_b"), py::arg("atol") = 1e-12, py::arg("rtol") = 1e-9);
}

}  // namespace meshioplusplus_py
