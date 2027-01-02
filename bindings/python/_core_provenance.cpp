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

// The `_core` bindings of the sets, the provenance scopes and the integration-point conversions.
#include <cmath>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

// External includes
#include <pybind11/pybind11.h>

// Project includes
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/formats/netgen.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/operations/data_manage.hpp"
#include "meshioplusplus/operations/ip_ops.hpp"
#include "meshioplusplus/operations/side_data.hpp"
#include "_core_internal.hpp"

namespace meshioplusplus_py {

void bind_core_provenance(py::module_& m) {
    // Region-backed sets/data conversions accept ragged geometry unchanged.
    m.def(
        "sets_to_data",
        [](py::object mesh, const std::string& location, const std::optional<std::string>& name,
           const std::string& join, const std::vector<std::string>& order) {
            meshioplusplus_py::PyMeshRefs refs;
            auto cpp = meshioplusplus_py::py_to_mesh(mesh, refs, true, true);
            return meshioplusplus_py::mesh_to_py(core_nogil([&] {
                return meshioplusplus::sets_to_data(
                    cpp, meshioplusplus::data_location_from_name(location), name, join, order);
            }));
        },
        py::arg("mesh"), py::arg("location"), py::arg("name") = py::none(), py::arg("join") = "-",
        py::arg("order") = std::vector<std::string>{});
    m.def(
        "data_to_sets",
        [](py::object mesh, const std::string& location, const std::string& key) {
            meshioplusplus_py::PyMeshRefs refs;
            auto cpp = meshioplusplus_py::py_to_mesh(mesh, refs, true, true);
            return meshioplusplus_py::mesh_to_py(core_nogil([&] {
                return meshioplusplus::data_to_sets(
                    cpp, meshioplusplus::data_location_from_name(location), key);
            }));
        },
        py::arg("mesh"), py::arg("location"), py::arg("key"));
    // Netgen's periodic arrays are numeric field data in the native Mesh. The
    // Python API keeps its historical mesh.info representation at this boundary.
    m.def("netgen_write",
          [](const std::string& path, py::object pymesh, const std::string& float_fmt) {
              auto cpp_in = core_mesh_in(pymesh);
              [[maybe_unused]] auto& refs = cpp_in.mRefs;
              auto& cpp = cpp_in.mMesh;
              const py::object info_obj = pymesh.attr("info");
              if (py::isinstance<py::dict>(info_obj)) {
                  const py::dict info = info_obj.cast<py::dict>();
                  for (const char* key : {"netgen:identifications", "netgen:identificationtypes"})
                      if (info.contains(key) && !info[key].is_none())
                          cpp.AddFieldData(
                              key, meshioplusplus_py::view_from_numpy(
                                       meshioplusplus_py::ensure_contiguous(info[key], refs)));
              }
              core_nogil([&] { return meshioplusplus::write_netgen(path, cpp, float_fmt); });
          });
    m.def("netgen_read", guard_read("netgen", [](const std::string& path) {
              py::object mesh = meshioplusplus_py::mesh_to_py(
                  core_nogil([&] { return meshioplusplus::read_netgen(path); }));
              py::dict fields = mesh.attr("field_data").cast<py::dict>();
              py::dict info;
              for (const char* key : {"netgen:identifications", "netgen:identificationtypes"})
                  if (fields.contains(key)) {
                      info[key] = fields[key];
                      fields.attr("pop")(key);
                  }
              if (!info.empty())
                  mesh.attr("info") = info;
              return mesh;
          }));

    // Provenance bridge (v10.16.0): keeps Python's `_provenance.scope` and the
    // C++ writers' `detail::ProvenanceScope` reading from the SAME thread-local
    // state, so a scope opened from Python is honoured by every `_core.<fmt>_write`
    // call -- without this, opting in from Python would silently produce Off-mode
    // output for every C++-backed writer (~40 of the 44 formats), since C++'s own
    // thread-local state is otherwise never told Python opened anything.
    //
    // A thread-local stack of owned scopes on this side mirrors Python's own list-
    // based stack one-for-one: `push` constructs and keeps one alive, `pop`
    // destroys the most recently pushed one (LIFO), which is what makes nesting
    // work identically to a plain `ProvenanceScope` used directly from C++.
    m.def("provenance_scope_push", [](int mode, py::dict record) {
        using meshioplusplus::detail::ProvenanceMode;
        using meshioplusplus::detail::ProvenanceNote;
        using meshioplusplus::detail::ProvenanceRecord;
        ProvenanceRecord rec;
        auto get_str = [&](const char* key) -> std::string {
            return record.contains(key) ? py::cast<std::string>(record[key]) : std::string();
        };
        rec.mSourcePath = get_str("source_path");
        rec.mSourceFormat = get_str("source_format");
        rec.mTargetFormat = get_str("target_format");
        rec.mEncoding = get_str("encoding");
        rec.mCodec = get_str("codec");
        rec.mFloatFormat = get_str("float_format");
        rec.mTimestamp = get_str("timestamp");
        if (record.contains("operations"))
            for (auto op : record["operations"])
                rec.mOperations.push_back(py::cast<std::string>(op));
        if (record.contains("notes"))
            for (auto n : record["notes"]) {
                auto pair = py::cast<py::tuple>(n);
                rec.mNotes.push_back(
                    ProvenanceNote{py::cast<std::string>(pair[0]), py::cast<std::string>(pair[1])});
            }
        meshioplusplus_py::provenance_scope_stack().push_back(
            std::make_unique<meshioplusplus::detail::ProvenanceScope>(
                static_cast<ProvenanceMode>(mode), std::move(rec)));
    });
    m.def("provenance_scope_pop", []() {
        auto& stack = meshioplusplus_py::provenance_scope_stack();
        if (!stack.empty())
            stack.pop_back();
    });
    m.def("provenance_note", [](const std::string& category, const std::string& detail) {
        meshioplusplus::detail::provenance_note(category, detail);
    });
    m.def("provenance_set_source", [](const std::string& path, const std::string& format) {
        meshioplusplus::detail::provenance_set_source(path, format);
    });
    m.def("provenance_set_target", [](const std::string& format, const std::string& encoding,
                                      const std::string& codec, const std::string& float_format) {
        meshioplusplus::detail::provenance_set_target(format, encoding, codec, float_format);
    });
    m.def("provenance_add_operation", [](const std::string& rendered) {
        meshioplusplus::detail::provenance_add_operation(rendered);
    });
    m.def("provenance_current_mode",
          []() { return static_cast<int>(meshioplusplus::detail::current_provenance_mode()); });
    m.def("provenance_begin_write", []() { meshioplusplus::detail::provenance_begin_write(); });
    m.def("provenance_default_mode",
          []() { return static_cast<int>(meshioplusplus::detail::default_provenance_mode()); });
    m.def("provenance_set_default_mode", [](int mode) {
        if (mode < 0 || mode > 2)
            throw std::invalid_argument("meshio++: unknown provenance mode " +
                                        std::to_string(mode));
        meshioplusplus::detail::set_default_provenance_mode(
            static_cast<meshioplusplus::detail::ProvenanceMode>(mode));
    });
    m.def("provenance_current_record", []() {
        const auto& rec = meshioplusplus::detail::current_provenance();
        py::dict out;
        out["source_path"] = rec.mSourcePath;
        out["source_format"] = rec.mSourceFormat;
        out["target_format"] = rec.mTargetFormat;
        out["encoding"] = rec.mEncoding;
        out["codec"] = rec.mCodec;
        out["float_format"] = rec.mFloatFormat;
        out["timestamp"] = rec.mTimestamp;
        out["operations"] = rec.mOperations;
        py::list notes;
        for (const auto& n : rec.mNotes)
            notes.append(py::make_tuple(n.mCategory, n.mDetail));
        out["notes"] = notes;
        return out;
    });
    m.def(
        "read_provenance_lines",
        [](const std::string& path, std::size_t max_bytes) {
            auto r = core_nogil(
                [&] { return meshioplusplus::detail::read_provenance_lines(path, max_bytes); });
            return py::make_tuple(r.mLines, r.mRecognised);
        },
        py::arg("path"), py::arg("max_bytes") = 8192);
    m.def("provenance_lines", [](int tier) {
        return meshioplusplus::detail::provenance_lines(
            static_cast<meshioplusplus::detail::SlotTier>(tier));
    });
    m.def(
        "sides_to_cells",
        [](py::handle pymesh, const std::string& region) {
            meshioplusplus_py::PyMeshRefs refs;
            auto m = meshioplusplus_py::py_to_mesh(pymesh, refs, /*lenient_field_data=*/true,
                                                   /*allow_ragged=*/true);
            meshioplusplus::SidesToCellsOptions opts;
            opts.mRegion = region;
            auto res = core_nogil([&] { return meshioplusplus::sides_to_cells(m, opts); });
            py::dict report;
            report["num_facets"] = res.mNumFacets;
            report["warnings"] = res.mWarnings;
            return py::make_tuple(meshioplusplus_py::mesh_to_py(std::move(res.mMesh)),
                                  std::move(report));
        },
        py::arg("mesh"), py::arg("region") = "");
    m.def(
        "cells_to_sides",
        [](py::handle pymesh, const std::string& region_name, bool drop_facet_blocks) {
            meshioplusplus_py::PyMeshRefs refs;
            auto m = meshioplusplus_py::py_to_mesh(pymesh, refs, /*lenient_field_data=*/true,
                                                   /*allow_ragged=*/true);
            meshioplusplus::CellsToSidesOptions opts;
            opts.mRegionName = region_name;
            opts.mDropFacetBlocks = drop_facet_blocks;
            auto res = core_nogil([&] { return meshioplusplus::cells_to_sides(m, opts); });
            py::dict report;
            report["num_sides"] = res.mNumSides;
            report["warnings"] = res.mWarnings;
            return py::make_tuple(meshioplusplus_py::mesh_to_py(std::move(res.mMesh)),
                                  std::move(report));
        },
        py::arg("mesh"), py::arg("region_name") = "", py::arg("drop_facet_blocks") = false);
    m.def(
        "ip_to_points",
        [](py::handle pymesh, const std::vector<std::string>& arrays, bool drop_source) {
            meshioplusplus_py::PyMeshRefs refs;
            auto m = meshioplusplus_py::py_to_mesh(pymesh, refs, /*lenient_field_data=*/true,
                                                   /*allow_ragged=*/true);
            meshioplusplus::IpToPointsOptions opts;
            opts.mArrays = arrays;
            opts.mDropSource = drop_source;
            auto res = core_nogil([&] { return meshioplusplus::ip_to_points(m, opts); });
            py::dict report;
            report["converted"] = res.mConverted;
            report["warnings"] = res.mWarnings;
            return py::make_tuple(meshioplusplus_py::mesh_to_py(std::move(res.mMesh)),
                                  std::move(report));
        },
        py::arg("mesh"), py::arg("arrays") = std::vector<std::string>{},
        py::arg("drop_source") = false);
    m.def(
        "ip_to_cells",
        [](py::handle pymesh, const std::vector<std::string>& arrays, bool drop_metadata) {
            meshioplusplus_py::PyMeshRefs refs;
            auto m = meshioplusplus_py::py_to_mesh(pymesh, refs, /*lenient_field_data=*/true,
                                                   /*allow_ragged=*/true);
            meshioplusplus::IpToCellsOptions opts;
            opts.mArrays = arrays;
            opts.mDropMetadata = drop_metadata;
            auto res = core_nogil([&] { return meshioplusplus::ip_to_cells(m, opts); });
            py::dict report;
            report["converted"] = res.mConverted;
            report["warnings"] = res.mWarnings;
            return py::make_tuple(meshioplusplus_py::mesh_to_py(std::move(res.mMesh)),
                                  std::move(report));
        },
        py::arg("mesh"), py::arg("arrays") = std::vector<std::string>{},
        py::arg("drop_metadata") = true);
    m.def(
        "points_to_ip",
        [](py::handle pymesh, const std::vector<std::string>& arrays, std::int64_t rule_id,
           bool drop_source) {
            meshioplusplus_py::PyMeshRefs refs;
            auto m = meshioplusplus_py::py_to_mesh(pymesh, refs, /*lenient_field_data=*/true,
                                                   /*allow_ragged=*/true);
            meshioplusplus::PointsToIpOptions opts;
            opts.mArrays = arrays;
            opts.mRuleId = rule_id;
            opts.mDropSource = drop_source;
            auto res = core_nogil([&] { return meshioplusplus::points_to_ip(m, opts); });
            py::dict report;
            report["converted"] = res.mConverted;
            report["warnings"] = res.mWarnings;
            return py::make_tuple(meshioplusplus_py::mesh_to_py(std::move(res.mMesh)),
                                  std::move(report));
        },
        py::arg("mesh"), py::arg("arrays") = std::vector<std::string>{}, py::arg("rule_id") = 2,
        py::arg("drop_source") = false);
}

}  // namespace meshioplusplus_py
