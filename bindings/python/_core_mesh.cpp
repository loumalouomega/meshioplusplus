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

// The `_core` bindings of the mesh conversions, the VTK family and what reads a file without a
// format's own function.
#include <cmath>
#include <cstring>
#include <set>
#include <string>
#include <tuple>

// External includes
#include <pybind11/pybind11.h>

// Project includes
#include "meshioplusplus/detail/compressed_input.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/vtp.hpp"
#include "meshioplusplus/formats/openvdb.hpp"
#include "meshioplusplus/formats/vti.hpp"
#include "meshioplusplus/formats/vts.hpp"
#include "meshioplusplus/formats/vtr.hpp"
#include "meshioplusplus/formats/pvd.hpp"
#include "meshioplusplus/formats/pvtp.hpp"
#include "meshioplusplus/formats/pvtk_structured.hpp"
#include "meshioplusplus/formats/pvtu.hpp"
#include "meshioplusplus/formats/vtm.hpp"
#include "meshioplusplus/formats/vtpc.hpp"
#include "meshioplusplus/formats/vtpd.hpp"
#include "meshioplusplus/formats/vtk.hpp"
#include "meshioplusplus/formats/vtu.hpp"
#include "meshioplusplus/operations/quality.hpp"
#include "meshioplusplus/operations/detect.hpp"
#include "meshioplusplus/operations/sniff.hpp"
#include "meshioplusplus/operations/surface.hpp"
#include "meshioplusplus/read_options.hpp"
#include "meshioplusplus/registry.hpp"
#include "meshioplusplus/skin.hpp"
#include "meshioplusplus/types.hpp"
#include "_core_internal.hpp"

namespace meshioplusplus_py {

void bind_core_mesh(py::module_& m) {
    // Shared cell-type metadata (single source of truth with Python).
    m.def("num_nodes_per_cell", []() { return meshioplusplus::num_nodes_per_cell(); });
    m.def("topological_dimension", []() { return meshioplusplus::topological_dimension(); });

    // Debug helper: Python mesh -> C++ mesh (zero-copy views) -> Python mesh
    // (capsule-backed arrays). Exercises both conversion directions. With
    // allow_ragged=True it also round-trips polyhedron / jagged-polygon blocks
    // through the C++ ragged CellBlock representation (a copy).
    m.def(
        "_roundtrip",
        [](py::object pymesh, bool allow_ragged) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh cpp =
                meshioplusplus_py::py_to_mesh(pymesh, refs,
                                              /*lenient_field_data=*/false, allow_ragged);
            return meshioplusplus_py::mesh_to_py(std::move(cpp));
        },
        py::arg("pymesh"), py::arg("allow_ragged") = false);

    // VTU writer (ascii / binary / zlib), zero-copy input from the Python mesh.
    // `share_faces` also turns the ragged conversion on: without it a polyhedral
    // mesh is declined here and written by the Python reference.
    m.def(
        "vtu_write_codec",
        [](const std::string& path, py::object pymesh, bool binary, const std::string& codec,
           bool share_faces) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/share_faces);
            core_nogil([&] {
                return meshioplusplus::write_vtu_codec(path, cpp_in.mMesh, binary,
                                                       core_codec_from_name(codec), share_faces);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("binary") = true, py::arg("codec") = "zlib",
        py::arg("share_faces") = false);

    m.def(
        "vtu_write_appended",
        [](const std::string& path, py::object pymesh, const std::string& codec, bool share_faces) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/share_faces);
            core_nogil([&] {
                return meshioplusplus::write_vtu_appended(path, cpp_in.mMesh,
                                                          core_codec_from_name(codec), share_faces);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("codec") = "zlib",
        py::arg("share_faces") = false);

    core_def_write_flags(m, "vtu_write", /*allow_ragged=*/false, &meshioplusplus::write_vtu);

    // VTI (ImageData) writer / reader. A lattice is rectangular by definition,
    // so allow_ragged stays false like VTU's.
    core_def_vtk_xml(m, "vti", /*allow_ragged=*/false, &meshioplusplus::write_vti_codec,
                     &meshioplusplus::write_vti, &meshioplusplus::read_vti);

    // VTS (StructuredGrid) writer / reader (v11.6.0, roadmap §1 tier B4). Same
    // dense-lattice requirement on write as VTI; allow_ragged stays false.
    core_def_vtk_xml(m, "vts", /*allow_ragged=*/false, &meshioplusplus::write_vts_codec,
                     &meshioplusplus::write_vts, &meshioplusplus::read_vts);

    // VTR (RectilinearGrid) writer / reader (v11.6.0, roadmap §1 tier B4). The
    // writer needs a UNIFORM dense lattice (same requirement as VTI/VTS); the
    // reader is fully general (any monotonic per-axis coordinates).
    core_def_vtk_xml(m, "vtr", /*allow_ragged=*/false, &meshioplusplus::write_vtr_codec,
                     &meshioplusplus::write_vtr, &meshioplusplus::read_vtr);

    // VTM (MultiBlock) writer / reader (v11.6.0, roadmap §1 tier B4, part 3 of
    // 3). Each CellBlock becomes its own .vtu piece, so allow_ragged=true like
    // VTP -- a jagged/polyhedron block is legal in a piece, and the C++ writer
    // (via write_vtu_codec) is the one that actually validates it.
    core_def_vtk_xml(m, "vtm", /*allow_ragged=*/true, &meshioplusplus::write_vtm_codec,
                     &meshioplusplus::write_vtm, &meshioplusplus::read_vtm);
    core_def_vtk_xml(m, "vtpc", /*allow_ragged=*/true, &meshioplusplus::write_vtpc_codec,
                     &meshioplusplus::write_vtpc, &meshioplusplus::read_vtpc, /*pieces=*/true);
    core_def_vtk_xml(m, "vtpd", /*allow_ragged=*/true, &meshioplusplus::write_vtpd_codec,
                     &meshioplusplus::write_vtpd, &meshioplusplus::read_vtpd, /*pieces=*/true);

    // ParaView parallel indices (.pvtu / .pvtp, v15.0.0): an index
    // plus one .vtu/.vtp piece per part. allow_ragged=true like vtm -- a piece is a
    // standalone file that may hold jagged blocks. `write_pieces_codec` takes the
    // list `partition` returns; `ghosts` is "keep" or "drop".
    // OpenVDB (.vdb): dispatched through the runtime openvdb_provider()
    // (`meshioplusplus-openvdb` add-on or `-DMESHIOPLUSPLUS_WITH_OPENVDB=ON`).
    m.def(
        "openvdb_read",
        [](const std::string& path) {
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::read_openvdb(path); }));
        },
        py::arg("path"), "Read an OpenVDB (.vdb) sparse-volume file.");
    m.def(
        "openvdb_write",
        [](const std::string& path, py::object pymesh) {
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                meshioplusplus::write_openvdb(path, mesh);
            });
        },
        py::arg("path"), py::arg("mesh"), "Write a uniform 3D lattice mesh to OpenVDB (.vdb).");

    // Parallel indexes of structured data (.pvti / .pvtr / .pvts): every piece
    // placed by its Extent on read; split by partition:part box on write.
    for (const auto& [name, format, fn] :
         {std::tuple{"pvti_read", "pvti", &meshioplusplus::read_pvti},
          std::tuple{"pvtr_read", "pvtr", &meshioplusplus::read_pvtr},
          std::tuple{"pvts_read", "pvts", &meshioplusplus::read_pvts}})
        core_def_read_piece(m, name, format, fn);
    for (const auto& [name, fn] : {std::pair{"pvti_write", &meshioplusplus::write_pvti},
                                   std::pair{"pvtr_write", &meshioplusplus::write_pvtr},
                                   std::pair{"pvts_write", &meshioplusplus::write_pvts}}) {
        m.def(
            name,
            [fn = fn](const std::string& path, py::object py_mesh, bool binary) {
                meshioplusplus_py::PyMeshRefs refs;
                const auto mesh = meshioplusplus_py::py_to_mesh(py_mesh, refs);
                core_nogil([&] { fn(path, mesh, binary); });
            },
            py::arg("path"), py::arg("mesh"), py::arg("binary") = true);
    }
    core_def_parallel_xml(m, "pvtu", &meshioplusplus::write_pvtu_codec,
                          &meshioplusplus::write_pvtu_pieces_codec, &meshioplusplus::read_pvtu);
    core_def_parallel_xml(m, "pvtp", &meshioplusplus::write_pvtp_codec,
                          &meshioplusplus::write_pvtp_pieces_codec, &meshioplusplus::read_pvtp);

    // ParaView collection (.pvd): one .vtu per step. `time_step` selects the step
    // (the distinct `timestep=` values), `piece` one part of it.
    core_def_write_codec(m, "pvd_write_codec", /*allow_ragged=*/true,
                         &meshioplusplus::write_pvd_codec);

    m.def("pvd_read",
          guard_read("pvd",
                     [](const std::string& path, bool points_only, py::object arrays, int time_step,
                        py::object piece, const std::string& ghosts) {
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&, opts = core_read_options(points_only, arrays, time_step,
                                                                     piece, false, ghosts)] {
                                 return meshioplusplus::read_pvd(path, opts);
                             }));
                     }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("time_step") = 0, py::arg("piece") = py::none(), py::arg("ghosts") = "keep");

    // VTP (PolyData) writer / reader; allow_ragged so jagged polygon blocks
    // reach the C++ writer (they are legal PolyData Polys rows).
    core_def_vtk_xml(m, "vtp", /*allow_ragged=*/true, &meshioplusplus::write_vtp_codec,
                     &meshioplusplus::write_vtp, &meshioplusplus::read_vtp);

    // VTU reader -> Python mesh (zero-copy capsule-backed arrays).
    core_def_read_options(m, "vtu_read", "vtu", &meshioplusplus::read_vtu);

    // VTK writer (version 5.1 or 4.2; ascii or big-endian binary).
    core_def_write_flags(m, "vtk_write", /*allow_ragged=*/false, &meshioplusplus::write_vtk);

    // VTK 5.1 reader -> Python mesh (zero-copy capsule-backed arrays).
    core_def_read(m, "vtk_read", "vtk", &meshioplusplus::read_vtk);

    // Boundary-skin extraction (volume mesh -> surface mesh).
    m.def(
        "extract_skin",
        [](py::object pymesh, bool linearize) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::extract_skin(cpp, linearize); }));
        },
        py::arg("mesh"), py::arg("linearize") = false);

    // Surface/boundary extraction (auto: volume -> faces, surface -> edges).
    m.def(
        "extract_surface",
        [](py::object pymesh, bool record_parent_ids) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            return meshioplusplus_py::mesh_to_py(core_nogil(
                [&] { return meshioplusplus::extract_surface(cpp, record_parent_ids); }));
        },
        py::arg("mesh"), py::arg("record_parent_ids") = false);

    // Mesh quality: attach per-cell metrics as cell_data.
    m.def(
        "attach_quality",
        [](py::object pymesh) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::attach_quality(cpp); }));
        },
        py::arg("mesh"));

    // Mesh quality: full per-cell report (summaries + arrays + counts).
    m.def(
        "compute_quality",
        [](py::object pymesh) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::QualityReport rep =
                core_nogil([&] { return meshioplusplus::compute_quality(cpp); });
            py::dict out;
            core_quality_dict(out, rep);
            py::dict cell_arrays;
            for (auto& entry : rep.mCellArrays) {
                py::list lst;
                for (meshioplusplus::NDArray& a : entry.second)
                    lst.append(meshioplusplus_py::numpy_from_ndarray(std::move(a)));
                cell_arrays[py::str(entry.first)] = lst;
            }
            out["cell_arrays"] = cell_arrays;
            return out;
        },
        py::arg("mesh"));

    // Content-based format detection ("" if unsure).
    m.def(
        "sniff_format",
        [](const std::string& path) {
            return core_nogil([&] { return meshioplusplus::sniff_format(path); });
        },
        py::arg("path"));

    // A ranked detection report: [(format, confidence, reason)] (roadmap 2.4.9).
    m.def(
        "detect_format",
        [](const std::string& path) {
            const auto found = core_nogil([&] { return meshioplusplus::detect_format(path); });
            py::list out;
            for (const auto& c : found)
                out.append(py::make_tuple(c.mFormat, c.mConfidence, c.mReason));
            return out;
        },
        py::arg("path"));

    // The native decompression a registry read of `cube.msh.gz` goes through,
    // for the Python twin's codecs the standard library lacks (zstd before
    // Python 3.14). See detail/compressed_input.hpp.
    m.def(
        "decompress",
        [](const std::string& suffix, const py::bytes& data) {
            const meshioplusplus::detail::Compression kind =
                meshioplusplus::detail::compression_from_suffix("x" + suffix);
            if (kind == meshioplusplus::detail::Compression::None)
                throw std::invalid_argument("meshio++: decompress: unknown suffix '" + suffix +
                                            "' (expected .gz, .bz2, .xz, .zst or .zip)");
            const std::string in = data;
            std::string out =
                core_nogil([&] { return meshioplusplus::detail::decompress_bytes(kind, in); });
            return py::bytes(out);
        },
        py::arg("suffix"), py::arg("data"));
    m.def("compression_available", [](const std::string& suffix) {
        const meshioplusplus::detail::Compression kind =
            meshioplusplus::detail::compression_from_suffix("x" + suffix);
        return kind != meshioplusplus::detail::Compression::None &&
               meshioplusplus::detail::compression_available(kind);
    });

    // Lightweight file summary: counts, cell-block shapes and data-array names
    // without materializing the heavy arrays. Formats lacking a native metadata
    // path are read in full and report fell_back_to_full_read=True -- the
    // answer is always correct, and always honest about whether it was cheap.
    m.def("read_metadata",
          guard_read("metadata",
                     [](const std::string& path, const std::string& format) {
                         std::string fmt = format;
                         if (fmt.empty()) {
                             try {
                                 fmt = meshioplusplus::resolve_format(path, "");
                             } catch (const meshioplusplus::ReadError&) {
                                 fmt = meshioplusplus::sniff_format(path);  // read-only fallback
                                 if (fmt.empty())
                                     throw;
                             }
                         }
                         return core_metadata_to_py(core_nogil([&] {
                             return meshioplusplus::registry_read_metadata(
                                 path, fmt, meshioplusplus::ReadOptions{});
                         }));
                     }),
          py::arg("path"), py::arg("format") = "");

    // The native registry's own lists, the way WASM's availableFormats reports
    // them: what reads, what writes, and the extension defaults. The drift guard
    // in tests/python/test_conformance.py holds them against Python's registry.
    m.def("registry_formats", []() {
        // A format may read only through the options-aware table.
        std::set<std::string> read_names;
        for (const auto& entry : meshioplusplus::registry_readers())
            read_names.insert(entry.first);
        for (const auto& entry : meshioplusplus::registry_readers_ex())
            read_names.insert(entry.first);
        py::list readable;
        for (const std::string& name : read_names)
            readable.append(name);
        py::list writable;
        for (const auto& entry : meshioplusplus::registry_writers())
            writable.append(entry.first);
        py::dict extensions;
        for (const auto& [ext, fmt] : meshioplusplus::registry_extension_defaults())
            extensions[py::str(ext)] = fmt;
        py::dict out;
        out["readable"] = readable;
        out["writable"] = writable;
        out["extensions"] = extensions;
        return out;
    });
    m.def(
        "resolve_write_format",
        [](const std::string& path, const std::string& format) {
            return meshioplusplus::resolve_write_format(path, format);
        },
        py::arg("path"), py::arg("format") = "");

    // Whether `format` has a native selective-read path (rather than being read
    // whole and filtered afterwards).
    m.def(
        "reader_supports_options",
        [](const std::string& format) {
            return meshioplusplus::registry_reader_supports_options(format);
        },
        py::arg("format"));
}

}  // namespace meshioplusplus_py
