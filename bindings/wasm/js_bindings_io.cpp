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

// The JS API's file functions: reading, writing, converting, pipelines and sequences.
// System includes
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <system_error>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

// External includes
#include <emscripten/bind.h>
#include <emscripten/val.h>

// Project includes
#include "meshioplusplus/brep.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/vtk_xml.hpp"
#include "meshioplusplus/detail/vtu_binary.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/cgns.hpp"
#include "meshioplusplus/formats/med.hpp"
#include "meshioplusplus/formats/openfoam.hpp"
#include "meshioplusplus/mcp.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/operations/blend.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/operations/data_manage.hpp"
#include "meshioplusplus/operations/partition.hpp"
#include "meshioplusplus/operations/pipeline.hpp"
#include "meshioplusplus/write_options.hpp"
#include "meshioplusplus/formats/gltf.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "meshioplusplus/operations/sdf.hpp"
#include "meshioplusplus/operations/sniff.hpp"
#include "meshioplusplus/operations/surface.hpp"
#include "meshioplusplus/read_options.hpp"
#include "meshioplusplus/registry.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/skin.hpp"
#include "meshioplusplus/types.hpp"
#include "js_bindings_internal.hpp"

namespace meshioplusplus_js {

void check_settings_keys(const val& rObject, const char* pWhere,
                         std::initializer_list<const char*> rAllowed) {
    val keys = val::global("Object").call<val>("keys", rObject);
    const unsigned n = keys["length"].as<unsigned>();
    for (unsigned i = 0; i < n; ++i) {
        const std::string key = keys[i].as<std::string>();
        const bool known =
            std::any_of(rAllowed.begin(), rAllowed.end(), [&](const char* k) { return key == k; });
        if (!known)
            throw meshioplusplus::ReadError("meshio++ (wasm): unknown key '" + key + "' in " +
                                            pWhere);
    }
}

std::string settings_string(const val& rObject, const char* pKey, const char* pWhere,
                            bool required = false) {
    val v = rObject[pKey];
    if (v.isUndefined() || v.isNull()) {
        if (required)
            throw meshioplusplus::ReadError(std::string("meshio++ (wasm): ") + pWhere + "." + pKey +
                                            " is required");
        return "";
    }
    return v.as<std::string>();
}

// ---------------------------------------------------------------------
// The JS-facing API (see wasm/src/index.mjs for the ergonomic wrapper that
// defaults `format` to "" and awaits module instantiation).
// ---------------------------------------------------------------------

/**
 * @brief Read a mesh file from the Emscripten virtual filesystem.
 * @param rPath virtual FS path (write the bytes there first via `Module.FS`).
 * @param rFormat explicit format key (see `registry_extension_defaults()`), or "" to
 *   infer from `rPath`'s extension.
 * @return a plain JS mesh object (see `mesh_to_val`).
 * @throws meshioplusplus::ReadError on an unknown/unsupported format or a
 *   malformed file.
 */
/// @return a JS array of `rItems`. Built with the no-arg `val::array()` plus
/// per-index `set`, matching every other array construction in this file --
/// embind's container-taking overloads vary across Emscripten versions and this
/// form is unambiguously available.
template <class T>
val js_array_of(const std::vector<T>& rItems) {
    val out = val::array();
    for (std::size_t i = 0; i < rItems.size(); ++i)
        out.set(js_num(i), rItems[i]);
    return out;
}

/// Resolve a read format, falling back to a content sniff (read paths only).
std::string js_resolve_read_format(const std::string& rPath, const std::string& rFormat) {
    try {
        return resolve_format(rPath, rFormat);
    } catch (const meshioplusplus::ReadError&) {
        std::string sniffed = meshioplusplus::sniff_format(rPath);
        if (sniffed.empty())
            throw;
        return sniffed;
    }
}

val read_mesh(const std::string& rPath, const std::string& rFormat) {
    return with_js_errors([&]() -> val {
        const std::string fmt = js_resolve_read_format(rPath, rFormat);
        auto it = registry_readers().find(fmt);
        if (it == registry_readers().end() || !wasm_reads(fmt))
            throw meshioplusplus::ReadError("meshio++ (wasm): unknown or unsupported format '" +
                                            fmt + "'" + compiled_out_hint(fmt));
        return mesh_to_val(it->second(rPath));
    });
}

val med_mesh_names_js(const std::string& rPath) {
    return with_js_errors([&]() -> val {
#ifdef MESHIOPLUSPLUS_HAS_HDF5
        return js_array_of(meshioplusplus::med_mesh_names(rPath));
#else
        throw meshioplusplus::ReadError("MED requires HDF5");
#endif
    });
}

val med_read_named_js(const std::string& rPath, const std::string& rName, int time_step,
                      bool lenient) {
    return with_js_errors([&]() -> val {
#ifdef MESHIOPLUSPLUS_HAS_HDF5
        meshioplusplus::ReadOptions opts;
        opts.mTimeStep = time_step;
        opts.mLenient = lenient;
        meshioplusplus::MedInfo info;
        val out = mesh_to_val(meshioplusplus::read_med_named(rPath, rName, info, opts));
        out.set("info", med_info_to_val(info));
        return out;
#else
        throw meshioplusplus::ReadError("MED requires HDF5");
#endif
    });
}

val openfoam_read_cloud_js(const std::string& rPath, const std::string& rCloud, int time_step,
                           bool lenient) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ReadOptions opts;
        opts.mTimeStep = time_step;
        opts.mLenient = lenient;
        return mesh_to_val(meshioplusplus::read_openfoam_cloud(rPath, rCloud, opts));
    });
}

void med_write_multi_js(const std::string& rPath, const val& rMeshes, const val& rNames,
                        const std::string& rVersion) {
    with_js_errors([&]() {
#ifdef MESHIOPLUSPLUS_HAS_HDF5
        const auto names = emscripten::vecFromJSArray<std::string>(rNames);
        const auto count = js_size(rMeshes["length"]);
        if (count != names.size())
            throw std::invalid_argument("MED: one name per mesh required");
        std::vector<Mesh> meshes;
        std::vector<meshioplusplus::MedInfo> infos;
        meshes.reserve(count);
        for (std::size_t i = 0; i < count; ++i) {
            val input = rMeshes[js_num(i)];
            meshes.push_back(val_to_mesh(input));
            val side = input["info"];
            infos.push_back(side.isNull() || side.isUndefined() ? meshioplusplus::MedInfo{}
                                                                : val_to_med_info(side));
            infos.back().mMeshName = names[i];
        }
        std::vector<const Mesh*> inputs;
        for (const auto& mesh : meshes)
            inputs.push_back(&mesh);
        meshioplusplus::write_med_multi(rPath, inputs, infos, rVersion);
#else
        throw meshioplusplus::WriteError("MED requires HDF5");
#endif
    });
}

/**
 * @brief Selective read: geometry only, or only the named data arrays.
 * @param rPath virtual FS path to read.
 * @param rFormat explicit format key, or "" to infer from the extension.
 * @param points_only skip every data array.
 * @param rArrays JS array of names to keep; `null`/`undefined` keeps every
 *   array, an empty array keeps none. That distinction is deliberate.
 * @param time_step which step of a multi-step file to materialize: 0 (the
 *   default) is the first, negative counts from the end. Out of range throws
 *   naming the available count. Honoured by formats carrying a time series
 *   (currently exodus); ignored by the rest.
 * @param lenient downgrade "this reader cannot represent construct X" errors to
 *   a warning plus a skip (currently mdpa's Table/Geometries/Mesh/Constraints
 *   blocks, and VTKHDF's poly-vertex/poly-line/strip cells). Not "ignore all
 *   errors": a malformed file still throws.
 * @param rPiece keep only this piece of a partitioned file (CGNS bases, VTKHDF partitions or
 *   composite blocks): a number, 0 the first, negative counting from the end.
 *   `null`/`undefined` merges every piece into one mesh with one cell region per
 *   piece. Out of range throws naming the piece count.
 * @param drop_ghosts when true, remove the ghost cells (halo) of a partitioned
 *   `.pvtu`/`.pvtp`/`.pvd` (every cell with a `vtkGhostType` bit set, and the
 *   points only they used); every other reader ignores it.
 * @param info when true and the format has a side channel (`format_supports_info`:
 *   openfoam/med/mdpa/ansysinp/unv/gmsh/exodus), attach it to the result as
 *   `.info` (`{format, ...}`, shape per format -- see doc/wasm.md); ignored
 *   for any other format, rather than throwing, so a caller can always pass
 *   `info: true` and check `mesh.info` itself. `pointsOnly`/`arrays` are only
 *   honoured for the formats whose Info-bearing reader takes a `ReadOptions`
 *   (med, mdpa, gmsh, exodus, unv); openfoam/ansysinp have no selective-read
 *   path with or without info, exactly as they have none without `info`.
 *
 * @param rCadRead STEP and IGES (the full artifact, with OpenCASCADE):
 *   `{deflection, angularDeflection, heal, sewTolerance, geometry}`, each optional --
 *   `CadReadOptions`; the heal report is the `heal` member of the B-rep's
 *   file-level JSON in `.info`.
 *
 * Formats without a native selective path are read whole and filtered, so the
 * result is the same either way -- only the cost differs.
 */
val read_mesh_selective(const std::string& rPath, const std::string& rFormat, bool points_only,
                        const val& rArrays, int time_step, bool lenient, const val& rPiece,
                        bool drop_ghosts, bool info, const val& rCadRead) {
    return with_js_errors([&]() -> val {
        const std::string fmt = js_resolve_read_format(rPath, rFormat);
        meshioplusplus::ReadOptions opts;
        opts.mPointsOnly = points_only;
        opts.mTimeStep = time_step;
        opts.mLenient = lenient;
        if (drop_ghosts)
            opts.mGhosts = meshioplusplus::GhostPolicy::Drop;
        if (!rPiece.isNull() && !rPiece.isUndefined()) {
            opts.mPiece = static_cast<std::int64_t>(rPiece.as<double>());
            opts.mPieceSet = true;
        }
        if (!rArrays.isNull() && !rArrays.isUndefined())
            opts.mDataArrays = emscripten::vecFromJSArray<std::string>(rArrays);
        if (!wasm_reads(fmt))
            throw meshioplusplus::ReadError("meshio++ (wasm): unknown or unsupported format '" +
                                            fmt + "'" + compiled_out_hint(fmt));
        // `cadRead` (STEP and IGES): `{deflection, angularDeflection, heal,
        // sewTolerance, geometry}`, each optional.
        meshioplusplus::CadReadOptions cad;
        if (!rCadRead.isNull() && !rCadRead.isUndefined()) {
            const auto num = [&](const char* pKey, double& rOut) {
                const val v = rCadRead[pKey];
                if (!v.isNull() && !v.isUndefined())
                    rOut = v.as<double>();
            };
            num("deflection", cad.mDeflection);
            num("angularDeflection", cad.mAngularDeflection);
            num("sewTolerance", cad.mSewTolerance);
            const val heal = rCadRead["heal"];
            cad.mHeal = !heal.isNull() && !heal.isUndefined() && heal.as<bool>();
            const val geometry = rCadRead["geometry"];
            if (!geometry.isNull() && !geometry.isUndefined())
                cad.mGeometry = meshioplusplus::cad_geometry_from_name(geometry.as<std::string>());
        }
        if ((cad.mHeal || cad.mGeometry != meshioplusplus::CadGeometry::Auto ||
             cad.mSewTolerance != 0.0 || cad.mDeflection != 0.0 || cad.mAngularDeflection != 0.5) &&
            (fmt == "step" || fmt == "iges") && !info) {
            // The CAD options reach the info-bearing reader only.
            val info_val;
            return mesh_to_val(read_with_info(rPath, fmt, opts, info_val, cad));
        }
        if (info && format_reads_info(fmt)) {
            val info_val;
            Mesh mesh = read_with_info(rPath, fmt, opts, info_val, cad);
            val out = mesh_to_val(mesh);
            out.set("info", info_val);
            return out;
        }
        return mesh_to_val(meshioplusplus::registry_read(rPath, fmt, opts));
    });
}

/**
 * @brief Summarize a file without loading its heavy arrays.
 * @return `{numPoints, pointDim, numCells, cellBlocks: [{type, numCells,
 *   nodesPerCell, ragged}], pointDataNames, cellDataNames, fieldDataNames,
 *   format, fellBackToFullRead, bboxMin?, bboxMax?}`.
 *
 * `bboxMin`/`bboxMax` are present only when a box was computed -- omitted
 * rather than null, so "not computed" cannot read as a box at the origin.
 * `fellBackToFullRead` says whether the summary was actually cheap.
 */
val read_metadata_js(const std::string& rPath, const std::string& rFormat) {
    return with_js_errors([&]() -> val {
        const std::string fmt = js_resolve_read_format(rPath, rFormat);
        const meshioplusplus::MeshMetadata meta =
            meshioplusplus::registry_read_metadata(rPath, fmt, meshioplusplus::ReadOptions{});

        val blocks = val::array();
        for (std::size_t i = 0; i < meta.mCellBlocks.size(); ++i) {
            val entry = val::object();
            entry.set("type", meta.mCellBlocks[i].mType);
            entry.set("numCells", static_cast<double>(meta.mCellBlocks[i].mNumCells));
            entry.set("nodesPerCell", static_cast<double>(meta.mCellBlocks[i].mNodesPerCell));
            entry.set("ragged", meta.mCellBlocks[i].mRagged);
            blocks.set(js_num(i), entry);
        }

        val out = val::object();
        out.set("numPoints", static_cast<double>(meta.mNumPoints));
        out.set("pointDim", static_cast<double>(meta.mPointDim));
        out.set("numCells", static_cast<double>(meta.NumCells()));
        out.set("cellBlocks", blocks);
        out.set("pointDataNames", js_array_of(meta.mPointDataNames));
        out.set("cellDataNames", js_array_of(meta.mCellDataNames));
        out.set("fieldDataNames", js_array_of(meta.mFieldDataNames));
        out.set("format", meta.mFormat);
        out.set("fellBackToFullRead", meta.mFellBackToFullRead);
        // Always present (empty for a format with no time concept), so a caller
        // can read `.timeValues.length` without first testing for the key. This
        // is the count `readMeshSelective`'s `timeStep` may name.
        out.set("timeValues", js_array_of(meta.mTimeValues));
        // Always present too (empty on a native metadata path, or for a format
        // with no regions), so a caller can iterate without testing the key.
        val regions = val::array();
        for (std::size_t i = 0; i < meta.mRegions.size(); ++i) {
            const meshioplusplus::RegionSummary& r = meta.mRegions[i];
            val entry = val::object();
            entry.set("name", r.mName);
            entry.set("kind", std::string(meshioplusplus::region_kind_name(r.mKind)));
            entry.set("dim", r.mDim);
            entry.set("tag", static_cast<double>(r.mTag));
            entry.set("numEntries", static_cast<double>(r.mNumEntries));
            regions.set(js_num(i), entry);
        }
        out.set("regions", regions);
        if (meta.mHasBBox) {
            out.set("bboxMin", js_array_of(std::vector<double>{meta.mBBoxMin[0], meta.mBBoxMin[1],
                                                               meta.mBBoxMin[2]}));
            out.set("bboxMax", js_array_of(std::vector<double>{meta.mBBoxMax[0], meta.mBBoxMax[1],
                                                               meta.mBBoxMax[2]}));
        }
        return out;
    });
}

/// @return whether `rFormat` has a native selective-read path.
bool reader_supports_options_js(const std::string& rFormat) {
    return meshioplusplus::registry_reader_supports_options(rFormat);
}

namespace {

using FileFingerprint = std::pair<std::uintmax_t, std::filesystem::file_time_type>;

using DirSnapshot = std::map<std::string, FileFingerprint>;

// The directory a virtual-FS path's writer(s) touch. Root-level paths (no
// parent component) snapshot "." rather than "" (which std::filesystem
// treats as non-existent).
std::filesystem::path memfs_dir_of(const std::string& rPath) {
    std::filesystem::path parent = std::filesystem::path(rPath).parent_path();
    return parent.empty() ? std::filesystem::path(".") : parent;
}

DirSnapshot snapshot_dir(const std::filesystem::path& rDir) {
    DirSnapshot out;
    std::error_code ec;
    if (!std::filesystem::exists(rDir, ec) || ec)
        return out;
    std::filesystem::recursive_directory_iterator it(rDir, ec), end;
    for (; !ec && it != end; it.increment(ec)) {
        const std::filesystem::directory_entry& entry = *it;
        std::error_code type_ec;
        if (!entry.is_regular_file(type_ec) || type_ec)
            continue;
        std::error_code size_ec, time_ec;
        const std::uintmax_t size = entry.file_size(size_ec);
        const std::filesystem::file_time_type mtime = entry.last_write_time(time_ec);
        if (size_ec || time_ec)
            continue;
        out.emplace(entry.path().string(), FileFingerprint{size, mtime});
    }
    return out;
}

// MEMFS mtimes have millisecond resolution, so a file rewritten with
// identical size within the same millisecond as its previous write is
// indistinguishable from an untouched one by (size, mtime) alone. If any
// entry already on disk sits in the current millisecond, spin (there is
// nothing to yield to in this synchronous call path) until the clock visibly
// advances -- capped at 2ms, comfortably above one MEMFS tick -- so every
// write that happens after this point is guaranteed a fresh mtime. A no-op,
// and therefore free, whenever nothing on disk is that recent.
void ensure_new_write_tick(const DirSnapshot& rBefore) {
    using Clock = std::filesystem::file_time_type::clock;
    const auto now_ms = std::chrono::time_point_cast<std::chrono::milliseconds>(Clock::now());
    const bool tied = std::any_of(rBefore.begin(), rBefore.end(), [&](const auto& rEntry) {
        return std::chrono::time_point_cast<std::chrono::milliseconds>(rEntry.second.second) ==
               now_ms;
    });
    if (!tied)
        return;
    const auto deadline = Clock::now() + std::chrono::milliseconds(2);
    while (std::chrono::time_point_cast<std::chrono::milliseconds>(Clock::now()) == now_ms) {
        if (Clock::now() > deadline)
            break;
    }
}

// Every path new or changed (by size or mtime) since `rBefore`, sorted.
std::vector<std::string> written_paths_since(const std::filesystem::path& rDir,
                                             const DirSnapshot& rBefore) {
    DirSnapshot after = snapshot_dir(rDir);
    std::vector<std::string> changed;
    for (const auto& [path, fp] : after) {
        auto found = rBefore.find(path);
        if (found == rBefore.end() || found->second != fp)
            changed.push_back(path);
    }
    std::sort(changed.begin(), changed.end());
    return changed;
}

val string_array_from(const std::vector<std::string>& rPaths) {
    val out = val::array();
    for (const std::string& p : rPaths)
        out.call<void>("push", p);
    return out;
}

/**
 * @brief Parses `{encoding, codec, floatFormat, shareFaces}` (write_mesh/convert's third
 * options bag) into a `WriteOptions`. Unset/empty fields keep
 * `registry_write_ex`'s all-defaults fast path (byte-identical to the plain
 * registry writer). There is deliberately no gzip level or VTK 4.2/5.1
 * selector -- `WriteOptions` has neither (gzip level 4 is a fixed registry
 * default; `vtk42`/`vtk51` are separate format keys, not a `vtk` option).
 * `info` (see `write_mesh`) is accepted as a key here too, so a caller who
 * passes it does not trip the "unknown key" check -- it is read separately
 * by `write_mesh`, not part of `WriteOptions`.
 * @throws meshioplusplus::ReadError on an unknown key, or an unknown
 *         `encoding`/`codec` name.
 */
meshioplusplus::WriteOptions write_options_from_val(const val& rOptions) {
    meshioplusplus::WriteOptions opts;
    if (rOptions.isUndefined() || rOptions.isNull())
        return opts;
    check_settings_keys(rOptions, "the write options",
                        {"encoding", "codec", "floatFormat", "shareFaces", "info"});
    opts.mEncoding = meshioplusplus::pipeline_encoding_from_name(
        settings_string(rOptions, "encoding", "options"));
    const std::string codec = settings_string(rOptions, "codec", "options");
    if (!codec.empty()) {
        opts.mCodec = meshioplusplus::pipeline_codec_from_name(codec);
        opts.mCodecSet = true;
    }
    opts.mFloatFormat = settings_string(rOptions, "floatFormat", "options");
    const val share_faces = rOptions["shareFaces"];
    opts.mShareFaces =
        !share_faces.isUndefined() && !share_faces.isNull() && share_faces.as<bool>();
    return opts;
}

/**
 * @brief The `info` object to write, if any: `rOptions.info` when given,
 * else `rMeshObj.info` when its own `format` field matches `rFormat` (a read
 * with `info: true` round-tripping transparently back through a write with
 * no extra plumbing). `val::undefined()` when neither applies.
 */
val effective_write_info(const val& rMeshObj, const val& rOptions, const std::string& rFormat) {
    if (!rOptions.isUndefined() && !rOptions.isNull()) {
        val opt_info = rOptions["info"];
        if (!opt_info.isUndefined() && !opt_info.isNull())
            return opt_info;
    }
    val mesh_info = rMeshObj["info"];
    if (mesh_info.isUndefined() || mesh_info.isNull())
        return val::undefined();
    val mesh_format = mesh_info["format"];
    if (mesh_format.isUndefined() || mesh_format.isNull())
        return val::undefined();
    const auto format = mesh_format.as<std::string>();
    if (format != rFormat && !(format == "gmsh" && rFormat == "gmsh22"))
        return val::undefined();
    return mesh_info;
}

}  // namespace

/**
 * @brief Write a mesh object to the Emscripten virtual filesystem.
 * @param rPath virtual FS path to write (read the bytes back out via
 *   `Module.FS` afterward).
 * @param rMeshObj a plain JS mesh object (see `mesh_to_val`'s shape).
 * @param rFormat explicit format key, or "" to infer from `rPath`'s extension.
 * @param rOptions optional `{encoding, codec, floatFormat, info}` (see
 *   `write_options_from_val`); omitted/empty reproduces the pre-A6 write
 *   exactly. `info` (or, failing that, a `mesh.info` whose own `format`
 *   matches) routes the write through that format's side-channel writer
 *   instead of the plain registry one -- see `write_with_info`.
 * @return every virtual-FS path this write touched (new or changed), sorted --
 *   more than one for a multi-file writer (`.xdmf` + its `.h5` companion, an
 *   OpenFOAM `polyMesh` directory's files, ...).
 * @throws meshioplusplus::WriteError on an unknown/write-unsupported format,
 *   an option the format cannot honour, `info` given for a format with no
 *   Info-bearing writer, or malformed input.
 */
val write_gltf_mesh(const std::string& rPath, const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::GltfWriteOptions opts;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "glTF options",
                {"colorBy", "cmap", "component", "vmin", "vmax", "splitAngle", "upAxis", "scale",
                 "container", "normalWeight", "normals", "fields", "recenter", "byRegion", "unlit",
                 "nanColor", "compression"});
            const auto present = [&](const char* pKey) {
                return !rOptions[pKey].isUndefined() && !rOptions[pKey].isNull();
            };
            if (present("colorBy"))
                opts.mColorBy = settings_string(rOptions, "colorBy", "glTF options");
            if (present("cmap"))
                opts.mCmap = settings_string(rOptions, "cmap", "glTF options");
            if (present("nanColor"))
                opts.mNanColor = settings_string(rOptions, "nanColor", "glTF options");
            if (present("upAxis"))
                opts.mUpAxis = meshioplusplus::gltf_up_axis_from_name(
                    settings_string(rOptions, "upAxis", "glTF options"));
            if (present("compression"))
                opts.mCompression = meshioplusplus::gltf_compression_from_name(
                    settings_string(rOptions, "compression", "glTF options"));
            if (present("container"))
                opts.mContainer = meshioplusplus::gltf_container_from_name(
                    settings_string(rOptions, "container", "glTF options"));
            if (present("normalWeight"))
                opts.mNormalWeight = meshioplusplus::sdf_weight_from_name(
                    settings_string(rOptions, "normalWeight", "glTF options"));
            if (present("component"))
                opts.mComponent = rOptions["component"].as<int>();
            if (present("vmin"))
                opts.mVMin = rOptions["vmin"].as<double>();
            if (present("vmax"))
                opts.mVMax = rOptions["vmax"].as<double>();
            if (present("splitAngle"))
                opts.mSplitAngle = rOptions["splitAngle"].as<double>();
            if (present("scale"))
                opts.mScale = rOptions["scale"].as<double>();
            if (present("normals"))
                opts.mNormals = rOptions["normals"].as<bool>();
            if (present("fields"))
                opts.mFields = rOptions["fields"].as<bool>();
            if (present("recenter"))
                opts.mRecenter = rOptions["recenter"].as<bool>();
            if (present("byRegion"))
                opts.mByRegion = rOptions["byRegion"].as<bool>();
            if (present("unlit"))
                opts.mUnlit = rOptions["unlit"].as<bool>();
        }
        const auto dir = memfs_dir_of(rPath);
        const DirSnapshot before = snapshot_dir(dir);
        ensure_new_write_tick(before);
        meshioplusplus::detail::provenance_begin_write();
        meshioplusplus::write_gltf(rPath, val_to_mesh(rMeshObj), opts);
        return string_array_from(written_paths_since(dir, before));
    });
}

val write_mesh(const std::string& rPath, const val& rMeshObj, const std::string& rFormat,
               const val& rOptions) {
    return with_js_errors([&]() -> val {
        std::string fmt = resolve_write_format(rPath, rFormat);
        // Kept ahead of registry_write_ex() purely so the "unknown format"
        // error text is unchanged from before A6 (registry_write_ex's own
        // message for the same case differs slightly).
        if (registry_writers().find(fmt) == registry_writers().end())
            throw meshioplusplus::WriteError(
                "meshio++ (wasm): unknown, read-only, or unsupported format '" + fmt + "'" +
                compiled_out_hint(fmt));
        const val info = effective_write_info(rMeshObj, rOptions, fmt);
        const meshioplusplus::WriteOptions opts = write_options_from_val(rOptions);
        const std::filesystem::path dir = memfs_dir_of(rPath);
        const DirSnapshot before = snapshot_dir(dir);
        ensure_new_write_tick(before);
        if (info.isUndefined()) {
            // registry_write_ex() itself calls provenance_begin_write(), so
            // there is no separate call here (unlike before A6, which called
            // the registry writer directly).
            meshioplusplus::registry_write_ex(rPath, val_to_mesh(rMeshObj), fmt, opts);
        } else {
            if (!format_supports_info(fmt) && fmt != "gmsh22")
                throw meshioplusplus::WriteError(
                    "meshio++ (wasm): format '" + fmt +
                    "' has no side-channel 'info' writer, but info was given for it");
            meshioplusplus::detail::provenance_begin_write();  // write_with_info bypasses
                                                               // registry_write_ex
            write_with_info(rPath, val_to_mesh(rMeshObj), fmt, info, opts.mEncoding);
        }
        return string_array_from(written_paths_since(dir, before));
    });
}

/**
 * @brief Read `inPath` and immediately write it to `outPath` (both on the
 * virtual FS), without round-tripping through a JS object. Mirrors the CLI's
 * `convert` subcommand.
 * @param rOptions optional `{inFormat, outFormat, encoding, codec,
 *   floatFormat}` is handled by the JS wrapper; this binding takes the two
 *   resolved format strings plus the parsed write options directly.
 * @return every virtual-FS path the write touched (new or changed), sorted.
 */
val convert(const std::string& rInPath, const std::string& rInFormat, const std::string& rOutPath,
            const std::string& rOutFormat, const val& rOptions) {
    return with_js_errors([&]() -> val {
        std::string rfmt = resolve_format(rInPath, rInFormat);
        std::string wfmt = resolve_write_format(rOutPath, rOutFormat);
        auto rit = registry_readers().find(rfmt);
        if (rit == registry_readers().end() || !wasm_reads(rfmt))
            throw meshioplusplus::ReadError(
                "meshio++ (wasm): unknown or unsupported input format '" + rfmt + "'" +
                compiled_out_hint(rfmt));
        if (registry_writers().find(wfmt) == registry_writers().end())
            throw meshioplusplus::WriteError(
                "meshio++ (wasm): unknown, read-only, or unsupported output format '" + wfmt + "'" +
                compiled_out_hint(wfmt));
        Mesh mesh = rit->second(rInPath);
        const meshioplusplus::WriteOptions opts = write_options_from_val(rOptions);
        const std::filesystem::path dir = memfs_dir_of(rOutPath);
        const DirSnapshot before = snapshot_dir(dir);
        ensure_new_write_tick(before);
        meshioplusplus::registry_write_ex(rOutPath, std::move(mesh), wfmt, opts);
        return string_array_from(written_paths_since(dir, before));
    });
}

/**
 * @brief Read `rInPath` and write a *renderable surface* of it to `rOutPath`,
 * without round-tripping through a JS object.
 *
 * The one operation a browser viewer cannot express with the existing
 * bindings. `readMesh` -> `extractSkin` -> `writeMesh` would do the same
 * thing, but the JS mesh representation is flat and drops multi-component
 * (vector/tensor) data, so every such array would be lost on the way to the
 * renderer. Staying inside C++ keeps them.
 *
 * A mesh with skinnable 3D cells becomes its boundary; anything else (a
 * surface, a curve, a point cloud) passes through. Either way the result is
 * linearized, because the target is a triangle/polygon renderer with no
 * concept of a mid-side node -- drawing `triangle6` connectivity verbatim
 * produces visible garbage rather than a curved triangle.
 */
void convert_surface(const std::string& rInPath, const std::string& rInFormat,
                     const std::string& rOutPath, const std::string& rOutFormat) {
    with_js_errors([&]() {
        std::string rfmt = resolve_format(rInPath, rInFormat);
        std::string wfmt = resolve_write_format(rOutPath, rOutFormat);
        auto rit = registry_readers().find(rfmt);
        auto wit = registry_writers().find(wfmt);
        if (rit == registry_readers().end() || !wasm_reads(rfmt))
            throw meshioplusplus::ReadError(
                "meshio++ (wasm): unknown or unsupported input format '" + rfmt + "'" +
                compiled_out_hint(rfmt));
        if (wit == registry_writers().end())
            throw meshioplusplus::WriteError(
                "meshio++ (wasm): unknown, read-only, or unsupported output format '" + wfmt + "'" +
                compiled_out_hint(wfmt));

        Mesh mesh = rit->second(rInPath);
        meshioplusplus::ConvertCellsOptions linearize;
        linearize.mMode = meshioplusplus::ConvertCellsMode::Linearize;

        if (meshioplusplus::has_skinnable_cells(mesh)) {
            // record_parent_ids, then gather: extract_surface drops cell data,
            // and colouring a solid by its per-cell tag is the common case.
            Mesh surface = meshioplusplus::extract_surface(mesh, /*recordParentIds=*/true);
            gather_cell_data_onto_surface(mesh, surface);
            // Linearize after gathering; convert_cells carries cell data 1:1.
            surface = meshioplusplus::convert_cells(surface, linearize).mMesh;
            // The parent ids are plumbing, not something to colour by.
            surface = meshioplusplus::data_drop(surface, meshioplusplus::DataLocation::Cell,
                                                {"surface:parent_cell"},
                                                /*ignore_missing=*/true);
            // See write_mesh()'s comment: bound scope-less notes to this
            // write, called after the ops above so any notes THEY raised are
            // dropped rather than misattributed here, matching every other
            // scope-less write entry point.
            meshioplusplus::detail::provenance_begin_write();
            wit->second(rOutPath, surface);
            return;
        }
        Mesh linearized = meshioplusplus::convert_cells(mesh, linearize).mMesh;
        meshioplusplus::detail::provenance_begin_write();
        wit->second(rOutPath, std::move(linearized));
    });
}

namespace {

/**
 * The step dispatch itself lives in the core (`operations/pipeline.hpp`,
 * `apply_pipeline_step`) since v9.11.0 -- this file only converts between the
 * viewer's camelCase `{op, ...params}` objects and the core's PascalCase
 * `PipelineStep` vocabulary. The two casings differ by exactly the first
 * character, so the mapping is mechanical in both directions and the old
 * `apply_one_op` op table cannot drift from the settings.json one: they are
 * the same table.
 */

/// camelCase -> PascalCase (`removeOrphans` -> `RemoveOrphans`).
std::string pascal_case_key(std::string key) {
    if (!key.empty())
        key[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(key[0])));
    return key;
}

/// PascalCase -> camelCase (`PointsWelded` -> `pointsWelded`) for the step
/// report, whose key names predate the PascalCase vocabulary and are a
/// browser-viewer contract (`protocol.ts` `OpStepReport`).
std::string camel_case_key(std::string key) {
    if (!key.empty())
        key[0] = static_cast<char>(std::tolower(static_cast<unsigned char>(key[0])));
    return key;
}

/// One step-parameter value out of a JS value. Arrays must be homogeneous
/// numbers or strings -- the same closed set the JSON front-end accepts.
meshioplusplus::PipelineValue val_to_pipeline_value(const val& rValue, const std::string& rKey) {
    const std::string type = rValue.typeOf().as<std::string>();
    if (type == "boolean")
        return rValue.as<bool>();
    if (type == "number")
        return rValue.as<double>();
    if (type == "string")
        return rValue.as<std::string>();
    if (rValue.isArray()) {
        const unsigned n = rValue["length"].as<unsigned>();
        if (n == 0)
            return std::vector<std::string>{};
        if (rValue[0].typeOf().as<std::string>() == "string") {
            std::vector<std::string> out;
            out.reserve(n);
            for (unsigned i = 0; i < n; ++i)
                out.push_back(rValue[i].as<std::string>());
            return out;
        }
        std::vector<double> out;
        out.reserve(n);
        for (unsigned i = 0; i < n; ++i)
            out.push_back(rValue[i].as<double>());
        return out;
    }
    throw meshioplusplus::ReadError("meshio++ (wasm): op parameter '" + rKey +
                                    "' has an unsupported value type");
}

/// A `{op, ...params}` spec -> the core `PipelineStep`. `null`/`undefined`
/// values mean "use the default", exactly as the old per-key readers did.
meshioplusplus::PipelineStep val_to_step(const val& rSpec) {
    meshioplusplus::PipelineStep step;
    step.mOp = pascal_case_key(rSpec["op"].as<std::string>());
    val keys = val::global("Object").call<val>("keys", rSpec);
    const unsigned n = keys["length"].as<unsigned>();
    for (unsigned i = 0; i < n; ++i) {
        const std::string key = keys[i].as<std::string>();
        if (key == "op")
            continue;
        val v = rSpec[key];
        if (v.isUndefined() || v.isNull())
            continue;
        step.mParams.emplace(pascal_case_key(key), val_to_pipeline_value(v, key));
    }
    return step;
}

/**
 * @brief Apply one operation, appending its counters to `rSteps`.
 *
 * Every operation runs on the **full-dimensional** mesh, before any boundary
 * extraction -- smoothing a solid's skin and smoothing a solid are different
 * things, and the second is what the user asked for.
 */
Mesh apply_one_op(Mesh mesh, const val& rSpec, val& rSteps, val& rWarnings) {
    // Echo the caller's own op spelling in the report; counters go back in
    // camelCase. Both are the pre-v9.11.0 contract, unchanged.
    const std::string op = rSpec["op"].as<std::string>();
    meshioplusplus::PipelineStep step = val_to_step(rSpec);
    {
        // The unknown-op error is a contract too: it must carry the CALLER'S
        // spelling ("teleport"), not the PascalCase one the converter made.
        bool known = false;
        for (const auto& entry : meshioplusplus::pipeline_op_table())
            known = known || entry.first == step.mOp;
        if (!known)
            throw meshioplusplus::ReadError("meshio++ (wasm): unknown operation '" + op + "'");
    }
    meshioplusplus::PipelineReport report;
    mesh = meshioplusplus::apply_pipeline_step(std::move(mesh), std::move(step), report);
    for (const auto& entry : report.mSteps) {
        val step = val::object();
        step.set("op", op);
        for (const auto& counter : entry.mCounters)
            step.set(camel_case_key(counter.first), counter.second);
        rSteps.call<void>("push", step);
    }
    for (const auto& warning : report.mWarnings)
        rWarnings.call<void>("push", warning);
    return mesh;
}

/**
 * @brief Read `rInPath`, apply an operation pipeline, and return the renderable
 * surface -- the shared front half of `convertSurfaceOps` and
 * `surfaceBuffersOps`.
 *
 * Volume cells are skinned (with `surface:parent_cell`, dropped unless
 * `keepProvenance`), their cell data gathered onto the facets, and the result
 * linearized; a mesh with nothing to skin is only linearized.
 */
Mesh display_surface(const std::string& rInPath, const std::string& rInFormat, const val& rOps,
                     bool keepProvenance, val& rSteps, val& rWarnings) {
    const std::string rfmt = resolve_format(rInPath, rInFormat);
    auto rit = registry_readers().find(rfmt);
    if (rit == registry_readers().end() || !wasm_reads(rfmt))
        throw meshioplusplus::ReadError("meshio++ (wasm): unknown or unsupported input format '" +
                                        rfmt + "'" + compiled_out_hint(rfmt));

    Mesh mesh = rit->second(rInPath);
    const unsigned n = rOps["length"].as<unsigned>();
    for (unsigned i = 0; i < n; ++i)
        mesh = apply_one_op(std::move(mesh), rOps[i], rSteps, rWarnings);

    // From here on this is `convert_surface`'s tail, unchanged.
    meshioplusplus::ConvertCellsOptions linearize;
    linearize.mMode = meshioplusplus::ConvertCellsMode::Linearize;

    if (!meshioplusplus::has_skinnable_cells(mesh))
        return meshioplusplus::convert_cells(mesh, linearize).mMesh;
    Mesh surface = meshioplusplus::extract_surface(mesh, /*recordParentIds=*/true);
    gather_cell_data_onto_surface(mesh, surface);
    surface = meshioplusplus::convert_cells(surface, linearize).mMesh;
    if (!keepProvenance)
        surface = meshioplusplus::data_drop(surface, meshioplusplus::DataLocation::Cell,
                                            {"surface:parent_cell"},
                                            /*ignore_missing=*/true);
    return surface;
}

// PolyData section of a block, in VTK's canonical cell order. The same
// classification as the VTP writer's (`formats/vtp.cpp`), so a surface handed
// over as buffers numbers its cells exactly as the VTP file of it does; the
// smoke test compares the two.
int display_section_of(const Mesh::CellView& rCb) {
    const std::string& type = rCb.Type();
    if (rCb.IsPolyhedron())
        throw meshioplusplus::WriteError(
            "meshio++ (wasm): a display surface cannot hold polyhedron cells");
    if (type == "vertex")
        return 0;
    if (type == "line")
        return 1;
    if (type == "triangle" || type == "quad" || type == "polygon")
        return 2;
    throw meshioplusplus::WriteError("meshio++ (wasm): a display surface cannot hold '" + type +
                                     "' cells");
}

// One or more same-dtype arrays, concatenated, as the typed array vtk.js's own
// VTP reader would have made of them: the dtype unchanged, except that Int64
// and UInt64 (which vtk.js narrows to their low 32 bits) become Int32Array or
// Uint32Array when every value fits, and Float64Array when one does not, so
// nothing is truncated.
val display_typed_array(const std::vector<const NDArray*>& rParts) {
    std::size_t total = 0;
    for (const NDArray* p_part : rParts)
        total += p_part->Size();
    const DType dt = rParts.empty() ? DType::Float64 : rParts.front()->Dtype();
    return meshioplusplus::detail::dispatch_dtype(dt, [&]<class T>() -> val {
        if constexpr (sizeof(T) == 8 && std::is_integral_v<T>) {
            using Narrow = std::conditional_t<std::is_signed_v<T>, std::int32_t, std::uint32_t>;
            bool fits = true;
            for (const NDArray* p_part : rParts) {
                const T* src = p_part->As<T>();
                for (std::size_t i = 0; fits && i < p_part->Size(); ++i)
                    fits = static_cast<T>(static_cast<Narrow>(src[i])) == src[i];
            }
            if (fits) {
                std::vector<Narrow> tmp;
                tmp.reserve(total);
                for (const NDArray* p_part : rParts) {
                    const T* src = p_part->As<T>();
                    for (std::size_t i = 0; i < p_part->Size(); ++i)
                        tmp.push_back(static_cast<Narrow>(src[i]));
                }
                val arr = val::global(std::is_signed_v<T> ? "Int32Array" : "Uint32Array")
                              .new_(js_num(total));
                arr.call<void>("set", val(emscripten::typed_memory_view(tmp.size(), tmp.data())));
                return arr;
            }
            std::vector<double> tmp;
            tmp.reserve(total);
            for (const NDArray* p_part : rParts) {
                const T* src = p_part->As<T>();
                for (std::size_t i = 0; i < p_part->Size(); ++i)
                    tmp.push_back(static_cast<double>(src[i]));
            }
            return float64_array_from(tmp.data(), tmp.size());
        } else {
            val arr = val::global(js_typed_array_ctor(dt)).new_(js_num(total));
            std::size_t offset = 0;
            for (const NDArray* p_part : rParts) {
                arr.call<void>("set",
                               val(emscripten::typed_memory_view(p_part->Size(), p_part->As<T>())),
                               js_num(offset));
                offset += p_part->Size();
            }
            return arr;
        }
    });
}

// Components of one tuple: the product of the trailing dimensions (a 3x3
// tensor per row is nine), one for a flat array.
std::size_t display_components(const NDArray& rA) {
    std::size_t k = 1;
    for (std::size_t d = 1; d < rA.Shape().size(); ++d)
        k *= rA.Shape()[d];
    return k;
}

val display_data_entry(const std::string& rName, val values, std::size_t Components) {
    val entry = val::object();
    entry.set("name", rName);
    entry.set("values", values);
    entry.set("components", static_cast<double>(Components));
    return entry;
}

/**
 * @brief A surface as the arrays a `vtkPolyData` is built from.
 *
 * Points are three components (2-D padded with zero z), Float32Array when the
 * mesh's are float32 and Float64Array otherwise. Cells are three Uint32Arrays in
 * VTK's legacy layout (a count, then the ids) for the Verts, Lines and Polys
 * sections, filled in the VTP writer's stable partition of the block order;
 * cell data follows that order. Arrays are listed by sorted name, as the VTP
 * file lists them.
 */
val surface_to_buffers(const Mesh& rSurface) {
    const std::size_t nblocks = rSurface.NumCellBlocks();
    std::vector<int> section(nblocks);
    for (std::size_t bi = 0; bi < nblocks; ++bi)
        section[bi] = display_section_of(rSurface.Cells(bi));

    std::vector<std::size_t> block_order;
    block_order.reserve(nblocks);
    std::vector<std::uint32_t> cells[3];
    const auto narrow = [](std::int64_t Id) {
        if (Id < 0 || Id > std::numeric_limits<std::uint32_t>::max())
            throw meshioplusplus::WriteError("meshio++ (wasm): point index " + std::to_string(Id) +
                                             " does not fit in a 32-bit cell array");
        return static_cast<std::uint32_t>(Id);
    };
    for (int want = 0; want < 3; ++want)
        for (std::size_t bi = 0; bi < nblocks; ++bi) {
            if (section[bi] != want)
                continue;
            block_order.push_back(bi);
            const Mesh::CellView cb = rSurface.Cells(bi);
            std::vector<std::uint32_t>& out = cells[want];
            if (cb.IsRagged()) {
                for (std::size_t r = 0; r < cb.NumCells(); ++r) {
                    const std::size_t sz = cb.RowSize(r);
                    const std::int64_t* row = cb.Row(r);
                    out.push_back(static_cast<std::uint32_t>(sz));
                    for (std::size_t j = 0; j < sz; ++j)
                        out.push_back(narrow(row[j]));
                }
                continue;
            }
            const NDArray& conn_array = cb.Conn();
            const std::size_t k = cols_of(conn_array);
            if (want == 0 && k != 1)
                throw meshioplusplus::WriteError(
                    "meshio++ (wasm): vertex cells must have exactly one node");
            out.reserve(out.size() + cb.NumCells() * (k + 1));
            meshioplusplus::detail::dispatch_dtype(conn_array.Dtype(), [&]<class T>() {
                const T* conn = conn_array.As<T>();
                for (std::size_t r = 0; r < cb.NumCells(); ++r) {
                    out.push_back(static_cast<std::uint32_t>(k));
                    for (std::size_t j = 0; j < k; ++j)
                        out.push_back(narrow(static_cast<std::int64_t>(conn[r * k + j])));
                }
            });
        }

    // Points: three components, the dtype kept where vtk.js keeps it.
    const NDArray& points = rSurface.Points();
    const std::size_t num_points = rSurface.NumPoints();
    const std::size_t dim = rSurface.PointDim();
    val js_points = meshioplusplus::detail::dispatch_dtype(points.Dtype(), [&]<class T>() -> val {
        using Out = std::conditional_t<std::is_same_v<T, float>, float, double>;
        std::vector<Out> xyz(num_points * 3, Out(0));
        const T* src = points.As<T>();
        for (std::size_t r = 0; r < num_points; ++r)
            for (std::size_t c = 0; c < dim && c < 3; ++c)
                xyz[r * 3 + c] = static_cast<Out>(src[r * dim + c]);
        val arr = val::global(std::is_same_v<Out, float> ? "Float32Array" : "Float64Array")
                      .new_(js_num(xyz.size()));
        arr.call<void>("set", val(emscripten::typed_memory_view(xyz.size(), xyz.data())));
        return arr;
    });

    val point_data = val::array();
    for (const auto& name : rSurface.PointDataNames()) {
        NDArray scratch;
        const NDArray& d =
            meshioplusplus::detail::vtu_disk_array(name, rSurface.PointData(name), scratch);
        point_data.call<void>(
            "push", display_data_entry(name, display_typed_array({&d}), display_components(d)));
    }

    val cell_data = val::array();
    for (const auto& name : rSurface.CellDataNames()) {
        const std::size_t ndblocks = rSurface.CellDataNumBlocks(name);
        if (ndblocks == 0)
            continue;
        std::vector<NDArray> scratch(nblocks);
        std::vector<const NDArray*> parts;
        parts.reserve(block_order.size());
        for (std::size_t bi : block_order)
            if (bi < ndblocks)
                parts.push_back(&meshioplusplus::detail::vtu_disk_array(
                    name, rSurface.CellData(name, bi), scratch[bi]));
        if (parts.empty())
            continue;
        cell_data.call<void>("push", display_data_entry(name, display_typed_array(parts),
                                                        display_components(*parts.front())));
    }

    const auto uint32_cells = [&](int Section) {
        const std::vector<std::uint32_t>& rCells = cells[Section];
        val arr = val::global("Uint32Array").new_(js_num(rCells.size()));
        arr.call<void>("set", val(emscripten::typed_memory_view(rCells.size(), rCells.data())));
        return arr;
    };
    val out = val::object();
    out.set("points", js_points);
    out.set("verts", uint32_cells(0));
    out.set("lines", uint32_cells(1));
    out.set("polys", uint32_cells(2));
    out.set("pointData", point_data);
    out.set("cellData", cell_data);
    return out;
}

}  // namespace

/**
 * @brief Read `rInPath`, apply an operation pipeline, and write a renderable
 * surface to `rOutPath` -- all inside C++.
 *
 * Operations run in C++ on the mesh as read, so the pipeline needs no mesh to
 * cross the JS boundary between steps, and multi-component arrays reach the
 * output as they are.
 *
 * An **empty** pipeline is exactly `convertSurface`, which is deliberate: a
 * viewer can call this for both the plain display and the post-operation
 * display, so the two cannot drift apart. It is also what makes undo exact --
 * replaying a shortened pipeline from the original file needs no inverse
 * operations and no snapshots. `surfaceBuffersOps` is the same pipeline with
 * the surface returned as typed arrays instead of written.
 *
 * @param rOps JS array of `{op, ...params}`; see the `OpSpec` union in
 *   `wasm/index.d.ts`.
 * @param keepProvenance keep `surface:parent_cell` in the output (the picker
 *   needs it; the colour-by menu must filter it out).
 * @param compressVtp `false` writes a `.vtp` output as uncompressed base64
 *   (`registry_write_ex` with the `None` codec) instead of the registry's zlib
 *   default. Other output formats ignore it. The file has a 4-byte header
 *   unless an array could pass 4 GiB, which vtk.js (the browser viewer's
 *   reader) cannot read for 8-byte types.
 * @return `{steps: [{op, ...counters}], warnings: [string]}`.
 */
val convert_surface_ops(const std::string& rInPath, const std::string& rInFormat,
                        const std::string& rOutPath, const std::string& rOutFormat, const val& rOps,
                        bool keepProvenance, bool compressVtp) {
    return with_js_errors([&]() -> val {
        // An unknown input is reported before an unknown output, as it always
        // was; `display_surface` resolves the reader again when it reads.
        const std::string rfmt = resolve_format(rInPath, rInFormat);
        if (!wasm_reads(rfmt))
            throw meshioplusplus::ReadError(
                "meshio++ (wasm): unknown or unsupported input format '" + rfmt + "'" +
                compiled_out_hint(rfmt));
        std::string wfmt = resolve_write_format(rOutPath, rOutFormat);
        auto wit = registry_writers().find(wfmt);
        if (wit == registry_writers().end())
            throw meshioplusplus::WriteError(
                "meshio++ (wasm): unknown, read-only, or unsupported output format '" + wfmt + "'" +
                compiled_out_hint(wfmt));

        val steps = val::array();
        val warnings = val::array();
        const Mesh out_mesh =
            display_surface(rInPath, rInFormat, rOps, keepProvenance, steps, warnings);

        // See write_mesh()'s comment: bound scope-less notes to this write,
        // called after the pipeline steps and surface ops above so any notes
        // THEY raised are dropped rather than misattributed here, matching
        // every other scope-less write entry point. `registry_write_ex` bounds
        // them itself.
        if (!compressVtp && wfmt == "vtp") {
            // Binary must be explicit: with the default encoding an explicit
            // codec selects ASCII, which is larger and slower to parse.
            meshioplusplus::WriteOptions opts;
            opts.mEncoding = meshioplusplus::WriteEncoding::Binary;
            opts.mCodec = meshioplusplus::detail::VtkCodec::None;
            opts.mCodecSet = true;
            meshioplusplus::registry_write_ex(rOutPath, out_mesh, wfmt, opts);
        } else {
            meshioplusplus::detail::provenance_begin_write();
            wit->second(rOutPath, out_mesh);
        }

        val out = val::object();
        out.set("steps", steps);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief `convertSurfaceOps` without the file: the renderable surface comes
 * back as typed arrays laid out for a `vtkPolyData` (see `surface_to_buffers`).
 *
 * The browser viewer's render path. Writing, base64-encoding and compressing a
 * VTP that vtk.js then parses back on the main thread bought nothing the
 * arrays do not carry: multi-component data crosses as `components`.
 *
 * @return `{surface: {points, verts, lines, polys, pointData, cellData},
 *   steps, warnings}`.
 */
val surface_buffers_ops(const std::string& rInPath, const std::string& rInFormat, const val& rOps,
                        bool keepProvenance) {
    return with_js_errors([&]() -> val {
        val steps = val::array();
        val warnings = val::array();
        const Mesh surface =
            display_surface(rInPath, rInFormat, rOps, keepProvenance, steps, warnings);
        val out = val::object();
        out.set("surface", surface_to_buffers(surface));
        out.set("steps", steps);
        out.set("warnings", warnings);
        return out;
    });
}

namespace {

/// A list of strings from a JS array (or a single string), for the settings
/// converter and the sequence entry points.
std::vector<std::string> val_to_string_list(const val& rValue) {
    std::vector<std::string> out;
    if (rValue.isUndefined() || rValue.isNull())
        return out;
    if (rValue.isString()) {
        out.push_back(rValue.as<std::string>());
        return out;
    }
    const unsigned n = rValue["length"].as<unsigned>();
    out.reserve(n);
    for (unsigned i = 0; i < n; ++i)
        out.push_back(rValue[i].as<std::string>());
    return out;
}

}  // namespace

meshioplusplus::SequenceInput val_to_sequence_input(const val& rSource, const val& rOptions) {
    meshioplusplus::SequenceInput in;
    if (rSource.isString()) {
        const std::string text = rSource.as<std::string>();
        if (text.find('*') != std::string::npos || text.find('?') != std::string::npos)
            in.mPattern = text;
        else
            in.mPaths.push_back(text);
    } else {
        in.mPaths = val_to_string_list(rSource);
        if (in.mPaths.empty())
            throw meshioplusplus::ReadError(
                "meshio++ (wasm): the sequence input must be a pattern string or a "
                "non-empty array of paths");
    }
    if (rOptions.isUndefined() || rOptions.isNull())
        return in;
    check_settings_keys(rOptions, "the sequence options", {"format", "times", "timeFrom", "sort"});
    in.mFormat = settings_string(rOptions, "format", "the sequence options");
    val times = rOptions["times"];
    if (!times.isUndefined() && !times.isNull()) {
        const unsigned n = times["length"].as<unsigned>();
        for (unsigned i = 0; i < n; ++i)
            in.mTimes.push_back(times[i].as<double>());
    }
    in.mTimeFrom = meshioplusplus::sequence_time_from_name(
        settings_string(rOptions, "timeFrom", "the sequence options"));
    val sort = rOptions["sort"];
    if (!sort.isUndefined() && !sort.isNull())
        in.mSortExplicit = sort.as<bool>();
    return in;
}

namespace {

/// A parsed settings object, plus whether it used any sequence-only key.
struct SettingsDocument {
    meshioplusplus::SequencePipeline mSeq;
    bool mSequenceKeys = false;
};

/// A PascalCase settings object (the parsed form of a settings.json) -> the
/// core `SequencePipeline`. The wasm build carries no JSON parser --
/// `JSON.parse` is free on this platform, so the wrapper in
/// `src/wasm/src/index.mjs` parses text and this converter only walks the
/// already-parsed object.
///
/// ONE converter for both document shapes, exactly as the C++ JSON front-end
/// does: `run_pipeline_js` projects it down to the single-mesh `Pipeline` when
/// no sequence key was used, so a plain document takes the physically
/// unchanged path and a transient one is routed to the sequence driver.
/// The `Resample` settings object (or `resampleSequence`'s options):
/// `{Times: [...] | {Start, Stop, Step}, TimesFrom, Method, Extrapolate,
/// BlendPoints}` -- the same keys and rules as the core settings parser.
meshioplusplus::SequenceResample val_to_resample(const val& rObject, const char* pWhere) {
    check_settings_keys(rObject, pWhere,
                        {"Times", "TimesFrom", "Method", "Extrapolate", "BlendPoints"});
    meshioplusplus::SequenceResample rs;
    val times = rObject["Times"];
    if (!times.isUndefined() && !times.isNull()) {
        if (val::global("Array").call<bool>("isArray", times) ||
            val::global("ArrayBuffer").call<bool>("isView", times)) {
            const unsigned n = times["length"].as<unsigned>();
            for (unsigned i = 0; i < n; ++i)
                rs.mTimes.push_back(times[i].as<double>());
        } else {
            check_settings_keys(times, "Resample.Times", {"Start", "Stop", "Step"});
            rs.mTimes = meshioplusplus::resample_times_range(times["Start"].as<double>(),
                                                             times["Stop"].as<double>(),
                                                             times["Step"].as<double>());
        }
    }
    rs.mTimesFrom = settings_string(rObject, "TimesFrom", pWhere);
    if (rs.mTimes.empty() == rs.mTimesFrom.empty())
        throw meshioplusplus::ReadError(std::string("meshio++ (wasm): ") + pWhere +
                                        " needs exactly one of Times and TimesFrom");
    const std::string method = settings_string(rObject, "Method", pWhere);
    if (!method.empty())
        rs.mMethod = meshioplusplus::resample_method_from_name(method);
    const std::string extrap = settings_string(rObject, "Extrapolate", pWhere);
    if (extrap == "clamp")
        rs.mExtrapolate = meshioplusplus::ResampleExtrapolate::Clamp;
    else if (!extrap.empty() && extrap != "error")
        throw meshioplusplus::ReadError(std::string("meshio++ (wasm): ") + pWhere +
                                        ".Extrapolate must be \"error\" or \"clamp\"");
    val blend = rObject["BlendPoints"];
    if (!blend.isUndefined() && !blend.isNull())
        rs.mBlendPoints = blend.as<bool>();
    return rs;
}

SettingsDocument val_to_settings(const val& rSettings) {
    check_settings_keys(rSettings, "the settings object",
                        {"Version", "Input", "Operations", "Output", "Mode", "Parallel", "Prefetch",
                         "Workers", "Resample"});
    SettingsDocument parsed;
    meshioplusplus::SequencePipeline& pipeline = parsed.mSeq;
    val version = rSettings["Version"];
    if (!version.isUndefined() && !version.isNull())
        pipeline.mVersion = static_cast<int>(version.as<double>());

    val mode = rSettings["Mode"];
    if (!mode.isUndefined() && !mode.isNull()) {
        parsed.mSequenceKeys = true;
        pipeline.mMode = meshioplusplus::sequence_mode_from_name(mode.as<std::string>());
    }
    val parallel = rSettings["Parallel"];
    if (!parallel.isUndefined() && !parallel.isNull()) {
        parsed.mSequenceKeys = true;
        pipeline.mParallel = parallel.as<bool>();
    }
    val prefetch = rSettings["Prefetch"];
    if (!prefetch.isUndefined() && !prefetch.isNull()) {
        parsed.mSequenceKeys = true;
        pipeline.mPrefetch = prefetch.as<bool>();
    }
    val workers = rSettings["Workers"];
    if (!workers.isUndefined() && !workers.isNull()) {
        parsed.mSequenceKeys = true;
        pipeline.mWorkers = static_cast<int>(workers.as<double>());
    }

    val resample = rSettings["Resample"];
    if (!resample.isUndefined() && !resample.isNull()) {
        parsed.mSequenceKeys = true;
        pipeline.mResample = val_to_resample(resample, "Resample");
    }

    val input = rSettings["Input"];
    if (input.isUndefined() || input.isNull())
        throw meshioplusplus::ReadError("meshio++ (wasm): the settings object needs 'Input'");
    check_settings_keys(input, "Input",
                        {"Path", "Format", "Options", "Pattern", "Paths", "Times", "TimeFrom"});
    val path = input["Path"];
    val pattern = input["Pattern"];
    val paths = input["Paths"];
    const int given = (path.isUndefined() || path.isNull() ? 0 : 1) +
                      (pattern.isUndefined() || pattern.isNull() ? 0 : 1) +
                      (paths.isUndefined() || paths.isNull() ? 0 : 1);
    if (given == 0)
        throw meshioplusplus::ReadError(
            "meshio++ (wasm): Input.Path is required (or Input.Pattern / Input.Paths)");
    if (given > 1)
        throw meshioplusplus::ReadError(
            "meshio++ (wasm): Input names more than one source; set exactly one of Path, "
            "Pattern or Paths");
    if (given == 1 && !(path.isUndefined() || path.isNull())) {
        pipeline.mInput.mPaths.push_back(settings_string(input, "Path", "Input", true));
    } else if (!(pattern.isUndefined() || pattern.isNull())) {
        parsed.mSequenceKeys = true;
        pipeline.mInput.mPattern = settings_string(input, "Pattern", "Input", true);
    } else {
        parsed.mSequenceKeys = true;
        pipeline.mInput.mPaths = val_to_string_list(paths);
        if (pipeline.mInput.mPaths.empty())
            throw meshioplusplus::ReadError(
                "meshio++ (wasm): Input.Paths must be a non-empty array of strings");
    }
    val times = input["Times"];
    if (!times.isUndefined() && !times.isNull()) {
        parsed.mSequenceKeys = true;
        const unsigned n = times["length"].as<unsigned>();
        for (unsigned i = 0; i < n; ++i)
            pipeline.mInput.mTimes.push_back(times[i].as<double>());
    }
    val time_from = input["TimeFrom"];
    if (!time_from.isUndefined() && !time_from.isNull()) {
        parsed.mSequenceKeys = true;
        pipeline.mInput.mTimeFrom =
            meshioplusplus::sequence_time_from_name(time_from.as<std::string>());
    }
    pipeline.mInput.mFormat = settings_string(input, "Format", "Input");
    val opts = input["Options"];
    if (!opts.isUndefined() && !opts.isNull()) {
        check_settings_keys(opts, "Input.Options",
                            {"PointsOnly", "DataArrays", "TimeStep", "Lenient", "Mmap"});
        val points_only = opts["PointsOnly"];
        if (!points_only.isUndefined() && !points_only.isNull())
            pipeline.mInput.mOptions.mPointsOnly = points_only.as<bool>();
        val lenient = opts["Lenient"];
        if (!lenient.isUndefined() && !lenient.isNull())
            pipeline.mInput.mOptions.mLenient = lenient.as<bool>();
        val time_step = opts["TimeStep"];
        if (!time_step.isUndefined() && !time_step.isNull())
            pipeline.mInput.mOptions.mTimeStep = static_cast<int>(time_step.as<double>());
        val arrays = opts["DataArrays"];
        if (!arrays.isUndefined() && !arrays.isNull()) {
            std::vector<std::string> names;
            const unsigned n = arrays["length"].as<unsigned>();
            names.reserve(n);
            for (unsigned i = 0; i < n; ++i)
                names.push_back(arrays[i].as<std::string>());
            pipeline.mInput.mOptions.mDataArrays = std::move(names);
        }
        pipeline.mInput.mOptions.mMmap =
            meshioplusplus::pipeline_mmap_from_name(settings_string(opts, "Mmap", "Input.Options"));
    }

    val output = rSettings["Output"];
    if (output.isUndefined() || output.isNull())
        throw meshioplusplus::ReadError("meshio++ (wasm): the settings object needs 'Output'");
    // Version 2's spatial fan-out names its template `Pattern` (mutually
    // exclusive with `Path`), exactly as the JSON front-end and Python do.
    const bool v2 = pipeline.mVersion == 2;
    const val out_pattern = output["Pattern"];
    const bool has_pattern = v2 && !out_pattern.isUndefined() && !out_pattern.isNull();
    if (v2)
        check_settings_keys(output, "Output",
                            {"Path", "Pattern", "Format", "Encoding", "Codec", "FloatFormat"});
    else
        check_settings_keys(output, "Output",
                            {"Path", "Format", "Encoding", "Codec", "FloatFormat"});
    const val out_path = output["Path"];
    if (has_pattern && !out_path.isUndefined() && !out_path.isNull())
        throw meshioplusplus::ReadError(
            "meshio++ (wasm): Output.Path and Output.Pattern are mutually exclusive");
    pipeline.mOutput.mPath = settings_string(output, has_pattern ? "Pattern" : "Path", "Output",
                                             /*required=*/true);
    if (has_pattern && pipeline.mOutput.mPath.find("{key}") == std::string::npos &&
        pipeline.mOutput.mPath.find("{part}") == std::string::npos)
        throw meshioplusplus::ReadError("meshio++ (wasm): Output.Pattern requires {key} or {part}");
    pipeline.mOutput.mFormat = settings_string(output, "Format", "Output");
    pipeline.mOutput.mOptions.mEncoding =
        meshioplusplus::pipeline_encoding_from_name(settings_string(output, "Encoding", "Output"));
    const std::string codec = settings_string(output, "Codec", "Output");
    if (!codec.empty()) {
        pipeline.mOutput.mOptions.mCodec = meshioplusplus::pipeline_codec_from_name(codec);
        pipeline.mOutput.mOptions.mCodecSet = true;
    }
    pipeline.mOutput.mOptions.mFloatFormat = settings_string(output, "FloatFormat", "Output");

    val ops = rSettings["Operations"];
    if (!ops.isUndefined() && !ops.isNull()) {
        const unsigned n = ops["length"].as<unsigned>();
        for (unsigned i = 0; i < n; ++i) {
            val spec = ops[i];
            val op_name = spec["Op"];
            if (op_name.isUndefined() || op_name.isNull())
                throw meshioplusplus::ReadError("meshio++ (wasm): Operations[" + std::to_string(i) +
                                                "] needs 'Op'");
            meshioplusplus::PipelineStep step;
            step.mOp = op_name.as<std::string>();
            val keys = val::global("Object").call<val>("keys", spec);
            const unsigned nk = keys["length"].as<unsigned>();
            for (unsigned k = 0; k < nk; ++k) {
                const std::string key = keys[k].as<std::string>();
                if (key == "Op")
                    continue;
                val v = spec[key];
                if (v.isUndefined() || v.isNull())
                    continue;
                step.mParams.emplace(key, val_to_pipeline_value(v, key));
            }
            // Version 2's own vocabulary (`Inputs`-backed multi-mesh steps and
            // terminal fan-out) is validated by `run_pipeline`; validating it
            // as v1 here would reject `Merge` before it could run.
            if (pipeline.mVersion != 2)
                meshioplusplus::validate_pipeline_step(step);
            pipeline.mSteps.push_back(std::move(step));
        }
    }
    return parsed;
}

/// Project a parsed document down to the single-mesh model. Only called when
/// no sequence key was used, so nothing can be lost here.
meshioplusplus::Pipeline settings_to_pipeline(const SettingsDocument& rParsed) {
    meshioplusplus::Pipeline out;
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

/// The shared `{steps, warnings}` report shape.
val report_to_val(const meshioplusplus::PipelineReport& rReport) {
    val steps = val::array();
    for (const auto& entry : rReport.mSteps) {
        val step = val::object();
        step.set("op", entry.mOp);
        for (const auto& counter : entry.mCounters)
            step.set(counter.first, counter.second);
        steps.call<void>("push", step);
    }
    val warnings = val::array();
    for (const auto& warning : rReport.mWarnings)
        warnings.call<void>("push", warning);
    val out = val::object();
    out.set("steps", steps);
    out.set("warnings", warnings);
    return out;
}

}  // namespace

/**
 * @brief Run a whole settings pipeline (PascalCase settings object; see
 * `doc/pipeline.md`) against MEMFS paths.
 *
 * The wrapper accepts an object, a JSON string, or a MEMFS `.json` path --
 * string forms are `JSON.parse`d in `src/wasm/src/index.mjs`, so this build
 * needs no nlohmann and `wasm.yml` needs no submodule.
 *
 * @return `{steps: [{op, ...counters}], warnings: [string]}` -- `op` and the
 * counter keys are the canonical PascalCase vocabulary here, unlike
 * `convertSurfaceOps`' pre-existing camelCase report.
 */
val run_pipeline_js(const val& rSettings) {
    return with_js_errors([&]() -> val {
        const SettingsDocument parsed = val_to_settings(rSettings);
        // A document using no sequence key and naming a plain output IS a
        // single-mesh run and takes the unchanged path; anything else is
        // routed to the sequence driver, so nobody has to know which kind of
        // document they hold (the same rule both CLIs and Python follow).
        // Version 2 is spatial: it materializes ONE state (default first step,
        // like an auxiliary `Inputs` path), never an implicit time/branch
        // cross-product -- so it never reaches the sequence driver.
        if (parsed.mSeq.mVersion == 2)
            return report_to_val(meshioplusplus::run_pipeline(settings_to_pipeline(parsed)));
        if (!parsed.mSequenceKeys &&
            !meshioplusplus::sequence_input_needs_driver(parsed.mSeq.mInput, parsed.mSeq.mOutput))
            return report_to_val(meshioplusplus::run_pipeline(settings_to_pipeline(parsed)));
        return report_to_val(meshioplusplus::run_sequence_pipeline(parsed.mSeq));
    });
}

/**
 * @brief The ordered plan for a sequence: which MEMFS files, which step inside
 * each, and each step's time value.
 *
 * Reads no heavy data. `source` is a glob pattern (`*` and `?` only; the
 * directory part is literal) or an array of paths; `options` is
 * `{format, times, timeFrom, sort}`.
 *
 * @return `[{path, step, time, timeSource}]` in natural-numeric order, so
 * `out_9.vtu` precedes `out_10.vtu`. `timeSource` is `"explicit"`, `"file"`,
 * `"filename"` or `"index"` -- reported rather than left to be guessed.
 */
val sequence_entries_js(const val& rSource, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const std::vector<meshioplusplus::SequenceEntry> entries =
            meshioplusplus::sequence_expand(val_to_sequence_input(rSource, rOptions));
        val out = val::array();
        for (const meshioplusplus::SequenceEntry& e : entries) {
            val entry = val::object();
            entry.set("path", e.mPath);
            entry.set("step", static_cast<double>(e.mStep));
            entry.set("time", e.mTime);
            entry.set("timeSource",
                      std::string(meshioplusplus::sequence_time_source_name(e.mTimeSource)));
            out.call<void>("push", entry);
        }
        return out;
    });
}

/**
 * @brief Fan-in: every step of `source` into one multi-step file at `outPath`.
 *
 * Streams -- one mesh alive at a time, whatever the step count. A format that
 * cannot hold a series throws naming itself and pointing at `{step}`, never a
 * silent truncation to the first step.
 *
 * @return the number of steps written.
 */
double sequence_to_timeseries_js(const val& rSource, const std::string& rOutPath,
                                 const std::string& rOutFormat, const val& rOptions) {
    return with_js_errors([&]() -> double {
        meshioplusplus::SequenceInput in = val_to_sequence_input(rSource, rOptions);
        meshioplusplus::SequenceOutput out;
        out.mPath = rOutPath;
        out.mFormat = rOutFormat;
        const std::size_t n = meshioplusplus::sequence_expand(in).size();
        meshioplusplus::sequence_to_timeseries(in, out);
        return static_cast<double>(n);
    });
}

/**
 * @brief Resample `source` onto new times and write it to `outPath`: one file
 * per target time when it carries `{step}`/`{index}`, else one series file.
 * `resample` is the `Resample` settings object (`{Times, TimesFrom, Method,
 * Extrapolate, BlendPoints}`); `options` the sequence options. At most two
 * source meshes are alive at once. See doc/sequences.md.
 *
 * @return the number of target times written.
 */
double resample_sequence_js(const val& rSource, const std::string& rOutPath, const val& rResample,
                            const std::string& rOutFormat, const val& rOptions) {
    return with_js_errors([&]() -> double {
        meshioplusplus::SequencePipeline p;
        p.mInput = val_to_sequence_input(rSource, rOptions);
        p.mOutput.mPath = rOutPath;
        p.mOutput.mFormat = rOutFormat;
        p.mResample = val_to_resample(rResample, "the resample options");
        meshioplusplus::run_sequence_pipeline(p);
        if (!p.mResample->mTimes.empty())
            return static_cast<double>(p.mResample->mTimes.size());
        meshioplusplus::SequenceInput other;
        other.mPattern = p.mResample->mTimesFrom;
        return static_cast<double>(meshioplusplus::sequence_expand(other).size());
    });
}

/**
 * @brief `a` with every floating-point data array blended to `(1 - w) a + w b`
 * (integer data from the nearer step); the steps must share a topology.
 * See operations/blend.hpp.
 */
val blend_steps_js(const val& rA, const val& rB, double w, bool blendPoints) {
    return with_js_errors([&]() -> val {
        meshioplusplus::BlendOptions opts;
        opts.mBlendPoints = blendPoints;
        return mesh_to_val(meshioplusplus::blend_steps(val_to_mesh(rA), val_to_mesh(rB), w, opts));
    });
}

/**
 * @brief Fan-out: each step of the multi-step file `inPath` to `outPattern`,
 * which must contain `{step}` or `{index}`. Streams likewise.
 *
 * @return the MEMFS paths written, so the caller can read them straight back.
 */
val timeseries_to_sequence_js(const std::string& rInPath, const std::string& rInFormat,
                              const std::string& rOutPattern, const std::string& rOutFormat) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SequenceOutput out;
        out.mPath = rOutPattern;
        out.mFormat = rOutFormat;
        meshioplusplus::ReadOptions opts;
        meshioplusplus::timeseries_to_sequence(rInPath, rInFormat, opts, out);
        // Recover the written names the same way the driver produced them.
        meshioplusplus::SequenceInput in;
        in.mPaths = {rInPath};
        in.mFormat = rInFormat;
        const std::size_t n = meshioplusplus::sequence_expand(in).size();
        val paths = val::array();
        for (std::size_t i = 0; i < n; ++i)
            paths.call<void>("push", meshioplusplus::sequence_expand_pattern(rOutPattern, i, n));
        return paths;
    });
}

/** @brief The shared `num_nodes_per_cell` metadata table, as a plain JS object. */
val num_nodes_per_cell_js() {
    val out = val::object();
    for (const auto& kv : meshioplusplus::num_nodes_per_cell())
        out.set(kv.first, kv.second);
    return out;
}

/** @brief The shared `topological_dimension` metadata table, as a plain JS object. */
val topological_dimension_js() {
    val out = val::object();
    for (const auto& kv : meshioplusplus::topological_dimension())
        out.set(kv.first, kv.second);
    return out;
}

/** @brief The compile-time mesh backend ("native" for the shipped wasm build). */
std::string mesh_backend_js() {
    return meshioplusplus::mesh_backend_name();
}

/**
 * @brief The compile-time parallel backend ("seq" for the sequential wasm
 * artifact, "openmp" for the threaded meshioplusplus_wasm_mt one). Lets a
 * consumer -- and the smoke test -- confirm which of the two artifacts loaded.
 */
std::string parallel_backend_js() {
    return meshioplusplus::parallel_backend_name();
}

/**
 * @brief Whether the optional cgnslib (CGNS MLL) backend is linked in.
 *
 * CGNS itself works either way -- meshio++ reads and writes it over raw HDF5,
 * polyhedral `NGON_n`/`NFACE_n` sections included. What this reports is whether
 * **ADF-backed containers** (which are not HDF5 at all) and the **CGNS 3.x**
 * section layout are reachable. Exposed so the smoke test can *assert* the
 * artifact was linked against it: without a probe, a build that silently
 * dropped the dependency reads identically for every file we produce ourselves,
 * and the regression would surface only on a user's ADF file.
 */
bool has_cgnslib_js() {
#ifdef MESHIOPLUSPLUS_HAS_HDF5
    return meshioplusplus::cgns_has_cgnslib();
#else
    return false;
#endif
}

/**
 * @brief Whether OpenCASCADE is linked in: STEP and IGES read, `fitCad` runs.
 * True only in the full artifact (`meshioplusplus_wasm_full[_mt]`).
 */
bool has_occt_js() {
    return meshioplusplus::cad_read_has_occt();
}

/**
 * @brief Whether the KaHIP kaffpa partitioner is linked in: `partition` with
 * `method: 'kahip'`. True only in the full artifact
 * (`meshioplusplus_wasm_full[_mt]`).
 */
bool has_kahip_js() {
    return meshioplusplus::partition_has_kahip();
}

/// Whether the VTK XML zstd block codec is linked in (the full artifact).
bool has_zstd_js() {
    return meshioplusplus::detail::vtk_codec_available(meshioplusplus::detail::VtkCodec::ZSTD);
}

/// Whether the VTK XML lz4 block codec is linked in (the full artifact).
bool has_lz4_js() {
    return meshioplusplus::detail::vtk_codec_available(meshioplusplus::detail::VtkCodec::LZ4);
}

/// Whether meshopt-compressed glTF is read and written (the full artifact).
bool has_meshopt_js() {
#ifdef MESHIOPLUSPLUS_HAS_MESHOPT
    return true;
#else
    return false;
#endif
}

/// Whether Draco-compressed glTF is read (the full artifact).
bool has_draco_js() {
#ifdef MESHIOPLUSPLUS_HAS_DRACO
    return true;
#else
    return false;
#endif
}

/// Whether bzip2 is linked in: libMesh `.xda.bz2`/`.xdr.bz2` (the full artifact).
bool has_bzip2_js() {
#ifdef MESHIOPLUSPLUS_HAS_BZIP2
    return true;
#else
    return false;
#endif
}

/**
 * @brief Which artifact this is: "lean" (`meshioplusplus_wasm[_mt]`, MIT) or
 * "full" (`meshioplusplus_wasm_full[_mt]`, with OpenCASCADE and the codecs).
 * The loader checks it, so a `locateFile` that hands it the other artifact's
 * binary fails at load rather than at the first CAD call.
 */
std::string build_flavour_js() {
#ifdef MESHIOPLUSPLUS_WASM_FULL
    return "full";
#else
    return "lean";
#endif
}

/**
 * @brief The format names this build can actually read and write.
 *
 * `{readers: [...], writers: [...]}`, both sorted (the registry tables are
 * `std::map`). This is what a caller needs to build a file-picker filter or a
 * "convert to" menu without hardcoding a table that silently drifts from the
 * build -- the HDF5/netCDF-backed formats are absent from the wasm build, and
 * a few formats are read-only or write-only. `step` and `iges` are readers only
 * where OpenCASCADE is linked (the full artifact); `step` is a writer in both.
 */
val available_formats_js() {
    val readers = val::array();
    val writers = val::array();
    unsigned i = 0;
    for (const auto& kv : registry_readers())
        if (wasm_reads(kv.first))
            readers.set(i++, kv.first);
    i = 0;
    for (const auto& kv : registry_writers())
        writers.set(i++, kv.first);
    val out = val::object();
    out.set("readers", readers);
    out.set("writers", writers);
    return out;
}

namespace {

// The embedded MCP servers: an integer handle into a module-local table, as the
// surface queries are. Their tools' paths are MEMFS ones.
std::unordered_map<int, std::unique_ptr<meshioplusplus::McpServer>>& mcp_server_table() {
    static std::unordered_map<int, std::unique_ptr<meshioplusplus::McpServer>> table;
    return table;
}

meshioplusplus::McpServer& mcp_server_lookup(int handle) {
    auto it = mcp_server_table().find(handle);
    if (it == mcp_server_table().end())
        throw std::invalid_argument("meshio++ (wasm): invalid or already-freed MCP server " +
                                    std::to_string(handle));
    return *it->second;
}

int mcp_server_create_js(const std::string& rRoot, const val& rTools, double cacheBytes,
                         const std::string& rName, const std::string& rVersion,
                         const std::string& rInstructions) {
    return with_js_errors([&]() -> int {
        static int next_handle = 1;
        meshioplusplus::McpOptions options;
        options.mRoot = rRoot;
        options.mTools = val_to_string_list(rTools);
        options.mCacheBytes = static_cast<std::int64_t>(cacheBytes);
        options.mName = rName;
        options.mVersion = rVersion;
        options.mInstructions = rInstructions;
        auto server = std::make_unique<meshioplusplus::McpServer>(std::move(options));
        const int handle = next_handle++;
        mcp_server_table().emplace(handle, std::move(server));
        return handle;
    });
}

std::string mcp_server_handle_js(int handle, const std::string& rMessage) {
    return with_js_errors([&]() { return mcp_server_lookup(handle).HandleMessage(rMessage); });
}

// The loader wraps the caller's function into one that never throws, since a JS
// exception would unwind past the server's frames: it returns {ok, text}.
void mcp_server_add_tool_js(int handle, const std::string& rName, const std::string& rDescription,
                            const std::string& rSchema, const val& rRun) {
    with_js_errors([&] {
        mcp_server_lookup(handle).AddTool(rName, rDescription, rSchema,
                                          [run = rRun](const std::string& rArguments) {
                                              const val out = run(rArguments);
                                              std::string text = out["text"].as<std::string>();
                                              if (!out["ok"].as<bool>())
                                                  throw std::runtime_error(text);
                                              return text;
                                          });
    });
}

void mcp_server_free_js(int handle) {
    mcp_server_table().erase(handle);
}

}  // namespace

void init_js_io() {
    emscripten::function("readMesh", &read_mesh);
    emscripten::function("medMeshNames", &med_mesh_names_js);
    emscripten::function("readMedNamed", &med_read_named_js);
    emscripten::function("readOpenfoamCloud", &openfoam_read_cloud_js);
    emscripten::function("writeMedMulti", &med_write_multi_js);
    emscripten::function("readMeshSelective", &read_mesh_selective);
    emscripten::function("readMetadata", &read_metadata_js);
    emscripten::function("readerSupportsOptions", &reader_supports_options_js);
    emscripten::function("writeMesh", &write_mesh);
    emscripten::function("writeGltf", &write_gltf_mesh);
    emscripten::function("convert", &convert);
    emscripten::function("convertSurface", &convert_surface);
    emscripten::function("convertSurfaceOps", &convert_surface_ops);
    emscripten::function("surfaceBuffersOps", &surface_buffers_ops);
    emscripten::function("runPipeline", &run_pipeline_js);
    emscripten::function("mcpServerCreate", &mcp_server_create_js);
    emscripten::function("mcpServerHandle", &mcp_server_handle_js);
    emscripten::function("mcpServerAddTool", &mcp_server_add_tool_js);
    emscripten::function("mcpServerFree", &mcp_server_free_js);
    // Sequences (multi-file / transient datasets) over MEMFS paths -- the same
    // surface `convert`/`runPipeline` already work on. See doc/sequences.md.
    emscripten::function("sequenceEntries", &sequence_entries_js);
    emscripten::function("sequenceToTimeseries", &sequence_to_timeseries_js);
    emscripten::function("timeseriesToSequence", &timeseries_to_sequence_js);
    emscripten::function("resampleSequence", &resample_sequence_js);
    emscripten::function("blendSteps", &blend_steps_js);
    emscripten::function("numNodesPerCell", &num_nodes_per_cell_js);
    emscripten::function("topologicalDimension", &topological_dimension_js);
    emscripten::function("meshBackend", &mesh_backend_js);
    emscripten::function("parallelBackend", &parallel_backend_js);
    emscripten::function("hasCgnslib", &has_cgnslib_js);
    emscripten::function("hasOcct", &has_occt_js);
    emscripten::function("hasKahip", &has_kahip_js);
    emscripten::function("hasZstd", &has_zstd_js);
    emscripten::function("hasLz4", &has_lz4_js);
    emscripten::function("hasMeshopt", &has_meshopt_js);
    emscripten::function("hasDraco", &has_draco_js);
    emscripten::function("hasBzip2", &has_bzip2_js);
    emscripten::function("buildFlavour", &build_flavour_js);
    emscripten::function("availableFormats", &available_formats_js);
}

}  // namespace meshioplusplus_js
