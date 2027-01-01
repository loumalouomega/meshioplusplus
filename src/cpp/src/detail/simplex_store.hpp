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
 * @file detail/simplex_store.hpp
 * @brief What PhysicsNeMo's `.pmsh` and `.zarr` mesh stores share: a mesh reduced to one
 * simplex kind and named arrays, and the files of a store that is a directory.
 *
 * Core-private. The reduction is the Python bridge's `_to_physicsnemo_payload`.
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <set>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/pmsh.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "json_value.hpp"

namespace meshioplusplus::detail {

/// The three data groups, in the order a store declares them.
inline constexpr const char* kStoreGroups[] = {"point_data", "cell_data", "global_data"};

/// A mesh of one simplex kind.
struct SimplexPayload {
    /// `(n, dim)`, Float32 or Float64.
    NDArray mPoints;
    /// `(m, k)` Int64, k nodes per cell; `(0, 1)` for a point cloud.
    NDArray mCells;
    /// The arrays of each of `kStoreGroups`, by name.
    std::vector<std::pair<std::string, NDArray>> mGroups[3];
    /// Those of them that are of truth values, held as UInt8.
    std::set<std::string> mBools[3];
    /// What was dropped.
    std::vector<std::string> mNotes;
};

/**
 * @brief Reduce a mesh to the simplices of one dimension.
 * @param rMesh The mesh.
 * @param ManifoldDim 0 to 3, or -1 for the highest dimension present.
 * @param Float32 Points as Float32.
 * @throws WriteError if the mesh has no cells of that dimension, or its points too few
 *         coordinates.
 */
SimplexPayload simplex_payload(const Mesh& rMesh, std::int32_t ManifoldDim, bool Float32);

/// The mesh of a payload that was read.
Mesh simplex_payload_mesh(SimplexPayload& rPayload, const char* pFormat);

/**
 * @brief Names for arrays that become files or directories.
 *
 * A separator or a control character becomes `_` (and, on Windows, what its file names
 * cannot hold), `.`, `..` and a name of @p rReserved get a `_` at the end, and so does
 * one that is taken. Each change is a note.
 */
void store_safe_names(SimplexPayload& rPayload, const std::vector<std::string>& rReserved);

/// Whether @p rName is one file or directory name and nothing else.
bool store_is_name(std::string_view Name);

/// Make @p rRoot an empty directory: an earlier store (with @p pMarker in it) is removed.
void store_prepare(const std::filesystem::path& rRoot, const char* pMarker, const char* pFormat);

/// The JSON document in a file.
JsonValue store_read_json(const std::filesystem::path& rPath, const char* pFormat);

/// Write the bytes of a file, creating its directory.
void store_write_file(const std::filesystem::path& rPath, std::string_view Bytes,
                      const char* pFormat);

/// Hand the notes to the caller, or log them.
void store_tell(std::vector<std::string>& rNotes, std::vector<std::string>* pNotes,
                const char* pFormat);

/// IEEE half precision, little-endian, as Float32.
void store_half_to_float(const unsigned char* pSrc, std::size_t Count, float* pDst);

/// The product of @p rShape and @p ItemSize, or ReadError when it overflows.
std::size_t store_nbytes(const std::vector<std::size_t>& rShape, std::size_t ItemSize,
                         const char* pFormat);

/// An array's `shape` member.
std::vector<std::size_t> store_shape(const JsonValue* pShape, const char* pFormat,
                                     const std::string& rName);

}  // namespace meshioplusplus::detail
