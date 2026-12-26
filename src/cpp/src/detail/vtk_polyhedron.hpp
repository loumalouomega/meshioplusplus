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
 * @file detail/vtk_polyhedron.hpp
 * @brief Shared helpers for VTK four-array polyhedra and signed shared face ids.
 *
 * A **core-private** header (like `detail/vtk_hex_order.hpp`): no installed
 * header names it, so it adds nothing to the public API or ABI.
 *
 * Both VTKHDF (version 2.9+) and VTK XML (version 2.5+) allow a face shared by
 * two polyhedra to be stored once, with the opposite cell referencing face `n`
 * as `-(n + 1)` to traverse its nodes in reverse order.
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/exceptions.hpp"

namespace meshioplusplus {
namespace detail {

/// Newest VTK XML minor version whose polyhedron layout this reader knows (2.5 adds signed ids).
constexpr int kVtkXmlKnownMinor = 5;

/// Parse a "major.minor" version attribute such as "2.3" or "2.5".
inline std::optional<std::pair<int, int>> vtk_parse_version_pair(std::string_view rText) {
    const std::size_t dot = rText.find('.');
    if (dot == std::string_view::npos || dot == 0 || dot + 1 >= rText.size())
        return std::nullopt;
    auto parse_part = [](std::string_view s) -> std::optional<int> {
        int val = 0;
        for (char c : s) {
            if (c < '0' || c > '9')
                return std::nullopt;
            if (val > 1000000)
                return std::nullopt;
            val = val * 10 + (c - '0');
        }
        return val;
    };
    const auto major = parse_part(rText.substr(0, dot));
    const auto minor = parse_part(rText.substr(dot + 1));
    if (!major || !minor)
        return std::nullopt;
    return std::pair<int, int>{*major, *minor};
}

/// Decode a possibly-signed VTK face reference (`n` forward, `-(n+1)` reversed)
/// and validate it against `FaceCount`. Returns `(face_index, reversed)`.
inline std::pair<std::size_t, bool> vtk_decode_signed_face_id(std::int64_t RawId,
                                                              std::int64_t FaceCount,
                                                              std::size_t CellIdx,
                                                              const char* pFormat) {
    const bool reversed = RawId < 0;
    // Compute -(RawId + 1) without risking signed overflow on INT64_MIN.
    const std::int64_t face = reversed ? -(RawId + 1) : RawId;
    if (face < 0 || face >= FaceCount) {
        throw ReadError(std::string(pFormat) + ": polyhedron cell " + std::to_string(CellIdx) +
                        " references out-of-range face id " + std::to_string(RawId) +
                        " (piece has " + std::to_string(FaceCount) + " faces)");
    }
    return {static_cast<std::size_t>(face), reversed};
}

/**
 * @brief Validate a piece's raw `polyhedron_to_faces` ids against `FaceCount`
 *        **before** shifting them by `FaceStart` into a multi-piece array.
 *
 * Positive ids shift towards `+inf` (`id + FaceStart`); negative ids encoding
 * reversed shared faces `-(n + 1)` shift away from zero (`id - FaceStart`),
 * keeping `-(n + FaceStart + 1)` invariant.
 */
inline void vtk_shift_polyhedron_face_ids(std::int64_t* pToFaces, std::size_t Count,
                                          std::int64_t FaceCount, std::int64_t FaceStart,
                                          std::size_t PieceIdx, const char* pFormat) {
    for (std::size_t i = 0; i < Count; ++i) {
        const std::int64_t raw = pToFaces[i];
        const bool reversed = raw < 0;
        const std::int64_t face = reversed ? -(raw + 1) : raw;
        if (face < 0 || face >= FaceCount) {
            throw ReadError(std::string(pFormat) + ": piece " + std::to_string(PieceIdx) +
                            " PolyhedronToFaces id " + std::to_string(raw) +
                            " is out of range for " + std::to_string(FaceCount) + " faces");
        }
        pToFaces[i] = reversed ? raw - FaceStart : raw + FaceStart;
    }
}

/**
 * @brief Convert one piece's four-array VTK polyhedron representation
 *        (`face_connectivity`, `face_offsets`, `polyhedron_to_faces`,
 *        `polyhedron_offsets`) into the legacy flat `faces` / `faceoffsets`
 *        stream consumed by `detail::reconstruct_cells`.
 *
 * Both `rFaceOffsets` (`num_faces + 1`) and `rPolyOffsets` (`num_cells + 1`)
 * follow VTK's `vtkCellArray` layout starting at 0, with zero-length spans for
 * non-polyhedral cells. Negative face ids `-(n + 1)` are decoded as face `n`
 * with its nodes reversed.
 */
inline void vtk_four_array_to_legacy_faces(const std::vector<std::int64_t>& rFaceConn,
                                           const std::vector<std::int64_t>& rFaceOffsets,
                                           const std::vector<std::int64_t>& rToFaces,
                                           const std::vector<std::int64_t>& rPolyOffsets,
                                           const std::vector<std::int64_t>& rTypes,
                                           std::vector<std::int64_t>& rLegacyFaces,
                                           std::vector<std::int64_t>& rLegacyFaceOffsets,
                                           const char* pFormat) {
    const std::size_t ncells = rTypes.size();
    if (rFaceOffsets.empty() || rFaceOffsets[0] != 0)
        throw ReadError(std::string(pFormat) + ": 'face_offsets' must start with 0");
    const std::size_t nfaces = rFaceOffsets.size() - 1;
    std::int64_t prev = 0;
    for (std::size_t f = 0; f <= nfaces; ++f) {
        const std::int64_t off = rFaceOffsets[f];
        if (off < prev || static_cast<std::uint64_t>(off) > rFaceConn.size())
            throw ReadError(std::string(pFormat) + ": 'face_offsets' entry out of range");
        prev = off;
    }
    if (rPolyOffsets.size() != ncells + 1 || rPolyOffsets[0] != 0)
        throw ReadError(std::string(pFormat) +
                        ": 'polyhedron_offsets' must have NumberOfCells + 1 entries starting at 0");
    prev = 0;
    for (std::size_t c = 0; c <= ncells; ++c) {
        const std::int64_t off = rPolyOffsets[c];
        if (off < prev || static_cast<std::uint64_t>(off) > rToFaces.size())
            throw ReadError(std::string(pFormat) + ": 'polyhedron_offsets' entry out of range");
        prev = off;
    }

    rLegacyFaces.clear();
    rLegacyFaceOffsets.assign(ncells, -1);
    const auto nfaces_i64 = static_cast<std::int64_t>(nfaces);
    for (std::size_t c = 0; c < ncells; ++c) {
        if (rTypes[c] != 42)
            continue;
        const auto ps = static_cast<std::size_t>(rPolyOffsets[c]);
        const auto pe = static_cast<std::size_t>(rPolyOffsets[c + 1]);
        rLegacyFaces.push_back(static_cast<std::int64_t>(pe - ps));
        for (std::size_t i = ps; i < pe; ++i) {
            const auto [f, rev] = vtk_decode_signed_face_id(rToFaces[i], nfaces_i64, c, pFormat);
            const auto fs = static_cast<std::size_t>(rFaceOffsets[f]);
            const auto fe = static_cast<std::size_t>(rFaceOffsets[f + 1]);
            rLegacyFaces.push_back(static_cast<std::int64_t>(fe - fs));
            if (rev) {
                for (std::size_t k = fe; k > fs; --k)
                    rLegacyFaces.push_back(rFaceConn[k - 1]);
            } else {
                rLegacyFaces.insert(rLegacyFaces.end(), rFaceConn.begin() + static_cast<std::ptrdiff_t>(fs),
                                    rFaceConn.begin() + static_cast<std::ptrdiff_t>(fe));
            }
        }
        rLegacyFaceOffsets[c] = static_cast<std::int64_t>(rLegacyFaces.size());
    }
}

}  // namespace detail
}  // namespace meshioplusplus
