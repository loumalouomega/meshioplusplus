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
 * as `-(n + 1)` to traverse its nodes in reverse order. The readers undo that;
 * `VtkFaceTable` makes it, for the writers' share-faces option.
 */

// System includes
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/exceptions.hpp"

namespace meshioplusplus::detail {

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
 * `rFaceOffsets` and `rPolyOffsets` give where each face and each cell ends, as
 * VTK's XML files do (they skip the first 0 of a `vtkCellArray`), with
 * zero-length spans for non-polyhedral cells; a leading 0 is accepted too. Negative face ids `-(n +
 * 1)` are decoded as face `n` with its nodes reversed.
 */
inline void vtk_four_array_to_legacy_faces(
    const std::vector<std::int64_t>& rFaceConn, const std::vector<std::int64_t>& rFaceEnds,
    const std::vector<std::int64_t>& rToFaces, const std::vector<std::int64_t>& rPolyEnds,
    const std::vector<std::int64_t>& rTypes, std::vector<std::int64_t>& rLegacyFaces,
    std::vector<std::int64_t>& rLegacyFaceOffsets, const char* pFormat) {
    const std::size_t ncells = rTypes.size();
    // No face ends at 0, so a first 0 is the start of the first face.
    std::vector<std::int64_t> face_offsets(1, 0), poly_offsets(1, 0);
    const bool face_start = !rFaceEnds.empty() && rFaceEnds[0] == 0;
    face_offsets.insert(face_offsets.end(), rFaceEnds.begin() + (face_start ? 1 : 0),
                        rFaceEnds.end());
    const std::size_t nfaces = face_offsets.size() - 1;
    std::int64_t prev = 0;
    for (std::size_t f = 0; f <= nfaces; ++f) {
        const std::int64_t off = face_offsets[f];
        if (off < prev || static_cast<std::uint64_t>(off) > rFaceConn.size())
            throw ReadError(std::string(pFormat) + ": 'face_offsets' entry out of range");
        prev = off;
    }
    const bool poly_start = rPolyEnds.size() == ncells + 1 && rPolyEnds[0] == 0;
    if (!poly_start && rPolyEnds.size() != ncells)
        throw ReadError(std::string(pFormat) +
                        ": 'polyhedron_offsets' must have NumberOfCells entries");
    poly_offsets.insert(poly_offsets.end(), rPolyEnds.begin() + (poly_start ? 1 : 0),
                        rPolyEnds.end());
    prev = 0;
    for (std::size_t c = 0; c <= ncells; ++c) {
        const std::int64_t off = poly_offsets[c];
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
        const auto ps = static_cast<std::size_t>(poly_offsets[c]);
        const auto pe = static_cast<std::size_t>(poly_offsets[c + 1]);
        rLegacyFaces.push_back(static_cast<std::int64_t>(pe - ps));
        for (std::size_t i = ps; i < pe; ++i) {
            const auto [f, rev] = vtk_decode_signed_face_id(rToFaces[i], nfaces_i64, c, pFormat);
            const auto fs = static_cast<std::size_t>(face_offsets[f]);
            const auto fe = static_cast<std::size_t>(face_offsets[f + 1]);
            rLegacyFaces.push_back(static_cast<std::int64_t>(fe - fs));
            if (rev) {
                for (std::size_t k = fe; k > fs; --k)
                    rLegacyFaces.push_back(rFaceConn[k - 1]);
            } else {
                rLegacyFaces.insert(rLegacyFaces.end(),
                                    rFaceConn.begin() + static_cast<std::ptrdiff_t>(fs),
                                    rFaceConn.begin() + static_cast<std::ptrdiff_t>(fe));
            }
        }
        rLegacyFaceOffsets[c] = static_cast<std::int64_t>(rLegacyFaces.size());
    }
}

/**
 * @brief The four-array face table of a polyhedral write: faces in file order,
 *        and the (signed) face ids of the cells.
 *
 * With sharing off every face is a new entry and the ids count up. With it on,
 * a face already in the table is referenced instead: as `n` when its nodes run
 * the same way round, as `-(n + 1)` when they run the other way. Two faces are
 * the same only when one is a rotation of the other or of its reverse, so what
 * a reader rebuilds has the same oriented faces (a shared one possibly starting
 * at another of its nodes).
 */
class VtkFaceTable {
public:
    explicit VtkFaceTable(bool Share) : mShare(Share) {}

    std::vector<std::int64_t> mConnectivity;  ///< face nodes, faces end to end
    std::vector<std::int64_t> mSizes;         ///< nodes of each face
    std::vector<std::int64_t> mToFaces;       ///< the cells' face ids, cells end to end

    /// Add the next face of the current cell.
    void Add(const std::int64_t* pNodes, std::size_t NumNodes) {
        const auto next = static_cast<std::int64_t>(mSizes.size());
        if (mShare) {
            std::vector<std::int64_t> ring(pNodes, pNodes + NumNodes);
            std::vector<std::int64_t> reversed(ring.rbegin(), ring.rend());
            StartAtSmallest(ring);
            StartAtSmallest(reversed);
            if (const auto at = mSeen.find(ring); at != mSeen.end()) {
                mToFaces.push_back(at->second);
                return;
            }
            if (const auto at = mSeen.find(reversed); at != mSeen.end()) {
                mToFaces.push_back(-(at->second + 1));
                return;
            }
            mSeen.emplace(std::move(ring), next);
        }
        mToFaces.push_back(next);
        mSizes.push_back(static_cast<std::int64_t>(NumNodes));
        mConnectivity.insert(mConnectivity.end(), pNodes, pNodes + NumNodes);
    }

private:
    static void StartAtSmallest(std::vector<std::int64_t>& rRing) {
        std::rotate(rRing.begin(), std::min_element(rRing.begin(), rRing.end()), rRing.end());
    }

    bool mShare;
    std::map<std::vector<std::int64_t>, std::int64_t> mSeen;
};

/// `[0, s0, s0 + s1, ...]`: the `n + 1` boundaries of `n` spans of these sizes.
inline std::vector<std::int64_t> vtk_span_boundaries(const std::vector<std::int64_t>& rSizes) {
    std::vector<std::int64_t> out(rSizes.size() + 1, 0);
    for (std::size_t i = 0; i < rSizes.size(); ++i)
        out[i + 1] = out[i] + rSizes[i];
    return out;
}

/// `[s0, s0 + s1, ...]`: where each span ends, as VTK's XML files store offsets.
inline std::vector<std::int64_t> vtk_span_ends(const std::vector<std::int64_t>& rSizes) {
    std::vector<std::int64_t> out(rSizes);
    for (std::size_t i = 1; i < out.size(); ++i)
        out[i] += out[i - 1];
    return out;
}

}  // namespace meshioplusplus::detail
