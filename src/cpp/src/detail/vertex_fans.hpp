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
#pragma once

/**
 * @file detail/vertex_fans.hpp
 * @brief Give every fan of faces round a vertex a vertex of its own: the
 * splitting of bowties shared by `repair` and `split_non_manifold`.
 *
 * A **core-private** header (the `crease_edges.hpp` precedent): no installed
 * header names it, and it adds nothing to the API or the ABI.
 *
 * The corners of the faces at a vertex are joined into fans across the edges the
 * faces share there. The fan of the lowest face keeps the vertex; each other one
 * gets a copy, handed out by ascending vertex and then in order of the fans'
 * lowest faces, so the new ids do not depend on the thread count. Which faces an
 * edge joins is the caller's choice:
 *
 *  - no partners given: every face using the edge (what `repair` does, so sheets
 *    meeting in a non-manifold edge stay together);
 *  - with partners: a slot and its partner only, so the sheets of a non-manifold
 *    edge come apart.
 *
 * Decisions at different vertices cannot interfere: two faces in different fans
 * at v share no edge (v, w) that joins them, so w's fans do not use that edge
 * either.
 */

#include <cstddef>
#include <cstdint>
#include <vector>

namespace meshioplusplus::detail {

struct VertexFanSplit {
    std::int64_t mNumVertices = 0;        ///< vertices that got a copy
    std::vector<std::int64_t> mSourceOf;  ///< per new point, the vertex it copies
};

/// Which fans of a vertex get a copy.
enum class FanScope : std::uint8_t {
    Every,     ///< all but the first
    EdgeOnly,  ///< of those, the ones using an edge of `rEdgeIsSplit`
};

/**
 * @brief Renumber the corners of @p pNodes so that each vertex has one fan.
 * @param pStart per face its first slot, `NumFaces + 1` entries; null when every
 *        face is a triangle.
 * @param pNodes the slots' point ids, changed in place. A slot is a face corner
 *        and the edge from it to the face's next corner.
 * @param NumPoints the points before; the new ones are numbered from there.
 * @param pPartner per slot, the slot its edge is joined to (-1: none); null to
 *        join all the uses of an edge.
 * @param pEdgeIsSplit for `FanScope::EdgeOnly`: per slot, whether its edge had
 *        more than two uses.
 */
VertexFanSplit split_vertex_fans(const std::int64_t* pStart, std::size_t NumFaces,
                                 std::int64_t* pNodes, std::size_t NumPoints,
                                 const std::vector<std::int64_t>* pPartner = nullptr,
                                 FanScope Scope = FanScope::Every,
                                 const std::vector<std::uint8_t>* pEdgeIsSplit = nullptr);

}  // namespace meshioplusplus::detail
