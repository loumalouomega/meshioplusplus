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
// The fans of faces round a vertex, one vertex each; see vertex_fans.hpp.

// System includes
#include <algorithm>
#include <utility>

// Project includes
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "union_find.hpp"
#include "vertex_fans.hpp"

namespace meshioplusplus::detail {

namespace {

// One edge of a face at the vertex in hand: its other end, the slot of the edge,
// and which of the vertex's corners the face is.
struct VfSpoke {
    std::int64_t mOther;
    std::int64_t mSlot;
    std::size_t mCorner;
};

}  // namespace

VertexFanSplit split_vertex_fans(const std::int64_t* pStart, std::size_t NumFaces,
                                 std::int64_t* pNodes, std::size_t NumPoints,
                                 const std::vector<std::int64_t>* pPartner, FanScope Scope,
                                 const std::vector<std::uint8_t>* pEdgeIsSplit) {
    const auto begin_of = [&](std::size_t F) {
        return pStart ? static_cast<std::size_t>(pStart[F]) : 3 * F;
    };
    const std::size_t slots = begin_of(NumFaces);
    // The corners at each vertex, by ascending slot.
    std::vector<std::size_t> offsets(NumPoints + 1, 0);
    for (std::size_t s = 0; s < slots; ++s)
        ++offsets[static_cast<std::size_t>(pNodes[s]) + 1];
    for (std::size_t v = 0; v < NumPoints; ++v)
        offsets[v + 1] += offsets[v];
    std::vector<std::int64_t> corner_slot(slots);
    {
        std::vector<std::size_t> at(offsets.begin(), offsets.end() - 1);
        for (std::size_t s = 0; s < slots; ++s)
            corner_slot[at[static_cast<std::size_t>(pNodes[s])]++] = static_cast<std::int64_t>(s);
    }
    std::vector<std::int64_t> next(slots), prev(slots);
    parallel_for(NumFaces, [&](std::size_t f) {
        const std::size_t lo = begin_of(f), hi = begin_of(f + 1);
        for (std::size_t s = lo; s < hi; ++s) {
            const std::size_t n = s + 1 < hi ? s + 1 : lo;
            next[s] = static_cast<std::int64_t>(n);
            prev[n] = static_cast<std::int64_t>(s);
        }
    });

    // Per corner, the copy it moves to: 0 keeps the vertex.
    std::vector<std::int32_t> copy_of_corner(slots, 0);
    std::vector<std::int32_t> num_copies(NumPoints, 0);
    parallel_for(NumPoints, [&](std::size_t v) {
        const std::size_t lo = offsets[v], m = offsets[v + 1] - lo;
        if (m < 2)
            return;
        static thread_local std::vector<VfSpoke> spokes;
        static thread_local std::vector<std::int64_t> parent;
        spokes.clear();
        parent.resize(m);
        const auto self = static_cast<std::int64_t>(v);
        for (std::size_t k = 0; k < m; ++k) {
            parent[k] = static_cast<std::int64_t>(k);
            const auto s = static_cast<std::size_t>(corner_slot[lo + k]);
            const auto p = static_cast<std::size_t>(prev[s]);
            const std::int64_t ahead = pNodes[next[s]], behind = pNodes[p];
            if (ahead != self)
                spokes.push_back({ahead, static_cast<std::int64_t>(s), k});
            if (behind != self)
                spokes.push_back({behind, static_cast<std::int64_t>(p), k});
        }
        std::sort(spokes.begin(), spokes.end(), [](const VfSpoke& rA, const VfSpoke& rB) {
            if (rA.mOther != rB.mOther)
                return rA.mOther < rB.mOther;
            return rA.mCorner != rB.mCorner ? rA.mCorner < rB.mCorner : rA.mSlot < rB.mSlot;
        });
        const auto find = [&](std::size_t K) {
            return UnionFind<std::int64_t>::FindIn(parent, static_cast<std::int64_t>(K));
        };
        const auto unite = [&](std::size_t A, std::size_t B) {
            const std::int64_t a = find(A), b = find(B);
            if (a != b)
                parent[static_cast<std::size_t>(std::max(a, b))] = std::min(a, b);
        };
        for (std::size_t a = 0; a < spokes.size(); ++a)
            for (std::size_t b = a + 1; b < spokes.size() && spokes[b].mOther == spokes[a].mOther;
                 ++b) {
                if (pPartner == nullptr) {
                    unite(spokes[a].mCorner, spokes[b].mCorner);
                    break;  // the next entry goes on from b
                }
                if ((*pPartner)[static_cast<std::size_t>(spokes[a].mSlot)] == spokes[b].mSlot)
                    unite(spokes[a].mCorner, spokes[b].mCorner);
            }
        // Fans numbered by first appearance, in ascending corner order.
        static thread_local std::vector<std::int32_t> copy_of_root;
        static thread_local std::vector<std::uint8_t> touches;
        copy_of_root.assign(m, -1);
        if (Scope == FanScope::EdgeOnly) {
            touches.assign(m, 0);
            for (const VfSpoke& r_s : spokes)
                if ((*pEdgeIsSplit)[static_cast<std::size_t>(r_s.mSlot)])
                    touches[static_cast<std::size_t>(find(r_s.mCorner))] = 1;
        }
        std::int32_t copies = 0;
        for (std::size_t k = 0; k < m; ++k) {
            const auto r = static_cast<std::size_t>(find(k));
            if (copy_of_root[r] < 0) {
                const bool keeps = k == 0 || (Scope == FanScope::EdgeOnly && !touches[r]);
                copy_of_root[r] = keeps ? 0 : ++copies;
            }
            copy_of_corner[lo + k] = copy_of_root[r];
        }
        num_copies[v] = copies;
    });

    VertexFanSplit out;
    for (std::size_t v = 0; v < NumPoints; ++v) {
        if (num_copies[v] == 0)
            continue;
        ++out.mNumVertices;
        const std::size_t base = NumPoints + out.mSourceOf.size();
        out.mSourceOf.insert(out.mSourceOf.end(), static_cast<std::size_t>(num_copies[v]),
                             static_cast<std::int64_t>(v));
        for (std::size_t k = offsets[v]; k < offsets[v + 1]; ++k)
            if (copy_of_corner[k] > 0)
                pNodes[corner_slot[k]] = static_cast<std::int64_t>(base) + copy_of_corner[k] - 1;
    }
    return out;
}

}  // namespace meshioplusplus::detail
