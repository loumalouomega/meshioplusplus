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
 * @file detail/tet_facets.hpp
 * @brief The facets of a tetrahedron list as slots `4 t + f` (facet `f` is
 * opposite corner `f`), and the two slots of each shared facet, without a map or
 * a sort of the whole facet list.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/parallel.hpp"

namespace meshioplusplus::detail {

/// The corners of facet `f`, opposite corner `f`, wound as VTK's faces are.
inline constexpr std::array<std::array<std::uint8_t, 3>, 4> kTetFacetCorners{
    {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}}};

/// The vertices of facet slot `Slot`, ascending.
inline std::array<std::int64_t, 3> tet_facet_key(
    const std::vector<std::array<std::int64_t, 4>>& rTets, std::size_t Slot) {
    const auto& r_c = kTetFacetCorners[Slot % 4];
    const auto& r_t = rTets[Slot / 4];
    std::int64_t a = r_t[r_c[0]], b = r_t[r_c[1]], c = r_t[r_c[2]];
    if (a > b)
        std::swap(a, b);
    if (b > c)
        std::swap(b, c);
    if (a > b)
        std::swap(a, b);
    return {a, b, c};
}

/// Grows the tetrahedra marked in @p rIn by `Rings` rings through shared points.
inline void tet_grow(const std::vector<std::array<std::int64_t, 4>>& rTets, std::size_t NumPoints,
                     int Rings, std::vector<std::uint8_t>& rIn) {
    std::vector<std::uint8_t> near(NumPoints, 0);
    for (int ring = 0; ring < Rings; ++ring) {
        for (std::size_t t = 0; t < rTets.size(); ++t)
            if (rIn[t] != 0)
                for (const std::int64_t v : rTets[t])
                    near[static_cast<std::size_t>(v)] = 1;
        for (std::size_t t = 0; t < rTets.size(); ++t)
            rIn[t] = std::any_of(rTets[t].begin(), rTets[t].end(), [&](std::int64_t V) {
                return near[static_cast<std::size_t>(V)] != 0;
            });
    }
}

/**
 * @brief Per facet slot the other slot with the same three vertices, or -1 on
 * the boundary. A facet more than two tetrahedra share pairs its first two
 * slots; the later ones get the first. With `pOnly`, a flag per tetrahedron,
 * the others' facets count for nothing and get -1.
 */
inline std::vector<std::int64_t> tet_facet_mates(
    const std::vector<std::array<std::int64_t, 4>>& rTets, std::size_t NumPoints,
    const std::uint8_t* pOnly = nullptr) {
    // The slots by lowest vertex, then each vertex's by hashing the other two:
    // a vertex has a few dozen, so its table stays in the nearest cache.
    struct Entry {
        std::int64_t mSlot;
        std::uint64_t mRest;  // the low halves of the other two: the slot settles a tie
    };
    const std::size_t slots = 4 * rTets.size();
    std::vector<std::size_t> start(NumPoints + 1, 0);
    for (std::size_t t = 0; t < rTets.size(); ++t) {
        if (pOnly && pOnly[t] == 0)
            continue;
        for (std::size_t f = 0; f < 4; ++f)
            ++start[static_cast<std::size_t>(tet_facet_key(rTets, 4 * t + f)[0]) + 1];
    }
    for (std::size_t v = 0; v < NumPoints; ++v)
        start[v + 1] += start[v];
    std::vector<Entry> entries(start[NumPoints]);
    for (std::size_t t = 0; t < rTets.size(); ++t) {
        if (pOnly && pOnly[t] == 0)
            continue;
        for (std::size_t s = 4 * t; s < 4 * t + 4; ++s) {
            const auto key = tet_facet_key(rTets, s);
            entries[start[static_cast<std::size_t>(key[0])]++] = {
                static_cast<std::int64_t>(s),
                (static_cast<std::uint64_t>(key[1]) << 32) | static_cast<std::uint32_t>(key[2])};
        }
    }
    std::vector<std::int64_t> mate(slots, -1);
    parallel_for(NumPoints, [&](std::size_t v) {
        // `start[v]` is now the end of vertex `v`'s entries.
        const std::size_t begin = v == 0 ? 0 : start[v - 1];
        const std::size_t count = start[v] - begin;
        if (count < 2)
            return;
        // The first entry of each facet, open addressing, at most half full.
        static thread_local std::vector<std::uint32_t> first;
        const int bits = std::bit_width(2 * count - 1);
        const std::size_t mask = (std::size_t{1} << bits) - 1;
        first.assign(mask + 1, 0);
        for (std::size_t i = 0; i < count; ++i) {
            const Entry& r_i = entries[begin + i];
            const std::uint64_t mixed = (r_i.mRest ^ (r_i.mRest >> 29)) * 0x9E3779B97F4A7C15ull;
            for (std::size_t h = static_cast<std::size_t>(mixed >> (64 - bits));;
                 h = (h + 1) & mask) {
                if (first[h] == 0) {
                    first[h] = static_cast<std::uint32_t>(i + 1);
                    break;
                }
                const Entry& r_f = entries[begin + first[h] - 1];
                const auto a = static_cast<std::size_t>(r_f.mSlot);
                const auto b = static_cast<std::size_t>(r_i.mSlot);
                if (r_f.mRest != r_i.mRest || tet_facet_key(rTets, a) != tet_facet_key(rTets, b))
                    continue;
                mate[b] = r_f.mSlot;
                if (mate[a] < 0)
                    mate[a] = r_i.mSlot;
                break;
            }
        }
    });
    return mate;
}

}  // namespace meshioplusplus::detail
