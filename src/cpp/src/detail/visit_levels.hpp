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
 * @file detail/visit_levels.hpp
 * @brief A Gauss-Seidel sweep as a wavefront: items visited one after another,
 * grouped so that a group runs in `parallel_for` and gives what the serial
 * sweep gives.
 *
 * An item's level is one more than the highest level of the earlier items it
 * conflicts with, so two items of one level do not conflict and an item runs
 * after every earlier one it reads. The levels in order, each in any order,
 * equal the visits one by one when a visit writes only its own item (or what
 * no item outside its conflicts reads).
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

// Project includes
#include "meshioplusplus/parallel.hpp"

namespace meshioplusplus::detail {

/// The visits of a sweep, by level.
struct VisitLevels {
    std::vector<std::size_t> mStart;  ///< each level's first entry in mItems, then the end
    std::vector<std::size_t> mItems;  ///< the items, by level, in visit order within one

    std::size_t NumLevels() const { return mStart.size() - 1; }

    /**
     * @brief Calls `Visit(k, mItems[k])` for every entry, level after level,
     * each level in `parallel_for` with grain @p Grain.
     */
    template <class VisitT>
    void ForEach(VisitT Visit, std::size_t Grain) const {
        for (std::size_t l = 0; l < NumLevels(); ++l) {
            const std::size_t first = mStart[l];
            parallel_for(
                mStart[l + 1] - first, [&](std::size_t i) { Visit(first + i, mItems[first + i]); },
                Grain);
        }
    }
};

/**
 * @brief The levels of the visits @p rVisits, a range whose entry e stands for
 * the item `ItemOf(e)`, a distinct id in [0, @p N).
 * @param ForEachConflict called as `ForEachConflict(item, fn)`: calls `fn(other)`
 * for every item that conflicts with it (itself and items not visited allowed).
 * The relation must be symmetric.
 */
template <class VisitsT, class ItemOfT, class ConflictsT>
VisitLevels visit_levels(std::size_t N, const VisitsT& rVisits, ItemOfT ItemOf,
                         ConflictsT ForEachConflict) {
    std::vector<std::int32_t> level(N, -1);
    std::int32_t num_levels = 0;
    for (const auto& r_visit : rVisits) {
        const auto item = static_cast<std::size_t>(ItemOf(r_visit));
        std::int32_t own = 0;
        ForEachConflict(item, [&](std::int64_t Other) {
            own = std::max(own, level[static_cast<std::size_t>(Other)] + 1);
        });
        level[item] = own;
        num_levels = std::max(num_levels, own + 1);
    }
    const auto level_of = [&](const auto& rVisit) {
        return static_cast<std::size_t>(level[static_cast<std::size_t>(ItemOf(rVisit))]);
    };
    VisitLevels out;
    out.mStart.assign(static_cast<std::size_t>(num_levels) + 1, 0);
    for (const auto& r_visit : rVisits)
        ++out.mStart[level_of(r_visit) + 1];
    for (std::size_t l = 0; l < static_cast<std::size_t>(num_levels); ++l)
        out.mStart[l + 1] += out.mStart[l];
    out.mItems.resize(out.mStart.back());
    std::vector<std::size_t> fill(out.mStart.begin(), out.mStart.end() - 1);
    for (const auto& r_visit : rVisits)
        out.mItems[fill[level_of(r_visit)]++] = static_cast<std::size_t>(ItemOf(r_visit));
    return out;
}

}  // namespace meshioplusplus::detail
