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
 * @file detail/edge_queue.hpp
 * @brief The queue a remeshing pass takes its edges from, and the lengths that put
 * an edge in it: collapse below 4/5 of the target size, split above 4/3 (Botsch
 * and Kobbelt 2004). Shared by `adapt_volume` and `adapt_surface`.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <cstdint>
#include <functional>
#include <queue>
#include <vector>

namespace meshioplusplus {
namespace detail {

/// Edges shorter than this (in the metric) are collapsed, longer than kEdgeLong split.
inline constexpr double kEdgeShort = 0.8;
inline constexpr double kEdgeLong = 4.0 / 3.0;

/// A candidate edge: stale once either end's version moved. Ties go to the lower ids.
struct EdgeQueueItem {
    double mKey = 0.0;  ///< the metric length (collapse) or its negative (split)
    std::int64_t mA = 0;
    std::int64_t mB = 0;
    std::uint32_t mVersionA = 0;
    std::uint32_t mVersionB = 0;

    bool operator>(const EdgeQueueItem& rO) const {
        if (mKey != rO.mKey)
            return mKey > rO.mKey;
        if (mA != rO.mA)
            return mA > rO.mA;
        return mB > rO.mB;
    }
};

/// The least key first.
using EdgeQueue =
    std::priority_queue<EdgeQueueItem, std::vector<EdgeQueueItem>, std::greater<EdgeQueueItem>>;

}  // namespace detail
}  // namespace meshioplusplus
