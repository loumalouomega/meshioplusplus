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
 * @file detail/ordered_blocks.hpp
 * @brief Loops whose iterations each append a varying number of items: run in
 * parallel by blocks of consecutive indices, each block appending to its own
 * buffers, which the caller then joins in block order.
 *
 * The joined sequence is the serial loop's on every backend and at every thread
 * count (a block is a fixed index range), and one buffer serves a whole block,
 * so a loop allocates per block and not per iteration.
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

namespace meshioplusplus {
namespace detail {

/**
 * @brief Calls `rFn(i, rBlock)` for every `i` of `[0, n)`, `Size` consecutive
 * indices to a block, ascending within it.
 *
 * @tparam TBlock Default-constructible, with a `Clear()` that empties it; a
 * loop run once per level passes the same `rBlocks` and keeps their capacity.
 * @return The number of blocks used: `rBlocks[0 .. count)`, in index order.
 */
template <class TBlock, class TFn>
std::size_t run_ordered_blocks(std::size_t n, std::size_t Size, std::vector<TBlock>& rBlocks,
                               TFn&& rFn) {
    const std::size_t count = (n + Size - 1) / Size;
    if (rBlocks.size() < count)
        rBlocks.resize(count);
    parallel_for(
        count,
        [&](std::size_t b) {
            TBlock& r_block = rBlocks[b];
            r_block.Clear();
            for (std::size_t i = b * Size, e = std::min(n, (b + 1) * Size); i < e; ++i)
                rFn(i, r_block);
        },
        1);
    return count;
}

/// One octree leaf's primitives: a slice of an append-only pool of indices, so
/// a leaf that is not split keeps its slice and only new leaves add to the pool.
struct PoolSlice {
    std::size_t mBegin = 0;
    std::size_t mCount = 0;
};

}  // namespace detail
}  // namespace meshioplusplus
