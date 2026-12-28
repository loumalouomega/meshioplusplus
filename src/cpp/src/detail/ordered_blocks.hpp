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

namespace meshioplusplus::detail {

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

/**
 * @brief What `rFn(i, rItems)` appends for every `i` of `[0, n)`, in index
 * order, `Size` indices to a block: the list a serial loop of `push_back`
 * builds. The serial backend, and a single block, append to it directly.
 */
template <class TItem, class TFn>
std::vector<TItem> gather_ordered(std::size_t n, std::size_t Size, TFn&& rFn) {
    std::vector<TItem> out;
#if defined(MESHIOPLUSPLUS_PARALLEL_SEQ)
    const bool direct = true;
#else
    const bool direct = n <= Size;
#endif
    if (direct) {
        for (std::size_t i = 0; i < n; ++i)
            rFn(i, out);
        return out;
    }
    struct Block {
        std::vector<TItem> mItems;
        void Clear() { mItems.clear(); }
    };
    std::vector<Block> blocks;
    const std::size_t count = run_ordered_blocks(
        n, Size, blocks, [&](std::size_t i, Block& rBlock) { rFn(i, rBlock.mItems); });
    std::vector<std::size_t> start(count + 1, 0);
    for (std::size_t b = 0; b < count; ++b)
        start[b + 1] = start[b] + blocks[b].mItems.size();
    out.resize(start[count]);
    parallel_for(
        count,
        [&](std::size_t b) {
            std::copy(blocks[b].mItems.begin(), blocks[b].mItems.end(),
                      out.begin() + static_cast<std::ptrdiff_t>(start[b]));
        },
        1);
    return out;
}

/// One octree leaf's primitives: a slice of an append-only pool of indices, so
/// a leaf that is not split keeps its slice and only new leaves add to the pool.
struct PoolSlice {
    std::size_t mBegin = 0;
    std::size_t mCount = 0;
};

}  // namespace meshioplusplus::detail
