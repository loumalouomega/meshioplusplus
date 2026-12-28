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
 * @file detail/id_hash_table.hpp
 * @brief `IdHashTable`: the ids of distinct things their owner keeps in its own
 * arrays, found by a hash and the owner's comparison (linear probing, one flat
 * array, no node per entry).
 *
 * The table holds ids only, so a key of any shape costs nothing beyond the
 * owner's copy of it, and it has no iteration order to depend on.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

// Project includes
#include "splitmix.hpp"

namespace meshioplusplus::detail {

class IdHashTable {
public:
    explicit IdHashTable(std::size_t Expected = 0) { Rehash(Expected); }

    /// Room for `Expected` ids without growing.
    void Reserve(std::size_t Expected) {
        if (2 * Expected > mSlots.size())
            Rehash(Expected);
    }

    /// The id with this hash for which `rSame(id)` holds, or -1.
    template <class TSame>
    std::int32_t Find(std::uint64_t Hash, TSame&& rSame) const {
        const std::uint64_t h = splitmix64_mix(Hash);
        for (std::size_t s = h & mMask;; s = (s + 1) & mMask) {
            const Slot& r_slot = mSlots[s];
            if (r_slot.mId < 0)
                return -1;
            if (r_slot.mTag == static_cast<std::uint32_t>(h >> 32) && rSame(r_slot.mId))
                return r_slot.mId;
        }
    }

    /// The id already there (and false), or `NewId`, now added (and true).
    template <class TSame>
    std::pair<std::int32_t, bool> FindOrAdd(std::uint64_t Hash, std::int32_t NewId, TSame&& rSame) {
        if (2 * (mCount + 1) > mSlots.size())
            Rehash(2 * mCount + 8);
        const std::uint64_t h = splitmix64_mix(Hash);
        std::size_t s = h & mMask;
        for (; mSlots[s].mId >= 0; s = (s + 1) & mMask)
            if (mSlots[s].mTag == static_cast<std::uint32_t>(h >> 32) && rSame(mSlots[s].mId))
                return {mSlots[s].mId, false};
        mSlots[s] = {static_cast<std::uint32_t>(h >> 32), NewId};
        if (static_cast<std::size_t>(NewId) >= mLow.size())
            mLow.resize(static_cast<std::size_t>(NewId) + 1);
        mLow[static_cast<std::size_t>(NewId)] = static_cast<std::uint32_t>(h);
        ++mCount;
        return {NewId, true};
    }

private:
    struct Slot {
        std::uint32_t mTag = 0;  // the hash's high half
        std::int32_t mId = -1;
    };

    // At least twice as many slots as ids. The low half of an id's hash is kept
    // by id, for the entries to be placed again when the table grows.
    void Rehash(std::size_t Expected) {
        std::size_t size = 16;
        while (size < 2 * Expected)
            size *= 2;
        std::vector<Slot> old(size);
        old.swap(mSlots);
        mMask = size - 1;
        mLow.reserve(size / 2);
        for (const Slot& r_slot : old) {
            if (r_slot.mId < 0)
                continue;
            std::size_t s = mLow[static_cast<std::size_t>(r_slot.mId)] & mMask;
            while (mSlots[s].mId >= 0)
                s = (s + 1) & mMask;
            mSlots[s] = r_slot;
        }
    }

    std::vector<Slot> mSlots;
    std::vector<std::uint32_t> mLow;
    std::size_t mMask = 0;
    std::size_t mCount = 0;
};

}  // namespace meshioplusplus::detail
