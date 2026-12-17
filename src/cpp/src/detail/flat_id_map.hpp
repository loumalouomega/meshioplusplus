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
 * @file detail/flat_id_map.hpp
 * @brief Flat sorted/contiguous integer-key map for reader id-to-index tables
 * without per-entry heap node allocations.
 *
 * Core-private header: not installed, no ABI impact.
 */

// System includes
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace meshioplusplus::detail {

/**
 * @brief Flat int64_t -> V lookup table with O(1) contiguous fast-path and
 * sorted `std::lower_bound` fallback.
 *
 * @tparam V Mapped value type.
 * @tparam FirstWins If true, duplicate keys keep the first inserted entry
 *                   (matching `unordered_map::emplace`); if false, the last
 *                   entry wins (matching `unordered_map::operator[]`).
 */
template <class V, bool FirstWins = true>
class FlatIdMap {
public:
    using Entry = std::pair<std::int64_t, V>;

    void Reserve(std::size_t N) { mEntries.reserve(N); }

    bool Empty() const { return mEntries.empty(); }
    std::size_t Size() const { return mEntries.size(); }

    const std::vector<Entry>& Entries() const { return mEntries; }

    /// Insert `(Key, Val)`, returning true if `Key` was not already contiguous/sorted-equal
    /// to the previous entry; exact duplicate detection for unsorted keys happens on `Finalize()`.
    void Push(std::int64_t Key, V Val) {
        if (mEntries.empty()) {
            mBaseId = Key;
            mContiguous = (static_cast<std::int64_t>(Val) == 0);
        } else {
            if (Key <= mEntries.back().first)
                mSorted = false;
            if (Key != mBaseId + static_cast<std::int64_t>(mEntries.size()) ||
                static_cast<std::int64_t>(Val) != static_cast<std::int64_t>(mEntries.size()))
                mContiguous = false;
        }
        mEntries.emplace_back(Key, Val);
    }

    void Finalize() const {
        if (mSorted)
            return;
        std::stable_sort(mEntries.begin(), mEntries.end(),
                         [](const Entry& rA, const Entry& rB) { return rA.first < rB.first; });
        std::size_t w = 0;
        for (std::size_t r = 0; r < mEntries.size(); ++r) {
            if (w > 0 && mEntries[w - 1].first == mEntries[r].first) {
                if constexpr (!FirstWins)
                    mEntries[w - 1] = mEntries[r];
            } else {
                mEntries[w++] = mEntries[r];
            }
        }
        mEntries.resize(w);
        mSorted = true;
    }

    const V* Find(std::int64_t Key) const {
        if (mContiguous) {
            const std::int64_t idx = Key - mBaseId;
            if (idx >= 0 && static_cast<std::size_t>(idx) < mEntries.size())
                return &mEntries[static_cast<std::size_t>(idx)].second;
            return nullptr;
        }
        Finalize();
        const auto it =
            std::lower_bound(mEntries.begin(), mEntries.end(), Key,
                             [](const Entry& rA, std::int64_t K) { return rA.first < K; });
        if (it != mEntries.end() && it->first == Key)
            return &it->second;
        return nullptr;
    }

    bool Contains(std::int64_t Key) const { return Find(Key) != nullptr; }

private:
    mutable std::vector<Entry> mEntries;
    mutable bool mSorted = true;
    bool mContiguous = true;
    std::int64_t mBaseId = 0;
};

}  // namespace meshioplusplus::detail
