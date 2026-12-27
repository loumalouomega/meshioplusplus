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
 * @file detail/flat_rows.hpp
 * @brief `FlatRows<T>`: rows of varying length in two flat arrays (CSR), read
 * like the vector of vectors it replaces and built without one allocation per
 * row.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <cstddef>
#include <span>
#include <vector>

namespace meshioplusplus::detail {

template <class T>
struct FlatRows {
    std::vector<std::size_t> mStart{0};
    std::vector<T> mAt;

    std::size_t size() const { return mStart.size() - 1; }
    std::span<const T> operator[](std::size_t Row) const {
        return {mAt.data() + mStart[Row], mStart[Row + 1] - mStart[Row]};
    }
    std::span<T> operator[](std::size_t Row) {
        return {mAt.data() + mStart[Row], mStart[Row + 1] - mStart[Row]};
    }

    void Reserve(std::size_t NumRows, std::size_t NumEntries) {
        mStart.reserve(NumRows + 1);
        mAt.reserve(NumEntries);
    }
    /// Adds one row at the end; `rRow` must not point into these rows.
    void Append(std::span<const T> rRow) {
        mAt.insert(mAt.end(), rRow.begin(), rRow.end());
        mStart.push_back(mAt.size());
    }
    void PopBack() {
        mStart.pop_back();
        mAt.resize(mStart.back());
    }

    /**
     * @brief Replaces the contents by `NumRows` rows filled in emission order:
     * `rEmit(rPut)` calls `rPut(row, value)` for every entry, and runs twice (to
     * count, then to fill), so it must emit the same entries both times.
     */
    template <class TEmit>
    void Build(std::size_t NumRows, TEmit&& rEmit) {
        mStart.assign(NumRows + 1, 0);
        rEmit([&](std::size_t Row, const T&) { ++mStart[Row + 1]; });
        for (std::size_t r = 0; r < NumRows; ++r)
            mStart[r + 1] += mStart[r];
        mAt.resize(mStart[NumRows]);
        // Filled through the row starts themselves, then shifted back.
        rEmit([&](std::size_t Row, const T& rValue) { mAt[mStart[Row]++] = rValue; });
        for (std::size_t r = NumRows; r > 0; --r)
            mStart[r] = mStart[r - 1];
        mStart[0] = 0;
    }
};

}  // namespace meshioplusplus::detail
