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
 * @file detail/inline_array.hpp
 * @brief `InlineArray<T, N>`: a short array copied from a range, held in place
 * up to `N` elements and on the heap beyond.
 *
 * For records that each carry a few ids (a facet's nodes, a polygon's rarely
 * more), where a `std::vector` member costs one allocation per record and copy.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <algorithm>
#include <array>
#include <cstddef>
#include <memory>
#include <span>
#include <type_traits>
#include <utility>

namespace meshioplusplus::detail {

template <class T, std::size_t N>
class InlineArray {
    static_assert(std::is_trivially_copyable_v<T>);

public:
    InlineArray() = default;
    // Implicit from any contiguous range of T.
    InlineArray(std::span<const T> rFrom) : mSize(rFrom.size()) {  // NOLINT
        if (mSize > N)
            mpHeap = std::make_unique<T[]>(mSize);
        std::copy(rFrom.begin(), rFrom.end(), Data());
    }
    InlineArray(const InlineArray& rOther) : InlineArray(std::span<const T>(rOther)) {}
    InlineArray(InlineArray&& rOther) noexcept
        : mSize(std::exchange(rOther.mSize, 0)),
          mInline(rOther.mInline),
          mpHeap(std::move(rOther.mpHeap)) {}
    InlineArray& operator=(const InlineArray& rOther) {
        if (this != &rOther)
            *this = InlineArray(rOther);
        return *this;
    }
    InlineArray& operator=(InlineArray&& rOther) noexcept {
        mSize = std::exchange(rOther.mSize, 0);
        mInline = rOther.mInline;
        mpHeap = std::move(rOther.mpHeap);
        return *this;
    }
    ~InlineArray() = default;

    std::size_t size() const { return mSize; }
    const T* data() const { return mSize > N ? mpHeap.get() : mInline.data(); }
    const T* begin() const { return data(); }
    const T* end() const { return data() + mSize; }
    const T& operator[](std::size_t I) const { return data()[I]; }

    bool operator<(const InlineArray& rOther) const {
        return std::lexicographical_compare(begin(), end(), rOther.begin(), rOther.end());
    }

private:
    T* Data() { return mSize > N ? mpHeap.get() : mInline.data(); }

    std::size_t mSize = 0;
    std::array<T, N> mInline{};
    std::unique_ptr<T[]> mpHeap;
};

}  // namespace meshioplusplus::detail
