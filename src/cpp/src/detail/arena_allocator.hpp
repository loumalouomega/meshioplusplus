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
 * @file detail/arena_allocator.hpp
 * @brief Node-based containers without one heap allocation per node: a
 * `ScopedArena` hands out memory from a few growing chunks and frees it all at
 * once, and `ArenaMap`, `ArenaSet` and `ArenaUnorderedMap` are the standard
 * containers on one.
 *
 * The containers behave as their standard versions, an unordered one iterating
 * in the same order, so replacing one moves nothing but the allocations. What a
 * container erases or rehashes away is not reused before the arena goes, so
 * these are for tables that are built, read and dropped together. (`std::pmr`
 * does the same, but Apple's libc++ has it only from macOS 14 on.)
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <algorithm>
#include <cstddef>
#include <functional>
#include <map>
#include <memory>
#include <new>
#include <set>
#include <unordered_map>
#include <utility>
#include <vector>

namespace meshioplusplus::detail {

/// Memory in chunks of 1 KiB doubling to 64 KiB, freed with the arena. Not for
/// more than one thread at a time.
class ScopedArena {
public:
    ScopedArena() = default;
    ScopedArena(const ScopedArena&) = delete;
    ScopedArena& operator=(const ScopedArena&) = delete;

    /// `Bytes` aligned for any fundamental type.
    void* Allocate(std::size_t Bytes) {
        constexpr std::size_t align = alignof(std::max_align_t);
        if (Bytes > kMost)
            throw std::bad_alloc();
        const std::size_t size = (Bytes + align - 1) / align * align;
        if (size > mLeft) {
            // An array larger than a chunk (a hash table's buckets) gets its
            // own, and the current chunk goes on serving nodes.
            if (size > mNext / 2) {
                mChunks.push_back(std::unique_ptr<Unit[]>(new Unit[size / align]));
                return mChunks.back().get();
            }
            mChunks.push_back(std::unique_ptr<Unit[]>(new Unit[mNext / align]));
            mpFree = reinterpret_cast<std::byte*>(mChunks.back().get());
            mLeft = mNext;
            mNext = std::min(2 * mNext, kLargestChunk);
        }
        void* p = mpFree;
        mpFree += size;
        mLeft -= size;
        return p;
    }

private:
    struct Unit {
        alignas(std::max_align_t) std::byte mBytes[alignof(std::max_align_t)];
    };
    static constexpr std::size_t kLargestChunk = std::size_t{64} * 1024;
    static constexpr std::size_t kMost = static_cast<std::size_t>(-1) / 2;
    std::vector<std::unique_ptr<Unit[]>> mChunks;
    std::byte* mpFree = nullptr;
    std::size_t mLeft = 0;
    std::size_t mNext = 1024;
};

/// The standard allocator on a `ScopedArena`, which must outlive the container.
template <class T>
class ArenaAllocator {
public:
    using value_type = T;
    static_assert(alignof(T) <= alignof(std::max_align_t), "over-aligned type in an arena");

    // Implicit, so that a container is constructed from its arena.
    ArenaAllocator(ScopedArena& rArena) noexcept : mpArena(&rArena) {}  // NOLINT
    template <class U>
    ArenaAllocator(const ArenaAllocator<U>& rOther) noexcept : mpArena(rOther.Arena()) {}  // NOLINT

    T* allocate(std::size_t N) {
        // NOLINTBEGIN(bugprone-sizeof-expression): T may be a pointer
        if (N > static_cast<std::size_t>(-1) / sizeof(T))
            throw std::bad_alloc();
        return static_cast<T*>(mpArena->Allocate(N * sizeof(T)));
        // NOLINTEND(bugprone-sizeof-expression)
    }
    void deallocate(T*, std::size_t) noexcept {}

    ScopedArena* Arena() const noexcept { return mpArena; }
    template <class U>
    bool operator==(const ArenaAllocator<U>& rOther) const noexcept {
        return mpArena == rOther.Arena();
    }

private:
    ScopedArena* mpArena;
};

template <class K, class V, class TLess = std::less<K>>
using ArenaMap = std::map<K, V, TLess, ArenaAllocator<std::pair<const K, V>>>;
template <class K, class TLess = std::less<K>>
using ArenaSet = std::set<K, TLess, ArenaAllocator<K>>;
template <class K, class V, class THash = std::hash<K>>
using ArenaUnorderedMap =
    std::unordered_map<K, V, THash, std::equal_to<K>, ArenaAllocator<std::pair<const K, V>>>;

}  // namespace meshioplusplus::detail
