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
 * @file detail/slot_runs.hpp
 * @brief The sort-based facet and edge table: equal keys of a slot buffer,
 * grouped, counted and numbered in parallel with serial-sweep results.
 *
 * A **core-private** header (the `formats/gid_common.hpp` precedent): it lives
 * beside the `.cpp` files, no installed header names it, and it adds nothing
 * to the API or the ABI.
 *
 * Six operations fill one key per *slot* -- (block, cell, local facet or
 * edge), in an order that is a pure function of the mesh -- in parallel, and
 * then used to deduplicate them through a single-threaded hash map: a sweep
 * over the slots that counts each key (the boundary is the keys seen once) or
 * numbers each key the first time it is seen. Both answers are a function of
 * the runs of equal keys once (key, slot) pairs are sorted, and sorting a
 * total order gives the same sequence on every backend and thread count:
 *
 *  - `group_slots` groups the slots by a bucket each key names -- one of its
 *    node ids -- with a stable counting sort, then sorts each small bucket by
 *    (key, slot) in parallel: linear, so a SEQ build is not slower than the
 *    hash map; each run's slots ascend, so a run's first slot is where the
 *    serial sweep first met the key (`group_slots_sorted` is the comparison
 *    sort, for a table searched by key later);
 *  - `number_first_seen` flags each run's first slot, and an exclusive
 *    `parallel_exclusive_scan` of the flags in slot order hands out ids in
 *    exactly the order the serial sweep did;
 *  - a run's size is its key's count.
 *
 * Roadmap §3, "One shared, deterministic facet and edge table".
 */

// System includes
#include <algorithm>
#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/polyhedron.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "parallel_workers.hpp"

namespace meshioplusplus {
namespace detail {

/// Runs of equal keys, each holding its slots in ascending order.
struct SlotRuns {
    std::vector<std::uint64_t> mSlots;     ///< every slot, grouped by run
    std::vector<std::uint64_t> mStart{0};  ///< `NumRuns() + 1` offsets into `mSlots`

    std::size_t NumRuns() const { return mStart.size() - 1; }
    /// The run's first slot: where a serial sweep first met its key.
    std::uint64_t Head(std::size_t Run) const { return mSlots[mStart[Run]]; }
    /// How many slots hold the run's key.
    std::size_t Size(std::size_t Run) const {
        return static_cast<std::size_t>(mStart[Run + 1] - mStart[Run]);
    }
    const std::uint64_t* Begin(std::size_t Run) const { return mSlots.data() + mStart[Run]; }
    const std::uint64_t* End(std::size_t Run) const { return mSlots.data() + mStart[Run + 1]; }
};

namespace slot_runs_impl {

/// How many workers the build's backend runs `parallel_for` on right now:
/// the chunk count of `group_slots`' counting sort, whose output does not
/// depend on it (a stable counting sort gives one order for any chunking).
inline std::size_t workers() {
    return parallel_workers();
}

/**
 * @brief The stable counting sort of slots `0 .. n-1` by `bucket(slot)`:
 * `rOrder` receives the slots in (bucket, slot) order and `rStart` the
 * `NumBuckets + 1` bucket offsets. Chunked over the workers when the input
 * is large -- per-chunk histograms, each bucket's chunk offsets in chunk
 * order, per-chunk scatters -- and serial otherwise; one result either way.
 * The chunk count keeps `chunks x buckets` counters within twice the slots.
 * @tparam Slot The integer the slots are listed in; it must hold `n`.
 */
template <class Bucket, class Slot>
void counting_sort(std::size_t n, std::size_t NumBuckets, Bucket bucket, std::vector<Slot>& rOrder,
                   std::vector<std::uint64_t>& rStart) {
    rStart.assign(NumBuckets + 1, 0);
    rOrder.resize(n);
    constexpr std::size_t kSerialBelow = std::size_t{1} << 15;
    std::size_t chunks = n < kSerialBelow ? 1 : workers();
    chunks =
        std::min(chunks, std::max<std::size_t>(1, 2 * n / std::max<std::size_t>(1, NumBuckets)));
    if (chunks <= 1) {
        for (std::size_t i = 0; i < n; ++i)
            ++rStart[bucket(i) + 1];
        for (std::size_t b = 0; b < NumBuckets; ++b)
            rStart[b + 1] += rStart[b];
        std::vector<std::uint64_t> cursor(rStart.begin(), rStart.end() - 1);
        for (std::size_t i = 0; i < n; ++i)
            rOrder[cursor[bucket(i)]++] = static_cast<Slot>(i);
        return;
    }
    const std::size_t per = (n + chunks - 1) / chunks;
    // counts[c * NumBuckets + b]: chunk c's slots in bucket b, then that
    // chunk's first position within the bucket.
    std::vector<std::uint64_t> counts(chunks * NumBuckets, 0);
    parallel_for(
        chunks,
        [&](std::size_t c) {
            std::uint64_t* mine = counts.data() + c * NumBuckets;
            const std::size_t end = std::min(n, (c + 1) * per);
            for (std::size_t i = c * per; i < end; ++i)
                ++mine[bucket(i)];
        },
        1);
    std::vector<std::uint64_t> total(NumBuckets);
    parallel_for(NumBuckets, [&](std::size_t b) {
        std::uint64_t run = 0;
        for (std::size_t c = 0; c < chunks; ++c) {
            const std::uint64_t k = counts[c * NumBuckets + b];
            counts[c * NumBuckets + b] = run;
            run += k;
        }
        total[b] = run;
    });
    rStart[NumBuckets] =
        parallel_exclusive_scan(total.data(), NumBuckets, rStart.data(), std::uint64_t{0});
    parallel_for(
        chunks,
        [&](std::size_t c) {
            std::uint64_t* cursor = counts.data() + c * NumBuckets;
            const std::size_t end = std::min(n, (c + 1) * per);
            for (std::size_t i = c * per; i < end; ++i) {
                const std::size_t b = bucket(i);
                rOrder[rStart[b] + cursor[b]++] = static_cast<Slot>(i);
            }
        },
        1);
}

/// Cut an ordering of the slots in which equal keys are adjacent into runs.
template <class Key, class Less, class SameGroup>
SlotRuns cut_runs(const std::vector<Key>& rKeys, std::vector<std::uint64_t> order, Less less,
                  SameGroup same_group) {
    const std::size_t n = order.size();
    std::vector<std::uint8_t> starts(n);
    parallel_for(n, [&](std::size_t i) {
        starts[i] = i == 0 || !same_group(order[i - 1], order[i]) ||
                    less(rKeys[order[i - 1]], rKeys[order[i]]);
    });
    // Each fixed block's first run, then its runs: no array of run ids per slot.
    constexpr std::size_t block_size = std::size_t{1} << 14;
    const std::size_t blocks = (n + block_size - 1) / block_size;
    std::vector<std::uint64_t> first(blocks);
    parallel_for(
        blocks,
        [&](std::size_t b) {
            for (std::size_t i = b * block_size, e = std::min(n, i + block_size); i < e; ++i)
                first[b] += starts[i];
        },
        1);
    const std::uint64_t runs =
        parallel_exclusive_scan(first.data(), blocks, first.data(), std::uint64_t{0});
    SlotRuns out;
    out.mStart.assign(runs + 1, n);
    parallel_for(
        blocks,
        [&](std::size_t b) {
            std::uint64_t run = first[b];
            for (std::size_t i = b * block_size, e = std::min(n, i + block_size); i < e; ++i)
                if (starts[i])
                    out.mStart[run++] = i;
        },
        1);
    out.mSlots = std::move(order);
    return out;
}

}  // namespace slot_runs_impl

/**
 * @brief Group the slots of `rKeys` (one key per slot) into runs of equal keys,
 * **in ascending key order** -- for a table that is binary-searched later.
 * A comparison sort of (key, slot) pairs; prefer the bucketed overload below
 * wherever only the grouping matters.
 * @tparam Key With `Less` a strict weak order whose equivalence is equality.
 */
template <class Key, class Less = std::less<Key>>
SlotRuns group_slots_sorted(const std::vector<Key>& rKeys, Less less = {}) {
    const std::size_t n = rKeys.size();
    std::vector<std::uint64_t> order(n);
    parallel_for_bw(n, [&](std::size_t i) { order[i] = i; });
    // (key, slot) is a total order: every backend returns this one sequence.
    parallel_sort(order.begin(), order.end(), [&](std::uint64_t a, std::uint64_t b) {
        if (less(rKeys[a], rKeys[b]))
            return true;
        if (less(rKeys[b], rKeys[a]))
            return false;
        return a < b;
    });
    return slot_runs_impl::cut_runs(rKeys, std::move(order), less,
                                    [](std::uint64_t, std::uint64_t) { return true; });
}

/**
 * @brief Group the slots of `rKeys` into runs of equal keys, by bucket.
 *
 * `bucket_of(key)` maps a key to `[0, NumBuckets)` -- in practice one of its
 * node ids, so equal keys share a bucket and buckets hold a handful of slots.
 * A stable counting sort puts the slots in (bucket, slot) order in O(n); each
 * bucket is then sorted by (key, slot), in parallel. Runs come in ascending
 * (bucket, key) order -- the global key order too when the bucket is the
 * key's leading component. Linear where a comparison sort is O(n log n), so
 * a SEQ build is not slower than the hash map this replaces.
 */
template <class Key, class BucketOf, class Less = std::less<Key>>
SlotRuns group_slots(const std::vector<Key>& rKeys, std::size_t NumBuckets, BucketOf bucket_of,
                     Less less = {}) {
    const std::size_t n = rKeys.size();
    std::vector<std::uint32_t> bucket32;
    std::vector<std::uint64_t> bucket64;
    const bool narrow = NumBuckets <= 0xFFFFFFFFull;
    if (narrow)
        bucket32.resize(n);
    else
        bucket64.resize(n);
    parallel_for(n, [&](std::size_t i) {
        const std::size_t b = bucket_of(rKeys[i]);
        if (narrow)
            bucket32[i] = static_cast<std::uint32_t>(b);
        else
            bucket64[i] = b;
    });
    const auto bucket = [&](std::uint64_t slot) -> std::uint64_t {
        return narrow ? bucket32[slot] : bucket64[slot];
    };
    // Stable counting sort by bucket: exact integer counts, so the order is
    // (bucket, slot) on every backend, chunked or not.
    std::vector<std::uint64_t> start;
    std::vector<std::uint64_t> order;
    slot_runs_impl::counting_sort(n, NumBuckets, bucket, order, start);
    // Within a bucket the slots ascend already; sort them by (key, slot).
    parallel_for(
        NumBuckets,
        [&](std::size_t b) {
            std::uint64_t* first = order.data() + start[b];
            std::uint64_t* last = order.data() + start[b + 1];
            if (last - first < 2)
                return;
            std::sort(first, last, [&](std::uint64_t x, std::uint64_t y) {
                if (less(rKeys[x], rKeys[y]))
                    return true;
                if (less(rKeys[y], rKeys[x]))
                    return false;
                return x < y;
            });
        },
        256);
    return slot_runs_impl::cut_runs(
        rKeys, std::move(order), less,
        [&](std::uint64_t x, std::uint64_t y) { return bucket(x) == bucket(y); });
}

/**
 * @brief Sort the records of @p rRecords by @p less, a **total** order that
 * compares `bucket_of(record)`, in `[0, NumBuckets)`, first: what `parallel_sort`
 * gives, in linear time. For records that carry their key and more, where
 * `group_slots` sorts the numbers of the slots. @p less_in is the same order for
 * two records of one bucket, where a part of the key is known to be equal.
 */
template <class TRecord, class BucketOf, class Less, class LessIn>
void sort_by_bucket(std::vector<TRecord>& rRecords, std::size_t NumBuckets, BucketOf bucket_of,
                    Less less, LessIn less_in) {
    const std::size_t n = rRecords.size();
    // With few of them in each bucket the buckets are the longer list. The other
    // limit is that of the numbers below, which are short to save memory.
    if (n < 64 || 4 * n < NumBuckets || n > 0xFFFFFFFFull) {
        parallel_sort(rRecords.begin(), rRecords.end(), less);
        return;
    }
    std::vector<std::uint64_t> start;
    std::vector<std::uint32_t> order;
    slot_runs_impl::counting_sort(
        n, NumBuckets,
        [&](std::size_t i) { return static_cast<std::size_t>(bucket_of(rRecords[i])); }, order,
        start);
    std::vector<TRecord> sorted(n);
    parallel_for(
        NumBuckets,
        [&](std::size_t b) {
            const auto first = sorted.begin() + static_cast<std::ptrdiff_t>(start[b]);
            const auto last = sorted.begin() + static_cast<std::ptrdiff_t>(start[b + 1]);
            for (std::uint64_t i = start[b]; i < start[b + 1]; ++i)
                sorted[i] = rRecords[order[i]];
            if (last - first > 1)
                std::sort(first, last, less_in);
        },
        256);
    rRecords.swap(sorted);
}

template <class TRecord, class BucketOf, class Less>
void sort_by_bucket(std::vector<TRecord>& rRecords, std::size_t NumBuckets, BucketOf bucket_of,
                    Less less) {
    sort_by_bucket(rRecords, NumBuckets, bucket_of, less, less);
}

/// First-seen numbering of a slot buffer's keys (`number_first_seen`).
struct FirstSeen {
    std::vector<std::int64_t> mIdOfSlot;  ///< per slot: its key's id
    std::vector<std::uint64_t> mRunOfId;  ///< per id: its run in the `SlotRuns`

    std::size_t NumIds() const { return mRunOfId.size(); }
};

/**
 * @brief Number the keys in order of their first slot -- the ids a serial
 * sweep over slots `0 .. NumSlots-1` gives when it hands the next id to each
 * key it has not seen. `NumSlots` is the length of the key buffer `rRuns` was
 * built from.
 */
inline FirstSeen number_first_seen(const SlotRuns& rRuns, std::size_t NumSlots) {
    std::vector<std::uint8_t> is_head(NumSlots, 0);
    const std::size_t runs = rRuns.NumRuns();
    parallel_for(runs, [&](std::size_t r) { is_head[rRuns.Head(r)] = 1; });
    std::vector<std::int64_t> id_at(NumSlots);
    parallel_exclusive_scan(is_head.data(), NumSlots, id_at.data(), std::int64_t{0});
    FirstSeen out;
    out.mIdOfSlot.resize(NumSlots);
    out.mRunOfId.resize(runs);
    parallel_for(runs, [&](std::size_t r) {
        const std::int64_t id = id_at[rRuns.Head(r)];
        out.mRunOfId[static_cast<std::size_t>(id)] = r;
        for (const std::uint64_t* p = rRuns.Begin(r); p != rRuns.End(r); ++p)
            out.mIdOfSlot[*p] = id;
    });
    return out;
}

/// A `FacetKey` of at most `FacetKey::kInline` ids, flattened for sorting:
/// its size, then its sorted ids, zero-padded. Two flattened keys are equal
/// exactly when the `FacetKey`s are.
using FlatFacetKey = std::array<std::int64_t, FacetKey::kInline + 1>;

/// The flattened key of the at most `FacetKey::kInline` ids at @p pIds (any
/// order): what `group_facet_slots` flattens a `FacetKey` to.
inline FlatFacetKey flat_facet_key(const std::int64_t* pIds, std::size_t N) {
    FlatFacetKey f{};
    f[0] = static_cast<std::int64_t>(N);
    for (std::size_t j = 0; j < N; ++j)
        f[j + 1] = pIds[j];
    std::sort(f.begin() + 1, f.begin() + 1 + static_cast<std::ptrdiff_t>(N));
    return f;
}

/// Total order on `FacetKey`s: by size, then lexicographically by sorted id.
struct FacetKeyLess {
    bool operator()(const FacetKey& rA, const FacetKey& rB) const {
        if (rA.Size() != rB.Size())
            return rA.Size() < rB.Size();
        return std::lexicographical_compare(rA.Data(), rA.Data() + rA.Size(), rB.Data(),
                                            rB.Data() + rB.Size());
    }
};

/// The bucket of a facet key for `group_slots`: its smallest id, when that is a
/// node of the mesh; keys naming no valid node share bucket `NumPoints`.
inline std::size_t facet_bucket(const std::int64_t* pSortedIds, std::size_t N,
                                std::size_t NumPoints) {
    if (N == 0 || pSortedIds[0] < 0 || static_cast<std::size_t>(pSortedIds[0]) >= NumPoints)
        return NumPoints;
    return static_cast<std::size_t>(pSortedIds[0]);
}

inline SlotRuns group_int_rows(const std::vector<std::int64_t>& rValues,
                               const std::vector<std::uint64_t>& rOffsets, std::size_t NumIds);

namespace slot_runs_impl {

/// The padding of a narrow facet key: above every node id it can hold.
inline constexpr std::uint32_t kFacetPad = 0xFFFFFFFFu;

/// `group_facets`' narrow path for keys of at most `W` ids: each key its
/// sorted ids as `std::uint32_t`, padded with `kFacetPad`, so two keys are
/// equal exactly when their facets are. False, grouping nothing, when an id
/// lies outside `[0, NumPoints)`.
template <std::size_t W, class SizeOf, class Fill>
bool group_facets_narrow(std::size_t NumSlots, std::size_t NumPoints, SizeOf& rSizeOf, Fill& rFill,
                         SlotRuns& rOut) {
    using Key = std::array<std::uint32_t, W>;
    std::vector<Key> keys(NumSlots);
    std::atomic<bool> out_of_range{false};
    parallel_for(NumSlots, [&](std::size_t i) {
        std::int64_t ids[W];
        const std::size_t k = rSizeOf(i);
        rFill(i, ids);
        std::sort(ids, ids + k);
        Key& rKey = keys[i];
        for (std::size_t j = 0; j < k; ++j) {
            if (ids[j] < 0 || static_cast<std::uint64_t>(ids[j]) >= NumPoints)
                out_of_range.store(true);
            rKey[j] = static_cast<std::uint32_t>(ids[j]);
        }
        for (std::size_t j = k; j < W; ++j)
            rKey[j] = kFacetPad;
    });
    if (out_of_range.load())
        return false;
    rOut = group_slots(keys, NumPoints + 1, [&](const Key& rK) -> std::size_t {
        return rK[0] == kFacetPad ? NumPoints : rK[0];
    });
    return true;
}

}  // namespace slot_runs_impl

/// Which key layout `group_facets` uses: the narrowest that fits (`Auto`), or
/// one forced, for tests.
enum class FacetKeyPath { Auto, Wide, Rows };

/**
 * @brief Group facet slots `0 .. NumSlots-1` into runs of equal keys, a key
 * being the set of node ids a facet names (any order): `rSizeOf(slot)` gives
 * its id count and `rFill(slot, pOut)` writes its ids. Bucketed by the
 * smallest id, as `group_slots` with `facet_bucket` (`NumPoints` for a key
 * that is empty or names no node of the mesh).
 *
 * The keys are flattened to the width they need (roadmap 5.4.3), with no
 * record per facet: at most four ids below `NumPoints < 2^32 - 1` are four
 * (or three, or two) `std::uint32_t`; at most `FacetKey::kInline` ids
 * otherwise a `FlatFacetKey`; longer keys (polyhedron faces) sorted rows in
 * CSR (`group_int_rows`). Equal keys share a run on every path. The order of
 * the runs within a bucket depends on the path; slots ascend within a run.
 */
template <class SizeOf, class Fill>
SlotRuns group_facets(std::size_t NumSlots, std::size_t NumPoints, SizeOf&& rSizeOf, Fill&& rFill,
                      FacetKeyPath Path = FacetKeyPath::Auto) {
    const std::size_t widest = parallel_reduce(
        NumSlots, 4096, std::size_t{0},
        [&](std::size_t b, std::size_t e) {
            std::size_t w = 0;
            for (std::size_t i = b; i < e; ++i)
                w = std::max<std::size_t>(w, rSizeOf(i));
            return w;
        },
        [](std::size_t a, std::size_t p) { return std::max(a, p); });
    SlotRuns out;
    if (widest <= FacetKey::kInline && Path != FacetKeyPath::Rows) {
        static_assert(FacetKey::kInline == 4, "the narrow paths cover four ids");
        if (Path == FacetKeyPath::Auto && NumPoints < slot_runs_impl::kFacetPad) {
            bool done;
            if (widest <= 2)
                done = slot_runs_impl::group_facets_narrow<2>(NumSlots, NumPoints, rSizeOf, rFill,
                                                              out);
            else if (widest == 3)
                done = slot_runs_impl::group_facets_narrow<3>(NumSlots, NumPoints, rSizeOf, rFill,
                                                              out);
            else
                done = slot_runs_impl::group_facets_narrow<4>(NumSlots, NumPoints, rSizeOf, rFill,
                                                              out);
            if (done)
                return out;
        }
        std::vector<FlatFacetKey> flat(NumSlots);
        parallel_for(NumSlots, [&](std::size_t i) {
            FlatFacetKey& f = flat[i];
            f.fill(0);
            const std::size_t k = rSizeOf(i);
            f[0] = static_cast<std::int64_t>(k);
            rFill(i, f.data() + 1);
            std::sort(f.begin() + 1, f.begin() + 1 + static_cast<std::ptrdiff_t>(k));
        });
        return group_slots(flat, NumPoints + 1, [&](const FlatFacetKey& rK) {
            return facet_bucket(rK.data() + 1, static_cast<std::size_t>(rK[0]), NumPoints);
        });
    }
    std::vector<std::uint64_t> offsets(NumSlots + 1);
    parallel_for_bw(NumSlots,
                    [&](std::size_t i) { offsets[i] = static_cast<std::uint64_t>(rSizeOf(i)); });
    offsets[NumSlots] =
        parallel_exclusive_scan(offsets.data(), NumSlots, offsets.data(), std::uint64_t{0});
    std::vector<std::int64_t> values(static_cast<std::size_t>(offsets[NumSlots]));
    parallel_for(NumSlots, [&](std::size_t i) {
        std::int64_t* row = values.data() + offsets[i];
        rFill(i, row);
        std::sort(row, values.data() + offsets[i + 1]);
    });
    return group_int_rows(values, offsets, NumPoints);
}

/**
 * @brief `group_facets` over records: `rKeyOf(rec)` returns its `const
 * FacetKey&`.
 */
template <class Rec, class KeyOf>
SlotRuns group_facet_slots(const std::vector<Rec>& rRecs, KeyOf&& rKeyOf, std::size_t NumPoints) {
    return group_facets(
        rRecs.size(), NumPoints, [&](std::size_t i) { return rKeyOf(rRecs[i]).Size(); },
        [&](std::size_t i, std::int64_t* pOut) {
            const FacetKey& k = rKeyOf(rRecs[i]);
            std::copy(k.Data(), k.Data() + k.Size(), pOut);
        });
}

/**
 * @brief `group_slots` for variable-length integer keys stored as CSR: key
 * `i` is `rValues[rOffsets[i] .. rOffsets[i + 1])`, and two keys are equal
 * exactly when they have the same length and values. Bucketed by each key's
 * first value (`NumIds` when the key is empty or that value is not in
 * `[0, NumIds)`), so a caller whose keys are sorted rows gets the smallest
 * id as the bucket. The keep-first rule of a duplicate filter is the run
 * head: slots ascend within a run.
 */
inline SlotRuns group_int_rows(const std::vector<std::int64_t>& rValues,
                               const std::vector<std::uint64_t>& rOffsets, std::size_t NumIds) {
    const std::size_t n = rOffsets.empty() ? 0 : rOffsets.size() - 1;
    std::vector<std::uint64_t> slots(n);
    parallel_for_bw(n, [&](std::size_t i) { slots[i] = i; });
    const std::int64_t* v = rValues.data();
    const std::uint64_t* off = rOffsets.data();
    return group_slots(
        slots, NumIds + 1,
        [&](std::uint64_t i) -> std::size_t {
            if (off[i] == off[i + 1] || v[off[i]] < 0 ||
                static_cast<std::size_t>(v[off[i]]) >= NumIds)
                return NumIds;
            return static_cast<std::size_t>(v[off[i]]);
        },
        [&](std::uint64_t a, std::uint64_t b) {
            return std::lexicographical_compare(v + off[a], v + off[a + 1], v + off[b],
                                                v + off[b + 1]);
        });
}

/// Per slot, whether an earlier slot holds its key: every member of a run
/// but its head (the keep-first rule).
inline std::vector<std::uint8_t> later_duplicates(const SlotRuns& rRuns, std::size_t NumSlots) {
    std::vector<std::uint8_t> dup(NumSlots, 0);
    parallel_for(rRuns.NumRuns(), [&](std::size_t r) {
        for (const std::uint64_t* p = rRuns.Begin(r) + 1; p < rRuns.End(r); ++p)
            dup[*p] = 1;
    });
    return dup;
}

/// Per slot, how many slots hold its key (the count-only rule).
inline std::vector<std::uint32_t> slot_multiplicity(const SlotRuns& rRuns, std::size_t NumSlots) {
    std::vector<std::uint32_t> count(NumSlots, 0);
    parallel_for(rRuns.NumRuns(), [&](std::size_t r) {
        const auto c = static_cast<std::uint32_t>(rRuns.Size(r));
        for (const std::uint64_t* p = rRuns.Begin(r); p != rRuns.End(r); ++p)
            count[*p] = c;
    });
    return count;
}

}  // namespace detail
}  // namespace meshioplusplus
