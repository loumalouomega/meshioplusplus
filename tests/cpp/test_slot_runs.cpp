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
/**
 * @file test_slot_runs.cpp
 * @brief The private sort-based table (`src/cpp/src/detail/slot_runs.hpp`)
 *        against plain serial references, on inputs large enough to take the
 *        chunked counting sort.
 */

#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <numeric>
#include <vector>

#include <gtest/gtest.h>

#include "../../src/cpp/src/detail/slot_runs.hpp"

namespace {

namespace det = meshioplusplus::detail;
using Key = std::array<std::int64_t, 2>;

std::vector<Key> sr_keys(std::size_t n, std::int64_t range) {
    std::vector<Key> keys(n);
    std::uint64_t s = 88172645463325252ull;
    for (Key& k : keys) {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        const auto a = static_cast<std::int64_t>(s % static_cast<std::uint64_t>(range));
        const auto b = static_cast<std::int64_t>((s >> 32) % static_cast<std::uint64_t>(range));
        k = {std::min(a, b), std::max(a, b)};
    }
    return keys;
}

// The reference: a stable sort of the slots by (bucket, key), cut into runs.
det::SlotRuns sr_reference(const std::vector<Key>& rKeys, std::size_t NumBuckets) {
    const auto bucket = [&](std::uint64_t i) {
        return static_cast<std::size_t>(rKeys[i][0]) % NumBuckets;
    };
    std::vector<std::uint64_t> order(rKeys.size());
    std::iota(order.begin(), order.end(), std::uint64_t{0});
    std::stable_sort(order.begin(), order.end(), [&](std::uint64_t a, std::uint64_t b) {
        if (bucket(a) != bucket(b))
            return bucket(a) < bucket(b);
        return rKeys[a] < rKeys[b];
    });
    det::SlotRuns out;
    out.mStart.clear();
    for (std::size_t i = 0; i < order.size(); ++i)
        if (i == 0 || rKeys[order[i - 1]] != rKeys[order[i]])
            out.mStart.push_back(i);
    out.mStart.push_back(order.size());
    out.mSlots = std::move(order);
    return out;
}

}  // namespace

TEST(SlotRuns, ChunkedCountingSortMatchesAStableSort) {
    for (const std::size_t buckets : {std::size_t{97}, std::size_t{5000}, std::size_t{400000}}) {
        const std::vector<Key> keys = sr_keys(200000, 60000);
        const det::SlotRuns got = det::group_slots(keys, buckets, [&](const Key& rK) {
            return static_cast<std::size_t>(rK[0]) % buckets;
        });
        const det::SlotRuns want = sr_reference(keys, buckets);
        EXPECT_EQ(got.mSlots, want.mSlots) << buckets;
        EXPECT_EQ(got.mStart, want.mStart) << buckets;
    }
}

TEST(SlotRuns, GroupIntRowsKeepsTheFirstOfEachRow) {
    // Rows of 1..5 values from a small range, so many repeat.
    std::vector<std::int64_t> values;
    std::vector<std::uint64_t> offsets{0};
    std::uint64_t s = 12345;
    for (std::size_t r = 0; r < 60000; ++r) {
        s = s * 6364136223846793005ull + 1442695040888963407ull;
        const std::size_t len = 1 + (s >> 60) % 5;
        std::vector<std::int64_t> row;
        for (std::size_t k = 0; k < len; ++k) {
            s = s * 6364136223846793005ull + 1442695040888963407ull;
            row.push_back(static_cast<std::int64_t>((s >> 33) % 12));
        }
        std::sort(row.begin(), row.end());
        values.insert(values.end(), row.begin(), row.end());
        offsets.push_back(values.size());
    }
    const std::size_t n = offsets.size() - 1;
    const det::SlotRuns runs = det::group_int_rows(values, offsets, 12);
    const std::vector<std::uint8_t> dup = det::later_duplicates(runs, n);
    std::map<std::vector<std::int64_t>, int> seen;
    for (std::size_t r = 0; r < n; ++r) {
        const std::vector<std::int64_t> row(
            values.begin() + static_cast<std::ptrdiff_t>(offsets[r]),
            values.begin() + static_cast<std::ptrdiff_t>(offsets[r + 1]));
        const bool first = seen.emplace(row, 0).second;
        ASSERT_EQ(dup[r] == 0, first) << r;
    }
}

namespace {

// Facet keys of 0..MaxWidth ids (any order, repeats across slots), some naming
// ids outside [0, NumPoints) when `Bad`.
struct SrFacets {
    std::vector<std::vector<std::int64_t>> mKeys;
};

SrFacets sr_facets(std::size_t n, std::size_t MaxWidth, std::int64_t NumPoints, bool Bad) {
    SrFacets out;
    std::uint64_t s = 0x2545F4914F6CDD1Dull;
    const auto next = [&] {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        return s;
    };
    for (std::size_t i = 0; i < n; ++i) {
        // Every fourth key repeats an earlier one in another order, so runs
        // have several slots; the rest are fresh.
        if (i > 8 && next() % 4 == 0) {
            std::vector<std::int64_t> k = out.mKeys[next() % i];
            std::reverse(k.begin(), k.end());
            out.mKeys.push_back(std::move(k));
            continue;
        }
        const std::size_t w = next() % (MaxWidth + 1);
        std::vector<std::int64_t> k;
        for (std::size_t j = 0; j < w; ++j) {
            std::int64_t id =
                static_cast<std::int64_t>(next() % static_cast<std::uint64_t>(NumPoints));
            if (Bad && next() % 50 == 0)
                id = next() % 2 ? -1 - id : NumPoints + id;
            k.push_back(id);
        }
        out.mKeys.push_back(std::move(k));
    }
    // A triangle and the quad it prefixes, a lone empty key and a repeat.
    out.mKeys.push_back({1, 2, 3});
    out.mKeys.push_back({3, 2, 1, 4});
    out.mKeys.push_back({2, 1, 3});
    out.mKeys.push_back({});
    return out;
}

// The runs as sets of slots, compared with the grouping a std::map of the
// sorted id lists gives: equal keys together, distinct keys apart, and each
// run's slots ascending with its head the first.
void sr_check_facets(const SrFacets& rF, std::size_t NumPoints, det::FacetKeyPath Path,
                     const char* pWhat) {
    const std::size_t n = rF.mKeys.size();
    const det::SlotRuns runs = det::group_facets(
        n, NumPoints, [&](std::size_t i) { return rF.mKeys[i].size(); },
        [&](std::size_t i, std::int64_t* pOut) {
            std::copy(rF.mKeys[i].begin(), rF.mKeys[i].end(), pOut);
        },
        Path);
    std::map<std::vector<std::int64_t>, std::vector<std::uint64_t>> want;
    for (std::size_t i = 0; i < n; ++i) {
        std::vector<std::int64_t> k = rF.mKeys[i];
        std::sort(k.begin(), k.end());
        want[k].push_back(i);
    }
    ASSERT_EQ(runs.NumRuns(), want.size()) << pWhat;
    std::map<std::uint64_t, std::vector<std::uint64_t>> got;
    for (std::size_t r = 0; r < runs.NumRuns(); ++r) {
        const std::vector<std::uint64_t> slots(runs.Begin(r), runs.End(r));
        ASSERT_TRUE(std::is_sorted(slots.begin(), slots.end())) << pWhat;
        ASSERT_EQ(runs.Head(r), slots.front()) << pWhat;
        got[slots.front()] = slots;
    }
    for (const auto& [key, slots] : want)
        ASSERT_EQ(got.at(slots.front()), slots) << pWhat;
}

}  // namespace

TEST(SlotRuns, GroupFacetsMatchesAMapOfSortedKeys) {
    // Narrow (at most four ids, all valid), wide (forced, or invalid ids) and
    // rows (wider keys), each against the map.
    for (const std::size_t width : {std::size_t{2}, std::size_t{3}, std::size_t{4}}) {
        const SrFacets f = sr_facets(100000, width, 3000, false);
        sr_check_facets(f, 3000, det::FacetKeyPath::Auto, "narrow");
        sr_check_facets(f, 3000, det::FacetKeyPath::Wide, "wide");
        sr_check_facets(f, 3000, det::FacetKeyPath::Rows, "rows");
    }
    sr_check_facets(sr_facets(100000, 4, 3000, true), 3000, det::FacetKeyPath::Auto,
                    "narrow with invalid ids");
    sr_check_facets(sr_facets(100000, 7, 3000, false), 3000, det::FacetKeyPath::Auto, "rows");
    sr_check_facets(sr_facets(100000, 7, 3000, true), 3000, det::FacetKeyPath::Auto,
                    "rows with invalid ids");
    sr_check_facets(SrFacets{}, 10, det::FacetKeyPath::Auto, "empty");
}

// Records sorted by bucket are what a plain sort by the same total order gives,
// whether the buckets or the records are the longer list.
TEST(SlotRuns, SortByBucketIsASort) {
    struct Rec {
        Key mKey;
        std::int64_t mSlot;
        bool operator==(const Rec&) const = default;
    };
    const auto less = [](const Rec& a, const Rec& b) {
        return a.mKey != b.mKey ? a.mKey < b.mKey : a.mSlot < b.mSlot;
    };
    for (const std::size_t n :
         {std::size_t{0}, std::size_t{1}, std::size_t{100}, std::size_t{200000}})
        for (const std::int64_t range : {1, 60, 5000, 3000000}) {
            const std::vector<Key> keys = sr_keys(n, range);
            std::vector<Rec> recs(n);
            for (std::size_t i = 0; i < n; ++i)
                recs[i] = {keys[i], static_cast<std::int64_t>(n - i)};
            std::vector<Rec> expected = recs;
            std::sort(expected.begin(), expected.end(), less);
            det::sort_by_bucket(
                recs, static_cast<std::size_t>(range), [](const Rec& rR) { return rR.mKey[0]; },
                less);
            EXPECT_TRUE(recs == expected) << n << " " << range;
        }
}
