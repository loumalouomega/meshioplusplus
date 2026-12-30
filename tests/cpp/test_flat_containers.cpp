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
// The core's flat containers and block loop against the standard containers they
// stand in for: FlatRows, IdHashTable, InlineArray, the arena containers,
// tet_facet_mates, run_ordered_blocks and gather_ordered.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <random>
#include <set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/src/detail/arena_allocator.hpp"
#include "../../src/cpp/src/detail/flat_rows.hpp"
#include "../../src/cpp/src/detail/id_hash_table.hpp"
#include "../../src/cpp/src/detail/inline_array.hpp"
#include "../../src/cpp/src/detail/ordered_blocks.hpp"
#include "../../src/cpp/src/detail/tet_facets.hpp"
#include "../../src/cpp/src/detail/visit_levels.hpp"

namespace d = meshioplusplus::detail;

TEST(FlatRows, ReadsLikeAVectorOfVectors) {
    std::mt19937 rng(7);
    std::vector<std::pair<std::size_t, int>> entries;
    std::vector<std::vector<int>> expected(50);
    for (int i = 0; i < 400; ++i) {
        const std::size_t row = rng() % 49;  // the last row stays empty
        entries.push_back({row, i});
        expected[row].push_back(i);
    }
    d::FlatRows<int> rows;
    rows.Build(50, [&](const auto& rPut) {
        for (const auto& [r, v] : entries)
            rPut(r, v);
    });
    ASSERT_EQ(rows.size(), 50u);
    for (std::size_t r = 0; r < 50; ++r)
        EXPECT_EQ(std::vector<int>(rows[r].begin(), rows[r].end()), expected[r]) << r;

    const std::vector<int> more = {5, 6, 7};
    rows.Append(more);
    EXPECT_EQ(rows.size(), 51u);
    EXPECT_EQ(rows[50].size(), 3u);
    rows.PopBack();
    EXPECT_EQ(rows.size(), 50u);
    EXPECT_EQ(rows.mAt.size(), entries.size());
    rows.Build(0, [](const auto&) {});
    EXPECT_EQ(rows.size(), 0u);
}

TEST(IdHashTable, FindsWhatAMapFinds) {
    std::mt19937_64 rng(11);
    std::vector<std::uint64_t> keys;
    std::map<std::uint64_t, std::int32_t> expected;
    d::IdHashTable table;
    for (int i = 0; i < 5000; ++i) {
        const std::uint64_t key = rng() % 3000;
        // A poor hash on purpose: eight keys share each.
        const auto next = static_cast<std::int32_t>(keys.size());
        const auto [id, fresh] = table.FindOrAdd(key / 8, next, [&](std::int32_t I) {
            return keys[static_cast<std::size_t>(I)] == key;
        });
        const auto [it, map_fresh] = expected.emplace(key, next);
        ASSERT_EQ(fresh, map_fresh);
        ASSERT_EQ(id, it->second);
        if (fresh)
            keys.push_back(key);
    }
    for (std::uint64_t key = 0; key < 3100; ++key) {
        const auto it = expected.find(key);
        const std::int32_t got = table.Find(
            key / 8, [&](std::int32_t I) { return keys[static_cast<std::size_t>(I)] == key; });
        EXPECT_EQ(got, it == expected.end() ? -1 : it->second);
    }
}

TEST(InlineArray, CopiesAndMovesInPlaceAndOnTheHeap) {
    for (const std::size_t n : {std::size_t{0}, std::size_t{3}, std::size_t{4}, std::size_t{9}}) {
        std::vector<std::int64_t> v(n);
        for (std::size_t i = 0; i < n; ++i)
            v[i] = static_cast<std::int64_t>(10 * n + i);
        const auto same = [&](const d::InlineArray<std::int64_t, 4>& rA) {
            return std::vector<std::int64_t>(rA.begin(), rA.end()) == v;
        };
        d::InlineArray<std::int64_t, 4> a{std::span<const std::int64_t>(v)};
        EXPECT_TRUE(same(a)) << n;
        d::InlineArray<std::int64_t, 4> b = a;
        EXPECT_TRUE(same(a) && same(b)) << n;
        const d::InlineArray<std::int64_t, 4> c = std::move(a);
        EXPECT_TRUE(same(c)) << n;
        EXPECT_EQ(a.size(), 0u);  // NOLINT(bugprone-use-after-move): empty by contract
        const std::vector<std::int64_t> other = {1, 2, 3, 4, 5, 6};
        b = d::InlineArray<std::int64_t, 4>(std::span<const std::int64_t>(other));
        EXPECT_EQ(b.size(), 6u);
        b = c;
        EXPECT_TRUE(same(b)) << n;
        EXPECT_FALSE(b < c);
    }
    const std::vector<std::int64_t> lo = {1, 2, 3}, hi = {1, 3};
    using A = d::InlineArray<std::int64_t, 4>;
    EXPECT_TRUE(A(std::span<const std::int64_t>(lo)) < A(std::span<const std::int64_t>(hi)));
    EXPECT_FALSE(A(std::span<const std::int64_t>(hi)) < A(std::span<const std::int64_t>(lo)));
}

TEST(ArenaContainers, BehaveAsTheStandardOnesInTheSameOrder) {
    d::ScopedArena arena;
    d::ArenaMap<std::pair<int, int>, std::string> m(arena);
    d::ArenaSet<std::int64_t> s(arena);
    d::ArenaUnorderedMap<std::int64_t, std::int64_t> u(arena);
    std::map<std::pair<int, int>, std::string> m0;
    std::set<std::int64_t> s0;
    std::unordered_map<std::int64_t, std::int64_t> u0;
    std::mt19937 rng(3);
    for (int i = 0; i < 20000; ++i) {
        const int a = static_cast<int>(rng() % 500), b = static_cast<int>(rng() % 20);
        const std::string text(static_cast<std::size_t>(b), 'x');
        EXPECT_EQ(m.emplace(std::make_pair(a, b), text).second,
                  m0.emplace(std::make_pair(a, b), text).second);
        s.insert(a);
        s0.insert(a);
        u[a * b] = i;
        u0[a * b] = i;
        if (i % 7 == 0) {
            u.erase(a);
            u0.erase(a);
        }
    }
    EXPECT_TRUE(std::equal(m.begin(), m.end(), m0.begin(), m0.end()));
    EXPECT_TRUE(std::equal(s.begin(), s.end(), s0.begin(), s0.end()));
    // The iteration order too: some callers' results follow it.
    EXPECT_TRUE(std::equal(u.begin(), u.end(), u0.begin(), u0.end()));
}

TEST(TetFacets, MatesAreTheOtherSlotOfTheSameThreeVertices) {
    // A row of random tetrahedra, one facet shared by three of them.
    std::mt19937 rng(5);
    std::vector<std::array<std::int64_t, 4>> tets = {{0, 1, 2, 3}, {4, 2, 1, 0}, {0, 1, 5, 2}};
    for (int i = 0; i < 300; ++i) {
        std::array<std::int64_t, 4> t{};
        do {
            for (auto& r_v : t)
                r_v = static_cast<std::int64_t>(rng() % 12);
        } while (std::set<std::int64_t>(t.begin(), t.end()).size() < 4);
        tets.push_back(t);
    }
    std::vector<std::uint8_t> only(tets.size());
    for (auto& r_o : only)
        r_o = static_cast<std::uint8_t>(rng() % 2);
    for (const std::uint8_t* p_only : {static_cast<const std::uint8_t*>(nullptr),
                                       static_cast<const std::uint8_t*>(only.data())}) {
        std::map<std::array<std::int64_t, 3>, std::vector<std::int64_t>> slots;
        for (std::size_t s = 0; s < 4 * tets.size(); ++s)
            if (!p_only || p_only[s / 4])
                slots[d::tet_facet_key(tets, s)].push_back(static_cast<std::int64_t>(s));
        const std::vector<std::int64_t> mates = d::tet_facet_mates(tets, 12, p_only);
        ASSERT_EQ(mates.size(), 4 * tets.size());
        for (std::size_t s = 0; s < mates.size(); ++s) {
            std::int64_t want = -1;
            if (!p_only || p_only[s / 4]) {
                const auto& r_of = slots.at(d::tet_facet_key(tets, s));
                if (r_of.size() > 1)
                    want = r_of[0] == static_cast<std::int64_t>(s) ? r_of[1] : r_of[0];
            }
            EXPECT_EQ(mates[s], want) << s;
        }
    }
}

TEST(TetFacets, GrowTakesInWhatSharesAPoint) {
    // A chain of tetrahedra, each with one point in common with the next, and one apart.
    const std::vector<std::array<std::int64_t, 4>> tets = {
        {0, 1, 2, 3}, {3, 4, 5, 6}, {6, 7, 8, 9}, {9, 10, 11, 12}, {13, 14, 15, 16}};
    using Marks = std::vector<std::uint8_t>;
    for (const auto& [rings, want] :
         {std::pair<int, Marks>{0, {1, 0, 0, 0, 0}}, std::pair<int, Marks>{1, {1, 1, 0, 0, 0}},
          std::pair<int, Marks>{2, {1, 1, 1, 0, 0}}, std::pair<int, Marks>{9, {1, 1, 1, 1, 0}}}) {
        Marks in = {1, 0, 0, 0, 0};
        d::tet_grow(tets, 17, rings, in);
        EXPECT_EQ(in, want) << rings;
    }
}

namespace {

struct Block {
    std::vector<std::size_t> mAt;
    void Clear() { mAt.clear(); }
};

}  // namespace

TEST(OrderedBlocks, JoinIntoTheSerialSequence) {
    std::vector<Block> blocks;
    for (const std::size_t n :
         {std::size_t{0}, std::size_t{1}, std::size_t{63}, std::size_t{64}, std::size_t{1000}}) {
        const std::size_t used = d::run_ordered_blocks(n, 64, blocks, [](std::size_t I, Block& rB) {
            for (std::size_t k = 0; k < I % 3; ++k)
                rB.mAt.push_back(I);
        });
        std::vector<std::size_t> got, want;
        for (std::size_t b = 0; b < used; ++b)
            got.insert(got.end(), blocks[b].mAt.begin(), blocks[b].mAt.end());
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t k = 0; k < i % 3; ++k)
                want.push_back(i);
        EXPECT_EQ(got, want) << n;
        const auto gathered = d::gather_ordered<std::size_t>(
            n, 64, [](std::size_t I, std::vector<std::size_t>& rItems) {
                for (std::size_t k = 0; k < I % 3; ++k)
                    rItems.push_back(I);
            });
        EXPECT_EQ(gathered, want) << n;
    }
}

// A Gauss-Seidel sweep over a random graph: the levels give the serial sweep's
// values bit for bit, and no two neighbours share a level.
TEST(VisitLevels, AWavefrontGivesTheSerialSweep) {
    const std::size_t n = 500;
    std::vector<std::vector<std::int64_t>> near(n);
    std::mt19937 rng(11);
    for (int e = 0; e < 1500; ++e) {
        const auto a = static_cast<std::int64_t>(rng() % n),
                   b = static_cast<std::int64_t>(rng() % n);
        near[static_cast<std::size_t>(a)].push_back(b);
        near[static_cast<std::size_t>(b)].push_back(a);
    }
    std::vector<std::int64_t> visits;  // every item but the multiples of 7, scrambled
    for (std::size_t i = 0; i < n; ++i)
        if (const std::size_t v = (i * 37) % n; v % 7 != 0)
            visits.push_back(static_cast<std::int64_t>(v));
    std::vector<double> start(n);
    for (std::size_t i = 0; i < n; ++i)
        start[i] = std::sin(static_cast<double>(i));
    const auto relax = [&](std::vector<double>& rX, std::size_t V) {
        double sum = 0.25 * rX[V];
        for (const std::int64_t w : near[V])
            sum += 0.1 * rX[static_cast<std::size_t>(w)];
        rX[V] = sum;
    };
    std::vector<double> serial = start, wave = start;
    for (const std::int64_t v : visits)
        relax(serial, static_cast<std::size_t>(v));
    const d::VisitLevels levels = d::visit_levels(
        n, visits, [](std::int64_t V) { return V; },
        [&](std::size_t V, auto Conflict) {
            for (const std::int64_t w : near[V])
                Conflict(w);
        });
    levels.ForEach([&](std::size_t, std::size_t V) { relax(wave, V); }, 1);
    EXPECT_EQ(serial, wave);
    EXPECT_EQ(levels.mItems.size(), visits.size());
    std::vector<std::size_t> level(n, n);
    for (std::size_t l = 0; l < levels.NumLevels(); ++l)
        for (std::size_t i = levels.mStart[l]; i < levels.mStart[l + 1]; ++i)
            level[levels.mItems[i]] = l;
    for (const std::int64_t v : visits)
        for (const std::int64_t w : near[static_cast<std::size_t>(v)])
            if (w != v) {
                EXPECT_NE(level[static_cast<std::size_t>(v)], level[static_cast<std::size_t>(w)]);
            }
    const auto none = d::visit_levels(
        n, std::vector<std::int64_t>{}, [](std::int64_t V) { return V; }, [](std::size_t, auto) {});
    EXPECT_EQ(none.NumLevels(), 0U);
}
