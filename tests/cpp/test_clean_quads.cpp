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
// clean_quads (roadmap 16.4.1).

// System includes
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/check_conformity.hpp"
#include "meshioplusplus/operations/clean_quads.hpp"
#include "sweep_fixtures.hpp"

using namespace meshioplusplus;

namespace {

/// The grid with quad Q replaced by two that share a new point near its middle.
Mesh cq_with_doublet(std::int64_t N, std::int64_t Q) {
    const Mesh grid = sweep_fixtures::quad_grid(N, N);
    std::vector<std::vector<double>> pts;
    for (std::size_t p = 0; p < grid.NumPoints(); ++p)
        pts.push_back({detail::read_double(grid.Points(), 3 * p),
                       detail::read_double(grid.Points(), 3 * p + 1), 0.0});
    std::vector<std::vector<std::int64_t>> rows;
    const NDArray& conn = grid.Cells(0).Conn();
    for (std::size_t c = 0; c < grid.Cells(0).NumCells(); ++c) {
        std::vector<std::int64_t> q;
        for (std::size_t i = 0; i < 4; ++i)
            q.push_back(detail::read_int(conn, 4 * c + i));
        if (static_cast<std::int64_t>(c) == Q) {
            const auto m = static_cast<std::int64_t>(pts.size());
            const auto& a = pts[static_cast<std::size_t>(q[0])];
            pts.push_back({a[0] + 0.5, a[1] + 0.5, 0.0});
            rows.push_back({q[0], q[1], q[2], m});
            rows.push_back({m, q[2], q[3], q[0]});
        } else {
            rows.push_back(q);
        }
    }
    return mt::make_mesh(pts, "quad", rows);
}

double cq_x(const Mesh& rM, std::size_t P, std::size_t D) {
    return detail::read_double(rM.Points(), 3 * P + D);
}

}  // namespace

TEST(CleanQuads, AGridIsLeftAlone) {
    const Mesh grid = sweep_fixtures::quad_grid(5, 4);
    const CleanQuadsResult r = clean_quads(grid);
    EXPECT_EQ(r.mNumIrregularBefore, 0);
    EXPECT_EQ(r.mIterations, 1);
    mt::expect_mesh_eq(grid, r.mMesh);
}

TEST(CleanQuads, ADoubletIsMerged) {
    const CleanQuadsResult r = clean_quads(cq_with_doublet(4, 5));
    EXPECT_EQ(r.mNumDoublets, 1);
    EXPECT_EQ(r.mNumDoubletsLeft, 0);
    EXPECT_EQ(r.mDefectAfter, 0);
    EXPECT_NEAR(r.mMinQualityBefore, 0.0, 1e-12);
    EXPECT_NEAR(r.mMinQualityAfter, 1.0, 1e-12);
    EXPECT_EQ(r.mMesh.NumPoints(), 25u);
    EXPECT_EQ(r.mMesh.Cells(0).NumCells(), 16u);
    CleanQuadsOptions off;
    off.mDoublets = off.mFlatCorners = off.mValence = false;
    EXPECT_EQ(clean_quads(cq_with_doublet(4, 5), off).mNumDoubletsLeft, 1);
}

TEST(CleanQuads, AFlatBoundaryCornerIsFoldedAway) {
    // Two rows of quads with, at the bottom, one whose corner is the middle of a
    // straight side: 0-1-2 along y = 0, then point 4 above 1.
    const Mesh m =
        mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {0, 2, 0}, {1, 1, 0}, {2, 2, 0}, {1, 2, 0}},
                      "quad", {{0, 1, 2, 4}, {0, 4, 6, 3}, {4, 2, 5, 6}});
    const CleanQuadsResult r = clean_quads(m);
    EXPECT_EQ(r.mNumFlatCorners, 1);
    EXPECT_EQ(r.mMesh.Cells(0).NumCells(), 2u);
    EXPECT_EQ(r.mMesh.NumPoints(), 6u);
    EXPECT_NEAR(r.mMinQualityAfter, 1.0, 1e-12);
    EXPECT_NEAR(sweep_fixtures::total_volume(r.mMesh), 4.0, 1e-12);
}

TEST(CleanQuads, ASwapUndone) {
    // Turning one edge of a grid makes two points with three quads and two with
    // five; turning it back is the only move that mends all four.
    const Mesh grid = sweep_fixtures::quad_grid(6, 6);
    std::vector<std::vector<double>> pts;
    for (std::size_t p = 0; p < grid.NumPoints(); ++p)
        pts.push_back({cq_x(grid, p, 0), cq_x(grid, p, 1), 0.0});
    std::vector<std::vector<std::int64_t>> rows;
    const NDArray& conn = grid.Cells(0).Conn();
    for (std::size_t c = 0; c < 36; ++c) {
        std::vector<std::int64_t> q;
        for (std::size_t i = 0; i < 4; ++i)
            q.push_back(detail::read_int(conn, 4 * c + i));
        rows.push_back(q);
    }
    // Quads 14 and 15 are (16 17 24 23) and (17 18 25 24): the hexagon
    // 16 17 18 25 24 23 with diagonal 17-24, now 16-25.
    rows[14] = {16, 17, 18, 25};
    rows[15] = {25, 24, 23, 16};
    const Mesh m = mt::make_mesh(pts, "quad", rows);
    CleanQuadsOptions o;
    const CleanQuadsResult r = clean_quads(m, o);
    EXPECT_EQ(r.mNumIrregularBefore, 4);
    EXPECT_EQ(r.mNumIrregularAfter, 0);
    EXPECT_EQ(r.mNumSwapped, 1);
    EXPECT_NEAR(sweep_fixtures::total_volume(r.mMesh), 36.0, 1e-12);
}

TEST(CleanQuads, AThreeFivePairCollapses) {
    // A grid with one column of quads that ends inside it: a point with three
    // quads and one with five on either side of the quad where it does.
    const Mesh grid = sweep_fixtures::quad_grid(6, 6);
    std::vector<std::vector<double>> pts;
    for (std::size_t p = 0; p < grid.NumPoints(); ++p)
        pts.push_back({cq_x(grid, p, 0), cq_x(grid, p, 1), 0.0});
    std::vector<std::vector<std::int64_t>> rows;
    const NDArray& conn = grid.Cells(0).Conn();
    for (std::size_t c = 0; c < 36; ++c) {
        std::vector<std::int64_t> q;
        for (std::size_t i = 0; i < 4; ++i)
            q.push_back(detail::read_int(conn, 4 * c + i));
        rows.push_back(q);
    }
    // Draw point 24 apart along the x direction: 24 keeps the quads on its
    // left, the new point takes those on its right.
    const auto fresh = static_cast<std::int64_t>(pts.size());
    pts.push_back({3.3, 3.0, 0.0});
    pts[24] = {2.7, 3.0, 0.0};
    for (const std::size_t c : {std::size_t{15}, std::size_t{21}})
        for (std::int64_t& p : rows[c])
            if (p == 24)
                p = fresh;
    rows.push_back({24, 17, fresh, 31});
    const Mesh m = mt::make_mesh(pts, "quad", rows);
    const CleanQuadsResult r = clean_quads(m);
    EXPECT_EQ(r.mNumIrregularBefore, 4);
    EXPECT_EQ(r.mNumCollapsed, 1);
    EXPECT_EQ(r.mNumIrregularAfter, 0);
    EXPECT_EQ(r.mMesh.NumPoints(), 49u);
    EXPECT_NEAR(r.mMinQualityAfter, 1.0, 1e-12);
}

TEST(CleanQuads, ASixQuadPointOpens) {
    // The reverse: a grid with one quad folded away has a point with six.
    const Mesh grid = sweep_fixtures::quad_grid(7, 7);
    std::vector<std::vector<double>> pts;
    for (std::size_t p = 0; p < grid.NumPoints(); ++p)
        pts.push_back({cq_x(grid, p, 0), cq_x(grid, p, 1), 0.0});
    std::vector<std::vector<std::int64_t>> rows;
    const NDArray& conn = grid.Cells(0).Conn();
    // Quad (3, 3) is (27 28 36 35): 27 and 36 become one point.
    for (std::size_t c = 0; c < 49; ++c) {
        std::vector<std::int64_t> q;
        for (std::size_t i = 0; i < 4; ++i) {
            const std::int64_t p = detail::read_int(conn, 4 * c + i);
            q.push_back(p == 36 ? 27 : p);
        }
        if (c != 24)
            rows.push_back(q);
    }
    pts[27] = {3.5, 3.5, 0.0};
    pts[36] = {3.5, 3.5, 0.0};
    const Mesh m = mt::make_mesh(pts, "quad", rows);
    const CleanQuadsResult r = clean_quads(m);
    EXPECT_EQ(r.mDefectBefore, 6);
    EXPECT_EQ(r.mNumOpened, 1);
    EXPECT_EQ(r.mDefectAfter, 0);
    EXPECT_EQ(r.mMesh.Cells(0).NumCells(), 49u);
}

TEST(CleanQuads, BoundariesRegionsAndDataAreKept) {
    Mesh m = cq_with_doublet(4, 5);
    const std::size_t nc = m.Cells(0).NumCells();
    // The doublet lies between two regions: nothing may merge across.
    m.AddRegion({"left", RegionKind::Cell, sweep_fixtures::ids({0, 1, 2, 3, 4, 5})});
    m.AddRegion({"rim", RegionKind::Side, sweep_fixtures::ids({0, 0, 1, 0, 2, 0, 3, 0}, 2)});
    std::vector<NDArray> data{mt::data_array(std::vector<double>(nc, 2.0))};
    m.AddCellData("v", std::move(data));
    const CleanQuadsResult kept = clean_quads(m);
    EXPECT_EQ(kept.mNumDoublets, 0);
    EXPECT_EQ(kept.mMesh.Cells(0).NumCells(), nc);

    Mesh n = cq_with_doublet(4, 5);
    n.AddRegion({"left", RegionKind::Cell, sweep_fixtures::ids({4, 5, 6})});
    n.AddRegion({"rim", RegionKind::Side, sweep_fixtures::ids({0, 0, 13, 2, 16, 2}, 2)});
    const CleanQuadsResult r = clean_quads(n);
    EXPECT_EQ(r.mNumDoublets, 1);
    const Region& left = r.mMesh.Region(r.mMesh.FindRegion("left", RegionKind::Cell));
    EXPECT_EQ(left.NumEntries(), 2u);
    const Region& rim = r.mMesh.Region(r.mMesh.FindRegion("rim", RegionKind::Side));
    ASSERT_EQ(rim.NumEntries(), 3u);
    EXPECT_EQ(detail::read_int(rim.mEntries, 2), 12);
    EXPECT_EQ(detail::read_int(rim.mEntries, 4), 15);
    EXPECT_TRUE(check_conformity(r.mMesh).mConforming);
}

TEST(CleanQuads, BadInputThrows) {
    EXPECT_THROW(clean_quads(mt::tri_mesh()), std::invalid_argument);
    CleanQuadsOptions o;
    o.mMaxIterations = 0;
    EXPECT_THROW(clean_quads(sweep_fixtures::quad_grid(2, 2), o), std::invalid_argument);
    EXPECT_THROW(
        clean_quads(mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}}, "quad", {{0, 1, 2, 7}})),
        std::invalid_argument);
}

TEST(CleanQuads, AMoveNeverPinchesAPointOrLowersTheWorstQuad) {
    // Rough quads on a folded sheet, some inside out: found on recombined CAD
    // skins, where a badly turned quad let any move pass.
    for (std::uint32_t seed = 1; seed <= 40; ++seed) {
        std::uint32_t state = seed;
        const auto noise = [&]() {
            state = state * 1664525u + 1013904223u;
            return static_cast<double>(state >> 8) / 16777216.0 - 0.5;
        };
        const std::int64_t n = 5;
        std::vector<std::vector<double>> pts;
        const auto lift = [&](double X, double Y) {
            return std::vector<double>{X, Y, X > 2.5 ? X - 2.5 : 0.0};
        };
        for (std::int64_t j = 0; j <= n; ++j)
            for (std::int64_t i = 0; i <= n; ++i)
                pts.push_back(lift(static_cast<double>(i) + 0.7 * noise(),
                                   static_cast<double>(j) + 0.7 * noise()));
        std::map<std::array<std::int64_t, 2>, std::int64_t> middle;
        const auto between = [&](std::int64_t A, std::int64_t B) {
            const auto [it, fresh] = middle.emplace(
                std::array<std::int64_t, 2>{std::min(A, B), std::max(A, B)}, pts.size());
            if (fresh) {
                const auto a = pts[static_cast<std::size_t>(A)];
                const auto b = pts[static_cast<std::size_t>(B)];
                pts.push_back({0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])});
            }
            return it->second;
        };
        std::vector<std::vector<std::int64_t>> rows;
        const auto split = [&](std::int64_t A, std::int64_t B, std::int64_t C) {
            std::vector<double> m(3, 0.0);
            for (const std::int64_t p : {A, B, C})
                for (std::size_t d = 0; d < 3; ++d)
                    m[d] += pts[static_cast<std::size_t>(p)][d] / 3.0;
            const std::int64_t ab = between(A, B);
            const std::int64_t bc = between(B, C);
            const std::int64_t ca = between(C, A);
            const auto c = static_cast<std::int64_t>(pts.size());
            pts.push_back(m);
            rows.push_back({A, ab, c, ca});
            rows.push_back({B, bc, c, ab});
            rows.push_back({C, ca, c, bc});
        };
        for (std::int64_t j = 0; j < n; ++j)
            for (std::int64_t i = 0; i < n; ++i) {
                const std::int64_t a = j * (n + 1) + i;
                split(a, a + 1, a + n + 2);
                split(a, a + n + 2, a + n + 1);
            }
        const CleanQuadsResult r = clean_quads(mt::make_mesh(pts, "quad", rows));
        EXPECT_GT(r.mNumCollapsed + r.mNumSwapped + r.mNumOpened, 0) << seed;
        EXPECT_GE(r.mMinQualityAfter, std::min(r.mMinQualityBefore, 0.2)) << seed;
        // Two quads with the same two edges at a point, inside the sheet.
        std::map<std::int64_t, std::vector<std::array<std::int64_t, 2>>> arms;
        const NDArray& conn = r.mMesh.Cells(0).Conn();
        for (std::size_t c = 0; c < r.mMesh.Cells(0).NumCells(); ++c)
            for (std::size_t i = 0; i < 4; ++i) {
                const std::int64_t x = detail::read_int(conn, 4 * c + (i + 1) % 4);
                const std::int64_t y = detail::read_int(conn, 4 * c + (i + 3) % 4);
                arms[detail::read_int(conn, 4 * c + i)].push_back({std::min(x, y), std::max(x, y)});
            }
        for (const auto& [p, at] : arms)
            EXPECT_FALSE(at.size() == 2 && at[0] == at[1]) << seed << ": point " << p;
    }
}
