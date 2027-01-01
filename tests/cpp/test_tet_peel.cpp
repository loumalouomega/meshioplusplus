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
// The caps put on a surface's awkward triangles before the rest is meshed
// (src/cpp/src/detail/tet_peel.*): dents over thin gaps, ladders on needles whose
// corners are almost in line, and what the native mesher makes of them.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <utility>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/src/detail/fem_kernels.hpp"
#include "../../src/cpp/src/detail/predicates.hpp"
#include "../../src/cpp/src/detail/tet_native.hpp"
#include "../../src/cpp/src/detail/tet_peel.hpp"
#include "meshioplusplus/detail/geometry.hpp"

namespace {

namespace d = meshioplusplus::detail;

using PelTri = std::array<std::int64_t, 3>;

struct PelSurface {
    std::vector<d::Vec3> mPoints;
    std::vector<PelTri> mTriangles;  // normals to the outside
};

const d::Vec3& pel_at(const std::vector<d::Vec3>& rX, std::int64_t V) {
    return rX[static_cast<std::size_t>(V)];
}

double pel_inside(const std::vector<d::Vec3>& rX, const std::vector<PelTri>& rTriangles) {
    double sum = 0.0;
    for (const PelTri& t : rTriangles)
        sum += d::triple_product(pel_at(rX, t[0]), pel_at(rX, t[1]), pel_at(rX, t[2]));
    return sum / 6.0;
}

// A box of 1 by 1 by `Height`, two triangles on each side.
PelSurface pel_box(double Height) {
    PelSurface s;
    for (int c = 0; c < 8; ++c)
        s.mPoints.push_back({1.0 * (c & 1), 1.0 * (c >> 1 & 1), Height * (c >> 2 & 1)});
    for (const auto& q : {std::array<std::int64_t, 4>{0, 2, 3, 1},
                          {4, 5, 7, 6},
                          {0, 1, 5, 4},
                          {2, 6, 7, 3},
                          {0, 4, 6, 2},
                          {1, 3, 7, 5}}) {
        s.mTriangles.push_back({q[0], q[1], q[2]});
        s.mTriangles.push_back({q[0], q[2], q[3]});
    }
    return s;
}

// A pyramid with a point beside the diagonal of its flat side: the last triangle is
// a needle on the diagonal and that point.
PelSurface pel_needle(double Off) {
    PelSurface s;
    s.mPoints = {{0, 0, 0}, {1, 0, 0}, {0.5, -1, 0}, {0.5, 1, 0}, {0.5, 0, -1}, {0.4, Off, 0}};
    s.mTriangles = {{0, 2, 1}, {0, 5, 3}, {5, 1, 3}, {2, 0, 4},
                    {1, 2, 4}, {3, 1, 4}, {0, 3, 4}, {0, 1, 5}};
    return s;
}

// The caps are positive and, with what is left, as large as the whole; what is left
// is closed and does not cross itself. Returns the least angle of the caps.
double pel_check(const PelSurface& rS, const d::TetPeel& rP) {
    double least = 180.0, volume = pel_inside(rP.mPoints, rP.mTriangles);
    for (const auto& t : rP.mCaps) {
        const d::Vec3 &a = pel_at(rP.mPoints, t[0]), &b = pel_at(rP.mPoints, t[1]),
                      &c = pel_at(rP.mPoints, t[2]), &e = pel_at(rP.mPoints, t[3]);
        EXPECT_LT(d::orient3d(a.data(), b.data(), c.data(), e.data()), 0.0);
        volume += d::tet_volume6(a, b, c, e) / 6.0;
        least = std::min(least, d::tet_min_dihedral(a, b, c, e));
    }
    EXPECT_NEAR(volume, pel_inside(rS.mPoints, rS.mTriangles), 1e-12);
    std::map<std::pair<std::int64_t, std::int64_t>, int> edges;
    for (const PelTri& t : rP.mTriangles)
        for (std::size_t k = 0; k < 3; ++k)
            ++edges[{t[k], t[(k + 1) % 3]}];
    for (const auto& [edge, n] : edges) {
        EXPECT_EQ(n, 1);
        EXPECT_EQ(edges.count({edge.second, edge.first}), 1u);
    }
    EXPECT_TRUE(d::tet_crossings(rP.mPoints, rP.mTriangles, 0).empty());
    EXPECT_EQ(rP.mSource.size(), rP.mTriangles.size());
    EXPECT_EQ(rP.mCapOf.size(), rP.mCaps.size());
    return least;
}

TEST(TetPeel, ALowGapGetsDents) {
    // The gap is three times the least height of a tetrahedron on a large triangle.
    const PelSurface s = pel_box(0.0155);
    std::vector<std::uint8_t> wanted(s.mTriangles.size(), 0);
    wanted[0] = 1;
    d::TetPeel p;
    ASSERT_TRUE(d::tet_peel(s.mPoints, s.mTriangles, wanted, {8.0, 2.2, 0.03, 20.0}, p));
    EXPECT_GT(pel_check(s, p), 1.0);
    EXPECT_GE(p.mCaps.size(), 1u);
    EXPECT_TRUE(
        std::all_of(p.mCapOf.begin(), p.mCapOf.end(), [](std::int64_t Of) { return Of == 0; }));
    // The triangle is gone, the others are as they were.
    EXPECT_EQ(std::count(p.mSource.begin(), p.mSource.end(), 0), 0);
    for (std::size_t t = 0; t < p.mTriangles.size(); ++t)
        if (p.mSource[t] >= 0) {
            EXPECT_EQ(p.mTriangles[t], s.mTriangles[static_cast<std::size_t>(p.mSource[t])]);
        }
    // A gap there is not room in gets one flat cap, and that not in the way.
    ASSERT_TRUE(d::tet_peel(s.mPoints, s.mTriangles, wanted, {8.0, 4.0, 0.03, 20.0}, p));
    EXPECT_LT(pel_check(s, p), 0.1);
}

TEST(TetPeel, ThereIsNothingToDoWhereThereIsRoom) {
    const PelSurface s = pel_box(1.0);
    d::TetPeel p;
    const std::vector<std::uint8_t> all(s.mTriangles.size(), 1), none(s.mTriangles.size(), 0);
    EXPECT_FALSE(d::tet_peel(s.mPoints, s.mTriangles, all, {}, p));
    const PelSurface low = pel_box(0.0155);
    EXPECT_FALSE(d::tet_peel(low.mPoints, low.mTriangles, none, {}, p));
}

TEST(TetPeel, ANeedleGetsALadder) {
    for (const double off : {1e-6, 1e-9, 1e-12}) {
        const PelSurface s = pel_needle(off);
        std::vector<std::uint8_t> wanted(s.mTriangles.size(), 0);
        wanted.back() = 1;
        d::TetPeel p;
        ASSERT_TRUE(d::tet_peel(s.mPoints, s.mTriangles, wanted, {}, p)) << off;
        EXPECT_GT(pel_check(s, p), 0.7) << off;
        EXPECT_GT(p.mCaps.size(), 20u) << off;
        // No triangle that is left is anywhere near as thin.
        for (const PelTri& t : p.mTriangles)
            EXPECT_GT(d::vec3_norm_sq(d::vec3_cross(
                          d::vec3_sub(pel_at(p.mPoints, t[1]), pel_at(p.mPoints, t[0])),
                          d::vec3_sub(pel_at(p.mPoints, t[2]), pel_at(p.mPoints, t[0])))),
                      1e-8);
    }
}

TEST(TetPeel, ANeedleKeepsNoFlatCell) {
    const PelSurface s = pel_needle(1e-11);
    const auto r = d::tet_native_mesh(s.mPoints, s.mTriangles, {});
    const auto flat = d::tet_flat_cells(r.mCells.mPoints, r.mCells.mTets, r.mCells.mComponent,
                                        r.mCells.mTriangles);
    EXPECT_EQ(std::count(flat.begin(), flat.end(), std::uint8_t{1}), 0);
    double volume = 0.0;
    for (const auto& t : r.mCells.mTets)
        volume += d::tet_volume6(pel_at(r.mCells.mPoints, t[0]), pel_at(r.mCells.mPoints, t[1]),
                                 pel_at(r.mCells.mPoints, t[2]), pel_at(r.mCells.mPoints, t[3])) /
                  6.0;
    EXPECT_NEAR(volume, pel_inside(s.mPoints, s.mTriangles), 1e-12);
}

}  // namespace
