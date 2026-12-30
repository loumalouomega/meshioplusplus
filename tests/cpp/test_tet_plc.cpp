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
// Tetrahedra that keep a surface's triangles (detail/tet_plc.hpp), and the
// mesher built on them (detail/tet_native.hpp).

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"
#include "../../src/cpp/src/detail/fem_kernels.hpp"
#include "../../src/cpp/src/detail/predicates.hpp"
#include "../../src/cpp/src/detail/tet_native.hpp"
#include "../../src/cpp/src/detail/tet_plc.hpp"

namespace {

using meshioplusplus::detail::orient3d;
using meshioplusplus::detail::tet_native_mesh;
using meshioplusplus::detail::tet_volume6;
using meshioplusplus::detail::TetNativeOptions;
using meshioplusplus::detail::TetNativeResult;
using meshioplusplus::detail::TetPlc;
using meshioplusplus::detail::Vec3;
using Triangle = std::array<std::int64_t, 3>;

struct PlcSurface {
    std::vector<Vec3> mPoints;
    std::vector<Triangle> mTriangles;

    std::int64_t Point(double X, double Y, double Z) {
        mPoints.push_back({X, Y, Z});
        return static_cast<std::int64_t>(mPoints.size()) - 1;
    }
    double Volume() const {
        double v = 0.0;
        for (const Triangle& t : mTriangles)
            v += tet_volume6({0.0, 0.0, 0.0}, mPoints[static_cast<std::size_t>(t[0])],
                             mPoints[static_cast<std::size_t>(t[1])],
                             mPoints[static_cast<std::size_t>(t[2])]) /
                 6.0;
        return v;
    }
};

/// A box whose sides are n by n squares, each cut along the diagonal that a bit
/// of a fixed pattern names.
void plc_add_box(PlcSurface& rS, const Vec3& rLo, const Vec3& rHi, int N, std::uint32_t Pattern) {
    std::map<std::array<int, 3>, std::int64_t> known;
    const auto at = [&](std::array<int, 3> k) {
        const auto [it, fresh] = known.emplace(k, 0);
        if (fresh)
            it->second = rS.Point(rLo[0] + (rHi[0] - rLo[0]) * k[0] / N,
                                  rLo[1] + (rHi[1] - rLo[1]) * k[1] / N,
                                  rLo[2] + (rHi[2] - rLo[2]) * k[2] / N);
        return it->second;
    };
    std::uint32_t bits = Pattern;
    for (std::size_t axis = 0; axis < 3; ++axis)
        for (const int side : {0, N})
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j) {
                    const auto p = [&](int U, int V) {
                        std::array<int, 3> k{};
                        k[axis] = side;
                        k[(axis + 1) % 3] = U;
                        k[(axis + 2) % 3] = V;
                        return at(k);
                    };
                    std::array<std::int64_t, 4> q{p(i, j), p(i + 1, j), p(i + 1, j + 1),
                                                  p(i, j + 1)};
                    if (side == 0)
                        std::swap(q[1], q[3]);
                    bits = bits * 1664525U + 1013904223U;
                    if (Pattern != 0 && (bits >> 16 & 1U) != 0U)
                        std::rotate(q.begin(), q.begin() + 1, q.end());
                    rS.mTriangles.push_back({q[0], q[1], q[2]});
                    rS.mTriangles.push_back({q[0], q[2], q[3]});
                }
}

/// Schönhardt's polyhedron: a triangular prism twisted by 30 degrees, its
/// sides' diagonals bent in. No tetrahedra on its six vertices alone fill it.
PlcSurface plc_schoenhardt() {
    PlcSurface s;
    for (int k = 0; k < 3; ++k) {
        const double a = 2.0 * 3.14159265358979323846 * k / 3.0;
        s.Point(std::cos(a), std::sin(a), 0.0);
    }
    for (int k = 0; k < 3; ++k) {
        const double a = 2.0 * 3.14159265358979323846 * k / 3.0 + 3.14159265358979323846 / 6.0;
        s.Point(std::cos(a), std::sin(a), 1.0);
    }
    s.mTriangles = {{0, 2, 1}, {3, 4, 5}};
    for (std::int64_t k = 0; k < 3; ++k) {
        const std::int64_t n = (k + 1) % 3;
        // The longer diagonal, which bends the side in.
        s.mTriangles.push_back({k, n, n + 3});
        s.mTriangles.push_back({k, n + 3, k + 3});
    }
    return s;
}

Triangle plc_key(Triangle T) {
    std::sort(T.begin(), T.end());
    return T;
}

/// Positive cells that fill the surface's volume, their free facets exactly
/// the triangles given.
void plc_expect_fills(const PlcSurface& rS, const TetPlc::Result& rR) {
    ASSERT_GE(rR.mPoints.size(), rS.mPoints.size());
    for (std::size_t i = 0; i < rS.mPoints.size(); ++i)
        EXPECT_EQ(rR.mPoints[i], rS.mPoints[i]) << i;
    double volume = 0.0;
    std::map<Triangle, int> uses;
    for (const auto& t : rR.mTets) {
        const auto x = [&](std::size_t K) -> const Vec3& {
            return rR.mPoints[static_cast<std::size_t>(t[K])];
        };
        EXPECT_LT(orient3d(x(0).data(), x(1).data(), x(2).data(), x(3).data()), 0.0);
        volume += tet_volume6(x(0), x(1), x(2), x(3)) / 6.0;
        for (std::size_t skip = 0; skip < 4; ++skip) {
            Triangle f{};
            for (std::size_t k = 0, j = 0; k < 4; ++k)
                if (k != skip)
                    f[j++] = t[k];
            ++uses[plc_key(f)];
        }
    }
    EXPECT_NEAR(volume, rS.Volume(), 1e-9 * std::fabs(rS.Volume()));
    std::vector<Triangle> got, want;
    for (const auto& [key, n] : uses) {
        EXPECT_LE(n, 2);
        if (n == 1)
            got.push_back(key);
    }
    for (const Triangle& t : rS.mTriangles)
        want.push_back(plc_key(t));
    std::sort(want.begin(), want.end());
    EXPECT_EQ(got, want);
}

TetPlc::Result plc_mesh(const PlcSurface& rS, TetPlc::Counts* pCounts = nullptr) {
    TetPlc plc;
    plc.Build(rS.mPoints, rS.mTriangles);
    plc.Finish();
    if (pCounts != nullptr)
        *pCounts = plc.GetCounts();
    return plc.Take();
}

/// The message of the refusal, or nothing.
std::string plc_refusal(const PlcSurface& rS) {
    try {
        (void)plc_mesh(rS);
    } catch (const std::runtime_error& rErr) {
        return rErr.what();
    }
    return {};
}

}  // namespace

TEST(TetPlc, SchoenhardtsPolyhedronNeedsAPointInside) {
    const PlcSurface s = plc_schoenhardt();
    ASSERT_GT(s.Volume(), 0.0);
    TetPlc::Counts counts;
    const TetPlc::Result r = plc_mesh(s, &counts);
    plc_expect_fills(s, r);
    EXPECT_EQ(counts.mPointsLeft, 0);
    EXPECT_GT(r.mPoints.size(), s.mPoints.size());
}

TEST(TetPlc, FlatSidesKeepTheirDiagonals) {
    // Every square's corners lie on one circle, and every box's on one sphere:
    // the diagonals are ties, and must come out as they are.
    for (const std::uint32_t pattern : {0U, 1U, 2U, 3U, 4U, 5U}) {
        PlcSurface s;
        plc_add_box(s, {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, 5, pattern);
        TetPlc::Counts counts;
        plc_expect_fills(s, plc_mesh(s, &counts));
        EXPECT_EQ(counts.mPointsLeft, 0) << pattern;
    }
}

TEST(TetPlc, ThinPlatesKeepTheirNeedles) {
    PlcSurface s;
    plc_add_box(s, {0.0, 0.0, 0.0}, {10.0, 7.0, 0.01}, 6, 7U);
    TetPlc::Counts counts;
    plc_expect_fills(s, plc_mesh(s, &counts));
    EXPECT_EQ(counts.mPointsLeft, 0);
}

TEST(TetPlc, FlatSidesThatAreFlatToRoundingOnly) {
    // Turned, a side's points are off its plane by an ulp or so: no cell may
    // come of that, and no edge may be lost in it.
    for (const std::uint32_t pattern : {1U, 6U, 9U}) {
        PlcSurface s;
        plc_add_box(s, {0.0, 0.0, 0.0}, {1.0, 1.3, 0.7}, 5, pattern);
        const double a = 0.3 + pattern, b = 1.1;
        for (Vec3& r_x : s.mPoints) {
            const double x = std::cos(a) * r_x[0] - std::sin(a) * r_x[1];
            const double y = std::sin(a) * r_x[0] + std::cos(a) * r_x[1];
            r_x = {x, std::cos(b) * y - std::sin(b) * r_x[2],
                   std::sin(b) * y + std::cos(b) * r_x[2]};
        }
        TetPlc::Counts counts;
        plc_expect_fills(s, plc_mesh(s, &counts));
        EXPECT_EQ(counts.mPointsLeft, 0) << pattern;
    }
}

TEST(TetPlc, ManyNeedlesThroughOneAnothersCells) {
    // Fans of needles about the poles of a star-shaped body: most of their edges
    // are far from Delaunay, and the triangles between them too.
    const std::int64_t n = 60;
    PlcSurface s;
    const std::int64_t top = s.Point(0.0, 0.0, 0.31), bottom = s.Point(0.0, 0.0, -0.29);
    for (std::int64_t k = 0; k < n; ++k) {
        const double a = 2.0 * 3.14159265358979323846 * static_cast<double>(k) / n;
        const double r = k % 2 == 0 ? 1.0 : 0.35;
        s.Point(r * std::cos(a), r * std::sin(a), 0.02 * static_cast<double>(k % 3));
    }
    for (std::int64_t k = 0; k < n; ++k) {
        const std::int64_t p = 2 + k, q = 2 + (k + 1) % n;
        s.mTriangles.push_back({top, p, q});
        s.mTriangles.push_back({bottom, q, p});
    }
    TetPlc::Counts counts;
    plc_expect_fills(s, plc_mesh(s, &counts));
    EXPECT_GT(counts.mMissingEdges, 0);
    EXPECT_EQ(counts.mPointsLeft, 0);
}

TEST(TetPlc, LongEdgesInOneAnothersWayGetPointsAtCommonLevels) {
    // A tube whose lower rim has many more points than the upper one, and is slanted:
    // two walls of needles. Split where they are cut, their edges go on cutting one
    // another; with 500 and 100 points 56,000 more do not recover them.
    const std::int64_t below = 400, above = 60;
    PlcSurface s;
    const auto rim = [&](std::int64_t N, double R, double Z, double Slant) {
        const std::int64_t first = static_cast<std::int64_t>(s.mPoints.size());
        for (std::int64_t k = 0; k < N; ++k) {
            const double a =
                2.0 * 3.14159265358979323846 * static_cast<double>(k) / static_cast<double>(N);
            s.Point(R * std::cos(a), R * std::sin(a), Z + Slant * std::cos(a));
        }
        return first;
    };
    // Between two rims, the first below or outside as seen from the side it faces.
    const auto strip = [&](std::int64_t A, std::int64_t NA, std::int64_t B, std::int64_t NB,
                           bool Turn) {
        for (std::int64_t i = 0, j = 0; i < NA || j < NB;) {
            Triangle t{A + i % NA, A + (i + 1) % NA, B + j % NB};
            if (j >= NB || (i < NA && (i + 1) * NB <= (j + 1) * NA)) {
                ++i;
            } else {
                t = {A + i % NA, B + (j + 1) % NB, B + j % NB};
                ++j;
            }
            if (Turn)
                std::swap(t[1], t[2]);
            s.mTriangles.push_back(t);
        }
    };
    const std::int64_t ob = rim(below, 1.0, 0.0, 1.0), ot = rim(above, 1.0, 70.0, 0.0);
    const std::int64_t ib = rim(below, 0.6, 0.0, 0.6), it = rim(above, 0.6, 70.0, 0.0);
    strip(ob, below, ot, above, false);
    strip(ib, below, it, above, true);
    strip(ob, below, ib, below, true);
    strip(ot, above, it, above, false);
    TetPlc plc;
    plc.Build(s.mPoints, s.mTriangles);
    const TetPlc::Counts counts = plc.GetCounts();
    EXPECT_GT(counts.mLevelPoints, 1000);
    EXPECT_LT(counts.mEdgePoints, 15000);
    double volume = 0.0;
    const TetPlc::Result cells = plc.Take();
    for (const auto& t : cells.mTets) {
        const auto x = [&](std::size_t K) -> const Vec3& {
            return cells.mPoints[static_cast<std::size_t>(t[K])];
        };
        volume += tet_volume6(x(0), x(1), x(2), x(3)) / 6.0;
    }
    EXPECT_NEAR(volume, s.Volume(), 1e-9 * s.Volume());
}

TEST(TetPlc, TrianglesOutOfReachGetPointsOfTheirOwn) {
    // A thin toothed plate, its rims turned against each other and its caps
    // fanned from their centres: the holes of some triangles cannot be filled.
    const std::int64_t n = 40;
    PlcSurface s;
    (void)s.Point(0.0, 0.0, 0.0);
    (void)s.Point(0.0, 0.0, 0.05);
    for (std::int64_t side = 0; side < 2; ++side)
        for (std::int64_t k = 0; k < n; ++k) {
            const double a = 2.0 * 3.14159265358979323846 * static_cast<double>(k) / n +
                             0.9 * static_cast<double>(side);
            const double r = k % 2 == 0 ? 1.0 : 0.9;
            s.Point(r * std::cos(a), r * std::sin(a), 0.05 * static_cast<double>(side));
        }
    for (std::int64_t k = 0; k < n; ++k) {
        const std::int64_t p = 2 + k, q = 2 + (k + 1) % n;
        s.mTriangles.push_back({0, q, p});
        s.mTriangles.push_back({1, p + n, q + n});
        s.mTriangles.push_back({p, q, q + n});
        s.mTriangles.push_back({p, q + n, p + n});
    }
    TetPlc::Counts counts;
    plc_expect_fills(s, plc_mesh(s, &counts));
    EXPECT_GT(counts.mTrianglePoints, 0) << "the shape no longer reaches that code";
    EXPECT_EQ(counts.mPointsLeft, 0);
}

TEST(TetPlc, PointsPutInsideStepAsideOfTheTrianglesTheyLandOn) {
    // Boxes united and cut on a grid: with so many planes alike, a point put
    // inside for one triangle lies exactly on another that is still to come.
    const int points[][3] = {{0, 0, 0}, {0, 0, 2}, {0, 3, 3}, {0, 3, 7}, {0, 8, 0}, {0, 8, 2},
                             {0, 7, 3}, {2, 4, 2}, {2, 4, 3}, {2, 7, 2}, {2, 7, 3}, {0, 7, 7},
                             {8, 0, 0}, {8, 0, 2}, {6, 3, 3}, {6, 3, 7}, {7, 4, 1}, {8, 4, 1},
                             {6, 4, 2}, {6, 4, 3}, {7, 4, 2}, {8, 4, 2}, {8, 8, 0}, {7, 8, 1},
                             {8, 8, 1}, {6, 6, 2}, {6, 7, 2}, {7, 8, 2}, {6, 7, 7}};
    const std::int64_t triangles[][3] = {
        {2, 8, 14},   {2, 14, 3},   {2, 6, 10},   {2, 10, 8},   {8, 10, 7},   {7, 18, 8},
        {9, 7, 10},   {26, 9, 10},  {2, 11, 6},   {2, 3, 11},   {3, 15, 11},  {6, 28, 10},
        {6, 11, 28},  {14, 8, 19},  {3, 14, 15},  {14, 19, 15}, {18, 19, 8},  {18, 25, 19},
        {11, 15, 28}, {28, 26, 10}, {15, 19, 25}, {15, 25, 28}, {28, 25, 26}, {0, 1, 5},
        {0, 12, 1},   {0, 4, 12},   {1, 18, 7},   {0, 5, 4},    {1, 7, 5},    {5, 7, 9},
        {4, 5, 23},   {5, 9, 26},   {1, 12, 13},  {1, 13, 18},  {12, 17, 13}, {13, 17, 21},
        {13, 20, 18}, {13, 21, 20}, {4, 22, 12},  {5, 27, 23},  {4, 23, 22},  {5, 26, 27},
        {12, 22, 17}, {20, 25, 18}, {17, 22, 24}, {22, 23, 24}, {20, 27, 25}, {27, 26, 25},
        {16, 20, 21}, {16, 21, 17}, {16, 17, 23}, {16, 23, 20}, {20, 23, 27}, {17, 24, 23}};
    PlcSurface s;
    for (const auto& p : points)
        s.Point(p[0], p[1], p[2]);
    for (const auto& t : triangles)
        s.mTriangles.push_back({t[0], t[1], t[2]});
    TetPlc::Counts counts;
    plc_expect_fills(s, plc_mesh(s, &counts));
    EXPECT_GT(counts.mPointsAside, 0) << "the shape no longer reaches that code";
    EXPECT_EQ(counts.mPointsLeft, 0);
}

TEST(TetPlc, TheSameSurfaceGivesTheSameCells) {
    PlcSurface s;
    plc_add_box(s, {0.0, 0.0, 0.0}, {1.0, 2.0, 3.0}, 4, 11U);
    const TetPlc::Result a = plc_mesh(s), b = plc_mesh(s);
    EXPECT_EQ(a.mPoints, b.mPoints);
    EXPECT_EQ(a.mTets, b.mTets);
}

TEST(TetPlc, ComponentsLieBetweenTheWalls) {
    PlcSurface s;
    plc_add_box(s, {0.0, 0.0, 0.0}, {3.0, 3.0, 3.0}, 3, 1U);
    const std::size_t outer = s.mTriangles.size();
    plc_add_box(s, {1.1, 1.1, 1.1}, {1.9, 1.9, 1.9}, 2, 2U);
    TetPlc plc;
    plc.Build(s.mPoints, s.mTriangles);
    EXPECT_EQ(plc.NumComponents(), 3);
    const std::int32_t between = plc.Sides(0)[1], inside = plc.Sides(outer)[1];
    EXPECT_NE(between, inside);
    for (std::size_t t = 0; t < s.mTriangles.size(); ++t) {
        EXPECT_EQ(plc.Sides(t)[0], t < outer ? 0 : between) << t;
        EXPECT_EQ(plc.Sides(t)[1], t < outer ? between : inside) << t;
    }
}

TEST(TetPlc, FaultySurfacesAreRefusedByName) {
    // Two boxes through each other.
    PlcSurface crossing;
    plc_add_box(crossing, {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, 1, 0U);
    plc_add_box(crossing, {0.5, 0.25, 0.25}, {1.5, 0.75, 0.75}, 1, 0U);
    EXPECT_NE(plc_refusal(crossing).find("triangle"), std::string::npos) << plc_refusal(crossing);
    // A corner of one in a side of the other.
    PlcSurface touching;
    plc_add_box(touching, {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, 1, 0U);
    const std::int64_t a = touching.Point(1.0, 0.25, 0.4), b = touching.Point(2.0, 0.2, 0.2),
                       c = touching.Point(2.0, 0.8, 0.2), d = touching.Point(2.0, 0.2, 0.8);
    for (const Triangle& t :
         {Triangle{a, c, b}, Triangle{a, d, c}, Triangle{a, b, d}, Triangle{b, c, d}})
        touching.mTriangles.push_back(t);
    EXPECT_NE(plc_refusal(touching).find("a point of the surface lies on triangle"),
              std::string::npos)
        << plc_refusal(touching);
    PlcSurface flat;
    flat.mPoints = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 1, 0}};
    flat.mTriangles = {{0, 1, 2}, {1, 3, 2}};
    EXPECT_NE(plc_refusal(flat).find("volume"), std::string::npos);
}

TEST(TetNative, InteriorPointsKeepClearAndGrade) {
    PlcSurface s;
    plc_add_box(s, {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, 8, 0U);
    TetNativeOptions options;
    const TetNativeResult graded = tet_native_mesh(s.mPoints, s.mTriangles, options);
    plc_expect_fills(s, graded.mCells);
    EXPECT_GT(graded.mCounts.mInteriorPoints, 0);
    options.mGrading = 0.0;
    const TetNativeResult even = tet_native_mesh(s.mPoints, s.mTriangles, options);
    plc_expect_fills(s, even.mCells);
    EXPECT_GT(even.mCells.mTets.size(), graded.mCells.mTets.size());
    options.mMaxCells = 10;
    EXPECT_THROW((void)tet_native_mesh(s.mPoints, s.mTriangles, options), std::length_error);
}

TEST(TetNative, PointsNoTriangleUsesStayOut) {
    PlcSurface s;
    (void)s.Point(0.5, 0.5, 0.5);  // inside
    (void)s.Point(9.0, 0.0, 0.0);
    plc_add_box(s, {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, 2, 3U);
    const TetNativeResult r = tet_native_mesh(s.mPoints, s.mTriangles, {});
    plc_expect_fills(s, r.mCells);
    for (const auto& t : r.mCells.mTets)
        for (const std::int64_t v : t)
            EXPECT_GE(v, 2);
}
