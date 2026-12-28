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
// Unit tests for detail/geometry_utils.hpp -- GeometryUtils, the triangle
// measures that replaced hand-written copies across the operations.

// System includes
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/src/detail/fem_kernels.hpp"
#include "../../src/cpp/src/detail/geometry_utils.hpp"

using meshioplusplus::detail::GeometryUtils;
using meshioplusplus::detail::Vec3;

namespace {

std::uint64_t bits(double X) {
    return std::bit_cast<std::uint64_t>(X);
}

std::vector<std::array<Vec3, 3>> sample_triangles() {
    std::mt19937_64 rng(42);
    std::uniform_real_distribution<double> u(-10.0, 10.0);
    std::vector<std::array<Vec3, 3>> out;
    for (int i = 0; i < 100; ++i)
        out.push_back({Vec3{u(rng), u(rng), u(rng)}, Vec3{u(rng), u(rng), u(rng)},
                       Vec3{u(rng), u(rng), u(rng)}});
    // Degenerate: collinear and coincident corners.
    out.push_back({Vec3{0, 0, 0}, Vec3{1, 1, 1}, Vec3{2, 2, 2}});
    out.push_back({Vec3{1, 2, 3}, Vec3{1, 2, 3}, Vec3{1, 2, 3}});
    return out;
}

}  // namespace

TEST(GeometryUtils, TriangleKnownValues) {
    const Vec3 a{0, 0, 0}, b{2, 0, 0}, c{0, 3, 0};
    EXPECT_EQ(GeometryUtils::TriangleNormal(a, b, c), (Vec3{0.0, 0.0, 6.0}));
    EXPECT_EQ(GeometryUtils::TriangleNormal(a, c, b), (Vec3{0.0, 0.0, -6.0}));
    EXPECT_DOUBLE_EQ(GeometryUtils::TriangleTwiceArea(a, b, c), 6.0);
    EXPECT_DOUBLE_EQ(GeometryUtils::TriangleArea(a, b, c), 3.0);
    EXPECT_EQ(GeometryUtils::TriangleArea(a, a, c), 0.0);
}

TEST(GeometryUtils, TriangleAnglesDegSumTo180) {
    const auto ang = GeometryUtils::TriangleAnglesDeg(Vec3{0, 0, 0}, Vec3{1, 0, 0}, Vec3{0, 1, 0});
    EXPECT_NEAR(ang[0], 90.0, 1e-12);
    EXPECT_NEAR(ang[1], 45.0, 1e-12);
    EXPECT_NEAR(ang[2], 45.0, 1e-12);
    for (const auto& t : sample_triangles()) {
        const auto a = GeometryUtils::TriangleAnglesDeg(t[0], t[1], t[2]);
        if (GeometryUtils::TriangleTwiceArea(t[0], t[1], t[2]) > 1e-6) {
            EXPECT_NEAR(a[0] + a[1] + a[2], 180.0, 1e-9);
        }
    }
}

TEST(GeometryUtils, MatchesTheHandWrittenCopiesBitForBit) {
    for (const auto& t : sample_triangles()) {
        const Vec3 &a = t[0], &b = t[1], &c = t[2];
        // The copy every replaced site wrote out.
        const Vec3 u{b[0] - a[0], b[1] - a[1], b[2] - a[2]};
        const Vec3 v{c[0] - a[0], c[1] - a[1], c[2] - a[2]};
        const Vec3 n{u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2],
                     u[0] * v[1] - u[1] * v[0]};
        const double twice = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        const Vec3 got = GeometryUtils::TriangleNormal(a, b, c);
        for (std::size_t k = 0; k < 3; ++k)
            EXPECT_EQ(bits(got[k]), bits(n[k]));
        EXPECT_EQ(bits(GeometryUtils::TriangleTwiceArea(a, b, c)), bits(twice));
        EXPECT_EQ(bits(GeometryUtils::TriangleArea(a, b, c)), bits(0.5 * twice));
        // The flat-triple overloads agree with the Vec3 ones.
        const Vec3 gp = GeometryUtils::TriangleNormal(a.data(), b.data(), c.data());
        for (std::size_t k = 0; k < 3; ++k)
            EXPECT_EQ(bits(gp[k]), bits(n[k]));
        EXPECT_EQ(bits(GeometryUtils::TriangleArea(a.data(), b.data(), c.data())),
                  bits(0.5 * twice));
        EXPECT_EQ(bits(GeometryUtils::TriangleTwiceArea(a.data(), b.data(), c.data())),
                  bits(twice));
    }
}

TEST(GeometryUtils, SignedTwiceArea2D) {
    EXPECT_DOUBLE_EQ(GeometryUtils::SignedTwiceArea2D(0, 0, 1, 0, 0, 1), 1.0);
    EXPECT_DOUBLE_EQ(GeometryUtils::SignedTwiceArea2D(0, 0, 0, 1, 1, 0), -1.0);
    EXPECT_EQ(GeometryUtils::SignedTwiceArea2D(0, 0, 1, 1, 2, 2), 0.0);
    std::mt19937_64 rng(3);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    for (int i = 0; i < 200; ++i) {
        const double u0 = u(rng), v0 = u(rng), u1 = u(rng), v1 = u(rng), u2 = u(rng), v2 = u(rng);
        const double copy = (u1 - u0) * (v2 - v0) - (u2 - u0) * (v1 - v0);
        EXPECT_EQ(bits(GeometryUtils::SignedTwiceArea2D(u0, v0, u1, v1, u2, v2)), bits(copy));
    }
}

TEST(GeometryUtils, PointInPolygon2D) {
    // A unit square with a square hole: the two loops combine by XOR.
    const std::vector<double> ou{0, 1, 1, 0}, ov{0, 0, 1, 1};
    const std::vector<double> iu{0.25, 0.75, 0.75, 0.25}, iv{0.25, 0.25, 0.75, 0.75};
    EXPECT_TRUE(GeometryUtils::PointInPolygon2D(ou, ov, 0.1, 0.1));
    EXPECT_FALSE(GeometryUtils::PointInPolygon2D(ou, ov, 1.1, 0.5));
    EXPECT_FALSE(GeometryUtils::PointInPolygon2D(ou, ov, 0.5, -0.1));
    const auto in_region = [&](double U, double V) {
        return GeometryUtils::PointInPolygon2D(ou, ov, U, V) !=
               GeometryUtils::PointInPolygon2D(iu, iv, U, V);
    };
    EXPECT_TRUE(in_region(0.1, 0.5));
    EXPECT_FALSE(in_region(0.5, 0.5));
    // A triangle, either winding.
    const std::vector<double> tu{0, 2, 0}, tv{0, 0, 2};
    const std::vector<double> ru{0, 0, 2}, rv{0, 2, 0};
    EXPECT_TRUE(GeometryUtils::PointInPolygon2D(tu, tv, 0.5, 0.5));
    EXPECT_TRUE(GeometryUtils::PointInPolygon2D(ru, rv, 0.5, 0.5));
    EXPECT_FALSE(GeometryUtils::PointInPolygon2D(tu, tv, 1.5, 1.5));
}

TEST(GeometryUtils, TetDihedralAnglesDegAndTriangleVertexRings) {
    // Regular tetrahedron: every dihedral angle is acos(1/3) ~= 70.528779 deg.
    const auto ang =
        GeometryUtils::TetDihedralAnglesDeg({1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1});
    const double want = std::acos(1.0 / 3.0) * (180.0 / meshioplusplus::detail::MathUtils::kPi);
    for (double a : ang)
        EXPECT_NEAR(a, want, 1e-12);
    // Degenerate tet with GuardZero=true returns 0.
    const auto deg =
        GeometryUtils::TetDihedralAnglesDeg({0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {3, 0, 0}, true);
    for (double a : deg)
        EXPECT_EQ(a, 0.0);

    const std::vector<std::array<std::size_t, 3>> tris = {{0, 1, 2}, {0, 2, 3}};
    const auto rings = GeometryUtils::TriangleVertexRings(tris, 4);
    ASSERT_EQ(rings.size(), 4u);
    EXPECT_EQ(rings[0], (std::vector<std::size_t>{1, 2, 3}));
    EXPECT_EQ(rings[1], (std::vector<std::size_t>{0, 2}));
    EXPECT_EQ(rings[2], (std::vector<std::size_t>{0, 1, 3}));
    EXPECT_EQ(rings[3], (std::vector<std::size_t>{0, 2}));
}

TEST(GeometryUtils, QuadScaledJacobianIsOneForASquareAndNegativeWhenReflex) {
    using meshioplusplus::detail::GeometryUtils;
    using meshioplusplus::detail::Vec3;
    const Vec3 square[4] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}};
    EXPECT_DOUBLE_EQ(GeometryUtils::QuadScaledJacobian(square, {0, 0, 1}), 1.0);
    const Vec3 arrow[4] = {{0, 0, 0}, {2, 1, 0}, {0, 2, 0}, {1, 1, 0}};
    EXPECT_LT(GeometryUtils::QuadScaledJacobian(arrow, {0, 0, 1}), 0.0);
    const Vec3 pinched[4] = {{0, 0, 0}, {0, 0, 0}, {1, 1, 0}, {0, 1, 0}};
    EXPECT_EQ(GeometryUtils::QuadScaledJacobian(pinched, {0, 0, 1}, -7.0), -7.0);
}

TEST(GeometryUtils, ClosedSurfaceVolumeOfACubeFollowsTheOrientationAndTheDivisionPlacement) {
    using meshioplusplus::detail::GeometryUtils;
    using meshioplusplus::detail::Vec3;
    const Vec3 p[8] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
                       {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
    const int t[12][3] = {{0, 2, 1}, {0, 3, 2}, {4, 5, 6}, {4, 6, 7}, {0, 1, 5}, {0, 5, 4},
                          {1, 2, 6}, {1, 6, 5}, {2, 3, 7}, {2, 7, 6}, {3, 0, 4}, {3, 4, 7}};
    const auto tri = [&](std::size_t i) {
        return std::array<Vec3, 3>{p[t[i][0]], p[t[i][1]], p[t[i][2]]};
    };
    const Vec3 origin{0, 0, 0}, centre{0.5, 0.5, 0.5};
    EXPECT_NEAR(GeometryUtils::ClosedSurfaceVolume(12, tri, origin, true), 1.0, 1e-14);
    EXPECT_NEAR(GeometryUtils::ClosedSurfaceVolume(12, tri, centre, false), 1.0, 1e-14);
    // Continuing a sum over two calls gives the one-loop bits.
    const double whole = GeometryUtils::ClosedSurfaceVolume(12, tri, centre, true);
    const double first = GeometryUtils::ClosedSurfaceVolume(5, tri, centre, true);
    const auto rest = [&](std::size_t i) { return tri(i + 5); };
    EXPECT_EQ(GeometryUtils::ClosedSurfaceVolume(7, rest, centre, true, first), whole);
}

TEST(GeometryUtils, TetDihedralAnglesDegDoNotDependOnTheTetrahedronsOrientation) {
    using meshioplusplus::detail::GeometryUtils;
    using meshioplusplus::detail::Vec3;
    const Vec3 a{0, 0, 0}, b{1, 0, 0}, c{0, 1, 0}, d{0, 0, 1};
    const auto upright = GeometryUtils::TetDihedralAnglesDeg(a, b, c, d);
    const auto inverted = GeometryUtils::TetDihedralAnglesDeg(a, c, b, d);
    for (std::size_t e = 0; e < 6; ++e) {
        EXPECT_GT(upright[e], 0.0);
        EXPECT_LT(upright[e], 180.0);
    }
    // Swapping two corners mirrors the cell and permutes the edges; the set of
    // angles is the same, to rounding.
    std::array<double, 6> u = upright, v = inverted;
    std::sort(u.begin(), u.end());
    std::sort(v.begin(), v.end());
    for (std::size_t e = 0; e < 6; ++e)
        EXPECT_NEAR(u[e], v[e], 1e-12);
}

// The single-angle form and the cosines are the six-angle kernels' own
// arithmetic, bit for bit: worst-cell smoothing (roadmap 5.29) relies on it to
// keep optimize_volume's digests.
TEST(GeometryUtils, TetDihedralAngleDegAndCosinesMatchTheSixAngleKernelsBitForBit) {
    namespace d = meshioplusplus::detail;
    std::mt19937_64 rng(5290);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    const auto pt = [&] { return Vec3{u(rng), u(rng), u(rng)}; };
    for (int trial = 0; trial < 2000; ++trial) {
        Vec3 p[4] = {pt(), pt(), pt(), pt()};
        if (trial % 50 == 0)
            p[3] = p[2];  // a degenerate face pair
        const auto all = GeometryUtils::TetDihedralAnglesDeg(p[0], p[1], p[2], p[3]);
        double cs[6];
        const bool ok = d::tet_dihedral_cosines(p[0], p[1], p[2], p[3], cs);
        double least = 180.0;
        for (std::size_t e = 0; e < 6; ++e) {
            EXPECT_EQ(std::bit_cast<std::uint64_t>(
                          GeometryUtils::TetDihedralAngleDeg(p[0], p[1], p[2], p[3], e)),
                      std::bit_cast<std::uint64_t>(all[e]));
            const double from_cos =
                cs[e] > 1.0 ? 0.0 : std::acos(cs[e]) * (180.0 / d::MathUtils::kPi);
            EXPECT_EQ(std::bit_cast<std::uint64_t>(from_cos), std::bit_cast<std::uint64_t>(all[e]));
            if (!(cs[e] > 1.0))
                least = std::min(least, std::acos(cs[e]) * d::kTetRadToDeg);
        }
        EXPECT_EQ(ok, trial % 50 != 0);
        const double expected = ok ? least : 0.0;
        EXPECT_EQ(std::bit_cast<std::uint64_t>(d::tet_min_dihedral(p[0], p[1], p[2], p[3])),
                  std::bit_cast<std::uint64_t>(expected));
    }
}

// What `TetApexDihedrals` tells without a square root holds of the numbers it
// stands for, on tetrahedra from round to nearly flat, whatever the apex's reach.
TEST(GeometryUtils, TetApexDihedralsVouchForTheCosinesAndTheVolume) {
    namespace d = meshioplusplus::detail;
    std::mt19937_64 rng(2315);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    const auto pt = [&](double Scale) {
        return Vec3{Scale * u(rng), Scale * u(rng), Scale * u(rng)};
    };
    int vouched = 0, above = 0;
    for (int trial = 0; trial < 40000; ++trial) {
        const std::size_t apex = static_cast<std::size_t>(trial) % 4;
        std::array<Vec3, 3> facet{pt(1.0), pt(1.0), pt(1.0)};
        const double off = std::pow(10.0, -(trial / 4) % 16);
        Vec3 x = pt(1.0);
        if (trial % 3 == 0)  // near the facet's plane, in any direction in it
            x = d::vec3_add(
                facet[0],
                d::vec3_add(d::vec3_scale(d::vec3_sub(facet[1], facet[0]), u(rng)), pt(off)));
        else if (trial % 3 == 1)  // near a corner of it
            x = d::vec3_add(facet[static_cast<std::size_t>(trial) % 7 % 3], pt(off));
        else  // far away
            x = pt(1.0 / off);
        Vec3 p[4];
        for (std::size_t c = 0, k = 0; c < 4; ++c)
            p[c] = c == apex ? x : facet[k++];
        const d::TetApexDihedrals kept(facet, apex);
        double sq[6];
        if (kept.Squares(x, sq)) {
            ++vouched;
            for (std::size_t e = 0; e < 6; ++e) {
                const double c = d::tet_dihedral_cosine(p, e);
                EXPECT_NEAR(sq[e], c * std::fabs(c), d::TetApexDihedrals::kOff);
            }
        }
        const double v = d::tet_volume6(p[0], p[1], p[2], p[3]);
        for (const double least : {0.0, v, std::nextafter(v, 1e300), 0.5 * v}) {
            const bool sure = kept.VolumeAbove(x, least);
            above += sure;
            EXPECT_TRUE(!sure || v > least);
        }
    }
    EXPECT_GT(vouched, 10000);
    EXPECT_GT(above, 10000);
}

// Told by squares or not, an angle is on the side of the bar that it is on.
TEST(GeometryUtils, TetDihedralBarAgreesWithTheAngle) {
    namespace d = meshioplusplus::detail;
    std::mt19937_64 rng(1523);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    for (int trial = 0; trial < 20000; ++trial) {
        const double flat = trial % 2 == 0 ? 1.0 : std::pow(10.0, -(trial / 2) % 12);
        const auto pt = [&] { return Vec3{u(rng), u(rng), flat * u(rng)}; };
        const Vec3 p[4] = {pt(), pt(), pt(), pt()};
        const double angle = d::tet_min_dihedral(p[0], p[1], p[2], p[3]);
        for (const double deg : {-1.0, 0.0, 2.0, 30.0, 90.0, 120.0, angle,
                                 std::nextafter(angle, 180.0), angle * (1.0 - 1e-9)}) {
            const d::TetDihedralBar bar(deg);
            EXPECT_EQ(bar.Reached(p[0], p[1], p[2], p[3]), angle >= deg);
            const double over = bar.Over(p[0], p[1], p[2], p[3]);
            EXPECT_TRUE(angle > deg ? over == angle : !(over > deg));
        }
    }
}

TEST(GeometryUtils, TriangleWeights) {
    const Vec3 a{0, 0, 0}, b{2, 0, 0}, c{0, 2, 0};
    using W = std::array<double, 3>;
    EXPECT_EQ(GeometryUtils::TriangleWeights({0.5, 1.0, 3.0}, a, b, c), (W{0.25, 0.25, 0.5}));
    EXPECT_EQ(GeometryUtils::TriangleWeights(b, a, b, c), (W{0, 1, 0}));
    EXPECT_EQ(GeometryUtils::TriangleWeights({3, 0, 0}, a, b, c)[2], 0.0);
    // No area: the nearest corner.
    EXPECT_EQ(GeometryUtils::TriangleWeights({1.5, 0, 0}, a, b, a), (W{0, 1, 0}));
}

TEST(GeometryUtils, TetCircumcentre) {
    double r2 = 0.0;
    const Vec3 o = GeometryUtils::TetCircumcentre({1, 1, 1}, {3, 1, 1}, {1, 3, 1}, {1, 1, 3}, &r2);
    EXPECT_EQ(o, (Vec3{2, 2, 2}));
    EXPECT_EQ(r2, 3.0);
}
