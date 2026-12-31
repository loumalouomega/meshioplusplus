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
// Moving all points of a patch of tetrahedra at once (src/cpp/src/detail/tet_lift.*), and
// how a dihedral angle changes with its corners (src/cpp/src/detail/fem_kernels.hpp).

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/src/detail/fem_kernels.hpp"
#include "../../src/cpp/src/detail/tet_lift.hpp"

namespace {

namespace d = meshioplusplus::detail;

const std::array<d::Vec3, 8> tlt_corners{{{0.0, 0.0, 0.0},
                                          {1.0, 0.0, 0.0},
                                          {1.0, 1.0, 0.0},
                                          {0.0, 1.0, 0.0},
                                          {0.0, 0.0, 1.0},
                                          {1.0, 0.0, 1.0},
                                          {1.0, 1.0, 1.0},
                                          {0.0, 1.0, 1.0}}};
// The cube's surface, wound with the normal inward.
const std::array<std::array<std::int64_t, 3>, 12> tlt_skin{{{0, 1, 2},
                                                            {0, 2, 3},
                                                            {4, 6, 5},
                                                            {4, 7, 6},
                                                            {0, 5, 1},
                                                            {0, 4, 5},
                                                            {1, 6, 2},
                                                            {1, 5, 6},
                                                            {2, 7, 3},
                                                            {2, 6, 7},
                                                            {3, 4, 0},
                                                            {3, 7, 4}}};

double tlt_volume(const d::TetLiftPatch& rPatch, std::size_t T) {
    const auto& r_t = rPatch.mTets[T];
    const auto at = [&](std::size_t K) { return rPatch.mPoints[static_cast<std::size_t>(r_t[K])]; };
    return d::tet_volume6(at(0), at(1), at(2), at(3));
}

double tlt_least(const d::TetLiftPatch& rPatch) {
    double least = 180.0;
    for (std::size_t t = 0; t < rPatch.mTets.size(); ++t) {
        const auto& r_t = rPatch.mTets[t];
        const auto at = [&](std::size_t K) {
            return rPatch.mPoints[static_cast<std::size_t>(r_t[K])];
        };
        if (rPatch.mCounts[t] != 0)
            least = std::min(least, d::tet_min_dihedral(at(0), at(1), at(2), at(3)));
    }
    return least;
}

// The cube around `rA`, with a tetrahedron split in four at a point next to it: two points
// that have to move together.
d::TetLiftPatch tlt_cube(const d::Vec3& rA, double Near) {
    d::TetLiftPatch out;
    out.mPoints.assign(tlt_corners.begin(), tlt_corners.end());
    out.mFree.assign(8, 0);
    out.mPoints.push_back(rA);
    out.mFree.push_back(1);
    for (const auto& r_f : tlt_skin)
        out.mTets.push_back({r_f[0], r_f[1], r_f[2], 8});
    const std::array<std::int64_t, 4> first = out.mTets.front();
    d::Vec3 inside{};
    const std::array<double, 4> weight{Near, Near, Near, 1.0 - 3.0 * Near};
    for (std::size_t k = 0; k < 4; ++k)
        inside = d::vec3_add(
            inside, d::vec3_scale(out.mPoints[static_cast<std::size_t>(first[k])], weight[k]));
    out.mPoints.push_back(inside);
    out.mFree.push_back(1);
    out.mTets.erase(out.mTets.begin());
    for (std::size_t k = 0; k < 4; ++k) {
        std::array<std::int64_t, 4> t = first;
        t[k] = 9;
        out.mTets.push_back(t);
    }
    out.mCounts.assign(out.mTets.size(), 1);
    return out;
}

TEST(TetLift, GradientIsTheChangeOfTheAngle) {
    std::mt19937_64 random(3);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    for (int k = 0; k < 200; ++k) {
        std::array<d::Vec3, 4> x{};
        for (d::Vec3& r_p : x)
            r_p = {unit(random), unit(random), unit(random)};
        if (std::fabs(d::tet_volume6(x[0], x[1], x[2], x[3])) < 0.05)
            continue;
        // Both orientations.
        for (std::size_t a = 0; a < 4; ++a)
            for (std::size_t b = a + 1; b < 4; ++b) {
                std::array<d::Vec3, 4> slope{}, unused{};
                const double angle = d::tet_dihedral_gradient(x, a, b, slope);
                EXPECT_GT(angle, 0.0);
                EXPECT_LT(angle, d::kTetRadToDeg);
                for (std::size_t v = 0; v < 4; ++v)
                    for (std::size_t i = 0; i < 3; ++i) {
                        std::array<d::Vec3, 4> more = x, less = x;
                        more[v][i] += 1e-6;
                        less[v][i] -= 1e-6;
                        const double by = (d::tet_dihedral_gradient(more, a, b, unused) -
                                           d::tet_dihedral_gradient(less, a, b, unused)) /
                                          2e-6;
                        EXPECT_NEAR(slope[v][i], by, 1e-5 * (1.0 + std::fabs(by)));
                    }
            }
    }
}

double tlt_lift(d::TetLiftPatch& rPatch, double GoalDeg, std::int64_t Work = 100000000) {
    const double least = d::tet_lift(rPatch, GoalDeg, 300, Work);
    EXPECT_NEAR(least, tlt_least(rPatch), 1e-9);
    return least;
}

TEST(TetLift, TwoPointsMoveTogether) {
    // Close to a wall, and one close to the other.
    d::TetLiftPatch patch = tlt_cube({0.4, 0.45, 0.004}, 0.02);
    for (std::size_t t = 0; t < patch.mTets.size(); ++t)
        ASSERT_GT(tlt_volume(patch, t), 0.0) << t;
    const double before = tlt_least(patch);
    ASSERT_LT(before, 0.5);
    const d::TetLiftPatch old = patch;
    const double least = tlt_lift(patch, 10.0);
    EXPECT_GE(least, 10.0);
    for (std::size_t t = 0; t < patch.mTets.size(); ++t)
        EXPECT_GT(tlt_volume(patch, t), 0.0) << t;
    for (std::size_t v = 0; v < 8; ++v)
        EXPECT_EQ(patch.mPoints[v], old.mPoints[v]);  // the cube's stay
    EXPECT_NE(patch.mPoints[8], old.mPoints[8]);
    EXPECT_NE(patch.mPoints[9], old.mPoints[9]);
    // With the first held, the other alone gets nowhere near.
    d::TetLiftPatch held = old;
    held.mFree[8] = 0;
    EXPECT_LT(tlt_lift(held, 10.0), 1.0);
    // Nor without the work to find out where to.
    d::TetLiftPatch idle = old;
    EXPECT_EQ(tlt_lift(idle, 10.0, 0), before);
    EXPECT_EQ(idle.mPoints, old.mPoints);
}

TEST(TetLift, SomeOnlyStayPositive) {
    d::TetLiftPatch patch = tlt_cube({0.4, 0.45, 0.004}, 0.02);
    // Those around the second point do not count.
    for (std::size_t t = patch.mTets.size() - 4; t < patch.mTets.size(); ++t)
        patch.mCounts[t] = 0;
    ASSERT_LT(tlt_least(patch), 1.0);
    EXPECT_GT(tlt_lift(patch, 10.0), 5.0);
    for (std::size_t t = 0; t < patch.mTets.size(); ++t)
        EXPECT_GT(tlt_volume(patch, t), 0.0) << t;
}

TEST(TetLift, NothingToDoMovesNothing) {
    // Good enough already, nothing free, and one that no free point is on.
    d::TetLiftPatch good = tlt_cube({0.5, 0.5, 0.5}, 0.25);
    const auto points = good.mPoints;
    EXPECT_GT(tlt_lift(good, 1.0), 1.0);
    EXPECT_EQ(good.mPoints, points);

    d::TetLiftPatch fixed = tlt_cube({0.4, 0.45, 0.004}, 0.02);
    const double before = tlt_least(fixed);
    fixed.mFree.assign(fixed.mFree.size(), 0);
    const auto stay = fixed.mPoints;
    EXPECT_NEAR(tlt_lift(fixed, 10.0), before, 1e-9);
    EXPECT_EQ(fixed.mPoints, stay);
}

}  // namespace
