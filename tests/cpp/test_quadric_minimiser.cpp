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
// The truncated quadric solve that wrap and remesh share
// (detail/quadric_minimiser.hpp).

// System includes
#include <array>
#include <cmath>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/src/detail/quadric_minimiser.hpp"

namespace {

using meshioplusplus::detail::quadric_minimise;
using meshioplusplus::detail::QuadricMinimum;
using meshioplusplus::detail::Vec3;

/// The quadric of planes `n . x = n . p`, with `x` measured from the origin.
struct Planes {
    std::array<double, 9> mA{};
    Vec3 mB{0.0, 0.0, 0.0};
    void Add(Vec3 N, const Vec3& rP) {
        const double l = std::sqrt(N[0] * N[0] + N[1] * N[1] + N[2] * N[2]);
        double d = 0.0;
        for (std::size_t k = 0; k < 3; ++k) {
            N[k] /= l;
            d += N[k] * rP[k];
        }
        for (std::size_t i = 0; i < 3; ++i) {
            mB[i] += d * N[i];
            for (std::size_t j = 0; j < 3; ++j)
                mA[3 * i + j] += N[i] * N[j];
        }
    }
};

}  // namespace

TEST(QuadricMinimiser, ACornerIsFoundExactly) {
    Planes q;
    q.Add({1, 0, 0}, {0.25, 0, 0});
    q.Add({0, 1, 0}, {0, -0.5, 0});
    q.Add({0, 0, 1}, {0, 0, 0.75});
    const QuadricMinimum m = quadric_minimise(q.mA, q.mB, {0, 0, 0}, 0.02);
    EXPECT_EQ(m.mRank, 3);
    EXPECT_NEAR(m.mPoint[0], 0.25, 1e-15);
    EXPECT_NEAR(m.mPoint[1], -0.5, 1e-15);
    EXPECT_NEAR(m.mPoint[2], 0.75, 1e-15);
}

TEST(QuadricMinimiser, AlongACreaseTheStartIsKept) {
    Planes q;
    q.Add({1, 0, 0}, {0.25, 0, 0});
    q.Add({0, 1, 0}, {0, -0.5, 0});
    const QuadricMinimum m = quadric_minimise(q.mA, q.mB, {0, 0, 0}, 0.02);
    EXPECT_EQ(m.mRank, 2);
    EXPECT_NEAR(std::fabs(m.mFree[2]), 1.0, 1e-15);
    EXPECT_NEAR(m.mPoint[0], 0.25, 1e-15);
    EXPECT_NEAR(m.mPoint[1], -0.5, 1e-15);
    EXPECT_NEAR(m.mPoint[2], 0.0, 1e-15);
}

// A nearly flat patch: the full solve passes a determinant test relative to
// the matrix's size and still lands a million units away. Dropping the two
// directions the planes do not fix leaves the point on the patch.
TEST(QuadricMinimiser, ANearlyFlatPatchStaysAtItsStart) {
    Planes q;
    const double t = 1e-3;
    q.Add({0, 0, 1}, {0, 0, 0});
    q.Add({t, 0, 1}, {0, 0, 1e-3});
    q.Add({-t, 0, 1}, {0, 0, 1.1e-3});
    q.Add({0, t, 1}, {0, 0, 3e-3});
    q.Add({0, -t, 1}, {0, 0, 0});
    const QuadricMinimum full = quadric_minimise(q.mA, q.mB, {0, 0, 0}, 0.0);
    EXPECT_GT(std::hypot(full.mPoint[0], full.mPoint[1]), 1.0);
    const QuadricMinimum m = quadric_minimise(q.mA, q.mB, {0, 0, 0}, 0.02);
    EXPECT_EQ(m.mRank, 1);
    EXPECT_LT(std::hypot(m.mPoint[0], m.mPoint[1]), 1e-4);
    EXPECT_NEAR(m.mPoint[2], 1.02e-3, 1e-4);
}

// The longest step: the direction with the least eigenvalue goes first, and
// the point is never farther than asked.
TEST(QuadricMinimiser, AStepTooLongDropsTheWeakestDirection) {
    Planes q;
    q.Add({1, 0, 0}, {0.1, 0, 0});
    q.Add({1, 0.5, 0}, {0, 9.0, 0});
    const QuadricMinimum free = quadric_minimise(q.mA, q.mB, {0, 0, 0}, 0.02);
    EXPECT_EQ(free.mRank, 2);
    EXPECT_GT(free.mPoint[1], 5.0);
    const QuadricMinimum held = quadric_minimise(q.mA, q.mB, {0, 0, 0}, 0.02, 4.0);
    EXPECT_EQ(held.mRank, 1);
    EXPECT_LE(std::hypot(held.mPoint[0], held.mPoint[1], held.mPoint[2]), 4.0);
    // No direction left: the start itself.
    const QuadricMinimum none = quadric_minimise(q.mA, q.mB, {0, 0, 0}, 0.02, 1e-9);
    EXPECT_EQ(none.mRank, 0);
    EXPECT_EQ(none.mPoint, (Vec3{0, 0, 0}));
}

TEST(QuadricMinimiser, AnEmptyQuadricReturnsTheStart) {
    const QuadricMinimum m = quadric_minimise({}, {0, 0, 0}, {3, 4, 5}, 0.02, 1.0);
    EXPECT_EQ(m.mRank, 0);
    EXPECT_EQ(m.mPoint, (Vec3{3, 4, 5}));
}
