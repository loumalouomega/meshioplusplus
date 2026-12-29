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
// Curved cells' validity, proved, and untangling (operations/untangle_curved.hpp).

// System includes
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/untangle_curved.hpp"

// Project includes (private, not installed)
#include "../../src/cpp/src/detail/bernstein_jacobian.hpp"
#include "../../src/cpp/src/detail/curved_barrier.hpp"
#include "../../src/cpp/src/detail/reference_element.hpp"
#include "curved_fixtures.hpp"

using namespace meshioplusplus;
namespace detail = meshioplusplus::detail;
using detail::Vec3;

namespace {

struct Kind {
    const char* mName;
    std::size_t mNodes;
};

const Kind kKinds[] = {{"triangle", 3},
                       {"triangle6", 6},
                       {"triangle10", 10},
                       {"triangle15", 15},
                       {"quad", 4},
                       {"quad8", 8},
                       {"quad9", 9},
                       {"quad16", 16},
                       {"tetra", 4},
                       {"tetra10", 10},
                       {"tetra20", 20},
                       {"tetra35", 35},
                       {"hexahedron", 8},
                       {"hexahedron20", 20},
                       {"hexahedron27", 27},
                       {"hexahedron64", 64},
                       {"wedge", 6},
                       {"wedge15", 15},
                       {"wedge18", 18},
                       {"wedge40", 40},
                       {"VTK_LAGRANGE_TRIANGLE", 10},
                       {"VTK_LAGRANGE_TETRAHEDRON", 20},
                       {"VTK_LAGRANGE_HEXAHEDRON", 27},
                       {"VTK_LAGRANGE_WEDGE", 18},
                       {"VTK_BEZIER_TETRAHEDRON", 10},
                       {"VTK_BEZIER_QUADRILATERAL", 9}};

const detail::BernsteinElement& element(const Kind& rK) {
    const auto* e = detail::bernstein_element(cell_type_from_name(rK.mName), rK.mNodes);
    if (e == nullptr)
        throw std::runtime_error(rK.mName);
    return *e;
}

/// The corners of the straight reference cell.
std::vector<Vec3> corners(const detail::BernsteinElement& rE) {
    if (rE.mDim == 2 && rE.mNumCorners == 3)
        return {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}};
    if (rE.mDim == 2)
        return {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}};
    if (rE.mNumCorners == 4)
        return {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    if (rE.mNumCorners == 6)
        return {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {0, 1, 1}};
    return {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
}

std::vector<Vec3> straight(const detail::BernsteinElement& rE) {
    const std::vector<Vec3> c = corners(rE);
    std::vector<Vec3> x(rE.mNumNodes);
    detail::curved_barrier_straight(rE, c.data(), x.data());
    return x;
}

}  // namespace

// A straight cell's determinant is one all over, and an affine map scales it.
TEST(BernsteinJacobian, IsConstantOnAffineCells) {
    for (const Kind& k : kKinds) {
        const detail::BernsteinElement& e = element(k);
        std::vector<Vec3> x = straight(e);
        for (Vec3& p : x)
            p = {2.0 * p[0] + 0.3 * p[1] + 1.0, 1.5 * p[1] - 0.2 * p[2], 0.5 * p[2]};
        std::vector<double> b(e.mNumCoefficients);
        detail::BernsteinScratch s;
        detail::bernstein_coefficients(e, x.data(), {0, 0, 1}, b.data(), s);
        const double want = e.mDim == 2 ? 3.0 : 1.5;
        for (const double v : b)
            EXPECT_NEAR(v, want, 1e-6) << k.mName;
        const auto r = detail::bernstein_bounds(e, b.data());
        EXPECT_EQ(r.mVerdict, detail::JacobianVerdict::Valid) << k.mName;
    }
}

// Interpolating the cell of a polynomial map of its own order gives that map's
// determinant: here x + a y^2, whose determinant is one whatever a is.
TEST(BernsteinJacobian, ReproducesAShearOfTheCellsOrder) {
    for (const Kind& k : kKinds) {
        const detail::BernsteinElement& e = element(k);
        if (e.mOrder < 2 || std::string(k.mName).find("BEZIER") != std::string::npos)
            continue;
        std::vector<Vec3> x = straight(e);
        for (Vec3& p : x)
            p[0] += 0.7 * p[1] * p[1];
        std::vector<double> b(e.mNumCoefficients);
        detail::BernsteinScratch s;
        detail::bernstein_coefficients(e, x.data(), {0, 0, 1}, b.data(), s);
        for (const double v : b)
            EXPECT_NEAR(v, 1.0, 1e-6) << k.mName;
    }
}

// The slope is exact: the determinant is linear in each node.
TEST(BernsteinJacobian, IsLinearInEachNode) {
    std::mt19937 gen(7);
    std::uniform_real_distribution<double> u(-0.1, 0.1);
    for (const Kind& k : kKinds) {
        const detail::BernsteinElement& e = element(k);
        std::vector<Vec3> x = straight(e);
        for (Vec3& p : x)
            for (int d = 0; d < e.mDim; ++d)
                p[static_cast<std::size_t>(d)] += u(gen);
        const std::size_t n = e.mNumCoefficients;
        std::vector<double> b(n);
        std::vector<double> after(n);
        std::vector<Vec3> slope(n);
        detail::BernsteinScratch s;
        const std::size_t node = e.mNumNodes - 1;
        detail::bernstein_coefficients_and_slope(e, x.data(), {0, 0, 1}, node, b.data(),
                                                 slope.data(), s);
        const Vec3 d{0.3, -0.2, e.mDim == 3 ? 0.4 : 0.0};
        x[node] = detail::vec3_add(x[node], d);
        detail::bernstein_coefficients(e, x.data(), {0, 0, 1}, after.data(), s);
        for (std::size_t i = 0; i < n; ++i)
            EXPECT_NEAR(after[i], b[i] + detail::vec3_dot(slope[i], d), 1e-6) << k.mName;
    }
}

// The bounds hold the determinant's least value, found by sampling, and the
// verdict agrees with it, on cells from slightly bent to folded.
TEST(BernsteinJacobian, BoundsHoldWhatSamplingFinds) {
    std::mt19937 gen(3);
    int valid = 0;
    int folded = 0;
    for (const Kind& k : kKinds) {
        const detail::BernsteinElement& e = element(k);
        for (int trial = 0; trial < 12; ++trial) {
            const double a = 0.03 * (trial + 1);
            std::uniform_real_distribution<double> u(-a, a);
            std::vector<Vec3> x = straight(e);
            for (Vec3& p : x)
                for (int d = 0; d < e.mDim; ++d)
                    p[static_cast<std::size_t>(d)] += u(gen);
            std::vector<double> b(e.mNumCoefficients);
            detail::BernsteinScratch s;
            detail::bernstein_coefficients(e, x.data(), {0, 0, 1}, b.data(), s);
            const auto r = detail::bernstein_bounds(e, b.data(), 4096, true);
            double least = 1e300;
            const int m = e.mDim == 2 ? 40 : 12;
            for (int i = 0; i <= m; ++i)
                for (int j = 0; j <= m; ++j)
                    for (int l = 0; l <= (e.mDim == 3 ? m : 0); ++l) {
                        const std::array<double, 3> at{double(i) / m, double(j) / m, double(l) / m};
                        const auto det = curved_fixtures::determinant(k.mName, x, at);
                        if (det)
                            least = std::min(least, *det);
                    }
            ASSERT_LT(least, 1e299);
            EXPECT_LE(r.mLower, least + 1e-6) << k.mName;
            if (r.mVerdict == detail::JacobianVerdict::Valid) {
                ++valid;
                EXPECT_GT(least, 0.0) << k.mName;
                EXPECT_LE(r.mSampled - r.mLower, 0.0101 * r.mLargest) << k.mName;
            } else {
                EXPECT_EQ(r.mVerdict, detail::JacobianVerdict::Invalid) << k.mName;
                EXPECT_LE(r.mSampled, 1e-9);
                ++folded;
            }
        }
    }
    EXPECT_GT(valid, 50);
    EXPECT_GT(folded, 50);
}

// Folded only near the middle of an edge, where no corner shows it.
TEST(CheckCurvedJacobian, FindsAFoldBetweenTheCorners) {
    Mesh m = curved_fixtures::one_cell("triangle6",
                                       {{0, 0}, {1, 0}, {0, 1}, {0.5, 0.55}, {0.5, 0.5}, {0, 0.5}});
    const auto r = check_curved_jacobian(m);
    EXPECT_EQ(r.mNumInvalid, 1);
    EXPECT_LT(r.mMinSampled, 0.0);
    EXPECT_EQ(r.mMesh.CellData(kCurvedStatusName, 0).As<std::int32_t>()[0], -1);
    Mesh good = curved_fixtures::one_cell(
        "triangle6", {{0, 0}, {1, 0}, {0, 1}, {0.5, 0.1}, {0.5, 0.5}, {0, 0.5}});
    const auto g = check_curved_jacobian(good);
    EXPECT_EQ(g.mNumValid, 1);
    EXPECT_GT(g.mMinBound, 0.0);
    EXPECT_EQ(g.mWorstCell, 0);
}

TEST(CheckCurvedJacobian, SkipsWhatItCannotProve) {
    Mesh m = curved_fixtures::one_cell("pyramid",
                                       {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0.5, 0.5, 1}});
    const auto r = check_curved_jacobian(m);
    EXPECT_EQ(r.mNumChecked, 0);
    EXPECT_EQ(r.mNumSkipped, 1);
    EXPECT_EQ(r.mWarnings.size(), 1U);
    EXPECT_EQ(r.mMesh.CellData(kCurvedStatusName, 0).As<std::int32_t>()[0], -2);
    EXPECT_THROW(untangle_curved(m), std::invalid_argument);
}

// Roadmap 16.1's benchmarks: a block with its inner nodes shaken until many
// cells fold comes back proved valid, its boundary untouched.
TEST(UntangleCurved, MendsShakenBlocks) {
    for (const char* type :
         {"tetra10", "hexahedron27", "hexahedron20", "wedge15", "wedge18", "tetra20"}) {
        const Mesh m = curved_fixtures::shaken_block(type, 3, 0.35);
        const auto r = untangle_curved(m);
        EXPECT_GT(r.mNumInvalidBefore, 5) << type;
        EXPECT_EQ(r.mNumInvalidAfter, 0) << type << " sweeps " << r.mIterations;
        const auto c = check_curved_jacobian(r.mMesh);
        EXPECT_EQ(c.mNumValid, c.mNumChecked) << type;
        EXPECT_GT(c.mMinBound, 0.0) << type;
        const auto n = static_cast<std::size_t>(m.NumPoints());
        for (std::size_t p = 0; p < n; ++p) {
            const double* a = m.Points().As<double>() + 3 * p;
            const double* b = r.mMesh.Points().As<double>() + 3 * p;
            bool wall = false;
            for (int d = 0; d < 3; ++d)
                wall = wall || a[d] == 0.0 || a[d] == 1.0;
            if (wall) {
                EXPECT_TRUE(std::equal(a, a + 3, b));
            }
        }
        std::printf("%s: %lld -> 0 in %lld sweeps, scaled %.3f -> %.3f\n", type,
                    (long long)r.mNumInvalidBefore, (long long)r.mIterations, r.mMinScaledBefore,
                    r.mMinScaledAfter);
    }
}

// A curved wall that its straight neighbours do not follow.
TEST(UntangleCurved, FollowsACurvedWall) {
    for (const char* type : {"tetra10", "hexahedron27"}) {
        const Mesh m = curved_fixtures::bulged_block(type, 4, 0.22);
        const auto r = untangle_curved(m);
        EXPECT_GT(r.mNumInvalidBefore, 0) << type;
        EXPECT_EQ(r.mNumInvalidAfter, 0) << type;
    }
}

TEST(UntangleCurved, WorksInThePlane) {
    for (const char* type : {"triangle6", "quad9", "quad8", "triangle10"}) {
        const Mesh m = curved_fixtures::shaken_square(type, 6, 0.35);
        const auto r = untangle_curved(m);
        EXPECT_GT(r.mNumInvalidBefore, 3) << type;
        EXPECT_EQ(r.mNumInvalidAfter, 0) << type;
    }
}

TEST(UntangleCurved, LeavesAGoodMeshAlone) {
    const Mesh m = curved_fixtures::shaken_block("tetra10", 2, 0.0);
    const auto r = untangle_curved(m);
    EXPECT_EQ(r.mNumMoved, 0);
    EXPECT_EQ(r.mIterations, 0);
    EXPECT_EQ(r.mMinScaledBefore, r.mMinScaledAfter);
}

TEST(UntangleCurved, KeepsFrozenPointsAndRefusesBadOptions) {
    const Mesh m = curved_fixtures::shaken_block("tetra10", 2, 0.35);
    UntangleCurvedOptions o;
    o.mFrozen.assign(m.NumPoints(), 1);
    EXPECT_EQ(untangle_curved(m, o).mNumMoved, 0);
    o.mFrozen.assign(3, 1);
    EXPECT_THROW(untangle_curved(m, o), std::invalid_argument);
    o.mFrozen.clear();
    o.mTarget = 1.0;
    EXPECT_THROW(untangle_curved(m, o), std::invalid_argument);
    o.mTarget = 0.1;
    o.mMaxIterations = 0;
    EXPECT_THROW(untangle_curved(m, o), std::invalid_argument);
    CheckCurvedJacobianOptions c;
    c.mMaxParts = 0;
    EXPECT_THROW(check_curved_jacobian(m, c), std::invalid_argument);
}
