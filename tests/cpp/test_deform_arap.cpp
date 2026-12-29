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

// As-rigid-as-possible deformation (operations/deform_arap.hpp) and the closest
// rotation it is made of.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "mesh_fixtures.hpp"
#include "thread_sweep.hpp"

#include "../../src/cpp/src/detail/closest_rotation.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/operations/deform_arap.hpp"
#include "meshioplusplus/operations/morph.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/surface.hpp"

using namespace meshioplusplus;

namespace {

Mesh arp_simplices(const Mesh& rMesh) {
    ConvertCellsOptions o;
    o.mMode = ConvertCellsMode::Simplexify;
    return convert_cells(rMesh, o).mMesh;
}

/// The bar `[0, L] x [0, 1]^2` bent a quarter turn about its middle: the first
/// unit of its length is held, the last put where the arc ends.
struct ArpBend {
    Mesh mBar;
    ArapOptions mOptions;
    std::vector<std::uint8_t> mHeld;

    explicit ArpBend(Mesh Bar, double L) : mBar(std::move(Bar)) {
        const std::size_t n = mBar.NumPoints();
        const double* x = mBar.Points().As<double>();
        const double radius = (L - 2.0) / (0.5 * mt::mt_kPi);
        NDArray d(DType::Float64, {n, std::size_t{3}});
        std::fill_n(d.As<double>(), 3 * n, 0.0);
        mHeld.assign(n, 0);
        for (std::size_t i = 0; i < n; ++i) {
            const double* p = x + 3 * i;
            const auto id = static_cast<std::int64_t>(i);
            if (p[0] <= 1.0 + 1e-9) {
                mOptions.mFixedPoints.push_back(id);
                mHeld[i] = 1;
            } else if (p[0] >= L - 1.0 - 1e-9) {
                const double to[3] = {1.0 + radius - (p[2] - 0.5), p[1],
                                      radius + (p[0] - (L - 1.0)) + 0.5};
                mOptions.mHandlePoints.push_back(id);
                for (int k = 0; k < 3; ++k) {
                    mOptions.mHandlePositions.push_back(to[k]);
                    d.As<double>()[3 * i + k] = to[k] - p[k];
                }
                mHeld[i] = 1;
            }
        }
        mBar.AddPointData("bend", std::move(d));
    }

    /// The least distance between the points at `z = 0` and `z = 1` that share
    /// their `x` and `y`: the bar's thickness, 1 at rest.
    double Thickness(const Mesh& rBent) const {
        const double* x = mBar.Points().As<double>();
        const double* y = rBent.Points().As<double>();
        double least = std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i < mBar.NumPoints(); ++i)
            for (std::size_t j = 0; j < mBar.NumPoints(); ++j)
                if (x[3 * i + 2] == 0.0 && x[3 * j + 2] == 1.0 &&
                    std::fabs(x[3 * i] - x[3 * j]) < 1e-9 &&
                    std::fabs(x[3 * i + 1] - x[3 * j + 1]) < 1e-9)
                    least =
                        std::min(least, std::hypot(y[3 * i] - y[3 * j], y[3 * i + 1] - y[3 * j + 1],
                                                   y[3 * i + 2] - y[3 * j + 2]));
        return least;
    }
};

/// The volumes of the tetrahedra of block 0.
std::vector<double> arp_volumes(const Mesh& rMesh) {
    const double* x = rMesh.Points().As<double>();
    const NDArray& c = rMesh.Cells(0).Conn();
    std::vector<double> out;
    for (std::size_t t = 0; t < rMesh.Cells(0).NumCells(); ++t) {
        double e[3][3];
        const auto p0 = 3 * static_cast<std::size_t>(detail::read_int(c, 4 * t));
        for (std::size_t k = 0; k < 3; ++k) {
            const auto p = 3 * static_cast<std::size_t>(detail::read_int(c, 4 * t + k + 1));
            for (std::size_t a = 0; a < 3; ++a)
                e[k][a] = x[p + a] - x[p0 + a];
        }
        out.push_back((e[0][0] * (e[1][1] * e[2][2] - e[1][2] * e[2][1]) -
                       e[0][1] * (e[1][0] * e[2][2] - e[1][2] * e[2][0]) +
                       e[0][2] * (e[1][0] * e[2][1] - e[1][1] * e[2][0])) /
                      6.0);
    }
    return out;
}

double arp_total(const std::vector<double>& rV) {
    double s = 0.0;
    for (const double v : rV)
        s += v;
    return s;
}

double arp_farthest(const Mesh& rA, const Mesh& rB) {
    double d = 0.0;
    for (std::size_t i = 0; i < 3 * rA.NumPoints(); ++i)
        d = std::max(d, std::fabs(rA.Points().As<double>()[i] - rB.Points().As<double>()[i]));
    return d;
}

}  // namespace

TEST(ClosestRotation, IsTheProperRotationOfThePolarDecomposition) {
    const double c = std::cos(0.8), s = std::sin(0.8);
    // The covariance of the axes, 3, 2 and 0.5 heavy, with themselves turned.
    const detail::Mat3 m{3.0 * c, 3.0 * s, 0.0, -2.0 * s, 2.0 * c, 0.0, 0.0, 0.0, 0.5};
    const detail::Mat3 r = detail::closest_rotation(m);
    const detail::Mat3 want{c, -s, 0.0, s, c, 0.0, 0.0, 0.0, 1.0};
    for (std::size_t k = 0; k < 9; ++k)
        EXPECT_NEAR(r[k], want[k], 1e-13);
    // A reflection has no rotation for its polar factor: the nearest proper one
    // turns the least axis back.
    const detail::Mat3 q = detail::closest_rotation({3.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, -0.5});
    for (std::size_t k = 0; k < 9; ++k)
        EXPECT_NEAR(q[k], k % 4 == 0 ? 1.0 : 0.0, 1e-13);
}

TEST(DeformArap, ABentBarKeepsItsSection) {
    const ArpBend bend(arp_simplices(box({24, 3, 3}, {8.0, 1.0, 1.0})), 8.0);
    ArapOptions o = bend.mOptions;
    EXPECT_EQ(deform_arap(bend.mBar, o).mNumInverted, 0);
    o.mMaxIterations = 100;
    const ArapResult r = deform_arap(bend.mBar, o);
    EXPECT_TRUE(r.mConverged);
    EXPECT_LT(r.mIterations, 100);
    EXPECT_EQ(r.mNumInverted, 0);
    EXPECT_EQ(r.mNumHandles, 64);
    EXPECT_EQ(r.mNumFixed, 64);
    EXPECT_EQ(r.mNumFree, static_cast<std::int64_t>(bend.mBar.NumPoints()) - 128);
    EXPECT_GT(bend.Thickness(r.mMesh), 0.98);
    EXPECT_NEAR(arp_total(arp_volumes(r.mMesh)), 8.0, 0.02 * 8.0);

    // The linear extension of the same displacements flattens the elbow.
    MorphOptions mo;
    mo.mArray = "bend";
    mo.mFixBoundary = false;
    mo.mConstrained = bend.mHeld;
    mo.mAllowInverted = true;
    const MorphResult flat = morph(bend.mBar, mo);
    EXPECT_LT(bend.Thickness(flat.mMesh), 0.75);
    EXPECT_LT(arp_total(arp_volumes(flat.mMesh)), 0.8 * 8.0);
}

TEST(DeformArap, ASlenderBarKeepsEveryCellsVolume) {
    const double length = 52.0;
    const ArpBend bend(arp_simplices(box({104, 2, 2}, {length, 1.0, 1.0})), length);
    ArapOptions o = bend.mOptions;
    o.mMaxIterations = 400;
    o.mTolerance = 1e-7;
    const ArapResult r = deform_arap(bend.mBar, o);
    const std::vector<double> before = arp_volumes(bend.mBar), after = arp_volumes(r.mMesh);
    for (std::size_t t = 0; t < before.size(); ++t)
        EXPECT_NEAR(after[t] / before[t], 1.0, 0.02);
}

TEST(DeformArap, ARigidMotionOfTheHandlesIsFollowedExactly) {
    const double c = std::cos(0.7), s = std::sin(0.7);
    for (const Mesh& m :
         {arp_simplices(box({4, 3, 3})), icosa_sphere(1.0, 2), box({4, 3, 3}), disk(1.0, 5)}) {
        const double* x = m.Points().As<double>();
        ArapOptions o;
        std::vector<double> want(3 * m.NumPoints());
        for (std::size_t i = 0; i < m.NumPoints(); ++i) {
            const double* p = x + 3 * i;
            want[3 * i] = c * p[0] - s * p[1] + 2.0;
            want[3 * i + 1] = s * p[0] + c * p[1] - 1.0;
            want[3 * i + 2] = p[2] + 0.5;
            if (i % 9 == 0) {
                o.mHandlePoints.push_back(static_cast<std::int64_t>(i));
                o.mHandlePositions.insert(o.mHandlePositions.end(), &want[3 * i], &want[3 * i] + 3);
            }
        }
        o.mMaxIterations = 500;
        o.mTolerance = 1e-10;
        const ArapResult r = deform_arap(m, o);
        for (std::size_t i = 0; i < want.size(); ++i)
            EXPECT_NEAR(r.mMesh.Points().As<double>()[i], want[i], 1e-6);
        EXPECT_LT(r.mEnergy, 1e-10);
    }
}

TEST(DeformArap, SpokesAndRimsAndSpokesBothBendASurface) {
    const ArpBend bend(arp_simplices(extract_surface(box({24, 3, 3}, {8.0, 1.0, 1.0}))), 8.0);
    ArapOptions o = bend.mOptions;
    o.mMaxIterations = 200;
    const ArapResult rims = deform_arap(bend.mBar, o);
    o.mSpokesAndRims = false;
    const ArapResult spokes = deform_arap(bend.mBar, o);
    EXPECT_GT(bend.Thickness(rims.mMesh), 0.9);
    EXPECT_GT(bend.Thickness(spokes.mMesh), 0.9);
    EXPECT_GT(arp_farthest(rims.mMesh, spokes.mMesh), 1e-6);
}

TEST(DeformArap, HandlesFromAnArrayAndARegion) {
    ArpBend bend(arp_simplices(box({12, 2, 2}, {8.0, 1.0, 1.0})), 8.0);
    const ArapResult want = deform_arap(bend.mBar, bend.mOptions);
    // The same handles as displacements; the others' rows say nothing.
    NDArray d(DType::Float64, {bend.mBar.NumPoints(), std::size_t{3}});
    std::memcpy(d.As<double>(), bend.mBar.PointData("bend").As<double>(), d.Size() * 8);
    std::vector<char> handle(bend.mBar.NumPoints(), 0);
    for (const std::int64_t p : bend.mOptions.mHandlePoints)
        handle[static_cast<std::size_t>(p)] = 1;
    for (std::size_t i = 0; i < handle.size(); ++i)
        if (handle[i] == 0)
            d.As<double>()[3 * i + 1] = std::numeric_limits<double>::quiet_NaN();
    bend.mBar.AddPointData("handles", std::move(d));
    NDArray grip(DType::Int64, {bend.mOptions.mFixedPoints.size()});
    std::copy(bend.mOptions.mFixedPoints.begin(), bend.mOptions.mFixedPoints.end(),
              grip.As<std::int64_t>());
    bend.mBar.AddRegion(Region("grip", RegionKind::Point, std::move(grip)));
    ArapOptions o;
    o.mHandleArray = "handles";
    o.mFixedRegion = "grip";
    const ArapResult r = deform_arap(bend.mBar, o);
    EXPECT_EQ(r.mNumHandles, want.mNumHandles);
    EXPECT_EQ(r.mNumFixed, want.mNumFixed);
    EXPECT_LT(arp_farthest(r.mMesh, want.mMesh), 1e-12);
    EXPECT_EQ(r.mMesh.NumRegions(), bend.mBar.NumRegions());
    EXPECT_TRUE(r.mMesh.HasPointData("handles"));
}

TEST(DeformArap, APieceWithoutAConstraintStandsStill) {
    // Two triangles apart; only the first has a handle.
    const Mesh m = mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {5, 0, 0}, {6, 0, 0}, {5, 1, 0}},
                                 "triangle", {{0, 1, 2}, {3, 4, 5}});
    ArapOptions o;
    o.mHandlePoints = {0};
    o.mHandlePositions = {0.0, 0.0, 3.0};
    const ArapResult r = deform_arap(m, o);
    EXPECT_EQ(r.mNumNodesMoved, 3);
    EXPECT_EQ(r.mNumFixed, 3);
    EXPECT_EQ(r.mNumFree, 2);
    for (std::size_t i = 0; i < 3; ++i)
        EXPECT_NEAR(r.mMesh.Points().As<double>()[3 * i + 2], 3.0, 1e-12);
}

TEST(DeformArap, SameOnEveryThreadCount) {
    const ArpBend bend(arp_simplices(box({24, 4, 4}, {8.0, 1.0, 1.0})), 8.0);
    const Mesh ref = deform_arap(bend.mBar, bend.mOptions).mMesh;
#if MESHIOPLUSPLUS_TEST_THREAD_SWEEP
    const int saved = mio_test::max_threads();
    for (int threads : {1, 2, 8}) {
        mio_test::set_threads(threads);
        EXPECT_EQ(arp_farthest(ref, deform_arap(bend.mBar, bend.mOptions).mMesh), 0.0);
    }
    mio_test::set_threads(saved);
#endif
}

TEST(DeformArap, Refusals) {
    const Mesh m = arp_simplices(box({2, 2, 2}));
    ArapOptions o;
    EXPECT_THROW(deform_arap(m, o), std::invalid_argument);  // no handle
    o.mHandlePoints = {0};
    o.mHandlePositions = {0.0, 0.0};
    EXPECT_THROW(deform_arap(m, o), std::invalid_argument);
    o.mHandlePositions = {0.0, 0.0, std::nan("")};
    EXPECT_THROW(deform_arap(m, o), std::invalid_argument);
    o.mHandlePositions = {0.0, 0.0, 0.0};
    EXPECT_NO_THROW(deform_arap(m, o));
    o.mHandlePoints = {27};
    EXPECT_THROW(deform_arap(m, o), std::invalid_argument);
    o.mHandlePoints = {0};
    o.mFixedPoints = {-1};
    EXPECT_THROW(deform_arap(m, o), std::invalid_argument);
    o.mFixedPoints = {};
    o.mFixedRegion = "nowhere";
    EXPECT_THROW(deform_arap(m, o), std::invalid_argument);
    o.mFixedRegion = "";
    o.mMaxIterations = 0;
    EXPECT_THROW(deform_arap(m, o), std::invalid_argument);
    o.mMaxIterations = 5;
    o.mTolerance = -1.0;
    EXPECT_THROW(deform_arap(m, o), std::invalid_argument);
    o.mTolerance = 1e-5;
    o.mHandlePoints = {0, 0};
    o.mHandlePositions = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0};
    EXPECT_THROW(deform_arap(m, o), std::invalid_argument);
    o.mHandlePoints = {0};
    o.mHandlePositions = {0.0, 0.0, 0.0};
    EXPECT_THROW(deform_arap(mt::line_mesh(), o), std::invalid_argument);
    EXPECT_THROW(deform_arap(mt::tet10_mesh(), o), std::invalid_argument);
}
