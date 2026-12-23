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

// The two expensive repairs of a tetrahedral mesh's worst cells
// (src/cpp/src/detail/tet_cavity.*), alone and through optimize_volume and
// adapt_volume. The meshes are Delaunay tetrahedra of pseudo-random points,
// whose slivers flips and smoothing do not all repair.

// System includes
#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <random>
#include <stdexcept>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/src/detail/dt3d.hpp"
#include "../../src/cpp/src/detail/tet_cavity.hpp"
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/adapt_volume.hpp"
#include "meshioplusplus/operations/check_conformity.hpp"
#include "meshioplusplus/operations/optimize_volume.hpp"

namespace {

namespace mio = meshioplusplus;
namespace d = meshioplusplus::detail;

struct TcvFixture {
    std::vector<double> mXyz;
    std::vector<d::TetFlipTet> mTets;
};

// The corners of a cube and random points in it, tetrahedralized.
TcvFixture tcv_random(int Count, std::uint32_t Seed) {
    std::mt19937 rng(Seed);
    const auto unit = [&]() { return static_cast<double>(rng() % 100000) / 100000.0; };
    std::vector<d::Vec3> points;
    for (int c = 0; c < 8; ++c)
        points.push_back({1.0 * (c & 1), 1.0 * (c >> 1 & 1), 1.0 * (c >> 2 & 1)});
    for (int i = 0; i < Count; ++i) {
        const double x = unit(), y = unit(), z = unit();
        points.push_back({x, y, z});
    }
    d::Dt3d dt;
    EXPECT_TRUE(dt.Build(points));
    TcvFixture f;
    for (const d::Vec3& p : points)
        f.mXyz.insert(f.mXyz.end(), p.begin(), p.end());
    f.mTets = dt.CanonicalTets();
    for (d::TetFlipTet& t : f.mTets)
        t = d::tet_flip_orient_positive(f.mXyz, t);
    return f;
}

double tcv_volume(const TcvFixture& rF) {
    double v = 0.0;
    for (const d::TetFlipTet& t : rF.mTets) {
        const double v6 =
            d::tet_volume6(d::tet_flip_point(rF.mXyz, t[0]), d::tet_flip_point(rF.mXyz, t[1]),
                           d::tet_flip_point(rF.mXyz, t[2]), d::tet_flip_point(rF.mXyz, t[3]));
        EXPECT_GT(v6, 0.0);
        v += v6 / 6.0;
    }
    return v;
}

// The faces of one tetrahedron alone; no face has more than two.
std::vector<std::array<std::int64_t, 3>> tcv_boundary(const TcvFixture& rF) {
    std::map<std::array<std::int64_t, 3>, int> count;
    for (const d::TetFlipTet& t : rF.mTets)
        for (int k = 0; k < 4; ++k) {
            const auto f = d::tet_flip_face_ordered(t, k);
            ++count[d::tet_flip_face_key(f[0], f[1], f[2])];
        }
    std::vector<std::array<std::int64_t, 3>> out;
    for (const auto& [f, n] : count) {
        EXPECT_LE(n, 2);
        if (n == 1)
            out.push_back(f);
    }
    return out;
}

double tcv_least(const TcvFixture& rF) {
    double m = 180.0;
    for (const d::TetFlipTet& t : rF.mTets)
        m = std::min(m, d::tet_flip_min_dihedral_tet(rF.mXyz, t));
    return m;
}

std::size_t tcv_num_used(const TcvFixture& rF) {
    std::vector<std::int64_t> v;
    for (const d::TetFlipTet& t : rF.mTets)
        v.insert(v.end(), t.begin(), t.end());
    std::sort(v.begin(), v.end());
    return static_cast<std::size_t>(std::unique(v.begin(), v.end()) - v.begin());
}

d::TetCavityOptions tcv_options(double Below) {
    d::TetCavityOptions o;
    o.mBelow = Below;
    o.mEpsVol6 = 1e-13;
    return o;
}

mio::Mesh tcv_mesh(const TcvFixture& rF) {
    std::vector<std::vector<double>> p;
    for (std::size_t i = 0; i < rF.mXyz.size(); i += 3)
        p.push_back({rF.mXyz[i], rF.mXyz[i + 1], rF.mXyz[i + 2]});
    std::vector<std::vector<std::int64_t>> c;
    for (const d::TetFlipTet& t : rF.mTets)
        c.emplace_back(t.begin(), t.end());
    return mt::make_mesh(p, "tetra", c);
}

// A tetrahedron whose rounded volume has the wrong sign is oriented by the
// exact one all the same.
TEST(TetFlips, NearlyFlatTetrahedraAreOrientedExactly) {
    std::mt19937_64 rng(31);
    const auto unit = [&]() { return static_cast<double>(rng() >> 11) * 0x1p-53; };
    int rounded_wrong = 0;
    for (int i = 0; i < 4000; ++i) {
        std::vector<double> x(12);
        for (std::size_t k = 0; k < 9; ++k)
            x[k] = 1.0 + unit();
        const double s = unit(), t = unit();
        for (std::size_t k = 0; k < 3; ++k)
            x[9 + k] = x[k] + s * (x[3 + k] - x[k]) + t * (x[6 + k] - x[k]);
        const double exact = d::orient3d(&x[0], &x[3], &x[6], &x[9]);
        const double rounded = d::tet_volume6(d::tet_flip_point(x, 0), d::tet_flip_point(x, 1),
                                              d::tet_flip_point(x, 2), d::tet_flip_point(x, 3));
        // orient3d has the other sign of the volume.
        rounded_wrong += exact * rounded > 0.0;
        const d::TetFlipTet v = d::tet_flip_orient_positive(x, {0, 1, 2, 3});
        const auto at = [&](std::size_t K) { return &x[3 * static_cast<std::size_t>(v[K])]; };
        EXPECT_LE(d::orient3d(at(0), at(1), at(2), at(3)), 0.0) << i;
    }
    EXPECT_GT(rounded_wrong, 0);
}

TEST(TetCavity, ReconnectionTilesTheSameVolumeOverTheSamePoints) {
    std::int64_t applied = 0;
    for (std::uint32_t seed = 1; seed <= 6; ++seed) {
        TcvFixture f = tcv_random(80, seed);
        const double volume = tcv_volume(f), least = tcv_least(f);
        const auto skin = tcv_boundary(f);
        applied += d::tet_cavity_reconnect(f.mXyz, f.mTets, tcv_options(40.0));
        EXPECT_NEAR(tcv_volume(f), volume, 1e-12);
        EXPECT_EQ(tcv_boundary(f), skin);
        EXPECT_EQ(tcv_num_used(f), 88u);
        EXPECT_GE(tcv_least(f), least);
    }
    EXPECT_GT(applied, 50);
}

// Two tetrahedra over a triangle whose three around the axis are better: the
// search finds the 2-3 flip, and from the three the way back when that is better.
TEST(TetCavity, ReconnectionOfASmallCavityIsTheBestOne) {
    TcvFixture f;
    f.mXyz = {0, 0, 0, 1, 0, 0, 0.5, 0.9, 0, 0.5, 0.3, 0.12, 0.5, 0.3, -0.12, 0.5, 0.3, -1.0};
    // Around (3, 4): flat pairs under each edge, and one big tetrahedron below.
    f.mTets = {{0, 1, 2, 3}, {0, 2, 1, 4}, {0, 1, 4, 5}, {1, 2, 4, 5}, {2, 0, 4, 5}};
    for (d::TetFlipTet& t : f.mTets)
        t = d::tet_flip_orient_positive(f.mXyz, t);
    const double least = tcv_least(f), volume = tcv_volume(f);
    const auto skin = tcv_boundary(f);
    EXPECT_EQ(d::tet_cavity_reconnect(f.mXyz, f.mTets, tcv_options(40.0)), 1);
    EXPECT_GT(tcv_least(f), least + 5.0);
    EXPECT_NEAR(tcv_volume(f), volume, 1e-13);
    EXPECT_EQ(tcv_boundary(f), skin);
}

TEST(TetCavity, InsertionKeepsTheVolumeTheSkinAndEveryVertex) {
    std::int64_t applied = 0;
    for (std::uint32_t seed = 1; seed <= 6; ++seed) {
        TcvFixture f = tcv_random(40, seed);
        const std::vector<double> before = f.mXyz;
        const double volume = tcv_volume(f), least = tcv_least(f);
        const auto skin = tcv_boundary(f);
        std::vector<d::TetInsertedVertex> made;
        const std::int64_t n = d::tet_cavity_insert(f.mXyz, f.mTets, tcv_options(30.0), made);
        applied += n;
        ASSERT_EQ(made.size(), static_cast<std::size_t>(n));
        ASSERT_EQ(f.mXyz.size(), before.size() + 3 * made.size());
        EXPECT_TRUE(std::equal(before.begin(), before.end(), f.mXyz.begin()));
        EXPECT_NEAR(tcv_volume(f), volume, 1e-12);
        EXPECT_EQ(tcv_boundary(f), skin);
        EXPECT_EQ(tcv_num_used(f), 48u + made.size());
        EXPECT_GE(tcv_least(f), least);
        // The weights give the new point back.
        for (std::size_t i = 0; i < made.size(); ++i)
            for (std::size_t k = 0; k < 3; ++k) {
                double x = 0.0;
                for (std::size_t c = 0; c < 4; ++c) {
                    EXPECT_LT(made[i].mFrom[c], static_cast<std::int64_t>(48 + i));
                    x += made[i].mWeight[c] *
                         f.mXyz[static_cast<std::size_t>(made[i].mFrom[c]) * 3 + k];
                }
                EXPECT_NEAR(x, f.mXyz[(48 + i) * 3 + k], 1e-9);
            }
    }
    EXPECT_GT(applied, 20);
}

// optimize_volume runs them after its sweeps: the least angle rises further, the
// input's points come first and keep their data.
TEST(OptimizeVolume, InsertionAndReconnectionAreOptIn) {
    double plain_sum = 0.0, both_sum = 0.0;
    std::int64_t inserted = 0, reconnected = 0;
    for (std::uint32_t seed = 1; seed <= 6; ++seed) {
        mio::Mesh m = tcv_mesh(tcv_random(60, seed));
        const std::size_t n = m.NumPoints();
        mio::NDArray field = mio::NDArray::Uninit(mio::DType::Float64, {n});
        mio::NDArray ids = mio::NDArray::Uninit(mio::DType::Int64, {n});
        for (std::size_t i = 0; i < n; ++i) {
            field.As<double>()[i] = 3.0;
            ids.As<std::int64_t>()[i] = static_cast<std::int64_t>(i) + 100;
        }
        m.AddPointData("f", std::move(field));
        m.AddPointData("id", std::move(ids));
        const auto plain = mio::optimize_volume(m);
        EXPECT_EQ(plain.mNumInserted + plain.mNumReconnected, 0);
        EXPECT_EQ(plain.mMesh.NumPoints(), n);
        mio::OptimizeVolumeOptions o;
        o.mInsertVertices = true;
        o.mReconnect = true;
        const auto r = mio::optimize_volume(m, o);
        EXPECT_GE(r.mMinDihedralAfter, plain.mMinDihedralAfter);
        EXPECT_EQ(r.mMesh.NumPoints(), n + static_cast<std::size_t>(r.mNumInserted));
        EXPECT_TRUE(mio::check_conformity(r.mMesh).mConforming);
        const mio::NDArray& f = r.mMesh.PointData("f");
        const mio::NDArray& id = r.mMesh.PointData("id");
        ASSERT_EQ(f.Shape()[0], r.mMesh.NumPoints());
        for (std::size_t i = 0; i < r.mMesh.NumPoints(); ++i) {
            EXPECT_NEAR(d::read_double(f, i), 3.0, 1e-12);
            EXPECT_GE(d::read_int(id, i), 100);
            if (i < n) {
                EXPECT_EQ(d::read_int(id, i), static_cast<std::int64_t>(i) + 100);
            }
        }
        plain_sum += plain.mMinDihedralAfter;
        both_sum += r.mMinDihedralAfter;
        inserted += r.mNumInserted;
        reconnected += r.mNumReconnected;
    }
    EXPECT_GT(both_sum, plain_sum);
    EXPECT_GT(inserted, 0);
    EXPECT_GT(reconnected, 0);
    mio::OptimizeVolumeOptions bad;
    bad.mObjective = mio::OptimizeVolumeObjective::Energy;
    bad.mReconnect = true;
    EXPECT_THROW((void)mio::optimize_volume(tcv_mesh(tcv_random(10, 1)), bad),
                 std::invalid_argument);
}

// adapt_volume runs them per material after its polish.
TEST(AdaptVolume, InsertionAndReconnectionAreOptIn) {
    mio::Mesh m = tcv_mesh(tcv_random(60, 3));
    mio::AdaptVolumeOptions o;
    o.mHmin = 0.05;
    o.mHmax = 2.0;
    o.mPreserveBoundary = true;
    o.mEnableCollapse = false;
    o.mEnableSplit = false;
    const auto plain = mio::adapt_volume(m, o);
    o.mInsertVertices = true;
    o.mReconnect = true;
    o.mImproveBelow = 30.0;
    const auto r = mio::adapt_volume(m, o);
    EXPECT_GT(r.mNumInserted + r.mNumReconnected, 0);
    EXPECT_GE(r.mMinDihedralAfter, plain.mMinDihedralAfter);
    EXPECT_EQ(r.mMesh.NumPoints(),
              plain.mMesh.NumPoints() + static_cast<std::size_t>(r.mNumInserted));
    EXPECT_NEAR(r.mVolumeAfter, r.mVolumeBefore, 1e-12);
    EXPECT_TRUE(mio::check_conformity(r.mMesh).mConforming);
    EXPECT_EQ(plain.mTimings.size() + 1, r.mTimings.size());
}

}  // namespace
