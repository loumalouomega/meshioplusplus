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
// sweep_path and loft (roadmap 16.2).

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/check_conformity.hpp"
#include "meshioplusplus/operations/extrude.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/sweep_path.hpp"
#include "sweep_fixtures.hpp"

using namespace meshioplusplus;

namespace {

using sweep_fixtures::disk_with_ring;
using sweep_fixtures::total_volume;
constexpr double kPi = std::numbers::pi;

std::vector<std::array<double, 3>> sp_trefoil(int N, double Scale) {
    std::vector<std::array<double, 3>> rail;
    for (int i = 0; i < N; ++i) {
        const double t = 2.0 * kPi * i / N;
        rail.push_back({Scale * (std::sin(t) + 2.0 * std::sin(2.0 * t)),
                        Scale * (std::cos(t) - 2.0 * std::cos(2.0 * t)),
                        -Scale * std::sin(3.0 * t)});
    }
    return rail;
}

void sp_expect_sound(const SweepPathResult& rR, bool Closed) {
    EXPECT_EQ(rR.mNumFolded, 0);
    EXPECT_GT(rR.mSweep.mMinScaledJacobian, 0.0);
    const ConformityResult c = check_conformity(rR.mSweep.mMesh);
    EXPECT_TRUE(c.mConforming);
    EXPECT_EQ(c.mNumNonManifoldFacets, 0);
    // The disk's 8 rim edges sweep to a wall; an open sweep has two ends more.
    const std::int64_t wall = 8 * rR.mNumLayers;
    EXPECT_EQ(c.mNumBoundaryFacets, wall + (Closed ? 0 : 2 * 16));
}

}  // namespace

TEST(SweepPath, AStraightRailIsAnExtrusion) {
    const Mesh disk = disk_with_ring(8, 0.5, 1.0);
    SweepPathOptions o;
    o.mRailPoints = {{0, 0, 0}, {0, 0, 1}, {0, 0, 2}, {0, 0, 3}};
    const SweepPathResult r = sweep_path(disk, o);
    ExtrudeOptions e;
    e.mDirection = {0, 0, 3};
    e.mNumLayers = 3;
    const SweepResult x = extrude(disk, e);
    EXPECT_EQ(r.mNumLayers, 3);
    EXPECT_NEAR(r.mLength, 3.0, 1e-14);
    EXPECT_EQ(r.mSweep.mNumWedges, x.mNumWedges);
    EXPECT_EQ(r.mSweep.mNumHexahedra, x.mNumHexahedra);
    EXPECT_NEAR(total_volume(r.mSweep.mMesh), total_volume(x.mMesh), 1e-12);
    mt::expect_points_close(x.mMesh, r.mSweep.mMesh, 1e-12);
}

TEST(SweepPath, ATrefoilClosesOnItself) {
    const Mesh disk = disk_with_ring(8, 0.5, 1.0);
    SweepPathOptions o;
    o.mRailPoints = sp_trefoil(120, 4.0);
    o.mClosed = true;
    const SweepPathResult r = sweep_path(disk, o);
    EXPECT_EQ(r.mNumLayers, 120);
    EXPECT_GT(std::fabs(r.mHolonomyDeg), 1.0);
    EXPECT_EQ(r.mSweep.mMesh.NumPoints(), disk.NumPoints() * 120);
    sp_expect_sound(r, true);
    EXPECT_GT(r.mSweep.mMinScaledJacobian, 0.5);
}

TEST(SweepPath, AnSBendHasNoTwist) {
    const Mesh disk = disk_with_ring(8, 0.5, 1.0);
    SweepPathOptions o;
    const int n = 40;
    for (int i = 0; i <= n; ++i) {
        const double t = 2.0 * i / n;  // one inflection, at t = 1
        o.mRailPoints.push_back({6.0 * std::sin(kPi * t), 0.0, 10.0 * t});
    }
    o.mRecordLayers = true;
    const SweepPathResult r = sweep_path(disk, o);
    sp_expect_sound(r, false);
    // In a planar bend the frame's normal across the plane never turns: a point
    // that starts at y = 1 stays there.
    const auto& pts = r.mSweep.mMesh.Points();
    for (std::size_t p = 0; p < r.mSweep.mMesh.NumPoints(); ++p) {
        const std::size_t first = p % disk.NumPoints();
        EXPECT_NEAR(detail::read_double(pts, 3 * p + 1), detail::read_double(pts, 3 * first + 1),
                    1e-12);
    }
    EXPECT_TRUE(r.mSweep.mMesh.HasCellData(kSweepPathLayerName));
    EXPECT_NE(r.mSweep.mMesh.FindRegion("bottom", RegionKind::Side), Mesh::npos);
    EXPECT_NE(r.mSweep.mMesh.FindRegion("top", RegionKind::Side), Mesh::npos);
}

TEST(SweepPath, ScaleTwistAndSmoothing) {
    const Mesh disk = disk_with_ring(8, 0.5, 1.0);
    SweepPathOptions o;
    o.mRailPoints = {{0, 0, 0}, {0, 0, 5}, {0, 0, 10}};
    o.mSubdivisions = 9;
    o.mScaleEnd = 0.5;
    const SweepPathResult r = sweep_path(disk, o);
    EXPECT_EQ(r.mNumLayers, 20);
    // A frustum: A h (1 + s + s^2) / 3.
    const double area = 0.5 * 8 * std::sin(2 * kPi / 8);
    EXPECT_NEAR(total_volume(r.mSweep.mMesh), area * 10.0 * (1 + 0.5 + 0.25) / 3.0, 1e-2);
    o.mScaleEnd = 1.0;
    o.mTwistDeg = 90.0;
    const SweepPathResult t = sweep_path(disk, o);
    EXPECT_GT(t.mSweep.mMinScaledJacobian, 0.5);
    const Mesh& tm = t.mSweep.mMesh;
    const std::size_t last = tm.NumPoints() - disk.NumPoints();
    // Point 1 of the profile, on the x axis, ends on the y axis.
    double x0 = detail::read_double(tm.Points(), 3 * 1);
    double y1 = detail::read_double(tm.Points(), 3 * (last + 1) + 1);
    EXPECT_NEAR(std::fabs(x0), std::fabs(y1), 1e-9);
    SweepPathOptions s;
    s.mRailPoints = {{0, 0, 0}, {5, 0, 5}, {5, 5, 10}, {0, 5, 15}};
    s.mSmoothRailBspline = true;
    s.mSubdivisions = 9;
    const SweepPathResult b = sweep_path(disk, s);
    EXPECT_GT(b.mLength, 3 * std::sqrt(50.0));
    sp_expect_sound(b, false);
}

TEST(SweepPath, ATubeIsCappedAndARailCanBeAMesh) {
    const Mesh ring = circle(1.0, 12);
    const Mesh rail = helix(6.0, 5.0, 1.0, 60);
    SweepPathOptions o;
    const SweepPathResult r = sweep_path(ring, rail, o);
    EXPECT_EQ(r.mNumLayers, 60);
    EXPECT_EQ(r.mNumCapTriangles, 2 * 10);
    const ConformityResult c = check_conformity(r.mSweep.mMesh);
    EXPECT_TRUE(c.mConforming);
    EXPECT_EQ(c.mNumBoundaryFacets, 0);
    o.mCapEnds = false;
    const SweepPathResult open = sweep_path(ring, rail, o);
    EXPECT_EQ(open.mNumCapTriangles, 0);
    EXPECT_EQ(check_conformity(open.mSweep.mMesh).mNumBoundaryFacets, 2 * 12);
}

TEST(SweepPath, RefusesWhatItCannotSweep) {
    const Mesh disk = disk_with_ring(8, 0.5, 1.0);
    SweepPathOptions o;
    EXPECT_THROW(sweep_path(disk, o), std::invalid_argument);
    o.mRailPoints = {{0, 0, 0}, {0, 0, 0}};
    EXPECT_THROW(sweep_path(disk, o), std::invalid_argument);
    o.mRailPoints = {{0, 0, 0}, {0, 0, 2}, {0, 0, 1}};
    EXPECT_THROW(sweep_path(disk, o), std::invalid_argument);
    // A bend tighter than the profile folds it.
    o.mRailPoints.clear();
    for (int i = 0; i <= 8; ++i)
        o.mRailPoints.push_back(
            {0.4 - 0.4 * std::cos(kPi * i / 8), 0, 0.4 * std::sin(kPi * i / 8)});
    EXPECT_THROW(sweep_path(disk, o), std::invalid_argument);
    o.mAllowFolded = true;
    EXPECT_GT(sweep_path(disk, o).mNumFolded, 0);
}

TEST(Loft, SectionsJoinAndInterpolate) {
    std::vector<Mesh> sections;
    std::vector<const Mesh*> views;
    for (int k = 0; k < 4; ++k)
        sections.push_back(sweep_fixtures::disk_with_ring(8, 0.5 + 0.1 * k, 1.0 + 0.2 * k,
                                                          {0.3 * k * k, 0.0, 2.0 * k}));
    for (const Mesh& s : sections)
        views.push_back(&s);
    for (const LoftInterpolation how :
         {LoftInterpolation::Linear, LoftInterpolation::CatmullRom, LoftInterpolation::Bspline}) {
        LoftOptions o;
        o.mInterpolation = how;
        o.mSubdivisionsPerSpan = 3;
        const SweepPathResult r = loft(views, o);
        EXPECT_EQ(r.mNumLayers, 9);
        sp_expect_sound(r, false);
        // Every section is a level of the loft.
        const std::size_t n = sections[0].NumPoints();
        for (std::size_t k = 0; k < 4; ++k)
            for (std::size_t i = 0; i < 3 * n; ++i)
                EXPECT_NEAR(detail::read_double(r.mSweep.mMesh.Points(), 9 * n * k + i),
                            detail::read_double(sections[k].Points(), i), 1e-12);
    }
    LoftOptions one;
    one.mSubdivisionsPerSpan = 1;
    EXPECT_THROW(loft({views[0]}, one), std::invalid_argument);
    const Mesh other = disk_with_ring(9, 0.5, 1.0, {0, 0, 9});
    EXPECT_THROW(loft({views[0], &other}, one), std::invalid_argument);
}

TEST(Loft, LoopsAreAlignedAndCanClose) {
    // The second circle starts a quarter turn on and runs the other way.
    const Mesh a = circle(1.0, 12);
    std::vector<std::vector<double>> pts;
    std::vector<std::vector<std::int64_t>> rows;
    for (int i = 0; i < 12; ++i) {
        const double t = kPi / 2 - 2 * kPi * i / 12;
        pts.push_back({std::cos(t), std::sin(t), 3.0});
        rows.push_back({i, (i + 1) % 12});
    }
    const Mesh b = mt::make_mesh(pts, "line", rows);
    LoftOptions o;
    o.mSubdivisionsPerSpan = 2;
    const SweepPathResult r = loft({&a, &b}, o);
    EXPECT_EQ(r.mNumCapTriangles, 20);
    // A straight tube: every wall quad is upright, the area is that of a prism.
    const double area = total_volume(r.mSweep.mMesh);
    const double side = 2 * std::sin(kPi / 12);
    EXPECT_NEAR(area, 12 * side * 3.0 + 2 * 0.5 * 12 * std::sin(kPi / 6), 1e-9);
}
