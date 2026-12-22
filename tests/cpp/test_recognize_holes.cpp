// recognize_holes (roadmap 17.5.1, 17.5.2) and the pattern search under it.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "../../src/cpp/src/detail/point_patterns.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/operations/fit_cad_loop.hpp"
#include "meshioplusplus/operations/recognize_holes.hpp"
#include "hole_fixtures.hpp"

namespace {

using meshioplusplus::DType;
using meshioplusplus::HoleKind;
using meshioplusplus::HolePattern;
using meshioplusplus::HolePatternModel;
using meshioplusplus::HoleReason;
using meshioplusplus::HoleSupport;
using meshioplusplus::Mesh;
using meshioplusplus::NDArray;
using meshioplusplus::recognize_holes;
using meshioplusplus::RecognizedHole;
using meshioplusplus::RecognizeHolesOptions;
using meshioplusplus::RecognizeHolesResult;
using meshioplusplus::detail::find_point_patterns;
using meshioplusplus::detail::PatternPoint;
using meshioplusplus::detail::PointPattern;
using meshioplusplus::detail::read_int;

const holefix::Pose kTilted{1.0, 0.7, {5.0, -3.0, 11.0}};

double distance(const std::array<double, 3>& rA, const std::array<double, 3>& rB) {
    return std::hypot(rA[0] - rB[0], rA[1] - rB[1], rA[2] - rB[2]);
}

RecognizeHolesResult recognized(const holefix::Plate& rPlate, const holefix::Pose& rPose = kTilted,
                                std::uint64_t Seed = 0) {
    return recognize_holes(holefix::fitted(holefix::plate_skin(rPlate, rPose, Seed)));
}

// The label the triangle nearest `rAt` carries.
std::size_t cell_near(const Mesh& rMesh, const std::array<double, 3>& rAt) {
    const auto block = rMesh.Cells(0);
    const NDArray& conn = block.Conn();
    const double* x = rMesh.Points().As<double>();
    std::size_t best = 0;
    double least = 1e300;
    for (std::size_t c = 0; c < block.NumCells(); ++c) {
        std::array<double, 3> m{0.0, 0.0, 0.0};
        for (std::size_t k = 0; k < 3; ++k)
            for (std::size_t j = 0; j < 3; ++j)
                m[j] += x[3 * static_cast<std::size_t>(read_int(conn, 3 * c + k)) + j] / 3.0;
        if (distance(m, rAt) < least) {
            least = distance(m, rAt);
            best = c;
        }
    }
    return best;
}

// The skin without the cells `Drop` accepts, by centroid.
template <class Fn>
Mesh without(const Mesh& rMesh, Fn&& Drop) {
    const auto block = rMesh.Cells(0);
    const NDArray& conn = block.Conn();
    const double* x = rMesh.Points().As<double>();
    std::vector<std::int64_t> kept;
    for (std::size_t c = 0; c < block.NumCells(); ++c) {
        std::array<double, 3> m{0.0, 0.0, 0.0};
        for (std::size_t k = 0; k < 3; ++k)
            for (std::size_t j = 0; j < 3; ++j)
                m[j] += x[3 * static_cast<std::size_t>(read_int(conn, 3 * c + k)) + j] / 3.0;
        if (!Drop(m))
            for (std::size_t k = 0; k < 3; ++k)
                kept.push_back(read_int(conn, 3 * c + k));
    }
    NDArray points = NDArray::Uninit(DType::Float64, {rMesh.NumPoints(), 3});
    std::copy(x, x + 3 * rMesh.NumPoints(), points.As<double>());
    NDArray cells = NDArray::Uninit(DType::Int64, {kept.size() / 3, 3});
    std::copy(kept.begin(), kept.end(), cells.As<std::int64_t>());
    Mesh m;
    m.AssignPoints(std::move(points));
    m.AddCellBlock("triangle", std::move(cells));
    return m;
}

}  // namespace

TEST(PointPatterns, AGridAndASquare) {
    const std::vector<PatternPoint> six{{0, 0}, {3, 0}, {6, 0}, {0, 2}, {3, 2}, {6, 2}};
    const std::vector<PointPattern> p = find_point_patterns(six, 0.01);
    ASSERT_EQ(p.size(), 1u);
    EXPECT_TRUE(p[0].mIsGrid);
    EXPECT_FALSE(p[0].mIsCircle);
    EXPECT_EQ(p[0].mGrid.mCount, (std::array<int, 2>{3, 2}));
    EXPECT_NEAR(p[0].mGrid.mPitch[0], 3.0, 1e-9);
    EXPECT_NEAR(p[0].mGrid.mPitch[1], 2.0, 1e-9);
    EXPECT_EQ(p[0].mMembers, (std::vector<std::size_t>{0, 1, 2, 3, 4, 5}));

    const std::vector<PointPattern> q = find_point_patterns({{0, 0}, {2, 0}, {0, 2}, {2, 2}}, 0.01);
    ASSERT_EQ(q.size(), 1u);
    EXPECT_TRUE(q[0].mIsGrid && q[0].mIsCircle);
    EXPECT_NEAR(q[0].mCircle.mRadius, std::sqrt(2.0), 1e-9);
}

TEST(PointPatterns, ARowWithAGapAndTheOutlierBesideIt) {
    const std::vector<PointPattern> p =
        find_point_patterns({{0, 0}, {1, 0}, {2.1, 0.05}, {3, 0}, {4, 0}}, 0.01);
    ASSERT_EQ(p.size(), 1u);
    EXPECT_EQ(p[0].mGrid.mCount, (std::array<int, 2>{5, 1}));
    EXPECT_EQ(p[0].mMissing, (std::vector<std::size_t>{2}));
    ASSERT_EQ(p[0].mOutliers.size(), 1u);
    EXPECT_EQ(p[0].mOutliers[0].mPoint, 2u);
    EXPECT_NEAR(p[0].mOutliers[0].mDistance, std::hypot(0.1, 0.05), 1e-9);
}

TEST(PointPatterns, ScatteredPointsMakeNone) {
    EXPECT_TRUE(find_point_patterns({{0, 0}, {3.1, 0.4}, {1.2, 4.7}, {6.3, 2.2}, {5.1, 6.9}}, 0.01)
                    .empty());
    EXPECT_TRUE(find_point_patterns({{0, 0}, {1, 0}}, 0.01).empty());
    // Three in line at unequal steps would need a lattice mostly empty.
    EXPECT_TRUE(find_point_patterns({{0, 0}, {1, 0}, {5, 0}}, 0.01).empty());
}

TEST(PointPatterns, TwoPatternsInOneSet) {
    std::vector<PatternPoint> pts;
    for (int i = 0; i < 12; ++i)
        pts.push_back(
            {std::cos(i * std::acos(-1.0) / 6.0) * 5.0, std::sin(i * std::acos(-1.0) / 6.0) * 5.0});
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 2; ++j)
            pts.push_back({20.0 + 3.0 * i, 1.0 + 4.0 * j});
    const std::vector<PointPattern> p = find_point_patterns(pts, 0.01);
    ASSERT_EQ(p.size(), 2u);
    EXPECT_TRUE(p[0].mIsCircle);
    EXPECT_EQ(p[0].mCircle.mCount, 12);
    EXPECT_NEAR(p[0].mCircle.mRadius, 5.0, 1e-9);
    EXPECT_TRUE(p[1].mIsGrid);
    EXPECT_EQ(p[1].mMembers.size(), 8u);
}

TEST(RecognizeHoles, KindsInATiltedPlate) {
    holefix::Plate plate;
    plate.mHoles = {holefix::through(10, 10, 3.0),
                    {25.0, 12.0, {{2.0, 3.0}}, false},
                    {40.0, 25.0, {{4.0, 2.0}, {2.0, 0.0}}, true},
                    {52.0, 8.0, {{4.0, 1.5}, {2.0, 2.0}}, false}};
    plate.mBosses = {{12.0, 30.0, 4.0, 6.0}};
    const RecognizeHolesResult r = recognized(plate);
    EXPECT_EQ(r.mNumBosses, 1);
    EXPECT_EQ(r.mNumClassified, 4);
    EXPECT_TRUE(r.mPatterns.empty());
    ASSERT_EQ(r.mHoles.size(), 4u);
    const std::array<double, 3> down = [] {
        const auto a = kTilted.Apply({0, 0, 1}), b = kTilted.Apply({0, 0, 0});
        return std::array<double, 3>{b[0] - a[0], b[1] - a[1], b[2] - a[2]};
    }();
    const HoleKind kinds[] = {HoleKind::Through, HoleKind::Blind, HoleKind::Counterbore,
                              HoleKind::Counterbore};
    const double depths[] = {5.0, 3.0, 5.0, 3.5};
    for (std::size_t k = 0; k < 4; ++k) {
        const holefix::Hole& want = plate.mHoles[k];
        const auto top = kTilted.Apply({want.mX, want.mY, plate.mT});
        const auto low = kTilted.Apply({want.mX, want.mY, 0.0});
        const RecognizedHole* p_hole = nullptr;
        for (const RecognizedHole& h : r.mHoles)
            if (std::min(distance(h.mCentre, top), distance(h.mCentre, low)) < 1e-3)
                p_hole = &h;
        ASSERT_NE(p_hole, nullptr) << k;
        EXPECT_EQ(p_hole->mKind, kinds[k]) << k;
        EXPECT_EQ(p_hole->mReason, HoleReason::None);
        EXPECT_EQ(p_hole->mThrough, want.mThrough);
        EXPECT_NEAR(p_hole->mDepth, depths[k], 1e-3);
        EXPECT_NEAR(p_hole->mDiameter, 2.0 * want.mSteps.back().mRadius, 1e-3);
        ASSERT_EQ(p_hole->mSteps.size(), want.mSteps.size());
        EXPECT_NEAR(p_hole->mSteps[0].mDiameter, 2.0 * want.mSteps[0].mRadius, 1e-3);
        EXPECT_LT(p_hole->mResidual, 1e-3);
        EXPECT_EQ(p_hole->mSupport, HoleSupport::Unknown);
        // Wall, plus a floor or a shoulder for each step below the first.
        const std::size_t faces = 2 * want.mSteps.size() - (want.mThrough ? 1 : 0);
        EXPECT_EQ(p_hole->mPatches.size(), faces);
        if (k > 0) {
            EXPECT_LT(distance(p_hole->mAxis, down), 1e-3);
            EXPECT_LT(distance(p_hole->mCentre, top), 1e-3);
        }
    }
    // The cell data name the holes' own faces and nothing else.
    std::vector<std::int64_t> count(4, 0);
    const NDArray &ids = r.mMesh.CellData("hole:id", 0), &kind = r.mMesh.CellData("hole:kind", 0);
    for (std::size_t c = 0; c < ids.Size(); ++c) {
        const std::int64_t h = read_int(ids, c);
        if (h < 0)
            EXPECT_EQ(read_int(kind, c), -1);
        else {
            ++count[static_cast<std::size_t>(h)];
            EXPECT_EQ(read_int(kind, c),
                      static_cast<std::int64_t>(r.mHoles[static_cast<std::size_t>(h)].mKind));
        }
    }
    EXPECT_GE(*std::min_element(count.begin(), count.end()), 128);
}

TEST(RecognizeHoles, AWallSplitByASeamIsOneHole) {
    const holefix::Plate plate = [] {
        holefix::Plate p;
        p.mHoles = {holefix::through(20, 20)};
        return p;
    }();
    Mesh seg = meshioplusplus::segment(holefix::plate_skin(plate)).mMesh;
    const std::int64_t wall =
        read_int(seg.CellData("segment:patch", 0), cell_near(seg, {23.0, 20.0, 2.5}));
    NDArray label = NDArray::Uninit(DType::Int64, {seg.Cells(0).NumCells()});
    const auto block = seg.Cells(0);
    const NDArray& conn = block.Conn();
    const double* x = seg.Points().As<double>();
    std::int64_t most = 0;
    for (std::size_t c = 0; c < label.Size(); ++c)
        most = std::max(most, read_int(seg.CellData("segment:patch", 0), c));
    for (std::size_t c = 0; c < label.Size(); ++c) {
        double y = 0.0;
        for (std::size_t k = 0; k < 3; ++k)
            y += x[3 * static_cast<std::size_t>(read_int(conn, 3 * c + k)) + 1] / 3.0;
        const std::int64_t old = read_int(seg.CellData("segment:patch", 0), c);
        label.As<std::int64_t>()[c] = old == wall && y > 20.0 ? most + 1 : old;
    }
    std::vector<NDArray> blocks;
    blocks.push_back(std::move(label));
    seg.AddCellData("segment:patch", std::move(blocks));
    meshioplusplus::FitPrimitivesOptions fo;
    fo.mTolerance = 1e-5;
    const RecognizeHolesResult r = recognize_holes(meshioplusplus::fit_primitives(seg, fo).mMesh);
    ASSERT_EQ(r.mHoles.size(), 1u);
    EXPECT_EQ(r.mHoles[0].mKind, HoleKind::Through);
    EXPECT_EQ(r.mHoles[0].mPatches, (std::vector<std::int64_t>{wall, most + 1}));
    std::int64_t cells = 0;
    for (std::size_t c = 0; c < seg.Cells(0).NumCells(); ++c)
        cells += read_int(r.mMesh.CellData("hole:id", 0), c) == 0 ? 1 : 0;
    EXPECT_EQ(cells, 4 * plate.mSegments);  // every triangle of the wall
}

TEST(RecognizeHoles, ARotatedGrid) {
    const holefix::Plate plate = holefix::grid_plate();
    const RecognizeHolesResult r = recognized(plate);
    ASSERT_EQ(r.mPatterns.size(), 1u);
    const HolePattern& p = r.mPatterns[0];
    EXPECT_EQ(p.mModel, HolePatternModel::Grid);
    EXPECT_EQ(p.mGridCount, (std::array<std::int64_t, 2>{3, 2}));
    EXPECT_NEAR(p.mGridPitch[0], 20.0, 1e-3);
    EXPECT_NEAR(p.mGridPitch[1], 16.0, 1e-3);
    EXPECT_NEAR(p.mDiameter, 6.0, 1e-3);
    EXPECT_NEAR(p.mDepth, 5.0, 1e-3);
    EXPECT_LT(p.mResidual, 1e-3);
    EXPECT_TRUE(p.mMissing.empty() && p.mOutliers.empty());
    ASSERT_EQ(p.mMembers.size(), 6u);
    // Members by site: the first grid direction first.
    for (std::size_t k = 0; k < 6; ++k) {
        std::array<double, 3> v{}, site{};
        v[0] = p.mAxis[1] * p.mGridDirection[2] - p.mAxis[2] * p.mGridDirection[1];
        v[1] = p.mAxis[2] * p.mGridDirection[0] - p.mAxis[0] * p.mGridDirection[2];
        v[2] = p.mAxis[0] * p.mGridDirection[1] - p.mAxis[1] * p.mGridDirection[0];
        for (std::size_t j = 0; j < 3; ++j)
            site[j] = p.mGridOrigin[j] +
                      static_cast<double>(k % 3) * p.mGridPitch[0] * p.mGridDirection[j] +
                      static_cast<double>(k / 3) * p.mGridPitch[1] * v[j];
        const RecognizedHole& h = r.mHoles[static_cast<std::size_t>(p.mMembers[k])];
        EXPECT_LT(distance(h.mCentre, site), 1e-3) << k;
        EXPECT_EQ(h.mPattern, 0);
    }
}

TEST(RecognizeHoles, ABoltCircleAndASquare) {
    const RecognizeHolesResult six = recognized(holefix::circle_plate(6));
    ASSERT_EQ(six.mPatterns.size(), 1u);
    EXPECT_EQ(six.mPatterns[0].mModel, HolePatternModel::Circle);
    EXPECT_EQ(six.mPatterns[0].mCircleCount, 6);
    EXPECT_NEAR(six.mPatterns[0].mCircleRadius, 14.0, 1e-3);
    const auto top = kTilted.Apply({30, 20, 5}), low = kTilted.Apply({30, 20, 0});
    EXPECT_LT(std::min(distance(six.mPatterns[0].mCircleCentre, top),
                       distance(six.mPatterns[0].mCircleCentre, low)),
              1e-3);
    EXPECT_LT(distance(six.mPatterns[0].mCircleStart,
                       six.mHoles[static_cast<std::size_t>(six.mPatterns[0].mMembers[0])].mCentre),
              1e-3);

    const RecognizeHolesResult four = recognized(holefix::circle_plate(4));
    ASSERT_EQ(four.mPatterns.size(), 1u);
    EXPECT_EQ(four.mPatterns[0].mModel, HolePatternModel::Ambiguous);
    EXPECT_NEAR(four.mPatterns[0].mCircleRadius, 14.0, 1e-3);
    EXPECT_NEAR(four.mPatterns[0].mGridPitch[0], 14.0 * std::sqrt(2.0), 1e-3);
}

TEST(RecognizeHoles, ADisplacedHoleJustInsideAndJustOutside) {
    for (const double off : {0.05, 0.2}) {
        holefix::Plate plate = holefix::grid_plate();
        plate.mHoles[4].mX += off;
        RecognizeHolesOptions o;
        o.mTolerance = 0.1;
        const RecognizeHolesResult r =
            recognize_holes(holefix::fitted(holefix::plate_skin(plate, kTilted)), o);
        ASSERT_EQ(r.mPatterns.size(), 1u) << off;
        const HolePattern& p = r.mPatterns[0];
        EXPECT_EQ(p.mGridCount, (std::array<std::int64_t, 2>{3, 2}));
        if (off < 0.1) {
            EXPECT_EQ(p.mMembers.size(), 6u);
            EXPECT_TRUE(p.mMissing.empty());
            continue;
        }
        EXPECT_EQ(p.mMembers.size(), 5u);
        ASSERT_EQ(p.mMissing.size(), 1u);
        ASSERT_EQ(p.mOutliers.size(), 1u);
        EXPECT_NEAR(p.mOutliers[0].mDistance, off, 1e-3);
        EXPECT_EQ(r.mHoles[static_cast<std::size_t>(p.mOutliers[0].mHole)].mPattern, -1);
    }
}

TEST(RecognizeHoles, ShuffledTrianglesAndOtherUnitsGiveTheSame) {
    const holefix::Plate plate = holefix::grid_plate();
    const RecognizeHolesResult a = recognized(plate);
    holefix::Pose metres = kTilted;
    metres.mScale = 1e-3;
    for (double& v : metres.mShift)
        v *= 1e-3;
    for (const bool small : {false, true}) {
        const RecognizeHolesResult b = recognized(plate, small ? metres : kTilted, 12345);
        const double s = small ? 1e3 : 1.0;
        ASSERT_EQ(a.mHoles.size(), b.mHoles.size());
        EXPECT_NEAR(b.mTolerance * s, a.mTolerance, 1e-6);
        for (std::size_t h = 0; h < a.mHoles.size(); ++h) {
            EXPECT_EQ(a.mHoles[h].mKind, b.mHoles[h].mKind);
            std::array<double, 3> c = b.mHoles[h].mCentre;
            for (double& v : c)
                v *= s;
            EXPECT_LT(distance(a.mHoles[h].mCentre, c), 1e-4) << h;
            EXPECT_NEAR(a.mHoles[h].mDiameter, b.mHoles[h].mDiameter * s, 1e-4);
        }
        ASSERT_EQ(b.mPatterns.size(), 1u);
        EXPECT_EQ(a.mPatterns[0].mMembers, b.mPatterns[0].mMembers);
        EXPECT_NEAR(a.mPatterns[0].mGridPitch[0], b.mPatterns[0].mGridPitch[0] * s, 1e-4);
    }
}

TEST(RecognizeHoles, WhatCannotBeClassifiedSaysWhy) {
    holefix::Plate plate;
    plate.mHoles = {holefix::through(20, 20), holefix::through(40, 20)};
    const Mesh skin = holefix::plate_skin(plate);
    // No bottom face: both walls end at the edge of the scan.
    const RecognizeHolesResult open = recognize_holes(
        holefix::fitted(without(skin, [](const auto& rP) { return rP[2] < 1e-9; })));
    ASSERT_EQ(open.mHoles.size(), 2u);
    EXPECT_EQ(open.mNumClassified, 0);
    for (const RecognizedHole& h : open.mHoles) {
        EXPECT_EQ(h.mKind, HoleKind::Unclassified);
        EXPECT_EQ(h.mReason, HoleReason::OpenBoundary);
        EXPECT_NEAR(h.mDiameter, 6.0, 1e-3);
    }
    // One side wall missing: the holes do not touch it.
    const RecognizeHolesResult side = recognize_holes(
        holefix::fitted(without(skin, [](const auto& rP) { return rP[0] < 1e-9 && rP[2] > 0.0; })));
    EXPECT_EQ(side.mNumClassified, 2);
}

TEST(RecognizeHoles, ShapesThatAreNoDrilledHoleSayWhy) {
    // A 60 x 40 x 10 plate whose top has the opening `rLoop`; `Cut` adds the rest.
    const auto reasons = [](const holefix::Loop& rLoop, const auto& rCut) {
        const holefix::Loop outline{{0.0, 0.0}, {60.0, 0.0}, {60.0, 40.0}, {0.0, 40.0}};
        holefix::Soup s;
        s.Wall(outline, 0.0, 10.0, true);
        s.Face({outline}, 0.0, false);
        if (rLoop.empty())
            s.Face({outline}, 10.0, true);
        else
            s.Face({outline, rLoop}, 10.0, true);
        rCut(s);
        std::vector<HoleReason> out;
        const RecognizeHolesResult r = recognize_holes(holefix::fitted(s.Build(kTilted)));
        EXPECT_EQ(r.mNumClassified, 0);
        for (const RecognizedHole& h : r.mHoles)
            out.push_back(h.mReason);
        return out;
    };
    const holefix::Loop bore = holefix::circle(30.0, 20.0, 3.0, 32);
    const holefix::Loop wide = holefix::circle(30.0, 20.0, 6.0, 32);
    // A drill point: the floor is a cone.
    EXPECT_EQ(reasons(bore,
                      [&](holefix::Soup& rS) {
                          rS.Wall(bore, 5.0, 10.0, false, 2);
                          for (std::size_t i = 0; i < bore.size(); ++i) {
                              const auto &a = bore[i], &b = bore[(i + 1) % bore.size()];
                              rS.Add({a[0], a[1], 5.0}, {b[0], b[1], 5.0}, {30.0, 20.0, 3.0});
                          }
                      }),
              std::vector<HoleReason>{HoleReason::NonPlanarRim});
    // A bore that widens below its opening.
    const auto undercut = reasons(bore, [&](holefix::Soup& rS) {
        rS.Wall(bore, 7.0, 10.0, false, 2);
        rS.Face({wide, bore}, 7.0, false);
        rS.Wall(wide, 3.0, 7.0, false, 2);
        rS.Face({wide}, 3.0, true);
    });
    ASSERT_FALSE(undercut.empty());
    for (const HoleReason reason : undercut)
        EXPECT_EQ(reason, HoleReason::Undercut);
    // A D-shaped hole: three quarters of a wall and a flat.
    const holefix::Loop flat(bore.begin(), bore.begin() + 25);
    EXPECT_EQ(reasons(flat,
                      [&](holefix::Soup& rS) {
                          rS.Wall(flat, 5.0, 10.0, false, 2);
                          rS.Face({flat}, 5.0, true);
                      }),
              std::vector<HoleReason>{HoleReason::PartialWall});
    // A closed cavity.
    EXPECT_EQ(reasons({},
                      [&](holefix::Soup& rS) {
                          rS.Wall(bore, 3.0, 7.0, false, 2);
                          rS.Face({bore}, 3.0, true);
                          rS.Face({bore}, 7.0, false);
                      }),
              std::vector<HoleReason>{HoleReason::Enclosed});
}

TEST(RecognizeHoles, TheFittedSolidSaysWhatWasDemotedOrInferred) {
    holefix::Plate plate;
    plate.mHoles = {holefix::through(20, 20), {40.0, 20.0, {{2.0, 3.0}}, false}};
    const Mesh skin = holefix::fitted(holefix::plate_skin(plate));
    meshioplusplus::FitCadOptions fo;
    fo.mBackend = meshioplusplus::FitCadBackend::Native;
    Mesh solid = meshioplusplus::fit_cad(skin, "", fo).mMesh;
    // The native result carries the fit table, so it may stand for both.
    const RecognizeHolesResult alone = recognize_holes(solid);
    const RecognizeHolesResult pair = recognize_holes(skin, solid);
    ASSERT_EQ(alone.mHoles.size(), 2u);
    ASSERT_EQ(pair.mHoles.size(), 2u);
    EXPECT_EQ(pair.mNumClassified, 2);
    EXPECT_FALSE(pair.mHoles[0].mFaces.empty());
    EXPECT_EQ(alone.mHoles[0].mFaces, pair.mHoles[0].mFaces);

    const auto wall = static_cast<std::int64_t>(pair.mHoles[0].mPatches[0]);
    const std::int64_t face = pair.mHoles[0].mFaces[0];
    std::int64_t faces = 0;
    for (std::size_t b = 0; b < solid.NumCellBlocks(); ++b)
        for (std::size_t c = 0; c < solid.Cells(b).NumCells(); ++c)
            faces = std::max(faces, read_int(solid.CellData("fit_cad:face", b), c) + 1);
    NDArray support = NDArray(DType::Int64, {static_cast<std::size_t>(faces)});
    support.As<std::int64_t>()[face] = 2;
    Mesh judged = meshioplusplus::detail::clone_mesh(solid);
    judged.AddFieldData("fit_cad:face_support", std::move(support));
    const RecognizeHolesResult inferred = recognize_holes(skin, judged);
    EXPECT_EQ(inferred.mHoles[0].mReason, HoleReason::InferredFace);
    EXPECT_EQ(inferred.mHoles[0].mSupport, HoleSupport::Inferred);
    EXPECT_EQ(inferred.mHoles[1].mKind, HoleKind::Blind);
    EXPECT_EQ(inferred.mHoles[1].mSupport, HoleSupport::Measured);

    std::vector<NDArray> types;
    for (std::size_t b = 0; b < solid.NumCellBlocks(); ++b) {
        NDArray t = NDArray::Uninit(DType::Int64, {solid.Cells(b).NumCells()});
        for (std::size_t c = 0; c < t.Size(); ++c)
            t.As<std::int64_t>()[c] = read_int(solid.CellData("fit_cad:patch", b), c) == wall
                                          ? 0
                                          : read_int(solid.CellData("fit_cad:type", b), c);
        types.push_back(std::move(t));
    }
    solid.AddCellData("fit_cad:type", std::move(types));
    const RecognizeHolesResult demoted = recognize_holes(skin, solid);
    EXPECT_EQ(demoted.mHoles[0].mReason, HoleReason::DemotedWall);
    EXPECT_EQ(demoted.mNumClassified, 1);
}

TEST(RecognizeHoles, BadInputIsRefused) {
    const Mesh skin = holefix::plate_skin(holefix::grid_plate());
    EXPECT_THROW(recognize_holes(skin), std::invalid_argument);
    const Mesh fitted = holefix::fitted(skin);
    RecognizeHolesOptions o;
    o.mTolerance = std::nan("");
    EXPECT_THROW(recognize_holes(fitted, o), std::invalid_argument);
    o = {};
    o.mAngleToleranceDeg = -1.0;
    EXPECT_THROW(recognize_holes(fitted, o), std::invalid_argument);
    EXPECT_THROW(recognize_holes(fitted, skin), std::invalid_argument);
    EXPECT_STREQ(meshioplusplus::hole_reason_name(HoleReason::OpenBoundary), "open_boundary");
    EXPECT_STREQ(meshioplusplus::hole_kind_name(HoleKind::Counterbore), "counterbore");
    EXPECT_STREQ(meshioplusplus::hole_support_name(HoleSupport::Unknown), "unknown");
    EXPECT_STREQ(meshioplusplus::hole_pattern_model_name(HolePatternModel::Ambiguous), "ambiguous");
}
