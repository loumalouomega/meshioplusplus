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
// Tests for resolve_self_intersections and for the repair ladder.

// System includes
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/repair_ladder.hpp"
#include "meshioplusplus/operations/resolve_self_intersections.hpp"
#include "repair_fixtures.hpp"

namespace {

using meshioplusplus::DiagnoseSurface;
using meshioplusplus::Mesh;
using meshioplusplus::repair_ladder;
using meshioplusplus::RepairLadderOptions;
using meshioplusplus::RepairLadderResult;
using meshioplusplus::RepairStepResult;
using meshioplusplus::resolve_self_intersections;
using meshioplusplus::ResolveSelfIntersectionsOptions;
namespace rf = repair_fixtures;

DiagnoseSurface ldt_surface(const Mesh& rMesh) {
    return *meshioplusplus::diagnose(rMesh).mSurface;
}

// A sphere with one point pushed in through the opposite side: a spike that
// passes through a few faces there.
Mesh ldt_spiked_sphere() {
    rf::TriTable t = rf::table_of(mt::icosphere(3, 1.0));
    std::size_t top = 0;
    for (std::size_t i = 0; i < t.mPoints.size(); ++i)
        if (t.mPoints[i][2] > t.mPoints[top][2])
            top = i;
    t.mPoints[top] = {0.01, 0.02, -1.5};
    return rf::to_mesh(t);
}

TEST(ResolveSelfIntersections, CutsOutASpike) {
    const Mesh in = ldt_spiked_sphere();
    ASSERT_GT(*ldt_surface(in).mNumSelfIntersectingPairs, 0);
    const RepairStepResult r = resolve_self_intersections(in);
    EXPECT_EQ(r.Count("num_pairs_after"), 0);
    EXPECT_GT(r.Count("num_faces_removed"), 0);
    const DiagnoseSurface s = ldt_surface(r.mMesh);
    EXPECT_EQ(*s.mNumSelfIntersectingPairs, 0);
    EXPECT_TRUE(s.mIsWatertight);
    EXPECT_TRUE(s.mIsManifold);
    EXPECT_EQ(s.mNumUnreferencedPoints, 0);
    EXPECT_EQ(r.mMesh.NumRegions(), 0u);
    EXPECT_TRUE(resolve_self_intersections(r.mMesh).mUnchanged);
}

TEST(ResolveSelfIntersections, PassesVolumeCellsThrough) {
    // The same sphere behind a tetrahedron: the pairs are of the triangles' global ids.
    const Mesh sphere = ldt_spiked_sphere();
    const auto pairs = resolve_self_intersections(sphere).Count("num_pairs_before");
    Mesh in;
    in.AssignPoints(sphere.Points());
    meshioplusplus::NDArray tet(meshioplusplus::DType::Int64, {std::size_t{1}, std::size_t{4}});
    for (std::int64_t k = 0; k < 4; ++k)
        tet.As<std::int64_t>()[k] = k;
    in.AddCellBlock("tetra", std::move(tet));
    in.AddCellBlock("triangle", sphere.Cells(0).Conn());
    const RepairStepResult r = resolve_self_intersections(in);
    EXPECT_EQ(r.Count("num_pairs_before"), pairs);
    EXPECT_EQ(r.Count("num_pairs_after"), 0);
    EXPECT_EQ(r.mMesh.Cells(0).Type(), "tetra");
    EXPECT_EQ(r.mMesh.Cells(0).NumCells(), 1u);
    EXPECT_EQ(r.mSkipped.size(), 1u);
}

TEST(ResolveSelfIntersections, LeavesOverlappingBodiesAndSaysWhy) {
    const RepairStepResult r = resolve_self_intersections(rf::t13_overlapping_cubes());
    EXPECT_TRUE(r.mUnchanged);
    EXPECT_EQ(r.Count("num_pairs_before"), r.Count("num_pairs_after"));
    ASSERT_EQ(r.mWarnings.size(), 1u);
    EXPECT_NE(r.mWarnings[0].find("mesh_boolean"), std::string::npos);
    EXPECT_TRUE(ldt_surface(r.mMesh).mIsManifold);
    ResolveSelfIntersectionsOptions o;
    o.mRing = -1;
    EXPECT_THROW(resolve_self_intersections(rf::t01_cube(), o), std::invalid_argument);
}

TEST(ResolveSelfIntersections, KeepsOldHolesOpen) {
    // The spiked sphere without one face on its equator.
    rf::TriTable t = rf::table_of(ldt_spiked_sphere());
    std::size_t side = 0;
    for (std::size_t f = 0; f < t.mTriangles.size(); ++f) {
        const auto x = [&](std::size_t F) {
            return t.mPoints[static_cast<std::size_t>(t.mTriangles[F][0])][0];
        };
        if (x(f) > x(side))
            side = f;
    }
    t.mTriangles.erase(t.mTriangles.begin() + static_cast<std::ptrdiff_t>(side));
    const RepairStepResult r = resolve_self_intersections(rf::to_mesh(t));
    EXPECT_EQ(r.Count("num_pairs_after"), 0);
    EXPECT_EQ(ldt_surface(r.mMesh).mNumBoundaryEdges, 3);
}

// Everything at once: a soup, one face turned, one side open, one needle.
Mesh ldt_wreck() {
    rf::TriTable t = rf::table_of(mt::icosphere(3, 1.0));
    std::swap(t.mTriangles[7][1], t.mTriangles[7][2]);
    t.mTriangles.erase(t.mTriangles.begin() + 100);
    t.mTriangles.push_back(t.mTriangles[20]);
    return rf::to_mesh(rf::exploded(t));
}

TEST(RepairLadder, MendsAWreck) {
    const RepairLadderResult r = repair_ladder(ldt_wreck());
    EXPECT_TRUE(r.mFullyRepaired);
    EXPECT_NE(r.mBefore.mVerdict, meshioplusplus::DiagnoseVerdict::Clean);
    const DiagnoseSurface s = ldt_surface(r.mMesh);
    EXPECT_TRUE(s.mIsWatertight);
    EXPECT_EQ(s.mEulerCharacteristic, 2);
    EXPECT_GT(s.mSignedVolume.value_or(0.0), 4.0);
    EXPECT_EQ(r.mSteps.size(), 8u * static_cast<std::size_t>(r.mRounds));
    const RepairLadderResult again = repair_ladder(r.mMesh);
    EXPECT_EQ(again.mRounds, 1);
    for (const auto& r_step : again.mSteps)
        EXPECT_TRUE(r_step.mUnchanged) << r_step.mName;
    const std::string json = repair_ladder_report_json(r);
    for (const char* key : {"\"before\"", "\"after\"", "\"steps\"", "\"rounds\"",
                            "\"fully_repaired\": true", "\"step\": \"fill_holes\""})
        EXPECT_NE(json.find(key), std::string::npos) << key;
}

TEST(RepairLadder, LeavesAGoodMeshAlone) {
    const Mesh in = rf::t14_torus();
    const RepairLadderResult r = repair_ladder(in);
    EXPECT_TRUE(r.mFullyRepaired);
    EXPECT_EQ(r.mRounds, 1);
    EXPECT_EQ(rf::table_of(r.mMesh).mTriangles, rf::table_of(in).mTriangles);
    EXPECT_EQ(rf::table_of(r.mMesh).mPoints, rf::table_of(in).mPoints);
}

TEST(RepairLadder, NestedSpheresAndStepsByName) {
    const RepairLadderResult r = repair_ladder(rf::t08_nested_spheres());
    EXPECT_TRUE(r.mFullyRepaired);
    RepairLadderOptions o;
    o.mSteps = {"clean"};
    const RepairLadderResult only = repair_ladder(rf::t02_cube_soup(), o);
    EXPECT_TRUE(only.mFullyRepaired);
    EXPECT_EQ(only.mMesh.NumPoints(), 8u);
    EXPECT_EQ(only.mPointMap.Size(), 36u);
    o.mSteps = {"polish"};
    EXPECT_THROW(repair_ladder(rf::t01_cube(), o), std::invalid_argument);
    o = {};
    o.mMaxRounds = 0;
    EXPECT_THROW(repair_ladder(rf::t01_cube(), o), std::invalid_argument);
}

TEST(RepairLadder, IslandsAndParentIds) {
    rf::TriTable t = rf::cube_table();
    rf::TriTable crumb = rf::cube_table();
    for (auto& p : crumb.mPoints)
        for (double& x : p)
            x *= 1e-3;
    t.Append(crumb, {3.0, 0.0, 0.0});
    RepairLadderOptions o;
    o.mRemoveIslands = true;
    o.mRecordParentIds = true;
    const RepairLadderResult r = repair_ladder(rf::to_mesh(t), o);
    EXPECT_TRUE(r.mFullyRepaired);
    EXPECT_EQ(r.mMesh.NumPoints(), 8u);
    EXPECT_EQ(r.mMesh.Cells(0).NumCells(), 12u);
    EXPECT_EQ(r.mPointMap.As<std::int64_t>()[8], -1);
    EXPECT_EQ(r.mCellMaps[0].As<std::int64_t>()[12], -1);
    EXPECT_FALSE(r.mMesh.HasCellData("repair:chain_id"));
    for (std::int64_t c = 0; c < 12; ++c)
        EXPECT_EQ(r.mMesh.CellData("repair:parent_cell", 0).As<std::int64_t>()[c], c);
}

TEST(RepairLadder, MixedMeshKeepsItsOtherCells) {
    const Mesh in = rf::t18_mixed();
    const RepairLadderResult r = repair_ladder(in);
    ASSERT_EQ(r.mMesh.NumCellBlocks(), 3u);
    EXPECT_EQ(r.mMesh.Cells(0).NumCells(), 12u);
    EXPECT_EQ(r.mMesh.NumRegions(), in.NumRegions());
}

TEST(RepairLadder, FallbackWrapsWhatIsLeft) {
    const rf::TriTable sphere = rf::table_of(mt::icosphere(3, 1.0));
    rf::TriTable t = sphere;
    const auto base = static_cast<std::int64_t>(t.mPoints.size());
    for (const auto& r_p : sphere.mPoints)
        t.mPoints.push_back({r_p[0] + 1.2, r_p[1], r_p[2]});
    for (const auto& r_t : sphere.mTriangles)
        t.mTriangles.push_back({r_t[0] + base, r_t[1] + base, r_t[2] + base});
    const Mesh in = rf::to_mesh(t);
    RepairLadderOptions o;
    o.mRecordParentIds = true;
    EXPECT_FALSE(repair_ladder(in, o).mFullyRepaired);
    o.mWrap.mCellSize = 0.03;
    for (const auto mode :
         {meshioplusplus::RepairFallback::Local, meshioplusplus::RepairFallback::Full}) {
        o.mFallback = mode;
        const RepairLadderResult r = repair_ladder(in, o);
        const DiagnoseSurface s = ldt_surface(r.mMesh);
        EXPECT_TRUE(s.mIsWatertight);
        EXPECT_TRUE(s.mIsManifold);
        EXPECT_EQ(s.mNumComponents, 1);
        EXPECT_EQ(s.mNumSelfIntersectingPairs.value_or(-1), 0);
        const auto wrapped = std::find_if(r.mSteps.begin(), r.mSteps.end(),
                                          [](const auto& rS) { return rS.mName == "wrap"; });
        ASSERT_NE(wrapped, r.mSteps.end());
        EXPECT_TRUE(wrapped->mWarnings.empty());
        // Only cells of the input name a parent.
        std::int64_t with = 0;
        for (std::size_t b = 0; b < r.mMesh.NumCellBlocks(); ++b) {
            const meshioplusplus::NDArray& ids = r.mMesh.CellData("repair:parent_cell", b);
            for (std::size_t c = 0; c < ids.Size(); ++c)
                with += ids.As<std::int64_t>()[c] >= 0 ? 1 : 0;
        }
        std::int64_t mapped = 0;
        for (std::size_t c = 0; c < r.mCellMaps.at(0).Size(); ++c)
            mapped += r.mCellMaps[0].As<std::int64_t>()[c] >= 0 ? 1 : 0;
        EXPECT_EQ(with, mapped);
        EXPECT_EQ(mapped > 0, mode == meshioplusplus::RepairFallback::Local);
    }
    o.mFillHoles.mKeepBoundaries = {"rim"};
    EXPECT_THROW(repair_ladder(in, o), std::invalid_argument);
}

}  // namespace
