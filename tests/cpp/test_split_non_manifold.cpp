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
// Tests for split_non_manifold: the fins and bowties of repair_fixtures.hpp and
// the cases the pairing of sheets has to decide.

// System includes
#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/split_non_manifold.hpp"
#include "repair_fixtures.hpp"

namespace {

using meshioplusplus::DiagnoseReport;
using meshioplusplus::Mesh;
using meshioplusplus::RepairStepResult;
using meshioplusplus::split_non_manifold;
using meshioplusplus::SplitNonManifoldOptions;
namespace rf = repair_fixtures;

meshioplusplus::DiagnoseSurface snm_surface(const Mesh& rMesh) {
    meshioplusplus::DiagnoseOptions o;
    o.mCheckIntersections = false;
    o.mQuality = false;
    return *meshioplusplus::diagnose(rMesh, o).mSurface;
}

// Every output point lies where the input point it stands for does, and the
// faces are the same triangles in space.
void snm_same_geometry(const Mesh& rIn, const Mesh& rOut) {
    const rf::TriTable a = rf::table_of(rIn), b = rf::table_of(rOut);
    ASSERT_EQ(a.mTriangles.size(), b.mTriangles.size());
    for (std::size_t t = 0; t < a.mTriangles.size(); ++t)
        for (std::size_t k = 0; k < 3; ++k)
            EXPECT_EQ(a.mPoints[static_cast<std::size_t>(a.mTriangles[t][k])],
                      b.mPoints[static_cast<std::size_t>(b.mTriangles[t][k])]);
}

TEST(SplitNonManifold, TouchingCubesPart) {
    const Mesh in = rf::t09_touching_cubes();
    const RepairStepResult r = split_non_manifold(in);
    EXPECT_EQ(r.mMesh.NumPoints(), in.NumPoints() + 1);
    EXPECT_EQ(r.Count("num_non_manifold_vertices_before"), 1);
    EXPECT_EQ(r.Count("num_non_manifold_vertices_after"), 0);
    EXPECT_EQ(r.Count("num_vertices_split"), 1);
    EXPECT_FALSE(r.mUnchanged);
    snm_same_geometry(in, r.mMesh);
    const auto s = snm_surface(r.mMesh);
    EXPECT_EQ(s.mNumComponents, 2);
    EXPECT_EQ(s.mEulerCharacteristic, 4);
    EXPECT_TRUE(s.mIsManifold);
    EXPECT_TRUE(s.mIsWatertight);
}

TEST(SplitNonManifold, FinLeavesOneSheetAndOneFace) {
    const Mesh in = rf::t10_fin();
    const RepairStepResult r = split_non_manifold(in);
    snm_same_geometry(in, r.mMesh);
    EXPECT_EQ(r.Count("num_non_manifold_edges_before"), 1);
    EXPECT_EQ(r.Count("num_non_manifold_edges_after"), 0);
    EXPECT_EQ(r.Count("num_points_added"), 2);
    const auto s = snm_surface(r.mMesh);
    EXPECT_TRUE(s.mIsManifold);
    EXPECT_EQ(s.mNumComponents, 2);
    // Faces 0 and 1 run the shared edge opposite ways and so do 1 and 2; both
    // enclose half a turn or a quarter: 1 and 2 are the closer pair.
    const rf::TriTable t = rf::table_of(r.mMesh);
    EXPECT_NE(t.mTriangles[0][0], t.mTriangles[1][1]);
    EXPECT_EQ(t.mTriangles[1][0], t.mTriangles[2][1]);
    EXPECT_EQ(t.mTriangles[1][1], t.mTriangles[2][0]);
}

TEST(SplitNonManifold, TetrahedraOnAnEdgeStayWhole) {
    const Mesh in = rf::t10_tetrahedra_on_an_edge();
    const RepairStepResult r = split_non_manifold(in);
    snm_same_geometry(in, r.mMesh);
    const auto s = snm_surface(r.mMesh);
    EXPECT_TRUE(s.mIsManifold);
    EXPECT_TRUE(s.mIsWatertight);
    EXPECT_EQ(s.mNumComponents, 2);  // each solid keeps its own two faces
    EXPECT_EQ(s.mEulerCharacteristic, 4);
    EXPECT_EQ(r.Count("num_edges_cut"), 0);
}

// Four quarter-turn wedges round one edge, all angles equal: the solids decide.
TEST(SplitNonManifold, EqualAnglesFollowTheSolid) {
    rf::TriTable t = rf::cube_table();
    t.Append(rf::cube_table(), {1.0, 1.0, 0.0});
    const Mesh soup = rf::to_mesh(t);
    // Weld the shared upright by hand: corners 2 and 6 of the first cube are 0
    // and 4 of the second.
    for (auto& tri : t.mTriangles)
        for (std::int64_t& v : tri)
            v = v == 8 ? 2 : (v == 12 ? 6 : v);
    const Mesh in = rf::to_mesh(t);
    const RepairStepResult r = split_non_manifold(in);
    EXPECT_EQ(r.Count("num_non_manifold_edges_before"), 1);
    const auto s = snm_surface(r.mMesh);
    EXPECT_EQ(s.mNumComponents, 2);
    EXPECT_TRUE(s.mIsWatertight);
    EXPECT_TRUE(s.mIsManifold);
    ASSERT_TRUE(s.mSignedVolume.has_value());
    EXPECT_NEAR(*s.mSignedVolume, 2.0, 1e-12);
}

// A tube whose section is two segments between the same two corners: both pairs
// lie in one fan at either end, so only a cut can part them.
TEST(SplitNonManifold, CutsWhereSplittingTheEndsIsNotEnough) {
    // Two closed fans, apexes 2 and 3, over the "polygon" 0-1-0-1 would share the
    // edge (0, 1) four times.
    rf::TriTable t;
    t.mPoints = {{0, 0, 0}, {1, 0, 0}, {0.5, 1, 0}, {0.5, -1, 0}, {0.5, 0, 1}, {0.5, 0, -1}};
    t.mTriangles = {{0, 1, 2}, {1, 0, 4}, {0, 1, 3}, {1, 0, 5},
                    {1, 4, 2}, {1, 5, 3}, {0, 2, 5}, {0, 3, 4}};
    const RepairStepResult r = split_non_manifold(rf::to_mesh(t));
    EXPECT_EQ(r.Count("num_non_manifold_edges_after"), 0);
    EXPECT_EQ(r.Count("num_non_manifold_vertices_after"), 0);
    EXPECT_TRUE(snm_surface(r.mMesh).mIsManifold);
    EXPECT_EQ(r.mMesh.Cells(0).NumCells(), 8u);
}

TEST(SplitNonManifold, OneKindAtATime) {
    SplitNonManifoldOptions edges_only;
    edges_only.mVertices = false;
    EXPECT_TRUE(split_non_manifold(rf::t09_touching_cubes(), edges_only).mUnchanged);
    EXPECT_EQ(split_non_manifold(rf::t10_fin(), edges_only).Count("num_non_manifold_edges_after"),
              0);
    SplitNonManifoldOptions vertices_only;
    vertices_only.mEdges = false;
    EXPECT_TRUE(split_non_manifold(rf::t10_fin(), vertices_only).mUnchanged);
    EXPECT_FALSE(split_non_manifold(rf::t09_touching_cubes(), vertices_only).mUnchanged);
}

TEST(SplitNonManifold, IsIdempotentAndLeavesACleanMeshAlone) {
    EXPECT_TRUE(split_non_manifold(rf::t14_torus()).mUnchanged);
    for (const Mesh& r_mesh : {rf::t09_touching_cubes(), rf::t10_fin()}) {
        const RepairStepResult once = split_non_manifold(r_mesh);
        const RepairStepResult twice = split_non_manifold(once.mMesh);
        EXPECT_TRUE(twice.mUnchanged);
        EXPECT_EQ(rf::table_of(twice.mMesh).mTriangles, rf::table_of(once.mMesh).mTriangles);
    }
}

TEST(SplitNonManifold, CarriesDataAndRegions) {
    Mesh in = rf::t09_touching_cubes();
    std::vector<double> heat(in.NumPoints());
    for (std::size_t i = 0; i < heat.size(); ++i)
        heat[i] = 10.0 * static_cast<double>(i);
    in.AddPointData("heat", mt::data_array(heat));
    in.AddRegion({"tip", meshioplusplus::RegionKind::Point, 0, 1, rf::ids_array({3, 6})});
    SplitNonManifoldOptions o;
    o.mRecordParentIds = true;
    const RepairStepResult r = split_non_manifold(in, o);
    const auto last = static_cast<std::int64_t>(in.NumPoints());
    EXPECT_EQ(r.mMesh.PointData("heat").As<double>()[last], 60.0);
    EXPECT_EQ(r.mMesh.PointData("repair:source_point").As<std::int64_t>()[last], 6);
    ASSERT_EQ(r.mMesh.NumRegions(), 1u);
    const auto& region = r.mMesh.Region(0);
    EXPECT_EQ(std::vector<std::int64_t>(region.Entries(), region.Entries() + region.NumEntries()),
              (std::vector<std::int64_t>{3, 6, last}));
}

TEST(SplitNonManifold, PassesVolumeCellsAndRefusesCurvedOnes) {
    const RepairStepResult r = split_non_manifold(rf::t18_mixed());
    EXPECT_TRUE(r.mUnchanged);
    ASSERT_EQ(r.mSkipped.size(), 2u);
    EXPECT_EQ(r.mSkipped[0].mWhat, "12 tetra cells");
    const Mesh curved =
        mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {.5, 0, 0}, {.5, .5, 0}, {0, .5, 0}},
                      "triangle6", {{0, 1, 2, 3, 4, 5}});
    EXPECT_THROW(split_non_manifold(curved), std::invalid_argument);
}

}  // namespace
