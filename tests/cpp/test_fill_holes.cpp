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
// Tests for fill_holes: the open box, the cut sphere and the sheet of
// repair_fixtures.hpp, the loops it must leave alone, and the data of a patch.

// System includes
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/fill_holes.hpp"
#include "repair_fixtures.hpp"

namespace {

using meshioplusplus::fill_holes;
using meshioplusplus::FillHolesOptions;
using meshioplusplus::Mesh;
using meshioplusplus::RepairFillStyle;
using meshioplusplus::RepairStepResult;
namespace rf = repair_fixtures;

meshioplusplus::DiagnoseSurface fht_surface(const Mesh& rMesh) {
    meshioplusplus::DiagnoseOptions o;
    o.mCheckIntersections = false;
    o.mQuality = false;
    return *meshioplusplus::diagnose(rMesh, o).mSurface;
}

FillHolesOptions fht_any_size(RepairFillStyle Style = RepairFillStyle::Curved) {
    FillHolesOptions o;
    o.mMaxHoleSize = 0.0;
    o.mFillStyle = Style;
    return o;
}

TEST(FillHoles, ClosesTheOpenBoxFlat) {
    for (const auto style :
         {RepairFillStyle::Fan, RepairFillStyle::Flat, RepairFillStyle::Curved}) {
        const RepairStepResult r = fill_holes(rf::t04_open_box(), fht_any_size(style));
        EXPECT_EQ(r.Count("num_holes"), 1);
        EXPECT_EQ(r.Count("num_holes_filled"), 1);
        EXPECT_EQ(r.Count("num_boundary_edges_before"), 4);
        EXPECT_EQ(r.Count("num_boundary_edges_after"), 0);
        const auto s = fht_surface(r.mMesh);
        EXPECT_TRUE(s.mIsWatertight);
        EXPECT_EQ(s.mEulerCharacteristic, 2);
        EXPECT_NEAR(s.mSignedVolume.value_or(0.0), 1.0, 1e-12);
        EXPECT_EQ(r.Count("num_points_added"), style == RepairFillStyle::Fan ? 1 : 0);
    }
}

TEST(FillHoles, TheDefaultSizeLimitLeavesABigHoleOpen) {
    const RepairStepResult r = fill_holes(rf::t04_open_box());
    EXPECT_TRUE(r.mUnchanged);
    EXPECT_EQ(r.Count("num_holes_skipped"), 1);
    ASSERT_EQ(r.mSkipped.size(), 1u);
    EXPECT_EQ(r.mSkipped[0].mReason, "wider than max_hole_size");
    // The sheet of T15, whose border is a loop of 16 edges.
    EXPECT_TRUE(fill_holes(rf::t15_open_grid()).mUnchanged);
    FillHolesOptions edges = fht_any_size();
    edges.mMaxHoleEdges = 15;
    EXPECT_TRUE(fill_holes(rf::t15_open_grid(), edges).mUnchanged);
}

double fht_distance_to_sphere(const Mesh& rMesh) {
    double worst = 0.0;
    const rf::TriTable t = rf::table_of(rMesh);
    for (const auto& p : t.mPoints)
        worst = std::max(worst, std::abs(1.0 - std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2])));
    return worst;
}

TEST(FillHoles, ACurvedPatchContinuesTheSphere) {
    const Mesh cut = rf::t05_cut_sphere();
    const RepairStepResult curved = fill_holes(cut, fht_any_size());
    const auto s = fht_surface(curved.mMesh);
    EXPECT_TRUE(s.mIsWatertight);
    EXPECT_EQ(s.mEulerCharacteristic, 2);
    EXPECT_GT(curved.Count("num_points_added"), 10);
    EXPECT_LT(fht_distance_to_sphere(curved.mMesh), 0.05);
    const double fan =
        fht_distance_to_sphere(fill_holes(cut, fht_any_size(RepairFillStyle::Fan)).mMesh);
    EXPECT_LT(fht_distance_to_sphere(curved.mMesh), fan);
}

// A flat plate with two square holes that touch at one point.
Mesh fht_touching_holes() {
    Mesh grid = rf::t15_open_grid(4);
    rf::TriTable t = rf::table_of(grid);
    std::vector<std::array<std::int64_t, 3>> kept;
    for (std::size_t c = 0; c < t.mTriangles.size(); ++c) {
        const std::size_t square = c / 2;
        if (square != 5 && square != 10)  // (1, 1) and (2, 2)
            kept.push_back(t.mTriangles[c]);
    }
    t.mTriangles = kept;
    return rf::to_mesh(t);
}

TEST(FillHoles, HolesTouchingAtAPointAreTwoHoles) {
    FillHolesOptions o = fht_any_size();
    o.mMaxHoleEdges = 4;
    const RepairStepResult r = fill_holes(fht_touching_holes(), o);
    EXPECT_EQ(r.Count("num_holes"), 3);  // the two, and the border
    EXPECT_EQ(r.Count("num_holes_filled"), 2);
    EXPECT_EQ(r.Count("num_faces_added"), 4);
    const auto s = fht_surface(r.mMesh);
    EXPECT_EQ(s.mNumBoundaryEdges, 16);
    EXPECT_TRUE(s.mIsManifold);
    EXPECT_TRUE(s.mIsOriented);
}

TEST(FillHoles, NeverGivesAnEdgeAThirdFace) {
    // The triangulated cube minus one side of which one diagonal still exists as
    // an edge elsewhere: two triangles behind the hole use (4, 6).
    rf::TriTable t = rf::cube_table();
    t.mTriangles.erase(t.mTriangles.begin() + 2, t.mTriangles.begin() + 4);
    t.mPoints.push_back({0.5, 0.5, 0.5});
    t.mTriangles.push_back({4, 6, 8});
    const RepairStepResult r = fill_holes(rf::to_mesh(t), fht_any_size());
    EXPECT_GE(r.Count("num_holes_filled"), 1);
    const auto s = fht_surface(r.mMesh);
    EXPECT_EQ(s.mNumNonManifoldEdges, 0);
}

TEST(FillHoles, LeavesASingleTriangleAndASeamAlone) {
    const Mesh one = mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, "triangle", {{0, 1, 2}});
    const RepairStepResult r = fill_holes(one, fht_any_size());
    EXPECT_TRUE(r.mUnchanged);
    EXPECT_EQ(r.mSkipped.at(0).mReason, "the border of a single triangle");
    // T11's seam lies on one line, inside a border that encloses an area; as two
    // sheets closed at the ends it would be a hole of no width. Build one: a flat
    // square cut along its middle, the ends of the cut shared.
    const Mesh slit = mt::make_mesh(
        {{0, 0, 0},
         {3, 0, 0},
         {3, 2, 0},
         {0, 2, 0},
         {1, 1, 0},
         {2, 1, 0},
         {1.5, 1, 0},
         {1.5, 1, 0}},
        "triangle",
        {{0, 1, 6}, {0, 6, 4}, {1, 5, 6}, {0, 4, 3}, {1, 2, 5}, {2, 3, 7}, {2, 7, 5}, {3, 4, 7}});
    FillHolesOptions o = fht_any_size();
    o.mMaxHoleEdges = 0;
    o.mMaxHoleSize = 0.5;
    const RepairStepResult seam = fill_holes(slit, o);
    EXPECT_EQ(seam.Count("num_holes"), 2);
    EXPECT_TRUE(seam.mUnchanged);
}

TEST(FillHoles, ReportsLoopsThatDoNotClose) {
    rf::TriTable t = rf::table_of(rf::t04_open_box());
    std::swap(t.mTriangles[3][1], t.mTriangles[3][2]);  // a side on the rim, turned
    const RepairStepResult r = fill_holes(rf::to_mesh(t), fht_any_size());
    EXPECT_GE(r.Count("num_holes_skipped"), 1);
    EXPECT_FALSE(r.mSkipped.empty());
}

TEST(FillHoles, KeepsNamedBoundariesOpen) {
    Mesh in = rf::t04_open_box();
    in.AddRegion({"rim", meshioplusplus::RegionKind::Point, 0, 1, rf::ids_array({4, 5, 6, 7})});
    FillHolesOptions o = fht_any_size();
    o.mKeepBoundaries = {"rim"};
    EXPECT_TRUE(fill_holes(in, o).mUnchanged);
    o.mKeepBoundaries = {"nothing"};
    EXPECT_THROW(fill_holes(in, o), std::invalid_argument);
}

TEST(FillHoles, FillsInDataAndRegions) {
    Mesh in = rf::t05_cut_sphere();
    const std::size_t n = in.NumPoints(), cells = in.Cells(0).NumCells();
    std::vector<double> z(n), area(cells, 2.0);
    std::vector<std::int32_t> tag(cells);
    for (std::size_t i = 0; i < n; ++i)
        z[i] = in.Points().As<double>()[3 * i + 2];
    for (std::size_t c = 0; c < cells; ++c)
        tag[c] = static_cast<std::int32_t>(c) + 1;
    in.AddPointData("z", mt::data_array(z));
    in.AddCellData("area", {mt::data_array(area)});
    in.AddCellData("tag", {mt::int_data_array(tag)});
    FillHolesOptions o = fht_any_size();
    o.mRegionForNewCells = "patch";
    o.mRecordParentIds = true;
    const RepairStepResult r = fill_holes(in, o);
    ASSERT_EQ(r.mMesh.NumCellBlocks(), 2u);
    const std::size_t added = r.mMesh.Cells(1).NumCells();
    EXPECT_EQ(static_cast<std::int64_t>(added), r.Count("num_faces_added"));
    for (std::size_t c = 0; c < added; ++c) {
        EXPECT_TRUE(std::isnan(r.mMesh.CellData("area", 1).As<double>()[c]));
        EXPECT_GT(meshioplusplus::detail::read_int(r.mMesh.CellData("tag", 1), c), 0);
        EXPECT_EQ(meshioplusplus::detail::read_int(r.mMesh.CellData("repair:created", 1), c), 1);
        EXPECT_EQ(r.mMesh.CellData("repair:parent_cell", 1).As<std::int64_t>()[c], -1);
    }
    for (std::size_t c = 0; c < cells; ++c)
        EXPECT_EQ(meshioplusplus::detail::read_int(r.mMesh.CellData("repair:created", 0), c), 0);
    // Blended between points of the rim, so within its range.
    const double* p = r.mMesh.PointData("z").As<double>();
    EXPECT_EQ(std::vector<double>(p, p + n), z);
    const double top = *std::max_element(z.begin(), z.end());
    for (std::size_t i = n; i < r.mMesh.NumPoints(); ++i) {
        EXPECT_LE(p[i], top + 1e-12);
        EXPECT_GT(p[i], 0.5);
    }
    ASSERT_EQ(r.mMesh.NumRegions(), 1u);
    EXPECT_EQ(r.mMesh.Region(0).mName, "patch");
    EXPECT_EQ(r.mMesh.Region(0).Entries()[0], static_cast<std::int64_t>(cells));
    EXPECT_EQ(r.mMesh.Region(0).NumEntries(), added);
}

TEST(FillHoles, IsIdempotent) {
    const RepairStepResult once = fill_holes(rf::t05_cut_sphere(), fht_any_size());
    const RepairStepResult twice = fill_holes(once.mMesh, fht_any_size());
    EXPECT_TRUE(twice.mUnchanged);
    EXPECT_EQ(twice.Count("num_holes"), 0);
    EXPECT_EQ(twice.mMesh.NumPoints(), once.mMesh.NumPoints());
}

}  // namespace
