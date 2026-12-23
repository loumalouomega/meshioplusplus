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
// Tests for stitch: the soup, the box without a lid, the T-junction and the joins
// it must refuse.

// System includes
#include <cstdint>
#include <stdexcept>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/stitch.hpp"
#include "repair_fixtures.hpp"

namespace {

using meshioplusplus::Mesh;
using meshioplusplus::RepairStepResult;
using meshioplusplus::stitch;
using meshioplusplus::StitchOptions;
namespace rf = repair_fixtures;

meshioplusplus::DiagnoseSurface sti_surface(const Mesh& rMesh) {
    meshioplusplus::DiagnoseOptions o;
    o.mCheckIntersections = false;
    o.mQuality = false;
    return *meshioplusplus::diagnose(rMesh, o).mSurface;
}

TEST(Stitch, ClosesTheSoup) {
    const RepairStepResult r = stitch(rf::t02_cube_soup());
    EXPECT_EQ(r.mMesh.NumPoints(), 8u);
    EXPECT_EQ(r.Count("num_boundary_edges_before"), 36);
    EXPECT_EQ(r.Count("num_boundary_edges_after"), 0);
    EXPECT_GE(r.Count("num_edges_stitched"), 8);
    EXPECT_TRUE(sti_surface(r.mMesh).mIsWatertight);
    EXPECT_TRUE(stitch(r.mMesh).mUnchanged);
}

TEST(Stitch, TheToleranceDecides) {
    // T3's gaps are wider than the default tolerance.
    StitchOptions o;
    o.mTolerance = 1e-12;
    EXPECT_FALSE(sti_surface(stitch(rf::t03_jittered_soup(), o).mMesh).mIsWatertight);
    o.mTolerance = 1e-3;
    EXPECT_TRUE(sti_surface(stitch(rf::t03_jittered_soup(), o).mMesh).mIsWatertight);
    o.mTolerance = 1e-3;
    o.mRelative = false;
    EXPECT_TRUE(sti_surface(stitch(rf::t03_jittered_soup(), o).mMesh).mIsWatertight);
    o.mTolerance = -1.0;
    EXPECT_THROW(stitch(rf::t02_cube_soup(), o), std::invalid_argument);
}

TEST(Stitch, CutsTheLongSideOfATJunction) {
    const RepairStepResult r = stitch(rf::t11_t_junction());
    EXPECT_EQ(r.Count("num_t_junctions_split"), 1);
    EXPECT_EQ(r.Count("num_edges_stitched"), 2);
    EXPECT_EQ(r.mMesh.NumPoints(), 5u);
    EXPECT_EQ(r.mMesh.Cells(0).NumCells(), 4u);
    const auto s = sti_surface(r.mMesh);
    EXPECT_EQ(s.mNumTJunctions, 0);
    EXPECT_EQ(s.mNumBoundaryEdges, 4);
    EXPECT_TRUE(s.mIsManifold);
    EXPECT_TRUE(s.mIsOriented);
    EXPECT_TRUE(stitch(r.mMesh).mUnchanged);
    StitchOptions o;
    o.mTJunctions = false;
    EXPECT_TRUE(stitch(rf::t11_t_junction(), o).mUnchanged);
}

// A long edge against a fan of 64: one round of cuts, not 63.
TEST(Stitch, ManyJunctionsOnOneEdge) {
    constexpr std::int64_t n = 64;
    std::vector<std::vector<double>> points = {{0, 0, 0}, {1, 0, 0}, {0.5, 1, 0}, {0.5, -1, 0}};
    std::vector<std::vector<std::int64_t>> cells = {{0, 1, 2}};
    for (std::int64_t k = 0; k <= n; ++k)
        points.push_back({static_cast<double>(k) / static_cast<double>(n), 0, 0});
    for (std::int64_t k = 0; k < n; ++k)
        cells.push_back({5 + k, 4 + k, 3});
    const RepairStepResult r = stitch(mt::make_mesh(points, "triangle", cells));
    EXPECT_EQ(r.Count("num_t_junctions_split"), n - 1);
    EXPECT_LE(r.Count("rounds"), 4);
    EXPECT_EQ(r.mMesh.NumPoints(), static_cast<std::size_t>(4 + n - 1));
    EXPECT_EQ(sti_surface(r.mMesh).mNumBoundaryEdges, 4);
}

TEST(Stitch, AQuadGainsACorner) {
    Mesh m;
    m.AssignPoints(rf::points_array({{0, 0, 0},
                                     {2, 0, 0},
                                     {2, 1, 0},
                                     {0, 1, 0},
                                     {1, 0, 0},
                                     {0, -1, 0},
                                     {1, -1, 0},
                                     {2, -1, 0}}));
    meshioplusplus::NDArray conn(meshioplusplus::DType::Int64, {3, 4});
    const std::int64_t ids[12] = {0, 1, 2, 3, 5, 6, 4, 0, 6, 7, 1, 4};
    std::copy(ids, ids + 12, conn.As<std::int64_t>());
    m.AddCellBlock("quad", std::move(conn));
    const RepairStepResult r = stitch(m);
    EXPECT_EQ(r.Count("num_t_junctions_split"), 1);
    EXPECT_EQ(std::string(r.mMesh.Cells(0).Type()), "polygon");
    EXPECT_EQ(r.mMesh.Cells(0).RowSize(0), 5u);
    EXPECT_EQ(sti_surface(r.mMesh).mNumTJunctions, 0);
}

TEST(Stitch, RefusesAThirdFaceAndSaysSo) {
    // Three triangles on one edge, each on points of its own.
    const Mesh fan = mt::make_mesh({{0, 0, 0},
                                    {1, 0, 0},
                                    {0, 1, 0},
                                    {0, 0, 0},
                                    {1, 0, 0},
                                    {0, -1, 0},
                                    {0, 0, 0},
                                    {1, 0, 0},
                                    {0, 0, 1}},
                                   "triangle", {{0, 1, 2}, {4, 3, 5}, {7, 6, 8}});
    const RepairStepResult r = stitch(fan);
    EXPECT_EQ(r.Count("num_edges_stitched"), 1);
    EXPECT_EQ(sti_surface(r.mMesh).mNumNonManifoldEdges, 0);
    // Edges that run the same way are pointed at orient.
    const Mesh same =
        mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 0}, {1, 0, 0}, {0, -1, 0}},
                      "triangle", {{0, 1, 2}, {3, 4, 5}});
    const RepairStepResult s = stitch(same);
    EXPECT_TRUE(s.mUnchanged);
    EXPECT_EQ(s.Count("num_same_direction"), 2);
    EXPECT_FALSE(s.mWarnings.empty());
}

TEST(Stitch, WithinAComponentOnly) {
    StitchOptions o;
    o.mOnlyWithinComponent = true;
    EXPECT_TRUE(stitch(rf::t02_cube_soup(), o).mUnchanged);
}

TEST(Stitch, KeepsTheFirstPointsDataAndTheRegions) {
    Mesh in = rf::t02_cube_soup();
    std::vector<double> id(in.NumPoints());
    for (std::size_t i = 0; i < id.size(); ++i)
        id[i] = static_cast<double>(i);
    in.AddPointData("id", mt::data_array(id));
    in.AddRegion({"last", meshioplusplus::RegionKind::Cell, 2, 1, rf::ids_array({11})});
    const RepairStepResult r = stitch(in);
    const std::int64_t* map = r.mPointMap.As<std::int64_t>();
    for (std::size_t i = 0; i < in.NumPoints(); ++i)
        EXPECT_LE(r.mMesh.PointData("id").As<double>()[map[i]], static_cast<double>(i));
    EXPECT_EQ(r.mMesh.Region(0).Entries()[0], 11);
}

}  // namespace
