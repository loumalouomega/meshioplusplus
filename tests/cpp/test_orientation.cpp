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
// Tests for the orientation of surfaces and volume cells: repair's `orient`, and
// fix_cell_orientation.

// System includes
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/fix_cell_orientation.hpp"
#include "meshioplusplus/operations/repair.hpp"
#include "repair_fixtures.hpp"

// Project includes (private, not installed)
#include "../../src/cpp/src/detail/surface_outward.hpp"

namespace {

using meshioplusplus::fix_cell_orientation;
using meshioplusplus::Mesh;
using meshioplusplus::RepairOptions;
using meshioplusplus::RepairResult;
using meshioplusplus::RepairStepResult;
using meshioplusplus::detail::orient_surface_cells;
namespace rf = repair_fixtures;

meshioplusplus::DiagnoseReport ori_diagnose(const Mesh& rMesh) {
    meshioplusplus::DiagnoseOptions o;
    o.mCheckIntersections = false;
    o.mQuality = false;
    return meshioplusplus::diagnose(rMesh, o);
}

RepairResult ori_repair(const Mesh& rMesh, const char* pOrient) {
    RepairOptions o;
    o.mOrient = pOrient;
    o.mFillHoles = false;
    return meshioplusplus::repair(rMesh, o);
}

TEST(OrientSurface, OneFlippedFaceIsTurnedBack) {
    const RepairStepResult r = orient_surface_cells(rf::t06_flipped_triangle(), false);
    EXPECT_EQ(r.Count("num_flipped"), 1);
    EXPECT_EQ(r.Count("num_inconsistent_edges_before"), 3);
    EXPECT_EQ(r.Count("num_inconsistent_edges_after"), 0);
    EXPECT_EQ(rf::table_of(r.mMesh).mTriangles.size(), 12u);
    EXPECT_TRUE(orient_surface_cells(r.mMesh, true).mUnchanged);
}

TEST(OrientSurface, OutwardTurnsTheInsideOutCubeOnly) {
    EXPECT_TRUE(orient_surface_cells(rf::t07_inside_out_cube(), false).mUnchanged);
    const RepairStepResult r = orient_surface_cells(rf::t07_inside_out_cube(), true);
    EXPECT_EQ(r.Count("num_components_turned"), 1);
    EXPECT_NEAR(ori_diagnose(r.mMesh).mSurface->mSignedVolume.value_or(0.0), 1.0, 1e-12);
}

TEST(OrientSurface, ACavityFacesInward) {
    for (const bool inward : {false, true}) {
        const Mesh in = rf::t08_nested_spheres(inward);
        const RepairStepResult r = orient_surface_cells(in, true);
        EXPECT_EQ(r.Count("num_components_turned"), inward ? 0 : 1);
        EXPECT_EQ(r.Count("num_cavities"), 1);
        EXPECT_EQ(ori_diagnose(r.mMesh).mSurface->mNumInsideOutComponents, 0);
        const RepairResult via_repair = ori_repair(in, "outward");
        EXPECT_EQ(via_repair.mNumOrientedOutward, inward ? 0 : 1);
        EXPECT_EQ(ori_diagnose(via_repair.mMesh).mSurface->mNumInsideOutComponents, 0);
    }
    // The default turns every component outward, as it always has.
    const RepairResult plain = meshioplusplus::repair(rf::t08_nested_spheres(true));
    EXPECT_EQ(plain.mNumOrientedOutward, 1);
}

TEST(OrientSurface, OpenComponentsFaceAwayFromWhatTheyWrap) {
    rf::TriTable box = rf::table_of(rf::t04_open_box());
    EXPECT_TRUE(orient_surface_cells(rf::to_mesh(box), true).mUnchanged);
    for (auto& t : box.mTriangles)
        std::swap(t[1], t[2]);
    const RepairStepResult r = orient_surface_cells(rf::to_mesh(box), true);
    EXPECT_EQ(r.Count("num_components_turned"), 1);
    const RepairStepResult sheet = orient_surface_cells(rf::t15_open_grid(), true);
    EXPECT_TRUE(sheet.mUnchanged);
    EXPECT_EQ(sheet.Count("num_undecided"), 1);
}

TEST(OrientSurface, RepairsOrientOption) {
    EXPECT_EQ(ori_repair(rf::t06_flipped_triangle(), "none").mNumFlipped, 0);
    EXPECT_EQ(ori_repair(rf::t06_flipped_triangle(), "consistent").mNumFlipped, 1);
    EXPECT_EQ(ori_repair(rf::t07_inside_out_cube(), "consistent").mNumFlipped, 0);
    EXPECT_EQ(ori_repair(rf::t07_inside_out_cube(), "outward").mNumFlipped, 12);
    EXPECT_THROW(ori_repair(rf::t01_cube(), "sideways"), std::invalid_argument);
}

TEST(FixCellOrientation, TurnsEveryMirroredType) {
    for (const char* type : {"tetra", "pyramid", "wedge", "hexahedron"}) {
        const Mesh in = rf::t16_solid(type);
        const RepairStepResult r = fix_cell_orientation(in);
        EXPECT_EQ(r.Count("num_flipped"), 1) << type;
        const auto report = ori_diagnose(r.mMesh);
        ASSERT_TRUE(report.mVolume.has_value());
        for (const auto& [name, count] : report.mVolume->mNumInvertedCells)
            EXPECT_EQ(count, 0) << type;
        EXPECT_TRUE(fix_cell_orientation(r.mMesh).mUnchanged) << type;
        EXPECT_TRUE(fix_cell_orientation(rf::t16_solid(type, false)).mUnchanged) << type;
    }
}

TEST(FixCellOrientation, QuadraticCellsKeepTheirMidNodesInPlace) {
    // A mirrored tetra10: its first four nodes 0 2 1 3 of a good one.
    const std::vector<std::vector<double>> p = {{0, 0, 0}, {0, 2, 0}, {2, 0, 0}, {0, 0, 2},
                                                {0, 1, 0}, {1, 1, 0}, {1, 0, 0}, {0, 0, 1},
                                                {0, 1, 1}, {1, 0, 1}};
    const Mesh in = mt::make_mesh(p, "tetra10", {{0, 1, 2, 3, 4, 5, 6, 7, 8, 9}});
    const RepairStepResult r = fix_cell_orientation(in);
    EXPECT_EQ(r.Count("num_flipped"), 1);
    const std::int64_t* c = r.mMesh.Cells(0).Conn().As<std::int64_t>();
    const auto mid = [&](int M, int A, int B) {
        for (std::size_t d = 0; d < 3; ++d)
            EXPECT_DOUBLE_EQ(
                2.0 * p[static_cast<std::size_t>(c[M])][d],
                p[static_cast<std::size_t>(c[A])][d] + p[static_cast<std::size_t>(c[B])][d]);
    };
    mid(4, 0, 1);
    mid(5, 1, 2);
    mid(6, 2, 0);
    mid(7, 0, 3);
    mid(8, 1, 3);
    mid(9, 2, 3);
}

TEST(FixCellOrientation, LeavesATangledCellToUntangle) {
    const RepairStepResult r = fix_cell_orientation(rf::t17_tangled_hexahedron());
    EXPECT_TRUE(r.mUnchanged);
    EXPECT_EQ(r.Count("num_tangled"), 1);
    ASSERT_EQ(r.mExamples.size(), 1u);
    EXPECT_EQ(r.mExamples[0].mIds, std::vector<std::int64_t>{0});
    ASSERT_EQ(r.mWarnings.size(), 1u);
    EXPECT_NE(r.mWarnings[0].find("untangle"), std::string::npos);
}

TEST(FixCellOrientation, TypesDataAndSides) {
    Mesh in = rf::t16_solid("tetra");
    in.AddCellData("id", {mt::data_array(std::vector<double>{7.0})});
    meshioplusplus::NDArray side(meshioplusplus::DType::Int64, {1, 2});
    side.As<std::int64_t>()[1] = 1;
    in.AddRegion({"face", meshioplusplus::RegionKind::Side, 2, 1, side});
    meshioplusplus::FixCellOrientationOptions o;
    o.mTypes = {"hexahedron"};
    EXPECT_TRUE(fix_cell_orientation(in, o).mUnchanged);
    o.mTypes = {"triangle"};
    EXPECT_THROW(fix_cell_orientation(in, o), std::invalid_argument);
    const RepairStepResult r = fix_cell_orientation(in);
    EXPECT_EQ(r.mMesh.CellData("id", 0).As<double>()[0], 7.0);
    EXPECT_EQ(r.mMesh.Region(0).NumEntries(), 1u);
}

}  // namespace
