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
// What the meshers that start from a grid lose of a skin, and that they say so
// (src/cpp/src/detail/lost_detail.*, octree_mesh, remesh_volume, tetrahedralize).

// System includes
#include <algorithm>
#include <array>
#include <cstdint>
#include <string>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/src/detail/lost_detail.hpp"
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/surface_distance.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/operations/octree_mesh.hpp"
#include "meshioplusplus/operations/remesh_volume.hpp"
#include "meshioplusplus/operations/surface.hpp"
#include "meshioplusplus/operations/tetrahedralize.hpp"

namespace {

namespace mio = meshioplusplus;
namespace d = meshioplusplus::detail;

// The skin of some of the boxes of a grid with these lines, by their (i, j, k).
mio::Mesh ldt_boxes(const std::vector<double>& rX, const std::vector<double>& rY,
                    const std::vector<double>& rZ,
                    const std::vector<std::array<std::size_t, 3>>& rBoxes) {
    std::vector<std::vector<double>> points;
    for (const double x : rX)
        for (const double y : rY)
            for (const double z : rZ)
                points.push_back({x, y, z});
    const auto at = [&](std::size_t I, std::size_t J, std::size_t K) {
        return static_cast<std::int64_t>((I * rY.size() + J) * rZ.size() + K);
    };
    std::vector<std::vector<std::int64_t>> cells;
    for (const auto& [i, j, k] : rBoxes)
        cells.push_back({at(i, j, k), at(i + 1, j, k), at(i + 1, j + 1, k), at(i, j + 1, k),
                         at(i, j, k + 1), at(i + 1, j, k + 1), at(i + 1, j + 1, k + 1),
                         at(i, j + 1, k + 1)});
    mio::ConvertCellsOptions triangles;
    triangles.mMode = mio::ConvertCellsMode::Simplexify;
    return mio::convert_cells(mio::extract_surface(mt::make_mesh(points, "hexahedron", cells)),
                              triangles)
        .mMesh;
}

// A block with a fin of thickness `Thick` on it.
mio::Mesh ldt_finned(double Thick) {
    const double a = 0.5 - Thick / 2, b = 0.5 + Thick / 2;
    return ldt_boxes({0.0, a, b, 1.0}, {0.0, 1.0}, {0.0, 0.4, 1.0},
                     {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {1, 0, 1}});
}

// Three sides of a square ring, its ends `Gap` apart; closed, with a gap of 0.
mio::Mesh ldt_ring(double Gap) {
    const double c = 0.7;
    std::vector<double> y{0.0, 0.4, c - Gap / 2, c + Gap / 2, 1.0, 1.4};
    std::vector<std::array<std::size_t, 3>> boxes;
    for (std::size_t j = 0; j < 5; ++j) {
        boxes.push_back({0, j, 0});
        if (j == 0 || j == 4)
            boxes.push_back({1, j, 0});
        if (j != 2 || Gap <= 0.0)
            boxes.push_back({2, j, 0});
    }
    if (Gap <= 0.0) {
        y = {0.0, 0.4, 0.6, 0.8, 1.0, 1.4};
    }
    return ldt_boxes({0.0, 0.4, 1.0, 1.4}, y, {0.0, 0.4}, boxes);
}

d::LostDetail ldt_lost(const mio::Mesh& rSkin, const mio::Mesh& rMesh, double Cell) {
    const d::TriangleSoup skin = d::build_triangle_soup(rSkin, ""),
                          mesh = d::build_triangle_soup(rMesh, "");
    return d::lost_detail({skin.mPoints, skin.mVertices}, {mesh.mPoints, mesh.mVertices}, Cell);
}

std::size_t ldt_count(const std::vector<std::string>& rWarnings) {
    return static_cast<std::size_t>(
        std::count_if(rWarnings.begin(), rWarnings.end(), d::is_lost_detail_warning));
}

std::vector<std::string> ldt_octree(const mio::Mesh& rSkin, double Size, bool Hexa = false) {
    mio::OctreeMeshOptions o;
    o.mMinSize = o.mSurfaceSize = Size;
    if (Hexa)
        o.mOutput = mio::OctreeMeshOutput::Hexa;
    return mio::octree_mesh(rSkin, o).mWarnings;
}
std::vector<std::string> ldt_stuffing(const mio::Mesh& rSkin, double Size) {
    mio::RemeshVolumeOptions o;
    o.mCellSize = Size;
    return mio::remesh_volume(rSkin, o).mWarnings;
}
std::vector<std::string> ldt_tetrahedralize(const mio::Mesh& rSkin, double Size) {
    mio::TetrahedralizeOptions o;
    o.mBackend = mio::TetrahedralizeBackend::Octree;
    o.mMaxSize = Size;
    return mio::tetrahedralize(rSkin, o).mWarnings;
}

TEST(LostDetail, MeasuresTheSkinAwayFromTheMesh) {
    const mio::Mesh finned = ldt_finned(0.02);
    const mio::Mesh block = ldt_boxes({0.0, 1.0}, {0.0, 1.0}, {0.0, 0.4}, {{0, 0, 0}});
    const d::LostDetail lost = ldt_lost(finned, block, 0.1);
    // Both sides of the fin, its ends and its top, of all there is.
    const double fin = 2 * 0.6 + 2 * 0.6 * 0.02 + 0.02, rest = 2 * 1.0 + 4 * 0.4 - 0.02;
    EXPECT_NEAR(lost.mShare, fin / (fin + rest), 1e-12);
    EXPECT_GT(lost.mFarthest, 0.35);
    EXPECT_FALSE(lost.mSkinGenus.has_value());  // the counts say that they are the same
    EXPECT_EQ(d::lost_detail_warnings(lost, 0.1).size(), 1U);
    EXPECT_TRUE(d::lost_detail_warnings(ldt_lost(finned, finned, 0.1), 0.1).empty());
}

TEST(LostDetail, CountsTheHolesThroughTheSolid) {
    // The ends are nearer than a cell, so only the hole tells.
    const d::LostDetail lost = ldt_lost(ldt_ring(0.05), ldt_ring(0.0), 0.2);
    EXPECT_EQ(lost.mShare, 0.0);
    EXPECT_EQ(lost.mSkinGenus, 0);
    EXPECT_EQ(lost.mMeshGenus, 1);
    const auto told = d::lost_detail_warnings(lost, 0.2);
    ASSERT_EQ(told.size(), 1U);
    EXPECT_NE(told[0].find("1 in the mesh, 0 in the skin"), std::string::npos) << told[0];
    // An open surface has no such number.
    const d::LostDetail open =
        ldt_lost(mt::open_cylinder(12, 4, 1.0, 1.0), mt::open_cylinder(12, 5, 1.0, 1.0), 0.2);
    EXPECT_FALSE(open.mSkinGenus.has_value());
    EXPECT_TRUE(d::lost_detail_warnings(open, 0.2).empty());
}

TEST(LostDetail, TheMeshersSayWhatTheyLost) {
    const mio::Mesh thin = ldt_finned(0.02), thick = ldt_finned(0.4);
    EXPECT_EQ(ldt_count(ldt_octree(thin, 0.1)), 1U);
    EXPECT_EQ(ldt_count(ldt_octree(thin, 0.1, true)), 1U);
    EXPECT_EQ(ldt_count(ldt_stuffing(thin, 0.1)), 1U);
    EXPECT_EQ(ldt_count(ldt_tetrahedralize(thin, 0.1)), 1U);
    EXPECT_EQ(ldt_count(ldt_octree(thick, 0.1)), 0U);
    EXPECT_EQ(ldt_count(ldt_octree(thick, 0.1, true)), 0U);
    EXPECT_EQ(ldt_count(ldt_stuffing(thick, 0.1)), 0U);
    EXPECT_EQ(ldt_count(ldt_tetrahedralize(thick, 0.1)), 0U);
}

TEST(LostDetail, AnEmptyMeshIsNotSilent) {
    const mio::Mesh sheet = ldt_boxes({0.0, 1.0}, {0.0, 1.0}, {0.43, 0.44}, {{0, 0, 0}});
    for (const auto& r_warnings : {ldt_stuffing(sheet, 0.15), ldt_octree(sheet, 0.15)}) {
        ASSERT_FALSE(r_warnings.empty());
        EXPECT_TRUE(d::is_lost_detail_warning(r_warnings.back())) << r_warnings.back();
    }
}

// The inner shell of two nested regions is the interface between them, which is not lost.
TEST(LostDetail, AnInterfaceStandsForItsShell) {
    const mio::Mesh outer = mt::icosphere(2, 1.0), inner = mt::icosphere(2, 0.5);
    std::vector<std::vector<double>> points;
    std::vector<std::vector<std::int64_t>> faces;
    for (const mio::Mesh* p : {&outer, &inner}) {
        const auto first = static_cast<std::int64_t>(points.size());
        for (std::size_t v = 0; v < p->NumPoints(); ++v)
            points.push_back({d::read_double(p->Points(), 3 * v),
                              d::read_double(p->Points(), 3 * v + 1),
                              d::read_double(p->Points(), 3 * v + 2)});
        for (std::size_t t = 0; t < p->Cells(0).NumCells(); ++t)
            faces.push_back({first + d::read_int(p->Cells(0).Conn(), 3 * t),
                             first + d::read_int(p->Cells(0).Conn(), 3 * t + 1),
                             first + d::read_int(p->Cells(0).Conn(), 3 * t + 2)});
    }
    EXPECT_EQ(ldt_count(ldt_tetrahedralize(mt::make_mesh(points, "triangle", faces), 0.25)), 0U);
}

}  // namespace
