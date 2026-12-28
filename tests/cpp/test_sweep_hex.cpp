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
// sweep_hex (roadmap 16.3).

// System includes
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/check_conformity.hpp"

#include "meshioplusplus/operations/sweep_hex.hpp"
#include "sweep_fixtures.hpp"

using namespace meshioplusplus;

namespace {

/// The skin of a box of Nx by Ny by Nz unit cells with the three regions; its
/// top bulges by Bulge.
Mesh sh_box_skin(int Nx, int Ny, int Nz, double Bulge) {
    std::vector<std::vector<double>> pts;
    std::map<std::array<int, 3>, std::int64_t> id;
    const auto at = [&](int I, int J, int K) {
        const auto [it, fresh] =
            id.emplace(std::array<int, 3>{I, J, K}, static_cast<std::int64_t>(pts.size()));
        if (fresh)
            pts.push_back({static_cast<double>(I), static_cast<double>(J),
                           K + (K == Nz ? Bulge * I * (Nx - I) * J * (Ny - J) : 0.0)});
        return it->second;
    };
    std::vector<std::vector<std::int64_t>> rows;
    std::array<std::vector<std::int64_t>, 3> regions;
    const auto add = [&](std::vector<std::int64_t> Q, std::size_t R) {
        regions[R].push_back(static_cast<std::int64_t>(rows.size()));
        rows.push_back(std::move(Q));
    };
    for (int j = 0; j < Ny; ++j)
        for (int i = 0; i < Nx; ++i) {
            add({at(i, j, 0), at(i, j + 1, 0), at(i + 1, j + 1, 0), at(i + 1, j, 0)}, 0);
            add({at(i, j, Nz), at(i + 1, j, Nz), at(i + 1, j + 1, Nz), at(i, j + 1, Nz)}, 1);
        }
    for (int k = 0; k < Nz; ++k) {
        for (int i = 0; i < Nx; ++i)
            for (const int j : {0, Ny})
                add({at(i, j, k), at(i + 1, j, k), at(i + 1, j, k + 1), at(i, j, k + 1)}, 2);
        for (int j = 0; j < Ny; ++j)
            for (const int i : {0, Nx})
                add({at(i, j, k), at(i, j + 1, k), at(i, j + 1, k + 1), at(i, j, k + 1)}, 2);
    }
    Mesh m = mt::make_mesh(pts, "quad", rows);
    m.AddRegion({"source", RegionKind::Cell, sweep_fixtures::ids(regions[0])});
    m.AddRegion({"target", RegionKind::Cell, sweep_fixtures::ids(regions[1])});
    m.AddRegion({"sides", RegionKind::Cell, sweep_fixtures::ids(regions[2])});
    return m;
}

std::size_t sh_entries(const Mesh& rM, const char* pName, RegionKind Kind) {
    const std::size_t r = rM.FindRegion(pName, Kind);
    return r == Mesh::npos ? 0 : rM.Region(r).NumEntries();
}

}  // namespace

TEST(SweepHex, ABoxIsItsGrid) {
    const Mesh skin = sh_box_skin(4, 3, 5, 0.0);
    SweepHexOptions o;
    o.mRecordLayers = true;
    const SweepHexResult r = sweep_hex(skin, o);
    EXPECT_EQ(r.mNumLayers, 5);
    EXPECT_EQ(r.mNumLoops, 1);
    EXPECT_EQ(r.mNumHexahedra, 60);
    EXPECT_FALSE(r.mTargetCopied);
    EXPECT_EQ(r.mNumNewPoints, 4 * 3 * 2);
    EXPECT_EQ(r.mMesh.NumPoints(), 5u * 4u * 6u);
    EXPECT_NEAR(r.mMinScaledJacobian, 1.0, 1e-9);
    EXPECT_NEAR(sweep_fixtures::total_volume(r.mMesh), 60.0, 1e-9);
    EXPECT_TRUE(r.mWarnings.empty());
    const ConformityResult c = check_conformity(r.mMesh);
    EXPECT_TRUE(c.mConforming);
    EXPECT_EQ(c.mNumBoundaryFacets, 2 * 12 + 14 * 5);
    EXPECT_EQ(sh_entries(r.mMesh, "source", RegionKind::Side), 12u);
    EXPECT_EQ(sh_entries(r.mMesh, "target", RegionKind::Side), 12u);
    EXPECT_EQ(sh_entries(r.mMesh, "sides", RegionKind::Side), 70u);
    EXPECT_EQ(r.mMesh.NumRegions(), 3u);
    EXPECT_TRUE(r.mMesh.HasCellData(kSweepHexLayerName));
}

TEST(SweepHex, TheTwistedTaperedChannel) {
    const Mesh skin = sweep_fixtures::channel_skin(12);
    const SweepHexResult r = sweep_hex(skin);
    EXPECT_EQ(r.mNumLayers, 12);
    EXPECT_EQ(r.mNumLoops, 3);
    EXPECT_FALSE(r.mTargetCopied);
    EXPECT_GT(r.mNumHexahedra, 0);
    EXPECT_GT(r.mNumWedges, 0);
    EXPECT_EQ(r.mNumInvertedPlaced, 0);
    EXPECT_GT(r.mMinScaledJacobian, 0.4);
    const ConformityResult c = check_conformity(r.mMesh);
    EXPECT_TRUE(c.mConforming);
    EXPECT_EQ(c.mNumNonManifoldFacets, 0);
    std::int64_t skin_cells = 0;
    for (std::size_t b = 0; b < skin.NumCellBlocks(); ++b)
        skin_cells += static_cast<std::int64_t>(skin.Cells(b).NumCells());
    EXPECT_EQ(c.mNumBoundaryFacets, skin_cells);
    // The skin's points are the first ones, untouched.
    for (std::size_t i = 0; i < 3 * skin.NumPoints(); ++i)
        ASSERT_EQ(detail::read_double(skin.Points(), i), detail::read_double(r.mMesh.Points(), i));
}

TEST(SweepHex, AnOpenOrCopiedTarget) {
    const Mesh open = sweep_fixtures::channel_skin(12, false);
    SweepHexOptions o;
    o.mTargetRegion.clear();
    const SweepHexResult r = sweep_hex(open, o);
    EXPECT_TRUE(r.mTargetCopied);
    EXPECT_GT(r.mMinScaledJacobian, 0.4);
    EXPECT_TRUE(check_conformity(r.mMesh).mConforming);
    SweepHexOptions copy;
    copy.mCopyTarget = true;
    const SweepHexResult s = sweep_hex(sweep_fixtures::channel_skin(12), copy);
    EXPECT_TRUE(s.mTargetCopied);
    EXPECT_GT(s.mMinScaledJacobian, 0.4);
    EXPECT_EQ(sh_entries(s.mMesh, "target", RegionKind::Side),
              sh_entries(s.mMesh, "source", RegionKind::Side));
    EXPECT_TRUE(check_conformity(s.mMesh).mConforming);
    EXPECT_EQ(check_conformity(s.mMesh).mNumBoundaryFacets,
              check_conformity(r.mMesh).mNumBoundaryFacets);
}

TEST(SweepHex, ACurvedTargetIsMetAndMaterialsAreSwept) {
    Mesh skin = sh_box_skin(6, 6, 4, 0.02);
    // The source's first column of cells is a material of its own.
    std::vector<std::int64_t> left;
    for (std::int64_t j = 0; j < 6; ++j)
        left.push_back(2 * 6 * j);
    skin.AddRegion({"steel", RegionKind::Cell, sweep_fixtures::ids(left)});
    std::vector<double> height;
    for (std::size_t p = 0; p < skin.NumPoints(); ++p)
        height.push_back(detail::read_double(skin.Points(), 3 * p + 2) > 2.0 ? 1.0 : 0.0);
    skin.AddPointData("t", mt::data_array(height));
    const SweepHexResult r = sweep_hex(skin);
    EXPECT_GT(r.mMinScaledJacobian, 0.7);
    EXPECT_EQ(sh_entries(r.mMesh, "steel", RegionKind::Cell), 24u);
    EXPECT_EQ(sh_entries(r.mMesh, "steel", RegionKind::Side), 6u);
    // The dome's volume is met exactly by the trilinear cells' own shape.
    EXPECT_GT(sweep_fixtures::total_volume(r.mMesh), 6 * 6 * 4.0);
    // Halfway, blended point data are about a half.
    const NDArray& t = r.mMesh.PointData("t");
    const std::size_t mid = skin.NumPoints() + 25;  // the second level's first
    EXPECT_NEAR(detail::read_double(t, mid), 0.5, 1e-9);
}

TEST(SweepHex, WhatCannotBeSweptIsNamed) {
    const auto message = [](const Mesh& rM, const SweepHexOptions& rO) {
        try {
            sweep_hex(rM, rO);
        } catch (const std::invalid_argument& e) {
            return std::string(e.what());
        }
        return std::string();
    };
    const Mesh skin = sh_box_skin(3, 3, 3, 0.0);
    SweepHexOptions o;
    o.mSourceRegion = "nowhere";
    EXPECT_NE(message(skin, o).find("no cell region named 'nowhere'"), std::string::npos);
    o.mSourceRegion = "sides";
    EXPECT_FALSE(message(skin, o).empty());
    o = {};
    o.mMaxCells = 26;
    EXPECT_NE(message(skin, o).find("more than 26"), std::string::npos);
    // A wall quad split into triangles.
    Mesh split;
    split.AssignPoints(skin.Points());
    std::vector<std::vector<std::int64_t>> rows;
    const NDArray& conn = skin.Cells(0).Conn();
    const std::size_t nc = skin.Cells(0).NumCells();
    for (std::size_t c = 0; c + 1 < nc; ++c)
        rows.push_back({detail::read_int(conn, 4 * c), detail::read_int(conn, 4 * c + 1),
                        detail::read_int(conn, 4 * c + 2), detail::read_int(conn, 4 * c + 3)});
    const std::size_t l = 4 * (nc - 1);
    const std::int64_t a = detail::read_int(conn, l);
    const std::int64_t b = detail::read_int(conn, l + 1);
    const std::int64_t e = detail::read_int(conn, l + 2);
    const std::int64_t d = detail::read_int(conn, l + 3);
    sweep_fixtures::add_cells(split, "quad", rows);
    sweep_fixtures::add_cells(split, "triangle", {{a, b, e}, {a, e, d}});
    for (const char* name : {"source", "target"})
        split.AddRegion(skin.Region(skin.FindRegion(name, RegionKind::Cell)));
    EXPECT_NE(message(split, {}).find("is a triangle"), std::string::npos);
    // A target the wall does not reach: the walls of a smaller box.
    SweepHexOptions open;
    open.mTargetRegion.clear();
    open.mWallRegion = "sides";
    EXPECT_EQ(message(skin, open), "");
}
