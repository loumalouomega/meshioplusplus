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
// pillow_hex (roadmap 16.4.2).

// System includes
#include <algorithm>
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
#include "meshioplusplus/detail/facet_index.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/check_conformity.hpp"
#include "meshioplusplus/operations/octree_mesh.hpp"
#include "meshioplusplus/operations/pillow_hex.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "sweep_fixtures.hpp"

using namespace meshioplusplus;

namespace {

/// The cells of an N x N x NZ grid whose centres lie in the unit circle, the
/// wall's points drawn onto it: the castellated cylinder, side region `wall`.
Mesh ph_castellated_cylinder(int N, int NZ) {
    const double h = 2.0 / N;
    std::map<std::array<int, 3>, std::int64_t> id;
    std::vector<std::vector<double>> pts;
    std::vector<std::vector<std::int64_t>> rows;
    std::vector<std::int64_t> wall;
    const auto inside = [&](int I, int J) {
        const double x = -1.0 + (I + 0.5) * h;
        const double y = -1.0 + (J + 0.5) * h;
        return x * x + y * y < 0.92;
    };
    const auto point = [&](int I, int J, int K) {
        const auto [it, fresh] = id.emplace(std::array<int, 3>{I, J, K}, pts.size());
        if (fresh) {
            double x = -1.0 + I * h;
            double y = -1.0 + J * h;
            const bool on =
                !(inside(I - 1, J - 1) && inside(I, J - 1) && inside(I - 1, J) && inside(I, J));
            if (on) {
                const double r = std::hypot(x, y);
                x /= r;
                y /= r;
            }
            pts.push_back({x, y, K * h});
        }
        return it->second;
    };
    for (int k = 0; k < NZ; ++k)
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i) {
                if (!inside(i, j))
                    continue;
                const auto c = static_cast<std::int64_t>(rows.size());
                rows.push_back({point(i, j, k), point(i + 1, j, k), point(i + 1, j + 1, k),
                                point(i, j + 1, k), point(i, j, k + 1), point(i + 1, j, k + 1),
                                point(i + 1, j + 1, k + 1), point(i, j + 1, k + 1)});
                // VTK's face order: x-, x+, y-, y+, z-, z+.
                if (!inside(i - 1, j))
                    wall.insert(wall.end(), {c, 0});
                if (!inside(i + 1, j))
                    wall.insert(wall.end(), {c, 1});
                if (!inside(i, j - 1))
                    wall.insert(wall.end(), {c, 2});
                if (!inside(i, j + 1))
                    wall.insert(wall.end(), {c, 3});
            }
    Mesh m = mt::make_mesh(pts, "hexahedron", rows);
    m.AddRegion({"wall", RegionKind::Side, sweep_fixtures::ids(wall, 2)});
    return m;
}

/// `octree_mesh`'s castellated inside of a cylinder, the wall's points drawn onto
/// it, in the side region `wall`.
Mesh ph_octree_cylinder(double Size, double Height) {
    OctreeMeshOptions o;
    o.mOutput = OctreeMeshOutput::Castellated;
    o.mMinSize = o.mMaxSize = Size;
    o.mGapCells = 0.0;
    o.mCurvatureAngle = 0.0;
    Mesh m = octree_mesh(cylinder(1.0, Height, 160, 2), o).mMesh;
    const detail::FacetIndex index(m, {true, false, false});
    std::vector<std::int64_t> wall;
    std::vector<std::uint8_t> on(m.NumPoints(), 0);
    NDArray pts = m.Points();
    pts.MakeOwned();
    const auto x = [&](std::int64_t P, std::size_t D) {
        return detail::read_double(pts, 3 * static_cast<std::size_t>(P) + D);
    };
    std::int64_t cells = 0;
    for (std::size_t b = 0; b < m.NumCellBlocks(); ++b)
        cells += static_cast<std::int64_t>(m.Cells(b).NumCells());
    for (std::int64_t c = 0; c < cells; ++c)
        for (std::int64_t f = 0; f < 6; ++f) {
            CellType type{};
            std::vector<std::int64_t> q;
            if (!detail::facet_nodes(m, c, f, type, q) || index.Find(q.data(), 4)->mCount != 1 ||
                (x(q[0], 2) == x(q[1], 2) && x(q[0], 2) == x(q[2], 2)))
                continue;
            wall.insert(wall.end(), {c, f});
            for (const std::int64_t p : q)
                on[static_cast<std::size_t>(p)] = 1;
        }
    NDArray moved(DType::Float64, {m.NumPoints(), 3});
    for (std::size_t p = 0; p < m.NumPoints(); ++p) {
        const auto i = static_cast<std::int64_t>(p);
        const double r = on[p] ? std::hypot(x(i, 0), x(i, 1)) : 1.0;
        moved.As<double>()[3 * p] = x(i, 0) / r;
        moved.As<double>()[3 * p + 1] = x(i, 1) / r;
        moved.As<double>()[3 * p + 2] = x(i, 2);
    }
    m.AssignPoints(std::move(moved));
    m.AddRegion({"wall", RegionKind::Side, sweep_fixtures::ids(wall, 2)});
    return m;
}

}  // namespace

TEST(PillowHex, ABoxGetsASheet) {
    const Mesh box = meshioplusplus::box({3, 3, 3}, {3, 3, 3});
    PillowHexOptions o;
    o.mIterations = 0;
    o.mRecordLayer = true;
    const PillowHexResult r = pillow_hex(box, o);
    EXPECT_EQ(r.mNumPillows, 54);
    EXPECT_EQ(r.mNumNewPoints, 56);
    EXPECT_EQ(r.mNumMultiFaceBefore, 20);
    EXPECT_EQ(r.mNumMultiFaceAfter, 0);
    EXPECT_GT(r.mMinScaledJacobianAfter, 0.0);
    EXPECT_NEAR(sweep_fixtures::total_volume(r.mMesh), 27.0, 1e-12);
    const ConformityResult c = check_conformity(r.mMesh);
    EXPECT_TRUE(c.mConforming);
    EXPECT_EQ(c.mNumBoundaryFacets, 54);
    EXPECT_EQ(c.mNumNonManifoldFacets, 0);
    EXPECT_TRUE(r.mMesh.HasCellData(kPillowLayerName));
    // The skin points stay.
    for (std::size_t i = 0; i < 3 * box.NumPoints(); ++i)
        EXPECT_EQ(detail::read_double(box.Points(), i), detail::read_double(r.mMesh.Points(), i));
}

TEST(PillowHex, TheCastellatedCylinderIsMended) {
    const Mesh m = ph_castellated_cylinder(12, 4);
    PillowHexOptions o;
    o.mRegion = "wall";
    const PillowHexResult r = pillow_hex(m, o);
    EXPECT_LT(r.mMinScaledJacobianBefore, 0.11);
    EXPECT_GT(r.mNumMultiFaceBefore, 0);
    EXPECT_EQ(r.mNumMultiFaceAfter, 0);
    EXPECT_GT(r.mMinScaledJacobianAfter, 0.45);
    EXPECT_TRUE(r.mWarnings.empty());
    const ConformityResult c = check_conformity(r.mMesh);
    EXPECT_TRUE(c.mConforming);
    EXPECT_EQ(c.mNumNonManifoldFacets, 0);
    // The wall is still the wall, and the ends are still flat.
    const Region& wall = r.mMesh.Region(r.mMesh.FindRegion("wall", RegionKind::Side));
    EXPECT_EQ(wall.NumEntries(), static_cast<std::size_t>(r.mNumPillows));
    EXPECT_NEAR(sweep_fixtures::total_volume(r.mMesh), sweep_fixtures::total_volume(m), 1e-9);
}

TEST(PillowHex, TheOctreesCastellatedCylinderIsMended) {
    const Mesh m = ph_octree_cylinder(0.031, 0.1);
    PillowHexOptions o;
    o.mRegion = "wall";
    o.mHoldInterfaces = false;  // the octree marks the cells the skin cuts
    const PillowHexResult r = pillow_hex(m, o);
    EXPECT_LE(r.mMinScaledJacobianBefore, 0.02);
    EXPECT_GT(r.mNumMultiFaceBefore, 0);
    EXPECT_EQ(r.mNumMultiFaceAfter, 0);
    EXPECT_GT(r.mMinScaledJacobianAfter, 0.45);
    EXPECT_TRUE(check_conformity(r.mMesh).mConforming);
}

TEST(PillowHex, ACellRegionInsideTheMesh) {
    Mesh m = meshioplusplus::box({5, 5, 5}, {5, 5, 5});
    // Two cells that share only an edge: the set grows to fill it.
    const auto cell = [](int I, int J, int K) { return std::int64_t{K * 25 + J * 5 + I}; };
    m.AddRegion({"set", RegionKind::Cell, sweep_fixtures::ids({cell(1, 1, 2), cell(2, 2, 2)})});
    PillowHexOptions o;
    o.mRegion = "set";
    const PillowHexResult r = pillow_hex(m, o);
    EXPECT_EQ(r.mNumAdded, 2);
    EXPECT_EQ(r.mNumPillows, 16);
    EXPECT_TRUE(check_conformity(r.mMesh).mConforming);
    EXPECT_EQ(check_conformity(r.mMesh).mNumBoundaryFacets, 150);
    EXPECT_GT(r.mMinScaledJacobianAfter, 0.4);
    const Region& set = r.mMesh.Region(r.mMesh.FindRegion("set", RegionKind::Cell));
    EXPECT_EQ(set.NumEntries(), 2u + 8u);  // its own and those on its skin
    EXPECT_NEAR(sweep_fixtures::total_volume(r.mMesh), 125.0, 1e-10);
}

TEST(PillowHex, ASideRegionEndsOnTheBoundaryBeside) {
    Mesh m = meshioplusplus::box({3, 3, 3}, {3, 3, 3});
    std::vector<std::int64_t> top;
    std::vector<std::int64_t> front;
    for (std::int64_t i = 0; i < 9; ++i)
        top.insert(top.end(), {18 + i, 5});
    for (const std::int64_t c : {0, 1, 2, 9, 10, 11, 18, 19, 20})
        front.insert(front.end(), {c, 2});
    m.AddRegion({"top", RegionKind::Side, sweep_fixtures::ids(top, 2)});
    m.AddRegion({"front", RegionKind::Side, sweep_fixtures::ids(front, 2)});
    PillowHexOptions o;
    o.mRegion = "top";
    const PillowHexResult r = pillow_hex(m, o);
    EXPECT_EQ(r.mNumPillows, 9);
    EXPECT_NEAR(r.mMinScaledJacobianAfter, 1.0, 1e-9);
    // The strip the sheet shows on the front joins the front.
    EXPECT_EQ(r.mMesh.Region(r.mMesh.FindRegion("front", RegionKind::Side)).NumEntries(), 12u);
    EXPECT_EQ(check_conformity(r.mMesh).mNumBoundaryFacets, 54 + 12);
}

TEST(PillowHex, BadInputThrows) {
    EXPECT_THROW(pillow_hex(mt::tet_mesh()), std::invalid_argument);
    PillowHexOptions o;
    o.mRegion = "nowhere";
    EXPECT_THROW(pillow_hex(mt::hex_mesh(), o), std::invalid_argument);
    o.mRegion.clear();
    o.mThickness = 0.5;
    EXPECT_THROW(pillow_hex(mt::hex_mesh(), o), std::invalid_argument);
    // Two cubes that share an edge: no sheet passes there.
    const Mesh two =
        mt::make_mesh({{0, 0, 0},
                       {1, 0, 0},
                       {1, 1, 0},
                       {0, 1, 0},
                       {0, 0, 1},
                       {1, 0, 1},
                       {1, 1, 1},
                       {0, 1, 1},
                       {2, 1, 0},
                       {2, 2, 0},
                       {1, 2, 0},
                       {2, 1, 1},
                       {2, 2, 1},
                       {1, 2, 1}},
                      "hexahedron", {{0, 1, 2, 3, 4, 5, 6, 7}, {2, 8, 9, 10, 6, 11, 12, 13}});
    EXPECT_THROW(pillow_hex(two), std::invalid_argument);
}
