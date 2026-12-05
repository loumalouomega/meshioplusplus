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
#include <gtest/gtest.h>

#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

#include "mesh_fixtures.hpp"
#include "meshioplusplus/operations/side_data.hpp"

using namespace meshioplusplus;
using namespace mt;

namespace {

NDArray side_data_i64(const std::vector<std::int64_t>& rValues, std::vector<std::size_t> Shape) {
    NDArray out(DType::Int64, std::move(Shape));
    std::copy(rValues.begin(), rValues.end(), out.As<std::int64_t>());
    return out;
}

NDArray side_data_f64(const std::vector<double>& rValues) {
    NDArray out(DType::Float64, {rValues.size()});
    std::copy(rValues.begin(), rValues.end(), out.As<double>());
    return out;
}

/// Two tetrahedra and a facet block of three triangles naming their owners explicitly.
Mesh side_data_mesh(const std::vector<std::int64_t>& rSideOf = {0, 0, 1, 0, 0, 2}) {
    Mesh mesh = make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 1, 1}}, "tetra",
                          {{0, 1, 2, 3}, {1, 2, 3, 4}});
    mesh.AddCellBlock("triangle", conn_from({{0, 1, 3}, {1, 2, 4}, {0, 2, 3}}));
    std::vector<NDArray> side_of;
    side_of.push_back(side_data_i64({-1, -1, -1, -1}, {2, 2}));
    side_of.push_back(side_data_i64(rSideOf, {3, 2}));
    mesh.AddCellData(kSideOfName, std::move(side_of));
    std::vector<NDArray> flux;
    flux.push_back(side_data_f64({std::nan(""), std::nan("")}));
    flux.push_back(side_data_f64({1.0, 2.0, 3.0}));
    mesh.AddCellData("flux", std::move(flux));
    return mesh;
}

const Region* side_data_find(const Mesh& rMesh, const std::string& rName) {
    for (std::size_t r = 0; r < rMesh.NumRegions(); ++r)
        if (rMesh.Region(r).mName == rName && rMesh.Region(r).mKind == RegionKind::Side)
            return &rMesh.Region(r);
    return nullptr;
}

}  // namespace

TEST(SideData, CellsToSidesFollowsEachRowsRegions) {
    Mesh mesh = side_data_mesh();
    // Global cells 2..4 are the triangles: "wall" holds the first and third, "inlet" the
    // first; the second is in no region.
    mesh.AddRegion(Region("wall", RegionKind::Cell, side_data_i64({2, 4}, {2})));
    mesh.AddRegion(Region("inlet", RegionKind::Cell, side_data_i64({2}, {1})));
    const CellsToSidesResult res = cells_to_sides(mesh);
    EXPECT_EQ(res.mNumSides, 3);
    const Region* wall = side_data_find(res.mMesh, "wall");
    const Region* inlet = side_data_find(res.mMesh, "inlet");
    const Region* rest = side_data_find(res.mMesh, "sides_1");
    ASSERT_NE(wall, nullptr);
    ASSERT_NE(inlet, nullptr);
    ASSERT_NE(rest, nullptr);
    ASSERT_EQ(wall->NumEntries(), 2u);
    EXPECT_EQ(wall->Entries()[0], 0);
    EXPECT_EQ(wall->Entries()[1], 0);
    EXPECT_EQ(wall->Entries()[2], 0);
    EXPECT_EQ(wall->Entries()[3], 2);
    ASSERT_EQ(inlet->NumEntries(), 1u);
    ASSERT_EQ(rest->NumEntries(), 1u);
    EXPECT_EQ(rest->Entries()[0], 1);
    const NDArray& wall_flux = res.mMesh.FieldData("exodus:sset:wall:flux");
    ASSERT_EQ(wall_flux.Size(), 2u);
    EXPECT_EQ(wall_flux.As<double>()[0], 1.0);
    EXPECT_EQ(wall_flux.As<double>()[1], 3.0);
    EXPECT_EQ(res.mMesh.FieldData("exodus:sset:sides_1:flux").As<double>()[0], 2.0);
}

TEST(SideData, CellsToSidesSkipsUnownedRows) {
    const Mesh mesh = side_data_mesh({-1, -1, 1, 0, 0, 2});
    CellsToSidesOptions options;
    options.mRegionName = "rest";
    const CellsToSidesResult res = cells_to_sides(mesh, options);
    EXPECT_EQ(res.mNumSides, 2);
    const Region* rest = side_data_find(res.mMesh, "rest");
    ASSERT_NE(rest, nullptr);
    ASSERT_EQ(rest->NumEntries(), 2u);
    EXPECT_EQ(rest->Entries()[0], 0);  // sorted: (0, 2) before (1, 0)
    EXPECT_EQ(rest->Entries()[2], 1);
    const NDArray& flux = res.mMesh.FieldData("exodus:sset:rest:flux");
    EXPECT_EQ(flux.As<double>()[0], 3.0);
    EXPECT_EQ(flux.As<double>()[1], 2.0);
}
