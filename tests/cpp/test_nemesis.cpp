//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE

// External includes
#include <gtest/gtest.h>

// System includes
#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

// Project includes
#include "mesh_fixtures.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/exodus.hpp"
#include "meshioplusplus/registry.hpp"

using meshioplusplus::Mesh;

// The Exodus reader and writer need netCDF.
#ifdef MESHIOPLUSPLUS_HAS_NETCDF

namespace {

/// Two quads sharing an edge, as two Nemesis members of one cell each with their
/// global node and cell ids; returns the family's directory.
std::filesystem::path nemesis_family() {
    const std::filesystem::path dir = std::filesystem::path(mt::temp_path("_nemesis"));
    std::filesystem::create_directories(dir);
    // Global nodes 1..6: (0,0) (1,0) (2,0) (0,1) (1,1) (2,1).
    const std::vector<std::vector<double>> xy = {{0, 0, 0}, {1, 0, 0}, {2, 0, 0},
                                                 {0, 1, 0}, {1, 1, 0}, {2, 1, 0}};
    const std::vector<std::vector<std::int64_t>> global = {{1, 2, 5, 4}, {2, 3, 6, 5}};
    for (int p = 0; p < 2; ++p) {
        std::vector<std::vector<double>> pts;
        std::vector<std::int64_t> ids;
        for (const std::int64_t g : global[static_cast<std::size_t>(p)]) {
            pts.push_back(xy[static_cast<std::size_t>(g - 1)]);
            ids.push_back(g);
        }
        Mesh m = mt::make_mesh(pts, "quad", {{0, 1, 2, 3}});
        meshioplusplus::NDArray gid(meshioplusplus::DType::Int64, {4});
        for (std::size_t i = 0; i < 4; ++i)
            gid.As<std::int64_t>()[i] = ids[i];
        m.AddPointData("global:node_id", std::move(gid));
        meshioplusplus::NDArray cid(meshioplusplus::DType::Int64, {1});
        cid.As<std::int64_t>()[0] = 2 - p;  // the second member holds cell 1
        m.AddCellData("global:cell_id", std::vector<meshioplusplus::NDArray>{std::move(cid)});
        meshioplusplus::write_exodus((dir / ("mesh.e.2." + std::to_string(p))).string(), m);
    }
    return dir;
}

}  // namespace

TEST(Nemesis, AMemberReadsTheFamilyMergedByGlobalId) {
    const auto dir = nemesis_family();
    const std::string member = (dir / "mesh.e.2.1").string();
    EXPECT_EQ(meshioplusplus::resolve_format(member, ""), "exodus");
    const Mesh mesh = meshioplusplus::read_exodus(member);
    ASSERT_EQ(mesh.NumPoints(), 6U);  // the shared edge's nodes once
    ASSERT_EQ(mesh.NumCellBlocks(), 1U);
    EXPECT_EQ(mesh.Cells(0).NumCells(), 2U);
    // Ascending global ids: node 3 is (2, 0); cell 1 (from member 1) comes first.
    EXPECT_EQ(mesh.Points().As<double>()[6], 2.0);
    EXPECT_EQ(mesh.CellData("partition:part", 0).As<std::int64_t>()[0], 1);
    meshioplusplus::ReadOptions one;
    one.mPiece = 0;
    one.mPieceSet = true;
    EXPECT_EQ(meshioplusplus::read_exodus(member, one).NumPoints(), 4U);
    std::filesystem::remove(dir / "mesh.e.2.0");
    EXPECT_THROW(meshioplusplus::read_exodus(member), meshioplusplus::ReadError);
}

#endif  // MESHIOPLUSPLUS_HAS_NETCDF
