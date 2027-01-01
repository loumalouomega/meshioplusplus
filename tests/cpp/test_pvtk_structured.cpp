//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE

// External includes
#include <gtest/gtest.h>

// System includes
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

// Project includes
#include "mesh_fixtures.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/pvtk_structured.hpp"
#include "meshioplusplus/formats/vts.hpp"
#include "meshioplusplus/registry.hpp"

using meshioplusplus::Mesh;

namespace {

/// An `ni x 2 x 2` lattice of hexahedra starting at x = @p X0, i fastest, with
/// point data `u` = x.
Mesh pvs_lattice(int Ni, double X0) {
    std::vector<std::vector<double>> pts;
    for (int k = 0; k < 2; ++k)
        for (int j = 0; j < 2; ++j)
            for (int i = 0; i < Ni; ++i)
                pts.push_back({X0 + i, static_cast<double>(j), static_cast<double>(k)});
    std::vector<std::vector<std::int64_t>> cells;
    for (int i = 0; i + 1 < Ni; ++i) {
        const std::int64_t b = i, s = Ni, p = 2 * Ni;
        cells.push_back({b, b + 1, b + 1 + s, b + s, b + p, b + 1 + p, b + 1 + s + p, b + s + p});
    }
    Mesh m = mt::make_mesh(pts, "hexahedron", cells);
    std::vector<double> u;
    for (const auto& p : pts)
        u.push_back(p[0]);
    m.AddPointData("u", mt::data_array(u));
    return m;
}

/// Two `.vts` pieces sharing the plane x = 2 of a 5 x 2 x 2 lattice, and an index
/// naming @p Pieces of them.
std::string pvs_index(int Pieces) {
    const std::filesystem::path dir = std::filesystem::path(mt::temp_path("_pvts"));
    std::filesystem::create_directories(dir);
    meshioplusplus::write_vts((dir / "p0.vts").string(), pvs_lattice(3, 0.0), true, mt::kHasZlib);
    meshioplusplus::write_vts((dir / "p1.vts").string(), pvs_lattice(3, 2.0), true, mt::kHasZlib);
    std::string body;
    if (Pieces > 0)
        body += "<Piece Extent=\"0 2 0 1 0 1\" Source=\"p0.vts\"/>";
    if (Pieces > 1)
        body += "<Piece Extent=\"2 4 0 1 0 1\" Source=\"p1.vts\"/>";
    const auto index = dir / "w.pvts";
    std::ofstream(index) << "<?xml version=\"1.0\"?><VTKFile type=\"PStructuredGrid\" "
                            "version=\"1.0\"><PStructuredGrid WholeExtent=\"0 4 0 1 0 1\">"
                         << body << "</PStructuredGrid></VTKFile>";
    return index.string();
}

}  // namespace

TEST(PvtkStructured, PiecesArePlacedByTheirExtent) {
    const std::string path = pvs_index(2);
    const Mesh mesh = meshioplusplus::read_pvts(path);
    ASSERT_EQ(mesh.NumPoints(), 20U);  // the shared plane is one layer of points
    ASSERT_EQ(mesh.NumCellBlocks(), 1U);
    EXPECT_EQ(std::string(mesh.Cells(0).Type()), "hexahedron");
    EXPECT_EQ(mesh.Cells(0).NumCells(), 4U);
    const double* x = mesh.Points().As<double>();
    const double* u = mesh.PointData("u").As<double>();
    for (std::size_t p = 0; p < 20; ++p) {
        EXPECT_EQ(x[3 * p], static_cast<double>(p % 5)) << p;  // i fastest
        EXPECT_EQ(u[p], x[3 * p]) << p;
    }
    ASSERT_EQ(mesh.NumRegions(), 2U);
    EXPECT_EQ(mesh.Region(1).mName, "piece_1");
    // The registry reads it by extension, and one piece is its own reader's.
    EXPECT_EQ(meshioplusplus::registry_read(path, meshioplusplus::resolve_format(path, ""),
                                            meshioplusplus::ReadOptions{})
                  .NumPoints(),
              20U);
    meshioplusplus::ReadOptions one;
    one.mPiece = -1;
    one.mPieceSet = true;
    EXPECT_EQ(meshioplusplus::read_pvts(path, one).NumPoints(), 12U);
}

TEST(PvtkStructured, AGapIsRefused) {
    EXPECT_THROW(meshioplusplus::read_pvts(pvs_index(1)), meshioplusplus::ReadError);
}

TEST(PvtkStructured, WriteSplitsByPartitionPartBoxes) {
    Mesh m = pvs_lattice(5, 0.0);  // 4 x 1 x 1 hexahedra
    meshioplusplus::NDArray parts(meshioplusplus::DType::Int64, {4});
    parts.As<std::int64_t>()[0] = 0;
    parts.As<std::int64_t>()[1] = 0;
    parts.As<std::int64_t>()[2] = 1;
    parts.As<std::int64_t>()[3] = 1;
    std::vector<meshioplusplus::NDArray> pblocks;
    pblocks.push_back(std::move(parts));
    m.AddCellData("partition:part", std::move(pblocks));

    for (const auto& [ext, wfn, rfn] :
         {std::tuple{".pvti", &meshioplusplus::write_pvti, &meshioplusplus::read_pvti},
          std::tuple{".pvtr", &meshioplusplus::write_pvtr, &meshioplusplus::read_pvtr},
          std::tuple{".pvts", &meshioplusplus::write_pvts, &meshioplusplus::read_pvts}}) {
        const std::string path = mt::temp_path(ext);
        wfn(path, m, false);
        const Mesh back = rfn(path, meshioplusplus::ReadOptions{});
        ASSERT_EQ(back.NumPoints(), m.NumPoints()) << ext;
        ASSERT_EQ(back.NumCellBlocks(), 1U) << ext;
        EXPECT_EQ(back.Cells(0).NumCells(), 4U) << ext;
        ASSERT_EQ(back.NumRegions(), 2U) << ext;
        EXPECT_EQ(back.Region(0).mName, "piece_0") << ext;
        EXPECT_EQ(back.Region(1).mName, "piece_1") << ext;
        EXPECT_EQ(back.Region(0).NumEntries(), 2U) << ext;
        EXPECT_EQ(back.Region(1).NumEntries(), 2U) << ext;
    }
}
