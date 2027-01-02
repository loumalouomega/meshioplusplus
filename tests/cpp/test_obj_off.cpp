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

// System includes
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/obj_off.hpp"

TEST(Obj, TriQuadHybrid) {
    mt::roundtrip([](const std::string& p, const mt::Mesh& m) { meshioplusplus::write_obj(p, m); },
                  [](const std::string& p) { return meshioplusplus::read_obj(p); }, mt::tri_mesh(),
                  ".obj");
    mt::roundtrip([](const std::string& p, const mt::Mesh& m) { meshioplusplus::write_obj(p, m); },
                  [](const std::string& p) { return meshioplusplus::read_obj(p); }, mt::quad_mesh(),
                  ".obj");
    mt::roundtrip([](const std::string& p, const mt::Mesh& m) { meshioplusplus::write_obj(p, m); },
                  [](const std::string& p) { return meshioplusplus::read_obj(p); },
                  mt::tri_quad_mesh(), ".obj");
}

TEST(Off, Triangles) {
    mt::roundtrip([](const std::string& p, const mt::Mesh& m) { meshioplusplus::write_off(p, m); },
                  [](const std::string& p) { return meshioplusplus::read_off(p); }, mt::tri_mesh(),
                  ".off");
    mt::roundtrip([](const std::string& p, const mt::Mesh& m) { meshioplusplus::write_off(p, m); },
                  [](const std::string& p) { return meshioplusplus::read_off(p); },
                  mt::tri_mesh_2d(), ".off");
}

TEST(Off, QuadAndMixedFaces) {
    // https://github.com/loumalouomega/meshioplusplus/issues/35 — OFF files
    // with non-triangular faces used to be rejected outright.
    mt::roundtrip([](const std::string& p, const mt::Mesh& m) { meshioplusplus::write_off(p, m); },
                  [](const std::string& p) { return meshioplusplus::read_off(p); }, mt::quad_mesh(),
                  ".off");
    mt::roundtrip([](const std::string& p, const mt::Mesh& m) { meshioplusplus::write_off(p, m); },
                  [](const std::string& p) { return meshioplusplus::read_off(p); },
                  mt::tri_quad_mesh(), ".off");
}

namespace {

mt::Mesh off_text(const std::string& rText) {
    const std::string path = mt::temp_path(".off");
    {
        std::ofstream out(path);
        out << rText;
    }
    try {
        mt::Mesh mesh = meshioplusplus::read_off(path);
        std::remove(path.c_str());
        return mesh;
    } catch (...) {
        std::remove(path.c_str());
        throw;
    }
}

}  // namespace

TEST(Off, ColorsNormalsAndComments) {
    using meshioplusplus::detail::read_double;
    const mt::Mesh mesh = off_text(
        "# made by hand\nCNOFF4 3 0\n"
        "0 0 0 0 0 1 255 0 0\n1 0 0 0 0 1 0 255 0 # second\n"
        "1 1 0 0 0 1 0 0 255\n0 1 0 0 0 1 9 9 9\n\n"
        "3 0 1 2 10 20 30\n3 0 2 3\n2 0 1 1 2 3 4\n");
    ASSERT_EQ(mesh.NumPoints(), 4u);
    EXPECT_EQ(read_double(mesh.Points(), 6), 1.0);
    EXPECT_EQ(read_double(mesh.PointData("off:normal"), 11), 1.0);
    EXPECT_EQ(read_double(mesh.PointData("off:color"), 4), 255.0);
    ASSERT_EQ(mesh.NumCellBlocks(), 2u);
    EXPECT_EQ(mesh.Cells(0).Type(), "triangle");
    EXPECT_EQ(mesh.Cells(1).Type(), "line");
    EXPECT_EQ(read_double(mesh.CellData("off:color", 0), 1), 20.0);
    EXPECT_TRUE(std::isnan(read_double(mesh.CellData("off:color", 0), 4)));
    EXPECT_EQ(read_double(mesh.CellData("off:color", 1), 3), 4.0);

    const std::string path = mt::temp_path(".off");
    meshioplusplus::write_off(path, mesh);
    const mt::Mesh again = meshioplusplus::read_off(path);
    std::remove(path.c_str());
    EXPECT_EQ(read_double(again.PointData("off:color"), 4), 255.0);
    EXPECT_EQ(read_double(again.CellData("off:color", 1), 3), 4.0);
}

TEST(Off, IndicesOutOfRangeAreRefused) {
    EXPECT_THROW(off_text("OFF\n2 1 0\n0 0 0\n1 0 0\n3 0 1 2\n"), meshioplusplus::ReadError);
    EXPECT_THROW(off_text("OFF\n2 1 0\n0 0 0\n1 0 0\n2 0 -1\n"), meshioplusplus::ReadError);
}

TEST(Off, RejectsDegenerateFaceCount) {
    const std::string path = mt::temp_path(".off");
    {
        std::ofstream out(path);
        out << "OFF\n2 1 0\n0 0 0\n1 0 0\n0\n";
    }
    EXPECT_THROW(meshioplusplus::read_off(path), meshioplusplus::ReadError);
    std::remove(path.c_str());
}
