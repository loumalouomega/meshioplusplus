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
// The ZIP container (roadmap 2.4.5.1) and 3MF packages (2.4.5.2).

#include <cstdio>
#include <fstream>
#include <string>

#include <gtest/gtest.h>

#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/threemf.hpp"
#include "../../src/cpp/src/detail/zip_archive.hpp"

TEST(ZipArchive, MembersRoundTripStoredAndDeflated) {
    meshioplusplus::detail::ZipWriter w;
    const std::string big(5000, 'a');
    w.Add("a.txt", "hello");
    w.Add("dir/b.txt", big);
    w.Add("c.bin", std::string("\0\1\2", 3), /*Deflate=*/false);
    const std::string bytes = w.Finish();
    const meshioplusplus::detail::ZipReader r(bytes);
    ASSERT_EQ(r.Members().size(), 3u);
    EXPECT_EQ(r.Read("a.txt"), "hello");
    EXPECT_EQ(r.Read("dir/b.txt"), big);
    EXPECT_EQ(r.Read("c.bin"), std::string("\0\1\2", 3));
    EXPECT_EQ(r.Find("nope"), nullptr);
    EXPECT_THROW(r.Read("nope"), meshioplusplus::ReadError);
    EXPECT_THROW(meshioplusplus::detail::ZipReader("not a zip archive at all, no"),
                 meshioplusplus::ReadError);
}

TEST(ThreeMf, ATriangleMeshRoundTrips) {
    const auto mesh = mt::tri_mesh();
    const std::string p = mt::temp_path("_part.3mf");
    meshioplusplus::write_3mf(p, mesh);
    const auto back = meshioplusplus::read_3mf(p);
    ASSERT_EQ(back.NumPoints(), mesh.NumPoints());
    EXPECT_EQ(back.Cells(0).NumCells(), mesh.Cells(0).NumCells());
    EXPECT_DOUBLE_EQ(meshioplusplus::detail::read_double(back.FieldData("meshio:length_unit"), 0),
                     1e-3);
    EXPECT_THROW(meshioplusplus::write_3mf(p, mt::tet_mesh()), meshioplusplus::WriteError);
    std::remove(p.c_str());
}

TEST(ThreeMf, AComponentMayNameAnotherModelPart) {
    const std::string head =
        "<model xmlns:p=\"http://schemas.microsoft.com/3dmanufacturing/production/2015/06\" "
        "xmlns:x=\"urn:unknown\" requiredextensions=\"";
    const std::string tri =
        "<mesh><vertices><vertex x=\"0\" y=\"0\" z=\"0\"/><vertex x=\"1\" y=\"0\" z=\"0\"/>"
        "<vertex x=\"0\" y=\"1\" z=\"0\"/></vertices><triangles><triangle v1=\"0\" v2=\"1\" "
        "v3=\"2\" pid=\"7\" p1=\"0\"/></triangles></mesh>";
    const auto write = [&](const std::string& rPath, const std::string& rRequired) {
        meshioplusplus::detail::ZipWriter w;
        w.Add("3D/3dmodel.model",
              head + rRequired +
                  "\"><resources><object id=\"1\"><components><component objectid=\"1\" "
                  "p:path=\"/3D/part.model\" transform=\"1 0 0 0 1 0 0 0 1 0 0 3\"/>"
                  "</components></object></resources><build><item objectid=\"1\"/></build></model>",
              /*Deflate=*/false);
        w.Add("3D/part.model",
              head +
                  "\"><resources><colorgroup id=\"7\"><color color=\"#0a0B0c\"/></colorgroup>"
                  "<object id=\"1\">" +
                  tri + "</object></resources></model>",
              /*Deflate=*/false);
        const std::string bytes = w.Finish();
        std::ofstream(rPath, std::ios::binary)
            .write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    };
    const std::string p = mt::temp_path("_parts.3mf");
    write(p, "p");
    const auto mesh = meshioplusplus::read_3mf(p);
    ASSERT_EQ(mesh.NumPoints(), 3u);
    EXPECT_DOUBLE_EQ(meshioplusplus::detail::read_double(mesh.Points(), 2), 3.0);
    const auto& colour = mesh.CellData("3mf:color", 0);
    EXPECT_EQ(meshioplusplus::detail::read_int(colour, 1), 11);
    EXPECT_EQ(meshioplusplus::detail::read_int(colour, 3), 255);
    write(p, "p x");
    EXPECT_THROW(meshioplusplus::read_3mf(p), meshioplusplus::ReadError);
    std::remove(p.c_str());
}
