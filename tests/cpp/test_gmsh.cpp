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

// External includes
#include <gtest/gtest.h>

// System includes
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <cmath>
#include <fstream>
#include <string>
#include <vector>

// Project includes
#include "gmsh_fixtures.hpp"
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/gmsh.hpp"
#include "meshioplusplus/write_options.hpp"
#include "meshioplusplus/operations/ip_ops.hpp"
#include "meshioplusplus/registry.hpp"
#include "meshioplusplus/region.hpp"

namespace {
void gmsh_check_periodic(const meshioplusplus::GmshInfo& rInfo) {
    ASSERT_EQ(rInfo.mPeriodic.size(), 2);
    EXPECT_TRUE(rInfo.mPeriodic[0].mAffine.empty());
    EXPECT_EQ(rInfo.mPeriodic[0].mNodePairs.Shape(), (std::vector<std::size_t>{0, 2}));
    const auto& link = rInfo.mPeriodic[1];
    EXPECT_EQ(link.mEntityTags, (std::array<std::int32_t, 3>{1, 12, 33}));
    ASSERT_EQ(link.mAffine.size(), 16);
    EXPECT_EQ(link.mAffine[3], 1.0);
    EXPECT_EQ(link.mNodePairs.Shape(), (std::vector<std::size_t>{3, 2}));
    const std::vector<std::int64_t> expected{0, 1, 2, 3, 0, 1};
    EXPECT_EQ(std::vector<std::int64_t>(link.mNodePairs.As<std::int64_t>(),
                                        link.mNodePairs.As<std::int64_t>() + 6),
              expected);
}
void rt22(const mt::Mesh& mesh, bool binary) {
    mt::roundtrip([=](const std::string& p,
                      const mt::Mesh& m) { meshioplusplus::write_gmsh22(p, m, binary); },
                  [](const std::string& p) { return meshioplusplus::read_gmsh(p); }, mesh, ".msh");
}
void rt41(const mt::Mesh& mesh, bool binary) {
    mt::roundtrip([=](const std::string& p,
                      const mt::Mesh& m) { meshioplusplus::write_gmsh41(p, m, binary); },
                  [](const std::string& p) { return meshioplusplus::read_gmsh(p); }, mesh, ".msh");
}

// The 4.1 fixture below is written by hand rather than read from
// tests/python/meshes/: this suite has no test-data path, and more importantly
// a format's own writer is not a sufficient oracle for its reader -- the point
// here is to exercise bytes gmsh produces, including the parts meshio++ never
// emits itself.
//
// Geometry: the unit square as two triangles, with its four boundary curves.
// Physical groups: surface 1 -> tag 7 ("plate"), curve 1 -> tag 8 ("bottom").
// Curve 2 carries elements but NO physical tag, which is what makes the
// untagged-block rule observable.
constexpr const char* kEntitiesAscii = R"($MeshFormat
4.1 0 8
$EndMeshFormat
$PhysicalNames
2
1 8 "bottom"
2 7 "plate"
$EndPhysicalNames
$Entities
4 2 1 0
1 0 0 0 0
2 1 0 0 0
3 1 1 0 0
4 0 1 0 0
1 0 0 0 1 0 0 1 8 2 1 -2
2 1 0 0 1 1 0 0 2 2 -3
1 0 0 0 1 1 0 1 7 2 1 2
$EndEntities
$Nodes
3 4 1 4
0 1 0 1
1
0 0 0
0 2 0 1
2
1 0 0
2 1 0 2
3
4
1 1 0
0 1 0
$EndNodes
$Elements
3 4 1 5
1 1 1 1
1 1 2
1 2 1 1
2 2 3
2 1 2 2
4 1 2 3
5 1 3 4
$EndElements
)";

/// Write @p rText verbatim to a fresh temp file and return its path.
std::string gmsh_write_fixture(const std::string& rText) {
    const std::string path = mt::temp_path(".msh");
    std::ofstream os(path, std::ios::binary);
    os.write(rText.data(), static_cast<std::streamsize>(rText.size()));
    os.close();
    return path;
}

/// The same fixture in binary, so the `data_size`-width and raw-record paths
/// are covered too. @p rDataSize is 4 or 8 -- real files use both.
std::string gmsh_write_fixture_binary(int rDataSize, bool Foreign = false) {
    std::string b;
    auto put_sz = [&](std::uint64_t v) {
        mt::gmsh_put(b, v, static_cast<std::size_t>(rDataSize), Foreign);
    };
    auto put_i = [&](std::int32_t v) { mt::gmsh_put(b, v, 4, Foreign); };
    auto put_d = [&](double v) { mt::gmsh_put(b, v, 8, Foreign); };

    b += "$MeshFormat\n4.1 1 " + std::to_string(rDataSize) + "\n";
    put_i(1);
    b += "\n$EndMeshFormat\n";
    b += "$PhysicalNames\n2\n1 8 \"bottom\"\n2 7 \"plate\"\n$EndPhysicalNames\n";

    b += "$Entities\n";
    put_sz(4);
    put_sz(2);
    put_sz(1);
    put_sz(0);
    const double pts[4][3] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}};
    for (int i = 0; i < 4; ++i) {
        put_i(i + 1);
        for (int c = 0; c < 3; ++c)
            put_d(pts[i][c]);
        put_sz(0);
    }
    // curve 1: physical 8, bounded by points 1 and -2
    put_i(1);
    for (double v : {0.0, 0.0, 0.0, 1.0, 0.0, 0.0})
        put_d(v);
    put_sz(1);
    put_i(8);
    put_sz(2);
    put_i(1);
    put_i(-2);
    // curve 2: no physical tag
    put_i(2);
    for (double v : {1.0, 0.0, 0.0, 1.0, 1.0, 0.0})
        put_d(v);
    put_sz(0);
    put_sz(2);
    put_i(2);
    put_i(-3);
    // surface 1: physical 7
    put_i(1);
    for (double v : {0.0, 0.0, 0.0, 1.0, 1.0, 0.0})
        put_d(v);
    put_sz(1);
    put_i(7);
    put_sz(2);
    put_i(1);
    put_i(2);
    b += "\n$EndEntities\n";

    b += "$Nodes\n";
    put_sz(3);
    put_sz(4);
    put_sz(1);
    put_sz(4);
    const int blk_dim[3] = {0, 0, 2};
    const int blk_tag[3] = {1, 2, 1};
    const std::vector<std::vector<int>> blk_nodes = {{1}, {2}, {3, 4}};
    for (int k = 0; k < 3; ++k) {
        put_i(blk_dim[k]);
        put_i(blk_tag[k]);
        put_i(0);
        put_sz(blk_nodes[static_cast<std::size_t>(k)].size());
        for (int nid : blk_nodes[static_cast<std::size_t>(k)])
            put_sz(static_cast<std::uint64_t>(nid));
        for (int nid : blk_nodes[static_cast<std::size_t>(k)])
            for (int c = 0; c < 3; ++c)
                put_d(pts[nid - 1][c]);
    }
    b += "\n$EndNodes\n";

    b += "$Elements\n";
    put_sz(3);
    put_sz(4);
    put_sz(1);
    put_sz(5);
    // (entity dim, entity tag, gmsh type, count) then (tag, nodes...) rows
    const int hdr[3][4] = {{1, 1, 1, 1}, {1, 2, 1, 1}, {2, 1, 2, 2}};
    const std::vector<std::vector<int>> rows = {{1, 1, 2}, {2, 2, 3}, {4, 1, 2, 3}, {5, 1, 3, 4}};
    std::size_t r = 0;
    for (int k = 0; k < 3; ++k) {
        for (int f = 0; f < 3; ++f)
            put_i(hdr[k][f]);
        put_sz(static_cast<std::uint64_t>(hdr[k][3]));
        for (int e = 0; e < hdr[k][3]; ++e, ++r)
            for (int v : rows[r])
                put_sz(static_cast<std::uint64_t>(v));
    }
    b += "\n$EndElements\n";
    return gmsh_write_fixture(b);
}

/// The block-wise `gmsh:physical` values, as a flat per-block list.
std::vector<std::int64_t> physical_per_block(const meshioplusplus::Mesh& rMesh) {
    std::vector<std::int64_t> out;
    for (std::size_t b = 0; b < rMesh.CellDataNumBlocks("gmsh:physical"); ++b)
        out.push_back(meshioplusplus::detail::read_int(rMesh.CellData("gmsh:physical", b), 0));
    return out;
}

void expect_entities_fixture(const meshioplusplus::Mesh& mesh) {
    EXPECT_EQ(mesh.NumPoints(), 4u);
    ASSERT_EQ(mesh.NumCellBlocks(), 3u);
    EXPECT_EQ(mesh.Cells(0).Type(), "line");
    EXPECT_EQ(mesh.Cells(1).Type(), "line");
    EXPECT_EQ(mesh.Cells(2).Type(), "triangle");

    // The heart of it: physical tags come from $Entities, not from the element
    // rows the way 2.2 does. The untagged curve gets 0, and the array still has
    // one entry per block.
    ASSERT_TRUE(mesh.HasCellData("gmsh:physical"));
    ASSERT_EQ(mesh.CellDataNumBlocks("gmsh:physical"), mesh.NumCellBlocks());
    EXPECT_EQ(physical_per_block(mesh), (std::vector<std::int64_t>{8, 0, 7}));

    // ... and with $PhysicalNames that makes named regions carrying the real
    // dimension and tag.
    ASSERT_EQ(mesh.NumRegions(), 2u);
    const auto& bottom = mesh.HasRegion("bottom") ? mesh.Region(0) : mesh.Region(1);
    const auto& plate = mesh.HasRegion("plate") ? mesh.Region(1) : mesh.Region(0);
    EXPECT_EQ(bottom.mName, "bottom");
    EXPECT_EQ(bottom.mDim, 1);
    EXPECT_EQ(bottom.mTag, 8);
    EXPECT_EQ(bottom.mEntries.Size(), 1u);
    EXPECT_EQ(plate.mName, "plate");
    EXPECT_EQ(plate.mDim, 2);
    EXPECT_EQ(plate.mTag, 7);
    EXPECT_EQ(plate.mEntries.Size(), 2u);
}
}  // namespace

TEST(Gmsh, PeriodicAllLayoutsAndRoundTrips) {
    for (int version : {22, 40, 41})
        for (bool binary : {false, true})
            for (int width : {4, 8}) {
                SCOPED_TRACE(std::to_string(version) + "/" + std::to_string(binary) + "/" +
                             std::to_string(width));
                const auto path =
                    gmsh_write_fixture(mt::gmsh_periodic_fixture(version, binary, width));
                EXPECT_THROW(meshioplusplus::read_gmsh(path), meshioplusplus::ReadError);
                EXPECT_THROW(meshioplusplus::registry_read(path, "gmsh", {}),
                             meshioplusplus::ReadError);
                meshioplusplus::GmshInfo info;
                const auto mesh = meshioplusplus::read_gmsh(path, info);
                gmsh_check_periodic(info);
                // Reusing an info object replaces rather than duplicates its records.
                const auto again = meshioplusplus::read_gmsh(path, info);
                gmsh_check_periodic(info);
                for (int target : {22, 41}) {
                    const auto output = mt::temp_path(".msh");
                    if (target == 22)
                        meshioplusplus::write_gmsh22(output, mesh, binary, info);
                    else
                        meshioplusplus::write_gmsh41(output, mesh, binary, info);
                    meshioplusplus::GmshInfo back_info;
                    const auto back = meshioplusplus::read_gmsh(output, back_info);
                    gmsh_check_periodic(back_info);
                    EXPECT_EQ(back.NumPoints(), 4);
                    std::remove(output.c_str());
                }
                std::remove(path.c_str());
            }
}

TEST(Gmsh, PeriodicBeforeNodes) {
    auto bytes = mt::gmsh_periodic_fixture(41, false);
    const auto start = bytes.find("$Periodic");
    const auto section = bytes.substr(start);
    bytes.erase(start);
    bytes.insert(bytes.find("$Nodes"), section);
    const auto path = gmsh_write_fixture(bytes);
    meshioplusplus::GmshInfo info;
    const auto mesh = meshioplusplus::read_gmsh(path, info);
    gmsh_check_periodic(info);
    std::remove(path.c_str());
}

TEST(Gmsh, IndentedEmptyPeriodicStillRequiresInfo) {
    auto bytes = mt::gmsh_periodic_fixture(41, false);
    bytes.erase(bytes.find("$Periodic"));
    bytes += "  \t$Periodic\n0\n$EndPeriodic\n";
    const auto path = gmsh_write_fixture(bytes);
    EXPECT_THROW(meshioplusplus::read_gmsh(path), meshioplusplus::ReadError);
    meshioplusplus::ReadOptions opts;
    opts.mLenient = true;
    EXPECT_THROW(meshioplusplus::read_gmsh(path, opts), meshioplusplus::ReadError);
    meshioplusplus::GmshInfo info;
    const auto mesh = meshioplusplus::read_gmsh(path, info);
    EXPECT_TRUE(info.mPeriodic.empty());
    EXPECT_EQ(mesh.NumPoints(), 4);
    std::remove(path.c_str());
}

TEST(Gmsh, PeriodicRejectsMalformedRecords) {
    const std::vector<std::string> records = {"-1\n",
                                              "9999999999999999999999999\n",
                                              "1oops\n",
                                              "1\n4 1 2\n0\n0\n",
                                              "1\n1 0 2\n0\n0\n",
                                              "1\n1 1 2\n15\n",
                                              "1\n1 1 2\n16\nnan\n",
                                              "1\n1 1 2\n0\n-1\n",
                                              "1\n1 1 2\n0\n1\n30 999\n",
                                              "1\n1 1 2\n0\n1\n0 10\n",
                                              "1\n1 1 2\n0\n1\n30\n",
                                              "1\n1 2147483648 2\n0\n0\n",
                                              "1\n1 1 2\n0\n0\n$Other\n"};
    auto base = mt::gmsh_periodic_fixture(41, false);
    base.erase(base.find("$Periodic"));
    for (const auto& record : records) {
        SCOPED_TRACE(record);
        const auto path = gmsh_write_fixture(base + "$Periodic\n" + record + "$EndPeriodic\n");
        meshioplusplus::GmshInfo info;
        EXPECT_THROW(meshioplusplus::read_gmsh(path, info), meshioplusplus::ReadError);
        std::remove(path.c_str());
    }
    for (int version : {22, 40, 41}) {
        const auto bytes = mt::gmsh_periodic_fixture(version, true);
        const auto start = bytes.find("$Periodic");
        for (std::size_t n = start + 10; n < bytes.find("$EndPeriodic") + 12; ++n) {
            const auto path = gmsh_write_fixture(bytes.substr(0, n));
            meshioplusplus::GmshInfo info;
            EXPECT_THROW(meshioplusplus::read_gmsh(path, info), meshioplusplus::ReadError);
            std::remove(path.c_str());
        }
    }
}

TEST(Gmsh, PeriodicWriterValidatesBeforeCreatingFile) {
    const auto mesh = mt::tri_mesh();
    meshioplusplus::GmshInfo info;
    info.mPeriodic.emplace_back();
    auto& link = info.mPeriodic.back();
    link.mEntityTags = {1, 2, 1};
    link.mNodePairs = meshioplusplus::NDArray(meshioplusplus::DType::Int64, {1, 2});
    link.mNodePairs.As<std::int64_t>()[1] = 999;
    const auto path = mt::temp_path(".msh");
    EXPECT_THROW(meshioplusplus::write_gmsh22(path, mesh, false, info), meshioplusplus::WriteError);
    EXPECT_THROW(meshioplusplus::write_gmsh41(path, mesh, true, info), meshioplusplus::WriteError);
    link.mNodePairs.As<std::int64_t>()[1] = 0;
    link.mAffine.resize(15);
    EXPECT_THROW(meshioplusplus::write_gmsh41(path, mesh, false, info), meshioplusplus::WriteError);
    std::remove(path.c_str());
}

TEST(Gmsh, V22Ascii) {
    rt22(mt::tri_mesh(), false);
    rt22(mt::tet_mesh(), false);
    rt22(mt::hex_mesh(), false);
}
TEST(Gmsh, V22HasBothEncodingsInTheRegistry) {
    const auto path = mt::temp_path(".msh");
    for (const bool binary : {false, true}) {
        meshioplusplus::WriteOptions opts;
        opts.mEncoding =
            binary ? meshioplusplus::WriteEncoding::Binary : meshioplusplus::WriteEncoding::Ascii;
        meshioplusplus::registry_write_ex(path, mt::tri_mesh(), "gmsh22", opts);
        std::ifstream in(path);
        std::string line;
        std::getline(in, line);
        std::getline(in, line);
        EXPECT_EQ(line, binary ? "2.2 1 8" : "2.2 0 8");
    }
    std::remove(path.c_str());
}
TEST(Gmsh, V22Binary) {
    rt22(mt::tri_mesh(), true);
    rt22(mt::tet_mesh(), true);
}
TEST(Gmsh, V41Ascii) {
    rt41(mt::tri_mesh(), false);
    rt41(mt::tet_mesh(), false);
}
TEST(Gmsh, V41Binary) {
    rt41(mt::hex_mesh(), true);
}

TEST(Gmsh, V40AsciiAndBinaryThroughTheRegistry) {
    for (int width : {0, 4, 8}) {
        const std::string path = gmsh_write_fixture(mt::gmsh40_fixture(width != 0, width));
        const auto mesh = meshioplusplus::registry_read(path, "gmsh", {});
        ASSERT_EQ(mesh.NumPoints(), 4u);
        ASSERT_EQ(mesh.NumCellBlocks(), 3u);
        EXPECT_EQ(mesh.Cells(0).Type(), "line");
        EXPECT_EQ(mesh.Cells(1).Type(), "triangle");
        EXPECT_EQ(mesh.Cells(2).Type(), "line");
        EXPECT_EQ(mesh.Cells(0).Conn().As<std::int64_t>()[0], 1);
        EXPECT_EQ(mesh.Cells(0).Conn().As<std::int64_t>()[1], 0);
        EXPECT_EQ(mesh.Cells(1).Conn().As<std::int64_t>()[5], 3);
        EXPECT_EQ(mesh.Cells(2).Conn().As<std::int64_t>()[0], 3);
        EXPECT_EQ(physical_per_block(mesh), (std::vector<std::int64_t>{8, 7, 8}));
        ASSERT_EQ(mesh.NumRegions(), 2u);
        EXPECT_EQ(
            mesh.Region(mesh.FindRegion("edge", meshioplusplus::RegionKind::Cell)).NumEntries(),
            2u);
        EXPECT_FALSE(mesh.HasPointData("gmsh:dim_tags"));

        // Native writes remain 2.2 / 4.1; 4.0 input converts to either.
        const std::string out = mt::temp_path(".msh");
        meshioplusplus::write_gmsh22(out, mesh, width != 0);
        mt::expect_mesh_eq(mesh, meshioplusplus::read_gmsh(out));
        std::remove(out.c_str());
        std::remove(path.c_str());
    }
}

// A binary file says with its first integer, 1, which byte order its machine had.
TEST(Gmsh, FilesOfTheOtherByteOrder) {
    for (const int width : {4, 8}) {
        const std::string path = gmsh_write_fixture_binary(width, true);
        meshioplusplus::GmshInfo info;
        expect_entities_fixture(meshioplusplus::read_gmsh(path, info));
        EXPECT_EQ(info.mBoundingEntities.at(0), (std::vector<std::int32_t>{1, -2}));
        EXPECT_EQ(meshioplusplus::read_gmsh_metadata(path).mNumPoints, 4u);
        std::remove(path.c_str());
        for (const int version : {22, 40, 41}) {
            const std::string own =
                gmsh_write_fixture(mt::gmsh_periodic_fixture(version, true, width));
            const std::string other =
                gmsh_write_fixture(mt::gmsh_periodic_fixture(version, true, width, true));
            meshioplusplus::GmshInfo own_info, other_info;
            const auto expected = meshioplusplus::read_gmsh(own, own_info);
            mt::expect_mesh_eq(expected, meshioplusplus::read_gmsh(other, other_info));
            ASSERT_EQ(own_info.mPeriodic.size(), other_info.mPeriodic.size());
            std::remove(own.c_str());
            std::remove(other.c_str());
        }
    }
    std::string bad = mt::gmsh40_fixture(true);
    bad[bad.find("8\n") + 2] = 5;
    EXPECT_THROW(meshioplusplus::read_gmsh(gmsh_write_fixture(bad)), meshioplusplus::ReadError);
    // Integers of a width Gmsh does not write.
    std::string narrow = mt::gmsh_periodic_fixture(41, true, 8);
    narrow.replace(narrow.find("4.1 1 8"), 7, "4.1 1 2");
    EXPECT_THROW(meshioplusplus::read_gmsh(gmsh_write_fixture(narrow)), meshioplusplus::ReadError);
}

TEST(Gmsh, V40MalformedSectionsAreReadErrors) {
    const std::string original = mt::gmsh40_fixture(false);
    const std::vector<std::pair<std::string, std::string>> replacements = {
        {"4.0 0 8", "4.0 2 8"},
        {"4.0 0 8", "4.0 0"},
        {"$EndMeshFormat", "$MissingMeshFormat"},
        {"2 4\n11 1 0 2", "2 5\n11 1 0 2"},
        {"2 4\n11 1 0 2", "2 3\n11 1 0 2"},
        {"3 4\n11 1 1 1", "3 5\n11 1 1 1"},
        {"3 4\n11 1 1 1", "3 3\n11 1 1 1"},
        {"30 1 0 0", "10 1 0 0"},
        {"30 1 0 0", "0 1 0 0"},
        {"30 1 0 0", "4294967326 1 0 0"},
        {"90 10 30", "90 10 31"},
        {"90 10 30", "90 10 -2147483648"},
        {"11 1 0 2", "11 4 0 2"},
        {"11 1 0 2", "11 1 1 2"},
        {"11 1 1 1", "11 1 999 1"},
        {"$EndNodes", "$MissingNodes"},
        {"$EndEntities", "$MissingEntities"},
        {"$EndElements", ""},
    };
    for (const auto& [from, to] : replacements) {
        std::string text = original;
        text.replace(text.find(from), from.size(), to);
        const std::string path = gmsh_write_fixture(text);
        EXPECT_THROW(meshioplusplus::read_gmsh(path), meshioplusplus::ReadError) << from;
        std::remove(path.c_str());
    }
    for (int width : {4, 8}) {
        const std::string bytes = mt::gmsh40_fixture(true, width);
        for (const std::string marker : {"$EndEntities", "$EndNodes", "$EndElements"}) {
            const std::string path = gmsh_write_fixture(bytes.substr(0, bytes.find(marker) - 3));
            EXPECT_THROW(meshioplusplus::read_gmsh(path), meshioplusplus::ReadError);
            std::remove(path.c_str());
        }
    }
}
TEST(Gmsh, SecondOrder) {
    rt22(mt::tet10_mesh(), false);
    rt22(mt::hex20_mesh(), false);
    rt22(mt::wedge15_mesh(), false);
    rt22(mt::pyramid13_mesh(), false);
    // wedge18/pyramid14: roadmap §1 "gmsh pyramid14 (and wedge18) node
    // ordering is not permuted" -- both used to fall through to an empty
    // (identity) permutation. A round trip alone cannot catch a
    // wrong-but-consistently-inverse permutation pair; the independent
    // geometric check (every gmsh mid-edge/face-centre slot at the exact
    // midpoint/centroid gmsh's own edge/face tables predict) lives in
    // tests/python/test_gmsh.py, which shares this file's fixture
    // coordinates verbatim.
    rt22(mt::wedge18_mesh(), false);
    rt22(mt::pyramid14_mesh(), false);
}

TEST(Gmsh, EntitiesAscii) {
    const std::string path = gmsh_write_fixture(kEntitiesAscii);
    meshioplusplus::GmshInfo info;
    const meshioplusplus::Mesh mesh = meshioplusplus::read_gmsh(path, info);
    expect_entities_fixture(mesh);

    // Bounding entities are signed, so they ride GmshInfo rather than a Region.
    ASSERT_EQ(info.mBoundingEntities.size(), 3u);
    EXPECT_EQ(info.mBoundingEntities[0], (std::vector<std::int32_t>{1, -2}));
    EXPECT_EQ(info.mBoundingEntities[1], (std::vector<std::int32_t>{2, -3}));
    EXPECT_EQ(info.mBoundingEntities[2], (std::vector<std::int32_t>{1, 2}));
    std::remove(path.c_str());
}

TEST(Gmsh, EntitiesBinary) {
    // Both size_t widths: gmsh writes 4 as readily as 8 (example/data/example.msh
    // is a `4.1 0 4` file), and assuming 8 silently misreads every count.
    for (int data_size : {4, 8}) {
        const std::string path = gmsh_write_fixture_binary(data_size);
        meshioplusplus::GmshInfo info;
        const meshioplusplus::Mesh mesh = meshioplusplus::read_gmsh(path, info);
        expect_entities_fixture(mesh);
        ASSERT_EQ(info.mBoundingEntities.size(), 3u);
        EXPECT_EQ(info.mBoundingEntities[0], (std::vector<std::int32_t>{1, -2}));
        std::remove(path.c_str());
    }
}

TEST(Gmsh, EntitiesSurviveARoundTrip) {
    for (bool binary : {false, true}) {
        const std::string src = gmsh_write_fixture(kEntitiesAscii);
        meshioplusplus::GmshInfo info;
        const meshioplusplus::Mesh mesh = meshioplusplus::read_gmsh(src, info);

        const std::string out = mt::temp_path(".msh");
        meshioplusplus::write_gmsh41(out, mesh, binary, info);
        meshioplusplus::GmshInfo back_info;
        const meshioplusplus::Mesh back = meshioplusplus::read_gmsh(out, back_info);

        // Physical membership survives a 4.1 round-trip -- which before
        // $Entities was written only 2.2 could do.
        expect_entities_fixture(back);
        EXPECT_EQ(back_info.mBoundingEntities, info.mBoundingEntities);
        mt::expect_mesh_eq(mesh, back);
        std::remove(src.c_str());
        std::remove(out.c_str());
    }
}

TEST(Gmsh, EntitiesMetadataAgreesWithARealRead) {
    const std::string path = gmsh_write_fixture(kEntitiesAscii);
    const meshioplusplus::MeshMetadata meta = meshioplusplus::read_gmsh_metadata(path);
    const meshioplusplus::Mesh mesh = meshioplusplus::read_gmsh(path);

    EXPECT_EQ(meta.mNumPoints, mesh.NumPoints());
    ASSERT_EQ(meta.mCellBlocks.size(), mesh.NumCellBlocks());
    // A summary that named different arrays or groups than a real read would be
    // worse than no summary at all.
    EXPECT_NE(std::find(meta.mCellDataNames.begin(), meta.mCellDataNames.end(), "gmsh:physical"),
              meta.mCellDataNames.end());
    ASSERT_EQ(meta.mRegions.size(), mesh.NumRegions());
    for (const auto& rs : meta.mRegions) {
        bool found = false;
        for (std::size_t i = 0; i < mesh.NumRegions(); ++i) {
            const meshioplusplus::Region& r = mesh.Region(i);
            if (r.mName != rs.mName)
                continue;
            found = true;
            EXPECT_EQ(rs.mDim, r.mDim);
            EXPECT_EQ(rs.mTag, r.mTag);
            EXPECT_EQ(rs.mNumEntries, r.mEntries.Size());
        }
        EXPECT_TRUE(found) << rs.mName;
    }
    std::remove(path.c_str());
}

TEST(Gmsh, NoPhysicalTagsMeansNoPhysicalCellData) {
    // Dropping $PhysicalNames and every physical tag: synthesizing an all-zero
    // gmsh:physical would invent a group the file does not have.
    std::string text = kEntitiesAscii;
    const std::size_t b = text.find("$PhysicalNames");
    const std::size_t e = text.find("$EndPhysicalNames\n");
    text.erase(b, e + std::strlen("$EndPhysicalNames\n") - b);
    text.replace(text.find("1 0 0 0 1 0 0 1 8 2 1 -2"), std::strlen("1 0 0 0 1 0 0 1 8 2 1 -2"),
                 "1 0 0 0 1 0 0 0 2 1 -2");
    text.replace(text.find("1 0 0 0 1 1 0 1 7 2 1 2"), std::strlen("1 0 0 0 1 1 0 1 7 2 1 2"),
                 "1 0 0 0 1 1 0 0 2 1 2");

    const std::string path = gmsh_write_fixture(text);
    const meshioplusplus::Mesh mesh = meshioplusplus::read_gmsh(path);
    EXPECT_FALSE(mesh.HasCellData("gmsh:physical"));
    EXPECT_TRUE(mesh.HasCellData("gmsh:geometrical"));
    EXPECT_EQ(mesh.NumRegions(), 0u);
    std::remove(path.c_str());
}

TEST(Gmsh, WritingWithoutDimTagsEmitsNoEntities) {
    const std::string path = mt::temp_path(".msh");
    meshioplusplus::write_gmsh41(path, mt::tet_mesh(), false);
    std::ifstream is(path);
    const std::string text((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>());
    EXPECT_EQ(text.find("$Entities"), std::string::npos);
    std::remove(path.c_str());
}

// A mixed mesh has more than one cell block and so needs more than one 4.1
// entity. Without gmsh:dim_tags the writer gives each block an entity of its
// own, with a tag that is unique within the block's dimension.
namespace {
meshioplusplus::Mesh gmsh_tet_hex_mesh() {
    meshioplusplus::Mesh m;
    m.AssignPoints(mt::points_from({{0, 0, 0},
                                    {1, 0, 0},
                                    {1, 1, 0},
                                    {0, 1, 0},
                                    {0, 0, 1},
                                    {1, 0, 1},
                                    {1, 1, 1},
                                    {0, 1, 1},
                                    {2, 0, 0},
                                    {2, 1, 0},
                                    {2, 0, 1}}));
    m.AddCellBlock("tetra", mt::conn_from({{1, 8, 2, 5}, {2, 8, 9, 10}}));
    m.AddCellBlock("hexahedron", mt::conn_from({{0, 1, 2, 3, 4, 5, 6, 7}}));
    return m;
}

std::string gmsh_slurp(const std::string& rPath) {
    std::ifstream is(rPath, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>());
}

// The entity tag of every block, as the written file names it.
std::vector<std::int64_t> gmsh_block_entity_tags(const meshioplusplus::Mesh& rMesh) {
    std::vector<std::int64_t> tags;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b)
        tags.push_back(meshioplusplus::detail::read_int(rMesh.CellData("gmsh:geometrical", b), 0));
    return tags;
}
}  // namespace

TEST(Gmsh, MixedMeshWithoutDimTagsWritesAnEntityPerBlock) {
    // Every block of each mesh has the same dimension, so the entity tags the
    // file names must all differ.
    // Built one at a time: a KRATOS mesh is not copy-constructible, so the two
    // cannot share an initializer list.
    for (const auto make : {&mt::tri_quad_mesh, &gmsh_tet_hex_mesh}) {
        const meshioplusplus::Mesh mesh = make();
        for (bool binary : {false, true}) {
            const std::string path = mt::temp_path(".msh");
            meshioplusplus::write_gmsh41(path, mesh, binary);
            if (!binary) {
                EXPECT_NE(gmsh_slurp(path).find("$Entities"), std::string::npos);
            }

            const meshioplusplus::Mesh back = meshioplusplus::read_gmsh(path);
            ASSERT_EQ(back.NumPoints(), mesh.NumPoints());
            ASSERT_EQ(back.NumCellBlocks(), mesh.NumCellBlocks()) << "binary=" << binary;
            for (std::size_t b = 0; b < mesh.NumCellBlocks(); ++b) {
                EXPECT_EQ(back.Cells(b).Type(), mesh.Cells(b).Type());
                EXPECT_EQ(back.Cells(b).NumCells(), mesh.Cells(b).NumCells());
            }
            const std::vector<std::int64_t> tags = gmsh_block_entity_tags(back);
            for (std::size_t i = 0; i < tags.size(); ++i)
                for (std::size_t j = i + 1; j < tags.size(); ++j)
                    EXPECT_NE(tags[i], tags[j])
                        << "blocks " << i << " and " << j << " share an entity";
            // No region was given, so none is invented.
            EXPECT_EQ(back.NumRegions(), 0u);
            EXPECT_FALSE(back.HasCellData("gmsh:physical"));
            std::remove(path.c_str());
        }
    }
}

TEST(Gmsh, MixedMeshEntityTagsAreFreeTagsInTheirDimension) {
    // tri_quad_mesh is triangle, quad, triangle: three dimension-2 blocks.
    const std::string path = mt::temp_path(".msh");
    meshioplusplus::write_gmsh41(path, mt::tri_quad_mesh(), false);
    const meshioplusplus::Mesh back = meshioplusplus::read_gmsh(path);
    EXPECT_EQ(gmsh_block_entity_tags(back), (std::vector<std::int64_t>{1, 2, 3}));

    // A tet block and a hex block are both dimension 3: tags 1 and 2.
    meshioplusplus::write_gmsh41(path, gmsh_tet_hex_mesh(), false);
    const meshioplusplus::Mesh back3 = meshioplusplus::read_gmsh(path);
    EXPECT_EQ(gmsh_block_entity_tags(back3), (std::vector<std::int64_t>{1, 2}));
    std::remove(path.c_str());
}

// Blocks of one region used to collide: the entity tag was the region tag, and
// a triangle and a quad block of one region are two entities of dimension 2.
TEST(Gmsh, OneRegionSpanningTwoBlocksOfADimensionGetsTwoEntities) {
    meshioplusplus::Mesh mesh = mt::tri_quad_mesh();  // triangle(2), quad(1), triangle(1)
    meshioplusplus::NDArray entries =
        meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Int64, {4});
    for (std::int64_t i = 0; i < 4; ++i)
        entries.As<std::int64_t>()[i] = i;
    mesh.AddRegion(
        meshioplusplus::Region("plate", meshioplusplus::RegionKind::Cell, std::move(entries)));

    for (bool binary : {false, true}) {
        const std::string path = mt::temp_path(".msh");
        meshioplusplus::write_gmsh41(path, mesh, binary);
        const meshioplusplus::Mesh back = meshioplusplus::read_gmsh(path);
        ASSERT_EQ(back.NumCellBlocks(), 3u) << "binary=" << binary;
        // The region tag stays on the first block as its entity tag; the others
        // take the next free tags of the dimension.
        EXPECT_EQ(gmsh_block_entity_tags(back), (std::vector<std::int64_t>{1, 2, 3}));
        ASSERT_NE(back.FindRegion("plate", meshioplusplus::RegionKind::Cell),
                  meshioplusplus::Mesh::npos);
        const meshioplusplus::Region& plate =
            back.Region(back.FindRegion("plate", meshioplusplus::RegionKind::Cell));
        EXPECT_EQ(plate.NumEntries(), 4u);
        EXPECT_EQ(plate.mDim, 2);
        std::remove(path.c_str());
    }
}

// A region tag that no other block of its dimension holds stays the entity
// tag, so a block-aligned mesh keeps writing the entities it always did.
TEST(Gmsh, UniqueRegionTagsStayTheEntityTags) {
    meshioplusplus::Mesh mesh = gmsh_tet_hex_mesh();
    meshioplusplus::NDArray tets =
        meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Int64, {2});
    tets.As<std::int64_t>()[0] = 0;
    tets.As<std::int64_t>()[1] = 1;
    meshioplusplus::NDArray hex =
        meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Int64, {1});
    hex.As<std::int64_t>()[0] = 2;  // the hex is global cell 2
    mesh.AddRegion(
        meshioplusplus::Region("tets", meshioplusplus::RegionKind::Cell, 3, 7, std::move(tets)));
    mesh.AddRegion(
        meshioplusplus::Region("hex", meshioplusplus::RegionKind::Cell, 3, 4, std::move(hex)));

    const std::string path = mt::temp_path(".msh");
    meshioplusplus::write_gmsh41(path, mesh, false);
    const meshioplusplus::Mesh back = meshioplusplus::read_gmsh(path);
    ASSERT_EQ(back.NumCellBlocks(), 2u);
    EXPECT_EQ(gmsh_block_entity_tags(back), (std::vector<std::int64_t>{7, 4}));
    std::remove(path.c_str());
}

// Roadmap §1 tier B3: an untagged Cell region (as Abaqus/MED/MDPA produce --
// mTag == -1, mDim == -1) gets a freshly allocated tag rather than being
// dropped from $PhysicalNames/gmsh:physical.
TEST(Gmsh, UntaggedRegionGetsAnAllocatedTagOnWrite22) {
    meshioplusplus::Mesh mesh = mt::hex_mesh();  // one block, one cell
    meshioplusplus::NDArray entries =
        meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Int64, {1});
    entries.As<std::int64_t>()[0] = 0;
    mesh.AddRegion(
        meshioplusplus::Region("body", meshioplusplus::RegionKind::Cell, std::move(entries)));

    const std::string path = mt::temp_path(".msh");
    meshioplusplus::write_gmsh22(path, mesh, false);
    const meshioplusplus::Mesh back = meshioplusplus::read_gmsh(path);

    ASSERT_EQ(back.NumRegions(), 1u);
    EXPECT_EQ(back.Region(0).mName, "body");
    EXPECT_GE(back.Region(0).mTag, 0) << "an allocated tag must not round-trip as -1";
    EXPECT_EQ(back.Region(0).mDim, 3);
    ASSERT_EQ(back.Region(0).NumEntries(), 1u);
    EXPECT_EQ(back.Region(0).Entries()[0], 0);
    std::remove(path.c_str());
}

// The 4.1 writer's $Elements model is one gmsh entity per meshio++ cell
// block, so an untagged region survives there too when (as here) it covers
// a WHOLE block -- unlike Registry.Gmsh22RoundTripsRegionMembershipThrough-
// TheRegistryDispatch's partially-tagged fixture, which cannot be.
TEST(Gmsh, UntaggedRegionSurvivesA41RoundTripWhenBlockAligned) {
    meshioplusplus::Mesh mesh = mt::hex_mesh();
    meshioplusplus::NDArray entries =
        meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Int64, {1});
    entries.As<std::int64_t>()[0] = 0;
    mesh.AddRegion(
        meshioplusplus::Region("body", meshioplusplus::RegionKind::Cell, std::move(entries)));

    const std::string path = mt::temp_path(".msh");
    meshioplusplus::write_gmsh41(path, mesh, false);
    std::ifstream is(path);
    const std::string text((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>());
    EXPECT_NE(text.find("$Entities"), std::string::npos);

    const meshioplusplus::Mesh back = meshioplusplus::read_gmsh(path);
    ASSERT_EQ(back.NumRegions(), 1u);
    EXPECT_EQ(back.Region(0).mName, "body");
    EXPECT_EQ(back.Region(0).mDim, 3);
    std::remove(path.c_str());
}

TEST(Gmsh, TagAllocationIsPerDimensionAndDeterministic) {
    meshioplusplus::Mesh mesh = mt::tet_mesh();  // 2 tetrahedra, 1 block
    meshioplusplus::NDArray all =
        meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Int64, {2});
    all.As<std::int64_t>()[0] = 0;
    all.As<std::int64_t>()[1] = 1;
    // Both regions cover the WHOLE (only) block, so they collide on every
    // cell -- exercised separately below. Here: a solo untagged region gets
    // tag 1 in its own (inferred) dimension, since nothing else claims dim 3.
    mesh.AddRegion(
        meshioplusplus::Region("solid", meshioplusplus::RegionKind::Cell, std::move(all)));

    const std::string path = mt::temp_path(".msh");
    meshioplusplus::write_gmsh22(path, mesh, false);
    const meshioplusplus::Mesh back = meshioplusplus::read_gmsh(path);
    ASSERT_EQ(back.NumRegions(), 1u);
    EXPECT_EQ(back.Region(0).mTag, 1);
    std::remove(path.c_str());
}

TEST(Gmsh, TwoUntaggedRegionsSharingACellWarnsAndKeepsTheFirst) {
    meshioplusplus::Mesh mesh = mt::tet_mesh();  // 2 tetrahedra
    meshioplusplus::NDArray both =
        meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Int64, {2});
    both.As<std::int64_t>()[0] = 0;
    both.As<std::int64_t>()[1] = 1;
    meshioplusplus::NDArray one =
        meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Int64, {1});
    one.As<std::int64_t>()[0] = 0;
    // "first" is added before "second", so region ORDER (not name) decides.
    mesh.AddRegion(
        meshioplusplus::Region("first", meshioplusplus::RegionKind::Cell, std::move(both)));
    mesh.AddRegion(
        meshioplusplus::Region("second", meshioplusplus::RegionKind::Cell, std::move(one)));

    const std::string path = mt::temp_path(".msh");
    meshioplusplus::write_gmsh22(path, mesh, false);
    const meshioplusplus::Mesh back = meshioplusplus::read_gmsh(path);

    // Cell 0 is claimed by "first" (added first); cell 1 belongs to "first"
    // alone. "second" survives as a name (via $PhysicalNames/field_data) but
    // its gmsh:physical membership lost the contested cell to "first".
    ASSERT_NE(back.FindRegion("first", meshioplusplus::RegionKind::Cell),
              meshioplusplus::Mesh::npos);
    const meshioplusplus::Region& first =
        back.Region(back.FindRegion("first", meshioplusplus::RegionKind::Cell));
    EXPECT_EQ(first.NumEntries(), 2u);
    std::remove(path.c_str());
}

// Cell data with fewer values than the elements it annotates used to be read
// past the end of its array (fuzz shard 3: heap-buffer-overflow in slice_rows).
TEST(Gmsh, ShortCellDataIsAReadError) {
    const std::string text = mt::gmsh40_fixture(false) +
                             "$ElementData\n1\n\"u\"\n1\n0\n3\n0\n1\n1\n7 2.5\n$EndElementData\n";
    const std::string path = gmsh_write_fixture(text);
    try {
        meshioplusplus::read_gmsh(path);
        ADD_FAILURE() << "cell data with one value for four elements was read";
    } catch (const meshioplusplus::ReadError& e) {
        EXPECT_NE(std::string(e.what()).find("fewer values"), std::string::npos) << e.what();
    }
    std::remove(path.c_str());
}

// The format of Gmsh 5.
TEST(Gmsh42, ReadsPolytopesAndDataByTag) {
    const std::string path = gmsh_write_fixture(mt::gmsh42_fixture());
    meshioplusplus::GmshInfo info;
    const meshioplusplus::Mesh mesh = meshioplusplus::read_gmsh(path, info);
    ASSERT_EQ(mesh.NumPoints(), 9U);
    ASSERT_EQ(mesh.NumCellBlocks(), 5U);
    EXPECT_EQ(mesh.Cells(0).Type(), "triangle");
    EXPECT_EQ(mesh.Cells(1).Type(), "line");
    EXPECT_EQ(mesh.Cells(2).Type(), "polygon");
    EXPECT_EQ(mesh.Cells(2).NumCells(), 2U);
    const std::int64_t* row = mesh.Cells(2).Row(1);
    EXPECT_EQ((std::vector<std::int64_t>{row, row + 4}), (std::vector<std::int64_t>{1, 2, 5, 4}));
    EXPECT_EQ(mesh.Cells(4).Type(), "polyhedron");
    ASSERT_EQ(mesh.Cells(4).NumFaces(0), 5U);
    const auto [face, size] = mesh.Cells(4).Face(0, 1);
    EXPECT_EQ((std::vector<std::int64_t>{face, face + size}), (std::vector<std::int64_t>{6, 7, 8}));
    EXPECT_EQ(physical_per_block(mesh), (std::vector<std::int64_t>{0, 0, 7, 0, 9}));
    EXPECT_EQ(info.mBoundingEntities.at(2), (std::vector<std::int32_t>{4}));
    EXPECT_EQ(info.mBoundingEntities.at(4), (std::vector<std::int32_t>{1, -2}));

    const auto value = [](const meshioplusplus::NDArray& rA, std::size_t K) {
        return meshioplusplus::detail::read_double(rA, K);
    };
    EXPECT_EQ(value(mesh.PointData("z"), 0), 0.5);
    EXPECT_TRUE(std::isnan(value(mesh.PointData("z"), 1)));
    EXPECT_EQ(value(mesh.PointData("z"), 8), 7.0);
    // Every row of "id" is its element's tag: 12 comes before 4 in the file.
    EXPECT_EQ(value(mesh.CellData("id", 0), 0), 12.0);
    EXPECT_EQ(value(mesh.CellData("id", 0), 1), 4.0);
    EXPECT_TRUE(std::isnan(value(mesh.CellData("id", 1), 0)));
    EXPECT_EQ(value(mesh.CellData("id", 2), 1), 21.0);
    EXPECT_TRUE(std::isnan(value(mesh.CellData("id", 3), 0)));
    EXPECT_EQ(value(mesh.CellData("id", 4), 0), 40.0);
    const auto& r_en = mesh.CellData("gmsh:element_node:en", 0);
    EXPECT_EQ(r_en.Shape(), (std::vector<std::size_t>{2, 3}));
    EXPECT_TRUE(std::isnan(value(r_en, 0)));
    EXPECT_EQ(value(r_en, 5), 4.3);
    EXPECT_EQ(value(mesh.CellData("gmsh:element_node:en", 2), 3), 20.4);

    const auto meta = meshioplusplus::read_gmsh_metadata(path);
    ASSERT_EQ(meta.mCellBlocks.size(), 5U);
    EXPECT_EQ(meta.mCellBlocks[2].mType, "polygon");
    EXPECT_TRUE(meta.mCellBlocks[2].mRagged);
    EXPECT_EQ(meta.mCellBlocks[4].mNumCells, 1U);
    std::remove(path.c_str());
}

TEST(Gmsh42, PolytopesRoundTrip) {
    const std::string in = gmsh_write_fixture(mt::gmsh42_fixture());
    meshioplusplus::GmshInfo info;
    const meshioplusplus::Mesh mesh = meshioplusplus::read_gmsh(in, info);
    std::remove(in.c_str());
    const auto rows = [](const auto& rBlock) {
        std::vector<std::vector<std::int64_t>> out;
        for (std::size_t c = 0; c < rBlock.NumCells() && rBlock.IsRagged(); ++c) {
            if (!rBlock.IsPolyhedron()) {
                out.emplace_back(rBlock.Row(c), rBlock.Row(c) + rBlock.RowSize(c));
                continue;
            }
            for (std::size_t f = 0; f < rBlock.NumFaces(c); ++f) {
                const auto [nodes, size] = rBlock.Face(c, f);
                out.emplace_back(nodes, nodes + size);
            }
        }
        return out;
    };
    for (const bool binary : {false, true}) {
        const std::string path = mt::temp_path(".msh");
        meshioplusplus::write_gmsh41(path, mesh, binary, info);
        {
            std::ifstream file(path, std::ios::binary);
            std::string line;
            std::getline(file, line);
            std::getline(file, line);
            EXPECT_EQ(line, binary ? "4.2 1 8" : "4.2 0 8");
        }
        meshioplusplus::GmshInfo again;
        const meshioplusplus::Mesh back = meshioplusplus::read_gmsh(path, again);
        mt::expect_points_close(mesh, back, 0.0);
        ASSERT_EQ(back.NumCellBlocks(), mesh.NumCellBlocks());
        for (std::size_t b = 0; b < mesh.NumCellBlocks(); ++b) {
            EXPECT_EQ(back.Cells(b).Type(), mesh.Cells(b).Type());
            EXPECT_EQ(back.Cells(b).NumCells(), mesh.Cells(b).NumCells());
            EXPECT_EQ(rows(back.Cells(b)), rows(mesh.Cells(b)));
        }
        EXPECT_EQ(again.mBoundingEntities, info.mBoundingEntities);
        EXPECT_EQ(physical_per_block(back), physical_per_block(mesh));
        EXPECT_EQ(meshioplusplus::detail::read_double(back.CellData("id", 0), 1), 4.0);
        EXPECT_EQ(back.CellData("gmsh:element_node:en", 2).Shape(),
                  (std::vector<std::size_t>{2, 4}));
        std::remove(path.c_str());
    }
}

// A block two regions share is split into an entity for each, whatever its cells are made of.
TEST(Gmsh42, RegionsSplitRaggedBlocks) {
    meshioplusplus::Mesh mesh;
    meshioplusplus::NDArray points =
        meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Float64, {7, 3});
    const std::vector<double> xyz{0, 0, 0, 1, 0, 0, 2, 0, 0, 0, 1, 0, 1, 1, 0, 2, 1, 0, 1, 2, 0};
    std::copy(xyz.begin(), xyz.end(), points.As<double>());
    mesh.AssignPoints(std::move(points));
    mesh.AddPolygonBlock("polygon", std::vector<std::int64_t>{0, 1, 4, 3, 1, 2, 5, 4, 3, 4, 6},
                         std::vector<std::int64_t>{0, 4, 8, 11});
    for (const auto& [name, cells] : std::vector<std::pair<std::string, std::vector<std::int64_t>>>{
             {"a", {0, 2}}, {"b", {1}}}) {
        meshioplusplus::NDArray entries =
            meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Int64, {cells.size()});
        std::copy(cells.begin(), cells.end(), entries.As<std::int64_t>());
        mesh.AddRegion(meshioplusplus::Region(name, meshioplusplus::RegionKind::Cell, 2, -1,
                                              std::move(entries)));
    }
    const std::string path = mt::temp_path(".msh");
    meshioplusplus::write_gmsh41(path, mesh, true);
    const meshioplusplus::Mesh back = meshioplusplus::read_gmsh(path);
    ASSERT_EQ(back.NumCellBlocks(), 2U);
    EXPECT_EQ(back.Cells(0).RowSize(1), 3U);
    EXPECT_EQ(back.Region(back.FindRegion("a", meshioplusplus::RegionKind::Cell)).NumEntries(), 2U);
    EXPECT_EQ(back.Region(back.FindRegion("b", meshioplusplus::RegionKind::Cell)).NumEntries(), 1U);
    std::remove(path.c_str());
}

TEST(Gmsh42, MalformedPolytopesAreReadErrors) {
    const std::string good = mt::gmsh42_fixture();
    for (const auto& [from, to] : std::vector<std::pair<std::string, std::string>>{
             {"2 2 34 1\n", "2 2 33 1\n"},              // not a polytope type
             {"0 6\n", "0 5\n"},                        // a record longer than its offsets say
             {"0 6\n", "0 7\n"},                        // and a shorter one
             {"30 3 1 2 4 0", "30 3 1 2 8 0"},          // no such node
             {"30 3 1 2 4 0", "30 999999999 1 2 4 0"},  // more nodes than the file holds
             {"3 4 20 40\n", "99999999999 4 20 40\n"},  // more blocks
             {"1 5 4 40\n5\n", "1 5 4 40\n50\n"}}) {    // more data rows
        std::string text = good;
        text.replace(text.find(from), from.size(), to);
        const std::string path = gmsh_write_fixture(text);
        EXPECT_THROW(meshioplusplus::read_gmsh(path), meshioplusplus::ReadError) << to;
        std::remove(path.c_str());
    }
}

// What Gmsh writes for a partitioned mesh in 4.2 is kept as 4.1 has it, and as such goes back
// into the 4.1 file a mesh without polytopes gives.
TEST(Gmsh42, GhostAndPartitionSectionsAreKeptAs41) {
    const std::string head = "$MeshFormat\n4.2 0 8\n$EndMeshFormat\n";
    const std::string body =
        "$PartitionedEntities\n2\n1\n9 1\n1 1 0 0\n"
        "3 0 1 1 1 0 0 0 0 \n"
        "4 1 1 2 1 2 0 0 0 1 0 0 1 8 1 3 1 0 3 \n$EndPartitionedEntities\n"
        "$Nodes\n1 3 1 3\n1 4 0 3\n1\n2\n3\n0 0 0\n1 0 0\n2 0 0\n$EndNodes\n"
        "$Elements\n1 2 1 2\n1 4 1 2\n1 1 2\n2 2 3\n$EndElements\n"
        "$GhostElements\n2 3\n1 2 2\n2 1\n1 3 1\n2\n$EndGhostElements\n";
    const std::string path = gmsh_write_fixture(head + body);
    const meshioplusplus::Mesh mesh = meshioplusplus::read_gmsh(path);
    std::remove(path.c_str());
    const auto text = [&](const char* pName) {
        const auto& r_bytes = mesh.FieldData(std::string("gmsh:section:") + pName);
        return std::string(reinterpret_cast<const char*>(r_bytes.Data()), r_bytes.Size());
    };
    EXPECT_EQ(text("GhostElements"), "2\n1 1 1 2\n2 1 2 2 3\n");
    EXPECT_EQ(text("PartitionedEntities"),
              "2\n1\n9 1\n1 1 0 0\n3 0 1 1 1 0 0 0 0 \n4 1 1 2 1 2 0 0 0 1 0 0 1 8 1 3 \n");
    EXPECT_EQ(meshioplusplus::detail::read_int(mesh.CellData("partition:ghost", 0), 1), 1);
}

// Gmsh's own 4.0 files say "4".
TEST(Gmsh, PlainVersion4IsTheLayoutTheFileHas) {
    for (const bool binary : {false, true}) {
        std::string text = mt::gmsh40_fixture(binary);
        text.replace(text.find("4.0"), 3, "4");
        const std::string path = gmsh_write_fixture(text);
        EXPECT_EQ(meshioplusplus::read_gmsh(path).NumCellBlocks(), 3U);
        EXPECT_EQ(meshioplusplus::registry_read_metadata(path, "gmsh", {}).mCellBlocks.size(), 3U);
        std::remove(path.c_str());
    }
}

// Gmsh writes its rows in tag order, which is not the order of a file with triangles and
// quads of one surface; a view may cover part of the mesh.
TEST(Gmsh, ElementDataGoesByTag) {
    const std::string head =
        "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n5\n1 0 0 0\n2 1 0 0\n3 1 1 0\n"
        "4 0 1 0\n5 2 0 0\n$EndNodes\n$Elements\n2\n8 3 2 0 1 1 2 3 4\n5 2 2 0 1 2 5 3\n"
        "$EndElements\n$ElementData\n1\n\"u\"\n1\n0\n3\n0\n1\n";
    const auto read = [&](const std::string& rRows) {
        const std::string path = gmsh_write_fixture(head + rRows + "$EndElementData\n");
        const meshioplusplus::Mesh mesh = meshioplusplus::read_gmsh(path);
        std::remove(path.c_str());
        return std::pair(meshioplusplus::detail::read_double(mesh.CellData("u", 0), 0),
                         meshioplusplus::detail::read_double(mesh.CellData("u", 1), 0));
    };
    EXPECT_EQ(read("2\n5 50\n8 80\n"), std::pair(80.0, 50.0));
    const auto [quad, triangle] = read("1\n5 50\n");
    EXPECT_TRUE(std::isnan(quad));
    EXPECT_EQ(triangle, 50.0);
    // Rows numbered 1 to N beside other element tags go by position.
    EXPECT_EQ(read("2\n1 10\n2 20\n"), std::pair(10.0, 20.0));
}

TEST(Gmsh41, ParametricNodesAreRead) {
    const std::string path = mt::temp_path(".msh");
    {
        std::ofstream out(path);
        out << "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n$Nodes\n3 3 1 3\n"
               "0 1 0 1\n1\n0 0 0\n"
               "1 1 1 1\n2\n0.5 0 0 0.25\n"
               "2 1 1 1\n3\n0.5 0.5 0 0.5 0.75\n$EndNodes\n"
               "$Elements\n1 1 1 1\n2 1 2 1\n1 1 2 3\n$EndElements\n";
    }
    const meshioplusplus::Mesh mesh = meshioplusplus::read_gmsh(path);
    ASSERT_EQ(mesh.NumPoints(), 3U);
    ASSERT_TRUE(mesh.HasPointData("gmsh:parametric"));
    const double* p = mesh.PointData("gmsh:parametric").As<double>();
    EXPECT_TRUE(std::isnan(p[0]));
    EXPECT_EQ(p[3], 0.25);
    EXPECT_TRUE(std::isnan(p[4]));
    EXPECT_EQ(p[6], 0.5);
    EXPECT_EQ(p[7], 0.75);
    EXPECT_EQ(mesh.Points().As<double>()[7], 0.5);  // y of node 3
}

TEST(Gmsh, ElementNodeDataIpLayoutAndIpToPoints) {
    const std::string path = gmsh_write_fixture(
        "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n"
        "$Nodes\n4\n1 0 0 0\n2 1 0 0\n3 1 1 0\n4 0 1 0\n$EndNodes\n"
        "$Elements\n2\n"
        "1 2 2 10 1 1 2 3\n"
        "2 2 2 10 1 1 3 4\n"
        "$EndElements\n"
        "$ElementNodeData\n1\n\"temp\"\n1\n0.0\n3\n0\n1\n2\n"
        "1 3 10.0 20.0 30.0\n"
        "2 3 14.0 34.0 40.0\n"
        "$EndElementNodeData\n");
    const meshioplusplus::Mesh mesh = meshioplusplus::read_gmsh(path);
    const std::string key = "gmsh:element_node:temp";
    ASSERT_TRUE(mesh.HasCellData(key));
    ASSERT_TRUE(mesh.HasFieldData("meshio:ip:" + key));
    const auto& layout = mesh.FieldData("meshio:ip:" + key);
    ASSERT_EQ(layout.Size(), 3U);
    EXPECT_EQ(layout.As<std::int64_t>()[0], 3);
    EXPECT_EQ(layout.As<std::int64_t>()[1], 1);
    EXPECT_EQ(layout.As<std::int64_t>()[2], 0);

    const auto res = meshioplusplus::ip_to_points(mesh);
    ASSERT_TRUE(res.mMesh.HasPointData(key));
    const double* pd = res.mMesh.PointData(key).As<double>();
    EXPECT_NEAR(pd[0], 12.0, 1e-12);  // avg(10, 14)
    EXPECT_NEAR(pd[1], 20.0, 1e-12);
    EXPECT_NEAR(pd[2], 32.0, 1e-12);  // avg(30, 34)
    EXPECT_NEAR(pd[3], 40.0, 1e-12);
    std::remove(path.c_str());
}

TEST(Gmsh, Msh22PartitionAndGhostTags) {
    const std::string path = gmsh_write_fixture(
        "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n"
        "$Nodes\n4\n1 0 0 0\n2 1 0 0\n3 1 1 0\n4 0 1 0\n$EndNodes\n"
        "$Elements\n2\n"
        "1 2 4 10 1 1 1 1 2 3\n"
        "2 2 5 10 1 2 2 -1 1 3 4\n"
        "$EndElements\n");
    const meshioplusplus::Mesh mesh = meshioplusplus::read_gmsh(path);
    ASSERT_EQ(mesh.NumCellBlocks(), 1U);
    ASSERT_EQ(mesh.Cells(0).NumCells(), 2U);
    ASSERT_TRUE(mesh.HasCellData("partition:part"));
    ASSERT_TRUE(mesh.HasCellData("partition:ghost"));
    const std::int64_t* part = mesh.CellData("partition:part", 0).As<std::int64_t>();
    const std::int64_t* ghost = mesh.CellData("partition:ghost", 0).As<std::int64_t>();
    EXPECT_EQ(part[0], 1);
    EXPECT_EQ(part[1], 2);
    EXPECT_EQ(ghost[0], 0);
    EXPECT_EQ(ghost[1], 1);
    std::remove(path.c_str());
}
