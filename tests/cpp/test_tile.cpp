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

// Tests for operations/tile.hpp.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/src/detail/little_endian.hpp"
#include "../../src/cpp/src/detail/json_value.hpp"
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/gltf.hpp"
#include "meshioplusplus/operations/hausdorff.hpp"
#include "meshioplusplus/operations/tile.hpp"
#include "meshioplusplus/region.hpp"
#include "thread_sweep.hpp"

namespace fs = std::filesystem;
using namespace meshioplusplus;
using meshioplusplus::detail::JsonValue;

namespace {

using Point = std::array<double, 3>;

const JsonValue& at(const JsonValue& rValue, const std::string& rKey) {
    const JsonValue* p = rValue.Find(rKey);
    if (p == nullptr)
        throw std::runtime_error("no member " + rKey);
    return *p;
}

// A bumpy open sheet of 2 n^2 triangles, off the origin.
Mesh sheet(int n) {
    std::vector<std::vector<double>> pts;
    std::vector<std::vector<std::int64_t>> tris;
    for (int j = 0; j <= n; ++j)
        for (int i = 0; i <= n; ++i) {
            const double x = static_cast<double>(i) / n;
            const double y = static_cast<double>(j) / n;
            pts.push_back({100.0 + x, -40.0 + y, 0.1 * std::sin(9.0 * x) * std::cos(7.0 * y)});
        }
    const auto id = [n](int i, int j) { return static_cast<std::int64_t>(j * (n + 1) + i); };
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            tris.push_back({id(i, j), id(i + 1, j), id(i + 1, j + 1)});
            tris.push_back({id(i, j), id(i + 1, j + 1), id(i, j + 1)});
        }
    return mt::make_mesh(pts, "triangle", tris);
}

TileOptions options(std::int64_t MaxTriangles) {
    TileOptions o;
    o.mMaxTriangles = MaxTriangles;
    return o;
}

// One tile of the tree with its content read back.
struct Tile {
    std::string mPath;
    double mError = 0.0;
    std::vector<double> mBox;
    int mParent = -1;
    std::vector<int> mChildren;
    JsonValue mGltf;
    std::string mBin;
};

struct Tileset {
    JsonValue mJson;
    std::vector<Tile> mTiles;
    std::map<std::string, std::string> mBytes;
};

std::uint32_t u32(const std::string& rData, std::size_t Offset) {
    std::uint32_t v = 0;
    for (int k = 3; k >= 0; --k)
        v = (v << 8) | static_cast<unsigned char>(rData[Offset + static_cast<std::size_t>(k)]);
    return v;
}

void collect(const JsonValue& rNode, int Parent, Tileset& rOut) {
    Tile t;
    t.mPath = at(at(rNode, "content"), "uri").mString;
    t.mError = at(rNode, "geometricError").mNumber;
    for (const JsonValue& v : at(at(rNode, "boundingVolume"), "box").mItems)
        t.mBox.push_back(v.mNumber);
    t.mParent = Parent;
    const std::string& bytes = rOut.mBytes.at(t.mPath);
    const std::uint32_t json = u32(bytes, 12);
    t.mGltf = detail::parse_json(std::string_view(bytes).substr(20, json), "test");
    t.mBin = bytes.substr(28 + json);
    const int self = static_cast<int>(rOut.mTiles.size());
    rOut.mTiles.push_back(std::move(t));
    if (Parent >= 0)
        rOut.mTiles[static_cast<std::size_t>(Parent)].mChildren.push_back(self);
    if (const JsonValue* p_children = rNode.Find("children"))
        for (const JsonValue& r_child : p_children->mItems)
            collect(r_child, self, rOut);
}

Tileset decode(const TileFiles& rFiles) {
    Tileset out;
    for (const TileFile& f : rFiles.mFiles)
        out.mBytes[f.mPath] = f.mBytes;
    out.mJson = detail::parse_json(out.mBytes.at("tileset.json"), "test");
    collect(at(out.mJson, "root"), -1, out);
    return out;
}

const JsonValue& primitive(const Tile& rTile) {
    return at(at(rTile.mGltf, "meshes").mItems[0], "primitives").mItems[0];
}

std::vector<float> floats(const Tile& rTile, const std::string& rAttribute) {
    const auto index =
        static_cast<std::size_t>(at(at(primitive(rTile), "attributes"), rAttribute).mInteger);
    const JsonValue& acc = at(rTile.mGltf, "accessors").mItems[index];
    const JsonValue& view = at(rTile.mGltf, "bufferViews")
                                .mItems[static_cast<std::size_t>(at(acc, "bufferView").mInteger)];
    std::vector<float> out(static_cast<std::size_t>(at(view, "byteLength").mInteger) / 4);
    const char* p = rTile.mBin.data() + at(view, "byteOffset").mInteger;
    for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = meshioplusplus::detail::load_le<float>(p + 4 * i);
    return out;
}

std::vector<std::uint32_t> indices(const Tile& rTile) {
    const JsonValue& acc =
        at(rTile.mGltf, "accessors")
            .mItems[static_cast<std::size_t>(at(primitive(rTile), "indices").mInteger)];
    const JsonValue& view = at(rTile.mGltf, "bufferViews")
                                .mItems[static_cast<std::size_t>(at(acc, "bufferView").mInteger)];
    std::vector<std::uint32_t> out(static_cast<std::size_t>(at(acc, "count").mInteger));
    const char* p = rTile.mBin.data() + at(view, "byteOffset").mInteger;
    for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = at(acc, "componentType").mInteger == 5123
                     ? meshioplusplus::detail::load_le<std::uint16_t>(p + 2 * i)
                     : meshioplusplus::detail::load_le<std::uint32_t>(p + 4 * i);
    return out;
}

using Float3 = std::array<float, 3>;

std::vector<Float3> positions(const Tile& rTile) {
    const std::vector<float> flat = floats(rTile, "POSITION");
    std::vector<Float3> out(flat.size() / 3);
    for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = {flat[3 * i], flat[3 * i + 1], flat[3 * i + 2]};
    return out;
}

// A triangle as the sorted bits of its corners.
std::array<Float3, 3> triangle_key(const std::vector<Float3>& rPos,
                                   const std::vector<std::uint32_t>& rIdx, std::size_t Triangle) {
    std::array<Float3, 3> k{rPos[rIdx[3 * Triangle]], rPos[rIdx[3 * Triangle + 1]],
                            rPos[rIdx[3 * Triangle + 2]]};
    std::sort(k.begin(), k.end());
    return k;
}

// The centre the tiles are stored about, from the root transform (z up, scale 1).
Point centre(const Tileset& rSet) {
    const std::vector<JsonValue>& m = at(at(rSet.mJson, "root"), "transform").mItems;
    return {m[12].mNumber, m[13].mNumber, m[14].mNumber};
}

// The edges only one triangle uses, by the bits of their ends.
std::set<std::pair<Float3, Float3>> open_edges(const std::vector<const Tile*>& rTiles) {
    std::map<std::pair<Float3, Float3>, int> count;
    for (const Tile* p_tile : rTiles) {
        const std::vector<Float3> pos = positions(*p_tile);
        const std::vector<std::uint32_t> idx = indices(*p_tile);
        for (std::size_t t = 0; t < idx.size() / 3; ++t)
            for (std::size_t k = 0; k < 3; ++k) {
                Float3 a = pos[idx[3 * t + k]];
                Float3 b = pos[idx[3 * t + (k + 1) % 3]];
                if (b < a)
                    std::swap(a, b);
                ++count[{a, b}];
            }
    }
    std::set<std::pair<Float3, Float3>> out;
    for (const auto& [edge, n] : count)
        if (n == 1)
            out.insert(edge);
    return out;
}

std::string bytes_of(const TileFiles& rFiles) {
    std::string out;
    for (const TileFile& f : rFiles.mFiles)
        out += f.mPath + "\n" + f.mBytes;
    return out;
}

class TileDirectory : public ::testing::Test {
protected:
    void SetUp() override { mDir = mt::temp_path("_tiles"); }
    void TearDown() override {
        std::error_code ec;
        fs::remove_all(mDir, ec);
    }
    std::string mDir;
};

}  // namespace

TEST(Tile, ASmallSurfaceIsOneTile) {
    const Mesh mesh = sheet(4);
    const TileFiles files = tile_files(mesh);
    ASSERT_EQ(files.mFiles.size(), 2u);
    EXPECT_EQ(files.mFiles[0].mPath, "tileset.json");
    EXPECT_EQ(files.mFiles[1].mPath, "tiles/0/0_0_0.glb");
    EXPECT_EQ(files.mReport.mNumTiles, 1);
    EXPECT_EQ(files.mReport.mNumLeaves, 1);
    EXPECT_EQ(files.mReport.mNumLevels, 1);
    EXPECT_EQ(files.mReport.mNumTriangles, 32);
    EXPECT_EQ(files.mReport.mNumTileTriangles, 32);
    EXPECT_EQ(files.mReport.mNumRootTriangles, 32);
    EXPECT_EQ(files.mReport.mRootError, 0.0);
    EXPECT_TRUE(files.mReport.mWarnings.empty());
    std::int64_t bytes = 0;
    for (const TileFile& f : files.mFiles)
        bytes += static_cast<std::int64_t>(f.mBytes.size());
    EXPECT_EQ(files.mReport.mNumBytes, bytes);
    const Tileset set = decode(files);
    EXPECT_EQ(at(at(set.mJson, "asset"), "version").mString, "1.1");
    EXPECT_GT(at(set.mJson, "geometricError").mNumber, 1.0) << "the diagonal, not 0";
    EXPECT_EQ(set.mJson.Find("schema"), nullptr);
}

TEST(Tile, LeavesHoldEverySourceTriangleOnce) {
    const Mesh mesh = sheet(24);
    const TileFiles files = tile_files(mesh, options(100));
    const Tileset set = decode(files);
    EXPECT_GT(files.mReport.mNumLevels, 2);
    EXPECT_EQ(files.mReport.mNumTiles, static_cast<std::int64_t>(set.mTiles.size()));
    const Point c = centre(set);
    std::map<std::array<Float3, 3>, int> want, got;
    const double* p = mesh.Points().As<double>();
    for (std::size_t t = 0; t < mesh.Cells(0).NumCells(); ++t) {
        std::array<Float3, 3> key{};
        for (std::size_t k = 0; k < 3; ++k) {
            const auto v =
                static_cast<std::size_t>(detail::read_int(mesh.Cells(0).Conn(), 3 * t + k));
            for (std::size_t d = 0; d < 3; ++d)
                key[k][d] = static_cast<float>(p[3 * v + d] - c[d]);
        }
        std::sort(key.begin(), key.end());
        ++want[key];
    }
    for (const Tile& r_tile : set.mTiles) {
        const std::vector<Float3> pos = positions(r_tile);
        const std::vector<std::uint32_t> idx = indices(r_tile);
        EXPECT_LE(idx.size() / 3, 100u) << r_tile.mPath;
        if (r_tile.mChildren.empty())
            for (std::size_t t = 0; t < idx.size() / 3; ++t)
                ++got[triangle_key(pos, idx, t)];
    }
    EXPECT_EQ(got, want);
}

TEST(Tile, AnyMixtureOfLevelsHasNoCracks) {
    const Tileset set = decode(tile_files(sheet(32), options(120)));
    std::vector<const Tile*> leaves;
    for (const Tile& r_tile : set.mTiles)
        if (r_tile.mChildren.empty())
            leaves.push_back(&r_tile);
    const auto outline = open_edges(leaves);
    EXPECT_EQ(outline.size(), 4u * 32u) << "the sheet's own boundary";
    // Cuts through the tree: refine the tiles whose number the seed selects.
    for (unsigned seed = 0; seed < 24; ++seed) {
        std::vector<const Tile*> cut;
        std::vector<int> open{0};
        while (!open.empty()) {
            const int i = open.back();
            open.pop_back();
            const Tile& r_tile = set.mTiles[static_cast<std::size_t>(i)];
            const bool refine =
                seed == 0 || (static_cast<unsigned>(i) * 2654435761u + seed * 97u) % 5 > 1;
            if (r_tile.mChildren.empty() || !refine)
                cut.push_back(&r_tile);
            else
                open.insert(open.end(), r_tile.mChildren.begin(), r_tile.mChildren.end());
        }
        EXPECT_EQ(open_edges(cut), outline) << "seed " << seed;
    }
}

TEST(Tile, ErrorsGrowUpTheTreeAndBoundTheDistance) {
    const Mesh mesh = sheet(40);
    const TileFiles files = tile_files(mesh, options(200));
    const Tileset set = decode(files);
    EXPECT_EQ(files.mReport.mRootError, set.mTiles[0].mError);
    for (const Tile& r_tile : set.mTiles) {
        if (r_tile.mChildren.empty())
            EXPECT_EQ(r_tile.mError, 0.0);
        else
            EXPECT_GT(r_tile.mError, 0.0);
        if (r_tile.mParent >= 0) {
            const Tile& r_parent = set.mTiles[static_cast<std::size_t>(r_tile.mParent)];
            EXPECT_LE(r_tile.mError, r_parent.mError);
            for (std::size_t k = 0; k < 3; ++k) {
                const double half = r_tile.mBox[3 + 4 * k], around = r_parent.mBox[3 + 4 * k];
                EXPECT_LE(std::abs(r_tile.mBox[k] - r_parent.mBox[k]) + half, around + 1e-12);
            }
        }
        for (const Float3& r_p : positions(r_tile))
            for (std::size_t k = 0; k < 3; ++k)
                EXPECT_LE(std::abs(r_p[k] - r_tile.mBox[k]), r_tile.mBox[3 + 4 * k] + 1e-12);
    }
    // The root against the source itself.
    const Point c = centre(set);
    std::vector<std::vector<double>> pts;
    for (const Float3& r_p : positions(set.mTiles[0]))
        pts.push_back({r_p[0] + c[0], r_p[1] + c[1], r_p[2] + c[2]});
    std::vector<std::vector<std::int64_t>> tris;
    const std::vector<std::uint32_t> idx = indices(set.mTiles[0]);
    for (std::size_t t = 0; t < idx.size(); t += 3)
        tris.push_back({idx[t], idx[t + 1], idx[t + 2]});
    HausdorffOptions h;
    h.mFaceSamples = 2;
    const double direct =
        hausdorff_distance(mt::make_mesh(pts, "triangle", tris), mesh, h).mDistance;
    EXPECT_GT(direct, 0.0);
    EXPECT_LE(direct, files.mReport.mRootError * 1.05);
}

TEST(Tile, BorderNormalsAgreeBetweenTiles) {
    const Tileset set = decode(tile_files(sheet(32), options(200)));
    std::map<Float3, Float3> seen;
    std::size_t shared = 0;
    for (const Tile& r_tile : set.mTiles) {
        if (!r_tile.mChildren.empty())
            continue;
        const std::vector<Float3> pos = positions(r_tile);
        const std::vector<float> normal = floats(r_tile, "NORMAL");
        for (std::size_t v = 0; v < pos.size(); ++v) {
            const Float3 n{normal[3 * v], normal[3 * v + 1], normal[3 * v + 2]};
            const auto [it, inserted] = seen.emplace(pos[v], n);
            shared += inserted ? 0 : 1;
            EXPECT_EQ(it->second, n);
        }
    }
    EXPECT_GT(shared, 20u);
}

TEST(Tile, FieldsAndRegionsTravelAsMetadata) {
    Mesh mesh = sheet(16);
    const std::size_t np = mesh.NumPoints(), nc = mesh.Cells(0).NumCells();
    NDArray temperature(DType::Float64, {np}), velocity(DType::Float64, {np, 3}),
        id(DType::Int32, {np}), six(DType::Float64, {np, 6}), normals(DType::Float64, {np, 3});
    for (std::size_t p = 0; p < np; ++p) {
        temperature.As<double>()[p] = static_cast<double>(p) / 4.0;
        velocity.As<double>()[3 * p] = 3.0;
        velocity.As<double>()[3 * p + 1] = -4.0;
        id.As<std::int32_t>()[p] = static_cast<std::int32_t>(7 * p);
    }
    mesh.AddPointData("temperature", std::move(temperature));
    mesh.AddPointData("velocity (m/s)", std::move(velocity));
    mesh.AddPointData("id", std::move(id));
    mesh.AddPointData("six", std::move(six));
    mesh.AddPointData("normals", std::move(normals));
    NDArray material(DType::Int32, {nc}), stress(DType::Float32, {nc, 6}), big(DType::Int64, {nc});
    NDArray entries(DType::Int64, {nc / 2});
    for (std::size_t c = 0; c < nc; ++c) {
        material.As<std::int32_t>()[c] = c < nc / 4 ? 3 : 5;
        big.As<std::int64_t>()[c] = std::int64_t{1} << 40;
        for (std::size_t k = 0; k < 6; ++k)
            stress.As<float>()[6 * c + k] = static_cast<float>(k);
    }
    for (std::size_t c = 0; c < nc / 2; ++c)
        entries.As<std::int64_t>()[c] = static_cast<std::int64_t>(c);
    mesh.AddCellData("material", {std::move(material)});
    mesh.AddCellData("stress", {std::move(stress)});
    mesh.AddCellData("1 big", {std::move(big)});
    meshioplusplus::Region region;
    region.mName = "left";
    region.mKind = RegionKind::Cell;
    region.mEntries = std::move(entries);
    mesh.AddRegion(std::move(region));

    const TileFiles files = tile_files(mesh, options(64));
    ASSERT_EQ(files.mReport.mWarnings.size(), 1u);
    EXPECT_NE(files.mReport.mWarnings[0].find("six"), std::string::npos);
    const Tileset set = decode(files);
    const JsonValue& classes = at(at(set.mJson, "schema"), "classes");
    const JsonValue& point = at(at(classes, "point"), "properties");
    EXPECT_EQ(point.mMembers.size(), 3u) << "normals and six-component data are not attributes";
    EXPECT_EQ(at(at(point, "velocity__m_s_"), "name").mString, "velocity (m/s)");
    EXPECT_EQ(at(at(point, "velocity__m_s_"), "type").mString, "VEC3");
    const JsonValue& cell = at(at(classes, "cell"), "properties");
    EXPECT_EQ(at(at(cell, "material"), "componentType").mString, "INT32");
    EXPECT_EQ(at(at(cell, "_1_big"), "componentType").mString, "INT64");
    EXPECT_EQ(at(at(cell, "stress"), "count").mInteger, 6);
    EXPECT_EQ(at(at(cell, "region"), "type").mString, "ENUM");
    const JsonValue& stats = at(at(set.mJson, "statistics"), "classes");
    const JsonValue& t_stats = at(at(at(stats, "point"), "properties"), "temperature");
    EXPECT_EQ(at(t_stats, "min").mNumber, 0.0);
    EXPECT_EQ(at(t_stats, "max").mNumber, static_cast<double>(np - 1) / 4.0);
    const JsonValue& v_stats = at(at(at(stats, "point"), "properties"), "velocity__m_s_");
    EXPECT_EQ(at(at(v_stats, "extras"), "magnitude").mItems[1].mNumber, 5.0);
    const JsonValue& r_stats = at(at(at(at(stats, "cell"), "properties"), "region"), "occurrences");
    EXPECT_EQ(at(r_stats, "left").mInteger, static_cast<std::int64_t>(nc / 2));
    EXPECT_EQ(at(r_stats, "unassigned").mInteger, static_cast<std::int64_t>(nc - nc / 2));

    const Point c = centre(set);
    for (const Tile& r_tile : set.mTiles) {
        const JsonValue& table =
            at(at(at(r_tile.mGltf, "extensions"), "EXT_structural_metadata"), "propertyTables")
                .mItems[0];
        const std::vector<float> feature = floats(r_tile, "_FEATURE_ID_0");
        const std::int64_t count = at(table, "count").mInteger;
        EXPECT_LE(count, 3) << "one row per distinct combination";
        EXPECT_EQ(static_cast<std::int64_t>(*std::max_element(feature.begin(), feature.end())),
                  count - 1);
        for (const JsonValue& r_view : at(r_tile.mGltf, "bufferViews").mItems)
            EXPECT_EQ(at(r_view, "byteOffset").mInteger % 8, 0);
        if (!r_tile.mChildren.empty()) {
            // The field varies, so a coarse tile is never exact.
            EXPECT_GT(r_tile.mError, 0.0);
            continue;
        }
        // The values at the source's own points.
        const std::vector<Float3> pos = positions(r_tile);
        const std::vector<float> t = floats(r_tile, "_TEMPERATURE");
        const std::vector<float> ids = floats(r_tile, "_ID");
        for (std::size_t v = 0; v < pos.size(); ++v) {
            const auto i = static_cast<std::size_t>(std::lround((pos[v][0] + c[0] - 100.0) * 16));
            const auto j = static_cast<std::size_t>(std::lround((pos[v][1] + c[1] + 40.0) * 16));
            const std::size_t p = j * 17 + i;
            EXPECT_EQ(t[v], static_cast<float>(p) / 4.0F);
            EXPECT_EQ(ids[v], static_cast<float>(7 * p));
        }
    }

    TileOptions some = options(64);
    some.mArrays = {"temperature"};
    const Tileset one = decode(tile_files(mesh, some));
    const JsonValue& kept = at(at(one.mJson, "schema"), "classes");
    EXPECT_EQ(at(at(kept, "point"), "properties").mMembers.size(), 1u);
    EXPECT_EQ(at(at(kept, "cell"), "properties").mMembers.size(), 1u) << "the region stays";
    some.mArrays = {"nothing"};
    EXPECT_THROW(tile_files(mesh, some), std::invalid_argument);
    TileOptions bare = options(64);
    bare.mFields = false;
    bare.mNormals = false;
    const Tileset plain = decode(tile_files(mesh, bare));
    EXPECT_EQ(at(primitive(plain.mTiles[0]), "attributes").mMembers.size(), 1u);
}

TEST_F(TileDirectory, WritesWhatTileFilesReturnsAndTheReaderReadsIt) {
    const Mesh mesh = sheet(20);
    const TileFiles files = tile_files(mesh, options(100));
    const TileReport report = tile(mesh, mDir, options(100));
    EXPECT_EQ(report.mNumBytes, files.mReport.mNumBytes);
    std::size_t on_disk = 0;
    for (const auto& r_entry : fs::recursive_directory_iterator(mDir))
        on_disk += r_entry.is_regular_file() ? 1 : 0;
    EXPECT_EQ(on_disk, files.mFiles.size());
    for (const TileFile& f : files.mFiles) {
        std::ifstream in(fs::path(mDir) / f.mPath, std::ios::binary);
        const std::string bytes{std::istreambuf_iterator<char>(in), {}};
        EXPECT_EQ(bytes, f.mBytes) << f.mPath;
    }
    // The node's rotation is undone by the reader: source axes about the centre.
    const Tileset set = decode(files);
    const Mesh back = read_gltf((fs::path(mDir) / set.mTiles[0].mPath).string());
    const std::vector<Float3> pos = positions(set.mTiles[0]);
    ASSERT_EQ(back.NumPoints(), pos.size());
    for (std::size_t v = 0; v < pos.size(); ++v)
        for (std::size_t k = 0; k < 3; ++k)
            EXPECT_NEAR(back.Points().As<double>()[3 * v + k], pos[v][k], 1e-6);
}

TEST_F(TileDirectory, OverwritingRemovesOnlyAnEarlierTileset) {
    tile(sheet(20), mDir, options(100));
    const fs::path dir(mDir);
    std::ofstream(dir / "notes.txt") << "mine";
    std::ofstream(dir / "tiles" / "1" / "readme.glb") << "mine";
    EXPECT_THROW(tile(sheet(4), mDir), std::invalid_argument);
    EXPECT_TRUE(fs::exists(dir / "tileset.json"));
    TileOptions over;
    over.mOverwrite = true;
    tile(sheet(4), mDir, over);
    std::set<std::string> left;
    for (const auto& r_entry : fs::recursive_directory_iterator(dir))
        if (r_entry.is_regular_file())
            left.insert(fs::relative(r_entry.path(), dir).generic_string());
    EXPECT_EQ(left, (std::set<std::string>{"notes.txt", "tileset.json", "tiles/0/0_0_0.glb",
                                           "tiles/1/readme.glb"}));
    EXPECT_THROW(tile(sheet(4), (dir / "notes.txt").string(), over), std::invalid_argument);
    EXPECT_THROW(tile(sheet(4), ""), std::invalid_argument);
}

TEST_F(TileDirectory, MeshoptTilesReadLikePlainOnes) {
    const Mesh mesh = sheet(40);
    TileOptions packed = options(400);
    packed.mCompression = GltfCompression::Meshopt;
    TileFiles files;
    try {
        files = tile_files(mesh, packed);
    } catch (const Unsupported&) {
        GTEST_SKIP() << "build has no meshoptimizer";
    }
    const TileFiles plain = tile_files(mesh, options(400));
    ASSERT_EQ(files.mFiles.size(), plain.mFiles.size());
    EXPECT_LT(files.mReport.mNumBytes, plain.mReport.mNumBytes);
    fs::create_directories(mDir);
    for (std::size_t i = 0; i < files.mFiles.size(); ++i) {
        ASSERT_EQ(files.mFiles[i].mPath, plain.mFiles[i].mPath);
        if (!files.mFiles[i].mPath.ends_with(".glb"))
            continue;
        std::vector<Mesh> read;
        for (const TileFiles* p_set : {&std::as_const(files), &plain}) {
            const std::string path = (fs::path(mDir) / "tile.glb").string();
            std::ofstream(path, std::ios::binary) << p_set->mFiles[i].mBytes;
            read.push_back(read_gltf(path));
        }
        EXPECT_TRUE(mt::same_bytes(read[0].Points(), read[1].Points()));
        EXPECT_EQ(read[0].Cells(0).NumCells(), read[1].Cells(0).NumCells());
    }
}

TEST(Tile, VolumesAreTiledByTheirSkin) {
    Mesh hex = mt::hex_mesh();
    NDArray tag(DType::Int32, {hex.Cells(0).NumCells()});
    tag.As<std::int32_t>()[0] = 9;
    hex.AddCellData("tag", {std::move(tag)});
    const TileFiles files = tile_files(hex, options(4));
    EXPECT_EQ(files.mReport.mNumTriangles, 12);
    const Tileset set = decode(files);
    const JsonValue& stats =
        at(at(at(at(set.mJson, "statistics"), "classes"), "cell"), "properties");
    EXPECT_EQ(at(at(stats, "tag"), "max").mNumber, 9.0);
}

TEST(Tile, CellDataOfDifferentWidthsIsNamedAndLeftOut) {
    Mesh mesh = sheet(2);
    mesh.AddCellBlock("triangle", mt::conn_from({{0, 1, 4}}));
    const std::size_t nc = mesh.Cells(0).NumCells();
    NDArray one(DType::Float32, {nc}), three(DType::Float32, {1, 3});
    std::fill_n(one.As<float>(), nc, 1.0f);
    std::fill_n(three.As<float>(), 3, 2.0f);
    mesh.AppendCellData("mixed", std::move(one));
    mesh.AppendCellData("mixed", std::move(three));
    const auto report = tile_files(mesh).mReport;
    ASSERT_EQ(report.mWarnings.size(), 1u);
    EXPECT_TRUE(report.mWarnings[0].starts_with("cell_data '")) << report.mWarnings[0];
}

TEST(Tile, UpAxisAndScaleAreInTheRootTransform) {
    const Mesh mesh = sheet(4);
    TileOptions o;
    o.mScale = 0.001;
    o.mUpAxis = TileUpAxis::Y;
    const Tileset set = decode(tile_files(mesh, o));
    const std::vector<JsonValue>& m = at(at(set.mJson, "root"), "transform").mItems;
    ASSERT_EQ(m.size(), 16u);
    const auto map = [&](const Point& rP) {
        Point out{};
        for (std::size_t r = 0; r < 3; ++r)
            out[r] = m[r].mNumber * rP[0] + m[4 + r].mNumber * rP[1] + m[8 + r].mNumber * rP[2];
        return out;
    };
    EXPECT_EQ(map({1, 0, 0}), (Point{0.001, 0, 0}));
    EXPECT_EQ(map({0, 1, 0}), (Point{0, 0, 0.001})) << "y is up";
    EXPECT_EQ(map({0, 0, 1}), (Point{0, -0.001, 0}));
    EXPECT_NEAR(m[12].mNumber, 0.1005, 1e-12);
    EXPECT_NEAR(m[14].mNumber, -0.0395, 1e-12);
    EXPECT_EQ(tile_up_axis_from_name("x"), TileUpAxis::X);
    EXPECT_EQ(tile_up_axis_from_name("z"), TileUpAxis::Z);
    EXPECT_THROW(tile_up_axis_from_name("auto"), std::invalid_argument);
}

TEST(Tile, UnweldedAndCoincidentSurfacesAreReported) {
    // Every triangle on its own points: no edge can be collapsed.
    const Mesh mesh = sheet(16);
    const double* p = mesh.Points().As<double>();
    std::vector<std::vector<double>> pts;
    std::vector<std::vector<std::int64_t>> tris;
    for (std::size_t i = 0; i < 3 * mesh.Cells(0).NumCells(); ++i) {
        const auto v = static_cast<std::size_t>(detail::read_int(mesh.Cells(0).Conn(), i));
        pts.push_back({p[3 * v], p[3 * v + 1], p[3 * v + 2]});
        if (i % 3 == 2)
            tris.push_back({static_cast<std::int64_t>(i) - 2, static_cast<std::int64_t>(i) - 1,
                            static_cast<std::int64_t>(i)});
    }
    const TileReport loose = tile_files(mt::make_mesh(pts, "triangle", tris), options(100)).mReport;
    EXPECT_GT(loose.mNumOversized, 0);
    ASSERT_FALSE(loose.mWarnings.empty());
    EXPECT_NE(loose.mWarnings.back().find("clean"), std::string::npos);
    // The same triangle many times: the octree cannot separate them.
    const Mesh stack = mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, "triangle",
                                     std::vector<std::vector<std::int64_t>>(9, {0, 1, 2}));
    const TileReport same = tile_files(stack, options(4)).mReport;
    EXPECT_EQ(same.mNumTiles, 1);
    EXPECT_EQ(same.mNumOversized, 1);
    ASSERT_EQ(same.mWarnings.size(), 1u);
    EXPECT_NE(same.mWarnings[0].find("max_depth"), std::string::npos);
}

TEST(Tile, BadInputIsRefused) {
    const Mesh mesh = sheet(2);
    for (const std::int64_t bad : {std::int64_t{3}, (std::int64_t{1} << 24) + 1})
        EXPECT_THROW(tile_files(mesh, options(bad)), std::invalid_argument);
    TileOptions o;
    o.mMaxDepth = 0;
    EXPECT_THROW(tile_files(mesh, o), std::invalid_argument);
    o.mMaxDepth = 22;
    EXPECT_THROW(tile_files(mesh, o), std::invalid_argument);
    o = {};
    o.mFeatureAngle = 181.0;
    EXPECT_THROW(tile_files(mesh, o), std::invalid_argument);
    o = {};
    o.mScale = 0.0;
    EXPECT_THROW(tile_files(mesh, o), std::invalid_argument);
    EXPECT_THROW(tile_files(mt::line_mesh()), std::invalid_argument);
    const Mesh nan =
        mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, std::nan(""), 0}}, "triangle", {{0, 1, 2}});
    EXPECT_THROW(tile_files(nan), WriteError);
}

TEST(Tile, TheSameBytesAtEveryThreadCount) {
#if !MESHIOPLUSPLUS_TEST_THREAD_SWEEP
    GTEST_SKIP() << "the backend has no thread count to set";
#endif
    Mesh mesh = sheet(48);
    NDArray field(DType::Float64, {mesh.NumPoints()});
    for (std::size_t p = 0; p < mesh.NumPoints(); ++p)
        field.As<double>()[p] = std::sin(static_cast<double>(p));
    mesh.AddPointData("field", std::move(field));
    const int before = mio_test::max_threads();
    mio_test::set_threads(1);
    const std::string serial = bytes_of(tile_files(mesh, options(150)));
    mio_test::set_threads(4);
    const std::string parallel = bytes_of(tile_files(mesh, options(150)));
    mio_test::set_threads(before);
    EXPECT_EQ(serial, parallel);
}
