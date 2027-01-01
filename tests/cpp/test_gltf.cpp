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
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/src/detail/little_endian.hpp"
#include "meshioplusplus/detail/colormap.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/vtu_binary.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/gltf.hpp"
#include "meshioplusplus/region.hpp"
#include "mesh_fixtures.hpp"

// External includes (the optional glTF decoders, whose encoders build the inputs)
#ifdef MESHIOPLUSPLUS_HAS_DRACO
#include <draco/compression/encode.h>
#include <draco/mesh/triangle_soup_mesh_builder.h>
#endif
#ifdef MESHIOPLUSPLUS_HAS_MESHOPT
#include <meshoptimizer.h>
#endif

using namespace meshioplusplus;

namespace {

using mt::make_mesh;

std::string slurp(const std::string& rPath) {
    std::ifstream f(rPath, std::ios::binary);
    std::ostringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

std::uint32_t u32(const std::string& rData, std::size_t Offset) {
    std::uint32_t v = 0;
    for (int k = 3; k >= 0; --k)
        v = (v << 8) | static_cast<unsigned char>(rData[Offset + static_cast<std::size_t>(k)]);
    return v;
}

// A decoded GLB: the JSON text (padding removed) and the BIN chunk.
struct Glb {
    std::string mJson;
    std::string mBin;
    std::size_t mFileSize = 0;
};

Glb read_glb(const std::string& rPath) {
    const std::string data = slurp(rPath);
    Glb glb;
    glb.mFileSize = data.size();
    EXPECT_GE(data.size(), 20u);
    EXPECT_EQ(u32(data, 0), 0x46546C67u);
    EXPECT_EQ(u32(data, 4), 2u);
    EXPECT_EQ(u32(data, 8), data.size()) << "the header length is the file length";
    std::size_t off = 12;
    int chunk = 0;
    while (off < data.size()) {
        const std::uint32_t len = u32(data, off);
        const std::uint32_t type = u32(data, off + 4);
        EXPECT_EQ(len % 4, 0u) << "chunks are 4-byte aligned";
        const std::string body = data.substr(off + 8, len);
        if (chunk == 0) {
            EXPECT_EQ(type, 0x4E4F534Au);
            std::size_t end = body.size();
            while (end > 0 && body[end - 1] == ' ')
                --end;
            glb.mJson = body.substr(0, end);
        } else {
            EXPECT_EQ(type, 0x004E4942u);
            glb.mBin = body;
        }
        off += 8 + len;
        ++chunk;
    }
    EXPECT_EQ(off, data.size());
    return glb;
}

std::size_t count_of(const std::string& rText, const std::string& rNeedle) {
    std::size_t n = 0;
    for (std::size_t pos = rText.find(rNeedle); pos != std::string::npos;
         pos = rText.find(rNeedle, pos + 1))
        ++n;
    return n;
}

bool has(const std::string& rText, const std::string& rNeedle) {
    return rText.find(rNeedle) != std::string::npos;
}

Mesh cube_quads() {
    return make_mesh(
        {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}},
        "quad",
        {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}, {3, 7, 6, 2}, {0, 4, 7, 3}, {1, 2, 6, 5}});
}

NDArray i64(const std::vector<std::int64_t>& rVals) {
    NDArray a = NDArray::Uninit(DType::Int64, {rVals.size()});
    for (std::size_t i = 0; i < rVals.size(); ++i)
        a.As<std::int64_t>()[i] = rVals[i];
    return a;
}

NDArray f64(const std::vector<double>& rVals) {
    NDArray a = NDArray::Uninit(DType::Float64, {rVals.size()});
    for (std::size_t i = 0; i < rVals.size(); ++i)
        a.As<double>()[i] = rVals[i];
    return a;
}

}  // namespace

TEST(Gltf, GlbContainerRules) {
    const std::string path = mt::temp_path(".glb");
    write_gltf(path, cube_quads());
    const Glb glb = read_glb(path);
    EXPECT_EQ(glb.mJson.rfind("{\"asset\":{\"generator\":\"Written by meshio++ v", 0), 0u);
    EXPECT_TRUE(has(glb.mJson, "\"version\":\"2.0\""));
    EXPECT_FALSE(has(glb.mJson, "\"uri\""));
    EXPECT_FALSE(glb.mBin.empty());
    std::remove(path.c_str());
}

TEST(Gltf, JsonContainerWritesASidecar) {
    const std::string path = mt::temp_path(".gltf");
    write_gltf(path, cube_quads());
    const std::string json = slurp(path);
    const std::string bin_path = path.substr(0, path.size() - 5) + ".bin";
    const std::string bin = slurp(bin_path);
    EXPECT_EQ(json.front(), '{');
    EXPECT_TRUE(has(json, "\"byteLength\":" + std::to_string(bin.size())));
    const std::size_t cut = bin_path.find_last_of('/');
    EXPECT_TRUE(has(json, "\"uri\":\"" + bin_path.substr(cut + 1) + "\""));

    // The suffix picks the container unless it is overridden.
    GltfWriteOptions forced;
    forced.mContainer = GltfContainer::Binary;
    write_gltf(path, cube_quads(), forced);
    EXPECT_EQ(slurp(path).substr(0, 4), "glTF");
    std::remove(path.c_str());
    std::remove(bin_path.c_str());
}

TEST(Gltf, ACubeOfQuadsHasACreasePerEdge) {
    const std::string path = mt::temp_path(".glb");
    write_gltf(path, cube_quads());
    const Glb glb = read_glb(path);
    EXPECT_TRUE(has(glb.mJson, "\"count\":36,\"type\":\"SCALAR\""));  // 12 triangles
    EXPECT_TRUE(has(glb.mJson, "\"count\":24,\"type\":\"VEC3\""));    // 6 faces x 4 corners
    EXPECT_TRUE(has(glb.mJson, "\"mode\":4"));
    EXPECT_TRUE(has(glb.mJson, "\"NORMAL\""));
    EXPECT_TRUE(has(glb.mJson, "\"max\":[0.5,0.5,0.5],\"min\":[-0.5,-0.5,-0.5]"))
        << "recentred on the bounding-box centre";

    // A smooth split angle shares the corners.
    GltfWriteOptions smooth;
    smooth.mSplitAngle = 180.0;
    write_gltf(path, cube_quads(), smooth);
    EXPECT_TRUE(has(read_glb(path).mJson, "\"count\":8,\"type\":\"VEC3\""));
    std::remove(path.c_str());
}

TEST(Gltf, TheRootTransformCarriesTheAxisAndTheOffset) {
    const std::string path = mt::temp_path(".glb");
    write_gltf(path, cube_quads());
    // z-up source: -90 degrees about x; the centre (0.5, 0.5, 0.5) -> (0.5, 0.5, -0.5)
    EXPECT_TRUE(has(read_glb(path).mJson,
                    "\"rotation\":[-0.70710678118654757,0,0,0.70710678118654757],"
                    "\"translation\":[0.5,0.5,-0.5]"));

    GltfWriteOptions y;
    y.mUpAxis = GltfUpAxis::Y;
    y.mScale = 0.001;
    write_gltf(path, cube_quads(), y);
    const std::string json = read_glb(path).mJson;
    EXPECT_FALSE(has(json, "\"rotation\""));
    EXPECT_TRUE(has(json, "\"scale\":[0.001,0.001,0.001]"));

    // A flat mesh is y-up by itself.
    Mesh flat = mt::tri_mesh_2d();
    write_gltf(path, flat);
    EXPECT_FALSE(has(read_glb(path).mJson, "\"rotation\""));
    std::remove(path.c_str());
}

TEST(Gltf, VolumesExportTheirSkin) {
    const std::string path = mt::temp_path(".glb");
    write_gltf(path,
               make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, "tetra", {{0, 1, 2, 3}}));
    EXPECT_TRUE(has(read_glb(path).mJson, "\"count\":12,\"type\":\"VEC3\""));
    // two tets sharing a face: the shared face is interior, 6 boundary triangles
    write_gltf(path, mt::tet_mesh());
    EXPECT_TRUE(has(read_glb(path).mJson, "\"count\":18,\"type\":\"SCALAR\""));
    write_gltf(path, mt::hex_mesh());
    EXPECT_TRUE(has(read_glb(path).mJson, "\"count\":24,\"type\":\"VEC3\""));
    std::remove(path.c_str());
}

TEST(Gltf, ABoundaryPatchWinsOverTheSkinAndNodesFollowRegions) {
    Mesh m;
    m.AssignPoints(mt::points_from({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}));
    m.AddCellBlock("tetra", mt::conn_from({{0, 1, 2, 3}}));
    m.AddCellBlock("triangle", mt::conn_from({{0, 1, 2}}));
    m.AddRegion(Region("fluid", RegionKind::Cell, i64({0})));
    m.AddRegion(Region("wall", RegionKind::Cell, i64({1})));
    const std::string path = mt::temp_path(".glb");
    write_gltf(path, m);
    const std::string json = read_glb(path).mJson;
    EXPECT_EQ(count_of(json, "\"name\":\"fluid\""), 2u);  // node + mesh
    EXPECT_EQ(count_of(json, "\"name\":\"wall\""), 2u);
    // the skin has 4 facets; the wall cell replaces one, so 3 + 1 triangles
    EXPECT_TRUE(has(json, "\"count\":9,\"type\":\"SCALAR\""));
    EXPECT_TRUE(has(json, "\"count\":3,\"type\":\"SCALAR\""));

    GltfWriteOptions one;
    one.mByRegion = false;
    write_gltf(path, m, one);
    EXPECT_TRUE(has(read_glb(path).mJson, "\"name\":\"mesh\""));
    std::remove(path.c_str());
}

TEST(Gltf, PointCloudsAndLinesUseTheirOwnPrimitives) {
    const std::string path = mt::temp_path(".glb");
    Mesh cloud;
    cloud.AssignPoints(mt::points_from({{0, 0, 0}, {1, 0, 0}, {0, 2, 0}}));
    write_gltf(path, cloud);
    std::string json = read_glb(path).mJson;
    EXPECT_TRUE(has(json, "\"mode\":0"));
    EXPECT_FALSE(has(json, "\"indices\""));

    write_gltf(path, mt::line_mesh());
    json = read_glb(path).mJson;
    EXPECT_TRUE(has(json, "\"mode\":1"));
    EXPECT_FALSE(has(json, "\"NORMAL\""));
    std::remove(path.c_str());
}

TEST(Gltf, PointDataBecomesCustomAttributesAndColour) {
    Mesh m = cube_quads();
    m.AddPointData("temperature", f64({0, 1, 2, 3, 4, 5, 6, 7}));
    NDArray bad = f64({0, 1, 2, 3, 4, 5, 6, 7});
    bad.As<double>()[2] = std::numeric_limits<double>::quiet_NaN();
    m.AddPointData("bad", std::move(bad));
    const std::string path = mt::temp_path(".glb");
    write_gltf(path, m);
    std::string json = read_glb(path).mJson;
    EXPECT_TRUE(has(json, "\"_TEMPERATURE\""));
    EXPECT_TRUE(has(json, "\"name\":\"temperature\""));
    EXPECT_FALSE(has(json, "\"_BAD\""));
    EXPECT_FALSE(has(json, "COLOR_0"));

    GltfWriteOptions color;
    color.mColorBy = "temperature";
    write_gltf(path, m, color);
    json = read_glb(path).mJson;
    EXPECT_TRUE(has(json, "\"COLOR_0\""));
    EXPECT_TRUE(has(json, "\"extensionsUsed\":[\"KHR_materials_unlit\"]"));
    EXPECT_TRUE(has(json, "\"baseColorFactor\":[1,1,1,1]"));

    color.mUnlit = false;
    write_gltf(path, m, color);
    EXPECT_FALSE(has(read_glb(path).mJson, "KHR_materials_unlit"));

    GltfWriteOptions off;
    off.mFields = false;
    write_gltf(path, m, off);
    EXPECT_FALSE(has(read_glb(path).mJson, "\"_TEMPERATURE\""));
    std::remove(path.c_str());
}

TEST(Gltf, BadOptionsAreRefusedByName) {
    const std::string path = mt::temp_path(".glb");
    const Mesh m = cube_quads();
    GltfWriteOptions o;
    o.mSplitAngle = 200.0;
    EXPECT_THROW(write_gltf(path, m, o), std::invalid_argument);
    o = GltfWriteOptions{};
    o.mScale = 0.0;
    EXPECT_THROW(write_gltf(path, m, o), std::invalid_argument);
    o = GltfWriteOptions{};
    o.mColorBy = "nope";
    EXPECT_THROW(write_gltf(path, m, o), std::invalid_argument);
    o.mColorBy = "x";
    o.mCmap = "nope";
    EXPECT_THROW(write_gltf(path, m, o), std::invalid_argument);
    EXPECT_THROW(gltf_container_from_name("zip"), std::invalid_argument);
    EXPECT_THROW(gltf_up_axis_from_name("w"), std::invalid_argument);

    const double inf = std::numeric_limits<double>::infinity();
    const Mesh bad =
        make_mesh({{0, 0, 0}, {1, 0, 0}, {1, inf, 0}, {0, 1, 0}}, "quad", {{0, 1, 2, 3}});
    EXPECT_THROW(write_gltf(path, bad), WriteError);
    std::remove(path.c_str());
}

TEST(Gltf, AnEmptyMeshIsAValidEmptyScene) {
    const std::string path = mt::temp_path(".glb");
    Mesh empty;
    write_gltf(path, empty);
    const Glb glb = read_glb(path);
    EXPECT_TRUE(has(glb.mJson, "\"scenes\":[{}]"));
    EXPECT_TRUE(glb.mBin.empty());
    std::remove(path.c_str());
}

TEST(Gltf, TheSrgbTableIsTheInverseTransferFunction) {
    const std::uint32_t* bits = detail::srgb_to_linear_bits();
    auto value = [&](int i) {
        float f;
        std::memcpy(&f, &bits[i], sizeof(f));
        return f;
    };
    EXPECT_EQ(value(0), 0.0f);
    EXPECT_EQ(value(255), 1.0f);
    EXPECT_NEAR(value(128), 0.2158605f, 1e-7);
    for (int i = 1; i < 256; ++i)
        EXPECT_GT(value(i), value(i - 1));
}

// ---- the reader ---------------------------------------------------------- //

namespace {

void put_f32(std::string& rOut, float Value) {
    std::uint32_t u;
    std::memcpy(&u, &Value, sizeof(u));
    for (int k = 0; k < 4; ++k)
        rOut += static_cast<char>((u >> (8 * k)) & 0xFFu);
}

void put_u16(std::string& rOut, unsigned Value) {
    rOut += static_cast<char>(Value & 0xFFu);
    rOut += static_cast<char>((Value >> 8) & 0xFFu);
}

// A .gltf whose single buffer is a data: URI.
std::string write_text_gltf(const std::string& rBin, const std::string& rBody) {
    const std::string uri =
        "data:application/octet-stream;base64," +
        detail::b64encode(reinterpret_cast<const unsigned char*>(rBin.data()), rBin.size());
    const std::string path = mt::temp_path(".gltf");
    std::ofstream f(path, std::ios::binary);
    f << "{\"asset\":{\"version\":\"2.0\"}," << rBody
      << ",\"buffers\":[{\"byteLength\":" << rBin.size() << ",\"uri\":\"" << uri << "\"}]}";
    return path;
}

}  // namespace

TEST(GltfRead, RoundTripsTheWritersOutput) {
    Mesh m = make_mesh({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0.5, 0.5, 1}}, "triangle",
                       {{0, 1, 4}, {1, 2, 4}, {2, 3, 4}, {3, 0, 4}});
    for (const char* suffix : {".glb", ".gltf"}) {
        const std::string path = mt::temp_path(suffix);
        write_gltf(path, m);
        GltfReadOptions weld;
        weld.mWeld = true;
        const Mesh r = read_gltf(path, weld);
        EXPECT_EQ(r.NumPoints(), 5u);
        ASSERT_EQ(r.NumCellBlocks(), 1u);
        EXPECT_EQ(r.Cells(0).Type(), "triangle");
        EXPECT_EQ(r.Cells(0).NumCells(), 4u);
        const double* p = r.Points().As<double>();
        std::vector<double> got(p, p + 15);
        std::sort(got.begin(), got.end());
        const double expect[15] = {0, 0, 0, 0, 0, 0.5, 0.5, 0, 1, 1, 1, 0, 1, 0, 1};
        std::vector<double> want(expect, expect + 15);
        std::sort(want.begin(), want.end());
        for (std::size_t i = 0; i < 15; ++i)
            EXPECT_NEAR(got[i], want[i], 1e-6);
        // Without welding the vertices stay split per smooth fan.
        EXPECT_GE(read_gltf(path).NumPoints(), 5u);
        std::remove(path.c_str());
    }
}

TEST(GltfRead, StripsFansLoopsStridesAndSparseAccessors) {
    // 4 vertices at stride 16 (3 floats + 4 pad bytes), then ushort indices, then sparse data.
    std::string bin;
    const float pts[4][3] = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 1, 0}};
    for (const auto& p : pts) {
        for (float v : p)
            put_f32(bin, v);
        put_f32(bin, 0.f);
    }
    const std::size_t idx_off = bin.size();
    for (unsigned i : {0u, 1u, 2u, 3u})
        put_u16(bin, i);
    const std::size_t sp_idx = bin.size();
    put_u16(bin, 3);
    while (bin.size() % 4)
        bin += '\0';
    const std::size_t sp_val = bin.size();
    put_f32(bin, 7.f);
    auto body = [&](int mode) {
        return std::string(
                   "\"scenes\":[{\"nodes\":[0]}],\"nodes\":[{\"name\":\"body\",\"mesh\":0}],"
                   "\"meshes\":[{\"primitives\":[{\"attributes\":{\"POSITION\":0,\"_S\":2},"
                   "\"indices\":1,\"mode\":") +
               std::to_string(mode) +
               "}]}],\"accessors\":[{\"bufferView\":0,\"componentType\":5126,\"count\":4,"
               "\"type\":\"VEC3\"},{\"bufferView\":1,\"componentType\":5123,\"count\":4,"
               "\"type\":\"SCALAR\"},{\"componentType\":5126,\"count\":4,\"type\":\"SCALAR\","
               "\"name\":\"s\",\"sparse\":{\"count\":1,\"indices\":{\"bufferView\":2,"
               "\"componentType\":5123},\"values\":{\"bufferView\":3}}}],\"bufferViews\":[{"
               "\"buffer\":0,"
               "\"byteLength\":" +
               std::to_string(idx_off) +
               ",\"byteStride\":16},{\"buffer\":0,\"byteOffset\":" + std::to_string(idx_off) +
               ",\"byteLength\":8},{\"buffer\":0,\"byteOffset\":" + std::to_string(sp_idx) +
               ",\"byteLength\":2},{\"buffer\":0,\"byteOffset\":" + std::to_string(sp_val) +
               ",\"byteLength\":4}]";
    };
    struct Case {
        int mode;
        const char* type;
        std::size_t cells;
    };
    for (const Case c : {Case{5, "triangle", 2}, Case{6, "triangle", 2}, Case{2, "line", 4},
                         Case{3, "line", 3}, Case{0, "vertex", 4}}) {
        const std::string path = write_text_gltf(bin, body(c.mode));
        const Mesh r = read_gltf(path);
        ASSERT_EQ(r.NumCellBlocks(), 1u) << c.mode;
        EXPECT_EQ(r.Cells(0).Type(), c.type) << c.mode;
        EXPECT_EQ(r.Cells(0).NumCells(), c.cells) << c.mode;
        ASSERT_TRUE(r.HasPointData("s"));
        const double* s = r.PointData("s").As<double>();
        EXPECT_EQ(s[0], 0.0);
        EXPECT_EQ(s[3], 7.0);
        EXPECT_TRUE(r.HasRegion("body"));
        std::remove(path.c_str());
    }
}

TEST(GltfRead, AppliesNodeTransformsAndNormalizedQuantizedPositions) {
    std::string bin;
    for (int v : {0, 0, 0, 127, 0, 0, 0, 127, 0}) {
        bin += static_cast<char>(v);
    }
    while (bin.size() % 4)
        bin += '\0';
    const std::string path = write_text_gltf(
        bin,
        "\"nodes\":[{\"children\":[1],\"translation\":[10,0,0]},{\"mesh\":0,\"scale\":[2,2,2]}],"
        "\"meshes\":[{\"primitives\":[{\"attributes\":{\"POSITION\":0}}]}],"
        "\"accessors\":[{\"bufferView\":0,\"componentType\":5120,\"normalized\":true,"
        "\"count\":3,\"type\":\"VEC3\"}],\"bufferViews\":[{\"buffer\":0,\"byteLength\":9}]");
    const Mesh r = read_gltf(path);
    ASSERT_EQ(r.NumPoints(), 3u);
    const double* p = r.Points().As<double>();
    EXPECT_NEAR(p[3], 12.0, 1e-12);
    EXPECT_NEAR(p[7], 2.0, 1e-12);
    EXPECT_EQ(r.NumRegions(), 0u);
    std::remove(path.c_str());
}

TEST(GltfRead, RefusesWhatItCannotReadByName) {
    const std::string bin(12, '\0');
    const std::string base =
        "\"nodes\":[{\"mesh\":0}],\"meshes\":[{\"primitives\":[{\"attributes\":{\"POSITION\":0}"
        "%s}]}],\"accessors\":[{\"bufferView\":0,\"componentType\":5126,\"count\":1,\"type\":"
        "\"VEC3\"}],"
        "\"bufferViews\":[{\"buffer\":0,\"byteLength\":12}]";
    auto make = [&](const char* extra) {
        std::string b = base;
        b.replace(b.find("%s"), 2, extra);
        return write_text_gltf(bin, b);
    };
    const std::string draco = make(",\"extensions\":{\"KHR_draco_mesh_compression\":{}}");
    try {
        read_gltf(draco);
        FAIL();
    } catch (const ReadError& e) {
        EXPECT_NE(std::string(e.what()).find("KHR_draco_mesh_compression"), std::string::npos);
    }
    // An index past the vertices, a short buffer, and a path escape.
    EXPECT_THROW(read_gltf(make(",\"indices\":0")), ReadError);
    EXPECT_THROW(read_gltf(make(",\"mode\":9")), ReadError);
    const std::string bad = mt::temp_path(".gltf");
    {
        std::ofstream f(bad);
        f << "{\"asset\":{\"version\":\"2.0\"},\"buffers\":[{\"byteLength\":4,\"uri\":\"../"
             "x.bin\"}]}";
    }
    EXPECT_THROW(read_gltf(bad), ReadError);
    {
        std::ofstream f(bad);
        f << "not json";
    }
    EXPECT_THROW(read_gltf(bad), ReadError);
    std::remove(bad.c_str());
}

TEST(GltfRead, RoundTripsMorphTargetsAndTheirWeightsAnimation) {
    Mesh m = make_mesh({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0.5, 0.5, 1}}, "triangle",
                       {{0, 1, 4}, {1, 2, 4}, {2, 3, 4}, {3, 0, 4}});
    const std::vector<double> d0 = {0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0.5, 0.25, 0, 0};
    NDArray t0(DType::Float64, {5, 3});
    std::copy(d0.begin(), d0.end(), t0.As<double>());
    m.AddPointData("gltf:morph:0", std::move(t0));
    m.AddFieldData("gltf:morph:weights", f64({0.75}));
    m.AddFieldData("gltf:morph:times", f64({0.0, 1.0, 2.0}));
    m.AddFieldData("gltf:morph:animation", f64({0.0, 1.0, 0.5}));
    for (GltfUpAxis up : {GltfUpAxis::Z, GltfUpAxis::Y, GltfUpAxis::X}) {
        const std::string path = mt::temp_path(".glb");
        GltfWriteOptions opt;
        opt.mUpAxis = up;
        opt.mScale = 0.5;
        write_gltf(path, m, opt);
        GltfReadOptions weld;
        weld.mWeld = true;
        const Mesh r = read_gltf(path, weld);
        ASSERT_EQ(r.NumPoints(), 5u);
        ASSERT_TRUE(r.HasPointData("gltf:morph:0"));
        const double* p = r.Points().As<double>();
        const double* d = r.PointData("gltf:morph:0").As<double>();
        const double* src = m.Points().As<double>();
        for (std::size_t i = 0; i < 5; ++i) {
            std::size_t j = 0;  // the source point this one came from
            while (std::abs(src[j * 3] - p[i * 3]) + std::abs(src[j * 3 + 1] - p[i * 3 + 1]) +
                       std::abs(src[j * 3 + 2] - p[i * 3 + 2]) >
                   1e-5)
                ++j;
            for (std::size_t k = 0; k < 3; ++k)
                EXPECT_NEAR(d[i * 3 + k], d0[j * 3 + k], 1e-6);
        }
        EXPECT_EQ(r.FieldData("gltf:morph:weights").As<double>()[0], 0.75);
        ASSERT_EQ(r.FieldData("gltf:morph:times").Size(), 3u);
        EXPECT_EQ(r.FieldData("gltf:morph:times").As<double>()[2], 2.0);
        ASSERT_EQ(r.FieldData("gltf:morph:animation").Shape(), (std::vector<std::size_t>{3, 1}));
        EXPECT_EQ(r.FieldData("gltf:morph:animation").As<double>()[1], 1.0);
        std::remove(path.c_str());
    }
}

namespace {

// A text .gltf whose buffers are @p rBuffersJson, the first holding @p rBin.
std::string write_gltf_doc(const std::string& rBin, const std::string& rBody,
                           const std::string& rExtraBuffers) {
    const std::string uri =
        "data:application/octet-stream;base64," +
        detail::b64encode(reinterpret_cast<const unsigned char*>(rBin.data()), rBin.size());
    const std::string path = mt::temp_path(".gltf");
    std::ofstream f(path, std::ios::binary);
    f << "{\"asset\":{\"version\":\"2.0\"}," << rBody
      << ",\"buffers\":[{\"byteLength\":" << rBin.size() << ",\"uri\":\"" << uri << "\"}"
      << rExtraBuffers << "]}";
    return path;
}

}  // namespace

TEST(GltfRead, DecodesMeshoptBufferViews) {
#ifndef MESHIOPLUSPLUS_HAS_MESHOPT
    GTEST_SKIP() << "build has no meshoptimizer";
#else
    const std::vector<float> pts = {0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0.5F};
    const std::vector<unsigned int> idx = {0, 1, 2, 0, 2, 3};
    const std::vector<float> field = {0.125F, -3.5F, 1000.0F, 0.0F};
    std::vector<unsigned char> filtered(16);
    meshopt_encodeFilterExp(filtered.data(), 4, 4, 15, field.data(), meshopt_EncodeExpSeparate);
    auto encode_vertices = [](const void* pData, std::size_t Count, std::size_t Size) {
        std::vector<unsigned char> out(meshopt_encodeVertexBufferBound(Count, Size));
        out.resize(meshopt_encodeVertexBuffer(out.data(), out.size(), pData, Count, Size));
        return std::string(out.begin(), out.end());
    };
    const std::string vb = encode_vertices(pts.data(), 4, 12);
    const std::string fb = encode_vertices(filtered.data(), 4, 4);
    std::vector<unsigned char> ibv(meshopt_encodeIndexBufferBound(6, 4));
    ibv.resize(meshopt_encodeIndexBuffer(ibv.data(), ibv.size(), idx.data(), 6));
    const std::string ib(ibv.begin(), ibv.end());
    std::string bin;
    std::vector<std::size_t> at;
    for (const std::string* part : {&vb, &fb, &ib}) {
        at.push_back(bin.size());
        bin += *part;
        bin.append((4 - bin.size() % 4) % 4, '\0');
    }
    auto view = [&](int Offset, int Length, int Stride, std::size_t At, std::size_t Size, int Count,
                    const char* pMode, const char* pFilter, bool Attr) {
        std::ostringstream v;
        v << "{\"buffer\":1,\"byteOffset\":" << Offset << ",\"byteLength\":" << Length;
        if (Attr)
            v << ",\"byteStride\":" << Stride;
        v << ",\"extensions\":{\"EXT_meshopt_compression\":{\"buffer\":0,\"byteOffset\":" << At
          << ",\"byteLength\":" << Size << ",\"byteStride\":" << Stride << ",\"count\":" << Count
          << ",\"mode\":\"" << pMode << "\",\"filter\":\"" << pFilter << "\"}}}";
        return v.str();
    };
    const std::string body =
        "\"extensionsRequired\":[\"EXT_meshopt_compression\"],"
        "\"meshes\":[{\"primitives\":[{\"attributes\":{\"POSITION\":0,\"_F\":1},"
        "\"indices\":2}]}],\"nodes\":[{\"mesh\":0}],"
        "\"accessors\":[{\"bufferView\":0,\"componentType\":5126,\"count\":4,\"type\":"
        "\"VEC3\"},{\"bufferView\":1,\"componentType\":5126,\"count\":4,\"type\":"
        "\"SCALAR\"},{\"bufferView\":2,\"componentType\":5125,\"count\":6,\"type\":"
        "\"SCALAR\"}],\"bufferViews\":[" +
        view(0, 48, 12, at[0], vb.size(), 4, "ATTRIBUTES", "NONE", true) + "," +
        view(48, 16, 4, at[1], fb.size(), 4, "ATTRIBUTES", "EXPONENTIAL", true) + "," +
        view(64, 24, 4, at[2], ib.size(), 6, "TRIANGLES", "NONE", false) + "]";
    const std::string path = write_gltf_doc(
        bin, body,
        ",{\"byteLength\":88,\"extensions\":{\"EXT_meshopt_compression\":{\"fallback\":true}}}");
    const Mesh r = read_gltf(path);
    ASSERT_EQ(r.NumPoints(), 4u);
    for (std::size_t i = 0; i < 12; ++i)
        EXPECT_EQ(r.Points().As<double>()[i], static_cast<double>(pts[i]));
    ASSERT_EQ(r.NumCellBlocks(), 1u);
    for (std::size_t i = 0; i < 6; ++i)
        EXPECT_EQ(r.Cells(0).Conn().As<std::int64_t>()[i], static_cast<std::int64_t>(idx[i]));
    ASSERT_TRUE(r.HasPointData("F"));
    for (std::size_t i = 0; i < 4; ++i)
        EXPECT_NEAR(r.PointData("F").As<double>()[i], field[i], 1e-3 * (1 + std::abs(field[i])));
    std::remove(path.c_str());
#endif
}

TEST(Gltf, MeshoptCompressionLosesNothing) {
    // A wavy grid of 2 * 24 * 24 triangles, large enough to compress.
    constexpr int kSide = 25;
    std::vector<std::vector<double>> pts;
    std::vector<std::vector<std::int64_t>> tris;
    std::vector<double> field;
    for (int j = 0; j < kSide; ++j)
        for (int i = 0; i < kSide; ++i) {
            pts.push_back({i * 0.1, j * 0.1, 0.1 * std::sin(0.4 * i) * std::cos(0.3 * j)});
            field.push_back(i - 3.0 * j);
        }
    for (std::int64_t j = 0; j + 1 < kSide; ++j)
        for (std::int64_t i = 0; i + 1 < kSide; ++i) {
            const std::int64_t a = j * kSide + i;
            tris.push_back({a, a + 1, a + kSide + 1});
            tris.push_back({a, a + kSide + 1, a + kSide});
        }
    Mesh mesh = make_mesh(pts, "triangle", tris);
    mesh.AddPointData("T", f64(field));

    GltfWriteOptions options;
    options.mCompression = GltfCompression::Meshopt;
    EXPECT_EQ(gltf_compression_from_name("meshopt"), GltfCompression::Meshopt);
    EXPECT_EQ(gltf_compression_from_name("none"), GltfCompression::None);
    EXPECT_THROW(gltf_compression_from_name("draco"), std::invalid_argument);
    const std::string packed = mt::temp_path(".glb");
#ifndef MESHIOPLUSPLUS_HAS_MESHOPT
    EXPECT_THROW(write_gltf(packed, mesh, options), Unsupported);
    EXPECT_FALSE(std::filesystem::exists(packed));
#else
    const std::string plain = mt::temp_path(".glb");
    write_gltf(plain, mesh);
    write_gltf(packed, mesh, options);
    const Glb glb = read_glb(packed);
    EXPECT_LT(glb.mFileSize, read_glb(plain).mFileSize * 3 / 4);
    EXPECT_TRUE(has(glb.mJson, "\"extensionsRequired\":[\"EXT_meshopt_compression\"]"));
    EXPECT_TRUE(has(glb.mJson, "\"mode\":\"TRIANGLES\""));

    // The successor extension has the same members.
    std::string renamed = slurp(packed);
    for (std::size_t at = 0; (at = renamed.find("EXT_meshopt", at)) != std::string::npos;)
        renamed.replace(at, 3, "KHR");
    const std::string khr = mt::temp_path(".glb");
    std::ofstream(khr, std::ios::binary) << renamed;

    const Mesh want = read_gltf(plain);
    for (const std::string& r_path : {packed, khr}) {
        const Mesh got = read_gltf(r_path);
        ASSERT_EQ(got.NumPoints(), want.NumPoints());
        EXPECT_TRUE(mt::same_bytes(got.Points(), want.Points()));
        EXPECT_TRUE(mt::same_bytes(got.PointData("T"), want.PointData("T")));
        const auto* a = got.Cells(0).Conn().As<std::int64_t>();
        const auto* b = want.Cells(0).Conn().As<std::int64_t>();
        for (std::size_t t = 0; t < tris.size(); ++t) {
            // The codec may turn a triangle, keeping its winding.
            std::size_t turn = 0;
            while (turn < 3 && a[3 * t + turn] != b[3 * t])
                ++turn;
            ASSERT_LT(turn, 3u);
            for (std::size_t k = 0; k < 3; ++k)
                ASSERT_EQ(a[3 * t + (turn + k) % 3], b[3 * t + k]);
        }
    }
    // The other container, and a mesh too small to gain anything.
    const std::string json = mt::temp_path(".gltf");
    write_gltf(json, mesh, options);
    EXPECT_EQ(read_gltf(json).NumPoints(), want.NumPoints());
    write_gltf(packed, make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, "triangle", {{0, 1, 2}}),
               options);
    EXPECT_EQ(read_gltf(packed).NumPoints(), 3u);
#endif
}

TEST(GltfRead, DecodesDracoPrimitives) {
#ifndef MESHIOPLUSPLUS_HAS_DRACO
    GTEST_SKIP() << "build has no Draco";
#else
    const float p[4][3] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0.5F}};
    const int tris[2][3] = {{0, 1, 2}, {0, 2, 3}};
    draco::TriangleSoupMeshBuilder builder;
    builder.Start(2);
    const int pos = builder.AddAttribute(draco::GeometryAttribute::POSITION, 3, draco::DT_FLOAT32);
    for (int f = 0; f < 2; ++f)
        builder.SetAttributeValuesForFace(pos, draco::FaceIndex(f), p[tris[f][0]], p[tris[f][1]],
                                          p[tris[f][2]]);
    const std::unique_ptr<draco::Mesh> mesh = builder.Finalize();
    ASSERT_NE(mesh, nullptr);
    draco::Encoder encoder;
    encoder.SetAttributeQuantization(draco::GeometryAttribute::POSITION, 16);
    draco::EncoderBuffer buffer;
    ASSERT_TRUE(encoder.EncodeMeshToBuffer(*mesh, &buffer).ok());
    const std::string bin(buffer.data(), buffer.size());
    const unsigned uid = mesh->attribute(pos)->unique_id();
    const std::string body =
        "\"extensionsRequired\":[\"KHR_draco_mesh_compression\"],"
        "\"meshes\":[{\"primitives\":[{\"attributes\":{\"POSITION\":0},\"indices\":1,"
        "\"extensions\":{\"KHR_draco_mesh_compression\":{\"bufferView\":0,\"attributes\":{"
        "\"POSITION\":" +
        std::to_string(uid) +
        "}}}}]}],\"nodes\":[{\"mesh\":0}],\"accessors\":[{\"componentType\":5126,\"count\":4,"
        "\"type\":\"VEC3\"},{\"componentType\":5125,\"count\":6,\"type\":\"SCALAR\"}],"
        "\"bufferViews\":[{\"buffer\":0,\"byteLength\":" +
        std::to_string(bin.size()) + "}]";
    const std::string path = write_gltf_doc(bin, body, "");
    GltfReadOptions weld;
    weld.mWeld = true;
    const Mesh r = read_gltf(path, weld);
    ASSERT_EQ(r.NumPoints(), 4u);
    ASSERT_EQ(r.NumCellBlocks(), 1u);
    EXPECT_EQ(r.Cells(0).Type(), "triangle");
    EXPECT_EQ(r.Cells(0).NumCells(), 2u);
    // every source point comes back, within the 16-bit quantization
    const double* q = r.Points().As<double>();
    for (const auto& src : p) {
        bool found = false;
        for (std::size_t i = 0; i < 4 && !found; ++i)
            found = std::abs(q[i * 3] - src[0]) < 1e-4 && std::abs(q[i * 3 + 1] - src[1]) < 1e-4 &&
                    std::abs(q[i * 3 + 2] - src[2]) < 1e-4;
        EXPECT_TRUE(found);
    }
    std::remove(path.c_str());
#endif
}

TEST(GltfRead, MeshFeaturesAndStructuralMetadata) {
    // 3 vertices forming 1 triangle, with _FEATURE_ID_0 = [0, 1, 0], implicit feature IDs,
    // and an EXT_structural_metadata propertyTable with SCALAR, VEC2, BOOLEAN, ENUM, STRING.
    const float pts[9] = {0, 0, 0, 1, 0, 0, 0, 1, 0};
    const std::uint8_t fids[3] = {0, 1, 0};
    const float heights[2] = {10.5F, 25.0F};
    const std::uint8_t norm_u8[2] = {0, 255};
    const std::uint8_t flags[1] = {0b01};  // [true, false]
    const std::uint8_t mats[2] = {1, 0};
    const std::string names =
        "alpha"
        "beta";
    const std::uint32_t str_offs[3] = {0, 5, 9};

    std::string bin;
    auto append = [&](const auto* pData, std::size_t Bytes) {
        while (bin.size() % 4 != 0)
            bin.push_back('\0');
        const std::size_t off = bin.size();
        for (std::size_t i = 0; i < Bytes / sizeof(*pData); ++i)
            detail::append_le(bin, pData[i]);
        return std::pair<std::size_t, std::size_t>{off, Bytes};
    };
    const auto bv_pos = append(pts, sizeof(pts));
    const auto bv_fid = append(fids, sizeof(fids));
    const auto bv_h = append(heights, sizeof(heights));
    const auto bv_n = append(norm_u8, sizeof(norm_u8));
    const auto bv_b = append(flags, sizeof(flags));
    const auto bv_e = append(mats, sizeof(mats));
    const auto bv_s = append(names.data(), names.size());
    const auto bv_so = append(str_offs, sizeof(str_offs));

    auto bv_json = [](std::pair<std::size_t, std::size_t> p) {
        return "{\"buffer\":0,\"byteOffset\":" + std::to_string(p.first) +
               ",\"byteLength\":" + std::to_string(p.second) + "}";
    };
    const std::string body =
        "\"extensionsUsed\":[\"EXT_mesh_features\",\"EXT_structural_metadata\"],"
        "\"meshes\":[{\"primitives\":[{\"attributes\":{\"POSITION\":0,\"_FEATURE_ID_0\":1},"
        "\"extensions\":{\"EXT_mesh_features\":{\"featureIds\":["
        "{\"featureCount\":2,\"label\":\"building\",\"attribute\":0,\"propertyTable\":0,"
        "\"nullFeatureId\":255},"
        "{\"featureCount\":3,\"label\":\"vid\"}"
        "]}}}]}],"
        "\"nodes\":[{\"mesh\":0}],"
        "\"accessors\":["
        "{\"bufferView\":0,\"componentType\":5126,\"count\":3,\"type\":\"VEC3\"},"
        "{\"bufferView\":1,\"componentType\":5121,\"count\":3,\"type\":\"SCALAR\"}"
        "],"
        "\"bufferViews\":[" +
        bv_json(bv_pos) + "," + bv_json(bv_fid) + "," + bv_json(bv_h) + "," + bv_json(bv_n) + "," +
        bv_json(bv_b) + "," + bv_json(bv_e) + "," + bv_json(bv_s) + "," + bv_json(bv_so) +
        "],"
        "\"extensions\":{\"EXT_structural_metadata\":{"
        "\"schema\":{\"id\":\"s\",\"enums\":{\"Mat\":{\"valueType\":\"UINT8\","
        "\"values\":[{\"name\":\"A\",\"value\":0},{\"name\":\"B\",\"value\":1}]}},"
        "\"classes\":{\"bldg\":{\"properties\":{"
        "\"height\":{\"type\":\"SCALAR\",\"componentType\":\"FLOAT32\"},"
        "\"score\":{\"type\":\"SCALAR\",\"componentType\":\"UINT8\",\"normalized\":true,"
        "\"scale\":10.0,\"offset\":1.0},"
        "\"active\":{\"type\":\"BOOLEAN\"},"
        "\"mat\":{\"type\":\"ENUM\",\"enumType\":\"Mat\"},"
        "\"name\":{\"type\":\"STRING\"}"
        "}}}},"
        "\"propertyTables\":[{\"name\":\"buildings\",\"class\":\"bldg\",\"count\":2,"
        "\"properties\":{"
        "\"height\":{\"values\":2},\"score\":{\"values\":3},\"active\":{\"values\":4},"
        "\"mat\":{\"values\":5},\"name\":{\"values\":6,\"stringOffsets\":7}"
        "}}]}}";
    const std::string path = write_gltf_doc(bin, body, "");
    const Mesh r = read_gltf(path);
    ASSERT_TRUE(r.HasPointData("gltf:feature_id:building"));
    EXPECT_FALSE(r.HasPointData("FEATURE_ID_0"));
    ASSERT_TRUE(r.HasPointData("gltf:feature_id:vid"));
    const double* bid = r.PointData("gltf:feature_id:building").As<double>();
    EXPECT_EQ(bid[0], 0.0);
    EXPECT_EQ(bid[1], 1.0);
    EXPECT_EQ(bid[2], 0.0);
    const double* vid = r.PointData("gltf:feature_id:vid").As<double>();
    EXPECT_EQ(vid[0], 0.0);
    EXPECT_EQ(vid[1], 1.0);
    EXPECT_EQ(vid[2], 2.0);
    ASSERT_TRUE(r.HasFieldData("gltf:feature_id:building:property_table"));
    EXPECT_EQ(r.FieldData("gltf:feature_id:building:property_table").As<std::int64_t>()[0], 0);
    ASSERT_TRUE(r.HasFieldData("gltf:feature_id:building:null"));
    EXPECT_EQ(r.FieldData("gltf:feature_id:building:null").As<std::int64_t>()[0], 255);

    // The NATIVE and KRATOS meshes widen field data to Float64/Int64, so the
    // values are read dtype-agnostically and the exact dtypes asserted on MESHIO only.
    const auto fd = [&r](const char* pName, std::size_t I) {
        return meshioplusplus::detail::read_double(r.FieldData(pName), I);
    };
    ASSERT_TRUE(r.HasFieldData("gltf:metadata:buildings:height"));
#if !defined(MESHIOPLUSPLUS_MESH_BACKEND_NATIVE) && !defined(MESHIOPLUSPLUS_MESH_BACKEND_KRATOS)
    EXPECT_EQ(r.FieldData("gltf:metadata:buildings:height").Dtype(), DType::Float32);
#endif
    EXPECT_FLOAT_EQ(static_cast<float>(fd("gltf:metadata:buildings:height", 0)), 10.5F);
    EXPECT_FLOAT_EQ(static_cast<float>(fd("gltf:metadata:buildings:height", 1)), 25.0F);

    ASSERT_TRUE(r.HasFieldData("gltf:metadata:buildings:score"));
    EXPECT_EQ(r.FieldData("gltf:metadata:buildings:score").Dtype(), DType::Float64);
    EXPECT_NEAR(fd("gltf:metadata:buildings:score", 0), 1.0, 1e-12);
    EXPECT_NEAR(fd("gltf:metadata:buildings:score", 1), 11.0, 1e-12);

    ASSERT_TRUE(r.HasFieldData("gltf:metadata:buildings:active"));
    EXPECT_EQ(fd("gltf:metadata:buildings:active", 0), 1.0);
    EXPECT_EQ(fd("gltf:metadata:buildings:active", 1), 0.0);
    EXPECT_TRUE(r.HasFieldData("meshio:bool:field:gltf:metadata:buildings:active"));

    ASSERT_TRUE(r.HasFieldData("gltf:metadata:buildings:mat"));
#if !defined(MESHIOPLUSPLUS_MESH_BACKEND_NATIVE) && !defined(MESHIOPLUSPLUS_MESH_BACKEND_KRATOS)
    EXPECT_EQ(r.FieldData("gltf:metadata:buildings:mat").Dtype(), DType::UInt8);
#endif
    EXPECT_EQ(fd("gltf:metadata:buildings:mat", 0), 1.0);
    EXPECT_EQ(fd("gltf:metadata:buildings:mat", 1), 0.0);

    ASSERT_TRUE(r.HasFieldData("gltf:metadata:buildings:name"));
    ASSERT_TRUE(r.HasFieldData("gltf:metadata:buildings:name:offsets"));
    EXPECT_EQ(r.FieldData("gltf:metadata:buildings:name:offsets").As<std::int64_t>()[0], 0);
    EXPECT_EQ(r.FieldData("gltf:metadata:buildings:name:offsets").As<std::int64_t>()[1], 5);
    EXPECT_EQ(r.FieldData("gltf:metadata:buildings:name:offsets").As<std::int64_t>()[2], 9);
    std::remove(path.c_str());
}

TEST(GltfRead, SeriesWriterAndStepRead) {
    auto make_tri = [](double z) {
        Mesh m;
        NDArray pts(DType::Float64, {3, 3});
        double* p = pts.As<double>();
        p[0] = 0;
        p[1] = 0;
        p[2] = 0;
        p[3] = 1;
        p[4] = 0;
        p[5] = 0;
        p[6] = 0;
        p[7] = 1;
        p[8] = z;
        m.AssignPoints(std::move(pts));
        NDArray conn(DType::Int64, {1, 3});
        conn.As<std::int64_t>()[0] = 0;
        conn.As<std::int64_t>()[1] = 1;
        conn.As<std::int64_t>()[2] = 2;
        m.AddCellBlock("triangle", std::move(conn));
        return m;
    };
    const Mesh m0 = make_tri(0.0);
    const Mesh m1 = make_tri(0.5);
    const Mesh m2 = make_tri(1.5);

    const std::string path = "test_gltf_series_cpp.glb";
    {
        GltfSeriesWriter writer(path);
        writer.Write(0.0, m0);
        writer.Write(0.5, m1);
        writer.Write(2.0, m2);
        EXPECT_EQ(writer.NumSteps(), 3u);
        writer.Finalize();
    }
    const MeshMetadata meta = read_gltf_metadata(path);
    ASSERT_EQ(meta.mTimeValues.size(), 3u);
    EXPECT_NEAR(meta.mTimeValues[0], 0.0, 1e-6);
    EXPECT_NEAR(meta.mTimeValues[1], 0.5, 1e-6);
    EXPECT_NEAR(meta.mTimeValues[2], 2.0, 1e-6);

    const double expected_z[3] = {0.0, 0.5, 1.5};
    for (int step = 0; step < 3; ++step) {
        ReadOptions ro;
        ro.mTimeStep = step;
        GltfReadOptions go;
        go.mWeld = true;
        const Mesh r = read_gltf(path, go, ro);
        ASSERT_EQ(r.NumPoints(), 3u);
        ASSERT_TRUE(r.HasFieldData("meshio:time"));
        EXPECT_NEAR(r.FieldData("meshio:time").As<double>()[0], meta.mTimeValues[step], 1e-6);
        double max_z = -1e9;
        for (std::size_t i = 0; i < 3; ++i)
            max_z = std::max(max_z, r.Points().As<double>()[i * 3 + 2]);
        EXPECT_NEAR(max_z, expected_z[step], 1e-5);
    }
    std::remove(path.c_str());
}
