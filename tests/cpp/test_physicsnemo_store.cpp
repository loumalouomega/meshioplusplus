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
// PhysicsNeMo's `.pmsh` and `.zarr` stores. tests/python/test_physicsnemo_store.py compares
// them with the Python twins, and with stores that zarr-python writes.

// System includes
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/src/detail/little_endian.hpp"
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/pmsh.hpp"
#include "meshioplusplus/formats/zarr.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "meshioplusplus/operations/sniff.hpp"
#include "meshioplusplus/registry.hpp"

namespace {

namespace fs = std::filesystem;
using meshioplusplus::DType;
using meshioplusplus::Mesh;
using meshioplusplus::NDArray;

struct StoreTempDir {
    fs::path mPath = mt::temp_path("_stores");
    StoreTempDir() { fs::create_directories(mPath); }
    ~StoreTempDir() {
        std::error_code ec;
        fs::remove_all(mPath, ec);
    }
    std::string operator/(const std::string& rName) const { return (mPath / rName).string(); }
};

void store_put(const fs::path& rPath, const std::string& rBytes) {
    fs::create_directories(rPath.parent_path());
    std::ofstream out =
        meshioplusplus::detail::make_classic_ofstream(rPath.string(), std::ios::binary);
    out << rBytes;
}

/// Three tetrahedra of a row of points, with data of each kind and a triangle beside them.
Mesh store_mesh() {
    Mesh mesh;
    NDArray points(DType::Float64, {6, 3});
    for (std::size_t i = 0; i < 18; ++i)
        points.As<double>()[i] = 0.25 * static_cast<double>((i * 7) % 11);
    mesh.AssignPoints(std::move(points));
    NDArray tetra(DType::Int64, {3, 4});
    for (std::size_t c = 0; c < 3; ++c)
        for (std::size_t k = 0; k < 4; ++k)
            tetra.As<std::int64_t>()[(4 * c) + k] = static_cast<std::int64_t>(c + k);
    mesh.AddCellBlock("tetra", std::move(tetra));
    NDArray triangle(DType::Int64, {1, 3});
    for (std::size_t k = 0; k < 3; ++k)
        triangle.As<std::int64_t>()[k] = static_cast<std::int64_t>(k);
    mesh.AddCellBlock("triangle", std::move(triangle));
    NDArray heat(DType::Float64, {6});
    for (std::size_t i = 0; i < 6; ++i)
        heat.As<double>()[i] = 1.5 * static_cast<double>(i);
    mesh.AddPointData("heat", std::move(heat));
    std::vector<NDArray> part;
    for (const std::size_t n : {3, 1}) {
        NDArray values(DType::Int32, {n});
        for (std::size_t i = 0; i < n; ++i)
            values.As<std::int32_t>()[i] = static_cast<std::int32_t>(10 + i);
        part.push_back(std::move(values));
    }
    mesh.AddCellData("part", std::move(part));
    NDArray step(DType::Int64, {2});
    step.As<std::int64_t>()[0] = 4;
    step.As<std::int64_t>()[1] = -9;
    mesh.AddFieldData("step", std::move(step));
    return mesh;
}

void store_expect(const Mesh& rBack) {
    const Mesh mesh = store_mesh();
    ASSERT_EQ(rBack.NumCellBlocks(), 1U);
    EXPECT_EQ(rBack.Cells(0).Type(), "tetra");
    ASSERT_EQ(rBack.Cells(0).Conn().Size(), 12U);
    for (std::size_t i = 0; i < 12; ++i)
        EXPECT_EQ(meshioplusplus::detail::read_int(rBack.Cells(0).Conn(), i),
                  meshioplusplus::detail::read_int(mesh.Cells(0).Conn(), i));
    ASSERT_EQ(rBack.Points().Size(), 18U);
    for (std::size_t i = 0; i < 18; ++i)
        EXPECT_EQ(meshioplusplus::detail::read_double(rBack.Points(), i),
                  meshioplusplus::detail::read_double(mesh.Points(), i));
    ASSERT_TRUE(rBack.HasPointData("heat"));
    EXPECT_EQ(rBack.PointData("heat").As<double>()[5], 7.5);
    ASSERT_TRUE(rBack.HasCellData("part"));
    EXPECT_EQ(rBack.CellData("part", 0).Dtype(), DType::Int32);
    EXPECT_EQ(rBack.CellData("part", 0).As<std::int32_t>()[2], 12);
    ASSERT_TRUE(rBack.HasFieldData("step"));
    EXPECT_EQ(rBack.FieldData("step").As<std::int64_t>()[1], -9);
}

/// An array's `zarr.json`, chunks of `rChunk`.
std::string store_zarr_array(const std::string& rShape, const std::string& rType,
                             const std::string& rChunk, const std::string& rCodecs,
                             const std::string& rFill = "0",
                             const std::string& rKeys = R"({"name": "default"})") {
    return R"({"zarr_format": 3, "node_type": "array", "shape": )" + rShape +
           R"(, "data_type": ")" + rType +
           R"(", "chunk_grid": {"name": "regular", "configuration": {"chunk_shape": )" + rChunk +
           R"(}}, "chunk_key_encoding": )" + rKeys + R"(, "fill_value": )" + rFill +
           R"(, "codecs": )" + rCodecs + "}";
}

const std::string kStoreGroup = R"({"zarr_format": 3, "node_type": "group", "attributes": {}})";
const std::string kStoreLittle = R"([{"name": "bytes", "configuration": {"endian": "little"}}])";

template <class T>
std::string store_bytes(const std::vector<T>& rValues) {
    std::string bytes;
    for (const T& r_value : rValues)
        meshioplusplus::detail::append_le(bytes, r_value);
    return bytes;
}

}  // namespace

TEST(PhysicsNemoStore, PmshRoundTrip) {
    const StoreTempDir dir;
    std::vector<std::string> notes;
    meshioplusplus::write_pmsh(dir / "a.pmsh", store_mesh(), {.mFloat32 = false}, &notes);
    ASSERT_EQ(notes.size(), 1U);
    EXPECT_NE(notes[0].find("triangle"), std::string::npos) << notes[0];
    EXPECT_EQ(fs::file_size(dir / "a.pmsh/_tensordict/points.memmap"), 144U);
    EXPECT_EQ(meshioplusplus::sniff_format(dir / "a.pmsh"), "pmsh");
    meshioplusplus::StoreReport report;
    store_expect(meshioplusplus::read_pmsh(dir / "a.pmsh", &report));
    EXPECT_TRUE(report.mNotes.empty());
    EXPECT_TRUE(report.mRetyped.empty());
}

TEST(PhysicsNemoStore, ZarrRoundTripInChunks) {
    const StoreTempDir dir;
    for (const int level : {0, 3}) {
        std::vector<std::string> notes;
        meshioplusplus::write_zarr(dir / "a.zarr", store_mesh(),
                                   {.mFloat32 = false, .mChunkRows = 4, .mZstdLevel = level},
                                   &notes);
        EXPECT_TRUE(fs::is_regular_file(dir / "a.zarr/points/c/1/0"));
        EXPECT_EQ(meshioplusplus::sniff_format(dir / "a.zarr"), "zarr");
        store_expect(meshioplusplus::read_zarr(dir / "a.zarr"));
    }
}

TEST(PhysicsNemoStore, TheRegistryReadsAndWritesBoth) {
    const StoreTempDir dir;
    for (const std::string name : {"pmsh", "zarr"}) {
        const std::string path = dir / ("m." + name);
        EXPECT_EQ(meshioplusplus::resolve_format(path, ""), name);
        meshioplusplus::registry_writers().at(name)(path, store_mesh());
        const auto meta = meshioplusplus::registry_read_metadata(path, name, {});
        EXPECT_EQ(meta.mNumPoints, 6U);
        EXPECT_EQ(meta.mProvenanceRecognised, name == "zarr");
    }
}

TEST(PhysicsNemoStore, AZarrStoreUnderAPmshNameIsRead) {
    const StoreTempDir dir;
    meshioplusplus::write_zarr(dir / "a.pmsh", store_mesh(), {.mFloat32 = false});
    store_expect(meshioplusplus::read_pmsh(dir / "a.pmsh"));
}

TEST(PhysicsNemoStore, NamesThatAreNoFileNamesAreChanged) {
    Mesh mesh = store_mesh();
    for (const std::string name : {"a/b", "../../x", "a_b", "shape", ".."}) {
        NDArray values(DType::Float64, {6});
        for (std::size_t i = 0; i < 6; ++i)
            values.As<double>()[i] = static_cast<double>(name.size());
        mesh.AddPointData(name, std::move(values));
    }
    const StoreTempDir dir;
    for (const std::string name : {"m/m.pmsh", "m/m.zarr"}) {
        std::vector<std::string> notes;
        Mesh back;
        if (name.ends_with("pmsh")) {
            meshioplusplus::write_pmsh(dir / name, mesh, {}, &notes);
            back = meshioplusplus::read_pmsh(dir / name);
            EXPECT_TRUE(back.HasPointData("shape_"));
        } else {
            meshioplusplus::write_zarr(dir / name, mesh, {}, &notes);
            back = meshioplusplus::read_zarr(dir / name);
            EXPECT_TRUE(back.HasPointData("shape"));
        }
        EXPECT_EQ(back.PointDataNames().size(), 6U) << name;
        EXPECT_TRUE(back.HasPointData(".._.._x"));
        EXPECT_TRUE(back.HasPointData("a_b"));
        EXPECT_TRUE(back.HasPointData("a_b_"));
        EXPECT_TRUE(back.HasPointData(".._"));
        EXPECT_GE(notes.size(), 5U);
    }
    // Nothing beside the two stores.
    EXPECT_EQ(std::distance(fs::directory_iterator(dir / "m"), fs::directory_iterator()), 2);
}

TEST(PhysicsNemoStore, ZarrShardsFillValuesAndKeys) {
    const StoreTempDir dir;
    const fs::path root = dir / "s.zarr";
    store_put(root / "zarr.json", kStoreGroup);
    // (4, 2) in one shard of chunks of one row: the second row's is missing, and the last
    // two are out of order.
    store_put(root / "points/zarr.json",
              store_zarr_array("[4, 2]", "float32", "[4, 2]",
                               R"([{"name": "sharding_indexed", "configuration": {
        "chunk_shape": [1, 2], "codecs": [{"name": "bytes", "configuration": {"endian": "big"}}],
        "index_codecs": [{"name": "bytes", "configuration": {"endian": "little"}}],
        "index_location": "end"}}])",
                               "\"NaN\""));
    const std::string big = std::string("\x3F\x80\x00\x00\x40\x00\x00\x00", 8) +  // 1, 2
                            std::string("\x40\x40\x00\x00\x40\x80\x00\x00", 8) +  // 3, 4
                            std::string("\xBF\x80\x00\x00\x00\x00\x00\x00", 8);   // -1, 0
    const std::uint64_t none = ~std::uint64_t{0};
    store_put(root / "points/c/0/0",
              big + store_bytes<std::uint64_t>({0, 8, none, none, 16, 8, 8, 8}));
    // Chunks past the end of the array, one of them absent, `v2` keys.
    store_put(root / "point_data/id/zarr.json",
              store_zarr_array("[4]", "int16", "[3]", kStoreLittle, "-7",
                               R"({"name": "v2", "configuration": {"separator": "."}})"));
    store_put(root / "point_data/id/0", store_bytes<std::int16_t>({1, 2, 3}));
    store_put(root / "point_data/flag/zarr.json",
              store_zarr_array("[4]", "bool", "[4]", R"([{"name": "bytes"}])", "false"));
    store_put(root / "point_data/flag/c/0", std::string("\1\0\0\1", 4));
    store_put(root / "point_data/deep/zarr.json", kStoreGroup);

    meshioplusplus::StoreReport report;
    const Mesh mesh = meshioplusplus::read_zarr(root.string(), &report);
    const float* p_points = mesh.Points().As<float>();
    EXPECT_EQ(p_points[1], 2.0F);
    EXPECT_NE(p_points[2], p_points[2]);
    EXPECT_EQ(p_points[4], -1.0F);
    EXPECT_EQ(p_points[7], 4.0F);
    EXPECT_EQ(mesh.NumCellBlocks(), 0U);
    const std::int16_t* p_id = mesh.PointData("id").As<std::int16_t>();
    EXPECT_EQ(p_id[2], 3);
    EXPECT_EQ(p_id[3], -7);
    EXPECT_TRUE(report.mRetyped.empty());
    // Truth values are marked as the other readers mark them, and written as such.
    EXPECT_TRUE(mesh.HasFieldData("meshio:bool:point:flag"));
    meshioplusplus::write_pmsh(dir / "s.pmsh", mesh, {});
    EXPECT_TRUE(meshioplusplus::read_pmsh(dir / "s.pmsh").HasFieldData("meshio:bool:point:flag"));
    ASSERT_EQ(report.mNotes.size(), 1U);
    EXPECT_NE(report.mNotes[0].find("deep"), std::string::npos);
}

TEST(PhysicsNemoStore, WhatZarrDoesNotReadIsRefused) {
    using meshioplusplus::ReadError;
    const StoreTempDir dir;
    const auto store = [&](const std::string& rPoints, const std::string& rBytes) {
        const fs::path root = dir / "r.zarr";
        fs::remove_all(root);
        store_put(root / "zarr.json", kStoreGroup);
        store_put(root / "points/zarr.json", rPoints);
        store_put(root / "points/c/0/0", rBytes);
        return root.string();
    };
    const std::string four(16, '\0');
    EXPECT_NO_THROW(meshioplusplus::read_zarr(
        store(store_zarr_array("[2, 2]", "float32", "[2, 2]", kStoreLittle), four)));
    // A short chunk, a bad checksum, a codec and a type that are not read, a huge array.
    EXPECT_THROW(meshioplusplus::read_zarr(
                     store(store_zarr_array("[2, 2]", "float32", "[2, 2]", kStoreLittle), "1234")),
                 ReadError);
    EXPECT_THROW(meshioplusplus::read_zarr(
                     store(store_zarr_array("[2, 2]", "float32", "[2, 2]",
                                            R"([{"name": "bytes"}, {"name": "crc32c"}])"),
                           four + "abcd")),
                 ReadError);
    EXPECT_THROW(meshioplusplus::read_zarr(
                     store(store_zarr_array("[2, 2]", "float32", "[2, 2]",
                                            R"([{"name": "bytes"}, {"name": "blosc"}])"),
                           four)),
                 ReadError);
    EXPECT_THROW(meshioplusplus::read_zarr(
                     store(store_zarr_array("[2, 2]", "complex64", "[2, 2]", kStoreLittle), four)),
                 ReadError);
    EXPECT_THROW(
        meshioplusplus::read_zarr(
            store(store_zarr_array("[1000000000000, 2]", "float32", "[1, 2]", kStoreLittle), four)),
        ReadError);
    EXPECT_THROW(meshioplusplus::read_zarr(
                     store(store_zarr_array("[2, 2]", "float32", "[0, 2]", kStoreLittle), four)),
                 ReadError);
    store_put(fs::path(dir / "d.zarr") / "zarr.json",
              R"({"zarr_format": 3, "attributes": {"meshioplusplus_dataset": 1}})");
    EXPECT_THROW(meshioplusplus::read_zarr(dir / "d.zarr"), ReadError);
}

TEST(PhysicsNemoStore, DamagedPmshStoresAreRefused) {
    using meshioplusplus::ReadError;
    const StoreTempDir dir;
    const std::string path = dir / "a.pmsh";
    meshioplusplus::write_pmsh(path, store_mesh(), {});
    fs::resize_file(fs::path(path) / "_tensordict/points.memmap", 10);
    EXPECT_THROW(meshioplusplus::read_pmsh(path), ReadError);
    fs::remove(fs::path(path) / "_tensordict/points.memmap");
    EXPECT_THROW(meshioplusplus::read_pmsh(path), ReadError);
    store_put(fs::path(path) / "_tensordict/point_data/meta.json",
              R"({"../x": {"shape": [6], "dtype": "torch.float32"}})");
    EXPECT_THROW(meshioplusplus::read_pmsh(path), ReadError);
    EXPECT_THROW(meshioplusplus::read_pmsh(dir / "absent.pmsh"), ReadError);

    store_put(fs::path(dir / "other.pmsh") / "precious.txt", "keep me");
    EXPECT_THROW(meshioplusplus::write_pmsh(dir / "other.pmsh", store_mesh()),
                 meshioplusplus::WriteError);
    EXPECT_TRUE(fs::exists(dir / "other.pmsh/precious.txt"));
}

TEST(PhysicsNemoStore, AGlobFindsStores) {
    const StoreTempDir dir;
    for (const std::string name : {"out_1.pmsh", "out_2.pmsh"})
        meshioplusplus::write_pmsh(dir / name, store_mesh(), {});
    fs::create_directories(dir / "out_3.dir");
    meshioplusplus::SequenceInput input;
    input.mPattern = dir / "out_*";
    EXPECT_EQ(meshioplusplus::sequence_expand(input).size(), 2U);
}
