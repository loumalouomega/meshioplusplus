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

// Roadmap 5.16: a mesh written a slice at a time. A streamed vtkhdf, vtu or xdmf
// file is the whole-mesh writer's, byte for byte, however it was sliced; an
// exodus one reads back as the same mesh.

// System includes
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <map>
#include <string>
#include <utility>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "mesh_fixtures.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/block_writer.hpp"
#include "meshioplusplus/formats/exodus.hpp"
#include "meshioplusplus/formats/vtkhdf.hpp"
#include "meshioplusplus/formats/vtu.hpp"
#include "meshioplusplus/formats/xdmf.hpp"
#include "thread_sweep.hpp"

#include "../../src/cpp/benchmark/mesh_digest.hpp"

namespace {

namespace fs = std::filesystem;
namespace mio = meshioplusplus;
using mio::BlockWriter;
using mio::BlockWriterHeader;
using mio::BlockWriterOptions;
using mio::DType;
using mio::Mesh;
using mio::NDArray;

template <class T, class F>
NDArray bwt_array(DType Dt, std::vector<std::size_t> Shape, const F& rValue) {
    NDArray a(Dt, std::move(Shape));
    for (std::size_t i = 0; i < a.Size(); ++i)
        a.As<T>()[i] = static_cast<T>(rValue(i));
    return a;
}

struct BwtSpec {
    std::size_t mPoints = 0;
    std::size_t mDim = 3;
    std::vector<std::pair<std::string, std::size_t>> mBlocks;
    DType mPointDtype = DType::Float64;
    DType mConnDtype = DType::Int64;
    bool mData = true;
    bool mRegions = true;
};

const std::map<std::string, std::size_t> kBwtNodes = {
    {"tetra", 4}, {"triangle", 3}, {"line", 2}, {"wedge15", 15}, {"hexahedron20", 20}, {"quad", 4}};

/// A mesh of the asked sizes; its values follow no geometry, only the index.
Mesh bwt_mesh(const BwtSpec& rSpec) {
    Mesh mesh;
    const std::size_t n = rSpec.mPoints;
    const auto x = [](std::size_t i) { return 0.1 * static_cast<double>(i * 7919 % 1009) - 3.0; };
    mesh.AssignPoints(rSpec.mPointDtype == DType::Float32
                          ? bwt_array<float>(DType::Float32, {n, rSpec.mDim}, x)
                          : bwt_array<double>(DType::Float64, {n, rSpec.mDim}, x));
    std::size_t cells = 0;
    for (const auto& [type, count] : rSpec.mBlocks) {
        const std::vector<std::size_t> shape{count, kBwtNodes.at(type)};
        const auto id = [&](std::size_t i) { return (i * 31 + 5) % std::max<std::size_t>(1, n); };
        mesh.AddCellBlock(type, rSpec.mConnDtype == DType::Int32
                                    ? bwt_array<std::int32_t>(DType::Int32, shape, id)
                                    : bwt_array<std::int64_t>(DType::Int64, shape, id));
        if (rSpec.mData) {
            mesh.AppendCellData("p", bwt_array<double>(DType::Float64, {count}, x));
            mesh.AppendCellData("flux", bwt_array<float>(DType::Float32, {count, 3}, x));
            mesh.AppendCellData("mat",
                                bwt_array<std::int32_t>(DType::Int32, {count},
                                                        [](std::size_t i) { return i % 5; }));
        }
        cells += count;
    }
    if (rSpec.mData) {
        mesh.AddPointData("velocity", bwt_array<double>(DType::Float64, {n, 3}, x));
        mesh.AddPointData("T", bwt_array<float>(DType::Float32, {n}, x));
        mesh.AddFieldData("when", bwt_array<double>(DType::Float64, {1}, x));
        mesh.AddFieldData("group", bwt_array<std::int64_t>(DType::Int64, {2},
                                                           [](std::size_t i) { return i + 2; }));
    }
    if (rSpec.mRegions && n > 10 && cells > 6) {
        const auto twice = [](std::size_t i) { return 2 * i; };
        mesh.AddRegion(mio::Region("inlet", mio::RegionKind::Point, 0, 7,
                                   bwt_array<std::int64_t>(DType::Int64, {5}, twice)));
        mesh.AddRegion(mio::Region("solid", mio::RegionKind::Cell,
                                   bwt_array<std::int64_t>(DType::Int64, {3}, twice)));
    }
    return mesh;
}

BlockWriterHeader bwt_header(const Mesh& rMesh) {
    BlockWriterHeader h;
    h.mNumPoints = rMesh.NumPoints();
    h.mPointDim = rMesh.PointDim();
    h.mPointDtype = rMesh.Points().Dtype();
    const auto spec = [](const std::string& rName, const NDArray& rArray) {
        return mio::BlockWriterArray{
            rName, rArray.Dtype(), {rArray.Shape().begin() + 1, rArray.Shape().end()}};
    };
    for (const auto cb : rMesh.CellRange())
        h.mBlocks.push_back({std::string(cb.Type()), cb.NumCells(), cb.Conn().Dtype()});
    for (const auto& name : rMesh.PointDataNames())
        h.mPointData.insert(h.mPointData.begin(), spec(name, rMesh.PointData(name)));
    for (const auto& name : rMesh.CellDataNames())
        if (rMesh.CellDataNumBlocks(name) != 0)
            h.mCellData.insert(h.mCellData.begin(), spec(name, rMesh.CellData(name, 0)));
    for (const auto& name : rMesh.FieldDataNames())
        h.mFieldData.emplace_back(name, rMesh.FieldData(name));
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i)
        h.mRegions.push_back(rMesh.Region(i));
    return h;
}

/// Hands `rArray` over in slices of `Rows` rows.
void bwt_feed(const NDArray& rArray, std::size_t Rows,
              const std::function<void(const NDArray&)>& rPut) {
    const std::size_t n = rArray.Shape()[0];
    const std::size_t row = n ? rArray.Nbytes() / n : 0;
    for (std::size_t r = 0; r < n; r += Rows) {
        std::vector<std::size_t> shape = rArray.Shape();
        shape[0] = std::min(Rows, n - r);
        rPut(NDArray::MakeView(rArray.Dtype(), shape,
                               const_cast<std::byte*>(rArray.Data()) + r * row));
    }
}

void bwt_stream(const std::string& rPath, const std::string& rFormat, const Mesh& rMesh,
                std::size_t Rows, const BlockWriterOptions& rOptions = {}) {
    BlockWriter w(rPath, rFormat, bwt_header(rMesh), rOptions);
    bwt_feed(rMesh.Points(), Rows, [&](const NDArray& r) { w.WritePoints(r); });
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b)
        bwt_feed(rMesh.Cells(b).Conn(), Rows, [&](const NDArray& r) { w.WriteCells(b, r); });
    for (const auto& name : rMesh.PointDataNames())
        bwt_feed(rMesh.PointData(name), Rows, [&](const NDArray& r) { w.WritePointData(name, r); });
    for (const auto& name : rMesh.CellDataNames())
        for (std::size_t b = 0; b < rMesh.CellDataNumBlocks(name); ++b)
            bwt_feed(rMesh.CellData(name, b), Rows,
                     [&](const NDArray& r) { w.WriteCellData(name, b, r); });
    EXPECT_FALSE(w.Finished());
    w.Finish();
    EXPECT_TRUE(w.Finished());
}

std::string bwt_bytes(const std::string& rPath) {
    std::ifstream in(rPath, std::ios::binary);
    EXPECT_TRUE(in.good()) << rPath;
    return std::string(std::istreambuf_iterator<char>(in), {});
}

// The bytes are equal, but for the modification times HDF5 stamps on its
// objects, whole seconds as four little-endian bytes: a second that turns
// between two writes is not a difference between the writers.
bool bwt_same_but_times(const std::string& rA, const std::string& rB, std::int64_t Since) {
    if (rA.size() != rB.size())
        return false;
    const std::int64_t until = std::chrono::duration_cast<std::chrono::seconds>(
                                   std::chrono::system_clock::now().time_since_epoch())
                                   .count();
    const auto is_time = [&](const std::string& rBytes, std::size_t At) {
        std::int64_t t = 0;
        for (std::size_t i = 4; i-- > 0;)
            t = t * 256 + static_cast<unsigned char>(rBytes[At + i]);
        return t >= Since && t <= until;
    };
    for (std::size_t i = 0; i < rA.size(); ++i) {
        if (rA[i] == rB[i])
            continue;
        bool time = false;
        for (std::size_t at = i < 3 ? 0 : i - 3; at <= i && at + 4 <= rA.size() && !time; ++at) {
            time = is_time(rA, at) && is_time(rB, at);
            if (time)
                i = at + 3;
        }
        if (!time)
            return false;
    }
    return true;
}

struct BwtDir {
    std::int64_t mSince = std::chrono::duration_cast<std::chrono::seconds>(
                              std::chrono::system_clock::now().time_since_epoch())
                              .count();
    fs::path mPath = mt::temp_path("_bw");
    BwtDir() { fs::create_directories(mPath / "a"), fs::create_directories(mPath / "b"); }
    ~BwtDir() {
        std::error_code ignored;
        fs::remove_all(mPath, ignored);
    }
    std::string A(const char* pName) const { return (mPath / "a" / pName).string(); }
    std::string B(const char* pName) const { return (mPath / "b" / pName).string(); }
    /// Every file of one directory is in the other with the same bytes, HDF5's
    /// modification times apart.
    void ExpectSame(const std::string& rWhat) const {
        std::size_t count[2] = {0, 0};
        for (const auto& r_entry : fs::directory_iterator(mPath / "a")) {
            ++count[0];
            const fs::path twin = mPath / "b" / r_entry.path().filename();
            ASSERT_TRUE(fs::exists(twin)) << rWhat << ": " << twin;
            const std::string a = bwt_bytes(r_entry.path().string());
            const std::string b = bwt_bytes(twin.string());
            const bool hdf5 = a.compare(0, 4, "\x89HDF") == 0;
            EXPECT_TRUE(hdf5 ? bwt_same_but_times(a, b, mSince) : a == b)
                << rWhat << ": " << twin.filename();
        }
        for (const auto& r_entry : fs::directory_iterator(mPath / "b"))
            count[1] += r_entry.exists() ? 1 : 0;
        EXPECT_EQ(count[0], count[1]) << rWhat;
    }
};

std::vector<std::pair<std::string, Mesh>> bwt_meshes() {
    std::vector<std::pair<std::string, Mesh>> out;
    const auto add = [&](const char* pName, const BwtSpec& rSpec) {
        out.emplace_back(pName, bwt_mesh(rSpec));
    };
    add("one block", {.mPoints = 1000, .mBlocks = {{"tetra", 4000}}});
    add("mixed", {.mPoints = 500,
                  .mBlocks = {{"wedge15", 300}, {"line", 20}, {"triangle", 0}, {"quad", 77}}});
    add("plane, float32, int32", {.mPoints = 300,
                                  .mDim = 2,
                                  .mBlocks = {{"triangle", 500}},
                                  .mPointDtype = DType::Float32,
                                  .mConnDtype = DType::Int32});
    add("higher order", {.mPoints = 400, .mBlocks = {{"hexahedron20", 90}}, .mData = false});
    add("points alone", {.mPoints = 50, .mData = false});
    add("empty", {.mBlocks = {{"tetra", 0}}, .mData = false});
    // Several 1 MiB chunks, so the compressed paths meet every kind of cut.
    add("large", {.mPoints = 120000, .mBlocks = {{"tetra", 200000}, {"triangle", 90000}}});
    return out;
}

}  // namespace

TEST(BlockWriter, VtuIsTheWholeMeshWriters) {
    std::vector<mio::detail::VtkCodec> codecs{mio::detail::VtkCodec::None};
#ifdef MESHIOPLUSPLUS_HAS_ZLIB
    codecs.push_back(mio::detail::VtkCodec::Zlib);
#endif
    for (const auto& [name, mesh] : bwt_meshes())
        for (const auto codec : codecs) {
            const BwtDir dir;
            mio::write_vtu_appended(dir.A("m.vtu"), mesh, codec);
            for (const std::size_t rows : {std::size_t{977}, std::size_t{1} << 20}) {
                BlockWriterOptions options;
                options.mCodec = codec;
                bwt_stream(dir.B("m.vtu"), "vtu", mesh, rows, options);
                dir.ExpectSame(name + " by " + std::to_string(rows));
            }
        }
}

TEST(BlockWriter, XdmfBinaryIsTheWholeMeshWriters) {
    for (const auto& [name, mesh] : bwt_meshes()) {
        const BwtDir dir;
        mio::write_xdmf(dir.A("m.xdmf"), mesh, "Binary");
        BlockWriterOptions options;
        options.mDataFormat = "Binary";
        bwt_stream(dir.B("m.xdmf"), "", mesh, 611, options);
        // The document names its siblings by path.
        std::string doc = bwt_bytes(dir.B("m.xdmf"));
        const std::string from = (dir.mPath / "b").string(), to = (dir.mPath / "a").string();
        for (std::size_t at = 0; (at = doc.find(from, at)) != std::string::npos; at += to.size())
            doc.replace(at, from.size(), to);
        std::ofstream(dir.B("m.xdmf"), std::ios::binary) << doc;
        dir.ExpectSame(name);
    }
}

#ifdef MESHIOPLUSPLUS_HAS_HDF5
TEST(BlockWriter, VtkhdfIsTheWholeMeshWriters) {
    for (const auto& [name, mesh] : bwt_meshes())
        for (const int gzip : {-1, 4}) {
            const BwtDir dir;
            mio::write_vtkhdf(dir.A("m.vtkhdf"), mesh, gzip);
            for (const std::size_t rows : {std::size_t{977}, std::size_t{1} << 20}) {
                BlockWriterOptions options;
                if (gzip != 4)
                    options.mGzipLevel = gzip;  // 4 is the default
                bwt_stream(dir.B("m.vtkhdf"), "vtkhdf", mesh, rows, options);
                dir.ExpectSame(name + " gzip " + std::to_string(gzip) + " by " +
                               std::to_string(rows));
            }
        }
}

TEST(BlockWriter, XdmfHdfIsTheWholeMeshWriters) {
    for (const auto& [name, mesh] : bwt_meshes())
        for (const int gzip : {-1, 6}) {
            const BwtDir dir;
            mio::write_xdmf(dir.A("m.xdmf"), mesh, "HDF", gzip);
            BlockWriterOptions options;
            options.mGzipLevel = gzip;
            bwt_stream(dir.B("m.xdmf"), "xdmf", mesh, 40961, options);
            dir.ExpectSame(name + " gzip " + std::to_string(gzip));
        }
}
#endif

#ifdef MESHIOPLUSPLUS_HAS_NETCDF
TEST(BlockWriter, ExodusReadsAsTheWholeMeshWriters) {
    for (const auto& [name, mesh] : bwt_meshes()) {
        const BwtDir dir;
        mio::write_exodus(dir.A("m.e"), mesh);
        bwt_stream(dir.B("m.e"), "", mesh, 9973);
        std::uint64_t digest[2];
        for (int k = 0; k < 2; ++k) {
            mio::bench::MeshDigest d;
            d.Of(mio::read_exodus(k == 0 ? dir.A("m.e") : dir.B("m.e")));
            digest[k] = d.Value();
        }
        EXPECT_EQ(digest[0], digest[1]) << name;
    }
}
#endif

TEST(BlockWriter, AsksForTheRowsInOrderAndTakesNoOthers) {
    const Mesh mesh = bwt_mesh({.mPoints = 40, .mBlocks = {{"tetra", 30}, {"line", 8}}});
    const BwtDir dir;
    const std::string path = dir.B("m.vtu");
    BlockWriter w(path, "", bwt_header(mesh));
    const auto refuses = [&](const std::string& rNeedle, const std::function<void()>& rCall) {
        try {
            rCall();
            ADD_FAILURE() << "accepted: " << rNeedle;
        } catch (const mio::WriteError& rErr) {
            EXPECT_NE(std::string(rErr.what()).find(rNeedle), std::string::npos) << rErr.what();
        }
    };
    const NDArray& conn = mesh.Cells(0).Conn();
    refuses("the points come next, from row 0 of 40", [&] { w.WriteCells(0, conn); });
    refuses("the points stop at row 0 of 40", [&] { w.Finish(); });
    refuses("no cell block 2", [&] { w.WriteCells(2, conn); });
    refuses("no point_data 'q'", [&] { w.WritePointData("q", conn); });
    refuses("not (n, 3)", [&] { w.WritePoints(conn); });
    refuses("declared dtype",
            [&] { w.WritePoints(NDArray(DType::Float32, {std::size_t{2}, std::size_t{3}})); });
    refuses("41 rows of the points after 0 are more than the 40 declared",
            [&] { w.WritePoints(NDArray(DType::Float64, {std::size_t{41}, std::size_t{3}})); });
    // None of it touched the file: the right rows still make the right one.
    w.WritePoints(mesh.Points());
    w.WriteCells(0, conn);
    refuses("block 1 ('line') come next", [&] { w.WriteCells(0, conn); });
    w.WriteCells(1, mesh.Cells(1).Conn());
    for (const auto& name : mesh.PointDataNames())
        w.WritePointData(name, mesh.PointData(name));
    for (const auto& name : mesh.CellDataNames())
        for (std::size_t b = 0; b < 2; ++b)
            w.WriteCellData(name, b, mesh.CellData(name, b));
    refuses("every array is complete", [&] { w.WritePoints(mesh.Points()); });
    w.Finish();
    w.Finish();
    refuses("already finished", [&] { w.WritePoints(mesh.Points()); });
    mio::write_vtu_appended(dir.A("m.vtu"), mesh, mio::detail::VtkCodec::None);
    dir.ExpectSame("after the refusals");
}

TEST(BlockWriter, RefusesWhatItCannotStream) {
    const BwtDir dir;
    const auto refuses = [&](const std::string& rNeedle, const char* pName, BlockWriterHeader H,
                             const BlockWriterOptions& rOptions = {}) {
        try {
            BlockWriter w(dir.B(pName), "", std::move(H), rOptions);
            ADD_FAILURE() << "accepted: " << rNeedle;
        } catch (const mio::WriteError& rErr) {
            EXPECT_NE(std::string(rErr.what()).find(rNeedle), std::string::npos) << rErr.what();
        }
        EXPECT_TRUE(fs::is_empty(dir.mPath / "b")) << rNeedle;
    };
    refuses("cannot be written in slices", "m.stl", {});
    refuses("no fixed node count", "m.vtu", {.mBlocks = {{"polygon", 3}}});
    refuses("1 to 3 coordinates", "m.vtu", {.mPointDim = 4});
    refuses("float32 or float64", "m.vtu", {.mPointDtype = DType::Int32});
    refuses("integer dtype", "m.vtu", {.mBlocks = {{"line", 1, DType::Float32}}});
    refuses("declared twice", "m.vtu", {.mPointData = {{"u"}, {"u"}}});
    refuses("holds no value", "m.vtu", {.mPointData = {{"u", DType::Float64, {0}}}});
    refuses("without a cell block", "m.vtu", {.mCellData = {{"p"}}});
    refuses("names point 9 of 4", "m.vtu",
            {.mNumPoints = 4,
             .mRegions = {mio::Region(
                 "r", mio::RegionKind::Point,
                 bwt_array<std::int64_t>(DType::Int64, {1}, [](std::size_t) { return 9; }))}});
    BlockWriterOptions gzip;
    gzip.mGzipLevel = 3;
    refuses("no gzip level", "m.vtu", {}, gzip);
    BlockWriterOptions format;
    format.mDataFormat = "XML";
    refuses("data format XML", "m.xdmf", {}, format);
    refuses("no heavy data format", "m.vtu", {}, format);
#ifdef MESHIOPLUSPLUS_HAS_HDF5
    BlockWriterOptions codec;
    codec.mCodec = mio::detail::VtkCodec::Zlib;
    refuses("no VTK block compression codec", "m.vtkhdf", {}, codec);
    refuses("cannot be an HDF5 dataset name", "m.vtkhdf", {.mPointData = {{"a/b"}}});
#endif
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
    refuses("element attribute", "m.e",
            {.mBlocks = {{"tetra", 1}}, .mCellData = {{"exodus:attr:thickness"}}});
#endif
}

// A writer dropped half way leaves nothing behind, whatever the format spools.
TEST(BlockWriter, AnUnfinishedFileIsRemoved) {
    const Mesh mesh = bwt_mesh({.mPoints = 40, .mBlocks = {{"tetra", 30}}});
    for (const char* p_name : {"m.vtu", "z.vtu", "m.xdmf", "b.xdmf", "m.vtkhdf", "m.e"}) {
        const BwtDir dir;
        BlockWriterOptions options;
        const std::string name = p_name;
#ifndef MESHIOPLUSPLUS_HAS_ZLIB
        if (name == "z.vtu")
            continue;
#endif
#ifndef MESHIOPLUSPLUS_HAS_HDF5
        if (name == "m.xdmf" || name == "m.vtkhdf")
            continue;
#endif
#ifndef MESHIOPLUSPLUS_HAS_NETCDF
        if (name == "m.e")
            continue;
#endif
        if (name == "z.vtu")
            options.mCodec = mio::detail::VtkCodec::Zlib;
        if (name == "b.xdmf")
            options.mDataFormat = "Binary";
        {
            BlockWriter w(dir.B(p_name), "", bwt_header(mesh), options);
            w.WritePoints(mesh.Points());
            BlockWriter moved = std::move(w);
            EXPECT_FALSE(fs::is_empty(dir.mPath / "b"));
        }
        EXPECT_TRUE(fs::is_empty(dir.mPath / "b")) << name;
    }
}
