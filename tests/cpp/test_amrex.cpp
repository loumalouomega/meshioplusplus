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
// AMReX plotfiles. tests/python/test_amrex.py has the comparison with AMReX's values.

// System includes
#include <filesystem>
#include <fstream>
#include <string>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/amrex.hpp"
#include "meshioplusplus/operations/voxelize.hpp"
#include "meshioplusplus/operations/sniff.hpp"

namespace {

namespace fs = std::filesystem;

// 2 x 2 x 2 cells of size 1 with a level of 2 x 2 x 2 cells of size 1/2 in the last one,
// each with its own nodes.
meshioplusplus::Mesh amrex_two_levels() {
    using namespace meshioplusplus;
    const Mesh coarse = grid({2, 2, 2}, {0, 0, 0}, {1, 1, 1}, 1000);
    const Mesh fine = grid({2, 2, 2}, {1, 1, 1}, {0.5, 0.5, 0.5}, 1000);
    Mesh out;
    NDArray points(DType::Float64, {54, 3});
    NDArray value(DType::Float64, {54});
    for (std::size_t i = 0; i < 81; ++i) {
        points.As<double>()[i] = coarse.Points().As<double>()[i];
        points.As<double>()[81 + i] = fine.Points().As<double>()[i];
    }
    for (std::size_t p = 0; p < 54; ++p)
        value.As<double>()[p] = 0.1 * static_cast<double>(p);
    out.AssignPoints(std::move(points));
    std::vector<NDArray> data;
    for (std::int64_t lv = 0; lv < 2; ++lv) {
        const Mesh& r_from = lv == 0 ? coarse : fine;
        NDArray conn(DType::Int64, {8, 8});
        const NDArray& r_conn = r_from.Cells(0).Conn();
        for (std::size_t i = 0; i < 64; ++i)
            conn.As<std::int64_t>()[i] = r_conn.As<std::int64_t>()[i] + (27 * lv);
        out.AddCellBlock("hexahedron", std::move(conn));
        NDArray v(DType::Float64, {8, 3});
        for (std::size_t i = 0; i < 24; ++i)
            v.As<double>()[i] = static_cast<double>(i) + (100.0 * static_cast<double>(lv));
        data.push_back(std::move(v));
    }
    out.AddCellData("v", std::move(data));
    out.AddPointData("q", std::move(value));
    NDArray time(DType::Float64, {1});
    time.As<double>()[0] = 1.5;
    out.AddFieldData("meshio:time", std::move(time));
    return out;
}

struct AmrexTempDir {
    fs::path mPath = mt::temp_path("_plt");
    ~AmrexTempDir() {
        std::error_code ec;
        fs::remove_all(mPath, ec);
    }
};

}  // namespace

TEST(Amrex, TwoLevelsRoundTrip) {
    using namespace meshioplusplus;
    const Mesh mesh = amrex_two_levels();
    const AmrexTempDir dir;
    write_amrex(dir.mPath.string(), mesh);
    EXPECT_EQ(sniff_format(dir.mPath.string()), "amrex");
    const Mesh back = read_amrex((dir.mPath / "Header").string());
    ASSERT_EQ(back.NumPoints(), 54u);
    ASSERT_EQ(back.NumCellBlocks(), 2u);
    for (std::size_t i = 0; i < 162; ++i)
        EXPECT_DOUBLE_EQ(back.Points().As<double>()[i], mesh.Points().As<double>()[i]);
    for (std::size_t b = 0; b < 2; ++b) {
        for (std::size_t i = 0; i < 64; ++i)
            EXPECT_EQ(back.Cells(b).Conn().As<std::int64_t>()[i],
                      mesh.Cells(b).Conn().As<std::int64_t>()[i]);
        ASSERT_EQ(back.CellData("v", b).Size(), 24u);
        for (std::size_t i = 0; i < 24; ++i)
            EXPECT_EQ(back.CellData("v", b).As<double>()[i], mesh.CellData("v", b).As<double>()[i]);
    }
    for (std::size_t p = 0; p < 54; ++p)
        EXPECT_EQ(back.PointData("q").As<double>()[p], mesh.PointData("q").As<double>()[p]);
    const std::uint8_t* p_blanked = back.CellData("vtkhdf:amr:blanked", 0).As<std::uint8_t>();
    for (std::size_t c = 0; c < 8; ++c)
        EXPECT_EQ(p_blanked[c], c == 7 ? 1 : 0);
    EXPECT_EQ(back.FieldData("meshio:time").As<double>()[0], 1.5);
}

TEST(Amrex, MetadataAndNarrowedReads) {
    using namespace meshioplusplus;
    const AmrexTempDir dir;
    write_amrex(dir.mPath.string(), amrex_two_levels());
    const MeshMetadata meta = read_amrex_metadata(dir.mPath.string(), {});
    EXPECT_EQ(meta.mNumPoints, 54u);
    ASSERT_EQ(meta.mCellBlocks.size(), 2u);
    EXPECT_EQ(meta.mCellBlocks[1].mNumCells, 8u);
    EXPECT_EQ(meta.mPointDataNames, std::vector<std::string>{"q"});
    EXPECT_EQ(meta.mTimeValues, std::vector<double>{1.5});
    ReadOptions only;
    only.mPointsOnly = true;
    const Mesh bare = read_amrex(dir.mPath.string(), only);
    EXPECT_EQ(bare.NumPoints(), 54u);
    EXPECT_TRUE(bare.CellDataNames().empty());
    ReadOptions some;
    some.mDataArrays = std::vector<std::string>{"v"};
    const Mesh mesh = read_amrex(dir.mPath.string(), some);
    EXPECT_TRUE(mesh.HasCellData("v"));
    EXPECT_FALSE(mesh.HasPointData("q"));
    EXPECT_FALSE(mesh.HasCellData("vtkhdf:amr:level"));
}

TEST(Amrex, RefusesWhatIsNoPlotfile) {
    using namespace meshioplusplus;
    const AmrexTempDir dir;
    EXPECT_THROW(read_amrex(dir.mPath.string()), ReadError);
    EXPECT_THROW(write_amrex(dir.mPath.string(), mt::tet_mesh()), WriteError);
    write_amrex(dir.mPath.string(), amrex_two_levels());
    // A box of more cells than the files can hold is found before it is made.
    const fs::path cells = dir.mPath / "Level_0" / "Cell_H";
    std::string text;
    {
        auto in = detail::make_classic_ifstream(cells, std::ios::binary);
        text.assign(std::istreambuf_iterator<char>(in), {});
    }
    const std::string box = "((0,0,0) (1,1,1)";
    ASSERT_NE(text.find(box), std::string::npos);
    text.replace(text.find(box), box.size(), "((0,0,0) (2000000,2000000,1)");
    auto out = detail::make_classic_ofstream(cells, std::ios::binary);
    out << text;
    out.close();
    EXPECT_THROW(read_amrex(dir.mPath.string()), ReadError);
}
