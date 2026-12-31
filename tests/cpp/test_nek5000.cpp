//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE

#include <gtest/gtest.h>

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/nek5000.hpp"
#include "meshioplusplus/read_options.hpp"
#include "meshioplusplus/region.hpp"

TEST(Nek5000, Re2HexAndSideRegionsRoundTrip) {
    using namespace meshioplusplus;
    Mesh m;
    NDArray pts(DType::Float64, {8, 3});
    const double xyz[] = {0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1};
    std::copy(std::begin(xyz), std::end(xyz), pts.As<double>());
    m.AssignPoints(std::move(pts));
    NDArray hex(DType::Int64, {1, 8});
    for (std::int64_t k = 0; k < 8; ++k)
        hex.As<std::int64_t>()[k] = k;
    m.AddCellBlock("hexahedron", std::move(hex));

    Region bc;
    bc.mName = "W";
    bc.mKind = RegionKind::Side;
    bc.mEntries = NDArray(DType::Int64, {1, 2});
    bc.mEntries.As<std::int64_t>()[0] = 0;
    bc.mEntries.As<std::int64_t>()[1] = 4;
    m.AddRegion(std::move(bc));

    const std::string p = mt::temp_path("_nek_box.re2");
    write_nek5000(p, m);
    const Mesh back = read_nek5000(p);
    ASSERT_EQ(back.NumPoints(), 8u);
    ASSERT_EQ(back.NumCellBlocks(), 1u);
    EXPECT_EQ(std::string(back.Cells(0).Type()), "hexahedron");
    ASSERT_EQ(back.NumRegions(), 1u);
    // Nek's fifth side is z-, as meshio++'s fourth from 0 is.
    EXPECT_EQ(back.Region(0).mName, "W");
    EXPECT_EQ(back.Region(0).mKind, RegionKind::Side);
    EXPECT_EQ(back.Region(0).mEntries.As<std::int64_t>()[0], 0);
    EXPECT_EQ(back.Region(0).mEntries.As<std::int64_t>()[1], 4);
    std::remove(p.c_str());
}

namespace {

// Unit squares along x, the elements `rIds` of a run, 4 x 4 points each.
void nkt_field_file(const std::string& rPath, const std::vector<std::int32_t>& rIds, int Total,
                    int Files, int Rank, const std::string& rCode, double Time) {
    std::string head = "#std 4 4 4 1 " + std::to_string(rIds.size()) + " " + std::to_string(Total) +
                       " " + std::to_string(Time) + " 3 " + std::to_string(Rank) + " " +
                       std::to_string(Files) + " " + rCode;
    head.resize(132, ' ');
    auto out = meshioplusplus::detail::make_classic_ofstream(rPath, std::ios::binary);
    const auto put = [&](const auto& rValue) {
        out.write(reinterpret_cast<const char*>(&rValue), sizeof(rValue));
    };
    out.write(head.data(), 132);
    put(6.54321F);
    for (const std::int32_t id : rIds)
        put(id);
    for (const char field : rCode)
        for (const std::int32_t id : rIds)
            for (int c = 0; c < (field == 'X' ? 2 : 1); ++c)
                for (int k = 0; k < 16; ++k) {
                    const float x = static_cast<float>(id - 1) + static_cast<float>(k % 4) / 3.0F;
                    const float y = static_cast<float>(k / 4) / 3.0F;
                    put(c == 1 ? y : field == 'X' ? x : x + 10.0F * y);
                }
}

}  // namespace

TEST(Nek5000, AStepInTwoFilesWithoutCoordinates) {
    using namespace meshioplusplus;
    const std::string stem = mt::temp_path("_nek_run");
    nkt_field_file(stem + "0.f00001", {3, 1}, 3, 2, 0, "XP", 1.0);
    nkt_field_file(stem + "1.f00001", {2}, 3, 2, 1, "XP", 1.0);
    nkt_field_file(stem + "0.f00002", {1, 2}, 3, 2, 0, "P", 2.0);
    nkt_field_file(stem + "1.f00002", {3}, 3, 2, 1, "P", 2.0);
    const Mesh mesh = read_nek5000(stem + "1.f00002");
    ASSERT_EQ(mesh.NumPoints(), 48u);
    EXPECT_EQ(std::string(mesh.Cells(0).Type()), "VTK_LAGRANGE_QUADRILATERAL");
    EXPECT_EQ(mesh.FieldData("meshio:time").As<double>()[0], 2.0);
    const double* p = mesh.Points().As<double>();
    const double* v = mesh.PointData("pressure").As<double>();
    for (std::size_t i = 0; i < 48; ++i)
        EXPECT_NEAR(v[i], p[3 * i] + 10 * p[3 * i + 1], 1e-5) << i;
    for (std::size_t e = 0; e < 3; ++e)  // by their number, from the corner x-, y-
        EXPECT_EQ(p[48 * e], static_cast<double>(e));

    {
        auto out = detail::make_classic_ofstream(stem + ".nek5000");
        const std::size_t cut = stem.find_last_of("/\\");
        out << "filetemplate: " << stem.substr(cut + 1)
            << "%01d.f%05d\nfirsttimestep: 1\nnumtimesteps: 2\n";
    }
    EXPECT_EQ(read_nek5000_time_values(stem + ".nek5000"), (std::vector<double>{1.0, 2.0}));
    ReadOptions options;
    options.mTimeStep = -1;
    options.mPointsOnly = true;
    const Mesh last = read_nek5000(stem + ".nek5000", options);
    EXPECT_EQ(last.FieldData("meshio:time").As<double>()[0], 2.0);
    EXPECT_FALSE(last.HasPointData("pressure"));
    options.mTimeStep = 2;
    EXPECT_THROW(read_nek5000(stem + ".nek5000", options), ReadError);

    std::remove((stem + "1.f00001").c_str());
    EXPECT_THROW(read_nek5000(stem + "0.f00002"), ReadError);
    for (const char* tail : {"0.f00001", "0.f00002", "1.f00002", ".nek5000"})
        std::remove((stem + tail).c_str());
}
