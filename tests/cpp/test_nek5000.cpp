//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE

#include <gtest/gtest.h>

#include <cstdio>
#include <string>

#include "mesh_fixtures.hpp"
#include "meshioplusplus/formats/nek5000.hpp"
#include "meshioplusplus/region.hpp"

TEST(Nek5000, Re2HexAndSideRegionsRoundTrip) {
    using namespace meshioplusplus;
    Mesh m;
    NDArray pts(DType::Float64, {8, 3});
    const double xyz[] = {0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0,
                          0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1};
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
    EXPECT_EQ(back.Region(0).mName, "W");
    EXPECT_EQ(back.Region(0).mKind, RegionKind::Side);
    EXPECT_EQ(back.Region(0).mEntries.As<std::int64_t>()[0], 0);
    EXPECT_EQ(back.Region(0).mEntries.As<std::int64_t>()[1], 4);
    std::remove(p.c_str());
}
