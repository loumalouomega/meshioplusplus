//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE

#ifdef MESHIOPLUSPLUS_HAS_HDF5

#include <gtest/gtest.h>

#include <cstdio>
#include <string>

#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/pyfr.hpp"
#include "meshioplusplus/region.hpp"

TEST(Pyfr, MeshAndSideRegionsRoundTrip) {
    using namespace meshioplusplus;
    Mesh m = mt::tet_mesh();
    Region bc;
    bc.mName = "wall";
    bc.mKind = RegionKind::Side;
    bc.mEntries = NDArray(DType::Int64, {1, 2});
    bc.mEntries.As<std::int64_t>()[0] = 0;
    bc.mEntries.As<std::int64_t>()[1] = 2;
    m.AddRegion(std::move(bc));

    const std::string p = mt::temp_path("_pyfr_tet.pyfrm");
    write_pyfr(p, m);
    const Mesh back = read_pyfr(p);
    ASSERT_EQ(back.NumPoints(), m.NumPoints());
    ASSERT_EQ(back.NumCellBlocks(), 1u);
    EXPECT_EQ(std::string(back.Cells(0).Type()), "tetra");
    ASSERT_EQ(back.NumRegions(), 1u);
    EXPECT_EQ(back.Region(0).mName, "wall");
    EXPECT_EQ(back.Region(0).mKind, RegionKind::Side);
    EXPECT_EQ(back.Region(0).mEntries.As<std::int64_t>()[0], 0);
    EXPECT_EQ(back.Region(0).mEntries.As<std::int64_t>()[1], 2);
    std::remove(p.c_str());
}

#endif  // MESHIOPLUSPLUS_HAS_HDF5
