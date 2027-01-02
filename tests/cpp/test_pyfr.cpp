//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE

#ifdef MESHIOPLUSPLUS_HAS_HDF5

#include <gtest/gtest.h>

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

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
    bc.mEntries.As<std::int64_t>()[1] = 1;
    m.AddRegion(std::move(bc));

    const std::string p = mt::temp_path("_pyfr_tet.pyfrm");
    write_pyfr(p, m);
    const Mesh back = read_pyfr(p);
    ASSERT_EQ(back.NumPoints(), m.NumPoints());
    ASSERT_EQ(back.NumCellBlocks(), 1u);
    EXPECT_EQ(std::string(back.Cells(0).Type()), "tetra");
    // Every boundary side is of a boundary in PyFR: the others are "boundary".
    ASSERT_EQ(back.NumRegions(), 2u);
    EXPECT_EQ(back.Region(0).mName, "boundary");
    EXPECT_EQ(back.Region(1).mName, "wall");
    EXPECT_EQ(back.Region(1).mKind, RegionKind::Side);
    ASSERT_EQ(back.Region(1).mEntries.Size(), 2u);
    EXPECT_EQ(back.Region(1).mEntries.As<std::int64_t>()[0], 0);
    EXPECT_EQ(back.Region(1).mEntries.As<std::int64_t>()[1], 1);
    std::remove(p.c_str());
}

namespace {

// A curved second-order quadrilateral: the lower side bulges to y = -0.5.
meshioplusplus::Mesh pyfr_curved_quad() {
    using namespace meshioplusplus;
    Mesh m;
    const std::vector<double> xyz = {0, 0, 0, 2, 0, 0, 2, 2, 0, 0, 2, 0,    1, -0.5,
                                     0, 2, 1, 0, 1, 2, 0, 0, 1, 0, 1, 0.75, 0};
    NDArray points(DType::Float64, {9, 3});
    std::copy(xyz.begin(), xyz.end(), points.As<double>());
    m.AssignPoints(std::move(points));
    NDArray conn(DType::Int64, {1, 9});
    for (std::int64_t i = 0; i < 9; ++i)
        conn.As<std::int64_t>()[i] = i;
    m.AddCellBlock("quad9", std::move(conn));
    return m;
}

}  // namespace

TEST(Pyfr, ACurvedElementKeepsItsNodes) {
    using namespace meshioplusplus;
    const Mesh m = pyfr_curved_quad();
    const std::string p = mt::temp_path("_pyfr_quad9.pyfrm");
    write_pyfr(p, m);
    const Mesh back = read_pyfr(p);
    ASSERT_EQ(back.NumCellBlocks(), 1u);
    EXPECT_EQ(std::string(back.Cells(0).Type()), "quad9");
    ASSERT_EQ(back.NumPoints(), 9u);
    const std::int64_t* conn = back.Cells(0).Conn().As<std::int64_t>();
    for (std::size_t i = 0; i < 9; ++i)
        EXPECT_EQ(conn[i], static_cast<std::int64_t>(i));

    // With nodes of its own, the element is the same polynomial.
    PyfrReadOptions options;
    options.mDiscontinuous = true;
    const Mesh split = read_pyfr(p, options);
    ASSERT_EQ(split.NumPoints(), 9u);
    const double* x = split.Points().As<double>();
    EXPECT_NEAR(x[4 * 3], 1.0, 1e-14);
    EXPECT_NEAR(x[4 * 3 + 1], -0.5, 1e-14);
    std::remove(p.c_str());
}

TEST(Pyfr, RefusesWhatPyfrCannotHold) {
    using namespace meshioplusplus;
    Mesh m = pyfr_curved_quad();
    NDArray conn(DType::Int64, {1, 8});
    for (std::int64_t i = 0; i < 8; ++i)
        conn.As<std::int64_t>()[i] = i;
    m.AddCellBlock("quad8", std::move(conn));
    const std::string p = mt::temp_path("_pyfr_quad8.pyfrm");
    EXPECT_THROW(write_pyfr(p, m), WriteError);
    std::remove(p.c_str());
    EXPECT_THROW(read_pyfr(p), ReadError);
}

#endif  // MESHIOPLUSPLUS_HAS_HDF5
