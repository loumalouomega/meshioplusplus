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
// UGRID NetCDF (roadmap 2.4.3.2): a mixed mesh written and read back.

#ifdef MESHIOPLUSPLUS_HAS_NETCDF

#include <cstdio>
#include <string>

#include <gtest/gtest.h>

#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/ugrid_nc.hpp"

TEST(UgridNc, AMixedMeshRoundTrips) {
    using namespace meshioplusplus;
    Mesh m;
    NDArray pts(DType::Float64, {5, 3});
    const double xyz[] = {0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 2, 0.5, 0};
    std::copy(std::begin(xyz), std::end(xyz), pts.As<double>());
    m.AssignPoints(std::move(pts));
    NDArray tri(DType::Int64, {1, 3});
    const std::int64_t t[] = {1, 4, 2};
    std::copy(std::begin(t), std::end(t), tri.As<std::int64_t>());
    m.AddCellBlock("triangle", std::move(tri));
    NDArray quad(DType::Int64, {1, 4});
    for (std::int64_t k = 0; k < 4; ++k)
        quad.As<std::int64_t>()[k] = k;
    m.AddCellBlock("quad", std::move(quad));
    m.AddPointData("h", mt::data_array({0, 1, 2, 3, 4}));
    m.AddCellData("c", {mt::data_array({1}), mt::data_array({2})});

    const std::string p = mt::temp_path("_ugrid.nc");
    write_ugrid_nc(p, m);
    const Mesh back = read_ugrid_nc(p);
    ASSERT_EQ(back.NumPoints(), 5u);
    ASSERT_EQ(back.NumCellBlocks(), 2u);
    EXPECT_EQ(std::string(back.Cells(0).Type()), "triangle");
    EXPECT_EQ(std::string(back.Cells(1).Type()), "quad");
    EXPECT_DOUBLE_EQ(detail::read_double(back.PointData("h"), 4), 4.0);
    EXPECT_DOUBLE_EQ(detail::read_double(back.CellData("c", 1), 0), 2.0);
    EXPECT_TRUE(read_ugrid_nc_metadata(p, {}).mTimeValues.empty());
    std::remove(p.c_str());
}

TEST(UgridNc, ADataArrayOfTheWrongLengthIsRefused) {
    using namespace meshioplusplus;
    const std::string p = mt::temp_path("_ugrid_short.nc");
    Mesh m = mt::tet_mesh();  // two tetrahedra
    m.AddCellData("v", {mt::data_array({3.5})});
    EXPECT_THROW(write_ugrid_nc(p, m), WriteError);
    std::remove(p.c_str());
}

TEST(UgridNc, VolumeRoundTripAndSeriesWriter) {
    using namespace meshioplusplus;
    const std::string p = mt::temp_path("_ugrid_tet.nc");
    Mesh m = mt::tet_mesh();
    m.AddCellData("v", {mt::data_array({3.5, 4.5})});
    write_ugrid_nc(p, m);
    const Mesh back = read_ugrid_nc(p);
    ASSERT_EQ(back.NumCellBlocks(), 1u);
    EXPECT_EQ(std::string(back.Cells(0).Type()), "tetra");
    EXPECT_DOUBLE_EQ(detail::read_double(back.CellData("v", 0), 0), 3.5);
    std::remove(p.c_str());

    const std::string sp = mt::temp_path("_ugrid_series.nc");
    {
        UgridNcSeriesWriter w(sp);
        w.WritePointsCells(m);
        for (int s = 0; s < 3; ++s) {
            Mesh step = mt::tet_mesh();
            step.AddPointData(
                "p", mt::data_array({double(s), double(s + 1), double(s + 2), double(s + 3)}));
            step.AddCellData("v", {mt::data_array({double(10 * s)})});
            w.WriteData(0.5 * s, step);
        }
        w.Close();
    }
    const auto times = read_ugrid_nc_metadata(sp, {}).mTimeValues;
    ASSERT_EQ(times.size(), 3u);
    EXPECT_DOUBLE_EQ(times[2], 1.0);
    ReadOptions ro;
    ro.mTimeStep = 2;
    const Mesh s2 = read_ugrid_nc(sp, ro);
    EXPECT_DOUBLE_EQ(detail::read_double(s2.PointData("p"), 0), 2.0);
    EXPECT_DOUBLE_EQ(detail::read_double(s2.CellData("v", 0), 0), 20.0);
    std::remove(sp.c_str());
}

TEST(UgridNc, UnsupportedCellTypeIsRefused) {
    using namespace meshioplusplus;
    const std::string p = mt::temp_path("_ugrid_vtx.nc");
    Mesh m;
    NDArray pts(DType::Float64, {1, 3});
    pts.As<double>()[0] = 0.0;
    pts.As<double>()[1] = 0.0;
    pts.As<double>()[2] = 0.0;
    m.AssignPoints(std::move(pts));
    NDArray vtx(DType::Int64, {1, 1});
    vtx.As<std::int64_t>()[0] = 0;
    m.AddCellBlock("vertex", std::move(vtx));
    EXPECT_THROW(write_ugrid_nc(p, m), WriteError);
    std::remove(p.c_str());
}

#endif  // MESHIOPLUSPLUS_HAS_NETCDF
