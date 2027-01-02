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
// LAS point clouds (roadmap 2.4.6.1): written and read back.

#include <cstdio>
#include <string>

#include <gtest/gtest.h>

#include "../../src/cpp/src/detail/little_endian.hpp"
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/las.hpp"

TEST(Las, PointsAndFieldsRoundTrip) {
    auto mesh = mt::tri_mesh();
    std::vector<double> cls(mesh.NumPoints());
    for (std::size_t k = 0; k < cls.size(); ++k)
        cls[k] = static_cast<double>(k + 2);
    mesh.AddPointData("classification", mt::data_array(cls));
    const std::string p = mt::temp_path("_cloud.las");
    meshioplusplus::write_las(p, mesh);
    const auto back = meshioplusplus::read_las(p);
    ASSERT_EQ(back.NumPoints(), mesh.NumPoints());
    EXPECT_EQ(std::string(back.Cells(0).Type()), "vertex");
    for (std::size_t k = 0; k < mesh.NumPoints() * 3; ++k)
        EXPECT_NEAR(meshioplusplus::detail::read_double(back.Points(), k),
                    meshioplusplus::detail::read_double(mesh.Points(), k), 1e-3);
    EXPECT_EQ(meshioplusplus::detail::read_int(back.PointData("classification"), 1), 3);
    meshioplusplus::LasReadOptions every;
    every.mEvery = 2;
    EXPECT_EQ(meshioplusplus::read_las(p, {}, every).NumPoints(), (mesh.NumPoints() + 1) / 2);
    std::remove(p.c_str());
}

TEST(Las, ExtendedVlrsRoundTrip) {
    auto mesh = mt::tri_mesh();
    const std::string wkt = "GEOGCS[\"WGS 84\"]";
    const std::uint64_t body_len = wkt.size() + 1;
    std::string evlr;
    evlr.append(2, '\0');
    std::string user = "LASF_Projection";
    user.resize(16, '\0');
    evlr += user;
    const std::uint16_t rec_id = 2112;
    meshioplusplus::detail::append_le(evlr, rec_id);
    meshioplusplus::detail::append_le(evlr, body_len);
    std::string desc = "OGC WKT EVLR";
    desc.resize(32, '\0');
    evlr += desc;
    evlr += wkt;
    evlr += '\0';

    meshioplusplus::NDArray ev_arr(meshioplusplus::DType::UInt8, {evlr.size()});
    std::memcpy(ev_arr.Data(), evlr.data(), evlr.size());
    mesh.AddFieldData("las:evlrs", std::move(ev_arr));

    const std::string p = mt::temp_path("_evlr.las");
    meshioplusplus::write_las(p, mesh);
    const auto back = meshioplusplus::read_las(p);
    ASSERT_TRUE(back.HasFieldData("las:evlrs"));
    const auto& got = back.FieldData("las:evlrs");
    ASSERT_EQ(got.Size(), evlr.size());
    // Through the element accessor: NATIVE holds uint8 arrays widened to int64.
    for (std::size_t k = 0; k < evlr.size(); ++k)
        ASSERT_EQ(meshioplusplus::detail::read_int(got, k), static_cast<unsigned char>(evlr[k]))
            << k;
    ASSERT_TRUE(back.HasFieldData("meshio:crs"));
    const auto& crs = back.FieldData("meshio:crs");
    std::string crs_text;
    for (std::size_t k = 0; k < crs.Size(); ++k)
        crs_text += static_cast<char>(meshioplusplus::detail::read_int(crs, k));
    EXPECT_EQ(crs_text, wkt);
    std::remove(p.c_str());
}
