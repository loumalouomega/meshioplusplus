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
// Unit tests for detail/integration_points.hpp's reference-frame helpers
// (roadmap 8.3): `reference_corner_coords`, `fit_reference_affine` and
// `resolve_ip_quadrature`'s handling of a format's own Gauss coordinates and of
// NaN-padded blocks of a mixed-type field, plus the native MED localisation
// round trip they serve.

// System includes
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/src/detail/abaqus_ip_rules.hpp"
#include "../../src/cpp/src/detail/integration_points.hpp"
#include "mesh_fixtures.hpp"
#include "meshioplusplus/operations/ip_ops.hpp"
#ifdef MESHIOPLUSPLUS_HAS_HDF5
#include "meshioplusplus/formats/med.hpp"
#endif

namespace mio = meshioplusplus;
namespace det = meshioplusplus::detail;

namespace {

using Pts = std::vector<std::array<double, 3>>;

mio::Mesh ip_mixed_mesh() {
    mio::Mesh m;
    m.AssignPoints(mt::points_from({{0, 0, 0},
                                    {1, 0, 0},
                                    {1, 1, 0},
                                    {0, 1, 0},
                                    {0, 0, 1},
                                    {1, 0, 1},
                                    {1, 1, 1},
                                    {0, 1, 1},
                                    {2, 0, 0},
                                    {3, 0, 0},
                                    {2, 1, 0},
                                    {2, 0, 1}}));
    m.AddCellBlock("hexahedron", mt::conn_from({{0, 1, 2, 3, 4, 5, 6, 7}}));
    m.AddCellBlock("tetra", mt::conn_from({{8, 9, 10, 11}}));
    mio::NDArray s(mio::DType::Float64, {m.NumPoints()});
    const mio::NDArray& x = m.Points();
    for (std::size_t i = 0; i < m.NumPoints(); ++i)
        s.As<double>()[i] = mio::detail::read_double(x, i * 3) +
                            10.0 * mio::detail::read_double(x, i * 3 + 1) +
                            100.0 * mio::detail::read_double(x, i * 3 + 2);
    m.AddPointData("S", std::move(s));
    return m;
}

}  // namespace

TEST(IntegrationPoints, ReferenceCornersAreMeshioUnitFrame) {
    Pts c;
    int dim = 0;
    ASSERT_TRUE(det::reference_corner_coords(mio::CellType::Hexahedron20, c, dim));
    EXPECT_EQ(dim, 3);
    ASSERT_EQ(c.size(), 8u);
    EXPECT_EQ(c[6], (std::array<double, 3>{1.0, 1.0, 1.0}));
    ASSERT_TRUE(det::reference_corner_coords(mio::CellType::Pyramid, c, dim));
    ASSERT_EQ(c.size(), 5u);
    EXPECT_EQ(c[4], (std::array<double, 3>{0.0, 0.0, 1.0}));
    ASSERT_TRUE(det::reference_corner_coords(mio::CellType::Triangle6, c, dim));
    EXPECT_EQ(dim, 2);
    EXPECT_EQ(c.size(), 3u);
    EXPECT_FALSE(det::reference_corner_coords(mio::CellType::Polygon, c, dim));
}

TEST(IntegrationPoints, AffineFitBetweenReferenceFrames) {
    Pts unit, cube;
    int dim = 0;
    ASSERT_TRUE(det::reference_corner_coords(mio::CellType::Hexahedron, unit, dim));
    for (const auto& p : unit)
        cube.push_back({2.0 * p[0] - 1.0, 2.0 * p[1] - 1.0, 2.0 * p[2] - 1.0});
    det::ReferenceAffine map;
    ASSERT_TRUE(det::fit_reference_affine(unit, cube, 3, map));
    EXPECT_NEAR(map.mDetAbs, 8.0, 1e-12);
    const auto mid = map.Apply({0.5, 0.5, 0.5});
    for (double v : mid)
        EXPECT_NEAR(v, 0.0, 1e-12);
    // A permuted, flipped tetrahedron (MED's) is still an affine image.
    const Pts tet{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    const Pts med_tet{{0, 1, 0}, {0, 0, 1}, {0, 0, 0}, {1, 0, 0}};
    ASSERT_TRUE(det::fit_reference_affine(tet, med_tet, 3, map));
    EXPECT_NEAR(map.mDetAbs, 1.0, 1e-12);
    // A warped cube is not.
    cube[6] = {1.5, 1.0, 1.0};
    EXPECT_FALSE(det::fit_reference_affine(unit, cube, 3, map));
    // Too few nodes to fix the map.
    EXPECT_FALSE(det::fit_reference_affine(Pts(tet.begin(), tet.begin() + 3),
                                           Pts(med_tet.begin(), med_tet.begin() + 3), 3, map));
}

TEST(IntegrationPoints, OwnCoordinatesWinAndPaddedBlocksResolve) {
    mio::Mesh m = ip_mixed_mesh();
    // A hexahedron+tetra field padded to the hexahedron's 8 points of order 2.
    det::set_ip_layout(m, "S", 8, 2, 2);
    det::IpLayout layout = det::get_ip_layout(m, "S");
    ASSERT_TRUE(layout.mValid);
    mio::detail::QuadratureRule rule;
    ASSERT_TRUE(det::resolve_ip_quadrature(m, "S", mio::CellType::Hexahedron, layout, rule));
    EXPECT_EQ(rule.mPoints.size(), 8u);
    // The tetra block is padded: the order-2 tetra rule has 4 of the 8 points.
    ASSERT_TRUE(det::resolve_ip_quadrature(m, "S", mio::CellType::Tetra, layout, rule));
    EXPECT_EQ(rule.mPoints.size(), 4u);
    // A type's own (padded) coordinates win over the layout's order.
    const Pts own{{0.25, 0.25, 0.25}, {0.5, 0.25, 0.25}};
    det::set_ip_rule(m, "S", "tetra", own, {1.0 / 12.0, 1.0 / 12.0}, 3);
    ASSERT_TRUE(det::resolve_ip_quadrature(m, "S", mio::CellType::Tetra, layout, rule));
    ASSERT_EQ(rule.mPoints.size(), 2u);
    EXPECT_EQ(rule.mPoints[1], own[1]);
    EXPECT_DOUBLE_EQ(rule.mWeights[0], 1.0 / 12.0);
}

TEST(IntegrationPoints, AbaqusRulesFollowTheElementLibrary) {
    mio::detail::QuadratureRule rule;
    int dim = 0;
    const auto size = [&](const char* pName, mio::CellType Type) -> int {
        return det::abaqus_ip_rule(pName, Type, rule, dim) ? static_cast<int>(rule.mPoints.size())
                                                           : -1;
    };
    EXPECT_EQ(size("C3D8", mio::CellType::Hexahedron), 8);
    EXPECT_EQ(size("C3D8IH", mio::CellType::Hexahedron), 8);
    EXPECT_EQ(size("C3D8R", mio::CellType::Hexahedron), 1);
    EXPECT_EQ(size("C3D20", mio::CellType::Hexahedron20), 27);
    EXPECT_EQ(size("C3D20R", mio::CellType::Hexahedron20), 8);
    EXPECT_EQ(size("C3D4", mio::CellType::Tetra), 1);
    EXPECT_EQ(size("CPE8R", mio::CellType::Quad8), 4);
    EXPECT_EQ(size("CPS3", mio::CellType::Triangle), 1);
    EXPECT_EQ(size("C3D10", mio::CellType::Tetra10), -1);
    EXPECT_EQ(size("C3D8T", mio::CellType::Hexahedron), -1);
    EXPECT_EQ(size("S4R", mio::CellType::Quad), -1);
    EXPECT_EQ(size("CPS4", mio::CellType::Hexahedron), -1);
    // C3D8: 2x2x2, the first isoparametric coordinate fastest.
    ASSERT_EQ(size("C3D8", mio::CellType::Hexahedron), 8);
    const double lo = rule.mPoints[0][0], hi = rule.mPoints[1][0];
    EXPECT_NEAR(lo, 0.5 - 0.5 / std::sqrt(3.0), 1e-15);
    EXPECT_EQ(rule.mPoints[2], (std::array<double, 3>{lo, hi, lo}));
    EXPECT_EQ(rule.mPoints[4], (std::array<double, 3>{lo, lo, hi}));
    double total = 0.0;
    for (double w : rule.mWeights)
        total += w;
    EXPECT_NEAR(total, 1.0, 1e-15);
}

TEST(IntegrationPoints, MixedTypeFieldExtrapolatesPerBlock) {
    const mio::Mesh m = ip_mixed_mesh();
    mio::PointsToIpOptions to_ip;
    to_ip.mRuleId = 2;
    to_ip.mDropSource = true;
    const mio::Mesh ip = mio::points_to_ip(m, to_ip).mMesh;
    const mio::Mesh back = mio::ip_to_points(ip).mMesh;
    ASSERT_TRUE(back.HasPointData("S"));
    for (std::size_t i = 0; i < m.NumPoints(); ++i)
        EXPECT_NEAR(mio::detail::read_double(back.PointData("S"), i),
                    mio::detail::read_double(m.PointData("S"), i), 1e-12);
}

#ifdef MESHIOPLUSPLUS_HAS_HDF5
TEST(IntegrationPoints, MedLocalisationsRoundTrip) {
    const mio::Mesh m = ip_mixed_mesh();
    mio::PointsToIpOptions to_ip;
    to_ip.mRuleId = 2;
    to_ip.mDropSource = true;
    const mio::Mesh ip = mio::points_to_ip(m, to_ip).mMesh;
    const std::string path = mt::temp_path(".med");
    mio::write_med(path, ip, mio::MedInfo{});
    mio::MedInfo info;
    const mio::Mesh read = mio::read_med(path, info);
    EXPECT_TRUE(read.HasFieldData(det::ip_coords_key("S", "hexahedron")));
    EXPECT_TRUE(read.HasFieldData(det::ip_coords_key("S", "tetra")));
    const mio::Mesh back = mio::ip_to_points(read).mMesh;
    ASSERT_TRUE(back.HasPointData("S"));
    for (std::size_t i = 0; i < m.NumPoints(); ++i)
        EXPECT_NEAR(mio::detail::read_double(back.PointData("S"), i),
                    mio::detail::read_double(m.PointData("S"), i), 1e-12);
    std::error_code ec;
    std::filesystem::remove(path, ec);
}
#endif
