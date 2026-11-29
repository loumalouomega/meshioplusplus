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

// The last pieces of roadmap §9: the SurfaceQuery handle (9.3.2), the mixed-green
// closure of hexahedra (9.6), the field-unit and CRS propagation of Selafin,
// CGNS and LAS (9.10), the compiled-in providers (9.1, 9.7.2, 9.10.2), and the
// C entry points over them.

#include <array>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/crs.hpp"
#include "meshioplusplus/formats/las.hpp"
#include "meshioplusplus/formats/selafin.hpp"
#include "meshioplusplus/operations/cast_rays.hpp"
#include "meshioplusplus/operations/check_conformity.hpp"
#include "meshioplusplus/operations/coordinates.hpp"
#include "meshioplusplus/operations/mass_properties.hpp"
#include "meshioplusplus/operations/mesh_boolean.hpp"
#include "meshioplusplus/operations/partition.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/refine.hpp"
#include "meshioplusplus/operations/surface_query.hpp"
#include "meshioplusplus/operations/units.hpp"
#include "meshioplusplus/providers.hpp"

using namespace meshioplusplus;

namespace {

std::vector<double> tier9_rays(std::size_t N, std::uint64_t Seed) {
    std::vector<double> out(3 * N);
    std::uint64_t s = Seed;
    for (double& r_v : out) {
        s = s * 6364136223846793005ULL + 1442695040888963407ULL;
        r_v = static_cast<double>(s >> 11) / 9007199254740992.0 - 0.5;
    }
    return out;
}

}  // namespace

TEST(Tier9, SurfaceQueryMatchesCastRaysBitForBit) {
    const Mesh sphere = icosa_sphere(1.0, 2);
    const std::vector<double> origins = tier9_rays(64, 1);
    std::vector<double> scaled = origins;
    for (double& r_v : scaled)
        r_v *= 0.2;
    const std::vector<double> dirs = tier9_rays(64, 2);
    const SurfaceQuery query(sphere);
    EXPECT_EQ(query.NumTriangles(), sphere.Cells(0).NumCells());
    for (const bool all : {false, true}) {
        CastRaysOptions options;
        options.mAllHits = all;
        const CastRaysResult a = cast_rays(sphere, scaled, dirs, options);
        const CastRaysResult b = query.CastRays(scaled, dirs, options);
        EXPECT_EQ(a.mHit, b.mHit);
        EXPECT_EQ(a.mCell, b.mCell);
        EXPECT_EQ(a.mRayOffset, b.mRayOffset);
        ASSERT_EQ(a.mDistance.size(), b.mDistance.size());
        for (std::size_t i = 0; i < a.mDistance.size(); ++i)
            EXPECT_EQ(a.mDistance[i], b.mDistance[i]);
    }
    const SurfaceClosestResult c = query.ClosestPoints({0.0, 0.0, 3.0});
    EXPECT_NEAR(c.mDistance[0], 2.0, 0.1);
    EXPECT_GE(c.mCell[0], 0);
    CastRaysOptions with_region;
    with_region.mRegion = "nope";
    EXPECT_THROW(query.CastRays(scaled, dirs, with_region), std::invalid_argument);
}

TEST(Tier9, HexahedronMixedGreenIsConformingAndKeepsTheVolume) {
    Mesh grid = box({{3, 3, 3}});
    while (grid.NumRegions() > 0)
        grid.RemoveRegion(0);
    for (const std::vector<std::int64_t>& cells :
         {std::vector<std::int64_t>{13}, std::vector<std::int64_t>{0, 4, 13}}) {
        RefineOptions options;
        options.mCells = cells;
        options.mClosure = RefineClosure::MixedGreen;
        const RefineResult r = refine(grid, options);
        bool pyramids = false;
        for (std::size_t b = 0; b < r.mMesh.NumCellBlocks(); ++b)
            pyramids = pyramids || r.mMesh.Cells(b).Type() == "pyramid";
        EXPECT_TRUE(pyramids);
        const ConformityResult c = check_conformity(r.mMesh);
        EXPECT_TRUE(c.mConforming);
        EXPECT_EQ(c.mNumHangingNodes, 0);
        EXPECT_NEAR(mass_properties(r.mMesh).mTotal.mMeasure, 1.0, 1e-12);
    }
}

TEST(Tier9, FieldUnitTextAndNames) {
    FieldUnit u;
    ASSERT_TRUE(field_unit_from_text(" KG/M3\0", u));
    EXPECT_EQ(u.mExponents[0], -3.0);
    EXPECT_EQ(u.mExponents[1], 1.0);
    EXPECT_FALSE(field_unit_from_text("furlong", u));
    EXPECT_EQ(field_unit_name(field_unit_from_name("MPa")), "MPa");
    FieldUnit odd;
    odd.mScale = 7.0;
    EXPECT_EQ(field_unit_name(odd), "");
}

TEST(Tier9, SelafinCarriesTheFieldUnit) {
    Mesh m;
    NDArray pts(DType::Float64, {3, 2});
    const double xy[6] = {0, 0, 1, 0, 0, 1};
    std::copy(xy, xy + 6, pts.As<double>());
    m.AssignPoints(std::move(pts));
    NDArray conn(DType::Int64, {1, 3});
    for (std::int64_t k = 0; k < 3; ++k)
        conn.As<std::int64_t>()[k] = k;
    m.AddCellBlock("triangle", std::move(conn));
    NDArray v(DType::Float64, {3});
    m.AddPointData("VELOCITY", std::move(v));
    set_field_unit(m, "VELOCITY", field_unit_from_name("m/s"));
    const std::string path = mt::temp_path("_units.slf");
    write_selafin(path, m);
    const Mesh back = read_selafin(path);
    FieldUnit u;
    ASSERT_TRUE(get_field_unit(back, "VELOCITY", u));
    EXPECT_EQ(field_unit_name(u), "m/s");
    std::remove(path.c_str());
}

TEST(Tier9, LasCarriesAWktCrs) {
    Mesh m;
    NDArray pts(DType::Float64, {2, 3});
    const double xyz[6] = {2.35, 48.85, 30.0, 2.36, 48.86, 31.0};
    std::copy(xyz, xyz + 6, pts.As<double>());
    m.AssignPoints(std::move(pts));
    const std::string wkt = "GEOGCRS[\"WGS 84\",ID[\"EPSG\",4326]]";
    detail::set_mesh_crs(m, wkt);
    const std::string path = mt::temp_path("_crs.las");
    write_las(path, m);
    EXPECT_EQ(detail::mesh_crs(read_las(path)), wkt);
    std::remove(path.c_str());
}

TEST(Tier9, CrsProviderReprojects) {
    if (!crs_provider())
        GTEST_SKIP() << "built without PROJ";
    Mesh m;
    NDArray pts(DType::Float64, {1, 3});
    const double xyz[3] = {0.0, 0.0, 0.0};
    std::copy(xyz, xyz + 3, pts.As<double>());
    m.AssignPoints(std::move(pts));
    detail::set_mesh_crs(m, "EPSG:4326");
    CoordinateOptions options;
    options.mSystem = CoordinateSystem::Crs;
    options.mTargetCrs = "EPSG:3857";
    const CoordinateResult r = convert_coordinates(m, options);
    EXPECT_NEAR(r.mMesh.Points().As<double>()[0], 0.0, 1e-6);
    EXPECT_EQ(detail::mesh_crs(r.mMesh), "EPSG:3857");
}

TEST(Tier9, CompiledInPartitionersPartition) {
    Mesh grid = box({{4, 4, 4}});
    while (grid.NumRegions() > 0)
        grid.RemoveRegion(0);
    for (const std::string& name : graph_partitioner_names()) {
        PartitionOptions options;
        options.mNParts = 4;
        options.mMethodName = name;
        const PartitionResult r = partition(grid, options);
        std::size_t cells = 0;
        for (const PartitionPiece& p : r.mPieces)
            cells += p.mMesh.Cells(0).NumCells();
        EXPECT_EQ(cells, 64u) << name;
    }
}

TEST(Tier9, ManifoldVolumeIdentities) {
    if (!has_boolean_provider())
        GTEST_SKIP() << "built without a boolean provider";
    const Mesh a = icosa_sphere(1.0, 3);
    const Mesh b = icosa_sphere(1.0, 3, {0.5, 0.0, 0.0});
    double vol[3];
    const BooleanOp ops[3] = {BooleanOp::Union, BooleanOp::Difference, BooleanOp::Intersection};
    for (int o = 0; o < 3; ++o) {
        MeshBooleanOptions options;
        options.mOp = ops[o];
        vol[o] = mass_properties(mesh_boolean(a, b, options).mMesh).mTotal.mMeasure;
    }
    const double va = mass_properties(a).mTotal.mMeasure;
    EXPECT_NEAR(vol[0], 2.0 * va - vol[2], 1e-9 * va);
    EXPECT_NEAR(vol[1], va - vol[2], 1e-9 * va);
}
