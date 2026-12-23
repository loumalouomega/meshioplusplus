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
// Tests for wrap.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "meshioplusplus/detail/surface_distance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/wrap.hpp"
#include "repair_fixtures.hpp"

namespace {

using meshioplusplus::DiagnoseSurface;
using meshioplusplus::Mesh;
using meshioplusplus::wrap;
using meshioplusplus::WrapOptions;
using meshioplusplus::WrapResult;
namespace rf = repair_fixtures;

DiagnoseSurface wrt_surface(const Mesh& rMesh) {
    return *meshioplusplus::diagnose(rMesh).mSurface;
}

WrapOptions wrt_cells(double Size) {
    WrapOptions o;
    o.mCellSize = Size;
    return o;
}

TEST(Wrap, SphereKeepsItsVolume) {
    const WrapResult r = wrap(mt::icosphere(3, 1.0), wrt_cells(0.04));
    const DiagnoseSurface s = wrt_surface(r.mMesh);
    EXPECT_TRUE(s.mIsWatertight);
    EXPECT_TRUE(s.mIsManifold);
    EXPECT_EQ(s.mEulerCharacteristic, 2);
    EXPECT_EQ(r.Count("num_components"), 1);
    EXPECT_GT(r.Count("num_projected"), 0);
    EXPECT_NEAR(s.mSignedVolume.value_or(0.0), 4.0 * std::numbers::pi / 3.0, 0.1);
}

TEST(Wrap, JoinsOverlappingBodies) {
    const WrapResult r = wrap(rf::t13_overlapping_cubes(), wrt_cells(0.03));
    const DiagnoseSurface s = wrt_surface(r.mMesh);
    EXPECT_TRUE(s.mIsWatertight);
    EXPECT_TRUE(s.mIsManifold);
    EXPECT_EQ(r.Count("num_components"), 1);
    EXPECT_GT(s.mSignedVolume.value_or(0.0), 1.0);
    EXPECT_LT(s.mSignedVolume.value_or(0.0), 2.0);
}

TEST(Wrap, SheetNeedsAnOffset) {
    rf::TriTable sheet;
    sheet.mPoints = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}};
    sheet.mTriangles = {{0, 1, 2}, {0, 2, 3}};
    const Mesh in = rf::to_mesh(sheet);
    const WrapResult none = wrap(in, wrt_cells(0.05));
    EXPECT_EQ(none.Count("num_faces"), 0);
    EXPECT_EQ(none.mWarnings.size(), 1u);
    WrapOptions o = wrt_cells(0.03);
    o.mOffset = 0.06;
    const DiagnoseSurface s = wrt_surface(wrap(in, o).mMesh);
    EXPECT_TRUE(s.mIsWatertight);
    EXPECT_TRUE(s.mIsManifold);
    EXPECT_GT(s.mSignedVolume.value_or(0.0), 0.1);
}

// The unit cube with a slot of the given width cut from the top down to z = 0.5, through
// the whole length in y.
Mesh wrt_slotted(double Width) {
    const double a = 0.5 - 0.5 * Width, b = 0.5 + 0.5 * Width;
    // The outline in x and z, counter-clockwise seen from -y.
    const std::vector<std::array<double, 2>> outline{{0, 0},   {1, 0},   {1, 1}, {b, 1},
                                                     {b, 0.5}, {a, 0.5}, {a, 1}, {0, 1}};
    rf::TriTable out;
    for (const double y : {0.0, 1.0})
        for (const auto& r_p : outline)
            out.mPoints.push_back({r_p[0], y, r_p[1]});
    const std::vector<std::array<std::int64_t, 3>> cap{{0, 1, 4}, {0, 4, 5}, {1, 2, 3},
                                                       {1, 3, 4}, {0, 5, 6}, {0, 6, 7}};
    for (const auto& r_t : cap) {
        out.mTriangles.push_back(r_t);
        out.mTriangles.push_back({r_t[0] + 8, r_t[2] + 8, r_t[1] + 8});
    }
    for (std::int64_t k = 0; k < 8; ++k) {
        const std::int64_t l = (k + 1) % 8;
        out.mTriangles.push_back({k, k + 8, l + 8});
        out.mTriangles.push_back({k, l + 8, l});
    }
    return rf::to_mesh(out);
}

double wrt_volume(const Mesh& rMesh) {
    return wrt_surface(rMesh).mSignedVolume.value_or(0.0);
}

// The cube turned, so that nothing lines up with the lattice.
Mesh wrt_turned_cube() {
    rf::TriTable t = rf::cube_table();
    for (auto& r_p : t.mPoints) {
        const double x = r_p[0] * std::cos(0.4) - r_p[1] * std::sin(0.4);
        const double y = r_p[0] * std::sin(0.4) + r_p[1] * std::cos(0.4);
        r_p = {x, y * std::cos(0.3) - r_p[2] * std::sin(0.3),
               y * std::sin(0.3) + r_p[2] * std::cos(0.3)};
    }
    return rf::to_mesh(t);
}

// The largest distance from a point of the first mesh to the second.
double wrt_farthest(const Mesh& rFrom, const Mesh& rTo) {
    namespace d = meshioplusplus::detail;
    const d::TriangleSoup from = d::build_triangle_soup(rFrom, "");
    const d::TriangleSoup to = d::build_triangle_soup(rTo, "");
    const d::DistanceQuery query = d::build_distance_query(to, {});
    double out = 0.0;
    for (const auto& r_hit : d::query_closest_points(query, from.mPoints))
        out = std::max(out, r_hit.mDistance);
    return out;
}

TEST(Wrap, SharpEdgesReachTheCorners) {
    const Mesh cube = wrt_turned_cube();
    for (const double cell : {0.029, 0.05}) {
        WrapOptions o = wrt_cells(cell);
        const double rounded = wrt_farthest(cube, wrap(cube, o).mMesh);
        o.mSharpEdges = true;
        const WrapResult r = wrap(cube, o);
        const double size = cell * std::sqrt(3.0);
        EXPECT_GT(rounded, 0.1 * size);
        EXPECT_LT(wrt_farthest(cube, r.mMesh), 0.05 * size);
        EXPECT_LT(wrt_farthest(r.mMesh, cube), 0.05 * size);
        EXPECT_GT(r.Count("num_feature_points"), 100);
        const DiagnoseSurface s = wrt_surface(r.mMesh);
        EXPECT_TRUE(s.mIsWatertight);
        EXPECT_TRUE(s.mIsManifold);
        EXPECT_EQ(s.mNumSelfIntersectingPairs.value_or(-1), 0);
        EXPECT_NEAR(s.mSignedVolume.value_or(0.0), 1.0, 1e-3);
    }
}

TEST(Wrap, SharpEdgesOnTheSeamOfTwoBodies) {
    WrapOptions o = wrt_cells(0.05);
    o.mRelative = false;  // cells that line up with the faces of both cubes
    o.mSharpEdges = true;
    const DiagnoseSurface s = wrt_surface(wrap(rf::t13_overlapping_cubes(), o).mMesh);
    EXPECT_TRUE(s.mIsWatertight);
    EXPECT_TRUE(s.mIsManifold);
    EXPECT_EQ(s.mNumComponents, 1);
    EXPECT_EQ(s.mNumSelfIntersectingPairs.value_or(-1), 0);
    EXPECT_NEAR(s.mSignedVolume.value_or(0.0), 1.875, 1e-3);
}

TEST(Wrap, SmoothSurfaceHasNoSharpEdges) {
    WrapOptions o = wrt_cells(0.03);
    const WrapResult plain = wrap(mt::icosphere(3, 1.0), o);
    o.mSharpEdges = true;
    const WrapResult r = wrap(mt::icosphere(3, 1.0), o);
    EXPECT_EQ(r.Count("num_feature_points"), 0);
    EXPECT_EQ(r.Count("num_faces"), plain.Count("num_faces"));
}

TEST(Wrap, ClosesNarrowGapsOnly) {
    WrapOptions o = wrt_cells(0.04);
    o.mRelative = false;
    o.mCloseGaps = 0.2;
    const Mesh narrow = wrap(wrt_slotted(0.11), o).mMesh;
    EXPECT_TRUE(wrt_surface(narrow).mIsWatertight);
    EXPECT_NEAR(wrt_volume(narrow), 1.0, 0.01);
    const Mesh wide = wrap(wrt_slotted(0.3), o).mMesh;
    EXPECT_NEAR(wrt_volume(wide), 0.85, 0.01);
    // Nothing grows: what is not in a gap stays within a tenth of a cell of the input.
    EXPECT_LT(wrt_farthest(wide, wrt_slotted(0.3)), 0.004);
    // A part without gaps comes out as without the option.
    const Mesh cube = wrt_turned_cube();
    const Mesh closed = wrap(cube, o).mMesh;
    o.mCloseGaps = 0.0;
    EXPECT_LT(wrt_farthest(closed, wrap(cube, o).mMesh), 0.004);
}

TEST(Wrap, TransfersDataAndRegions) {
    Mesh in = rf::t01_cube();
    const std::size_t nc = in.Cells(0).NumCells(), np = in.NumPoints();
    meshioplusplus::NDArray tag(meshioplusplus::DType::Int32, {nc});
    meshioplusplus::NDArray field(meshioplusplus::DType::Float64, {np});
    std::vector<std::int64_t> low, high;
    for (std::size_t c = 0; c < nc; ++c) {
        tag.As<std::int32_t>()[c] = static_cast<std::int32_t>(100 + c);
        (c < nc / 2 ? low : high).push_back(static_cast<std::int64_t>(c));
    }
    const auto linear = [](const double* pX) { return 1.0 + 2.0 * pX[0] - pX[1] + 3.0 * pX[2]; };
    for (std::size_t p = 0; p < np; ++p) {
        double x[3];
        for (std::size_t k = 0; k < 3; ++k)
            x[k] = meshioplusplus::detail::read_double(in.Points(), 3 * p + k);
        field.As<double>()[p] = linear(x);
    }
    std::vector<meshioplusplus::NDArray> blocks;
    blocks.push_back(std::move(tag));
    in.AddCellData("tag", std::move(blocks));
    in.AddPointData("field", std::move(field));
    in.AddRegion({"low", meshioplusplus::RegionKind::Cell, 2, 7, rf::ids_array(low)});
    in.AddRegion({"high", meshioplusplus::RegionKind::Cell, 2, 8, rf::ids_array(high)});
    in.AddRegion({"ends", meshioplusplus::RegionKind::Point, 0, 1, rf::ids_array({0, 1})});
    WrapOptions o = wrt_cells(0.05);
    o.mSharpEdges = true;
    o.mTransferData = true;
    const WrapResult r = wrap(in, o);
    ASSERT_EQ(r.mMesh.NumRegions(), 2u);
    EXPECT_EQ(r.mWarnings.size(), 1u);  // the Point region
    EXPECT_EQ(r.Count("num_faces_far"), 0);
    const std::size_t faces = r.mMesh.Cells(0).NumCells();
    EXPECT_EQ(r.mMesh.Region(0).NumEntries() + r.mMesh.Region(1).NumEntries(), faces);
    const auto& r_tag = r.mMesh.CellData("tag", 0);
    ASSERT_EQ(r_tag.Shape()[0], faces);
    for (std::size_t i = 0; i < r.mMesh.NumRegions(); ++i) {
        const auto& r_region = r.mMesh.Region(i);
        EXPECT_GT(r_region.NumEntries(), 0u);
        for (std::size_t k = 0; k < r_region.NumEntries(); ++k)
            EXPECT_EQ(meshioplusplus::detail::read_int(
                          r_tag, static_cast<std::size_t>(r_region.Entries()[k])) < 100 + 6,
                      r_region.mName == "low");
    }
    double worst = 0.0;
    for (std::size_t p = 0; p < r.mMesh.NumPoints(); ++p) {
        double x[3];
        for (std::size_t k = 0; k < 3; ++k)
            x[k] = meshioplusplus::detail::read_double(r.mMesh.Points(), 3 * p + k);
        worst = std::max(
            worst, std::abs(meshioplusplus::detail::read_double(r.mMesh.PointData("field"), p) -
                            linear(x)));
    }
    EXPECT_LT(worst, 1e-6);
}

TEST(Wrap, Refusals) {
    EXPECT_THROW(wrap(rf::t01_cube(), wrt_cells(0.0)), std::invalid_argument);
    EXPECT_THROW(wrap(rf::t01_cube(), wrt_cells(0.9)), std::invalid_argument);
    WrapOptions o;
    o.mIsovalue = 1.0;
    EXPECT_THROW(wrap(rf::t01_cube(), o), std::invalid_argument);
    o = {};
    o.mFeatureAngle = 0.0;
    EXPECT_THROW(wrap(rf::t01_cube(), o), std::invalid_argument);
    o = {};
    o.mCloseGaps = 2.0;  // more than 63 cells to grow by
    EXPECT_THROW(wrap(rf::t01_cube(), o), std::invalid_argument);
    o = {};
    o.mTransferData = true;
    EXPECT_THROW(wrap(rf::t16_solid("tetra", false), o), std::invalid_argument);
}

}  // namespace
