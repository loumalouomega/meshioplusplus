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
#include <map>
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
#include "../../src/cpp/src/detail/loop_strip.hpp"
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

TEST(Wrap, SurfaceWithoutAreaGivesNothing) {
    rf::TriTable flat;
    flat.mPoints = {{0, 0, 5}, {10, 0, 0}};
    flat.mTriangles = {{0, 0, 1}};
    const Mesh in = rf::to_mesh(flat);
    for (const double offset : {0.0, 0.02}) {
        WrapOptions o = wrt_cells(0.05);
        o.mSharpEdges = o.mTransferData = true;
        o.mOffset = offset;
        o.mCloseGaps = 0.05;
        const WrapResult r = wrap(in, o);
        EXPECT_EQ(r.Count("num_faces"), 0);
        EXPECT_FALSE(r.mWarnings.empty());
    }
    WrapOptions local = wrt_cells(0.05);
    local.mLocal = true;
    EXPECT_EQ(wrap(in, local).Count("num_faces_added"), 0);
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

// The skin of the cells of a 3 x 3 x 3 grid with these ticks that rIn takes.
template <class F>
rf::TriTable wrt_blocks(const std::array<std::array<double, 4>, 3>& rTicks, F&& rIn) {
    rf::TriTable out;
    std::map<std::array<std::size_t, 3>, std::int64_t> ids;
    const auto point = [&](const std::array<std::size_t, 3>& rAt) {
        const auto [it, fresh] =
            ids.try_emplace(rAt, static_cast<std::int64_t>(out.mPoints.size()));
        if (fresh)
            out.mPoints.push_back({rTicks[0][rAt[0]], rTicks[1][rAt[1]], rTicks[2][rAt[2]]});
        return it->second;
    };
    for (std::size_t c = 0; c < 27; ++c) {
        const std::array<std::size_t, 3> cell{c / 9, c / 3 % 3, c % 3};
        if (!rIn(cell))
            continue;
        for (std::size_t axis = 0; axis < 3; ++axis)
            for (const std::size_t side : {0U, 1U}) {
                std::array<std::size_t, 3> next = cell;
                next[axis] += side == 1 ? 1 : 2;  // one back, wrapped round
                const bool rim = cell[axis] == (side == 1 ? 2U : 0U);
                next[axis] %= 3;
                if (!rim && rIn(next))
                    continue;
                const auto at = [&](std::size_t U, std::size_t V) {
                    std::array<std::size_t, 3> p = cell;
                    p[axis] += side;
                    p[(axis + 1) % 3] += U;
                    p[(axis + 2) % 3] += V;
                    return point(p);
                };
                std::array<std::int64_t, 4> q{at(0, 0), at(1, 0), at(1, 1), at(0, 1)};
                if (side == 0)
                    std::swap(q[1], q[3]);
                out.mTriangles.push_back({q[0], q[1], q[2]});
                out.mTriangles.push_back({q[0], q[2], q[3]});
            }
    }
    return out;
}

// Where inner and outer edges meet, two feature points must not share a corner, and
// creases that no point can join must not cross.
TEST(Wrap, SharpEdgesMeetInSaddleCorners) {
    using Cell = std::array<std::size_t, 3>;
    const std::array<bool (*)(const Cell&), 3> bodies{
        [](const Cell& rC) { return rC[2] == 0 || rC[0] == 0; },                  // an L
        [](const Cell& rC) { return rC[2] == 0 || (rC[0] == 1 && rC[1] == 1); },  // a peg
        [](const Cell& rC) { return rC[2] + rC[0] <= 2; }};                       // stairs
    for (std::size_t b = 0; b < bodies.size(); ++b)
        for (int k = 0; k < 12; ++k) {
            // Ticks that lie differently on the lattice each time.
            const auto shift = [&](int N) { return 0.06 * std::fmod(0.618034 * (7 * k + N), 1.0); };
            const std::array<std::array<double, 4>, 3> ticks{
                {{0.0, 0.32 + shift(1), 0.62 + shift(2), 0.97 + shift(3)},
                 {0.0, 0.27 + shift(4), 0.57 + shift(5), 0.92 + shift(6)},
                 {0.0, 0.27 + shift(7), 0.57 + shift(8), 0.92 + shift(9)}}};
            const Mesh body = rf::to_mesh(wrt_blocks(ticks, bodies[b]));
            WrapOptions o = wrt_cells(0.08 + 0.005 * k);
            o.mRelative = false;
            o.mSharpEdges = true;
            const DiagnoseSurface s = wrt_surface(wrap(body, o).mMesh);
            SCOPED_TRACE(testing::Message() << "body " << b << ", case " << k);
            EXPECT_TRUE(s.mIsWatertight);
            EXPECT_TRUE(s.mIsManifold);
            EXPECT_EQ(s.mNumSelfIntersectingPairs.value_or(-1), 0);
            const double volume = wrt_surface(body).mSignedVolume.value_or(0.0);
            EXPECT_NEAR(s.mSignedVolume.value_or(0.0) / volume, 1.0, 1e-3);
        }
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

// Copies of rB moved by Shift behind rA.
rf::TriTable wrt_joined(rf::TriTable A, const rf::TriTable& rB,
                        const std::array<double, 3>& rShift) {
    const auto base = static_cast<std::int64_t>(A.mPoints.size());
    for (const auto& r_p : rB.mPoints)
        A.mPoints.push_back({r_p[0] + rShift[0], r_p[1] + rShift[1], r_p[2] + rShift[2]});
    for (const auto& r_t : rB.mTriangles)
        A.mTriangles.push_back({r_t[0] + base, r_t[1] + base, r_t[2] + base});
    return A;
}

// Every cell with an image kept its points, bit for bit; returns how many have one.
std::size_t wrt_kept(const Mesh& rIn, const WrapResult& rResult) {
    const auto conn = [](const Mesh& rMesh, std::int64_t Cell, std::size_t K) {
        return meshioplusplus::detail::read_int(rMesh.Cells(0).Conn(),
                                                3 * static_cast<std::size_t>(Cell) + K);
    };
    std::size_t kept = 0;
    for (std::size_t c = 0; c < rIn.Cells(0).NumCells(); ++c) {
        const std::int64_t to = rResult.mCellMaps.at(0).As<std::int64_t>()[c];
        if (to < 0)
            continue;
        ++kept;
        for (std::size_t k = 0; k < 3; ++k) {
            const std::int64_t p = conn(rIn, static_cast<std::int64_t>(c), k);
            const std::int64_t q = conn(rResult.mMesh, to, k);
            EXPECT_EQ(rResult.mPointMap.As<std::int64_t>()[p], q);
            for (std::int64_t d = 0; d < 3; ++d)
                EXPECT_EQ(rIn.Points().As<double>()[3 * p + d],
                          rResult.mMesh.Points().As<double>()[3 * q + d]);
        }
    }
    return kept;
}

WrapOptions wrt_local(double Size) {
    WrapOptions o = wrt_cells(Size);
    o.mLocal = true;
    o.mMaxHoleSize = 0.0;
    return o;
}

TEST(LoopStrip, JoinsTwoRings) {
    // Two flat rings round the origin; as a patch walks them, both run the same way.
    const auto ring = [](std::size_t N, double Radius) {
        std::vector<std::array<double, 3>> out;
        for (std::size_t i = 0; i < N; ++i) {
            const double a =
                2.0 * std::numbers::pi * static_cast<double>(i) / static_cast<double>(N);
            out.push_back({Radius * std::cos(a), Radius * std::sin(a), 0.0});
        }
        return out;
    };
    const auto outer = ring(12, 1.0);
    auto inner = ring(48, 0.5);
    std::reverse(inner.begin(), inner.end());
    const auto strip = meshioplusplus::detail::loop_strip(outer, inner);
    ASSERT_EQ(strip.size(), outer.size() + inner.size());
    const auto at = [&](std::int64_t I) {
        const auto i = static_cast<std::size_t>(I);
        return i < outer.size() ? outer[i] : inner[i - outer.size()];
    };
    double area = 0.0;
    for (const auto& r_t : strip) {
        const auto a = at(r_t[0]), b = at(r_t[1]), c = at(r_t[2]);
        const double twice = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        EXPECT_GT(twice, 0.0);  // none folded
        area += 0.5 * twice;
    }
    EXPECT_NEAR(area,
                6.0 * std::sin(std::numbers::pi / 6.0) - 6.0 * std::sin(std::numbers::pi / 24.0),
                1e-12);
    EXPECT_TRUE(meshioplusplus::detail::loop_strip(ring(2, 1.0), inner).empty());
}

TEST(WrapLocal, ClosesAHoleAndKeepsTheRest) {
    for (const bool inwards : {false, true}) {
        const rf::TriTable sphere = rf::table_of(mt::icosphere(4, 1.0));
        rf::TriTable t;
        t.mPoints = sphere.mPoints;
        for (const auto& r_t : sphere.mTriangles)
            if (sphere.mPoints[static_cast<std::size_t>(r_t[0])][2] < 0.985)
                t.mTriangles.push_back(inwards ? std::array<std::int64_t, 3>{r_t[0], r_t[2], r_t[1]}
                                               : r_t);
        const Mesh in = rf::to_mesh(t);
        const WrapResult r = wrap(in, wrt_local(0.02));
        const DiagnoseSurface s = wrt_surface(r.mMesh);
        EXPECT_TRUE(s.mIsWatertight);
        EXPECT_TRUE(s.mIsManifold);
        EXPECT_EQ(s.mNumSelfIntersectingPairs.value_or(-1), 0);
        EXPECT_EQ(r.Count("num_places"), 1);
        EXPECT_EQ(r.Count("num_places_left"), 0);
        EXPECT_EQ(r.Count("num_defects_after"), 0);
        EXPECT_GT(wrt_kept(in, r), t.mTriangles.size() - 150);
        EXPECT_EQ(wrt_kept(in, r) + static_cast<std::size_t>(r.Count("num_faces_removed")),
                  t.mTriangles.size());
        // Wider than allowed: nothing to do.
        WrapOptions narrow = wrt_local(0.02);
        narrow.mMaxHoleSize = 0.05;
        EXPECT_TRUE(wrap(in, narrow).mUnchanged);
    }
}

TEST(WrapLocal, JoinsBodiesThatCross) {
    const rf::TriTable sphere = rf::table_of(mt::icosphere(4, 1.0));
    const Mesh in = rf::to_mesh(wrt_joined(sphere, sphere, {1.2, 0.0, 0.0}));
    const WrapResult r = wrap(in, wrt_local(0.015));
    const DiagnoseSurface s = wrt_surface(r.mMesh);
    EXPECT_TRUE(s.mIsWatertight);
    EXPECT_TRUE(s.mIsManifold);
    EXPECT_EQ(s.mNumComponents, 1);
    EXPECT_EQ(s.mNumSelfIntersectingPairs.value_or(-1), 0);
    // The lens of two unit balls 1.2 apart is pi (4 + 1.2) (2 - 1.2)^2 / 12.
    const double one = wrt_surface(rf::to_mesh(sphere)).mSignedVolume.value_or(0.0);
    EXPECT_NEAR(s.mSignedVolume.value_or(0.0),
                2.0 * one - std::numbers::pi * (4.0 + 1.2) * 0.64 / 12.0, 0.02);
    EXPECT_GT(wrt_kept(in, r), sphere.mTriangles.size());
}

// A unit cube of N x N squares a side, halved, its points shared.
rf::TriTable wrt_gridded_cube(std::int64_t N) {
    rf::TriTable out;
    std::map<std::array<std::int64_t, 3>, std::int64_t> ids;
    const auto point = [&](const std::array<std::int64_t, 3>& rAt) {
        const auto [it, fresh] =
            ids.try_emplace(rAt, static_cast<std::int64_t>(out.mPoints.size()));
        if (fresh)
            out.mPoints.push_back({static_cast<double>(rAt[0]) / static_cast<double>(N),
                                   static_cast<double>(rAt[1]) / static_cast<double>(N),
                                   static_cast<double>(rAt[2]) / static_cast<double>(N)});
        return it->second;
    };
    for (std::size_t axis = 0; axis < 3; ++axis)
        for (const std::int64_t side : {std::int64_t{0}, N})
            for (std::int64_t i = 0; i < N; ++i)
                for (std::int64_t j = 0; j < N; ++j) {
                    const auto at = [&](std::int64_t U, std::int64_t V) {
                        std::array<std::int64_t, 3> p{};
                        p[axis] = side;
                        p[(axis + 1) % 3] = U;
                        p[(axis + 2) % 3] = V;
                        return point(p);
                    };
                    std::array<std::int64_t, 4> q{at(i, j), at(i + 1, j), at(i + 1, j + 1),
                                                  at(i, j + 1)};
                    if (side == 0)
                        std::swap(q[1], q[3]);
                    out.mTriangles.push_back({q[0], q[1], q[2]});
                    out.mTriangles.push_back({q[0], q[2], q[3]});
                }
    return out;
}

TEST(WrapLocal, FollowsASeamAlongSharedEdges) {
    // Twelfths are not exact: moved by a half, some of the edges on the seam coincide to
    // the last bit, so that no cells cross there, and others do not. Eighths all coincide,
    // which leaves nothing to mend.
    for (const std::int64_t n : {8, 12}) {
        const rf::TriTable cube = wrt_gridded_cube(n);
        const Mesh in = rf::to_mesh(wrt_joined(cube, cube, {0.5, 0.5, 0.5}));
        const std::int64_t crossing = wrt_surface(in).mNumSelfIntersectingPairs.value_or(-1);
        const WrapResult r = wrap(in, wrt_local(1.0 / 24.0));
        const DiagnoseSurface s = wrt_surface(r.mMesh);
        EXPECT_EQ(s.mNumSelfIntersectingPairs.value_or(-1), 0) << n;
        EXPECT_TRUE(s.mIsWatertight) << n;
        EXPECT_GT(wrt_kept(in, r), 0U);
        EXPECT_EQ(crossing > 0, n == 12);
        if (crossing > 0) {
            EXPECT_EQ(s.mNumComponents, 1) << n;
            EXPECT_NEAR(s.mSignedVolume.value_or(0.0), 1.875, 0.01) << n;
        }
    }
}

TEST(WrapLocal, JoinsNoBordersThatAreFarApart) {
    // Cells three times the edges: scraps of the wrap at the far end of the seam were
    // joined to it, which closed one body and threw away the other.
    const rf::TriTable cube = wrt_gridded_cube(17);
    const Mesh in = rf::to_mesh(wrt_joined(cube, cube, {0.5, 0.25, 0.1}));
    WrapOptions o = wrt_local(1.0 / 6.0);
    o.mRelative = false;
    const WrapResult r = wrap(in, o);
    const DiagnoseSurface s = wrt_surface(r.mMesh);
    EXPECT_TRUE(s.mIsWatertight);
    // Exact: 2 - 0.5 * 0.75 * 0.9 = 1.6625.
    EXPECT_NEAR(s.mSignedVolume.value_or(0.0), 1.6625, 0.01);
}

TEST(WrapLocal, LeavesAGoodMeshAlone) {
    const Mesh in = mt::icosphere(3, 1.0);
    const WrapResult r = wrap(in, wrt_local(0.02));
    EXPECT_TRUE(r.mUnchanged);
    EXPECT_FALSE(r.mDefectsRemain);
    EXPECT_EQ(r.mMesh.NumPoints(), in.NumPoints());
}

}  // namespace
