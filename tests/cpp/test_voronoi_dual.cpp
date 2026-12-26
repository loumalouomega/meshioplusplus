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
// tet_to_poly(dual="voronoi"): the cells are closed, fill the tetrahedra
// exactly, share their faces, and every face between two of them is orthogonal
// to the line of their vertices.

// System includes
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/benchmark/mesh_digest.hpp"
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/polyhedron.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/check_conformity.hpp"
#include "meshioplusplus/operations/octree_mesh.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/surface.hpp"
#include "meshioplusplus/operations/tet_poly.hpp"
#include "meshioplusplus/operations/tetrahedralize.hpp"

using namespace meshioplusplus;
using meshioplusplus::detail::Vec3;

namespace {

using Tets = std::vector<std::vector<std::int64_t>>;

Vec3 vd_point(const Mesh& rM, std::int64_t V) {
    Vec3 p{};
    for (std::size_t d = 0; d < 3; ++d)
        p[d] = detail::read_double(rM.Points(), 3 * static_cast<std::size_t>(V) + d);
    return p;
}

double vd_tet_volume(const Mesh& rM) {
    double sum = 0.0;
    for (const auto cb : rM.CellRange()) {
        if (std::string(cb.Type()) != "tetra")
            continue;
        for (std::size_t c = 0; c < cb.NumCells(); ++c) {
            std::array<Vec3, 4> p{};
            for (std::size_t k = 0; k < 4; ++k)
                p[k] = vd_point(rM, detail::read_int(cb.Conn(), 4 * c + k));
            sum += std::fabs(detail::triple_product(detail::vec3_sub(p[1], p[0]),
                                                    detail::vec3_sub(p[2], p[0]),
                                                    detail::vec3_sub(p[3], p[0])) /
                             6.0);
        }
    }
    return sum;
}

/// The volume of the cells, each closed and wound outward as it is built.
double vd_poly_volume(const Mesh& rM) {
    double sum = 0.0;
    detail::CellRings rings;
    std::vector<Vec3> coords;
    for (const auto cb : rM.CellRange()) {
        if (!cb.IsPolyhedron())
            continue;
        std::size_t open = 0, flat = 0;
        for (std::size_t c = 0; c < cb.NumCells(); ++c) {
            open +=
                !detail::cell_rings(cb, c, rM.Points(), 3, rings, coords) ||
                detail::orient_rings(rings, coords.data()) != detail::RingOrientation::Consistent;
            const detail::PolyMeasure m = detail::poly_measure(rings, coords.data());
            open += !m.mClosed;
            flat += !(m.mVolume > 0.0);
            sum += m.mVolume;
        }
        EXPECT_EQ(open, 0u) << "cells not closed, or not wound outward";
        EXPECT_EQ(flat, 0u) << "cells without a volume";
    }
    return sum;
}

/// The tetrahedra of `box` whose centre @p rKeep takes; every point moved by up
/// to @p Jitter unless it lies on the grid of 1/2.
Mesh vd_box(std::int64_t N, const std::function<bool(const Vec3&)>& rKeep, double Jitter = 0.0) {
    const Mesh box =
        meshioplusplus::box({{N, N, N}}, {{1.0, 1.0, 1.0}}, {{0.0, 0.0, 0.0}}, "tetra");
    std::mt19937_64 g(5);
    std::vector<std::vector<double>> p;
    std::vector<std::int64_t> id(box.NumPoints(), -1);
    Tets t;
    const auto cb = box.Cells(0);
    for (std::size_t c = 0; c < cb.NumCells(); ++c) {
        std::vector<std::int64_t> row;
        Vec3 centre{0, 0, 0};
        for (std::size_t k = 0; k < 4; ++k) {
            row.push_back(detail::read_int(cb.Conn(), 4 * c + k));
            centre = detail::vec3_add(centre, vd_point(box, row.back()));
        }
        if (!rKeep(detail::vec3_scale(centre, 0.25)))
            continue;
        for (std::int64_t& v : row) {
            std::int64_t& r_id = id[static_cast<std::size_t>(v)];
            if (r_id < 0) {
                r_id = static_cast<std::int64_t>(p.size());
                const Vec3 x = vd_point(box, v);
                p.push_back({x[0], x[1], x[2]});
                for (double& y : p.back())
                    if (std::fabs(2.0 * y - std::round(2.0 * y)) > 1e-9)
                        y += Jitter * (static_cast<double>(g() % 2001) / 1000.0 - 1.0);
            }
            v = r_id;
        }
        t.push_back(row);
    }
    return mt::make_mesh(p, "tetra", t);
}

void expect_dual(const Mesh& rTets, const std::string& rName, std::int64_t Convex = 0) {
    SCOPED_TRACE(rName);
    TetToPolyOptions o;
    o.mDual = TetToPolyDual::Voronoi;
    o.mFeatureAngleDeg = 0.0;  // a face fused over a curved skin is not flat
    const TetToPolyResult r = tet_to_poly(rTets, o);
    const double volume = vd_tet_volume(rTets);
    EXPECT_NEAR(vd_poly_volume(r.mMesh), volume, 1e-12 * volume);
    const ConformityResult c = check_conformity(r.mMesh);
    EXPECT_TRUE(c.mConforming) << c.mNumHangingNodes << " hanging, " << c.mNumPartialOverlaps
                               << " overlaps, " << c.mNumUnweldedFacets << " unwelded";
    EXPECT_EQ(c.mNumNonManifoldFacets, 0);
    EXPECT_LT(r.mMaxTiltDeg, 1e-3);
    if (Convex == 0) {
        EXPECT_EQ(r.mNumNonConvex, 0);
    }
    EXPECT_EQ(r.mNumCollapsedEdges, 0);
}

Mesh vd_native(const Mesh& rSkin, double Size) {
    TetrahedralizeOptions o;
    o.mBackend = TetrahedralizeBackend::Native;
    o.mMaxSize = Size;
    return tetrahedralize(rSkin, o).mMesh;
}

}  // namespace

TEST(VoronoiDual, OneTetrahedron) {
    expect_dual(
        mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, "tetra", {{0, 1, 2, 3}}),
        "corner");
    expect_dual(mt::make_mesh({{0, 0, 0}, {1, 0.1, 0}, {0.2, 1.1, 0}, {0.3, 0.2, 0.9}}, "tetra",
                              {{0, 1, 2, 3}}),
                "general");
    // Its circumcentre is far outside.
    expect_dual(mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0.5, 1, 0}, {0.5, 0.4, 0.05}}, "tetra",
                              {{0, 1, 2, 3}}),
                "flat");
}

// Every circumcentre of a cube lies in its middle and those of its faces on
// the skin: nothing here is in general position.
TEST(VoronoiDual, ACubeOfCubes) {
    const auto all = [](const Vec3&) { return true; };
    const Mesh box = vd_box(3, all);
    TetToPolyOptions o;
    o.mDual = TetToPolyDual::Voronoi;
    const TetToPolyResult r = tet_to_poly(box, o);
    EXPECT_EQ(r.mMesh.Cells(0).NumCells(), 64u);
    EXPECT_EQ(r.mNumSplitVertices, 0);
    // Cells of cubes: 6 faces each, whatever the diagonals of the tetrahedra.
    for (std::size_t c = 0; c < 64; ++c)
        EXPECT_EQ(r.mMesh.Cells(0).NumFaces(c), 6u) << c;
    expect_dual(box, "cube");
    expect_dual(vd_box(1, all), "one cube");
    expect_dual(vd_box(4, all, 0.05), "moved points");
}

TEST(VoronoiDual, ConcaveSkins) {
    expect_dual(vd_box(4, [](const Vec3& rX) { return rX[0] < 0.5 || rX[1] < 0.5; }), "L", 1);
    expect_dual(
        vd_box(
            4, [](const Vec3& rX) { return rX[0] < 0.5 || rX[1] < 0.5 || rX[2] < 0.5; }, 0.06),
        "notch, moved points", 1);
    // A slit thinner than the cells beside it: they reach across.
    expect_dual(
        vd_box(8,
               [](const Vec3& rX) { return rX[2] < 0.25 || std::fabs(rX[0] - 0.4375) > 0.0625; }),
        "slit", 1);
    expect_dual(vd_box(4,
                       [](const Vec3& rX) {
                           return std::fabs(rX[0] - 0.5) > 0.25 || std::fabs(rX[1] - 0.5) > 0.25;
                       }),
                "tunnel", 1);
}

TEST(VoronoiDual, MeshesOfTheGenerators) {
    expect_dual(vd_native(icosa_sphere(1.0, 2), 0.4), "ball, native", 1);
    expect_dual(
        vd_native(extract_surface(box({{3, 3, 3}}, {{1.0, 1.0, 1.0}}, {{0.0, 0.0, 0.0}}, "tetra")),
                  0.3),
        "box, native", 1);
    OctreeMeshOptions o;
    o.mSurfaceSize = 0.25;
    expect_dual(octree_mesh(icosa_sphere(1.0, 3), o).mMesh, "ball, octree", 1);
}

TEST(VoronoiDual, BlocksKeepTheirInterface) {
    const Mesh box = vd_box(4, [](const Vec3&) { return true; }, 0.05);
    Tets left, right;
    const auto cb = box.Cells(0);
    for (std::size_t c = 0; c < cb.NumCells(); ++c) {
        std::vector<std::int64_t> row;
        double x = 0.0;
        for (std::size_t k = 0; k < 4; ++k) {
            row.push_back(detail::read_int(cb.Conn(), 4 * c + k));
            x += vd_point(box, row.back())[0] / 4.0;
        }
        (x < 0.5 ? left : right).push_back(row);
    }
    Mesh m;
    m.AssignPoints(detail::data_owned_copy(box.Points()));
    m.AddCellBlock("tetra", mt::conn_from(left));
    m.AddCellBlock("tetra", mt::conn_from(right));
    expect_dual(m, "two blocks");
    TetToPolyOptions o;
    o.mDual = TetToPolyDual::Voronoi;
    const TetToPolyResult r = tet_to_poly(m, o);
    EXPECT_EQ(r.mNumSplitVertices, 25);
    EXPECT_EQ(r.mMesh.Cells(0).NumCells() + r.mMesh.Cells(1).NumCells(), 150u);
}

TEST(VoronoiDual, CarriesDataExactlyWhereItIsLinear) {
    Mesh m = vd_box(3, [](const Vec3&) { return true; }, 0.05);
    NDArray f(DType::Float64, {m.NumPoints()});
    const auto linear = [](const Vec3& rX) { return 1.0 + 2.0 * rX[0] - rX[1] + 0.5 * rX[2]; };
    for (std::size_t p = 0; p < m.NumPoints(); ++p)
        f.As<double>()[p] = linear(vd_point(m, static_cast<std::int64_t>(p)));
    m.AddPointData("f", std::move(f));
    TetToPolyOptions o;
    o.mDual = TetToPolyDual::Voronoi;
    o.mRecordVertexIds = true;
    const TetToPolyResult r = tet_to_poly(m, o);
    // Points on the skin are on a triangle; most circumcentres in their tetrahedron.
    std::size_t exact = 0;
    for (std::size_t p = 0; p < r.mMesh.NumPoints(); ++p)
        exact += std::fabs(r.mMesh.PointData("f").As<double>()[p] -
                           linear(vd_point(r.mMesh, static_cast<std::int64_t>(p)))) < 1e-12;
    EXPECT_GT(exact, r.mMesh.NumPoints() / 2);
    EXPECT_TRUE(r.mMesh.HasCellData("dual:vertex"));
}

TEST(VoronoiDual, CollapsesShortEdges) {
    const Mesh m = vd_native(icosa_sphere(1.0, 2), 0.4);
    TetToPolyOptions o;
    o.mDual = TetToPolyDual::Voronoi;
    const TetToPolyResult plain = tet_to_poly(m, o);
    o.mCollapseEdges = 0.05;
    const TetToPolyResult r = tet_to_poly(m, o);
    EXPECT_GT(r.mNumCollapsedEdges, 0);
    EXPECT_LT(r.mNumNewPoints, plain.mNumNewPoints);
    EXPECT_GT(r.mMaxTiltDeg, 1e-3);
    EXPECT_EQ(check_conformity(r.mMesh).mNumUnweldedFacets, 0);
    const double volume = vd_tet_volume(m);
    EXPECT_NEAR(vd_poly_volume(r.mMesh), volume, 1e-3 * volume);
}

TEST(VoronoiDual, DoesNotDependOnTheRun) {
    const Mesh m = vd_box(4, [](const Vec3&) { return true; }, 0.05);
    TetToPolyOptions o;
    o.mDual = TetToPolyDual::Voronoi;
    std::array<std::uint64_t, 2> digest{};
    for (std::uint64_t& d : digest) {
        bench::MeshDigest h;
        h.Of(tet_to_poly(m, o).mMesh);
        d = h.Value();
    }
    EXPECT_EQ(digest[0], digest[1]);
}

TEST(VoronoiDual, RefusesByName) {
    EXPECT_EQ(tet_to_poly_dual_from_name("median"), TetToPolyDual::Median);
    EXPECT_EQ(tet_to_poly_dual_from_name("voronoi"), TetToPolyDual::Voronoi);
    EXPECT_THROW((void)tet_to_poly_dual_from_name("delaunay"), std::invalid_argument);
    TetToPolyOptions o;
    o.mCollapseEdges = 0.05;
    const Mesh one = vd_box(1, [](const Vec3&) { return true; });
    EXPECT_THROW((void)tet_to_poly(one, o), std::invalid_argument);  // the median dual has none
    o.mDual = TetToPolyDual::Voronoi;
    o.mCollapseEdges = 0.6;
    EXPECT_THROW((void)tet_to_poly(one, o), std::invalid_argument);
    o.mCollapseEdges = 0.0;
    // A point twice, and two tetrahedra in one place.
    const Mesh twice = mt::make_mesh(
        {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 1, 1}},
        "tetra", {{0, 1, 2, 3}, {4, 5, 6, 7}});
    EXPECT_THROW((void)tet_to_poly(twice, o), std::invalid_argument);
    const Mesh over = mt::make_mesh({{0, 0, 0},
                                     {1, 0, 0},
                                     {0, 1, 0},
                                     {0, 0, 1},
                                     {0.1, 0.1, 0.1},
                                     {1.1, 0, 0.1},
                                     {0, 1.1, 0.1},
                                     {0, 0.1, 1.2}},
                                    "tetra", {{0, 1, 2, 3}, {4, 5, 6, 7}});
    EXPECT_THROW((void)tet_to_poly(over, o), std::invalid_argument);
}
