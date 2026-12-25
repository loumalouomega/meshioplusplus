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
// Convex hull and planar Delaunay triangulation of scattered points (roadmap 7.5.1).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/hull.hpp"
#include "../../src/cpp/src/detail/predicates.hpp"
#include "mesh_fixtures.hpp"

using namespace meshioplusplus;

namespace {

Mesh hu_cloud(const std::vector<std::array<double, 3>>& rPts) {
    Mesh m;
    NDArray p(DType::Float64, {rPts.size(), std::size_t{3}});
    for (std::size_t i = 0; i < rPts.size(); ++i)
        for (std::size_t k = 0; k < 3; ++k)
            p.As<double>()[i * 3 + k] = rPts[i][k];
    m.AssignPoints(std::move(p));
    return m;
}

std::vector<std::array<double, 3>> hu_random(std::size_t N, unsigned Seed, bool Flat) {
    std::mt19937_64 rng(Seed);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    std::vector<std::array<double, 3>> out(N);
    for (auto& q : out)
        q = {u(rng), u(rng), Flat ? 0.0 : u(rng)};
    return out;
}

/// Every edge of a closed, consistently wound triangle surface appears once
/// in each direction.
void hu_expect_closed(const Mesh& rM) {
    std::map<std::pair<std::int64_t, std::int64_t>, int> edges;
    const auto cb = rM.Cells(0);
    const std::int64_t* c = cb.Conn().As<std::int64_t>();
    for (std::size_t t = 0; t < cb.NumCells(); ++t)
        for (std::size_t k = 0; k < 3; ++k)
            ++edges[{c[3 * t + k], c[3 * t + (k + 1) % 3]}];
    for (const auto& [e, n] : edges) {
        EXPECT_EQ(n, 1);
        EXPECT_EQ(edges.count({e.second, e.first}), 1u);
    }
}

}  // namespace

TEST(Hull, CubeCornersAndInteriorPoints) {
    std::vector<std::array<double, 3>> pts;
    for (int i = 0; i < 8; ++i)
        pts.push_back({double(i & 1), double((i >> 1) & 1), double((i >> 2) & 1)});
    for (const auto& q : hu_random(200, 3, false))
        pts.push_back({0.5 + 0.4 * q[0], 0.5 + 0.4 * q[1], 0.5 + 0.4 * q[2]});
    pts.push_back({0.5, 0.5, 1.0});  // on a face: not a vertex
    const ConvexHullResult r = convex_hull(hu_cloud(pts));
    EXPECT_EQ(r.mDimension, 3);
    EXPECT_EQ(r.mNumVertices, 8);
    EXPECT_EQ(r.mNumFacets, 12);
    EXPECT_NEAR(r.mVolume, 1.0, 1e-14);
    EXPECT_NEAR(r.mArea, 6.0, 1e-14);
    hu_expect_closed(r.mMesh);
    const std::int64_t* ids = r.mMesh.PointData(kHullPointIdName).As<std::int64_t>();
    for (std::int64_t i = 0; i < 8; ++i)
        EXPECT_EQ(ids[i], i);
}

TEST(Hull, RandomCloudContainsEveryPoint) {
    const auto pts = hu_random(5000, 11, false);
    const ConvexHullResult r = convex_hull(hu_cloud(pts));
    hu_expect_closed(r.mMesh);
    EXPECT_EQ(r.mNumFacets, 2 * r.mNumVertices - 4);  // Euler, all triangles
    const auto cb = r.mMesh.Cells(0);
    const std::int64_t* c = cb.Conn().As<std::int64_t>();
    const std::int64_t* ids = r.mMesh.PointData(kHullPointIdName).As<std::int64_t>();
    for (std::size_t t = 0; t < cb.NumCells(); ++t) {
        const double* a = pts[static_cast<std::size_t>(ids[c[3 * t]])].data();
        const double* b = pts[static_cast<std::size_t>(ids[c[3 * t + 1]])].data();
        const double* d = pts[static_cast<std::size_t>(ids[c[3 * t + 2]])].data();
        for (const auto& q : pts)
            ASSERT_GE(detail::orient3d(a, b, d, q.data()), 0.0);  // nothing outside
    }
    EXPECT_GT(r.mVolume, 7.0);
    EXPECT_LT(r.mVolume, 8.0);
}

TEST(Hull, TwoDimensionalLoop) {
    std::vector<std::array<double, 3>> pts{{0, 0, 0}, {2, 0, 0},   {2, 1, 0}, {0, 1, 0},
                                           {1, 0, 0}, {1, 0.5, 0}, {0, 0, 0}};
    const ConvexHullResult r = convex_hull(hu_cloud(pts));
    EXPECT_EQ(r.mDimension, 2);
    EXPECT_EQ(r.mNumVertices, 4);  // (1, 0) is on an edge, (0, 0) repeated
    EXPECT_EQ(r.mNumFacets, 4);
    EXPECT_DOUBLE_EQ(r.mArea, 2.0);
    EXPECT_DOUBLE_EQ(r.mPerimeter, 6.0);
    EXPECT_EQ(r.mMesh.Cells(0).Type(), "line");
}

TEST(Hull, Refusals) {
    EXPECT_THROW(
        convex_hull(hu_cloud({{0, 0, 0}, {1, 1, 1}, {2, 2, 2}, {3, 3, 3}}), ConvexHullOptions{3}),
        std::invalid_argument);
    EXPECT_THROW(
        convex_hull(hu_cloud({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 1, 0}}), ConvexHullOptions{3}),
        std::invalid_argument);  // coplanar
    EXPECT_THROW(convex_hull(hu_cloud({{0, 0, 0}, {1, 0, 0}, {2, 0, 0}})),
                 std::invalid_argument);  // collinear
    EXPECT_THROW(convex_hull(hu_cloud({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}), ConvexHullOptions{4}),
                 std::invalid_argument);
    EXPECT_THROW(convex_hull(hu_cloud({{0, 0, 0}, {1, 0, 0}, {0, NAN, 0}})), std::invalid_argument);
}

TEST(Delaunay2d, EmptyCircumcircles) {
    auto pts = hu_random(2000, 5, true);
    pts.push_back(pts[7]);  // a duplicate
    for (auto& q : pts)
        q[2] = q[0] * q[0] - q[1];  // a terrain: z rides along
    const Delaunay2dResult r = delaunay_2d(hu_cloud(pts));
    EXPECT_EQ(r.mNumDuplicates, 1);
    const auto cb = r.mMesh.Cells(0);
    ASSERT_EQ(cb.Type(), "triangle");
    EXPECT_EQ(r.mMesh.NumPoints(), pts.size());
    // Euler for a triangulated convex polygon: T = 2n - h - 2.
    EXPECT_EQ(r.mNumTriangles, 2 * static_cast<std::int64_t>(pts.size() - 1) - r.mNumBoundary - 2);
    const std::int64_t* c = cb.Conn().As<std::int64_t>();
    std::vector<std::array<double, 2>> xy(pts.size());
    for (std::size_t i = 0; i < pts.size(); ++i)
        xy[i] = {pts[i][0], pts[i][1]};
    for (std::size_t t = 0; t < cb.NumCells(); ++t) {
        const double* a = xy[static_cast<std::size_t>(c[3 * t])].data();
        const double* b = xy[static_cast<std::size_t>(c[3 * t + 1])].data();
        const double* d = xy[static_cast<std::size_t>(c[3 * t + 2])].data();
        ASSERT_GT(detail::orient2d(a, b, d), 0.0);
        for (const auto& q : xy)
            ASSERT_LE(detail::incircle(a, b, d, q.data()), 0.0);
    }
    EXPECT_EQ(r.mMesh.Points().As<double>()[3 * 4 + 2], pts[4][2]);
}

TEST(Delaunay2d, GridIsCocircularButValid) {
    std::vector<std::array<double, 3>> pts;
    for (int j = 0; j < 5; ++j)
        for (int i = 0; i < 5; ++i)
            pts.push_back({double(i), double(j), 0.0});
    const Delaunay2dResult a = delaunay_2d(hu_cloud(pts));
    const Delaunay2dResult b = delaunay_2d(hu_cloud(pts));
    EXPECT_EQ(a.mNumTriangles, 32);
    EXPECT_EQ(a.mNumBoundary, 16);
    const auto ca = a.mMesh.Cells(0).Conn(), cb = b.mMesh.Cells(0).Conn();
    EXPECT_TRUE(std::equal(ca.As<std::int64_t>(), ca.As<std::int64_t>() + 96,
                           cb.As<std::int64_t>()));  // deterministic
}

TEST(Delaunay2d, Refusals) {
    EXPECT_THROW(delaunay_2d(hu_cloud({{0, 0, 0}, {1, 1, 0}, {2, 2, 0}})), std::invalid_argument);
    EXPECT_THROW(delaunay_2d(hu_cloud({{0, 0, 0}, {0, 0, 1}, {1, 0, 0}})), std::invalid_argument);
    EXPECT_THROW(delaunay_2d(hu_cloud({{0, 0, 0}, {1e300, 0, 0}, {0, 1, 0}})),
                 std::invalid_argument);
}

TEST(Hull, LatticeIsAllCoplanarFaces) {
    // Every outer lattice point lies on a face plane: only the corners are
    // extreme, whatever order the coplanar points arrive in.
    std::vector<std::array<double, 3>> pts;
    for (int k = 0; k < 6; ++k)
        for (int j = 0; j < 6; ++j)
            for (int i = 0; i < 6; ++i)
                pts.push_back({double(i), double(j), double(k)});
    std::shuffle(pts.begin(), pts.end(), std::mt19937_64(4));
    const ConvexHullResult r = convex_hull(hu_cloud(pts));
    EXPECT_EQ(r.mNumVertices, 8);
    EXPECT_EQ(r.mNumFacets, 12);
    EXPECT_DOUBLE_EQ(r.mVolume, 125.0);
    EXPECT_DOUBLE_EQ(r.mArea, 150.0);
    hu_expect_closed(r.mMesh);
}

// --- delaunay_3d ----------------------------------------------------------

TEST(Delaunay3d, FillsTheHullOfRandomPoints) {
    const auto pts = hu_random(1500, 21, false);
    const Mesh cloud = hu_cloud(pts);
    const Delaunay3dResult r = delaunay_3d(cloud);
    const ConvexHullResult h = convex_hull(cloud);
    EXPECT_NEAR(r.mVolume, h.mVolume, 1e-12 * h.mVolume);
    EXPECT_EQ(r.mNumHullFacets, h.mNumFacets);  // general position: no coplanar facets
    EXPECT_EQ(r.mNumBoundaryFacets, h.mNumFacets);
    EXPECT_EQ(r.mNumOpenEdges, 0);
    EXPECT_EQ(r.mNumNonManifoldEdges, 0);
    EXPECT_EQ(r.mNumDuplicates, 0);
    EXPECT_EQ(r.mNumTrimmed, 0);
    EXPECT_EQ(r.mNumUnused, 0);
    ASSERT_EQ(r.mMesh.NumPoints(), pts.size());
    ASSERT_EQ(r.mMesh.NumCellBlocks(), 1u);
    EXPECT_EQ(std::string(r.mMesh.Cells(0).Type()), "tetra");
    EXPECT_EQ(static_cast<std::int64_t>(r.mMesh.Cells(0).NumCells()), r.mNumTetrahedra);
    // The boundary facets are the hull's triangles.
    std::map<std::array<std::int64_t, 3>, int> uses;
    const std::int64_t* c = r.mMesh.Cells(0).Conn().As<std::int64_t>();
    for (std::size_t t = 0; t < r.mMesh.Cells(0).NumCells(); ++t) {
        EXPECT_LT(detail::orient3d(pts[c[4 * t]].data(), pts[c[4 * t + 1]].data(),
                                   pts[c[4 * t + 2]].data(), pts[c[4 * t + 3]].data()),
                  0.0);
        for (std::size_t k = 0; k < 4; ++k) {
            std::array<std::int64_t, 3> f{c[4 * t + (k + 1) % 4], c[4 * t + (k + 2) % 4],
                                          c[4 * t + (k + 3) % 4]};
            std::sort(f.begin(), f.end());
            ++uses[f];
        }
    }
    std::set<std::array<std::int64_t, 3>> got, want;
    for (const auto& [f, n] : uses)
        if (n == 1)
            got.insert(f);
    const std::int64_t* hc = h.mMesh.Cells(0).Conn().As<std::int64_t>();
    const std::int64_t* id = h.mMesh.PointData(kHullPointIdName).As<std::int64_t>();
    for (std::size_t t = 0; t < h.mMesh.Cells(0).NumCells(); ++t) {
        std::array<std::int64_t, 3> f{id[hc[3 * t]], id[hc[3 * t + 1]], id[hc[3 * t + 2]]};
        std::sort(f.begin(), f.end());
        want.insert(f);
    }
    EXPECT_EQ(got, want);
}

TEST(Delaunay3d, AlphaGivesABodyRatherThanTheHull) {
    // An L of lattice points: its hull fills the notch, alpha does not.
    std::vector<std::array<double, 3>> pts;
    for (int i = 0; i <= 8; ++i)
        for (int j = 0; j <= 8; ++j)
            for (int k = 0; k <= 2; ++k)
                if (i <= 4 || j <= 4)
                    pts.push_back({double(i), double(j), double(k)});
    const Mesh cloud = hu_cloud(pts);
    const Delaunay3dResult hull = delaunay_3d(cloud);
    EXPECT_NEAR(hull.mVolume, 2.0 * (64.0 - 8.0), 1e-9);
    const Delaunay3dResult body = delaunay_3d(cloud, {0.9});
    // The triangle across the inner corner has the circumradius of the cells.
    EXPECT_NEAR(body.mVolume, 2.0 * (64.0 - 16.0 + 0.5), 1e-9);
    EXPECT_GT(body.mNumTrimmed, 0);
    EXPECT_EQ(body.mNumTetrahedra + body.mNumTrimmed, hull.mNumTetrahedra);
    EXPECT_EQ(body.mNumOpenEdges, 0);
    EXPECT_EQ(body.mNumNonManifoldEdges, 0);
    EXPECT_EQ(body.mNumUnused, 0);
    EXPECT_THROW((void)delaunay_3d(cloud, {0.5}), std::invalid_argument);
}

TEST(Delaunay3d, ReportsWhereTheBodyTouchesItself) {
    // Two regular tetrahedra on either side of an edge: their circumradius is 0.612,
    // that of the wedges between them 0.707.
    const double x = std::sqrt(0.5);
    const Delaunay3dResult r = delaunay_3d(
        hu_cloud(
            {{0, 0, -0.5}, {0, 0, 0.5}, {x, -0.5, 0}, {x, 0.5, 0}, {-x, -0.5, 0}, {-x, 0.5, 0}}),
        {0.65});
    EXPECT_EQ(r.mNumTetrahedra, 2);
    EXPECT_NEAR(r.mVolume, std::sqrt(2.0) / 6.0, 1e-12);
    EXPECT_EQ(r.mNumNonManifoldEdges, 1);
    EXPECT_EQ(r.mWarnings.size(), 1u);
}

TEST(Delaunay3d, RefusesByName) {
    const auto why = [](const Mesh& rM, const Delaunay3dOptions& rO) {
        try {
            (void)delaunay_3d(rM, rO);
        } catch (const std::invalid_argument& rE) {
            return std::string(rE.what());
        }
        return std::string();
    };
    EXPECT_NE(why(hu_cloud(hu_random(50, 3, true)), {}).find("delaunay_2d"), std::string::npos);
    EXPECT_NE(why(hu_cloud(hu_random(50, 3, false)), {-1.0}).find("alpha"), std::string::npos);
    auto far = hu_random(10, 3, false);
    far[4][1] = 1e200;
    EXPECT_NE(why(hu_cloud(far), {}).find("point 4"), std::string::npos);
    far[4][1] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_NE(why(hu_cloud(far), {}).find("point 4"), std::string::npos);
    EXPECT_THROW((void)delaunay_3d(Mesh{}), std::invalid_argument);
}

// --- delaunay_2d with options ------------------------------------------------

namespace {

std::vector<std::int64_t> hu_ints(const NDArray& rA) {
    const std::int64_t* p = rA.As<std::int64_t>();
    return {p, p + rA.Size()};
}

/// The least angle (degrees) and longest edge of the triangles of block 0.
std::pair<double, double> hu_shape(const Mesh& rM) {
    double least = 180.0, longest = 0.0;
    const auto conn = hu_ints(rM.Cells(0).Conn());
    const double* p = rM.Points().As<double>();
    for (std::size_t t = 0; t < conn.size() / 3; ++t)
        for (std::size_t k = 0; k < 3; ++k) {
            const double* o = p + 3 * conn[3 * t + k];
            const double* a = p + 3 * conn[3 * t + (k + 1) % 3];
            const double* b = p + 3 * conn[3 * t + (k + 2) % 3];
            const double ux = a[0] - o[0], uy = a[1] - o[1], vx = b[0] - o[0], vy = b[1] - o[1];
            least = std::min(least, std::atan2(ux * vy - uy * vx, ux * vx + uy * vy) * 180.0 /
                                        3.14159265358979323846);
            longest = std::max(longest, std::hypot(ux, uy));
        }
    return {least, longest};
}

}  // namespace

TEST(Delaunay2dOptions, NoOptionEqualsThePlainCall) {
    const Mesh cloud = hu_cloud(hu_random(800, 5, false));
    const Delaunay2dResult plain = delaunay_2d(cloud);
    const Delaunay2dOptionsResult r = delaunay_2d(cloud, Delaunay2dOptions{});
    EXPECT_EQ(hu_ints(r.mMesh.Cells(0).Conn()), hu_ints(plain.mMesh.Cells(0).Conn()));
    EXPECT_EQ(r.mMesh.NumCellBlocks(), 1u);
    EXPECT_EQ(r.mNumTriangles, plain.mNumTriangles);
    EXPECT_EQ(r.mNumBoundary, plain.mNumBoundary);
    EXPECT_EQ(r.mNumDuplicates, plain.mNumDuplicates);
    EXPECT_EQ(r.mNumAdded + r.mNumTrimmed + r.mNumUnused + r.mNumConstraintEdges, 0);
    const auto [least, longest] = hu_shape(r.mMesh);
    EXPECT_NEAR(r.mLeastAngle, least, 1e-9);
    EXPECT_NEAR(r.mLongestEdge, longest, 1e-12);
}

TEST(Delaunay2dOptions, AlphaTrimsTheHullAndLoosePoints) {
    std::vector<std::array<double, 3>> pts;
    for (int i = 0; i <= 8; ++i)
        for (int j = 0; j <= 8; ++j)
            if (i <= 4 || j <= 4)
                pts.push_back({double(i), double(j), 0.0});
    pts.push_back({20.0, 20.0, 0.0});
    Delaunay2dOptions o;
    o.mAlpha = 0.8;
    const Delaunay2dOptionsResult r = delaunay_2d(hu_cloud(pts), o);
    // The one triangle across the inner corner has the circumradius of the others.
    EXPECT_EQ(r.mNumTriangles, 2 * (64 - 16) + 1);
    EXPECT_GT(r.mNumTrimmed, 0);
    EXPECT_EQ(r.mNumUnused, 1);
    EXPECT_EQ(r.mNumBoundary, 31);
    o.mAlpha = 0.5;
    EXPECT_THROW((void)delaunay_2d(hu_cloud(pts), o), std::invalid_argument);
}

TEST(Delaunay2dOptions, LinesAreRecoveredAsEdges) {
    auto pts = hu_random(400, 6, false);
    pts.push_back({-0.75, -0.5, 0.0});
    pts.push_back({0.75, 0.5, 0.0});
    pts.push_back({0.75, -0.5, 0.0});
    pts.push_back({0.0, 0.0, 0.0});  // on the first line
    pts.push_back({0.0, -0.9, 0.0});
    Mesh m = hu_cloud(pts);
    NDArray lines(DType::Int64, {std::size_t{2}, std::size_t{2}});
    const std::int64_t want[4] = {400, 401, 403, 404};
    std::copy(want, want + 4, lines.As<std::int64_t>());
    m.AddCellBlock("line", std::move(lines));
    Delaunay2dOptions o;
    o.mConstraints = true;
    const Delaunay2dOptionsResult r = delaunay_2d(m, o);
    ASSERT_EQ(r.mMesh.NumCellBlocks(), 2u);
    EXPECT_EQ(std::string(r.mMesh.Cells(1).Type()), "line");
    std::set<std::pair<std::int64_t, std::int64_t>> edges;
    const auto t = hu_ints(r.mMesh.Cells(0).Conn());
    for (std::size_t i = 0; i < t.size() / 3; ++i)
        for (std::size_t k = 0; k < 3; ++k)
            edges.insert(std::minmax(t[3 * i + k], t[3 * i + (k + 1) % 3]));
    const auto e = hu_ints(r.mMesh.Cells(1).Conn());
    ASSERT_EQ(static_cast<std::int64_t>(e.size() / 2), r.mNumConstraintEdges);
    EXPECT_GE(r.mNumConstraintEdges, 3);  // point 403 cuts the first line
    for (std::size_t i = 0; i < e.size() / 2; ++i)
        EXPECT_EQ(edges.count({e[2 * i], e[2 * i + 1]}), 1u);
    // Lines that cross are refused, naming the second.
    Mesh bad = hu_cloud(pts);
    NDArray cross(DType::Int64, {std::size_t{2}, std::size_t{2}});
    const std::int64_t x[4] = {400, 401, 402, 403};
    std::copy(x, x + 4, cross.As<std::int64_t>());
    cross.As<std::int64_t>()[3] = 404;
    bad.AddCellBlock("line", std::move(cross));
    EXPECT_NO_THROW((void)delaunay_2d(bad, o));
    Mesh worse = hu_cloud({{0, 0, 0}, {1, 1, 0}, {0, 1, 0}, {1, 0, 0}});
    NDArray diagonals(DType::Int64, {std::size_t{2}, std::size_t{2}});
    const std::int64_t d[4] = {0, 1, 2, 3};
    std::copy(d, d + 4, diagonals.As<std::int64_t>());
    worse.AddCellBlock("line", std::move(diagonals));
    try {
        (void)delaunay_2d(worse, o);
        FAIL() << "crossing lines were taken";
    } catch (const std::invalid_argument& rE) {
        EXPECT_NE(std::string(rE.what()).find("line cell 1"), std::string::npos);
    }
}

TEST(Delaunay2dOptions, RefinesToTheAngleAndTheSize) {
    // A terrain: z and a field linear in x, y come out linear.
    auto pts = hu_random(60, 7, false);
    pts.push_back({-1.5, -1.5, 0.0});
    pts.push_back({1.5, -1.5, 0.0});
    pts.push_back({1.5, 1.5, 0.0});
    pts.push_back({-1.5, 1.5, 0.0});
    for (auto& q : pts)
        q[2] = 2.0 * q[0] - q[1] + 3.0;
    Mesh m = hu_cloud(pts);
    NDArray f = NDArray(DType::Float32, {pts.size()});
    NDArray id = NDArray(DType::Int32, {pts.size()});
    for (std::size_t i = 0; i < pts.size(); ++i) {
        f.As<float>()[i] = static_cast<float>(pts[i][0]);
        id.As<std::int32_t>()[i] = 7;
    }
    m.AddPointData("f", std::move(f));
    m.AddPointData("id", std::move(id));
    Delaunay2dOptions o;
    o.mMinAngle = 25.0;
    o.mMaxSize = 0.3;
    const Delaunay2dOptionsResult r = delaunay_2d(m, o);
    EXPECT_GT(r.mNumAdded, 0);
    EXPECT_EQ(r.mNumUnresolved, 0);
    EXPECT_EQ(r.mNumForced, 0);
    EXPECT_TRUE(r.mWarnings.empty());
    const auto [least, longest] = hu_shape(r.mMesh);
    EXPECT_GE(least, 25.0 - 1e-9);
    EXPECT_LE(longest, 0.3);
    const double* p = r.mMesh.Points().As<double>();
    ASSERT_EQ(r.mMesh.NumPoints(), pts.size() + static_cast<std::size_t>(r.mNumAdded));
    for (std::size_t i = 0; i < r.mMesh.NumPoints(); ++i) {
        EXPECT_NEAR(p[3 * i + 2], 2.0 * p[3 * i] - p[3 * i + 1] + 3.0, 1e-12);
        EXPECT_NEAR(detail::read_double(r.mMesh.PointData("f"), i), p[3 * i], 1e-6);
        EXPECT_EQ(detail::read_int(r.mMesh.PointData("id"), i), 7);
    }
    // The input's points come first, as they were.
    for (std::size_t i = 0; i < pts.size(); ++i)
        for (std::size_t k = 0; k < 3; ++k)
            EXPECT_EQ(p[3 * i + k], pts[i][k]);
    // A budget too small is said.
    o.mMaxPoints = 5;
    const Delaunay2dOptionsResult few = delaunay_2d(m, o);
    EXPECT_EQ(few.mNumAdded, 5);
    EXPECT_GT(few.mNumUnresolved, 0);
    EXPECT_EQ(few.mWarnings.size(), 1u);
}

TEST(Delaunay2dOptions, EverythingAtOnce) {
    // An L, its notch trimmed, a line kept across it, refined.
    std::vector<std::array<double, 3>> pts;
    for (int i = 0; i <= 16; ++i)
        for (int j = 0; j <= 16; ++j)
            if (i <= 8 || j <= 8)
                pts.push_back({0.5 * i, 0.5 * j, 0.0});
    Mesh m = hu_cloud(pts);
    const auto find = [&](double X, double Y) {
        for (std::size_t i = 0; i < pts.size(); ++i)
            if (pts[i][0] == X && pts[i][1] == Y)
                return static_cast<std::int64_t>(i);
        return std::int64_t{-1};
    };
    NDArray line(DType::Int64, {std::size_t{1}, std::size_t{2}});
    line.As<std::int64_t>()[0] = find(0.0, 0.0);
    line.As<std::int64_t>()[1] = find(4.0, 4.0);
    ASSERT_GE(line.As<std::int64_t>()[0], 0);
    ASSERT_GE(line.As<std::int64_t>()[1], 0);
    m.AddCellBlock("line", std::move(line));
    Delaunay2dOptions o;
    o.mAlpha = 0.4;
    o.mConstraints = true;
    o.mMinAngle = 20.0;
    o.mMaxSize = 0.45;
    const Delaunay2dOptionsResult r = delaunay_2d(m, o);
    const auto t = hu_ints(r.mMesh.Cells(0).Conn());
    const double* p = r.mMesh.Points().As<double>();
    double area = 0.0;
    for (std::size_t i = 0; i < t.size() / 3; ++i) {
        const double *a = p + 3 * t[3 * i], *b = p + 3 * t[3 * i + 1], *c = p + 3 * t[3 * i + 2];
        const double twice = detail::orient2d(a, b, c);
        EXPECT_GT(twice, 0.0);
        area += 0.5 * twice;
    }
    EXPECT_NEAR(area, 48.125, 1e-9);  // with the triangle across the inner corner
    EXPECT_LE(r.mLongestEdge, 0.45);
    // The line's pieces still go from one end to the other.
    const auto e = hu_ints(r.mMesh.Cells(1).Conn());
    double length = 0.0;
    for (std::size_t i = 0; i < e.size() / 2; ++i)
        length += std::hypot(p[3 * e[2 * i]] - p[3 * e[2 * i + 1]],
                             p[3 * e[2 * i] + 1] - p[3 * e[2 * i + 1] + 1]);
    EXPECT_GT(e.size() / 2, 10u);
    EXPECT_NEAR(length, std::hypot(4.0, 4.0), 1e-9);
}

TEST(Delaunay2dOptions, RefusesOptionsOutOfRange) {
    const Mesh cloud = hu_cloud(hu_random(20, 5, false));
    for (const Delaunay2dOptions& o :
         {Delaunay2dOptions{-1.0}, Delaunay2dOptions{0.0, false, 60.0},
          Delaunay2dOptions{0.0, false, 0.0, -1.0}, Delaunay2dOptions{0.0, false, 0.0, 0.0, -1}})
        EXPECT_THROW((void)delaunay_2d(cloud, o), std::invalid_argument);
}
