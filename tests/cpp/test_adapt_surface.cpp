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

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/benchmark/mesh_digest.hpp"
#include "../../src/cpp/src/detail/surface_classify.hpp"
#include "../../src/cpp/src/detail/surface_envelope.hpp"
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/adapt_surface.hpp"
#include "meshioplusplus/operations/find_intersections.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/surface.hpp"

using namespace meshioplusplus;
using meshioplusplus::detail::Vec3;

namespace {

std::uint64_t ads_digest(const Mesh& rM) {
    bench::MeshDigest d;
    d.Of(rM);
    return d.Value();
}

Vec3 ads_point(const Mesh& rM, std::int64_t V) {
    const std::size_t dim = rM.PointDim();
    Vec3 out{0.0, 0.0, 0.0};
    for (std::size_t d = 0; d < dim; ++d)
        out[d] = detail::read_double(rM.Points(), static_cast<std::size_t>(V) * dim + d);
    return out;
}

std::vector<std::array<std::int64_t, 3>> ads_triangles(const Mesh& rM) {
    std::vector<std::array<std::int64_t, 3>> out;
    for (std::size_t b = 0; b < rM.NumCellBlocks(); ++b) {
        const auto cells = rM.Cells(b);
        if (cells.Type() != "triangle")
            continue;
        for (std::size_t c = 0; c < cells.NumCells(); ++c)
            out.push_back({detail::read_int(cells.Conn(), 3 * c),
                           detail::read_int(cells.Conn(), 3 * c + 1),
                           detail::read_int(cells.Conn(), 3 * c + 2)});
    }
    return out;
}

/// No directed edge twice, one fan at each point, and @p Open edges on one face.
void expect_manifold(const Mesh& rM, bool Closed) {
    std::map<std::array<std::int64_t, 2>, int> uses;
    std::map<std::int64_t, std::map<std::int64_t, std::int64_t>> link;
    for (const auto& t : ads_triangles(rM))
        for (std::size_t k = 0; k < 3; ++k) {
            EXPECT_EQ((++uses[{t[k], t[(k + 1) % 3]}]), 1);
            link[t[k]][t[(k + 1) % 3]] = t[(k + 2) % 3];
        }
    std::size_t open = 0;
    for (const auto& [e, n] : uses)
        open += uses.count({e[1], e[0]}) == 0;
    EXPECT_EQ(open == 0, Closed);
    for (const auto& [v, next] : link) {
        // From the vertex nothing leads to, or anywhere in a ring.
        std::int64_t at = next.begin()->first;
        for (const auto& [a, b] : next) {
            const bool led = std::any_of(next.begin(), next.end(), [&, first = a](const auto& rL) {
                return rL.second == first;
            });
            if (!led)
                at = a;
        }
        std::size_t steps = 0;
        while (steps < next.size() && next.count(at) != 0) {
            at = next.at(at);
            ++steps;
        }
        EXPECT_EQ(steps, next.size()) << "vertex " << v;
    }
}

/// The box [0, 1]^3 as N x N x 2 triangles a side, wound outward.
Mesh ads_box(int N) {
    std::vector<std::vector<double>> p;
    std::map<std::array<int, 3>, std::int64_t> id;
    std::vector<std::vector<std::int64_t>> t;
    const auto at = [&](std::array<int, 3> I) {
        const auto [it, fresh] = id.emplace(I, static_cast<std::int64_t>(p.size()));
        if (fresh)
            p.push_back({double(I[0]) / N, double(I[1]) / N, double(I[2]) / N});
        return it->second;
    };
    for (std::size_t axis = 0; axis < 3; ++axis)
        for (int side = 0; side < 2; ++side)
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j) {
                    const auto corner = [&](int A, int B) {
                        std::array<int, 3> c{};
                        c[axis] = side * N;
                        c[(axis + 1) % 3] = i + A;
                        c[(axis + 2) % 3] = j + B;
                        return at(c);
                    };
                    const std::int64_t a = corner(0, 0), b = corner(1, 0), c = corner(1, 1),
                                       d = corner(0, 1);
                    if (side == 1) {
                        t.push_back({a, b, c});
                        t.push_back({a, c, d});
                    } else {
                        t.push_back({a, c, b});
                        t.push_back({a, d, c});
                    }
                }
    return mt::make_mesh(p, "triangle", t);
}

NDArray ads_ids(const std::vector<std::int64_t>& rV, std::size_t Cols = 1) {
    NDArray out = Cols == 1 ? NDArray::Uninit(DType::Int64, {rV.size()})
                            : NDArray::Uninit(DType::Int64, {rV.size() / Cols, Cols});
    std::copy(rV.begin(), rV.end(), out.As<std::int64_t>());
    return out;
}

/// The promises every result keeps.
void expect_kept(const Mesh& rIn, const AdaptSurfaceResult& rR, bool Closed) {
    expect_manifold(rR.mMesh, Closed);
    EXPECT_LE(rR.mMaxDeviation, rR.mHausd);
    // The distance again, by the envelope's own measure on independent objects.
    detail::SurfaceEnvelope other;
    std::vector<Vec3> points;
    for (std::size_t v = 0; v < rIn.NumPoints(); ++v)
        points.push_back(ads_point(rIn, static_cast<std::int64_t>(v)));
    std::vector<double> xyz;
    for (std::size_t v = 0; v < rR.mMesh.NumPoints(); ++v)
        for (const double x : ads_point(rR.mMesh, static_cast<std::int64_t>(v)))
            xyz.push_back(x);
    const auto faces = ads_triangles(rIn);
    other.Build(points, faces, std::vector<std::int32_t>(faces.size(), 0), rR.mHausd, 1.0);
    EXPECT_LE(other.Deviation(xyz, ads_triangles(rR.mMesh)), rR.mHausd);
}

}  // namespace

TEST(AdaptSurface, ASphereGetsTheSizeItsCurvatureAsks) {
    for (const int level : {2, 4}) {
        const Mesh in = mt::icosphere(level, 1.0);
        AdaptSurfaceOptions o;
        o.mHausd = 0.01;
        const AdaptSurfaceResult r = adapt_surface(in, o);
        expect_kept(in, r, true);
        EXPECT_GE(r.mMinAngleAfter, 30.0);
        EXPECT_EQ(r.mNumBelowMinAngle, 0);
        EXPECT_TRUE(r.mWarnings.empty());
        // sqrt(6 error / curvature) with half of hausd for the error: 0.17
        // long, so about 4 pi / (sqrt(3) / 4 0.17^2) triangles.
        EXPECT_GT(r.mNumTrianglesAfter, 500);
        EXPECT_LT(r.mNumTrianglesAfter, 1500);
    }
}

TEST(AdaptSurface, ABoxKeepsItsCornersAndEdges) {
    for (const int n : {1, 10}) {
        const Mesh in = ads_box(n);
        const AdaptSurfaceResult r = adapt_surface(in);
        expect_kept(in, r, true);
        EXPECT_EQ(r.mNumCorners, 8);
        EXPECT_EQ(r.mNumChains, 12);
        EXPECT_EQ(r.mNumPatches, 6);
        EXPECT_GE(r.mMinAngleAfter, 30.0);
        EXPECT_NEAR(r.mAreaAfter, 6.0, 1e-12);
        std::size_t corners = 0;
        for (std::size_t v = 0; v < r.mMesh.NumPoints(); ++v) {
            const Vec3 p = ads_point(r.mMesh, static_cast<std::int64_t>(v));
            corners +=
                std::all_of(p.begin(), p.end(), [](double X) { return X == 0.0 || X == 1.0; });
        }
        EXPECT_EQ(corners, 8u);
    }
}

TEST(AdaptSurface, NeedlesOfACadCylinderAreGone) {
    std::vector<std::vector<double>> p{{0.0, 0.0, 0.0}, {0.0, 0.0, 2.0}};
    std::vector<std::vector<std::int64_t>> t;
    const int n = 48;
    for (int i = 0; i < n; ++i) {
        const double a = 2.0 * 3.14159265358979 * i / n;
        p.push_back({std::cos(a), std::sin(a), 0.0});
        p.push_back({std::cos(a), std::sin(a), 2.0});
        const std::int64_t lo = 2 + 2 * i, next = 2 + 2 * ((i + 1) % n);
        t.push_back({lo, next, next + 1});
        t.push_back({lo, next + 1, lo + 1});
        t.push_back({0, next, lo});
        t.push_back({1, lo + 1, next + 1});
    }
    const Mesh in = mt::make_mesh(p, "triangle", t);
    AdaptSurfaceOptions o;
    o.mHausd = 0.02;
    const AdaptSurfaceResult r = adapt_surface(in, o);
    expect_kept(in, r, true);
    EXPECT_LT(r.mMinAngleBefore, 5.0);
    EXPECT_GE(r.mMinAngleAfter, 25.0);
    EXPECT_EQ(r.mNumPatches, 3);
}

// The cap of this cylinder is a square grid pressed into a circle: at the four
// corners of the square its cells are thinner than hausd, between the cap and the
// wall. They belong to the cap, so each rim is one smooth loop.
TEST(AdaptSurface, ThinCellsOfACapStayWithTheCap) {
    const Mesh in = extract_surface(cylinder(0.5, 1.6, 64, 3));
    const AdaptSurfaceResult r = adapt_surface(in, AdaptSurfaceOptions{});
    EXPECT_EQ(r.mNumCorners, 4);  // two chains a loop
    EXPECT_EQ(r.mNumChains, 4);
    EXPECT_EQ(r.mNumPatches, 3);
    EXPECT_LT(r.mNumTrianglesAfter, 6000);  // 12,250 with four finer strips
    EXPECT_GE(r.mMinAngleAfter, 29.9);
}

TEST(AdaptSurface, TheOpenBoundaryIsARidge) {
    const Mesh in = mt::open_cylinder(24, 12, 1.0, 2.0);
    AdaptSurfaceOptions o;
    o.mHausd = 0.02;
    const AdaptSurfaceResult r = adapt_surface(in, o);
    expect_kept(in, r, false);
    EXPECT_GE(r.mMinAngleAfter, 30.0);
    // Held bit for bit when asked.
    o.mPreserveBoundary = true;
    const AdaptSurfaceResult held = adapt_surface(in, o);
    expect_kept(in, held, false);
    const auto rim = [](const Mesh& rM) {
        std::map<std::array<std::int64_t, 2>, int> uses;
        for (const auto& t : ads_triangles(rM))
            for (std::size_t k = 0; k < 3; ++k)
                ++uses[{std::min(t[k], t[(k + 1) % 3]), std::max(t[k], t[(k + 1) % 3])}];
        std::vector<std::array<Vec3, 2>> out;
        for (const auto& [e, n] : uses)
            if (n == 1) {
                std::array<Vec3, 2> x{ads_point(rM, e[0]), ads_point(rM, e[1])};
                std::sort(x.begin(), x.end());
                out.push_back(x);
            }
        std::sort(out.begin(), out.end());
        return out;
    };
    EXPECT_EQ(rim(held.mMesh), rim(in));
}

TEST(AdaptSurface, RegionsMaterialsAndDataSurvive) {
    Mesh in = ads_box(8);
    const auto faces = ads_triangles(in);
    const std::size_t nt = faces.size();
    // x < 0.5 on the bottom is a cell region; the edge x = 1, y = 1 a side region; the
    // plane z = 1 a point region; the material splits the box at y = 0.25.
    std::vector<std::int64_t> cell, side, point;
    std::vector<std::int32_t> material;
    std::vector<double> temperature, flux;
    for (std::size_t f = 0; f < nt; ++f) {
        Vec3 c{0.0, 0.0, 0.0};
        for (const std::int64_t v : faces[f])
            c = detail::vec3_add(c, detail::vec3_scale(ads_point(in, v), 1.0 / 3.0));
        if (c[2] == 0.0 && c[0] < 0.5)
            cell.push_back(static_cast<std::int64_t>(f));
        for (std::size_t k = 0; k < 3; ++k) {
            const Vec3 a = ads_point(in, faces[f][k]), b = ads_point(in, faces[f][(k + 1) % 3]);
            if (a[0] == 1.0 && b[0] == 1.0 && a[1] == 1.0 && b[1] == 1.0)
                side.insert(side.end(),
                            {static_cast<std::int64_t>(f), static_cast<std::int64_t>(k)});
        }
        material.push_back(c[1] < 0.25 ? 7 : 9);
        flux.push_back(c[1] < 0.25 ? 1.5 : 2.5);
    }
    for (std::size_t v = 0; v < in.NumPoints(); ++v) {
        const Vec3 p = ads_point(in, static_cast<std::int64_t>(v));
        temperature.push_back(p[0] + 2.0 * p[1] - p[2]);
        if (p[2] == 1.0)
            point.push_back(static_cast<std::int64_t>(v));
    }
    in.AddRegion(Region("half", RegionKind::Cell, 2, 4, ads_ids(cell)));
    in.AddRegion(Region("edge", RegionKind::Side, 1, 5, ads_ids(side, 2)));
    in.AddRegion(Region("top", RegionKind::Point, 0, 6, ads_ids(point)));
    in.AddRegion(Region("none", RegionKind::Cell, 2, 8, ads_ids({})));
    in.AddPointData("T", mt::data_array(temperature));
    in.AddCellData("medit:ref", {mt::int_data_array(material)});
    in.AddCellData("flux", {mt::data_array(flux)});
    const AdaptSurfaceResult r = adapt_surface(in);
    const Mesh& m = r.mMesh;
    expect_kept(in, r, true);
    EXPECT_TRUE(r.mWarnings.empty());
    EXPECT_GE(r.mMinAngleAfter, 25.0);

    const auto out = ads_triangles(m);
    std::vector<double> area(out.size());
    double low = 0.0, half = 0.0, edge = 0.0;
    for (std::size_t f = 0; f < out.size(); ++f) {
        std::array<Vec3, 3> q{ads_point(m, out[f][0]), ads_point(m, out[f][1]),
                              ads_point(m, out[f][2])};
        area[f] = 0.5 * detail::vec3_norm(detail::vec3_cross(detail::vec3_sub(q[1], q[0]),
                                                             detail::vec3_sub(q[2], q[0])));
        const std::int64_t ref = detail::read_int(m.CellData("medit:ref", 0), f);
        EXPECT_EQ(detail::read_double(m.CellData("flux", 0), f), ref == 7 ? 1.5 : 2.5);
        low += ref == 7 ? area[f] : 0.0;
    }
    EXPECT_NEAR(low, 1.0 + 4.0 * 0.25, 1e-12);
    const Region& r_half = m.Region(m.FindRegion("half", RegionKind::Cell));
    EXPECT_EQ(r_half.mTag, 4);
    for (std::size_t i = 0; i < r_half.NumEntries(); ++i)
        half += area[static_cast<std::size_t>(r_half.Entries()[i])];
    EXPECT_NEAR(half, 0.5, 1e-12);
    const Region& r_edge = m.Region(m.FindRegion("edge", RegionKind::Side));
    for (std::size_t i = 0; i < r_edge.NumEntries(); ++i) {
        const auto& t = out[static_cast<std::size_t>(r_edge.Entries()[2 * i])];
        const auto k = static_cast<std::size_t>(r_edge.Entries()[2 * i + 1]);
        const Vec3 a = ads_point(m, t[k]), b = ads_point(m, t[(k + 1) % 3]);
        for (std::size_t d = 0; d < 2; ++d) {
            EXPECT_EQ(a[d], 1.0);
            EXPECT_EQ(b[d], 1.0);
        }
        edge += std::fabs(a[2] - b[2]);
    }
    EXPECT_NEAR(edge, 2.0, 1e-12);  // both faces on the edge
    std::size_t top = 0;
    for (std::size_t v = 0; v < m.NumPoints(); ++v) {
        const Vec3 p = ads_point(m, static_cast<std::int64_t>(v));
        top += p[2] == 1.0;
        EXPECT_NEAR(detail::read_double(m.PointData("T"), v), p[0] + 2.0 * p[1] - p[2], 1e-12);
    }
    EXPECT_EQ(m.Region(m.FindRegion("top", RegionKind::Point)).NumEntries(), top);
    EXPECT_EQ(m.Region(m.FindRegion("none", RegionKind::Cell)).NumEntries(), 0u);
}

TEST(AdaptSurface, LineAndVertexCellsStayOnTheSurface) {
    Mesh in = mt::plane_grid(12);
    std::vector<std::int64_t> line;
    for (int i = 2; i < 10; ++i)
        line.insert(line.end(), {i * 13 + 5, (i + 1) * 13 + 5});
    in.AddCellBlock("line", ads_ids(line, 2));
    in.AddCellBlock("vertex", [] {
        NDArray v = NDArray::Uninit(DType::Int64, {std::size_t{1}, std::size_t{1}});
        v.As<std::int64_t>()[0] = 3 * 13 + 9;
        return v;
    }());
    const AdaptSurfaceResult r = adapt_surface(in);
    EXPECT_TRUE(r.mWarnings.empty());
    ASSERT_EQ(r.mMesh.NumCellBlocks(), 3u);
    const auto lines = r.mMesh.Cells(1);
    ASSERT_EQ(lines.Type(), "line");
    std::map<std::array<std::int64_t, 2>, int> uses;
    for (const auto& t : ads_triangles(r.mMesh))
        for (std::size_t k = 0; k < 3; ++k)
            ++uses[{std::min(t[k], t[(k + 1) % 3]), std::max(t[k], t[(k + 1) % 3])}];
    double length = 0.0;
    for (std::size_t c = 0; c < lines.NumCells(); ++c) {
        const std::int64_t a = detail::read_int(lines.Conn(), 2 * c);
        const std::int64_t b = detail::read_int(lines.Conn(), 2 * c + 1);
        EXPECT_EQ(uses.count({std::min(a, b), std::max(a, b)}), 1u);
        EXPECT_EQ(ads_point(r.mMesh, a)[0], 5.0);
        length += std::fabs(ads_point(r.mMesh, a)[1] - ads_point(r.mMesh, b)[1]);
    }
    EXPECT_NEAR(length, 8.0, 1e-12);
    EXPECT_EQ(ads_point(r.mMesh, detail::read_int(r.mMesh.Cells(2).Conn(), 0)),
              (Vec3{9.0, 3.0, 0.0}));
}

TEST(AdaptSurface, SizesHoldAndFrozenPointsStay) {
    Mesh in = mt::icosphere(3, 1.0);
    AdaptSurfaceOptions o;
    o.mHausd = 0.02;
    o.mSizeArray = "h";
    std::vector<double> h;
    for (std::size_t v = 0; v < in.NumPoints(); ++v)
        h.push_back(ads_point(in, static_cast<std::int64_t>(v))[2] > 0.5 ? 0.05 : 1.0);
    in.AddPointData("h", mt::data_array(h));
    o.mFrozen.assign(in.NumPoints(), 0);
    o.mFrozen[17] = 1;
    const AdaptSurfaceResult r = adapt_surface(in, o);
    expect_kept(in, r, true);
    bool found = false;
    std::size_t near = 0, far = 0;
    for (std::size_t v = 0; v < r.mMesh.NumPoints(); ++v) {
        const Vec3 p = ads_point(r.mMesh, static_cast<std::int64_t>(v));
        found = found || p == ads_point(in, 17);
        near += p[2] > 0.5;
        far += p[2] < -0.5;
    }
    EXPECT_TRUE(found);
    EXPECT_GT(near, 5 * far);
    // hmin and hmax bound them.
    AdaptSurfaceOptions fixed;
    fixed.mHausd = 0.02;
    fixed.mHmin = fixed.mHmax = 0.1;
    const AdaptSurfaceResult even = adapt_surface(in, fixed);
    double sum = 0.0;
    std::size_t edges = 0;
    for (const auto& t : ads_triangles(even.mMesh))
        for (std::size_t k = 0; k < 3; ++k, ++edges)
            sum += detail::vec3_norm(detail::vec3_sub(ads_point(even.mMesh, t[k]),
                                                      ads_point(even.mMesh, t[(k + 1) % 3])));
    EXPECT_NEAR(sum / static_cast<double>(edges), 0.1, 0.02);
    // The input's own sizes: about as many triangles.
    AdaptSurfaceOptions own;
    own.mSizing = AdaptSurfaceSizing::Input;
    const AdaptSurfaceResult same = adapt_surface(in, own);
    EXPECT_NEAR(static_cast<double>(same.mNumTrianglesAfter), 1280.0, 300.0);
}

TEST(AdaptSurface, PlanarMeshesQuadsAndEveryPassOff) {
    // A 2-D mesh of quads: triangles in, triangles out, still 2-D.
    std::vector<std::vector<double>> p;
    std::vector<std::vector<std::int64_t>> q;
    for (int j = 0; j <= 6; ++j)
        for (int i = 0; i <= 6; ++i)
            p.push_back({double(i), 0.1 * j});
    for (std::int64_t j = 0; j < 6; ++j)
        for (std::int64_t i = 0; i < 6; ++i)
            q.push_back({7 * j + i, 7 * j + i + 1, 7 * j + i + 8, 7 * j + i + 7});
    const Mesh quads = mt::make_mesh(p, "quad", q);
    const AdaptSurfaceResult r = adapt_surface(quads);
    EXPECT_EQ(r.mMesh.PointDim(), 2u);
    EXPECT_EQ(r.mNumTrianglesBefore, 72);
    EXPECT_NEAR(r.mAreaAfter, 3.6, 1e-12);
    EXPECT_GE(r.mMinAngleAfter, 30.0);
    expect_manifold(r.mMesh, false);

    AdaptSurfaceOptions off;
    off.mEnableCollapse = off.mEnableSplit = off.mEnableSwap = off.mEnableSmooth = false;
    off.mMinAngle = 0.0;
    const Mesh ball = mt::icosphere(2, 1.0);
    const Mesh same = adapt_surface(ball, off).mMesh;
    ASSERT_EQ(same.NumPoints(), ball.NumPoints());
    for (std::size_t i = 0; i < 3 * ball.NumPoints(); ++i)
        EXPECT_EQ(detail::read_double(same.Points(), i), detail::read_double(ball.Points(), i));
    EXPECT_EQ(ads_triangles(same), ads_triangles(ball));
}

TEST(AdaptSurface, NonManifoldInputKeepsItsJunction) {
    // Three half-planes on one line.
    std::vector<std::vector<double>> p;
    std::vector<std::vector<std::int64_t>> t;
    for (int j = 0; j <= 8; ++j)
        p.push_back({0.0, 0.0, 0.25 * j});
    for (int s = 0; s < 3; ++s) {
        const double a = 2.0 * 3.14159265358979 * s / 3.0;
        for (int i = 1; i <= 4; ++i)
            for (int j = 0; j <= 8; ++j)
                p.push_back({0.25 * i * std::cos(a), 0.25 * i * std::sin(a), 0.25 * j});
        const auto at = [&](int I, int J) {
            return static_cast<std::int64_t>(I == 0 ? J : 9 + s * 36 + (I - 1) * 9 + J);
        };
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 8; ++j) {
                t.push_back({at(i, j), at(i + 1, j), at(i + 1, j + 1)});
                t.push_back({at(i, j), at(i + 1, j + 1), at(i, j + 1)});
            }
    }
    const AdaptSurfaceResult r = adapt_surface(mt::make_mesh(p, "triangle", t));
    EXPECT_NEAR(r.mAreaAfter, 6.0, 1e-9);
    EXPECT_GE(r.mMinAngleAfter, 30.0);
    std::map<std::array<std::int64_t, 2>, int> uses;
    for (const auto& f : ads_triangles(r.mMesh))
        for (std::size_t k = 0; k < 3; ++k)
            ++uses[{std::min(f[k], f[(k + 1) % 3]), std::max(f[k], f[(k + 1) % 3])}];
    double junction = 0.0;
    for (const auto& [e, n] : uses) {
        EXPECT_LE(n, 3);
        if (n == 3)
            junction += detail::vec3_norm(
                detail::vec3_sub(ads_point(r.mMesh, e[0]), ads_point(r.mMesh, e[1])));
    }
    EXPECT_NEAR(junction, 2.0, 1e-12);
}

TEST(AdaptSurface, OutputIsDeterministic) {
    AdaptSurfaceOptions o;
    o.mHausd = 0.005;
    const Mesh in = mt::open_cylinder(30, 10, 1.0, 1.5);
    EXPECT_EQ(ads_digest(adapt_surface(in, o).mMesh), ads_digest(adapt_surface(in, o).mMesh));
}

TEST(AdaptSurface, RefusesBadInputByName) {
    const Mesh ball = mt::icosphere(1, 1.0);
    const auto why = [](const Mesh& rM, const AdaptSurfaceOptions& rO) {
        try {
            (void)adapt_surface(rM, rO);
        } catch (const std::invalid_argument& rE) {
            return std::string(rE.what());
        }
        return std::string();
    };
    EXPECT_NE(why(mt::tet_mesh(), {}).find("extract_surface"), std::string::npos);
    EXPECT_NE(why(mt::triangle6_mesh(), {}).find("linearize"), std::string::npos);
    EXPECT_NE(why(mt::line_mesh(), {}).find("2-D cells"), std::string::npos);
    AdaptSurfaceOptions o;
    o.mHgrad = 0.9;
    EXPECT_NE(why(ball, o).find("hgrad"), std::string::npos);
    o = {};
    o.mSizeArray = "nope";
    EXPECT_NE(why(ball, o).find("size_array 'nope'"), std::string::npos);
    o = {};
    o.mMinAngle = 61.0;
    EXPECT_NE(why(ball, o).find("min_angle"), std::string::npos);
    o = {};
    o.mHmin = 2.0;
    o.mHmax = 1.0;
    EXPECT_NE(why(ball, o).find("hmin"), std::string::npos);
    o = {};
    o.mFrozen = {1};
    EXPECT_NE(why(ball, o).find("frozen"), std::string::npos);
    EXPECT_THROW((void)adapt_surface_sizing_from_name("curvature"), std::invalid_argument);
    EXPECT_EQ(adapt_surface_sizing_from_name("input"), AdaptSurfaceSizing::Input);
}

// A scan's needles have normals of their own: with a least height they take a
// neighbour's, and the fold beside them stays where the thicker faces differ.
TEST(SurfaceClassify, ThinFacesAndShortFoldsAreNoFeatures) {
    // Two unit squares folded by 90 degrees along x = 0 .. 1 at y = 0, z = 0; a needle
    // on the first square whose point is lifted a little.
    detail::SurfaceClassifyInput in;
    in.mPoints = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0},          {0, 1, 0},
                  {1, 0, 1}, {0, 0, 1}, {0.5, 0.505, 0.005}};
    in.mFaces = {{0, 1, 2}, {0, 2, 6}, {2, 3, 6}, {0, 6, 3}, {1, 0, 5}, {1, 5, 4}};
    in.mLabel.assign(in.mFaces.size(), 0);
    const auto folds = [](const detail::SurfaceClassification& rC) {
        return rC.mRidgeEdges.size();
    };
    // 6 boundary edges, the fold, and the needle's own.
    EXPECT_GT(folds(detail::classify_surface(in)), 7u);
    in.mThinHeight = 0.05;
    const detail::SurfaceClassification thin = detail::classify_surface(in);
    EXPECT_EQ(folds(thin), 7u);
    EXPECT_EQ(thin.mNumPatches, 2);
    in.mThinHeight = 0.0;

    // A small tent on a plane: its folds go with a least length, the boundary stays.
    detail::SurfaceClassifyInput tent;
    tent.mPoints = {{-5, -5, 0},  {5, -5, 0},  {5, 5, 0},    {-5, 5, 0}, {-.1, -.1, 0},
                    {.1, -.1, 0}, {.1, .1, 0}, {-.1, .1, 0}, {0, 0, 0.2}};
    tent.mFaces = {{0, 1, 5}, {0, 5, 4}, {1, 2, 6}, {1, 6, 5}, {2, 3, 7}, {2, 7, 6},
                   {3, 0, 4}, {3, 4, 7}, {4, 5, 8}, {5, 6, 8}, {6, 7, 8}, {7, 4, 8}};
    tent.mLabel.assign(tent.mFaces.size(), 0);
    EXPECT_EQ(folds(detail::classify_surface(tent)), 12u);
    tent.mLeastFeature = 3.0;
    EXPECT_EQ(folds(detail::classify_surface(tent)), 4u);
    // A label among them keeps the run.
    tent.mLabel[8] = 1;
    EXPECT_EQ(folds(detail::classify_surface(tent)), 12u);
}

TEST(SurfaceEnvelope, BoundsBothWaysPatchByPatch) {
    // The unit square in two patches, split at x = 0.5.
    std::vector<Vec3> p{{0, 0, 0}, {.5, 0, 0}, {1, 0, 0}, {0, 1, 0}, {.5, 1, 0}, {1, 1, 0}};
    detail::SurfaceEnvelope e;
    EXPECT_TRUE(e.Empty());
    e.Build(p, {{0, 1, 4}, {0, 4, 3}, {1, 2, 5}, {1, 5, 4}}, {0, 0, 1, 1}, 0.1, std::sqrt(2.0));
    EXPECT_FALSE(e.Empty());
    Vec3 at;
    ASSERT_TRUE(e.Project({0.9, 0.5, 0.3}, 0, at));
    EXPECT_NEAR(at[0], 0.5, 1e-15);
    EXPECT_FALSE(e.Project({0.9, 0.5, 0.3}, 7, at));
    const auto lifted = [&](double Z) {
        return detail::FaceCorners{Vec3{0, 0, Z}, Vec3{.5, 0, Z}, Vec3{.5, 1, Z}};
    };
    EXPECT_TRUE(e.Contains({lifted(0.08)}, {0}));
    EXPECT_FALSE(e.Contains({lifted(0.12)}, {0}));
    EXPECT_FALSE(e.Contains({lifted(0.0)}, {1}));  // near the surface, on another patch
    // Taking a face away uncovers what it covered.
    const detail::FaceCorners a{p[0], p[1], p[4]}, b{p[0], p[4], p[3]};
    EXPECT_TRUE(e.Covers({a, b}, {a, b}));
    EXPECT_FALSE(e.Covers({a, b}, {a}));
    std::vector<double> xyz;
    for (const Vec3& q : p)
        xyz.insert(xyz.end(), {q[0], q[1], 0.03});
    EXPECT_NEAR(e.Deviation(xyz, {{0, 1, 4}, {0, 4, 3}, {1, 2, 5}, {1, 5, 4}}), 0.03, 1e-15);
}

// Two wavy sheets of different triangles, closer than hausd: each may move by
// hausd, so nothing but the option keeps them from passing through each other.
TEST(AdaptSurface, SheetsCloserThanTheBoundStayApart) {
    constexpr double gap = 0.02;
    std::vector<std::vector<double>> p;
    std::vector<std::vector<std::int64_t>> t;
    for (int sheet = 0; sheet < 2; ++sheet) {
        const int n = sheet == 0 ? 24 : 31;
        const auto base = static_cast<std::int64_t>(p.size());
        for (int j = 0; j <= n; ++j)
            for (int i = 0; i <= n; ++i) {
                const double x = static_cast<double>(i) / n, y = static_cast<double>(j) / n;
                p.push_back({x, y, 0.05 * std::sin(9.0 * x) * std::cos(8.0 * y) + gap * sheet});
            }
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) {
                const std::int64_t a = base + j * (n + 1) + i, d = a + n + 1;
                t.push_back({a, a + 1, d + 1});
                t.push_back({a, d + 1, d});
            }
    }
    const Mesh sheets = mt::make_mesh(p, "triangle", t);
    ASSERT_TRUE(find_intersections(sheets).mClean);
    AdaptSurfaceOptions o;
    o.mHausd = 3.0 * gap;
    const AdaptSurfaceResult free = adapt_surface(sheets, o);
    EXPECT_EQ(free.mNumRejectedByIntersection, 0);
    EXPECT_GT(find_intersections(free.mMesh).mNumPairs, 0);
    o.mAvoidIntersections = true;
    const AdaptSurfaceResult apart = adapt_surface(sheets, o);
    EXPECT_TRUE(find_intersections(apart.mMesh).mClean);
    EXPECT_GT(apart.mNumRejectedByIntersection, 0);
    EXPECT_LT(apart.mNumTrianglesAfter, apart.mNumTrianglesBefore);
    EXPECT_LE(apart.mMaxDeviation, 3.0 * gap);
    // One hausd apart they stay so too.
    o.mHausd = gap;
    EXPECT_TRUE(find_intersections(adapt_surface(sheets, o).mMesh).mClean);
}
