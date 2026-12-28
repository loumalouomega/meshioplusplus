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
// The signed-distance kernel, tested against CLOSED-FORM distance fields with no
// grid anywhere in the picture.
//
// That separation is the point. Once a distance is sampled on a generated
// lattice, a wrong distance and a wrong lattice look identical from the outside;
// here the expected answer is an expression, so a failure says which.
//
// `ASharpSpikeIsWhereTheNaiveSignFails` is the fixture that matters. It
// demonstrates the standard mistake -- taking the sign from the nearest
// TRIANGLE's normal rather than the nearest FEATURE's pseudonormal -- rather
// than asserting the correct answer and hoping.
//
// Finding the right fixture took two attempts, and the first one is worth
// recording: a *reentrant* corner does NOT expose the bug. At the L-solid's
// concave edge both incident faces give the correct sign, so the naive method
// passes there. The failure needs two incident faces whose normals are nearly
// opposite, which is a sharp spike, not a notch.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/point_triangle.hpp"
#include "meshioplusplus/detail/surface_distance.hpp"
#include "meshioplusplus/operations/sdf.hpp"
#include "meshioplusplus/operations/voxelize.hpp"

using meshioplusplus::Mesh;
using meshioplusplus::NDArray;
using meshioplusplus::sample_distance;
using meshioplusplus::SdfSign;
using meshioplusplus::SurfaceDistanceOptions;
using meshioplusplus::SurfaceQuality;
namespace d = meshioplusplus::detail;

namespace {

// --- fixtures ---------------------------------------------------------------

// A closed prism over a counter-clockwise xy polygon, wound outward: the bottom
// cap reversed, the top cap as given, and one outward quad per footprint edge.
Mesh prism(const std::vector<std::array<double, 2>>& rFootprint, double Lo, double Hi) {
    const std::size_t n = rFootprint.size();
    std::vector<std::vector<double>> pts;
    for (std::size_t i = 0; i < n; ++i)
        pts.push_back({rFootprint[i][0], rFootprint[i][1], Lo});
    for (std::size_t i = 0; i < n; ++i)
        pts.push_back({rFootprint[i][0], rFootprint[i][1], Hi});

    std::vector<std::vector<std::int64_t>> tris;
    const auto b = [](std::size_t i) { return static_cast<std::int64_t>(i); };
    const auto t = [n](std::size_t i) { return static_cast<std::int64_t>(n + i); };
    for (std::size_t k = 1; k + 1 < n; ++k) {
        tris.push_back({b(0), b(k + 1), b(k)});  // bottom: reversed, so -z is out
        tris.push_back({t(0), t(k), t(k + 1)});  // top: as given, so +z is out
    }
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t j = (i + 1) % n;
        tris.push_back({b(i), b(j), t(j)});
        tris.push_back({b(i), t(j), t(i)});
    }
    return mt::make_mesh(std::move(pts), "triangle", std::move(tris));
}

Mesh box_mesh(double Half) {
    return prism({{{-Half, -Half}}, {{Half, -Half}}, {{Half, Half}}, {{-Half, Half}}}, -Half,
                 Half);
}

// The L: the square [0,2]^2 with the quadrant x>1 and y>1 removed, extruded to
// z in [0,1]. The reentrant edge runs vertically through (1, 1).
Mesh l_solid() {
    return prism({{{0.0, 0.0}}, {{2.0, 0.0}}, {{2.0, 1.0}}, {{1.0, 1.0}}, {{1.0, 2.0}},
                  {{0.0, 2.0}}},
                 0.0, 1.0);
}

bool l_solid_contains(const d::Vec3& rP) {
    if (!(rP[0] > 0.0 && rP[0] < 2.0 && rP[1] > 0.0 && rP[1] < 2.0 && rP[2] > 0.0 && rP[2] < 1.0))
        return false;
    return !(rP[0] > 1.0 && rP[1] > 1.0);
}

// A UV sphere. Coarse on purpose: the tessellation error is then large enough to
// state a bound on, rather than hiding a real error underneath it.
Mesh uv_sphere(double Radius, std::size_t Rings, std::size_t Sectors) {
    std::vector<std::vector<double>> pts;
    const double pi = 3.14159265358979323846;
    pts.push_back({0.0, 0.0, Radius});
    for (std::size_t r = 1; r < Rings; ++r) {
        const double theta = pi * static_cast<double>(r) / static_cast<double>(Rings);
        for (std::size_t s = 0; s < Sectors; ++s) {
            const double phi = 2.0 * pi * static_cast<double>(s) / static_cast<double>(Sectors);
            pts.push_back({Radius * std::sin(theta) * std::cos(phi),
                           Radius * std::sin(theta) * std::sin(phi), Radius * std::cos(theta)});
        }
    }
    pts.push_back({0.0, 0.0, -Radius});
    const std::int64_t south = static_cast<std::int64_t>(pts.size()) - 1;
    const auto id = [Sectors](std::size_t r, std::size_t s) {
        return static_cast<std::int64_t>(1 + (r - 1) * Sectors + (s % Sectors));
    };

    std::vector<std::vector<std::int64_t>> tris;
    for (std::size_t s = 0; s < Sectors; ++s)
        tris.push_back({0, id(1, s), id(1, s + 1)});
    for (std::size_t r = 1; r + 1 < Rings; ++r)
        for (std::size_t s = 0; s < Sectors; ++s) {
            tris.push_back({id(r, s), id(r + 1, s), id(r + 1, s + 1)});
            tris.push_back({id(r, s), id(r + 1, s + 1), id(r, s + 1)});
        }
    for (std::size_t s = 0; s < Sectors; ++s)
        tris.push_back({south, id(Rings - 1, s + 1), id(Rings - 1, s)});
    return mt::make_mesh(std::move(pts), "triangle", std::move(tris));
}

// --- analytic fields --------------------------------------------------------

/// The exact signed distance to an axis-aligned box of half-extent `h`.
double box_sdf(const d::Vec3& rP, double Half) {
    d::Vec3 q{{std::fabs(rP[0]) - Half, std::fabs(rP[1]) - Half, std::fabs(rP[2]) - Half}};
    const d::Vec3 outside{{q[0] > 0.0 ? q[0] : 0.0, q[1] > 0.0 ? q[1] : 0.0,
                           q[2] > 0.0 ? q[2] : 0.0}};
    const double inside = std::min(std::max(q[0], std::max(q[1], q[2])), 0.0);
    return d::vec3_norm(outside) + inside;
}

// --- helpers ----------------------------------------------------------------

NDArray as_array(const std::vector<d::Vec3>& rPts) {
    NDArray a = NDArray::Uninit(meshioplusplus::DType::Float64, {rPts.size(), std::size_t{3}});
    double* dst = a.As<double>();
    for (std::size_t i = 0; i < rPts.size(); ++i)
        for (std::size_t k = 0; k < 3; ++k)
            dst[i * 3 + k] = rPts[i][k];
    return a;
}

// A grid of query points over a box, deliberately offset off the half-integers
// so no query lands exactly on a facet.
std::vector<d::Vec3> sample_lattice(double Lo, double Hi, std::size_t N) {
    std::vector<d::Vec3> out;
    for (std::size_t i = 0; i < N; ++i)
        for (std::size_t j = 0; j < N; ++j)
            for (std::size_t k = 0; k < N; ++k) {
                const auto c = [&](std::size_t t) {
                    return Lo + (Hi - Lo) * (static_cast<double>(t) + 0.317) /
                                    static_cast<double>(N);
                };
                out.push_back({{c(i), c(j), c(k)}});
            }
    return out;
}

/// The classic mistake, implemented on purpose: nearest triangle, then that
/// triangle's own normal. Used only to show that the reentrant-corner test
/// distinguishes it from the real thing.
double naive_face_normal_sdf(const d::TriangleSoup& rSoup, const d::Vec3& rP) {
    double best = std::numeric_limits<double>::infinity();
    std::size_t best_t = 0;
    d::PointTriangleHit best_hit;
    for (std::size_t t = 0; t < rSoup.NumTriangles(); ++t) {
        const d::PointTriangleHit hit = d::closest_point_on_triangle(
            rP, rSoup.mCorners[t * 3], rSoup.mCorners[t * 3 + 1], rSoup.mCorners[t * 3 + 2]);
        if (hit.mDistanceSq < best) {
            best = hit.mDistanceSq;
            best_t = t;
            best_hit = hit;
        }
    }
    const d::Vec3 n =
        d::vec3_cross(d::vec3_sub(rSoup.mCorners[best_t * 3 + 1], rSoup.mCorners[best_t * 3]),
                      d::vec3_sub(rSoup.mCorners[best_t * 3 + 2], rSoup.mCorners[best_t * 3]));
    const double side = d::vec3_dot(d::vec3_sub(rP, best_hit.mPoint), n);
    return side < 0.0 ? -std::sqrt(best) : std::sqrt(best);
}

}  // namespace

// --- the closest-point primitive --------------------------------------------

TEST(PointTriangle, EveryRegionIsReachedAndCorrect) {
    const d::Vec3 a{{0.0, 0.0, 0.0}};
    const d::Vec3 b{{1.0, 0.0, 0.0}};
    const d::Vec3 c{{0.0, 1.0, 0.0}};

    struct Case {
        d::Vec3 mQuery;
        d::TriangleFeature mFeature;
        d::Vec3 mClosest;
    };
    const Case cases[] = {
        {{{-1.0, -1.0, 0.0}}, d::TriangleFeature::VertexA, {{0.0, 0.0, 0.0}}},
        {{{2.0, -1.0, 0.0}}, d::TriangleFeature::VertexB, {{1.0, 0.0, 0.0}}},
        {{{-1.0, 2.0, 0.0}}, d::TriangleFeature::VertexC, {{0.0, 1.0, 0.0}}},
        {{{0.5, -1.0, 0.0}}, d::TriangleFeature::EdgeAB, {{0.5, 0.0, 0.0}}},
        {{{1.0, 1.0, 0.0}}, d::TriangleFeature::EdgeBC, {{0.5, 0.5, 0.0}}},
        {{{-1.0, 0.5, 0.0}}, d::TriangleFeature::EdgeCA, {{0.0, 0.5, 0.0}}},
        {{{0.25, 0.25, 1.0}}, d::TriangleFeature::Face, {{0.25, 0.25, 0.0}}},
    };
    for (const Case& k : cases) {
        const d::PointTriangleHit hit = d::closest_point_on_triangle(k.mQuery, a, b, c);
        EXPECT_EQ(static_cast<int>(hit.mFeature), static_cast<int>(k.mFeature));
        for (std::size_t i = 0; i < 3; ++i)
            EXPECT_NEAR(hit.mPoint[i], k.mClosest[i], 1e-15);
        EXPECT_NEAR(hit.mDistanceSq, d::vec3_norm_sq(d::vec3_sub(k.mQuery, k.mClosest)), 1e-15);
    }
}

TEST(PointTriangle, AnObtuseTriangleDefeatsTheClampedProjection) {
    // The point of Ericson's region classification: for an obtuse triangle the
    // "project onto the plane and clamp the barycentrics" shortcut lands on the
    // wrong edge. This query is nearest to edge AB, and a clamped projection
    // would place it on BC.
    const d::Vec3 a{{0.0, 0.0, 0.0}};
    const d::Vec3 b{{4.0, 0.0, 0.0}};
    const d::Vec3 c{{3.9, 0.2, 0.0}};
    const d::Vec3 p{{2.0, -1.0, 0.0}};
    const d::PointTriangleHit hit = d::closest_point_on_triangle(p, a, b, c);
    EXPECT_EQ(static_cast<int>(hit.mFeature), static_cast<int>(d::TriangleFeature::EdgeAB));
    EXPECT_NEAR(hit.mPoint[0], 2.0, 1e-15);
    EXPECT_NEAR(hit.mPoint[1], 0.0, 1e-15);
}

TEST(PointTriangle, ADegenerateTriangleYieldsAFiniteAnswer) {
    // Zero area: the face branch would divide by zero, and a NaN then wins every
    // comparison in a min-reduction rather than losing it.
    const d::Vec3 a{{0.0, 0.0, 0.0}};
    const d::Vec3 b{{1.0, 0.0, 0.0}};
    const d::Vec3 c{{2.0, 0.0, 0.0}};  // collinear
    const d::PointTriangleHit hit = d::closest_point_on_triangle({{1.0, 3.0, 0.0}}, a, b, c);
    EXPECT_TRUE(std::isfinite(hit.mDistanceSq));
    EXPECT_NEAR(hit.mDistanceSq, 9.0, 1e-12);
}

// --- analytic distance fields -----------------------------------------------

TEST(SurfaceDistance, BoxDistanceIsExactEverywhere) {
    // A box's surface is represented exactly by triangles, so there is no
    // tessellation error to hide behind: the answer must match the closed form.
    const double half = 1.0;
    const Mesh box = box_mesh(half);
    const std::vector<d::Vec3> queries = sample_lattice(-2.0, 2.0, 9);
    const NDArray got = sample_distance(box, as_array(queries));
    const double* v = got.As<double>();
    for (std::size_t i = 0; i < queries.size(); ++i)
        EXPECT_NEAR(v[i], box_sdf(queries[i], half), 1e-12)
            << "at (" << queries[i][0] << ", " << queries[i][1] << ", " << queries[i][2] << ")";
}

TEST(SurfaceDistance, AChunkBoundaryChangesNoDistance) {
    // `sample_distance` reads its points 4,096 at a time: around a multiple of
    // that, in 2-D and in 3-D, every point has the distance it has alone, the
    // corner and edge points two triangles share included.
    const Mesh box = box_mesh(1.0);
    constexpr std::size_t chunk = 4096;
    for (const std::size_t dim : {std::size_t{2}, std::size_t{3}}) {
        std::mt19937 rng(17);
        NDArray all(meshioplusplus::DType::Float64, {2 * chunk + 1, dim});
        double* p = all.As<double>();
        for (std::size_t i = 0; i < 2 * chunk + 1; ++i)
            for (std::size_t k = 0; k < dim; ++k)
                p[i * dim + k] = i % 5 == 0   ? (rng() % 2 ? 1.0 : -1.0)  // a corner or an edge
                                 : i % 5 == 1 ? 0.0                       // on a face's diagonal
                                              : double(rng() % 4000) / 1000.0 - 2.0;
        const NDArray whole = sample_distance(box, all);
        ASSERT_EQ(whole.Size(), 2 * chunk + 1);
        for (std::size_t i = 0; i < whole.Size(); i += 97) {
            const d::Vec3 x{p[i * dim], p[i * dim + 1], dim == 3 ? p[i * dim + 2] : 0.0};
            EXPECT_NEAR(whole.As<double>()[i], box_sdf(x, 1.0), 1e-12);
        }
        for (const std::size_t n : {std::size_t{0}, std::size_t{1}, chunk - 1, chunk, chunk + 1}) {
            // The last n points: their chunks start elsewhere.
            NDArray tail(meshioplusplus::DType::Float64, {n, dim});
            std::copy(p + (2 * chunk + 1 - n) * dim, p + (2 * chunk + 1) * dim, tail.As<double>());
            const NDArray got = sample_distance(box, tail);
            ASSERT_EQ(got.Size(), n);
            for (std::size_t i = 0; i < n; ++i)
                ASSERT_EQ(got.As<double>()[i], whole.As<double>()[2 * chunk + 1 - n + i])
                    << n << " points of dimension " << dim << ", point " << i;
        }
    }
}

TEST(SurfaceDistance, QueryClosestPointsReturnsTheActualNearestPointOnABox) {
    // The whole reason query_closest_points exists rather than reusing
    // query_distances: a caller (remesh_volume's warp step) needs the actual
    // point, not just how far away it is. A box gives a closed-form nearest
    // point exactly (a straight axis-aligned projection onto whichever face is
    // nearest), so this is checkable to machine precision, not just plausible.
    const double half = 1.0;
    const Mesh box = box_mesh(half);
    const d::TriangleSoup soup = d::build_triangle_soup(box, "");
    const SurfaceDistanceOptions opts;
    const d::DistanceQuery query = d::build_distance_query(soup, opts);

    // Outside, off the +x face: nearest point is the straight projection.
    const d::Vec3 outside{{2.0, 0.3, 0.2}};
    // Inside, off-center: nearest point is still the straight projection onto
    // whichever face is closest (here +x, since 1 - 0.2 < the other five gaps).
    const d::Vec3 inside{{0.2, -0.1, 0.05}};
    const std::vector<d::Vec3> queries = {outside, inside};
    const std::vector<d::ClosestPointHit> hits = d::query_closest_points(query, queries);
    ASSERT_EQ(hits.size(), 2u);

    ASSERT_TRUE(hits[0].mFound);
    EXPECT_NEAR(hits[0].mPoint[0], 1.0, 1e-12);
    EXPECT_NEAR(hits[0].mPoint[1], 0.3, 1e-12);
    EXPECT_NEAR(hits[0].mPoint[2], 0.2, 1e-12);
    EXPECT_NEAR(hits[0].mDistance, 1.0, 1e-12);  // |2 - 1|
    EXPECT_GE(hits[0].mSourceCell, 0);

    ASSERT_TRUE(hits[1].mFound);
    EXPECT_NEAR(hits[1].mPoint[0], 1.0, 1e-12);
    EXPECT_NEAR(hits[1].mPoint[1], -0.1, 1e-12);
    EXPECT_NEAR(hits[1].mPoint[2], 0.05, 1e-12);
    EXPECT_NEAR(hits[1].mDistance, 0.8, 1e-12);  // |1 - 0.2|
}

TEST(SurfaceDistance, QueryClosestPointsAgreesWithQueryDistancesOnWhichTriangleIsNearest) {
    // The two functions share sd_nearest_triangle, so they cannot disagree
    // about which triangle is nearest -- checked here via the source-cell id
    // and the (unsigned) distance, on a fixture with genuine tie-break
    // structure (a UV sphere: many equidistant-ish facets).
    const double r = 1.0;
    const Mesh sphere = uv_sphere(r, 12, 24);
    const d::TriangleSoup soup = d::build_triangle_soup(sphere, "");
    const SurfaceDistanceOptions opts;
    const d::DistanceQuery query = d::build_distance_query(soup, opts);
    const std::vector<d::Vec3> queries = sample_lattice(-2.0, 2.0, 5);

    const std::vector<d::DistanceHit> dist_hits = d::query_distances(query, queries, opts);
    const std::vector<d::ClosestPointHit> point_hits = d::query_closest_points(query, queries);
    ASSERT_EQ(dist_hits.size(), point_hits.size());
    for (std::size_t i = 0; i < queries.size(); ++i) {
        ASSERT_TRUE(point_hits[i].mFound) << "index " << i;
        EXPECT_EQ(point_hits[i].mSourceCell, dist_hits[i].mSourceCell) << "index " << i;
        EXPECT_NEAR(point_hits[i].mDistance, std::fabs(dist_hits[i].mSignedDistance), 1e-12)
            << "index " << i;
    }
}

TEST(SurfaceDistance, SphereDistanceMatchesTheAnalyticFieldWithinTessellationError) {
    const double r = 1.0;
    const Mesh sphere = uv_sphere(r, 24, 48);
    const std::vector<d::Vec3> queries = sample_lattice(-2.0, 2.0, 7);
    const NDArray got = sample_distance(sphere, as_array(queries));
    const double* v = got.As<double>();
    // A UV sphere is inscribed, so its facets sit slightly inside the true
    // surface; the chord sagitta bounds the error.
    const double pi = 3.14159265358979323846;
    const double tol = r * (1.0 - std::cos(pi / 24.0)) + 1e-9;
    for (std::size_t i = 0; i < queries.size(); ++i) {
        const double want = d::vec3_norm(queries[i]) - r;
        EXPECT_NEAR(v[i], want, tol) << "at index " << i;
        if (std::fabs(want) > tol) {
            EXPECT_EQ(v[i] < 0.0, want < 0.0) << "sign at index " << i;
        }
    }
}

TEST(SurfaceDistance, ASharpSpikeIsWhereTheNaiveSignFails) {
    // The whole reason the pseudonormal exists, and it takes the right fixture
    // to show it. A *reentrant* corner does not: at the L's concave edge both
    // incident faces happen to give the correct sign, so the naive method passes
    // there and an earlier version of this test proved nothing.
    //
    // The failure needs two incident faces whose normals are nearly OPPOSITE,
    // which is what a sharp spike has. This sliver prism's tip subtends about
    // 1.7 degrees, so its two side faces point almost exactly -y and +y. For a
    // query just off the tip, whichever of the two the nearest-triangle search
    // happens to return decides the sign -- and one of them is wrong.
    const Mesh spike = prism({{{0.0, 0.0}}, {{10.0, 0.0}}, {{10.0, 0.3}}}, 0.0, 1.0);
    const d::TriangleSoup soup = d::build_triangle_soup(spike, "");

    // A fan of points just outside the tip, sweeping the direction from which
    // they approach it.
    std::vector<d::Vec3> queries;
    const double pi = 3.14159265358979323846;
    for (int a = 0; a < 24; ++a) {
        const double theta = pi * (0.5 + static_cast<double>(a) / 24.0);  // up and to the left
        queries.push_back({{0.05 * std::cos(theta), 0.05 * std::sin(theta), 0.5}});
    }

    const NDArray got = sample_distance(spike, as_array(queries));
    const double* v = got.As<double>();

    std::size_t naive_wrong = 0;
    for (std::size_t i = 0; i < queries.size(); ++i) {
        // Every one of these is outside: they sit on a circle about the tip, in
        // the half-plane the solid does not occupy.
        EXPECT_GT(v[i], 0.0) << "pseudonormal sign wrong at (" << queries[i][0] << ", "
                             << queries[i][1] << ")";
        if (naive_face_normal_sdf(soup, queries[i]) < 0.0)
            ++naive_wrong;
    }
    EXPECT_GT(naive_wrong, 0u)
        << "the fixture does not distinguish the pseudonormal from the face normal";
}

TEST(SurfaceDistance, SignIsCorrectThroughoutTheLSolid) {
    const Mesh solid = l_solid();
    const std::vector<d::Vec3> queries = sample_lattice(-0.5, 2.5, 11);
    const NDArray got = sample_distance(solid, as_array(queries));
    const double* v = got.As<double>();
    for (std::size_t i = 0; i < queries.size(); ++i)
        EXPECT_EQ(v[i] < 0.0, l_solid_contains(queries[i]))
            << "at (" << queries[i][0] << ", " << queries[i][1] << ", " << queries[i][2] << ")";
}

TEST(SurfaceDistance, WindingNumberAgreesWithThePseudonormalOnAClosedSurface) {
    const Mesh solid = l_solid();
    const std::vector<d::Vec3> queries = sample_lattice(-0.5, 2.5, 7);
    SurfaceDistanceOptions wn;
    wn.mSign = SdfSign::WindingNumber;
    const NDArray a = sample_distance(solid, as_array(queries));
    const NDArray b = sample_distance(solid, as_array(queries), wn);
    const double* va = a.As<double>();
    const double* vb = b.As<double>();
    for (std::size_t i = 0; i < queries.size(); ++i) {
        EXPECT_NEAR(std::fabs(va[i]), std::fabs(vb[i]), 1e-12) << i;
        EXPECT_EQ(va[i] < 0.0, vb[i] < 0.0) << "sign disagreement at index " << i;
    }
}

TEST(SurfaceDistance, UnsignedIsAlwaysNonNegative) {
    SurfaceDistanceOptions un;
    un.mSign = SdfSign::Unsigned;
    const NDArray got = sample_distance(l_solid(), as_array(sample_lattice(-0.5, 2.5, 5)), un);
    const double* v = got.As<double>();
    for (std::size_t i = 0; i < got.Size(); ++i)
        EXPECT_GE(v[i], 0.0);
}

// --- the accelerator must not be observable ---------------------------------

TEST(SurfaceDistance, TheBucketSizeDoesNotChangeTheAnswer) {
    // The reason every comparison is totally ordered on (distance, triangle id).
    // `mGridCellSize` sized the bucket grid the tree replaced (ABI 40) and is
    // ignored since; it must stay so. A cube axis-aligned with the query
    // lattice is chosen deliberately: its
    // coplanar triangle pairs are exactly equidistant from the points above them,
    // so ties are constant rather than rare. A fixture that avoids ties would
    // test nothing here.
    const Mesh box = box_mesh(1.0);
    const std::vector<d::Vec3> queries = sample_lattice(-2.0, 2.0, 7);
    const NDArray reference = sample_distance(box, as_array(queries));

    for (double cell : {0.1, 0.37, 1.0, 4.0}) {
        SurfaceDistanceOptions o;
        o.mGridCellSize = cell;
        const NDArray got = sample_distance(box, as_array(queries), o);
        ASSERT_EQ(got.Size(), reference.Size());
        const double* a = got.As<double>();
        const double* b = reference.As<double>();
        for (std::size_t i = 0; i < got.Size(); ++i)
            ASSERT_EQ(a[i], b[i]) << "cell size " << cell << " changed the distance at " << i;
    }
}

TEST(SurfaceDistance, TheNearestCellIsAlsoInvariantToTheBucketSize) {
    // The distance can be invariant while the *identity* of the winning triangle
    // is not, which is what would break sdf:closest_cell. Ties are what expose it.
    const Mesh box = box_mesh(1.0);
    Mesh query = box_mesh(1.0);
    SurfaceDistanceOptions base;
    base.mRecordClosestCell = true;
    const auto ids = [&](double Cell) {
        SurfaceDistanceOptions o = base;
        o.mGridCellSize = Cell;
        const meshioplusplus::SurfaceDistanceResult r =
            meshioplusplus::distance_to_surface(query, box, o);
        const NDArray& a = r.mMesh.PointData("sdf:closest_cell");
        std::vector<std::int64_t> out(a.Size());
        for (std::size_t i = 0; i < a.Size(); ++i)
            out[i] = a.As<std::int64_t>()[i];
        return out;
    };
    const std::vector<std::int64_t> reference = ids(0.0);
    for (double cell : {0.13, 0.5, 3.0})
        EXPECT_EQ(ids(cell), reference) << "cell size " << cell << " changed the nearest cell";
}

namespace {

// The nearest triangle by scanning every triangle under the search's total
// order (distance squared, triangle id): what the accelerated search must
// return, bit for bit, whatever it skips.
struct BruteNearest {
    std::int64_t mTri = -1;
    d::PointTriangleHit mHit;
};

BruteNearest brute_nearest(const d::TriangleSoup& rSoup, const d::Vec3& rQ) {
    BruteNearest best;
    double best_d2 = std::numeric_limits<double>::infinity();
    for (std::size_t t = 0; t < rSoup.NumTriangles(); ++t) {
        const d::PointTriangleHit hit = d::closest_point_on_triangle(
            rQ, rSoup.mCorners[3 * t], rSoup.mCorners[3 * t + 1], rSoup.mCorners[3 * t + 2]);
        const auto ti = static_cast<std::int64_t>(t);
        if (hit.mDistanceSq < best_d2 || (hit.mDistanceSq == best_d2 && ti < best.mTri)) {
            best_d2 = hit.mDistanceSq;
            best.mTri = ti;
            best.mHit = hit;
        }
    }
    return best;
}

// Random triangles, small and large, some degenerate, around @p rCentre.
Mesh random_soup(std::size_t N, double Spread, const d::Vec3& rCentre, std::uint32_t Seed) {
    std::mt19937 rng(Seed);
    const auto uni = [&](double Lo, double Hi) {
        return Lo + (Hi - Lo) * (static_cast<double>(rng()) / 4294967295.0);
    };
    std::vector<std::vector<double>> pts;
    std::vector<std::vector<std::int64_t>> tris;
    for (std::size_t t = 0; t < N; ++t) {
        const double size = t % 7 == 0 ? 0.5 * Spread : 0.02 * Spread;
        const d::Vec3 c{rCentre[0] + uni(-Spread, Spread), rCentre[1] + uni(-Spread, Spread),
                        rCentre[2] + uni(-Spread, Spread)};
        for (int k = 0; k < 3; ++k)
            pts.push_back({c[0] + (t % 11 == 0 ? 0.0 : uni(-size, size)),
                           c[1] + (t % 11 == 0 ? 0.0 : uni(-size, size)), c[2] + uni(-size, size)});
        const auto b = static_cast<std::int64_t>(3 * t);
        tris.push_back({b, b + 1, b + 2});
    }
    return mt::make_mesh(std::move(pts), "triangle", std::move(tris));
}

// A sphere's points cubed componentwise (shifted to [0, 2] first): tiny
// triangles at one corner, large ones at the other.
Mesh graded_sphere() {
    const Mesh sphere = uv_sphere(1.0, 24, 48);
    std::vector<std::vector<double>> pts;
    const double* p = sphere.Points().As<double>();
    for (std::size_t i = 0; i < sphere.NumPoints(); ++i) {
        std::vector<double> q(3);
        for (int k = 0; k < 3; ++k) {
            const double x = p[3 * i + k] + 1.0;  // [0, 2]
            q[static_cast<std::size_t>(k)] = x * x * x - 3.0;
        }
        pts.push_back(std::move(q));
    }
    std::vector<std::vector<std::int64_t>> tris;
    const auto block = sphere.Cells(0);
    const std::int64_t* c = block.Conn().As<std::int64_t>();
    for (std::size_t t = 0; t < block.NumCells(); ++t)
        tris.push_back({c[3 * t], c[3 * t + 1], c[3 * t + 2]});
    return mt::make_mesh(std::move(pts), "triangle", std::move(tris));
}

void expect_brute_force_agreement(const Mesh& rSurface, const std::vector<d::Vec3>& rQueries,
                                  double Cell) {
    const d::TriangleSoup soup = d::build_triangle_soup(rSurface, "");
    SurfaceDistanceOptions o;
    o.mGridCellSize = Cell;
    const d::DistanceQuery query = d::build_distance_query(soup, o);
    const std::vector<d::SurfaceProjection> got = d::query_surface_projections(query, rQueries);
    const std::vector<d::ClosestPointHit> closest = d::query_closest_points(query, rQueries);
    ASSERT_EQ(got.size(), rQueries.size());
    for (std::size_t i = 0; i < rQueries.size(); ++i) {
        const BruteNearest want = brute_nearest(soup, rQueries[i]);
        ASSERT_EQ(got[i].mTriangle, want.mTri) << "cell " << Cell << ", query " << i;
        for (int k = 0; k < 3; ++k) {
            ASSERT_EQ(got[i].mPoint[k], want.mHit.mPoint[k]) << "cell " << Cell << ", query " << i;
            ASSERT_EQ(closest[i].mPoint[k], want.mHit.mPoint[k]);
        }
        ASSERT_EQ(got[i].mDistance, std::sqrt(want.mHit.mDistanceSq));
        ASSERT_EQ(closest[i].mDistance, std::sqrt(want.mHit.mDistanceSq));
        ASSERT_EQ(got[i].mFeature, want.mHit.mFeature);
    }
}

}  // namespace

TEST(SurfaceDistance, TheSearchFindsWhatAScanOfEveryTriangleFinds) {
    // The tree prunes every node whose box is farther than the best hit
    // (roadmap 5.3); the answer must still be the minimum over every triangle
    // under the total order, ties included: near, deep inside, far outside,
    // around negative coordinates and far from the origin. The cell sizes are
    // the ignored `mGridCellSize` of the grid the tree replaced.
    std::mt19937 rng(7);
    const auto queries = [&](double Lo, double Hi, std::size_t N) {
        std::vector<d::Vec3> q(N);
        for (auto& p : q)
            for (double& c : p)
                c = Lo + (Hi - Lo) * (static_cast<double>(rng()) / 4294967295.0);
        return q;
    };
    struct Case {
        Mesh mSurface;
        std::vector<d::Vec3> mQueries;
    };
    std::vector<Case> cases;
    cases.push_back({box_mesh(1.0), sample_lattice(-3.0, 3.0, 9)});
    cases.push_back({uv_sphere(1.0, 16, 32), queries(-1.5, 1.5, 300)});
    cases.push_back({random_soup(400, 2.0, {-5.0, -7.0, -3.0}, 3), queries(-12.0, 4.0, 300)});
    cases.push_back({random_soup(200, 1.0, {1e4, -2e4, 3e4}, 5), queries(-1.0, 1.0, 50)});
    for (auto& rQ : cases.back().mQueries)
        rQ = {rQ[0] * 3.0 + 1e4, rQ[1] * 3.0 - 2e4, rQ[2] * 3.0 + 3e4};
    cases.push_back({graded_sphere(), queries(-4.0, 6.0, 300)});
    for (const Case& rCase : cases)
        for (double cell : {0.0, 0.013, 0.37, 5.0})
            expect_brute_force_agreement(rCase.mSurface, rCase.mQueries, cell);
}

TEST(SurfaceDistance, ABandStillReturnsTheNearestWithinIt) {
    // The band only stops nodes beyond it being opened: a query whose nearest
    // triangle is within the band gets exactly the unbanded answer, the rest
    // are clamped.
    const Mesh surface = random_soup(300, 2.0, {0.0, 0.0, 0.0}, 11);
    std::mt19937 rng(13);
    std::vector<d::Vec3> pts(400);
    for (auto& p : pts)
        for (double& c : p)
            c = -4.0 + 8.0 * (static_cast<double>(rng()) / 4294967295.0);
    SurfaceDistanceOptions unbanded;
    unbanded.mSign = SdfSign::Unsigned;
    SurfaceDistanceOptions banded = unbanded;
    banded.mBand = 0.4;
    const d::TriangleSoup soup = d::build_triangle_soup(surface, "");
    const d::DistanceQuery query = d::build_distance_query(soup, unbanded);
    const auto all = d::query_distances(query, pts, unbanded);
    const auto band = d::query_distances(query, pts, banded);
    std::size_t inside = 0;
    for (std::size_t i = 0; i < pts.size(); ++i) {
        if (all[i].mSignedDistance <= 0.4) {
            ++inside;
            EXPECT_EQ(band[i].mSignedDistance, all[i].mSignedDistance);
            EXPECT_EQ(band[i].mSourceCell, all[i].mSourceCell);
            EXPECT_TRUE(band[i].mInBand);
        } else {
            EXPECT_EQ(band[i].mSignedDistance, 0.4);
            EXPECT_EQ(band[i].mSourceCell, -1);
            EXPECT_FALSE(band[i].mInBand);
        }
    }
    EXPECT_GT(inside, 20u);
    EXPECT_LT(inside, pts.size());
}

TEST(SurfaceDistance, TheTreeHoldsEveryTriangleOnceInsideItsBoxes) {
    // The accelerator's own invariants: every triangle in exactly one leaf,
    // leaves of at most four, every box bounding its triangles' corners and
    // its children's boxes, and the same tree from the same soup.
    const d::TriangleSoup soup =
        d::build_triangle_soup(random_soup(997, 3.0, {1.0, -2.0, 0.5}, 17), "");
    const d::DistanceQuery query = d::build_distance_query(soup, SurfaceDistanceOptions{});
    const d::SurfaceBvh& bvh = query.mBvh;
    ASSERT_EQ(bvh.mOrder.size(), soup.NumTriangles());
    std::vector<int> seen(soup.NumTriangles(), 0);
    for (std::size_t i = 0; i < bvh.mNodes.size(); ++i) {
        const d::SurfaceBvhNode& node = bvh.mNodes[i];
        const auto inside = [&](const d::Vec3& rP) {
            for (int k = 0; k < 3; ++k)
                if (rP[k] < node.mLo[k] || rP[k] > node.mHi[k])
                    return false;
            return true;
        };
        for (std::int64_t j = 0; j < node.mCount; ++j) {
            const auto t =
                static_cast<std::size_t>(bvh.mOrder[static_cast<std::size_t>(node.mBegin + j)]);
            for (int c = 0; c < 3; ++c)
                ASSERT_TRUE(inside(soup.mCorners[3 * t + static_cast<std::size_t>(c)]));
            if (node.mRight < 0)
                ++seen[t];
        }
        if (node.mRight < 0) {
            EXPECT_LE(node.mCount, 4);
            continue;
        }
        const d::SurfaceBvhNode& left = bvh.mNodes[i + 1];
        const d::SurfaceBvhNode& right = bvh.mNodes[static_cast<std::size_t>(node.mRight)];
        EXPECT_EQ(left.mBegin, node.mBegin);
        EXPECT_EQ(left.mCount + right.mCount, node.mCount);
        EXPECT_EQ(right.mBegin, node.mBegin + left.mCount);
    }
    for (std::size_t t = 0; t < seen.size(); ++t)
        ASSERT_EQ(seen[t], 1) << "triangle " << t;
    const d::DistanceQuery again = d::build_distance_query(soup, SurfaceDistanceOptions{});
    EXPECT_EQ(again.mBvh.mOrder, bvh.mOrder);
}

// --- what is wrong with the surface -----------------------------------------

TEST(SurfaceDistance, WatertightCheckCountsTheDefects) {
    const SurfaceQuality closed = meshioplusplus::surface_watertight_check(box_mesh(1.0));
    EXPECT_TRUE(closed.mWatertight);
    EXPECT_EQ(closed.mBoundaryEdges, 0);
    EXPECT_EQ(closed.mNonManifoldEdges, 0);
    EXPECT_EQ(closed.mInconsistentPairs, 0);
    EXPECT_EQ(closed.mDegenerateTriangles, 0);

    // A single triangle is a sheet: three boundary edges, and it says so in
    // numbers rather than as a bare "not watertight".
    const Mesh sheet = mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, "triangle", {{0, 1, 2}});
    const SurfaceQuality open = meshioplusplus::surface_watertight_check(sheet);
    EXPECT_FALSE(open.mWatertight);
    EXPECT_EQ(open.mBoundaryEdges, 3);
}

TEST(SurfaceDistance, WatertightCheckErrorModeThrowsByName) {
    const Mesh sheet = mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, "triangle", {{0, 1, 2}});
    SurfaceDistanceOptions o;
    o.mWatertightCheck = meshioplusplus::SdfWatertightCheck::Error;
    try {
        sample_distance(sheet, as_array({{{5.0, 5.0, 5.0}}}), o);
        FAIL() << "the watertight check did not refuse";
    } catch (const std::invalid_argument& e) {
        EXPECT_NE(std::string(e.what()).find("boundary edge"), std::string::npos) << e.what();
    }
}

TEST(SurfaceDistance, AVolumeMeshIsRefusedByName) {
    try {
        meshioplusplus::surface_watertight_check(mt::tet_mesh());
        FAIL() << "a volume mesh was accepted as a surface";
    } catch (const std::invalid_argument& e) {
        EXPECT_NE(std::string(e.what()).find("extract_surface"), std::string::npos) << e.what();
    }
}

// --- the band ---------------------------------------------------------------

TEST(SurfaceDistance, ABandedRunAgreesExactlyInsideTheBand) {
    // The band is an optimization, so where it did not clamp it must produce the
    // identical bytes -- otherwise it is a second, quietly different answer.
    const Mesh box = box_mesh(1.0);
    // A lattice rather than another box, so the query points span a range of
    // distances and the band actually has both sides to compare.
    const Mesh query = meshioplusplus::grid({{6, 6, 6}}, {{-2.0, -2.0, -2.0}},
                                            {{4.0 / 6.0, 4.0 / 6.0, 4.0 / 6.0}});
    const meshioplusplus::SurfaceDistanceResult full =
        meshioplusplus::distance_to_surface(query, box);

    SurfaceDistanceOptions o;
    o.mBand = 0.75;
    const meshioplusplus::SurfaceDistanceResult banded =
        meshioplusplus::distance_to_surface(query, box, o);

    const NDArray& fd = full.mMesh.PointData("sdf:distance");
    const NDArray& bd = banded.mMesh.PointData("sdf:distance");
    ASSERT_TRUE(banded.mMesh.HasPointData("sdf:band"));
    const NDArray& flag = banded.mMesh.PointData("sdf:band");
    ASSERT_EQ(fd.Size(), bd.Size());
    std::size_t compared = 0;
    for (std::size_t i = 0; i < fd.Size(); ++i) {
        if (flag.As<std::int64_t>()[i] == 0)
            continue;
        ASSERT_EQ(fd.As<double>()[i], bd.As<double>()[i]) << "inside the band at " << i;
        ++compared;
    }
    EXPECT_GT(compared, 0u) << "the band clamped everything, so nothing was compared";
    EXPECT_GT(banded.mNumBanded, 0) << "the band clamped nothing, so it was not exercised";
}
