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
// Surface reconstruction from an oriented point cloud (roadmap 7.5.2).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "mesh_fixtures.hpp"
#include "thread_sweep.hpp"

#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/length_unit.hpp"
#include "meshioplusplus/operations/check_conformity.hpp"
#include "meshioplusplus/operations/hausdorff.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/reconstruct_surface.hpp"

using namespace meshioplusplus;
using detail::Vec3;

namespace {

/// The Fibonacci sphere of @p N points and radius @p R, with radial normals
/// (or none).
Mesh rs_sphere(std::int64_t N, double R, bool Normals = true) {
    const Mesh pts = sphere_points(N, R);
    Mesh m;
    NDArray p(DType::Float64, {pts.NumPoints(), std::size_t{3}});
    NDArray n(DType::Float64, {pts.NumPoints(), std::size_t{3}});
    const double* src = pts.Points().As<double>();
    for (std::size_t i = 0; i < pts.NumPoints() * 3; ++i) {
        p.As<double>()[i] = src[i];
        n.As<double>()[i] = src[i] / R;
    }
    m.AssignPoints(std::move(p));
    if (Normals)
        m.AddPointData("normals", std::move(n));
    return m;
}

/// The edges used by exactly one triangle.
std::size_t rs_open_edges(const Mesh& rMesh) {
    std::map<std::pair<std::int64_t, std::int64_t>, int> uses;
    const auto* c = rMesh.Cells(0).Conn().As<std::int64_t>();
    for (std::size_t t = 0; t < rMesh.Cells(0).NumCells(); ++t)
        for (std::size_t e = 0; e < 3; ++e) {
            const std::int64_t a = c[t * 3 + e], b = c[t * 3 + (e + 1) % 3];
            ++uses[{std::min(a, b), std::max(a, b)}];
        }
    std::size_t open = 0;
    for (const auto& [edge, count] : uses)
        open += count == 1 ? 1 : 0;
    return open;
}

/// Six times the signed volume the triangles enclose.
double rs_volume6(const Mesh& rMesh) {
    const auto* c = rMesh.Cells(0).Conn().As<std::int64_t>();
    const double* p = rMesh.Points().As<double>();
    double v = 0.0;
    for (std::size_t t = 0; t < rMesh.Cells(0).NumCells(); ++t) {
        const double* a = p + 3 * c[t * 3];
        const double* b = p + 3 * c[t * 3 + 1];
        const double* d = p + 3 * c[t * 3 + 2];
        v += a[0] * (b[1] * d[2] - b[2] * d[1]) - a[1] * (b[0] * d[2] - b[2] * d[0]) +
             a[2] * (b[0] * d[1] - b[1] * d[0]);
    }
    return v;
}

/// The vertices less the edges plus the triangles, points no triangle uses left
/// out: 2 for a closed surface of genus 0.
std::int64_t rs_euler(const Mesh& rMesh) {
    std::set<std::int64_t> used;
    std::set<std::pair<std::int64_t, std::int64_t>> edges;
    const auto* c = rMesh.Cells(0).Conn().As<std::int64_t>();
    const std::size_t n = rMesh.Cells(0).NumCells();
    for (std::size_t t = 0; t < n; ++t)
        for (std::size_t e = 0; e < 3; ++e) {
            const std::int64_t a = c[t * 3 + e], b = c[t * 3 + (e + 1) % 3];
            used.insert(a);
            edges.insert({std::min(a, b), std::max(a, b)});
        }
    return static_cast<std::int64_t>(used.size() + n) - static_cast<std::int64_t>(edges.size());
}

/// Whether no edge has more than two triangles, and two run along it in
/// opposite directions.
bool rs_manifold(const Mesh& rMesh) {
    std::set<std::pair<std::int64_t, std::int64_t>> directed;
    const auto* c = rMesh.Cells(0).Conn().As<std::int64_t>();
    for (std::size_t t = 0; t < rMesh.Cells(0).NumCells(); ++t)
        for (std::size_t e = 0; e < 3; ++e)
            if (!directed.insert({c[t * 3 + e], c[t * 3 + (e + 1) % 3]}).second)
                return false;
    return true;
}

/// The radius of a lumpy head with two ears, in direction @p rD.
double rs_head(const Vec3& rD) {
    double r = 1.0 + 0.03 * std::sin(9.0 * rD[0]) * std::sin(8.0 * rD[1]) * std::sin(7.0 * rD[2]);
    for (const double side : {-0.28, 0.28}) {
        const double q = (rD[0] - side) * (rD[0] - side) + (rD[1] - 0.28) * (rD[1] - 0.28) +
                         (rD[2] - 0.918) * (rD[2] - 0.918);
        r += 0.9 * std::exp(-q / 0.02);
    }
    return r;
}

/// @p N samples of the head with noisy positions and normals, none of them below
/// `z = -0.8`: what a scan of a thing on a table is.
Mesh rs_scan(std::size_t N, double Noise) {
    std::mt19937 random(1);
    std::normal_distribution<double> gauss;
    std::uniform_real_distribution<double> unit;
    std::vector<Vec3> pts, nrm;
    const auto on = [](Vec3 D) {
        const double l = std::sqrt(detail::vec3_dot(D, D));
        for (double& x : D)
            x /= l;
        return detail::vec3_scale(D, rs_head(D));
    };
    while (pts.size() < N) {
        Vec3 d{gauss(random), gauss(random), gauss(random)};
        d = detail::vec3_scale(d, 1.0 / std::sqrt(detail::vec3_dot(d, d)));
        const Vec3 a = std::fabs(d[0]) < 0.7 ? Vec3{1.0, 0.0, 0.0} : Vec3{0.0, 1.0, 0.0};
        const Vec3 u = detail::vec3_cross(d, a), v = detail::vec3_cross(d, u);
        const double e = 1e-4;
        Vec3 p = on(d);
        const Vec3 pu = detail::vec3_sub(on(detail::vec3_add(d, detail::vec3_scale(u, e))), p);
        const Vec3 pv = detail::vec3_sub(on(detail::vec3_add(d, detail::vec3_scale(v, e))), p);
        Vec3 n = detail::vec3_scale(
            detail::vec3_cross(pu, pv),
            1.0 / (e * e * std::sqrt(detail::vec3_dot(u, u)) * std::sqrt(detail::vec3_dot(v, v))));
        const double area = std::sqrt(detail::vec3_dot(n, n));
        // As many samples to a unit of area everywhere.
        if (unit(random) > area / 9.0 || p[2] < -0.8)
            continue;
        const double sign = detail::vec3_dot(n, d) < 0.0 ? -1.0 : 1.0;
        for (std::size_t k = 0; k < 3; ++k) {
            p[k] += Noise * gauss(random);
            n[k] = sign * n[k] / area + 0.1 * gauss(random);
        }
        pts.push_back(p);
        nrm.push_back(n);
    }
    Mesh m;
    NDArray p(DType::Float64, {N, std::size_t{3}}), n(DType::Float64, {N, std::size_t{3}});
    std::memcpy(p.As<double>(), pts.data(), p.Nbytes());
    std::memcpy(n.As<double>(), nrm.data(), n.Nbytes());
    m.AssignPoints(std::move(p));
    m.AddPointData("normals", std::move(n));
    return m;
}

/// The surface of the box `[0, 2] x [0, 1]^2` sampled every `1 / N`, the normals
/// of the sides summed on edges and corners.
Mesh rs_block(std::int64_t N) {
    std::map<std::array<std::int64_t, 3>, Vec3> at;
    const std::int64_t top[3] = {2 * N, N, N};
    for (std::size_t axis = 0; axis < 3; ++axis)
        for (const bool high : {false, true})
            for (std::int64_t i = 0; i <= top[(axis + 1) % 3]; ++i)
                for (std::int64_t j = 0; j <= top[(axis + 2) % 3]; ++j) {
                    std::array<std::int64_t, 3> p{};
                    p[axis] = high ? top[axis] : 0;
                    p[(axis + 1) % 3] = i;
                    p[(axis + 2) % 3] = j;
                    at[p][axis] = high ? 1.0 : -1.0;
                }
    NDArray p(DType::Float64, {at.size(), std::size_t{3}});
    NDArray n(DType::Float64, {at.size(), std::size_t{3}});
    std::size_t i = 0;
    for (const auto& [x, v] : at) {
        for (std::size_t k = 0; k < 3; ++k) {
            p.As<double>()[3 * i + k] = static_cast<double>(x[k]) / static_cast<double>(N);
            n.As<double>()[3 * i + k] = v[k];
        }
        ++i;
    }
    Mesh m;
    m.AssignPoints(std::move(p));
    m.AddPointData("normals", std::move(n));
    return m;
}

}  // namespace

TEST(ReconstructSurface, PoissonClosesANoisyScan) {
    const Mesh scan = rs_scan(12000, 0.002);
    ReconstructSurfaceOptions o;
    o.mMethod = ReconstructMethod::ScreenedPoisson;
    o.mDepth = 9;
    const ReconstructSurfaceResult r = reconstruct_surface(scan, o);
    EXPECT_EQ(r.mNumSamples, 12000);
    EXPECT_EQ(r.mNumComponents, 1);
    EXPECT_EQ(rs_open_edges(r.mMesh), 0u);
    EXPECT_TRUE(rs_manifold(r.mMesh));
    EXPECT_EQ(rs_euler(r.mMesh), 2);
    EXPECT_GT(rs_volume6(r.mMesh), 0.0);  // outward, like the normals
    EXPECT_GT(r.mNumLeaves, 0);
    EXPECT_GT(r.mCellSize, 0.0);
    // On the head, but for the hole below it. The ears are thin there.
    const double* x = r.mMesh.Points().As<double>();
    const double* density = r.mMesh.PointData("reconstruct:density").As<double>();
    double sum = 0.0, high = 0.0, low = 0.0;
    std::size_t count = 0, lows = 0;
    for (std::size_t i = 0; i < r.mMesh.NumPoints(); ++i) {
        const Vec3 p{x[3 * i], x[3 * i + 1], x[3 * i + 2]};
        const double l = std::sqrt(detail::vec3_dot(p, p));
        if (p[2] < -0.7) {
            // The hole is 0.6 in radius.
            if (std::hypot(p[0], p[1]) < 0.35) {
                low += density[i];
                ++lows;
            }
            continue;
        }
        const double e = l - rs_head(detail::vec3_scale(p, 1.0 / l));
        sum += e * e;
        high += density[i];
        ++count;
    }
    EXPECT_LT(std::sqrt(sum / static_cast<double>(count)), 0.005);
    // The density tells the hole's cap from the scanned surface.
    ASSERT_GT(lows, 0u);
    EXPECT_LT(low / static_cast<double>(lows), 0.3 * high / static_cast<double>(count));

    // Trimmed, it opens there.
    o.mMaxDistance = 0.15;
    const ReconstructSurfaceResult open = reconstruct_surface(scan, o);
    EXPECT_LT(open.mNumTriangles, r.mNumTriangles);
    EXPECT_GT(rs_open_edges(open.mMesh), 0u);
}

TEST(ReconstructSurface, PoissonFollowsTheOptions) {
    const Mesh m = rs_sphere(4000, 2.0);
    ReconstructSurfaceOptions o;
    o.mMethod = ReconstructMethod::ScreenedPoisson;
    const ReconstructSurfaceResult fine = reconstruct_surface(m, o);
    EXPECT_NEAR(rs_volume6(fine.mMesh) / 6.0, 4.0 / 3.0 * 3.14159265 * 8.0, 0.2);
    o.mDepth = 4;
    const ReconstructSurfaceResult coarse = reconstruct_surface(m, o);
    EXPECT_EQ(coarse.mDepth, 4);
    EXPECT_LT(coarse.mNumTriangles, fine.mNumTriangles);
    o.mDepth = 8;
    o.mSamplesPerNode = 12.0;
    EXPECT_LT(reconstruct_surface(m, o).mNumLeaves, fine.mNumLeaves);
    // Unscreened, and with inward normals: the surface turns with them.
    o.mSamplesPerNode = 1.5;
    o.mPointWeight = 0.0;
    EXPECT_EQ(rs_open_edges(reconstruct_surface(m, o).mMesh), 0u);
    Mesh inward;
    inward.AssignPoints(NDArray(m.Points()));
    NDArray n(DType::Float64, {m.NumPoints(), std::size_t{3}});
    for (std::size_t i = 0; i < n.Size(); ++i)
        n.As<double>()[i] = -m.PointData("normals").As<double>()[i];
    inward.AddPointData("normals", std::move(n));
    o.mPointWeight = 4.0;
    const ReconstructSurfaceResult hollow = reconstruct_surface(inward, o);
    EXPECT_NEAR(rs_volume6(hollow.mMesh), -rs_volume6(fine.mMesh), 0.5);
}

TEST(ReconstructSurface, PoissonOfVeryFewSamples) {
    ReconstructSurfaceOptions o;
    o.mMethod = ReconstructMethod::ScreenedPoisson;
    for (const std::int64_t n : {4, 9, 40}) {
        const ReconstructSurfaceResult r = reconstruct_surface(rs_sphere(n, 1.0), o);
        EXPECT_GT(r.mNumTriangles, 0);
        EXPECT_EQ(rs_open_edges(r.mMesh), 0u);
    }
}

TEST(ReconstructSurface, BallPivotingKeepsTheSamples) {
    Mesh block = rs_block(12);
    std::vector<double> id(block.NumPoints());
    std::iota(id.begin(), id.end(), 0.0);
    block.AddPointData("id", mt::data_array(id));
    ReconstructSurfaceOptions o;
    o.mMethod = ReconstructMethod::BallPivoting;
    const ReconstructSurfaceResult r = reconstruct_surface(block, o);
    ASSERT_EQ(r.mMesh.NumPoints(), block.NumPoints());
    EXPECT_EQ(std::memcmp(r.mMesh.Points().As<double>(), block.Points().As<double>(),
                          block.Points().Nbytes()),
              0);
    EXPECT_TRUE(r.mMesh.HasPointData("id"));
    // Closed, flat sides and sharp edges included.
    EXPECT_EQ(r.mNumUnused, 0);
    EXPECT_EQ(rs_open_edges(r.mMesh), 0u);
    EXPECT_TRUE(rs_manifold(r.mMesh));
    EXPECT_EQ(rs_euler(r.mMesh), 2);
    EXPECT_NEAR(rs_volume6(r.mMesh) / 6.0, 2.0, 1e-9);
    EXPECT_EQ(check_conformity(r.mMesh, {}).mNumNonManifoldFacets, 0);
    EXPECT_EQ(r.mRadii.size(), 3u);
}

TEST(ReconstructSurface, BallPivotingIsAlwaysAManifold) {
    ReconstructSurfaceOptions o;
    o.mMethod = ReconstructMethod::BallPivoting;
    for (const double noise : {0.0, 0.004, 0.02}) {
        const Mesh scan = rs_scan(4000, noise);
        const ReconstructSurfaceResult r = reconstruct_surface(scan, o);
        EXPECT_GT(r.mNumTriangles, 1000);
        EXPECT_TRUE(rs_manifold(r.mMesh));
        EXPECT_EQ(check_conformity(r.mMesh, {}).mNumNonManifoldFacets, 0);
    }
}

TEST(ReconstructSurface, BallPivotingRadii) {
    // A small ball falls through a coarse part; a larger one bridges it.
    const Mesh m = rs_sphere(1500, 1.0);
    ReconstructSurfaceOptions o;
    o.mMethod = ReconstructMethod::BallPivoting;
    const double spacing = reconstruct_surface(m, o).mSpacing;
    o.mRadii = {0.1 * spacing};
    EXPECT_EQ(reconstruct_surface(m, o).mNumTriangles, 0);
    o.mRadii = {2.0 * spacing, 0.1 * spacing, 2.0 * spacing};
    const ReconstructSurfaceResult r = reconstruct_surface(m, o);
    EXPECT_EQ(r.mRadii, (std::vector<double>{0.1 * spacing, 2.0 * spacing}));
    EXPECT_EQ(rs_open_edges(r.mMesh), 0u);
    EXPECT_EQ(rs_euler(r.mMesh), 2);
}

TEST(ReconstructSurface, EveryMethodIsTheSameOnEveryThreadCount) {
#if MESHIOPLUSPLUS_TEST_THREAD_SWEEP
    const Mesh scan = rs_scan(4000, 0.002);
    const int saved = mio_test::max_threads();
    for (const ReconstructMethod method :
         {ReconstructMethod::ScreenedPoisson, ReconstructMethod::BallPivoting}) {
        ReconstructSurfaceOptions o;
        o.mMethod = method;
        mio_test::set_threads(1);
        const Mesh ref = reconstruct_surface(scan, o).mMesh;
        for (int threads : {2, 4, 8}) {
            mio_test::set_threads(threads);
            const Mesh m = reconstruct_surface(scan, o).mMesh;
            ASSERT_EQ(m.NumPoints(), ref.NumPoints());
            ASSERT_EQ(m.Cells(0).NumCells(), ref.Cells(0).NumCells());
            EXPECT_EQ(std::memcmp(m.Points().As<double>(), ref.Points().As<double>(),
                                  m.Points().Nbytes()),
                      0);
            EXPECT_EQ(
                std::memcmp(m.Cells(0).Conn().As<std::int64_t>(),
                            ref.Cells(0).Conn().As<std::int64_t>(), m.Cells(0).Conn().Nbytes()),
                0);
        }
    }
    mio_test::set_threads(saved);
#endif
}

TEST(ReconstructSurface, MethodOptionsAreChecked) {
    const Mesh m = rs_sphere(50, 1.0);
    EXPECT_EQ(reconstruct_method_from_name("tangent_plane"), ReconstructMethod::TangentPlane);
    EXPECT_EQ(reconstruct_method_from_name("screened_poisson"), ReconstructMethod::ScreenedPoisson);
    EXPECT_EQ(reconstruct_method_from_name("ball_pivoting"), ReconstructMethod::BallPivoting);
    EXPECT_THROW(reconstruct_method_from_name("poisson"), std::invalid_argument);
    ReconstructSurfaceOptions o;
    o.mMethod = ReconstructMethod::ScreenedPoisson;
    const auto refuses = [&](auto&& rSet) {
        ReconstructSurfaceOptions bad = o;
        rSet(bad);
        EXPECT_THROW(reconstruct_surface(m, bad), std::invalid_argument);
    };
    refuses([](auto& rO) { rO.mCellSize = 0.1; });
    refuses([](auto& rO) { rO.mResolution = 20; });
    refuses([](auto& rO) { rO.mDepth = 3; });
    refuses([](auto& rO) { rO.mDepth = 21; });
    refuses([](auto& rO) { rO.mPointWeight = -1.0; });
    refuses([](auto& rO) { rO.mSamplesPerNode = 0.0; });
    refuses([](auto& rO) { rO.mMaxCells = 100; });
    refuses([](auto& rO) { rO.mRadii = {0.0}; });
}

TEST(ReconstructSurface, SphereWithinOneSpacing) {
    // The roadmap's probe: a cloud sampled on a sphere reconstructs within one
    // sample spacing in Hausdorff distance, closed and outward.
    const ReconstructSurfaceResult r = reconstruct_surface(rs_sphere(4000, 1.0));
    ASSERT_EQ(r.mMesh.NumCellBlocks(), 1u);
    EXPECT_EQ(r.mMesh.Cells(0).Type(), "triangle");
    EXPECT_EQ(r.mNumSamples, 4000);
    EXPECT_FALSE(r.mEstimatedNormals);
    EXPECT_NEAR(r.mSpacing, std::sqrt(4.0 * M_PI / 4000.0), 0.02);
    EXPECT_DOUBLE_EQ(r.mCellSize, r.mSpacing);
    EXPECT_EQ(r.mNumComponents, 1);
    EXPECT_EQ(rs_open_edges(r.mMesh), 0u);
    EXPECT_GT(rs_volume6(r.mMesh), 0.0);  // wound outward
    const HausdorffResult h = hausdorff_distance(r.mMesh, icosa_sphere(1.0, 5));
    EXPECT_LT(h.mDistance, r.mSpacing);
    EXPECT_LT(h.mDistance, 0.25 * r.mSpacing);  // in fact far closer
}

TEST(ReconstructSurface, RandomSamplesClose) {
    // Uniformly random samples clump: their median nearest-neighbour distance
    // is about half the gaps between them. The spacing is taken to the fourth
    // nearest sample so the trim and the band bridge those gaps.
    std::mt19937_64 rng(11);
    std::normal_distribution<double> g;
    const std::size_t n = 6000;
    Mesh m;
    NDArray p(DType::Float64, {n, std::size_t{3}});
    for (std::size_t i = 0; i < n; ++i) {
        double v[3] = {g(rng), g(rng), g(rng)};
        const double r = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        for (std::size_t a = 0; a < 3; ++a)
            p.As<double>()[i * 3 + a] = v[a] / r;
    }
    NDArray nrm = p;
    m.AssignPoints(std::move(p));
    m.AddPointData("normals", std::move(nrm));
    const ReconstructSurfaceResult r = reconstruct_surface(m);
    EXPECT_EQ(r.mNumComponents, 1);
    EXPECT_EQ(rs_open_edges(r.mMesh), 0u);
    EXPECT_LT(hausdorff_distance(r.mMesh, icosa_sphere(1.0, 5)).mDistance, 0.1 * r.mSpacing);
}

TEST(ReconstructSurface, OneNeighbourIsHoppesField) {
    ReconstructSurfaceOptions o;
    o.mK = 1;
    const ReconstructSurfaceResult r = reconstruct_surface(rs_sphere(3000, 2.0), o);
    EXPECT_EQ(r.mNumComponents, 1);
    EXPECT_EQ(rs_open_edges(r.mMesh), 0u);
    EXPECT_LT(hausdorff_distance(r.mMesh, icosa_sphere(2.0, 5)).mDistance, r.mSpacing);
}

TEST(ReconstructSurface, EstimatesMissingNormals) {
    const ReconstructSurfaceResult r = reconstruct_surface(rs_sphere(3000, 1.0, false));
    EXPECT_TRUE(r.mEstimatedNormals);
    EXPECT_EQ(r.mNumComponents, 1);
    EXPECT_GT(rs_volume6(r.mMesh), 0.0);
    EXPECT_LT(hausdorff_distance(r.mMesh, icosa_sphere(1.0, 5)).mDistance, r.mSpacing);
    ReconstructSurfaceOptions o;
    o.mEstimateNormals = false;
    EXPECT_THROW(reconstruct_surface(rs_sphere(300, 1.0, false), o), std::invalid_argument);
}

TEST(ReconstructSurface, OpenScanStaysOpen) {
    // The upper hemisphere: the rim is trimmed, not capped.
    const Mesh full = rs_sphere(6000, 1.0);
    const double* p = full.Points().As<double>();
    std::vector<std::size_t> keep;
    for (std::size_t i = 0; i < full.NumPoints(); ++i)
        if (p[i * 3 + 2] > 0.0)
            keep.push_back(i);
    Mesh half;
    NDArray hp(DType::Float64, {keep.size(), std::size_t{3}});
    NDArray hn(DType::Float64, {keep.size(), std::size_t{3}});
    for (std::size_t j = 0; j < keep.size(); ++j)
        for (std::size_t a = 0; a < 3; ++a) {
            hp.As<double>()[j * 3 + a] = p[keep[j] * 3 + a];
            hn.As<double>()[j * 3 + a] = p[keep[j] * 3 + a];
        }
    half.AssignPoints(std::move(hp));
    half.AddPointData("normals", std::move(hn));
    const ReconstructSurfaceResult r = reconstruct_surface(half);
    EXPECT_EQ(r.mNumComponents, 1);
    EXPECT_GT(r.mNumUndefined, 0);
    EXPECT_GT(rs_open_edges(r.mMesh), 0u);
    // Nothing reaches far below the rim: at most the trim distance and a cell.
    const double* q = r.mMesh.Points().As<double>();
    for (std::size_t i = 0; i < r.mMesh.NumPoints(); ++i) {
        EXPECT_GT(q[i * 3 + 2], -(r.mMaxDistance + r.mCellSize));
        const double rad = std::sqrt(q[i * 3] * q[i * 3] + q[i * 3 + 1] * q[i * 3 + 1] +
                                     q[i * 3 + 2] * q[i * 3 + 2]);
        EXPECT_NEAR(rad, 1.0, r.mSpacing);
    }
}

TEST(ReconstructSurface, LatticeChoicesAndUnit) {
    Mesh m = rs_sphere(2000, 1.0);
    detail::set_mesh_length_unit(m, 1e-3);
    ReconstructSurfaceOptions o;
    o.mResolution = 20;
    const ReconstructSurfaceResult a = reconstruct_surface(m, o);
    EXPECT_NEAR(a.mCellSize, 2.0 / 20.0, 1e-3);
    EXPECT_EQ(a.mNumComponents, 1);
    EXPECT_DOUBLE_EQ(detail::mesh_length_unit(a.mMesh), 1e-3);
    o.mResolution = 0;
    o.mCellSize = 0.05;
    o.mMaxDistance = 0.3;
    const ReconstructSurfaceResult b = reconstruct_surface(m, o);
    EXPECT_DOUBLE_EQ(b.mCellSize, 0.05);
    EXPECT_DOUBLE_EQ(b.mMaxDistance, 0.3);
    EXPECT_GT(b.mNumTriangles, a.mNumTriangles);
    EXPECT_EQ(rs_open_edges(b.mMesh), 0u);
}

TEST(ReconstructSurface, SameOnEveryThreadCount) {
    const Mesh m = rs_sphere(2500, 1.0);
    std::vector<double> ref_p;
    std::vector<std::int64_t> ref_c;
#if MESHIOPLUSPLUS_TEST_THREAD_SWEEP
    const int saved = mio_test::max_threads();
    for (int threads : {1, 2, 4}) {
        mio_test::set_threads(threads);
#else
    for (int threads : {1, 2}) {
        (void)threads;
#endif
        const ReconstructSurfaceResult r = reconstruct_surface(m);
        const double* p = r.mMesh.Points().As<double>();
        const auto* c = r.mMesh.Cells(0).Conn().As<std::int64_t>();
        std::vector<double> vp(p, p + r.mMesh.NumPoints() * 3);
        std::vector<std::int64_t> vc(c, c + r.mMesh.Cells(0).NumCells() * 3);
        if (ref_p.empty()) {
            ref_p = vp;
            ref_c = vc;
        }
        EXPECT_EQ(vp, ref_p);
        EXPECT_EQ(vc, ref_c);
    }
#if MESHIOPLUSPLUS_TEST_THREAD_SWEEP
    mio_test::set_threads(saved);
#endif
}

TEST(ReconstructSurface, Refusals) {
    EXPECT_THROW(reconstruct_surface(Mesh{}), std::invalid_argument);
    const Mesh m = rs_sphere(200, 1.0);
    ReconstructSurfaceOptions o;
    o.mK = 0;
    EXPECT_THROW(reconstruct_surface(m, o), std::invalid_argument);
    o = {};
    o.mCellSize = 0.1;
    o.mResolution = 10;
    EXPECT_THROW(reconstruct_surface(m, o), std::invalid_argument);
    o = {};
    o.mMaxDistance = -1.0;
    EXPECT_THROW(reconstruct_surface(m, o), std::invalid_argument);
    o = {};
    o.mCellSize = 1e-3;
    o.mMaxCells = 1000;
    EXPECT_THROW(reconstruct_surface(m, o), std::invalid_argument);
    o = {};
    o.mNormalsName = "missing";
    o.mEstimateNormals = false;
    EXPECT_THROW(reconstruct_surface(m, o), std::invalid_argument);
}
