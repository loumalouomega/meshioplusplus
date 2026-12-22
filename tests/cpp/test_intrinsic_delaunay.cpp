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
// The intrinsic Delaunay triangulation and the operators over it (roadmap 17.1).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "meshioplusplus/operations/eigenmodes.hpp"
#include "meshioplusplus/operations/geodesic.hpp"
#include "meshioplusplus/operations/intrinsic_delaunay.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/spectral_descriptors.hpp"
#include "mesh_fixtures.hpp"

using namespace meshioplusplus;

namespace {

using Tri = std::array<std::int64_t, 3>;

Mesh idt_mesh(const std::vector<std::array<double, 3>>& rPoints, const std::vector<Tri>& rTris) {
    Mesh m;
    NDArray pts = NDArray::Uninit(DType::Float64, {rPoints.size(), 3});
    for (std::size_t i = 0; i < rPoints.size(); ++i)
        for (std::size_t k = 0; k < 3; ++k)
            pts.As<double>()[3 * i + k] = rPoints[i][k];
    m.AssignPoints(std::move(pts));
    NDArray conn = NDArray::Uninit(DType::Int64, {rTris.size(), 3});
    for (std::size_t t = 0; t < rTris.size(); ++t)
        for (std::size_t k = 0; k < 3; ++k)
            conn.As<std::int64_t>()[3 * t + k] = rTris[t][k];
    m.AddCellBlock("triangle", std::move(conn));
    return m;
}

// A prism of `Na` flat facets round the unit circle, `Nz` rows high. Each facet
// is triangulated with the right edge walked `Lag` rows ahead of the left one:
// 1 gives near-square halves, more gives needles `Lag` rows long. The points,
// and the surface, are the same whatever `Lag` is.
Mesh idt_cylinder(int Na, int Nz, double Height, int Lag) {
    std::vector<std::array<double, 3>> x;
    for (int j = 0; j <= Nz; ++j)
        for (int i = 0; i < Na; ++i)
            x.push_back(
                {std::cos(2 * M_PI * i / Na), std::sin(2 * M_PI * i / Na), Height * j / Nz});
    const auto id = [&](int I, int J) { return static_cast<std::int64_t>(J * Na + I % Na); };
    std::vector<Tri> t;
    for (int i = 0; i < Na; ++i)
        for (int l = 0, r = 0; l < Nz || r < Nz;) {
            if (r < Nz && (r < l + Lag || l == Nz)) {
                t.push_back({id(i, l), id(i + 1, r), id(i + 1, r + 1)});
                ++r;
            } else {
                t.push_back({id(i, l), id(i + 1, r), id(i, l + 1)});
                ++l;
            }
        }
    return idt_mesh(x, t);
}

// Mean relative error of the distance from point (0, Nz / 2), against the
// facets unrolled into a plane.
double idt_cylinder_error(int Na, int Nz, double Height, int Lag, bool Intrinsic) {
    GeodesicOptions o;
    o.mSources = {Na * (Nz / 2)};
    o.mIntrinsicDelaunay = Intrinsic;
    const GeodesicResult r = geodesic_distance(idt_cylinder(Na, Nz, Height, Lag), o);
    const double* d = r.mMesh.PointData(kGeodesicDistanceName).As<double>();
    const double facet = 2 * std::sin(M_PI / Na);
    double sum = 0.0;
    int count = 0;
    for (int j = 0; j <= Nz; ++j)
        for (int i = 0; i < Na; ++i) {
            const double exact =
                std::hypot(std::min(i, Na - i) * facet, (j - Nz / 2) * Height / Nz);
            if (exact == 0.0)
                continue;
            sum += std::fabs(d[j * Na + i] - exact) / exact;
            ++count;
        }
    return sum / count;
}

double idt_entry(const MeshOperatorResult& rA, std::int64_t Row, std::int64_t Col) {
    for (std::int64_t k = rA.mIndptr[Row]; k < rA.mIndptr[Row + 1]; ++k)
        if (rA.mIndices[k] == Col)
            return rA.mValues[k];
    return 0.0;
}

double idt_total(const MeshOperatorResult& rA) {
    double s = 0.0;
    for (const double v : rA.mValues)
        s += v;
    return s;
}

double idt_energy(const MeshOperatorResult& rA, const std::vector<double>& rU) {
    double s = 0.0;
    for (std::int64_t r = 0; r < rA.mRows; ++r)
        for (std::int64_t k = rA.mIndptr[r]; k < rA.mIndptr[r + 1]; ++k)
            s += rU[r] * rA.mValues[k] * rU[rA.mIndices[k]];
    return s;
}

double idt_worst_row_sum(const MeshOperatorResult& rA) {
    double worst = 0.0;
    for (std::int64_t r = 0; r < rA.mRows; ++r) {
        double s = 0.0, scale = 0.0;
        for (std::int64_t k = rA.mIndptr[r]; k < rA.mIndptr[r + 1]; ++k) {
            s += rA.mValues[k];
            scale += std::fabs(rA.mValues[k]);
        }
        worst = std::max(worst, scale > 0.0 ? std::fabs(s) / scale : 0.0);
    }
    return worst;
}

MeshOperatorResult idt_operator(const Mesh& rMesh, MeshOperatorKind Kind, bool Intrinsic) {
    MeshOperatorOptions o;
    o.mKind = Kind;
    o.mIntrinsicDelaunay = Intrinsic;
    return mesh_operator(rMesh, o);
}

}  // namespace

TEST(IntrinsicDelaunay, FlipsAThinRhombus) {
    // Two caps sharing the long diagonal: the short one, of length 0.2, is right.
    const Mesh m =
        idt_mesh({{-1, 0, 0}, {1, 0, 0}, {0, 0.1, 0}, {0, -0.1, 0}}, {{0, 1, 2}, {1, 0, 3}});
    const IntrinsicDelaunayResult r = intrinsic_delaunay(m);
    EXPECT_EQ(r.mNumFlips, 1);
    EXPECT_EQ(r.mNumInteriorEdges, 1);
    EXPECT_EQ(r.mNumBoundaryEdges, 4);
    EXPECT_EQ(r.mNumNegativeBefore, 1);
    EXPECT_EQ(r.mNumNegativeAfter, 0);
    // The angle at 2 is pi - 2 atan(0.1): its cotangent is -(1 - 0.01) / 0.2.
    EXPECT_NEAR(r.mMinCotanWeightBefore, -4.95, 1e-13);
    // The angle at 0 is 2 atan(0.1).
    EXPECT_NEAR(r.mMinCotanWeightAfter, 4.95, 1e-13);
    EXPECT_NEAR(idt_entry(r.mLaplacian, 2, 3), -4.95, 1e-13);
    EXPECT_EQ(idt_entry(r.mLaplacian, 0, 1), 0.0);
    double shortest = 1e300;
    for (const double l : r.mEdgeLengths)
        shortest = std::min(shortest, l);
    EXPECT_NEAR(shortest, 0.2, 1e-15);
    EXPECT_NEAR(idt_total(r.mMass), 0.2, 1e-15);
}

TEST(IntrinsicDelaunay, FourPointsOnACircleStay) {
    const Mesh m = idt_mesh({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}}, {{0, 1, 2}, {0, 2, 3}});
    const IntrinsicDelaunayResult r = intrinsic_delaunay(m);
    EXPECT_EQ(r.mNumFlips, 0);
    EXPECT_EQ(r.mNumNegativeAfter, 0);
}

TEST(IntrinsicDelaunay, FlipsAcrossAFold) {
    // The rhombus folded along its long diagonal: the metric is the flat one's.
    for (const double angle : {0.3, 1.2, 2.8}) {
        const Mesh m = idt_mesh({{-1, 0, 0},
                                 {1, 0, 0},
                                 {0, 0.1, 0},
                                 {0, -0.1 * std::cos(angle), 0.1 * std::sin(angle)}},
                                {{0, 1, 2}, {1, 0, 3}});
        const IntrinsicDelaunayResult r = intrinsic_delaunay(m);
        EXPECT_EQ(r.mNumFlips, 1);
        EXPECT_NEAR(idt_entry(r.mLaplacian, 2, 3), -4.95, 1e-12);
    }
}

TEST(IntrinsicDelaunay, ExtremeCapsKeepTheirArea) {
    // Heights Heron's formula would lose to cancellation in the lengths.
    for (const double h : {1e-6, 1e-9, 1e-12}) {
        const Mesh m =
            idt_mesh({{-1, 0, 0}, {1, 0, 0}, {0, h, 0}, {0, -1, 0}}, {{0, 1, 2}, {1, 0, 3}});
        const IntrinsicDelaunayResult r = intrinsic_delaunay(m);
        EXPECT_EQ(r.mNumFlips, 1) << h;
        EXPECT_EQ(r.mNumNegativeAfter, 0) << h;
        EXPECT_NEAR(idt_total(r.mMass), 1.0 + h, 1e-14) << h;
    }
}

TEST(IntrinsicDelaunay, NeedleCylinder) {
    const Mesh needles = idt_cylinder(16, 200, 12.7, 20);
    const IntrinsicDelaunayResult r = intrinsic_delaunay(needles);
    EXPECT_TRUE(r.mConverged);
    EXPECT_GT(r.mNumNegativeBefore, r.mNumInteriorEdges / 4);
    EXPECT_LT(r.mMinCotanWeightBefore, -3.0);
    EXPECT_EQ(r.mNumNegativeAfter, 0);
    EXPECT_GT(r.mMinCotanWeightAfter, -1e-12);
    // The triangle count, the area and the edge count are those of the input.
    EXPECT_EQ(r.mTriangles.size(), 3u * 16 * 400);
    EXPECT_NEAR(idt_total(r.mMass), 16 * 2 * std::sin(M_PI / 16) * 12.7, 1e-9);
    EXPECT_EQ(2 * r.mNumInteriorEdges + r.mNumBoundaryEdges, 3 * 16 * 400);
    EXPECT_LT(idt_worst_row_sum(r.mLaplacian), 1e-13);
    // The same operator as on the well-shaped triangulation of the same facets.
    const MeshOperatorResult good =
        idt_operator(idt_cylinder(16, 200, 12.7, 1), MeshOperatorKind::Laplacian, false);
    double worst = 0.0;
    for (std::int64_t i = 0; i < good.mRows; ++i)
        for (std::int64_t k = good.mIndptr[i]; k < good.mIndptr[i + 1]; ++k)
            worst = std::max(
                worst, std::fabs(good.mValues[k] - idt_entry(r.mLaplacian, i, good.mIndices[k])));
    EXPECT_LT(worst, 1e-9);
}

TEST(IntrinsicDelaunay, GeodesicOnNeedlesMatchesTheGoodMesh) {
    const double good = idt_cylinder_error(16, 200, 12.7, 1, false);
    EXPECT_GT(idt_cylinder_error(16, 200, 12.7, 20, false), 0.18);
    EXPECT_NEAR(idt_cylinder_error(16, 200, 12.7, 20, true), good, 1e-5);
    EXPECT_LT(good, 0.02);
}

TEST(IntrinsicDelaunay, LinearFieldsKeepTheirEnergyInThePlane) {
    // A planar strip of needles: u^T K u = |grad u|^2 area for a linear u.
    std::vector<std::array<double, 3>> x;
    std::vector<Tri> t;
    const int n = 40;
    for (int j = 0; j <= n; ++j) {
        x.push_back({0.0, 0.05 * j, 0.0});
        x.push_back({0.1, 0.05 * j, 0.0});
    }
    for (int j = 0; j < n; ++j)
        t.push_back({0, 2 * j + 1, 2 * j + 3});
    for (int j = 0; j < n; ++j)
        t.push_back({2 * j, 2 * n + 1, 2 * j + 2});
    const Mesh m = idt_mesh(x, t);
    const IntrinsicDelaunayResult r = intrinsic_delaunay(m);
    EXPECT_GT(r.mNumFlips, 0);
    EXPECT_EQ(r.mNumNegativeAfter, 0);
    std::vector<double> u;
    for (const auto& p : x)
        u.push_back(3.0 * p[0] - 2.0 * p[1]);
    EXPECT_NEAR(idt_energy(r.mLaplacian, u), 13.0 * 0.2, 1e-11);
}

TEST(IntrinsicDelaunay, ADelaunayMeshIsUntouched) {
    const Mesh m = icosa_sphere(1.0, 2);
    EXPECT_EQ(intrinsic_delaunay(m).mNumFlips, 0);
    for (const MeshOperatorKind kind : {MeshOperatorKind::Laplacian, MeshOperatorKind::MassLumped,
                                        MeshOperatorKind::MassConsistent}) {
        const MeshOperatorResult a = idt_operator(m, kind, false), b = idt_operator(m, kind, true);
        ASSERT_EQ(a.mIndices, b.mIndices);
        for (std::size_t k = 0; k < a.mValues.size(); ++k)
            EXPECT_NEAR(a.mValues[k], b.mValues[k], 1e-15);
    }
}

TEST(IntrinsicDelaunay, InconsistentWindingIsOriented) {
    const std::vector<std::array<double, 3>> x = {{-1, 0, 0}, {1, 0, 0}, {0, 0.1, 0}, {0, -0.1, 0}};
    const IntrinsicDelaunayResult r = intrinsic_delaunay(idt_mesh(x, {{0, 1, 2}, {0, 1, 3}}));
    EXPECT_EQ(r.mNumFlips, 1);
    EXPECT_NEAR(idt_entry(r.mLaplacian, 2, 3), -4.95, 1e-13);
}

TEST(IntrinsicDelaunay, NonManifoldAndMoebiusEdgesAreFixed) {
    // Three caps on one edge.
    const Mesh fan = idt_mesh({{-1, 0, 0}, {1, 0, 0}, {0, 0.1, 0}, {0, -0.1, 0}, {0, 0, 0.1}},
                              {{0, 1, 2}, {1, 0, 3}, {0, 1, 4}});
    const IntrinsicDelaunayResult r = intrinsic_delaunay(fan);
    EXPECT_EQ(r.mNumFlips, 0);
    EXPECT_EQ(r.mNumFixedEdges, 1);
    EXPECT_EQ(r.mNumInteriorEdges, 0);
    EXPECT_EQ(r.mMinCotanWeightAfter, 0.0);

    // A Moebius strip: some edge cannot be oriented across.
    std::vector<std::array<double, 3>> x;
    std::vector<Tri> t;
    const int n = 12;
    for (int i = 0; i < n; ++i)
        for (const double s : {-0.3, 0.3}) {
            const double a = 2 * M_PI * i / n;
            x.push_back({(1 + s * std::cos(a / 2)) * std::cos(a),
                         (1 + s * std::cos(a / 2)) * std::sin(a), s * std::sin(a / 2)});
        }
    for (int i = 0; i < n; ++i) {
        const std::int64_t a = 2 * i, b = 2 * i + 1;
        const std::int64_t c = i + 1 < n ? a + 2 : 1, d = i + 1 < n ? b + 2 : 0;
        t.push_back({a, c, d});
        t.push_back({a, d, b});
    }
    const IntrinsicDelaunayResult s = intrinsic_delaunay(idt_mesh(x, t));
    EXPECT_EQ(s.mNumFixedEdges, 1);
    EXPECT_EQ(s.mNumInteriorEdges, 2 * n - 1);
    EXPECT_EQ(s.mNumNegativeAfter, 0);
    EXPECT_LT(idt_worst_row_sum(s.mLaplacian), 1e-13);
}

TEST(IntrinsicDelaunay, RepeatedAndSelfEdges) {
    // A very flat double cone: flips join points that already share an edge.
    // A square pyramid pair with one apex far off centre and nearly coplanar.
    const Mesh m =
        idt_mesh({{1, 0, 0}, {-0.5, 0.05, 0}, {-0.5, -0.05, 0}, {0.9, 0, 1e-3}, {-9, 0, 2}},
                 {{0, 1, 3}, {1, 2, 3}, {2, 0, 3}, {1, 0, 4}, {2, 1, 4}, {0, 2, 4}});
    const double area = idt_total(idt_operator(m, MeshOperatorKind::MassLumped, false));
    const IntrinsicDelaunayResult r = intrinsic_delaunay(m);
    EXPECT_GT(r.mNumFlips, 0);
    EXPECT_EQ(r.mNumNegativeAfter, 0);
    EXPECT_NEAR(idt_total(r.mMass), area, 1e-12);
    EXPECT_LT(idt_worst_row_sum(r.mLaplacian), 1e-13);
}

TEST(IntrinsicDelaunay, TheCapStopsAndWarns) {
    IntrinsicDelaunayOptions o;
    o.mMaxFlips = 5;
    const IntrinsicDelaunayResult r = intrinsic_delaunay(idt_cylinder(8, 20, 5.0, 10), o);
    EXPECT_FALSE(r.mConverged);
    EXPECT_EQ(r.mNumFlips, 5);
    EXPECT_EQ(r.mWarnings.size(), 2u);
    o.mMaxFlips = -1;
    EXPECT_THROW(intrinsic_delaunay(icosa_sphere(1.0, 1), o), std::invalid_argument);
}

TEST(IntrinsicDelaunay, EigenvaluesOnNeedles) {
    EigenmodeOptions o;
    o.mNumModes = 5;
    const std::vector<double> good =
        laplacian_eigenmodes(idt_cylinder(16, 60, 4.0, 1), o).mEigenvalues;
    const Mesh needles = idt_cylinder(16, 60, 4.0, 30);
    const std::vector<double> bad = laplacian_eigenmodes(needles, o).mEigenvalues;
    o.mIntrinsicDelaunay = true;
    const std::vector<double> fixed = laplacian_eigenmodes(needles, o).mEigenvalues;
    for (std::size_t k = 1; k < 5; ++k) {
        EXPECT_NEAR(fixed[k], good[k], 1e-7 * good[k]);
        EXPECT_GT(std::fabs(bad[k] - good[k]), 100 * std::fabs(fixed[k] - good[k]));
    }

    // Attached modes are of unknown origin: the flag computes its own.
    SpectralDescriptorsOptions s;
    s.mNumModes = 8;
    const Mesh with_modes = spectral_descriptors(needles, s).mMesh;
    EXPECT_TRUE(spectral_descriptors(with_modes, s).mReusedEigenmodes);
    s.mIntrinsicDelaunay = true;
    EXPECT_FALSE(spectral_descriptors(with_modes, s).mReusedEigenmodes);
}

TEST(IntrinsicDelaunay, Scope) {
    EXPECT_THROW(intrinsic_delaunay(mt::tet_mesh()), std::invalid_argument);
    EXPECT_THROW(intrinsic_delaunay(mt::quad_mesh()), std::invalid_argument);
    EXPECT_THROW(idt_operator(mt::tet_mesh(), MeshOperatorKind::Laplacian, true),
                 std::invalid_argument);
    EXPECT_THROW(idt_operator(mt::tri_mesh(), MeshOperatorKind::Gradient, true),
                 std::invalid_argument);
}
