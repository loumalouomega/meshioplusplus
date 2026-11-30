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

#include <array>
#include <cmath>
#include <vector>

#include <gtest/gtest.h>

#include "../../src/cpp/src/detail/fem_kernels.hpp"
#include "../../src/cpp/src/detail/point_knn.hpp"
#include "../../src/cpp/src/detail/quadrature.hpp"
#include "../../src/cpp/src/detail/reference_element.hpp"

using namespace meshioplusplus;
using namespace meshioplusplus::detail;

namespace {

double integrate_rule(const QuadratureRule& rRule, const auto& rFn) {
    double s = 0.0;
    for (std::size_t i = 0; i < rRule.mPoints.size(); ++i)
        s += rRule.mWeights[i] * rFn(rRule.mPoints[i][0], rRule.mPoints[i][1], rRule.mPoints[i][2]);
    return s;
}

}  // namespace

TEST(ReferenceElement, QuadratureExactness) {
    // Line: \int_0^1 u^5 du = 1/6
    {
        const auto r = quadrature_rule(CellType::Line, 5);
        EXPECT_NEAR(integrate_rule(r, [](double u, double, double) { return std::pow(u, 5); }),
                    1.0 / 6.0, 1e-14);
    }
    // Triangle: \int_T u^2 v^2 dA = 2! 2! / (2+2+2)! = 4 / 720 = 1/180
    for (int ord : {4, 5, 6, 8}) {
        const auto r = quadrature_rule(CellType::Triangle, ord);
        EXPECT_NEAR(integrate_rule(r, [](double u, double v, double) { return u * u * v * v; }),
                    1.0 / 180.0, 1e-13)
            << "order=" << ord;
    }
    // Quad: \int_{[0,1]^2} u^3 v^2 = 1/12
    {
        const auto r = quadrature_rule(CellType::Quad, 4);
        EXPECT_NEAR(integrate_rule(r, [](double u, double v, double) { return u * u * u * v * v; }),
                    1.0 / 12.0, 1e-14);
    }
    // Tetra: \int_K u^2 v w dV = 2! 1! 1! / (2+1+1+3)! = 2 / 5040 = 1/2520
    for (int ord : {4, 6}) {
        const auto r = quadrature_rule(CellType::Tetra, ord);
        EXPECT_NEAR(integrate_rule(r, [](double u, double v, double w) { return u * u * v * w; }),
                    1.0 / 2520.0, 1e-13)
            << "order=" << ord;
    }
    // Hex: \int_{[0,1]^3} u^2 v^2 w^2 = 1/27
    {
        const auto r = quadrature_rule(CellType::Hexahedron, 4);
        EXPECT_NEAR(
            integrate_rule(r, [](double u, double v, double w) { return u * u * v * v * w * w; }),
            1.0 / 27.0, 1e-14);
    }
    // Wedge: \int u v w^2 = (1/24) * (1/3) = 1/72
    {
        const auto r = quadrature_rule(CellType::Wedge, 4);
        EXPECT_NEAR(integrate_rule(r, [](double u, double v, double w) { return u * v * w * w; }),
                    1.0 / 72.0, 1e-13);
    }
    // Pyramid: volume = 1/3, \int w dV = \int_0^1 w (1-w)^2 dw = 1/12
    {
        const auto r = quadrature_rule(CellType::Pyramid, 3);
        EXPECT_NEAR(integrate_rule(r, [](double, double, double) { return 1.0; }), 1.0 / 3.0,
                    1e-14);
        EXPECT_NEAR(integrate_rule(r, [](double, double, double w) { return w; }), 1.0 / 12.0,
                    1e-14);
    }
}

TEST(ReferenceElement, ShapeFunctionsAndGradients) {
    // Test Quad8 serendipity and Tetra10 quadratic reproduction + analytical derivatives.
    {
        const std::vector<Vec3> q8 = {{0, 0, 0}, {2, 0, 0},   {2, 3, 0}, {0, 3, 0},
                                      {1, 0, 0}, {2, 1.5, 0}, {1, 3, 0}, {0, 1.5, 0}};
        auto fn = [](const Vec3& p) {
            return 1.0 + 2.0 * p[0] - 3.0 * p[1] + p[0] * p[1] + 0.5 * p[0] * p[0];
        };
        std::vector<double> vals;
        std::vector<Vec3> grads;
        double meas = 0.0;
        ASSERT_TRUE(
            shape_eval_and_jacobian(CellType::Quad8, q8, {0.3, 0.7, 0.0}, vals, grads, meas));
        EXPECT_NEAR(meas, 6.0, 1e-12);
        Vec3 x{0, 0, 0};
        double f = 0.0;
        Vec3 df{0, 0, 0};
        for (std::size_t i = 0; i < q8.size(); ++i) {
            const double fi = fn(q8[i]);
            f += vals[i] * fi;
            for (int d = 0; d < 3; ++d) {
                x[d] += vals[i] * q8[i][d];
                df[d] += grads[i][d] * fi;
            }
        }
        EXPECT_NEAR(f, fn(x), 1e-12);
        EXPECT_NEAR(df[0], 2.0 + x[1] + x[0], 1e-12);
        EXPECT_NEAR(df[1], -3.0 + x[0], 1e-12);
    }
    {
        const auto lat = lagrange::vtk_lattice(lagrange::Shape::Tetra, 2);
        std::vector<Vec3> t10;
        for (const auto& c : lat)
            t10.push_back({c[0] * 1.0, c[1] * 1.5, c[2] * 2.0});
        auto fn = [](const Vec3& p) {
            return 3.0 + p[0] * p[0] - 2.0 * p[1] * p[2] + 0.5 * p[2] * p[2] + p[0];
        };
        std::vector<double> vals;
        std::vector<Vec3> grads;
        double meas = 0.0;
        ASSERT_TRUE(
            shape_eval_and_jacobian(CellType::Tetra10, t10, {0.2, 0.3, 0.25}, vals, grads, meas));
        // Jacobian = diag(2, 3, 4), det = 24
        EXPECT_NEAR(meas, 24.0, 1e-12);
        Vec3 x{0, 0, 0};
        double f = 0.0;
        Vec3 df{0, 0, 0};
        for (std::size_t i = 0; i < t10.size(); ++i) {
            const double fi = fn(t10[i]);
            f += vals[i] * fi;
            for (int d = 0; d < 3; ++d) {
                x[d] += vals[i] * t10[i][d];
                df[d] += grads[i][d] * fi;
            }
        }
        EXPECT_NEAR(f, fn(x), 1e-12);
        EXPECT_NEAR(df[0], 2.0 * x[0] + 1.0, 1e-12);
        EXPECT_NEAR(df[1], -2.0 * x[2], 1e-12);
        EXPECT_NEAR(df[2], -2.0 * x[1] + x[2], 1e-12);
    }
}

TEST(ReferenceElement, BernsteinLagrangeRoundTrip) {
    for (lagrange::Shape s :
         {lagrange::Shape::Line, lagrange::Shape::Triangle, lagrange::Shape::Quad,
          lagrange::Shape::Tetra, lagrange::Shape::Hexahedron, lagrange::Shape::Wedge}) {
        for (int p : {1, 2, 3}) {
            const std::size_t n = lagrange::num_nodes(s, p);
            const auto b2l = lagrange::bezier_to_lagrange_matrix(s, p);
            const auto l2b = lagrange::lagrange_to_bezier_matrix(s, p);
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < n; ++j) {
                    double dot = 0.0;
                    for (std::size_t k = 0; k < n; ++k)
                        dot += b2l[i * n + k] * l2b[k * n + j];
                    EXPECT_NEAR(dot, (i == j) ? 1.0 : 0.0, 1e-11);
                }
            }
        }
    }
}

TEST(ReferenceElement, TetP1FemKernels) {
    const Vec3 p[4] = {{0, 0, 0}, {2, 0, 0}, {0, 3, 0}, {0, 0, 4}};
    Vec3 g[4];
    double vol = 0.0;
    ASSERT_TRUE(tet_p1_gradients(p, g, vol));
    EXPECT_NEAR(vol, 4.0, 1e-14);
    EXPECT_NEAR(g[1][0], 0.5, 1e-14);
    EXPECT_NEAR(g[2][1], 1.0 / 3.0, 1e-14);
    EXPECT_NEAR(g[3][2], 0.25, 1e-14);
    double K[4][4], M[4][4];
    tet_p1_stiffness(g, vol, K);
    tet_p1_mass_consistent(vol, M);
    double m_sum = 0.0;
    for (int i = 0; i < 4; ++i) {
        double k_row = 0.0;
        for (int j = 0; j < 4; ++j) {
            k_row += K[i][j];
            m_sum += M[i][j];
        }
        EXPECT_NEAR(k_row, 0.0, 1e-13);
    }
    EXPECT_NEAR(m_sum, vol, 1e-14);
}

TEST(ReferenceElement, PointKnnWithinRadius) {
    std::vector<Vec3> pts = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {2, 0, 0}, {0.5, 0.5, 0}};
    PointKnn knn(pts, 1.0);
    std::vector<std::pair<double, std::int64_t>> out;
    knn.WithinRadius({0, 0, 0}, 1.01, out);
    ASSERT_EQ(out.size(), 4u);
    EXPECT_EQ(out[0].second, 0);
    EXPECT_EQ(out[1].second, 1);
    EXPECT_EQ(out[2].second, 2);
    EXPECT_EQ(out[3].second, 4);
}

TEST(NodalBasis1d, IsAPartitionOfUnityInterpolatesAndDifferentiatesExactly) {
    for (const std::vector<double>& nodes :
         {std::vector<double>{-1.0, 0.0, 1.0}, std::vector<double>{0.0, 0.5, 1.0},
          std::vector<double>{0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0}, lagrange::gll_points(5)}) {
        const std::size_t n = nodes.size();
        std::vector<double> val(n), der(n), vp(n), vm(n);
        for (const double t : {-0.7, 0.0, 0.31, 0.5, 0.93}) {
            lagrange::nodal_basis_1d(nodes.data(), n, t, val.data(), der.data());
            double sum = 0.0, dsum = 0.0;
            for (std::size_t i = 0; i < n; ++i) {
                sum += val[i];
                dsum += der[i];
            }
            EXPECT_NEAR(sum, 1.0, 1e-13);
            EXPECT_NEAR(dsum, 0.0, 1e-12);
            // The derivative against a central difference.
            const double h = 1e-6;
            lagrange::nodal_basis_1d(nodes.data(), n, t + h, vp.data());
            lagrange::nodal_basis_1d(nodes.data(), n, t - h, vm.data());
            for (std::size_t i = 0; i < n; ++i)
                EXPECT_NEAR(der[i], (vp[i] - vm[i]) / (2.0 * h), 1e-6);
        }
        for (std::size_t k = 0; k < n; ++k) {
            lagrange::nodal_basis_1d(nodes.data(), n, nodes[k], val.data());
            for (std::size_t i = 0; i < n; ++i)
                EXPECT_EQ(val[i], i == k ? 1.0 : 0.0);
        }
    }
}

TEST(NodalBasis1d, MatchesTheClosedFormsItReplacedToRounding) {
    // The cubic equispaced basis curved_quad used to expand by hand, and the
    // quadratic one on -1, 0, 1 that tessellate used: equal to a few ulp.
    const std::vector<double> cubic{0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0};
    const std::vector<double> quad{-1.0, 0.0, 1.0};
    double worst = 0.0;
    for (int s = 0; s <= 20; ++s) {
        const double t = s / 20.0;
        std::vector<double> v(4);
        lagrange::nodal_basis_1d(cubic.data(), 4, t, v.data());
        const double a = 3.0 * t, b = 3.0 * t - 1.0, c = 3.0 * t - 2.0, d = 3.0 * t - 3.0;
        const double old[4] = {-b * c * d / 6.0, a * c * d / 2.0, -a * b * d / 2.0,
                               a * b * c / 6.0};
        for (int i = 0; i < 4; ++i)
            worst = std::max(worst, std::fabs(v[i] - old[i]));
        const double x = 2.0 * t - 1.0;
        std::vector<double> q(3);
        lagrange::nodal_basis_1d(quad.data(), 3, x, q.data());
        const double qold[3] = {0.5 * x * (x - 1.0), 1.0 - x * x, 0.5 * x * (x + 1.0)};
        for (int i = 0; i < 3; ++i)
            worst = std::max(worst, std::fabs(q[i] - qold[i]));
    }
    EXPECT_LT(worst, 1e-15);
}

TEST(Quadrature, TheFivePointLiteralsAreTheNewtonRuleToRounding) {
    std::vector<double> x, w;
    gauss_legendre(5, x, w);
    ASSERT_EQ(x.size(), 5u);
    for (std::size_t i = 0; i < 5; ++i) {
        EXPECT_NEAR(x[i], kGaussLegendre5Nodes[i], 1e-15);
        EXPECT_NEAR(w[i], kGaussLegendre5Weights[i], 1e-15);
    }
    EXPECT_EQ(kGaussLegendre5Nodes[2], 0.0);
}

TEST(SimplexP1Stiffness, MatchesTheGradientFormAndHandlesEveryDimension) {
    // A tetrahedron: K = B G^-1 B^T equals the gradient form V * (g_i . g_j) / V^2... checked
    // through the exact identities of a P1 element: symmetric, rows sum to zero, and the
    // quadratic form of a linear function u = x gives |grad u|^2 = 1.
    const double e3[9] = {1.0, 0.1, 0.0, 0.2, 1.3, 0.1, 0.0, 0.3, 0.9};
    double det = 0.0, k[16];
    ASSERT_TRUE(simplex_p1_stiffness<3>(e3, 3, det, k));
    EXPECT_GT(det, 0.0);
    for (int i = 0; i < 4; ++i) {
        double row = 0.0;
        for (int j = 0; j < 4; ++j) {
            row += k[i * 4 + j];
            EXPECT_NEAR(k[i * 4 + j], k[j * 4 + i], 1e-13);
        }
        EXPECT_NEAR(row, 0.0, 1e-12);
    }
    // u = x at the corners (0, edge x components): u^T K u = |grad u|^2 = 1 / measure-free.
    const double u[4] = {0.0, e3[0], e3[3], e3[6]};
    double q = 0.0;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            q += u[i] * k[i * 4 + j] * u[j];
    EXPECT_NEAR(q, 1.0, 1e-12);
    // A segment in the plane and a triangle in space reduce the same way.
    const double seg[9] = {3.0, 4.0, 0.0, 0, 0, 0, 0, 0, 0};
    ASSERT_TRUE(simplex_p1_stiffness<1>(seg, 2, det, k));
    EXPECT_EQ(det, 25.0);
    EXPECT_EQ(k[0], 1.0 / 25.0);
    EXPECT_EQ(k[1], -1.0 / 25.0);
    const double tri[9] = {1, 0, 0, 0, 1, 0, 0, 0, 0};
    ASSERT_TRUE(simplex_p1_stiffness<2>(tri, 3, det, k));
    EXPECT_EQ(det, 1.0);
    EXPECT_EQ(k[0], 2.0);
    EXPECT_EQ(k[1], -1.0);
    // A degenerate simplex reports false instead of throwing.
    const double flat[9] = {1, 0, 0, 2, 0, 0, 0, 0, 0};
    EXPECT_FALSE(simplex_p1_stiffness<2>(flat, 3, det, k));
}

TEST(SimplexP1Stiffness, CornerZeroDiffersFromTheFlatBlockSumOnlyByRounding) {
    // sobolev_deform summed K[0][0] as the whole G^-1 block row-major; the shared kernel
    // negates the first column's sum (morph's form). They are the same number to rounding.
    const double e3[9] = {1.0, 0.1, 0.0, 0.2, 1.3, 0.1, 0.0, 0.3, 0.9};
    double det = 0.0, k[16];
    ASSERT_TRUE(simplex_p1_stiffness<3>(e3, 3, det, k));
    double flat = 0.0;
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b)
            flat += k[(a + 1) * 4 + (b + 1)];
    EXPECT_NEAR(k[0], flat, 4.0 * 2.220446049250313e-16 * std::fabs(flat));
}
