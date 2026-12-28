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
// The dense decompositions behind the modal and phase-portrait operations
// (src/cpp/src/detail/dense_eigen.hpp).

// System includes
#include <cmath>
#include <complex>
#include <cstddef>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/src/detail/dense_eigen.hpp"
#include "math_mesh_fixtures.hpp"

namespace d = meshioplusplus::detail;
using Complex = std::complex<double>;

namespace {

std::vector<double> dense(std::size_t Rows, std::size_t Cols, std::size_t Seed) {
    std::vector<double> a(Rows * Cols);
    for (std::size_t i = 0; i < a.size(); ++i)
        a[i] = math_mesh::wobble(Seed + i);
    return a;
}

}  // namespace

TEST(DenseEigen, SymmetricPairsSolveTheMatrix) {
    const std::size_t n = 60;
    std::vector<double> a = dense(n, n, 3);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < i; ++j)
            a[i * n + j] = a[j * n + i];
    std::vector<double> v = a, w;
    ASSERT_TRUE(d::sym_eigen_ql(v, n, w));
    for (std::size_t k = 0; k < n; ++k) {
        if (k > 0) {
            EXPECT_LE(w[k - 1], w[k]);
        }
        for (std::size_t i = 0; i < n; ++i) {
            double av = 0.0;
            for (std::size_t j = 0; j < n; ++j)
                av += a[i * n + j] * v[j * n + k];
            EXPECT_NEAR(av, w[k] * v[i * n + k], 1e-12);
        }
        for (std::size_t l = 0; l <= k; ++l) {
            double dot = 0.0;
            for (std::size_t i = 0; i < n; ++i)
                dot += v[i * n + k] * v[i * n + l];
            EXPECT_NEAR(dot, k == l ? 1.0 : 0.0, 1e-13);
        }
    }
}

TEST(DenseEigen, SvdKeepsSmallSingularValuesAccurate) {
    // A = U diag(1, 1e-4, 1e-9) V^T: the squares of the last are under the
    // rounding of A^T A.
    const std::size_t m = 20, n = 3;
    std::vector<double> u = dense(m, n, 11), s, v;
    d::jacobi_svd(u, m, n, s, v);
    const double sigma[3] = {1.0, 1e-4, 1e-9};
    std::vector<double> a(m * n, 0.0);
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < n; ++j)
            for (std::size_t k = 0; k < n; ++k)
                a[i * n + j] += u[i * n + k] * sigma[k] * v[j * n + k];
    std::vector<double> u2 = a, s2, v2;
    d::jacobi_svd(u2, m, n, s2, v2);
    for (std::size_t k = 0; k < n; ++k)
        EXPECT_NEAR(s2[k] / sigma[k], 1.0, 1e-6);
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            double x = 0.0;
            for (std::size_t k = 0; k < n; ++k)
                x += u2[i * n + k] * s2[k] * v2[j * n + k];
            EXPECT_NEAR(x, a[i * n + j], 1e-14);
        }
}

TEST(DenseEigen, SvdOfARankOneMatrixHasZeroColumns) {
    std::vector<double> a = {1.0, 2.0, 2.0, 4.0, 3.0, 6.0}, s, v;
    d::jacobi_svd(a, 3, 2, s, v);
    EXPECT_NEAR(s[0], std::sqrt(70.0), 1e-13);
    EXPECT_NEAR(s[1], 0.0, 1e-13);
}

TEST(DenseEigen, GeneralPairsSolveTheMatrix) {
    for (const std::size_t n : {std::size_t{1}, std::size_t{2}, std::size_t{3}, std::size_t{25}}) {
        const std::vector<double> a = dense(n, n, 7 * n);
        std::vector<Complex> w, v;
        ASSERT_TRUE(d::real_eigen(a, n, w, v));
        for (std::size_t k = 0; k < n; ++k) {
            double norm = 0.0;
            for (std::size_t i = 0; i < n; ++i) {
                Complex av = 0.0;
                for (std::size_t j = 0; j < n; ++j)
                    av += a[i * n + j] * v[j * n + k];
                EXPECT_NEAR(std::abs(av - w[k] * v[i * n + k]), 0.0, 1e-12);
                norm += std::norm(v[i * n + k]);
            }
            EXPECT_NEAR(norm, 1.0, 1e-12);
        }
    }
}

TEST(DenseEigen, RotationHasAConjugatePair) {
    const std::vector<double> a = {0.0, -2.0, 2.0, 0.0};
    std::vector<Complex> w, v;
    ASSERT_TRUE(d::real_eigen(a, 2, w, v));
    EXPECT_NEAR(std::abs(w[0].imag()), 2.0, 1e-14);
    EXPECT_NEAR(std::abs(w[0] - std::conj(w[1])), 0.0, 1e-14);
}

TEST(DenseEigen, ComplexSolve) {
    const std::size_t n = 6;
    std::vector<Complex> a(n * n), x(n), b(n, 0.0);
    for (std::size_t i = 0; i < n * n; ++i)
        a[i] = {math_mesh::wobble(i + 1), math_mesh::wobble(i + 100)};
    for (std::size_t i = 0; i < n; ++i)
        x[i] = {math_mesh::wobble(i + 200), math_mesh::wobble(i + 300)};
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
            b[i] += a[i * n + j] * x[j];
    ASSERT_TRUE(d::complex_solve(a, n, b));
    for (std::size_t i = 0; i < n; ++i)
        EXPECT_NEAR(std::abs(b[i] - x[i]), 0.0, 1e-12);
    std::vector<Complex> c(2, 1.0);
    EXPECT_FALSE(d::complex_solve({1.0, 1.0, 1.0, 1.0}, 2, c));
}
