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
#pragma once

/**
 * @file detail/dense_eigen.hpp
 * @brief The small dense decompositions of the modal and phase-portrait
 * operations (doc/common_utilities.md): a symmetric eigensolver for a few
 * thousand unknowns, a thin SVD that keeps small singular values accurate, the
 * eigenpairs of a general real matrix, and a complex linear solve.
 *
 * A **core-private** header. Every routine is serial, with fixed iteration
 * caps and no randomness, so a result is the same on every backend. Matrices
 * are row-major.
 */

// System includes
#include <complex>
#include <cstddef>
#include <vector>

namespace meshioplusplus::detail {

/**
 * @brief The eigen-decomposition of a symmetric matrix by Householder
 * tridiagonalisation and implicit QL (EISPACK `tred2` / `tql2`): O(n^3) with a
 * small constant, where `jacobi_eigen_sym` sweeps are for a few unknowns.
 * @param rA `N x N`, symmetric; replaced by the eigenvectors, as columns.
 * @param rW the eigenvalues, ascending.
 * @return false when an eigenvalue did not converge.
 */
bool sym_eigen_ql(std::vector<double>& rA, std::size_t N, std::vector<double>& rW);

/**
 * @brief The thin SVD `A = U diag(S) V^T` by one-sided Jacobi rotations
 * (Hestenes 1958), which finds small singular values to a relative accuracy the
 * eigenvalues of `A^T A` do not have.
 * @param rA `Rows x Cols`, any shape with `Rows >= Cols`; replaced by `U`.
 * @param rS `Cols` singular values, descending.
 * @param rV `Cols x Cols`. A zero singular value has a zero column in `U`.
 */
void jacobi_svd(std::vector<double>& rA, std::size_t Rows, std::size_t Cols,
                std::vector<double>& rS, std::vector<double>& rV);

/**
 * @brief The eigenvalues and right eigenvectors of a real square matrix, by
 * Hessenberg reduction and the single-shift complex QR iteration.
 * @param rVectors the eigenvectors as columns, of unit Euclidean length.
 * @return false when an eigenvalue did not converge.
 */
bool real_eigen(const std::vector<double>& rA, std::size_t N,
                std::vector<std::complex<double>>& rValues,
                std::vector<std::complex<double>>& rVectors);

/**
 * @brief Solves `A x = b` for a complex matrix by LU with partial pivoting.
 * @param rB the right-hand side on entry, the solution on exit.
 * @return false when the matrix is singular.
 */
bool complex_solve(std::vector<std::complex<double>> A, std::size_t N,
                   std::vector<std::complex<double>>& rB);

}  // namespace meshioplusplus::detail
