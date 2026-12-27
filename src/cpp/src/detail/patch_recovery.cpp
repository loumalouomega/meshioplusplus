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
#include <limits>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/node_adjacency.hpp"
#include "meshioplusplus/mesh_api.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "lsq_fit.hpp"
#include "lumped_measures.hpp"
#include "patch_recovery.hpp"
#include "typed_view.hpp"

namespace meshioplusplus::detail {

namespace {

/// A column of the fit whose remainder falls below this fraction of its own
/// length is dependent on those before it.
constexpr double kPatchRankTolerance = 1e-7;

/// The remainder a patch must leave to be fitted before its last ring: a
/// nearly dependent column is still exact for a quadratic, but multiplies
/// whatever the field holds beyond one by the inverse of this.
constexpr double kPatchPosedTolerance = 0.1;

/// The buffers of one patch, reused across the points of a thread.
struct PatchScratch {
    std::vector<std::int64_t> mNodes;
    std::vector<std::int64_t> mNext;
    std::vector<double> mA;
    std::vector<double> mB;
};

/// The monomials of a point in the patch's scaled frame: `1`, the coordinates,
/// then (`Quadratic`) the products `x_i x_j`, `i <= j`.
std::size_t patch_monomials(const double* pX, int Dim, bool Quadratic, double* pOut) {
    std::size_t k = 0;
    pOut[k++] = 1.0;
    for (int i = 0; i < Dim; ++i)
        pOut[k++] = pX[i];
    if (Quadratic)
        for (int i = 0; i < Dim; ++i)
            for (int j = i; j < Dim; ++j)
                pOut[k++] = pX[i] * pX[j];
    return k;
}

/// Least squares by Householder QR: `rA` is `Rows x Cols`, `rB` `Rows x Rhs`;
/// the solution is left in the first `Cols` rows of `rB`. False when a column's
/// remainder is no more than @p Tolerance of its length.
bool patch_least_squares(std::vector<double>& rA, std::vector<double>& rB, std::size_t Rows,
                         std::size_t Cols, std::size_t Rhs, double Tolerance) {
    if (Rows < Cols)
        return false;
    for (std::size_t k = 0; k < Cols; ++k) {
        double whole = 0.0, below = 0.0;
        for (std::size_t i = 0; i < Rows; ++i) {
            const double v = rA[i * Cols + k] * rA[i * Cols + k];
            whole += v;
            if (i >= k)
                below += v;
        }
        if (!(std::sqrt(below) > Tolerance * std::sqrt(whole)))
            return false;
        const double akk = rA[k * Cols + k];
        const double alpha = akk > 0.0 ? -std::sqrt(below) : std::sqrt(below);
        // v = x - alpha e_k, |v|^2 = 2 (below - alpha akk).
        const double half = below - alpha * akk;
        rA[k * Cols + k] = akk - alpha;
        const auto reflect = [&](std::vector<double>& rM, std::size_t Width, std::size_t Col) {
            double d = 0.0;
            for (std::size_t i = k; i < Rows; ++i)
                d += rA[i * Cols + k] * rM[i * Width + Col];
            d /= half;
            for (std::size_t i = k; i < Rows; ++i)
                rM[i * Width + Col] -= d * rA[i * Cols + k];
        };
        for (std::size_t j = k + 1; j < Cols; ++j)
            reflect(rA, Cols, j);
        for (std::size_t j = 0; j < Rhs; ++j)
            reflect(rB, Rhs, j);
        rA[k * Cols + k] = alpha;
    }
    for (std::size_t j = 0; j < Rhs; ++j)
        for (std::size_t k = Cols; k-- > 0;) {
            double s = rB[k * Rhs + j];
            for (std::size_t c = k + 1; c < Cols; ++c)
                s -= rA[k * Cols + c] * rB[c * Rhs + j];
            rB[k * Rhs + j] = s / rA[k * Cols + k];
        }
    return true;
}

}  // namespace

PatchRecovery recover_patches(const Mesh& rMesh, const NDArray& rField, bool WithHessian) {
    const std::size_t n = rMesh.NumPoints();
    const std::size_t nc = data_num_components(rField);
    PatchRecovery out;
    out.mComponents = nc;
    out.mDim = std::max(0, mesh_cell_dimension(rMesh));
    const double nan = std::numeric_limits<double>::quiet_NaN();
    out.mGradient.assign(n * nc * 3, nan);
    if (WithHessian)
        out.mHessian.assign(n * nc * 9, nan);
    if (n == 0 || out.mDim == 0) {
        out.mNumFailed = static_cast<std::int64_t>(n);
        return out;
    }
    const int dim = out.mDim;
    const NDArray& points = rMesh.Points();
    const std::size_t pdim = rMesh.PointDim();
    std::vector<Vec3> xyz(n);
    for (std::size_t i = 0; i < n; ++i)
        xyz[i] = read_point(points, pdim, static_cast<std::int64_t>(i));
    const DoubleView field_view(rField);
    const double* field = field_view.Data();
    const NodeAdjacency adj = build_node_adjacency(rMesh, n, NodeAdjacencyKind::Clique);

    // 0: quadratic, 1: linear, 2: none.
    std::vector<std::uint8_t> state(n, 0);
    parallel_for(
        n,
        [&](std::size_t v) {
            static thread_local PatchScratch s;
            s.mNodes.assign(1, static_cast<std::int64_t>(v));
            const auto grow = [&]() {
                s.mNext = s.mNodes;
                for (const std::int64_t u : s.mNodes) {
                    const auto at = static_cast<std::size_t>(u);
                    s.mNext.insert(s.mNext.end(), adj.mAdj.begin() + adj.mXadj[at],
                                   adj.mAdj.begin() + adj.mXadj[at + 1]);
                }
                std::sort(s.mNext.begin(), s.mNext.end());
                s.mNext.erase(std::unique(s.mNext.begin(), s.mNext.end()), s.mNext.end());
                const bool grown = s.mNext.size() > s.mNodes.size();
                s.mNodes.swap(s.mNext);
                return grown;
            };

            std::array<Vec3, 3> frame = {Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0},
                                         Vec3{0.0, 0.0, 1.0}};
            double h = 0.0;
            // The fit over the patch as it stands.
            const auto fit = [&](bool Quadratic, double Tolerance) {
                const std::size_t rows = s.mNodes.size();
                h = 0.0;
                for (const std::int64_t u : s.mNodes)
                    h = std::max(h,
                                 vec3_norm_sq(vec3_sub(xyz[static_cast<std::size_t>(u)], xyz[v])));
                h = std::sqrt(h);
                if (!(h > 0.0))
                    return false;
                if (dim < 3) {
                    // The patch's least-squares line or plane: the leading
                    // eigenvectors of its scatter about its mean.
                    Vec3 mean{0.0, 0.0, 0.0};
                    for (const std::int64_t u : s.mNodes)
                        mean = vec3_add(mean, vec3_sub(xyz[static_cast<std::size_t>(u)], xyz[v]));
                    mean = vec3_scale(mean, 1.0 / static_cast<double>(rows));
                    double m[9] = {0.0};
                    for (const std::int64_t u : s.mNodes) {
                        const Vec3 e = vec3_scale(
                            vec3_sub(vec3_sub(xyz[static_cast<std::size_t>(u)], xyz[v]), mean),
                            1.0 / h);
                        for (std::size_t i = 0; i < 3; ++i)
                            for (std::size_t j = 0; j < 3; ++j)
                                m[i * 3 + j] += e[i] * e[j];
                    }
                    double w[3], vec[9];
                    lsq_sym3_eigen(m, w, vec);
                    for (std::size_t k = 0; k < 3; ++k)
                        frame[k] = {vec[(2 - k) * 3], vec[(2 - k) * 3 + 1], vec[(2 - k) * 3 + 2]};
                }
                const auto d = static_cast<std::size_t>(dim);
                const std::size_t cols = Quadratic ? (d + 1) * (d + 2) / 2 : d + 1;
                s.mA.resize(rows * cols);
                s.mB.resize(rows * nc);
                for (std::size_t r = 0; r < rows; ++r) {
                    const auto u = static_cast<std::size_t>(s.mNodes[r]);
                    const Vec3 e = vec3_sub(xyz[u], xyz[v]);
                    double x[3];
                    for (std::size_t k = 0; k < d; ++k)
                        x[k] = vec3_dot(e, frame[k]) / h;
                    patch_monomials(x, dim, Quadratic, s.mA.data() + r * cols);
                    for (std::size_t c = 0; c < nc; ++c)
                        s.mB[r * nc + c] = field[u * nc + c] - field[v * nc + c];
                }
                return patch_least_squares(s.mA, s.mB, rows, cols, nc, Tolerance);
            };

            bool quadratic = false;
            for (int ring = 0; ring < kPatchMaxRings && !quadratic; ++ring) {
                if (!grow())
                    break;
                quadratic = fit(true, kPatchPosedTolerance);
            }
            if (!quadratic)
                quadratic = fit(true, kPatchRankTolerance);
            if (!quadratic && !fit(false, kPatchRankTolerance)) {
                state[v] = 2;
                return;
            }
            state[v] = quadratic ? 0 : 1;
            const auto d = static_cast<std::size_t>(dim);
            for (std::size_t c = 0; c < nc; ++c) {
                double* g = out.mGradient.data() + (v * nc + c) * 3;
                g[0] = g[1] = g[2] = 0.0;
                for (std::size_t k = 0; k < d; ++k)
                    for (std::size_t i = 0; i < 3; ++i)
                        g[i] += s.mB[(1 + k) * nc + c] / h * frame[k][i];
                if (!WithHessian)
                    continue;
                double* hess = out.mHessian.data() + (v * nc + c) * 9;
                std::fill(hess, hess + 9, 0.0);
                if (!quadratic)
                    continue;
                std::size_t at = 1 + d;
                for (std::size_t a = 0; a < d; ++a)
                    for (std::size_t b = a; b < d; ++b, ++at) {
                        // x_a x_b differentiates to 1 off the diagonal, 2 on it.
                        const double q = s.mB[at * nc + c] / (h * h);
                        for (std::size_t i = 0; i < 3; ++i)
                            for (std::size_t j = 0; j < 3; ++j)
                                hess[i * 3 + j] +=
                                    q * (frame[a][i] * frame[b][j] + frame[b][i] * frame[a][j]);
                    }
            }
        },
        256);
    for (const std::uint8_t f : state) {
        out.mNumLinear += f == 1 ? 1 : 0;
        out.mNumFailed += f == 2 ? 1 : 0;
    }
    return out;
}

}  // namespace meshioplusplus::detail
