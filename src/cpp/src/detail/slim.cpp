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

// The symmetric Dirichlet flattening; see the header.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <utility>
#include <vector>

// Project includes (private, not installed)
#include "slim.hpp"
#include "geometry_utils.hpp"
#include "math_utils.hpp"
#include "param_disc.hpp"
#include "sparse_solve.hpp"

// Project includes
#include "meshioplusplus/parallel.hpp"

namespace meshioplusplus::detail {

namespace {

/// The largest factor kept in memory; past it the systems go to conjugate
/// gradients.
constexpr std::size_t kSlimMaxFactor = 120'000'000;
/// The energy has settled when an iteration lowers it by less than this.
constexpr double kSlimSettled = 1e-6;
/// The last factor is tried again, as a preconditioner, when an iteration
/// lowered the energy by less than this: for so many iterations, to so much of
/// the first residual.
constexpr double kSlimReuse = 0.1;
constexpr int kSlimReuseIterations = 12;
constexpr double kSlimReuseTolerance = 1e-2;

/// A triangle at rest: its area and its hat functions' gradients in a frame of
/// its own plane, so that the Jacobian of a map is `sum_k x_k g_k^T`.
struct SlimRest {
    double mArea = 0.0;
    std::array<std::array<double, 2>, 3> mGrad{};
};

/// A 2x2 matrix `{a, b; c, d}`.
struct SlimMat2 {
    double mA, mB, mC, mD;
    double Det() const { return mA * mD - mB * mC; }
};

std::vector<SlimRest> slim_rest(const std::vector<PatchVec>& rPts,
                                const std::vector<PatchTri>& rTris) {
    std::vector<SlimRest> out(rTris.size());
    double total = 0.0;
    for (std::size_t t = 0; t < rTris.size(); ++t) {
        out[t].mArea =
            GeometryUtils::TriangleArea(rPts[rTris[t][0]], rPts[rTris[t][1]], rPts[rTris[t][2]]);
        total += out[t].mArea;
    }
    // A triangle without area has no Jacobian: a small equilateral one stands in
    // for it, which keeps it from flipping and weighs nothing beside the rest.
    const double floor =
        1e-10 * total / static_cast<double>(std::max<std::size_t>(rTris.size(), 1));
    for (std::size_t t = 0; t < rTris.size(); ++t) {
        double x1 = 0.0, x2 = 0.0, y2 = 0.0;
        if (out[t].mArea > floor) {
            const Vec3 e1 = vec3_sub(rPts[rTris[t][1]], rPts[rTris[t][0]]);
            const Vec3 e2 = vec3_sub(rPts[rTris[t][2]], rPts[rTris[t][0]]);
            x1 = vec3_norm(e1);
            x2 = vec3_dot(e1, e2) / x1;
            y2 = 2.0 * out[t].mArea / x1;
        } else {
            out[t].mArea = floor;
            x1 = std::sqrt(floor * 4.0 / std::numbers::sqrt3);
            x2 = 0.5 * x1;
            y2 = 2.0 * floor / x1;
        }
        const double inv = 1.0 / (x1 * y2);
        out[t].mGrad[0] = {-y2 * inv, (x2 - x1) * inv};
        out[t].mGrad[1] = {y2 * inv, -x2 * inv};
        out[t].mGrad[2] = {0.0, x1 * inv};
    }
    return out;
}

SlimMat2 slim_jacobian(const SlimRest& rRest, const PatchTri& rT, const double* pX) {
    SlimMat2 j{0.0, 0.0, 0.0, 0.0};
    for (std::size_t k = 0; k < 3; ++k) {
        const double u = pX[2 * rT[k]], v = pX[2 * rT[k] + 1];
        j.mA += u * rRest.mGrad[k][0];
        j.mB += u * rRest.mGrad[k][1];
        j.mC += v * rRest.mGrad[k][0];
        j.mD += v * rRest.mGrad[k][1];
    }
    return j;
}

/// `s1^2 + s2^2 + s1^-2 + s2^-2`; infinite without a positive determinant.
double slim_density(const SlimMat2& rJ) {
    const double det = rJ.Det();
    if (!(det > 0.0))
        return std::numeric_limits<double>::infinity();
    const double sq = rJ.mA * rJ.mA + rJ.mB * rJ.mB + rJ.mC * rJ.mC + rJ.mD * rJ.mD;
    return sq + sq / (det * det);
}

double slim_sum(std::size_t N, const std::vector<double>& rTerms) {
    return parallel_reduce(
        N, kSparseChunk, 0.0,
        [&](std::size_t Begin, std::size_t End) {
            double s = 0.0;
            for (std::size_t i = Begin; i < End; ++i)
                s += rTerms[i];
            return s;
        },
        [](double A, double B) { return A + B; });
}

double slim_energy(const std::vector<SlimRest>& rRest, const std::vector<PatchTri>& rTris,
                   const std::vector<double>& rX, std::vector<double>& rTerms) {
    parallel_for(rTris.size(), [&](std::size_t t) {
        rTerms[t] = rRest[t].mArea * slim_density(slim_jacobian(rRest[t], rTris[t], rX.data()));
    });
    return slim_sum(rTris.size(), rTerms);
}

/// The rotation nearest a Jacobian of positive determinant, and the weight
/// `W^T W` that makes the quadratic about it agree with the energy's gradient.
void slim_proxy(const SlimMat2& rJ, SlimMat2& rRotation, SlimMat2& rWeight) {
    const double e = 0.5 * (rJ.mA + rJ.mD), f = 0.5 * (rJ.mA - rJ.mD);
    const double g = 0.5 * (rJ.mC + rJ.mB), h = 0.5 * (rJ.mC - rJ.mB);
    const double q = std::sqrt(e * e + h * h), r = std::sqrt(f * f + g * g);
    const double s1 = q + r, s2 = rJ.Det() / s1;
    const auto weight = [](double S) { return (S + 1.0) * (S * S + 1.0) / (S * S * S); };
    const double w1 = weight(s1), w2 = weight(s2);
    rRotation = {e / q, -h / q, h / q, e / q};
    // Twice the angle of the first left singular vector is the sum of those of
    // (e, h) and (f, g).
    const double c = r > 0.0 ? (e * f - h * g) / (q * r) : 1.0;
    const double s = r > 0.0 ? (e * g + h * f) / (q * r) : 0.0;
    const double mean = 0.5 * (w1 + w2), half = 0.5 * (w1 - w2);
    rWeight = {mean + half * c, half * s, half * s, mean - half * c};
}

/// The largest step in `(0, inf]` before a triangle loses its area.
double slim_flip_step(const std::vector<PatchTri>& rTris, const std::vector<double>& rX,
                      const std::vector<double>& rD) {
    const double inf = std::numeric_limits<double>::infinity();
    return parallel_reduce(
        rTris.size(), kSparseChunk, inf,
        [&](std::size_t Begin, std::size_t End) {
            double least = inf;
            for (std::size_t t = Begin; t < End; ++t) {
                const std::size_t i = 2 * rTris[t][0], j = 2 * rTris[t][1], k = 2 * rTris[t][2];
                const double ax = rX[j] - rX[i], ay = rX[j + 1] - rX[i + 1];
                const double bx = rX[k] - rX[i], by = rX[k + 1] - rX[i + 1];
                const double px = rD[j] - rD[i], py = rD[j + 1] - rD[i + 1];
                const double qx = rD[k] - rD[i], qy = rD[k + 1] - rD[i + 1];
                // area(s) = a s^2 + b s + c, with c > 0.
                const double a = px * qy - py * qx;
                const double b = ax * qy - ay * qx + px * by - py * bx;
                const double c = ax * by - ay * bx;
                const double disc = b * b - 4.0 * a * c;
                if (a >= 0.0 && (b >= 0.0 || disc < 0.0))
                    continue;
                // The smaller positive root, in the form that does not cancel.
                const double root = 2.0 * c / (-b + std::sqrt(std::max(disc, 0.0)));
                if (root > 0.0)
                    least = std::min(least, root);
            }
            return least;
        },
        [](double A, double B) { return std::min(A, B); });
}

/// Conjugate gradients for `A x = b` preconditioned by the factor of an earlier
/// matrix, from zero; whether it got there in the few iterations worth it.
bool slim_reuse(const SparseCsr& rA, const CsrLdlt& rFactor, const std::vector<double>& rB,
                std::vector<double>& rX) {
    const std::size_t n = rB.size();
    std::vector<double> r = rB, z(n), p(n, 0.0), q(n), work;
    std::fill(rX.begin(), rX.end(), 0.0);
    double rz = 0.0, first = 0.0;
    for (int it = 0; it <= kSlimReuseIterations; ++it) {
        rFactor.Solve(r.data(), z.data(), work);
        const double now = sparse_dot(r.data(), z.data(), n);
        if (it == 0)
            first = now;
        else if (now <= kSlimReuseTolerance * kSlimReuseTolerance * first)
            return true;
        if (!(now > 0.0) || it == kSlimReuseIterations)
            return false;
        const double beta = it == 0 ? 0.0 : now / rz;
        rz = now;
        parallel_for(n, [&](std::size_t i) { p[i] = z[i] + beta * p[i]; });
        csr_multiply(rA, p.data(), q.data());
        const double alpha = rz / sparse_dot(p.data(), q.data(), n);
        if (!std::isfinite(alpha))
            return false;
        parallel_for(n, [&](std::size_t i) {
            rX[i] += alpha * p[i];
            r[i] -= alpha * q[i];
        });
    }
    return false;
}

}  // namespace

double slim_distortion(const std::vector<PatchVec>& rPts, const std::vector<PatchTri>& rTris,
                       const std::vector<double>& rU, const std::vector<double>& rV) {
    const std::vector<SlimRest> rest = slim_rest(rPts, rTris);
    double num = 0.0, den = 0.0;
    std::vector<double> x(2 * rU.size());
    for (std::size_t i = 0; i < rU.size(); ++i) {
        x[2 * i] = rU[i];
        x[2 * i + 1] = rV[i];
    }
    for (std::size_t t = 0; t < rTris.size(); ++t) {
        num += rest[t].mArea * slim_density(slim_jacobian(rest[t], rTris[t], x.data()));
        den += rest[t].mArea;
    }
    return den > 0.0 ? num / (4.0 * den) : 0.0;
}

bool slim_tutte(const std::vector<PatchVec>& rPts, const std::vector<PatchTri>& rTris,
                std::vector<double>& rU, std::vector<double>& rV) {
    bool ok = false;
    const std::vector<std::vector<std::size_t>> loops = param_boundary_loops(rTris, ok);
    if (!ok || loops.size() != 1)
        return false;
    const std::vector<std::size_t>& loop = loops[0];
    const std::size_t n = rPts.size();
    std::vector<double> along(loop.size() + 1, 0.0);
    for (std::size_t i = 0; i < loop.size(); ++i)
        along[i + 1] =
            along[i] + MathUtils::Distance(rPts[loop[i]], rPts[loop[(i + 1) % loop.size()]]);
    if (!(along.back() > 0.0))
        return false;
    rU.assign(n, 0.0);
    rV.assign(n, 0.0);
    std::vector<char> fixed(n, 0);
    const double radius = along.back() / (2.0 * MathUtils::kPi);
    for (std::size_t i = 0; i < loop.size(); ++i) {
        const double angle = 2.0 * MathUtils::kPi * along[i] / along.back();
        rU[loop[i]] = radius * std::cos(angle);
        rV[loop[i]] = radius * std::sin(angle);
        fixed[loop[i]] = 1;
    }
    std::vector<std::size_t> slot(n, n), inner;
    for (std::size_t v = 0; v < n; ++v)
        if (fixed[v] == 0) {
            slot[v] = inner.size();
            inner.push_back(v);
        }
    if (inner.empty())
        return true;
    // Each interior edge is met twice, once from each side; both ends see it.
    std::vector<SparseTriplet> triplets;
    std::vector<double> bu(inner.size(), 0.0), bv(inner.size(), 0.0);
    for (const PatchTri& t : rTris)
        for (std::size_t k = 0; k < 3; ++k)
            for (const auto& [a, b] :
                 {std::pair{t[k], t[(k + 1) % 3]}, std::pair{t[(k + 1) % 3], t[k]}}) {
                if (fixed[a] != 0)
                    continue;
                triplets.push_back({slot[a], slot[a], 1.0});
                if (fixed[b] != 0) {
                    bu[slot[a]] += rU[b];
                    bv[slot[a]] += rV[b];
                } else {
                    triplets.push_back({slot[a], slot[b], -1.0});
                }
            }
    const SparseCsr matrix = csr_from_triplets(inner.size(), inner.size(), std::move(triplets));
    std::vector<double> xu(inner.size(), 0.0), xv(inner.size(), 0.0);
    CsrLdlt factor;
    if (factor.Factor(matrix, kSlimMaxFactor)) {
        factor.Solve(bu.data(), xu.data());
        factor.Solve(bv.data(), xv.data());
    } else {
        const SparseSolveReport ru = csr_ic0_pcg(matrix, bu.data(), xu.data(), 1e-14);
        const SparseSolveReport rv = csr_ic0_pcg(matrix, bv.data(), xv.data(), 1e-14);
        if (!ru.mConverged && !rv.mConverged)
            return false;
    }
    for (std::size_t i = 0; i < inner.size(); ++i) {
        rU[inner[i]] = xu[i];
        rV[inner[i]] = xv[i];
    }
    return true;
}

std::size_t slim_minimise(const std::vector<PatchVec>& rPts, const std::vector<PatchTri>& rTris,
                          std::size_t Iterations, std::vector<double>& rU,
                          std::vector<double>& rV) {
    const std::size_t n = rU.size(), nt = rTris.size();
    if (n == 0 || nt == 0)
        return 0;
    const std::vector<SlimRest> rest = slim_rest(rPts, rTris);
    std::vector<double> x(2 * n);
    for (std::size_t i = 0; i < n; ++i) {
        x[2 * i] = rU[i];
        x[2 * i + 1] = rV[i];
    }
    std::vector<double> terms(nt);
    double energy = slim_energy(rest, rTris, x, terms);
    if (!std::isfinite(energy))
        return 0;

    // The pattern, and where each triangle's 36 entries go in it.
    SparseCsr matrix;
    std::vector<std::size_t> place(36 * nt), diagonal(2 * n);
    {
        std::vector<SparseTriplet> pattern;
        pattern.reserve(36 * nt + 2 * n);
        for (std::size_t i = 0; i < 2 * n; ++i)
            pattern.push_back({i, i, 0.0});
        for (const PatchTri& t : rTris)
            for (std::size_t r = 0; r < 6; ++r)
                for (std::size_t c = 0; c < 6; ++c)
                    pattern.push_back({2 * t[r / 2] + r % 2, 2 * t[c / 2] + c % 2, 0.0});
        matrix = csr_from_triplets(2 * n, 2 * n, std::move(pattern));
        const auto find = [&](std::size_t R, std::size_t C) {
            const auto b = matrix.mCol.begin() + static_cast<std::ptrdiff_t>(matrix.mStart[R]);
            const auto e = matrix.mCol.begin() + static_cast<std::ptrdiff_t>(matrix.mStart[R + 1]);
            return static_cast<std::size_t>(std::lower_bound(b, e, C) - matrix.mCol.begin());
        };
        parallel_for(nt, [&](std::size_t t) {
            for (std::size_t r = 0; r < 6; ++r)
                for (std::size_t c = 0; c < 6; ++c)
                    place[36 * t + 6 * r + c] =
                        find(2 * rTris[t][r / 2] + r % 2, 2 * rTris[t][c / 2] + c % 2);
        });
        for (std::size_t i = 0; i < 2 * n; ++i)
            diagonal[i] = find(i, i);
    }

    CsrLdlt factor;
    bool direct = true, reuse = false;
    std::vector<std::array<double, 42>> local(nt);
    std::vector<double> rhs(2 * n), solution(2 * n), step(2 * n), trial(2 * n);
    std::size_t taken = 0;
    while (taken < Iterations) {
        // The quadratic of each triangle: 6x6 and the right-hand side.
        parallel_for(nt, [&](std::size_t t) {
            SlimMat2 rot{}, w{};
            slim_proxy(slim_jacobian(rest[t], rTris[t], x.data()), rot, w);
            std::array<double, 42>& out = local[t];
            const auto& g = rest[t].mGrad;
            for (std::size_t a = 0; a < 3; ++a) {
                for (std::size_t b = 0; b < 3; ++b) {
                    const double k = rest[t].mArea * (g[a][0] * g[b][0] + g[a][1] * g[b][1]);
                    out[6 * (2 * a) + 2 * b] = k * w.mA;
                    out[6 * (2 * a) + 2 * b + 1] = k * w.mB;
                    out[6 * (2 * a + 1) + 2 * b] = k * w.mC;
                    out[6 * (2 * a + 1) + 2 * b + 1] = k * w.mD;
                }
                const double p = rest[t].mArea * (rot.mA * g[a][0] + rot.mB * g[a][1]);
                const double q = rest[t].mArea * (rot.mC * g[a][0] + rot.mD * g[a][1]);
                out[36 + 2 * a] = w.mA * p + w.mB * q;
                out[36 + 2 * a + 1] = w.mC * p + w.mD * q;
            }
        });
        std::fill(matrix.mValue.begin(), matrix.mValue.end(), 0.0);
        std::fill(rhs.begin(), rhs.end(), 0.0);
        for (std::size_t t = 0; t < nt; ++t) {
            for (std::size_t e = 0; e < 36; ++e)
                matrix.mValue[place[36 * t + e]] += local[t][e];
            for (std::size_t r = 0; r < 6; ++r)
                rhs[2 * rTris[t][r / 2] + r % 2] += local[t][36 + r];
        }
        // Solve for the step: `A d = b - A x`, the quadratic's descent. Moving
        // everything costs nothing, so a little of the diagonal pins it.
        csr_multiply(matrix, x.data(), solution.data());
        for (std::size_t i = 0; i < 2 * n; ++i) {
            rhs[i] -= solution[i];
            matrix.mValue[diagonal[i]] *= 1.0 + 1e-8;
        }
        const bool reused = reuse && slim_reuse(matrix, factor, rhs, step);
        if (!reused && direct)
            direct = factor.Refactor(matrix, kSlimMaxFactor);
        if (reused) {
            // The step is there.
        } else if (direct) {
            factor.Solve(rhs.data(), step.data());
        } else {
            std::fill(step.begin(), step.end(), 0.0);
            csr_ic0_pcg(matrix, rhs.data(), step.data(), 1e-6, 500);
        }
        // The energy's slope along the step is twice minus the residual's.
        const double slope = -2.0 * sparse_dot(rhs.data(), step.data(), 2 * n);
        if (!(slope < 0.0) || !std::isfinite(slope))
            break;
        double alpha = std::min(1.0, 0.8 * slim_flip_step(rTris, x, step));
        double lowered = energy;
        bool found = false;
        for (int halvings = 0; halvings < 40; ++halvings) {
            parallel_for(2 * n, [&](std::size_t i) { trial[i] = x[i] + alpha * step[i]; });
            lowered = slim_energy(rest, rTris, trial, terms);
            if (lowered <= energy + 1e-4 * alpha * slope) {
                found = true;
                break;
            }
            alpha *= 0.5;
        }
        if (!found)
            break;
        ++taken;
        x.swap(trial);
        const bool settled = energy - lowered <= kSlimSettled * energy;
        reuse = direct && energy - lowered <= kSlimReuse * energy;
        energy = lowered;
        if (settled)
            break;
    }
    for (std::size_t i = 0; i < n; ++i) {
        rU[i] = x[2 * i];
        rV[i] = x[2 * i + 1];
    }
    return taken;
}

}  // namespace meshioplusplus::detail
