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
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>

// Project includes (private, not installed)
#include "dense_eigen.hpp"

namespace meshioplusplus::detail {

namespace {

using Cplx = std::complex<double>;

constexpr double kDenseEps = std::numeric_limits<double>::epsilon();

/// `|re| + |im|`, the cheap modulus the convergence tests use.
double de_abs1(const Cplx& rZ) {
    return std::abs(rZ.real()) + std::abs(rZ.imag());
}

/// Householder reduction to tridiagonal form, with the transformation in `V`.
void de_tridiagonalise(std::vector<double>& V, std::size_t n, std::vector<double>& d,
                       std::vector<double>& e) {
    for (std::size_t j = 0; j < n; ++j)
        d[j] = V[(n - 1) * n + j];
    for (std::size_t i = n - 1; i > 0; --i) {
        double scale = 0.0;
        double h = 0.0;
        for (std::size_t k = 0; k < i; ++k)
            scale += std::abs(d[k]);
        if (scale == 0.0) {
            e[i] = d[i - 1];
            for (std::size_t j = 0; j < i; ++j) {
                d[j] = V[(i - 1) * n + j];
                V[i * n + j] = 0.0;
                V[j * n + i] = 0.0;
            }
        } else {
            for (std::size_t k = 0; k < i; ++k) {
                d[k] /= scale;
                h += d[k] * d[k];
            }
            double f = d[i - 1];
            double g = f > 0.0 ? -std::sqrt(h) : std::sqrt(h);
            e[i] = scale * g;
            h -= f * g;
            d[i - 1] = f - g;
            for (std::size_t j = 0; j < i; ++j)
                e[j] = 0.0;
            for (std::size_t j = 0; j < i; ++j) {
                f = d[j];
                V[j * n + i] = f;
                g = e[j] + V[j * n + j] * f;
                for (std::size_t k = j + 1; k < i; ++k) {
                    g += V[k * n + j] * d[k];
                    e[k] += V[k * n + j] * f;
                }
                e[j] = g;
            }
            f = 0.0;
            for (std::size_t j = 0; j < i; ++j) {
                e[j] /= h;
                f += e[j] * d[j];
            }
            const double hh = f / (h + h);
            for (std::size_t j = 0; j < i; ++j)
                e[j] -= hh * d[j];
            for (std::size_t j = 0; j < i; ++j) {
                f = d[j];
                g = e[j];
                for (std::size_t k = j; k < i; ++k)
                    V[k * n + j] -= f * e[k] + g * d[k];
                d[j] = V[(i - 1) * n + j];
                V[i * n + j] = 0.0;
            }
        }
        d[i] = h;
    }
    for (std::size_t i = 0; i + 1 < n; ++i) {
        V[(n - 1) * n + i] = V[i * n + i];
        V[i * n + i] = 1.0;
        const double h = d[i + 1];
        if (h != 0.0) {
            for (std::size_t k = 0; k <= i; ++k)
                d[k] = V[k * n + i + 1] / h;
            for (std::size_t j = 0; j <= i; ++j) {
                double g = 0.0;
                for (std::size_t k = 0; k <= i; ++k)
                    g += V[k * n + i + 1] * V[k * n + j];
                for (std::size_t k = 0; k <= i; ++k)
                    V[k * n + j] -= g * d[k];
            }
        }
        for (std::size_t k = 0; k <= i; ++k)
            V[k * n + i + 1] = 0.0;
    }
    for (std::size_t j = 0; j < n; ++j) {
        d[j] = V[(n - 1) * n + j];
        V[(n - 1) * n + j] = 0.0;
    }
    V[(n - 1) * n + n - 1] = 1.0;
    e[0] = 0.0;
}

}  // namespace

bool sym_eigen_ql(std::vector<double>& rA, std::size_t N, std::vector<double>& rW) {
    const std::size_t n = N;
    rW.assign(n, 0.0);
    if (n == 0)
        return true;
    std::vector<double>& vecs = rA;
    std::vector<double>& d = rW;
    std::vector<double> e(n, 0.0);
    de_tridiagonalise(vecs, n, d, e);

    for (std::size_t i = 1; i < n; ++i)
        e[i - 1] = e[i];
    e[n - 1] = 0.0;
    double f = 0.0;
    double tst1 = 0.0;
    for (std::size_t l = 0; l < n; ++l) {
        tst1 = std::max(tst1, std::abs(d[l]) + std::abs(e[l]));
        std::size_t m = l;
        while (m < n - 1 && std::abs(e[m]) > kDenseEps * tst1)
            ++m;
        if (m > l) {
            int iterations = 0;
            do {
                if (++iterations > 100)
                    return false;
                double g = d[l];
                double p = (d[l + 1] - g) / (2.0 * e[l]);
                double r = std::hypot(p, 1.0);
                if (p < 0.0)
                    r = -r;
                d[l] = e[l] / (p + r);
                d[l + 1] = e[l] * (p + r);
                const double dl1 = d[l + 1];
                double h = g - d[l];
                for (std::size_t i = l + 2; i < n; ++i)
                    d[i] -= h;
                f += h;
                p = d[m];
                double c = 1.0, c2 = 1.0, c3 = 1.0;
                const double el1 = e[l + 1];
                double s = 0.0, s2 = 0.0;
                for (std::size_t i = m; i-- > l;) {
                    c3 = c2;
                    c2 = c;
                    s2 = s;
                    g = c * e[i];
                    h = c * p;
                    r = std::hypot(p, e[i]);
                    e[i + 1] = s * r;
                    s = e[i] / r;
                    c = p / r;
                    p = c * d[i] - s * g;
                    d[i + 1] = h + s * (c * g + s * d[i]);
                    for (std::size_t k = 0; k < n; ++k) {
                        double* row = vecs.data() + k * n;
                        const double hk = row[i + 1];
                        row[i + 1] = s * row[i] + c * hk;
                        row[i] = c * row[i] - s * hk;
                    }
                }
                p = -s * s2 * c3 * el1 * e[l] / dl1;
                e[l] = s * p;
                d[l] = c * p;
            } while (std::abs(e[l]) > kDenseEps * tst1);
        }
        d[l] += f;
        e[l] = 0.0;
    }

    // Ascending, ties by the order found.
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::stable_sort(order.begin(), order.end(),
                     [&](std::size_t a, std::size_t b) { return d[a] < d[b]; });
    std::vector<double> w(n);
    std::vector<double> sorted(n * n);
    for (std::size_t j = 0; j < n; ++j) {
        w[j] = d[order[j]];
        for (std::size_t k = 0; k < n; ++k)
            sorted[k * n + j] = vecs[k * n + order[j]];
    }
    rW.swap(w);
    rA.swap(sorted);
    return true;
}

void jacobi_svd(std::vector<double>& rA, std::size_t Rows, std::size_t Cols,
                std::vector<double>& rS, std::vector<double>& rV) {
    const std::size_t m = Rows, n = Cols;
    // Columns contiguous while rotating.
    std::vector<double> a(m * n);
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < n; ++j)
            a[j * m + i] = rA[i * n + j];
    std::vector<double> v(n * n, 0.0);
    for (std::size_t j = 0; j < n; ++j)
        v[j * n + j] = 1.0;
    for (int sweep = 0; sweep < 60; ++sweep) {
        bool rotated = false;
        for (std::size_t p = 0; p + 1 < n; ++p)
            for (std::size_t q = p + 1; q < n; ++q) {
                double* ap = a.data() + p * m;
                double* aq = a.data() + q * m;
                double alpha = 0.0, beta = 0.0, gamma = 0.0;
                for (std::size_t i = 0; i < m; ++i) {
                    alpha += ap[i] * ap[i];
                    beta += aq[i] * aq[i];
                    gamma += ap[i] * aq[i];
                }
                if (gamma == 0.0 || std::abs(gamma) <= 1e-15 * std::sqrt(alpha * beta))
                    continue;
                rotated = true;
                const double zeta = (beta - alpha) / (2.0 * gamma);
                const double t =
                    (zeta >= 0.0 ? 1.0 : -1.0) / (std::abs(zeta) + std::sqrt(1.0 + zeta * zeta));
                const double c = 1.0 / std::sqrt(1.0 + t * t), s = c * t;
                for (std::size_t i = 0; i < m; ++i) {
                    const double x = ap[i], y = aq[i];
                    ap[i] = c * x - s * y;
                    aq[i] = s * x + c * y;
                }
                double* vp = v.data() + p * n;
                double* vq = v.data() + q * n;
                for (std::size_t i = 0; i < n; ++i) {
                    const double x = vp[i], y = vq[i];
                    vp[i] = c * x - s * y;
                    vq[i] = s * x + c * y;
                }
            }
        if (!rotated)
            break;
    }
    std::vector<double> norm(n, 0.0);
    for (std::size_t j = 0; j < n; ++j) {
        double s = 0.0;
        for (std::size_t i = 0; i < m; ++i)
            s += a[j * m + i] * a[j * m + i];
        norm[j] = std::sqrt(s);
    }
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::stable_sort(order.begin(), order.end(),
                     [&](std::size_t x, std::size_t y) { return norm[x] > norm[y]; });
    rS.assign(n, 0.0);
    rV.assign(n * n, 0.0);
    for (std::size_t j = 0; j < n; ++j) {
        const std::size_t o = order[j];
        rS[j] = norm[o];
        for (std::size_t i = 0; i < m; ++i)
            rA[i * n + j] = norm[o] > 0.0 ? a[o * m + i] / norm[o] : 0.0;
        for (std::size_t i = 0; i < n; ++i)
            rV[i * n + j] = v[o * n + i];
    }
}

bool real_eigen(const std::vector<double>& rA, std::size_t N, std::vector<Cplx>& rValues,
                std::vector<Cplx>& rVectors) {
    const std::size_t n = N;
    rValues.assign(n, Cplx{});
    rVectors.assign(n * n, Cplx{});
    if (n == 0)
        return true;
    // Hessenberg form H = Q^T A Q by Householder reflections, Q accumulated.
    std::vector<double> h(rA);
    std::vector<double> q(n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        q[i * n + i] = 1.0;
    std::vector<double> u(n);
    for (std::size_t k = 0; k + 2 < n; ++k) {
        double s = 0.0;
        for (std::size_t i = k + 1; i < n; ++i)
            s += h[i * n + k] * h[i * n + k];
        const double alpha = h[(k + 1) * n + k] > 0.0 ? -std::sqrt(s) : std::sqrt(s);
        if (alpha == 0.0)
            continue;
        std::fill(u.begin(), u.end(), 0.0);
        for (std::size_t i = k + 1; i < n; ++i)
            u[i] = h[i * n + k];
        u[k + 1] -= alpha;
        double uu = 0.0;
        for (std::size_t i = k + 1; i < n; ++i)
            uu += u[i] * u[i];
        if (uu == 0.0)
            continue;
        for (std::size_t j = 0; j < n; ++j) {
            double d = 0.0;
            for (std::size_t i = k + 1; i < n; ++i)
                d += u[i] * h[i * n + j];
            d = 2.0 * d / uu;
            for (std::size_t i = k + 1; i < n; ++i)
                h[i * n + j] -= d * u[i];
        }
        const auto apply_right = [&](std::vector<double>& rM) {
            for (std::size_t i = 0; i < n; ++i) {
                double d = 0.0;
                for (std::size_t j = k + 1; j < n; ++j)
                    d += rM[i * n + j] * u[j];
                d = 2.0 * d / uu;
                for (std::size_t j = k + 1; j < n; ++j)
                    rM[i * n + j] -= d * u[j];
            }
        };
        apply_right(h);
        apply_right(q);
    }
    std::vector<Cplx> t(n * n);
    std::vector<Cplx> z(n * n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            t[i * n + j] = i > j + 1 ? 0.0 : h[i * n + j];
            z[i * n + j] = q[i * n + j];
        }
    double norm = 0.0;
    for (const Cplx& x : t)
        norm = std::max(norm, de_abs1(x));
    if (norm == 0.0) {
        for (std::size_t i = 0; i < n; ++i)
            rVectors[i * n + i] = 1.0;
        return true;
    }

    // Shifted QR on the complex Hessenberg matrix, deflating from the bottom.
    std::vector<double> cs(n);
    std::vector<Cplx> sn(n);
    std::size_t hi = n - 1;
    int iterations = 0;
    while (hi > 0) {
        std::size_t lo = hi;
        while (lo > 0) {
            double scale = de_abs1(t[(lo - 1) * n + lo - 1]) + de_abs1(t[lo * n + lo]);
            if (scale == 0.0)
                scale = norm;
            if (de_abs1(t[lo * n + lo - 1]) <= kDenseEps * scale) {
                t[lo * n + lo - 1] = 0.0;
                break;
            }
            --lo;
        }
        if (lo == hi) {
            --hi;
            iterations = 0;
            continue;
        }
        if (++iterations > 300)
            return false;
        // Wilkinson's shift, an exceptional one every tenth step.
        Cplx shift;
        if (iterations % 10 == 0) {
            shift = t[hi * n + hi] + std::abs(t[hi * n + hi - 1]);
        } else {
            const Cplx a = t[(hi - 1) * n + hi - 1], b = t[(hi - 1) * n + hi];
            const Cplx c = t[hi * n + hi - 1], d = t[hi * n + hi];
            const Cplx half = 0.5 * (a - d);
            const Cplx root = std::sqrt(half * half + b * c);
            const Cplx plus = half + root, minus = half - root;
            const Cplx big = std::abs(plus) >= std::abs(minus) ? plus : minus;
            shift = big == Cplx{} ? d : d - b * c / big;
        }
        for (std::size_t i = lo; i <= hi; ++i)
            t[i * n + i] -= shift;
        for (std::size_t k = lo; k < hi; ++k) {
            const Cplx a = t[k * n + k], b = t[(k + 1) * n + k];
            const double r = std::hypot(std::abs(a), std::abs(b));
            if (r == 0.0) {
                cs[k] = 1.0;
                sn[k] = 0.0;
                continue;
            }
            // [c, conj(s); -s, c] with a real c: rotate b away.
            const double aa = std::abs(a);
            const Cplx phase = aa == 0.0 ? Cplx{1.0, 0.0} : a / aa;
            cs[k] = aa / r;
            sn[k] = b * std::conj(phase) / r;
            for (std::size_t j = k; j < n; ++j) {
                const Cplx x = t[k * n + j], y = t[(k + 1) * n + j];
                t[k * n + j] = cs[k] * x + std::conj(sn[k]) * y;
                t[(k + 1) * n + j] = -sn[k] * x + cs[k] * y;
            }
            t[(k + 1) * n + k] = 0.0;
        }
        for (std::size_t k = lo; k < hi; ++k) {
            const std::size_t last = std::min(k + 1, hi);
            for (std::size_t i = 0; i <= last; ++i) {
                const Cplx x = t[i * n + k], y = t[i * n + k + 1];
                t[i * n + k] = cs[k] * x + sn[k] * y;
                t[i * n + k + 1] = -std::conj(sn[k]) * x + cs[k] * y;
            }
            for (std::size_t i = 0; i < n; ++i) {
                const Cplx x = z[i * n + k], y = z[i * n + k + 1];
                z[i * n + k] = cs[k] * x + sn[k] * y;
                z[i * n + k + 1] = -std::conj(sn[k]) * x + cs[k] * y;
            }
        }
        for (std::size_t i = lo; i <= hi; ++i)
            t[i * n + i] += shift;
    }

    // Back-substitution on the triangular factor, then back to A's basis.
    std::vector<Cplx> x(n);
    for (std::size_t k = 0; k < n; ++k) {
        const Cplx lambda = t[k * n + k];
        rValues[k] = lambda;
        std::fill(x.begin(), x.end(), Cplx{});
        x[k] = 1.0;
        for (std::size_t i = k; i-- > 0;) {
            Cplx s = -t[i * n + k];
            for (std::size_t j = i + 1; j < k; ++j)
                s -= t[i * n + j] * x[j];
            Cplx d = t[i * n + i] - lambda;
            if (de_abs1(d) < kDenseEps * norm)
                d = kDenseEps * norm;
            x[i] = s / d;
        }
        double length = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            Cplx s{};
            for (std::size_t j = 0; j <= k; ++j)
                s += z[i * n + j] * x[j];
            rVectors[i * n + k] = s;
            length += std::norm(s);
        }
        length = std::sqrt(length);
        if (length > 0.0)
            for (std::size_t i = 0; i < n; ++i)
                rVectors[i * n + k] /= length;
    }
    return true;
}

bool complex_solve(std::vector<Cplx> A, std::size_t N, std::vector<Cplx>& rB) {
    for (std::size_t k = 0; k < N; ++k) {
        std::size_t pivot = k;
        for (std::size_t i = k + 1; i < N; ++i)
            if (std::abs(A[i * N + k]) > std::abs(A[pivot * N + k]))
                pivot = i;
        if (!(std::abs(A[pivot * N + k]) > 0.0))
            return false;
        if (pivot != k) {
            for (std::size_t j = 0; j < N; ++j)
                std::swap(A[k * N + j], A[pivot * N + j]);
            std::swap(rB[k], rB[pivot]);
        }
        for (std::size_t i = k + 1; i < N; ++i) {
            const Cplx f = A[i * N + k] / A[k * N + k];
            for (std::size_t j = k; j < N; ++j)
                A[i * N + j] -= f * A[k * N + j];
            rB[i] -= f * rB[k];
        }
    }
    for (std::size_t k = N; k-- > 0;) {
        for (std::size_t j = k + 1; j < N; ++j)
            rB[k] -= A[k * N + j] * rB[j];
        rB[k] /= A[k * N + k];
    }
    return true;
}

}  // namespace meshioplusplus::detail
