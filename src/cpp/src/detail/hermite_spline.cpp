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
#include <cstddef>
#include <vector>

// Project includes (private, not installed)
#include "hermite_spline.hpp"

namespace meshioplusplus::detail {

namespace {

// Solve the tridiagonal system (sub, diag, sup) for every column of rB, in place.
void hs_tridiagonal(const std::vector<double>& rSub, std::vector<double> Diag,
                    const std::vector<double>& rSup, std::vector<double>& rB, std::size_t Columns) {
    const std::size_t n = Diag.size();
    for (std::size_t i = 1; i < n; ++i) {
        const double w = rSub[i] / Diag[i - 1];
        Diag[i] -= w * rSup[i - 1];
        for (std::size_t c = 0; c < Columns; ++c)
            rB[i * Columns + c] -= w * rB[(i - 1) * Columns + c];
    }
    for (std::size_t i = n; i-- > 0;)
        for (std::size_t c = 0; c < Columns; ++c) {
            double v = rB[i * Columns + c];
            if (i + 1 < n)
                v -= rSup[i] * rB[(i + 1) * Columns + c];
            rB[i * Columns + c] = v / Diag[i];
        }
}

}  // namespace

std::vector<double> hermite_slopes(HermiteKind Kind, const std::vector<double>& rT,
                                   const std::vector<double>& rY, std::size_t Columns,
                                   bool Closed) {
    const std::size_t k = rY.size() / Columns;
    const std::size_t spans = Closed ? k : k - 1;
    const auto h = [&](std::size_t S) { return rT[S + 1] - rT[S]; };
    const auto delta = [&](std::size_t S, std::size_t C) {
        return (rY[((S + 1) % k) * Columns + C] - rY[S * Columns + C]) / h(S);
    };
    std::vector<double> m(k * Columns, 0.0);
    if (spans == 1) {
        for (std::size_t i = 0; i < k; ++i)
            for (std::size_t c = 0; c < Columns; ++c)
                m[i * Columns + c] = delta(0, c);
        return m;
    }
    const auto before = [&](std::size_t I) { return I == 0 ? spans - 1 : I - 1; };
    if (Kind == HermiteKind::CatmullRom) {
        for (std::size_t i = 0; i < k; ++i) {
            const bool end = !Closed && (i == 0 || i + 1 == k);
            for (std::size_t c = 0; c < Columns; ++c) {
                if (end) {
                    m[i * Columns + c] = delta(i == 0 ? 0 : spans - 1, c);
                    continue;
                }
                const std::size_t a = before(i), b = i;
                m[i * Columns + c] = (h(b) * delta(a, c) + h(a) * delta(b, c)) / (h(a) + h(b));
            }
        }
        return m;
    }
    // Continuity of the second derivative at station i:
    // m[i-1] / h[i-1] + 2 m[i] (1 / h[i-1] + 1 / h[i]) + m[i+1] / h[i]
    //     = 3 (delta[i-1] / h[i-1] + delta[i] / h[i]).
    std::vector<double> sub(k, 0.0), diag(k, 0.0), sup(k, 0.0);
    for (std::size_t i = 0; i < k; ++i) {
        const bool first = !Closed && i == 0, last = !Closed && i + 1 == k;
        if (!first) {
            const std::size_t a = before(i);
            sub[i] = 1.0 / h(a);
            diag[i] += 2.0 / h(a);
            for (std::size_t c = 0; c < Columns; ++c)
                m[i * Columns + c] += 3.0 * delta(a, c) / h(a);
        }
        if (!last) {
            sup[i] = 1.0 / h(i);
            diag[i] += 2.0 / h(i);
            for (std::size_t c = 0; c < Columns; ++c)
                m[i * Columns + c] += 3.0 * delta(i, c) / h(i);
        }
    }
    if (!Closed) {
        hs_tridiagonal(sub, diag, sup, m, Columns);
        return m;
    }
    if (k == 2) {
        // Both neighbours of a station are the other one.
        const double a = diag[0], b = sub[0] + sup[0], d = diag[1], e = sub[1] + sup[1];
        const double det = a * d - b * e;
        for (std::size_t c = 0; c < Columns; ++c) {
            const double r0 = m[c], r1 = m[Columns + c];
            m[c] = (d * r0 - b * r1) / det;
            m[Columns + c] = (a * r1 - e * r0) / det;
        }
        return m;
    }
    // Cyclic: Sherman and Morrison on the two corner entries.
    const double top = sub[0], bottom = sup[k - 1], gamma = -diag[0];
    diag[0] -= gamma;
    diag[k - 1] -= top * bottom / gamma;
    std::vector<double> z(k, 0.0);
    z[0] = gamma;
    z[k - 1] = bottom;
    hs_tridiagonal(sub, diag, sup, m, Columns);
    hs_tridiagonal(sub, diag, sup, z, 1);
    const double denom = 1.0 + z[0] + top * z[k - 1] / gamma;
    for (std::size_t c = 0; c < Columns; ++c) {
        const double f = (m[c] + top * m[(k - 1) * Columns + c] / gamma) / denom;
        for (std::size_t i = 0; i < k; ++i)
            m[i * Columns + c] -= f * z[i];
    }
    return m;
}

void hermite_eval(const std::vector<double>& rT, const std::vector<double>& rY,
                  const std::vector<double>& rSlopes, std::size_t Columns, std::size_t Span,
                  double T, double* pX, double* pD) {
    const std::size_t k = rY.size() / Columns;
    const std::size_t a = Span * Columns, b = ((Span + 1) % k) * Columns;
    const double h = rT[Span + 1] - rT[Span];
    const double u = (T - rT[Span]) / h;
    const double u2 = u * u, u3 = u2 * u;
    const double h01 = 3.0 * u2 - 2.0 * u3, h10 = u3 - 2.0 * u2 + u, h11 = u3 - u2;
    for (std::size_t c = 0; c < Columns; ++c) {
        const double ya = rY[a + c], dy = rY[b + c] - rY[a + c];
        const double ma = rSlopes[a + c] * h, mb = rSlopes[b + c] * h;
        // Written about the first value, so equal ends and no slope give it exactly.
        pX[c] = ya + (h01 * dy + h10 * ma + h11 * mb);
        if (pD != nullptr)
            pD[c] = ((6.0 * u - 6.0 * u2) * dy + (3.0 * u2 - 4.0 * u + 1.0) * ma +
                     (3.0 * u2 - 2.0 * u) * mb) /
                    h;
    }
}

}  // namespace meshioplusplus::detail
