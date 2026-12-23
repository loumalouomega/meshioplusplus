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
// See loop_strip.hpp.

// System includes
#include <cstddef>
#include <limits>

// Project includes (private, not installed)
#include "geometry_utils.hpp"
#include "loop_strip.hpp"

namespace meshioplusplus::detail {

std::vector<std::array<std::int64_t, 3>> loop_strip(const std::vector<Vec3>& rA,
                                                    const std::vector<Vec3>& rB) {
    const std::size_t n = rA.size(), m = rB.size();
    if (n < 3 || m < 3 || (n + 1) > (std::size_t{1} << 26U) / (m + 1))
        return {};
    std::size_t from_a = 0, from_b = 0;
    double least = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < m; ++j)
            if (const double d = vec3_norm_sq(vec3_sub(rA[i], rB[j])); d < least) {
                least = d;
                from_a = i;
                from_b = j;
            }
    // The second loop is walked backwards.
    const auto a = [&](std::size_t I) { return (from_a + I) % n; };
    const auto b = [&](std::size_t J) { return (from_b + 2 * m - J) % m; };
    const auto cost = [&](const Vec3& rP, const Vec3& rQ, const Vec3& rR, const Vec3& rFrom,
                          const Vec3& rTo) {
        return GeometryUtils::TriangleArea(rP, rQ, rR) + 0.01 * vec3_norm_sq(vec3_sub(rFrom, rTo));
    };
    std::vector<double> best(m + 1, 0.0);
    std::vector<std::uint8_t> along_a((n + 1) * (m + 1), 0);
    for (std::size_t i = 0; i <= n; ++i)
        for (std::size_t j = 0; j <= m; ++j) {
            if (i == 0 && j == 0)
                continue;
            const Vec3 &r_a = rA[a(i)], &r_b = rB[b(j)];
            double up = std::numeric_limits<double>::infinity(), left = up;
            if (i > 0)
                up = best[j] + cost(rA[a(i - 1)], r_a, r_b, r_a, r_b);
            if (j > 0)
                left = best[j - 1] + cost(rB[b(j - 1)], r_b, r_a, r_a, r_b);
            along_a[i * (m + 1) + j] = up <= left ? 1 : 0;
            best[j] = up <= left ? up : left;
        }
    std::vector<std::array<std::int64_t, 3>> out;
    out.reserve(n + m);
    const auto id = [](std::size_t I) { return static_cast<std::int64_t>(I); };
    for (std::size_t i = n, j = m; i + j > 0;) {
        if (along_a[i * (m + 1) + j]) {
            out.push_back({id(a(i - 1)), id(a(i)), id(n + b(j))});
            --i;
        } else {
            out.push_back({id(n + b(j)), id(n + b(j - 1)), id(a(i))});
            --j;
        }
    }
    return out;
}

}  // namespace meshioplusplus::detail
