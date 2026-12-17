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

// Project includes
#include "math_utils.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/parallel.hpp"
#include "offset_normals.hpp"

namespace meshioplusplus::detail {

using detail::Vec3;

OffsetNormals offset_normals(const std::vector<double>& rX,
                             const std::vector<std::array<std::int64_t, 4>>& rFaces, double Sign,
                             int SmoothIterations) {
    const std::size_t np = rX.size() / 3;
    const std::size_t nf = rFaces.size();
    const auto& faces = rFaces;
    const auto point = [&](std::int64_t P) {
        const auto i = static_cast<std::size_t>(P);
        return Vec3{rX[3 * i], rX[3 * i + 1], rX[3 * i + 2]};
    };
    const auto corners = [&](std::size_t F) { return faces[F][3] >= 0 ? 4 : 3; };
    // Unit face normals along the growth, and each point's faces with its
    // corner angle there.
    const double sign = Sign;
    std::vector<Vec3> fn(nf);
    std::vector<std::size_t> around_start(np + 1, 0);
    std::vector<std::size_t> nbr_raw_start(np + 1, 0);
    for (std::size_t f = 0; f < nf; ++f) {
        const int k = corners(f);
        for (int i = 0; i < k; ++i) {
            const std::size_t p = static_cast<std::size_t>(faces[f][static_cast<std::size_t>(i)]);
            ++around_start[p + 1];
            nbr_raw_start[p + 1] += 2;
        }
    }
    for (std::size_t p = 0; p < np; ++p) {
        around_start[p + 1] += around_start[p];
        nbr_raw_start[p + 1] += nbr_raw_start[p];
    }
    std::vector<std::pair<std::size_t, double>> around(around_start[np]);
    std::vector<std::int64_t> nbrs_raw(nbr_raw_start[np]);
    std::vector<std::size_t> around_fill(around_start.begin(), around_start.begin() + np);
    std::vector<std::size_t> nbr_fill(nbr_raw_start.begin(), nbr_raw_start.begin() + np);

    for (std::size_t f = 0; f < nf; ++f) {
        const int k = corners(f);
        Vec3 n{0.0, 0.0, 0.0};
        for (int i = 0; i < k; ++i) {
            const Vec3 a = point(faces[f][static_cast<std::size_t>(i)]);
            const Vec3 b = point(faces[f][static_cast<std::size_t>((i + 1) % k)]);
            n = {n[0] + (a[1] - b[1]) * (a[2] + b[2]), n[1] + (a[2] - b[2]) * (a[0] + b[0]),
                 n[2] + (a[0] - b[0]) * (a[1] + b[1])};
        }
        n = detail::MathUtils::UnitByDivision(n);
        fn[f] = {sign * n[0], sign * n[1], sign * n[2]};
        for (int i = 0; i < k; ++i) {
            const std::int64_t p = faces[f][static_cast<std::size_t>(i)];
            const std::int64_t q = faces[f][static_cast<std::size_t>((i + 1) % k)];
            const std::int64_t r = faces[f][static_cast<std::size_t>((i + k - 1) % k)];
            const Vec3 u = detail::MathUtils::UnitByDivision(detail::vec3_sub(point(q), point(p)));
            const Vec3 v = detail::MathUtils::UnitByDivision(detail::vec3_sub(point(r), point(p)));
            const double angle = std::acos(std::clamp(detail::vec3_dot(u, v), -1.0, 1.0));
            const std::size_t pu = static_cast<std::size_t>(p);
            around[around_fill[pu]++] = {f, angle};
            nbrs_raw[nbr_fill[pu]++] = q;
            nbrs_raw[nbr_fill[pu]++] = r;
        }
    }
    std::vector<std::size_t> nbr_start(np + 1, 0);
    std::vector<std::int64_t> nbrs;
    nbrs.reserve(nbrs_raw.size());
    for (std::size_t p = 0; p < np; ++p) {
        const auto b = nbrs_raw.begin() + static_cast<std::ptrdiff_t>(nbr_raw_start[p]);
        const auto e = nbrs_raw.begin() + static_cast<std::ptrdiff_t>(nbr_raw_start[p + 1]);
        std::sort(b, e);
        const auto u = std::unique(b, e);
        nbrs.insert(nbrs.end(), b, u);
        nbr_start[p + 1] = nbrs.size();
    }
    // Each point's most normal normal (Aubry and Löhner 2009): from the
    // angle-weighted mean, steps toward the face that sees it least.
    std::vector<Vec3> dir(np, Vec3{0.0, 0.0, 0.0});
    std::vector<double> stretch(np, 0.0), seen(np, 0.0);
    std::vector<char> used(np, 0), not_visible(np, 0);
    parallel_for(
        np,
        [&](std::size_t P) {
            const std::size_t ab = around_start[P];
            const std::size_t ae = around_start[P + 1];
            if (ab == ae)
                return;
            used[P] = 1;
            Vec3 m{0.0, 0.0, 0.0};
            for (std::size_t idx = ab; idx < ae; ++idx) {
                const auto& [f, w] = around[idx];
                m = {m[0] + w * fn[f][0], m[1] + w * fn[f][1], m[2] + w * fn[f][2]};
            }
            Vec3 n = detail::MathUtils::UnitByDivision(m);
            const auto least = [&](const Vec3& rN, std::size_t& rWho) {
                double lo = std::numeric_limits<double>::infinity();
                for (std::size_t idx = ab; idx < ae; ++idx) {
                    const std::size_t f = around[idx].first;
                    const double d = detail::vec3_dot(rN, fn[f]);
                    if (d < lo) {
                        lo = d;
                        rWho = f;
                    }
                }
                return lo;
            };
            std::size_t who = 0;
            Vec3 best = n;
            double best_lo = least(n, who);
            for (int it = 0; it < 100 && (ae - ab) > 1; ++it) {
                const double eta = 1.0 / double(it + 2);
                n = detail::MathUtils::UnitByDivision(
                    {n[0] + eta * fn[who][0], n[1] + eta * fn[who][1], n[2] + eta * fn[who][2]});
                const double lo = least(n, who);
                if (lo > best_lo) {
                    best_lo = lo;
                    best = n;
                }
            }
            dir[P] = best;
            if (!(best_lo > kOffsetVisible)) {
                not_visible[P] = 1;
                return;
            }
            stretch[P] = 1.0 / std::max(best_lo, 1.0 / kOffsetMaxStretch);
            seen[P] = best_lo;
        },
        64);
    // Smoothed directions (6.9.1): each moved toward its neighbours' mean,
    // kept while every face around it still sees it at more than half the
    // least cosine its most normal normal had (Jacobi passes, so the result
    // does not depend on the order).
    const auto least_cos = [&](std::size_t P, const Vec3& rN) {
        double lo = std::numeric_limits<double>::infinity();
        for (std::size_t idx = around_start[P]; idx < around_start[P + 1]; ++idx) {
            const std::size_t f = around[idx].first;
            lo = std::min(lo, detail::vec3_dot(rN, fn[f]));
        }
        return lo;
    };
    for (int it = 0; it < SmoothIterations; ++it) {
        std::vector<Vec3> next = dir;
        parallel_for(
            np,
            [&](std::size_t P) {
                const std::size_t nb = nbr_start[P];
                const std::size_t ne = nbr_start[P + 1];
                if (!(stretch[P] > 0.0) || nb == ne)
                    return;
                Vec3 m = dir[P];
                for (std::size_t idx = nb; idx < ne; ++idx) {
                    const std::size_t q = static_cast<std::size_t>(nbrs[idx]);
                    const auto& r_q = dir[q];
                    if (stretch[q] > 0.0)
                        m = {m[0] + r_q[0], m[1] + r_q[1], m[2] + r_q[2]};
                }
                const Vec3 n = detail::MathUtils::UnitByDivision(m);
                const double lo = least_cos(P, n);
                if (lo > 0.5 * seen[P] && lo > kOffsetVisible)
                    next[P] = n;
            },
            64);
        dir = std::move(next);
    }
    if (SmoothIterations > 0)
        for (std::size_t p = 0; p < np; ++p)
            if (stretch[p] > 0.0)
                stretch[p] = 1.0 / std::max(least_cos(p, dir[p]), 1.0 / kOffsetMaxStretch);
    OffsetNormals out;
    out.mFaceNormals = std::move(fn);
    out.mNeighbourStart = std::move(nbr_start);
    out.mNeighbours = std::move(nbrs);
    out.mDirections = std::move(dir);
    out.mStretch = std::move(stretch);
    out.mSeen = std::move(seen);
    out.mUsed = std::move(used);
    out.mNotVisible = std::move(not_visible);
    return out;
}

}  // namespace meshioplusplus::detail
