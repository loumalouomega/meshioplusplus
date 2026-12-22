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

// The nesting parity of closed components. See component_nesting.hpp.

// System includes
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "component_nesting.hpp"
#include "tri_bvh.hpp"

namespace meshioplusplus::detail {

namespace {

constexpr double kCnBeta = 2.0;         // the opening ratio of octree_mesh's first pass
constexpr double kCnIntegerGap = 0.05;  // farther from an integer, a point is on a wall
constexpr double kCnFourPi = 12.566370614359172954;

enum class CnProbe : std::uint8_t { Even, Odd, OnWall };

// The component's extreme vertices: lowest and highest along each axis.
std::array<Vec3, 6> cn_extremes(const TriangleSoup& rSoup, std::size_t Begin, std::size_t End) {
    std::array<Vec3, 6> out{};
    out.fill(rSoup.mCorners[3 * Begin]);
    for (std::size_t i = 3 * Begin; i < 3 * End; ++i) {
        const Vec3& r_p = rSoup.mCorners[i];
        for (std::size_t d = 0; d < 3; ++d) {
            if (r_p[d] < out[2 * d][d])
                out[2 * d] = r_p;
            if (r_p[d] > out[2 * d + 1][d])
                out[2 * d + 1] = r_p;
        }
    }
    return out;
}

CnProbe cn_probe(const TriangleSoup& rSoup, const TriBvh& rTree, std::size_t Begin, std::size_t End,
                 const Vec3& rQ) {
    double own = 0.0;
    for (std::size_t t = Begin; t < End; ++t) {
        const Vec3* c = &rSoup.mCorners[3 * t];
        own += tri_solid_angle(c[0], c[1], c[2], rQ);
    }
    const double others = fast_winding(rTree, rQ, kCnBeta) - own / kCnFourPi;
    const double nearest = std::round(others);
    if (!(std::fabs(others - nearest) <= kCnIntegerGap))
        return CnProbe::OnWall;
    return std::fmod(std::fabs(nearest), 2.0) == 1.0 ? CnProbe::Odd : CnProbe::Even;
}

}  // namespace

std::vector<std::uint8_t> odd_nesting(const TriangleSoup& rSoup,
                                      const std::vector<std::int64_t>& rStart) {
    const std::size_t count = rStart.empty() ? 0 : rStart.size() - 1;
    std::vector<std::uint8_t> odd(count, 0);
    if (count < 2)
        return odd;
    const TriBvh tree = build_tri_bvh(rSoup);
    parallel_for(
        count,
        [&](std::size_t c) {
            const auto begin = static_cast<std::size_t>(rStart[c]);
            const auto end = static_cast<std::size_t>(rStart[c + 1]);
            if (begin == end)
                return;
            bool any_odd = false;
            // Nearly every component is decided by the first point: it is outside
            // the others, and one such point is enough.
            for (const Vec3& r_q : cn_extremes(rSoup, begin, end)) {
                const CnProbe p = cn_probe(rSoup, tree, begin, end, r_q);
                if (p == CnProbe::Even)
                    return;
                any_odd = any_odd || p == CnProbe::Odd;
            }
            odd[c] = any_odd ? 1 : 0;
        },
        1);
    return odd;
}

}  // namespace meshioplusplus::detail
