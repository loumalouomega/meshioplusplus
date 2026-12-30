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
// Project includes (private, not installed)
#include "tet_fan.hpp"

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

// Project includes (private, not installed)
#include "fem_kernels.hpp"

namespace meshioplusplus::detail {

namespace {

// The size of the boxes, in the inverse hyperbolic sine of the cotangents: one after
// another, while the shortest path costs so much of what there is.
constexpr std::array<double, 4> kTfaBoxes{0.5, 0.2, 0.08, 0.04};
constexpr double kTfaClose = 0.8;
// What rounding may take from an angle, and add to the sum of them (radians).
constexpr double kTfaLess = 0.999;
constexpr double kTfaMore = 1e-6;
// The most that a cotangent may be off, relatively; past that nothing is said.
constexpr double kTfaRounding = 1e-3;

constexpr double kTfaNever = std::numeric_limits<double>::infinity();

struct TfaRange {
    double mLow, mHigh;
};

class TfaFan {
public:
    TfaFan(double Least, double Angle, std::int64_t& rWork)
        : mLeast(Least), mAngle(Angle), mrWork(rWork) {}

    // The cost of the cheapest path over one point or more, from the place in `rFrom`, a
    // range for each cotangent, to that in `rTo`; or some path's that costs no more than
    // there is, or more than that when there is none.
    double Cheapest(const std::array<TfaRange, 2>& rFrom, const std::array<TfaRange, 2>& rTo,
                    double Size) {
        double most = 3.0;
        for (const auto* p_place : {&rFrom, &rTo})
            for (const TfaRange& r_y : *p_place)
                most = std::max({most, std::fabs(r_y.mLow), std::fabs(r_y.mHigh)});
        const auto half = static_cast<int>(std::ceil((std::asinh(most) + 1.0) / Size));
        std::vector<TfaRange> boxes;
        for (int i = -half; i < half; ++i)
            boxes.push_back({i == -half ? -kTfaNever : std::sinh(i * Size),
                             i == half - 1 ? kTfaNever : std::sinh((i + 1) * Size)});
        const std::size_t n = boxes.size();
        mrWork -= static_cast<std::int64_t>(4 * n * n);
        std::vector<double> step(n * n);
        std::array<std::vector<double>, 2> first, last;
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j)
                step[i * n + j] = Step(boxes[i], boxes[j]);
            for (std::size_t end = 0; end < 2; ++end) {
                first[end].push_back(Step(rFrom[end], boxes[i]));
                last[end].push_back(Step(boxes[i], rTo[end]));
            }
        }
        // Of each pair of boxes: the least it costs to get there.
        std::vector<double> cost(n * n, kTfaNever);
        std::vector<std::size_t> now, next;
        double best = kTfaNever;
        const auto reach = [&](std::size_t I, std::size_t J, double Cost) {
            // One more at least has to follow.
            if (!(Cost + mLeast <= mAngle) || !(Cost < cost[I * n + J]) ||
                !(boxes[I].mHigh + boxes[J].mHigh > 0.0))
                return false;
            cost[I * n + J] = Cost;
            best = std::min(best, Cost + std::max({mLeast, last[0][I], last[1][J]}));
            return true;
        };
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j)
                if (reach(i, j, std::max({mLeast, first[0][i], first[1][j]})))
                    now.push_back(i * n + j);
        std::vector<std::uint8_t> queued(n * n, 0);
        while (!now.empty() && best > mAngle && mrWork > 0) {
            next.clear();
            for (const std::size_t place : now) {
                const double here = cost[place];
                const double* p_a = &step[place / n * n];
                const double* p_b = &step[place % n * n];
                if (here + 2.0 * mLeast > mAngle)
                    continue;
                for (std::size_t i = 0; i < n; ++i) {
                    const double to = here + std::max(mLeast, p_a[i]);
                    if (to + mLeast > mAngle)
                        continue;
                    mrWork -= static_cast<std::int64_t>(n);
                    for (std::size_t j = 0; j < n; ++j)
                        if (reach(i, j, std::max(to, here + p_b[j])) && queued[i * n + j] == 0) {
                            queued[i * n + j] = 1;
                            next.push_back(i * n + j);
                        }
                }
            }
            for (const std::size_t place : next)
                queued[place] = 0;
            now.swap(next);
        }
        return now.empty() || best <= mAngle ? best : 0.0;  // 0: out of work
    }

private:
    // The least angle at the edge with which `cot q` can be `To` or more after `cot p`,
    // for one `From`.
    double Least(double From, double To) const {
        if (!(To > From))
            return 0.0;
        if (std::isinf(From))
            return 0.0;  // the largest of a box without an end: anything goes
        const double up = std::sqrt(1.0 + From * From) / std::tan(mLeast);
        const double most = std::hypot(From, up);
        return To < most ? std::max(0.0, std::atan2(up, From) - std::acos(To / most)) : kTfaNever;
    }
    double Least(const TfaRange& rFrom, const TfaRange& rTo) const {
        return std::min(Least(rFrom.mLow, rTo.mLow), Least(rFrom.mHigh, rTo.mLow));
    }
    double Step(const TfaRange& rP, const TfaRange& rQ) const {
        return std::max(Least(rP, rQ), Least(rQ, rP));
    }

    double mLeast, mAngle;
    std::int64_t& mrWork;
};

// The cotangents of the angles at the two ends of the edge, as ranges; false when
// rounding leaves too much open.
bool tfa_place(const Vec3& rA, const Vec3& rB, const Vec3& rP, std::array<TfaRange, 2>& rOut) {
    const Vec3 along = vec3_sub(rB, rA), to = vec3_sub(rP, rA);
    const double length = std::sqrt(vec3_norm_sq(along));
    if (!(length > 0.0))
        return false;
    const double off = std::sqrt(vec3_norm_sq(vec3_cross(along, to))) / length;
    const double at = vec3_dot(along, to) / length;
    double size = 0.0;
    for (const Vec3* p : {&rA, &rB, &rP})
        for (const double x : *p)
            size = std::max(size, std::fabs(x));
    const double open = 1e-12 + 1e-14 * size / off;
    if (!(open <= kTfaRounding))
        return false;
    const auto range = [&](double X) {
        const double y = X / off, by = open * (1.0 + std::fabs(y));
        return TfaRange{y - by, y + by};
    };
    rOut = {range(at), range(length - at)};
    return true;
}

}  // namespace

bool tet_fan_is_flat(const Vec3& rA, const Vec3& rB, const Vec3& rC, const Vec3& rD, double Angle,
                     double LeastDeg, std::int64_t& rWork) {
    // A single tetrahedron.
    if (tet_min_dihedral(rA, rB, rC, rD) >= kTfaLess * LeastDeg)
        return false;
    const double least = kTfaLess * LeastDeg / kTetRadToDeg, angle = Angle + kTfaMore;
    if (angle < 2.0 * least)
        return true;
    std::array<TfaRange, 2> from{}, to{};
    if (!tfa_place(rA, rB, rC, from) || !tfa_place(rA, rB, rD, to))
        return false;
    TfaFan fan(least, angle, rWork);
    for (const double size : kTfaBoxes) {
        const double cost = fan.Cheapest(from, to, size);
        if (cost > angle)
            return true;
        if (rWork <= 0 || cost < kTfaClose * angle)
            return false;
    }
    return false;
}

}  // namespace meshioplusplus::detail
