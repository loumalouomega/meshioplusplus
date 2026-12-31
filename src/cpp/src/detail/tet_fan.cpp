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

// The size of the boxes, in the inverse hyperbolic sine of the cotangents. They are
// halved so many times, while the shortest path costs so much of what there is. The last
// halvings take long: from so many on, what it lacks may be so many times what the last
// two gave, no more.
constexpr double kTfaBox = 0.5;
constexpr int kTfaHalved = 6;
constexpr double kTfaClose = 0.7;
constexpr int kTfaLong = 4;
constexpr double kTfaAhead = 2.0;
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
    TfaFan(const std::array<TfaRange, 2>& rFrom, const std::array<TfaRange, 2>& rTo, double Least,
           double Angle, std::int64_t& rWork)
        : mrFrom(rFrom), mrTo(rTo), mLeast(Least), mAngle(Angle), mrWork(rWork) {}

    // Whether every path over one point or more costs more than there is.
    bool CostsMore() {
        double most = 3.0;
        for (const auto* p_place : {&mrFrom, &mrTo})
            for (const TfaRange& r_y : *p_place)
                most = std::max({most, std::fabs(r_y.mLow), std::fabs(r_y.mHigh)});
        auto half = static_cast<std::size_t>(std::ceil((std::asinh(most) + 1.0) / kTfaBox));
        double size = kTfaBox;
        SetBoxes(half, size);
        for (std::size_t i = 0; i < mBoxes.size(); ++i)
            for (std::size_t j = 0; j < mBoxes.size(); ++j)
                Add(i, j, mLeast);
        std::array<double, 2> was{};
        for (int level = 0;; ++level) {
            Spread(mrFrom, mAfter, mBefore);
            double best = kTfaNever;
            for (std::size_t p = 0; p < mPlaces.size(); ++p)
                best = std::min(best, mBefore[p] + Start(mrTo, mPlaces[p]));
            if (mrWork <= 0)
                return false;
            if (best > mAngle)
                return true;
            if (level == kTfaHalved || best < kTfaClose * mAngle ||
                (level >= kTfaLong && mAngle - best > kTfaAhead * (best - was[0])))
                return false;
            was = {was[1], best};
            // Only places that a path within the angle can go through are looked at closer.
            std::vector<double> after;
            Spread(mrTo, mBefore, after);
            if (mrWork <= 0)
                return false;
            const std::vector<std::array<std::size_t, 2>> places = std::move(mPlaces);
            const std::vector<double> before = std::move(mBefore);
            mPlaces.clear();
            mAfter.clear();
            half *= 2;
            size *= 0.5;
            SetBoxes(half, size);
            for (std::size_t first = 0, end = 0; first < places.size(); first = end) {
                while (end < places.size() && places[end][0] == places[first][0])
                    ++end;
                for (std::size_t a = 0; a < 2; ++a)
                    for (std::size_t p = first; p < end; ++p)
                        if (before[p] + after[p] <= mAngle)
                            for (std::size_t b = 0; b < 2; ++b)
                                Add(2 * places[p][0] + a, 2 * places[p][1] + b, after[p]);
            }
        }
    }

private:
    void SetBoxes(std::size_t Half, double Size) {
        const std::size_t n = 2 * Half;
        const auto at = [&](std::size_t I) {
            return std::sinh((static_cast<double>(I) - static_cast<double>(Half)) * Size);
        };
        mBoxes.clear();
        for (std::size_t i = 0; i < n; ++i)
            mBoxes.push_back({i == 0 ? -kTfaNever : at(i), i == n - 1 ? kTfaNever : at(i + 1)});
        mrWork -= static_cast<std::int64_t>(4 * n * n);
        mSteps.resize(n * n);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = i; j < n; ++j)
                mSteps[i * n + j] = mSteps[j * n + i] = Step(mBoxes[i], mBoxes[j]);
    }

    // The places are sorted by their first box.
    void Add(std::size_t I, std::size_t J, double After) {
        if (!(mBoxes[I].mHigh + mBoxes[J].mHigh > 0.0))
            return;
        mPlaces.push_back({I, J});
        mAfter.push_back(After);
    }

    // What a step to a place costs from one end of the fan.
    double Start(const std::array<TfaRange, 2>& rEnd, const std::array<std::size_t, 2>& rP) const {
        return std::max({mLeast, Step(rEnd[0], mBoxes[rP[0]]), Step(rEnd[1], mBoxes[rP[1]])});
    }

    // Of each place: the least it costs to get there from an end, where that and `rRest`,
    // no more than what it costs to go on, are within the angle.
    void Spread(const std::array<TfaRange, 2>& rEnd, const std::vector<double>& rRest,
                std::vector<double>& rCost) {
        const std::size_t n = mBoxes.size();
        rCost.assign(mPlaces.size(), kTfaNever);
        // The places of each first box, and the least of the rest there.
        std::vector<std::size_t> row(n + 1, 0);
        std::vector<double> rest(n, kTfaNever);
        for (std::size_t p = 0; p < mPlaces.size(); ++p) {
            const std::size_t i = mPlaces[p][0];
            ++row[i + 1];
            rest[i] = std::min(rest[i], rRest[p]);
        }
        for (std::size_t i = 0; i < n; ++i)
            row[i + 1] += row[i];
        // A step costs `mLeast` or more, so of the places whose cost is within one such
        // band none can get cheaper once all those of the bands before were left.
        std::vector<std::vector<std::size_t>> bands(static_cast<std::size_t>(mAngle / mLeast) + 2);
        const auto band = [&](double Cost) {
            return std::min(bands.size() - 1, static_cast<std::size_t>(Cost / mLeast));
        };
        for (std::size_t p = 0; p < mPlaces.size(); ++p)
            if (const double cost = Start(rEnd, mPlaces[p]); cost + rRest[p] <= mAngle) {
                rCost[p] = cost;
                bands[band(cost)].push_back(p);
            }
        for (std::size_t b = 0; b < bands.size(); ++b)
            for (std::size_t k = 0; k < bands[b].size() && mrWork > 0; ++k) {
                const std::size_t p = bands[b][k];
                const double here = rCost[p];
                if (band(here) != b)
                    continue;  // it was left before, for less
                const double* p_a = &mSteps[mPlaces[p][0] * n];
                const double* p_b = &mSteps[mPlaces[p][1] * n];
                mrWork -= static_cast<std::int64_t>(n);
                for (std::size_t i = 0; i < n; ++i) {
                    const double to = here + std::max(mLeast, p_a[i]);
                    if (!(to + rest[i] <= mAngle))
                        continue;
                    mrWork -= static_cast<std::int64_t>(row[i + 1] - row[i]);
                    for (std::size_t q = row[i]; q < row[i + 1]; ++q) {
                        const double cost = std::max(to, here + p_b[mPlaces[q][1]]);
                        if (!(cost < rCost[q]) || !(cost + rRest[q] <= mAngle))
                            continue;
                        // In the list of its band once, whatever it cost there before.
                        const bool listed = rCost[q] < kTfaNever && band(rCost[q]) == band(cost);
                        rCost[q] = cost;
                        if (!listed)
                            bands[band(cost)].push_back(q);
                    }
                }
            }
    }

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

    const std::array<TfaRange, 2>&mrFrom, &mrTo;
    double mLeast, mAngle;
    std::int64_t& mrWork;
    std::vector<TfaRange> mBoxes;
    std::vector<double> mSteps;  // from box to box
    std::vector<std::array<std::size_t, 2>> mPlaces;
    std::vector<double> mBefore, mAfter;  // the least it costs to a place, and from it on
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
    return TfaFan(from, to, least, angle, rWork).CostsMore();
}

}  // namespace meshioplusplus::detail
