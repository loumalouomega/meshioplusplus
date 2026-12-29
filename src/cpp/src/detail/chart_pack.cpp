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

// Horizon packing of atlas charts; see the header.

// System includes
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <utility>

// Project includes (private, not installed)
#include "chart_pack.hpp"
#include "math_utils.hpp"

// Project includes
#include "meshioplusplus/parallel.hpp"

namespace meshioplusplus::detail {

namespace {

constexpr double kPackInf = std::numeric_limits<double>::infinity();
/// Columns across the narrowest strip tried.
constexpr std::size_t kPackColumns = 512;
/// Strip widths tried, from 0.7 to 1.3 times the root of the charts' area.
constexpr std::size_t kPackWidths = 17;

using PackPoint = std::array<double, 2>;

/// The convex hull, counter-clockwise (Andrew's monotone chain).
std::vector<PackPoint> pack_hull(const std::vector<double>& rU, const std::vector<double>& rV) {
    std::vector<PackPoint> p(rU.size());
    for (std::size_t i = 0; i < rU.size(); ++i)
        p[i] = {rU[i], rV[i]};
    std::sort(p.begin(), p.end());
    p.erase(std::unique(p.begin(), p.end()), p.end());
    if (p.size() < 3)
        return p;
    std::vector<PackPoint> hull;
    const auto grow = [&](const PackPoint& rQ, std::size_t Base) {
        while (hull.size() >= Base + 2) {
            const PackPoint &a = hull[hull.size() - 2], &b = hull.back();
            if ((b[0] - a[0]) * (rQ[1] - a[1]) - (b[1] - a[1]) * (rQ[0] - a[0]) > 0.0)
                break;
            hull.pop_back();
        }
        hull.push_back(rQ);
    };
    for (const PackPoint& q : p)
        grow(q, 0);
    const std::size_t lower = hull.size() - 1;
    hull.pop_back();
    for (std::size_t i = p.size(); i-- > 0;)
        grow(p[i], lower);
    hull.pop_back();
    return hull;
}

/// The orientations tried for each of @p N charts, a turn apart in all.
std::size_t pack_turns(std::size_t N) {
    if (N == 1)
        return 64;
    if (N <= 16)
        return 16;
    if (N <= 256)
        return 8;
    return N <= 4096 ? 4 : 2;
}

/// A chart in one orientation: the turn, the shift that puts its box at the
/// origin, and per column how low and how high it reaches.
struct PackProfile {
    double mCos = 1.0, mSin = 0.0;
    double mShiftU = 0.0, mShiftV = 0.0;
    double mWidth = 0.0, mHeight = 0.0;
    std::vector<double> mLow, mHigh;

    PackPoint At(double U, double V) const {
        return {mCos * U - mSin * V + mShiftU, mSin * U + mCos * V + mShiftV};
    }
};

PackProfile pack_profile(const PackChart& rChart, std::size_t Turn, std::size_t Turns,
                         double Column, double Gap) {
    PackProfile out;
    // Quarter turns are exact.
    if (4 * Turn % Turns == 0) {
        constexpr double quarter[4] = {1.0, 0.0, -1.0, 0.0};
        const std::size_t q = 4 * Turn / Turns;
        out.mCos = quarter[q];
        out.mSin = quarter[(q + 3) % 4];
    } else {
        const double angle =
            2.0 * MathUtils::kPi * static_cast<double>(Turn) / static_cast<double>(Turns);
        out.mCos = std::cos(angle);
        out.mSin = std::sin(angle);
    }
    double lo[2] = {kPackInf, kPackInf}, hi[2] = {-kPackInf, -kPackInf};
    for (std::size_t i = 0; i < rChart.mpU->size(); ++i) {
        const PackPoint q = out.At((*rChart.mpU)[i], (*rChart.mpV)[i]);
        for (std::size_t k = 0; k < 2; ++k) {
            lo[k] = std::min(lo[k], q[k]);
            hi[k] = std::max(hi[k], q[k]);
        }
    }
    out.mShiftU = -lo[0];
    out.mShiftV = -lo[1];
    out.mWidth = hi[0] - lo[0] + Gap;
    out.mHeight = hi[1] - lo[1] + Gap;
    const auto columns =
        std::max<std::size_t>(1, static_cast<std::size_t>(std::ceil(out.mWidth / Column)));
    out.mLow.assign(columns, kPackInf);
    out.mHigh.assign(columns, -kPackInf);
    for (const auto& [i, j] : rChart.mOutline) {
        PackPoint a = out.At((*rChart.mpU)[i], (*rChart.mpV)[i]);
        PackPoint b = out.At((*rChart.mpU)[j], (*rChart.mpV)[j]);
        if (a[0] > b[0])
            std::swap(a, b);
        // The chart is widened by the gap to the right and up. Every chart being
        // so, two whose profiles do not meet are a gap apart on every side.
        const auto first = static_cast<std::size_t>(std::max(0.0, std::floor(a[0] / Column)));
        const auto last =
            std::min(columns - 1, static_cast<std::size_t>(std::floor((b[0] + Gap) / Column)));
        const double dx = b[0] - a[0];
        for (std::size_t c = std::min(first, columns - 1); c <= last; ++c) {
            const double left = static_cast<double>(c) * Column - Gap;
            const double right = static_cast<double>(c + 1) * Column;
            const auto at = [&](double X) {
                if (!(dx > 0.0))
                    return a[1];
                const double s = std::min(std::max((X - a[0]) / dx, 0.0), 1.0);
                return a[1] + s * (b[1] - a[1]);
            };
            const double y0 = at(left), y1 = at(right);
            out.mLow[c] = std::min(out.mLow[c], std::min(y0, y1));
            out.mHigh[c] = std::max(out.mHigh[c], std::max(y0, y1) + Gap);
            if (!(dx > 0.0)) {
                out.mLow[c] = std::min(out.mLow[c], b[1]);
                out.mHigh[c] = std::max(out.mHigh[c], b[1] + Gap);
            }
        }
    }
    for (std::size_t c = 0; c < columns; ++c)
        if (!(out.mLow[c] <= out.mHigh[c])) {
            out.mLow[c] = 0.0;
            out.mHigh[c] = out.mHeight;
        }
    return out;
}

struct PackSpot {
    double mX = 0.0;
    double mY = 0.0;
    std::size_t mTurn = 0;
};

/// The charts dropped one by one on a strip @p Columns wide; the side of the
/// square that holds them.
double pack_strip(const std::vector<std::vector<PackProfile>>& rProfiles,
                  const std::vector<std::size_t>& rOrder, std::size_t Columns, double Column,
                  std::vector<PackSpot>& rSpots) {
    std::vector<double> sky(Columns, 0.0);
    double used = 0.0, tall = 0.0;
    for (const std::size_t i : rOrder) {
        double best_top = kPackInf, best_waste = kPackInf, best_y = 0.0;
        std::size_t best_x = 0, best_turn = rProfiles[i].size();
        for (std::size_t turn = 0; turn < rProfiles[i].size(); ++turn) {
            const PackProfile& p = rProfiles[i][turn];
            const std::size_t w = p.mLow.size();
            if (w > Columns)
                continue;
            for (std::size_t x = 0; x + w <= Columns; ++x) {
                double y = 0.0;
                for (std::size_t c = 0; c < w; ++c)
                    y = std::max(y, sky[x + c] - p.mLow[c]);
                const double top = y + p.mHeight;
                if (top > best_top)
                    continue;
                double waste = 0.0;
                for (std::size_t c = 0; c < w; ++c)
                    waste += y + p.mLow[c] - sky[x + c];
                if (top < best_top || waste < best_waste) {
                    best_top = top;
                    best_waste = waste;
                    best_y = y;
                    best_x = x;
                    best_turn = turn;
                }
            }
        }
        if (best_turn == rProfiles[i].size())
            return kPackInf;
        const PackProfile& p = rProfiles[i][best_turn];
        for (std::size_t c = 0; c < p.mLow.size(); ++c)
            sky[best_x + c] = best_y + p.mHigh[c];
        rSpots[i] = {static_cast<double>(best_x) * Column, best_y, best_turn};
        used = std::max(used, rSpots[i].mX + p.mWidth);
        tall = std::max(tall, best_top);
    }
    return std::max(used, tall);
}

}  // namespace

std::array<double, 2> chart_smallest_box(std::vector<double>& rU, std::vector<double>& rV) {
    if (rU.empty())
        return {0.0, 0.0};
    const std::vector<PackPoint> hull = pack_hull(rU, rV);
    double best = kPackInf, cos = 1.0, sin = 0.0;
    // The smallest box has a side along an edge of the hull.
    for (std::size_t e = 0; e < hull.size() && hull.size() > 1; ++e) {
        const PackPoint &a = hull[e], &b = hull[(e + 1) % hull.size()];
        const double l = std::hypot(b[0] - a[0], b[1] - a[1]);
        if (!(l > 0.0))
            continue;
        const double c = (b[0] - a[0]) / l, s = (b[1] - a[1]) / l;
        double lo[2] = {kPackInf, kPackInf}, hi[2] = {-kPackInf, -kPackInf};
        for (const PackPoint& p : hull) {
            const double q[2] = {c * p[0] + s * p[1], c * p[1] - s * p[0]};
            for (int k = 0; k < 2; ++k) {
                lo[k] = std::min(lo[k], q[k]);
                hi[k] = std::max(hi[k], q[k]);
            }
        }
        const double area = (hi[0] - lo[0]) * (hi[1] - lo[1]);
        if (area < best * (1.0 - 1e-12)) {
            best = area;
            const bool wide = hi[0] - lo[0] >= hi[1] - lo[1];
            cos = wide ? c : -s;
            sin = wide ? s : c;
        }
    }
    double lo[2] = {kPackInf, kPackInf}, hi[2] = {-kPackInf, -kPackInf};
    for (std::size_t i = 0; i < rU.size(); ++i) {
        const double u = cos * rU[i] + sin * rV[i], v = cos * rV[i] - sin * rU[i];
        rU[i] = u;
        rV[i] = v;
        lo[0] = std::min(lo[0], u);
        hi[0] = std::max(hi[0], u);
        lo[1] = std::min(lo[1], v);
        hi[1] = std::max(hi[1], v);
    }
    for (std::size_t i = 0; i < rU.size(); ++i) {
        rU[i] -= lo[0];
        rV[i] -= lo[1];
    }
    return {hi[0] - lo[0], hi[1] - lo[1]};
}

double chart_pack_skyline(std::vector<PackChart>& rCharts, double Gap) {
    const std::size_t n = rCharts.size();
    std::vector<std::array<double, 2>> box(n);
    parallel_for(
        n, [&](std::size_t i) { box[i] = chart_smallest_box(*rCharts[i].mpU, *rCharts[i].mpV); },
        8);
    double area = 0.0, longest = 0.0;
    for (const auto& b : box) {
        area += (b[0] + Gap) * (b[1] + Gap);
        longest = std::max(longest, b[0] + Gap);
    }
    if (!(area > 0.0) || !std::isfinite(area))
        return 0.0;
    const double base = std::max(std::sqrt(area), longest);
    const double column = base / static_cast<double>(kPackColumns);
    const std::size_t turns = pack_turns(n);
    std::vector<std::vector<PackProfile>> profiles(n);
    parallel_for(
        n,
        [&](std::size_t i) {
            for (std::size_t t = 0; t < turns; ++t)
                profiles[i].push_back(pack_profile(rCharts[i], t, turns, column, Gap));
        },
        8);
    // The charts go down largest first, by their boxes' longer side, shorter
    // side or area.
    std::array<std::vector<std::size_t>, 3> orders;
    for (std::size_t o = 0; o < orders.size(); ++o) {
        const auto size = [&](std::size_t I) {
            return o == 0 ? box[I][0] : (o == 1 ? box[I][1] : box[I][0] * box[I][1]);
        };
        orders[o].resize(n);
        std::iota(orders[o].begin(), orders[o].end(), std::size_t{0});
        std::stable_sort(orders[o].begin(), orders[o].end(),
                         [&](std::size_t A, std::size_t B) { return size(A) > size(B); });
    }

    const std::size_t tries = kPackWidths * (n > 1 ? orders.size() : 1);
    std::vector<std::vector<PackSpot>> spots(tries, std::vector<PackSpot>(n));
    std::vector<double> side(tries, kPackInf);
    parallel_for(
        tries,
        [&](std::size_t k) {
            const double width =
                0.7 + 0.6 * static_cast<double>(k % kPackWidths) / (kPackWidths - 1);
            const auto columns = static_cast<std::size_t>(
                std::ceil(std::max(width * std::sqrt(area), longest) / column));
            side[k] = pack_strip(profiles, orders[k / kPackWidths], columns + 1, column, spots[k]);
        },
        1);
    const auto best =
        static_cast<std::size_t>(std::min_element(side.begin(), side.end()) - side.begin());
    if (!std::isfinite(side[best]))
        return 0.0;
    std::vector<double> reaches(n, 0.0);
    parallel_for(n, [&](std::size_t i) {
        std::vector<double>&u = *rCharts[i].mpU, &v = *rCharts[i].mpV;
        const PackSpot& spot = spots[best][i];
        const PackProfile& profile = profiles[i][spot.mTurn];
        for (std::size_t p = 0; p < u.size(); ++p) {
            const PackPoint q = profile.At(u[p], v[p]);
            u[p] = q[0] + spot.mX;
            v[p] = q[1] + spot.mY;
            reaches[i] = std::max(reaches[i], std::max(u[p], v[p]));
        }
    });
    return *std::max_element(reaches.begin(), reaches.end());
}

}  // namespace meshioplusplus::detail
