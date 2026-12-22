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
// Grids, rows and bolt circles among planar points. See detail/point_patterns.hpp.

// System includes
#include <algorithm>
#include <cmath>
#include <iterator>
#include <numbers>
#include <numeric>
#include <utility>

// Project includes
#include "dense_chol.hpp"
#include "point_patterns.hpp"

namespace meshioplusplus::detail {

namespace {

constexpr double kPpPi = std::numbers::pi;
constexpr std::size_t kPpNeighbours = 8;  // seeds per point
constexpr std::size_t kPpMaxPitches = 8;  // second pitches tried per seed
constexpr double kPpMinSpacing = 4.0;  // sites closer than this many tolerances are not told apart
constexpr double kPpSlack = 1e-6;      // a tie between two unit-vector components

double pp_dist(const PatternPoint& rA, const PatternPoint& rB) {
    return std::hypot(rA[0] - rB[0], rA[1] - rB[1]);
}

// A pattern under construction: a model, and the integer site of each member.
struct PpFit {
    bool mGrid = true;
    PointGrid mG;
    PointCircle mC;
    struct Member {
        std::size_t mPoint;
        int mI, mJ;  // a circle's site is mI
    };
    std::vector<Member> mMembers;
    std::size_t mNumSites = 0;

    std::size_t NumMissing() const { return mNumSites - mMembers.size(); }

    PatternPoint At(int I, int J) const {
        if (mGrid) {
            const double s = I * mG.mPitch[0], t = J * mG.mPitch[1];
            return {mG.mOrigin[0] + s * mG.mU[0] + t * mG.mV[0],
                    mG.mOrigin[1] + s * mG.mU[1] + t * mG.mV[1]};
        }
        const double a = mC.mPhase + 2.0 * kPpPi * I / mC.mCount;
        return {mC.mCentre[0] + mC.mRadius * std::cos(a), mC.mCentre[1] + mC.mRadius * std::sin(a)};
    }
};

// Least squares over the members but `Skip`: a grid's origin, angle and
// pitches (one pitch for a row), a circle's centre, radius and phase. False
// when those members do not determine it.
bool pp_refine(const std::vector<PatternPoint>& rP, PpFit& rFit, std::size_t Skip) {
    bool row = true;
    for (const PpFit::Member& m : rFit.mMembers)
        row = row && m.mJ == rFit.mMembers.front().mJ;
    const std::size_t n = rFit.mGrid && !row ? 5 : 4;
    for (int it = 0; it < 6; ++it) {
        std::vector<double> a(n * n, 0.0), g(n, 0.0);
        for (std::size_t k = 0; k < rFit.mMembers.size(); ++k) {
            if (k == Skip)
                continue;
            const PpFit::Member& m = rFit.mMembers[k];
            const PatternPoint at = rFit.At(m.mI, m.mJ);
            const PatternPoint r{rP[m.mPoint][0] - at[0], rP[m.mPoint][1] - at[1]};
            double jac[2][5] = {{1.0, 0.0, 0.0, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0, 0.0}};
            for (std::size_t c = 0; c < 2; ++c) {
                if (rFit.mGrid) {
                    const PointGrid& q = rFit.mG;
                    // d/d angle: u turns into v, v into -u.
                    jac[c][2] = m.mI * q.mPitch[0] * q.mV[c] - m.mJ * q.mPitch[1] * q.mU[c];
                    jac[c][3] = m.mI * q.mU[c];
                    jac[c][4] = m.mJ * q.mV[c];
                } else {
                    const PointCircle& q = rFit.mC;
                    const double t = q.mPhase + 2.0 * kPpPi * m.mI / q.mCount;
                    jac[c][2] = c == 0 ? std::cos(t) : std::sin(t);
                    jac[c][3] = q.mRadius * (c == 0 ? -std::sin(t) : std::cos(t));
                }
            }
            for (std::size_t c = 0; c < 2; ++c)
                for (std::size_t i = 0; i < n; ++i) {
                    g[i] += jac[c][i] * r[c];
                    for (std::size_t j = 0; j <= i; ++j)
                        a[i * n + j] += jac[c][i] * jac[c][j];
                }
        }
        // Scaled to a unit diagonal, so a rank deficiency shows at any size.
        std::vector<double> d(n);
        for (std::size_t i = 0; i < n; ++i) {
            if (!(a[i * n + i] > 0.0))
                return false;
            d[i] = 1.0 / std::sqrt(a[i * n + i]);
        }
        for (std::size_t i = 0; i < n; ++i) {
            g[i] *= d[i];
            for (std::size_t j = 0; j <= i; ++j)
                a[i * n + j] *= d[i] * d[j];
        }
        if (!chol_factor(a, n))
            return false;
        for (std::size_t i = 0; i < n; ++i)
            if (a[i * n + i] < 1e-5)
                return false;
        chol_solve(a, n, g.data());
        for (std::size_t i = 0; i < n; ++i)
            g[i] *= d[i];
        if (rFit.mGrid) {
            PointGrid& q = rFit.mG;
            q.mOrigin = {q.mOrigin[0] + g[0], q.mOrigin[1] + g[1]};
            const double t = std::atan2(q.mU[1], q.mU[0]) + g[2];
            q.mU = {std::cos(t), std::sin(t)};
            q.mV = {-q.mU[1], q.mU[0]};
            q.mPitch[0] += g[3];
            if (n == 5)
                q.mPitch[1] += g[4];
            if (!(q.mPitch[0] > 0.0) || (n == 5 && !(q.mPitch[1] > 0.0)))
                return false;
        } else {
            PointCircle& q = rFit.mC;
            q.mCentre = {q.mCentre[0] + g[0], q.mCentre[1] + g[1]};
            q.mRadius += g[2];
            q.mPhase += g[3];
            if (!(q.mRadius > 0.0))
                return false;
        }
    }
    return true;
}

// Give every point within `Tol` of a site that site (the nearest point when two
// want one), sites up to `Reach` steps from the seed.
void pp_assign(const std::vector<PatternPoint>& rP, const std::vector<std::size_t>& rFree,
               PpFit& rFit, double Tol, int Reach) {
    struct Claim {
        int mJ, mI;
        double mDist;
        std::size_t mPoint;
    };
    std::vector<Claim> claims;
    for (std::size_t p : rFree) {
        int i = 0, j = 0;
        if (rFit.mGrid) {
            const PointGrid& q = rFit.mG;
            const PatternPoint d{rP[p][0] - q.mOrigin[0], rP[p][1] - q.mOrigin[1]};
            const double s = (d[0] * q.mU[0] + d[1] * q.mU[1]) / q.mPitch[0];
            const double t =
                q.mPitch[1] > 0.0 ? (d[0] * q.mV[0] + d[1] * q.mV[1]) / q.mPitch[1] : 0.0;
            if (!(std::fabs(s) <= Reach + 0.5 && std::fabs(t) <= Reach + 0.5))
                continue;
            i = static_cast<int>(std::lround(s));
            j = static_cast<int>(std::lround(t));
        } else {
            const PointCircle& q = rFit.mC;
            const double t =
                std::atan2(rP[p][1] - q.mCentre[1], rP[p][0] - q.mCentre[0]) - q.mPhase;
            const long k = std::lround(t / (2.0 * kPpPi) * q.mCount);
            i = static_cast<int>(((k % q.mCount) + q.mCount) % q.mCount);
        }
        const double dist = pp_dist(rP[p], rFit.At(i, j));
        if (dist <= Tol)
            claims.push_back({j, i, dist, p});
    }
    std::stable_sort(claims.begin(), claims.end(), [](const Claim& rA, const Claim& rB) {
        return rA.mJ != rB.mJ   ? rA.mJ < rB.mJ
               : rA.mI != rB.mI ? rA.mI < rB.mI
                                : rA.mDist < rB.mDist;
    });
    rFit.mMembers.clear();
    for (const Claim& c : claims)
        if (rFit.mMembers.empty() || rFit.mMembers.back().mI != c.mI ||
            rFit.mMembers.back().mJ != c.mJ)
            rFit.mMembers.push_back({c.mPoint, c.mI, c.mJ});
}

// Drop the member furthest from its site in the pattern the others make, until
// every one is within `Tol`, then refit; false when too few are left.
bool pp_prune(const std::vector<PatternPoint>& rP, PpFit& rFit, double Tol) {
    while (rFit.mMembers.size() >= 3) {
        if (!pp_refine(rP, rFit, rFit.mMembers.size()))
            return false;
        double worst = 0.0;
        std::size_t at = 0;
        for (std::size_t k = 0; k < rFit.mMembers.size(); ++k) {
            const PpFit::Member& m = rFit.mMembers[k];
            PpFit others = rFit;
            const PpFit& r_from = pp_refine(rP, others, k) ? others : rFit;
            const double d = pp_dist(rP[m.mPoint], r_from.At(m.mI, m.mJ));
            if (d > worst) {
                worst = d;
                at = k;
            }
        }
        if (worst <= Tol)
            return true;
        rFit.mMembers.erase(rFit.mMembers.begin() + static_cast<std::ptrdiff_t>(at));
    }
    return false;
}

// Number a grid's sites from 0 in steps with no common divisor, and count
// them; false when what is left is no pattern.
bool pp_normalise_grid(PpFit& rFit) {
    int lo[2] = {rFit.mMembers.front().mI, rFit.mMembers.front().mJ};
    int hi[2] = {lo[0], lo[1]};
    for (const PpFit::Member& m : rFit.mMembers) {
        lo[0] = std::min(lo[0], m.mI);
        hi[0] = std::max(hi[0], m.mI);
        lo[1] = std::min(lo[1], m.mJ);
        hi[1] = std::max(hi[1], m.mJ);
    }
    int step[2] = {0, 0};
    for (const PpFit::Member& m : rFit.mMembers) {
        step[0] = std::gcd(step[0], m.mI - lo[0]);
        step[1] = std::gcd(step[1], m.mJ - lo[1]);
    }
    if (step[0] == 0)
        return false;  // all in one column: the row along v is another candidate
    rFit.mG.mOrigin = rFit.At(lo[0], lo[1]);
    for (PpFit::Member& m : rFit.mMembers) {
        m.mI = (m.mI - lo[0]) / step[0];
        m.mJ = step[1] > 0 ? (m.mJ - lo[1]) / step[1] : 0;
    }
    rFit.mG.mPitch[0] *= step[0];
    rFit.mG.mPitch[1] *= step[1];
    rFit.mG.mCount[0] = (hi[0] - lo[0]) / step[0] + 1;
    rFit.mG.mCount[1] = step[1] > 0 ? (hi[1] - lo[1]) / step[1] + 1 : 1;
    rFit.mNumSites =
        static_cast<std::size_t>(rFit.mG.mCount[0]) * static_cast<std::size_t>(rFit.mG.mCount[1]);
    return rFit.mG.mCount[0] >= 2 && (rFit.mG.mCount[1] >= 2 || rFit.mG.mCount[0] >= 3);
}

// Whether the members are enough evidence for the sites.
bool pp_supported(const PpFit& rFit) {
    const std::size_t missing = rFit.NumMissing();
    return rFit.mMembers.size() >= 3 &&
           (missing == 0 || (rFit.mMembers.size() >= 4 && 4 * missing <= rFit.mNumSites));
}

// Whether `rA` explains more than `rB`.
bool pp_better(const PpFit& rA, const PpFit& rB) {
    if (rA.mMembers.size() != rB.mMembers.size())
        return rA.mMembers.size() > rB.mMembers.size();
    return rA.NumMissing() < rB.NumMissing();
}

// Each free point's nearest free neighbours, nearest first.
std::vector<std::vector<std::size_t>> pp_neighbours(const std::vector<PatternPoint>& rP,
                                                    const std::vector<std::size_t>& rFree) {
    std::vector<std::vector<std::size_t>> out(rFree.size());
    std::vector<std::pair<double, std::size_t>> near;
    for (std::size_t i = 0; i < rFree.size(); ++i) {
        near.clear();
        for (std::size_t q : rFree)
            if (q != rFree[i])
                near.emplace_back(pp_dist(rP[rFree[i]], rP[q]), q);
        const std::size_t k = std::min(kPpNeighbours, near.size());
        std::partial_sort(near.begin(), near.begin() + static_cast<std::ptrdiff_t>(k), near.end());
        for (std::size_t j = 0; j < k; ++j)
            out[i].push_back(near[j].second);
    }
    return out;
}

// The second pitches worth trying beside a seed row: the distinct offsets of
// the points that sit over one of its sites, least first; and none at all.
std::vector<double> pp_second_pitches(const std::vector<PatternPoint>& rP,
                                      const std::vector<std::size_t>& rFree, const PointGrid& rG,
                                      double Tol) {
    std::vector<double> t;
    for (std::size_t p : rFree) {
        const PatternPoint d{rP[p][0] - rG.mOrigin[0], rP[p][1] - rG.mOrigin[1]};
        const double s = d[0] * rG.mU[0] + d[1] * rG.mU[1];
        const double off = std::fabs(d[0] * rG.mV[0] + d[1] * rG.mV[1]);
        if (off > kPpMinSpacing * Tol && std::fabs(s) <= 1.5 * rG.mPitch[0] &&
            std::fabs(s - std::round(s / rG.mPitch[0]) * rG.mPitch[0]) <= 2.0 * Tol)
            t.push_back(off);
    }
    std::sort(t.begin(), t.end());
    std::vector<double> out{0.0};
    for (double v : t)
        if (v - out.back() > 2.0 * Tol && out.size() <= kPpMaxPitches)
            out.push_back(v);
    return out;
}

// The best grid or row among the free points.
bool pp_best_grid(const std::vector<PatternPoint>& rP, const std::vector<std::size_t>& rFree,
                  const std::vector<std::vector<std::size_t>>& rNear, double Tol, PpFit& rBest) {
    bool found = false;
    for (std::size_t a = 0; a < rFree.size(); ++a)
        for (std::size_t b : rNear[a]) {
            const PatternPoint& p = rP[rFree[a]];
            const double len = pp_dist(p, rP[b]);
            if (!(len > kPpMinSpacing * Tol))
                continue;
            PpFit seed;
            seed.mG.mOrigin = p;
            seed.mG.mU = {(rP[b][0] - p[0]) / len, (rP[b][1] - p[1]) / len};
            seed.mG.mV = {-seed.mG.mU[1], seed.mG.mU[0]};
            seed.mG.mPitch = {len, 0.0};
            for (double pitch : pp_second_pitches(rP, rFree, seed.mG, Tol)) {
                PpFit fit = seed;
                fit.mG.mPitch[1] = pitch;
                // Grown ring by ring: a pitch read off one pair is only good
                // for the sites beside it.
                const int far = static_cast<int>(rFree.size());
                bool ok = true;
                for (int reach = 1;; reach = std::min(2 * reach, far)) {
                    pp_assign(rP, rFree, fit, Tol, reach);
                    if (fit.mMembers.size() >= 3)
                        ok = pp_refine(rP, fit, fit.mMembers.size());
                    if (!ok || reach >= far)
                        break;
                }
                if (!ok || fit.mMembers.size() < 3 ||
                    (found && fit.mMembers.size() < rBest.mMembers.size()))
                    continue;
                // Pruning costs a refit per member: not for a lattice that
                // already has as many empty sites as the best.
                if (found && fit.mMembers.size() == rBest.mMembers.size()) {
                    PpFit sites = fit;
                    if (!pp_normalise_grid(sites) || !pp_better(sites, rBest))
                        continue;
                }
                if (!pp_prune(rP, fit, Tol) || !pp_normalise_grid(fit) || !pp_supported(fit) ||
                    !pp_refine(rP, fit, fit.mMembers.size()))
                    continue;
                if (!found || pp_better(fit, rBest)) {
                    rBest = fit;
                    found = true;
                    if (fit.mMembers.size() == rFree.size() && fit.NumMissing() == 0)
                        return true;
                }
            }
        }
    return found;
}

// The circle through three points; false when they are (nearly) in line.
bool pp_circumcircle(const PatternPoint& rA, const PatternPoint& rB, const PatternPoint& rC,
                     PointCircle& rOut) {
    const double bx = rB[0] - rA[0], by = rB[1] - rA[1];
    const double cx = rC[0] - rA[0], cy = rC[1] - rA[1];
    const double b2 = bx * bx + by * by, c2 = cx * cx + cy * cy;
    const double det = 2.0 * (bx * cy - by * cx);
    if (!(std::fabs(det) > 1e-6 * std::sqrt(b2 * c2)))
        return false;
    const double ux = (cy * b2 - by * c2) / det, uy = (bx * c2 - cx * b2) / det;
    rOut.mCentre = {rA[0] + ux, rA[1] + uy};
    rOut.mRadius = std::hypot(ux, uy);
    return true;
}

// The best equally spaced circle among the free points.
bool pp_best_circle(const std::vector<PatternPoint>& rP, const std::vector<std::size_t>& rFree,
                    const std::vector<std::vector<std::size_t>>& rNear, double Tol, PpFit& rBest) {
    bool found = false;
    std::vector<std::size_t> on;
    for (std::size_t a = 0; a < rFree.size(); ++a)
        for (std::size_t b = 0; b < rNear[a].size(); ++b)
            for (std::size_t c = b + 1; c < rNear[a].size(); ++c) {
                PpFit seed;
                seed.mGrid = false;
                const PatternPoint& p = rP[rFree[a]];
                if (!pp_circumcircle(p, rP[rNear[a][b]], rP[rNear[a][c]], seed.mC))
                    continue;
                // A circle read off three neighbours is loose further round.
                on.clear();
                for (std::size_t q : rFree)
                    if (std::fabs(pp_dist(rP[q], seed.mC.mCentre) - seed.mC.mRadius) <= 4.0 * Tol)
                        on.push_back(q);
                if (on.size() < 3 || (found && on.size() < rBest.mMembers.size()))
                    continue;
                seed.mC.mPhase = std::atan2(p[1] - seed.mC.mCentre[1], p[0] - seed.mC.mCentre[0]);
                PpFit pick = seed;
                for (int n = 3; 3 * static_cast<std::size_t>(n) <= 4 * on.size(); ++n) {
                    if (2.0 * seed.mC.mRadius * std::sin(kPpPi / n) <= kPpMinSpacing * Tol)
                        break;
                    PpFit fit = seed;
                    fit.mC.mCount = n;
                    fit.mNumSites = static_cast<std::size_t>(n);
                    pp_assign(rP, on, fit, 4.0 * Tol, 0);
                    if (fit.mMembers.size() > pick.mMembers.size())
                        pick = fit;
                }
                if (pick.mMembers.size() < 3 || !pp_refine(rP, pick, pick.mMembers.size()))
                    continue;
                pp_assign(rP, rFree, pick, Tol, 0);
                if (found && pick.mMembers.size() < rBest.mMembers.size())
                    continue;
                if (!pp_prune(rP, pick, Tol) || !pp_supported(pick))
                    continue;
                if (!found || pp_better(pick, rBest)) {
                    rBest = pick;
                    found = true;
                    if (pick.mMembers.size() == rFree.size() && pick.NumMissing() == 0)
                        return true;
                }
            }
    return found;
}

// The grid named one way whatever seed found it: `u` along the longer count,
// then the larger pitch, then the first axis; `u` pointing along that axis; and
// site (0, 0) the corner that follows.
void pp_canonical_grid(PpFit& rFit, double Tol) {
    PointGrid& g = rFit.mG;
    bool swap = false;
    if (g.mCount[1] > 1) {
        if (g.mCount[0] != g.mCount[1])
            swap = g.mCount[1] > g.mCount[0];
        else if (std::fabs(g.mPitch[0] - g.mPitch[1]) > Tol)
            swap = g.mPitch[1] > g.mPitch[0];
        else
            swap = std::fabs(g.mV[0]) > std::fabs(g.mU[0]) + kPpSlack;
    }
    // A quarter turn: the new u is v, and the new v is -u.
    const auto flip = [&](bool Quarter) {
        const int nu = g.mCount[0], nv = g.mCount[1];
        const PatternPoint corner = Quarter ? rFit.At(nu - 1, 0) : rFit.At(nu - 1, nv - 1);
        for (PpFit::Member& m : rFit.mMembers) {
            const int i = m.mI, j = m.mJ;
            m.mI = Quarter ? j : nu - 1 - i;
            m.mJ = Quarter ? nu - 1 - i : nv - 1 - j;
        }
        g.mOrigin = corner;
        const PatternPoint u = g.mU;
        g.mU = Quarter ? g.mV : PatternPoint{-u[0], -u[1]};
        g.mV = {-g.mU[1], g.mU[0]};
        if (Quarter) {
            std::swap(g.mCount[0], g.mCount[1]);
            std::swap(g.mPitch[0], g.mPitch[1]);
        }
    };
    if (swap)
        flip(true);
    if (g.mU[0] < -kPpSlack || (std::fabs(g.mU[0]) <= kPpSlack && g.mU[1] < 0.0))
        flip(false);
}

// Site 0 the first at or after the first axis, counter-clockwise.
void pp_canonical_circle(PpFit& rFit, double Tol) {
    PointCircle& c = rFit.mC;
    const double step = 2.0 * kPpPi / c.mCount;
    const double slack = std::min(0.25 * step, Tol / c.mRadius);
    const int turns = static_cast<int>(std::floor((c.mPhase + slack) / step));
    c.mPhase -= turns * step;
    for (PpFit::Member& m : rFit.mMembers)
        m.mI = (((m.mI + turns) % c.mCount) + c.mCount) % c.mCount;
}

std::vector<std::size_t> pp_member_set(const PpFit& rFit) {
    std::vector<std::size_t> out;
    out.reserve(rFit.mMembers.size());
    for (const PpFit::Member& m : rFit.mMembers)
        out.push_back(m.mPoint);
    std::sort(out.begin(), out.end());
    return out;
}

// The winning fit as a pattern: members by site, the empty sites, and the
// free points beside them.
PointPattern pp_report(const std::vector<PatternPoint>& rP, const std::vector<std::size_t>& rFree,
                       const PpFit& rFit) {
    PointPattern out;
    out.mIsGrid = rFit.mGrid;
    out.mIsCircle = !rFit.mGrid;
    out.mGrid = rFit.mG;
    out.mCircle = rFit.mC;
    std::vector<std::pair<std::size_t, std::size_t>> at;
    std::vector<char> taken(rFit.mNumSites, 0);
    for (const PpFit::Member& m : rFit.mMembers) {
        const std::size_t site = static_cast<std::size_t>(m.mI) +
                                 static_cast<std::size_t>(m.mJ) *
                                     static_cast<std::size_t>(rFit.mGrid ? rFit.mG.mCount[0] : 0);
        at.emplace_back(site, m.mPoint);
        taken[site] = 1;
        out.mResidual = std::max(out.mResidual, pp_dist(rP[m.mPoint], rFit.At(m.mI, m.mJ)));
    }
    std::sort(at.begin(), at.end());
    for (const auto& r_m : at) {
        out.mSites.push_back(r_m.first);
        out.mMembers.push_back(r_m.second);
    }
    for (std::size_t s = 0; s < taken.size(); ++s)
        if (!taken[s])
            out.mMissing.push_back(s);
    const std::vector<std::size_t> members = pp_member_set(rFit);
    for (std::size_t p : rFree) {
        if (out.mMissing.empty() || std::binary_search(members.begin(), members.end(), p))
            continue;
        PatternOutlier o{p, 0, 0.5 * out.Spacing()};
        bool near = false;
        for (std::size_t s : out.mMissing) {
            const double d = pp_dist(rP[p], out.SitePoint(s));
            if (d < o.mDistance) {
                o.mDistance = d;
                o.mSite = s;
                near = true;
            }
        }
        if (near)
            out.mOutliers.push_back(o);
    }
    return out;
}

}  // namespace

PatternPoint PointPattern::SitePoint(std::size_t Site) const {
    PpFit f;
    f.mGrid = mIsGrid;
    f.mG = mGrid;
    f.mC = mCircle;
    if (!mIsGrid)
        return f.At(static_cast<int>(Site), 0);
    const std::size_t n = static_cast<std::size_t>(mGrid.mCount[0]);
    return f.At(static_cast<int>(Site % n), static_cast<int>(Site / n));
}

double PointPattern::Spacing() const {
    if (!mIsGrid)
        return 2.0 * mCircle.mRadius * std::sin(kPpPi / mCircle.mCount);
    return mGrid.mCount[1] > 1 ? std::min(mGrid.mPitch[0], mGrid.mPitch[1]) : mGrid.mPitch[0];
}

std::vector<PointPattern> find_point_patterns(const std::vector<PatternPoint>& rPoints,
                                              double Tolerance) {
    std::vector<PointPattern> out;
    std::vector<std::size_t> free(rPoints.size());
    std::iota(free.begin(), free.end(), std::size_t{0});
    while (free.size() >= 3) {
        const std::vector<std::vector<std::size_t>> near = pp_neighbours(rPoints, free);
        PpFit grid, circle;
        const bool has_grid = pp_best_grid(rPoints, free, near, Tolerance, grid);
        const bool has_circle = pp_best_circle(rPoints, free, near, Tolerance, circle);
        if (!has_grid && !has_circle)
            break;
        if (has_grid)
            pp_canonical_grid(grid, Tolerance);
        if (has_circle)
            pp_canonical_circle(circle, Tolerance);
        const bool take_grid = has_grid && !(has_circle && pp_better(circle, grid));
        PointPattern p = pp_report(rPoints, free, take_grid ? grid : circle);
        const std::vector<std::size_t> members = pp_member_set(take_grid ? grid : circle);
        if (has_grid && has_circle && pp_member_set(grid) == pp_member_set(circle)) {
            p.mIsGrid = p.mIsCircle = true;
            p.mGrid = grid.mG;
            p.mCircle = circle.mC;
        }
        out.push_back(std::move(p));
        std::vector<std::size_t> rest;
        std::set_difference(free.begin(), free.end(), members.begin(), members.end(),
                            std::back_inserter(rest));
        free.swap(rest);
    }
    return out;
}

}  // namespace meshioplusplus::detail
