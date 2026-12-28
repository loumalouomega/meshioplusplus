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

// Clears flat tetrahedra, and turned ones; see the header.

// Project includes (private, not installed)
#include "tet_unflatten.hpp"
#include "fem_kernels.hpp"
#include "predicates.hpp"
#include "splitmix.hpp"
#include "tet_facets.hpp"
#include "tet_native.hpp"

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <utility>
#include <vector>

namespace meshioplusplus::detail {

namespace {

// What a tetrahedron counts: nothing from this angle on, more the flatter it is,
// and a step more when it is flat, so that the flat ones go first.
constexpr double kTufFineDeg = 2.0;
constexpr double kTufFlat = 10.0;
constexpr double kTufMost = 60.0;
// One turned over: never made, and gone at any price.
constexpr double kTufTurned = 1e6;

constexpr int kTufRings = 4;    // of tetrahedra around the flat ones: the patch
constexpr int kTufRounds = 30;  // over the flat ones, and no more than that
constexpr std::size_t kTufCavity = 60;
// For those that nothing cleared: a larger cavity, and points all over.
constexpr std::size_t kTufCavityWide = 200;
constexpr int kTufPointsWide = 40;

class TufPatch {
public:
    using Tet = std::array<std::int32_t, 4>;
    using Tri = std::array<std::int32_t, 3>;

    std::vector<Vec3> mPoints;
    std::vector<std::uint8_t> mFixed;  // may not move, nor go
    std::vector<Tet> mTets;            // positive: `orient3d` is negative
    std::vector<std::int32_t> mComponent;
    std::vector<std::uint8_t> mForced;
    // The facet slot across each facet's, -1 where the surface or the patch ends.
    std::vector<std::int64_t> mMate;
    std::vector<std::uint8_t> mAlive;

    // The cavities filled.
    std::int64_t Run() {
        mStar.assign(mPoints.size(), {});
        mChanged.assign(mPoints.size(), 0);
        mAlive.assign(mTets.size(), 1);
        mTried.assign(mTets.size(), -1);
        mMark.assign(mTets.size(), 0);
        for (std::size_t t = 0; t < mTets.size(); ++t) {
            mCost.push_back(CostOf(static_cast<std::int32_t>(t)));
            for (const std::int32_t v : mTets[t])
                mStar[At(v)].push_back(static_cast<std::int32_t>(t));
        }
        for (int round = 0; round < kTufRounds; ++round) {
            const std::int64_t before = mFilled;
            bool any = false;
            const std::size_t n = mTets.size();
            for (std::size_t t = 0; t < n; ++t)
                if (mAlive[t] != 0 && mForced[t] == 0 && mCost[t] >= kTufFlat) {
                    any = true;
                    Clear(static_cast<std::int32_t>(t));
                }
            if (!any || (mFilled == before && mWide))
                break;
            if (mFilled == before) {
                mWide = true;
                std::fill(mTried.begin(), mTried.end(), -1);
            }
        }
        return mFilled;
    }

private:
    struct Face {
        std::int64_t mSlot;  // of a cell of the cavity
        double mCost;        // of the tetrahedron on it at the point
    };
    struct Cavity {
        double mGain = 1e-6;
        std::vector<std::int32_t> mCells;
        std::int32_t mApex = -1;  // a point there is, or -1
        Vec3 mPlace{};
        bool mFine = false;  // what it is filled with counts nothing
    };

    static std::size_t At(std::int64_t I) { return static_cast<std::size_t>(I); }
    const Vec3& P(std::int32_t V) const { return mPoints[At(V)]; }

    static double Cost(const Vec3& rA, const Vec3& rB, const Vec3& rC, const Vec3& rD) {
        if (!(orient3d(rA.data(), rB.data(), rC.data(), rD.data()) < 0.0))
            return kTufTurned;
        static const TetDihedralBar fine(kTufFineDeg);
        if (fine.Reached(rA, rB, rC, rD))
            return 0.0;
        const double angle = tet_min_dihedral(rA, rB, rC, rD);
        const double depth = std::log(kTufFineDeg / std::max(angle, 1e-30));
        return std::min(depth, kTufMost) + (angle < kTetFlatDeg ? kTufFlat : 0.0);
    }
    double CostOf(std::int32_t C) const {
        const Tet& t = mTets[At(C)];
        return Cost(P(t[0]), P(t[1]), P(t[2]), P(t[3]));
    }

    Tri Facet(std::int32_t C, int F) const {
        const auto& r_c = kTetFacetCorners[At(F)];
        const Tet& t = mTets[At(C)];
        return {t[r_c[0]], t[r_c[2]], t[r_c[1]]};
    }

    template <class TIds>
    static bool Has(const TIds& rIds, std::int32_t V) {
        return std::find(rIds.begin(), rIds.end(), V) != rIds.end();
    }

    // Digs the cavity that `rPlace`, the point `Apex` when that is not -1, sees
    // from `rSeed` on; `rBest` when it gains more than what that holds.
    void Dig(const std::vector<std::int32_t>& rSeed, std::int32_t Apex, const Vec3& rPlace,
             Cavity& rBest) {
        if (rBest.mFine)
            return;
        ++mRound;
        mCells.clear();
        mFront.clear();
        double made = 0.0, gone = 0.0;
        std::int64_t turned = 0;
        const auto count = [&](double Of, int Sign) {
            if (Of >= kTufTurned)
                turned += Sign;
            else
                made += Sign * Of;
        };
        const auto take = [&](std::int32_t C) {
            mMark[At(C)] = mRound;
            mCells.push_back(C);
            gone += mCost[At(C)];
            for (int k = 0; k < 4; ++k) {
                const Tri f = Facet(C, k);
                if (Has(f, Apex))
                    continue;  // the filling comes out on it by itself
                const std::int64_t mate = mMate[4 * At(C) + At(k)];
                if (mate >= 0 && mMark[static_cast<std::size_t>(mate / 4)] == mRound) {
                    const auto it = std::find_if(mFront.begin(), mFront.end(),
                                                 [&](const Face& rF) { return rF.mSlot == mate; });
                    if (it != mFront.end()) {
                        count(it->mCost, -1);
                        *it = mFront.back();
                        mFront.pop_back();
                    }
                    continue;
                }
                const double cost = Cost(P(f[0]), P(f[1]), P(f[2]), rPlace);
                count(cost, 1);
                mFront.push_back({4 * std::int64_t{C} + k, cost});
            }
        };
        for (const std::int32_t c : rSeed)
            take(c);
        const std::size_t most = mWide ? kTufCavityWide : kTufCavity;
        while (!mFront.empty()) {
            if (turned == 0 && gone - made > rBest.mGain) {
                rBest.mGain = gone - made;
                rBest.mCells = mCells;
                rBest.mApex = Apex;
                rBest.mPlace = rPlace;
                rBest.mFine = made <= 0.0;
            }
            const auto worst = std::max_element(
                mFront.begin(), mFront.end(),
                [](const Face& rA, const Face& rB) { return rA.mCost < rB.mCost; });
            if (worst->mCost <= 0.0 || mCells.size() >= most)
                return;
            const std::int64_t next = mMate[static_cast<std::size_t>(worst->mSlot)];
            if (next < 0)
                return;
            take(static_cast<std::int32_t>(next / 4));
        }
    }

    // The points that may see a tetrahedron in the place of a flat one.
    void Clear(std::int32_t C) {
        const Tet t = mTets[At(C)];
        const auto last = [&](std::int32_t V) { return mChanged[At(V)]; };
        if (mTried[At(C)] >= std::max({last(t[0]), last(t[1]), last(t[2]), last(t[3])}))
            return;
        Cavity best;
        for (const std::int32_t v : t) {
            Dig({C}, v, P(v), best);
            if (mFixed[At(v)] != 0)
                continue;
            const std::vector<std::int32_t>& r_star = mStar[At(v)];
            Dig(r_star, v, P(v), best);
            Dig(r_star, v, Middle(v), best);
        }
        for (int k = 0; k < 4; ++k)
            if (const std::int64_t mate = mMate[4 * At(C) + At(k)]; mate >= 0) {
                const std::int32_t v = mTets[static_cast<std::size_t>(mate / 4)][At(mate % 4)];
                Dig({C, static_cast<std::int32_t>(mate / 4)}, v, P(v), best);
            }
        Vec3 centre{};
        for (const std::int32_t v : t)
            centre = vec3_add(centre, vec3_scale(P(v), 0.25));
        Dig({C}, -1, centre, best);
        for (int k = 0; k < 4; ++k)
            TryAbove(C, k, best);
        if (mWide && best.mCells.empty())
            for (int k = 0; k < 4; ++k)
                TryAllOver(C, k, best);
        if (best.mCells.empty()) {
            mTried[At(C)] = mFilled;
            return;
        }
        Fill(best);
    }

    // The middle of what is around a point.
    Vec3 Middle(std::int32_t V) const {
        Vec3 sum{};
        double n = 0.0;
        for (const std::int32_t c : mStar[At(V)])
            for (const std::int32_t w : mTets[At(c)])
                if (w != V) {
                    sum = vec3_add(sum, P(w));
                    n += 1.0;
                }
        return vec3_scale(sum, 1.0 / n);
    }

    // A facet, its unit normal towards its cell, and its sizes.
    struct Base {
        Vec3 mA, mB, mC, mNormal{};  // from A to B it is shortest
        double mTwice = 0.0, mShort = 0.0, mLong = 0.0;
    };
    Base BaseOf(std::int32_t C, int F) const {
        const Tri f = Facet(C, F);
        std::array<double, 3> length{};
        for (std::size_t k = 0; k < 3; ++k) {
            const Vec3 e = vec3_sub(P(f[(k + 1) % 3]), P(f[k]));
            length[k] = std::sqrt(vec3_dot(e, e));
        }
        const auto s = static_cast<std::size_t>(std::min_element(length.begin(), length.end()) -
                                                length.begin());
        Base b{P(f[s]), P(f[(s + 1) % 3]), P(f[(s + 2) % 3])};
        b.mShort = length[s];
        b.mLong = std::max({length[0], length[1], length[2]});
        const Vec3 n = vec3_cross(vec3_sub(b.mB, b.mA), vec3_sub(b.mC, b.mA));
        b.mTwice = std::sqrt(vec3_dot(n, n));
        if (b.mTwice > 0.0)
            b.mNormal = vec3_scale(n, 1.0 / b.mTwice);
        return b;
    }

    // New points over a facet. First over its incentre. A needle leaves room for
    // good angles at its narrow place alone: its short side or, when that is not
    // short, the corner that lies close to the long side. Seen from its far end a
    // point there must be no more than some 57 (one over the sine of a degree)
    // times as far from it as it is wide, and the next one again from that. So the
    // distances tried are around the mean, in ratio, of its width and length.
    void TryAbove(std::int32_t C, int F, Cavity& rBest) {
        const Base b = BaseOf(C, F);
        if (!(b.mTwice > 0.0) || !(b.mShort > 0.0))
            return;
        const auto length = [](const Vec3& rA, const Vec3& rB) {
            const Vec3 e = vec3_sub(rA, rB);
            return std::sqrt(vec3_dot(e, e));
        };
        const double a = length(b.mB, b.mC), c = length(b.mC, b.mA), around = a + c + b.mShort;
        const Vec3 middle = vec3_scale(vec3_add(vec3_add(vec3_scale(b.mA, a), vec3_scale(b.mB, c)),
                                                vec3_scale(b.mC, b.mShort)),
                                       1.0 / around);
        for (const double h : {1.5, 0.7, 0.3, 0.1})
            Dig({C}, -1, vec3_add(middle, vec3_scale(b.mNormal, h * b.mTwice / around)), rBest);
        if (!rBest.mCells.empty())
            return;
        const double height = b.mTwice / b.mLong;
        const bool corner = height < 0.3 * b.mShort;
        // The corner is the end of the short side that is not on the long one.
        const bool at_a = a > c;
        const Vec3 foot = !corner ? vec3_scale(vec3_add(b.mA, b.mB), 0.5) : at_a ? b.mA : b.mB;
        const Vec3 side = !corner ? vec3_sub(b.mB, b.mA) : vec3_sub(b.mC, at_a ? b.mB : b.mA);
        const Vec3 across = vec3_cross(b.mNormal, side);
        const Vec3 aside = vec3_scale(across, 1.0 / std::sqrt(vec3_dot(across, across)));
        const double wide = corner ? height : b.mShort, along = corner ? b.mShort : a;
        const Vec3 up = b.mNormal, over = vec3_scale(side, 1.0 / std::sqrt(vec3_dot(side, side)));
        // Straight up, and leaning along the needle or across it, where the
        // surface may bend towards it.
        static constexpr double lean[][3] = {{1.0, 0.0, 0.0},  {1.0, 0.0, 1.0},  {1.0, 0.0, -1.0},
                                             {1.0, 1.0, 0.0},  {1.0, -1.0, 0.0}, {0.2, 1.0, 0.0},
                                             {0.2, -1.0, 0.0}, {0.3, 0.0, 1.0},  {0.3, 0.0, -1.0}};
        for (const double far : {1.0, 0.5, 2.0, 0.2}) {
            const double off = std::min(far * std::sqrt(wide * along), 0.6 * along);
            for (const auto& r_l : lean) {
                const Vec3 way =
                    vec3_add(vec3_scale(up, r_l[0]),
                             vec3_add(vec3_scale(aside, r_l[1]), vec3_scale(over, r_l[2])));
                Dig({C}, -1, vec3_add(foot, vec3_scale(way, off / std::sqrt(vec3_dot(way, way)))),
                    rBest);
            }
        }
    }

    // New points all over a facet that make a tetrahedron on it that is not flat.
    void TryAllOver(std::int32_t C, int F, Cavity& rBest) {
        const Base b = BaseOf(C, F);
        if (!(b.mTwice > 0.0))
            return;
        SplitMix64 random{0};
        const double height = b.mTwice / b.mLong;
        const double decades = 2.0 + std::log10(b.mLong / height);
        int found = 0;
        for (int i = 0; i < 20 * kTufPointsWide && found < kTufPointsWide; ++i) {
            double u = random.NextUnit(), v = random.NextUnit();
            if (u + v > 1.0) {
                u = 1.0 - u;
                v = 1.0 - v;
            }
            const double up = height * std::pow(10.0, decades * random.NextUnit() - 2.0);
            const double off =
                i % 2 != 0 ? height * std::pow(10.0, 2.0 * random.NextUnit() - 1.0) : 0.0;
            Vec3 at{};
            for (std::size_t k = 0; k < 3; ++k)
                at[k] = (1.0 - u - v) * b.mA[k] + u * b.mB[k] + v * b.mC[k] + b.mNormal[k] * up +
                        off * (random.NextUnit() - 0.5);
            if (Cost(b.mA, b.mB, b.mC, at) >= kTufFlat ||
                tet_min_dihedral(b.mA, b.mB, b.mC, at) < 1.5 * kTetFlatDeg)
                continue;
            ++found;
            Dig({C}, -1, at, rBest);
        }
    }

    void Fill(const Cavity& rCavity) {
        ++mFilled;
        std::int32_t apex = rCavity.mApex;
        const std::int32_t component = mComponent[At(rCavity.mCells[0])];
        // The cavity's facets: those to fill on, and at the edges of the ones that
        // the point is on, what is across.
        struct Rim {
            std::array<std::int32_t, 2> mAt;
            std::int64_t mSlot;
        };
        std::vector<std::pair<Tri, std::int64_t>> faces;
        std::vector<Rim> rims;
        const auto rim = [&](std::int32_t A, std::int32_t B, std::int64_t Slot) {
            rims.push_back({{std::min(A, B), std::max(A, B)}, Slot});
        };
        ++mRound;
        for (const std::int32_t c : rCavity.mCells)
            mMark[At(c)] = mRound;
        for (const std::int32_t c : rCavity.mCells)
            for (int k = 0; k < 4; ++k) {
                const std::int64_t mate = mMate[4 * At(c) + At(k)];
                if (mate >= 0 && mMark[At(mate / 4)] == mRound)
                    continue;
                const Tri f = Facet(c, k);
                const auto on =
                    static_cast<std::size_t>(std::find(f.begin(), f.end(), apex) - f.begin());
                if (on == 3)
                    faces.emplace_back(f, mate);
                else
                    rim(f[(on + 1) % 3], f[(on + 2) % 3], mate);
            }
        for (const std::int32_t c : rCavity.mCells) {
            mAlive[At(c)] = 0;
            for (const std::int32_t v : mTets[At(c)]) {
                auto& r_star = mStar[At(v)];
                r_star.erase(std::find(r_star.begin(), r_star.end(), c));
                mChanged[At(v)] = mFilled;
            }
        }
        if (apex < 0) {
            apex = static_cast<std::int32_t>(mPoints.size());
            mPoints.push_back(rCavity.mPlace);
            mFixed.push_back(0);
            mStar.emplace_back();
            mChanged.push_back(mFilled);
        }
        mPoints[At(apex)] = rCavity.mPlace;
        const auto join = [&](std::int64_t A, std::int64_t B) {
            if (A >= 0)
                mMate[At(A)] = B;
            if (B >= 0)
                mMate[At(B)] = A;
        };
        for (const auto& [f, outside] : faces) {
            const auto c = static_cast<std::int32_t>(mTets.size());
            const std::int64_t slot = 4 * std::int64_t{c};
            mTets.push_back({f[0], f[1], f[2], apex});
            mComponent.push_back(component);
            mAlive.push_back(1);
            mForced.push_back(0);
            mTried.push_back(-1);
            mMark.push_back(0);
            mCost.push_back(CostOf(c));
            mMate.insert(mMate.end(), 4, -1);
            join(slot + 3, outside);
            for (std::size_t k = 0; k < 3; ++k)
                rim(f[(k + 1) % 3], f[(k + 2) % 3], slot + static_cast<std::int64_t>(k));
            for (const std::int32_t v : mTets.back())
                mStar[At(v)].push_back(c);
        }
        // Around the point two facets meet at each edge.
        std::sort(rims.begin(), rims.end(), [](const Rim& rA, const Rim& rB) {
            return rA.mAt != rB.mAt ? rA.mAt < rB.mAt : rA.mSlot < rB.mSlot;
        });
        for (std::size_t i = 0; i + 1 < rims.size(); ++i)
            if (rims[i].mAt == rims[i + 1].mAt) {
                join(rims[i].mSlot, rims[i + 1].mSlot);
                ++i;
            }
        if (mFixed[At(apex)] == 0)
            Settle(apex);
    }

    // What the cells around a point count when it is at `rPlace`, if less than `Least`.
    double Around(std::int32_t V, const Vec3& rPlace, double Least) const {
        double sum = 0.0;
        for (const std::int32_t c : mStar[At(V)]) {
            std::array<Vec3, 4> p{};
            for (std::size_t k = 0; k < 4; ++k)
                p[k] = mTets[At(c)][k] == V ? rPlace : P(mTets[At(c)][k]);
            sum += Cost(p[0], p[1], p[2], p[3]);
            if (sum >= Least)
                break;
        }
        return sum;
    }

    // Moves a point to where the cells around it count less, by trying places
    // around it closer and closer by.
    void Settle(std::int32_t V) {
        const Vec3 from = P(V);
        double least = Around(V, from, 1e300);
        const double before = least;
        double reach = 0.0;
        for (const std::int32_t c : mStar[At(V)])
            for (const std::int32_t w : mTets[At(c)]) {
                const Vec3 d = vec3_sub(P(w), from);
                reach = std::max(reach, std::sqrt(vec3_dot(d, d)));
            }
        Vec3 at = from;
        double step = 0.25 * reach;
        while (least > 0.0 && step > 1e-4 * reach) {
            // NOLINTNEXTLINE(modernize-use-std-numbers): about 1 / sqrt(3), not Euler's constant
            const double diagonal = 0.577 * step;
            bool moved = false;
            for (int way = 0; way < 14 && !moved; ++way) {
                Vec3 to = at;
                if (way < 6)
                    to[At(way / 2)] += way % 2 == 0 ? step : -step;
                else
                    for (int k = 0; k < 3; ++k)
                        to[At(k)] += ((way - 6) >> k & 1) == 0 ? diagonal : -diagonal;
                if (const double here = Around(V, to, least); here < least) {
                    least = here;
                    at = to;
                    moved = true;
                }
            }
            if (!moved)
                step *= 0.4;
        }
        if (!(least < before - 1e-6))
            return;
        mPoints[At(V)] = at;
        for (const std::int32_t c : mStar[At(V)])
            mCost[At(c)] = CostOf(c);
    }

    std::vector<std::vector<std::int32_t>> mStar;  // the cells of each point
    std::vector<double> mCost;                     // of each cell
    std::vector<std::int64_t> mChanged;  // of each point: the last cavity that changed a cell of it
    std::vector<std::int64_t> mTried;    // of each cell: the cavities there were when nothing did
    std::vector<std::uint32_t> mMark;
    std::vector<std::int32_t> mCells;
    std::vector<Face> mFront;
    std::uint32_t mRound = 0;
    std::int64_t mFilled = 0;
    bool mWide = false;
};

// Clears the cells of `rCells` marked 1 in `rBad`; those marked 2 stay as they
// are unless one of the others takes them. The cavities filled.
std::int64_t tuf_clear(TetPlc::Result& rCells, std::size_t NumKept,
                       const std::vector<std::uint8_t>& rBad) {
    if (std::find(rBad.begin(), rBad.end(), 1) == rBad.end())
        return 0;
    // The patch, in the order of the mesh.
    const std::size_t n = rCells.mTets.size();
    std::vector<std::uint8_t> in(n, 0), near(rCells.mPoints.size(), 0);
    for (std::size_t t = 0; t < n; ++t)
        in[t] = rBad[t] == 1;
    for (int ring = 0; ring < kTufRings; ++ring) {
        for (std::size_t t = 0; t < n; ++t)
            if (in[t] != 0)
                for (const std::int64_t v : rCells.mTets[t])
                    near[static_cast<std::size_t>(v)] = 1;
        for (std::size_t t = 0; t < n; ++t)
            in[t] = std::any_of(rCells.mTets[t].begin(), rCells.mTets[t].end(),
                                [&](std::int64_t V) { return near[static_cast<std::size_t>(V)]; });
    }
    std::fill(near.begin(), near.end(), 0);
    for (const auto& r_t : rCells.mTriangles)
        for (const std::int64_t v : r_t)
            near[static_cast<std::size_t>(v)] = 1;
    for (std::size_t t = 0; t < n; ++t)
        if (in[t] == 0)
            for (const std::int64_t v : rCells.mTets[t])
                near[static_cast<std::size_t>(v)] = 1;  // now: held still
    TufPatch patch;
    std::vector<std::int32_t> local(rCells.mPoints.size(), -1);
    std::vector<std::int64_t> whole;
    std::vector<std::array<std::int64_t, 4>> tets;
    for (std::size_t t = 0; t < n; ++t) {
        if (in[t] == 0)
            continue;
        TufPatch::Tet tet{};
        for (std::size_t k = 0; k < 4; ++k) {
            const auto v = static_cast<std::size_t>(rCells.mTets[t][k]);
            if (local[v] < 0) {
                local[v] = static_cast<std::int32_t>(whole.size());
                whole.push_back(rCells.mTets[t][k]);
                patch.mPoints.push_back(rCells.mPoints[v]);
                patch.mFixed.push_back(near[v]);
            }
            tet[k] = local[v];
        }
        patch.mTets.push_back(tet);
        tets.push_back({tet[0], tet[1], tet[2], tet[3]});
        patch.mComponent.push_back(rCells.mComponent[t]);
        patch.mForced.push_back(rBad[t] == 2);
    }
    patch.mMate = tet_facet_mates(tets, whole.size());
    for (std::size_t s = 0; s < patch.mMate.size(); ++s)
        if (const std::int64_t o = patch.mMate[s];
            o >= 0 && patch.mComponent[static_cast<std::size_t>(o / 4)] != patch.mComponent[s / 4])
            patch.mMate[s] = -1;
    const std::int64_t filled = patch.Run();
    if (filled == 0)
        return 0;

    // Back: the cells that are left in their places, then the new ones.
    for (std::size_t v = 0; v < patch.mPoints.size(); ++v) {
        if (v == whole.size()) {
            whole.push_back(static_cast<std::int64_t>(rCells.mPoints.size()));
            rCells.mPoints.push_back(patch.mPoints[v]);
        } else {
            rCells.mPoints[static_cast<std::size_t>(whole[v])] = patch.mPoints[v];
        }
    }
    std::size_t kept = 0, at = 0;
    for (std::size_t t = 0; t < n; ++t)
        if (in[t] == 0 || patch.mAlive[at++] != 0) {
            rCells.mTets[kept] = rCells.mTets[t];
            rCells.mComponent[kept++] = rCells.mComponent[t];
        }
    rCells.mTets.resize(kept);
    rCells.mComponent.resize(kept);
    for (std::size_t t = at; t < patch.mTets.size(); ++t) {
        if (patch.mAlive[t] == 0)
            continue;
        std::array<std::int64_t, 4> tet{};
        for (std::size_t k = 0; k < 4; ++k)
            tet[k] = whole[static_cast<std::size_t>(patch.mTets[t][k])];
        rCells.mTets.push_back(tet);
        rCells.mComponent.push_back(patch.mComponent[t]);
    }
    std::vector<std::int64_t> index(rCells.mPoints.size(), -1);
    for (const auto& r_t : rCells.mTets)
        for (const std::int64_t v : r_t)
            index[static_cast<std::size_t>(v)] = 0;
    std::size_t used = 0;
    for (std::size_t v = 0; v < index.size(); ++v)
        if (v < NumKept || index[v] == 0) {
            rCells.mPoints[used] = rCells.mPoints[v];
            index[v] = static_cast<std::int64_t>(used++);
        }
    rCells.mPoints.resize(used);
    for (auto& r_t : rCells.mTets)
        for (std::int64_t& r_v : r_t)
            r_v = index[static_cast<std::size_t>(r_v)];
    for (auto& r_t : rCells.mTriangles)
        for (std::int64_t& r_v : r_t)
            r_v = index[static_cast<std::size_t>(r_v)];
    return filled;
}

// Marks the cells that are turned over; how many there are.
std::size_t tuf_turned(const TetPlc::Result& rCells, std::vector<std::uint8_t>& rBad) {
    const auto at = [&](std::int64_t V) {
        return rCells.mPoints[static_cast<std::size_t>(V)].data();
    };
    std::size_t n = 0;
    for (std::size_t t = 0; t < rBad.size(); ++t) {
        const auto& r_t = rCells.mTets[t];
        if (orient3d(at(r_t[0]), at(r_t[1]), at(r_t[2]), at(r_t[3])) < 0.0)
            continue;
        rBad[t] = 1;
        ++n;
    }
    return n;
}

}  // namespace

std::int64_t tet_unflatten(TetPlc::Result& rCells, std::size_t NumKept) {
    return tuf_clear(
        rCells, NumKept,
        tet_flat_cells(rCells.mPoints, rCells.mTets, rCells.mComponent, rCells.mTriangles));
}

std::size_t tet_untangle(TetPlc::Result& rCells, std::size_t NumKept) {
    // The flat ones too: without them there is room for others.
    std::vector<std::uint8_t> bad =
        tet_flat_cells(rCells.mPoints, rCells.mTets, rCells.mComponent, rCells.mTriangles);
    if (tuf_turned(rCells, bad) == 0)
        return 0;
    tuf_clear(rCells, NumKept, bad);
    bad.assign(rCells.mTets.size(), 0);
    return tuf_turned(rCells, bad);
}

}  // namespace meshioplusplus::detail
