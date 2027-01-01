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
#include "hash_utils.hpp"
#include "parallel_workers.hpp"
#include "predicates.hpp"
#include "splitmix.hpp"
#include "tet_facets.hpp"
#include "tet_native.hpp"

// System includes
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cmath>
#include <limits>
#include <tuple>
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

// What it counts while small angles are raised: nothing from the first angle on, below it
// how many times smaller its own is, to the power of 1.5, less one, and a little more under
// 5 degrees, so that one does not go for several just below that. So the smallest go first,
// but not at the price of many others. A flat one counts more than any cavity full of
// those that are not, and the flatter the more, though not so much that one goes for two.
// One turned over counts more than any number of flat ones, and so does one with a smaller
// angle than any there was: the least angle of a mesh does not fall.
constexpr double kTufRaiseFineDeg = 10.0;
constexpr double kTufRaiseLow = 0.5;
constexpr double kTufRaiseFlat = 5e5;
constexpr double kTufRaiseFlatter = 30.0;
constexpr double kTufRaiseTurned = 1e100;

// Those under the first angle are looked at, for so many rounds: later ones take as long
// and gain next to nothing. Then those under the second, with the wider look; the places
// that lean out from a needle are tried for them alone, since those take most of the time.
constexpr double kTufRaiseDeg = 5.0;
constexpr double kTufRaiseLastDeg = 2.0;
constexpr int kTufRaiseRounds = 4;

constexpr int kTufRings = 4;    // of tetrahedra around the flat ones: the patch
constexpr int kTufRounds = 30;  // over the flat ones, and no more than that
constexpr std::size_t kTufCavity = 60;
// For those that nothing cleared: a larger cavity, and points all over.
constexpr std::size_t kTufCavityWide = 200;
constexpr int kTufPointsWide = 40;
// Chains: a cavity whose filling loses at first, then what clears the flat ones it
// leaves. How many first cavities are tried, how many follow each, and the new
// points looked for over a facet.
constexpr int kTufChainStarts = 40;
constexpr int kTufChainSteps = 10;
constexpr int kTufChainPoints = 15;
constexpr int kTufChainPointsWide = 60;
// Rounds of chains without a gain, each with other points, before it is given up.
constexpr int kTufChainDry = 4;
// The work they may take, in tetrahedra judged: so much, more for each tetrahedron
// of the patch, and never above the last. In a patch of fewer tetrahedra than
// `kTufWorkFull` each counts less, in proportion, or the chains would take many times
// what the rest of a small mesh does. Not a time, so that the result is the same on
// any machine.
constexpr double kTufWork = 2.75e5;
constexpr double kTufWorkPerCell = 5e3;
constexpr double kTufWorkFull = 1e4;
// So many signs count as one tetrahedron judged.
constexpr std::int64_t kTufSigns = 4;
constexpr double kTufWorkMost = 5e8;
// Splitting the surface starts with more, whatever the size: it is asked for, and one
// flat cell can take many places and up to 16 points.
constexpr double kTufWorkSplit = 5e7;
// How many points on the surface one flat cell may take, tried in this order: the
// next only where the one before gains no more.
constexpr std::array<int, 3> kTufSplits = {1, 4, 16};
// Points on an edge keep this share of it from its ends.
constexpr double kTufSplitEnd = 0.02;
// How close a new point is settled, of the reach of its cells; less in a chain, and while
// small angles are raised.
constexpr double kTufSettle = 1e-4;
constexpr double kTufSettleChain = 1e-3;

// How many flat cells are looked at at a time, for each thread.
constexpr std::size_t kTufTogether = 8;
// For one flat cell, several threads dig from this many points on, in a patch of so many
// cells: that takes microseconds, which a small mesh does not get back.
constexpr std::size_t kTufShared = 8;
constexpr std::size_t kTufSharedCells = 15000;

class TufPatch {
public:
    using Tet = std::array<std::int32_t, 4>;
    using Tri = std::array<std::int32_t, 3>;

    std::vector<Vec3> mPoints;
    std::vector<std::uint8_t> mFixed;  // may not move, nor go
    std::vector<Tet> mTets;            // positive: `orient3d` is negative
    std::vector<std::int32_t> mComponent;
    std::vector<std::uint8_t> mForced;
    double mLeast = kTufFlat;    // what counts so much is cleared
    double mChained = kTufFlat;  // and that by chains
    // The facet slot across each facet's, -1 where the surface or the patch ends.
    std::vector<std::int64_t> mMate;
    std::vector<std::uint8_t> mAlive;
    std::vector<std::uint8_t> mWhole;  // every cell around the point is in the patch
    // The surface's edges that were split, in that order: their ends, the point.
    std::vector<Tri> mSplits;
    std::int64_t mJudged = 0;  // the work of all chains

    // Whether anything changed.
    bool Run(double Effort, bool Split) {
        Start();
        if (Split)
            return SplitSurface(Effort);
        Clear();
        // Chains taken back count as filled too.
        const bool filled = mFilled > 0;
        mLeast = mChained;
        return Chains(Effort) || filled;
    }

    // The same with the cells whose angles are small, not flat alone, and no chains.
    bool Raise() {
        mRaising = true;
        Start();
        double least = 180.0, sine2 = 1.0;
        for (const Tet& r_t : mTets) {
            const Vec3 &a = P(r_t[0]), &b = P(r_t[1]), &c = P(r_t[2]), &d = P(r_t[3]);
            least = std::min(least, tet_min_dihedral(a, b, c, d));
            sine2 = std::min(
                sine2, SquaredSine(-orient3d(a.data(), b.data(), c.data(), d.data()), a, b, c, d));
        }
        mLeastDeg = least;
        mLeastSine2 = sine2;
        mAskBelow = SquaredSineOf(std::max(least, kTetFlatDeg));
        for (const double deg : {kTufRaiseDeg, kTufRaiseLastDeg}) {
            mLeast = Raised(SquaredSineOf(deg));
            mWide = deg < kTufRaiseDeg;
            std::fill(mTried.begin(), mTried.end(), -1);
            std::int64_t before = -1;
            for (int round = 0; round < kTufRaiseRounds && mFilled != before; ++round) {
                before = mFilled;
                if (!ClearAll())
                    break;
            }
        }
        return mFilled > 0;
    }

private:
    void Start() {
        mStar.assign(mPoints.size(), {});
        mChanged.assign(mPoints.size(), 0);
        mAlive.assign(mTets.size(), 1);
        mTried.assign(mTets.size(), -1);
        mMark.assign(mTets.size(), 0);
        for (std::size_t t = 0; t < mTets.size(); ++t) {
            mCost.push_back(CostOf(static_cast<std::int32_t>(t)));
            mTotal += mCost.back();
            for (const std::int32_t v : mTets[t])
                mStar[At(v)].push_back(static_cast<std::int32_t>(t));
        }
    }

    // Round after round, at last with a wider look, until no cavity gains.
    void Clear() {
        for (int round = 0; round < kTufRounds; ++round) {
            const std::int64_t before = mFilled;
            if (!ClearAll() || (mFilled == before && mWide))
                break;
            if (mFilled == before) {
                mWide = true;
                std::fill(mTried.begin(), mTried.end(), -1);
            }
        }
    }

    struct Cavity {
        double mGain = kGain;
        std::vector<std::int32_t> mCells;
        // The point goes on this edge of the surface: whose triangles there are not
        // filled on, but split.
        std::array<std::int32_t, 2> mEdge{-1, -1};
        std::int32_t mApex = -1;  // a point there is, or -1
        Vec3 mPlace{};
        bool mFine = false;  // what it is filled with counts nothing
    };

    // What takes a filling back.
    struct Undo {
        std::vector<std::int32_t> mGone;  // the cells it replaced
        std::size_t mFirst = 0;           // of the cells it made
        std::size_t mNumPoints = 0;       // there were
        std::int32_t mApex = -1;
        Vec3 mWas{};  // where that point was
        double mTotal = 0.0;
        std::size_t mNumSplits = 0;
    };
    static constexpr double kGain = 1e-6;  // less is rounding

    // A point to dig a cavity for, and what comes of it.
    struct Ask {
        std::vector<std::int32_t> mSeed;
        std::int32_t mApex = -1;
        Vec3 mWhere{};
    };
    struct Dug {
        Cavity mBest;  // the one that gains the most
        Cavity mAny;   // the same whatever it loses, with `mpAll`
    };
    // What a thread looks with: the patch itself is only read.
    struct Eye {
        std::vector<Ask> mAsked;
        std::vector<Cavity>* mpAll = nullptr;   // see `DigAll`
        std::vector<Eye>* mpHelpers = nullptr;  // each for a thread that may dig as well
        std::int64_t mWork = 0;                 // the tetrahedra judged
        std::vector<std::uint32_t> mMark;       // of each cell: the round it was taken in
        std::uint32_t mRound = 0;
        std::vector<std::int32_t> mCells;
        std::vector<std::int64_t> mFront;  // the cavity's facets, as slots of its cells
        std::vector<double> mCosts;        // of the tetrahedron on each at the point
        // With `mNoting`, the points of all cells that were looked at: while no cell at
        // one of them changes, what was seen holds.
        bool mNoting = false;
        std::vector<std::int32_t> mSeen;
        std::vector<std::uint32_t> mNoted;  // of each point: the look it was seen in
        std::uint32_t mLook = 0;
        // With `mpFirst`, what is looked for does not count once that is less than `mMine`.
        const std::atomic<std::size_t>* mpFirst = nullptr;
        std::size_t mMine = 0;
        bool GivenUp() const { return mpFirst != nullptr && *mpFirst < mMine; }
    };

    static std::size_t At(std::int64_t I) { return static_cast<std::size_t>(I); }
    const Vec3& P(std::int32_t V) const { return mPoints[At(V)]; }

    double Cost(const Vec3& rA, const Vec3& rB, const Vec3& rC, const Vec3& rD) const {
        ++mEye.mWork;
        return CostAt(rA, rB, rC, rD);
    }
    double CostAt(const Vec3& rA, const Vec3& rB, const Vec3& rC, const Vec3& rD) const {
        const double volume = -orient3d(rA.data(), rB.data(), rC.data(), rD.data());
        if (!(volume > 0.0))
            return mRaising ? kTufRaiseTurned : kTufTurned;
        if (mBySine)
            return CostBySine(volume, rA, rB, rC, rD);
        if (mRaising)
            return CostRaised(volume, rA, rB, rC, rD);
        static const TetDihedralBar fine(kTufFineDeg);
        if (fine.Reached(rA, rB, rC, rD))
            return 0.0;
        const double angle = tet_min_dihedral(rA, rB, rC, rD);
        const double depth = std::log(kTufFineDeg / std::max(angle, 1e-30));
        return std::min(depth, kTufMost) + (angle < kTetFlatDeg ? kTufFlat : 0.0);
    }

    // The square of the least sine of the dihedral angles, @p Volume being six times the
    // volume. The sine at an edge is that times its length over the product of the lengths
    // of the normals beside it.
    static double SquaredSine(double Volume, const Vec3& rA, const Vec3& rB, const Vec3& rC,
                              const Vec3& rD) {
        const Vec3 ab = vec3_sub(rB, rA), ac = vec3_sub(rC, rA), ad = vec3_sub(rD, rA),
                   bc = vec3_sub(rC, rB), bd = vec3_sub(rD, rB), cd = vec3_sub(rD, rC);
        const double a = vec3_norm_sq(vec3_cross(bc, bd)), b = vec3_norm_sq(vec3_cross(ac, ad)),
                     c = vec3_norm_sq(vec3_cross(ab, ad)), d = vec3_norm_sq(vec3_cross(ab, ac));
        // One after another: from a list of them it takes several times as long.
        double least = vec3_norm_sq(ab) / (c * d);
        least = std::min(least, vec3_norm_sq(ac) / (b * d));
        least = std::min(least, vec3_norm_sq(ad) / (b * c));
        least = std::min(least, vec3_norm_sq(bc) / (a * d));
        least = std::min(least, vec3_norm_sq(bd) / (a * c));
        least = std::min(least, vec3_norm_sq(cd) / (a * b));
        return Volume * Volume * least;
    }
    static double SquaredSineOf(double Deg) {
        const double sine = std::sin(Deg / kTetRadToDeg);
        return sine * sine;
    }

    // The same as `CostAt` in half the time, but that angles near 180 count as those near 0
    // do: so small, sines are in the ratio of their angles.
    static double CostBySine(double Volume, const Vec3& rA, const Vec3& rB, const Vec3& rC,
                             const Vec3& rD) {
        static const double fine = SquaredSineOf(kTufFineDeg), flat = SquaredSineOf(kTetFlatDeg);
        const double sine2 = SquaredSine(Volume, rA, rB, rC, rD);
        if (sine2 >= fine)
            return 0.0;
        const double depth = 0.5 * std::log(fine / std::max(sine2, 1e-300));
        return std::min(depth, kTufMost) + (sine2 < flat ? kTufFlat : 0.0);
    }

    // What a cell counts while angles are raised, by the sine too. What is flat, or has a
    // smaller angle than there was, is told by the angle itself.
    double CostRaised(double Volume, const Vec3& rA, const Vec3& rB, const Vec3& rC,
                      const Vec3& rD) const {
        static const double fine = SquaredSineOf(kTufRaiseFineDeg);
        static const double flat = SquaredSineOf(kTetFlatDeg);
        const double sine2 = SquaredSine(Volume, rA, rB, rC, rD);
        if (sine2 >= fine)
            return 0.0;
        if (sine2 < mLeastSine2)
            return kTufRaiseTurned;  // worse than any there was
        if (sine2 < mAskBelow) {
            const double angle = tet_min_dihedral(rA, rB, rC, rD);
            if (angle < mLeastDeg)
                return kTufRaiseTurned;
            if (angle < kTetFlatDeg) {
                const double depth = std::log(kTetFlatDeg / std::max(angle, 1e-30));
                return kTufRaiseFlat + kTufRaiseFlatter * std::min(depth, kTufMost);
            }
        }
        return Raised(std::max(sine2, flat));
    }
    // By the square of the least sine: `(fine / sine) ^ 1.5 - 1`, and more under 5 degrees.
    static double Raised(double Sine2) {
        static const double fine = SquaredSineOf(kTufRaiseFineDeg);
        static const double low = SquaredSineOf(kTufRaiseDeg);
        const double root = std::sqrt(fine / Sine2);
        return root * std::sqrt(root) - 1.0 + (Sine2 < low ? kTufRaiseLow : 0.0);
    }

    // From here on by the sine.
    void Recount() {
        mBySine = true;
        mTotal = 0.0;
        for (std::size_t t = 0; t < mTets.size(); ++t)
            if (mAlive[t] != 0) {
                mCost[t] = CostOf(static_cast<std::int32_t>(t));
                mTotal += mCost[t];
            }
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

    // Asks for the cavity that `rWhere`, the point `Apex` when that is not -1, sees
    // from `rSeed` on.
    static void Dig(Eye& rEye, const std::vector<std::int32_t>& rSeed, std::int32_t Apex,
                    const Vec3& rWhere) {
        rEye.mAsked.push_back({rSeed, Apex, rWhere});
    }

    // Digs those asked for: `rBest` becomes the first that gains more than all before
    // it, but none after one that leaves nothing to gain. With `mpAll` the best one of
    // each goes there, whatever it loses. With `mpHelpers` all are dug at once, and those
    // after the last that counts thrown away.
    void DigAll(Eye& rEye, Cavity& rBest) const {
        const std::size_t n = rEye.mAsked.size();
        std::vector<Dug> ahead;
        if (rEye.mpHelpers != nullptr && n >= kTufShared && !rBest.mFine) {
            ahead.resize(n);
            std::atomic<std::size_t> now{0};
            parallel_for(
                rEye.mpHelpers->size(),
                [&](std::size_t W) {
                    for (std::size_t i = now++; i < n; i = now++)
                        ahead[i] = DigOne(rEye.mAsked[i], (*rEye.mpHelpers)[W]);
                },
                1);
        }
        for (std::size_t i = 0; i < n && !rBest.mFine && !rEye.GivenUp(); ++i) {
            Dug dug = ahead.empty() ? DigOne(rEye.mAsked[i], rEye) : std::move(ahead[i]);
            if (dug.mBest.mGain > rBest.mGain)
                rBest = std::move(dug.mBest);
            if (rEye.mpAll != nullptr && !dug.mAny.mCells.empty())
                rEye.mpAll->push_back(std::move(dug.mAny));
        }
        rEye.mAsked.clear();
    }

    void Note(Eye& rEye, std::int32_t C) const {
        if (rEye.mNoting)
            for (const std::int32_t v : mTets[At(C)])
                if (std::uint32_t& r_noted = rEye.mNoted[At(v)]; r_noted != rEye.mLook) {
                    r_noted = rEye.mLook;
                    rEye.mSeen.push_back(v);
                }
    }

    // Whether the point sees all facets of some cavity around the seed. A cell behind a facet
    // turned over at the point must go too, in whatever order they are looked at, and where
    // the surface or the patch ends there is none: nine in ten end there, most of them soon.
    bool Sees(const Ask& rAsk, Eye& rEye, std::size_t Most) const {
        std::vector<std::uint32_t>& r_mark = rEye.mMark;
        std::vector<std::int32_t>& r_cells = rEye.mCells;
        r_cells = rAsk.mSeed;
        ++rEye.mRound;
        for (const std::int32_t c : r_cells)
            r_mark[At(c)] = rEye.mRound;
        std::int64_t signs = 0;
        bool sees = true;
        const auto turned = [&](std::int32_t C, int K) {
            const Tri f = Facet(C, K);
            if (Has(f, rAsk.mApex))
                return false;
            ++signs;
            return !(orient3d(P(f[0]).data(), P(f[1]).data(), P(f[2]).data(), rAsk.mWhere.data()) <
                     0.0);
        };
        for (std::size_t i = 0; i < r_cells.size() && sees; ++i) {
            const std::int32_t c = r_cells[i];
            Note(rEye, c);
            for (int k = 0; k < 4 && sees; ++k)
                sees = mMate[4 * At(c) + At(k)] >= 0 || !turned(c, k);
            for (int k = 0; k < 4 && sees; ++k) {
                const std::int64_t mate = mMate[4 * At(c) + At(k)];
                if (mate < 0 || r_mark[At(mate / 4)] == rEye.mRound || !turned(c, k))
                    continue;
                r_mark[At(mate / 4)] = rEye.mRound;
                r_cells.push_back(static_cast<std::int32_t>(mate / 4));
                sees = r_cells.size() <= Most;
            }
        }
        rEye.mWork += signs / kTufSigns;
        return sees;
    }

    Dug DigOne(const Ask& rAsk, Eye& rEye) const {
        Dug out;
        out.mAny.mGain = -std::numeric_limits<double>::infinity();
        const std::size_t most = mWide ? kTufCavityWide : kTufCavity;
        if (rEye.mMark.size() < mTets.size())
            rEye.mMark.resize(mTets.size(), 0);
        if (!Sees(rAsk, rEye, most))
            return out;
        std::vector<std::uint32_t>& r_mark = rEye.mMark;
        std::vector<std::int32_t>& r_cells = rEye.mCells;
        std::vector<std::int64_t>& r_front = rEye.mFront;
        std::vector<double>& r_costs = rEye.mCosts;
        ++rEye.mRound;
        r_cells.clear();
        r_front.clear();
        r_costs.clear();
        double made = 0.0, gone = 0.0;
        std::int64_t turned = 0;
        const auto count = [&](double Of, int Sign) {
            if (Of >= kTufTurned)
                turned += Sign;
            else
                made += Sign * Of;
        };
        const auto take = [&](std::int32_t C) {
            r_mark[At(C)] = rEye.mRound;
            r_cells.push_back(C);
            Note(rEye, C);
            gone += mCost[At(C)];
            for (int k = 0; k < 4; ++k) {
                const Tri f = Facet(C, k);
                if (Has(f, rAsk.mApex))
                    continue;  // the filling comes out on it by itself
                const std::int64_t mate = mMate[4 * At(C) + At(k)];
                if (mate >= 0 && r_mark[static_cast<std::size_t>(mate / 4)] == rEye.mRound) {
                    const auto it = std::find(r_front.begin(), r_front.end(), mate);
                    if (it != r_front.end()) {
                        const auto i = static_cast<std::size_t>(it - r_front.begin());
                        count(r_costs[i], -1);
                        r_front[i] = r_front.back();
                        r_costs[i] = r_costs.back();
                        r_front.pop_back();
                        r_costs.pop_back();
                    }
                    continue;
                }
                ++rEye.mWork;
                const double cost = CostAt(P(f[0]), P(f[1]), P(f[2]), rAsk.mWhere);
                count(cost, 1);
                r_front.push_back(4 * std::int64_t{C} + k);
                r_costs.push_back(cost);
            }
        };
        for (const std::int32_t c : rAsk.mSeed)
            take(c);
        std::size_t num_best = 0, num_any = 0;  // of the cells, the first so many
        while (!r_front.empty()) {
            const auto better = [&](Cavity& rThan, std::size_t& rNum) {
                if (turned != 0 || !(gone - made > rThan.mGain))
                    return;
                rThan.mGain = gone - made;
                rThan.mFine = made <= 0.0;
                rNum = r_cells.size();
            };
            better(out.mBest, num_best);
            // A cell filled from its own corner is the same cell.
            if (rEye.mpAll != nullptr && (rAsk.mApex < 0 || r_cells.size() > 1))
                better(out.mAny, num_any);
            // The first of the worst, and nothing is worse than one turned over.
            std::size_t worst = 0;
            for (std::size_t i = 0; i < r_costs.size(); ++i)
                if (r_costs[i] > r_costs[worst] || i == 0) {
                    worst = i;
                    if (r_costs[i] >= kTufTurned)
                        break;
                }
            if (r_costs[worst] <= 0.0 || r_cells.size() >= most)
                break;
            const std::int64_t next = mMate[At(r_front[worst])];
            if (next < 0)
                break;
            take(static_cast<std::int32_t>(next / 4));
        }
        const auto first = [&](std::size_t Num) {
            return std::vector<std::int32_t>(r_cells.begin(),
                                             r_cells.begin() + static_cast<std::ptrdiff_t>(Num));
        };
        out.mBest.mCells = first(num_best);
        out.mAny.mCells = first(num_any);
        for (Cavity* p_cavity : {&out.mBest, &out.mAny}) {
            p_cavity->mApex = rAsk.mApex;
            p_cavity->mPlace = rAsk.mWhere;
        }
        return out;
    }

    // Whether nothing around a cell changed since it was looked at in vain.
    bool TriedOf(std::int32_t C) const {
        const Tet& t = mTets[At(C)];
        const auto last = [&](std::int32_t V) { return mChanged[At(V)]; };
        return mTried[At(C)] >= std::max({last(t[0]), last(t[1]), last(t[2]), last(t[3])});
    }

    // Looks at each bad cell of those there are now and fills what gains; false when
    // there is none. Several threads look ahead, and what they saw counts when its cell's
    // turn comes unless something changed there since. So the result is the same.
    bool ClearAll() {
        struct Ahead {
            bool mLooked = false;
            Cavity mBest;
            std::vector<std::int32_t> mSeen;
        };
        const int points = mWide ? kTufPointsWide : 0;
        const std::size_t n = mTets.size(), workers = parallel_workers();
        std::vector<Eye> eyes(workers);
        // What is counted as work does not matter here.
        mEye.mpHelpers = workers > 1 && n >= kTufSharedCells ? &eyes : nullptr;
        std::vector<std::int32_t> next;
        std::vector<Ahead> ahead;
        bool any = false;
        for (std::size_t t = 0; t < n;) {
            const std::size_t from = t;
            next.clear();
            for (; t < n && next.size() < kTufTogether * workers; ++t)
                if (Bad(t))
                    next.push_back(static_cast<std::int32_t>(t));
            ahead.assign(next.size(), {});
            const std::int64_t start = mFilled;
            if (workers > 1 && next.size() > 1) {
                std::atomic<std::size_t> now{0};
                parallel_for(
                    workers,
                    [&](std::size_t W) {
                        Eye& r_eye = eyes[W];
                        r_eye.mNoting = true;
                        r_eye.mNoted.resize(mPoints.size(), 0);
                        for (std::size_t k = now++; k < next.size(); k = now++) {
                            if (TriedOf(next[k]))
                                continue;
                            ++r_eye.mLook;
                            r_eye.mSeen.clear();
                            Note(r_eye, next[k]);
                            Look(r_eye, next[k], points, ahead[k].mBest);
                            ahead[k].mSeen = r_eye.mSeen;
                            ahead[k].mLooked = true;
                        }
                    },
                    1);
            }
            for (Eye& r_eye : eyes)
                r_eye.mNoting = false;
            // All of them, not those of `next` alone: a point that moved can make others bad.
            for (std::size_t at = from, k = 0; at < t; ++at) {
                const auto c = static_cast<std::int32_t>(at);
                k += k < next.size() && next[k] < c ? 1U : 0U;
                if (!Bad(at))
                    continue;
                any = true;
                if (TriedOf(c))
                    continue;
                Cavity best;
                if (k < next.size() && next[k] == c && ahead[k].mLooked &&
                    std::all_of(ahead[k].mSeen.begin(), ahead[k].mSeen.end(),
                                [&](std::int32_t V) { return mChanged[At(V)] <= start; }))
                    best = std::move(ahead[k].mBest);
                else
                    Look(mEye, c, points, best);
                if (best.mCells.empty())
                    mTried[At(c)] = mFilled;
                else
                    Fill(best);
            }
        }
        mEye.mpHelpers = nullptr;
        return any;
    }

    // The points that may see a tetrahedron in the place of a flat one: those near,
    // and when they do not, `Points` new ones all over each of its facets.
    void Look(Eye& rEye, std::int32_t C, int Points, Cavity& rBest) const {
        const Tet t = mTets[At(C)];
        for (const std::int32_t v : t) {
            Dig(rEye, {C}, v, P(v));
            if (mFixed[At(v)] != 0)
                continue;
            const std::vector<std::int32_t>& r_star = mStar[At(v)];
            Dig(rEye, r_star, v, P(v));
            Dig(rEye, r_star, v, Middle(v));
        }
        for (int k = 0; k < 4; ++k)
            if (const std::int64_t mate = mMate[4 * At(C) + At(k)]; mate >= 0) {
                const std::int32_t v = mTets[static_cast<std::size_t>(mate / 4)][At(mate % 4)];
                Dig(rEye, {C, static_cast<std::int32_t>(mate / 4)}, v, P(v));
            }
        Vec3 centre{};
        for (const std::int32_t v : t)
            centre = vec3_add(centre, vec3_scale(P(v), 0.25));
        Dig(rEye, {C}, -1, centre);
        for (int k = 0; k < 4; ++k)
            TryAbove(rEye, C, k, rBest);
        DigAll(rEye, rBest);
        if (rBest.mCells.empty())
            for (int k = 0; k < 4; ++k)
                TryAllOver(rEye, C, k, Points);
        DigAll(rEye, rBest);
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
    void TryAbove(Eye& rEye, std::int32_t C, int F, Cavity& rBest) const {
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
        // While angles are raised every other height does nearly as well.
        static constexpr std::array<double, 4> heights = {1.5, 0.7, 0.3, 0.1};
        for (std::size_t i = 0; i < heights.size(); i += mRaising && !mWide ? 2 : 1)
            Dig(rEye, {C}, -1,
                vec3_add(middle, vec3_scale(b.mNormal, heights[i] * b.mTwice / around)));
        DigAll(rEye, rBest);
        if (!rBest.mCells.empty() || (mRaising && mCost[At(C)] < mLeaning))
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
                Dig(rEye, {C}, -1,
                    vec3_add(foot, vec3_scale(way, off / std::sqrt(vec3_dot(way, way)))));
            }
        }
    }

    // New points all over a facet that make a tetrahedron on it that is not flat.
    void TryAllOver(Eye& rEye, std::int32_t C, int F, int Points) const {
        const Base b = BaseOf(C, F);
        if (!(b.mTwice > 0.0))
            return;
        SplitMix64 random{mSeed};
        const double height = b.mTwice / b.mLong;
        const double decades = 2.0 + std::log10(b.mLong / height);
        int found = 0;
        for (int i = 0; i < 20 * Points && found < Points; ++i) {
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
            ++rEye.mWork;
            if (CostAt(b.mA, b.mB, b.mC, at) >= kTufFlat ||
                tet_min_dihedral(b.mA, b.mB, b.mC, at) < 1.5 * kTetFlatDeg)
                continue;
            ++found;
            Dig(rEye, {C}, -1, at);
        }
    }

    void Fill(const Cavity& rCavity) {
        ++mFilled;
        std::int32_t apex = rCavity.mApex;
        if (mLogging) {
            Undo undo;
            undo.mGone = rCavity.mCells;
            undo.mFirst = mTets.size();
            undo.mNumPoints = mPoints.size();
            undo.mApex = apex < 0 ? static_cast<std::int32_t>(mPoints.size()) : apex;
            undo.mWas = apex < 0 ? rCavity.mPlace : P(apex);
            undo.mTotal = mTotal;
            undo.mNumSplits = mSplits.size();
            mLog.push_back(std::move(undo));
        }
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
                if (mate < 0 && rCavity.mEdge[0] >= 0) {
                    const auto off = std::find_if(f.begin(), f.end(), [&](std::int32_t V) {
                        return V != rCavity.mEdge[0] && V != rCavity.mEdge[1];
                    });
                    if (std::count(f.begin(), f.end(), rCavity.mEdge[0]) +
                            std::count(f.begin(), f.end(), rCavity.mEdge[1]) ==
                        2) {
                        rim(rCavity.mEdge[0], *off, -1);
                        rim(rCavity.mEdge[1], *off, -1);
                        continue;
                    }
                }
                const auto on =
                    static_cast<std::size_t>(std::find(f.begin(), f.end(), apex) - f.begin());
                if (on == 3)
                    faces.emplace_back(f, mate);
                else
                    rim(f[(on + 1) % 3], f[(on + 2) % 3], mate);
            }
        for (const std::int32_t c : rCavity.mCells) {
            mAlive[At(c)] = 0;
            mTotal -= mCost[At(c)];
            for (const std::int32_t v : mTets[At(c)]) {
                auto& r_star = mStar[At(v)];
                r_star.erase(std::find(r_star.begin(), r_star.end(), c));
                mChanged[At(v)] = mFilled;
            }
        }
        if (apex < 0) {
            apex = static_cast<std::int32_t>(mPoints.size());
            mPoints.push_back(rCavity.mPlace);
            mFixed.push_back(rCavity.mEdge[0] >= 0);  // on the surface it stays there
            mStar.emplace_back();
            mChanged.push_back(mFilled);
            mWhole.push_back(1);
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
            mTotal += mCost.back();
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

    // Takes the last filling back.
    void TakeBack() {
        const Undo undo = std::move(mLog.back());
        mLog.pop_back();
        for (std::size_t t = undo.mFirst; t < mTets.size(); ++t)
            for (const std::int32_t v : mTets[t]) {
                auto& r_star = mStar[At(v)];
                r_star.erase(std::find(r_star.begin(), r_star.end(), static_cast<std::int32_t>(t)));
            }
        mTets.resize(undo.mFirst);
        mComponent.resize(undo.mFirst);
        mAlive.resize(undo.mFirst);
        mForced.resize(undo.mFirst);
        mTried.resize(undo.mFirst);
        mMark.resize(undo.mFirst);
        mCost.resize(undo.mFirst);
        mMate.resize(4 * undo.mFirst);
        for (const std::int32_t c : undo.mGone) {
            mAlive[At(c)] = 1;
            for (int k = 0; k < 4; ++k) {
                // The replaced cells still know what was across.
                const std::int64_t slot = 4 * std::int64_t{c} + k;
                if (const std::int64_t mate = mMate[At(slot)]; mate >= 0)
                    mMate[At(mate)] = slot;
            }
            for (const std::int32_t v : mTets[At(c)]) {
                // In its order, so that nothing tells this patch from one never filled.
                auto& r_star = mStar[At(v)];
                r_star.insert(std::lower_bound(r_star.begin(), r_star.end(), c), c);
            }
        }
        if (mPoints.size() > undo.mNumPoints) {
            mPoints.resize(undo.mNumPoints);
            mFixed.resize(undo.mNumPoints);
            mStar.resize(undo.mNumPoints);
            mChanged.resize(undo.mNumPoints);
            mWhole.resize(undo.mNumPoints);
        } else {
            mPoints[At(undo.mApex)] = undo.mWas;
            for (const std::int32_t c : mStar[At(undo.mApex)])
                mCost[At(c)] = CostOf(c);
        }
        mTotal = undo.mTotal;
        mSplits.resize(undo.mNumSplits);
    }

    bool Bad(std::size_t T) const {
        return mAlive[T] != 0 && mForced[T] == 0 && mCost[T] >= mLeast;
    }

    // Bad, and at an angle near 0 or turned over.
    bool Flat(std::size_t T) const {
        const Tet& t = mTets[T];
        return Bad(T) && (mCost[T] >= kTufTurned ||
                          tet_min_dihedral(P(t[0]), P(t[1]), P(t[2]), P(t[3])) < kTetFlatDeg);
    }

    bool AnyFlat() const {
        for (std::size_t t = 0; t < mTets.size(); ++t)
            if (Flat(t))
                return true;
        return false;
    }

    // Where the work ends that starts now: @p Least, and @p Share for each tetrahedron.
    std::int64_t WorkEnd(double Effort, double Least, double Share) const {
        const double work = Least + kTufWorkPerCell * Share * static_cast<double>(mTets.size());
        return mEye.mWork + static_cast<std::int64_t>(Effort * std::min(work, kTufWorkMost));
    }

    // Flat cells side by side want different points, and no single one gains. So:
    // the points around them settle, and then each gets its chains. So do the cells
    // with an angle near 180, which hold the room, while one is flat.
    bool Chains(double Effort) {
        if (!AnyFlat())
            return false;
        Recount();
        const auto cells = static_cast<double>(mTets.size());
        const std::int64_t most = WorkEnd(Effort, kTufWork, std::min(1.0, cells / kTufWorkFull));
        const double before = mTotal;
        std::vector<std::uint64_t> settled;  // of each point: `HashAround` before it was
        for (int dry = 0; dry <= kTufChainDry && mEye.mWork < most && AnyFlat(); ++mSeed) {
            const double start = mTotal;
            const std::size_t n = mTets.size();
            std::vector<std::int32_t> near;
            for (std::size_t t = 0; t < n; ++t)
                if (Bad(t))
                    for (const std::int32_t v : mTets[t])
                        for (const std::int32_t c : mStar[At(v)])
                            near.insert(near.end(), mTets[At(c)].begin(), mTets[At(c)].end());
            std::sort(near.begin(), near.end());
            near.erase(std::unique(near.begin(), near.end()), near.end());
            settled.resize(std::max(settled.size(), mPoints.size()), 0);
            for (const std::int32_t v : near)
                if (mFixed[At(v)] == 0) {
                    // Once more only where something moved, itself included.
                    const std::uint64_t now = HashAround(v);
                    if (settled[At(v)] != now)
                        Settle(v);
                    settled[At(v)] = now;
                }
            ChainAll(n, most, dry > 0);
            dry = mTotal < start - 1e-3 ? 0 : dry + 1;
        }
        return mTotal < before - kGain;
    }

    // A chain for each flat cell of the first @p Num, while the work is less than
    // @p Most. Most chains gain nothing and are taken back, which leaves the patch as it
    // was. So those of the next cells, as many as there are threads, are tried at the same
    // time, from every start of theirs, each thread on a patch of its own. They count in
    // their order up to the first that gains; every patch then gets that one's cavities, and
    // the rest is tried anew. That gives what one after another does, the work included.
    // Those after one that gains, or after the end of the work, are given up. Only the
    // chains themselves are shared: the rest takes less than a thread needs to start, and
    // on a busy machine each time the threads wait for each other costs milliseconds.
    void ChainAll(std::size_t Num, std::int64_t Most, bool Wide) {
        std::vector<TufPatch> others;
        const std::size_t workers = parallel_workers();
        const auto patch = [&](std::size_t K) -> TufPatch& {
            return K == 0 ? *this : others[K - 1];
        };
        struct Start {
            std::size_t mOf = 0;  // the cell, of the next ones
            Cavity mCavity;
            std::int64_t mWork = 0;
            std::size_t mBy = 0;  // the patch it was tried on
        };
        std::vector<std::int32_t> next;
        std::vector<Start> starts;
        for (std::size_t t = 0; t < Num && mEye.mWork < Most;) {
            next.clear();
            for (; t < Num && next.size() < workers; ++t)
                if (Bad(t))
                    next.push_back(static_cast<std::int32_t>(t));
            if (next.empty())
                break;
            mWide = false;  // on every patch: only `Starts` looks that far
            if (workers > 1 && others.empty())
                others.assign(workers - 1, *this);
            const std::int64_t before = mEye.mWork;
            const std::size_t first_cell = mTets.size();
            std::vector<std::int64_t> looked(next.size());             // the work of the starts
            std::vector<std::atomic<std::int64_t>> work(next.size());  // of each one's chain
            starts.clear();
            for (std::size_t k = 0; k < next.size(); ++k) {
                const std::int64_t start = mEye.mWork;
                for (Cavity& r_cavity : Starts(next[k], Wide))
                    starts.push_back({k, std::move(r_cavity)});
                looked[k] = mEye.mWork - start;
                work[k] = looked[k];
            }
            std::atomic<std::size_t> now{0}, first{starts.size()};  // the first that gains
            // Whether the work ends with the cells before this one, so far as it is known.
            const auto ended = [&](std::size_t Of) {
                std::int64_t sum = before;
                for (std::size_t k = 0; k < Of; ++k)
                    sum += work[k];
                return sum >= Most;
            };
            parallel_for(
                1 + others.size(),
                [&](std::size_t W) {
                    TufPatch& r_patch = patch(W);
                    r_patch.mEye.mpFirst = &first;
                    for (std::size_t k = now++; k < first && !ended(starts[k].mOf); k = now++) {
                        const std::int64_t start = r_patch.mEye.mWork;
                        r_patch.mEye.mMine = k;
                        const bool gains = r_patch.Chain(starts[k].mCavity, first_cell);
                        starts[k].mWork = r_patch.mEye.mWork - start;
                        starts[k].mBy = W;
                        if (!gains) {
                            work[starts[k].mOf] += starts[k].mWork;
                            continue;
                        }
                        for (std::size_t was = first; k < was;)
                            if (first.compare_exchange_weak(was, k))
                                break;
                        break;  // this patch is not as it was
                    }
                    r_patch.mEye.mpFirst = nullptr;
                },
                1);
            // They count up to the cell with the one that gains, and to that one there.
            const std::size_t gains = first;
            const std::size_t last = gains < starts.size() ? starts[gains].mOf : next.size();
            std::int64_t done = before;
            std::size_t k = 0;
            while (k < last && done < Most)
                done += work[k++];
            const bool any = k < next.size() && done < Most;
            if (any) {
                done += looked[k];
                for (std::size_t i = 0; i <= gains; ++i)
                    done += starts[i].mOf == k ? starts[i].mWork : 0;
                t = At(next[k]) + 1;
            }
            const std::vector<Cavity> path =
                any ? patch(starts[gains].mBy).mPath : std::vector<Cavity>{};
            // In turn: less than what a thread needs to start.
            for (std::size_t w = 0; w <= others.size(); ++w) {
                TufPatch& r_patch = patch(w);
                if (!any || w != starts[gains].mBy) {
                    while (!r_patch.mLog.empty())
                        r_patch.TakeBack();
                    r_patch.mLogging = true;
                    for (const Cavity& r_cavity : path)
                        r_patch.Fill(r_cavity);
                    r_patch.mLogging = false;
                }
                r_patch.mLog.clear();
            }
            mEye.mWork = done;
            mJudged += done - before;
        }
    }

    // Clears the flat cells from this one on until all of them count so little.
    void Follow(std::size_t First, double Enough) {
        for (int step = 0; step < kTufChainSteps && !(mTotal < Enough) && !mEye.GivenUp(); ++step) {
            Cavity next;
            for (std::size_t t = First; t < mTets.size() && next.mCells.empty(); ++t)
                if (Bad(t))
                    Look(mEye, static_cast<std::int32_t>(t), 0, next);
            if (next.mCells.empty())
                return;
            Fill(next);
            mPath.push_back(std::move(next));
        }
    }

    // The cavities a chain for this cell starts with, those that lose the least first.
    std::vector<Cavity> Starts(std::int32_t C, bool Wide) {
        std::vector<Cavity> all;
        Cavity any;
        mEye.mpAll = &all;
        mWide = Wide;
        Look(mEye, C, Wide ? kTufChainPointsWide : kTufChainPoints, any);
        mEye.mpAll = nullptr;
        mWide = false;
        std::stable_sort(all.begin(), all.end(),
                         [](const Cavity& rA, const Cavity& rB) { return rA.mGain > rB.mGain; });
        all.erase(std::unique(all.begin(), all.end(),
                              [](const Cavity& rA, const Cavity& rB) {
                                  return !(rA.mGain > rB.mGain);  // the same one, most likely
                              }),
                  all.end());
        all.resize(std::min(all.size(), static_cast<std::size_t>(kTufChainStarts)));
        return all;
    }

    // Fills a cavity, and then what clears the flat ones it leaves, those from cell @p First
    // on, until all of it together gains. Then that is left in `mLog` and `mPath`; false when
    // it does not, and all is as it was.
    bool Chain(const Cavity& rStart, std::size_t First) {
        const double enough = mTotal - kGain;
        mLogging = true;
        mPath.assign(1, rStart);
        Fill(rStart);
        Follow(First, enough);
        const bool gains = mTotal < enough;
        while (!gains && !mLog.empty())
            TakeBack();
        mLogging = false;
        return gains;
    }

    // The surface's edges near the flat cells get points where that clears them.
    bool SplitSurface(double Effort) {
        Recount();
        const std::int64_t most = WorkEnd(Effort, kTufWorkSplit, 1.0);
        std::fill(mForced.begin(), mForced.end(), std::uint8_t{0});  // not once they are split
        for (const int points : kTufSplits)
            for (bool any = true; any && mEye.mWork < most;) {
                const std::size_t before = mSplits.size(), n = mTets.size();
                for (std::size_t t = 0; t < n && mEye.mWork < most; ++t)
                    if (Flat(t))
                        SplitNear(static_cast<std::int32_t>(t), points);
                any = mSplits.size() > before;
            }
        return !mSplits.empty();
    }

    // Whether the edge is one of the surface, with all that is around it here.
    bool OnSurface(std::int32_t A, std::int32_t B) const {
        if (mWhole[At(A)] == 0 && mWhole[At(B)] == 0)
            return false;
        for (const std::int32_t c : mStar[At(A)])
            for (int k = 0; k < 4; ++k)
                if (mMate[4 * At(c) + At(k)] < 0) {
                    const Tri f = Facet(c, k);
                    if (std::find(f.begin(), f.end(), A) != f.end() &&
                        std::find(f.begin(), f.end(), B) != f.end())
                        return true;
                }
        return false;
    }

    // The cells around an edge, those that the surface parts from one another apart.
    std::vector<std::vector<std::int32_t>> EdgeParts(std::int32_t A, std::int32_t B) {
        std::vector<std::int32_t> cells;
        for (const std::int32_t c : mStar[At(A)])
            if (std::find(mTets[At(c)].begin(), mTets[At(c)].end(), B) != mTets[At(c)].end())
                cells.push_back(c);
        std::vector<std::vector<std::int32_t>> out;
        while (!cells.empty()) {
            std::vector<std::int32_t> part{cells.front()};
            cells.erase(cells.begin());
            for (std::size_t i = 0; i < part.size(); ++i)
                for (int k = 0; k < 4; ++k) {
                    const std::int64_t mate = mMate[4 * At(part[i]) + At(k)];
                    const auto it =
                        std::find(cells.begin(), cells.end(), static_cast<std::int32_t>(mate / 4));
                    if (mate >= 0 && it != cells.end()) {
                        part.push_back(*it);
                        cells.erase(it);
                    }
                }
            out.push_back(std::move(part));
        }
        return out;
    }

    // Splits an edge of the surface there; false when a cell would be turned over.
    bool SplitEdge(std::int32_t A, std::int32_t B, const Vec3& rWhere) {
        const auto parts = EdgeParts(A, B);
        for (const auto& r_part : parts)
            for (const std::int32_t c : r_part)
                for (const std::int32_t end : {A, B}) {
                    std::array<Vec3, 4> p{};
                    for (std::size_t k = 0; k < 4; ++k)
                        p[k] = mTets[At(c)][k] == end ? rWhere : P(mTets[At(c)][k]);
                    if (Cost(p[0], p[1], p[2], p[3]) >= kTufTurned)
                        return false;
                }
        const auto v = static_cast<std::int32_t>(mPoints.size());
        for (const auto& r_part : parts) {
            Cavity cavity;
            cavity.mCells = r_part;
            cavity.mEdge = {A, B};
            cavity.mApex = &r_part == &parts.front() ? -1 : v;
            cavity.mPlace = rWhere;
            Fill(cavity);
        }
        mSplits.push_back({A, B, v});
        return true;
    }

    // Splits the longest surface edge of the first flat cell from this one on that
    // has any; false when none has.
    bool SplitLongest(std::size_t First) {
        for (std::size_t c = First; c < mTets.size(); ++c) {
            if (!Bad(c))
                continue;
            const Tet t = mTets[c];
            std::vector<std::tuple<double, std::int32_t, std::int32_t>> edges;
            for (std::size_t i = 0; i < 4; ++i)
                for (std::size_t j = i + 1; j < 4; ++j)
                    if (OnSurface(t[i], t[j]))
                        edges.emplace_back(-vec3_norm_sq(vec3_sub(P(t[i]), P(t[j]))),
                                           std::min(t[i], t[j]), std::max(t[i], t[j]));
            std::sort(edges.begin(), edges.end());
            for (const auto& [length2, a, b] : edges)
                if (SplitEdge(a, b, vec3_scale(vec3_add(P(a), P(b)), 0.5)))
                    return true;
        }
        return false;
    }

    // Tries points on the surface's edges of a flat cell, each followed by what
    // clears the flat ones it leaves and by more points on theirs, until together
    // they take a flat cell away.
    void SplitNear(std::int32_t C, int Points) {
        const Tet t = mTets[At(C)];
        mPath.clear();
        const double enough = mTotal - 0.5 * kTufFlat;
        const std::size_t first = mTets.size();
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = i + 1; j < 4; ++j) {
                if (!OnSurface(t[i], t[j]))
                    continue;
                const Vec3 a = P(t[i]), e = vec3_sub(P(t[j]), a);
                const double length2 = vec3_dot(e, e);
                std::vector<double> at{0.5};
                for (std::size_t k = 0; k < 4; ++k)
                    if (k != i && k != j) {
                        const Vec3 off = vec3_sub(P(t[k]), a);
                        const double along = vec3_dot(off, e) / length2;
                        const double near = std::sqrt(vec3_dot(off, off) / length2);
                        const double far = std::sqrt(vec3_norm_sq(vec3_sub(off, e)) / length2);
                        for (const double x : {along, near, 1.0 - far})
                            if (x > kTufSplitEnd && x < 1.0 - kTufSplitEnd)
                                at.push_back(x);
                    }
                for (const double x : at) {
                    mLogging = true;
                    bool more = SplitEdge(t[i], t[j], vec3_add(a, vec3_scale(e, x)));
                    for (int n = 1; more; ++n) {
                        Follow(first, enough);
                        more = n < Points && !(mTotal < enough) && SplitLongest(first);
                    }
                    if (!(mTotal < enough))
                        while (!mLog.empty())
                            TakeBack();
                    const bool done = !mLog.empty();
                    mLog.clear();
                    mLogging = false;
                    if (done)
                        return;
                }
            }
    }

    // What the cells around a point count when it is at `rWhere`, if less than `Least`.
    // It looks first at the cell `rWorst` of them, and leaves there the one it ended with:
    // the next place is most often too bad for that one as well.
    double Around(std::int32_t V, const Vec3& rWhere, double Least, std::size_t& rWorst) const {
        const std::vector<std::int32_t>& r_star = mStar[At(V)];
        const auto cost = [&](std::size_t I) {
            const Tet& t = mTets[At(r_star[I])];
            const auto at = [&](std::size_t K) -> const Vec3& {
                return t[K] == V ? rWhere : P(t[K]);
            };
            return Cost(at(0), at(1), at(2), at(3));
        };
        if (const double worst = cost(rWorst); worst >= Least)
            return worst;
        double sum = 0.0;
        for (std::size_t i = 0; i < r_star.size(); ++i) {
            sum += cost(i);
            if (sum >= Least) {
                rWorst = i;
                break;
            }
        }
        return sum;
    }

    // What `Settle` comes to at a point depends on this alone: its cells and their corners.
    std::uint64_t HashAround(std::int32_t V) const {
        std::uint64_t h = 1;  // 0 is for none
        for (const std::int32_t c : mStar[At(V)])
            for (const std::int32_t w : mTets[At(c)]) {
                h = HashUtils::Combine(h, static_cast<std::uint64_t>(w));
                for (const double x : P(w))
                    h = HashUtils::Combine(h, std::bit_cast<std::uint64_t>(x));
            }
        return h;
    }

    // Moves a point to where the cells around it count less, by trying places
    // around it closer and closer by.
    void Settle(std::int32_t V) {
        if (mStar[At(V)].empty())
            return;
        const Vec3 from = P(V);
        std::size_t worst = 0;
        double least = Around(V, from, 1e300, worst);
        const double before = least;
        double reach = 0.0;
        for (const std::int32_t c : mStar[At(V)])
            for (const std::int32_t w : mTets[At(c)]) {
                const Vec3 d = vec3_sub(P(w), from);
                reach = std::max(reach, std::sqrt(vec3_dot(d, d)));
            }
        Vec3 at = from;
        double step = 0.25 * reach;
        const double close = (mLogging || mRaising ? kTufSettleChain : kTufSettle) * reach;
        while (least > 0.0 && step > close) {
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
                if (const double here = Around(V, to, least, worst); here < least) {
                    least = here;
                    at = to;
                    moved = true;
                }
            }
            if (!moved)
                step *= 0.4;
        }
        if (!(least < before - kGain))
            return;
        mPoints[At(V)] = at;
        for (const std::int32_t c : mStar[At(V)]) {
            mTotal -= mCost[At(c)];
            mCost[At(c)] = CostOf(c);
            mTotal += mCost[At(c)];
        }
    }

    std::vector<std::vector<std::int32_t>> mStar;  // the cells of each point
    std::vector<double> mCost;                     // of each cell
    std::vector<std::int64_t> mChanged;  // of each point: the last cavity that changed a cell of it
    std::vector<std::int64_t> mTried;    // of each cell: the cavities there were when nothing did
    std::vector<std::uint32_t> mMark;
    std::vector<Cavity> mPath;  // the cavities filled in that
    std::vector<Undo> mLog;     // of the chain so far
    double mTotal = 0.0;        // what all the cells count
    // While angles are raised: the least there was, and the square of the sine below which
    // an angle is looked at itself.
    double mLeastDeg = 0.0, mAskBelow = SquaredSineOf(kTetFlatDeg);
    double mLeastSine2 = 0.0;  // and the square of the least sine
    double mLeaning =
        Raised(SquaredSineOf(kTufRaiseLastDeg));  // from then on `TryAbove` tries it all
    // The work of all else is counted there too. A patch is one thread's.
    mutable Eye mEye;  // NOSONAR(cpp:S8379): no thread shares a patch
    std::uint64_t mSeed = 0;
    std::uint32_t mRound = 0;
    std::int64_t mFilled = 0;
    bool mWide = false, mLogging = false;
    bool mBySine = false, mRaising = false;  // how `Cost` does it
};

// Splits the triangles on an edge at a point of it, each half the way its whole is
// wound and with the same parent.
void tuf_split_triangles(TetPlc::Result& rCells, std::int64_t A, std::int64_t B, std::int64_t V) {
    const std::size_t n = rCells.mTriangles.size();
    for (std::size_t t = 0; t < n; ++t) {
        auto half = rCells.mTriangles[t];
        const auto a = std::find(half.begin(), half.end(), A);
        const auto b = std::find(half.begin(), half.end(), B);
        if (a == half.end() || b == half.end())
            continue;
        *a = V;
        *std::find(rCells.mTriangles[t].begin(), rCells.mTriangles[t].end(), B) = V;
        rCells.mTriangles.push_back(half);
        if (!rCells.mParent.empty()) {
            const std::int64_t parent = rCells.mParent[t];
            rCells.mParent.push_back(parent);
        }
    }
}

// How `tuf_clear` goes about it.
struct TufHow {
    double mEffort = 0.0;
    double mChained = kTufFlat;        // what counts so much is cleared by chains too
    bool mRaise = false;               // `TufPatch::Raise`
    std::size_t mMaxCells = 0;         // nothing is changed that ends in more (0: any number)
    std::int64_t* mpJudged = nullptr;  // gets `TufPatch::mJudged`
};

// Clears the cells of `rCells` marked 1 in `rBad`; those marked 2 stay as they
// are unless one of the others takes them. Whether anything changed.
bool tuf_clear(TetPlc::Result& rCells, std::size_t NumKept, const std::vector<std::uint8_t>& rBad,
               const TufHow& rHow, std::int64_t* pSplits = nullptr) {
    const bool split = pSplits != nullptr;
    const auto is_bad = [split](std::uint8_t Bad) { return Bad == 1 || (split && Bad == 2); };
    if (std::none_of(rBad.begin(), rBad.end(), is_bad))
        return false;
    // The patch, in the order of the mesh.
    const std::size_t n = rCells.mTets.size();
    std::vector<std::uint8_t> in(n, 0), near(rCells.mPoints.size(), 0);
    for (std::size_t t = 0; t < n; ++t)
        in[t] = is_bad(rBad[t]);
    tet_grow(rCells.mTets, rCells.mPoints.size(), kTufRings, in);
    for (std::size_t t = 0; t < n; ++t)
        if (in[t] == 0)
            for (const std::int64_t v : rCells.mTets[t])
                near[static_cast<std::size_t>(v)] = 1;  // now: held still
    const std::vector<std::uint8_t> rim = near;
    for (const auto& r_t : rCells.mTriangles)
        for (const std::int64_t v : r_t)
            near[static_cast<std::size_t>(v)] = 1;
    TufPatch patch;
    patch.mChained = rHow.mChained;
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
                patch.mWhole.push_back(rim[v] == 0);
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
    const bool any = rHow.mRaise ? patch.Raise() : patch.Run(rHow.mEffort, split);
    if (rHow.mpJudged != nullptr)
        *rHow.mpJudged = patch.mJudged;
    if (!any)
        return false;
    const auto alive = std::count(patch.mAlive.begin(), patch.mAlive.end(), std::uint8_t{1});
    if (rHow.mMaxCells > 0 &&
        rCells.mTets.size() - tets.size() + static_cast<std::size_t>(alive) > rHow.mMaxCells)
        return false;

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
    for (std::size_t t = 0; t < n; ++t) {
        if (in[t] != 0) {
            const bool alive_still = patch.mAlive[at] != 0;
            ++at;
            if (!alive_still)
                continue;
        }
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
    if (split)
        *pSplits = static_cast<std::int64_t>(patch.mSplits.size());
    for (const TufPatch::Tri& r_s : patch.mSplits)
        tuf_split_triangles(rCells, whole[static_cast<std::size_t>(r_s[0])],
                            whole[static_cast<std::size_t>(r_s[1])],
                            whole[static_cast<std::size_t>(r_s[2])]);
    tet_drop_unused(rCells, NumKept);
    return true;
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

void tet_drop_unused(TetPlc::Result& rCells, std::size_t NumKept) {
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
}

bool tet_unflatten(TetPlc::Result& rCells, std::size_t NumKept, double Effort, std::size_t MaxCells,
                   std::int64_t* pJudged) {
    return tuf_clear(
        rCells, NumKept,
        tet_flat_cells(rCells.mPoints, rCells.mTets, rCells.mComponent, rCells.mTriangles),
        {.mEffort = Effort, .mMaxCells = MaxCells, .mpJudged = pJudged});
}

bool tet_raise_angles(TetPlc::Result& rCells, std::size_t NumKept, std::size_t MaxCells) {
    std::vector<std::uint8_t> low(rCells.mTets.size(), 0);
    const TetDihedralBar enough(kTufRaiseDeg);
    parallel_for(low.size(), [&](std::size_t T) {
        const auto at = [&](std::size_t K) {
            return rCells.mPoints[static_cast<std::size_t>(rCells.mTets[T][K])];
        };
        low[T] = !enough.Reached(at(0), at(1), at(2), at(3));
    });
    return tuf_clear(rCells, NumKept, low, {.mRaise = true, .mMaxCells = MaxCells});
}

std::int64_t tet_split_surface(TetPlc::Result& rCells, std::size_t NumKept, std::size_t MaxCells) {
    const auto flat = [](const TetPlc::Result& rOf) {
        return tet_flat_cells(rOf.mPoints, rOf.mTets, rOf.mComponent, rOf.mTriangles);
    };
    const auto count = [](const std::vector<std::uint8_t>& rFlat) {
        return rFlat.size() - static_cast<std::size_t>(std::count(rFlat.begin(), rFlat.end(), 0));
    };
    const std::vector<std::uint8_t> before = flat(rCells);
    if (count(before) == 0)
        return 0;
    // A very flat one can go for two that are barely flat, which is no gain here.
    std::int64_t splits = 0;
    TetPlc::Result split = rCells;
    tuf_clear(split, NumKept, before, {.mEffort = 1.0, .mMaxCells = MaxCells}, &splits);
    if (count(flat(split)) >= count(before))
        return 0;
    rCells = std::move(split);
    return splits;
}

std::size_t tet_untangle(TetPlc::Result& rCells, std::size_t NumKept) {
    // The flat ones too: without them there is room for others. The chains, which
    // take longest, are for those turned over alone. All in one go: as long as one
    // is turned over, a facet can have more than two cells.
    std::vector<std::uint8_t> bad =
        tet_flat_cells(rCells.mPoints, rCells.mTets, rCells.mComponent, rCells.mTriangles);
    if (tuf_turned(rCells, bad) == 0)
        return 0;
    tuf_clear(rCells, NumKept, bad, {.mEffort = 1.0, .mChained = kTufTurned});
    bad.assign(rCells.mTets.size(), 0);
    return tuf_turned(rCells, bad);
}

}  // namespace meshioplusplus::detail
