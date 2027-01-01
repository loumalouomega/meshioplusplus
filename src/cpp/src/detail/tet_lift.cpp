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
#include "tet_lift.hpp"

// System includes
#include <algorithm>
#include <cmath>
#include <limits>

// Project includes (private, not installed)
#include "fem_kernels.hpp"
#include "predicates.hpp"

namespace meshioplusplus::detail {

namespace {

// The angles of a step: those under so many times the least one, or the goal.
constexpr double kTlfNear = 4.0;
constexpr double kTlfAhead = 1.6;
// One that does not count is as if it had been so many times the goal at the start.
constexpr double kTlfHeld = 4.0;
// How far a point goes at most, in the least height on it.
constexpr double kTlfFar = 0.7;
// The length of a step: at first, how it changes, and when it is no use.
constexpr double kTlfFirst = 0.1;
constexpr double kTlfLonger = 2.0;
constexpr double kTlfShorter = 0.25;
constexpr double kTlfLeast = 1e-9;
// Moves of weight for each angle, and how even the angles are then, in logarithms.
constexpr int kTlfMoves = 30;
constexpr double kTlfEven = 1e-3;
// It ends when so many steps together gain less than that.
constexpr int kTlfDry = 12;
constexpr double kTlfGain = 0.01;

class TlfLift {
public:
    TlfLift(TetLiftPatch& rPatch, double Goal, std::int64_t& rWork)
        : mrP(rPatch), mGoal(Goal), mrWork(rWork) {
        for (std::size_t t = 0; t < mrP.mTets.size(); ++t)
            if (std::any_of(mrP.mTets[t].begin(), mrP.mTets[t].end(), [&](std::int64_t V) {
                    return mrP.mFree[static_cast<std::size_t>(V)] != 0;
                })) {
                mNear.push_back(t);
            } else if (mrP.mCounts[t] != 0) {
                const std::array<Vec3, 4> x = Corners(t);
                mStays = std::min(mStays, tet_min_dihedral(x[0], x[1], x[2], x[3]));
            }
    }

    double Run(int Steps) {
        mLeast = Least();
        double length = kTlfFirst, before = mLeast;
        for (int step = 1; step <= Steps && mrWork > 0 && mLeast > 0.0 && mLeast < mGoal &&
                           mStays >= mGoal * kTetRadToDeg;
             ++step) {
            Collect();
            if (mAsked.empty())
                break;
            Weigh(length);
            const std::vector<Vec3> old = mrP.mPoints;
            Move(length);
            if (const double now = Least(); now > mLeast) {
                mLeast = now;
                length *= kTlfLonger;
            } else {
                mrP.mPoints = old;
                length *= kTlfShorter;
                if (length < kTlfLeast)
                    break;
            }
            if (step % kTlfDry == 0) {
                if (mLeast < (1.0 + kTlfGain) * before)
                    break;
                before = mLeast;
            }
        }
        return std::min(mLeast * kTetRadToDeg, mStays);
    }

private:
    struct Asked {
        double mLog = 0.0;                      // of the angle
        std::array<std::int64_t, 4> mPoints{};  // -1 for one that stays
        std::array<Vec3, 4> mSlope{};           // of the logarithm, by each point's own unit
        double mWeight = 0.0;
        double mValue = 0.0;  // the logarithm where the step leads
    };

    const Vec3& P(std::int64_t V) const { return mrP.mPoints[static_cast<std::size_t>(V)]; }
    std::array<Vec3, 4> Corners(std::size_t T) const {
        const auto& r_t = mrP.mTets[T];
        return {P(r_t[0]), P(r_t[1]), P(r_t[2]), P(r_t[3])};
    }

    // The least angle that counts, in radians; -1 when a tetrahedron is turned over.
    double Least() const {
        double least = 180.0;
        for (const std::size_t t : mNear) {
            const std::array<Vec3, 4> x = Corners(t);
            // `orient3d` has the other sign of the usual volume.
            if (!(orient3d(x[0].data(), x[1].data(), x[2].data(), x[3].data()) < 0.0))
                return -1.0;
            if (mrP.mCounts[t] != 0)
                least = std::min(least, tet_min_dihedral(x[0], x[1], x[2], x[3]));
        }
        return least / kTetRadToDeg;
    }

    // The small angles, and how they change with the points.
    void Collect() {
        mUnit.assign(mrP.mPoints.size(), std::numeric_limits<double>::infinity());
        for (const std::size_t t : mNear) {
            const std::array<Vec3, 4> x = Corners(t);
            const double volume6 = tet_volume6(x[0], x[1], x[2], x[3]);
            for (std::size_t k = 0; k < 4; ++k) {
                const Vec3 n = vec3_cross(vec3_sub(x[(k + 2) % 4], x[(k + 1) % 4]),
                                          vec3_sub(x[(k + 3) % 4], x[(k + 1) % 4]));
                double& r_unit = mUnit[static_cast<std::size_t>(mrP.mTets[t][k])];
                r_unit = std::min(r_unit, volume6 / std::sqrt(vec3_dot(n, n)));
            }
        }
        mAsked.clear();
        const double under = std::min(std::max(kTlfNear * mLeast, 0.0), kTlfNear * mGoal);
        const double top = std::max(under, kTlfAhead * mGoal);
        std::size_t held = 0;
        for (const std::size_t t : mNear) {
            const std::array<Vec3, 4> x = Corners(t);
            const bool counts = mrP.mCounts[t] != 0;
            if (counts && !(tet_min_dihedral(x[0], x[1], x[2], x[3]) < top * kTetRadToDeg))
                continue;
            for (std::size_t a = 0; a < 4; ++a)
                for (std::size_t b = a + 1; b < 4; ++b) {
                    std::array<Vec3, 4> slope{};
                    const double angle = tet_dihedral_gradient(x, a, b, slope);
                    // One that does not count is asked for a part of what it was, from the
                    // start: it would stop the points only when it is turned over.
                    double as = angle;
                    if (!counts) {
                        if (held == mWere.size())
                            mWere.push_back(angle);
                        as = kTlfHeld * mGoal * (angle / mWere[held++]);
                    }
                    if ((counts && !(angle < top)) || !(angle > 0.0) || !(as > 0.0))
                        continue;
                    Asked asked;
                    asked.mLog = std::log(as);
                    for (std::size_t k = 0; k < 4; ++k) {
                        const std::int64_t v = mrP.mTets[t][k];
                        const auto at = static_cast<std::size_t>(v);
                        asked.mPoints[k] = mrP.mFree[at] != 0 ? v : -1;
                        asked.mSlope[k] = vec3_scale(slope[k], mUnit[at] / angle);
                    }
                    mAsked.push_back(asked);
                }
        }
    }

    double Along(const Asked& rA) const {
        double sum = 0.0;
        for (std::size_t k = 0; k < 4; ++k)
            if (rA.mPoints[k] >= 0)
                sum += vec3_dot(rA.mSlope[k], mWay[static_cast<std::size_t>(rA.mPoints[k])]);
        return sum;
    }
    void AddWay(const Asked& rA, double Weight) {
        for (std::size_t k = 0; k < 4; ++k)
            if (rA.mPoints[k] >= 0) {
                Vec3& r_way = mWay[static_cast<std::size_t>(rA.mPoints[k])];
                r_way = vec3_add(r_way, vec3_scale(rA.mSlope[k], Weight));
            }
    }

    // The weights whose sum of slopes, `mWay`, is the way to go.
    void Weigh(double Length) {
        mWay.assign(mrP.mPoints.size(), Vec3{});
        std::size_t low = 0;
        for (std::size_t i = 1; i < mAsked.size(); ++i)
            if (mAsked[i].mLog < mAsked[low].mLog)
                low = i;
        mAsked[low].mWeight = 1.0;
        AddWay(mAsked[low], 1.0);
        const auto moves = kTlfMoves * static_cast<int>(mAsked.size());
        for (int move = 0; move < moves && mrWork > 0; ++move) {
            mrWork -= static_cast<std::int64_t>(mAsked.size());
            std::size_t to = 0, from = mAsked.size();
            for (std::size_t i = 0; i < mAsked.size(); ++i) {
                mAsked[i].mValue = mAsked[i].mLog + Length * Along(mAsked[i]);
                if (mAsked[i].mValue < mAsked[to].mValue)
                    to = i;
                if (mAsked[i].mWeight > 0.0 &&
                    (from == mAsked.size() || mAsked[i].mValue > mAsked[from].mValue))
                    from = i;
            }
            const double uneven = mAsked[from].mValue - mAsked[to].mValue;
            if (!(uneven > kTlfEven))
                break;
            const double square = Apart(mAsked[from], mAsked[to]);
            const double most = mAsked[from].mWeight;
            const double weight = square > 0.0 ? std::min(most, uneven / (Length * square)) : most;
            mAsked[from].mWeight = weight < most ? most - weight : 0.0;
            mAsked[to].mWeight += weight;
            AddWay(mAsked[from], -weight);
            AddWay(mAsked[to], weight);
        }
    }

    // The square of the difference of two slopes.
    static double Apart(const Asked& rA, const Asked& rB) {
        double sum = 0.0;
        for (std::size_t k = 0; k < 4; ++k) {
            if (rA.mPoints[k] >= 0)
                sum += vec3_dot(rA.mSlope[k], rA.mSlope[k]);
            if (rB.mPoints[k] >= 0)
                sum += vec3_dot(rB.mSlope[k], rB.mSlope[k]);
            for (std::size_t j = 0; j < 4; ++j)
                if (rA.mPoints[k] >= 0 && rA.mPoints[k] == rB.mPoints[j])
                    sum -= 2.0 * vec3_dot(rA.mSlope[k], rB.mSlope[j]);
        }
        return sum;
    }

    void Move(double Length) {
        double most = 0.0;
        for (const Vec3& r_way : mWay)
            most = std::max(most, Length * std::sqrt(vec3_dot(r_way, r_way)));
        const double part = most > kTlfFar ? Length * kTlfFar / most : Length;
        for (std::size_t v = 0; v < mWay.size(); ++v)
            if (mrP.mFree[v] != 0)
                mrP.mPoints[v] = vec3_add(mrP.mPoints[v], vec3_scale(mWay[v], part * mUnit[v]));
    }

    TetLiftPatch& mrP;
    double mGoal;
    std::int64_t& mrWork;
    double mLeast = 0.0;
    double mStays = 180.0;           // the least angle of those that no point moves (degrees)
    std::vector<std::size_t> mNear;  // the tetrahedra with a point that moves
    std::vector<double> mWere;       // the angles of those that do not count, at the start
    std::vector<double> mUnit;
    std::vector<Asked> mAsked;
    std::vector<Vec3> mWay;
};

}  // namespace

double tet_lift(TetLiftPatch& rPatch, double GoalDeg, int Steps, std::int64_t& rWork) {
    return TlfLift(rPatch, GoalDeg / kTetRadToDeg, rWork).Run(Steps);
}

}  // namespace meshioplusplus::detail
