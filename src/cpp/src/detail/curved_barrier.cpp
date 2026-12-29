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
#include <numeric>
#include <unordered_map>
#include <utility>

// Project includes
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "curved_barrier.hpp"

namespace meshioplusplus::detail {

namespace {

constexpr int kCbNewtonSteps = 3;
constexpr int kCbHalvings = 8;
/// How far under a cell's least coefficient the barrier stands: a part of it and
/// a constant.
constexpr double kCbGapPart = 0.1;
constexpr double kCbGap = 0.02;
/// Pulls a node to where it is, so that no direction is free.
constexpr double kCbHold = 1e-3;
/// Sweeps in a row that neither raise the least coefficient by this much nor bring
/// a cell to the target, before a round ends.
constexpr double kCbCreep = 1e-3;
constexpr int kCbIdleSweeps = 5;
/// A sweep whose largest move is under this part of a cell's size has settled.
constexpr double kCbSettled = 1e-4;

struct CbScratch {
    BernsteinScratch mBernstein;
    std::vector<Vec3> mX;
    std::vector<double> mB;
    std::vector<Vec3> mSlope;
    std::vector<double> mBeta;
    std::vector<std::array<double, 3>> mGrad;
    std::vector<double> mWeight;
    std::vector<double> mFloor;
};

CbScratch& cb_scratch() {
    static thread_local CbScratch scratch;
    return scratch;
}

class CbSolver {
public:
    CbSolver(const std::vector<BarrierCell>& rCells, const std::vector<std::int64_t>& rConn,
             double* pX, const std::vector<BarrierNode>& rNodes, const BarrierMotion& rMotion,
             const BarrierOptions& rOptions)
        : mrCells(rCells),
          mrConn(rConn),
          mpX(pX),
          mrNodes(rNodes),
          mrMotion(rMotion),
          mrOptions(rOptions) {
        Connect();
        Measure();
        Colour();
    }

    BarrierReport Run() {
        BarrierReport report;
        for (const bool late : {false, true}) {
            if (late && !mHaveLate)
                break;
            double best = -std::numeric_limits<double>::infinity();
            std::size_t fewest = mrCells.size() + 1;
            int idle = 0;
            for (std::int64_t s = 0; s < mrOptions.mMaxSweeps; ++s) {
                if (!Mark())
                    return report;
                ++report.mSweeps;
                const auto [moves, largest] = Sweep(late);
                report.mMoves += moves;
                if (moves == 0 || largest < kCbSettled)
                    break;
                // Creeping without getting closer to the target is settled too.
                const auto [least, short_of] = Standing();
                const bool better = short_of < fewest || least > best + kCbCreep;
                idle = better ? 0 : idle + 1;
                best = std::max(best, least);
                fewest = std::min(fewest, short_of);
                if (idle >= kCbIdleSweeps)
                    break;
            }
        }
        return report;
    }

private:
    const std::vector<BarrierCell>& mrCells;
    const std::vector<std::int64_t>& mrConn;
    double* mpX;
    const std::vector<BarrierNode>& mrNodes;
    const BarrierMotion& mrMotion;
    const BarrierOptions& mrOptions;

    std::vector<double> mScale;  ///< per cell, 1 / its straight-sided determinant
    std::vector<double> mSize;   ///< per cell, a length
    std::vector<double> mLeast;  ///< per cell, its least coefficient
    std::vector<std::size_t> mStart;
    std::vector<std::array<std::size_t, 2>> mAt;  ///< per node, (cell, local node)
    std::vector<std::vector<std::size_t>> mColours;
    std::vector<std::uint8_t> mActive;
    bool mHaveLate = false;

    template <class TBody>
    void For(std::size_t N, const TBody& rBody) const {
        if (!mrOptions.mSerial)
            parallel_for(N, rBody);
        else
            for (std::size_t i = 0; i < N; ++i)
                rBody(i);
    }

    void Load(std::size_t Cell, std::vector<Vec3>& rX) const {
        const BarrierCell& c = mrCells[Cell];
        rX.resize(c.mpElement->mNumNodes);
        for (std::size_t i = 0; i < rX.size(); ++i) {
            const double* p = mpX + 3 * mrConn[c.mFirst + i];
            rX[i] = {p[0], p[1], p[2]};
        }
    }

    void Connect() {
        std::unordered_map<std::int64_t, std::size_t> of;
        for (std::size_t n = 0; n < mrNodes.size(); ++n) {
            of.emplace(mrNodes[n].mPoint, n);
            mHaveLate = mHaveLate || mrNodes[n].mLate;
        }
        std::vector<std::array<std::size_t, 3>> uses;
        for (std::size_t c = 0; c < mrCells.size(); ++c)
            for (std::size_t i = 0; i < mrCells[c].mpElement->mNumNodes; ++i) {
                const auto it = of.find(mrConn[mrCells[c].mFirst + i]);
                if (it != of.end())
                    uses.push_back({it->second, c, i});
            }
        std::sort(uses.begin(), uses.end());
        mStart.assign(mrNodes.size() + 1, 0);
        for (const auto& u : uses) {
            ++mStart[u[0] + 1];
            mAt.push_back({u[1], u[2]});
        }
        std::partial_sum(mStart.begin(), mStart.end(), mStart.begin());
    }

    void Measure() {
        const std::size_t n = mrCells.size();
        mScale.assign(n, 0.0);
        mSize.assign(n, 0.0);
        mLeast.assign(n, 0.0);
        For(n, [&](std::size_t c) {
            CbScratch& s = cb_scratch();
            const BernsteinElement& e = *mrCells[c].mpElement;
            Load(c, s.mX);
            std::vector<Vec3> straight(e.mNumNodes);
            curved_barrier_straight(e, s.mX.data(), straight.data());
            s.mB.resize(e.mNumCoefficients);
            const auto mean = [&](const Vec3* pX) {
                bernstein_coefficients(e, pX, mrCells[c].mNormal, s.mB.data(), s.mBernstein);
                return std::accumulate(s.mB.begin(), s.mB.end(), 0.0) /
                       static_cast<double>(s.mB.size());
            };
            const double j =
                std::max(std::fabs(mean(straight.data())), std::fabs(mean(s.mX.data())));
            mScale[c] = j > 0.0 ? 1.0 / j : 0.0;
            mSize[c] = std::pow(j, 1.0 / e.mDim);
            mLeast[c] = Least(c, s);
        });
    }
    double Least(std::size_t Cell, CbScratch& rS) const {
        const BernsteinElement& e = *mrCells[Cell].mpElement;
        Load(Cell, rS.mX);
        rS.mB.resize(e.mNumCoefficients);
        bernstein_coefficients(e, rS.mX.data(), mrCells[Cell].mNormal, rS.mB.data(), rS.mBernstein);
        return mScale[Cell] * *std::min_element(rS.mB.begin(), rS.mB.end());
    }

    /// Greedily, in the nodes' order.
    void Colour() {
        std::vector<std::vector<std::size_t>> used(mrCells.size());  // colours per cell
        for (std::size_t n = 0; n < mrNodes.size(); ++n) {
            std::size_t colour = 0;
            for (bool clash = true; clash;) {
                clash = false;
                for (std::size_t k = mStart[n]; k < mStart[n + 1] && !clash; ++k) {
                    const auto& u = used[mAt[k][0]];
                    clash = std::find(u.begin(), u.end(), colour) != u.end();
                }
                colour += clash ? 1 : 0;
            }
            for (std::size_t k = mStart[n]; k < mStart[n + 1]; ++k)
                used[mAt[k][0]].push_back(colour);
            if (colour >= mColours.size())
                mColours.resize(colour + 1);
            mColours[colour].push_back(n);
        }
    }

    /// The least coefficient of all, and how many cells are short of the target.
    std::pair<double, std::size_t> Standing() const {
        double least = std::numeric_limits<double>::infinity();
        std::size_t count = 0;
        for (std::size_t c = 0; c < mLeast.size(); ++c)
            if (mScale[c] > 0.0) {
                least = std::min(least, mLeast[c]);
                count += mLeast[c] < mrOptions.mTarget ? 1U : 0U;
            }
        return {least, count};
    }

    /// Mark the nodes near a cell short of the target; false when none is.
    bool Mark() {
        std::vector<std::uint8_t> cell(mrCells.size(), 0);
        bool any = false;
        for (std::size_t c = 0; c < cell.size(); ++c) {
            cell[c] = mLeast[c] < mrOptions.mTarget && mScale[c] > 0.0 ? 1 : 0;
            any = any || cell[c];
        }
        mActive.assign(mrNodes.size(), 0);
        for (std::int64_t r = 0; any && r <= mrOptions.mRings; ++r) {
            for (std::size_t n = 0; n < mrNodes.size(); ++n)
                for (std::size_t k = mStart[n]; k < mStart[n + 1]; ++k)
                    if (cell[mAt[k][0]])
                        mActive[n] = 1;
            if (r < mrOptions.mRings)
                for (std::size_t n = 0; n < mrNodes.size(); ++n)
                    for (std::size_t k = mStart[n]; mActive[n] && k < mStart[n + 1]; ++k)
                        cell[mAt[k][0]] = 1;
        }
        return any;
    }

    std::pair<std::int64_t, double> Sweep(bool Late) {
        std::vector<double> moved(mrNodes.size(), 0.0);
        for (const auto& colour : mColours)
            For(colour.size(), [&](std::size_t i) {
                const std::size_t n = colour[i];
                if (mActive[n] && (Late || !mrNodes[n].mLate))
                    moved[n] = Visit(n);
            });
        For(mrCells.size(), [&](std::size_t c) { mLeast[c] = Least(c, cb_scratch()); });
        std::int64_t count = 0;
        double largest = 0.0;
        for (const double m : moved) {
            count += m > 0.0 ? 1 : 0;
            largest = std::max(largest, m);
        }
        return {count, largest};
    }

    /// The cost at the coefficients in rS, moved by D along the axes.
    static double Cost(const CbScratch& rS, const std::array<double, 3>& rD) {
        double sum = 0.0;
        for (std::size_t k = 0; k < rS.mBeta.size(); ++k) {
            const double b = rS.mBeta[k] + rS.mGrad[k][0] * rD[0] + rS.mGrad[k][1] * rD[1] +
                             rS.mGrad[k][2] * rD[2];
            const double over = b - rS.mFloor[k];
            if (!(over > 0.0))
                return std::numeric_limits<double>::infinity();
            sum += rS.mWeight[k] * (0.5 * (b - 1.0) * (b - 1.0) - std::log(over));
        }
        return sum;
    }

    /// The coefficients of the cells around node N at its present place and how
    /// they change along the axes. With Floors, set the barriers too.
    void Gather(std::size_t N, const std::array<Vec3, 3>& rAxes, int NumAxes, bool Floors,
                CbScratch& rS) const {
        rS.mBeta.clear();
        rS.mGrad.clear();
        rS.mWeight.clear();
        if (Floors)
            rS.mFloor.clear();
        for (std::size_t k = mStart[N]; k < mStart[N + 1]; ++k) {
            const auto [cell, local] = mAt[k];
            if (!(mScale[cell] > 0.0))
                continue;
            const BernsteinElement& e = *mrCells[cell].mpElement;
            const std::size_t nc = e.mNumCoefficients;
            Load(cell, rS.mX);
            rS.mB.resize(nc);
            rS.mSlope.resize(nc);
            bernstein_coefficients_and_slope(e, rS.mX.data(), mrCells[cell].mNormal, local,
                                             rS.mB.data(), rS.mSlope.data(), rS.mBernstein);
            double least = std::numeric_limits<double>::infinity();
            for (std::size_t i = 0; i < nc; ++i) {
                const double b = mScale[cell] * rS.mB[i];
                least = std::min(least, b);
                rS.mBeta.push_back(b);
                std::array<double, 3> g{0.0, 0.0, 0.0};
                for (int a = 0; a < NumAxes; ++a)
                    g[static_cast<std::size_t>(a)] =
                        mScale[cell] * vec3_dot(rS.mSlope[i], rAxes[static_cast<std::size_t>(a)]);
                rS.mGrad.push_back(g);
            }
            rS.mWeight.insert(rS.mWeight.end(), nc, 1.0 / static_cast<double>(nc));
            if (Floors)
                rS.mFloor.insert(rS.mFloor.end(), nc,
                                 least > 0.0 ? 0.0 : least - kCbGapPart * -least - kCbGap);
        }
    }

    /// The Newton step from the gathered state.
    static std::array<double, 3> Step(const CbScratch& rS, int NumAxes, double Hold) {
        double g[3] = {0.0, 0.0, 0.0};
        double h[3][3] = {{Hold, 0.0, 0.0}, {0.0, Hold, 0.0}, {0.0, 0.0, Hold}};
        for (std::size_t k = 0; k < rS.mBeta.size(); ++k) {
            const double over = 1.0 / (rS.mBeta[k] - rS.mFloor[k]);
            const double first = rS.mWeight[k] * (rS.mBeta[k] - 1.0 - over);
            const double second = rS.mWeight[k] * (1.0 + over * over);
            const auto& a = rS.mGrad[k];
            for (std::size_t i = 0; i < 3; ++i) {
                g[i] += first * a[i];
                for (std::size_t j = 0; j <= i; ++j)
                    h[i][j] += second * a[i] * a[j];
            }
        }
        // Cholesky; the axes not used have only Hold on the diagonal.
        std::array<double, 3> d{0.0, 0.0, 0.0};
        double l[3][3] = {};
        for (std::size_t i = 0; i < 3; ++i)
            for (std::size_t j = 0; j <= i; ++j) {
                double v = h[i][j];
                for (std::size_t k = 0; k < j; ++k)
                    v -= l[i][k] * l[j][k];
                if (i == j) {
                    if (!(v > 0.0))
                        return d;
                    l[i][i] = std::sqrt(v);
                } else {
                    l[i][j] = v / l[j][j];
                }
            }
        for (std::size_t i = 0; i < 3; ++i) {
            double v = -g[i];
            for (std::size_t k = 0; k < i; ++k)
                v -= l[i][k] * d[k];
            d[i] = v / l[i][i];
        }
        for (std::size_t i = 3; i-- > 0;) {
            for (std::size_t k = i + 1; k < 3; ++k)
                d[i] -= l[k][i] * d[k];
            d[i] /= l[i][i];
        }
        for (int a = NumAxes; a < 3; ++a)
            d[static_cast<std::size_t>(a)] = 0.0;
        return d;
    }

    /// Improve node N; how far it went, over its cells' size.
    double Visit(std::size_t N) const {
        CbScratch& s = cb_scratch();
        double* x = mpX + 3 * mrNodes[N].mPoint;
        double size = std::numeric_limits<double>::infinity();
        for (std::size_t k = mStart[N]; k < mStart[N + 1]; ++k)
            if (mScale[mAt[k][0]] > 0.0)
                size = std::min(size, mSize[mAt[k][0]]);
        if (!std::isfinite(size))
            return 0.0;
        const Vec3 start{x[0], x[1], x[2]};
        std::array<Vec3, 3> axes{Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}, Vec3{0.0, 0.0, 1.0}};
        const bool guided = static_cast<bool>(mrMotion.mAxes);
        for (int it = 0; it < kCbNewtonSteps; ++it) {
            const int num = guided ? mrMotion.mAxes(N, axes) : 3;
            for (int a = std::max(num, 0); a < 3; ++a)
                axes[static_cast<std::size_t>(a)] = {0.0, 0.0, 0.0};
            if (num <= 0)
                break;
            Gather(N, axes, num, true, s);
            double axis = 0.0;
            for (int a = 0; a < num; ++a)
                axis = std::max(axis, vec3_norm(axes[static_cast<std::size_t>(a)]));
            const std::array<double, 3> step = Step(s, num, kCbHold * axis * axis / (size * size));
            // No further than half a cell at a time: a surface bends.
            Vec3 way{0.0, 0.0, 0.0};
            for (std::size_t a = 0; a < 3; ++a)
                way = vec3_add(way, vec3_scale(axes[a], step[a]));
            const double length = vec3_norm(way);
            const double before = Cost(s, {0.0, 0.0, 0.0});
            double part = guided && length > 0.5 * size ? 0.5 * size / length : 1.0;
            for (std::size_t k = 0; k < s.mBeta.size(); ++k) {
                const double fall =
                    -(s.mGrad[k][0] * step[0] + s.mGrad[k][1] * step[1] + s.mGrad[k][2] * step[2]);
                if (fall > 0.0)
                    part = std::min(part, 0.9 * (s.mBeta[k] - s.mFloor[k]) / fall);
            }
            bool kept = false;
            double went = 0.0;
            const Vec3 from{x[0], x[1], x[2]};
            for (int h = 0; h < kCbHalvings && !kept; ++h) {
                if (h > 0)
                    part *= 0.5;
                const std::array<double, 3> d{part * step[0], part * step[1], part * step[2]};
                Vec3 to = from;
                if (guided)
                    to = mrMotion.mPlace(N, d);
                else
                    to = vec3_add(from, d);
                if (!guided) {
                    kept = Cost(s, d) < before;
                } else {
                    // The surface bends: judge the cost where the node lands.
                    std::copy(to.begin(), to.end(), x);
                    CbScratch probe;
                    Gather(N, axes, num, false, probe);
                    probe.mFloor = s.mFloor;
                    kept = Cost(probe, {0.0, 0.0, 0.0}) < before;
                    std::copy(from.begin(), from.end(), x);
                }
                if (kept) {
                    std::copy(to.begin(), to.end(), x);
                    if (guided)
                        mrMotion.mKeep(N, d);
                    went = vec3_norm(vec3_sub(to, from));
                }
            }
            if (!kept || went < 0.1 * kCbSettled * size)
                break;
        }
        return vec3_norm(vec3_sub(Vec3{x[0], x[1], x[2]}, start)) / size;
    }
};

}  // namespace

void curved_barrier_straight(const BernsteinElement& rE, const Vec3* pX, Vec3* pOut) {
    for (std::size_t i = 0; i < rE.mNumNodes; ++i) {
        pOut[i] = {0.0, 0.0, 0.0};
        for (std::size_t c = 0; c < rE.mNumCorners; ++c)
            pOut[i] = vec3_add(pOut[i], vec3_scale(pX[c], rE.Weight(i, c)));
    }
}

BarrierReport curved_barrier_untangle(const std::vector<BarrierCell>& rCells,
                                      const std::vector<std::int64_t>& rConn, double* pX,
                                      const std::vector<BarrierNode>& rNodes,
                                      const BarrierMotion& rMotion,
                                      const BarrierOptions& rOptions) {
    if (rCells.empty() || rNodes.empty())
        return {};
    return CbSolver(rCells, rConn, pX, rNodes, rMotion, rOptions).Run();
}

}  // namespace meshioplusplus::detail
