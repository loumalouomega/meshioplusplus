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
// Fill a sweepable solid between two matching caps (roadmap 16.3). See
// operations/sweep_hex.hpp.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/subset.hpp"
#include "meshioplusplus/detail/surface_distance.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/registration.hpp"
#include "meshioplusplus/operations/sweep_hex.hpp"
#include "meshioplusplus/operations/untangle.hpp"
#include "meshioplusplus/region.hpp"

// Project includes (private, not installed)
#include "../detail/cell_region_mask.hpp"
#include "../detail/edge_use_table.hpp"
#include "../detail/layer_sweep.hpp"
#include "../detail/mesh_edit.hpp"
#include "../detail/sparse_solve.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

using detail::Vec3;
using ShEdges = detail::EdgeUseTable<std::int64_t>;

[[noreturn]] void sh_fail(const std::string& rWhat) {
    throw std::invalid_argument("meshio++: sweep_hex: " + rWhat);
}

/// A triangle or quad of the skin.
struct ShCell {
    std::array<std::int64_t, 4> mNodes{};
    std::size_t mSize = 0;
    std::int64_t mGlobal = 0;
    std::size_t mBlock = 0;

    int Place(std::int64_t P) const {
        for (std::size_t i = 0; i < mSize; ++i)
            if (mNodes[i] == P)
                return static_cast<int>(i);
        return -1;
    }
    std::int64_t Next(std::size_t I) const { return mNodes[(I + 1) % mSize]; }
    std::int64_t Prev(std::size_t I) const { return mNodes[(I + mSize - 1) % mSize]; }
    void Reverse() { std::reverse(mNodes.begin() + 1, mNodes.begin() + mSize); }
};

std::string sh_edge_name(std::int64_t A, std::int64_t B) {
    return "the edge between points " + std::to_string(A) + " and " + std::to_string(B);
}

struct ShSkin {
    std::vector<Vec3> mX;
    std::vector<ShCell> mSource, mTarget, mWall;
    std::int64_t mNumIgnored = 0;
};

ShSkin sh_gather(const Mesh& rMesh, const SweepHexOptions& rOptions) {
    ShSkin skin;
    const std::vector<double> x = detail::mesh_edit_points(rMesh);
    skin.mX.resize(rMesh.NumPoints());
    for (std::size_t p = 0; p < skin.mX.size(); ++p)
        skin.mX[p] = {x[3 * p], x[3 * p + 1], x[3 * p + 2]};
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    const auto total = static_cast<std::size_t>(bases.back());
    const char* prefix = "meshio++: sweep_hex: ";
    if (rOptions.mSourceRegion.empty())
        sh_fail("the source region needs a name");
    const auto source = detail::cell_region_mask(rMesh, rOptions.mSourceRegion, total, prefix);
    const auto target =
        rOptions.mTargetRegion.empty()
            ? std::vector<std::uint8_t>(total, 0)
            : detail::cell_region_mask(rMesh, rOptions.mTargetRegion, total, prefix);
    const auto wall = detail::cell_region_mask(rMesh, rOptions.mWallRegion, total, prefix);
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cells = rMesh.Cells(b);
        const CellType type = cell_type_from_name(cells.Type());
        const int dim = cells.IsRagged() ? 2 : cell_type_dimension(type);
        if (dim < 2)
            continue;
        if (cells.IsRagged() || (type != CellType::Triangle && type != CellType::Quad))
            sh_fail("cells of type " + std::string(cells.Type()) +
                    " are not a skin of triangles and quads");
        const detail::Int64View conn(cells.Conn());
        const std::size_t n = cells.NodesPerCell();
        for (std::size_t c = 0; c < cells.NumCells(); ++c) {
            ShCell cell;
            cell.mSize = n;
            cell.mGlobal = bases[b] + static_cast<std::int64_t>(c);
            cell.mBlock = b;
            for (std::size_t i = 0; i < n; ++i) {
                cell.mNodes[i] = conn[n * c + i];
                if (cell.mNodes[i] < 0 ||
                    static_cast<std::size_t>(cell.mNodes[i]) >= skin.mX.size())
                    sh_fail("a cell names a point the mesh does not have");
            }
            const auto g = static_cast<std::size_t>(cell.mGlobal);
            if (source[g] && target[g])
                sh_fail("cell " + std::to_string(g) + " is in the source and the target");
            if (source[g])
                skin.mSource.push_back(cell);
            else if (target[g])
                skin.mTarget.push_back(cell);
            else if (wall[g])
                skin.mWall.push_back(cell);
            else
                ++skin.mNumIgnored;
        }
    }
    if (skin.mSource.empty())
        sh_fail("the source region '" + rOptions.mSourceRegion + "' has no cells");
    if (!rOptions.mTargetRegion.empty() && skin.mTarget.empty())
        sh_fail("the target region '" + rOptions.mTargetRegion + "' has no cells");
    if (skin.mWall.empty())
        sh_fail("the skin has no wall between the source and the target");
    return skin;
}

ShEdges sh_edges(const std::vector<ShCell>& rCells) {
    ShEdges edges;
    edges.Reserve(4 * rCells.size());
    for (std::size_t c = 0; c < rCells.size(); ++c)
        for (std::size_t i = 0; i < rCells[c].mSize; ++i)
            edges.Add(rCells[c].mNodes[i], rCells[c].Next(i), static_cast<std::int64_t>(c));
    edges.Build();
    return edges;
}

/// The rim of a cap: its edges used once, and how many loops they make.
struct ShRim {
    std::vector<std::array<std::int64_t, 2>> mEdges;
    std::vector<std::int64_t> mNodes;  ///< ascending
    std::int64_t mNumLoops = 0;
};

ShRim sh_rim(const ShEdges& rEdges, const std::string& rCap) {
    ShRim rim;
    std::vector<std::array<std::int64_t, 2>> arms;
    for (std::size_t e = 0; e < rEdges.NumEdges(); ++e) {
        if (rEdges.Count(e) > 2)
            sh_fail("the " + rCap + " meets itself along " +
                    sh_edge_name(rEdges.Lo(e), rEdges.Hi(e)));
        if (rEdges.Count(e) != 1)
            continue;
        rim.mEdges.push_back({rEdges.Lo(e), rEdges.Hi(e)});
        arms.push_back({rEdges.Lo(e), rEdges.Hi(e)});
        arms.push_back({rEdges.Hi(e), rEdges.Lo(e)});
    }
    if (rim.mEdges.empty())
        sh_fail("the " + rCap + " is closed: it has no rim to sweep from");
    std::sort(arms.begin(), arms.end());
    for (std::size_t i = 0; i < arms.size(); i += 2) {
        if (arms[i + 1][0] != arms[i][0] || (i + 2 < arms.size() && arms[i + 2][0] == arms[i][0]))
            sh_fail("the rim of the " + rCap + " meets itself at point " +
                    std::to_string(arms[i][0]));
        rim.mNodes.push_back(arms[i][0]);
    }
    std::vector<std::uint8_t> seen(rim.mNodes.size(), 0);
    for (std::size_t s = 0; s < seen.size(); ++s) {
        if (seen[s])
            continue;
        ++rim.mNumLoops;
        std::int64_t at = rim.mNodes[s];
        for (;;) {
            const auto i = static_cast<std::size_t>(
                std::lower_bound(rim.mNodes.begin(), rim.mNodes.end(), at) - rim.mNodes.begin());
            seen[i] = 1;
            std::int64_t next = -1;
            for (const std::size_t k : {2 * i, 2 * i + 1}) {
                const auto j = static_cast<std::size_t>(
                    std::lower_bound(rim.mNodes.begin(), rim.mNodes.end(), arms[k][1]) -
                    rim.mNodes.begin());
                if (!seen[j]) {
                    next = arms[k][1];
                    break;
                }
            }
            if (next < 0)
                break;
            at = next;
        }
    }
    return rim;
}

/// The wall, layer by layer.
struct ShWall {
    /// Per level, the point above each rim point (in the rim's order).
    std::vector<std::vector<std::int64_t>> mLevels;
    /// Per wall cell, the rim edge below it and its layer (0 the first).
    std::vector<std::array<std::int64_t, 2>> mOf;
};

ShWall sh_walk(const ShSkin& rSkin, const ShRim& rRim) {
    const ShEdges edges = sh_edges(rSkin.mWall);
    ShWall wall;
    wall.mOf.assign(rSkin.mWall.size(), {-1, -1});
    wall.mLevels.push_back(rRim.mNodes);
    const auto index = [&](std::int64_t P) {
        return static_cast<std::size_t>(
            std::lower_bound(rRim.mNodes.begin(), rRim.mNodes.end(), P) - rRim.mNodes.begin());
    };
    std::vector<std::array<std::size_t, 2>> ends;
    ends.reserve(rRim.mEdges.size());
    for (const auto& e : rRim.mEdges)
        ends.push_back({index(e[0]), index(e[1])});
    for (;;) {
        const std::vector<std::int64_t>& now = wall.mLevels.back();
        std::vector<std::int64_t> next(now.size(), -1);
        const auto layer = static_cast<std::int64_t>(wall.mLevels.size()) - 1;
        std::size_t stopped = 0;
        std::size_t stop = 0;
        for (std::size_t e = 0; e < ends.size(); ++e) {
            const std::int64_t a = now[ends[e][0]];
            const std::int64_t b = now[ends[e][1]];
            const std::size_t at = edges.Find(a, b);
            std::int64_t cell = -1;
            for (std::size_t k = 0; at != ShEdges::kNone && k < edges.Count(at); ++k) {
                const std::int64_t c = edges.At(at, k).mFace;
                if (wall.mOf[static_cast<std::size_t>(c)][0] >= 0)
                    continue;
                if (cell >= 0)
                    sh_fail("two wall faces go on from " + sh_edge_name(a, b));
                cell = c;
            }
            if (cell < 0) {
                stop = stopped++ == 0 ? e : stop;
                continue;
            }
            const ShCell& q = rSkin.mWall[static_cast<std::size_t>(cell)];
            if (q.mSize != 4)
                sh_fail("wall cell " + std::to_string(q.mGlobal) + ", at " + sh_edge_name(a, b) +
                        ", is a triangle; the wall must be layers of quads");
            wall.mOf[static_cast<std::size_t>(cell)] = {static_cast<std::int64_t>(e), layer};
            const auto i = static_cast<std::size_t>(q.Place(a));
            const bool forward = q.Next(i) == b;
            const std::int64_t above_a = forward ? q.Prev(i) : q.Next(i);
            const std::int64_t above_b = q.mNodes[(i + 2) % 4];
            for (const auto& [slot, above] :
                 {std::pair{ends[e][0], above_a}, std::pair{ends[e][1], above_b}}) {
                if (next[slot] >= 0 && next[slot] != above)
                    sh_fail("the wall's layers do not meet at point " + std::to_string(now[slot]) +
                            " (layer " + std::to_string(layer + 1) +
                            "): its quads go on to points " + std::to_string(next[slot]) + " and " +
                            std::to_string(above));
                next[slot] = above;
            }
        }
        if (stopped == ends.size())
            break;
        if (stopped > 0)
            sh_fail("the wall ends after " + std::to_string(layer) + " layer(s) at " +
                    sh_edge_name(now[ends[stop][0]], now[ends[stop][1]]) +
                    " and goes on elsewhere; every part of it needs as many layers");
        std::vector<std::int64_t> sorted(next);
        std::sort(sorted.begin(), sorted.end());
        const auto twice = std::adjacent_find(sorted.begin(), sorted.end());
        if (twice != sorted.end())
            sh_fail("two rim points reach point " + std::to_string(*twice) + " of the wall");
        wall.mLevels.push_back(std::move(next));
    }
    if (wall.mLevels.size() < 2)
        sh_fail("no wall quad stands on the source's rim");
    for (std::size_t c = 0; c < wall.mOf.size(); ++c)
        if (wall.mOf[c][0] < 0)
            sh_fail("cell " + std::to_string(rSkin.mWall[c].mGlobal) +
                    " is not part of the wall's layers from the source");
    return wall;
}

/// The target's cells matched to the source's.
struct ShMatch {
    bool mFound = false;
    std::vector<std::int64_t> mCell;   ///< per source cell, the target's
    std::vector<std::int64_t> mPoint;  ///< per point, the target point, or -1
};

ShMatch sh_match(const ShSkin& rSkin, const ShEdges& rSourceEdges, const ShEdges& rTargetEdges,
                 const ShRim& rRim, const std::vector<std::int64_t>& rTop) {
    ShMatch m;
    if (rSkin.mSource.size() != rSkin.mTarget.size())
        return m;
    m.mCell.assign(rSkin.mSource.size(), -1);
    m.mPoint.assign(rSkin.mX.size(), -1);
    std::vector<std::uint8_t> used(rSkin.mTarget.size(), 0);
    std::vector<std::uint8_t> hit(rSkin.mX.size(), 0);
    for (std::size_t i = 0; i < rTop.size(); ++i) {
        m.mPoint[static_cast<std::size_t>(rRim.mNodes[i])] = rTop[i];
        hit[static_cast<std::size_t>(rTop[i])] = 1;
    }
    const auto image = [&](std::int64_t P) { return m.mPoint[static_cast<std::size_t>(P)]; };
    std::vector<std::array<std::int64_t, 2>> open(rRim.mEdges);
    for (std::size_t o = 0; o < open.size(); ++o) {
        const auto [a, b] = open[o];
        const std::size_t es = rSourceEdges.Find(a, b);
        const std::size_t et = rTargetEdges.Find(image(a), image(b));
        if (et == ShEdges::kNone || rSourceEdges.Count(es) != rTargetEdges.Count(et))
            return m;
        std::int64_t s = -1;
        std::int64_t t = -1;
        for (std::size_t k = 0; k < rSourceEdges.Count(es); ++k)
            if (m.mCell[static_cast<std::size_t>(rSourceEdges.At(es, k).mFace)] < 0)
                s = rSourceEdges.At(es, k).mFace;
        for (std::size_t k = 0; k < rTargetEdges.Count(et); ++k)
            if (!used[static_cast<std::size_t>(rTargetEdges.At(et, k).mFace)])
                t = rTargetEdges.At(et, k).mFace;
        if ((s < 0) != (t < 0))
            return m;
        if (s < 0)
            continue;
        const ShCell& sc = rSkin.mSource[static_cast<std::size_t>(s)];
        const ShCell& tc = rSkin.mTarget[static_cast<std::size_t>(t)];
        if (sc.mSize != tc.mSize)
            return m;
        // Walk both from a to b and on.
        const std::size_t n = sc.mSize;
        const auto i = static_cast<std::size_t>(sc.Place(a));
        const auto j = static_cast<std::size_t>(tc.Place(image(a)));
        const std::size_t is = sc.Next(i) == b ? 1 : n - 1;
        const std::size_t jt = tc.Next(j) == image(b) ? 1 : n - 1;
        for (std::size_t k = 0; k < n; ++k) {
            const std::int64_t p = sc.mNodes[(i + k * is) % n];
            const std::int64_t q = tc.mNodes[(j + k * jt) % n];
            std::int64_t& to = m.mPoint[static_cast<std::size_t>(p)];
            if (to < 0 && !hit[static_cast<std::size_t>(q)]) {
                to = q;
                hit[static_cast<std::size_t>(q)] = 1;
            }
            if (to != q)
                return m;
        }
        m.mCell[static_cast<std::size_t>(s)] = t;
        used[static_cast<std::size_t>(t)] = 1;
        for (std::size_t k = 0; k < n; ++k)
            open.push_back({sc.mNodes[k], sc.Next(k)});
    }
    m.mFound = std::all_of(used.begin(), used.end(), [](std::uint8_t U) { return U != 0; });
    return m;
}

/// The mean-value averages of a cap's inner points on its rim: solve for the
/// inner points of a layer given its rim.
class ShAverages {
public:
    /// rInner and rRim index points into rX through rImage (identity for the
    /// source, the matched points for the target).
    ShAverages(const std::vector<ShCell>& rCells, const std::vector<Vec3>& rX,
               const std::vector<std::int64_t>& rSlot, std::size_t NumInner)
        : mNumInner(NumInner) {
        std::vector<double> turn(NumInner, 0.0);
        std::vector<detail::SparseTriplet> raw;
        for (const ShCell& c : rCells)
            for (std::size_t i = 0; i < c.mSize; ++i) {
                const std::int64_t row = rSlot[static_cast<std::size_t>(c.mNodes[i])];
                if (row < 0 || static_cast<std::size_t>(row) >= NumInner)
                    continue;
                const Vec3& x = rX[static_cast<std::size_t>(c.mNodes[i])];
                const Vec3 a = detail::vec3_sub(rX[static_cast<std::size_t>(c.Next(i))], x);
                const Vec3 b = detail::vec3_sub(rX[static_cast<std::size_t>(c.Prev(i))], x);
                turn[static_cast<std::size_t>(row)] += Angle(a, b);
            }
        // Angles as on a flat disk: summing to a full turn.
        for (const ShCell& c : rCells)
            for (std::size_t i = 0; i < c.mSize; ++i) {
                const std::int64_t row = rSlot[static_cast<std::size_t>(c.mNodes[i])];
                if (row < 0 || static_cast<std::size_t>(row) >= NumInner)
                    continue;
                const auto r = static_cast<std::size_t>(row);
                const Vec3& x = rX[static_cast<std::size_t>(c.mNodes[i])];
                const Vec3 a = detail::vec3_sub(rX[static_cast<std::size_t>(c.Next(i))], x);
                const Vec3 b = detail::vec3_sub(rX[static_cast<std::size_t>(c.Prev(i))], x);
                const double angle = std::min(Angle(a, b) * 2.0 * std::numbers::pi / turn[r],
                                              0.95 * std::numbers::pi);
                const double t = std::tan(0.5 * angle);
                raw.push_back({r, Column(rSlot, c.Next(i)), t / detail::vec3_norm(a)});
                raw.push_back({r, Column(rSlot, c.Prev(i)), t / detail::vec3_norm(b)});
            }
        std::vector<double> sum(NumInner, 0.0);
        for (const auto& e : raw)
            sum[e.mRow] += e.mValue;
        std::vector<detail::SparseTriplet> inner;
        for (std::size_t r = 0; r < NumInner; ++r)
            inner.push_back({r, r, 1.0});
        for (const auto& e : raw) {
            const double w = e.mValue / sum[e.mRow];
            if (e.mCol < NumInner)
                inner.push_back({e.mRow, e.mCol, -w});
            else
                mRim.push_back({e.mRow, e.mCol - NumInner, w});
        }
        mMatrix = detail::csr_from_triplets(NumInner, NumInner, std::move(inner));
    }

    /// The inner points' values for the rim's rRim, from the guess in rInner.
    bool Solve(const std::vector<double>& rRim, std::vector<double>& rInner) const {
        std::vector<double> b(mNumInner, 0.0);
        for (const auto& e : mRim)
            b[e.mRow] += e.mValue * rRim[e.mCol];
        const auto report =
            detail::csr_bicgstab(mMatrix, b.data(), rInner.data(), 1e-13, 10 * mNumInner + 100);
        return report.mConverged || report.mRelativeResidual < 1e-8;
    }

private:
    std::size_t mNumInner;
    detail::SparseCsr mMatrix;
    std::vector<detail::SparseTriplet> mRim;

    static double Angle(const Vec3& rA, const Vec3& rB) {
        return std::atan2(detail::vec3_norm(detail::vec3_cross(rA, rB)), detail::vec3_dot(rA, rB));
    }
    static std::size_t Column(const std::vector<std::int64_t>& rSlot, std::int64_t P) {
        return static_cast<std::size_t>(rSlot[static_cast<std::size_t>(P)]);
    }
};

/// The turn and scale taking one rim to another.
struct ShTurn {
    std::array<double, 16> mMatrix{};
    double mScale = 1.0;

    Vec3 operator()(const Vec3& rV) const {
        Vec3 out{};
        for (std::size_t i = 0; i < 3; ++i)
            for (std::size_t j = 0; j < 3; ++j)
                out[i] += mScale * mMatrix[4 * i + j] * rV[j];
        return out;
    }
};

ShTurn sh_turn(const std::vector<Vec3>& rFrom, const std::vector<Vec3>& rTo) {
    const auto spread = [](const std::vector<Vec3>& rP) {
        Vec3 c{0.0, 0.0, 0.0};
        for (const Vec3& p : rP)
            c = detail::vec3_add(c, detail::vec3_scale(p, 1.0 / static_cast<double>(rP.size())));
        double s = 0.0;
        for (const Vec3& p : rP)
            s += detail::vec3_norm_sq(detail::vec3_sub(p, c));
        return std::sqrt(s);
    };
    ShTurn t;
    t.mMatrix = register_landmarks(rFrom, rTo).mMatrix;
    t.mScale = spread(rTo) / spread(rFrom);
    return t;
}

/// Everything about the sweep but the output mesh.
struct ShSweep {
    std::vector<std::int64_t> mInner;  ///< the source's points off its rim, ascending
    std::vector<std::int64_t> mSlot;   ///< per point, its place in mInner, then in the rim
    /// Per level (1 to the last), the inner points' places and blend.
    std::vector<std::vector<Vec3>> mX;
    std::vector<std::vector<double>> mPart;
};

std::vector<Vec3> sh_points(const std::vector<Vec3>& rX, const std::vector<std::int64_t>& rIds) {
    std::vector<Vec3> out;
    out.reserve(rIds.size());
    for (const std::int64_t i : rIds)
        out.push_back(rX[static_cast<std::size_t>(i)]);
    return out;
}

/// The inner points for a rim, and per inner point the averages of rValue.
std::vector<Vec3> sh_solve(const ShAverages& rAverages, const std::vector<Vec3>& rRim,
                           const std::vector<Vec3>& rGuess, bool& rSolved) {
    std::vector<Vec3> out(rGuess);
    std::vector<double> rim(rRim.size());
    std::vector<double> inner(rGuess.size());
    for (std::size_t d = 0; d < 3; ++d) {
        for (std::size_t i = 0; i < rim.size(); ++i)
            rim[i] = rRim[i][d];
        for (std::size_t i = 0; i < inner.size(); ++i)
            inner[i] = rGuess[i][d];
        rSolved = rAverages.Solve(rim, inner) && rSolved;
        for (std::size_t i = 0; i < inner.size(); ++i)
            out[i][d] = inner[i];
    }
    return out;
}

/// Place the inner points of every level; the last level too when the target
/// is copied, projected to its surface if there is one.
void sh_place(const Mesh& rMesh, const ShSkin& rSkin, const ShWall& rWall, const ShMatch& rMatch,
              const SweepHexOptions& rOptions, ShSweep& rSweep, SweepHexResult& rResult) {
    const std::size_t ni = rSweep.mInner.size();
    const std::size_t levels = rWall.mLevels.size();
    rSweep.mX.assign(levels, {});
    rSweep.mPart.assign(levels, std::vector<double>(ni, 0.0));
    if (ni == 0)
        return;
    bool solved = true;
    const ShAverages from(rSkin.mSource, rSkin.mX, rSweep.mSlot, ni);
    const std::vector<Vec3> first = sh_points(rSkin.mX, rSweep.mInner);
    const std::vector<Vec3> bottom = sh_points(rSkin.mX, rWall.mLevels.front());
    const std::vector<Vec3> top = sh_points(rSkin.mX, rWall.mLevels.back());
    const std::vector<Vec3> flat = sh_solve(from, bottom, first, solved);
    const auto placed = [&](const std::vector<Vec3>& rRim) {
        const ShTurn turn = sh_turn(bottom, rRim);
        std::vector<Vec3> x = sh_solve(from, rRim, flat, solved);
        for (std::size_t i = 0; i < ni; ++i)
            x[i] = detail::vec3_add(x[i], turn(detail::vec3_sub(first[i], flat[i])));
        return x;
    };
    std::vector<Vec3> last;
    std::vector<ShCell> target = rSkin.mSource;
    std::vector<Vec3> target_x = rSkin.mX;  // the target's points at the source's ids
    if (rMatch.mFound) {
        for (const std::int64_t p : rSweep.mInner)
            last.push_back(
                rSkin.mX[static_cast<std::size_t>(rMatch.mPoint[static_cast<std::size_t>(p)])]);
    } else {
        last = placed(top);
        if (!rSkin.mTarget.empty()) {
            const detail::TriangleSoup soup =
                detail::build_triangle_soup(rMesh, rOptions.mTargetRegion);
            const detail::DistanceQuery query = detail::build_distance_query(soup, {});
            const auto hits = detail::query_closest_points(query, last);
            for (std::size_t i = 0; i < ni; ++i)
                last[i] = hits[i].mPoint;
        }
    }
    for (std::size_t i = 0; i < ni; ++i)
        target_x[static_cast<std::size_t>(rSweep.mInner[i])] = last[i];
    for (std::size_t i = 0; i < top.size(); ++i)
        target_x[static_cast<std::size_t>(rWall.mLevels.front()[i])] = top[i];
    const ShAverages to(target, target_x, rSweep.mSlot, ni);
    const std::vector<Vec3> flat_top = sh_solve(to, top, last, solved);

    // How far along the wall each rim point is at each level.
    std::vector<std::vector<double>> along(levels, std::vector<double>(top.size(), 0.0));
    for (std::size_t l = 1; l < levels; ++l)
        for (std::size_t i = 0; i < top.size(); ++i)
            along[l][i] =
                along[l - 1][i] + detail::vec3_norm(detail::vec3_sub(
                                      rSkin.mX[static_cast<std::size_t>(rWall.mLevels[l][i])],
                                      rSkin.mX[static_cast<std::size_t>(rWall.mLevels[l - 1][i])]));
    for (std::size_t l = 1; l + 1 < levels; ++l) {
        const std::vector<Vec3> rim = sh_points(rSkin.mX, rWall.mLevels[l]);
        std::vector<double> part(top.size());
        for (std::size_t i = 0; i < top.size(); ++i)
            part[i] = along[levels - 1][i] > 0.0 ? along[l][i] / along[levels - 1][i] : 0.0;
        std::vector<double>& t = rSweep.mPart[l];
        t.assign(ni, static_cast<double>(l) / static_cast<double>(levels - 1));
        solved = from.Solve(part, t) && solved;
        std::vector<Vec3> x = placed(rim);
        const ShTurn turn = sh_turn(top, rim);
        const std::vector<Vec3> back = sh_solve(to, rim, x, solved);
        for (std::size_t i = 0; i < ni; ++i) {
            const Vec3 b = detail::vec3_add(back[i], turn(detail::vec3_sub(last[i], flat_top[i])));
            x[i] =
                detail::vec3_add(detail::vec3_scale(x[i], 1.0 - t[i]), detail::vec3_scale(b, t[i]));
        }
        rSweep.mX[l] = std::move(x);
    }
    rSweep.mX[levels - 1] = std::move(last);
    rSweep.mPart[levels - 1].assign(ni, 1.0);
    if (!solved)
        rResult.mWarnings.emplace_back("the averages of the inner points did not converge fully");
}

/// Turn the source's cells so their normals point into the sweep.
void sh_orient(const ShSkin& rSkin, const ShEdges& rEdges, const std::vector<Vec3>& rNext,
               std::vector<ShCell>& rCells) {
    std::vector<std::uint8_t> seen(rCells.size(), 0);
    std::vector<std::size_t> patch;
    for (std::size_t s = 0; s < rCells.size(); ++s) {
        if (seen[s])
            continue;
        patch.assign(1, s);
        seen[s] = 1;
        double sense = 0.0;
        for (std::size_t i = 0; i < patch.size(); ++i) {
            const ShCell& c = rCells[patch[i]];
            const auto p = [&](std::size_t K) {
                return rSkin.mX[static_cast<std::size_t>(c.mNodes[K])];
            };
            const Vec3 n = detail::vec3_cross(detail::vec3_sub(p(2), p(0)),
                                              detail::vec3_sub(p(c.mSize - 1), p(1)));
            const Vec3 area = c.mSize == 4 ? n
                                           : detail::vec3_cross(detail::vec3_sub(p(1), p(0)),
                                                                detail::vec3_sub(p(2), p(0)));
            for (std::size_t k = 0; k < c.mSize; ++k)
                sense += detail::vec3_dot(
                    area, detail::vec3_sub(rNext[static_cast<std::size_t>(c.mNodes[k])], p(k)));
            for (std::size_t k = 0; k < c.mSize; ++k) {
                const std::size_t e = rEdges.Find(c.mNodes[k], c.Next(k));
                for (std::size_t u = 0; u < rEdges.Count(e); ++u) {
                    const auto o = static_cast<std::size_t>(rEdges.At(e, u).mFace);
                    if (seen[o])
                        continue;
                    seen[o] = 1;
                    ShCell& other = rCells[o];
                    if (other.Next(static_cast<std::size_t>(other.Place(c.mNodes[k]))) == c.Next(k))
                        other.Reverse();  // walks the edge the same way
                    patch.push_back(o);
                }
            }
        }
        if (sense < 0.0)
            for (const std::size_t c : patch)
                rCells[c].Reverse();
    }
}

/// The least scaled Jacobian of the solids, and how many are not positive.
void sh_quality(const Mesh& rMesh, double& rLeast, std::int64_t& rInverted) {
    const std::vector<double> x = detail::mesh_edit_points(rMesh);
    rLeast = 1.0;
    rInverted = 0;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cells = rMesh.Cells(b);
        const std::size_t n = cells.NodesPerCell();
        if (n != 6 && n != 8)
            continue;
        const detail::Int64View conn(cells.Conn());
        for (std::size_t c = 0; c < cells.NumCells(); ++c) {
            detail::LayerSweepCell cell;
            for (std::size_t i = 0; i < n; ++i)
                cell.mNodes[i] = conn[n * c + i];
            const double q =
                detail::layer_cell_scaled_jacobian(x.data(), cell, static_cast<int>(n));
            rLeast = std::min(rLeast, q);
            rInverted += q > 0.0 ? 0 : 1;
        }
    }
}

/// The skin's regions on the solids.
void sh_regions(const Mesh& rMesh, const ShSkin& rSkin, const ShWall& rWall, const ShMatch& rMatch,
                const SweepHexOptions& rOptions, const std::vector<ShCell>& rCells,
                const ShEdges& rSourceEdges, const ShRim& rRim,
                const std::vector<std::vector<std::int64_t>>& rSolid, Mesh& rOut,
                SweepHexResult& rResult) {
    const auto total = static_cast<std::size_t>(detail::total_cells(detail::block_bases(rMesh)));
    const std::size_t layers = rSolid.size();
    // Per skin cell: the solid face it is, and the source cell it is.
    std::vector<std::array<std::int64_t, 2>> side(total, {-1, -1});
    std::vector<std::int64_t> source_of(total, -1);
    const auto solid = [&](std::size_t C) {
        return rCells[C].mSize == 4 ? CellType::Hexahedron : CellType::Wedge;
    };
    const auto cap = [&](std::size_t C, bool Top) {
        std::vector<int> corners;
        for (std::size_t i = 0; i < rCells[C].mSize; ++i)
            corners.push_back(static_cast<int>(i + (Top ? rCells[C].mSize : 0)));
        return detail::mesh_edit_local_facet(solid(C), corners);
    };
    for (std::size_t c = 0; c < rCells.size(); ++c) {
        const auto g = static_cast<std::size_t>(rCells[c].mGlobal);
        side[g] = {rSolid[0][c], cap(c, false)};
        source_of[g] = static_cast<std::int64_t>(c);
        if (rMatch.mFound)
            side[static_cast<std::size_t>(
                rSkin.mTarget[static_cast<std::size_t>(rMatch.mCell[c])].mGlobal)] = {
                rSolid[layers - 1][c], cap(c, true)};
    }
    for (std::size_t w = 0; w < rSkin.mWall.size(); ++w) {
        const auto& edge = rRim.mEdges[static_cast<std::size_t>(rWall.mOf[w][0])];
        const auto c =
            static_cast<std::size_t>(rSourceEdges.At(rSourceEdges.Find(edge[0], edge[1]), 0).mFace);
        const ShCell& cell = rCells[c];
        const int n = static_cast<int>(cell.mSize);
        const int a = cell.Place(edge[0]);
        const int b = cell.Place(edge[1]);
        side[static_cast<std::size_t>(rSkin.mWall[w].mGlobal)] = {
            rSolid[static_cast<std::size_t>(rWall.mOf[w][1])][c],
            detail::mesh_edit_local_facet(solid(c), {a, b, a + n, b + n})};
    }
    for (std::size_t r = 0; r < rMesh.NumRegions(); ++r) {
        const Region& region = rMesh.Region(r);
        const detail::Int64View entries(region.mEntries);
        if (region.mKind == RegionKind::Side) {
            rResult.mWarnings.push_back("side region '" + region.mName +
                                        "' names edges of the skin and is dropped");
            continue;
        }
        std::vector<std::int64_t> faces;
        std::vector<std::int64_t> solids;
        std::int64_t lost = 0;
        const bool whole_target = !rMatch.mFound && region.mKind == RegionKind::Cell &&
                                  region.mName == rOptions.mTargetRegion;
        for (std::size_t e = 0; e < region.NumEntries(); ++e) {
            const std::int64_t i = entries[e];
            if (region.mKind == RegionKind::Point) {
                faces.push_back(i);
                continue;
            }
            if (i < 0 || static_cast<std::size_t>(i) >= total)
                continue;
            const auto& s = side[static_cast<std::size_t>(i)];
            if (s[0] >= 0)
                faces.insert(faces.end(), s.begin(), s.end());
            else
                ++lost;
            const std::int64_t c = source_of[static_cast<std::size_t>(i)];
            if (c >= 0 && region.mName != rOptions.mSourceRegion)
                for (std::size_t l = 0; l < layers; ++l)
                    solids.push_back(rSolid[l][static_cast<std::size_t>(c)]);
        }
        if (region.mKind == RegionKind::Point) {
            detail::mesh_edit_add_region(region, RegionKind::Point, faces, rOut);
            continue;
        }
        if (whole_target) {
            for (std::size_t c = 0; c < rCells.size(); ++c)
                faces.insert(faces.end(), {rSolid[layers - 1][c], cap(c, true)});
        } else if (lost > 0) {
            rResult.mWarnings.push_back("region '" + region.mName + "' loses " +
                                        std::to_string(lost) + " cell(s) that are not swept");
        }
        detail::mesh_edit_add_region(region, RegionKind::Side, faces, rOut);
        if (!solids.empty()) {
            std::sort(solids.begin(), solids.end());
            detail::mesh_edit_add_region(region, RegionKind::Cell, solids, rOut);
        }
    }
}

/// Blend the floating-point point data of the caps on the new points.
void sh_point_data(const Mesh& rMesh, const ShSweep& rSweep, const ShMatch& rMatch,
                   std::size_t FirstNew, Mesh& rOut) {
    if (!rMatch.mFound || rSweep.mInner.empty())
        return;
    const std::size_t ni = rSweep.mInner.size();
    for (const std::string& name : rMesh.PointDataNames()) {
        const NDArray& a = rMesh.PointData(name);
        if ((a.Dtype() != DType::Float64 && a.Dtype() != DType::Float32) || a.Shape().empty() ||
            a.Shape()[0] != rMesh.NumPoints() || a.Size() == 0)
            continue;
        const std::size_t comp = a.Size() / a.Shape()[0];
        const detail::DoubleView v(a);
        NDArray b = rOut.PointData(name);
        b.MakeOwned();
        const std::size_t levels = rSweep.mX.size();
        detail::DoubleSink sink(b, FirstNew * comp, (levels - 2) * ni * comp);
        for (std::size_t l = 1; l + 1 < levels; ++l)
            for (std::size_t i = 0; i < ni; ++i) {
                const auto s = static_cast<std::size_t>(rSweep.mInner[i]);
                const auto t = static_cast<std::size_t>(rMatch.mPoint[s]);
                const double w = rSweep.mPart[l][i];
                for (std::size_t k = 0; k < comp; ++k)
                    sink.Data()[((l - 1) * ni + i) * comp + k] =
                        (1.0 - w) * v[s * comp + k] + w * v[t * comp + k];
            }
        sink.Commit();
        rOut.AddPointData(name, std::move(b));
    }
}

}  // namespace

SweepHexResult sweep_hex(const Mesh& rSkin, const SweepHexOptions& rOptions) {
    if (rSkin.PointDim() != 3)
        sh_fail("the skin must have three coordinates per point");
    SweepHexResult result;
    const ShSkin skin = sh_gather(rSkin, rOptions);
    if (skin.mNumIgnored > 0)
        result.mWarnings.push_back(std::to_string(skin.mNumIgnored) +
                                   " surface cell(s) in none of the three regions are left out");
    const ShEdges source_edges = sh_edges(skin.mSource);
    const ShRim rim = sh_rim(source_edges, "source");
    const ShWall wall = sh_walk(skin, rim);
    const std::size_t levels = wall.mLevels.size();
    const std::size_t layers = levels - 1;
    result.mNumLayers = static_cast<std::int64_t>(layers);
    result.mNumLoops = rim.mNumLoops;
    if (rOptions.mMaxCells > 0 &&
        static_cast<std::int64_t>(skin.mSource.size()) > rOptions.mMaxCells / result.mNumLayers)
        sh_fail("the sweep would have more than " + std::to_string(rOptions.mMaxCells) + " cells");
    ShMatch match;
    if (!skin.mTarget.empty()) {
        const ShEdges target_edges = sh_edges(skin.mTarget);
        const ShRim top = sh_rim(target_edges, "target");
        std::vector<std::int64_t> reached(wall.mLevels.back());
        std::sort(reached.begin(), reached.end());
        if (reached != top.mNodes || top.mEdges.size() != rim.mEdges.size()) {
            std::vector<std::int64_t> off;
            std::set_symmetric_difference(reached.begin(), reached.end(), top.mNodes.begin(),
                                          top.mNodes.end(), std::back_inserter(off));
            sh_fail("the wall does not end on the target's rim" +
                    (off.empty() ? std::string() : ", at point " + std::to_string(off.front())));
        }
        if (!rOptions.mCopyTarget)
            match = sh_match(skin, source_edges, target_edges, rim, wall.mLevels.back());
    }
    result.mTargetCopied = !match.mFound;

    ShSweep sweep;
    sweep.mSlot.assign(skin.mX.size(), -1);
    for (const ShCell& c : skin.mSource)
        for (std::size_t i = 0; i < c.mSize; ++i)
            sweep.mSlot[static_cast<std::size_t>(c.mNodes[i])] = -2;
    for (const std::int64_t p : rim.mNodes)
        sweep.mSlot[static_cast<std::size_t>(p)] = -1;
    for (std::size_t p = 0; p < sweep.mSlot.size(); ++p)
        if (sweep.mSlot[p] == -2) {
            sweep.mSlot[p] = static_cast<std::int64_t>(sweep.mInner.size());
            sweep.mInner.push_back(static_cast<std::int64_t>(p));
        }
    const std::size_t ni = sweep.mInner.size();
    for (std::size_t i = 0; i < rim.mNodes.size(); ++i)
        sweep.mSlot[static_cast<std::size_t>(rim.mNodes[i])] = static_cast<std::int64_t>(ni + i);
    sh_place(rSkin, skin, wall, match, rOptions, sweep, result);

    // The new points: the inner ones level by level, the last level's too when
    // the target is a copy.
    const std::size_t np = skin.mX.size();
    std::vector<double> x = detail::mesh_edit_points(rSkin);
    std::vector<std::int64_t> from(np);
    for (std::size_t p = 0; p < np; ++p)
        from[p] = static_cast<std::int64_t>(p);
    const std::size_t new_levels = match.mFound ? layers - 1 : layers;
    for (std::size_t l = 1; l <= new_levels; ++l)
        for (std::size_t i = 0; i < ni; ++i) {
            x.insert(x.end(), sweep.mX[l][i].begin(), sweep.mX[l][i].end());
            from.push_back(sweep.mInner[i]);
        }
    result.mNumNewPoints = static_cast<std::int64_t>(new_levels * ni);
    const auto id = [&](std::size_t L, std::int64_t P) {
        const auto slot = static_cast<std::size_t>(sweep.mSlot[static_cast<std::size_t>(P)]);
        if (slot >= ni)
            return wall.mLevels[L][slot - ni];
        if (L == 0)
            return P;
        if (L == layers && match.mFound)
            return match.mPoint[static_cast<std::size_t>(P)];
        return static_cast<std::int64_t>(np + (L - 1) * ni + slot);
    };
    std::vector<ShCell> cells(skin.mSource);
    {
        std::vector<Vec3> next(skin.mX);
        for (const ShCell& c : cells)
            for (std::size_t i = 0; i < c.mSize; ++i) {
                const auto q = 3 * static_cast<std::size_t>(id(1, c.mNodes[i]));
                next[static_cast<std::size_t>(c.mNodes[i])] = {x[q], x[q + 1], x[q + 2]};
            }
        sh_orient(skin, source_edges, next, cells);
    }

    // The blocks: lines and vertices as they are, each block of source cells
    // swept, layer by layer.
    const std::vector<std::int64_t> bases = detail::block_bases(rSkin);
    std::vector<detail::EditBlock> blocks;
    std::vector<std::vector<std::int64_t>> solid(layers,
                                                 std::vector<std::int64_t>(cells.size(), -1));
    std::vector<std::vector<std::int32_t>> layer_of;
    std::int64_t global = 0;
    for (std::size_t b = 0; b < rSkin.NumCellBlocks(); ++b) {
        const auto view = rSkin.Cells(b);
        detail::EditBlock block;
        block.mParentBlock = b;
        layer_of.emplace_back();
        if (cell_type_dimension(cell_type_from_name(view.Type())) < 2) {
            global += static_cast<std::int64_t>(view.NumCells());
            layer_of.back().assign(view.NumCells(), 0);
            blocks.push_back(std::move(block));
            continue;
        }
        const std::size_t n = view.NodesPerCell();
        block.mVerbatim = false;
        block.mType = n == 4 ? "hexahedron" : "wedge";
        block.mNodesPerCell = 2 * n;
        for (std::size_t l = 0; l < layers; ++l)
            for (std::size_t c = 0; c < cells.size(); ++c) {
                if (cells[c].mBlock != b)
                    continue;
                for (const std::size_t up : {l, l + 1})
                    for (std::size_t i = 0; i < n; ++i)
                        block.mConn.push_back(id(up, cells[c].mNodes[i]));
                block.mParents.push_back(cells[c].mGlobal - bases[b]);
                layer_of.back().push_back(static_cast<std::int32_t>(l) + 1);
                solid[l][c] = global++;
            }
        if (block.mParents.empty()) {
            layer_of.pop_back();
            continue;
        }
        (n == 4 ? result.mNumHexahedra : result.mNumWedges) +=
            static_cast<std::int64_t>(block.mParents.size());
        blocks.push_back(std::move(block));
    }
    Mesh out = detail::mesh_edit_build(rSkin, x, from, from, blocks, nullptr, "sweep_hex");
    sh_point_data(rSkin, sweep, match, np, out);
    if (rOptions.mRecordLayers) {
        std::vector<NDArray> arrays;
        for (const auto& l : layer_of) {
            NDArray a = NDArray::Uninit(DType::Int32, {l.size()});
            std::copy(l.begin(), l.end(), a.As<std::int32_t>());
            arrays.push_back(std::move(a));
        }
        out.AddCellData(kSweepHexLayerName, std::move(arrays));
    }
    sh_regions(rSkin, skin, wall, match, rOptions, cells, source_edges, rim, solid, out, result);
    sh_quality(out, result.mMinScaledJacobian, result.mNumInvertedPlaced);
    result.mNumInverted = result.mNumInvertedPlaced;
    if (result.mNumInverted > 0 && rOptions.mUntangle) {
        UntangleResult mended = untangle(out);
        double least = 0.0;
        std::int64_t inverted = 0;
        sh_quality(mended.mMesh, least, inverted);
        if (inverted < result.mNumInverted || least > result.mMinScaledJacobian) {
            out = std::move(mended.mMesh);
            result.mMinScaledJacobian = least;
            result.mNumInverted = inverted;
        }
    }
    if (result.mNumInverted > 0)
        result.mWarnings.push_back(std::to_string(result.mNumInverted) +
                                   " cell(s) have a corner that is not positive");
    if (result.mTargetCopied && !skin.mTarget.empty()) {
        // The old target's inner points are used by nothing now.
        std::vector<std::vector<std::int64_t>> all(out.NumCellBlocks());
        for (std::size_t b = 0; b < all.size(); ++b)
            for (std::size_t c = 0; c < out.Cells(b).NumCells(); ++c)
                all[b].push_back(static_cast<std::int64_t>(c));
        out = detail::build_cell_subset(out, all, "", "", false, "sweep_hex").mMesh;
    }
    result.mMesh = std::move(out);
    for (const std::string& w : result.mWarnings)
        log::warn("sweep_hex: {}", w);
    return result;
}

}  // namespace meshioplusplus
