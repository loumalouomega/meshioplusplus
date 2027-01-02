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

// Constrained Delaunay tetrahedra of a triangle surface; see the header.

// Project includes (private, not installed)
#include "tet_plc.hpp"

// System includes
#include <algorithm>
#include <bit>
#include <cmath>
#include <iterator>
#include <limits>
#include <numeric>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>

// Project includes
#include "meshioplusplus/detail/point_triangle.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/progress.hpp"

// Project includes (private, not installed)
#include "dt3d.hpp"
#include "fem_kernels.hpp"
#include "parallel_workers.hpp"
#include "predicates.hpp"
#include "union_find.hpp"

namespace meshioplusplus::detail {

namespace {

// The corners of facet `k` of a positive cell, wound so that the facet and
// the cell's corner k are positive again.
constexpr int kPlcFacet[4][3] = {{1, 3, 2}, {0, 2, 3}, {0, 3, 1}, {0, 1, 2}};
constexpr int kPlcEdge[6][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};

// What is wrong with the surface itself: another attempt would say the same.
struct PlcInput : std::runtime_error {
    using std::runtime_error::runtime_error;
};
[[noreturn]] void plc_refuse(const std::string& rWhy) {
    throw PlcInput(rWhy);
}
[[noreturn]] void plc_fail(const std::string& rWhy) {
    throw std::runtime_error(rWhy);
}

int plc_sign(double X) {
    return X > 0.0 ? 1 : (X < 0.0 ? -1 : 0);
}

using PlcVec = std::array<Expansion, 3>;

Expansion plc_mul(const Expansion& rA, const Expansion& rB) {
    return exp_compress(exp_mul(rA, rB));
}

PlcVec plc_sub(const PlcVec& rA, const PlcVec& rB) {
    PlcVec out;
    for (std::size_t k = 0; k < 3; ++k)
        out[k] = exp_compress(exp_sub(rA[k], rB[k]));
    return out;
}

Expansion plc_det(const PlcVec& rA, const PlcVec& rB, const PlcVec& rC) {
    Expansion sum;
    for (std::size_t k = 0; k < 3; ++k) {
        const std::size_t u = (k + 1) % 3, v = (k + 2) % 3;
        const Expansion minor = exp_compress(exp_sub(plc_mul(rB[u], rC[v]), plc_mul(rB[v], rC[u])));
        sum = exp_sum(sum, plc_mul(rA[k], minor));
    }
    return exp_compress(sum);
}

// The same facet, wound the same way, from its smallest corner.
// Tells most tetrahedra that a segment does not touch from their coordinates alone: a
// plane of one of seven directions has all of it on one side and the segment on the
// other, by more than rounding can move them. The exact tests need not be asked then.
class PlcApart {
public:
    // @p Magnitude: no coordinate is larger.
    PlcApart(const Vec3& rA, const Vec3& rB, double Magnitude) {
        const Vec3 along = vec3_sub(rB, rA);
        std::size_t least = 0;
        for (std::size_t k = 1; k < 3; ++k)
            if (std::fabs(along[k]) < std::fabs(along[least]))
                least = k;
        const auto unit = [](const Vec3& rV) {
            const double length = std::sqrt(vec3_dot(rV, rV));
            return length > 0.0 ? vec3_scale(rV, 1.0 / length) : rV;
        };
        const Vec3 u = unit(vec3_cross(along, mNormals[4 + least]));
        const Vec3 v = unit(vec3_cross(along, u));
        mNormals[0] = u;
        mNormals[1] = v;
        mNormals[2] = vec3_add(u, v);
        mNormals[3] = vec3_sub(u, v);
        // No normal has a sum of coordinates over 3: more than ten times the error.
        const double error = 128.0 * std::numeric_limits<double>::epsilon() * Magnitude;
        for (std::size_t i = 0; i < mNormals.size(); ++i) {
            const double a = vec3_dot(mNormals[i], rA), b = vec3_dot(mNormals[i], rB);
            mLow[i] = std::min(a, b) - error;
            mHigh[i] = std::max(a, b) + error;
        }
    }

    bool operator()(const std::array<const Vec3*, 4>& rCorners) const {
        for (std::size_t i = 0; i < mNormals.size(); ++i) {
            const double x = vec3_dot(mNormals[i], *rCorners[0]);
            if (x >= mLow[i] && x <= mHigh[i])
                continue;
            const bool above = x > mHigh[i];
            const auto beyond = [&](const Vec3* pX) {
                const double y = vec3_dot(mNormals[i], *pX);
                return above ? y > mHigh[i] : y < mLow[i];
            };
            if (beyond(rCorners[1]) && beyond(rCorners[2]) && beyond(rCorners[3]))
                return true;
        }
        return false;
    }

private:
    std::array<Vec3, 7> mNormals{
        {{}, {}, {}, {}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};
    std::array<double, 7> mLow{}, mHigh{};
};

std::array<std::int32_t, 3> plc_turned(const std::array<std::int32_t, 3>& rT) {
    const std::size_t r = rT[0] < rT[1] ? (rT[0] < rT[2] ? 0 : 2) : (rT[1] < rT[2] ? 1 : 2);
    return {rT[r], rT[(r + 1) % 3], rT[(r + 2) % 3]};
}

// An order of the points for which the surface's own diagonals win between
// points on a circle, for as many pairs of triangles as may be: such a pair
// asks that the greatest of its four points be one the diagonal passes by. So
// the greatest point is one that is on no such diagonal, or on the fewest;
// then the pairs it is in are settled, and so on.
std::vector<std::int64_t> plc_ranks(const std::vector<Vec3>& rX,
                                    const std::vector<std::array<std::int64_t, 3>>& rTriangles) {
    const std::size_t n = rX.size();
    std::vector<std::array<std::int64_t, 4>> pairs;  // the diagonal, then the other two
    std::map<std::array<std::int64_t, 2>, std::int64_t> across;
    for (const auto& t : rTriangles)
        for (std::size_t k = 0; k < 3; ++k) {
            const std::int64_t a = t[k], b = t[(k + 1) % 3], c = t[(k + 2) % 3];
            const auto [it, fresh] =
                across.emplace(std::array<std::int64_t, 2>{std::min(a, b), std::max(a, b)}, c);
            if (fresh || it->second == c)
                continue;
            const std::int64_t d = it->second;
            const auto at = [&](std::int64_t I) { return rX[static_cast<std::size_t>(I)].data(); };
            if (orient3d(at(a), at(b), at(c), at(d)) != 0.0)
                continue;
            // On one circle when on a sphere with a point off the plane.
            const Vec3 normal = vec3_cross(
                vec3_sub(rX[static_cast<std::size_t>(b)], rX[static_cast<std::size_t>(a)]),
                vec3_sub(rX[static_cast<std::size_t>(c)], rX[static_cast<std::size_t>(a)]));
            std::size_t axis = 0;
            for (std::size_t j = 1; j < 3; ++j)
                if (std::fabs(normal[j]) > std::fabs(normal[axis]))
                    axis = j;
            Vec3 off = rX[static_cast<std::size_t>(a)];
            for (std::size_t j = 0; j < 3; ++j)
                off[axis] += std::fabs(at(b)[j] - at(a)[j]);
            if (insphere(at(a), at(b), at(c), off.data(), at(d)) == 0.0)
                pairs.push_back({a, b, c, d});
        }
    std::vector<std::int64_t> order(n);
    for (std::size_t i = 0; i < n; ++i)
        order[i] = static_cast<std::int64_t>(i);
    std::sort(order.begin(), order.end(), [&](std::int64_t A, std::int64_t B) {
        return rX[static_cast<std::size_t>(A)] < rX[static_cast<std::size_t>(B)];
    });
    std::vector<std::int64_t> place(n), rank(n);
    for (std::size_t i = 0; i < n; ++i)
        place[static_cast<std::size_t>(order[i])] = static_cast<std::int64_t>(i);
    std::vector<std::vector<std::size_t>> of(n);
    std::vector<std::int64_t> held(n, 0);  // the open pairs whose diagonal a point is on
    for (std::size_t p = 0; p < pairs.size(); ++p)
        for (std::size_t k = 0; k < 4; ++k) {
            of[static_cast<std::size_t>(pairs[p][k])].push_back(p);
            held[static_cast<std::size_t>(pairs[p][k])] += k < 2 ? 1 : 0;
        }
    std::set<std::pair<std::int64_t, std::int64_t>> next;
    for (std::size_t i = 0; i < n; ++i)
        next.emplace(held[i], place[i]);
    std::vector<std::uint8_t> open(pairs.size(), 1);
    for (std::size_t left = n; left-- > 0;) {
        const auto v =
            static_cast<std::size_t>(order[static_cast<std::size_t>(next.begin()->second)]);
        next.erase(next.begin());
        rank[v] = static_cast<std::int64_t>(left);
        held[v] = -1;
        for (const std::size_t p : of[v]) {
            if (!open[p])
                continue;
            open[p] = 0;
            for (std::size_t k = 0; k < 2; ++k) {
                const auto e = static_cast<std::size_t>(pairs[p][k]);
                if (held[e] < 0)
                    continue;
                next.erase({held[e], place[e]});
                next.emplace(--held[e], place[e]);
            }
        }
    }
    return rank;
}

}  // namespace

// --- points and predicates -------------------------------------------------------

TetPlc::Vertex TetPlc::AddVertex(const Vec3& rP, std::int64_t Input) {
    // By value: a caller may pass one of mPoints, which the push can move.
    const Vec3 at = rP;
    mPoints.push_back(at);
    mEdgePointOf.push_back(-1);
    mInputOf.push_back(Input);
    mRank.push_back(-1);
    mSerialOf.push_back(++mNumSerials);
    mVertexCell.push_back(kNone);
    mTouched.push_back(0);
    Bound(at);
    return static_cast<Vertex>(mPoints.size() - 1);
}

// With coordinates up to M, a difference is at most 2 M and `Orient`'s sums are at
// most 6 M and 7 M: its limit is under 128 ulp * 756 M^3 whatever the points.
void TetPlc::Bound(const Vec3& rP) {
    const double most = std::max({std::fabs(rP[0]), std::fabs(rP[1]), std::fabs(rP[2])});
    mMagnitude = std::max(mMagnitude, most);
    mOrientBound = std::max(
        mOrientBound, 128.0 * std::numeric_limits<double>::epsilon() * 800.0 * most * most * most);
}

void TetPlc::Place(Vertex V, const Vec3& rAt) {
    mPoints[static_cast<std::size_t>(V)] = rAt;
    Bound(rAt);
    mSerialOf[static_cast<std::size_t>(V)] = ++mNumSerials;
}

bool TetPlc::StepAside(Vertex P, const Vec3& rWay) {
    const Vec3 from = mPoints[static_cast<std::size_t>(P)];
    const std::vector<Cell> star = Star(P);
    double reach = std::numeric_limits<double>::max();
    for (const Cell c : star)
        for (const Vertex v : V(c)) {
            if (v == kInfinite)
                return false;
            const Vec3 d = vec3_sub(mPoints[static_cast<std::size_t>(v)], from);
            if (v != P)
                reach = std::min(reach, std::sqrt(vec3_dot(d, d)));
        }
    const auto at = [&](double Step) {
        Place(P, vec3_add(from, vec3_scale(rWay, Step)));
        return std::all_of(star.begin(), star.end(),
                           [&](Cell C) { return Orient(V(C)[0], V(C)[1], V(C)[2], V(C)[3]) > 0; });
    };
    double step = 0.5 * reach / std::sqrt(vec3_dot(rWay, rWay));
    for (int i = 0; i < 40; ++i) {
        for (const double way : {step, -step})
            if (at(way)) {
                ++mCounts.mPointsAside;
                return at(0.5 * way);  // not as far as there is room
            }
        step *= 0.5;
    }
    Place(P, from);
    return false;
}

TetPlc::Vertex TetPlc::AddEdgePoint(Vertex A, Vertex B, double T) {
    EdgePoint e;
    e.mA = A;
    e.mB = B;
    e.mT = T;
    Vec3 p{};
    for (std::size_t k = 0; k < 3; ++k) {
        e.mX[k] =
            exp_compress(exp_sum(exp_of(At(A)[k]), exp_scale(exp_diff(At(B)[k], At(A)[k]), T)));
        p[k] = exp_estimate(e.mX[k]);
        e.mPair.mHi[k] = p[k];
        e.mPair.mLo[k] = exp_estimate(exp_sub(e.mX[k], exp_of(p[k])));
    }
    const Vertex v = AddVertex(p, -1);
    mEdgePointOf.back() = static_cast<std::int32_t>(mEdgePoints.size());
    mEdgePoints.push_back(std::move(e));
    mFlatsOf.resize(mPoints.size());
    const auto &r_a = mFlatsOf[static_cast<std::size_t>(A)],
               &r_b = mFlatsOf[static_cast<std::size_t>(B)];
    std::set_intersection(r_a.begin(), r_a.end(), r_b.begin(), r_b.end(),
                          std::back_inserter(mFlatsOf.back()));
    return v;
}

TetPlc::Vertex TetPlc::AddFacetPoint(std::int32_t T, double U, double V) {
    const Tri& r_t = mTriangles[static_cast<std::size_t>(T)];
    EdgePoint e;
    e.mTriangle = T;
    Vec3 p{};
    for (std::size_t k = 0; k < 3; ++k) {
        const double a = At(r_t[0])[k];
        e.mX[k] =
            exp_compress(exp_sum(exp_of(a), exp_sum(exp_scale(exp_diff(At(r_t[1])[k], a), U),
                                                    exp_scale(exp_diff(At(r_t[2])[k], a), V))));
        p[k] = exp_estimate(e.mX[k]);
        e.mPair.mHi[k] = p[k];
        e.mPair.mLo[k] = exp_estimate(exp_sub(e.mX[k], exp_of(p[k])));
    }
    const Vertex v = AddVertex(p, -1);
    mEdgePointOf.back() = static_cast<std::int32_t>(mEdgePoints.size());
    mEdgePoints.push_back(std::move(e));
    mFlatsOf.resize(mPoints.size());
    mFlatsOf.back() = {mFlat[static_cast<std::size_t>(T)]};
    return v;
}

std::array<Expansion, 3> TetPlc::Coordinates(Vertex A) const {
    if (const std::int32_t e = mEdgePointOf[static_cast<std::size_t>(A)]; e >= 0)
        return mEdgePoints[static_cast<std::size_t>(e)].mX;
    return {exp_of(At(A)[0]), exp_of(At(A)[1]), exp_of(At(A)[2])};
}

PairPoint TetPlc::Pair(Vertex A) const {
    if (const std::int32_t e = mEdgePointOf[static_cast<std::size_t>(A)]; e >= 0)
        return mEdgePoints[static_cast<std::size_t>(e)].mPair;
    return {{At(A)[0], At(A)[1], At(A)[2]}, {0.0, 0.0, 0.0}};
}

// Three points on one edge of the surface.
bool TetPlc::ThreeInLine(const Tet& rV) const {
    for (const Vertex v : rV) {
        const std::int32_t e = mEdgePointOf[static_cast<std::size_t>(v)];
        if (e < 0 || mEdgePoints[static_cast<std::size_t>(e)].mTriangle != kNone)
            continue;
        const EdgePoint& r_e = mEdgePoints[static_cast<std::size_t>(e)];
        const auto on = std::count_if(rV.begin(), rV.end(), [&](Vertex X) {
            const std::int32_t o = mEdgePointOf[static_cast<std::size_t>(X)];
            return X == r_e.mA || X == r_e.mB ||
                   (o >= 0 && mEdgePoints[static_cast<std::size_t>(o)].mTriangle == kNone &&
                    mEdgePoints[static_cast<std::size_t>(o)].mA == r_e.mA &&
                    mEdgePoints[static_cast<std::size_t>(o)].mB == r_e.mB);
        });
        if (on > 2)
            return true;
    }
    return false;
}

bool TetPlc::OnePlane(Vertex A, Vertex B, Vertex C, Vertex D) const {
    const std::array<Vertex, 4> v{A, B, C, D};
    for (const Vertex x : v)
        if (static_cast<std::size_t>(x) >= mFlatsOf.size())
            return false;
    const auto& r_first = mFlatsOf[static_cast<std::size_t>(A)];
    return std::any_of(r_first.begin(), r_first.end(), [&](std::int32_t F) {
        return std::all_of(v.begin() + 1, v.end(), [&](Vertex X) {
            const auto& r_of = mFlatsOf[static_cast<std::size_t>(X)];
            return std::binary_search(r_of.begin(), r_of.end(), F);
        });
    });
}

void TetPlc::FindFlats() {
    // Two triangles on an edge are in one plane when the corners off it are;
    // no triangle is without area, so what they are joined to is too.
    UnionFind<std::size_t> sets(mTriangles.size());
    std::vector<std::array<std::int32_t, 2>> of(mSegments.size(), {kNone, kNone});
    for (std::size_t t = 0; t < mTriangles.size(); ++t)
        for (std::size_t k = 0; k < 3; ++k) {
            const Tri& r_t = mTriangles[t];
            auto& r_of = of[static_cast<std::size_t>(mTriangleSegments[t][k])];
            const Vertex off = r_t[(k + 2) % 3];
            if (r_of[0] != kNone && Orient(r_t[0], r_t[1], r_t[2], r_of[1]) == 0)
                sets.Unite(static_cast<std::size_t>(r_of[0]), t);
            r_of = {static_cast<std::int32_t>(t), off};
        }
    mFlatsOf.assign(mPoints.size(), {});
    mFlat.clear();
    for (std::size_t t = 0; t < mTriangles.size(); ++t) {
        mFlat.push_back(static_cast<std::int32_t>(sets.Find(t)));
        for (const Vertex v : mTriangles[t])
            mFlatsOf[static_cast<std::size_t>(v)].push_back(mFlat.back());
    }
    for (auto& r_of : mFlatsOf) {
        std::sort(r_of.begin(), r_of.end());
        r_of.erase(std::unique(r_of.begin(), r_of.end()), r_of.end());
    }
}

int TetPlc::Orient(Vertex A, Vertex B, Vertex C, Vertex D) const {
    // The rounded points first: each coordinate is within an ulp of the exact
    // one, so a difference is within `e` of its own, and a determinant that is
    // larger than what that can change has the exact sign.
    const double *a = At(A), *b = At(B), *c = At(C), *d = At(D);
    const double ax = a[0] - d[0], ay = a[1] - d[1], az = a[2] - d[2];
    const double bx = b[0] - d[0], by = b[1] - d[1], bz = b[2] - d[2];
    const double cx = c[0] - d[0], cy = c[1] - d[1], cz = c[2] - d[2];
    const double det =
        ax * (by * cz - bz * cy) + ay * (bz * cx - bx * cz) + az * (bx * cy - by * cx);
    // Sums, which are not less than the largest and need no comparisons.
    const auto sum = [](double X, double Y, double Z) {
        return std::fabs(X) + std::fabs(Y) + std::fabs(Z);
    };
    // No determinant of these points can change by more than that.
    if (std::fabs(det) > mOrientBound)
        return plc_sign(det);
    const double mx = sum(ax, bx, cx), my = sum(ay, by, cy), mz = sum(az, bz, cz);
    const double sx = std::fabs(d[0]) + mx, sy = std::fabs(d[1]) + my, sz = std::fabs(d[2]) + mz;
    constexpr double ulp = std::numeric_limits<double>::epsilon();
    if (std::fabs(det) > 128.0 * ulp * (sx * my * mz + mx * sy * mz + mx * my * sz))
        return plc_sign(det);
    if (ThreeInLine({A, B, C, D}) || OnePlane(A, B, C, D))
        return 0;
    if (Exact(A) && Exact(B) && Exact(C) && Exact(D))
        return plc_sign(orient3d(At(A), At(B), At(C), At(D)));
    if (const double h = orient3d_pairs(Pair(A), Pair(B), Pair(C), Pair(D)); h != 0.0)
        return plc_sign(h);
    return ExactOrient({A, B, C, D});
}

int TetPlc::ExactOrient(Tet V) const {
    std::array<std::pair<std::int32_t, Vertex>, 4> key;
    for (std::size_t i = 0; i < 4; ++i)
        key[i] = {mSerialOf[static_cast<std::size_t>(V[i])], V[i]};
    int turned = 1;
    for (std::size_t i = 1; i < 4; ++i)
        for (std::size_t j = i; j > 0 && key[j] < key[j - 1]; --j) {
            std::swap(key[j], key[j - 1]);
            turned = -turned;
        }
    std::uint64_t hash = 0;
    for (const auto& r_k : key)
        hash = (hash ^ static_cast<std::uint32_t>(r_k.first)) * 0x9E3779B97F4A7C15ULL;
    if (mKnown.empty() && !mShared)
        mKnown.resize(std::size_t{1} << kKnownBits);
    const auto sign = [&]() {
        const PlcVec d = Coordinates(key[3].second);
        return exp_sign(plc_det(plc_sub(Coordinates(key[0].second), d),
                                plc_sub(Coordinates(key[1].second), d),
                                plc_sub(Coordinates(key[2].second), d)));
    };
    if (mKnown.empty())
        return turned * sign();
    Known& r_known = mKnown[hash >> (64 - kKnownBits)];
    const std::array<std::int32_t, 4> name{key[0].first, key[1].first, key[2].first, key[3].first};
    if (r_known.mKey != name) {
        if (mShared)
            return turned * sign();
        r_known = {name, sign()};
    }
    return turned * r_known.mSign;
}

int TetPlc::InSphereSign(Vertex A, Vertex B, Vertex C, Vertex D, Vertex E) const {
    if (Exact(A) && Exact(B) && Exact(C) && Exact(D) && Exact(E))
        return plc_sign(insphere(At(A), At(B), At(C), At(D), At(E)));
    const Vertex row[4] = {A, B, C, D};
    double m[4][3], lift[4];
    double most = 0.0, size = 0.0;
    for (std::size_t i = 0; i < 4; ++i) {
        lift[i] = 0.0;
        for (std::size_t k = 0; k < 3; ++k) {
            m[i][k] = At(row[i])[k] - At(E)[k];
            lift[i] += m[i][k] * m[i][k];
            most = std::max(most, std::fabs(m[i][k]));
            size = std::max({size, std::fabs(At(row[i])[k]), std::fabs(At(E)[k])});
        }
    }
    const auto det3 = [&](std::size_t I, std::size_t J, std::size_t K) {
        return m[I][0] * (m[J][1] * m[K][2] - m[J][2] * m[K][1]) +
               m[I][1] * (m[J][2] * m[K][0] - m[J][0] * m[K][2]) +
               m[I][2] * (m[J][0] * m[K][1] - m[J][1] * m[K][0]);
    };
    const double det = lift[1] * det3(0, 2, 3) - lift[0] * det3(1, 2, 3) + lift[3] * det3(0, 1, 2) -
                       lift[2] * det3(0, 1, 3);
    constexpr double ulp = std::numeric_limits<double>::epsilon();
    if (std::fabs(det) > 4096.0 * ulp * size * most * most * most * most)
        return plc_sign(det);
    if (const int s = insphere_pairs(Pair(A), Pair(B), Pair(C), Pair(D), Pair(E)); s != 0)
        return s;
    const PlcVec e = Coordinates(E);
    std::array<PlcVec, 4> p;
    std::array<Expansion, 4> h;
    for (std::size_t i = 0; i < 4; ++i) {
        p[i] = plc_sub(Coordinates(row[i]), e);
        h[i] = exp_compress(exp_sum(exp_sum(plc_mul(p[i][0], p[i][0]), plc_mul(p[i][1], p[i][1])),
                                    plc_mul(p[i][2], p[i][2])));
    }
    const Expansion plus =
        exp_sum(plc_mul(h[1], plc_det(p[0], p[2], p[3])), plc_mul(h[3], plc_det(p[0], p[1], p[2])));
    const Expansion minus =
        exp_sum(plc_mul(h[0], plc_det(p[1], p[2], p[3])), plc_mul(h[2], plc_det(p[0], p[1], p[3])));
    return exp_sign(exp_sub(plus, minus));
}

// The order that breaks ties: the input's points by their ranks, above all
// others, those by their exact coordinates.
bool TetPlc::Less(Vertex A, Vertex B) const {
    const std::int64_t ra = mRank[static_cast<std::size_t>(A)],
                       rb = mRank[static_cast<std::size_t>(B)];
    if (ra >= 0 || rb >= 0)
        return ra < rb;
    if (Exact(A) && Exact(B))
        return std::lexicographical_compare(At(A), At(A) + 3, At(B), At(B) + 3);
    const PlcVec a = Coordinates(A), b = Coordinates(B);
    for (std::size_t k = 0; k < 3; ++k)
        if (const int s = exp_sign(exp_sub(a[k], b[k])); s != 0)
            return s < 0;
    return false;
}

bool TetPlc::InSphere(const Tet& rV, Vertex E) const {
    if (const int s = InSphereSign(rV[0], rV[1], rV[2], rV[3], E); s != 0)
        return s > 0;
    // Dt3d's perturbation: the cofactors from the greatest point down.
    std::array<int, 5> by_rank{0, 1, 2, 3, 4};
    const auto at = [&](int K) { return K == 4 ? E : rV[static_cast<std::size_t>(K)]; };
    std::sort(by_rank.begin(), by_rank.end(), [&](int A, int B) { return Less(at(B), at(A)); });
    for (const int k : by_rank) {
        if (k == 4)
            return false;
        Tet v = rV;
        v[static_cast<std::size_t>(k)] = E;
        if (const int o = Orient(v[0], v[1], v[2], v[3]); o != 0)
            return o > 0;
    }
    return false;
}

bool TetPlc::Between(Vertex A, Vertex B, Vertex C) const {
    const Vec3 u =
        vec3_sub(mPoints[static_cast<std::size_t>(C)], mPoints[static_cast<std::size_t>(A)]);
    const Vec3 w =
        vec3_sub(mPoints[static_cast<std::size_t>(B)], mPoints[static_cast<std::size_t>(A)]);
    const Vec3 n = vec3_cross(u, w);
    const double uu = vec3_dot(u, u), uw = vec3_dot(u, w);
    if (vec3_dot(n, n) > 1e-20 * uu * uu || uw <= 0.0 || uw >= uu)
        return false;
    const PlcVec a = Coordinates(A);
    const PlcVec eu = plc_sub(Coordinates(C), a), ew = plc_sub(Coordinates(B), a);
    for (std::size_t k = 0; k < 3; ++k) {
        const std::size_t i = (k + 1) % 3, j = (k + 2) % 3;
        if (exp_sign(exp_sub(exp_mul(eu[i], ew[j]), exp_mul(eu[j], ew[i]))) != 0)
            return false;
    }
    return true;
}

// --- cells ------------------------------------------------------------------------

int TetPlc::GhostSlot(Cell C) const {
    return SlotOf(C, kInfinite);
}

int TetPlc::SlotOf(Cell C, Vertex A) const {
    const Tet& v = V(C);
    for (int k = 0; k < 4; ++k)
        if (v[static_cast<std::size_t>(k)] == A)
            return k;
    return -1;
}

TetPlc::Tri TetPlc::Facet(Cell C, int K) const {
    const Tet& v = V(C);
    return {v[static_cast<std::size_t>(kPlcFacet[K][0])],
            v[static_cast<std::size_t>(kPlcFacet[K][1])],
            v[static_cast<std::size_t>(kPlcFacet[K][2])]};
}

TetPlc::Tri TetPlc::Key(Tri T) {
    const auto [a, b] = std::minmax(T[0], T[1]);
    return {std::min(a, T[2]), std::max(a, std::min(b, T[2])), std::max(b, T[2])};
}

std::uint64_t TetPlc::EdgeKey(Vertex A, Vertex B) {
    const auto lo = static_cast<std::uint32_t>(std::min(A, B));
    const auto hi = static_cast<std::uint32_t>(std::max(A, B));
    return (std::uint64_t{lo} << 32) | hi;
}

void TetPlc::Kill(Cell C) {
    mCells[static_cast<std::size_t>(C)][0] = kFree;
    mFreeSlots.push_back(C);
}

void TetPlc::Replace(const std::vector<Cell>& rOld, const std::vector<Tet>& rNew,
                     std::int32_t Component, const Walls* pWalls) {
    ++mNumReplaced;
    auto& facets = mFacets;
    facets.clear();
    ++mRound;
    for (const Cell c : rOld)
        mStamp[static_cast<std::size_t>(c)] = mRound;
    for (const Cell c : rOld)
        for (int k = 0; k < 4; ++k) {
            const std::int32_t across = mLinks[Slot(c, k)];
            if (across != kNone && mStamp[static_cast<std::size_t>(across / 4)] != mRound)
                facets.emplace_back(Key(Facet(across / 4, across % 4)), across);
        }
    for (const Cell c : rOld)
        Kill(c);
    for (const Tet& t : rNew) {
        Cell c = 0;
        if (!mFreeSlots.empty()) {
            c = mFreeSlots.back();
            mFreeSlots.pop_back();
            mCells[static_cast<std::size_t>(c)] = t;
        } else {
            c = static_cast<Cell>(mCells.size());
            if (mCells.size() >= (std::size_t{1} << 29))
                throw std::length_error("too many tetrahedra");
            mCells.push_back(t);
            mLinks.insert(mLinks.end(), 4, kNone);
            mWall.insert(mWall.end(), 4, kNone);
            mStamp.push_back(0);
            mComponentOf.push_back(0);
        }
        mComponentOf[static_cast<std::size_t>(c)] = Component;
        for (int k = 0; k < 4; ++k) {
            mLinks[Slot(c, k)] = mWall[Slot(c, k)] = kNone;
            facets.emplace_back(Key(Facet(c, k)), static_cast<std::int32_t>(Slot(c, k)));
            const Vertex v = t[static_cast<std::size_t>(k)];
            if (v == kInfinite)
                continue;
            mVertexCell[static_cast<std::size_t>(v)] = c;
            mTouched[static_cast<std::size_t>(v)] = mNumReplaced;
            if (const std::int32_t e = mEdgePointOf[static_cast<std::size_t>(v)];
                e >= 0 && !mEdgePointCells.empty())
                mEdgePointCells[static_cast<std::size_t>(e)].push_back(c);
        }
        mLast = c;
    }
    // The two sides of each facet, by hashing: a table at most half full.
    const int bits = std::bit_width(2 * facets.size());
    const std::size_t mask = (std::size_t{1} << bits) - 1;
    mFacetAt.assign(mask + 1, 0);
    mFacetMet.assign(facets.size(), 0);
    for (std::size_t i = 0; i < facets.size(); ++i) {
        const Tri& k = facets[i].first;
        std::uint64_t mixed = ((std::uint64_t{static_cast<std::uint32_t>(k[0])} << 32) |
                               static_cast<std::uint32_t>(k[1])) *
                              0x9E3779B97F4A7C15ull;
        mixed = (mixed ^ (mixed >> 32) ^ static_cast<std::uint32_t>(k[2])) * 0xD6E8FEB86659FD93ull;
        std::size_t h = static_cast<std::size_t>(mixed >> (64 - bits));
        while (mFacetAt[h] != 0 &&
               (mFacetMet[mFacetAt[h] - 1] != 0 || facets[mFacetAt[h] - 1].first != k))
            h = (h + 1) & mask;
        if (mFacetAt[h] == 0) {
            mFacetAt[h] = static_cast<std::uint32_t>(i + 1);
            continue;
        }
        const std::size_t other = mFacetAt[h] - 1;
        mFacetMet[i] = mFacetMet[other] = 1;
        const auto a = static_cast<std::size_t>(facets[other].second);
        const auto b = static_cast<std::size_t>(facets[i].second);
        mLinks[a] = facets[i].second;
        mLinks[b] = facets[other].second;
        // A wall on the rim of the hole stays; the cell outside knows it.
        mWall[a] = mWall[b] = std::max(mWall[a], mWall[b]);
    }
    for (std::size_t i = 0; i < facets.size(); ++i)
        if (mFacetMet[i] == 0 && (!pWalls || pWalls->count(facets[i].first) == 0))
            throw std::logic_error("tet_plc: a facet of the filling meets nothing");
    if (pWalls)
        for (const auto& [key, slot] : facets)
            if (const auto it = pWalls->find(key); it != pWalls->end())
                mWall[static_cast<std::size_t>(slot)] = it->second;
}

// The same for cells of one component, whose outer walls stay.
void TetPlc::Swap(const std::vector<Cell>& rOld, const std::vector<Tet>& rNew) {
    Walls walls;
    for (const Cell c : rOld)
        for (int k = 0; k < 4; ++k)
            if (const std::int32_t t = mWall[Slot(c, k)]; t != kNone)
                walls.emplace(Key(Facet(c, k)), t);
    Replace(rOld, rNew, mComponentOf[static_cast<std::size_t>(rOld[0])], &walls);
}

std::vector<TetPlc::Cell> TetPlc::Star(Vertex A) const {
    ++mStarRound;
    mStarStamp.resize(mCells.size(), 0);
    std::vector<Cell> out;
    out.reserve(64);
    out.push_back(mVertexCell[static_cast<std::size_t>(A)]);
    mStarStamp[static_cast<std::size_t>(out[0])] = mStarRound;
    for (std::size_t i = 0; i < out.size(); ++i)
        for (int k = 0; k < 4; ++k) {
            const std::int32_t across = mLinks[Slot(out[i], k)];
            if (V(out[i])[static_cast<std::size_t>(k)] == A || across == kNone ||
                mStarStamp[static_cast<std::size_t>(across / 4)] == mStarRound)
                continue;
            mStarStamp[static_cast<std::size_t>(across / 4)] = mStarRound;
            out.push_back(across / 4);
        }
    return out;
}

bool TetPlc::HasEdge(Vertex A, Vertex B) const {
    // Both stars grow in turns, so that the smaller one decides: a corner of
    // the surface can have thousands of cells.
    const std::array<Vertex, 2> ends{A, B};
    mStarStamp.resize(mCells.size(), 0);
    for (std::size_t i = 0; i < 2; ++i) {
        const Cell c = mVertexCell[static_cast<std::size_t>(ends[i])];
        if (SlotOf(c, ends[1 - i]) >= 0)
            return true;
        mStarGrown[i].assign(1, c);
        mStarStamp[static_cast<std::size_t>(c)] = ++mStarRound;
    }
    const std::array<std::uint32_t, 2> round{mStarRound - 1, mStarRound};
    for (std::size_t at = 0;; ++at)
        for (std::size_t i = 0; i < 2; ++i) {
            if (at == mStarGrown[i].size())
                return false;
            const Cell c = mStarGrown[i][at];
            for (int k = 0; k < 4; ++k) {
                const std::int32_t across = mLinks[Slot(c, k)];
                if (V(c)[static_cast<std::size_t>(k)] == ends[i] || across == kNone ||
                    mStarStamp[static_cast<std::size_t>(across / 4)] == round[i])
                    continue;
                if (SlotOf(across / 4, ends[1 - i]) >= 0)
                    return true;
                mStarStamp[static_cast<std::size_t>(across / 4)] = round[i];
                mStarGrown[i].push_back(across / 4);
            }
        }
}

std::int32_t TetPlc::FindFacet(const Tri& rT) const {
    const Cell c =
        FirstInStar(rT[0], [&](Cell C) { return SlotOf(C, rT[1]) >= 0 && SlotOf(C, rT[2]) >= 0; });
    for (int k = 0; c != kNone && k < 4; ++k) {
        const Vertex v = V(c)[static_cast<std::size_t>(k)];
        if (v != rT[0] && v != rT[1] && v != rT[2])
            return static_cast<std::int32_t>(Slot(c, k));
    }
    return kNone;
}

void TetPlc::AroundEdge(Cell C, Vertex A, Vertex B, std::vector<Cell>& rOut) const {
    rOut.assign(1, C);
    // Leave through the facet opposite one of the two other corners, then
    // always through the one opposite the corner shared with the last cell.
    int out = 0;
    while (V(C)[static_cast<std::size_t>(out)] == A || V(C)[static_cast<std::size_t>(out)] == B)
        ++out;
    Cell c = C;
    while (true) {
        const std::int32_t across = mLinks[Slot(c, out)];
        const Tet& from = V(c);
        Vertex keep = kFree;
        for (int k = 0; k < 4; ++k) {
            const Vertex v = from[static_cast<std::size_t>(k)];
            if (k != out && v != A && v != B)
                keep = v;
        }
        if (across == kNone)
            return;
        c = across / 4;
        if (c == C)
            return;
        rOut.push_back(c);
        out = SlotOf(c, keep);
    }
}

TetPlc::Cell TetPlc::Locate(Vertex P) const {
    Cell c = mLast;
    if (const int g = GhostSlot(c); g >= 0)
        c = mLinks[Slot(c, g)] / 4;
    int from = -1;
    // The walk ends in a Delaunay mesh; the walls can make it turn in circles,
    // so the facet tried first changes, and in the end every cell is asked: soon, as
    // walks that arrive visit few of them and those in circles took most of all steps.
    const std::size_t limit = 1000 + std::min(mCells.size(), 4000 + mCells.size() / 16);
    for (std::size_t step = 0; step < limit; ++step) {
        const Tet& v = V(c);
        int cross = -1;
        const int first = static_cast<int>((step * 2654435761U >> 16) & 3U);
        for (int j = 0; j < 4 && cross < 0; ++j) {
            const int k = (first + j) % 4;
            if (k == from)
                continue;
            Tet x = v;
            x[static_cast<std::size_t>(k)] = P;
            if (Orient(x[0], x[1], x[2], x[3]) < 0)
                cross = k;
        }
        if (cross < 0)
            return c;
        const std::int32_t link = mLinks[Slot(c, cross)];
        c = link / 4;
        from = link % 4;
        if (V(c)[static_cast<std::size_t>(from)] == kInfinite)
            return c;
    }
    for (c = 0; static_cast<std::size_t>(c) < mCells.size(); ++c) {
        if (!Alive(c) || GhostSlot(c) >= 0)
            continue;
        bool in = true;
        for (std::size_t k = 0; k < 4 && in; ++k) {
            Tet x = V(c);
            x[k] = P;
            in = Orient(x[0], x[1], x[2], x[3]) >= 0;
        }
        if (in)
            return c;
    }
    return kNone;
}

bool TetPlc::Conflicts(Cell C, Vertex P) const {
    const int ghost = GhostSlot(C);
    if (ghost < 0)
        return InSphere(V(C), P);
    Tet x = V(C);
    x[static_cast<std::size_t>(ghost)] = P;
    if (const int o = Orient(x[0], x[1], x[2], x[3]); o != 0)
        return o > 0;
    return InSphere(V(mLinks[Slot(C, ghost)] / 4), P);
}

// The cells of rHole, those that the piece from A to B runs through (if any),
// and in front of each facet that P, a point on it, does not see the cell that
// hides it, until P sees all. The join of P with their facets then has both
// halves of the piece.
bool TetPlc::CutThrough(Vertex P, Vertex A, Vertex B, std::vector<Cell> Hole) {
    constexpr std::size_t most = 400;
    std::vector<Cell>& hole = Hole;
    ++mRound;
    const std::uint32_t in = mRound;
    const auto add = [&](Cell C) {
        if (mStamp[static_cast<std::size_t>(C)] == in)
            return;
        mStamp[static_cast<std::size_t>(C)] = in;
        hole.push_back(C);
    };
    for (const Cell c : hole)
        mStamp[static_cast<std::size_t>(c)] = in;
    std::vector<Cell> ring;
    // Whether the piece can touch the cell; most of those that hide a facet it does not.
    const std::optional<PlcApart> is_apart =
        A == kNone ? std::nullopt
                   : std::optional<PlcApart>(std::in_place, Corner(A), Corner(B), mMagnitude);
    for (std::size_t i = 0; i < hole.size(); ++i) {
        if (hole.size() > most)
            return false;
        const Cell c = hole[i];
        const bool near = is_apart && (GhostSlot(c) >= 0 || !(*is_apart)(Corners(c)));
        for (int k = 0; k < 4; ++k) {
            const Cell n = mLinks[Slot(c, k)] / 4;
            if (mStamp[static_cast<std::size_t>(n)] == in)
                continue;
            Tet t = V(c);
            t[static_cast<std::size_t>(k)] = P;
            if (std::find(t.begin(), t.end(), kInfinite) != t.end())
                continue;
            if (Orient(t[0], t[1], t[2], t[3]) <= 0 || (near && Pierces(A, B, Facet(c, k)))) {
                if (mWall[Slot(c, k)] != kNone)
                    return false;
                add(n);
            }
        }
        if (GhostSlot(c) >= 0 || !near)
            continue;
        for (const auto& r_e : kPlcEdge) {
            const Vertex p = V(c)[static_cast<std::size_t>(r_e[0])];
            const Vertex q = V(c)[static_cast<std::size_t>(r_e[1])];
            if (p == A || p == B || q == A || q == B || !Cross(A, B, p, q, V(c)))
                continue;
            AroundEdge(c, p, q, ring);
            for (const Cell r : ring)
                add(r);
        }
    }
    for (const Cell c : hole)
        for (int k = 0; k < 4; ++k)
            if (mWall[Slot(c, k)] != kNone &&
                mStamp[static_cast<std::size_t>(mLinks[Slot(c, k)] / 4)] == in)
                return false;
    std::vector<Tet> made;
    std::vector<Vertex> inside, rim;
    std::vector<std::uint64_t> edges;
    for (const Cell c : hole) {
        inside.insert(inside.end(), V(c).begin(), V(c).end());
        for (int k = 0; k < 4; ++k) {
            if (mStamp[static_cast<std::size_t>(mLinks[Slot(c, k)] / 4)] == in)
                continue;
            made.push_back(V(c));
            made.back()[static_cast<std::size_t>(k)] = P;
            const Tet& t = made.back();
            rim.insert(rim.end(), t.begin(), t.end());
            for (const auto& r_e : kPlcEdge)
                edges.push_back(EdgeKey(t[static_cast<std::size_t>(r_e[0])],
                                        t[static_cast<std::size_t>(r_e[1])]));
        }
    }
    // Neither a point nor a piece of the surface's edges may be lost in it.
    std::sort(inside.begin(), inside.end());
    inside.erase(std::unique(inside.begin(), inside.end()), inside.end());
    std::sort(rim.begin(), rim.end());
    rim.erase(std::unique(rim.begin(), rim.end()), rim.end());
    if (!std::includes(rim.begin(), rim.end(), inside.begin(), inside.end()) ||
        (A != kNone && (!std::binary_search(rim.begin(), rim.end(), A) ||
                        !std::binary_search(rim.begin(), rim.end(), B))))
        return false;
    std::sort(edges.begin(), edges.end());
    std::vector<std::pair<Vertex, Vertex>> taken;
    for (const Cell c : hole)
        for (const auto& r_e : kPlcEdge) {
            const Vertex p = V(c)[static_cast<std::size_t>(r_e[0])];
            const Vertex q = V(c)[static_cast<std::size_t>(r_e[1])];
            if (p == kInfinite || q == kInfinite || !mSegmentOf.count(EdgeKey(p, q)) ||
                std::binary_search(edges.begin(), edges.end(), EdgeKey(p, q)))
                continue;
            if (mSpare)
                return false;
            taken.emplace_back(std::min(p, q), std::max(p, q));
        }
    std::sort(taken.begin(), taken.end());
    taken.erase(std::unique(taken.begin(), taken.end()), taken.end());
    // The piece itself is no longer one.
    taken.erase(std::remove(taken.begin(), taken.end(), std::pair{std::min(A, B), std::max(A, B)}),
                taken.end());
    mLost.insert(mLost.end(), taken.begin(), taken.end());
    Replace(hole, made, 0);
    return true;
}

// The part of the way from P to Q where they cross the triangle's plane. Between
// points as good as in it, rounded heights would say nothing.
double TetPlc::CrossingAt(Vertex P, Vertex Q, const Tri& rT) const {
    const auto height = [&](Vertex A) {
        if (const double h = orient3d_pairs(Pair(rT[0]), Pair(rT[1]), Pair(rT[2]), Pair(A));
            h != 0.0)
            return h;
        const PlcVec d = Coordinates(A);
        return exp_estimate(plc_det(plc_sub(Coordinates(rT[0]), d), plc_sub(Coordinates(rT[1]), d),
                                    plc_sub(Coordinates(rT[2]), d)));
    };
    const double p = height(P), q = height(Q);
    return p / (p - q);
}

// Where the segment from A to B crosses facets, as parts of its length.
std::vector<double> TetPlc::Crossings(Vertex A, Vertex B) {
    constexpr std::size_t most = 1000;
    std::vector<Cell> cells = Star(A), ring;
    ++mRound;
    const std::uint32_t in = mRound;
    for (const Cell c : cells)
        mStamp[static_cast<std::size_t>(c)] = in;
    const auto add = [&](Cell C) {
        if (mStamp[static_cast<std::size_t>(C)] == in)
            return;
        mStamp[static_cast<std::size_t>(C)] = in;
        cells.push_back(C);
    };
    const Vec3 &r_a = mPoints[static_cast<std::size_t>(A)],
               &r_b = mPoints[static_cast<std::size_t>(B)];
    const PlcApart is_apart(r_a, r_b, mMagnitude);
    std::vector<double> out;
    for (std::size_t i = 0; i < cells.size() && i < most; ++i) {
        const Cell c = cells[i];
        if (GhostSlot(c) >= 0 || is_apart(Corners(c)))
            continue;
        for (int k = 0; k < 4; ++k) {
            const Tri f = Facet(c, k);
            if (!Pierces(A, B, f))
                continue;
            if (const double x = CrossingAt(A, B, f); x > 0.0 && x < 1.0)
                out.push_back(x);
            add(mLinks[Slot(c, k)] / 4);
        }
        for (const auto& r_e : kPlcEdge) {
            const Vertex p = V(c)[static_cast<std::size_t>(r_e[0])];
            const Vertex q = V(c)[static_cast<std::size_t>(r_e[1])];
            if (p == A || p == B || q == A || q == B || !Cross(A, B, p, q, V(c)))
                continue;
            const Vec3 e = vec3_sub(mPoints[static_cast<std::size_t>(q)],
                                    mPoints[static_cast<std::size_t>(p)]);
            const Vec3 across = vec3_cross(vec3_cross(vec3_sub(r_b, r_a), e), e);
            const double a = vec3_dot(across, vec3_sub(mPoints[static_cast<std::size_t>(p)], r_a));
            const double b = vec3_dot(across, vec3_sub(r_b, r_a));
            if (const double x = a / b; x > 0.0 && x < 1.0)
                out.push_back(x);
            AroundEdge(c, p, q, ring);
            for (const Cell r : ring)
                add(r);
        }
    }
    std::sort(out.begin(), out.end());
    // Those at one place count as one: a point between two of them, or between one
    // and an end, would all but lie on what crosses there.
    constexpr double apart = 1e-6;
    std::vector<double> places;
    for (const double x : out)
        if (x > apart && x < 1.0 - apart && (places.empty() || x - places.back() > apart))
            places.push_back(x);
    return places;
}

bool TetPlc::InsertVertex(Vertex P, Cell Seed, double Clearance) {
    // The cells P lies in or on: the hole whatever the spheres say.
    std::vector<Cell>& core = mInsert.mCore;
    core.assign(1, Seed);
    for (std::size_t i = 0; i < core.size(); ++i) {
        if (GhostSlot(core[i]) >= 0)
            continue;
        for (int k = 0; k < 4; ++k) {
            Tet t = V(core[i]);
            t[static_cast<std::size_t>(k)] = P;
            const Cell n = mLinks[Slot(core[i], k)] / 4;
            if (Orient(t[0], t[1], t[2], t[3]) != 0 ||
                std::find(core.begin(), core.end(), n) != core.end())
                continue;
            if (mWall[Slot(core[i], k)] != kNone)
                return false;
            core.push_back(n);
        }
    }
    std::vector<Cell>& refused = mInsert.mRefused;
    std::vector<Cell>& hole = mInsert.mHole;
    std::vector<Tet>& made = mInsert.mMade;
    refused.clear();
    std::vector<std::uint64_t> rim;
    while (true) {
        hole = core;
        made.clear();
        ++mRound;
        const std::uint32_t in = mRound, out = ++mRound;
        for (const Cell c : core)
            mStamp[static_cast<std::size_t>(c)] = in;
        for (const Cell c : refused)
            mStamp[static_cast<std::size_t>(c)] = out;
        for (std::size_t i = 0; i < hole.size(); ++i)
            for (int k = 0; k < 4; ++k) {
                const std::size_t slot = Slot(hole[i], k);
                const Cell n = mLinks[slot] / 4;
                std::uint32_t& r_stamp = mStamp[static_cast<std::size_t>(n)];
                if (mWall[slot] != kNone || r_stamp == in || r_stamp == out)
                    continue;
                r_stamp = Conflicts(n, P) ? in : out;
                if (r_stamp == in)
                    hole.push_back(n);
            }
        // Every facet around the hole must face P. In a Delaunay mesh it
        // does; walls and flipped edges can leave one that does not, and the
        // cell behind it then stays out.
        const std::size_t before = refused.size();
        for (const Cell c : hole)
            for (int k = 0; k < 4; ++k) {
                const std::size_t slot = Slot(c, k);
                if (mWall[slot] == kNone &&
                    mStamp[static_cast<std::size_t>(mLinks[slot] / 4)] == in)
                    continue;
                Tet t = V(c);
                t[static_cast<std::size_t>(k)] = P;
                if (std::find(t.begin(), t.end(), kInfinite) != t.end() ||
                    Orient(t[0], t[1], t[2], t[3]) > 0) {
                    made.push_back(t);
                    continue;
                }
                if (std::find(core.begin(), core.end(), c) != core.end())
                    return false;
                refused.push_back(c);
                break;
            }
        if (refused.size() == before && mFlips && mSpare && mNumComponents == 0) {
            // Nor may the hole take a piece of the surface's edges with it.
            for (const Tet& t : made)
                for (const auto& r_e : kPlcEdge)
                    rim.push_back(EdgeKey(t[static_cast<std::size_t>(r_e[0])],
                                          t[static_cast<std::size_t>(r_e[1])]));
            std::sort(rim.begin(), rim.end());
            for (std::size_t i = hole.size(); i-- > core.size();)
                for (const auto& r_e : kPlcEdge) {
                    const Vertex p = V(hole[i])[static_cast<std::size_t>(r_e[0])];
                    const Vertex q = V(hole[i])[static_cast<std::size_t>(r_e[1])];
                    if (p == kInfinite || q == kInfinite || !mSegmentOf.count(EdgeKey(p, q)) ||
                        std::binary_search(rim.begin(), rim.end(), EdgeKey(p, q)))
                        continue;
                    refused.push_back(hole[i]);
                    rim.insert(std::lower_bound(rim.begin(), rim.end(), EdgeKey(p, q)),
                               EdgeKey(p, q));
                    break;
                }
            rim.clear();
        }
        if (refused.size() == before)
            break;
    }
    if (Clearance > 0.0) {
        const Vec3 p = mPoints[static_cast<std::size_t>(P)];
        const double least = Clearance * Clearance;
        for (const Cell c : hole)
            for (int k = 0; k < 4; ++k) {
                const Vec3 d = vec3_sub(
                    mPoints[static_cast<std::size_t>(V(c)[static_cast<std::size_t>(k)])], p);
                if (vec3_dot(d, d) < least)
                    return false;
                if (mWall[Slot(c, k)] == kNone)
                    continue;
                const Tri f = Facet(c, k);
                if (closest_point_on_triangle(p, mPoints[static_cast<std::size_t>(f[0])],
                                              mPoints[static_cast<std::size_t>(f[1])],
                                              mPoints[static_cast<std::size_t>(f[2])])
                        .mDistanceSq < least)
                    return false;
            }
    }
    const std::int32_t component = mComponentOf[static_cast<std::size_t>(Seed)];
    std::vector<std::pair<Vertex, Vertex>> held;
    if (mNumComponents == 0) {
        // Those it does take, to look for again.
        for (const Cell c : hole)
            for (const auto& r_e : kPlcEdge) {
                const Vertex p = V(c)[static_cast<std::size_t>(r_e[0])];
                const Vertex q = V(c)[static_cast<std::size_t>(r_e[1])];
                if (p != kInfinite && q != kInfinite && mSegmentOf.count(EdgeKey(p, q)))
                    held.emplace_back(std::min(p, q), std::max(p, q));
            }
        std::sort(held.begin(), held.end());
        held.erase(std::unique(held.begin(), held.end()), held.end());
    }
    Replace(hole, made, component);
    for (const auto& [p, q] : held)
        if (!HasEdge(p, q))
            mLost.emplace_back(p, q);
    return true;
}

// --- the surface --------------------------------------------------------------------

void TetPlc::ReadTriangles(const std::vector<std::array<std::int64_t, 3>>& rTriangles) {
    std::map<Tri, std::int32_t> known;
    std::unordered_map<std::uint64_t, std::int32_t> segment_of;
    mTriangleOf.reserve(rTriangles.size());
    for (std::size_t i = 0; i < rTriangles.size(); ++i) {
        Tri t{};
        for (std::size_t k = 0; k < 3; ++k)
            t[k] = mVertexOf[static_cast<std::size_t>(rTriangles[i][k])];
        if (t[0] == t[1] || t[1] == t[2] || t[2] == t[0] || Between(t[0], t[1], t[2]) ||
            Between(t[1], t[2], t[0]) || Between(t[2], t[0], t[1]))
            plc_refuse("triangle " + std::to_string(i) + " has no area");
        const auto [it, fresh] =
            known.emplace(Key(t), static_cast<std::int32_t>(mTriangles.size()));
        if (!fresh) {
            const Tri& r = mTriangles[static_cast<std::size_t>(it->second)];
            const bool same = (r[0] == t[0] && r[1] == t[1]) || (r[1] == t[0] && r[2] == t[1]) ||
                              (r[2] == t[0] && r[0] == t[1]);
            mTriangleOf.emplace_back(it->second, !same);
            continue;
        }
        mTriangleOf.emplace_back(it->second, false);
        mTriangles.push_back(t);
        mTriangleInput.push_back(static_cast<std::int64_t>(i));
        std::array<std::int32_t, 3> segments{};
        for (std::size_t k = 0; k < 3; ++k) {
            const Vertex a = t[k], b = t[(k + 1) % 3];
            const auto [at, added] =
                segment_of.emplace(EdgeKey(a, b), static_cast<std::int32_t>(mSegments.size()));
            if (added) {
                // From the smaller point: the same whatever the input's order.
                Segment s;
                s.mA = Less(a, b) ? a : b;
                s.mB = s.mA == a ? b : a;
                s.mChain = {{0.0, s.mA}, {1.0, s.mB}};
                mSegments.push_back(std::move(s));
            }
            Segment& r_s = mSegments[static_cast<std::size_t>(at->second)];
            r_s.mTriangles[r_s.mTriangles[0] < 0 ? 0 : 1] = static_cast<std::int64_t>(i);
            segments[k] = at->second;
        }
        mTriangleSegments.push_back(segments);
    }
    mSegmentOf = std::move(segment_of);
}

void TetPlc::SplitSubsegment(Vertex A, Vertex B, bool Through, double At) {
    const std::int32_t id = mSegmentOf.at(EdgeKey(A, B));
    Segment& r_s = mSegments[static_cast<std::size_t>(id)];
    auto at = std::find_if(r_s.mChain.begin(), r_s.mChain.end(),
                           [&](const auto& rP) { return rP.second == A || rP.second == B; });
    const double lo = at->first, hi = (at + 1)->first;
    const Vertex first = at->second, last = (at + 1)->second;
    const Vec3 e = vec3_sub(mPoints[static_cast<std::size_t>(r_s.mB)],
                            mPoints[static_cast<std::size_t>(r_s.mA)]);
    const double length = std::sqrt(vec3_dot(e, e));
    double t = At > 0.0 ? At : 0.5 * (lo + hi);
    if (At > 0.0) {
        // where it was asked for
    } else if (lo == 0.0 || hi == 1.0) {
        // The power of two between a third and two thirds of the length.
        int exponent = 0;
        (void)std::frexp((hi - lo) * length * (2.0 / 3.0), &exponent);
        const double step = std::ldexp(1.0, exponent - 1) / length;
        t = lo == 0.0 ? step : 1.0 - step;
    }
    // Fewer bits make shorter expansions.
    const double coarse = std::nearbyint(t * 0x1p30) * 0x1p-30;
    if (coarse > lo + 0.25 * (t - lo) && coarse < hi - 0.25 * (hi - t))
        t = coarse;
    const std::string named = "the edge between triangles " + std::to_string(r_s.mTriangles[0]) +
                              " and " + std::to_string(r_s.mTriangles[1]);
    if (Through && (!(t > lo && t < hi) || (hi - lo) < 0x1p-40)) {
        mLostEdges.insert(id);
        return;
    }
    if (!(t > lo && t < hi) || (hi - lo) < 0x1p-40)
        plc_fail(named + " cannot be recovered: another part of the surface touches it");
    // Sparing the edges around can keep the very thing in place that this one
    // runs into, however short its pieces get.
    mSpare = !Through || mSplits[static_cast<std::size_t>(id)] <= kSpareSplits;
    Vertex v = kNone;
    bool through = false;
    const bool halve = Through && mStalled && Crossings(first, last).size() > kStallCrossings;
    for (const double part : {0.5, 0.25, 0.75, 0.125, 0.875}) {
        if (!Through || through || halve)
            break;
        const double x = part == 0.5 ? t : lo + part * (hi - lo);
        if (x <= lo || x >= hi)
            continue;
        if (v != kNone)
            ForgetEdgePoint();
        v = AddEdgePoint(r_s.mA, r_s.mB, x);
        mLast = mVertexCell[static_cast<std::size_t>(first)];
        const Cell seed = Locate(v);
        through = seed != kNone && CutThrough(v, first, last, {seed});
        if (through)
            t = x;
    }
    // Else one that brings its half next to an end: just behind something the
    // piece crosses, where it sees all around; the rest crosses less.
    Vertex joined = kNone;
    if (Through && !through && !halve) {
        std::vector<double> at_crossing = Crossings(first, last);
        const std::size_t n = at_crossing.size();
        at_crossing.insert(at_crossing.begin(), 0.0);
        at_crossing.push_back(1.0);
        for (std::size_t i = std::min<std::size_t>(n, 4); i > 0 && joined == kNone; --i)
            for (const Vertex end : {first, last}) {
                const std::size_t j = end == first ? i : n - i;
                const double from = at_crossing[end == first ? j : j + 1];
                const double to = at_crossing[end == first ? j + 1 : j];
                for (const double part : {0.5, 0.1, 0.01}) {
                    const double x = lo + (from + part * (to - from)) * (hi - lo);
                    if (joined != kNone || x <= lo || x >= hi)
                        continue;
                    ForgetEdgePoint();
                    v = AddEdgePoint(r_s.mA, r_s.mB, x);
                    mLast = mVertexCell[static_cast<std::size_t>(first)];
                    const Cell seed = Locate(v);
                    if (seed != kNone && CutThrough(v, end, v, {seed})) {
                        joined = end;
                        t = x;
                    }
                }
            }
    }
    if (!through && joined == kNone) {
        if (v != kNone)
            ForgetEdgePoint();
        v = AddEdgePoint(r_s.mA, r_s.mB, t);
    }
    r_s.mChain.insert(at + 1, {t, v});
    mSegmentOf.erase(EdgeKey(A, B));
    mSegmentOf.emplace(EdgeKey(first, v), id);
    mSegmentOf.emplace(EdgeKey(v, last), id);
    ++mCounts.mEdgePoints;
    if (joined != kNone && !HasEdge(joined == first ? last : first, v))
        mLost.emplace_back(joined == first ? last : first, v);
    if (through || joined != kNone) {
        mSplits[static_cast<std::size_t>(id)] = 0;
        return;
    }
    if (Through)
        ++mSplits[static_cast<std::size_t>(id)];
    mLast = mVertexCell[static_cast<std::size_t>(first)];
    const Cell seed = Locate(v);
    if (seed == kNone || !InsertVertex(v, seed))
        plc_fail(named + " cannot be split");
    for (const Vertex end : {first, last})
        if (!HasEdge(end, v))
            mLost.emplace_back(end, v);
}

// Fill the polygon `rArc` around the edge `P Q` with triangles, each making a
// positive cell with P and one with Q. `rArc`'s last and first corners join too.
// `Turn` is the side of its triangles, wound as it is, that P lies on.
bool TetPlc::FillRing(const std::vector<Vertex>& rArc, Vertex P, Vertex Q, int Turn,
                      std::vector<Tet>& rMade) const {
    const std::size_t n = rArc.size();
    const auto cells = [&](Vertex X, Vertex Y, Vertex Z, std::array<Tet, 2>& rT) {
        rT = {Tet{X, Y, Z, P}, Tet{X, Z, Y, Q}};
        if (Turn < 0)
            rT = {Tet{X, Z, Y, P}, Tet{X, Y, Z, Q}};
        return Orient(X, Y, Z, P) == Turn && Orient(X, Y, Z, Q) == -Turn;
    };
    // split[i][j]: the corner that completes the triangle on i and j; the
    // first that will do, or, once the surface is in, the one that leaves the
    // greatest least angle.
    const bool choose = mNumComponents > 0;
    std::vector<std::size_t> split(n * n, 0);
    std::vector<double> least(n * n, 180.0);
    std::array<Tet, 2> pair{};
    for (std::size_t span = 2; span < n; ++span)
        for (std::size_t i = 0; i + span < n; ++i) {
            const std::size_t at = i * n + i + span;
            for (std::size_t k = i + 1; k < i + span && (choose || split[at] == 0); ++k) {
                const std::size_t near = i * n + k, far = k * n + i + span;
                double angle = std::min(least[near], least[far]);
                if ((k > i + 1 && split[near] == 0) || (k + 1 < i + span && split[far] == 0) ||
                    (split[at] != 0 && angle <= least[at]) ||
                    !cells(rArc[i], rArc[k], rArc[i + span], pair))
                    continue;
                if (choose)
                    angle = std::min({angle, Angle(pair[0]), Angle(pair[1])});
                if (split[at] == 0 || angle > least[at]) {
                    split[at] = k;
                    least[at] = angle;
                }
            }
        }
    if (n < 3 || split[n - 1] == 0)
        return false;
    std::vector<std::pair<std::size_t, std::size_t>> stack{{0, n - 1}};
    while (!stack.empty()) {
        const auto [i, j] = stack.back();
        stack.pop_back();
        if (j - i < 2)
            continue;
        const std::size_t k = split[i * n + j];
        cells(rArc[i], rArc[k], rArc[j], pair);
        rMade.insert(rMade.end(), pair.begin(), pair.end());
        stack.emplace_back(i, k);
        stack.emplace_back(k, j);
    }
    return true;
}

// The corners of the cells around an edge, in order from `From`; each cell of
// `rRing`, turned to match, joins one to the next. False for an open ring or a
// long one.
bool TetPlc::RingOf(Vertex P, Vertex Q, Vertex From, std::vector<Cell>& rRing,
                    std::vector<Vertex>& rLoop, int& rSwing) const {
    if (rRing.size() > 30)
        return false;
    const auto others = [&](Cell C) {
        std::array<Vertex, 2> out{};
        std::size_t n = 0;
        for (const Vertex v : V(C))
            if (v != P && v != Q)
                out[n++] = v;
        return out;
    };
    rLoop.assign(1, From);
    const auto last = others(rRing.back());
    if (last[0] != From && last[1] != From)
        std::rotate(rRing.begin(), rRing.begin() + 1, rRing.end());
    for (const Cell r : rRing) {
        const auto v = others(r);
        if (v[0] != rLoop.back() && v[1] != rLoop.back())
            return false;
        rLoop.push_back(v[0] == rLoop.back() ? v[1] : v[0]);
    }
    rLoop.pop_back();
    const auto end = others(rRing.back());
    if (end[0] != From && end[1] != From)
        return false;
    rSwing = 0;
    for (std::size_t i = 0; i < rLoop.size() && rSwing == 0; ++i) {
        const Vertex x = rLoop[i], y = rLoop[(i + 1) % rLoop.size()];
        if (x != kInfinite && y != kInfinite)
            rSwing = -Orient(P, Q, x, y);
    }
    return true;
}

// Take the edge `P Q` out by filling the ring around it, with the edge `A B`
// when both are on the ring. When that cannot be done, first take out edges
// from P or Q to the ring, `Depth` levels of them, which shortens it.
// What the tetrahedra around the edge P Q, from `First` on, are to be replaced by for
// it to go, and A B to be there when they are corners.
TetPlc::Refilled TetPlc::Refill(Cell First, Vertex P, Vertex Q, Vertex A, Vertex B,
                                std::vector<Cell>& rRing, std::vector<Vertex>& rLoop,
                                std::vector<Tet>& rMade) const {
    AroundEdge(First, P, Q, rRing);
    Vertex from = A;
    if (SlotOf(First, A) < 0)
        for (const Vertex v : V(First))
            if (v != P && v != Q && v != kInfinite)
                from = v;
    int turn = 0;
    if (!RingOf(P, Q, from, rRing, rLoop, turn))
        return Refilled::Never;
    // A wall on the edge holds it.
    for (const Cell r : rRing)
        for (int k = 0; k < 4; ++k)
            if (mWall[Slot(r, k)] != kNone && V(r)[static_cast<std::size_t>(k)] != P &&
                V(r)[static_cast<std::size_t>(k)] != Q)
                return Refilled::Never;
    rMade.clear();
    std::vector<Vertex> cut = rLoop;
    bool fine = true;
    const auto infinite = std::find(cut.begin(), cut.end(), kInfinite);
    const bool hull = infinite != cut.end();
    if (hull) {
        // An edge of the hull goes only within a plane; the ghosts over
        // the other diagonal keep the winding of those there now.
        std::rotate(cut.begin(), infinite, cut.end());
        cut.erase(cut.begin());
        const Vertex x = cut.front(), y = cut.back();
        if (Orient(P, Q, x, y) != 0)
            return Refilled::Never;
        for (const Cell r : rRing) {
            if (SlotOf(r, kInfinite) < 0 || SlotOf(r, x) < 0)
                continue;
            for (const Vertex drop : {P, Q}) {
                rMade.push_back(V(r));
                rMade.back()[static_cast<std::size_t>(SlotOf(r, drop))] = y;
            }
        }
    }
    const auto at = std::find(cut.begin(), cut.end(), A);
    const auto to = std::find(cut.begin(), cut.end(), B);
    if (at == cut.end() || to == cut.end()) {
        fine = FillRing(cut, P, Q, turn, rMade);
    } else {
        // The new edge, and a polygon on each side of it (none on one
        // side when it is the hull's own diagonal).
        const auto lo = std::min(at, to), hi = std::max(at, to);
        const std::vector<Vertex> inner(lo, hi + 1);
        std::vector<Vertex> outer(hi, cut.end());
        outer.insert(outer.end(), cut.begin(), lo + 1);
        for (const auto& r_arc : {inner, outer})
            fine = fine && (r_arc.size() > 2 ? FillRing(r_arc, P, Q, turn, rMade) : hull);
    }
    if (fine && mNumComponents > 0 && !AllOver(rMade, Worst(rRing)))
        return Refilled::Never;
    return fine ? Refilled::Yes : Refilled::NotYet;
}

bool TetPlc::RemoveEdge(Cell C, Vertex P, Vertex Q, Vertex A, Vertex B, int Depth) {
    if (mSegmentOf.count(EdgeKey(P, Q)))
        return false;
    std::vector<Cell> ring;
    std::vector<Vertex> loop;
    std::vector<Tet> made;
    for (int round = 0; round < 8; ++round) {
        Cell first = C;
        if (round > 0) {
            // The last with A, of which there are two at most, or the first.
            first = kNone;
            int with = 0;
            FirstInStar(P, [&](Cell X) {
                if (SlotOf(X, Q) < 0)
                    return false;
                const bool both = A != kFree && SlotOf(X, A) >= 0;
                if (both || first == kNone)
                    first = X;
                with += both ? 1 : 0;
                return A == kFree || with == 2;
            });
            if (first == kNone)
                return true;  // gone with another
        }
        const Refilled refilled = Refill(first, P, Q, A, B, ring, loop, made);
        if (refilled == Refilled::Never)
            return false;
        if (refilled == Refilled::Yes) {
            Swap(ring, made);
            return true;
        }
        // Any change under way makes this ring stale, one that led nowhere too.
        const std::int64_t before = mNumReplaced;
        for (std::size_t i = 0; i < loop.size() && Depth > 0 && mNumReplaced == before; ++i)
            for (const Vertex end : {P, Q})
                if (loop[i] != A && loop[i] != B && loop[i] != kInfinite && mNumReplaced == before)
                    RemoveEdge(ring[i], end, loop[i], kFree, kFree, Depth - 1);
        if (mNumReplaced == before)
            return false;
    }
    return false;
}

// One flip at the first thing the segment from `A` to `B` crosses, a facet or
// an edge, after which it crosses less. False when that flip cannot be made.
bool TetPlc::FlipTo(Vertex A, Vertex B, int Depth) {
    int own = 0;
    Tri f{};
    std::array<int, 3> o{};
    const Cell c = FirstInStar(A, [&](Cell C) {
        if (GhostSlot(C) >= 0)
            return false;
        own = SlotOf(C, A);
        f = Facet(C, own);
        if (Orient(f[0], f[1], f[2], B) >= 0)
            return false;
        for (std::size_t k = 0; k < 3; ++k) {
            o[k] = Orient(f[k], f[(k + 1) % 3], B, A);
            if (o[k] < 0)
                return false;
        }
        return true;
    });
    if (c == kNone)
        return false;
    const auto zeros = std::count(o.begin(), o.end(), 0);
    if (zeros == 0) {
        const std::int32_t across = mLinks[Slot(c, own)];
        if (mWall[Slot(c, own)] != kNone)
            return false;
        const Vertex x = V(across / 4)[static_cast<std::size_t>(across % 4)];
        std::vector<Tet> made;
        for (std::size_t k = 0; k < 3; ++k) {
            made.push_back({f[k], f[(k + 1) % 3], x, A});
            if (x == kInfinite || Orient(f[k], f[(k + 1) % 3], x, A) <= 0)
                return false;
        }
        Swap({c, across / 4}, made);
        return true;
    }
    if (zeros != 1)
        return false;
    const auto e = static_cast<std::size_t>(std::find(o.begin(), o.end(), 0) - o.begin());
    const Vertex p = f[e], q = f[(e + 1) % 3];
    if (mSegmentOf.count(EdgeKey(p, q)))
        return false;
    return RemoveEdge(c, p, q, A, B, Depth);
}

// Change the edge `P Q` for the other diagonal of the two facets on it in the
// plane of `A`, where the segment `A B` crosses it. A side of that plane whose
// part of the ring cannot be filled gets a point near where the diagonals
// cross, which sees all of it: every cell there is around `P Q`.
bool TetPlc::SwapDiagonal(Cell C, Vertex P, Vertex Q, Vertex A) {
    if (mSegmentOf.count(EdgeKey(P, Q)))
        return false;
    std::vector<Cell> ring;
    std::vector<Vertex> loop;
    AroundEdge(C, P, Q, ring);
    Vertex from = kNone;
    for (const Vertex v : V(C))
        if (v != P && v != Q)
            from = v;
    int turn = 0;
    if (!RingOf(P, Q, from, ring, loop, turn))
        return false;
    const std::size_t n = loop.size();
    Vertex off = kInfinite;
    for (const Vertex v : loop)
        if (off == kInfinite && v != kInfinite && Orient(P, Q, A, v) != 0)
            off = v;
    if (off == kInfinite)
        return false;
    std::array<std::size_t, 2> at{n, n};
    const int near = Orient(P, Q, off, A);
    for (std::size_t i = 0; i < n; ++i)
        if (loop[i] != kInfinite && Orient(P, Q, A, loop[i]) == 0)
            at[Orient(P, Q, off, loop[i]) == near ? 0 : 1] = i;
    if (at[0] == n || at[1] == n)
        return false;
    std::sort(at.begin(), at.end());
    const Vertex x = loop[at[0]], y = loop[at[1]];
    if (Orient(x, y, off, P) * Orient(x, y, off, Q) >= 0)
        return false;
    // Where they cross.
    const Vec3 p = mPoints[static_cast<std::size_t>(P)], q = mPoints[static_cast<std::size_t>(Q)];
    const Vec3 a = mPoints[static_cast<std::size_t>(x)], b = mPoints[static_cast<std::size_t>(y)];
    const Vec3 u = vec3_sub(b, a), w = vec3_sub(q, p);
    const Vec3 normal = vec3_cross(u, w);
    const double t = vec3_dot(vec3_cross(vec3_sub(p, a), w), normal) / vec3_dot(normal, normal);
    const Vec3 middle = vec3_add(a, vec3_scale(u, t));
    std::vector<Tet> made;
    const std::size_t keep = mPoints.size();
    for (const bool outer : {false, true}) {
        // The corners from x round to y, or on from y to x.
        std::vector<Vertex> arc;
        const std::size_t first = at[outer ? 1 : 0], last = at[outer ? 0 : 1];
        for (std::size_t i = first;; i = (i + 1) % n) {
            arc.push_back(loop[i]);
            if (i == last)
                break;
        }
        if (arc.size() < 3)
            return false;
        if (std::find(arc.begin(), arc.end(), kInfinite) != arc.end()) {
            if (arc.size() > 3)
                return false;
            const Cell ghost = ring[first];
            for (const Vertex drop : {P, Q}) {
                made.push_back(V(ghost));
                made.back()[static_cast<std::size_t>(SlotOf(ghost, drop))] = arc.back();
            }
            continue;
        }
        if (FillRing(arc, P, Q, turn, made))
            continue;
        std::vector<Tri> faces;
        for (std::size_t i = first; i != last; i = (i + 1) % n)
            for (const Vertex end : {P, Q})
                faces.push_back(Facet(ring[i], SlotOf(ring[i], end)));
        const Vertex inner = *std::find_if(arc.begin() + 1, arc.end(),
                                           [&](Vertex I) { return Orient(P, Q, A, I) != 0; });
        for (const Vertex end : {P, Q})
            faces.push_back(Orient(x, y, end, inner) > 0 ? Tri{x, y, end} : Tri{y, x, end});
        const double way = vec3_dot(normal, vec3_sub(mPoints[static_cast<std::size_t>(inner)], p));
        const Vec3 inward =
            vec3_scale(normal, (way > 0.0 ? 1.0 : -1.0) / std::sqrt(vec3_dot(normal, normal)));
        const Vertex fresh = AddVertex(middle, -1);
        if (PlaceInside(fresh, middle, faces, inward) < 0.0) {
            Forget(keep);
            return false;
        }
        for (const Tri& f : faces)
            made.push_back({f[0], f[1], f[2], fresh});
    }
    mCounts.mPointsMovedIn += static_cast<std::int64_t>(mPoints.size() - keep);
    Swap(ring, made);
    return true;
}

void TetPlc::ForgetEdgePoint() {
    mEdgePoints.pop_back();
    Forget(mPoints.size() - 1);
}

void TetPlc::Forget(std::size_t Keep) {
    mPoints.resize(Keep);
    mEdgePointOf.resize(Keep);
    mInputOf.resize(Keep);
    mRank.resize(Keep);
    mSerialOf.resize(Keep);
    mFlatsOf.resize(std::min(mFlatsOf.size(), Keep));
    mVertexCell.resize(Keep);
    mTouched.resize(Keep);
}

// One flip of anything the segment crosses between its ends, in order from A.
// In a plane the edges next to the ends can be the ones that must go last.
bool TetPlc::FlipBetween(Vertex A, Vertex B, int Depth, bool Points) {
    std::vector<Cell> cells, ring;
    ++mRound;
    const std::uint32_t seen = mRound;
    const auto visit = [&](Cell C) {
        if (GhostSlot(C) < 0 && mStamp[static_cast<std::size_t>(C)] != seen) {
            mStamp[static_cast<std::size_t>(C)] = seen;
            cells.push_back(C);
        }
    };
    for (const Cell c : Star(A)) {
        if (GhostSlot(c) >= 0)
            continue;
        const Tri f = Facet(c, SlotOf(c, A));
        if (Orient(f[0], f[1], f[2], B) < 0 && Orient(f[0], f[1], B, A) >= 0 &&
            Orient(f[1], f[2], B, A) >= 0 && Orient(f[2], f[0], B, A) >= 0)
            visit(c);
    }
    std::vector<std::array<Vertex, 2>> edges;
    for (std::size_t i = 0; i < cells.size() && cells.size() < 400; ++i) {
        const Cell c = cells[i];
        if (SlotOf(c, B) >= 0)
            continue;
        const Tet v = V(c);
        for (const auto& r_e : kPlcEdge) {
            const Vertex p = v[static_cast<std::size_t>(r_e[0])];
            const Vertex q = v[static_cast<std::size_t>(r_e[1])];
            if (p == A || q == A ||
                std::find(edges.begin(), edges.end(),
                          std::array<Vertex, 2>{std::min(p, q), std::max(p, q)}) != edges.end() ||
                !Cross(p, q, A, B, v))
                continue;
            edges.push_back({std::min(p, q), std::max(p, q)});
            AroundEdge(c, p, q, ring);
            for (const Cell r : ring)
                visit(r);
        }
        for (int k = 0; k < 4; ++k)
            if (const Tri f = Facet(c, k);
                std::find(f.begin(), f.end(), A) == f.end() && Pierces(A, B, f))
                visit(mLinks[Slot(c, k)] / 4);
    }
    for (const auto& r_edge : edges) {
        const Cell c = FirstInStar(
            r_edge[0], [&](Cell C) { return GhostSlot(C) < 0 && SlotOf(C, r_edge[1]) >= 0; });
        if (c != kNone && (Points ? SwapDiagonal(c, r_edge[0], r_edge[1], A)
                                  : RemoveEdge(c, r_edge[0], r_edge[1], A, B, Depth)))
            return true;
    }
    return false;
}

// Flips until the edge is there.
bool TetPlc::FlipIn(Vertex A, Vertex B, int Depth, bool Points) {
    for (int k = 0; k < 24; ++k) {
        if (!FlipTo(A, B, Depth) && !FlipTo(B, A, Depth) &&
            !(Points && FlipBetween(A, B, Depth, true)))
            return false;
        if (HasEdge(A, B))
            return true;
    }
    return false;
}

// Flip a piece of a triangle in: its missing sides, then away whatever edges
// pierce it.
bool TetPlc::FlipIn(const Tri& rT) {
    for (std::size_t k = 0; k < 3; ++k)
        if (!HasEdge(rT[k], rT[(k + 1) % 3]) && !FlipIn(rT[k], rT[(k + 1) % 3], 1, true))
            return false;
    for (int round = 0; round < 30; ++round) {
        if (FindFacet(rT) != kNone)
            return true;
        bool done = false;
        for (std::size_t k = 0; k < 3 && !done; ++k) {
            const Vertex a = rT[k], b = rT[(k + 1) % 3];
            for (const Cell c : Star(a)) {
                if (SlotOf(c, b) < 0 || GhostSlot(c) >= 0)
                    continue;
                std::array<Vertex, 2> o{};
                std::size_t n = 0;
                for (const Vertex x : V(c))
                    if (x != a && x != b)
                        o[n++] = x;
                if (!Pierces(o[0], o[1], rT))
                    continue;
                done = RemoveEdge(c, o[0], o[1], kFree, kFree, kMaxDepth);
                break;
            }
        }
        if (!done)
            return false;
    }
    return false;
}

// Long edges side by side, each with an end in common with the next, are in one
// another's way as long as their points are at different heights: a point level with
// the middle of the next edge's piece keeps it from being an edge of the mesh. Two
// edges from one point have theirs level at equal distances from it. So the edges
// that such a strip or fan is made of get one measure along them all, passed on
// from each to the next at the end they share, and points where that is a multiple
// of a step. Strips the same way begin with the measure along one direction, so that
// theirs are level too, about: two walls close together.
void TetPlc::PlanLevels(std::size_t From) {
    std::vector<std::int32_t> seeds, others;
    for (std::size_t i = From; i < mLost.size(); ++i) {
        const auto [a, b] = mLost[i];
        const auto it = mSegmentOf.find(EdgeKey(a, b));
        if (it != mSegmentOf.end())
            (Crossings(a, b).size() > kStallCrossings ? seeds : others).push_back(it->second);
    }
    std::sort(seeds.begin(), seeds.end());
    std::sort(others.begin(), others.end());
    const std::size_t deep = seeds.size();
    seeds.insert(seeds.end(), others.begin(), others.end());
    std::unordered_map<Vertex, std::vector<std::int32_t>> at;
    for (std::size_t s = 0; s < mSegments.size(); ++s)
        for (const Vertex v : {mSegments[s].mA, mSegments[s].mB})
            at[v].push_back(static_cast<std::int32_t>(s));
    const auto along = [&](std::int32_t S) {
        const Segment& r_s = mSegments[static_cast<std::size_t>(S)];
        return vec3_sub(mPoints[static_cast<std::size_t>(r_s.mB)],
                        mPoints[static_cast<std::size_t>(r_s.mA)]);
    };
    // The measure where each edge starts, and whether it falls from there on.
    struct Measure {
        double mStart = 0.0;
        bool mFalls = false;
        bool mKnown = false;
    };
    std::vector<Measure> measure(mSegments.size());
    std::vector<std::pair<Vec3, double>> ways;  // with the length of the edge each is from
    for (std::size_t n = 0; n < seeds.size(); ++n) {
        const std::int32_t seed = seeds[n];
        Measure& r_first = measure[static_cast<std::size_t>(seed)];
        if (r_first.mKnown)
            continue;
        const Vec3 first = along(seed);
        const double size = std::sqrt(vec3_norm_sq(first));
        auto way = std::find_if(ways.begin(), ways.end(), [&](const auto& rW) {
            return std::fabs(vec3_dot(rW.first, first)) >= kLevelCos * size;
        });
        if (n >= deep && (way == ways.end() || size < kLevelShorter * way->second))
            continue;
        if (way == ways.end())
            way = ways.insert(ways.end(), {vec3_scale(first, 1.0 / size), size});
        r_first.mStart = vec3_dot(
            way->first,
            mPoints[static_cast<std::size_t>(mSegments[static_cast<std::size_t>(seed)].mA)]);
        r_first.mFalls = vec3_dot(way->first, first) < 0.0;
        r_first.mKnown = true;
        std::vector<std::int32_t> strip{seed};
        double longest = 0.0;
        // NOLINTNEXTLINE(modernize-loop-convert): the strip grows
        for (std::size_t i = 0; i < strip.size(); ++i) {
            const std::int32_t s = strip[i];
            const Segment& r_s = mSegments[static_cast<std::size_t>(s)];
            const Measure own = measure[static_cast<std::size_t>(s)];
            const Vec3 e = along(s);
            const double length = std::sqrt(vec3_norm_sq(e));
            longest = std::max(longest, length);
            for (const Vertex v : {r_s.mA, r_s.mB}) {
                const double here =
                    v == r_s.mA ? own.mStart : own.mStart + (own.mFalls ? -length : length);
                for (const std::int32_t other : at[v]) {
                    Measure& r_other = measure[static_cast<std::size_t>(other)];
                    if (r_other.mKnown)
                        continue;
                    const Vec3 f = along(other);
                    const double its = std::sqrt(vec3_norm_sq(f));
                    const bool starts = mSegments[static_cast<std::size_t>(other)].mA == v;
                    // Both away from the point they share.
                    const double cosine = ((v == r_s.mA) == starts ? 1.0 : -1.0) * vec3_dot(e, f);
                    if (its < kLevelShorter * length || cosine < kLevelCos * its * length)
                        continue;
                    r_other.mKnown = true;
                    r_other.mFalls = (v == r_s.mA) == starts ? own.mFalls : !own.mFalls;
                    r_other.mStart = starts ? here : here - (r_other.mFalls ? -its : its);
                    strip.push_back(other);
                }
            }
        }
        const double step = std::exp2(std::floor(std::log2(longest / kLevelsPerEdge)));
        for (const std::int32_t s : strip) {
            const Measure& r_m = measure[static_cast<std::size_t>(s)];
            const double length = std::sqrt(vec3_norm_sq(along(s)));
            const double low = r_m.mFalls ? r_m.mStart - length : r_m.mStart;
            const double high = low + length;
            // The edges at an end are as long as the next ends are away, about.
            const auto room = [&](Vertex V) {
                double least = step;
                for (const std::int32_t other : at[V])
                    least = std::min(least, std::sqrt(vec3_norm_sq(along(other))));
                return least;
            };
            const Segment& r_s = mSegments[static_cast<std::size_t>(s)];
            const double at_low = room(r_m.mFalls ? r_s.mB : r_s.mA);
            const double at_high = room(r_m.mFalls ? r_s.mA : r_s.mB);
            std::vector<double> parts;
            const auto put = [&](double X, double Size) {  // not next to an end
                if (X > low + 0.25 * Size && X < high - 0.25 * Size)
                    parts.push_back((r_m.mFalls ? r_m.mStart - X : X - low) / length);
            };
            // Halved until it is no longer than twice as far from each end.
            std::vector<std::array<double, 2>> todo;
            const double from = std::floor(low / step);
            const auto steps = static_cast<int>(std::ceil(high / step) - from);
            todo.reserve(static_cast<std::size_t>(std::max(steps, 0)));
            for (int i = 0; i < steps; ++i)
                todo.push_back({step * (from + i), step});
            while (!todo.empty()) {
                const auto [x, wide] = todo.back();
                todo.pop_back();
                const double below = std::max(x - low, 0.0), above = std::max(high - x - wide, 0.0);
                if (x + wide > low && x < high &&
                    ((wide > 2.0 * below && wide > at_low) ||
                     (wide > 2.0 * above && wide > at_high))) {
                    todo.push_back({x, 0.5 * wide});
                    todo.push_back({x + 0.5 * wide, 0.5 * wide});
                    continue;
                }
                put(x, wide);
            }
            std::sort(parts.begin(), parts.end());
            mPlanned.emplace_back(s, std::move(parts));
        }
    }
}

void TetPlc::RecoverEdges() {
    std::vector<std::uint64_t> have;
    for (const Tet& r_cell : mCells)
        for (const auto& r_e : kPlcEdge) {
            const Vertex p = r_cell[static_cast<std::size_t>(r_e[0])];
            const Vertex q = r_cell[static_cast<std::size_t>(r_e[1])];
            if (p != kInfinite && q != kInfinite && p < q)
                have.push_back(EdgeKey(p, q));
            else if (p != kInfinite && q != kInfinite)
                have.push_back(EdgeKey(q, p));
        }
    std::sort(have.begin(), have.end());
    for (const Segment& s : mSegments)
        if (s.mChain.size() == 2 &&
            !std::binary_search(have.begin(), have.end(), EdgeKey(s.mA, s.mB)))
            mLost.emplace_back(s.mA, s.mB);
    mCounts.mMissingEdges = static_cast<std::int64_t>(mLost.size());
    // Flips first, while a pass puts a tenth of what is missing in; then points,
    // flipping again after each, since the pieces of an edge cross less.
    for (int depth = 0; mFlips && depth <= kMaxDepth; ++depth)
        for (std::size_t before = 0;
             !mLost.empty() && (before == 0 || 10 * mLost.size() < 9 * before);) {
            before = mLost.size();
            mLost.erase(std::remove_if(mLost.begin(), mLost.end(),
                                       [&](const auto& rE) {
                                           return HasEdge(rE.first, rE.second) ||
                                                  FlipIn(rE.first, rE.second, std::min(depth, 1),
                                                         depth > 1);
                                       }),
                        mLost.end());
        }
    // Long needles side by side can go on cutting one another.
    std::size_t limit = static_cast<std::size_t>(mMayRestart ? 0 : mCounts.mEdgePoints) + 20000 +
                        (mFlips ? 2 * mLost.size() : 10 * mSegments.size());
    // That shows long before: each round over the pieces that are missing should
    // leave fewer of them. In all the models of the plan's gate it does, with under
    // a hundred left after eight rounds, but for one. There most pieces cross
    // hundreds of facets and every round takes a sliver off their ends; from then on
    // those are halved, until so few are in the way that a cavity can be dug.
    mStalled = false;
    std::vector<std::size_t> missing;
    std::size_t round_end = 0;
    // NOLINTNEXTLINE(modernize-loop-convert): a split adds to the list
    for (std::size_t i = 0; i < mLost.size(); ++i) {
        if (i == round_end) {
            round_end = mLost.size();
            missing.push_back(round_end - i);
            const std::size_t n = missing.size();
            progress_checkpoint(0.0, "tetrahedralize:surface");
            const std::size_t before = n > kStallRounds ? missing[n - 1 - kStallRounds] : 0;
            const bool many = mFlips && !mStalled && missing.back() >= kStallMissing;
            if (many && mMayRestart && 10 * missing.back() >= 9 * before && before > 0) {
                PlanLevels(i);
                if (!mPlanned.empty())
                    return;
            }
            if (many && missing.back() >= before && before > 0) {
                mStalled = true;
                mSplits.assign(mSplits.size(), 0);
                limit = 20000 + 10 * mSegments.size();
            }
        }
        const auto [a, b] = mLost[i];
        const auto it = mSegmentOf.find(EdgeKey(a, b));
        if (it == mSegmentOf.end())
            continue;  // split meanwhile
        bool there = false;
        Vertex in_the_way = kNone;
        for (const Cell c : Star(a))
            for (const Vertex x : V(c)) {
                there = there || x == b;
                if (x != a && x != b && x != kInfinite && Between(a, x, b)) {
                    in_the_way = x;
                    if (Free(x))
                        continue;
                    const Segment& s = mSegments[static_cast<std::size_t>(it->second)];
                    plc_refuse("a point of the surface lies on the edge between triangles " +
                               std::to_string(s.mTriangles[0]) + " and " +
                               std::to_string(s.mTriangles[1]));
                }
            }
        if (in_the_way != kNone) {
            // One put inside earlier, just here: across the edge's least axis.
            const Vec3 ab = vec3_sub(mPoints[static_cast<std::size_t>(b)],
                                     mPoints[static_cast<std::size_t>(a)]);
            Vec3 axis{};
            axis[static_cast<std::size_t>(
                std::min_element(ab.begin(), ab.end(),
                                 [](double X, double Y) { return std::fabs(X) < std::fabs(Y); }) -
                ab.begin())] = 1.0;
            StepAside(in_the_way, vec3_cross(ab, axis));
        }
        if (there || (mFlips && FlipIn(a, b, 1, true)))
            continue;
        if (static_cast<std::size_t>(mCounts.mEdgePoints) > limit)
            plc_refuse("the surface's edges take more than " + std::to_string(limit) +
                       " points to recover");
        // Pieces that get shorter and shorter run into what stays in place.
        const Segment& r_segment = mSegments[static_cast<std::size_t>(it->second)];
        if (mFlips && !mStalled &&
            (static_cast<std::size_t>(mSplits[static_cast<std::size_t>(it->second)]) >
                 (mLeveled ? kMaxSplitsLeveled : kMaxSplits) ||
             r_segment.mChain.size() > kMaxChain)) {
            mLostEdges.insert(it->second);
            continue;
        }
        SplitSubsegment(a, b, mFlips);
    }
    mLost.clear();
}

std::vector<TetPlc::Vertex> TetPlc::Outline(std::int32_t T) const {
    const auto t = static_cast<std::size_t>(T);
    std::vector<Vertex> out;
    for (std::size_t k = 0; k < 3; ++k) {
        const auto& r_chain = mSegments[static_cast<std::size_t>(mTriangleSegments[t][k])].mChain;
        const std::size_t n = r_chain.size();
        const bool forward = r_chain.front().second == mTriangles[t][k];
        for (std::size_t i = 0; i + 1 < n; ++i)
            out.push_back(r_chain[forward ? i : n - 1 - i].second);
    }
    return out;
}

// The triangles a surface triangle is split into by the points on its edges.
std::vector<TetPlc::Tri> TetPlc::SplitTriangle(const std::vector<Vertex>& rOutline) const {
    if (rOutline.size() == 3)
        return {{rOutline[0], rOutline[1], rOutline[2]}};
    if (mFlips) {
        // Diagonals the mesh has, flips having put them there: along each. Which of
        // the outline's points have an edge to which, once for all its pieces.
        std::vector<std::pair<Vertex, std::size_t>> place;
        for (std::size_t i = 0; i < rOutline.size(); ++i)
            place.emplace_back(rOutline[i], i);
        std::sort(place.begin(), place.end());
        std::vector<std::vector<std::size_t>> after(rOutline.size());
        for (std::size_t i = 0; i < rOutline.size(); ++i) {
            for (const Cell c : Star(rOutline[i]))
                for (const Vertex x : V(c)) {
                    const auto it = std::lower_bound(place.begin(), place.end(),
                                                     std::make_pair(x, std::size_t{0}));
                    if (it != place.end() && it->first == x && it->second > i)
                        after[i].push_back(it->second);
                }
            std::sort(after[i].begin(), after[i].end());
            after[i].erase(std::unique(after[i].begin(), after[i].end()), after[i].end());
        }
        std::vector<Tri> out;
        std::vector<std::size_t> whole(rOutline.size());
        std::iota(whole.begin(), whole.end(), std::size_t{0});
        std::vector<std::vector<std::size_t>> stack{std::move(whole)};
        std::vector<std::size_t> at(rOutline.size());
        while (!stack.empty()) {
            const std::vector<std::size_t> part = std::move(stack.back());
            stack.pop_back();
            std::fill(at.begin(), at.end(), 0);
            for (std::size_t k = 0; k < part.size(); ++k)
                at[part[k]] = k;
            std::size_t i = 0, j = 0;
            for (; part.size() > 3 && i + 2 < part.size() && j == 0; ++i)
                for (const std::size_t to : after[part[i]])
                    if (j == 0 && at[to] >= i + 2 && !(i == 0 && at[to] + 1 == part.size()))
                        j = at[to];
            if (j == 0) {
                std::vector<Vertex> outline;
                outline.reserve(part.size());
                for (const std::size_t k : part)
                    outline.push_back(rOutline[k]);
                const std::vector<Tri> pieces = Delaunay(outline);
                out.insert(out.end(), pieces.begin(), pieces.end());
                continue;
            }
            --i;
            const auto from = [&](std::size_t K) {
                return part.begin() + static_cast<std::ptrdiff_t>(K);
            };
            std::vector<std::size_t> rest(from(0), from(i + 1));
            rest.insert(rest.end(), from(j), part.end());
            stack.push_back(std::move(rest));
            stack.emplace_back(from(i), from(j + 1));
        }
        return out;
    }
    return Delaunay(rOutline);
}

// The Delaunay triangles of the outline's points, in the surface triangle's
// plane: the circle of three is where any sphere through them and a fourth
// point off the plane cuts it, and the perturbation agrees, the fourth point's
// cofactor being zero.
std::vector<TetPlc::Tri> TetPlc::Delaunay(const std::vector<Vertex>& rOutline) const {
    if (rOutline.size() == 3)
        return {{rOutline[0], rOutline[1], rOutline[2]}};
    std::vector<Tri> out;
    Vertex off = kNone;
    std::size_t third = 2;
    for (; third < rOutline.size() && off == kNone; ++third)
        for (const Cell c : Star(rOutline[0]))
            for (const Vertex x : V(c))
                if (off == kNone && x != kInfinite && x != rOutline[0] && x != rOutline[1] &&
                    x != rOutline[third] &&
                    Orient(rOutline[0], rOutline[1], rOutline[third], x) != 0)
                    off = x;
    if (off == kNone)
        plc_refuse("a triangle of the surface has no area");
    std::vector<std::pair<std::size_t, std::size_t>> stack{{0, rOutline.size() - 1}};
    while (!stack.empty()) {
        const auto [i, j] = stack.back();
        stack.pop_back();
        if (j - i < 2)
            continue;
        std::size_t best = 0;
        Tet ball{};
        for (std::size_t k = i + 1; k < j; ++k) {
            const int o = Orient(rOutline[i], rOutline[j], rOutline[k], off);
            if (o == 0)
                continue;
            if (best == 0 || InSphere(ball, rOutline[k])) {
                best = k;
                ball = {rOutline[i], rOutline[j], rOutline[k], off};
                if (o < 0)
                    std::swap(ball[0], ball[1]);
            }
        }
        if (best == 0)
            plc_refuse("a triangle of the surface has no area");
        out.push_back({rOutline[i], rOutline[best], rOutline[j]});
        stack.emplace_back(i, best);
        stack.emplace_back(best, j);
    }
    return out;
}

bool TetPlc::Pierces(Vertex P, Vertex Q, const Tri& rT) const {
    if (Orient(rT[0], rT[1], rT[2], P) * Orient(rT[0], rT[1], rT[2], Q) >= 0)
        return false;
    const int a = Orient(P, Q, rT[0], rT[1]);
    const int b = Orient(P, Q, rT[1], rT[2]);
    if (a * b < 0)
        return false;
    const int c = Orient(P, Q, rT[2], rT[0]);
    return a * c >= 0 && b * c >= 0;
}

void TetPlc::RecoverTriangle(std::int32_t T) {
    if (!RecoverOnce(T).empty() && !RecoverByPoints(T))
        mOutOfReach.push_back(T);
}

void TetPlc::AddWall(std::int32_t At, std::int32_t T) {
    for (const std::int32_t slot : {At, mLinks[static_cast<std::size_t>(At)]}) {
        std::int32_t& r_wall = mWall[static_cast<std::size_t>(slot)];
        if (r_wall != kNone && r_wall != T)
            plc_refuse("triangles " +
                       std::to_string(mTriangleInput[static_cast<std::size_t>(r_wall)]) + " and " +
                       std::to_string(mTriangleInput[static_cast<std::size_t>(T)]) + " overlap");
        r_wall = T;
    }
}

// Point after point on the triangle, where an edge of the mesh crosses it: each
// takes that edge out, and its own edges cross nothing. `Finish` moves them in.
bool TetPlc::RecoverByPoints(std::int32_t T) {
    const Tri t = mTriangles[static_cast<std::size_t>(T)];
    const Vec3 a = mPoints[static_cast<std::size_t>(t[0])];
    const Vec3 ab = vec3_sub(mPoints[static_cast<std::size_t>(t[1])], a);
    const Vec3 ac = vec3_sub(mPoints[static_cast<std::size_t>(t[2])], a);
    const Vec3 normal = vec3_cross(ab, ac);
    const double square = vec3_dot(normal, normal);
    std::vector<Vertex> on = Outline(T);
    const std::size_t corners = on.size();
    mSpare = true;
    std::vector<Cell> ring;
    // A crossing edge is opposite one of the points on the triangle in a cell.
    for (std::size_t i = 0; i < on.size(); ++i)
        for (bool found = true; found;) {
            found = false;
            for (const Cell c : Star(on[i])) {
                if (GhostSlot(c) >= 0)
                    continue;
                for (const auto& r_e : kPlcEdge) {
                    const Vertex p = V(c)[static_cast<std::size_t>(r_e[0])];
                    const Vertex q = V(c)[static_cast<std::size_t>(r_e[1])];
                    if (!Pierces(p, q, t))
                        continue;
                    if (const auto it = mSegmentOf.find(EdgeKey(p, q)); it != mSegmentOf.end())
                        plc_refuse(
                            "triangle " +
                            std::to_string(mTriangleInput[static_cast<std::size_t>(T)]) +
                            " and triangle " +
                            std::to_string(
                                mSegments[static_cast<std::size_t>(it->second)].mTriangles[0]) +
                            " cross");
                    const Vec3& r_p = mPoints[static_cast<std::size_t>(p)];
                    const Vec3 pq = vec3_sub(mPoints[static_cast<std::size_t>(q)], r_p);
                    const double s = CrossingAt(p, q, t);
                    const Vec3 y = vec3_sub(vec3_add(r_p, vec3_scale(pq, s)), a);
                    const double u = vec3_dot(vec3_cross(y, ac), normal) / square;
                    const double v = vec3_dot(vec3_cross(ab, y), normal) / square;
                    AroundEdge(c, p, q, ring);
                    // Fewer bits make shorter expansions.
                    for (const double grid : {0x1p10, 0x1p20, 0x1p32, 0x1p44, 0x1p52}) {
                        const double x0 = std::nearbyint(u * grid) / grid;
                        const double x1 = std::nearbyint(v * grid) / grid;
                        if (found || !(x0 > 0.0 && x1 > 0.0 && x0 + x1 < 1.0))
                            continue;
                        const Vertex x = AddFacetPoint(T, x0, x1);
                        found = CutThrough(x, kNone, kNone, ring);
                        if (found)
                            on.push_back(x);
                        else
                            ForgetEdgePoint();
                    }
                    if (!found)
                        return false;
                    ++mCounts.mEdgePoints;
                    ++mCounts.mTrianglePoints;
                    // Through needles side by side there is no end to it: halving
                    // the triangle's longest edge does better.
                    if (on.size() - corners > kMaxTrianglePoints)
                        return false;
                    break;
                }
                if (found)
                    break;
            }
        }
    // Nothing crosses it now: the facets between its points cover it.
    std::vector<Vertex> sorted = on;
    std::sort(sorted.begin(), sorted.end());
    std::map<Tri, std::int32_t> facets;
    for (const Vertex w : on)
        for (const Cell c : Star(w))
            for (int k = 0; k < 4; ++k) {
                const Tri f = Facet(c, k);
                if (std::all_of(f.begin(), f.end(), [&](Vertex X) {
                        return std::binary_search(sorted.begin(), sorted.end(), X);
                    }))
                    facets.emplace(Key(f), static_cast<std::int32_t>(Slot(c, k)));
            }
    std::set<std::uint64_t> open;
    const auto edge = [&](Vertex A, Vertex B) {
        if (const auto [it, fresh] = open.insert(EdgeKey(A, B)); !fresh)
            open.erase(it);
    };
    for (std::size_t i = 0; i < corners; ++i)
        edge(on[i], on[(i + 1) % corners]);
    for (const auto& [f, slot] : facets)
        for (std::size_t k = 0; k < 3; ++k)
            edge(f[k], f[(k + 1) % 3]);
    if (!open.empty())
        return false;
    for (const auto& [f, slot] : facets)
        AddWall(slot, T);
    return true;
}

// The triangle in pieces with the points on its edges as corners. Facets the mesh
// has on it already are kept, whatever their diagonals; only the rest is cut anew.
std::vector<TetPlc::Tri> TetPlc::Pieces(std::int32_t T) const {
    const std::vector<Vertex> outline = Outline(T);
    std::vector<Tri> pieces = SplitTriangle(outline);
    if (outline.size() == 3 || std::all_of(pieces.begin(), pieces.end(),
                                           [&](const Tri& rP) { return FindFacet(rP) != kNone; }))
        return pieces;
    std::unordered_map<Vertex, std::size_t> place;
    for (std::size_t i = 0; i < outline.size(); ++i)
        place.emplace(outline[i], i);
    std::set<std::array<std::size_t, 3>> have;
    for (const Vertex a : outline)
        for (const Cell c : Star(a))
            for (int k = 0; k < 4; ++k) {
                std::array<std::size_t, 3> at{};
                std::size_t found = 0;
                for (const Vertex v : Facet(c, k))
                    if (const auto it = place.find(v); it != place.end())
                        at[found++] = it->second;
                std::sort(at.begin(), at.end());
                if (found == 3)
                    have.insert(at);
            }
    // What is left lies within the outline's edges and those of the facets.
    std::set<std::array<std::size_t, 2>> open;
    const auto edge = [&](std::size_t A, std::size_t B) {
        if (open.erase({B, A}) == 0)
            open.insert({A, B});
    };
    for (std::size_t i = 0; i < outline.size(); ++i)
        edge(i, (i + 1) % outline.size());
    pieces.clear();
    for (const auto& f : have) {
        pieces.push_back({outline[f[0]], outline[f[1]], outline[f[2]]});
        for (std::size_t k = 0; k < 3; ++k)
            edge(f[(k + 1) % 3], f[k]);
    }
    while (!open.empty()) {
        const std::size_t n = outline.size();
        std::array<std::size_t, 2> at = *open.begin();
        const std::size_t start = at[0];
        std::vector<Vertex> loop;
        while (true) {
            open.erase(at);
            loop.push_back(outline[at[0]]);
            if (at[1] == start)
                break;
            // At a corner of two loops, the one that turns back the most.
            const std::size_t back = (at[0] + n - at[1]) % n;
            std::size_t most = 0;
            for (auto it = open.lower_bound({at[1], 0}); it != open.end() && (*it)[0] == at[1];
                 ++it)
                if (const std::size_t on = ((*it)[1] + n - at[1]) % n; on <= back)
                    most = std::max(most, on);
            if (most == 0)
                plc_fail("the facets on a triangle do not match");
            at = {at[1], (at[1] + most) % n};
        }
        const std::vector<Tri> rest = SplitTriangle(loop);
        pieces.insert(pieces.end(), rest.begin(), rest.end());
    }
    return pieces;
}

// The pieces that are out of reach; the triangle's others are walls then.
std::vector<TetPlc::Tri> TetPlc::RecoverOnce(std::int32_t T) {
    std::vector<Tri> pieces = Pieces(T);
    if (mFlips) {
        bool any = false;
        for (const Tri& p : pieces)
            any = FindFacet(p) == kNone || any;
        for (int round = 0; any && round < 3; ++round) {
            any = false;
            for (const Tri& p : pieces)
                any = (FindFacet(p) == kNone && !FlipIn(p)) || any;
            pieces = Pieces(T);
        }
    }
    std::vector<Tri> missing;
    for (const Tri& p : pieces) {
        const std::int32_t at = FindFacet(p);
        if (at == kNone)
            missing.push_back(p);
        else
            AddWall(at, T);
    }
    if (missing.empty())
        return {};
    ++mCounts.mMissingTriangles;
    // Pieces that share an edge the mesh lacks go together.
    std::vector<std::size_t> group(missing.size());
    for (std::size_t i = 0; i < group.size(); ++i)
        group[i] = i;
    for (std::size_t i = 0; i < missing.size(); ++i)
        for (std::size_t j = i + 1; j < missing.size(); ++j)
            for (std::size_t k = 0; k < 3; ++k) {
                const Vertex a = missing[i][k], b = missing[i][(k + 1) % 3];
                const Tri& o = missing[j];
                if (std::count(o.begin(), o.end(), a) && std::count(o.begin(), o.end(), b) &&
                    group[i] != group[j] && !HasEdge(a, b)) {
                    const std::size_t from = group[j], to = group[i];
                    for (std::size_t& r_g : group)
                        r_g = r_g == from ? to : r_g;
                }
            }
    std::vector<Tri> left;
    std::vector<std::uint8_t> done(missing.size(), 0);
    for (std::size_t i = 0; i < missing.size(); ++i) {
        if (done[group[i]])
            continue;
        done[group[i]] = 1;
        std::vector<Tri> mine;
        for (std::size_t j = 0; j < missing.size(); ++j)
            if (group[j] == group[i])
                mine.push_back(missing[j]);
        Recovered done_with = RecoverPieces(T, mine);
        while (done_with == Recovered::Again)
            done_with = RecoverPieces(T, mine);
        if (done_with == Recovered::No)
            left.insert(left.end(), mine.begin(), mine.end());
    }
    return left;
}

// Fills the hole on one side of the pieces from a point off them, inside. In
// front of each face the point does not see, the cell that hides it goes too.
bool TetPlc::FillFromPoint(const std::vector<Tri>& rPieces, const std::vector<Tri>& rShell,
                           const std::vector<Vertex>& rVertices, bool Up, std::vector<Cell>& rHole,
                           std::vector<Tet>& rMade, Walls& rWalls) {
    constexpr std::size_t most = 400;
    const std::uint32_t in = mStamp[static_cast<std::size_t>(rHole[0])];
    const std::size_t keep = rHole.size();
    for (const Tri& p : rPieces) {
        const Vec3 &r_a = mPoints[static_cast<std::size_t>(p[0])],
                   &r_b = mPoints[static_cast<std::size_t>(p[1])],
                   &r_c = mPoints[static_cast<std::size_t>(p[2])];
        const Vec3 normal = vec3_cross(vec3_sub(r_b, r_a), vec3_sub(r_c, r_a));
        const double area = std::sqrt(vec3_dot(normal, normal));
        if (!(area > 0.0))
            continue;
        // By the triangle's size, then by how near the cavity's points are to it.
        double nearest = area;
        for (const Vertex x : rVertices)
            if (Orient(rPieces[0][0], rPieces[0][1], rPieces[0][2], x) != 0)
                nearest = std::min(
                    nearest, std::fabs(vec3_dot(
                                 normal, vec3_sub(mPoints[static_cast<std::size_t>(x)], r_a))) /
                                 area);
        for (const double part : {0.5, 0.1, 0.01, -0.5, -0.1, -0.01}) {
            // orient3d is positive below the triangle: against its normal.
            const double off = part > 0.0 ? part * std::sqrt(area) : -part * nearest;
            const double height = (Up ? -off : off) / area;
            Vec3 at{};
            for (std::size_t k = 0; k < 3; ++k)
                at[k] = (r_a[k] + r_b[k] + r_c[k]) / 3.0 + height * normal[k];
            const Vertex v = AddVertex(at, -1);
            std::set<Tri> faces;
            for (const Tri& f : rShell)
                faces.insert(plc_turned(f));
            const auto sees = [&](const Tri& rF) {
                return rF[0] == kInfinite || rF[1] == kInfinite || rF[2] == kInfinite ||
                       Orient(rF[0], rF[1], rF[2], v) > 0;
            };
            std::vector<Tri> stack = rShell;
            std::vector<Vertex> inside = rVertices;
            std::vector<std::uint64_t> taken;
            bool good = true;
            while (good && !stack.empty()) {
                const Tri f = stack.back();
                stack.pop_back();
                if (faces.count(plc_turned(f)) == 0 || sees(f))
                    continue;
                // The cell behind it, whose own facet is wound the other way.
                const std::int32_t slot = FindFacet(f);
                good = false;
                if (slot == kNone || mWall[static_cast<std::size_t>(slot)] != kNone)
                    break;
                const bool own = mStamp[static_cast<std::size_t>(slot / 4)] == in;
                const Cell n = own ? mLinks[static_cast<std::size_t>(slot)] / 4 : slot / 4;
                if (mStamp[static_cast<std::size_t>(n)] == in || GhostSlot(n) >= 0 ||
                    rHole.size() > keep + most)
                    break;
                good = true;
                mStamp[static_cast<std::size_t>(n)] = in;
                rHole.push_back(n);
                inside.insert(inside.end(), V(n).begin(), V(n).end());
                for (const auto& r_e : kPlcEdge) {
                    const std::uint64_t key = EdgeKey(V(n)[static_cast<std::size_t>(r_e[0])],
                                                      V(n)[static_cast<std::size_t>(r_e[1])]);
                    if (mSegmentOf.count(key))
                        taken.push_back(key);
                }
                for (int k = 0; k < 4 && good; ++k) {
                    const Tri g = Facet(n, k);
                    if (faces.erase(plc_turned({g[0], g[2], g[1]})) != 0) {
                        good = mWall[Slot(n, k)] == kNone;
                    } else {
                        faces.insert(plc_turned(g));
                        stack.push_back(g);
                    }
                }
            }
            std::vector<Vertex> rim;
            std::vector<std::uint64_t> edges;
            for (const Tri& f : faces)
                for (std::size_t k = 0; k < 3; ++k) {
                    rim.push_back(f[k]);
                    edges.push_back(EdgeKey(f[k], f[(k + 1) % 3]));
                }
            std::sort(rim.begin(), rim.end());
            std::sort(edges.begin(), edges.end());
            good = good &&
                   std::all_of(
                       inside.begin(), inside.end(),
                       [&](Vertex X) { return std::binary_search(rim.begin(), rim.end(), X); }) &&
                   std::all_of(taken.begin(), taken.end(), [&](std::uint64_t K) {
                       return std::binary_search(edges.begin(), edges.end(), K);
                   });
            if (good) {
                for (const Tri& f : faces)
                    rMade.push_back({f[0], f[1], f[2], v});
                // Both sides of a wall can be in the hole now.
                for (std::size_t i = keep; i < rHole.size(); ++i)
                    for (int k = 0; k < 4; ++k)
                        if (const std::int32_t w = mWall[Slot(rHole[i], k)]; w != kNone)
                            rWalls.emplace(Key(Facet(rHole[i], k)), w);
                ++mCounts.mPointsMovedIn;
                return true;
            }
            while (rHole.size() > keep) {
                mStamp[static_cast<std::size_t>(rHole.back())] = 0;
                rHole.pop_back();
            }
            Forget(static_cast<std::size_t>(v));
        }
    }
    return false;
}

TetPlc::Recovered TetPlc::RecoverPieces(std::int32_t T, const std::vector<Tri>& rPieces) {
    const std::string named =
        "triangle " + std::to_string(mTriangleInput[static_cast<std::size_t>(T)]);
    std::unordered_map<Vertex, int> side_of;
    const auto side = [&](Vertex A) {
        const auto [it, fresh] = side_of.emplace(A, 0);
        if (fresh)
            it->second = Orient(rPieces[0][0], rPieces[0][1], rPieces[0][2], A);
        return it->second;
    };
    std::unordered_map<std::uint64_t, bool> pierces;
    const auto crosses = [&](Vertex P, Vertex Q) {
        if (P == kInfinite || Q == kInfinite || side(P) * side(Q) >= 0)
            return false;
        const auto [it, fresh] = pierces.emplace(EdgeKey(P, Q), false);
        if (fresh)
            it->second = std::any_of(rPieces.begin(), rPieces.end(),
                                     [&](const Tri& rT) { return Pierces(P, Q, rT); });
        return it->second;
    };
    ++mRound;
    const std::uint32_t in = mRound;
    std::vector<Cell> hole;
    std::vector<Cell> ring;
    const auto take = [&](Cell C) {
        if (mStamp[static_cast<std::size_t>(C)] == in)
            return;
        mStamp[static_cast<std::size_t>(C)] = in;
        hole.push_back(C);
    };
    for (const Tri& p : rPieces)
        for (std::size_t k = 0; k < 3; ++k) {
            const Vertex a = p[k], b = p[(k + 1) % 3];
            for (const Cell c : Star(a)) {
                if (SlotOf(c, b) < 0)
                    continue;
                std::array<Vertex, 2> o{};
                std::size_t n = 0;
                for (const Vertex x : V(c))
                    if (x != a && x != b)
                        o[n++] = x;
                if (crosses(o[0], o[1]))
                    take(c);
            }
        }
    // A point in the triangle's plane is one on its edges, one put inside earlier
    // that happens to lie there, or an input fault.
    const Tri& r_whole = mTriangles[static_cast<std::size_t>(T)];
    Vertex in_the_way = kNone;
    const auto check = [&](Cell C) {
        const auto off = std::find_if(V(C).begin(), V(C).end(),
                                      [&](Vertex X) { return X != kInfinite && side(X) != 0; });
        if (off == V(C).end())
            return;
        for (const Vertex x : V(C)) {
            if (x == kInfinite || side(x) != 0)
                continue;
            const int up = side(*off);
            if (up * Orient(r_whole[0], r_whole[1], x, *off) > 0 &&
                up * Orient(r_whole[1], r_whole[2], x, *off) > 0 &&
                up * Orient(r_whole[2], r_whole[0], x, *off) > 0) {
                if (!Free(x))
                    plc_refuse("a point of the surface lies on " + named);
                in_the_way = x;
            }
        }
    };
    const auto aside = [&] {
        const Vec3& r_a = mPoints[static_cast<std::size_t>(r_whole[0])];
        return StepAside(in_the_way,
                         vec3_cross(vec3_sub(mPoints[static_cast<std::size_t>(r_whole[1])], r_a),
                                    vec3_sub(mPoints[static_cast<std::size_t>(r_whole[2])], r_a)))
                   ? Recovered::Again
                   : Recovered::No;
    };
    if (hole.empty())
        for (const Tri& p : rPieces)
            for (const Vertex v : p)
                for (const Cell c : Star(v))
                    check(c);
    if (in_the_way != kNone)
        return aside();
    if (hole.empty())
        plc_fail(named + " cannot be recovered: nothing crosses it");
    // NOLINTNEXTLINE(modernize-loop-convert): the hole grows here
    for (std::size_t i = 0; i < hole.size(); ++i)
        for (const auto& r_e : kPlcEdge) {
            const Vertex p = V(hole[i])[static_cast<std::size_t>(r_e[0])];
            const Vertex q = V(hole[i])[static_cast<std::size_t>(r_e[1])];
            if (!crosses(p, q))
                continue;
            if (const auto it = mSegmentOf.find(EdgeKey(p, q)); it != mSegmentOf.end())
                plc_refuse(
                    named + " and triangle " +
                    std::to_string(mSegments[static_cast<std::size_t>(it->second)].mTriangles[0]) +
                    " cross");
            AroundEdge(hole[i], p, q, ring);
            for (const Cell c : ring)
                take(c);
        }
    for (const Cell c : hole)
        check(c);
    if (in_the_way != kNone)
        return aside();
    mCounts.mLargestHole = std::max(mCounts.mLargestHole, static_cast<std::int64_t>(hole.size()));
    // The hole's two halves, their faces wound inwards.
    std::array<std::vector<Tri>, 2> shell;
    Walls walls;
    std::array<std::vector<Vertex>, 2> vertices;
    for (const Cell c : hole) {
        for (const Vertex v : V(c)) {
            if (v == kInfinite)
                plc_fail(named + " leaves the convex hull");
            const int s = side(v);
            for (std::size_t h = 0; h < 2; ++h)
                if (s == 0 || (s > 0) == (h == 0))
                    vertices[h].push_back(v);
        }
        for (int k = 0; k < 4; ++k) {
            const std::size_t slot = Slot(c, k);
            // Another triangle's piece that nothing crosses stays, a wall
            // within one half: both its sides are the shell's.
            if (mStamp[static_cast<std::size_t>(mLinks[slot] / 4)] == in) {
                if (mWall[slot] == kNone)
                    continue;
                walls.emplace(Key(Facet(c, k)), mWall[slot]);
            }
            const Tri f = Facet(c, k);
            bool up = false, down = false;
            for (const Vertex v : f) {
                up = up || side(v) > 0;
                down = down || side(v) < 0;
            }
            if (up && down && mWall[slot] != kNone)
                plc_refuse(named + " and triangle " +
                           std::to_string(mTriangleInput[static_cast<std::size_t>(mWall[slot])]) +
                           " cross");
            if (up == down)
                plc_fail(named + " cannot be recovered: the hole does not split");
            shell[up ? 0 : 1].push_back(f);
        }
    }
    for (const Tri& p : rPieces) {
        walls.emplace(Key(p), T);
        shell[0].push_back(p);
        shell[1].push_back({p[0], p[2], p[1]});
    }
    std::vector<Tet> made;
    for (std::size_t h = 0; h < 2; ++h) {
        std::sort(vertices[h].begin(), vertices[h].end());
        vertices[h].erase(std::unique(vertices[h].begin(), vertices[h].end()), vertices[h].end());
        // Wrapping takes the square of a large shell at least.
        const bool large = mFlips && shell[h].size() > 60;
        if (large && FillFromPoint(rPieces, shell[h], vertices[h], h == 0, hole, made, walls))
            continue;
        const std::size_t keep = made.size();
        if (shell[h].size() <= (mFlips ? 100 : shell[h].size()) &&
            GiftWrap(shell[h], vertices[h], made))
            continue;
        made.resize(keep);
        if (mFlips && !large &&
            FillFromPoint(rPieces, shell[h], vertices[h], h == 0, hole, made, walls))
            continue;
        if (mFlips)
            return Recovered::No;
        plc_fail(named + " cannot be recovered: the hole it leaves could not be filled");
    }
    std::vector<std::pair<Vertex, Vertex>> held;
    if (mFlips) {
        for (const Cell c : hole)
            for (const auto& r_e : kPlcEdge) {
                const Vertex p = V(c)[static_cast<std::size_t>(r_e[0])];
                const Vertex q = V(c)[static_cast<std::size_t>(r_e[1])];
                if (mSegmentOf.count(EdgeKey(p, q)))
                    held.emplace_back(std::min(p, q), std::max(p, q));
            }
        std::vector<std::uint64_t> have;
        for (const Tet& t : made)
            for (const auto& r_e : kPlcEdge)
                have.push_back(EdgeKey(t[static_cast<std::size_t>(r_e[0])],
                                       t[static_cast<std::size_t>(r_e[1])]));
        std::sort(have.begin(), have.end());
        // An edge of the surface inside the hole, on no wall yet, can be lost.
        for (const auto& [p, q] : held)
            if (!std::binary_search(have.begin(), have.end(), EdgeKey(p, q)))
                return Recovered::No;
    }
    Replace(hole, made, 0, &walls);
    return Recovered::Yes;
}

bool TetPlc::Cross(Vertex P, Vertex Q, Vertex X, Vertex Y, const Tet& rTet) const {
    if (Orient(P, Q, X, Y) != 0)
        return false;
    // Seen from a corner off their common plane, each separates the other's ends.
    for (const Vertex z : rTet) {
        if (z == P || z == Q)
            continue;
        const int a = Orient(P, Q, z, X), b = Orient(P, Q, z, Y);
        if (a == 0 && b == 0)
            continue;
        return a * b <= 0 && Orient(X, Y, z, P) * Orient(X, Y, z, Q) <= 0;
    }
    return false;
}

// Whether the tetrahedron meets the shell and its vertices only in whole
// faces, edges and corners of its own.
bool TetPlc::Fits(const Tet& rTet, const std::vector<Tri>& rShell,
                  const std::vector<Vertex>& rVertices) const {
    // The side of each vertex from each facet: 1 inside, 0 on its plane.
    std::vector<std::array<std::int8_t, 4>> sides(rVertices.size());
    const auto corner = [&](Vertex A) {
        return std::find(rTet.begin(), rTet.end(), A) - rTet.begin();
    };
    for (std::size_t i = 0; i < rVertices.size(); ++i) {
        const auto own = corner(rVertices[i]);
        bool inside = own == 4;
        for (std::size_t k = 0; k < 4; ++k) {
            if (own < 4) {
                sides[i][k] = static_cast<std::int8_t>(static_cast<std::size_t>(own) == k ? 1 : 0);
                continue;
            }
            Tet t = rTet;
            t[k] = rVertices[i];
            sides[i][k] = static_cast<std::int8_t>(Orient(t[0], t[1], t[2], t[3]));
            inside = inside && sides[i][k] >= 0;
        }
        if (inside)
            return false;
    }
    std::array<Tri, 4> facets{};
    for (std::size_t k = 0; k < 4; ++k)
        for (std::size_t c = 0; c < 3; ++c)
            facets[k][c] = rTet[static_cast<std::size_t>(kPlcFacet[k][c])];
    const auto has = [](const Tri& rT, Vertex A) { return rT[0] == A || rT[1] == A || rT[2] == A; };
    for (const Tri& t : rShell) {
        std::array<std::size_t, 3> at{};
        for (std::size_t c = 0; c < 3; ++c)
            at[c] = static_cast<std::size_t>(
                std::lower_bound(rVertices.begin(), rVertices.end(), t[c]) - rVertices.begin());
        // Beyond one of the facets, but for corners of that facet.
        bool apart = false;
        for (std::size_t k = 0; k < 4 && !apart; ++k) {
            apart = true;
            for (std::size_t c = 0; c < 3 && apart; ++c)
                apart = sides[at[c]][k] < 0 || (sides[at[c]][k] == 0 && has(facets[k], t[c]));
        }
        if (apart)
            continue;
        for (std::size_t c = 0; c < 3; ++c) {
            const Vertex x = t[c], y = t[(c + 1) % 3];
            for (const Tri& f : facets)
                if (!has(f, x) && !has(f, y) && Pierces(x, y, f))
                    return false;
            for (const auto& r_e : kPlcEdge) {
                const Vertex p = rTet[static_cast<std::size_t>(r_e[0])];
                const Vertex q = rTet[static_cast<std::size_t>(r_e[1])];
                if (p != x && p != y && q != x && q != y && Cross(p, q, x, y, rTet))
                    return false;
            }
        }
        for (const auto& r_e : kPlcEdge) {
            const Vertex p = rTet[static_cast<std::size_t>(r_e[0])];
            const Vertex q = rTet[static_cast<std::size_t>(r_e[1])];
            if (!has(t, p) && !has(t, q) && Pierces(p, q, t))
                return false;
        }
    }
    return true;
}

bool TetPlc::GiftWrap(const std::vector<Tri>& rShell, const std::vector<Vertex>& rVertices,
                      std::vector<Tet>& rOut) const {
    // The faces still to be filled behind, by their corners from the smallest.
    std::map<Tri, bool> open;
    std::vector<Tri> stack;
    for (const Tri& f : rShell) {
        stack.push_back(plc_turned(f));
        if (!open.emplace(stack.back(), true).second)
            return false;
    }
    std::size_t made = 0;
    const std::size_t limit = 100 + 20 * rShell.size() * rShell.size();
    while (!stack.empty()) {
        const Tri f = stack.back();
        stack.pop_back();
        if (const auto it = open.find(f); it == open.end() || !it->second)
            continue;
        std::vector<Vertex> behind;
        for (const Vertex v : rVertices)
            if (v != f[0] && v != f[1] && v != f[2] && Orient(f[0], f[1], f[2], v) > 0)
                behind.push_back(v);
        Vertex apex = kNone;
        while (!behind.empty() && apex == kNone) {
            std::size_t best = 0;
            for (std::size_t i = 1; i < behind.size(); ++i)
                if (InSphere({f[0], f[1], f[2], behind[best]}, behind[i]))
                    best = i;
            if (Fits({f[0], f[1], f[2], behind[best]}, rShell, rVertices))
                apex = behind[best];
            behind.erase(behind.begin() + static_cast<std::ptrdiff_t>(best));
        }
        if (apex == kNone)
            return false;
        ++made;
        if (made > limit)
            return false;
        rOut.push_back({f[0], f[1], f[2], apex});
        open[f] = false;
        for (std::size_t k = 0; k < 3; ++k) {
            const Vertex a = f[k], b = f[(k + 1) % 3];
            // The new facet as its far side asks for it, and as this side does.
            const Tri next = plc_turned({a, b, apex}), here = plc_turned({b, a, apex});
            if (const auto it = open.find(here); it != open.end() && it->second) {
                it->second = false;
            } else {
                bool& r_open = open[next];
                if (r_open)
                    return false;
                r_open = true;
                stack.push_back(next);
            }
        }
    }
    return true;
}

// That the walls of each triangle cover it: each of their edges is that of two
// of them, or a piece of the triangle's own edges.
void TetPlc::CheckWalls() const {
    std::vector<std::pair<std::int32_t, std::uint64_t>> edges;
    for (std::size_t slot = 0; slot < mWall.size(); ++slot) {
        const auto across = static_cast<std::size_t>(mLinks[slot]);
        if (!Alive(static_cast<Cell>(slot / 4)) || (mWall[slot] == kNone && mWall[across] == kNone))
            continue;
        if (mWall[slot] != mWall[across])
            plc_fail("a wall has one side only");
        if (across < slot)
            continue;
        const Tri f = Facet(static_cast<Cell>(slot / 4), static_cast<int>(slot % 4));
        for (std::size_t k = 0; k < 3; ++k)
            edges.emplace_back(mWall[slot], EdgeKey(f[k], f[(k + 1) % 3]));
    }
    std::sort(edges.begin(), edges.end());
    std::vector<std::pair<std::int32_t, std::uint64_t>> once, own;
    for (std::size_t i = 0, j = 0; i < edges.size(); i = j) {
        while (j < edges.size() && edges[j] == edges[i])
            ++j;
        if ((j - i) % 2 == 1)
            once.push_back(edges[i]);
    }
    for (std::size_t t = 0; t < mTriangles.size(); ++t)
        for (const std::int32_t s : mTriangleSegments[t]) {
            const auto& r_chain = mSegments[static_cast<std::size_t>(s)].mChain;
            for (std::size_t i = 0; i + 1 < r_chain.size(); ++i)
                own.emplace_back(static_cast<std::int32_t>(t),
                                 EdgeKey(r_chain[i].second, r_chain[i + 1].second));
        }
    std::sort(own.begin(), own.end());
    if (once != own)
        plc_fail("the walls do not cover the surface");
}

void TetPlc::Classify() {
    std::fill(mComponentOf.begin(), mComponentOf.end(), kNone);
    std::vector<Cell> stack;
    const auto flood = [&](Cell C) {
        mComponentOf[static_cast<std::size_t>(C)] = mNumComponents;
        stack.assign(1, C);
        while (!stack.empty()) {
            const Cell c = stack.back();
            stack.pop_back();
            for (int k = 0; k < 4; ++k) {
                const std::size_t slot = Slot(c, k);
                const Cell n = mLinks[slot] / 4;
                if (mWall[slot] != kNone || mComponentOf[static_cast<std::size_t>(n)] != kNone)
                    continue;
                mComponentOf[static_cast<std::size_t>(n)] = mNumComponents;
                stack.push_back(n);
            }
        }
        ++mNumComponents;
    };
    const auto n = static_cast<Cell>(mCells.size());
    for (Cell c = 0; c < n && mNumComponents == 0; ++c)
        if (Alive(c) && GhostSlot(c) >= 0)
            flood(c);
    for (Cell c = 0; c < n; ++c)
        if (Alive(c) && mComponentOf[static_cast<std::size_t>(c)] == kNone)
            flood(c);
    std::vector<std::array<std::int32_t, 2>> sides(mTriangles.size(), {kNone, kNone});
    for (Cell c = 0; c < n; ++c) {
        if (!Alive(c))
            continue;
        for (int k = 0; k < 4; ++k) {
            const std::int32_t t = mWall[Slot(c, k)];
            const Vertex apex = V(c)[static_cast<std::size_t>(k)];
            if (t == kNone || apex == kInfinite)
                continue;
            // orient3d is positive below the triangle: away from its normal.
            const Tri& r_t = mTriangles[static_cast<std::size_t>(t)];
            const bool below = Orient(r_t[0], r_t[1], r_t[2], apex) > 0;
            sides[static_cast<std::size_t>(t)][below ? 1 : 0] =
                mComponentOf[static_cast<std::size_t>(c)];
        }
    }
    mSides.clear();
    for (const auto& [t, flipped] : mTriangleOf) {
        std::array<std::int32_t, 2> s = sides[static_cast<std::size_t>(t)];
        for (std::int32_t& r_c : s)
            r_c = std::max(r_c, 0);  // the hull's outer side has ghosts only
        if (flipped)
            std::swap(s[0], s[1]);
        mSides.push_back(s);
    }
}

void TetPlc::Build(const std::vector<Vec3>& rPoints,
                   const std::vector<std::array<std::int64_t, 3>>& rTriangles,
                   const std::vector<std::int32_t>& rStuck) {
    // Flipping missing edges into place takes far fewer points than splitting
    // them, but then a triangle can be out of reach. Its longest edge gets a
    // point beforehand, and it all starts again; in the end without flips,
    // where every triangle is known to be within reach.
    std::vector<std::int32_t> extra, before;
    Levels levels;
    bool may_restart = true;
    for (const std::int32_t s : rStuck) {
        extra.resize(std::max(extra.size(), static_cast<std::size_t>(s) + 1), 0);
        ++extra[static_cast<std::size_t>(s)];
    }
    for (std::int64_t attempt = 0; attempt < kMaxAttempts; ++attempt) {
        try {
            Build(rPoints, rTriangles, true, extra, levels, may_restart);
            if (!mPlanned.empty()) {
                levels = std::move(mPlanned);
                may_restart = false;
                try {
                    Build(rPoints, rTriangles, true, extra, levels);
                } catch (const std::exception&) {  // on without them, then
                    levels.clear();
                    Build(rPoints, rTriangles, true, extra);
                }
            }
        } catch (const PlcInput&) {
            throw;
        } catch (const std::exception&) {
            break;
        }
        mCounts.mRestarts = attempt;
        if (mOutOfReach.empty() && mLostEdges.empty())
            return;
        extra.resize(mSegments.size(), 0);
        std::vector<std::int32_t> split;
        for (const std::int32_t s : mLostEdges)
            split.insert(split.end(),
                         static_cast<std::size_t>(1 + extra[static_cast<std::size_t>(s)]), s);
        for (const std::int32_t t : mOutOfReach) {
            // Out of reach again: all three edges, twice as many points.
            if (std::binary_search(before.begin(), before.end(), t)) {
                for (const std::int32_t s : mTriangleSegments[static_cast<std::size_t>(t)])
                    split.insert(split.end(),
                                 static_cast<std::size_t>(1 + extra[static_cast<std::size_t>(s)]),
                                 s);
                continue;
            }
            std::int32_t longest = 0;
            double most = -1.0;
            for (const std::int32_t s : mTriangleSegments[static_cast<std::size_t>(t)]) {
                const Segment& r_s = mSegments[static_cast<std::size_t>(s)];
                const Vec3 e = vec3_sub(mPoints[static_cast<std::size_t>(r_s.mB)],
                                        mPoints[static_cast<std::size_t>(r_s.mA)]);
                const double length = std::sqrt(vec3_dot(e, e)) /
                                      static_cast<double>(1 + extra[static_cast<std::size_t>(s)]);
                if (length > most) {
                    most = length;
                    longest = s;
                }
            }
            split.push_back(longest);
        }
        for (const std::int32_t s : split)
            ++extra[static_cast<std::size_t>(s)];
        before = mOutOfReach;
        std::sort(before.begin(), before.end());
    }
    Build(rPoints, rTriangles, false, {});
    mCounts.mRestarts = kMaxAttempts;
}

void TetPlc::Build(const std::vector<Vec3>& rPoints,
                   const std::vector<std::array<std::int64_t, 3>>& rTriangles, bool Flips,
                   const std::vector<std::int32_t>& rExtra, const Levels& rLevels,
                   bool MayRestart) {
    *this = TetPlc();
    mFlips = Flips;
    mMayRestart = MayRestart;
    mLeveled = !rLevels.empty();
    Dt3d dt;
    const std::vector<std::int64_t> ranks = plc_ranks(rPoints, rTriangles);
    if (!dt.Build(rPoints, ranks))
        plc_refuse("the surface's points do not span a volume");
    for (Dt3d::Vertex v = 0; v < dt.NumVertices(); ++v)
        mRank[static_cast<std::size_t>(AddVertex(dt.Point(v), dt.InputOf(v)))] =
            ranks[static_cast<std::size_t>(dt.InputOf(v))];
    for (std::size_t i = 0; i < rPoints.size(); ++i)
        mVertexOf.push_back(dt.VertexOf(i));
    std::vector<Cell> slot(static_cast<std::size_t>(dt.NumSlots()), kNone);
    for (Dt3d::Cell c = 0; c < dt.NumSlots(); ++c) {
        if (!dt.Alive(c))
            continue;
        slot[static_cast<std::size_t>(c)] = static_cast<Cell>(mCells.size());
        mCells.push_back(dt.Vertices(c));
    }
    mLinks.assign(4 * mCells.size(), kNone);
    mWall.assign(4 * mCells.size(), kNone);
    mStamp.assign(mCells.size(), 0);
    mComponentOf.assign(mCells.size(), 0);
    for (Dt3d::Cell c = 0; c < dt.NumSlots(); ++c) {
        const Cell mine = slot[static_cast<std::size_t>(c)];
        if (mine == kNone)
            continue;
        for (int k = 0; k < 4; ++k) {
            const std::uint32_t across = dt.Across(c, k);
            mLinks[Slot(mine, k)] = 4 * slot[across >> 2] + static_cast<std::int32_t>(across & 3U);
            if (const Vertex v = V(mine)[static_cast<std::size_t>(k)]; v != kInfinite)
                mVertexCell[static_cast<std::size_t>(v)] = mine;
        }
    }
    ReadTriangles(rTriangles);
    FindFlats();
    mSplits.assign(mSegments.size(), 0);
    for (const auto& [s, parts] : rLevels)
        for (const double x : parts) {
            const auto& r_chain = mSegments[static_cast<std::size_t>(s)].mChain;
            const auto after = std::find_if(r_chain.begin(), r_chain.end(),
                                            [&](const auto& rP) { return rP.first > x; });
            SplitSubsegment((after - 1)->second, after->second, false, x);
            ++mCounts.mLevelPoints;
        }
    if (!rLevels.empty())
        std::erase_if(mLost, [&](const auto& rE) {  // split since
            return mSegmentOf.count(EdgeKey(rE.first, rE.second)) == 0;
        });
    for (std::size_t i = 0; i < rExtra.size(); ++i)
        for (std::int32_t k = 0; k < rExtra[i]; ++k) {
            const auto& r_chain = mSegments[i].mChain;
            std::size_t widest = 0;
            for (std::size_t j = 1; j + 1 < r_chain.size(); ++j)
                if (r_chain[j + 1].first - r_chain[j].first >
                    r_chain[widest + 1].first - r_chain[widest].first)
                    widest = j;
            SplitSubsegment(r_chain[widest].second, r_chain[widest + 1].second, false);
        }
    RecoverEdges();
    if (!mPlanned.empty())
        return;
    for (std::size_t t = 0; t < mTriangles.size(); ++t)
        if (std::none_of(mTriangleSegments[t].begin(), mTriangleSegments[t].end(),
                         [&](std::int32_t S) { return mLostEdges.count(S) != 0; }))
            RecoverTriangle(static_cast<std::int32_t>(t));
    if (!mOutOfReach.empty() || !mLostEdges.empty())
        return;
    CheckWalls();
    Classify();
}

void TetPlc::InsertInterior(const std::vector<Vec3>& rPoints,
                            const std::vector<double>& rClearance) {
    if (rPoints.empty())
        return;
    for (const std::int64_t i : dt3d_order(rPoints)) {
        const std::size_t keep = mPoints.size();
        const Vertex v = AddVertex(rPoints[static_cast<std::size_t>(i)], -1);
        const Cell c = Locate(v);
        if (c != kNone && mComponentOf[static_cast<std::size_t>(c)] > 0) {
            mLast = c;
            if (InsertVertex(v, c, rClearance[static_cast<std::size_t>(i)])) {
                ++mCounts.mInteriorPoints;
                continue;
            }
        }
        Forget(keep);
    }
}

// --- split points off the surface -----------------------------------------------------

bool TetPlc::ClipEars(std::vector<Vertex> Polygon, std::vector<Tri>& rOut,
                      const std::function<int(Vertex, Vertex, Vertex)>& rSwing) {
    while (Polygon.size() > 3) {
        const std::size_t n = Polygon.size();
        bool clipped = false;
        for (std::size_t i = 0; i < n && !clipped; ++i) {
            const Vertex a = Polygon[(i + n - 1) % n], b = Polygon[i], c = Polygon[(i + 1) % n];
            if (rSwing(a, b, c) <= 0)
                continue;
            bool empty = true;
            for (const Vertex p : Polygon)
                empty = empty && (p == a || p == b || p == c || rSwing(a, b, p) < 0 ||
                                  rSwing(b, c, p) < 0 || rSwing(c, a, p) < 0);
            if (!empty)
                continue;
            rOut.push_back({a, b, c});
            Polygon.erase(Polygon.begin() + static_cast<std::ptrdiff_t>(i));
            clipped = true;
        }
        if (!clipped)
            return false;
    }
    if (rSwing(Polygon[0], Polygon[1], Polygon[2]) <= 0)
        return false;
    rOut.push_back({Polygon[0], Polygon[1], Polygon[2]});
    return true;
}

// Put `P` near `rFrom`, on the positive side of every face, where the least angle
// of the tetrahedra over them is best among the steps tried.
double TetPlc::PlaceInside(Vertex P, const Vec3& rFrom, const std::vector<Tri>& rFaces,
                           const Vec3& rInward) {
    const Vec3 s = rFrom;
    Vec3 centre{};
    double reach = 0.0;
    for (const Tri& f : rFaces)
        for (const Vertex v : f) {
            const Vec3 d = vec3_sub(mPoints[static_cast<std::size_t>(v)], s);
            centre = vec3_add(centre, vec3_scale(d, 1.0 / static_cast<double>(3 * rFaces.size())));
            reach += std::sqrt(vec3_dot(d, d)) / static_cast<double>(3 * rFaces.size());
        }
    double best = -1.0;
    Vec3 where{};
    const Vec3& r_p = mPoints[static_cast<std::size_t>(P)];
    // The face that ruled the last step out goes first: it mostly does so again.
    // Neither answer depends on the order.
    std::size_t against = 0, low = 0;
    const auto attempt = [&](const Vec3& rWay, double Step) {
        Place(P, vec3_add(s, vec3_scale(rWay, Step)));
        const auto behind = [&](std::size_t I) {
            return Orient(rFaces[I][0], rFaces[I][1], rFaces[I][2], P) <= 0;
        };
        if (behind(against))
            return false;
        for (std::size_t i = 0; i < rFaces.size(); ++i)
            if (i != against && behind(i)) {
                against = i;
                return false;
            }
        double least = 180.0;
        const auto count = [&](std::size_t I) {
            const double angle =
                tet_min_dihedral(mPoints[static_cast<std::size_t>(rFaces[I][0])],
                                 mPoints[static_cast<std::size_t>(rFaces[I][1])],
                                 mPoints[static_cast<std::size_t>(rFaces[I][2])], r_p);
            if (angle < least) {
                least = angle;
                low = I;
            }
        };
        const std::size_t before = low;
        count(before);
        for (std::size_t i = 0; i < rFaces.size() && least > best; ++i)
            if (i != before)
                count(i);
        if (least > best) {
            best = least;
            where = r_p;
        }
        return true;
    };
    for (const Vec3& way : {centre, vec3_scale(rInward, reach)}) {
        double step = 1.0;
        int found = 0;
        for (int i = 0; i < 40 && found < 4; ++i) {
            found += attempt(way, step) ? 1 : 0;
            step *= 0.5;
        }
    }
    if (best < 0.0) {
        // Between faces that nearly close: away from all those within a step
        // at once, along the least vector of the hull of their normals
        // (Gilbert's iteration).
        std::vector<Vec3> normal;
        std::vector<double> height;
        for (const Tri& f : rFaces) {
            const Vec3& a = mPoints[static_cast<std::size_t>(f[0])];
            // orient3d is positive against the normal.
            const Vec3 n = vec3_cross(vec3_sub(mPoints[static_cast<std::size_t>(f[2])], a),
                                      vec3_sub(mPoints[static_cast<std::size_t>(f[1])], a));
            const double length = std::sqrt(vec3_dot(n, n));
            if (!(length > 0.0))
                continue;
            normal.push_back(vec3_scale(n, 1.0 / length));
            height.push_back(vec3_dot(normal.back(), vec3_sub(s, a)));
        }
        int found = 0;
        double step = reach;
        // The way depends on which faces are near alone, and those get fewer: what
        // is left of `normal` and `height`.
        std::size_t near = normal.size() + 1;
        Vec3 d{};
        for (int i = 0; i < 52 && found < 4; ++i) {
            std::size_t kept = 0;
            for (std::size_t j = 0; j < normal.size(); ++j)
                if (height[j] < 2.0 * step) {
                    normal[kept] = normal[j];
                    height[kept++] = height[j];
                }
            normal.resize(kept);
            height.resize(kept);
            const bool same = kept == near;
            near = kept;
            if (!same)
                d = rInward;
            for (int k = 0; k < 200 && !same; ++k) {
                std::size_t worst = normal.size();
                double least = std::numeric_limits<double>::max();
                for (std::size_t j = 0; j < normal.size(); ++j)
                    if (const double w = vec3_dot(normal[j], d); w < least) {
                        least = w;
                        worst = j;
                    }
                const double square = vec3_dot(d, d);
                if (worst == normal.size() || square - least <= 1e-3 * square)
                    break;
                const Vec3 e = vec3_sub(normal[worst], d);
                const double t = -vec3_dot(d, e) / vec3_dot(e, e);
                d = vec3_add(d, vec3_scale(e, std::min(1.0, std::max(0.0, t))));
            }
            if (const double length = std::sqrt(vec3_dot(d, d)); length > 0.0)
                found += attempt(d, step / length) ? 1 : 0;
            step *= 0.5;
        }
    }
    Place(P, where);
    return best;
}

bool TetPlc::MoveIn(Vertex S, double Least, double& rBest) {
    rBest = -1.0;
    // The cells of S, in groups the walls separate.
    std::vector<Cell>& r_cells =
        mEdgePointCells[static_cast<std::size_t>(mEdgePointOf[static_cast<std::size_t>(S)])];
    r_cells.erase(std::remove_if(r_cells.begin(), r_cells.end(),
                                 [&](Cell C) { return !Alive(C) || SlotOf(C, S) < 0; }),
                  r_cells.end());
    std::sort(r_cells.begin(), r_cells.end());
    r_cells.erase(std::unique(r_cells.begin(), r_cells.end()), r_cells.end());
    struct Group {
        std::vector<Cell> mOld;
        std::vector<Tri> mFaces;  // opposite S
        Walls mWalls;
        std::map<std::int32_t, Vertex> mApex;  // of each triangle on S: a corner inside
    };
    std::vector<Group> groups;
    // The corners around S on each triangle of the surface, wound as it is.
    std::map<std::int32_t, std::map<Vertex, Vertex>> fans;
    std::vector<std::uint8_t> seen(r_cells.size(), 0);
    for (std::size_t i = 0; i < r_cells.size(); ++i) {
        if (seen[i])
            continue;
        Group g;
        g.mOld.push_back(r_cells[i]);
        seen[i] = 1;
        for (std::size_t j = 0; j < g.mOld.size(); ++j)
            for (int k = 0; k < 4; ++k) {
                const std::int32_t across = mLinks[Slot(g.mOld[j], k)];
                if (across == kNone)
                    continue;
                const auto it = std::lower_bound(r_cells.begin(), r_cells.end(), across / 4);
                const auto at = static_cast<std::size_t>(it - r_cells.begin());
                if (it == r_cells.end() || *it != across / 4 || seen[at])
                    continue;
                seen[at] = 1;
                g.mOld.push_back(across / 4);
            }
        for (const Cell c : g.mOld) {
            const int own = SlotOf(c, S);
            g.mFaces.push_back(Facet(c, own));
            if (const std::int32_t t = mWall[Slot(c, own)]; t != kNone)
                g.mWalls.emplace(Key(g.mFaces.back()), t);
            for (int k = 0; k < 4; ++k) {
                const std::int32_t t = mWall[Slot(c, k)];
                if (k == own || t == kNone)
                    continue;
                Tri f = Facet(c, k);
                while (f[0] != S)
                    f = {f[1], f[2], f[0]};
                const Vertex apex = V(c)[static_cast<std::size_t>(k)];
                g.mApex[t] = apex;
                const Tri& r_t = mTriangles[static_cast<std::size_t>(t)];
                if (Orient(r_t[0], r_t[1], r_t[2], apex) > 0)
                    fans[t][f[1]] = f[2];
                else
                    fans[t][f[2]] = f[1];
            }
        }
        groups.push_back(std::move(g));
    }
    // Each triangle's corners around S, end to end along the edge S is on, or
    // all around when it is within the triangle.
    const bool within =
        mEdgePoints[static_cast<std::size_t>(mEdgePointOf[static_cast<std::size_t>(S)])]
            .mTriangle != kNone;
    std::map<std::int32_t, std::vector<Vertex>> paths;
    for (const auto& [t, fan] : fans) {
        std::vector<Vertex> path;
        for (const auto& [a, b] : fan)
            if (std::none_of(fan.begin(), fan.end(),
                             [first = a](const auto& rE) { return rE.second == first; }))
                path.push_back(a);
        if (within != path.empty() || path.size() > 1)
            return false;
        if (within)
            path.push_back(fan.begin()->first);
        while (path.size() <= fan.size() && fan.count(path.back()))
            path.push_back(fan.at(path.back()));
        if (path.size() != fan.size() + 1 || path.size() < 3 ||
            (within && path.back() != path.front()))
            return false;
        if (within)
            path.pop_back();
        paths.emplace(t, std::move(path));
    }
    const std::size_t keep = mPoints.size();
    const auto angle = [&](const Tri& rF, const Vec3& rP) {
        return tet_min_dihedral(mPoints[static_cast<std::size_t>(rF[0])],
                                mPoints[static_cast<std::size_t>(rF[1])],
                                mPoints[static_cast<std::size_t>(rF[2])], rP);
    };
    // The triangles made whole again without S: by a fan from one of its two
    // neighbours on the edge, onto which its cells can then collapse, or by
    // clipping ears. The same on every side of the triangle.
    std::vector<Vertex> targets{paths.begin()->second.front(), paths.begin()->second.back()};
    if (within)
        targets.assign(
            paths.begin()->second.begin(),
            paths.begin()->second.begin() + static_cast<std::ptrdiff_t>(std::min<std::size_t>(
                                                paths.begin()->second.size(), 8)));
    targets.push_back(kNone);
    double best = -1.0;
    std::vector<Vertex> centre;  // of each group: a neighbour, or kNone for a new point
    std::vector<Vec3> placed;
    std::vector<Walls> walls;
    std::map<std::int32_t, std::vector<Tri>> best_whole;
    for (const Vertex onto : targets) {
        std::map<std::int32_t, std::vector<Tri>> whole;
        bool fine = true;
        for (const auto& [t, path] : paths) {
            const Vertex apex =
                std::find_if(groups.begin(), groups.end(), [key = t](const Group& rG) {
                    return rG.mApex.count(key) != 0;
                })->mApex.at(t);
            const Tri& r_t = mTriangles[static_cast<std::size_t>(t)];
            const int up = Orient(r_t[0], r_t[1], r_t[2], apex);
            const auto turn = [&](Vertex A, Vertex B, Vertex C) {
                return up * Orient(A, B, C, apex);
            };
            std::vector<Tri>& r_whole = whole[t];
            if (onto == kNone) {
                fine = fine && ClipEars(path, r_whole, turn);
                continue;
            }
            if (!within && path.front() != onto && path.back() != onto)
                return false;
            for (std::size_t i = 0; i + (within ? 0 : 1) < path.size(); ++i) {
                const Vertex x = path[i], y = path[(i + 1) % path.size()];
                if (x == onto || y == onto)
                    continue;
                fine = fine && turn(onto, x, y) > 0;
                r_whole.push_back({onto, x, y});
            }
        }
        if (!fine)
            continue;
        std::vector<Vertex> to;
        std::vector<Vec3> at;
        double least = 180.0;
        for (const Group& g : groups) {
            double here = onto == kNone ? -1.0 : 180.0;
            for (const Tri& f : g.mFaces) {
                if (here < 0.0 || f[0] == onto || f[1] == onto || f[2] == onto)
                    continue;
                here = Orient(f[0], f[1], f[2], onto) > 0
                           ? std::min(here, angle(f, mPoints[static_cast<std::size_t>(onto)]))
                           : -1.0;
            }
            to.push_back(onto);
            at.push_back({});
            // A collapse adds nothing, so a new point has to be worth it.
            if (here < 5.0) {
                std::vector<Tri> faces = g.mFaces;
                Vec3 inward{};
                for (const auto& [t, apex] : g.mApex) {
                    const Tri& r_t = mTriangles[static_cast<std::size_t>(t)];
                    const bool below = Orient(r_t[0], r_t[1], r_t[2], apex) > 0;
                    for (const Tri& w : whole[t])
                        faces.push_back(below ? w : Tri{w[0], w[2], w[1]});
                    const Vec3 n = vec3_cross(vec3_sub(mPoints[static_cast<std::size_t>(r_t[1])],
                                                       mPoints[static_cast<std::size_t>(r_t[0])]),
                                              vec3_sub(mPoints[static_cast<std::size_t>(r_t[2])],
                                                       mPoints[static_cast<std::size_t>(r_t[0])]));
                    // orient3d is positive against the normal.
                    inward = vec3_add(
                        inward, vec3_scale(n, (below ? -1.0 : 1.0) / std::sqrt(vec3_dot(n, n))));
                }
                const Vertex p = AddVertex(mPoints[static_cast<std::size_t>(S)], -1);
                const double angle_in =
                    PlaceInside(p, mPoints[static_cast<std::size_t>(S)], faces, inward);
                if (angle_in > here) {
                    here = angle_in;
                    to.back() = kNone;
                    at.back() = mPoints[static_cast<std::size_t>(p)];
                }
                Forget(keep);
            }
            least = std::min(least, here);
        }
        if (least > best) {
            best = least;
            centre = std::move(to);
            placed = std::move(at);
            best_whole = std::move(whole);
        }
        if (best >= 5.0)
            break;
    }
    rBest = best;
    if (best < Least)
        return false;
    for (std::size_t i = 0; i < groups.size(); ++i) {
        Group& r_g = groups[i];
        std::vector<Tri> faces = r_g.mFaces;
        for (const auto& [t, apex] : r_g.mApex) {
            const Tri& r_t = mTriangles[static_cast<std::size_t>(t)];
            const bool below = Orient(r_t[0], r_t[1], r_t[2], apex) > 0;
            for (const Tri& w : best_whole[t]) {
                if (centre[i] == kNone)
                    faces.push_back(below ? w : Tri{w[0], w[2], w[1]});
                r_g.mWalls.emplace(Key(w), t);
            }
        }
        const Vertex p = centre[i] == kNone ? AddVertex(placed[i], -1) : centre[i];
        std::vector<Tet> made;
        for (const Tri& f : faces)
            if (f[0] != p && f[1] != p && f[2] != p)
                made.push_back({f[0], f[1], f[2], p});
        Replace(r_g.mOld, made, mComponentOf[static_cast<std::size_t>(r_g.mOld[0])], &r_g.mWalls);
        if (centre[i] == kNone)
            ++mCounts.mPointsMovedIn;
    }
    return true;
}

double TetPlc::Angle(const Tet& rT) const {
    return tet_min_dihedral(
        mPoints[static_cast<std::size_t>(rT[0])], mPoints[static_cast<std::size_t>(rT[1])],
        mPoints[static_cast<std::size_t>(rT[2])], mPoints[static_cast<std::size_t>(rT[3])]);
}

double TetPlc::Worst(const std::vector<Tet>& rCells) const {
    double worst = 180.0;
    for (const Tet& t : rCells)
        worst = std::min(worst, Angle(t));
    return worst;
}

bool TetPlc::AllOver(const std::vector<Tet>& rCells, double Deg) const {
    const TetDihedralBar bar(Deg);
    const auto at = [&](Vertex X) { return mPoints[static_cast<std::size_t>(X)]; };
    return std::all_of(rCells.begin(), rCells.end(), [&](const Tet& rT) {
        return bar.Passed(at(rT[0]), at(rT[1]), at(rT[2]), at(rT[3]));
    });
}

double TetPlc::Worst(const std::vector<Cell>& rCells) const {
    double worst = 180.0;
    for (const Cell c : rCells)
        worst = std::min(worst, Angle(V(c)));
    return worst;
}

// Flip a cell with an angle under `Below` degrees away, for cells that all
// have greater ones.
bool TetPlc::WayAway(Cell C, double Below, std::vector<Cell>& rOld, std::vector<Tet>& rMade) const {
    const double here = Angle(V(C));
    if (here > Below)
        return false;
    for (int k = 0; k < 4; ++k) {
        const std::int32_t across = mLinks[Slot(C, k)];
        if (across == kNone || mWall[Slot(C, k)] != kNone)
            continue;
        const Vertex apex = V(C)[static_cast<std::size_t>(k)];
        const Vertex beyond = V(across / 4)[static_cast<std::size_t>(across % 4)];
        const Tri f = Facet(C, k);
        rMade.clear();
        for (std::size_t j = 0; j < 3; ++j)
            if (Orient(f[j], f[(j + 1) % 3], beyond, apex) > 0)
                rMade.push_back({f[j], f[(j + 1) % 3], beyond, apex});
        if (rMade.size() == 3 && AllOver(rMade, here)) {
            rOld = {C, across / 4};
            return true;
        }
    }
    const Tet v = V(C);
    std::vector<Vertex> loop;
    return std::any_of(std::begin(kPlcEdge), std::end(kPlcEdge), [&](const auto& rE) {
        const Vertex p = v[static_cast<std::size_t>(rE[0])], q = v[static_cast<std::size_t>(rE[1])];
        return mSegmentOf.count(EdgeKey(p, q)) == 0 &&
               Refill(C, p, q, kFree, kFree, rOld, loop, rMade) == Refilled::Yes;
    });
}

bool TetPlc::FlipAway(Cell C, double Below) {
    std::vector<Cell> old;
    std::vector<Tet> made;
    if (!WayAway(C, Below, old, made))
        return false;
    Swap(old, made);
    return true;
}

void TetPlc::FlipAllAway(double Below, std::int64_t Since) {
    // Most have no way to go, which several threads find out ahead, block by block. That
    // holds until something changes at a corner of the cell.
    const bool ahead = parallel_workers() > 1;
    const auto since = [&](Cell C, std::int64_t When) {
        const Tet& r_v = V(C);
        return std::any_of(r_v.begin(), r_v.end(),
                           [&](Vertex X) { return mTouched[static_cast<std::size_t>(X)] > When; });
    };
    std::vector<Cell> ask;
    std::vector<std::uint8_t> stays;
    for (std::size_t from = 0; from < mCells.size(); from += kBlock) {
        const std::size_t to = std::min(mCells.size(), from + kBlock);
        const std::int64_t asked = mNumReplaced;
        stays.assign(to - from, 0);
        ask.clear();
        for (std::size_t c = from; ahead && c < to; ++c)
            if (Alive(static_cast<Cell>(c)) && since(static_cast<Cell>(c), Since))
                ask.push_back(static_cast<Cell>(c));
        mShared = true;
        parallel_for(
            ask.size(),
            [&](std::size_t I) {
                std::vector<Cell> old;
                std::vector<Tet> made;
                stays[static_cast<std::size_t>(ask[I]) - from] =
                    WayAway(ask[I], Below, old, made) ? 0 : 1;
            },
            64);
        mShared = false;
        for (std::size_t i = from; i < to; ++i) {
            const auto c = static_cast<Cell>(i);
            if (Alive(c) && since(c, Since) && (stays[i - from] == 0 || since(c, asked)))
                FlipAway(c, Below);
        }
    }
}

// Move a point inside onto the neighbour that leaves the best cells, when they
// are better than the worst of its own and that one is bad.
bool TetPlc::Collapse(Vertex P, double Below) {
    const Cell at = mVertexCell[static_cast<std::size_t>(P)];
    if (at == kNone || !Alive(at) || SlotOf(at, P) < 0)
        return true;  // collapsed already
    const std::vector<Cell> star = Star(P);
    double best = Worst(star);
    if (best >= Below)
        return false;
    std::vector<Tri> faces;
    std::vector<Vertex> around;
    for (const Cell c : star) {
        faces.push_back(Facet(c, SlotOf(c, P)));
        around.insert(around.end(), faces.back().begin(), faces.back().end());
    }
    std::sort(around.begin(), around.end());
    around.erase(std::unique(around.begin(), around.end()), around.end());
    std::vector<Tet> made;
    for (const Vertex q : around) {
        std::vector<Tet> cells;
        bool fine = true;
        for (const Tri& f : faces) {
            if (f[0] == q || f[1] == q || f[2] == q)
                continue;
            cells.push_back({f[0], f[1], f[2], q});
            fine = fine && Orient(f[0], f[1], f[2], q) > 0;
            if (!fine)
                break;
        }
        if (!fine)
            continue;
        if (const double worst = Worst(cells); worst > best) {
            best = worst;
            made = std::move(cells);
        }
    }
    if (made.empty())
        return false;
    Swap(star, made);
    return true;
}

void TetPlc::Finish(bool MovePoints) {
    const auto n = static_cast<Cell>(mCells.size());
    for (Cell c = 0; c < n; ++c) {
        if (!Alive(c))
            continue;
        if (mComponentOf[static_cast<std::size_t>(c)] == 0) {
            Kill(c);
            continue;
        }
        for (int k = 0; k < 4; ++k)
            if (mWall[Slot(c, k)] != kNone)
                mLinks[Slot(c, k)] = kNone;
    }
    mEdgePointCells.assign(mEdgePoints.size(), {});
    for (Cell c = 0; c < n; ++c)
        if (Alive(c))
            for (const Vertex v : V(c))
                if (!Exact(v))
                    mEdgePointCells[static_cast<std::size_t>(
                                        mEdgePointOf[static_cast<std::size_t>(v)])]
                        .push_back(c);
    std::vector<Vertex> left;
    for (std::size_t v = 0; v < mPoints.size(); ++v)
        if (mEdgePointOf[v] >= 0 &&
            !mEdgePointCells[static_cast<std::size_t>(mEdgePointOf[v])].empty())
            left.push_back(static_cast<Vertex>(v));
    // The moves that leave good cells first: a point squeezed in just under the
    // surface leaves no room for its neighbours.
    const double steps[] = {5.0, 1.0, 0.1, 1e-2, 1e-4, 0.0};
    // Nothing changes for a cell or a point while no cell around it does.
    struct Tried {
        std::int64_t mAt = -1;
        double mBest = 0.0;
    };
    std::vector<Tried> tried(mPoints.size());
    std::int64_t flipped = -1;
    for (std::size_t step = 0; MovePoints && step < std::size(steps) && !left.empty();) {
        // What lies flat on the surface leaves no room either.
        const std::int64_t now = mNumReplaced;
        FlipAllAway(1.0, flipped);
        flipped = now;
        std::vector<Vertex> again;
        for (const Vertex v : left) {
            Tried& r_tried = tried[static_cast<std::size_t>(v)];
            const bool same = r_tried.mAt >= mTouched[static_cast<std::size_t>(v)];
            if (same && r_tried.mBest < steps[step]) {
                again.push_back(v);
                continue;
            }
            const std::int64_t before = mNumReplaced;
            if (!MoveIn(v, steps[step], r_tried.mBest))
                again.push_back(v);
            r_tried.mAt = before;
        }
        step = again.size() == left.size() ? step + 1 : (again.empty() ? step : 0);
        left = std::move(again);
    }
    mCounts.mPointsLeft = static_cast<std::int64_t>(left.size());
    if (left.empty()) {
        // Points that moved in from edges close together are closer still.
        std::vector<Vertex> close;
        for (std::size_t v = 0; v < mPoints.size(); ++v)
            if (mInputOf[v] < 0 && mEdgePointOf[v] < 0)
                close.push_back(static_cast<Vertex>(v));
        std::vector<std::int64_t> seen(mPoints.size(), -1);
        for (std::size_t before = close.size() + 1; close.size() < before;) {
            before = close.size();
            close.erase(std::remove_if(close.begin(), close.end(),
                                       [&](Vertex P) {
                                           std::int64_t& r_seen = seen[static_cast<std::size_t>(P)];
                                           if (r_seen >= mTouched[static_cast<std::size_t>(P)])
                                               return false;
                                           r_seen = mNumReplaced;
                                           return Collapse(P, 5.0);
                                       }),
                        close.end());
        }
        return;
    }
    for (const Vertex v : left) {
        const EdgePoint& r_e =
            mEdgePoints[static_cast<std::size_t>(mEdgePointOf[static_cast<std::size_t>(v)])];
        if (r_e.mTriangle != kNone) {
            const auto& r_edges = mTriangleSegments[static_cast<std::size_t>(r_e.mTriangle)];
            mStuck.insert(mStuck.end(), r_edges.begin(), r_edges.end());
            continue;
        }
        for (std::size_t s = 0; s < mSegments.size(); ++s)
            if (mSegments[s].mA == r_e.mA && mSegments[s].mB == r_e.mB)
                mStuck.push_back(static_cast<std::int32_t>(s));
    }
    for (const Tet& v : mCells)
        if (v[0] != kFree && !(orient3d(At(v[0]), At(v[1]), At(v[2]), At(v[3])) > 0.0))
            plc_fail("points left on the surface's edges turn a tetrahedron over when rounded");
}

TetPlc::Result TetPlc::Take() const {
    Result out;
    std::vector<std::int64_t> index(mPoints.size(), -1);
    out.mPoints.resize(mVertexOf.size());
    for (std::size_t i = 0; i < mVertexOf.size(); ++i) {
        const auto v = static_cast<std::size_t>(mVertexOf[i]);
        out.mPoints[i] = mPoints[v];
        index[v] = mInputOf[v];
    }
    std::map<Tri, std::int32_t> walls;
    for (std::size_t c = 0; c < mCells.size(); ++c) {
        const Tet& v = mCells[c];
        if (v[0] == kFree || mComponentOf[c] == 0)
            continue;
        std::array<std::int64_t, 4> t{};
        for (std::size_t k = 0; k < 4; ++k) {
            std::int64_t& r_i = index[static_cast<std::size_t>(v[k])];
            if (r_i < 0) {
                r_i = static_cast<std::int64_t>(out.mPoints.size());
                out.mPoints.push_back(mPoints[static_cast<std::size_t>(v[k])]);
            }
            t[k] = r_i;
        }
        // orient3d has the other sign of the usual volume.
        std::swap(t[0], t[1]);
        out.mTets.push_back(t);
        out.mComponent.push_back(mComponentOf[c]);
        for (int k = 0; k < 4; ++k)
            if (const std::int32_t w = mWall[Slot(static_cast<Cell>(c), k)]; w != kNone)
                walls.emplace(Key(Facet(static_cast<Cell>(c), k)), w);
    }
    for (const auto& [key, t] : walls) {
        const Tri& r_t = mTriangles[static_cast<std::size_t>(t)];
        std::array<std::int64_t, 3> f{};
        for (std::size_t k = 0; k < 3; ++k)
            f[k] = index[static_cast<std::size_t>(key[k])];
        // Wound as the input's triangle.
        const auto normal = [&](const Vec3& rA, const Vec3& rB, const Vec3& rC) {
            return vec3_cross(vec3_sub(rB, rA), vec3_sub(rC, rA));
        };
        const Vec3 a = normal(mPoints[static_cast<std::size_t>(key[0])],
                              mPoints[static_cast<std::size_t>(key[1])],
                              mPoints[static_cast<std::size_t>(key[2])]);
        const Vec3 b = normal(mPoints[static_cast<std::size_t>(r_t[0])],
                              mPoints[static_cast<std::size_t>(r_t[1])],
                              mPoints[static_cast<std::size_t>(r_t[2])]);
        if (vec3_dot(a, b) < 0.0)
            std::swap(f[1], f[2]);
        out.mTriangles.push_back(f);
        out.mParent.push_back(mTriangleInput[static_cast<std::size_t>(t)]);
    }
    return out;
}

}  // namespace meshioplusplus::detail
