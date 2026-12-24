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
#include <cmath>
#include <iterator>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>

// Project includes
#include "meshioplusplus/detail/point_triangle.hpp"

// Project includes (private, not installed)
#include "dt3d.hpp"
#include "fem_kernels.hpp"
#include "predicates.hpp"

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
    mPoints.push_back(rP);
    mEdgePointOf.push_back(-1);
    mInputOf.push_back(Input);
    mRank.push_back(-1);
    mVertexCell.push_back(kNone);
    for (const double x : rP)
        mMagnitude = std::max(mMagnitude, std::fabs(x));
    return static_cast<Vertex>(mPoints.size() - 1);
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
    }
    const Vertex v = AddVertex(p, -1);
    mEdgePointOf.back() = static_cast<std::int32_t>(mEdgePoints.size());
    mEdgePoints.push_back(std::move(e));
    return v;
}

std::array<Expansion, 3> TetPlc::Coordinates(Vertex A) const {
    if (const std::int32_t e = mEdgePointOf[static_cast<std::size_t>(A)]; e >= 0)
        return mEdgePoints[static_cast<std::size_t>(e)].mX;
    return {exp_of(At(A)[0]), exp_of(At(A)[1]), exp_of(At(A)[2])};
}

int TetPlc::Orient(Vertex A, Vertex B, Vertex C, Vertex D) const {
    if (Exact(A) && Exact(B) && Exact(C) && Exact(D))
        return plc_sign(orient3d(At(A), At(B), At(C), At(D)));
    // The rounded points first: each coordinate is within an ulp of the exact
    // one, so a difference is within `e` of its own, and a determinant that is
    // larger than what that can change has the exact sign.
    double m[3][3];
    double most = 0.0, size = 0.0;
    const Vertex row[3] = {A, B, C};
    for (std::size_t k = 0; k < 3; ++k) {
        size = std::max(size, std::fabs(At(D)[k]));
        for (std::size_t i = 0; i < 3; ++i) {
            m[i][k] = At(row[i])[k] - At(D)[k];
            most = std::max(most, std::fabs(m[i][k]));
            size = std::max(size, std::fabs(At(row[i])[k]));
        }
    }
    const double det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) +
                       m[0][1] * (m[1][2] * m[2][0] - m[1][0] * m[2][2]) +
                       m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    constexpr double ulp = std::numeric_limits<double>::epsilon();
    if (std::fabs(det) > 128.0 * ulp * size * most * most)
        return plc_sign(det);
    const PlcVec d = Coordinates(D);
    return exp_sign(plc_det(plc_sub(Coordinates(A), d), plc_sub(Coordinates(B), d),
                            plc_sub(Coordinates(C), d)));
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
    std::sort(T.begin(), T.end());
    return T;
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
    std::vector<std::pair<Tri, std::int32_t>> facets;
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
            if (const std::int32_t e = mEdgePointOf[static_cast<std::size_t>(v)];
                e >= 0 && !mEdgePointCells.empty())
                mEdgePointCells[static_cast<std::size_t>(e)].push_back(c);
        }
        mLast = c;
    }
    std::sort(facets.begin(), facets.end());
    for (std::size_t i = 0; i < facets.size();) {
        if (i + 1 < facets.size() && facets[i].first == facets[i + 1].first) {
            const auto a = static_cast<std::size_t>(facets[i].second);
            const auto b = static_cast<std::size_t>(facets[i + 1].second);
            mLinks[a] = facets[i + 1].second;
            mLinks[b] = facets[i].second;
            // A wall on the rim of the hole stays; the cell outside knows it.
            mWall[a] = mWall[b] = std::max(mWall[a], mWall[b]);
            i += 2;
            continue;
        }
        const auto it = pWalls ? pWalls->find(facets[i].first) : Walls::const_iterator{};
        if (!pWalls || it == pWalls->end())
            throw std::logic_error("tet_plc: a facet of the filling meets nothing");
        mWall[static_cast<std::size_t>(facets[i].second)] = it->second;
        ++i;
    }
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
    std::vector<Cell> out{mVertexCell[static_cast<std::size_t>(A)]};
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
    for (const Cell c : Star(A))
        if (SlotOf(c, B) >= 0)
            return true;
    return false;
}

std::int32_t TetPlc::FindFacet(const Tri& rT) const {
    for (const Cell c : Star(rT[0])) {
        if (SlotOf(c, rT[1]) < 0 || SlotOf(c, rT[2]) < 0)
            continue;
        for (int k = 0; k < 4; ++k) {
            const Vertex v = V(c)[static_cast<std::size_t>(k)];
            if (v != rT[0] && v != rT[1] && v != rT[2])
                return static_cast<std::int32_t>(Slot(c, k));
        }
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
    // so the facet tried first changes, and in the end every cell is asked.
    const std::size_t limit = 1000 + mCells.size();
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

bool TetPlc::InsertVertex(Vertex P, Cell Seed, double Clearance) {
    // The cells P lies in or on: the hole whatever the spheres say.
    std::vector<Cell> core{Seed};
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
    std::vector<Cell> refused;
    std::vector<Cell> hole;
    std::vector<Tet> made;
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
        if (refused.size() == before && mFlips && mNumComponents == 0) {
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

void TetPlc::SplitSubsegment(Vertex A, Vertex B) {
    const std::int32_t id = mSegmentOf.at(EdgeKey(A, B));
    Segment& r_s = mSegments[static_cast<std::size_t>(id)];
    auto at = std::find_if(r_s.mChain.begin(), r_s.mChain.end(),
                           [&](const auto& rP) { return rP.second == A || rP.second == B; });
    const double lo = at->first, hi = (at + 1)->first;
    const Vertex first = at->second, last = (at + 1)->second;
    const Vec3 e = vec3_sub(mPoints[static_cast<std::size_t>(r_s.mB)],
                            mPoints[static_cast<std::size_t>(r_s.mA)]);
    const double length = std::sqrt(vec3_dot(e, e));
    double t = 0.5 * (lo + hi);
    if (lo == 0.0 || hi == 1.0) {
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
    if (!(t > lo && t < hi) || (hi - lo) < 0x1p-40)
        plc_fail(named + " cannot be recovered: another part of the surface touches it");
    const Vertex v = AddEdgePoint(r_s.mA, r_s.mB, t);
    r_s.mChain.insert(at + 1, {t, v});
    mSegmentOf.erase(EdgeKey(A, B));
    mSegmentOf.emplace(EdgeKey(first, v), id);
    mSegmentOf.emplace(EdgeKey(v, last), id);
    mLast = mVertexCell[static_cast<std::size_t>(first)];
    const Cell seed = Locate(v);
    if (seed == kNone || !InsertVertex(v, seed))
        plc_fail(named + " cannot be split");
    for (const Vertex end : {first, last})
        if (!HasEdge(end, v))
            mLost.emplace_back(end, v);
    ++mCounts.mEdgePoints;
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
                if ((k > i + 1 && split[near] == 0) || (k + 1 < i + span && split[far] == 0) ||
                    !cells(rArc[i], rArc[k], rArc[i + span], pair))
                    continue;
                double angle = std::min(least[near], least[far]);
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
bool TetPlc::RemoveEdge(Cell C, Vertex P, Vertex Q, Vertex A, Vertex B, int Depth) {
    if (mSegmentOf.count(EdgeKey(P, Q)))
        return false;
    std::vector<Cell> ring;
    std::vector<Vertex> loop, cut;
    std::vector<Tet> made;
    for (int round = 0; round < 8; ++round) {
        Cell first = C;
        if (round > 0) {
            first = kNone;
            for (const Cell c : Star(P))
                if (SlotOf(c, Q) >= 0 && (first == kNone || SlotOf(c, A) >= 0))
                    first = c;
            if (first == kNone)
                return true;  // gone with another
        }
        AroundEdge(first, P, Q, ring);
        Vertex from = A;
        if (SlotOf(first, A) < 0)
            for (const Vertex v : V(first))
                if (v != P && v != Q && v != kInfinite)
                    from = v;
        int turn = 0;
        if (!RingOf(P, Q, from, ring, loop, turn))
            return false;
        // A wall on the edge holds it.
        for (const Cell r : ring)
            for (int k = 0; k < 4; ++k)
                if (mWall[Slot(r, k)] != kNone && V(r)[static_cast<std::size_t>(k)] != P &&
                    V(r)[static_cast<std::size_t>(k)] != Q)
                    return false;
        made.clear();
        cut = loop;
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
                return false;
            for (const Cell r : ring) {
                if (SlotOf(r, kInfinite) < 0 || SlotOf(r, x) < 0)
                    continue;
                for (const Vertex drop : {P, Q}) {
                    made.push_back(V(r));
                    made.back()[static_cast<std::size_t>(SlotOf(r, drop))] = y;
                }
            }
        }
        const auto at = std::find(cut.begin(), cut.end(), A);
        const auto to = std::find(cut.begin(), cut.end(), B);
        if (at == cut.end() || to == cut.end()) {
            fine = FillRing(cut, P, Q, turn, made);
        } else {
            // The new edge, and a polygon on each side of it (none on one
            // side when it is the hull's own diagonal).
            const auto lo = std::min(at, to), hi = std::max(at, to);
            const std::vector<Vertex> inner(lo, hi + 1);
            std::vector<Vertex> outer(hi, cut.end());
            outer.insert(outer.end(), cut.begin(), lo + 1);
            for (const auto& r_arc : {inner, outer})
                fine = fine && (r_arc.size() > 2 ? FillRing(r_arc, P, Q, turn, made) : hull);
        }
        if (fine && mNumComponents > 0 && Worst(ring) >= Worst(made))
            return false;
        if (fine) {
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
    for (const Cell c : Star(A)) {
        if (GhostSlot(c) >= 0)
            continue;
        const int own = SlotOf(c, A);
        const Tri f = Facet(c, own);
        const std::int32_t across = mLinks[Slot(c, own)];
        if (Orient(f[0], f[1], f[2], B) >= 0)
            continue;
        std::array<int, 3> o{};
        for (std::size_t k = 0; k < 3; ++k)
            o[k] = Orient(f[k], f[(k + 1) % 3], B, A);
        if (*std::min_element(o.begin(), o.end()) < 0)
            continue;
        const auto zeros = std::count(o.begin(), o.end(), 0);
        if (zeros == 0) {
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
    return false;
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

void TetPlc::Forget(std::size_t Keep) {
    mPoints.resize(Keep);
    mEdgePointOf.resize(Keep);
    mInputOf.resize(Keep);
    mRank.resize(Keep);
    mVertexCell.resize(Keep);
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
    for (const auto& r_edge : edges)
        for (const Cell c : Star(r_edge[0]))
            if (GhostSlot(c) < 0 && SlotOf(c, r_edge[1]) >= 0) {
                if (Points ? SwapDiagonal(c, r_edge[0], r_edge[1], A)
                           : RemoveEdge(c, r_edge[0], r_edge[1], A, B, Depth))
                    return true;
                break;
            }
    return false;
}

// Flips until the edge is there.
bool TetPlc::FlipIn(Vertex A, Vertex B, int Depth, bool Points) {
    for (int k = 0; k < 100; ++k) {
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
    // Flips first, while they lead anywhere; then points, flipping again after
    // each, since the pieces of an edge cross less.
    for (int depth = 0; mFlips && depth <= kMaxDepth; ++depth)
        for (std::size_t before = mLost.size() + 1; mLost.size() < before;) {
            before = mLost.size();
            mLost.erase(std::remove_if(mLost.begin(), mLost.end(),
                                       [&](const auto& rE) {
                                           return HasEdge(rE.first, rE.second) ||
                                                  FlipIn(rE.first, rE.second, std::min(depth, 1),
                                                         depth > 1);
                                       }),
                        mLost.end());
        }
    const std::size_t limit = 100000 + 100 * mSegments.size();
    // NOLINTNEXTLINE(modernize-loop-convert): a split adds to the list
    for (std::size_t i = 0; i < mLost.size(); ++i) {
        const auto [a, b] = mLost[i];
        const auto it = mSegmentOf.find(EdgeKey(a, b));
        if (it == mSegmentOf.end())
            continue;  // split meanwhile
        bool there = false;
        for (const Cell c : Star(a))
            for (const Vertex x : V(c)) {
                there = there || x == b;
                if (x != a && x != b && x != kInfinite && Between(a, x, b)) {
                    const Segment& s = mSegments[static_cast<std::size_t>(it->second)];
                    plc_refuse("a point of the surface lies on the edge between triangles " +
                               std::to_string(s.mTriangles[0]) + " and " +
                               std::to_string(s.mTriangles[1]));
                }
            }
        if (there || (mFlips && FlipIn(a, b, 1, true)))
            continue;
        if (static_cast<std::size_t>(mCounts.mEdgePoints) > limit)
            plc_fail("the surface's edges take too many points to recover");
        SplitSubsegment(a, b);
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

// The Delaunay triangles of the outline's points, in the surface triangle's
// plane: the circle of three is where any sphere through them and a fourth
// point off the plane cuts it, and the perturbation agrees, the fourth point's
// cofactor being zero.
std::vector<TetPlc::Tri> TetPlc::SplitTriangle(const std::vector<Vertex>& rOutline) const {
    if (rOutline.size() == 3)
        return {{rOutline[0], rOutline[1], rOutline[2]}};
    if (mFlips)
        // Diagonals the mesh has, flips having put them there: along each.
        for (std::size_t i = 0; i + 2 < rOutline.size(); ++i)
            for (std::size_t j = i + 2; j < rOutline.size(); ++j) {
                if ((i == 0 && j + 1 == rOutline.size()) || !HasEdge(rOutline[i], rOutline[j]))
                    continue;
                const auto at = [&](std::size_t K) {
                    return rOutline.begin() + static_cast<std::ptrdiff_t>(K);
                };
                std::vector<Vertex> rest(at(0), at(i + 1));
                rest.insert(rest.end(), at(j), rOutline.end());
                std::vector<Tri> pieces = SplitTriangle({at(i), at(j + 1)});
                const std::vector<Tri> others = SplitTriangle(rest);
                pieces.insert(pieces.end(), others.begin(), others.end());
                return pieces;
            }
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
    std::vector<Tri> pieces = SplitTriangle(Outline(T));
    if (mFlips) {
        bool any = false;
        for (const Tri& p : pieces)
            any = FindFacet(p) == kNone || any;
        for (int round = 0; any && round < 3; ++round) {
            any = false;
            for (const Tri& p : pieces)
                any = (FindFacet(p) == kNone && !FlipIn(p)) || any;
            pieces = SplitTriangle(Outline(T));
        }
    }
    std::vector<Tri> missing;
    const auto wall = [&](std::int32_t At) {
        for (const std::int32_t slot : {At, mLinks[static_cast<std::size_t>(At)]}) {
            std::int32_t& r_wall = mWall[static_cast<std::size_t>(slot)];
            if (r_wall != kNone && r_wall != T)
                plc_refuse("triangles " +
                           std::to_string(mTriangleInput[static_cast<std::size_t>(r_wall)]) +
                           " and " + std::to_string(mTriangleInput[static_cast<std::size_t>(T)]) +
                           " overlap");
            r_wall = T;
        }
    };
    for (const Tri& p : pieces) {
        const std::int32_t at = FindFacet(p);
        if (at == kNone)
            missing.push_back(p);
        else
            wall(at);
    }
    if (missing.empty())
        return;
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
    std::vector<std::uint8_t> done(missing.size(), 0);
    for (std::size_t i = 0; i < missing.size(); ++i) {
        if (done[group[i]])
            continue;
        done[group[i]] = 1;
        std::vector<Tri> mine;
        for (std::size_t j = 0; j < missing.size(); ++j)
            if (group[j] == group[i])
                mine.push_back(missing[j]);
        RecoverPieces(T, mine);
    }
}

void TetPlc::RecoverPieces(std::int32_t T, const std::vector<Tri>& rPieces) {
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
        if (GiftWrap(shell[h], vertices[h], made))
            continue;
        if (mFlips) {
            mOutOfReach.push_back(T);
            return;
        }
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
            if (!std::binary_search(have.begin(), have.end(), EdgeKey(p, q))) {
                mOutOfReach.push_back(T);
                return;
            }
    }
    Replace(hole, made, 0, &walls);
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
    const auto turned = [](const Tri& rT) {
        const std::size_t r = rT[0] < rT[1] ? (rT[0] < rT[2] ? 0 : 2) : (rT[1] < rT[2] ? 1 : 2);
        return Tri{rT[r], rT[(r + 1) % 3], rT[(r + 2) % 3]};
    };
    std::map<Tri, bool> open;
    std::vector<Tri> stack;
    for (const Tri& f : rShell) {
        stack.push_back(turned(f));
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
        if (apex == kNone || ++made > limit)
            return false;
        rOut.push_back({f[0], f[1], f[2], apex});
        open[f] = false;
        for (std::size_t k = 0; k < 3; ++k) {
            const Vertex a = f[k], b = f[(k + 1) % 3];
            // The new facet as its far side asks for it, and as this side does.
            const Tri next = turned({a, b, apex}), here = turned({b, a, apex});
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
    for (const std::int32_t s : rStuck) {
        extra.resize(std::max(extra.size(), static_cast<std::size_t>(s) + 1), 0);
        ++extra[static_cast<std::size_t>(s)];
    }
    for (std::int64_t attempt = 0; attempt < kMaxAttempts; ++attempt) {
        try {
            Build(rPoints, rTriangles, true, extra);
        } catch (const PlcInput&) {
            throw;
        } catch (const std::exception&) {
            break;
        }
        mCounts.mRestarts = attempt;
        if (mOutOfReach.empty())
            return;
        extra.resize(mSegments.size(), 0);
        std::vector<std::int32_t> split;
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
                   const std::vector<std::int32_t>& rExtra) {
    *this = TetPlc();
    mFlips = Flips;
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
    for (std::size_t i = 0; i < rExtra.size(); ++i)
        for (std::int32_t k = 0; k < rExtra[i]; ++k) {
            const auto& r_chain = mSegments[i].mChain;
            std::size_t widest = 0;
            for (std::size_t j = 1; j + 1 < r_chain.size(); ++j)
                if (r_chain[j + 1].first - r_chain[j].first >
                    r_chain[widest + 1].first - r_chain[widest].first)
                    widest = j;
            SplitSubsegment(r_chain[widest].second, r_chain[widest + 1].second);
        }
    RecoverEdges();
    for (std::size_t t = 0; t < mTriangles.size(); ++t)
        RecoverTriangle(static_cast<std::int32_t>(t));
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
    Vec3& r_p = mPoints[static_cast<std::size_t>(P)];
    const auto attempt = [&](const Vec3& rWay, double Step) {
        r_p = vec3_add(s, vec3_scale(rWay, Step));
        double least = 180.0;
        for (const Tri& f : rFaces) {
            if (Orient(f[0], f[1], f[2], P) <= 0)
                return false;
            least = std::min(least, tet_min_dihedral(mPoints[static_cast<std::size_t>(f[0])],
                                                     mPoints[static_cast<std::size_t>(f[1])],
                                                     mPoints[static_cast<std::size_t>(f[2])], r_p));
        }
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
        for (int i = 0; i < 52 && found < 4; ++i) {
            Vec3 d = rInward;
            for (int k = 0; k < 200; ++k) {
                std::size_t worst = normal.size();
                double least = std::numeric_limits<double>::max();
                for (std::size_t j = 0; j < normal.size(); ++j)
                    if (const double w = vec3_dot(normal[j], d);
                        height[j] < 2.0 * step && w < least) {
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
    r_p = where;
    return best;
}

bool TetPlc::MoveIn(Vertex S, double Least) {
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
    // Each triangle's corners around S, end to end along the edge S is on.
    std::map<std::int32_t, std::vector<Vertex>> paths;
    for (const auto& [t, fan] : fans) {
        std::vector<Vertex> path;
        for (const auto& [a, b] : fan)
            if (std::none_of(fan.begin(), fan.end(),
                             [&](const auto& rE) { return rE.second == a; }))
                path.push_back(a);
        if (path.size() != 1)
            return false;
        while (fan.count(path.back()))
            path.push_back(fan.at(path.back()));
        if (path.size() != fan.size() + 1 || path.size() < 3)
            return false;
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
    const Vertex first = paths.begin()->second.front(), second = paths.begin()->second.back();
    double best = -1.0;
    std::vector<Vertex> centre;  // of each group: a neighbour, or kNone for a new point
    std::vector<Vec3> placed;
    std::vector<Walls> walls;
    std::map<std::int32_t, std::vector<Tri>> best_whole;
    for (const Vertex onto : {first, second, kNone}) {
        std::map<std::int32_t, std::vector<Tri>> whole;
        bool fine = true;
        for (const auto& [t, path] : paths) {
            const Vertex apex = std::find_if(groups.begin(), groups.end(), [&](const Group& rG) {
                                    return rG.mApex.count(t) != 0;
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
            if (path.front() != onto && path.back() != onto)
                return false;
            for (std::size_t i = 0; i + 1 < path.size(); ++i)
                if (path[i] != onto && path[i + 1] != onto) {
                    fine = fine && turn(onto, path[i], path[i + 1]) > 0;
                    r_whole.push_back({onto, path[i], path[i + 1]});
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

double TetPlc::Worst(const std::vector<Cell>& rCells) const {
    double worst = 180.0;
    for (const Cell c : rCells)
        worst = std::min(worst, Angle(V(c)));
    return worst;
}

// Flip a cell with an angle under `Below` degrees away, for cells that all
// have greater ones.
bool TetPlc::FlipAway(Cell C, double Below) {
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
        std::vector<Tet> made;
        for (std::size_t j = 0; j < 3; ++j)
            if (Orient(f[j], f[(j + 1) % 3], beyond, apex) > 0)
                made.push_back({f[j], f[(j + 1) % 3], beyond, apex});
        if (made.size() == 3 && Worst(made) > here) {
            Swap({C, across / 4}, made);
            return true;
        }
    }
    const std::int64_t before = mNumReplaced;
    const Tet v = V(C);
    for (const auto& r_e : kPlcEdge) {
        RemoveEdge(C, v[static_cast<std::size_t>(r_e[0])], v[static_cast<std::size_t>(r_e[1])],
                   kFree, kFree, 0);
        if (mNumReplaced != before)
            return true;
    }
    return false;
}

// Move a point inside onto the neighbour that leaves the best cells, when they
// are better than the worst of its own and that one is bad.
bool TetPlc::Collapse(Vertex P, double Below) {
    if (!Alive(mVertexCell[static_cast<std::size_t>(P)]) ||
        SlotOf(mVertexCell[static_cast<std::size_t>(P)], P) < 0)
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
    for (std::size_t step = 0; MovePoints && step < std::size(steps) && !left.empty();) {
        // What lies flat on the surface leaves no room either.
        for (Cell c = 0; static_cast<std::size_t>(c) < mCells.size(); ++c)
            if (Alive(c))
                FlipAway(c, 1.0);
        std::vector<Vertex> again;
        for (const Vertex v : left)
            if (!MoveIn(v, steps[step]))
                again.push_back(v);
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
        for (std::size_t before = close.size() + 1; close.size() < before;) {
            before = close.size();
            close.erase(std::remove_if(close.begin(), close.end(),
                                       [&](Vertex P) { return Collapse(P, 5.0); }),
                        close.end());
        }
        return;
    }
    for (const Vertex v : left) {
        const EdgePoint& r_e =
            mEdgePoints[static_cast<std::size_t>(mEdgePointOf[static_cast<std::size_t>(v)])];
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
