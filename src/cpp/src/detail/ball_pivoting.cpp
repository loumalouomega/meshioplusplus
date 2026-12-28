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

// The ball-pivoting algorithm; see the header.

// System includes
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <deque>
#include <unordered_map>
#include <utility>

// Project includes (private, not installed)
#include "ball_pivoting.hpp"
#include "geometry_utils.hpp"
#include "math_utils.hpp"
#include "union_find.hpp"

namespace meshioplusplus::detail {

namespace {

/// A sample this much of a radius inside a ball is in it.
constexpr double kBpaInside = 1e-7;
/// Samples hit within this angle of the first are hit at once.
constexpr double kBpaTie = 1e-6;
/// Nearest neighbours a seed triangle is looked for among.
constexpr std::size_t kBpaSeedNeighbours = 24;

using BpaTri = std::array<std::int64_t, 3>;
using BpaNear = std::vector<std::pair<double, std::int64_t>>;

enum class BpaEdgeState : char { Active, Boundary, Inner };

/// A directed edge of a triangle, the triangle's third vertex and the centre of
/// the ball that rests on it.
struct BpaEdge {
    std::int64_t mFrom, mTo, mOpposite;
    Vec3 mCentre;
    BpaEdgeState mState;
};

class BpaFront {
public:
    BpaFront(const PointKnn& rCloud, const std::vector<Vec3>& rNormals)
        : mCloud(rCloud),
          mP(rCloud.Points()),
          mN(rNormals),
          mUsed(mP.size(), 0),
          mOpen(mP.size(), 0) {}

    void Run(double Radius) {
        mRadius = Radius;
        Reopen();
        Grow();
        for (std::size_t i = 0; i < mP.size(); ++i)
            if (mUsed[i] == 0 && Seed(static_cast<std::int64_t>(i)))
                Grow();
    }

    std::vector<BpaTri> Take() { return std::move(mTris); }

private:
    static std::uint64_t Key(std::int64_t A, std::int64_t B) {
        return (static_cast<std::uint64_t>(A) << 32U) | static_cast<std::uint64_t>(B);
    }
    const Vec3& P(std::int64_t I) const { return mP[static_cast<std::size_t>(I)]; }
    const Vec3& N(std::int64_t I) const { return mN[static_cast<std::size_t>(I)]; }

    /// The centre of the ball that rests on (A, B, C) on the side it winds
    /// about, and whether there is one and the samples' normals agree.
    bool Rest(std::int64_t A, std::int64_t B, std::int64_t C, Vec3& rCentre) const {
        const Vec3 u = vec3_sub(P(B), P(A)), v = vec3_sub(P(C), P(A));
        const Vec3 n = vec3_cross(u, v);
        const double n2 = vec3_norm_sq(n), u2 = vec3_norm_sq(u), v2 = vec3_norm_sq(v);
        if (!(n2 > 1e-20 * u2 * v2))
            return false;
        if (!(vec3_dot(n, vec3_add(vec3_add(N(A), N(B)), N(C))) > 0.0))
            return false;
        // The circumcentre from A, then up the normal.
        const Vec3 to = vec3_scale(
            vec3_add(vec3_scale(vec3_cross(v, n), u2), vec3_scale(vec3_cross(n, u), v2)), 0.5 / n2);
        const double up2 = mRadius * mRadius - vec3_norm_sq(to);
        if (!(up2 >= 0.0))
            return false;
        rCentre = vec3_add(P(A), vec3_add(to, vec3_scale(n, std::sqrt(up2 / n2))));
        return true;
    }

    /// Whether the ball about @p rCentre holds none of @p rNear but the three.
    bool Empty(const Vec3& rCentre, const BpaNear& rNear, std::int64_t A, std::int64_t B,
               std::int64_t C) const {
        const double r = mRadius * (1.0 - kBpaInside);
        return std::none_of(rNear.begin(), rNear.end(), [&](const auto& rQ) {
            const std::int64_t q = rQ.second;
            return q != A && q != B && q != C && vec3_norm_sq(vec3_sub(P(q), rCentre)) < r * r;
        });
    }

    /// Whether the directed edge can be added: free in its direction, and open
    /// if the other direction is there.
    bool Free(std::int64_t A, std::int64_t B) const {
        if (mAt.count(Key(A, B)) != 0)
            return false;
        const auto twin = mAt.find(Key(B, A));
        return twin == mAt.end() || mEdges[twin->second].mState != BpaEdgeState::Inner;
    }
    /// Whether a vertex can take another triangle: new, or on an open edge.
    bool Reachable(std::int64_t V) const {
        const auto v = static_cast<std::size_t>(V);
        return mUsed[v] == 0 || mOpen[v] > 0;
    }

    void AddEdge(std::int64_t A, std::int64_t B, std::int64_t Opposite, const Vec3& rCentre) {
        const std::size_t id = mEdges.size();
        const auto twin = mAt.find(Key(B, A));
        const bool closes = twin != mAt.end();
        mEdges.push_back(
            {A, B, Opposite, rCentre, closes ? BpaEdgeState::Inner : BpaEdgeState::Active});
        mAt.emplace(Key(A, B), id);
        const int change = closes ? -1 : 1;
        mOpen[static_cast<std::size_t>(A)] += change;
        mOpen[static_cast<std::size_t>(B)] += change;
        if (closes)
            mEdges[twin->second].mState = BpaEdgeState::Inner;
        else
            mFront.push_back(id);
    }

    void AddTriangle(std::int64_t A, std::int64_t B, std::int64_t C, const Vec3& rCentre) {
        mTris.push_back({A, B, C});
        for (const std::int64_t v : {A, B, C})
            mUsed[static_cast<std::size_t>(v)] = 1;
        AddEdge(A, B, C, rCentre);
        AddEdge(B, C, A, rCentre);
        AddEdge(C, A, B, rCentre);
    }

    /// Edges the last ball fell through: with the new one resting on their
    /// triangle, they are in the front again.
    void Reopen() {
        BpaNear near;
        for (std::size_t e = 0; e < mEdges.size(); ++e) {
            BpaEdge& edge = mEdges[e];
            if (edge.mState != BpaEdgeState::Boundary)
                continue;
            Vec3 centre{};
            if (!Rest(edge.mFrom, edge.mTo, edge.mOpposite, centre))
                continue;
            mCloud.WithinRadius(centre, mRadius, near);
            if (!Empty(centre, near, edge.mFrom, edge.mTo, edge.mOpposite))
                continue;
            edge.mCentre = centre;
            edge.mState = BpaEdgeState::Active;
            mFront.push_back(e);
        }
    }

    bool Seed(std::int64_t I) {
        BpaNear near;
        mCloud.WithinRadius(P(I), 2.0 * mRadius, near);
        BpaNear close = near;
        std::sort(close.begin(), close.end());
        close.erase(std::remove_if(close.begin(), close.end(),
                                   [&](const auto& rQ) {
                                       return rQ.second == I ||
                                              mUsed[static_cast<std::size_t>(rQ.second)] != 0;
                                   }),
                    close.end());
        close.resize(std::min(close.size(), kBpaSeedNeighbours));
        for (std::size_t j = 0; j < close.size(); ++j)
            for (std::size_t k = 0; k < j; ++k) {
                std::int64_t a = close[k].second, b = close[j].second;
                const Vec3 n = GeometryUtils::TriangleNormal(P(I), P(a), P(b));
                if (vec3_dot(n, N(I)) < 0.0)
                    std::swap(a, b);
                Vec3 centre{};
                if (Rest(I, a, b, centre) && Empty(centre, near, I, a, b)) {
                    AddTriangle(I, a, b, centre);
                    return true;
                }
            }
        return false;
    }

    void Grow() {
        while (!mFront.empty()) {
            const std::size_t e = mFront.front();
            mFront.pop_front();
            if (mEdges[e].mState == BpaEdgeState::Active && !Pivot(e))
                mEdges[e].mState = BpaEdgeState::Boundary;
        }
    }

    bool Pivot(std::size_t E) {
        const BpaEdge edge = mEdges[E];
        const Vec3 middle = vec3_scale(vec3_add(P(edge.mFrom), P(edge.mTo)), 0.5);
        const Vec3 axis = MathUtils::UnitByDivision(vec3_sub(P(edge.mTo), P(edge.mFrom)));
        const Vec3 from = vec3_sub(edge.mCentre, middle);
        mCloud.WithinRadius(middle, 2.0 * mRadius, mNear);
        struct Hit {
            double mAngle;
            std::int64_t mPoint;
            Vec3 mCentre;
        };
        std::vector<Hit> hits;
        double first = 1e300;
        for (const auto& [d2, q] : mNear) {
            if (q == edge.mFrom || q == edge.mTo || q == edge.mOpposite)
                continue;
            Vec3 centre{};
            if (!Rest(edge.mTo, edge.mFrom, q, centre))
                continue;
            const Vec3 to = vec3_sub(centre, middle);
            double angle = std::atan2(vec3_dot(axis, vec3_cross(from, to)), vec3_dot(from, to));
            if (angle < -kBpaTie)
                angle += 2.0 * MathUtils::kPi;
            if (angle > first + kBpaTie)
                continue;
            first = std::min(first, angle);
            hits.push_back({angle, q, centre});
        }
        std::sort(hits.begin(), hits.end(), [](const Hit& rA, const Hit& rB) {
            return rA.mAngle != rB.mAngle ? rA.mAngle < rB.mAngle : rA.mPoint < rB.mPoint;
        });
        for (const Hit& hit : hits) {
            if (hit.mAngle > first + kBpaTie)
                break;
            if (!Reachable(hit.mPoint) || !Free(edge.mFrom, hit.mPoint) ||
                !Free(hit.mPoint, edge.mTo) ||
                !Empty(hit.mCentre, mNear, edge.mFrom, edge.mTo, hit.mPoint))
                continue;
            AddTriangle(edge.mTo, edge.mFrom, hit.mPoint, hit.mCentre);
            return true;
        }
        return false;
    }

    const PointKnn& mCloud;
    const std::vector<Vec3>& mP;
    const std::vector<Vec3>& mN;
    double mRadius = 0.0;
    std::vector<char> mUsed;
    std::vector<std::int32_t> mOpen;  ///< open edges at each point
    std::vector<BpaEdge> mEdges;
    std::unordered_map<std::uint64_t, std::size_t> mAt;
    std::deque<std::size_t> mFront;
    std::vector<BpaTri> mTris;
    BpaNear mNear;
};

/// Take out, at every vertex where several fans meet, all but the largest,
/// until no vertex has more than one.
void bpa_one_fan(std::vector<BpaTri>& rTris, std::size_t NumPoints) {
    for (bool again = true; again;) {
        again = false;
        std::vector<std::size_t> start(NumPoints + 1, 0);
        for (const BpaTri& t : rTris)
            for (const std::int64_t v : t)
                ++start[static_cast<std::size_t>(v) + 1];
        for (std::size_t v = 0; v < NumPoints; ++v)
            start[v + 1] += start[v];
        std::vector<std::size_t> at(3 * rTris.size()), fill(start.begin(), start.end() - 1);
        for (std::size_t t = 0; t < rTris.size(); ++t)
            for (const std::int64_t v : rTris[t])
                at[fill[static_cast<std::size_t>(v)]++] = t;
        std::vector<char> drop(rTris.size(), 0);
        for (std::size_t v = 0; v < NumPoints; ++v) {
            const std::size_t n = start[v + 1] - start[v];
            if (n < 2)
                continue;
            // Two triangles of the star are neighbours when they share a second
            // vertex.
            UnionFind<std::size_t> fans(n);
            std::vector<std::pair<std::int64_t, std::size_t>> spokes;
            for (std::size_t i = 0; i < n; ++i)
                for (const std::int64_t w : rTris[at[start[v] + i]])
                    if (w != static_cast<std::int64_t>(v))
                        spokes.emplace_back(w, i);
            std::sort(spokes.begin(), spokes.end());
            for (std::size_t i = 1; i < spokes.size(); ++i)
                if (spokes[i].first == spokes[i - 1].first)
                    fans.Unite(spokes[i].second, spokes[i - 1].second);
            std::vector<std::size_t> size(n, 0);
            for (std::size_t i = 0; i < n; ++i)
                ++size[fans.Find(i)];
            const auto keep =
                static_cast<std::size_t>(std::max_element(size.begin(), size.end()) - size.begin());
            if (size[keep] == n)
                continue;
            for (std::size_t i = 0; i < n; ++i)
                if (fans.Find(i) != keep)
                    drop[at[start[v] + i]] = 1;
            again = true;
        }
        std::size_t kept = 0;
        for (std::size_t t = 0; t < rTris.size(); ++t)
            if (drop[t] == 0)
                rTris[kept++] = rTris[t];
        rTris.resize(kept);
    }
}

}  // namespace

std::vector<BpaTri> ball_pivoting(const PointKnn& rCloud, const std::vector<Vec3>& rNormals,
                                  const std::vector<double>& rRadii) {
    BpaFront front(rCloud, rNormals);
    for (const double r : rRadii)
        front.Run(r);
    std::vector<BpaTri> out = front.Take();
    bpa_one_fan(out, rNormals.size());
    return out;
}

}  // namespace meshioplusplus::detail
