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
#include "tet_cavity.hpp"

// System includes
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>

namespace meshioplusplus::detail {

namespace {

// The vertices a cavity may have: a bit each in the candidate masks.
constexpr std::size_t kTcvMaxVerts = 32;
constexpr std::size_t kTcvNone = static_cast<std::size_t>(-1);

// The corners of face `i` (opposite corner i) wound so that (f0, f1, f2, t[i])
// is positive when t is.
constexpr int kTcvFace[4][3] = {{1, 3, 2}, {0, 2, 3}, {0, 3, 1}, {0, 1, 2}};

// The tetrahedra with their neighbours across each face, edited in place.
struct TcvMesh {
    std::vector<TetFlipTet> mTets;
    std::vector<double> mQuality;
    std::vector<std::uint8_t> mAlive;
    std::vector<std::int64_t> mAcross;  // 4 per tet: 4 t' + face', or -1 on the boundary
    std::vector<std::uint32_t> mMark;
    std::uint32_t mStamp = 0;

    TcvMesh(const std::vector<double>& rXyz, std::vector<TetFlipTet> Tets, double Eps)
        : mTets(std::move(Tets)),
          mQuality(mTets.size()),
          mAlive(mTets.size(), 1),
          mAcross(mTets.size() * 4, -1),
          mMark(mTets.size(), 0) {
        parallel_for(mTets.size(),
                     [&](std::size_t t) { mQuality[t] = tet_flip_worst_q(rXyz, mTets[t], Eps); });
        std::vector<std::size_t> slots(mTets.size() * 4);
        for (std::size_t s = 0; s < slots.size(); ++s)
            slots[s] = s;
        Link(slots);
    }

    std::array<std::int64_t, 3> Key(std::size_t Slot) const {
        const TetFlipTet& t = mTets[Slot / 4];
        const int* f = kTcvFace[Slot % 4];
        return tet_flip_face_key(t[static_cast<std::size_t>(f[0])],
                                 t[static_cast<std::size_t>(f[1])],
                                 t[static_cast<std::size_t>(f[2])]);
    }

    // Join the slots that share a face.
    void Link(const std::vector<std::size_t>& rSlots) {
        std::vector<std::pair<std::array<std::int64_t, 3>, std::size_t>> keys;
        keys.reserve(rSlots.size());
        for (const std::size_t s : rSlots)
            keys.emplace_back(Key(s), s);
        parallel_sort(keys.begin(), keys.end());
        for (std::size_t i = 0; i < keys.size();) {
            std::size_t j = i + 1;
            while (j < keys.size() && keys[j].first == keys[i].first)
                ++j;
            if (j - i == 2) {
                mAcross[keys[i].second] = static_cast<std::int64_t>(keys[i + 1].second);
                mAcross[keys[i + 1].second] = static_cast<std::int64_t>(keys[i].second);
            }
            i = j;
        }
    }

    // Replace the tetrahedra `rOut` by `rIn`, which have the same outer faces.
    void Replace(const std::vector<double>& rXyz, const std::vector<std::size_t>& rOut,
                 const std::vector<TetFlipTet>& rIn, double Eps) {
        std::vector<std::size_t> slots;
        for (const std::size_t t : rOut)
            mAlive[t] = 0;
        for (const std::size_t t : rOut)
            for (std::size_t k = 0; k < 4; ++k) {
                const std::int64_t a = mAcross[4 * t + k];
                if (a >= 0 && mAlive[static_cast<std::size_t>(a) / 4])
                    slots.push_back(static_cast<std::size_t>(a));
            }
        for (const TetFlipTet& t : rIn) {
            for (std::size_t k = 0; k < 4; ++k)
                slots.push_back(4 * mTets.size() + k);
            mTets.push_back(t);
            mQuality.push_back(tet_flip_worst_q(rXyz, t, Eps));
            mAlive.push_back(1);
            mMark.push_back(0);
            mAcross.insert(mAcross.end(), 4, -1);
        }
        Link(slots);
    }

    // The living tetrahedra below `Below`, worst first, ties by vertex ids.
    std::vector<std::size_t> Worst(double Below) const {
        std::vector<std::pair<std::pair<double, TetFlipTet>, std::size_t>> bad;
        for (std::size_t t = 0; t < mTets.size(); ++t)
            if (mAlive[t] && mQuality[t] < Below) {
                TetFlipTet key = mTets[t];
                std::sort(key.begin(), key.end());
                bad.push_back({{mQuality[t], key}, t});
            }
        std::sort(bad.begin(), bad.end());
        std::vector<std::size_t> out;
        out.reserve(bad.size());
        for (const auto& b : bad)
            out.push_back(b.second);
        return out;
    }

    void Take(std::vector<TetFlipTet>& rTets) const {
        rTets.clear();
        for (std::size_t t = 0; t < mTets.size(); ++t)
            if (mAlive[t])
                rTets.push_back(mTets[t]);
    }
};

// --- insertion ----------------------------------------------------------------

struct TcvInsertion {
    double mQuality = -1.0;            // of the best cavity
    std::vector<std::size_t> mCavity;  // its tetrahedra
    std::vector<TetFlipTet> mStar;     // the new ones, the new point last
    double mReplaced = 180.0;          // the least angle of the cavity
};

// Dig the cavity of the point `V` (its coordinates are in rXyz) from `Seed`.
TcvInsertion tcv_dig(TcvMesh& rM, const std::vector<double>& rXyz, std::size_t Seed, std::int64_t V,
                     const TetCavityOptions& rO) {
    struct Face {
        double mQuality;
        std::size_t mSlot;
        TetFlipTet mTet;
    };
    std::vector<std::size_t> cavity;
    std::vector<Face> front;
    const std::uint32_t in = ++rM.mStamp;
    const auto take = [&](std::size_t T) {
        rM.mMark[T] = in;
        cavity.push_back(T);
        for (std::size_t k = 0; k < 4; ++k) {
            const std::int64_t a = rM.mAcross[4 * T + k];
            if (a >= 0 && rM.mMark[static_cast<std::size_t>(a) / 4] == in) {
                front.erase(std::find_if(front.begin(), front.end(), [&](const Face& F) {
                    return F.mSlot == static_cast<std::size_t>(a);
                }));
                continue;
            }
            const TetFlipTet& t = rM.mTets[T];
            const int* f = kTcvFace[k];
            const TetFlipTet made{t[static_cast<std::size_t>(f[0])],
                                  t[static_cast<std::size_t>(f[1])],
                                  t[static_cast<std::size_t>(f[2])], V};
            front.push_back({tet_flip_worst_q(rXyz, made, rO.mEpsVol6), 4 * T + k, made});
        }
    };
    // Every vertex of the cavity is still on a face of it.
    const auto keeps_vertices = [&]() {
        std::vector<std::int64_t> all, kept;
        for (const std::size_t t : cavity)
            all.insert(all.end(), rM.mTets[t].begin(), rM.mTets[t].end());
        for (const Face& f : front)
            kept.insert(kept.end(), f.mTet.begin(), f.mTet.begin() + 3);
        for (std::vector<std::int64_t>* v : {&all, &kept}) {
            std::sort(v->begin(), v->end());
            v->erase(std::unique(v->begin(), v->end()), v->end());
        }
        return all == kept;
    };
    TcvInsertion best;
    std::size_t best_size = 0;
    take(Seed);
    double replaced = rM.mQuality[Seed];
    while (true) {
        std::size_t worst = 0;
        for (std::size_t i = 1; i < front.size(); ++i)
            if (front[i].mQuality < front[worst].mQuality)
                worst = i;
        const double q = front[worst].mQuality;
        if (q > best.mQuality && keeps_vertices()) {
            best.mQuality = q;
            best.mReplaced = replaced;
            best_size = cavity.size();
            best.mStar.clear();
            for (const Face& f : front)
                best.mStar.push_back(f.mTet);
        }
        const std::int64_t a = rM.mAcross[front[worst].mSlot];
        if (a < 0 || static_cast<std::int32_t>(cavity.size()) >= rO.mMaxInsertCavity)
            break;
        const std::size_t t = static_cast<std::size_t>(a) / 4;
        take(t);
        replaced = std::min(replaced, rM.mQuality[t]);
        if (front.empty())
            break;
    }
    best.mCavity.assign(cavity.begin(), cavity.begin() + static_cast<std::ptrdiff_t>(best_size));
    return best;
}

// Move the last vertex of `rXyz` to where the least angle of `rStar` is largest.
void tcv_smooth_new(std::vector<double>& rXyz, const std::vector<TetFlipTet>& rStar, double Eps) {
    const auto v = static_cast<std::int64_t>(rXyz.size() / 3 - 1);
    std::vector<std::int64_t> ids;
    for (const TetFlipTet& t : rStar)
        ids.insert(ids.end(), t.begin(), t.end());
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    std::vector<double> xyz;
    for (const std::int64_t i : ids)
        for (std::size_t d = 0; d < 3; ++d)
            xyz.push_back(rXyz[static_cast<std::size_t>(i) * 3 + d]);
    std::vector<TetFlipTet> tets = rStar;
    for (TetFlipTet& t : tets)
        for (std::int64_t& i : t)
            i = std::lower_bound(ids.begin(), ids.end(), i) - ids.begin();
    const std::size_t local = ids.size() - 1;  // v has the largest id
    const TetFlipStar star = tet_flip_star(ids.size(), tets);
    if (tet_flip_smooth_one(xyz, tets, star, local, Eps))
        for (std::size_t d = 0; d < 3; ++d)
            rXyz[static_cast<std::size_t>(v) * 3 + d] = xyz[local * 3 + d];
}

// The weights of `rP` over the corners of the cavity tetrahedron it lies in
// (the one with the largest least weight), clamped to it.
TetInsertedVertex tcv_weights(const TcvMesh& rM, const std::vector<double>& rXyz,
                              const std::vector<std::size_t>& rCavity, const Vec3& rP) {
    TetInsertedVertex best;
    double score = -std::numeric_limits<double>::infinity();
    for (const std::size_t t : rCavity) {
        const TetFlipTet& c = rM.mTets[t];
        std::array<Vec3, 4> p{};
        for (std::size_t k = 0; k < 4; ++k)
            p[k] = tet_flip_point(rXyz, c[k]);
        const double vol = tet_volume6(p[0], p[1], p[2], p[3]);
        if (!(vol > 0.0))
            continue;
        const std::array<double, 4> w{
            tet_volume6(rP, p[1], p[2], p[3]) / vol, tet_volume6(p[0], rP, p[2], p[3]) / vol,
            tet_volume6(p[0], p[1], rP, p[3]) / vol, tet_volume6(p[0], p[1], p[2], rP) / vol};
        const double least = std::min({w[0], w[1], w[2], w[3]});
        if (least > score) {
            score = least;
            best.mFrom = c;
            best.mWeight = w;
        }
    }
    double sum = 0.0;
    for (double& w : best.mWeight)
        sum += w = std::max(w, 0.0);
    for (double& w : best.mWeight)
        w /= sum;
    return best;
}

// --- reconnection ---------------------------------------------------------------

// The branch-and-bound search over one cavity, on local vertex numbers.
class TcvSearch {
public:
    TcvSearch(const std::vector<double>& rXyz, double Eps) : mrXyz(rXyz), mEps(Eps) {
        // Once, rather than as they grow.
        mFront.reserve(3 * kTcvMaxVerts);
        mFrontKey.reserve(3 * kTcvMaxVerts);
        mMasks.reserve(3 * kTcvMaxVerts);
        mSides.reserve(3 * kTcvMaxVerts);
    }

    // The best triangulation of the cavity `rCavity` of `rM` with a least angle
    // above `Bound`; false when there is none within `MaxNodes`.
    bool Run(const TcvMesh& rM, const std::vector<std::size_t>& rCavity, double Bound,
             std::int64_t MaxNodes, std::vector<TetFlipTet>& rBest) {
        mIds.clear();
        for (const std::size_t t : rCavity)
            mIds.insert(mIds.end(), rM.mTets[t].begin(), rM.mTets[t].end());
        std::sort(mIds.begin(), mIds.end());
        mIds.erase(std::unique(mIds.begin(), mIds.end()), mIds.end());
        const std::size_t n = mIds.size();
        if (n > kTcvMaxVerts)
            return false;
        mN = n;
        mPoints.clear();
        for (const std::int64_t i : mIds)
            mPoints.push_back(tet_flip_point(mrXyz, i));
        mSign.assign(n * n * n * n, kUnknown);
        mState.assign(n * n * n, 0);
        mSlot.assign(n * n * n, -1);
        mSideSlot.assign(n * n * n, -1);
        mSides.clear();
        mAngles.clear();
        mMasks.clear();
        mInside.clear();
        mFront.clear();
        mFrontKey.clear();
        mOnFront.assign(n, 0);
        mUsed.assign(n, 0);
        mMade.clear();
        mNodes = MaxNodes;
        mBound = Bound;
        mFound = false;
        mpBest = &rBest;
        for (const std::size_t t : rCavity)
            for (std::size_t k = 0; k < 4; ++k) {
                const std::int64_t a = rM.mAcross[4 * t + k];
                if (a >= 0 && std::find(rCavity.begin(), rCavity.end(),
                                        static_cast<std::size_t>(a) / 4) != rCavity.end())
                    continue;
                const int* f = kTcvFace[k];
                Face face{};
                for (std::size_t c = 0; c < 3; ++c)
                    face[c] = static_cast<std::uint8_t>(
                        std::lower_bound(mIds.begin(), mIds.end(),
                                         rM.mTets[t][static_cast<std::size_t>(f[c])]) -
                        mIds.begin());
                Push(face);
            }
        Search();
        return mFound;
    }

private:
    using Face = std::array<std::uint8_t, 3>;
    static constexpr std::int8_t kUnknown = 2;
    static constexpr std::uint32_t kNotAsked = ~std::uint32_t{0};

    std::size_t Key(const Face& rF) const {
        // The rotation that starts at the smallest corner: the same for every
        // way to name an oriented face.
        const std::size_t r = rF[0] < rF[1] ? (rF[0] < rF[2] ? 0 : 2) : (rF[1] < rF[2] ? 1 : 2);
        return (rF[r] * mN + rF[(r + 1) % 3]) * mN + rF[(r + 2) % 3];
    }
    std::int8_t Sign(std::size_t A, std::size_t B, std::size_t C, std::size_t D) {
        std::int8_t& s = mSign[((A * mN + B) * mN + C) * mN + D];
        if (s == kUnknown) {
            const double v = tet_volume6(mPoints[A], mPoints[B], mPoints[C], mPoints[D]);
            s = static_cast<std::int8_t>(v > mEps ? 1 : (v < -mEps ? -1 : 0));
        }
        return s;
    }
    void Push(const Face& rF) {
        const std::size_t k = Key(rF);
        mFront.push_back(rF);
        mFrontKey.push_back(k);
        mState[k] = 1;
        for (const std::uint8_t v : rF)
            ++mOnFront[v];
    }
    void Pop(const Face& rF) {
        const std::size_t k = Key(rF);
        for (std::size_t i = mFront.size(); i-- > 0;)
            if (mFrontKey[i] == k) {
                mFront[i] = mFront.back();
                mFrontKey[i] = mFrontKey.back();
                mFront.pop_back();
                mFrontKey.pop_back();
                break;
            }
        mState[k] = 0;
        for (const std::uint8_t v : rF)
            --mOnFront[v];
    }
    // Where `mAngles` has the face of key `K`, with the least angle of the
    // tetrahedron on it at each vertex.
    std::size_t SlotOf(const Face& rF, std::size_t K) {
        std::int32_t& slot = mSlot[K];
        if (slot < 0) {
            slot = static_cast<std::int32_t>(mAngles.size());
            mMasks.emplace_back(std::numeric_limits<double>::infinity(), 0U);
            mInside.insert(mInside.end(), mN, kNotAsked);
            for (std::size_t v = 0; v < mN; ++v) {
                double q = -1.0;
                if (v != rF[0] && v != rF[1] && v != rF[2] &&
                    tet_volume6(mPoints[rF[0]], mPoints[rF[1]], mPoints[rF[2]], mPoints[v]) > mEps)
                    q = tet_flip_worst_q(mrXyz, {mIds[rF[0]], mIds[rF[1]], mIds[rF[2]], mIds[v]},
                                         mEps);
                mAngles.push_back(q);
            }
        }
        return static_cast<std::size_t>(slot);
    }
    // The vertices that make a tetrahedron above the bound on the face, which
    // moves only when a triangulation is found.
    std::uint32_t MaskOf(std::size_t Slot) {
        auto& [bound, mask] = mMasks[Slot / mN];
        if (bound != mBound) {
            bound = mBound;
            mask = 0;
            for (std::size_t v = 0; v < mN; ++v)
                if (mAngles[Slot + v] > mBound)
                    mask |= std::uint32_t{1} << v;
        }
        return mask;
    }
    // The vertices inside the tetrahedron on `rF` at `V`.
    std::uint32_t InsideOf(const Face& rF, std::size_t V) {
        const std::size_t slot = SlotOf(rF, Key(rF)) + V;
        if (mInside[slot] == kNotAsked) {
            std::uint32_t in = 0;
            for (std::size_t w = 0; w < mN; ++w)
                if (w != V && w != rF[0] && w != rF[1] && w != rF[2] &&
                    Sign(rF[0], rF[1], V, w) < 0 && Sign(rF[1], rF[2], V, w) < 0 &&
                    Sign(rF[2], rF[0], V, w) < 0 && Sign(rF[0], rF[1], rF[2], w) > 0)
                    in |= std::uint32_t{1} << w;
            mInside[slot] = in;
        }
        return mInside[slot];
    }
    // The vertices a tetrahedron may still use.
    std::uint32_t Open() const {
        std::uint32_t open = 0;
        for (std::size_t v = 0; v < mN; ++v)
            if (mOnFront[v] || !mUsed[v])
                open |= std::uint32_t{1} << v;
        return open;
    }
    // The vertices above and below the plane of the face of key `K`.
    const std::array<std::uint32_t, 2>& SidesOf(const Face& rF, std::size_t K) {
        std::int32_t& slot = mSideSlot[K];
        if (slot < 0) {
            slot = static_cast<std::int32_t>(mSides.size());
            std::array<std::uint32_t, 2> sides{0, 0};
            for (std::size_t v = 0; v < mN; ++v)
                if (const std::int8_t s = Sign(rF[0], rF[1], rF[2], v); s != 0)
                    sides[s > 0 ? 0 : 1] |= std::uint32_t{1} << v;
            mSides.push_back(sides);
        }
        return mSides[static_cast<std::size_t>(slot)];
    }
    // The segment (P, Q) passes through the inside of the triangle `rF`, which
    // has the vertices `rSides` above and below it.
    bool Pierces(std::size_t P, std::size_t Q, const Face& rF,
                 const std::array<std::uint32_t, 2>& rSides) {
        const std::uint32_t p = std::uint32_t{1} << P, q = std::uint32_t{1} << Q;
        if (!((rSides[0] & p) != 0 && (rSides[1] & q) != 0) &&
            !((rSides[1] & p) != 0 && (rSides[0] & q) != 0))
            return false;
        const std::int8_t s = Sign(P, Q, rF[0], rF[1]);
        return s != 0 && s == Sign(P, Q, rF[1], rF[2]) && s == Sign(P, Q, rF[2], rF[0]);
    }
    // The tetrahedron on `rF` at `V` runs into the front: it can lead nowhere.
    bool Blocked(const Face& rF, std::size_t V) {
        if ((InsideOf(rF, V) & Open()) != 0)
            return true;
        for (std::size_t e = 0; e < 3; ++e) {
            const std::uint8_t a = rF[e], b = rF[(e + 1) % 3];
            const Face side{b, a, static_cast<std::uint8_t>(V)};
            const std::array<std::uint32_t, 2> across = SidesOf(side, Key(side));
            for (std::size_t i = 0; i < mFront.size(); ++i) {
                const Face& f = mFront[i];
                if (Pierces(a, V, f, SidesOf(f, mFrontKey[i])))
                    return true;
                const std::uint32_t at =
                    std::uint32_t{1} << f[0] | std::uint32_t{1} << f[1] | std::uint32_t{1} << f[2];
                if ((at & across[0]) == 0 || (at & across[1]) == 0)
                    continue;
                for (std::size_t k = 0; k < 3; ++k)
                    if (f[k] < f[(k + 1) % 3] && Pierces(f[k], f[(k + 1) % 3], side, across))
                        return true;
            }
        }
        return false;
    }
    void Search() {
        if (mFront.empty()) {
            if (std::find(mUsed.begin(), mUsed.end(), 0) != mUsed.end())
                return;  // it would lose a vertex
            double least = 180.0;
            mpBest->clear();
            for (const auto& [q, t] : mMade) {
                least = std::min(least, q);
                mpBest->push_back({mIds[t[0]], mIds[t[1]], mIds[t[2]], mIds[t[3]]});
            }
            mBound = least;
            mFound = true;
            return;
        }
        if (mNodes-- <= 0)
            return;
        // The face with the fewest vertices to choose from.
        const std::uint32_t open = Open();
        std::size_t pick = 0;
        std::uint32_t choice = 0;
        int fewest = std::numeric_limits<int>::max();
        for (std::size_t i = 0; i < mFront.size() && fewest > 0; ++i) {
            const std::uint32_t mask = MaskOf(SlotOf(mFront[i], mFrontKey[i])) & open;
            const int c = std::popcount(mask);
            if (c < fewest || (c == fewest && mFrontKey[i] < mFrontKey[pick])) {
                fewest = c;
                pick = i;
                choice = mask;
            }
        }
        const Face face = mFront[pick];
        const std::size_t slot = SlotOf(face, mFrontKey[pick]);
        std::vector<std::pair<double, std::size_t>> order;
        for (std::size_t v = 0; v < mN; ++v)
            if (choice >> v & 1U)
                order.emplace_back(-mAngles[slot + v], v);
        std::sort(order.begin(), order.end());
        for (const auto& [neg_q, v] : order) {
            if (-neg_q <= mBound || mNodes <= 0)
                break;
            Place(face, v, -neg_q);
        }
    }
    // Put the tetrahedron on `rF` at `V`, search on, and take it back.
    void Place(const Face& rF, std::size_t V, double Quality) {
        const auto v = static_cast<std::uint8_t>(V);
        // The faces the tetrahedron asks for on its far sides, and their other sides.
        const std::array<Face, 3> next{Face{rF[0], rF[1], v}, Face{rF[1], rF[2], v},
                                       Face{rF[2], rF[0], v}};
        std::array<Face, 3> back{};
        std::array<bool, 3> closes{};
        for (std::size_t k = 0; k < 3; ++k) {
            back[k] = {next[k][1], next[k][0], v};
            // This side of the face is what a front face asks for: closed.
            closes[k] = mState[Key(back[k])] != 0;
            if (!closes[k] && mState[Key(next[k])] != 0)
                return;  // asked for twice
        }
        if (Blocked(rF, V))
            return;
        Pop(rF);
        for (std::size_t k = 0; k < 3; ++k)
            closes[k] ? Pop(back[k]) : Push(next[k]);
        for (const std::uint8_t w : {rF[0], rF[1], rF[2], v})
            ++mUsed[w];
        mMade.push_back({Quality, {rF[0], rF[1], rF[2], v}});
        Search();
        mMade.pop_back();
        for (const std::uint8_t w : {rF[0], rF[1], rF[2], v})
            --mUsed[w];
        for (std::size_t k = 3; k-- > 0;)
            closes[k] ? Push(back[k]) : Pop(next[k]);
        Push(rF);
    }

    const std::vector<double>& mrXyz;
    double mEps;
    std::size_t mN = 0;
    std::vector<std::int64_t> mIds;
    std::vector<Vec3> mPoints;
    std::vector<std::int8_t> mSign;
    std::vector<std::uint8_t> mState;
    std::vector<std::int32_t> mSlot, mSideSlot;
    std::vector<std::array<std::uint32_t, 2>> mSides;
    std::vector<double> mAngles;
    std::vector<std::pair<double, std::uint32_t>> mMasks;  // per face asked for: `MaskOf`'s bound
    std::vector<std::uint32_t> mInside;
    std::vector<Face> mFront;
    std::vector<std::size_t> mFrontKey;
    std::vector<std::int32_t> mOnFront, mUsed;
    std::vector<std::pair<double, std::array<std::uint8_t, 4>>> mMade;
    std::int64_t mNodes = 0;
    double mBound = 0.0;
    bool mFound = false;
    std::vector<TetFlipTet>* mpBest = nullptr;
};

// Grow `rCavity` by the neighbour that shares the most faces with it, then the
// worst one, then the smallest ids; false when it has none.
bool tcv_grow(TcvMesh& rM, std::vector<std::size_t>& rCavity) {
    const std::uint32_t in = ++rM.mStamp;
    for (const std::size_t t : rCavity)
        rM.mMark[t] = in;
    std::size_t best = kTcvNone;
    int best_shared = 0;
    TetFlipTet best_key{};
    for (const std::size_t t : rCavity)
        for (std::size_t k = 0; k < 4; ++k) {
            const std::int64_t a = rM.mAcross[4 * t + k];
            if (a < 0 || rM.mMark[static_cast<std::size_t>(a) / 4] == in)
                continue;
            const std::size_t u = static_cast<std::size_t>(a) / 4;
            if (u == best)
                continue;
            int shared = 0;
            for (std::size_t j = 0; j < 4; ++j) {
                const std::int64_t b = rM.mAcross[4 * u + j];
                shared += b >= 0 && rM.mMark[static_cast<std::size_t>(b) / 4] == in;
            }
            TetFlipTet key = rM.mTets[u];
            std::sort(key.begin(), key.end());
            if (best == kTcvNone || shared > best_shared ||
                (shared == best_shared &&
                 (rM.mQuality[u] < rM.mQuality[best] ||
                  (rM.mQuality[u] == rM.mQuality[best] && key < best_key)))) {
                best = u;
                best_shared = shared;
                best_key = key;
            }
        }
    if (best == kTcvNone)
        return false;
    rCavity.push_back(best);
    return true;
}

}  // namespace

std::int64_t tet_cavity_insert(std::vector<double>& rXyz, std::vector<TetFlipTet>& rTets,
                               const TetCavityOptions& rOptions,
                               std::vector<TetInsertedVertex>& rInserted) {
    TcvMesh mesh(rXyz, rTets, rOptions.mEpsVol6);
    std::int64_t applied = 0;
    for (const std::size_t t : mesh.Worst(rOptions.mBelow)) {
        if (!mesh.mAlive[t])
            continue;
        const std::size_t n = rXyz.size();
        const auto v = static_cast<std::int64_t>(n / 3);
        for (std::size_t d = 0; d < 3; ++d) {
            double sum = 0.0;
            for (const std::int64_t w : mesh.mTets[t])
                sum += rXyz[static_cast<std::size_t>(w) * 3 + d];
            rXyz.push_back(0.25 * sum);
        }
        TcvInsertion best;
        Vec3 best_at{};
        for (int round = 0; round < 3; ++round) {
            TcvInsertion dug = tcv_dig(mesh, rXyz, t, v, rOptions);
            if (dug.mQuality <= best.mQuality)
                break;
            tcv_smooth_new(rXyz, dug.mStar, rOptions.mEpsVol6);
            dug.mQuality = 180.0;
            for (const TetFlipTet& s : dug.mStar)
                dug.mQuality = std::min(dug.mQuality, tet_flip_worst_q(rXyz, s, rOptions.mEpsVol6));
            best = std::move(dug);
            best_at = tet_flip_point(rXyz, v);
        }
        if (best.mQuality <= std::max(best.mReplaced, 0.0) + rOptions.mMinImprovement) {
            rXyz.resize(n);
            continue;
        }
        for (std::size_t d = 0; d < 3; ++d)
            rXyz[n + d] = best_at[d];
        rInserted.push_back(tcv_weights(mesh, rXyz, best.mCavity, best_at));
        mesh.Replace(rXyz, best.mCavity, best.mStar, rOptions.mEpsVol6);
        ++applied;
    }
    if (applied > 0)
        mesh.Take(rTets);
    return applied;
}

std::int64_t tet_cavity_reconnect(const std::vector<double>& rXyz, std::vector<TetFlipTet>& rTets,
                                  const TetCavityOptions& rOptions) {
    TcvMesh mesh(rXyz, rTets, rOptions.mEpsVol6);
    TcvSearch search(rXyz, rOptions.mEpsVol6);
    std::int64_t applied = 0;
    std::vector<TetFlipTet> made;
    for (const std::size_t t : mesh.Worst(rOptions.mBelow)) {
        if (!mesh.mAlive[t])
            continue;
        std::vector<std::size_t> cavity{t};
        // The seed is the worst tetrahedron of its cavity or the worse one had its turn.
        while (static_cast<std::int32_t>(cavity.size()) < rOptions.mMaxCavity &&
               tcv_grow(mesh, cavity)) {
            if (cavity.size() < 4 ||
                (cavity.size() % 4 != 0 &&
                 static_cast<std::int32_t>(cavity.size()) != rOptions.mMaxCavity))
                continue;
            double old = 180.0;
            for (const std::size_t c : cavity)
                old = std::min(old, mesh.mQuality[c]);
            if (!search.Run(mesh, cavity, std::max(old, 0.0) + rOptions.mMinImprovement,
                            rOptions.mMaxNodes, made))
                continue;
            mesh.Replace(rXyz, cavity, made, rOptions.mEpsVol6);
            ++applied;
            break;
        }
    }
    if (applied > 0)
        mesh.Take(rTets);
    return applied;
}

}  // namespace meshioplusplus::detail
