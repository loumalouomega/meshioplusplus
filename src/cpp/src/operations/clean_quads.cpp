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
// Local moves that clean the topology of a quadrilateral surface
// (roadmap 16.4.1). See operations/clean_quads.hpp.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_faces.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/subset.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/clean_quads.hpp"
#include "meshioplusplus/region.hpp"

// Project includes (private, not installed)
#include "../detail/crease_edges.hpp"
#include "../detail/mesh_edit.hpp"
#include "../detail/quad_recombine.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

using detail::Vec3;
using CqQuad = std::array<std::int64_t, 4>;

[[noreturn]] void cq_fail(const std::string& rWhat) {
    throw std::invalid_argument("meshio++: clean_quads: " + rWhat);
}

struct CqPairHash {
    std::size_t operator()(const std::array<std::int64_t, 2>& rP) const {
        const auto a = static_cast<std::uint64_t>(rP[0]) * 0x9E3779B97F4A7C15ULL;
        return static_cast<std::size_t>((a ^ (a >> 32)) + static_cast<std::uint64_t>(rP[1]));
    }
};

/// The quads being edited, with the quads at each point, and a log that undoes
/// the edits since the last `Commit`.
class CqSurface {
public:
    std::vector<double> mX;
    std::vector<std::int64_t> mPointSource;  ///< the input point each copies
    std::vector<CqQuad> mQuads;
    std::vector<std::uint8_t> mAlive;
    std::vector<std::int64_t> mSource;  ///< the input quad each comes from (global)
    std::vector<std::vector<std::int64_t>> mAt;
    std::vector<std::uint8_t> mHeld;      ///< the point stays, where it is
    std::vector<std::uint8_t> mOnLocked;  ///< an end of a locked edge
    std::unordered_set<std::array<std::int64_t, 2>, CqPairHash> mLocked;

    Vec3 X(std::int64_t P) const {
        const double* p = mX.data() + 3 * static_cast<std::size_t>(P);
        return {p[0], p[1], p[2]};
    }
    bool IsLocked(std::int64_t A, std::int64_t B) const {
        return mOnLocked[static_cast<std::size_t>(A)] && mOnLocked[static_cast<std::size_t>(B)] &&
               mLocked.count({std::min(A, B), std::max(A, B)}) > 0;
    }
    void Lock(std::int64_t A, std::int64_t B) {
        mLocked.insert({std::min(A, B), std::max(A, B)});
        for (const std::int64_t p : {A, B}) {
            mOnLocked[static_cast<std::size_t>(p)] = 1;
            mHeld[static_cast<std::size_t>(p)] = 1;
        }
    }
    const std::vector<std::int64_t>& At(std::int64_t P) const {
        return mAt[static_cast<std::size_t>(P)];
    }
    const CqQuad& Quad(std::int64_t Q) const { return mQuads[static_cast<std::size_t>(Q)]; }
    /// The place of P in quad Q, or -1.
    int Place(std::int64_t Q, std::int64_t P) const {
        const CqQuad& q = Quad(Q);
        for (int i = 0; i < 4; ++i)
            if (q[static_cast<std::size_t>(i)] == P)
                return i;
        return -1;
    }
    /// The quad other than Q with the edge {A, B}, or -1.
    std::int64_t Across(std::int64_t Q, std::int64_t A, std::int64_t B) const {
        for (const std::int64_t o : At(A)) {
            if (o == Q)
                continue;
            const int i = Place(o, A);
            const CqQuad& q = Quad(o);
            if (q[static_cast<std::size_t>((i + 1) % 4)] == B ||
                q[static_cast<std::size_t>((i + 3) % 4)] == B)
                return o;
        }
        return -1;
    }
    bool HaveEdge(std::int64_t A, std::int64_t B) const { return Across(-1, A, B) >= 0; }

    void SetQuad(std::int64_t Q, const CqQuad& rTo) {
        const auto q = static_cast<std::size_t>(Q);
        mLog.push_back({kQuad, Q, mQuads[q], mAlive[q] != 0, {}});
        Detach(Q);
        mQuads[q] = rTo;
        mAlive[q] = 1;
        Attach(Q);
    }
    void Kill(std::int64_t Q) {
        const auto q = static_cast<std::size_t>(Q);
        mLog.push_back({kQuad, Q, mQuads[q], true, {}});
        Detach(Q);
        mAlive[q] = 0;
    }
    void NewQuad(const CqQuad& rQ, std::int64_t Source) {
        mLog.push_back({kNewQuad, 0, {}, false, {}});
        mQuads.push_back(rQ);
        mAlive.push_back(1);
        mSource.push_back(Source);
        Attach(static_cast<std::int64_t>(mQuads.size()) - 1);
    }
    void MovePoint(std::int64_t P, const Vec3& rTo) {
        mLog.push_back({kMove, P, {}, false, X(P)});
        Put(P, rTo);
    }
    std::int64_t NewPoint(const Vec3& rAt, std::int64_t Like) {
        mLog.push_back({kNewPoint, 0, {}, false, {}});
        mX.insert(mX.end(), {rAt[0], rAt[1], rAt[2]});
        mPointSource.push_back(mPointSource[static_cast<std::size_t>(Like)]);
        mAt.emplace_back();
        mHeld.push_back(0);
        mOnLocked.push_back(0);
        return static_cast<std::int64_t>(mAt.size()) - 1;
    }
    void Commit() { mLog.clear(); }
    void Rollback() {
        for (; !mLog.empty(); mLog.pop_back()) {
            const Entry& e = mLog.back();
            switch (e.mKind) {
                case kQuad: {
                    const auto q = static_cast<std::size_t>(e.mId);
                    if (mAlive[q])
                        Detach(e.mId);
                    mQuads[q] = e.mQuad;
                    mAlive[q] = e.mAlive ? 1 : 0;
                    if (e.mAlive)
                        Attach(e.mId);
                    break;
                }
                case kNewQuad:
                    Detach(static_cast<std::int64_t>(mQuads.size()) - 1);
                    mQuads.pop_back();
                    mAlive.pop_back();
                    mSource.pop_back();
                    break;
                case kMove:
                    Put(e.mId, e.mAt);
                    break;
                case kNewPoint:
                    mX.resize(mX.size() - 3);
                    mPointSource.pop_back();
                    mAt.pop_back();
                    mHeld.pop_back();
                    mOnLocked.pop_back();
                    break;
            }
        }
    }

private:
    enum Kind : std::uint8_t { kQuad, kNewQuad, kMove, kNewPoint };
    struct Entry {
        Kind mKind;
        std::int64_t mId;
        CqQuad mQuad;
        bool mAlive;
        Vec3 mAt;
    };
    std::vector<Entry> mLog;

    void Put(std::int64_t P, const Vec3& rTo) {
        std::copy(rTo.begin(), rTo.end(), mX.begin() + 3 * P);
    }
    /// The lists stay ascending, so a rolled-back move leaves no trace.
    void Attach(std::int64_t Q) {
        for (const std::int64_t p : Quad(Q)) {
            auto& at = mAt[static_cast<std::size_t>(p)];
            at.insert(std::lower_bound(at.begin(), at.end(), Q), Q);
        }
    }
    void Detach(std::int64_t Q) {
        for (const std::int64_t p : Quad(Q)) {
            auto& at = mAt[static_cast<std::size_t>(p)];
            at.erase(std::lower_bound(at.begin(), at.end(), Q));
        }
    }
};

/// The signed area vector of a quad.
Vec3 cq_area(const CqSurface& rS, const CqQuad& rQ) {
    return detail::vec3_scale(detail::vec3_cross(detail::vec3_sub(rS.X(rQ[2]), rS.X(rQ[0])),
                                                 detail::vec3_sub(rS.X(rQ[3]), rS.X(rQ[1]))),
                              0.5);
}

/// The quads around P between two locked edges, or all of them.
struct CqSector {
    std::int64_t mCount = 0;
    std::int64_t mIdeal = 4;
    double mAngle = 0.0;
};

double cq_corner_angle(const CqSurface& rS, std::int64_t P, std::int64_t A, std::int64_t B) {
    const Vec3 a = detail::vec3_sub(rS.X(A), rS.X(P));
    const Vec3 b = detail::vec3_sub(rS.X(B), rS.X(P));
    return std::atan2(detail::vec3_norm(detail::vec3_cross(a, b)), detail::vec3_dot(a, b));
}

/// Calls rFn(sector) for each sector of the quads at P, a point on a locked edge.
template <class Fn>
void cq_sectors(const CqSurface& rS, std::int64_t P, Fn&& rFn) {
    const std::vector<std::int64_t>& at = rS.At(P);
    const std::size_t n = at.size();
    std::vector<std::size_t> root(n);
    std::vector<std::array<std::int64_t, 2>> arms(n);
    std::vector<std::uint8_t> open(n, 0);
    for (std::size_t i = 0; i < n; ++i) {
        root[i] = i;
        const auto k = static_cast<std::size_t>(rS.Place(at[i], P));
        const CqQuad& q = rS.Quad(at[i]);
        arms[i] = {q[(k + 1) % 4], q[(k + 3) % 4]};
        open[i] = rS.IsLocked(P, arms[i][0]) || rS.IsLocked(P, arms[i][1]) ? 1 : 0;
    }
    const auto find = [&](std::size_t I) {
        while (root[I] != I)
            I = root[I];
        return I;
    };
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = i + 1; j < n; ++j)
            for (const std::int64_t e : arms[i])
                if ((e == arms[j][0] || e == arms[j][1]) && !rS.IsLocked(P, e)) {
                    const std::size_t a = find(i);
                    const std::size_t b = find(j);
                    root[std::max(a, b)] = std::min(a, b);
                }
    for (std::size_t r = 0; r < n; ++r) {
        if (root[r] != r)
            continue;
        CqSector s;
        bool is_open = false;
        for (std::size_t i = r; i < n; ++i) {
            if (find(i) != r)
                continue;
            ++s.mCount;
            s.mAngle += cq_corner_angle(rS, P, arms[i][0], arms[i][1]);
            is_open = is_open || open[i] != 0;
        }
        if (is_open)
            s.mIdeal = std::max<std::int64_t>(1, std::llround(s.mAngle / (0.5 * std::numbers::pi)));
        rFn(s);
    }
}

/// The squared differences from the ideal counts at P.
std::int64_t cq_defect(const CqSurface& rS, std::int64_t P) {
    const auto n = static_cast<std::int64_t>(rS.At(P).size());
    if (n == 0)
        return 0;
    if (!rS.mOnLocked[static_cast<std::size_t>(P)])
        return (n - 4) * (n - 4);
    std::int64_t sum = 0;
    cq_sectors(rS, P, [&](const CqSector& rSector) {
        const std::int64_t d = rSector.mCount - rSector.mIdeal;
        sum += d * d;
    });
    return sum;
}

/// A move to try.
struct CqMove {
    enum Kind : std::uint8_t { None, Collapse, Open, Swap, Doublet };
    Kind mKind = None;
    std::int64_t mAt = -1;  ///< the quad, or the point (Open, Doublet)
    int mA = 0;             ///< corner, edge, or first arm
    int mB = 0;             ///< diagonal, or second arm
};

/// How a move turned out.
struct CqOutcome {
    std::int64_t mDrop = 0;     ///< of the defect
    double mBefore = 0.0;       ///< the least quality of the quads touched
    double mAfter = 0.0;        ///< (-1 with a quad turned against the others)
    double mShapeBefore = 0.0;  ///< the same, whichever way the quads face
    double mShapeAfter = 0.0;
};

class CqEditor {
public:
    CqEditor(CqSurface& rSurface, const CleanQuadsOptions& rOptions)
        : mrS(rSurface), mrOptions(rOptions) {}

    /// Make the move, and undo it if it does not hold; false when the
    /// connectivity does not allow it.
    bool Try(const CqMove& rMove, CqOutcome& rOut, bool Keep) {
        if (!Touched(rMove))
            return false;
        // What the points and quads around are like before.
        std::int64_t defect = 0;
        for (const std::int64_t p : mPoints)
            defect += cq_defect(mrS, p);
        Vec3 up{0.0, 0.0, 0.0};
        CollectQuads();
        for (const std::int64_t q : mQuads)
            up = detail::vec3_add(up, cq_area(mrS, mrS.Quad(q)));
        rOut.mBefore = Quality(up, rOut.mShapeBefore);
        // A merged doublet can leave the next one of a chain, to be merged in
        // its turn; no other move may make one, and none on a locked edge.
        const bool chain = rMove.mKind == CqMove::Doublet;
        const std::int64_t pinched = Pinched(chain);
        Apply(rMove);
        if (mFresh >= 0)
            mPoints.push_back(mFresh);
        std::int64_t after = 0;
        bool sound = true;
        for (const std::int64_t p : mPoints) {
            after += cq_defect(mrS, p);
            const auto k = static_cast<std::size_t>(p);
            sound = sound && !(mrS.mAt[k].size() == 1 && !mrS.mOnLocked[k]);
        }
        sound = sound && Pinched(chain) <= pinched;
        CollectQuads();
        rOut.mAfter = Quality(up, rOut.mShapeAfter);
        rOut.mDrop = defect - after;
        if (Keep && sound)
            mrS.Commit();
        else
            mrS.Rollback();
        return sound;
    }
    /// The quality rule every move meets.
    bool Holds(const CqOutcome& rOut) const {
        return rOut.mAfter >= std::min(rOut.mBefore, mrOptions.mMinQuality) &&
               rOut.mShapeAfter >= std::min(rOut.mShapeBefore, mrOptions.mMinQuality);
    }

    /// P's arms in turning order from the lowest quad's, for a point whose
    /// quads close around it; the quad between arm i and i + 1 in rFan.
    bool Fan(std::int64_t P, std::vector<std::int64_t>& rArms, std::vector<std::int64_t>& rFan) {
        const std::vector<std::int64_t>& at = mrS.At(P);
        rArms.clear();
        rFan.clear();
        std::int64_t q = at.front();
        for (std::size_t i = 0; i < at.size(); ++i) {
            const auto k = static_cast<std::size_t>(mrS.Place(q, P));
            rFan.push_back(q);
            rArms.push_back(mrS.Quad(q)[(k + 1) % 4]);
            const std::int64_t next = mrS.Quad(q)[(k + 3) % 4];
            q = mrS.Across(q, P, next);
            if (q < 0)
                return false;
            const auto o = static_cast<std::size_t>(mrS.Place(q, P));
            if (mrS.Quad(q)[(o + 1) % 4] != next)
                return false;  // turned the other way
        }
        return q == at.front();
    }

private:
    CqSurface& mrS;
    const CleanQuadsOptions& mrOptions;
    std::vector<std::int64_t> mPoints;
    std::vector<std::int64_t> mQuads;
    std::vector<std::int64_t> mArms;
    std::vector<std::int64_t> mFan;
    std::array<std::int64_t, 6> mRing{};
    std::int64_t mOther = -1;
    std::int64_t mFresh = -1;

    void CollectQuads() {
        mQuads.clear();
        for (const std::int64_t p : mPoints)
            mQuads.insert(mQuads.end(), mrS.At(p).begin(), mrS.At(p).end());
        std::sort(mQuads.begin(), mQuads.end());
        mQuads.erase(std::unique(mQuads.begin(), mQuads.end()), mQuads.end());
    }
    /// The points touched whose two quads share both edges there.
    std::int64_t Pinched(bool OnlyLocked) const {
        std::int64_t n = 0;
        for (const std::int64_t p : mPoints) {
            const std::vector<std::int64_t>& at = mrS.At(p);
            if (at.size() != 2 || (OnlyLocked && !mrS.mOnLocked[static_cast<std::size_t>(p)]))
                continue;
            const CqQuad& q = mrS.Quad(at[0]);
            const auto k = static_cast<std::size_t>(mrS.Place(at[0], p));
            if (mrS.Across(at[0], p, q[(k + 1) % 4]) >= 0 &&
                mrS.Across(at[0], p, q[(k + 3) % 4]) >= 0)
                ++n;
        }
        return n;
    }
    double Quality(const Vec3& rUp, double& rShape) const {
        double least = 1.0;
        rShape = 1.0;
        for (const std::int64_t q : mQuads) {
            const CqQuad& c = mrS.Quad(q);
            const bool over = !(detail::vec3_dot(cq_area(mrS, c), rUp) > 0.0);
            const double shape = detail::quad_scaled_jacobian(mrS.mX.data(), c);
            rShape = std::min(rShape, shape);
            least = std::min(least, over ? -1.0 : shape);
        }
        return least;
    }

    /// Fill mPoints with the points whose quads change; false when the move
    /// would leave something that is not a surface.
    bool Touched(const CqMove& rMove) {
        mFresh = -1;
        mPoints.clear();
        switch (rMove.mKind) {
            case CqMove::Collapse:
                return TouchedCollapse(rMove);
            case CqMove::Swap:
                return TouchedSwap(rMove);
            case CqMove::Open: {
                if (mrS.mHeld[static_cast<std::size_t>(rMove.mAt)] || !Fan(rMove.mAt, mArms, mFan))
                    return false;
                mPoints = {rMove.mAt, mArms[static_cast<std::size_t>(rMove.mA)],
                           mArms[static_cast<std::size_t>(rMove.mB)]};
                return mPoints[1] != mPoints[2];
            }
            case CqMove::Doublet: {
                const std::vector<std::int64_t>& at = mrS.At(rMove.mAt);
                if (at.size() != 2 || mrS.mHeld[static_cast<std::size_t>(rMove.mAt)])
                    return false;
                const CqQuad& q = mrS.Quad(at[0]);
                const auto k = static_cast<std::size_t>(mrS.Place(at[0], rMove.mAt));
                const auto o = static_cast<std::size_t>(mrS.Place(at[1], rMove.mAt));
                const CqQuad& r = mrS.Quad(at[1]);
                // p x u y and p y w x.
                if (r[(o + 1) % 4] != q[(k + 3) % 4] || r[(o + 3) % 4] != q[(k + 1) % 4] ||
                    r[(o + 2) % 4] == q[(k + 2) % 4])
                    return false;
                mPoints = {rMove.mAt, q[(k + 1) % 4], q[(k + 2) % 4], q[(k + 3) % 4],
                           r[(o + 2) % 4]};
                return true;
            }
            case CqMove::None:
                break;
        }
        return false;
    }
    bool TouchedCollapse(const CqMove& rMove) {
        const CqQuad& q = mrS.Quad(rMove.mAt);
        const auto k = static_cast<std::size_t>(rMove.mA);
        const std::int64_t a = q[k];
        const std::int64_t b = q[k + 1];
        const std::int64_t c = q[k + 2];
        const std::int64_t d = q[(k + 3) % 4];
        if (mrS.mHeld[static_cast<std::size_t>(a)] && mrS.mHeld[static_cast<std::size_t>(c)])
            return false;
        // The two may share this quad and its two other corners, nothing else.
        for (const std::int64_t o : mrS.At(a)) {
            if (o == rMove.mAt)
                continue;
            if (mrS.Place(o, c) >= 0)
                return false;
            const auto i = static_cast<std::size_t>(mrS.Place(o, a));
            for (const std::int64_t e : {mrS.Quad(o)[(i + 1) % 4], mrS.Quad(o)[(i + 3) % 4]})
                if (e != b && e != d && mrS.HaveEdge(e, c))
                    return false;
        }
        mPoints = {a, b, c, d};
        return true;
    }
    bool TouchedSwap(const CqMove& rMove) {
        const CqQuad& q = mrS.Quad(rMove.mAt);
        const auto k = static_cast<std::size_t>(rMove.mA);
        const std::int64_t a = q[k];
        const std::int64_t b = q[(k + 1) % 4];
        if (mrS.IsLocked(a, b))
            return false;
        mOther = mrS.Across(rMove.mAt, a, b);
        if (mOther < 0)
            return false;
        const CqQuad& o = mrS.Quad(mOther);
        const auto i = static_cast<std::size_t>(mrS.Place(mOther, b));
        if (o[(i + 1) % 4] != a)
            return false;
        mRing = {a, o[(i + 2) % 4], o[(i + 3) % 4], b, q[(k + 2) % 4], q[(k + 3) % 4]};
        for (std::size_t x = 0; x < 6; ++x)
            for (std::size_t y = x + 1; y < 6; ++y)
                if (mRing[x] == mRing[y])
                    return false;
        const auto s = static_cast<std::size_t>(rMove.mB);
        if (mrS.HaveEdge(mRing[s], mRing[s + 3]))
            return false;
        mPoints.assign(mRing.begin(), mRing.end());
        return true;
    }

    void Apply(const CqMove& rMove) {
        switch (rMove.mKind) {
            case CqMove::Collapse: {
                const CqQuad& q = mrS.Quad(rMove.mAt);
                const auto k = static_cast<std::size_t>(rMove.mA);
                const std::int64_t a = q[k];
                const std::int64_t c = q[k + 2];
                const bool held_a = mrS.mHeld[static_cast<std::size_t>(a)] != 0;
                const bool held_c = mrS.mHeld[static_cast<std::size_t>(c)] != 0;
                const std::int64_t keep = held_a || (!held_c && a < c) ? a : c;
                const std::int64_t gone = keep == a ? c : a;
                if (!held_a && !held_c)
                    mrS.MovePoint(keep,
                                  detail::vec3_scale(detail::vec3_add(mrS.X(a), mrS.X(c)), 0.5));
                mrS.Kill(rMove.mAt);
                Rename(std::vector<std::int64_t>(mrS.At(gone)), gone, keep);
                break;
            }
            case CqMove::Swap: {
                const auto s = static_cast<std::size_t>(rMove.mB);
                const auto r = [&](std::size_t I) { return mRing[(s + I) % 6]; };
                mrS.SetQuad(rMove.mAt, {r(0), r(1), r(2), r(3)});
                mrS.SetQuad(mOther, {r(3), r(4), r(5), r(0)});
                break;
            }
            case CqMove::Open:
                ApplyOpen(rMove);
                break;
            case CqMove::Doublet: {
                const std::int64_t u = mPoints[2];
                const std::int64_t first = mrS.At(rMove.mAt)[0];
                const std::int64_t second = mrS.At(rMove.mAt)[1];
                mrS.Kill(second);
                mrS.SetQuad(first, {mPoints[1], u, mPoints[3], mPoints[4]});
                break;
            }
            case CqMove::None:
                break;
        }
    }
    void Rename(const std::vector<std::int64_t>& rQuads, std::int64_t From, std::int64_t To) {
        for (const std::int64_t o : rQuads) {
            CqQuad c = mrS.Quad(o);
            c[static_cast<std::size_t>(mrS.Place(o, From))] = To;
            mrS.SetQuad(o, c);
        }
    }
    /// The quads from arm A to arm B keep the point, the others get a new one,
    /// each drawn a third of the way to the far corners of its quads.
    void ApplyOpen(const CqMove& rMove) {
        const std::int64_t p = rMove.mAt;
        const auto a = static_cast<std::size_t>(rMove.mA);
        const auto b = static_cast<std::size_t>(rMove.mB);
        const Vec3 x = mrS.X(p);
        std::array<Vec3, 2> to{};
        std::array<double, 2> count{0.0, 0.0};
        std::vector<std::int64_t> moved;
        for (std::size_t i = 0; i < mFan.size(); ++i) {
            const std::size_t side = i >= a && i < b ? 0 : 1;
            const auto k = static_cast<std::size_t>(mrS.Place(mFan[i], p));
            to[side] = detail::vec3_add(to[side],
                                        detail::vec3_sub(mrS.X(mrS.Quad(mFan[i])[(k + 2) % 4]), x));
            count[side] += 1.0;
            if (side == 1)
                moved.push_back(mFan[i]);
        }
        const auto drawn = [&](std::size_t I) {
            return detail::vec3_add(x, detail::vec3_scale(to[I], 1.0 / (3.0 * count[I])));
        };
        const Vec3 other = drawn(1);
        mrS.MovePoint(p, drawn(0));
        mFresh = mrS.NewPoint(other, p);
        Rename(moved, p, mFresh);
        // Turning about p: arm a, the kept quads, arm b, the others. The new
        // quad lies between p and the new point.
        mrS.NewQuad({p, mArms[b], mFresh, mArms[a]},
                    mrS.mSource[static_cast<std::size_t>(mFan[a])]);
    }
};

/// The surface of rMesh, with what must stay marked.
CqSurface cq_surface(const Mesh& rMesh, const CleanQuadsOptions& rOptions,
                     std::vector<std::uint8_t>& rIsQuadBlock) {
    const std::size_t np = rMesh.NumPoints();
    CqSurface s;
    s.mX = detail::mesh_edit_points(rMesh);
    s.mPointSource.resize(np);
    for (std::size_t i = 0; i < np; ++i)
        s.mPointSource[i] = static_cast<std::int64_t>(i);
    s.mAt.resize(np);
    s.mHeld.assign(np, 0);
    s.mOnLocked.assign(np, 0);
    const auto check = [&](std::int64_t P) {
        if (P < 0 || static_cast<std::size_t>(P) >= np)
            cq_fail("a cell names a point the mesh does not have");
    };
    const auto hold = [&](std::int64_t P) {
        check(P);
        s.mHeld[static_cast<std::size_t>(P)] = 1;
    };
    // Every cell keeps its global number as its quad's source; the class of a
    // quad is its block, refined below by the regions it is in.
    std::vector<std::int64_t> quad_class;
    std::vector<std::int64_t> quad_of;  // per global cell
    std::int64_t global = 0;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cells = rMesh.Cells(b);
        const std::size_t nc = cells.NumCells();
        const CellType type = cell_type_from_name(cells.Type());
        const bool is_quad = !cells.IsRagged() && type == CellType::Quad;
        rIsQuadBlock.push_back(is_quad ? 1 : 0);
        if (cells.IsPolyhedron()) {
            for (std::size_t c = 0; c < nc; ++c)
                for (std::size_t f = 0; f < cells.NumFaces(c); ++f) {
                    const auto [face, size] = cells.Face(c, f);
                    for (std::size_t i = 0; i < size; ++i)
                        hold(face[i]);
                    for (std::size_t i = 0; i < size; ++i)
                        s.Lock(face[i], face[(i + 1) % size]);
                }
        } else if (cells.IsRagged()) {
            for (std::size_t c = 0; c < nc; ++c)
                for (std::size_t i = 0; i < cells.RowSize(c); ++i)
                    hold(cells.Row(c)[i]);
        } else {
            const detail::Int64View conn(cells.Conn());
            const std::size_t k = cells.NodesPerCell();
            const bool locks =
                detail::skin_supported(type) || type == CellType::Line || type == CellType::Line3;
            for (std::size_t c = 0; c < nc; ++c) {
                if (is_quad) {
                    const CqQuad q{conn[4 * c], conn[4 * c + 1], conn[4 * c + 2], conn[4 * c + 3]};
                    for (const std::int64_t p : q)
                        check(p);
                    quad_of.resize(static_cast<std::size_t>(global) + c + 1, -1);
                    quad_of.back() = static_cast<std::int64_t>(s.mQuads.size());
                    s.mQuads.push_back(q);
                    s.mSource.push_back(global + static_cast<std::int64_t>(c));
                    quad_class.push_back(static_cast<std::int64_t>(b));
                    continue;
                }
                for (std::size_t i = 0; i < k; ++i)
                    hold(conn[k * c + i]);
                for (std::size_t i = 0; locks && i < k; ++i)
                    for (std::size_t j = i + 1; j < k; ++j)
                        s.Lock(conn[k * c + i], conn[k * c + j]);
            }
        }
        global += static_cast<std::int64_t>(nc);
    }
    if (s.mQuads.empty())
        cq_fail("the mesh has no quads");
    quad_of.resize(static_cast<std::size_t>(global), -1);
    s.mAlive.assign(s.mQuads.size(), 1);
    std::vector<std::int64_t> start(1, 0);
    std::vector<std::int64_t> ring;
    std::vector<double> normals;
    for (std::size_t q = 0; q < s.mQuads.size(); ++q) {
        const CqQuad& c = s.mQuads[q];
        CqQuad sorted = c;
        std::sort(sorted.begin(), sorted.end());
        if (std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end()) {
            // A triangle in disguise: it stays, and holds what it touches.
            for (std::size_t i = 0; i < 4; ++i)
                s.Lock(c[i], c[(i + 1) % 4]);
            s.mAlive[q] = 2;
            continue;
        }
        for (const std::int64_t p : c)
            s.mAt[static_cast<std::size_t>(p)].push_back(static_cast<std::int64_t>(q));
        ring.insert(ring.end(), c.begin(), c.end());
        start.push_back(static_cast<std::int64_t>(ring.size()));
        const Vec3 n = detail::vec3_normalize(cq_area(s, c));
        normals.insert(normals.end(), n.begin(), n.end());
    }
    for (std::size_t r = 0; r < rMesh.NumRegions(); ++r) {
        const Region& region = rMesh.Region(r);
        const detail::Int64View entries(region.mEntries);
        const std::size_t n = region.NumEntries();
        if (region.mKind == RegionKind::Point) {
            for (std::size_t e = 0; e < n; ++e)
                hold(entries[e]);
        } else if (region.mKind == RegionKind::Cell) {
            for (std::int64_t& c : quad_class)
                c *= 2;
            for (std::size_t e = 0; e < n; ++e) {
                const std::int64_t q = entries[e] >= 0 && entries[e] < global
                                           ? quad_of[static_cast<std::size_t>(entries[e])]
                                           : -1;
                if (q >= 0)
                    quad_class[static_cast<std::size_t>(q)] |= 1;
            }
            // Renumber, so that any number of regions fits.
            std::vector<std::int64_t> seen(quad_class);
            std::sort(seen.begin(), seen.end());
            seen.erase(std::unique(seen.begin(), seen.end()), seen.end());
            for (std::int64_t& c : quad_class)
                c = std::lower_bound(seen.begin(), seen.end(), c) - seen.begin();
        } else {
            for (std::size_t e = 0; e < n; ++e) {
                const std::int64_t cell = entries[2 * e];
                const std::int64_t f = entries[2 * e + 1];
                const std::int64_t q =
                    cell >= 0 && cell < global ? quad_of[static_cast<std::size_t>(cell)] : -1;
                if (q >= 0 && f >= 0 && f < 4)
                    s.Lock(s.Quad(q)[static_cast<std::size_t>(f)],
                           s.Quad(q)[static_cast<std::size_t>((f + 1) % 4)]);
            }
        }
    }
    for (const detail::CreaseEdge& e :
         detail::crease_edges(start, ring, normals, rOptions.mFeatureAngleDeg))
        s.Lock(e.mLo, e.mHi);
    for (std::size_t q = 0; q < s.mQuads.size(); ++q) {
        if (s.mAlive[q] != 1)
            continue;
        for (std::size_t i = 0; i < 4; ++i) {
            const std::int64_t a = s.mQuads[q][i];
            const std::int64_t b = s.mQuads[q][(i + 1) % 4];
            const std::int64_t o = s.Across(static_cast<std::int64_t>(q), a, b);
            if (o >= 0 && quad_class[static_cast<std::size_t>(o)] != quad_class[q])
                s.Lock(a, b);
        }
    }
    return s;
}

bool cq_is_doublet(const CqSurface& rS, std::int64_t P) {
    return !rS.mOnLocked[static_cast<std::size_t>(P)] && rS.At(P).size() == 2;
}

/// The mesh's measures: irregular points, defect, least quality.
void cq_measure(const CqSurface& rS, std::int64_t& rIrregular, std::int64_t& rDefect,
                double& rQuality) {
    rIrregular = 0;
    rDefect = 0;
    for (std::size_t p = 0; p < rS.mAt.size(); ++p) {
        const std::int64_t d = cq_defect(rS, static_cast<std::int64_t>(p));
        rIrregular += d > 0 ? 1 : 0;
        rDefect += d;
    }
    rQuality = 1.0;
    for (std::size_t q = 0; q < rS.mQuads.size(); ++q)
        if (rS.mAlive[q] == 1)
            rQuality = std::min(rQuality, detail::quad_scaled_jacobian(rS.mX.data(), rS.mQuads[q]));
}

std::int64_t cq_doublets(CqSurface& rS, CqEditor& rEditor) {
    std::int64_t merged = 0;
    bool again = true;
    while (again) {
        again = false;
        for (std::size_t p = 0; p < rS.mAt.size(); ++p) {
            const auto at = static_cast<std::int64_t>(p);
            if (!cq_is_doublet(rS, at))
                continue;
            const CqMove move{CqMove::Doublet, at, 0, 0};
            CqOutcome out;
            if (!rEditor.Try(move, out, false) || !rEditor.Holds(out))
                continue;
            rEditor.Try(move, out, true);
            ++merged;
            again = true;
        }
    }
    return merged;
}

std::int64_t cq_flat_corners(CqSurface& rS, CqEditor& rEditor, double FlatDeg) {
    const double flat = FlatDeg * std::numbers::pi / 180.0;
    std::int64_t folded = 0;
    for (std::size_t q = 0; q < rS.mQuads.size(); ++q) {
        for (std::size_t i = 0; rS.mAlive[q] == 1 && i < 4; ++i) {
            const CqQuad& c = rS.mQuads[q];
            const std::int64_t p = c[i];
            const std::int64_t next = c[(i + 1) % 4];
            const std::int64_t prev = c[(i + 3) % 4];
            if (!rS.IsLocked(p, next) || !rS.IsLocked(p, prev) ||
                cq_corner_angle(rS, p, next, prev) < flat)
                continue;
            const CqMove move{CqMove::Collapse, static_cast<std::int64_t>(q),
                              static_cast<int>(i % 2), 0};
            CqOutcome out;
            if (rEditor.Try(move, out, false) && out.mAfter > out.mBefore &&
                out.mShapeAfter > out.mShapeBefore && rEditor.Try(move, out, true))
                ++folded;
        }
    }
    return folded;
}

/// One pass of the moves that lower the defect by at least Least: at each quad
/// and point the best one.
bool cq_valence(CqSurface& rS, CqEditor& rEditor, std::int64_t Least, CleanQuadsResult& rResult) {
    bool changed = false;
    CqMove best;
    CqOutcome best_out;
    const auto consider = [&](const CqMove& rMove) {
        CqOutcome out;
        if (!rEditor.Try(rMove, out, false) || out.mDrop < Least || !rEditor.Holds(out))
            return;
        if (best.mKind == CqMove::None || out.mDrop > best_out.mDrop ||
            (out.mDrop == best_out.mDrop && out.mAfter > best_out.mAfter)) {
            best = rMove;
            best_out = out;
        }
    };
    const auto take = [&](std::int64_t& rCount) {
        CqOutcome out;
        if (best.mKind == CqMove::None || !rEditor.Try(best, out, true))
            return;
        ++rCount;
        changed = true;
    };
    for (std::size_t q = 0; q < rS.mQuads.size(); ++q) {
        if (rS.mAlive[q] != 1)
            continue;
        const CqQuad c = rS.mQuads[q];
        if (std::none_of(c.begin(), c.end(), [&](std::int64_t P) { return cq_defect(rS, P) > 0; }))
            continue;
        const auto at = static_cast<std::int64_t>(q);
        best = {};
        for (int d = 0; d < 2; ++d)
            consider({CqMove::Collapse, at, d, 0});
        for (int e = 0; e < 4; ++e)
            for (int s = 1; s < 3; ++s)
                consider({CqMove::Swap, at, e, s});
        take(best.mKind == CqMove::Swap ? rResult.mNumSwapped : rResult.mNumCollapsed);
    }
    for (std::size_t p = 0; p < rS.mAt.size(); ++p) {
        const auto n = static_cast<int>(rS.mAt[p].size());
        if (n < 5 || rS.mHeld[p])
            continue;
        best = {};
        for (int a = 0; a < n; ++a)
            for (int b = a + 2; b < n && b - a <= n - 2; ++b)
                consider({CqMove::Open, static_cast<std::int64_t>(p), a, b});
        take(rResult.mNumOpened);
    }
    return changed;
}

Mesh cq_build(const Mesh& rMesh, const CqSurface& rS,
              const std::vector<std::uint8_t>& rIsQuadBlock) {
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    const std::size_t nb = rMesh.NumCellBlocks();
    std::vector<detail::EditBlock> blocks(nb);
    std::vector<std::vector<std::int64_t>> of_block(nb);
    for (std::size_t q = 0; q < rS.mQuads.size(); ++q)
        if (rS.mAlive[q])
            of_block[detail::global_to_block_row(bases, rS.mSource[q]).first].push_back(
                static_cast<std::int64_t>(q));
    std::vector<std::int64_t> quad_out(rS.mQuads.size(), -1);
    std::vector<std::int64_t> out_bases(1, 0);
    for (std::size_t b = 0; b < nb; ++b) {
        detail::EditBlock& block = blocks[b];
        block.mParentBlock = b;
        if (!rIsQuadBlock[b]) {
            out_bases.push_back(out_bases[b] + bases[b + 1] - bases[b]);
            continue;
        }
        block.mVerbatim = false;
        block.mType = "quad";
        block.mNodesPerCell = 4;
        for (const std::int64_t q : of_block[b]) {
            const auto k = static_cast<std::size_t>(q);
            quad_out[k] = out_bases[b] + static_cast<std::int64_t>(block.mParents.size());
            block.mConn.insert(block.mConn.end(), rS.mQuads[k].begin(), rS.mQuads[k].end());
            block.mParents.push_back(rS.mSource[k] - bases[b]);
        }
        out_bases.push_back(out_bases[b] + static_cast<std::int64_t>(block.mParents.size()));
    }
    std::vector<std::int64_t> region_of(rS.mPointSource);
    for (std::size_t p = rMesh.NumPoints(); p < region_of.size(); ++p)
        region_of[p] = -1;
    // A side on a quad is a locked edge, so some quad still walks it.
    const auto sides = [&](std::int64_t Cell, std::int64_t Facet, std::vector<std::int64_t>& rOut) {
        if (Cell < 0 || Cell >= bases.back())
            return;
        const auto [b, row] = detail::global_to_block_row(bases, Cell);
        if (!rIsQuadBlock[b]) {
            rOut.insert(rOut.end(), {out_bases[b] + static_cast<std::int64_t>(row), Facet});
            return;
        }
        if (Facet < 0 || Facet > 3)
            return;
        const detail::Int64View conn(rMesh.Cells(b).Conn());
        const std::int64_t from = conn[static_cast<std::size_t>(4 * row + Facet)];
        const std::int64_t to = conn[static_cast<std::size_t>(4 * row + (Facet + 1) % 4)];
        for (const std::int64_t q : rS.At(from)) {
            const auto k = static_cast<std::size_t>(rS.Place(q, from));
            const auto qi = static_cast<std::size_t>(q);
            if (rS.mQuads[qi][(k + 1) % 4] == to && rS.mSource[qi] >= bases[b] &&
                rS.mSource[qi] < bases[b + 1]) {
                rOut.insert(rOut.end(), {quad_out[qi], static_cast<std::int64_t>(k)});
                return;
            }
        }
    };
    const Mesh built = detail::mesh_edit_build(rMesh, rS.mX, rS.mPointSource, region_of, blocks,
                                               sides, "clean_quads");
    std::vector<std::vector<std::int64_t>> all(nb);
    for (std::size_t b = 0; b < nb; ++b) {
        all[b].resize(built.Cells(b).NumCells());
        for (std::size_t c = 0; c < all[b].size(); ++c)
            all[b][c] = static_cast<std::int64_t>(c);
    }
    return detail::build_cell_subset(built, all, "", "", false, "clean_quads").mMesh;
}

}  // namespace

CleanQuadsResult clean_quads(const Mesh& rMesh, const CleanQuadsOptions& rOptions) {
    if (!(rOptions.mFeatureAngleDeg >= 0.0 && rOptions.mFeatureAngleDeg <= 180.0))
        cq_fail("the feature angle must be in [0, 180] degrees");
    if (!(rOptions.mFlatCornerDeg > 90.0 && rOptions.mFlatCornerDeg <= 180.0))
        cq_fail("the flat corner angle must be in (90, 180] degrees");
    if (!(rOptions.mMinQuality >= 0.0 && rOptions.mMinQuality < 1.0))
        cq_fail("the least quality must be in [0, 1)");
    if (rOptions.mMaxIterations < 1)
        cq_fail("there must be at least one iteration");
    CleanQuadsResult result;
    std::vector<std::uint8_t> is_quad_block;
    CqSurface surface = cq_surface(rMesh, rOptions, is_quad_block);
    cq_measure(surface, result.mNumIrregularBefore, result.mDefectBefore, result.mMinQualityBefore);
    CqEditor editor(surface, rOptions);
    bool changed = true;
    while (changed && result.mIterations < rOptions.mMaxIterations) {
        ++result.mIterations;
        changed = false;
        if (rOptions.mDoublets) {
            const std::int64_t n = cq_doublets(surface, editor);
            result.mNumDoublets += n;
            changed = n > 0;
        }
        if (rOptions.mFlatCorners) {
            const std::int64_t n = cq_flat_corners(surface, editor, rOptions.mFlatCornerDeg);
            result.mNumFlatCorners += n;
            changed = changed || n > 0;
        }
        if (rOptions.mValence)
            for (const std::int64_t least : {6, 3, 1})  // the moves that mend most first
                changed = cq_valence(surface, editor, least, result) || changed;
    }
    if (rOptions.mDoublets && changed)
        result.mNumDoublets += cq_doublets(surface, editor);
    cq_measure(surface, result.mNumIrregularAfter, result.mDefectAfter, result.mMinQualityAfter);
    for (std::size_t p = 0; p < surface.mAt.size(); ++p)
        result.mNumDoubletsLeft += cq_is_doublet(surface, static_cast<std::int64_t>(p)) ? 1 : 0;
    if (rOptions.mDoublets && result.mNumDoubletsLeft > 0) {
        result.mWarnings.push_back(std::to_string(result.mNumDoubletsLeft) +
                                   " doublet(s) stay: merging one would turn a quad over");
        log::warn("clean_quads: {}", result.mWarnings.back());
    }
    result.mMesh = cq_build(rMesh, surface, is_quad_block);
    return result;
}

}  // namespace meshioplusplus
