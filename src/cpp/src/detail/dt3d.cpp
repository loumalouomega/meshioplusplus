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
// The 3-D Delaunay kernel; see the header.

// System includes
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

// Project includes
#include "meshioplusplus/detail/space_filling.hpp"

// Project includes (private, not installed)
#include "dt3d.hpp"
#include "geometry_utils.hpp"
#include "predicates.hpp"

namespace meshioplusplus {
namespace detail {

namespace {

/// A 64-bit mix of an index (the finaliser of splitmix64: S. Vigna, public
/// domain), whose trailing zeros draw a point's round.
std::uint64_t dt3d_mix(std::uint64_t X) {
    X += 0x9e3779b97f4a7c15ULL;
    X = (X ^ (X >> 30)) * 0xbf58476d1ce4e5b9ULL;
    X = (X ^ (X >> 27)) * 0x94d049bb133111ebULL;
    return X ^ (X >> 31);
}

/// The insertion order: the rounds of BRIO, the last holding about half of the
/// points, each along a Hilbert curve; ties by index.
std::vector<std::int64_t> dt3d_order(const std::vector<Vec3>& rPoints) {
    const std::size_t n = rPoints.size();
    Vec3 lo = rPoints[0], hi = rPoints[0];
    for (const Vec3& p : rPoints)
        for (std::size_t k = 0; k < 3; ++k) {
            lo[k] = std::min(lo[k], p[k]);
            hi[k] = std::max(hi[k], p[k]);
        }
    constexpr int kBits = 20;
    constexpr double kCells = static_cast<double>((1u << kBits) - 1);
    const double extent = std::max({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]});
    // The first round keeps a few dozen points.
    int rounds = 0;
    while ((n >> rounds) > 64)
        ++rounds;
    // Descending round, then the curve, then the index: one key of 6 + 60 bits
    // does not fit, so the round is a field of its own.
    struct Key {
        std::int32_t mRound;
        std::uint64_t mCurve;
        std::int64_t mIndex;
        bool operator<(const Key& rO) const {
            if (mRound != rO.mRound)
                return mRound > rO.mRound;
            return mCurve != rO.mCurve ? mCurve < rO.mCurve : mIndex < rO.mIndex;
        }
    };
    std::vector<Key> keys(n);
    for (std::size_t i = 0; i < n; ++i) {
        std::uint32_t q[3] = {0, 0, 0};
        if (extent > 0.0)
            for (std::size_t k = 0; k < 3; ++k)
                q[k] = static_cast<std::uint32_t>((rPoints[i][k] - lo[k]) / extent * kCells);
        std::uint64_t h = dt3d_mix(i);
        std::int32_t round = 0;
        while (round < rounds && (h & 1) != 0) {
            ++round;
            h >>= 1;
        }
        keys[i] = {round, sfc_hilbert_key(q, kBits), static_cast<std::int64_t>(i)};
    }
    std::sort(keys.begin(), keys.end());
    std::vector<std::int64_t> order(n);
    for (std::size_t i = 0; i < n; ++i)
        order[i] = keys[i].mIndex;
    return order;
}

/// Whether three points lie on one line: exactly when every projection does.
bool dt3d_collinear(const Vec3& rA, const Vec3& rB, const Vec3& rC) {
    for (std::size_t drop = 0; drop < 3; ++drop) {
        const std::size_t u = (drop + 1) % 3, v = (drop + 2) % 3;
        const double a[2] = {rA[u], rA[v]};
        const double b[2] = {rB[u], rB[v]};
        const double c[2] = {rC[u], rC[v]};
        if (orient2d(a, b, c) != 0.0)
            return false;
    }
    return true;
}

/// Whether @p pE lies in the open circumsphere of the positively oriented
/// `v0 v1 v2 v3`, points on the sphere decided by the perturbation.
///
/// A point whose lifted height is raised by an infinitesimal changes the
/// in-sphere determinant by that infinitesimal times its cofactor: minus the
/// orientation of the four for `e` itself, and for a vertex the orientation of
/// the four with `e` in its place. The greatest point has the largest
/// infinitesimal, so the first cofactor that is not zero, from the greatest
/// point down, is the sign. `e`'s own never is, so the scan ends.
bool dt3d_in_sphere(const std::array<const double*, 4>& rV, const double* pE,
                    const std::array<std::int64_t, 5>* pRanks = nullptr) {
    const double s = insphere(rV[0], rV[1], rV[2], rV[3], pE);
    if (s != 0.0)
        return s > 0.0;
    std::array<int, 5> by_rank{0, 1, 2, 3, 4};
    const auto at = [&](int K) { return K == 4 ? pE : rV[static_cast<std::size_t>(K)]; };
    std::sort(by_rank.begin(), by_rank.end(), [&](int A, int B) {
        if (pRanks)
            return (*pRanks)[static_cast<std::size_t>(B)] < (*pRanks)[static_cast<std::size_t>(A)];
        return std::lexicographical_compare(at(B), at(B) + 3, at(A), at(A) + 3);
    });
    for (const int k : by_rank) {
        if (k == 4)
            return false;
        std::array<const double*, 4> v = rV;
        v[static_cast<std::size_t>(k)] = pE;
        const double o = orient3d(v[0], v[1], v[2], v[3]);
        if (o != 0.0)
            return o > 0.0;
    }
    return false;
}

}  // namespace

void Dt3d::Join(Cell A, int FacetA, Cell B, int FacetB) {
    mLinks[4 * static_cast<std::size_t>(A) + static_cast<std::size_t>(FacetA)] =
        4 * static_cast<std::uint32_t>(B) + static_cast<std::uint32_t>(FacetB);
    mLinks[4 * static_cast<std::size_t>(B) + static_cast<std::size_t>(FacetB)] =
        4 * static_cast<std::uint32_t>(A) + static_cast<std::uint32_t>(FacetA);
}

bool Dt3d::ConflictsFinite(Cell C, const Vec3& rP) const {
    const Tet& v = mCells[static_cast<std::size_t>(C)];
    const std::array<const double*, 4> x{Point(v[0]).data(), Point(v[1]).data(), Point(v[2]).data(),
                                         Point(v[3]).data()};
    if (mRank.empty())
        return dt3d_in_sphere(x, rP.data());
    std::array<std::int64_t, 5> ranks{0, 0, 0, 0, mNewRank};
    for (std::size_t k = 0; k < 4; ++k)
        ranks[k] = mRank[static_cast<std::size_t>(v[k])];
    return dt3d_in_sphere(x, rP.data(), &ranks);
}

bool Dt3d::Conflicts(Cell C, const Vec3& rP) const {
    const int ghost = GhostSlot(C);
    if (ghost < 0)
        return ConflictsFinite(C, rP);
    const Tet& v = mCells[static_cast<std::size_t>(C)];
    std::array<const double*, 4> x{};
    for (int k = 0; k < 4; ++k)
        x[static_cast<std::size_t>(k)] =
            k == ghost ? rP.data() : Point(v[static_cast<std::size_t>(k)]).data();
    const double o = orient3d(x[0], x[1], x[2], x[3]);
    if (o != 0.0)
        return o > 0.0;
    // In the hull facet's plane: in conflict when it lies in the facet's
    // circle, which is where the sphere of the tetrahedron behind it cuts the
    // plane (and that tetrahedron's fourth vertex has cofactor zero, so on the
    // circle the facet's own points decide).
    return ConflictsFinite(Neighbour(C, ghost), rP);
}

Dt3d::Cell Dt3d::NewCell(const Tet& rVertices) {
    Cell c;
    if (!mFreeSlots.empty()) {
        c = mFreeSlots.back();
        mFreeSlots.pop_back();
        mCells[static_cast<std::size_t>(c)] = rVertices;
        if (!mRemoved.empty())
            mRemoved[static_cast<std::size_t>(c)] = 0;
    } else {
        if (mCells.size() >= (std::size_t{1} << 30))
            throw std::length_error("meshio++: the Delaunay triangulation has too many cells");
        c = static_cast<Cell>(mCells.size());
        mCells.push_back(rVertices);
        mLinks.resize(mLinks.size() + 4, 0);
        mStamp.push_back(0);
        if (!mRemoved.empty())
            mRemoved.push_back(0);
    }
    for (const Vertex v : rVertices)
        if (v != kInfinite)
            mVertexCell[static_cast<std::size_t>(v)] = c;
    return c;
}

Dt3d::Vertex Dt3d::AddVertex(const Vec3& rPoint, std::int64_t Input) {
    if (static_cast<std::int64_t>(mPoints.size()) >= kMaxPoints)
        throw std::length_error("meshio++: the Delaunay triangulation takes at most " +
                                std::to_string(kMaxPoints) + " points");
    mPoints.push_back(rPoint);
    mInputOf.push_back(Input);
    mVertexCell.push_back(kNone);
    return static_cast<Vertex>(mPoints.size() - 1);
}

/// The first four points of @p rOrder that span a volume, as one cell and its
/// four ghosts. False when there are none.
bool Dt3d::Start(const std::vector<Vec3>& rPoints, const std::vector<std::int64_t>& rOrder,
                 std::array<std::int64_t, 4>& rFirst) {
    const auto at = [&](std::int64_t I) -> const Vec3& {
        return rPoints[static_cast<std::size_t>(I)];
    };
    std::size_t found = 1;
    rFirst[0] = rOrder[0];
    double o = 0.0;
    for (std::size_t i = 1; i < rOrder.size() && found < 4; ++i) {
        const Vec3& p = at(rOrder[i]);
        if (found == 1 && p == at(rFirst[0]))
            continue;
        if (found == 2 && dt3d_collinear(at(rFirst[0]), at(rFirst[1]), p))
            continue;
        if (found == 3) {
            o = orient3d(at(rFirst[0]).data(), at(rFirst[1]).data(), at(rFirst[2]).data(),
                         p.data());
            if (o == 0.0)
                continue;
        }
        rFirst[found++] = rOrder[i];
    }
    if (found < 4)
        return false;
    if (o < 0.0)
        std::swap(rFirst[0], rFirst[1]);
    for (const std::int64_t i : rFirst)
        AddVertex(at(i), i);
    const Cell inner = NewCell({0, 1, 2, 3});
    // Ghost k: the cell with vertex k at infinity and two others swapped, so
    // that a point beyond facet k orients it positively.
    std::array<Cell, 4> ghosts{};
    std::array<std::array<int, 4>, 4> slot_of{};  // of inner's vertex, in ghost k
    for (int k = 0; k < 4; ++k) {
        Tet g{0, 1, 2, 3};
        const auto a = static_cast<std::size_t>((k + 1) % 4);
        const auto b = static_cast<std::size_t>((k + 2) % 4);
        std::swap(g[a], g[b]);
        g[static_cast<std::size_t>(k)] = kInfinite;
        for (int j = 0; j < 4; ++j)
            slot_of[static_cast<std::size_t>(k)][static_cast<std::size_t>(j)] = j;
        std::swap(slot_of[static_cast<std::size_t>(k)][a], slot_of[static_cast<std::size_t>(k)][b]);
        ghosts[static_cast<std::size_t>(k)] = NewCell(g);
    }
    for (int k = 0; k < 4; ++k) {
        Join(inner, k, ghosts[static_cast<std::size_t>(k)], k);
        // Ghosts k and j meet at the facet without inner's vertices k and j:
        // opposite vertex j in ghost k.
        for (int j = k + 1; j < 4; ++j)
            Join(ghosts[static_cast<std::size_t>(k)],
                 slot_of[static_cast<std::size_t>(k)][static_cast<std::size_t>(j)],
                 ghosts[static_cast<std::size_t>(j)],
                 slot_of[static_cast<std::size_t>(j)][static_cast<std::size_t>(k)]);
    }
    mLast = inner;
    return true;
}

bool Dt3d::Build(const std::vector<Vec3>& rPoints, const std::vector<std::int64_t>& rRanks) {
    *this = Dt3d();
    const std::size_t n = rPoints.size();
    if (n < 4)
        return false;
    if (static_cast<std::int64_t>(n) > kMaxPoints)
        throw std::length_error("meshio++: the Delaunay triangulation takes at most " +
                                std::to_string(kMaxPoints) + " points, not " + std::to_string(n));
    const std::vector<std::int64_t> order = dt3d_order(rPoints);
    mPoints.reserve(n);
    mInputOf.reserve(n);
    mVertexCell.reserve(n);
    mCells.reserve(7 * n);
    mLinks.reserve(28 * n);
    mStamp.reserve(7 * n);
    std::array<std::int64_t, 4> first{};
    if (!Start(rPoints, order, first))
        return false;
    mVertexOf.assign(n, kNone);
    for (std::size_t k = 0; k < 4; ++k)
        mVertexOf[static_cast<std::size_t>(first[k])] = static_cast<Vertex>(k);
    if (!rRanks.empty()) {
        mRank.reserve(n);
        for (const std::int64_t i : first)
            mRank.push_back(rRanks[static_cast<std::size_t>(i)]);
    }
    for (const std::int64_t i : order) {
        Vertex& r_v = mVertexOf[static_cast<std::size_t>(i)];
        if (r_v != kNone)
            continue;
        const auto fresh = static_cast<Vertex>(mPoints.size());
        if (!rRanks.empty())
            mNewRank = rRanks[static_cast<std::size_t>(i)];
        r_v = Insert(rPoints[static_cast<std::size_t>(i)]);
        // The first of coincident points in the input's order stands for them.
        std::int64_t& r_input = mInputOf[static_cast<std::size_t>(r_v)];
        if (r_v == fresh) {
            r_input = i;
        } else {
            ++mNumDuplicates;
            r_input = std::min(r_input, i);
        }
    }
    return true;
}

Dt3d::Cell Dt3d::Locate(const Vec3& rPoint, Vertex& rVertex) {
    rVertex = kNone;
    Cell c = mLast;
    if (const int g = GhostSlot(c); g >= 0)
        c = Neighbour(c, g);
    // The facet just crossed: the point is known to be on this side of it.
    int from = -1;
    for (;;) {
        const Tet& v = mCells[static_cast<std::size_t>(c)];
        std::array<const double*, 4> x{Point(v[0]).data(), Point(v[1]).data(), Point(v[2]).data(),
                                       Point(v[3]).data()};
        int cross = -1;
        for (int k = 0; k < 4 && cross < 0; ++k) {
            if (k == from)
                continue;
            const double* keep = x[static_cast<std::size_t>(k)];
            x[static_cast<std::size_t>(k)] = rPoint.data();
            if (orient3d(x[0], x[1], x[2], x[3]) < 0.0)
                cross = k;
            x[static_cast<std::size_t>(k)] = keep;
        }
        if (cross < 0)
            break;
        const std::uint32_t link = Link(c, cross);
        c = static_cast<Cell>(link >> 2);
        from = static_cast<int>(link & 3);
        if (mCells[static_cast<std::size_t>(c)][static_cast<std::size_t>(from)] == kInfinite)
            return c;
    }
    for (const Vertex v : mCells[static_cast<std::size_t>(c)])
        if (Point(v) == rPoint)
            rVertex = v;
    return c;
}

/// Collects in `mHole` the cells in conflict with @p rPoint, from @p Seed (one
/// of them), and in `mRim` the facets around them.
void Dt3d::OpenHole(Cell Seed, const Vec3& rPoint) {
    if (++mRound == (1u << 31)) {
        std::fill(mStamp.begin(), mStamp.end(), 0);
        mRound = 1;
    }
    const std::uint32_t out = 2 * mRound, in = out + 1;
    mHole.assign(1, Seed);
    mRim.clear();
    mStamp[static_cast<std::size_t>(Seed)] = in;
    for (std::size_t i = 0; i < mHole.size(); ++i) {
        const Cell c = mHole[i];
        for (int k = 0; k < 4; ++k) {
            const Cell n = Neighbour(c, k);
            std::uint32_t& r_stamp = mStamp[static_cast<std::size_t>(n)];
            if (r_stamp != in && r_stamp != out) {
                r_stamp = Conflicts(n, rPoint) ? in : out;
                if (r_stamp == in)
                    mHole.push_back(n);
            }
            if (r_stamp == out)
                mRim.push_back({c, k, kNone});
        }
    }
}

/// Replaces the cells of `mHole` by the join of their rim with @p V.
void Dt3d::FillHole(Vertex V) {
    // The hole's cells by their place in `mHole`, through the stamp array (a
    // cell of the hole needs its stamp no longer).
    mRimOf.assign(4 * mHole.size(), kNone);
    for (std::size_t i = 0; i < mHole.size(); ++i)
        mStamp[static_cast<std::size_t>(mHole[i])] = static_cast<std::uint32_t>(i);
    const auto rim_of = [&](Cell C, int Facet) -> Cell& {
        return mRimOf[4 * static_cast<std::size_t>(mStamp[static_cast<std::size_t>(C)]) +
                      static_cast<std::size_t>(Facet)];
    };
    // Whether a facet of the hole's cell is on the rim: it has a new cell. So
    // the new cells come first, their links after.
    for (Rim& r_rim : mRim) {
        Tet v = mCells[static_cast<std::size_t>(r_rim.mCell)];
        v[static_cast<std::size_t>(r_rim.mFacet)] = V;
        // Never a slot of the hole: those are freed below.
        r_rim.mNew = NewCell(v);
        rim_of(r_rim.mCell, r_rim.mFacet) = r_rim.mNew;
        const std::uint32_t link = Link(r_rim.mCell, r_rim.mFacet);
        Join(r_rim.mNew, r_rim.mFacet, static_cast<Cell>(link >> 2), static_cast<int>(link & 3));
    }
    for (const Rim& r_rim : mRim)
        for (int j = 0; j < 4; ++j) {
            if (j == r_rim.mFacet)
                continue;
            // Turn about the edge the new cell's facet j shares with the rim:
            // through the hole, from this rim facet to the next one. (c, f) is
            // a cell and its facet behind us, `out` the one ahead; both hold
            // the edge.
            Cell c = r_rim.mCell;
            int f = r_rim.mFacet, out = j;
            Cell next = rim_of(c, out);
            while (next == kNone) {
                const Vertex pivot =
                    mCells[static_cast<std::size_t>(c)][static_cast<std::size_t>(f)];
                const std::uint32_t link = Link(c, out);
                c = static_cast<Cell>(link >> 2);
                f = static_cast<int>(link & 3);
                const Tet& v = mCells[static_cast<std::size_t>(c)];
                out = 0;
                while (v[static_cast<std::size_t>(out)] != pivot)
                    ++out;
                next = rim_of(c, out);
            }
            mLinks[4 * static_cast<std::size_t>(r_rim.mNew) + static_cast<std::size_t>(j)] =
                4 * static_cast<std::uint32_t>(next) + static_cast<std::uint32_t>(f);
        }
    for (const Cell c : mHole) {
        mCells[static_cast<std::size_t>(c)][0] = kFree;
        mStamp[static_cast<std::size_t>(c)] = 0;
        mFreeSlots.push_back(c);
    }
    mLast = mRim.back().mNew;
}

Dt3d::Vertex Dt3d::Insert(const Vec3& rPoint) {
    Vertex at = kNone;
    const Cell seed = Locate(rPoint, at);
    if (at != kNone)
        return at;
    OpenHole(seed, rPoint);
    const Vertex v = AddVertex(rPoint, -1);
    if (!mRank.empty())
        mRank.push_back(mNewRank);
    FillHole(v);
    return v;
}

std::vector<Dt3d::Cell> Dt3d::Cavity(const Vec3& rPoint) {
    Vertex at = kNone;
    const Cell seed = Locate(rPoint, at);
    if (at != kNone)
        return {};
    OpenHole(seed, rPoint);
    std::vector<Cell> out = mHole;
    std::sort(out.begin(), out.end());
    return out;
}

std::vector<Dt3d::Cell> Dt3d::Star(Vertex V) const {
    std::vector<Cell> out{mVertexCell[static_cast<std::size_t>(V)]};
    // Stars are small: a sorted list is its own set of visited cells.
    std::vector<Cell> stack = out;
    while (!stack.empty()) {
        const Cell c = stack.back();
        stack.pop_back();
        for (int k = 0; k < 4; ++k) {
            if (mCells[static_cast<std::size_t>(c)][static_cast<std::size_t>(k)] == V)
                continue;
            const Cell n = Neighbour(c, k);
            const auto it = std::lower_bound(out.begin(), out.end(), n);
            if (it != out.end() && *it == n)
                continue;
            out.insert(it, n);
            stack.push_back(n);
        }
    }
    return out;
}

Vec3 Dt3d::Circumcentre(Cell C, double* pRadius2) const {
    const Tet& v = mCells[static_cast<std::size_t>(C)];
    return GeometryUtils::TetCircumcentre(Point(v[0]), Point(v[1]), Point(v[2]), Point(v[3]),
                                          pRadius2);
}

void Dt3d::Remove(const std::vector<std::uint8_t>& rMask) {
    mRemoved.resize(mCells.size(), 0);
    for (std::size_t c = 0; c < rMask.size() && c < mRemoved.size(); ++c)
        if (rMask[c] != 0)
            mRemoved[c] = 1;
}

std::vector<std::array<std::int64_t, 4>> Dt3d::CanonicalTets() const {
    std::vector<std::array<std::int64_t, 4>> out;
    out.reserve(mCells.size());
    for (Cell c = 0; c < NumSlots(); ++c) {
        if (!Kept(c))
            continue;
        const Tet& v = mCells[static_cast<std::size_t>(c)];
        // orient3d is positive for a last point below the first three: the
        // usual orientation is the other one.
        std::array<std::int64_t, 4> t{InputOf(v[1]), InputOf(v[0]), InputOf(v[2]), InputOf(v[3])};
        const auto least =
            static_cast<std::size_t>(std::min_element(t.begin(), t.end()) - t.begin());
        if (least != 0) {
            // Two swaps keep the orientation.
            std::size_t other[2] = {0, 0};
            std::size_t n = 0;
            for (std::size_t k = 1; k < 4; ++k)
                if (k != least)
                    other[n++] = k;
            std::swap(t[0], t[least]);
            std::swap(t[other[0]], t[other[1]]);
        }
        while (t[1] > t[2] || t[1] > t[3]) {
            const std::int64_t first = t[1];
            t[1] = t[2];
            t[2] = t[3];
            t[3] = first;
        }
        out.push_back(t);
    }
    std::sort(out.begin(), out.end());
    return out;
}

}  // namespace detail
}  // namespace meshioplusplus
