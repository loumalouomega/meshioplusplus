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
// Voronoi cells clipped by the skin of a tetrahedral mesh; see the header.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes (private, not installed)
#include "voronoi_clip.hpp"
#include "bounding_box_utils.hpp"
#include "cdt2d.hpp"
#include "dt3d.hpp"
#include "expansion.hpp"
#include "tri_pairs.hpp"
#include "tri_tri.hpp"
#include "union_find.hpp"

// Project includes
#include "meshioplusplus/parallel.hpp"

namespace meshioplusplus::detail {

namespace {

constexpr const char* kVclPrefix = "meshio++: tet_to_poly: ";
constexpr const char* kVclOverlap =
    "dual 'voronoi': the tetrahedra overlap, or their skin crosses itself";

// --- numbers ------------------------------------------------------------------

/// A double and a bound on its error.
struct VclApprox {
    double mV = 0.0;
    double mE = 0.0;
    static constexpr double kUnit = 0x1p-53;

    static VclApprox Of(double A) { return {A, 0.0}; }
    static VclApprox Diff(double A, double B) {
        const double v = A - B;
        return {v, std::fabs(v) * kUnit};
    }
    VclApprox operator+(const VclApprox& rO) const {
        const double v = mV + rO.mV;
        return {v, mE + rO.mE + std::fabs(v) * kUnit};
    }
    VclApprox operator-(const VclApprox& rO) const {
        const double v = mV - rO.mV;
        return {v, mE + rO.mE + std::fabs(v) * kUnit};
    }
    VclApprox operator*(const VclApprox& rO) const {
        const double v = mV * rO.mV;
        return {v,
                std::fabs(mV) * rO.mE + std::fabs(rO.mV) * mE + mE * rO.mE + std::fabs(v) * kUnit};
    }
    VclApprox Twice() const { return {2.0 * mV, 2.0 * mE}; }
    /// The sign when the bound settles it (its own rounding covered), else 0.
    int Sign() const {
        if (std::fabs(mV) <= mE * (1.0 + 1e-6))
            return 0;
        return mV > 0.0 ? 1 : -1;
    }
    double Value() const { return mV; }
};

/// The same operations, exact.
struct VclExact {
    Expansion mX;

    static VclExact Of(double A) { return {exp_of(A)}; }
    static VclExact Diff(double A, double B) { return {exp_diff(A, B)}; }
    VclExact operator+(const VclExact& rO) const { return {exp_sum(mX, rO.mX)}; }
    VclExact operator-(const VclExact& rO) const { return {exp_sub(mX, rO.mX)}; }
    VclExact operator*(const VclExact& rO) const { return {exp_compress(exp_mul(mX, rO.mX))}; }
    VclExact Twice() const { return {exp_scale(mX, 2.0)}; }
    int Sign() const { return exp_sign(mX); }
    double Value() const { return exp_estimate(mX); }
};

template <class N>
struct VclVec {
    N mX, mY, mZ;
};

template <class N>
VclVec<N> vcl_diff(const Vec3& rA, const Vec3& rB) {
    return {N::Diff(rA[0], rB[0]), N::Diff(rA[1], rB[1]), N::Diff(rA[2], rB[2])};
}
template <class N>
N vcl_dot(const VclVec<N>& rA, const VclVec<N>& rB) {
    return rA.mX * rB.mX + rA.mY * rB.mY + rA.mZ * rB.mZ;
}
template <class N>
VclVec<N> vcl_cross(const VclVec<N>& rA, const VclVec<N>& rB) {
    return {rA.mY * rB.mZ - rA.mZ * rB.mY, rA.mZ * rB.mX - rA.mX * rB.mZ,
            rA.mX * rB.mY - rA.mY * rB.mX};
}
template <class N>
VclVec<N> vcl_scale(const VclVec<N>& rA, const N& rB) {
    return {rA.mX * rB, rA.mY * rB, rA.mZ * rB};
}
template <class N>
VclVec<N> vcl_add(const VclVec<N>& rA, const VclVec<N>& rB) {
    return {rA.mX + rB.mX, rA.mY + rB.mY, rA.mZ + rB.mZ};
}

using VclTri = std::array<Vec3, 3>;

/// A polynomial's value, and the sign of a factor its caller divides by.
/// `mCoef[i]` is its coefficient in the height of the i-th seed but the first,
/// whose own is minus their sum.
template <class N, std::size_t M>
struct VclPoly {
    N mValue;
    std::array<N, M> mCoef;
    N mFactor;
};

// Below, everything is relative to the first seed s; with b(t) = |t - s|^2 (plus
// the height of t less that of s), x is nearer to s than to t while
// b(t) - 2 (t - s).(x - s) is positive.

/// The input vertex @p rP against the bisector of (s, v).
template <class N>
VclPoly<N, 1> vcl_poly_vertex(const Vec3& rS, const Vec3& rV, const Vec3& rP) {
    const auto v = vcl_diff<N>(rV, rS), p = vcl_diff<N>(rP, rS);
    return {vcl_dot(v, v) - vcl_dot(v, p).Twice(), {N::Of(1.0)}, N::Of(1.0)};
}

/// The bisector of (s, t) on the edge (p, q), against that of (s, v).
template <class N>
VclPoly<N, 2> vcl_poly_edge(const Vec3& rS, const Vec3& rT, const Vec3& rV, const Vec3& rP,
                            const Vec3& rQ) {
    const auto t = vcl_diff<N>(rT, rS), v = vcl_diff<N>(rV, rS), p = vcl_diff<N>(rP, rS),
               d = vcl_diff<N>(rQ, rP);
    const N td = vcl_dot(t, d).Twice(), vd = vcl_dot(v, d).Twice();
    const N gt = vcl_dot(t, t) - vcl_dot(t, p).Twice(), gv = vcl_dot(v, v) - vcl_dot(v, p).Twice();
    return {gv * td - gt * vd, {N::Of(0.0) - vd, td}, td};
}

/// The Voronoi edge of (s, t, u) on the plane of @p rF, against the bisector of
/// (s, v).
template <class N>
VclPoly<N, 3> vcl_poly_triangle(const Vec3& rS, const Vec3& rT, const Vec3& rU, const Vec3& rV,
                                const VclTri& rF) {
    const auto t = vcl_diff<N>(rT, rS), u = vcl_diff<N>(rU, rS), v = vcl_diff<N>(rV, rS),
               p = vcl_diff<N>(rF[0], rS);
    const auto n = vcl_cross(vcl_diff<N>(rF[1], rF[0]), vcl_diff<N>(rF[2], rF[0]));
    const auto tu = vcl_cross(t, u);
    const N det = vcl_dot(n, tu), h = vcl_dot(n, p).Twice();
    const N ct = vcl_dot(v, vcl_cross(n, u)), cu = vcl_dot(v, vcl_cross(t, n));
    return {vcl_dot(v, v) * det + vcl_dot(t, t) * ct + vcl_dot(u, u) * cu - h * vcl_dot(v, tu),
            {ct, cu, det},
            det};
}

/// Where the Voronoi edge of (s, t, u) meets the plane of @p rF, against the
/// plane of @p rG: positive before it, along (t - s) x (u - s), once divided by
/// the factor.
template <class N>
VclPoly<N, 2> vcl_poly_order(const Vec3& rS, const Vec3& rT, const Vec3& rU, const VclTri& rF,
                             const VclTri& rG) {
    const auto t = vcl_diff<N>(rT, rS), u = vcl_diff<N>(rU, rS);
    const auto f = vcl_cross(vcl_diff<N>(rF[1], rF[0]), vcl_diff<N>(rF[2], rF[0]));
    const auto g = vcl_cross(vcl_diff<N>(rG[1], rG[0]), vcl_diff<N>(rG[2], rG[0]));
    const auto tu = vcl_cross(t, u);
    const N df = vcl_dot(f, tu), dg = vcl_dot(g, tu);
    const N hf = vcl_dot(f, vcl_diff<N>(rF[0], rS)).Twice(),
            hg = vcl_dot(g, vcl_diff<N>(rG[0], rS)).Twice();
    const N ct = vcl_dot(g, vcl_cross(f, u)), cu = vcl_dot(g, vcl_cross(t, f));
    return {hg * df - hf * dg + vcl_dot(t, t) * ct + vcl_dot(u, u) * cu, {ct, cu}, df * dg};
}

/// The sign of a polynomial over its factor, never 0 for one that depends on
/// the heights: a zero goes to the seeds in turn, the greatest first.
template <std::size_t M, class TPoly>
int vcl_sign(const std::array<const Vec3*, M + 1>& rSeeds, TPoly&& rPoly) {
    {
        const auto a = rPoly(VclApprox{});
        const int s = a.mValue.Sign(), f = a.mFactor.Sign();
        if (s != 0 && f != 0)
            return s * f;
    }
    const auto e = rPoly(VclExact{});
    const int f = e.mFactor.Sign();
    if (const int s = e.mValue.Sign(); s != 0)
        return s * f;
    std::array<std::size_t, M + 1> order{};
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::sort(order.begin(), order.end(),
              [&](std::size_t A, std::size_t B) { return *rSeeds[A] > *rSeeds[B]; });
    for (const std::size_t i : order) {
        int c = 0;
        if (i > 0) {
            c = e.mCoef[i - 1].Sign();
        } else {
            VclExact sum = VclExact::Of(0.0);
            for (const VclExact& r_coef : e.mCoef)
                sum = sum - r_coef;
            c = sum.Sign();
        }
        if (c != 0)
            return c * f;
    }
    return 0;
}

/// The sign of (b - a) x (c - a) . normal of @p rF.
int vcl_crossing(const Vec3& rA, const Vec3& rB, const Vec3& rC, const VclTri& rF) {
    const auto value = [&](auto Kind) {
        using N = decltype(Kind);
        return vcl_dot(vcl_cross(vcl_diff<N>(rB, rA), vcl_diff<N>(rC, rA)),
                       vcl_cross(vcl_diff<N>(rF[1], rF[0]), vcl_diff<N>(rF[2], rF[0])));
    };
    const int s = value(VclApprox{}).Sign();
    return s != 0 ? s : value(VclExact{}).Sign();
}

// --- positions ------------------------------------------------------------------

/// @p rValue(kind) is a vector and a divisor: their quotient, from doubles while
/// their error stays at rounding, else from the exact values.
template <class TValue>
Vec3 vcl_quotient(TValue&& rValue) {
    {
        const auto [v, d] = rValue(VclApprox{});
        const double size = std::max({std::fabs(v.mX.mV), std::fabs(v.mY.mV), std::fabs(v.mZ.mV)});
        const double error = std::max({v.mX.mE, v.mY.mE, v.mZ.mE});
        if (d.mE <= 1e-14 * std::fabs(d.mV) && error <= 1e-14 * size)
            return {v.mX.mV / d.mV, v.mY.mV / d.mV, v.mZ.mV / d.mV};
    }
    const auto [v, d] = rValue(VclExact{});
    const double x = d.Value();
    return {v.mX.Value() / x, v.mY.Value() / x, v.mZ.Value() / x};
}

/// The centre of the sphere through four points, relative to the first.
Vec3 vcl_centre(const Vec3& rS, const Vec3& rT, const Vec3& rU, const Vec3& rV) {
    return vcl_quotient([&](auto Kind) {
        using N = decltype(Kind);
        const auto t = vcl_diff<N>(rT, rS), u = vcl_diff<N>(rU, rS), v = vcl_diff<N>(rV, rS);
        const auto uv = vcl_cross(u, v);
        return std::pair{vcl_add(vcl_add(vcl_scale(uv, vcl_dot(t, t)),
                                         vcl_scale(vcl_cross(v, t), vcl_dot(u, u))),
                                 vcl_scale(vcl_cross(t, u), vcl_dot(v, v))),
                         vcl_dot(t, uv).Twice()};
    });
}

/// Where the Voronoi edge of three seeds meets a plane, relative to the first.
Vec3 vcl_on_triangle(const Vec3& rS, const Vec3& rT, const Vec3& rU, const VclTri& rF) {
    return vcl_quotient([&](auto Kind) {
        using N = decltype(Kind);
        const auto t = vcl_diff<N>(rT, rS), u = vcl_diff<N>(rU, rS), p = vcl_diff<N>(rF[0], rS);
        const auto n = vcl_cross(vcl_diff<N>(rF[1], rF[0]), vcl_diff<N>(rF[2], rF[0]));
        const auto tu = vcl_cross(t, u);
        return std::pair{vcl_add(vcl_add(vcl_scale(vcl_cross(u, n), vcl_dot(t, t)),
                                         vcl_scale(vcl_cross(n, t), vcl_dot(u, u))),
                                 vcl_scale(tu, vcl_dot(n, p).Twice())),
                         vcl_dot(n, tu).Twice()};
    });
}

/// Where the bisector of (s, t) meets the edge (p, q): the share of q.
double vcl_on_edge(const Vec3& rS, const Vec3& rT, const Vec3& rP, const Vec3& rQ) {
    return vcl_quotient([&](auto Kind) {
        using N = decltype(Kind);
        const auto t = vcl_diff<N>(rT, rS);
        const N g = vcl_dot(t, t) - vcl_dot(t, vcl_diff<N>(rP, rS)).Twice();
        return std::pair{VclVec<N>{g, g, g}, vcl_dot(t, vcl_diff<N>(rQ, rP)).Twice()};
    })[0];
}

// --- symbols --------------------------------------------------------------------

/// What defines a vertex; unused entries are -1.
struct VclKey {
    enum Kind : std::int64_t { Input = 0, OnEdge = 1, OnTriangle = 2, Voronoi = 3 };
    /// Input: the point. OnEdge: the edge's points, the two seeds. OnTriangle:
    /// the triangle, the three seeds. Voronoi: the Delaunay cell.
    std::array<std::int64_t, 5> mWhat;
    bool operator==(const VclKey& rO) const { return mWhat == rO.mWhat; }
};
struct VclKeyHash {
    std::size_t operator()(const VclKey& rK) const {
        std::size_t h = 0;
        for (const std::int64_t v : rK.mWhat)
            h ^= std::hash<std::int64_t>{}(v) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        return h;
    }
};

/// The part of one triangle in one cell: its corners, each between the side
/// before it and its own. A side is a seed (the bisector with it) or `-1 - k`,
/// edge k of the triangle.
struct VclPiece {
    std::int64_t mSeed = -1;
    std::vector<std::int64_t> mSides;
    std::vector<VclKey> mCorners;  ///< corner i starts side i
};

/// A directed segment of the face between the cells of two seeds in a region.
struct VclSegment {
    std::array<std::int64_t, 3> mFace;  ///< region, lower seed, higher seed
    std::int64_t mFrom;
    std::int64_t mTo;
    bool operator<(const VclSegment& rO) const {
        return mFace != rO.mFace ? mFace < rO.mFace : mFrom < rO.mFrom;
    }
};

/// A face of the result while it is edited: a loop, and a cell on each side.
struct VclFace {
    std::vector<std::int64_t> mLoop;
    std::array<std::int64_t, 2> mCell{-1, -1};
    std::vector<std::int64_t> mSkin;  ///< its triangles; none between two seeds
};

using VclEdge = std::array<std::int64_t, 2>;
VclEdge vcl_edge(std::int64_t A, std::int64_t B) {
    return A < B ? VclEdge{A, B} : VclEdge{B, A};
}

Vec3 vcl_newell(const std::vector<Vec3>& rPoints, const std::vector<std::int64_t>& rLoop) {
    Vec3 n{0.0, 0.0, 0.0};
    const Vec3& r_o = rPoints[static_cast<std::size_t>(rLoop[0])];
    for (std::size_t i = 1; i + 1 < rLoop.size(); ++i)
        n = vec3_add(n, vec3_cross(vec3_sub(rPoints[static_cast<std::size_t>(rLoop[i])], r_o),
                                   vec3_sub(rPoints[static_cast<std::size_t>(rLoop[i + 1])], r_o)));
    return vec3_scale(n, 0.5);
}

class VclClipper {
public:
    explicit VclClipper(const VoronoiClipInput& rIn) : mrIn(rIn) {}
    VoronoiClipCells Run();

private:
    using Skin = VoronoiClipInput::Skin;

    const VoronoiClipInput& mrIn;
    Dt3d mDt;
    /// Per input point, its kernel vertex (-1 when no tetrahedron uses it); the
    /// seeds below are kernel vertices.
    std::vector<std::int64_t> mSeedOf;
    std::vector<std::int64_t> mNearStart, mNear;  ///< Delaunay neighbours, CSR
    std::vector<std::vector<VclPiece>> mPieces;   ///< per triangle of the skin

    // The vertices: the input points, then the symbols as they are met.
    std::unordered_map<VclKey, std::int64_t, VclKeyHash> mIdOf;
    std::vector<VclKey> mKeys;  ///< of the vertices after the input's
    std::vector<Vec3> mPoints;
    std::vector<std::array<std::int64_t, 4>> mSource;
    std::vector<std::array<double, 4>> mWeight;

    std::vector<VclSegment> mSegments;
    std::vector<VclFace> mFaces;
    std::vector<std::array<std::int64_t, 3>> mCells;  ///< region, seed (kernel), part
    double mTiny = 0.0;
    double mMedian = 0.0;
    std::int64_t mNumCollapsed = 0;

    const Vec3& Seed(std::int64_t S) const { return mDt.Point(static_cast<Dt3d::Vertex>(S)); }
    const Vec3& Input(std::int64_t P) const { return mrIn.mPoints[static_cast<std::size_t>(P)]; }
    const Vec3& At(std::int64_t V) const { return mPoints[static_cast<std::size_t>(V)]; }
    VclTri Triangle(std::int64_t T) const {
        const auto& n = mrIn.mSkin[static_cast<std::size_t>(T)].mNodes;
        return {Input(n[0]), Input(n[1]), Input(n[2])};
    }
    std::int64_t Id(const VclKey& rKey);

    void RefuseOverlap() const;
    void Seeds();
    VclKey CornerKey(std::int64_t T, std::int64_t S, std::int64_t Before, std::int64_t After) const;
    int CornerSide(std::int64_t T, std::int64_t S, std::int64_t Before, std::int64_t After,
                   std::int64_t V) const;
    void CutTriangle(std::int64_t T);
    void SkinSegments();
    void VoronoiSegments();
    void MakeFaces();
    void Place();
    void Parts();
    std::vector<std::vector<std::int64_t>> EdgeSheets() const;

    // --- the clean-up -----------------------------------------------------------
    int Rank(std::int64_t V) const;
    void Renumber(std::vector<std::int64_t>& rOnto);
    void Tidy();
    bool MergeShort();
    bool OpenFlat();
    void DropFlatCells();
    void FuseSkin();
    void DropStraight();
    void Collapse();
    VoronoiClipCells Emit();
};

std::int64_t VclClipper::Id(const VclKey& rKey) {
    if (rKey.mWhat[0] == VclKey::Input)
        return rKey.mWhat[1];
    const auto [it, fresh] =
        mIdOf.emplace(rKey, static_cast<std::int64_t>(mrIn.mPoints.size() + mKeys.size()));
    if (fresh)
        mKeys.push_back(rKey);
    return it->second;
}

// The Delaunay tetrahedra of the points in use, and each one's neighbours.
void VclClipper::Seeds() {
    std::vector<std::uint8_t> used(mrIn.mPoints.size(), 0);
    for (const auto& t : mrIn.mTets)
        for (const std::int64_t v : t)
            used[static_cast<std::size_t>(v)] = 1;
    std::vector<Vec3> points;
    std::vector<std::int64_t> from;
    for (std::size_t p = 0; p < used.size(); ++p)
        if (used[p] != 0) {
            for (const double x : mrIn.mPoints[p])
                if (!cdt2d_in_range(x))
                    throw std::invalid_argument(std::string(kVclPrefix) +
                                                "dual 'voronoi' needs coordinates of zero or a "
                                                "magnitude in [2^-128, 2^128]");
            points.push_back(mrIn.mPoints[p]);
            from.push_back(static_cast<std::int64_t>(p));
        }
    if (!mDt.Build(points))
        throw std::invalid_argument(std::string(kVclPrefix) + "the tetrahedra span no volume");
    if (mDt.NumDuplicates() != 0)
        throw std::invalid_argument(std::string(kVclPrefix) +
                                    "dual 'voronoi': " + std::to_string(mDt.NumDuplicates()) +
                                    " vertices coincide with others; weld them first (merge)");
    mSeedOf.assign(used.size(), -1);
    for (std::size_t i = 0; i < from.size(); ++i)
        mSeedOf[static_cast<std::size_t>(from[i])] = mDt.VertexOf(i);
    std::vector<VclEdge> links;
    for (Dt3d::Cell c = 0; c < mDt.NumSlots(); ++c)
        if (mDt.Kept(c))
            for (const auto a : mDt.Vertices(c))
                for (const auto b : mDt.Vertices(c))
                    if (a != b)
                        links.push_back({a, b});
    std::sort(links.begin(), links.end());
    links.erase(std::unique(links.begin(), links.end()), links.end());
    mNearStart.assign(static_cast<std::size_t>(mDt.NumVertices()) + 1, 0);
    for (const VclEdge& l : links) {
        ++mNearStart[static_cast<std::size_t>(l[0]) + 1];
        mNear.push_back(l[1]);
    }
    std::partial_sum(mNearStart.begin(), mNearStart.end(), mNearStart.begin());
}

VclKey VclClipper::CornerKey(std::int64_t T, std::int64_t S, std::int64_t Before,
                             std::int64_t After) const {
    const auto& n = mrIn.mSkin[static_cast<std::size_t>(T)].mNodes;
    if (Before < 0 && After < 0)
        return {{VclKey::Input, n[static_cast<std::size_t>(-1 - After)], -1, -1, -1}};
    if (Before < 0 || After < 0) {
        const auto k = static_cast<std::size_t>(-1 - std::min(Before, After));
        const VclEdge e = vcl_edge(n[k], n[(k + 1) % 3]), s = vcl_edge(S, std::max(Before, After));
        return {{VclKey::OnEdge, e[0], e[1], s[0], s[1]}};
    }
    std::array<std::int64_t, 3> s{S, Before, After};
    std::sort(s.begin(), s.end());
    return {{VclKey::OnTriangle, T, s[0], s[1], s[2]}};
}

// Whether the corner is nearer to S than to V.
int VclClipper::CornerSide(std::int64_t T, std::int64_t S, std::int64_t Before, std::int64_t After,
                           std::int64_t V) const {
    const auto& n = mrIn.mSkin[static_cast<std::size_t>(T)].mNodes;
    const Vec3 &r_s = Seed(S), &r_v = Seed(V);
    if (Before < 0 && After < 0) {
        const Vec3& r_p = Input(n[static_cast<std::size_t>(-1 - After)]);
        return vcl_sign<1>({&r_s, &r_v}, [&](auto Kind) {
            return vcl_poly_vertex<decltype(Kind)>(r_s, r_v, r_p);
        });
    }
    if (Before < 0 || After < 0) {
        const auto k = static_cast<std::size_t>(-1 - std::min(Before, After));
        const VclEdge e = vcl_edge(n[k], n[(k + 1) % 3]);
        const Vec3& r_t = Seed(std::max(Before, After));
        return vcl_sign<2>({&r_s, &r_t, &r_v}, [&](auto Kind) {
            return vcl_poly_edge<decltype(Kind)>(r_s, r_t, r_v, Input(e[0]), Input(e[1]));
        });
    }
    const Vec3 &r_t = Seed(Before), &r_u = Seed(After);
    const VclTri f = Triangle(T);
    return vcl_sign<3>({&r_s, &r_t, &r_u, &r_v}, [&](auto Kind) {
        return vcl_poly_triangle<decltype(Kind)>(r_s, r_t, r_u, r_v, f);
    });
}

// A triangle among the cells it meets: from the cell of its first corner over
// every bisector that bounds a piece.
void VclClipper::CutTriangle(std::int64_t T) {
    std::vector<VclPiece>& r_out = mPieces[static_cast<std::size_t>(T)];
    std::vector<std::int64_t> queue{
        mSeedOf[static_cast<std::size_t>(mrIn.mSkin[static_cast<std::size_t>(T)].mNodes[0])]};
    std::vector<int> side;
    std::vector<std::int64_t> cut;
    for (std::size_t head = 0; head < queue.size(); ++head) {
        const std::int64_t s = queue[head];
        std::vector<std::int64_t> sides{-1, -2, -3};
        for (std::int64_t k = mNearStart[static_cast<std::size_t>(s)];
             k < mNearStart[static_cast<std::size_t>(s) + 1]; ++k) {
            const std::int64_t v = mNear[static_cast<std::size_t>(k)];
            const std::size_t n = sides.size();
            side.resize(n);
            std::size_t behind = 0;
            for (std::size_t i = 0; i < n; ++i) {
                side[i] = CornerSide(T, s, sides[(i + n - 1) % n], sides[i], v);
                behind += side[i] < 0;
            }
            if (behind == 0)
                continue;
            // The corners behind are one run: the side that enters it stays, then
            // the bisector, then the side that leaves it.
            std::size_t first = 0;
            while (first < n && !(side[first] < 0 && side[(first + n - 1) % n] > 0))
                ++first;
            std::size_t run = 0;
            while (first < n && run < n && side[(first + run) % n] < 0)
                ++run;
            if (first == n || run != behind)
                throw std::logic_error(std::string(kVclPrefix) + "a cell left a triangle twice");
            cut.assign(1, v);
            for (std::size_t i = first + run - 1; i < first + n; ++i)
                cut.push_back(sides[i % n]);
            sides = cut;
        }
        VclPiece piece;
        piece.mSeed = s;
        const std::size_t n = sides.size();
        for (std::size_t i = 0; i < n; ++i) {
            piece.mCorners.push_back(CornerKey(T, s, sides[(i + n - 1) % n], sides[i]));
            if (sides[i] >= 0 && std::find(queue.begin(), queue.end(), sides[i]) == queue.end())
                queue.push_back(sides[i]);
        }
        piece.mSides = std::move(sides);
        r_out.push_back(std::move(piece));
    }
}

// The bisector sides of the pieces, as sides of the faces between the seeds. A
// piece is wound as its triangle, so the face outward from its seed walks the
// side the other way in the region behind the triangle.
void VclClipper::SkinSegments() {
    for (std::size_t t = 0; t < mPieces.size(); ++t) {
        const Skin& r_skin = mrIn.mSkin[t];
        for (const VclPiece& p : mPieces[t]) {
            const std::size_t n = p.mSides.size();
            for (std::size_t i = 0; i < n; ++i) {
                if (p.mSides[i] < p.mSeed)
                    continue;  // an edge of the triangle, or met from the other seed
                const std::int64_t a = Id(p.mCorners[i]), b = Id(p.mCorners[(i + 1) % n]);
                mSegments.push_back({{r_skin.mBehind, p.mSeed, p.mSides[i]}, b, a});
                if (r_skin.mBefore >= 0)
                    mSegments.push_back({{r_skin.mBefore, p.mSeed, p.mSides[i]}, a, b});
            }
        }
    }
}

// The Voronoi edges, cut at the triangles they cross, each piece in its region.
void VclClipper::VoronoiSegments() {
    struct Crossing {
        std::array<std::int64_t, 3> mSeeds;
        std::int64_t mTriangle;
    };
    std::vector<Crossing> crossings;
    for (std::size_t t = 0; t < mPieces.size(); ++t)
        for (const VclPiece& p : mPieces[t])
            for (const VclKey& k : p.mCorners)
                if (k.mWhat[0] == VclKey::OnTriangle && k.mWhat[2] == p.mSeed)
                    crossings.push_back(
                        {{k.mWhat[2], k.mWhat[3], k.mWhat[4]}, static_cast<std::int64_t>(t)});
    std::stable_sort(crossings.begin(), crossings.end(),
                     [](const Crossing& rA, const Crossing& rB) { return rA.mSeeds < rB.mSeeds; });
    constexpr std::array<std::array<std::size_t, 3>, 4> rings{
        {{1, 3, 2}, {0, 2, 3}, {0, 3, 1}, {0, 1, 2}}};
    constexpr std::int32_t unknown = -2;
    struct Edge {
        std::int64_t mFrom = -1, mTo = -1;    // Delaunay cells
        std::array<std::int64_t, 3> mRing{};  // its seeds, the edge along their normal
        std::vector<std::int64_t> mCuts;      // triangles, in order
        std::vector<std::int32_t> mRegion;    // of each piece
    };
    std::vector<Edge> edges;
    for (Dt3d::Cell c = 0; c < mDt.NumSlots(); ++c) {
        if (!mDt.Kept(c))
            continue;
        for (std::size_t k = 0; k < 4; ++k) {
            const Dt3d::Cell d = mDt.Neighbour(c, static_cast<int>(k));
            if (mDt.Kept(d) && d < c)
                continue;
            Edge e;
            e.mFrom = c;
            e.mTo = d;
            for (std::size_t i = 0; i < 3; ++i)
                e.mRing[i] = mDt.Vertices(c)[rings[k][i]];
            edges.push_back(std::move(e));
        }
    }
    parallel_for(edges.size(), [&](std::size_t i) {
        Edge& r_e = edges[i];
        std::array<std::int64_t, 3> key = r_e.mRing;
        std::sort(key.begin(), key.end());
        auto it =
            std::lower_bound(crossings.begin(), crossings.end(), key,
                             [](const Crossing& rA, const auto& rKey) { return rA.mSeeds < rKey; });
        const Vec3 &r_s = Seed(r_e.mRing[0]), &r_t = Seed(r_e.mRing[1]), &r_u = Seed(r_e.mRing[2]);
        for (; it != crossings.end() && it->mSeeds == key; ++it)
            r_e.mCuts.push_back(it->mTriangle);
        std::sort(r_e.mCuts.begin(), r_e.mCuts.end(), [&](std::int64_t A, std::int64_t B) {
            if (A == B)
                return false;
            const VclTri a = Triangle(A), b = Triangle(B);
            return vcl_sign<2>({&r_s, &r_t, &r_u}, [&](auto Kind) {
                       return vcl_poly_order<decltype(Kind)>(r_s, r_t, r_u, a, b);
                   }) > 0;
        });
        r_e.mRegion.assign(r_e.mCuts.size() + 1, unknown);
        for (std::size_t j = 0; j < r_e.mCuts.size(); ++j) {
            const Skin& r_skin = mrIn.mSkin[static_cast<std::size_t>(r_e.mCuts[j])];
            const bool leaves = vcl_crossing(r_s, r_t, r_u, Triangle(r_e.mCuts[j])) > 0;
            const std::int32_t before = leaves ? r_skin.mBehind : r_skin.mBefore;
            // A region that does not follow from the crossing before: found below.
            if (j > 0 && r_e.mRegion[j] != before)
                r_e.mRegion[j] = unknown - 1;
            else
                r_e.mRegion[j] = before;
            r_e.mRegion[j + 1] = leaves ? r_skin.mBefore : r_skin.mBehind;
        }
    });
    // The regions of the Voronoi vertices.
    std::vector<std::int32_t> region(static_cast<std::size_t>(mDt.NumSlots()), unknown);
    std::vector<std::int64_t> queue;
    std::vector<std::vector<std::int64_t>> plain(region.size());
    bool overlap = false;
    const auto set = [&](std::int64_t C, std::int32_t R) {
        std::int32_t& r_at = region[static_cast<std::size_t>(C)];
        if (r_at == unknown) {
            r_at = R;
            queue.push_back(C);
        } else {
            overlap = overlap || r_at != R;
        }
    };
    for (Dt3d::Cell c = 0; c < mDt.NumSlots(); ++c)
        if (mDt.Alive(c) && mDt.Ghost(c))
            set(c, -1);
    for (const Edge& e : edges) {
        if (e.mCuts.empty()) {
            plain[static_cast<std::size_t>(e.mFrom)].push_back(e.mTo);
            plain[static_cast<std::size_t>(e.mTo)].push_back(e.mFrom);
            continue;
        }
        overlap = overlap ||
                  std::find(e.mRegion.begin(), e.mRegion.end(), unknown - 1) != e.mRegion.end();
        set(e.mFrom, e.mRegion.front());
        set(e.mTo, e.mRegion.back());
    }
    // NOLINTNEXTLINE(modernize-loop-convert): `set` appends to the queue
    for (std::size_t head = 0; head < queue.size(); ++head) {
        const std::int64_t c = queue[head];
        for (const std::int64_t d : plain[static_cast<std::size_t>(c)])
            set(d, region[static_cast<std::size_t>(c)]);
    }
    if (overlap)
        throw std::invalid_argument(std::string(kVclPrefix) + kVclOverlap);
    for (Edge& e : edges) {
        if (e.mCuts.empty())
            e.mRegion[0] = region[static_cast<std::size_t>(e.mFrom)];
        std::array<std::int64_t, 3> key = e.mRing;
        std::sort(key.begin(), key.end());
        for (std::size_t j = 0; j < e.mRegion.size(); ++j) {
            if (e.mRegion[j] < 0)
                continue;
            const auto end = [&](std::size_t J) {
                return Id({{VclKey::OnTriangle, e.mCuts[J], key[0], key[1], key[2]}});
            };
            const std::int64_t a =
                j == 0 ? Id({{VclKey::Voronoi, e.mFrom, -1, -1, -1}}) : end(j - 1);
            const std::int64_t b =
                j == e.mCuts.size() ? Id({{VclKey::Voronoi, e.mTo, -1, -1, -1}}) : end(j);
            // Along the normal of the ring, the edge runs counter-clockwise about
            // the way from each seed to the next.
            for (std::size_t k = 0; k < 3; ++k) {
                const std::int64_t s = e.mRing[k], t = e.mRing[(k + 1) % 3];
                if (s < t)
                    mSegments.push_back({{e.mRegion[j], s, t}, a, b});
                else
                    mSegments.push_back({{e.mRegion[j], t, s}, b, a});
            }
        }
    }
}

// The segments of each face joined into loops, and the pieces of the skin.
void VclClipper::MakeFaces() {
    std::sort(mSegments.begin(), mSegments.end());
    std::map<std::array<std::int64_t, 2>, std::int64_t> cell_of;  // region, seed
    const auto cell = [&](std::int64_t Region, std::int64_t Seed) {
        const auto [it, fresh] = cell_of.emplace(std::array<std::int64_t, 2>{Region, Seed}, 0);
        if (fresh) {
            it->second = static_cast<std::int64_t>(mCells.size());
            mCells.push_back({Region, Seed, 0});
        }
        return it->second;
    };
    for (std::size_t lo = 0, hi = 0; lo < mSegments.size(); lo = hi) {
        while (hi < mSegments.size() && mSegments[hi].mFace == mSegments[lo].mFace)
            ++hi;
        std::vector<std::uint8_t> done(hi - lo, 0);
        const auto& face = mSegments[lo].mFace;
        for (std::size_t i = lo; i < hi; ++i) {
            if (done[i - lo] != 0)
                continue;
            VclFace f;
            f.mCell = {cell(face[0], face[1]), cell(face[0], face[2])};
            for (std::size_t j = i; done[j - lo] == 0;) {
                done[j - lo] = 1;
                f.mLoop.push_back(mSegments[j].mFrom);
                const std::int64_t next = mSegments[j].mTo;
                j = static_cast<std::size_t>(
                    std::lower_bound(
                        mSegments.begin() + static_cast<std::ptrdiff_t>(lo),
                        mSegments.begin() + static_cast<std::ptrdiff_t>(hi), next,
                        [](const VclSegment& rS, std::int64_t V) { return rS.mFrom < V; }) -
                    mSegments.begin());
                if (j == hi || mSegments[j].mFrom != next)
                    throw std::logic_error(std::string(kVclPrefix) + "a Voronoi face is open");
            }
            mFaces.push_back(std::move(f));
        }
    }
    mSegments.clear();
    for (std::size_t t = 0; t < mPieces.size(); ++t) {
        const Skin& r_skin = mrIn.mSkin[t];
        for (const VclPiece& p : mPieces[t]) {
            VclFace f;
            for (const VclKey& k : p.mCorners)
                f.mLoop.push_back(Id(k));
            f.mCell = {cell(r_skin.mBehind, p.mSeed),
                       r_skin.mBefore >= 0 ? cell(r_skin.mBefore, p.mSeed) : -1};
            f.mSkin = {static_cast<std::int64_t>(t)};
            mFaces.push_back(std::move(f));
        }
    }
    mPieces.clear();
}

void VclClipper::Place() {
    const std::size_t first = mrIn.mPoints.size();
    mPoints = mrIn.mPoints;
    mPoints.resize(first + mKeys.size());
    mSource.assign(mKeys.size(), {-1, -1, -1, -1});
    mWeight.assign(mKeys.size(), {0.0, 0.0, 0.0, 0.0});
    std::vector<std::int64_t> point_of(static_cast<std::size_t>(mDt.NumVertices()), -1);
    for (std::size_t p = 0; p < mSeedOf.size(); ++p)
        if (mSeedOf[p] >= 0)
            point_of[static_cast<std::size_t>(mSeedOf[p])] = static_cast<std::int64_t>(p);
    parallel_for(mKeys.size(), [&](std::size_t i) {
        const auto& w = mKeys[i].mWhat;
        Vec3& r_at = mPoints[first + i];
        if (w[0] == VclKey::OnEdge) {
            const Vec3 &r_p = Input(w[1]), &r_q = Input(w[2]);
            const double t = vcl_on_edge(Seed(w[3]), Seed(w[4]), r_p, r_q);
            r_at = t < 0.5 ? vec3_add(r_p, vec3_scale(vec3_sub(r_q, r_p), t))
                           : vec3_add(r_q, vec3_scale(vec3_sub(r_p, r_q), 1.0 - t));
            mSource[i] = {w[1], w[2], -1, -1};
            mWeight[i] = {1.0 - t, t, 0.0, 0.0};
            return;
        }
        std::array<Vec3, 4> c{};
        if (w[0] == VclKey::OnTriangle) {
            const VclTri f = Triangle(w[1]);
            r_at = vec3_add(Seed(w[2]), vcl_on_triangle(Seed(w[2]), Seed(w[3]), Seed(w[4]), f));
            // Of the triangle's plane: areas over the whole.
            const Vec3 n = vec3_cross(vec3_sub(f[1], f[0]), vec3_sub(f[2], f[0]));
            const double whole = vec3_norm_sq(n);
            double sum = 0.0;
            for (std::size_t k = 0; k < 3; ++k) {
                mSource[i][k] = mrIn.mSkin[static_cast<std::size_t>(w[1])].mNodes[k];
                mWeight[i][k] =
                    std::max(0.0, vec3_dot(n, vec3_cross(vec3_sub(f[(k + 1) % 3], r_at),
                                                         vec3_sub(f[(k + 2) % 3], r_at))) /
                                      whole);
                sum += mWeight[i][k];
            }
            for (double& x : mWeight[i])
                x /= sum;
            return;
        }
        const Dt3d::Tet& r_tet = mDt.Vertices(static_cast<Dt3d::Cell>(w[1]));
        for (std::size_t k = 0; k < 4; ++k) {
            c[k] = Seed(r_tet[k]);
            mSource[i][k] = point_of[static_cast<std::size_t>(r_tet[k])];
        }
        r_at = vec3_add(c[0], vcl_centre(c[0], c[1], c[2], c[3]));
        // Its coordinates in its own tetrahedron, drawn in where it lies outside.
        const Vec3 a = vec3_sub(c[1], c[0]), b = vec3_sub(c[2], c[0]), d = vec3_sub(c[3], c[0]),
                   x = vec3_sub(r_at, c[0]);
        const double det = triple_product(a, b, d);
        std::array<double, 4> l{0.25, 0.25, 0.25, 0.25};
        if (det != 0.0) {
            l[1] = triple_product(x, b, d) / det;
            l[2] = triple_product(a, x, d) / det;
            l[3] = triple_product(a, b, x) / det;
            l[0] = 1.0 - l[1] - l[2] - l[3];
        }
        double sum = 0.0;
        for (double& y : l) {
            y = std::max(y, 0.0);
            sum += y;
        }
        for (std::size_t k = 0; k < 4; ++k)
            mWeight[i][k] = l[k] / sum;
    });
    const BoundingBox3 box = BoundingBoxUtils::FromPointsOrEmpty(mrIn.mPoints);
    mTiny = 1e-12 * BoundingBoxUtils::Diagonal(box);
    std::vector<double> lengths;
    for (const auto& t : mrIn.mTets)
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = i + 1; j < 4; ++j)
                lengths.push_back(vec3_norm(vec3_sub(Input(t[i]), Input(t[j]))));
    const auto mid = lengths.begin() + static_cast<std::ptrdiff_t>(lengths.size() / 2);
    std::nth_element(lengths.begin(), mid, lengths.end());
    mMedian = *mid;
}

// --- cells in several parts --------------------------------------------------------

// For the edges of the skin more than two triangles of a region meet at: the
// sheet of each, two triangles that bound the same wedge of tetrahedra having
// the same. Per triangle, the sheet at its three edges behind it and before it.
std::vector<std::vector<std::int64_t>> VclClipper::EdgeSheets() const {
    struct Use {
        VclEdge mEdge;
        std::int32_t mRegion;
        std::int64_t mTriangle;
        std::size_t mSlot;  // edge, +3 for the region before the triangle
        bool operator<(const Use& rO) const {
            return std::tie(mEdge, mRegion, mTriangle, mSlot) <
                   std::tie(rO.mEdge, rO.mRegion, rO.mTriangle, rO.mSlot);
        }
    };
    std::vector<Use> uses;
    for (std::size_t t = 0; t < mrIn.mSkin.size(); ++t) {
        const Skin& r_skin = mrIn.mSkin[t];
        for (std::size_t k = 0; k < 3; ++k) {
            const VclEdge e = vcl_edge(r_skin.mNodes[k], r_skin.mNodes[(k + 1) % 3]);
            uses.push_back({e, r_skin.mBehind, static_cast<std::int64_t>(t), k});
            if (r_skin.mBefore >= 0)
                uses.push_back({e, r_skin.mBefore, static_cast<std::int64_t>(t), k + 3});
        }
    }
    std::sort(uses.begin(), uses.end());
    std::vector<std::vector<std::int64_t>> sheet(mrIn.mSkin.size(),
                                                 std::vector<std::int64_t>(6, 0));
    std::map<std::pair<VclEdge, std::int32_t>, std::vector<std::int64_t>> crowded;
    for (std::size_t lo = 0, hi = 0; lo < uses.size(); lo = hi) {
        while (hi < uses.size() && uses[hi].mEdge == uses[lo].mEdge &&
               uses[hi].mRegion == uses[lo].mRegion)
            ++hi;
        if (hi - lo > 2)
            crowded[{uses[lo].mEdge, uses[lo].mRegion}];
    }
    if (crowded.empty())
        return sheet;
    for (std::size_t t = 0; t < mrIn.mTets.size(); ++t)
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = i + 1; j < 4; ++j) {
                const auto it =
                    crowded.find({vcl_edge(mrIn.mTets[t][i], mrIn.mTets[t][j]), mrIn.mRegion[t]});
                if (it != crowded.end())
                    it->second.push_back(static_cast<std::int64_t>(t));
            }
    for (const auto& [key, tets] : crowded) {
        // The tetrahedra round the edge, joined where they share a face on it.
        const auto& [edge, region] = key;
        std::map<std::int64_t, std::vector<std::size_t>> at;  // third node -> tetrahedra
        for (std::size_t i = 0; i < tets.size(); ++i)
            for (const std::int64_t v : mrIn.mTets[static_cast<std::size_t>(tets[i])])
                if (v != edge[0] && v != edge[1])
                    at[v].push_back(i);
        UnionFind<std::size_t> joined(tets.size());
        for (const auto& [v, both] : at)
            if (both.size() == 2)
                joined.Unite(both[0], both[1]);
        for (auto it = std::lower_bound(uses.begin(), uses.end(), Use{edge, region, -1, 0});
             it != uses.end() && it->mEdge == edge && it->mRegion == region; ++it) {
            const auto& n = mrIn.mSkin[static_cast<std::size_t>(it->mTriangle)].mNodes;
            const std::int64_t third = n[0] + n[1] + n[2] - edge[0] - edge[1];
            sheet[static_cast<std::size_t>(it->mTriangle)][it->mSlot] =
                static_cast<std::int64_t>(joined.Find(at.at(third).front()));
        }
    }
    return sheet;
}

// The faces of each cell that hang together through their edges are one part.
void VclClipper::Parts() {
    const std::vector<std::vector<std::int64_t>> sheets = EdgeSheets();
    struct Side {
        std::int64_t mCell;
        VclEdge mEdge;
        std::int64_t mSheet;
        std::size_t mFace;  // twice, plus the side
        bool operator<(const Side& rO) const {
            return std::tie(mCell, mEdge, mSheet, mFace) <
                   std::tie(rO.mCell, rO.mEdge, rO.mSheet, rO.mFace);
        }
    };
    // The edge of its triangle a side of a piece lies on, or -1.
    const auto edge_of = [&](std::int64_t A, std::int64_t B, const Skin& rSkin) {
        for (int k = 0; k < 3; ++k) {
            const VclEdge e = vcl_edge(rSkin.mNodes[static_cast<std::size_t>(k)],
                                       rSkin.mNodes[static_cast<std::size_t>((k + 1) % 3)]);
            const auto on = [&](std::int64_t V) {
                const auto np = static_cast<std::int64_t>(mrIn.mPoints.size());
                if (V < np)
                    return V == e[0] || V == e[1];
                const auto& w = mKeys[static_cast<std::size_t>(V - np)].mWhat;
                return w[0] == VclKey::OnEdge && w[1] == e[0] && w[2] == e[1];
            };
            if (on(A) && on(B))
                return k;
        }
        return -1;
    };
    std::vector<Side> sides;
    for (std::size_t f = 0; f < mFaces.size(); ++f) {
        const VclFace& r_f = mFaces[f];
        const std::size_t n = r_f.mLoop.size();
        for (std::size_t i = 0; i < n; ++i) {
            const std::int64_t a = r_f.mLoop[i], b = r_f.mLoop[(i + 1) % n];
            int k = -1;
            if (!r_f.mSkin.empty())
                k = edge_of(a, b, mrIn.mSkin[static_cast<std::size_t>(r_f.mSkin[0])]);
            for (std::size_t s = 0; s < 2; ++s)
                if (r_f.mCell[s] >= 0)
                    sides.push_back({r_f.mCell[s], vcl_edge(a, b),
                                     k < 0 ? 0
                                           : sheets[static_cast<std::size_t>(r_f.mSkin[0])]
                                                   [static_cast<std::size_t>(k) + 3 * s],
                                     2 * f + s});
        }
    }
    std::sort(sides.begin(), sides.end());
    UnionFind<std::size_t> joined(2 * mFaces.size());
    for (std::size_t i = 1; i < sides.size(); ++i)
        if (sides[i].mCell == sides[i - 1].mCell && sides[i].mEdge == sides[i - 1].mEdge &&
            sides[i].mSheet == sides[i - 1].mSheet)
            joined.Unite(sides[i - 1].mFace, sides[i].mFace);
    // Number the parts by (region, seed, first face); the one that holds the
    // seed itself, where it is on the skin, goes first.
    std::map<std::array<std::int64_t, 4>, std::vector<std::size_t>> parts;
    std::unordered_map<std::size_t, std::size_t> lowest;
    std::unordered_map<std::size_t, std::uint8_t> holds;
    const auto side_cell = [&](std::size_t I) { return mFaces[I / 2].mCell[I % 2]; };
    std::vector<std::int64_t> input_of(static_cast<std::size_t>(mDt.NumVertices()), -1);
    for (std::size_t p = 0; p < mSeedOf.size(); ++p)
        if (mSeedOf[p] >= 0)
            input_of[static_cast<std::size_t>(mSeedOf[p])] = static_cast<std::int64_t>(p);
    for (std::size_t i = 0; i < 2 * mFaces.size(); ++i) {
        if (side_cell(i) < 0)
            continue;
        const std::size_t root = joined.Find(i);
        lowest.emplace(root, i);
        const std::int64_t seed =
            input_of[static_cast<std::size_t>(mCells[static_cast<std::size_t>(side_cell(i))][1])];
        const auto& r_loop = mFaces[i / 2].mLoop;
        if (std::find(r_loop.begin(), r_loop.end(), seed) != r_loop.end())
            holds[root] = 1;
    }
    for (std::size_t i = 0; i < 2 * mFaces.size(); ++i) {
        if (side_cell(i) < 0)
            continue;
        const std::size_t root = joined.Find(i);
        const auto& r_cell = mCells[static_cast<std::size_t>(side_cell(i))];
        parts[{r_cell[0], input_of[static_cast<std::size_t>(r_cell[1])], holds.count(root) == 0,
               static_cast<std::int64_t>(lowest.at(root))}]
            .push_back(i);
    }
    std::vector<std::array<std::int64_t, 3>> cells;
    for (const auto& [key, members] : parts) {
        const std::int64_t part =
            !cells.empty() && cells.back()[0] == key[0] && cells.back()[1] == key[1]
                ? cells.back()[2] + 1
                : 0;
        for (const std::size_t i : members)
            mFaces[i / 2].mCell[i % 2] = static_cast<std::int64_t>(cells.size());
        cells.push_back({key[0], key[1], part});
    }
    mCells = std::move(cells);  // the seed is an input point from here on
}

// --- the clean-up --------------------------------------------------------------------

// What a vertex may not leave: an input point 3, an edge of the skin 2, a
// triangle 1, nothing 0.
int VclClipper::Rank(std::int64_t V) const {
    const auto np = static_cast<std::int64_t>(mrIn.mPoints.size());
    if (V < np)
        return 3;
    const std::int64_t kind = mKeys[static_cast<std::size_t>(V - np)].mWhat[0];
    return kind == VclKey::OnEdge ? 2 : kind == VclKey::OnTriangle ? 1 : 0;
}

// Take every vertex onto the one @p rOnto names, and repair the loops.
void VclClipper::Renumber(std::vector<std::int64_t>& rOnto) {
    const auto root = [&](std::int64_t V) {
        while (rOnto[static_cast<std::size_t>(V)] != V)
            V = rOnto[static_cast<std::size_t>(V)];
        return V;
    };
    for (VclFace& f : mFaces)
        for (std::int64_t& v : f.mLoop)
            v = root(v);
    Tidy();
}

// No corner twice in a row, and a loop that comes back to a vertex cut there;
// what has no three corners is no face.
void VclClipper::Tidy() {
    std::vector<VclFace> out;
    out.reserve(mFaces.size());
    std::vector<std::int64_t> open;
    for (VclFace& f : mFaces) {
        open.clear();
        const auto close = [&](std::size_t From) {
            if (open.size() - From >= 3) {
                VclFace g;
                g.mLoop.assign(open.begin() + static_cast<std::ptrdiff_t>(From), open.end());
                g.mCell = f.mCell;
                g.mSkin = f.mSkin;
                out.push_back(std::move(g));
            }
            open.resize(From);
        };
        for (const std::int64_t v : f.mLoop) {
            const auto it = std::find(open.begin(), open.end(), v);
            if (it != open.end())
                close(static_cast<std::size_t>(it - open.begin()));
            open.push_back(v);
        }
        close(0);
    }
    mFaces = std::move(out);
}

// One vertex for the ends of an edge without a length.
bool VclClipper::MergeShort() {
    std::vector<std::int64_t> onto(mPoints.size());
    std::iota(onto.begin(), onto.end(), std::int64_t{0});
    const auto root = [&](std::int64_t V) {
        while (onto[static_cast<std::size_t>(V)] != V)
            V = onto[static_cast<std::size_t>(V)];
        return V;
    };
    bool any = false;
    for (const VclFace& f : mFaces)
        for (std::size_t i = 0; i < f.mLoop.size(); ++i) {
            std::int64_t a = root(f.mLoop[i]), b = root(f.mLoop[(i + 1) % f.mLoop.size()]);
            if (a == b || vec3_norm(vec3_sub(At(a), At(b))) > mTiny)
                continue;
            const int ra = Rank(a), rb = Rank(b);
            if (ra == 3 && rb == 3)
                continue;
            if (ra < rb || (ra == rb && b < a))
                std::swap(a, b);
            onto[static_cast<std::size_t>(b)] = a;
            any = true;
        }
    if (any)
        Renumber(onto);
    return any;
}

// A face without an area goes once every edge along it is cut at the vertices
// on it, in all the faces that have the edge: what is left of it is each step
// there and back.
bool VclClipper::OpenFlat() {
    std::map<VclEdge, std::vector<std::int64_t>> cuts;  // from the lower end
    bool any = false;
    std::vector<std::pair<double, std::int64_t>> along;
    for (const VclFace& f : mFaces) {
        // The line between the two corners farthest apart from the first.
        std::size_t far = 0, other = 0;
        const auto farthest = [&](std::size_t From) {
            std::size_t best = From;
            double d = -1.0;
            for (std::size_t i = 0; i < f.mLoop.size(); ++i)
                if (const double x = vec3_norm_sq(vec3_sub(At(f.mLoop[i]), At(f.mLoop[From])));
                    x > d) {
                    d = x;
                    best = i;
                }
            return best;
        };
        far = farthest(0);
        other = farthest(far);
        const Vec3 o = At(f.mLoop[far]);
        const Vec3 line = vec3_normalize(vec3_sub(At(f.mLoop[other]), o));
        bool flat = true;
        along.clear();
        for (const std::int64_t v : f.mLoop) {
            const Vec3 d = vec3_sub(At(v), o);
            flat = flat && vec3_norm(vec3_cross(line, d)) <= 4.0 * mTiny;
            along.emplace_back(vec3_dot(line, d), v);
        }
        if (!flat)
            continue;
        std::sort(along.begin(), along.end());
        std::vector<std::pair<VclEdge, std::vector<std::int64_t>>> mine;
        bool taken = false;
        for (std::size_t i = 0; i < f.mLoop.size() && !taken; ++i) {
            const std::int64_t a = f.mLoop[i], b = f.mLoop[(i + 1) % f.mLoop.size()];
            const VclEdge e = vcl_edge(a, b);
            taken = cuts.count(e) != 0;
            const auto place = [&](std::int64_t V) {
                return std::find_if(along.begin(), along.end(),
                                    [&](const auto& rP) { return rP.second == V; }) -
                       along.begin();
            };
            auto p = place(e[0]);
            const auto q = place(e[1]);
            const std::ptrdiff_t step = p < q ? 1 : -1;
            std::vector<std::int64_t> between;
            for (p += step; p != q; p += step)
                between.push_back(along[static_cast<std::size_t>(p)].second);
            mine.emplace_back(e, std::move(between));
        }
        if (taken)
            continue;  // in the next round
        any = true;
        for (auto& [e, between] : mine)
            cuts[e] = std::move(between);
    }
    if (!any)
        return false;
    for (VclFace& f : mFaces) {
        std::vector<std::int64_t> loop;
        for (std::size_t i = 0; i < f.mLoop.size(); ++i) {
            const std::int64_t a = f.mLoop[i], b = f.mLoop[(i + 1) % f.mLoop.size()];
            loop.push_back(a);
            const auto it = cuts.find(vcl_edge(a, b));
            if (it == cuts.end())
                continue;
            if (a < b)
                loop.insert(loop.end(), it->second.begin(), it->second.end());
            else
                loop.insert(loop.end(), it->second.rbegin(), it->second.rend());
        }
        f.mLoop = std::move(loop);
    }
    Tidy();
    return true;
}

// A part without a volume lies between a plane of the skin and a face in it: its
// neighbour takes its skin.
void VclClipper::DropFlatCells() {
    std::vector<std::vector<std::size_t>> of(mCells.size());
    for (std::size_t f = 0; f < mFaces.size(); ++f)
        for (const std::int64_t c : mFaces[f].mCell)
            if (c >= 0)
                of[static_cast<std::size_t>(c)].push_back(f);
    std::vector<std::uint8_t> gone(mFaces.size(), 0);
    for (std::size_t c = 0; c < of.size(); ++c) {
        if (of[c].empty())
            continue;
        const auto me = static_cast<std::int64_t>(c);
        const Vec3 o = At(mFaces[of[c][0]].mLoop[0]);
        double volume = 0.0, area = 0.0;
        for (const std::size_t f : of[c]) {
            const Vec3 n = vcl_newell(mPoints, mFaces[f].mLoop);
            area += vec3_norm(n);
            volume += (mFaces[f].mCell[0] == me ? 1.0 : -1.0) *
                      vec3_dot(n, vec3_sub(At(mFaces[f].mLoop[0]), o)) / 3.0;
        }
        if (std::fabs(volume) > 4.0 * mTiny * area)
            continue;
        std::int64_t neighbour = -1;
        bool one = true;
        for (const std::size_t f : of[c])
            if (mFaces[f].mSkin.empty()) {
                const std::int64_t n =
                    mFaces[f].mCell[0] == me ? mFaces[f].mCell[1] : mFaces[f].mCell[0];
                one = one && (neighbour < 0 || neighbour == n);
                neighbour = n;
            }
        if (!one || neighbour < 0)
            continue;
        for (const std::size_t f : of[c]) {
            if (mFaces[f].mSkin.empty()) {
                gone[f] = 1;
                continue;
            }
            for (std::int64_t& r_cell : mFaces[f].mCell)
                if (r_cell == me)
                    r_cell = neighbour;
            of[static_cast<std::size_t>(neighbour)].push_back(f);
        }
        of[c].clear();
        auto& r_near = of[static_cast<std::size_t>(neighbour)];
        r_near.erase(std::remove_if(r_near.begin(), r_near.end(),
                                    [&](std::size_t F) { return gone[F] != 0; }),
                     r_near.end());
    }
    std::size_t kept = 0;
    for (std::size_t f = 0; f < mFaces.size(); ++f)
        if (gone[f] == 0) {
            if (kept != f)
                mFaces[kept] = std::move(mFaces[f]);
            ++kept;
        }
    mFaces.resize(kept);
}

// The pieces of one cell on triangles that lie flat next to each other become
// one face, where they form one loop.
void VclClipper::FuseSkin() {
    struct Side {
        std::array<std::int64_t, 2> mCell;
        std::int64_t mTag;
        VclEdge mEdge;
        std::size_t mFace;
        bool operator<(const Side& rO) const {
            return std::tie(mCell, mTag, mEdge, mFace) <
                   std::tie(rO.mCell, rO.mTag, rO.mEdge, rO.mFace);
        }
    };
    std::vector<Side> sides;
    std::vector<Vec3> normal(mFaces.size(), Vec3{0.0, 0.0, 0.0});
    for (std::size_t f = 0; f < mFaces.size(); ++f) {
        const VclFace& r_f = mFaces[f];
        if (r_f.mSkin.empty())
            continue;
        const VclTri t = Triangle(r_f.mSkin[0]);
        normal[f] = vec3_normalize(vec3_cross(vec3_sub(t[1], t[0]), vec3_sub(t[2], t[0])));
        for (std::size_t i = 0; i < r_f.mLoop.size(); ++i)
            sides.push_back({r_f.mCell, mrIn.mSkin[static_cast<std::size_t>(r_f.mSkin[0])].mTag,
                             vcl_edge(r_f.mLoop[i], r_f.mLoop[(i + 1) % r_f.mLoop.size()]), f});
    }
    std::sort(sides.begin(), sides.end());
    UnionFind<std::size_t> joined(mFaces.size());
    for (std::size_t lo = 0, hi = 0; lo < sides.size(); lo = hi) {
        while (hi < sides.size() && sides[hi].mCell == sides[lo].mCell &&
               sides[hi].mTag == sides[lo].mTag && sides[hi].mEdge == sides[lo].mEdge)
            ++hi;
        if (hi - lo == 2 &&
            vec3_dot(normal[sides[lo].mFace], normal[sides[lo + 1].mFace]) >= mrIn.mCosFlat)
            joined.Unite(sides[lo].mFace, sides[lo + 1].mFace);
    }
    std::map<std::size_t, std::vector<std::size_t>> groups;
    for (std::size_t f = 0; f < mFaces.size(); ++f)
        if (!mFaces[f].mSkin.empty())
            groups[joined.Find(f)].push_back(f);
    std::vector<std::uint8_t> gone(mFaces.size(), 0);
    for (const auto& [root, members] : groups) {
        if (members.size() < 2)
            continue;
        std::map<std::int64_t, std::int64_t> next;  // the outline
        std::map<VclEdge, int> directed;
        for (const std::size_t f : members)
            for (std::size_t i = 0; i < mFaces[f].mLoop.size(); ++i)
                ++directed[{mFaces[f].mLoop[i], mFaces[f].mLoop[(i + 1) % mFaces[f].mLoop.size()]}];
        bool simple = true;
        for (const auto& [e, n] : directed) {
            simple = simple && n == 1;
            if (directed.count({e[1], e[0]}) == 0)
                simple = next.emplace(e[0], e[1]).second && simple;
        }
        if (!simple || next.size() < 3)
            continue;
        std::vector<std::int64_t> loop{next.begin()->first};
        while (loop.size() <= next.size()) {
            const auto it = next.find(loop.back());
            if (it == next.end() || it->second == loop.front())
                break;
            loop.push_back(it->second);
        }
        if (loop.size() != next.size() || next.at(loop.back()) != loop.front())
            continue;
        VclFace& r_first = mFaces[members.front()];
        r_first.mLoop = std::move(loop);
        for (std::size_t i = 1; i < members.size(); ++i) {
            const auto& r_skin = mFaces[members[i]].mSkin;
            r_first.mSkin.insert(r_first.mSkin.end(), r_skin.begin(), r_skin.end());
            gone[members[i]] = 1;
        }
        std::sort(r_first.mSkin.begin(), r_first.mSkin.end());
        r_first.mSkin.erase(std::unique(r_first.mSkin.begin(), r_first.mSkin.end()),
                            r_first.mSkin.end());
    }
    std::size_t kept = 0;
    for (std::size_t f = 0; f < mFaces.size(); ++f)
        if (gone[f] == 0) {
            if (kept != f)
                mFaces[kept] = std::move(mFaces[f]);
            ++kept;
        }
    mFaces.resize(kept);
}

// A vertex in the middle of a straight edge of every face it is on says nothing.
void VclClipper::DropStraight() {
    std::vector<VclEdge> between(mPoints.size(), VclEdge{-1, -1});
    std::vector<std::uint8_t> keep(mPoints.size(), 0);
    for (const VclFace& f : mFaces)
        for (std::size_t i = 0; i < f.mLoop.size(); ++i) {
            const auto v = static_cast<std::size_t>(f.mLoop[i]);
            const VclEdge e = vcl_edge(f.mLoop[(i + f.mLoop.size() - 1) % f.mLoop.size()],
                                       f.mLoop[(i + 1) % f.mLoop.size()]);
            if (between[v][0] < 0)
                between[v] = e;
            else if (between[v] != e)
                keep[v] = 1;
            if (f.mLoop.size() <= 3)
                keep[v] = 1;
        }
    for (std::size_t v = 0; v < mPoints.size(); ++v) {
        if (between[v][0] < 0 || keep[v] != 0)
            continue;
        const Vec3 a = At(between[v][0]), d = vec3_sub(At(between[v][1]), a);
        const double off = vec3_norm(vec3_cross(vec3_normalize(d), vec3_sub(mPoints[v], a)));
        // Not two in a row: the next one then has another edge to be straight on.
        if (off > 4.0 * mTiny || keep[static_cast<std::size_t>(between[v][0])] == 2 ||
            keep[static_cast<std::size_t>(between[v][1])] == 2)
            keep[v] = 1;
        else
            keep[v] = 2;
    }
    for (VclFace& f : mFaces) {
        std::vector<std::int64_t> loop;
        for (const std::int64_t v : f.mLoop)
            if (keep[static_cast<std::size_t>(v)] != 2)
                loop.push_back(v);
        if (loop.size() >= 3)
            f.mLoop = std::move(loop);
    }
}

// Collapse the short edges, the shortest first, each vertex once: a vertex on
// the skin does not leave the edge or the triangle it lies on.
void VclClipper::Collapse() {
    const double limit = mrIn.mCollapse * mMedian;
    std::vector<std::pair<double, VclEdge>> edges;
    for (const VclFace& f : mFaces)
        for (std::size_t i = 0; i < f.mLoop.size(); ++i) {
            const VclEdge e = vcl_edge(f.mLoop[i], f.mLoop[(i + 1) % f.mLoop.size()]);
            if (const double l = vec3_norm(vec3_sub(At(e[0]), At(e[1]))); l < limit)
                edges.emplace_back(l, e);
        }
    std::sort(edges.begin(), edges.end());
    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
    std::vector<std::int64_t> onto(mPoints.size());
    std::iota(onto.begin(), onto.end(), std::int64_t{0});
    std::vector<std::uint8_t> used(mPoints.size(), 0);
    const auto np = static_cast<std::int64_t>(mrIn.mPoints.size());
    const auto what = [&](std::int64_t V) { return mKeys[static_cast<std::size_t>(V - np)].mWhat; };
    for (const auto& [l, e] : edges) {
        std::int64_t a = e[0], b = e[1];  // b goes onto a
        if (used[static_cast<std::size_t>(a)] != 0 || used[static_cast<std::size_t>(b)] != 0)
            continue;
        if (Rank(a) < Rank(b))
            std::swap(a, b);
        const int ra = Rank(a), rb = Rank(b);
        if (rb == 3)
            continue;
        if (rb == 2) {
            const auto w = what(b);
            if (ra == 3 ? a != w[1] && a != w[2] : what(a)[1] != w[1] || what(a)[2] != w[2])
                continue;
        } else if (rb == 1) {
            const auto& n = mrIn.mSkin[static_cast<std::size_t>(what(b)[1])].mNodes;
            const auto of = [&](std::int64_t V) {
                return std::find(n.begin(), n.end(), V) != n.end();
            };
            if (ra == 3   ? !of(a)
                : ra == 2 ? !of(what(a)[1]) || !of(what(a)[2])
                          : what(a)[1] != what(b)[1])
                continue;
        }
        if (ra == 0)
            mPoints[static_cast<std::size_t>(a)] = vec3_scale(vec3_add(At(a), At(b)), 0.5);
        onto[static_cast<std::size_t>(b)] = a;
        used[static_cast<std::size_t>(a)] = used[static_cast<std::size_t>(b)] = 1;
        ++mNumCollapsed;
    }
    if (mNumCollapsed != 0)
        Renumber(onto);
}

VoronoiClipCells VclClipper::Emit() {
    VoronoiClipCells out;
    out.mNumCollapsed = mNumCollapsed;
    // The cells that have faces, and the points in use, in their order.
    std::vector<std::int64_t> cell(mCells.size(), -1);
    for (const VclFace& f : mFaces)
        for (const std::int64_t c : f.mCell)
            if (c >= 0)
                cell[static_cast<std::size_t>(c)] = 0;
    std::map<std::int64_t, std::int64_t> of_seed;
    std::array<std::int64_t, 2> last{-1, -1};
    for (std::size_t c = 0; c < cell.size(); ++c) {
        if (cell[c] < 0)
            continue;
        cell[c] = static_cast<std::int64_t>(out.mCellSeed.size());
        out.mCellRegion.push_back(static_cast<std::int32_t>(mCells[c][0]));
        out.mCellSeed.push_back(mCells[c][1]);
        ++of_seed[mCells[c][1]];
        const std::array<std::int64_t, 2> me{mCells[c][0], mCells[c][1]};
        out.mNumParts += me == last;
        last = me;
    }
    for (const auto& [seed, n] : of_seed)
        out.mNumSplit += n > 1;
    const auto np = static_cast<std::int64_t>(mrIn.mPoints.size());
    std::vector<std::int64_t> id(mPoints.size(), -1);
    for (const VclFace& f : mFaces)
        for (const std::int64_t v : f.mLoop)
            id[static_cast<std::size_t>(v)] = 0;
    for (std::int64_t v = 0; v < np; ++v)
        id[static_cast<std::size_t>(v)] = v;
    for (std::size_t v = static_cast<std::size_t>(np); v < id.size(); ++v)
        if (id[v] == 0) {
            id[v] = np + static_cast<std::int64_t>(out.mNewPoints.size());
            out.mNewPoints.push_back(mPoints[v]);
            out.mSource.push_back(mSource[v - static_cast<std::size_t>(np)]);
            out.mWeight.push_back(mWeight[v - static_cast<std::size_t>(np)]);
        }
    std::vector<std::vector<std::size_t>> faces_of(out.mCellSeed.size());
    for (std::size_t f = 0; f < mFaces.size(); ++f) {
        const VclFace& r_f = mFaces[f];
        for (const std::int64_t v : r_f.mLoop)
            out.mFaceNodes.push_back(id[static_cast<std::size_t>(v)]);
        out.mFaceStart.push_back(static_cast<std::int64_t>(out.mFaceNodes.size()));
        std::array<std::int64_t, 2> c{-1, -1};
        for (std::size_t s = 0; s < 2; ++s)
            if (r_f.mCell[s] >= 0) {
                c[s] = cell[static_cast<std::size_t>(r_f.mCell[s])];
                faces_of[static_cast<std::size_t>(c[s])].push_back(f);
            }
        out.mFaceCell.push_back(c);
        out.mFaceSkin.push_back(r_f.mSkin.empty() ? -1 : r_f.mSkin.front());
        out.mSkinOf.insert(out.mSkinOf.end(), r_f.mSkin.begin(), r_f.mSkin.end());
        out.mSkinStart.push_back(static_cast<std::int64_t>(out.mSkinOf.size()));
        if (!r_f.mSkin.empty())
            continue;
        const Vec3 n = vcl_newell(mPoints, r_f.mLoop);
        const Vec3 d = vec3_sub(Input(mCells[static_cast<std::size_t>(r_f.mCell[1])][1]),
                                Input(mCells[static_cast<std::size_t>(r_f.mCell[0])][1]));
        out.mMaxTiltDeg =
            std::max(out.mMaxTiltDeg,
                     std::atan2(vec3_norm(vec3_cross(n, d)), vec3_dot(n, d)) * 57.29577951308232);
    }
    // Not convex: a corner of the cell before the plane of one of its faces.
    std::vector<std::uint8_t> bent(faces_of.size(), 0);
    const double slack = 1e-7 * mMedian;
    parallel_for(faces_of.size(), [&](std::size_t c) {
        for (const std::size_t f : faces_of[c]) {
            Vec3 n = vec3_normalize(vcl_newell(mPoints, mFaces[f].mLoop));
            if (out.mFaceCell[f][0] != static_cast<std::int64_t>(c))
                n = vec3_scale(n, -1.0);
            const Vec3 o = At(mFaces[f].mLoop[0]);
            for (const std::size_t g : faces_of[c])
                for (const std::int64_t v : mFaces[g].mLoop)
                    if (vec3_dot(n, vec3_sub(At(v), o)) > slack)
                        bent[c] = 1;
        }
    });
    out.mNumNonConvex = std::count(bent.begin(), bent.end(), std::uint8_t{1});
    return out;
}

// Two triangles of the skin that pass through each other bound tetrahedra that
// overlap. (One solid wholly inside another is found by `VoronoiSegments`.)
void VclClipper::RefuseOverlap() const {
    TriangleSoup soup;
    soup.mCorners.reserve(3 * mrIn.mSkin.size());
    for (std::size_t t = 0; t < mrIn.mSkin.size(); ++t) {
        for (const std::int64_t v : mrIn.mSkin[t].mNodes)
            soup.mCorners.push_back(Input(v));
        soup.mSourceCell.push_back(static_cast<std::int64_t>(t));
    }
    std::vector<std::uint8_t> crosses(soup.NumTriangles(), 0);
    soup_box_pairs(soup, nullptr, [&](std::size_t I, const std::vector<std::int64_t>& rJs) {
        const Vec3* p = &soup.mCorners[3 * I];
        for (const std::int64_t j : rJs) {
            const Vec3* q = &soup.mCorners[3 * static_cast<std::size_t>(j)];
            if (tri_tri_intersect_unshared(p[0].data(), p[1].data(), p[2].data(), q[0].data(),
                                           q[1].data(), q[2].data()))
                crosses[I] = 1;
        }
    });
    if (std::find(crosses.begin(), crosses.end(), std::uint8_t{1}) != crosses.end())
        throw std::invalid_argument(std::string(kVclPrefix) + kVclOverlap);
}

VoronoiClipCells VclClipper::Run() {
    RefuseOverlap();
    Seeds();
    mPieces.resize(mrIn.mSkin.size());
    parallel_for(mPieces.size(), [&](std::size_t t) { CutTriangle(static_cast<std::int64_t>(t)); });
    SkinSegments();
    VoronoiSegments();
    MakeFaces();
    Place();
    Parts();
    const auto settle = [&] {
        for (int round = 0; round < 32; ++round) {
            const bool merged = MergeShort();
            if (!OpenFlat() && !merged)
                break;
        }
        DropFlatCells();
    };
    settle();
    if (mrIn.mCollapse > 0.0) {
        Collapse();
        settle();
    }
    FuseSkin();
    DropStraight();
    return Emit();
}

}  // namespace

VoronoiClipCells voronoi_clip(const VoronoiClipInput& rIn) {
    return VclClipper(rIn).Run();
}

}  // namespace meshioplusplus::detail
