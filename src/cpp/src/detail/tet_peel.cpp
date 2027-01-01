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
#include "tet_peel.hpp"

// System includes
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <utility>

// Project includes
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/mesh_api.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/operations/find_intersections.hpp"

// Project includes (private, not installed)
#include "fem_kernels.hpp"
#include "predicates.hpp"
#include "tet_facets.hpp"
#include "tet_native.hpp"

namespace meshioplusplus::detail {

namespace {

using TpeTri = std::array<std::int64_t, 3>;
using TpeTet = std::array<std::int64_t, 4>;

constexpr double kTpeDeg = std::numbers::pi / 180.0;

// Dents: a cap that is not flat is so much higher than the least, one that is given
// up as flat so high, and a cap's facets get caps of their own so many times.
constexpr double kTpeDentHeight = 1.15;
constexpr double kTpeDentLow = 0.02;
constexpr int kTpeDentDepth = 5;

// Ladders: only on needles so much lower than their shorter part, between triangles
// that are not needles themselves.
constexpr double kTpeNeedle = 1e-3;
constexpr double kTpeBeside = 1e-2;
// The angle at the first point (radians), the least at the needle's two sides there,
// and the least that either fan may turn through.
constexpr double kTpeLadderTop = 0.04;
constexpr double kTpeLadderSide = 0.05;
constexpr double kTpeLadderTurn = 0.3;
constexpr int kTpeLadderSteps = 60;

// A cap alone: its least angle, how much room for its other facets is enough, what a
// degree more of its least angle is worth in room, and how far apart two tops are, of
// the triangle's longest side.
constexpr double kTpeTopDeg = 1.03 * kTetFlatDeg;
constexpr double kTpeTopRoom = 8.0;
constexpr double kTpeTopAngle = 0.05;
constexpr double kTpeTopApart = 0.12;

// A crossing makes a ladder so much shorter, so many times in all.
constexpr double kTpeShorter = 0.3;
constexpr int kTpeRounds = 6;

double tpe_length(const Vec3& rA, const Vec3& rB) {
    return std::sqrt(vec3_norm_sq(vec3_sub(rA, rB)));
}

Vec3 tpe_unit(const Vec3& rV) {
    const double length = std::sqrt(vec3_norm_sq(rV));
    return length > 0.0 ? vec3_scale(rV, 1.0 / length) : rV;
}

// How far along the ray the triangle is, or infinity (Moeller and Trumbore 1997).
double tpe_ray(const Vec3& rFrom, const Vec3& rWay, const Vec3& rA, const Vec3& rB,
               const Vec3& rC) {
    constexpr double none = std::numeric_limits<double>::infinity();
    const Vec3 ab = vec3_sub(rB, rA), ac = vec3_sub(rC, rA), h = vec3_cross(rWay, ac);
    const double det = vec3_dot(ab, h);
    if (det == 0.0)
        return none;
    const Vec3 s = vec3_sub(rFrom, rA), q = vec3_cross(s, ab);
    const double u = vec3_dot(s, h) / det, v = vec3_dot(rWay, q) / det;
    if (!(u >= 0.0 && v >= 0.0 && u + v <= 1.0))
        return none;
    const double t = vec3_dot(ac, q) / det;
    return t > 0.0 ? t : none;
}

using TpeCorners = std::array<Vec3, 3>;

// Six times the volume.
double tpe_volume(const Vec3& rA, const Vec3& rB, const Vec3& rC, const Vec3& rD) {
    return -orient3d(rA.data(), rB.data(), rC.data(), rD.data());
}

// Whether the segment runs through the inside of the triangle.
bool tpe_pierces(const Vec3& rP, const Vec3& rQ, const TpeCorners& rG) {
    const double p = tpe_volume(rG[0], rG[1], rG[2], rP), q = tpe_volume(rG[0], rG[1], rG[2], rQ);
    if (!((p > 0.0 && q < 0.0) || (p < 0.0 && q > 0.0)))
        return false;
    const double u = tpe_volume(rP, rQ, rG[0], rG[1]), v = tpe_volume(rP, rQ, rG[1], rG[2]),
                 w = tpe_volume(rP, rQ, rG[2], rG[0]);
    return (u > 0.0 && v > 0.0 && w > 0.0) || (u < 0.0 && v < 0.0 && w < 0.0);
}

// Whether a positive tetrahedron and a triangle run into each other. Touching is not
// told, nor needed: what has the caps is checked once more when it is meshed.
bool tpe_meets(const std::array<Vec3, 4>& rT, const TpeCorners& rG) {
    for (std::size_t d = 0; d < 3; ++d)
        if (std::max({rG[0][d], rG[1][d], rG[2][d]}) <
                std::min({rT[0][d], rT[1][d], rT[2][d], rT[3][d]}) ||
            std::min({rG[0][d], rG[1][d], rG[2][d]}) >
                std::max({rT[0][d], rT[1][d], rT[2][d], rT[3][d]}))
            return false;
    for (const Vec3& r_x : rG)
        if (tpe_volume(rT[0], rT[1], rT[2], r_x) > 0.0 &&
            tpe_volume(rT[1], rT[0], rT[3], r_x) > 0.0 &&
            tpe_volume(rT[2], rT[1], rT[3], r_x) > 0.0 &&
            tpe_volume(rT[0], rT[2], rT[3], r_x) > 0.0)
            return true;
    for (std::size_t a = 0; a < 4; ++a)
        for (std::size_t b = a + 1; b < 4; ++b)
            if (tpe_pierces(rT[a], rT[b], rG))
                return true;
    for (const auto& r_f : kTetFacetCorners)
        for (std::size_t e = 0; e < 3; ++e)
            if (tpe_pierces(rG[e], rG[(e + 1) % 3], {rT[r_f[0]], rT[r_f[1]], rT[r_f[2]]}))
                return true;
    return false;
}

// A triangle's incentre, its normal, and the least height of a tetrahedron on it with
// no angle under a degree there.
struct TpeBase {
    Vec3 mCentre{}, mNormal{};
    double mLeast = 0.0;
    explicit TpeBase(const TpeCorners& rX) {
        const std::array<double, 3> side{tpe_length(rX[1], rX[2]), tpe_length(rX[2], rX[0]),
                                         tpe_length(rX[0], rX[1])};
        const double around = side[0] + side[1] + side[2];
        const Vec3 normal = vec3_cross(vec3_sub(rX[1], rX[0]), vec3_sub(rX[2], rX[0]));
        const double twice = std::sqrt(vec3_norm_sq(normal));
        if (!(twice > 0.0))
            return;
        mNormal = vec3_scale(normal, 1.0 / twice);
        for (std::size_t k = 0; k < 3; ++k)
            mCentre = vec3_add(mCentre, vec3_scale(rX[k], side[k] / around));
        mLeast = twice / around * std::tan(kTetFlatDeg * kTpeDeg);
    }
};

// How many times that height fits between the triangle and the others, along its normal.
double tpe_room(const TpeCorners& rX, const std::vector<TpeCorners>& rOthers) {
    const TpeBase base(rX);
    if (!(base.mLeast > 0.0))
        return 0.0;
    double gap = std::numeric_limits<double>::infinity();
    for (std::size_t k = 0; k < 4; ++k) {
        const double part = k == 3 ? 0.0 : 0.25;
        const Vec3 from =
            k == 3 ? base.mCentre
                   : vec3_add(vec3_scale(base.mCentre, 1.0 - part), vec3_scale(rX[k], part));
        for (const TpeCorners& r_g : rOthers) {
            // Not those that the triangle hangs together with.
            const double far = tpe_ray(from, base.mNormal, r_g[0], r_g[1], r_g[2]);
            if (far > 1e-9 * base.mLeast)
                gap = std::min(gap, far / (1.0 - part));
        }
    }
    return gap / base.mLeast;
}

class TpePeeler {
public:
    TpePeeler(const std::vector<Vec3>& rPoints, const std::vector<TpeTri>& rTriangles,
              const TetPeelOptions& rOptions)
        : mrTriangles(rTriangles), mOptions(rOptions), mNumGiven(rPoints.size()), mX(rPoints) {
        for (std::size_t t = 0; t < rTriangles.size(); ++t)
            for (std::size_t k = 0; k < 3; ++k)
                mEdges[Edge(rTriangles[t][k], rTriangles[t][(k + 1) % 3])].push_back(t);
    }

    // The caps of the triangles that `rScale` gives more than 0; a ladder goes out so
    // much of what the options say. False when none got any, or they do not fit
    // together.
    bool Make(const std::vector<double>& rScale, TetPeel& rOut) {
        mX.resize(mNumGiven);
        mCaps.clear();
        mCapOf.clear();
        mTurned = -1;
        for (std::size_t t = 0; t < rScale.size(); ++t) {
            if (!(rScale[t] > 0.0))
                continue;
            if (Shape(t) < kTpeNeedle)
                Ladder(t, rScale[t]);
            else
                Dent(t, mrTriangles[t], 0);
        }
        return !mCaps.empty() && TakeOff(rOut);
    }

    // After `Make`. Of each triangle left: the one given whose caps it is on, or -1.
    const std::vector<std::int64_t>& FacetOf() const { return mFacetOf; }
    // The triangle given with a cap that is turned over, or -1.
    std::int64_t Turned() const { return mTurned; }
    bool Needle(std::size_t T) const { return Shape(T) < kTpeNeedle; }

private:
    static std::size_t At(std::int64_t I) { return static_cast<std::size_t>(I); }
    const Vec3& P(std::int64_t V) const { return mX[At(V)]; }
    static std::pair<std::int64_t, std::int64_t> Edge(std::int64_t A, std::int64_t B) {
        return std::minmax(A, B);
    }

    std::int64_t Put(const Vec3& rAt) {
        mX.push_back(rAt);
        return static_cast<std::int64_t>(mX.size()) - 1;
    }

    // A triangle's height over its longest side, of that side.
    double Shape(std::size_t T) const {
        const Vec3 &a = P(mrTriangles[T][0]), &b = P(mrTriangles[T][1]), &c = P(mrTriangles[T][2]);
        const double most = std::max({vec3_norm_sq(vec3_sub(b, a)), vec3_norm_sq(vec3_sub(c, b)),
                                      vec3_norm_sq(vec3_sub(a, c))});
        return std::sqrt(vec3_norm_sq(vec3_cross(vec3_sub(b, a), vec3_sub(c, a)))) / most;
    }

    // A cap over the incentre of `rT`, a facet of what is on the triangle `Of` or that
    // itself, and caps on its facets, as far as the gap wants them.
    void Dent(std::size_t Of, const TpeTri& rT, int Depth) {
        const std::array<Vec3, 3> x{P(rT[0]), P(rT[1]), P(rT[2])};
        const std::array<double, 3> side{tpe_length(x[1], x[2]), tpe_length(x[2], x[0]),
                                         tpe_length(x[0], x[1])};
        const double around = side[0] + side[1] + side[2];
        const Vec3 normal = vec3_cross(vec3_sub(x[1], x[0]), vec3_sub(x[2], x[0]));
        const double twice = std::sqrt(vec3_norm_sq(normal));
        if (!(twice > 0.0))
            return;
        const Vec3 in = vec3_scale(normal, -1.0 / twice);
        Vec3 centre{};
        for (std::size_t k = 0; k < 3; ++k)
            centre = vec3_add(centre, vec3_scale(x[k], side[k] / around));
        // The gap there and part of the way to the corners, where the cap is lower.
        double gap = std::numeric_limits<double>::infinity();
        for (std::size_t k = 0; k < 3; ++k)
            for (const double part : {0.0, 0.15, 0.3}) {
                if (k > 0 && part == 0.0)
                    continue;
                const Vec3 from = vec3_add(vec3_scale(centre, 1.0 - part), vec3_scale(x[k], part));
                for (std::size_t t = 0; t < mrTriangles.size(); ++t)
                    if (t != Of)
                        gap = std::min(gap, tpe_ray(from, in, P(mrTriangles[t][0]),
                                                    P(mrTriangles[t][1]), P(mrTriangles[t][2])) /
                                                (1.0 - part));
            }
        const double least = twice / around * std::tan(kTetFlatDeg * kTpeDeg);
        if (Depth >= kTpeDentDepth || !(gap < mOptions.mRoom * least))
            return;
        const double height = gap < mOptions.mFree * least ? kTpeDentLow : kTpeDentHeight;
        const std::int64_t top = Put(vec3_add(centre, vec3_scale(in, height * least)));
        Cap(Of, {rT[0], rT[1], rT[2], top});
        for (std::size_t k = 0; k < 3; ++k)
            Dent(Of, {rT[k], rT[(k + 1) % 3], top}, Depth + 1);
    }

    void Cap(std::size_t Of, TpeTet Corners) {
        // `orient3d` has the other sign of the usual volume.
        if (orient3d(P(Corners[0]).data(), P(Corners[1]).data(), P(Corners[2]).data(),
                     P(Corners[3]).data()) > 0.0)
            std::swap(Corners[0], Corners[1]);
        mCaps.push_back(Corners);
        mCapOf.push_back(static_cast<std::int64_t>(Of));
    }

    // The corner across an edge of `T`, in the one other triangle on it; false when
    // there is not one, or it is a needle.
    bool Across(std::size_t T, std::int64_t A, std::int64_t B, std::int64_t& rCorner) const {
        const std::vector<std::size_t>& r_on = mEdges.at(Edge(A, B));
        if (r_on.size() != 2)
            return false;
        const std::size_t other = r_on[0] == T ? r_on[1] : r_on[0];
        for (const std::int64_t v : mrTriangles[other])
            if (v != A && v != B)
                rCorner = v;
        return Shape(other) >= kTpeBeside;
    }

    // Two fans of points in the plane across the needle at its middle corner `m`: one
    // around that, one around `foot`, the point of the long side beside it. The angles
    // are those seen along the needle, from the surface beyond the long side, through
    // the inside, to that beyond the two others.
    void Ladder(std::size_t T, double Scale) {
        const TpeTri& r_t = mrTriangles[T];
        std::size_t k = 0;  // the corner across from the longest side
        for (std::size_t j = 1; j < 3; ++j)
            if (tpe_length(P(r_t[(j + 1) % 3]), P(r_t[(j + 2) % 3])) >
                tpe_length(P(r_t[(k + 1) % 3]), P(r_t[(k + 2) % 3])))
                k = j;
        const std::int64_t m = r_t[k], c = r_t[(k + 1) % 3], a = r_t[(k + 2) % 3];
        std::int64_t right = -1, left = -1, left2 = -1;
        if (!Across(T, a, c, right) || !Across(T, a, m, left) || !Across(T, m, c, left2))
            return;
        const Vec3 middle = P(m), axis = tpe_unit(vec3_sub(P(c), P(a)));
        const Vec3 foot = vec3_add(P(a), vec3_scale(axis, vec3_dot(vec3_sub(middle, P(a)), axis)));
        const Vec3 up = vec3_sub(middle, foot);
        const double height = std::sqrt(vec3_norm_sq(up));
        const double part = std::min(tpe_length(P(a), middle), tpe_length(middle, P(c)));
        if (!(height > 0.0) || !(height < kTpeNeedle * part))
            return;  // the short side is what makes it a needle
        const auto across = [&](const Vec3& rV) {
            return vec3_sub(rV, vec3_scale(axis, vec3_dot(rV, axis)));
        };
        const Vec3 u = tpe_unit(across(vec3_sub(P(right), foot)));
        Vec3 v = vec3_cross(axis, u);
        // Away from the normal of the triangle beyond the long side.
        if (vec3_dot(vec3_cross(vec3_sub(P(c), P(a)), vec3_sub(P(right), P(a))), v) > 0.0)
            v = vec3_scale(v, -1.0);
        constexpr double pi = std::numbers::pi;
        const auto angle = [&](const Vec3& rV) {
            const double x = std::atan2(vec3_dot(rV, v), vec3_dot(rV, u));
            return x < 0.0 ? x + 2.0 * pi : x;
        };
        const double whole =
            std::min(angle(vec3_sub(P(left), foot)), angle(vec3_sub(P(left2), foot)));
        const double at = angle(up);  // where the middle corner is from the foot
        // The first point, so that as much is left to turn through at either end.
        const double at_foot = std::clamp(at - 0.5 * (whole + kTpeLadderTop), kTpeLadderSide,
                                          pi - kTpeLadderTop - kTpeLadderSide);
        const double at_middle = pi - kTpeLadderTop - at_foot;
        const double first = height * std::sin(at_middle) / std::sin(kTpeLadderTop);
        const double leave = mOptions.mLeave * kTpeDeg;
        const double turn_foot = at - at_foot - leave;
        const double turn_middle = whole - (at - pi) - at_middle - leave;
        const double turn = std::min(turn_foot, turn_middle);
        const double ratio = Scale * mOptions.mReach * part / first;
        if (!(turn > kTpeLadderTurn) || !(ratio > 1.0))
            return;
        // As many steps as give the largest least angle.
        int steps = 2;
        double best = 0.0;
        for (int n = 2; n < kTpeLadderSteps; ++n)
            if (const double sine = std::sin(turn / n) / std::pow(ratio, 1.0 / n); sine > best) {
                best = sine;
                steps = n;
            }
        const double further = std::pow(ratio, 1.0 / steps);
        const auto put = [&](const Vec3& rFrom, double Angle, double Far) {
            return Put(vec3_add(rFrom, vec3_add(vec3_scale(u, Far * std::cos(Angle)),
                                                vec3_scale(v, Far * std::sin(Angle)))));
        };
        const std::int64_t top = put(foot, at - at_foot, first);
        Cap(T, {m, c, a, top});
        std::int64_t by_middle = top, by_foot = top;
        double far = first;
        for (int i = 1; i <= steps; ++i) {
            far *= further;
            const double done = static_cast<double>(i) / steps;
            const std::int64_t next_middle =
                put(middle, at - pi + at_middle + turn_middle * done, far);
            const std::int64_t next_foot = put(foot, at - at_foot - turn_foot * done, far);
            Cap(T, {a, m, by_middle, next_middle});
            Cap(T, {m, c, by_middle, next_middle});
            Cap(T, {a, c, by_foot, next_foot});
            for (const std::int64_t end : {a, c}) {
                if (by_middle != by_foot)
                    Cap(T, {end, by_middle, by_foot, next_foot});
                Cap(T, {end, by_middle, next_foot, next_middle});
            }
            by_middle = next_middle;
            by_foot = next_foot;
        }
    }

    // What is left of the surface: a facet goes with the same one of the surface or of
    // another cap. False when the two do not face each other as they should, so that a
    // cap is turned over.
    bool TakeOff(TetPeel& rOut) {
        struct Open {
            TpeTri mFacet{};
            std::int64_t mSource = -1;
            std::int64_t mCapOf = -1;
        };
        std::map<TpeTri, Open> open;
        const auto key = [](TpeTri T) {
            std::sort(T.begin(), T.end());
            return T;
        };
        const auto same_way = [](const TpeTri& rA, const TpeTri& rB) {
            const auto k =
                static_cast<std::size_t>(std::find(rB.begin(), rB.end(), rA[0]) - rB.begin());
            return rB[(k + 1) % 3] == rA[1];
        };
        for (std::size_t t = 0; t < mrTriangles.size(); ++t)
            open[key(mrTriangles[t])] = {mrTriangles[t], static_cast<std::int64_t>(t), -1};
        for (std::size_t c = 0; c < mCaps.size(); ++c)
            for (const auto& r_corners : kTetFacetCorners) {
                // As the cap shows it, which is how the surface is wound.
                const TpeTri f{mCaps[c][r_corners[0]], mCaps[c][r_corners[1]],
                               mCaps[c][r_corners[2]]};
                const auto it = open.find(key(f));
                if (it == open.end()) {
                    open[key(f)] = {{f[0], f[2], f[1]}, -1, mCapOf[c]};
                } else if (same_way(f, it->second.mFacet)) {
                    open.erase(it);
                } else {
                    mTurned = mCapOf[c];
                    return false;
                }
            }
        rOut = {};
        rOut.mPoints = mX;
        rOut.mCaps = mCaps;
        rOut.mCapOf = mCapOf;
        for (std::size_t t = 0; t < mrTriangles.size(); ++t)
            if (const auto it = open.find(key(mrTriangles[t])); it != open.end()) {
                rOut.mTriangles.push_back(mrTriangles[t]);
                rOut.mSource.push_back(static_cast<std::int64_t>(t));
                open.erase(it);
            }
        mFacetOf.assign(rOut.mTriangles.size(), -1);
        for (const auto& [corners, r_open] : open) {
            rOut.mTriangles.push_back(r_open.mFacet);
            rOut.mSource.push_back(-1);
            mFacetOf.push_back(r_open.mCapOf);
        }
        return true;
    }

    const std::vector<TpeTri>& mrTriangles;
    TetPeelOptions mOptions;
    std::size_t mNumGiven;
    std::vector<Vec3> mX;
    std::map<std::pair<std::int64_t, std::int64_t>, std::vector<std::size_t>> mEdges;
    std::vector<TpeTet> mCaps;
    std::vector<std::int64_t> mCapOf;
    std::vector<std::int64_t> mFacetOf;
    std::int64_t mTurned = -1;
};

}  // namespace

std::vector<std::array<std::int64_t, 2>> tet_crossings(const std::vector<Vec3>& rPoints,
                                                       const std::vector<TpeTri>& rTriangles,
                                                       std::int64_t Most) {
    Mesh mesh;
    NDArray x = NDArray::Uninit(DType::Float64, {rPoints.size(), std::size_t{3}});
    for (std::size_t i = 0; i < rPoints.size(); ++i)
        std::copy(rPoints[i].begin(), rPoints[i].end(), x.As<double>() + 3 * i);
    mesh.AssignPoints(std::move(x));
    NDArray cells = NDArray::Uninit(DType::Int64, {rTriangles.size(), std::size_t{3}});
    for (std::size_t t = 0; t < rTriangles.size(); ++t)
        std::copy(rTriangles[t].begin(), rTriangles[t].end(), cells.As<std::int64_t>() + 3 * t);
    mesh.AddCellBlock("triangle", std::move(cells));
    FindIntersectionsOptions options;
    options.mAttachFlags = options.mSegments = false;
    options.mMaxPairs = Most;
    const FindIntersectionsResult found = find_intersections(mesh, options);
    std::vector<std::array<std::int64_t, 2>> out;
    out.reserve(found.mPairs.size());
    for (const auto& r_pair : found.mPairs)
        out.push_back({r_pair[0], r_pair[1]});
    return out;
}

bool tet_peel(const std::vector<Vec3>& rPoints, const std::vector<TpeTri>& rTriangles,
              const std::vector<std::uint8_t>& rWanted, const TetPeelOptions& rOptions,
              TetPeel& rOut) {
    TpePeeler peeler(rPoints, rTriangles, rOptions);
    std::vector<double> scale(rTriangles.size(), 0.0);
    for (std::size_t t = 0; t < scale.size(); ++t)
        scale[t] = rWanted[t] != 0 ? 1.0 : 0.0;
    for (int round = 0; round < kTpeRounds; ++round) {
        if (!peeler.Make(scale, rOut)) {
            if (peeler.Turned() < 0)
                return false;
            scale[static_cast<std::size_t>(peeler.Turned())] = 0.0;
            continue;
        }
        const auto pairs = tet_crossings(rOut.mPoints, rOut.mTriangles, 0);
        if (pairs.empty())
            return true;
        std::vector<std::int64_t> in_the_way;
        for (const auto& r_pair : pairs)
            for (const std::int64_t t : r_pair)
                if (const std::int64_t of = peeler.FacetOf()[static_cast<std::size_t>(t)]; of >= 0)
                    in_the_way.push_back(of);
        if (in_the_way.empty())
            return false;
        std::sort(in_the_way.begin(), in_the_way.end());
        in_the_way.erase(std::unique(in_the_way.begin(), in_the_way.end()), in_the_way.end());
        for (const std::int64_t of : in_the_way) {
            const auto t = static_cast<std::size_t>(of);
            scale[t] = peeler.Needle(t) && round + 3 < kTpeRounds ? scale[t] * kTpeShorter : 0.0;
        }
    }
    return false;
}

std::vector<Vec3> tet_cap_tops(const std::vector<Vec3>& rPoints,
                               const std::vector<TpeTri>& rTriangles, std::size_t Of,
                               std::size_t Most) {
    const auto corners = [&](std::size_t T) {
        const TpeTri& r_t = rTriangles[T];
        return TpeCorners{rPoints[static_cast<std::size_t>(r_t[0])],
                          rPoints[static_cast<std::size_t>(r_t[1])],
                          rPoints[static_cast<std::size_t>(r_t[2])]};
    };
    // Turned over: with its normal to the inside.
    const TpeCorners given = corners(Of), x{given[0], given[2], given[1]};
    const TpeBase base(x);
    if (!(base.mLeast > 0.0))
        return {};
    std::vector<TpeCorners> others;
    others.reserve(rTriangles.size());
    for (std::size_t t = 0; t < rTriangles.size(); ++t)
        if (t != Of)
            others.push_back(corners(t));
    std::vector<std::pair<double, Vec3>> tops;
    const auto attempt = [&](const Vec3& rFrom, double Height) {
        const Vec3 top = vec3_add(rFrom, vec3_scale(base.mNormal, Height * base.mLeast));
        const double angle = tet_min_dihedral(x[0], x[1], x[2], top);
        if (!(angle >= kTpeTopDeg) || !(tpe_volume(x[0], x[1], x[2], top) > 0.0) ||
            std::any_of(others.begin(), others.end(), [&](const TpeCorners& rG) {
                return tpe_meets({x[0], x[1], x[2], top}, rG);
            }))
            return;
        double room = kTpeTopRoom;
        for (std::size_t k = 0; k < 3; ++k)
            room = std::min(room, tpe_room({x[k], x[(k + 1) % 3], top}, others));
        tops.emplace_back(room + kTpeTopAngle * std::min(angle, 20.0), top);
    };
    for (const double height : {1.05, 1.15, 1.3, 1.6, 2.2, 3.5, 6.0, 12.0, 25.0, 57.0})
        attempt(base.mCentre, height);
    // Over a grid on the triangle, and a coarser one around it.
    constexpr int cells = 8;
    for (int i = -cells / 2; i <= cells * 3 / 2; ++i)
        for (int j = -cells / 2; j <= cells * 3 / 2; ++j) {
            const bool within = i > 0 && j > 0 && i + j < cells;
            if (!within && (i % 2 != 0 || j % 2 != 0))
                continue;
            const Vec3 from = vec3_add(
                x[0], vec3_add(vec3_scale(vec3_sub(x[1], x[0]), static_cast<double>(i) / cells),
                               vec3_scale(vec3_sub(x[2], x[0]), static_cast<double>(j) / cells)));
            for (const double height : {0.3, 0.6, 1.1, 1.6, 2.4, 4.0, 8.0, 20.0, 50.0})
                if (within || height > 3.0)
                    attempt(from, height);
        }
    std::stable_sort(tops.begin(), tops.end(),
                     [](const auto& rA, const auto& rB) { return rA.first > rB.first; });
    const double apart = kTpeTopApart * std::max({tpe_length(x[0], x[1]), tpe_length(x[1], x[2]),
                                                  tpe_length(x[2], x[0])});
    std::vector<Vec3> out;
    for (const auto& [room, r_top] : tops) {
        if (out.size() >= Most)
            break;
        const Vec3& r_at = r_top;
        if (std::none_of(out.begin(), out.end(),
                         [&](const Vec3& rO) { return tpe_length(rO, r_at) < apart; }))
            out.push_back(r_at);
    }
    return out;
}

std::vector<std::uint8_t> tet_peel_wanted(const std::vector<Vec3>& rPoints,
                                          const std::vector<TpeTet>& rTets,
                                          const std::vector<std::uint8_t>& rFlat,
                                          const std::vector<TpeTri>& rTriangles) {
    const auto at = [&](std::int64_t V) -> const Vec3& {
        return rPoints[static_cast<std::size_t>(V)];
    };
    std::vector<std::uint8_t> out(rTriangles.size(), 0);
    std::map<TpeTri, std::size_t> known;
    for (std::size_t t = 0; t < rTriangles.size(); ++t) {
        TpeTri key = rTriangles[t];
        std::sort(key.begin(), key.end());
        known.emplace(key, t);
    }
    for (std::size_t t = 0; t < rTets.size(); ++t) {
        if (rFlat[t] == 0)
            continue;
        Vec3 centre{}, normal{};
        for (const std::int64_t v : rTets[t])
            centre = vec3_add(centre, vec3_scale(at(v), 0.25));
        for (std::size_t s = 4 * t; s < 4 * t + 4; ++s) {
            const TpeTri f = tet_facet_key(rTets, s);
            if (const auto it = known.find(f); it != known.end())
                out[it->second] = 1;
            const Vec3 n = vec3_cross(vec3_sub(at(f[1]), at(f[0])), vec3_sub(at(f[2]), at(f[0])));
            if (vec3_norm_sq(n) > vec3_norm_sq(normal))
                normal = n;
        }
        for (const double way : {1.0, -1.0}) {
            const Vec3 along = vec3_scale(normal, way);
            double nearest = std::numeric_limits<double>::infinity();
            std::size_t hit = rTriangles.size();
            for (std::size_t k = 0; k < rTriangles.size(); ++k)
                if (const double far = tpe_ray(centre, along, at(rTriangles[k][0]),
                                               at(rTriangles[k][1]), at(rTriangles[k][2]));
                    far < nearest) {
                    nearest = far;
                    hit = k;
                }
            if (hit < rTriangles.size())
                out[hit] = 1;
        }
    }
    return out;
}

}  // namespace meshioplusplus::detail
