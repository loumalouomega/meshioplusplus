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

#pragma once

/**
 * @file detail/geometry_utils.hpp
 * @brief `GeometryUtils`: per-triangle measures that operations used to write
 * out by hand (doc/geometry_kernels.md, roadmap §7).
 *
 * A Kratos-style utility class (`Kratos::GeometryUtils`): static inline members
 * over corners already gathered as `Vec3` or as flat `double` triples. Each
 * keeps the arithmetic of the copies it replaced, operation for operation, so
 * a call site produces the same bits (see `math_utils.hpp`). Volumes and
 * scaled Jacobians stay in `fem_kernels.hpp`, polygon and polyhedron measures
 * in `polyhedron.hpp`.
 *
 * A **core-private** header (not installed): no API or ABI surface.
 */

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

// Project includes
#include "always_inline.hpp"
#include "math_utils.hpp"

namespace meshioplusplus::detail {

/// Static triangle measures.
struct GeometryUtils {
    ///@name Closed surfaces
    ///@{

    /**
     * @brief The signed volume of a closed triangle surface by the divergence
     * theorem: the sum over the triangles of `triple_product(a - c, b - c,
     * d - c) / 6`, serial in ascending triangle order, `c` the reference point.
     * The sites differ in the point (the origin, the corner mean, the points'
     * mean) and in where the `/6` falls, so both are parameters and each
     * caller keeps its rounding.
     * @param N the number of triangles
     * @param rTriangle `rTriangle(t)` returns triangle `t` as three `Vec3`
     * @param rCentre the reference point `c`
     * @param DivideEachTerm true: `sum(term / 6)`; false: `sum(term) / 6`
     * @param Start the running sum to continue (with `DivideEachTerm`, calls
     * over several blocks chain to the same bits as one loop)
     */
    template <class TTriangle>
    static double ClosedSurfaceVolume(std::size_t N, TTriangle&& rTriangle, const Vec3& rCentre,
                                      bool DivideEachTerm, double Start = 0.0) {
        double volume = Start;
        for (std::size_t t = 0; t < N; ++t) {
            const std::array<Vec3, 3> tri = rTriangle(t);
            const double term = triple_product(vec3_sub(tri[0], rCentre), vec3_sub(tri[1], rCentre),
                                               vec3_sub(tri[2], rCentre));
            volume += DivideEachTerm ? term / 6.0 : term;
        }
        return DivideEachTerm ? volume : volume / 6.0;
    }

    ///@}

    ///@name Quads
    ///@{

    /**
     * @brief The quad's scaled Jacobian about a given unit normal: the least
     * over its four corners of `(e1 x e2) . n / (|e1||e2|)`, `e1` and `e2` the
     * corner's two edges (to the next and to the previous corner), 1 for a
     * rectangle, negative at a reflex or inverted corner (Verdict's
     * definition).
     * @param pP the four corners, in order
     * @param rNormal the quad's unit normal, as the caller defines it (the
     * callers' normals differ in rounding and in the degenerate case)
     * @param Degenerate returned when a corner has a zero-length edge
     */
    static double QuadScaledJacobian(const Vec3* pP, const Vec3& rNormal, double Degenerate = 0.0) {
        double sj = std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i < 4; ++i) {
            const Vec3 e1 = vec3_sub(pP[(i + 1) % 4], pP[i]);
            const Vec3 e2 = vec3_sub(pP[(i + 3) % 4], pP[i]);
            const double l = vec3_norm(e1) * vec3_norm(e2);
            if (!(l > 0.0))
                return Degenerate;
            sj = std::min(sj, vec3_dot(vec3_cross(e1, e2), rNormal) / l);
        }
        return sj;
    }

    ///@}

    ///@name Triangles in 3D
    ///@{

    /**
     * @brief The unnormalised normal `(b - a) x (c - a)`: right-handed about
     * the corner order, of length twice the triangle's area.
     */
    MIO_ALWAYS_INLINE static Vec3 TriangleNormal(const Vec3& rA, const Vec3& rB, const Vec3& rC) {
        return vec3_cross(vec3_sub(rB, rA), vec3_sub(rC, rA));
    }

    /// `TriangleNormal` of corners held as flat triples.
    static Vec3 TriangleNormal(const double* pA, const double* pB, const double* pC) {
        return vec3_cross(MathUtils::Sub(pB, pA), MathUtils::Sub(pC, pA));
    }

    /// `|(b - a) x (c - a)|`, twice the triangle's area.
    MIO_ALWAYS_INLINE static double TriangleTwiceArea(const Vec3& rA, const Vec3& rB,
                                                      const Vec3& rC) {
        return vec3_norm(TriangleNormal(rA, rB, rC));
    }

    /// `TriangleTwiceArea` of corners held as flat triples.
    static double TriangleTwiceArea(const double* pA, const double* pB, const double* pC) {
        return vec3_norm(TriangleNormal(pA, pB, pC));
    }

    /**
     * @brief The triangle's three corner angles in degrees, corner `k` between
     * its edges to corners `k + 1` and `k + 2` (`MathUtils::AngleDeg`).
     */
    static std::array<double, 3> TriangleAnglesDeg(const Vec3& rA, const Vec3& rB, const Vec3& rC) {
        const Vec3* p[3] = {&rA, &rB, &rC};
        std::array<double, 3> out{};
        for (std::size_t k = 0; k < 3; ++k) {
            const Vec3& o = *p[k];
            out[k] =
                MathUtils::AngleDeg(vec3_sub(*p[(k + 1) % 3], o), vec3_sub(*p[(k + 2) % 3], o));
        }
        return out;
    }

    /// The triangle's area, `0.5 * |(b - a) x (c - a)|`.
    MIO_ALWAYS_INLINE static double TriangleArea(const Vec3& rA, const Vec3& rB, const Vec3& rC) {
        return 0.5 * TriangleTwiceArea(rA, rB, rC);
    }

    /// `TriangleArea` of corners held as flat triples.
    static double TriangleArea(const double* pA, const double* pB, const double* pC) {
        return 0.5 * TriangleTwiceArea(pA, pB, pC);
    }

    ///@}
    ///@name Triangles in a parameter plane
    ///@{

    /**
     * @brief Twice the signed area of the triangle `(u0, v0), (u1, v1),
     * (u2, v2)`: `(u1 - u0)(v2 - v0) - (u2 - u0)(v1 - v0)`, positive when
     * counter-clockwise. Plain floating point; `predicates.hpp`'s `orient2d`
     * is the exact sign.
     */
    static double SignedTwiceArea2D(double U0, double V0, double U1, double V1, double U2,
                                    double V2) {
        return (U1 - U0) * (V2 - V0) - (U2 - U0) * (V1 - V0);
    }

    /**
     * @brief Whether `(u, v)` lies inside the closed polygon `(rPu[i], rPv[i])`
     * by the even-odd rule (a crossing count along `+u`). Several loops of one
     * region (an outer one and its holes) combine by XOR-ing their results.
     * A point on an edge may come out either way.
     */
    static bool PointInPolygon2D(const std::vector<double>& rPu, const std::vector<double>& rPv,
                                 double U, double V) {
        bool in = false;
        const std::size_t n = rPu.size();
        for (std::size_t i = 0, j = n - 1; i < n; j = i++) {
            if ((rPv[i] > V) != (rPv[j] > V) &&
                U < (rPu[j] - rPu[i]) * (V - rPv[i]) / (rPv[j] - rPv[i]) + rPu[i])
                in = !in;
        }
        return in;
    }

    /**
     * @brief The dihedral angle through edge `Edge` of the corners `rP`, in
     * degrees: the one per-edge body of `TetDihedralAngleDeg` and
     * `TetDihedralAnglesDeg` (so the two agree bit for bit).
     */
    MIO_ALWAYS_INLINE static double TetDihedralEdgeDeg(const Vec3 (&rP)[4], std::size_t Edge,
                                                       bool GuardZero) {
        constexpr int edges[6][4] = {{0, 1, 2, 3}, {0, 2, 1, 3}, {0, 3, 1, 2},
                                     {1, 2, 0, 3}, {1, 3, 0, 2}, {2, 3, 0, 1}};
        constexpr double rad_to_deg = 180.0 / MathUtils::kPi;
        const Vec3& a = rP[edges[Edge][0]];
        const Vec3 ab = vec3_sub(rP[edges[Edge][1]], a);
        const Vec3 n1 = vec3_cross(ab, vec3_sub(rP[edges[Edge][2]], a));
        const Vec3 n2 = vec3_cross(ab, vec3_sub(rP[edges[Edge][3]], a));
        const double den = std::sqrt(vec3_norm_sq(n1) * vec3_norm_sq(n2));
        if (GuardZero && !(den > 0.0))
            return 0.0;
        return std::acos(std::clamp(vec3_dot(n1, n2) / den, -1.0, 1.0)) * rad_to_deg;
    }

    /**
     * @brief The dihedral angle of a tetrahedron `(rA, rB, rC, rD)` through
     * one edge, in degrees: entry `Edge` of `TetDihedralAnglesDeg`, bit for
     * bit, without the other five (a caller differentiating a few active
     * angles needs only those).
     */
    static double TetDihedralAngleDeg(const Vec3& rA, const Vec3& rB, const Vec3& rC,
                                      const Vec3& rD, std::size_t Edge, bool GuardZero = true) {
        const Vec3 p[4] = {rA, rB, rC, rD};
        return TetDihedralEdgeDeg(p, Edge, GuardZero);
    }

    /**
     * @brief The six dihedral angles of a tetrahedron `(rA, rB, rC, rD)` in
     * degrees, in the fixed edge order `(0,1), (0,2), (0,3), (1,2), (1,3),
     * (2,3)`. When `GuardZero` is true, a degenerate face pair (`den <= 0`)
     * yields `0.0`.
     */
    static std::array<double, 6> TetDihedralAnglesDeg(const Vec3& rA, const Vec3& rB,
                                                      const Vec3& rC, const Vec3& rD,
                                                      bool GuardZero = true) {
        const Vec3 p[4] = {rA, rB, rC, rD};
        std::array<double, 6> out{};
        for (std::size_t e = 0; e < 6; ++e)
            out[e] = TetDihedralEdgeDeg(p, e, GuardZero);
        return out;
    }

    /**
     * @brief The circumcentre of a tetrahedron, and in @p pRadius2 its squared
     * circumradius. Not finite for a flat one.
     */
    static Vec3 TetCircumcentre(const Vec3& rA, const Vec3& rB, const Vec3& rC, const Vec3& rD,
                                double* pRadius2 = nullptr) {
        const Vec3 b = vec3_sub(rB, rA), c = vec3_sub(rC, rA), d = vec3_sub(rD, rA);
        const Vec3 cd = vec3_cross(c, d), db = vec3_cross(d, b), bc = vec3_cross(b, c);
        const double scale = 0.5 / vec3_dot(b, cd);
        const Vec3 lifted =
            vec3_add(vec3_add(vec3_scale(cd, vec3_dot(b, b)), vec3_scale(db, vec3_dot(c, c))),
                     vec3_scale(bc, vec3_dot(d, d)));
        const Vec3 step = vec3_scale(lifted, scale);
        if (pRadius2 != nullptr)
            *pRadius2 = vec3_dot(step, step);
        return vec3_add(rA, step);
    }

    /**
     * @brief The barycentric weights of @p rP, projected onto the plane of triangle
     * `(rA, rB, rC)`: non-negative, summing to 1, those of a point outside clamped. A
     * triangle without area gives everything to its nearest corner.
     */
    static std::array<double, 3> TriangleWeights(const Vec3& rP, const Vec3& rA, const Vec3& rB,
                                                 const Vec3& rC) {
        const Vec3 n = TriangleNormal(rA, rB, rC);
        std::array<double, 3> out{vec3_dot(n, TriangleNormal(rP, rB, rC)),
                                  vec3_dot(n, TriangleNormal(rA, rP, rC)),
                                  vec3_dot(n, TriangleNormal(rA, rB, rP))};
        for (double& r_w : out)
            r_w = std::max(r_w, 0.0);
        const double sum = out[0] + out[1] + out[2];
        if (sum > 0.0) {
            for (double& r_w : out)
                r_w /= sum;
            return out;
        }
        const std::array<double, 3> far{vec3_norm_sq(vec3_sub(rP, rA)),
                                        vec3_norm_sq(vec3_sub(rP, rB)),
                                        vec3_norm_sq(vec3_sub(rP, rC))};
        out = {0.0, 0.0, 0.0};
        out[static_cast<std::size_t>(std::min_element(far.begin(), far.end()) - far.begin())] = 1.0;
        return out;
    }

    /**
     * @brief Sorted, deduplicated 1-ring vertex neighbours for a triangle
     * patch `rTris` over `NumPts` vertices.
     */
    static std::vector<std::vector<std::size_t>> TriangleVertexRings(
        const std::vector<std::array<std::size_t, 3>>& rTris, std::size_t NumPts) {
        std::vector<std::vector<std::size_t>> nb(NumPts);
        for (const auto& t : rTris) {
            for (int k = 0; k < 3; ++k) {
                nb[t[static_cast<std::size_t>(k)]].push_back(
                    t[static_cast<std::size_t>((k + 1) % 3)]);
                nb[t[static_cast<std::size_t>((k + 1) % 3)]].push_back(
                    t[static_cast<std::size_t>(k)]);
            }
        }
        for (auto& v : nb) {
            std::sort(v.begin(), v.end());
            v.erase(std::unique(v.begin(), v.end()), v.end());
        }
        return nb;
    }

    ///@}
};

}  // namespace meshioplusplus::detail
