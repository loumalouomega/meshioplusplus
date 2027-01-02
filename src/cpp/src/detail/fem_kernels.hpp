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
 * @file detail/fem_kernels.hpp
 * @brief Shared per-element kernels: the formulas several operations used to
 * carry private copies of (doc/geometry_kernels.md).
 *
 * Everything here is a plain inline function or a `constexpr` table over
 * `detail::Vec3` corners already gathered through the uniform mesh API, so it
 * works under every mesh backend and costs nothing over an inline copy. The
 * header is private (not installed), so a change here is not an ABI event.
 * Kernels over a whole mesh live beside it (`cell_centroids.hpp`).
 *
 * Each kernel keeps the exact arithmetic of the copies it replaced: the
 * operations' outputs are pinned bit for bit by the determinism digests
 * (doc/benchmarks.md, "Determinism check"). A copy whose arithmetic differs
 * (another determinant expansion, another degenerate-corner value) is not
 * folded in here until its own output is proven unchanged.
 */

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"

#include "always_inline.hpp"

namespace meshioplusplus::detail {

/**
 * @brief Six times the signed volume of the tetrahedron (A, B, C, D): the
 * triple product of its three edges out of A. Positive when D lies on the side
 * of (A, B, C) its right-hand normal points to (meshio's order).
 */
MIO_ALWAYS_INLINE double tet_volume6_inlined(const Vec3& rA, const Vec3& rB, const Vec3& rC,
                                             const Vec3& rD) {
    return triple_product(vec3_sub(rB, rA), vec3_sub(rC, rA), vec3_sub(rD, rA));
}

/// The same, inlined where the compiler sees fit: the one to call but in the
/// innermost loop of a file whose other calls would keep it out of line.
inline double tet_volume6(const Vec3& rA, const Vec3& rB, const Vec3& rC, const Vec3& rD) {
    return tet_volume6_inlined(rA, rB, rC, rD);
}

/** @brief The signed volume of the tetrahedron (A, B, C, D), `tet_volume6 / 6`. */
inline double tet_volume(const Vec3& rA, const Vec3& rB, const Vec3& rC, const Vec3& rD) {
    return tet_volume6(rA, rB, rC, rD) / 6.0;
}

/**
 * @brief The determinant of the three edge vectors at a corner, each scaled to
 * unit length first: the per-corner factor of the scaled Jacobian (Verdict's
 * definition, as `quality` reports it).
 * @return NaN when an edge is shorter than @p Eps.
 */
inline double det_unit3(const Vec3& rA, const Vec3& rB, const Vec3& rC, double Eps) {
    const double na = vec3_norm(rA);
    const double nb = vec3_norm(rB);
    const double nc = vec3_norm(rC);
    if (na < Eps || nb < Eps || nc < Eps)
        return std::numeric_limits<double>::quiet_NaN();
    return det3(vec3_scale(rA, 1.0 / na), vec3_scale(rB, 1.0 / nb), vec3_scale(rC, 1.0 / nc));
}

/**
 * @brief The corner's scaled Jacobian as a ratio, `det(a, b, c) / (|a||b||c|)`
 * (the determinant is not normalised edge by edge, unlike `det_unit3`).
 * @return @p Degenerate when an edge has zero (or NaN) length.
 */
inline double corner_jacobian_ratio(const Vec3& rA, const Vec3& rB, const Vec3& rC,
                                    double Degenerate) {
    const double l = vec3_norm(rA) * vec3_norm(rB) * vec3_norm(rC);
    if (!(l > 0.0))
        return Degenerate;
    return triple_product(rA, rB, rC) / l;
}

/**
 * @brief Each corner of a linear hexahedron (VTK/meshio order) and its three
 * edge neighbours, right-handed for a well-oriented cell: the corner frames of
 * the scaled Jacobian (Knupp's hexahedron corners).
 */
inline constexpr int kHexCornerEdges[8][3] = {{1, 3, 4}, {2, 0, 5}, {3, 1, 6}, {0, 2, 7},
                                              {7, 5, 0}, {4, 6, 1}, {5, 7, 2}, {6, 4, 3}};

/**
 * @brief Outward-wound triangular faces of a positively-oriented linear
 * tetrahedron (meshio/VTK order), matching `detail::cell_faces(CellType::Tetra)`
 * as a compile-time constant for hot inner loops.
 */
inline constexpr int kTetOutwardFaces[4][3] = {{0, 1, 3}, {1, 2, 3}, {2, 0, 3}, {0, 2, 1}};

/**
 * @brief Each corner of a linear wedge (meshio order) and its three edge
 * neighbours, in the order the wedge's scaled Jacobian reads them.
 */
inline constexpr int kWedgeCornerEdges[6][3] = {{1, 2, 3}, {2, 0, 4}, {0, 1, 5},
                                                {5, 4, 0}, {3, 5, 1}, {4, 3, 2}};

/**
 * @brief The six edges of a tetrahedron in lexicographic corner order,
 * `01 02 03 12 13 23`, the order the marching, volume-decimation and flip
 * kernels walk them in. It is not `cell_refine_edges(Tetra)` (VTK's
 * `tetra10` order, `01 12 02 03 13 23`), which the tie-breaks of those kernels
 * must not see.
 */
inline constexpr int kTetEdgesLexicographic[6][2] = {{0, 1}, {0, 2}, {0, 3},
                                                     {1, 2}, {1, 3}, {2, 3}};

/// Degrees per radian, as `optimize_volume` has always spelled it.
inline constexpr double kTetRadToDeg = 57.295779513082320876798;

/**
 * @brief The edges of a tetrahedron in dihedral order with their opposite
 * corners: the angle through the edge (i, j) is the one between the normals
 * of the faces (i, j, k) and (i, j, l), for the row `{i, j, k, l}`.
 */
inline constexpr int kTetDihedralEdges[6][4] = {{0, 1, 2, 3}, {0, 2, 1, 3}, {0, 3, 1, 2},
                                                {1, 2, 0, 3}, {1, 3, 0, 2}, {2, 3, 0, 1}};

/// The cosine gap below which `tet_min_dihedral` skips an `acos` (see there).
inline constexpr double kTetAcosSkip = 1e-12;

/// `tet_dihedral_cosine`'s mark of a degenerate face pair: above any cosine.
inline constexpr double kTetDihedralDegenerate = 2.0;

/**
 * @brief The clamped cosine of the dihedral angle of the corners `rP` through
 * edge `Edge` of `kTetDihedralEdges`, or `kTetDihedralDegenerate` (above 1,
 * which no clamped cosine is) when the edge's two face normals have no length
 * (a degenerate face pair; non-finite coordinates give NaN instead, as they
 * always did).
 *
 * The arithmetic of `tet_min_dihedral` and of
 * `GeometryUtils::TetDihedralAnglesDeg`, edge for edge, so
 * `std::acos(c) * kTetRadToDeg` of an entry is bit for bit the angle they
 * report. A caller comparing angles can compare these cosines and take the
 * `acos` only of the ones that can decide (roadmap 5.29).
 */
MIO_ALWAYS_INLINE double tet_dihedral_cosine(const Vec3 (&rP)[4], std::size_t Edge) {
    const auto& e = kTetDihedralEdges[Edge];
    const Vec3& a = rP[e[0]];
    const Vec3 ab = vec3_sub(rP[e[1]], a);
    const Vec3 n1 = vec3_cross(ab, vec3_sub(rP[e[2]], a));
    const Vec3 n2 = vec3_cross(ab, vec3_sub(rP[e[3]], a));
    const double den = std::sqrt(vec3_dot(n1, n1) * vec3_dot(n2, n2));
    if (!(den > 0.0))
        return kTetDihedralDegenerate;
    return std::clamp(vec3_dot(n1, n2) / den, -1.0, 1.0);
}

/// All six of `tet_dihedral_cosine`; false when any edge is degenerate.
inline bool tet_dihedral_cosines(const Vec3& rA, const Vec3& rB, const Vec3& rC, const Vec3& rD,
                                 double (&rCos)[6]) {
    const Vec3 p[4] = {rA, rB, rC, rD};
    bool ok = true;
    for (std::size_t k = 0; k < 6; ++k) {
        rCos[k] = tet_dihedral_cosine(p, k);
        ok = ok && !(rCos[k] > 1.0);
    }
    return ok;
}

/**
 * @brief The dihedral angles of a tetrahedron without a square root, from the
 * facet across one corner (the apex) that is kept while the apex moves: near
 * enough to tell which of them can matter, for a caller that then asks
 * `tet_dihedral_cosine` for those alone.
 */
struct TetApexDihedrals {
    /// How far an entry of `Squares` can be from the signed square of the cosine
    /// that `tet_dihedral_cosine` rounds to, and more: a facet at least `kThin`
    /// of its longest side wide has, from any of its corners, a normal that
    /// rounding turns or stretches by some 1e-11 at most.
    static constexpr double kOff = 1e-9;
    static constexpr double kThin = 1e-4;

    std::array<Vec3, 3> mP{};  // the facet's corners, in the tetrahedron's order
    Vec3 mNormal{};
    double mInverse = 0.0;    // of the normal's squared length; 0: too thin
    double mL01, mL12, mL20;  // the squared lengths of its sides
    double mSign;             // of the volume over the normal's side
    /// The entries of `kTetDihedralEdges` of the edges from the apex to the
    /// three corners, then of (0, 1), (1, 2) and (2, 0).
    std::array<std::uint8_t, 6> mEdge{};

    /// `Apex` is the corner of the tetrahedron that @p rP leaves out.
    MIO_ALWAYS_INLINE TetApexDihedrals(const std::array<Vec3, 3>& rP, std::size_t Apex)
        : mP(rP), mSign(Apex % 2 == 0 ? 1.0 : -1.0) {
        const Vec3 u = vec3_sub(mP[1], mP[0]), w = vec3_sub(mP[2], mP[0]);
        mL01 = vec3_dot(u, u);
        mL20 = vec3_dot(w, w);
        mL12 = vec3_norm_sq(vec3_sub(mP[2], mP[1]));
        mNormal = vec3_cross(u, w);
        const double nn = vec3_dot(mNormal, mNormal);
        if (Wide(nn, mL01, mL12, mL20))
            mInverse = 1.0 / nn;
        constexpr std::uint8_t of[4][6] = {
            {0, 1, 2, 3, 5, 4}, {0, 3, 4, 1, 5, 2}, {1, 3, 5, 0, 4, 2}, {2, 4, 5, 0, 3, 1}};
        for (std::size_t k = 0; k < 6; ++k)
            mEdge[k] = of[Apex][k];
    }

    /// Whether `tet_volume6`, for the apex at @p rX, is surely above @p Least; false
    /// tells nothing.
    MIO_ALWAYS_INLINE bool VolumeAbove(const Vec3& rX, double Least) const {
        const Vec3 a = vec3_sub(mP[0], rX);
        const double v = mSign * vec3_dot(mNormal, a) - Least;
        // Every length of the tetrahedron is at most `|a|` and the facet's longest side
        // together, and rounding moves either volume by some 1e-15 of that cubed.
        const double reach = vec3_dot(a, a) + std::max(std::max(mL01, mL12), mL20);
        return v > 0.0 && v * v > 1e-24 * reach * reach * reach;
    }

    /// Whether a facet of squared normal @p N2 and squared sides is wide enough.
    static MIO_ALWAYS_INLINE bool Wide(double N2, double A2, double B2, double C2) {
        const double most = std::max(std::max(A2, B2), C2);
        return N2 > kThin * kThin * most * most && N2 > 1e-100 && N2 < 1e100;
    }

    /// The squares of the cosines, with their signs, in the order of
    /// `kTetDihedralEdges`, for the apex at @p rX; false (and nothing in
    /// @p pOut) when a facet is too thin to vouch for them.
    MIO_ALWAYS_INLINE bool Squares(const Vec3& rX, double* pOut) const {
        const Vec3 a = vec3_sub(mP[0], rX), b = vec3_sub(mP[1], rX), c = vec3_sub(mP[2], rX);
        const Vec3 ab = vec3_cross(a, b), bc = vec3_cross(b, c), ca = vec3_cross(c, a);
        const double la = vec3_dot(a, a), lb = vec3_dot(b, b), lc = vec3_dot(c, c);
        const double nab = vec3_dot(ab, ab), nbc = vec3_dot(bc, bc), nca = vec3_dot(ca, ca);
        if (!(mInverse > 0.0 && Wide(nab, la, lb, mL01) && Wide(nbc, lb, lc, mL12) &&
              Wide(nca, lc, la, mL20)))
            return false;
        const double iab = 1.0 / nab, ibc = 1.0 / nbc, ica = 1.0 / nca;
        const double d0 = -vec3_dot(ab, ca), d1 = -vec3_dot(ab, bc), d2 = -vec3_dot(bc, ca),
                     d3 = vec3_dot(ab, mNormal), d4 = vec3_dot(bc, mNormal),
                     d5 = vec3_dot(ca, mNormal);
        pOut[mEdge[0]] = d0 * std::fabs(d0) * (iab * ica);
        pOut[mEdge[1]] = d1 * std::fabs(d1) * (iab * ibc);
        pOut[mEdge[2]] = d2 * std::fabs(d2) * (ibc * ica);
        pOut[mEdge[3]] = d3 * std::fabs(d3) * (iab * mInverse);
        pOut[mEdge[4]] = d4 * std::fabs(d4) * (ibc * mInverse);
        pOut[mEdge[5]] = d5 * std::fabs(d5) * (ica * mInverse);
        return true;
    }
};

/// The largest of six, with no branch on which it is.
MIO_ALWAYS_INLINE double tet_largest(const double (&rX)[6]) {
    return std::max(std::max(std::max(rX[0], rX[1]), std::max(rX[2], rX[3])),
                    std::max(rX[4], rX[5]));
}

/// `tet_min_dihedral` once `TetApexDihedrals` gave @p rSquares, @p Most the largest.
MIO_ALWAYS_INLINE double tet_min_dihedral_of(const Vec3& rA, const Vec3& rB, const Vec3& rC,
                                             const Vec3& rD, const double (&rSquares)[6],
                                             double Most) {
    const Vec3 p[4] = {rA, rB, rC, rD};
    double least = 180.0;
    for (std::size_t k = 0; k < 6; ++k)
        if (rSquares[k] > Most - 4.0 * TetApexDihedrals::kOff)
            least = std::min(least, std::acos(tet_dihedral_cosine(p, k)) * kTetRadToDeg);
    return least;
}

/**
 * @brief The least dihedral angle of the tetrahedron (A, B, C, D), in degrees,
 * whatever its orientation; 0 for a degenerate one.
 *
 * The angle through each edge is the one between the normals of the two faces
 * through it. A cosine more than 1e-12 below the largest one
 * cannot give the least angle (acos is decreasing with slope at least 1 and
 * accurate to an ulp or so), so its acos is skipped: the result is bit for bit
 * what evaluating all six gives (roadmap 5.5.2). Moved verbatim from
 * `optimize_volume`, whose digests pin it; the cosines are
 * `tet_dihedral_cosines`'. `TetApexDihedrals` tells which of them can be within
 * that gap of the largest, which is over 0.3 in any tetrahedron, and only those
 * are taken; a tetrahedron with too thin a facet has all six taken.
 */
inline double tet_min_dihedral(const Vec3& rA, const Vec3& rB, const Vec3& rC, const Vec3& rD) {
    double cs[6];
    if (TetApexDihedrals({rB, rC, rD}, 0).Squares(rA, cs))
        return tet_min_dihedral_of(rA, rB, rC, rD, cs, tet_largest(cs));
    if (!tet_dihedral_cosines(rA, rB, rC, rD, cs))
        return 0.0;
    double least = 180.0;
    // The largest cosine first, so that mostly one acos is evaluated.
    double c_most = -2.0;
    for (const double c : cs)
        if (c > c_most)
            c_most = c;
    for (const double c : cs)
        if (c > c_most - kTetAcosSkip)
            least = std::min(least, std::acos(c) * kTetRadToDeg);
    return least;
}

/**
 * @brief The dihedral angle of the tetrahedron @p rP at the edge of its corners @p A and
 * @p B, in radians, and in @p rGradient how it changes with each corner.
 *
 * With `e` the edge and `n_c`, `n_d` the cross products of `e` with the ways to the other
 * two corners, the angle changes by `|e| n / |n|^2` with such a corner, away from the
 * other. What it changes by with the edge's ends follows from that: moving or turning
 * the whole changes nothing. A flat tetrahedron is as good as any, one with a corner on
 * the edge has no such angle.
 */
inline double tet_dihedral_gradient(const std::array<Vec3, 4>& rP, std::size_t A, std::size_t B,
                                    std::array<Vec3, 4>& rGradient) {
    std::size_t c = 0;
    while (c == A || c == B)
        ++c;
    const std::size_t d = 6 - A - B - c;
    const Vec3 e = vec3_sub(rP[B], rP[A]), to_c = vec3_sub(rP[c], rP[A]),
               to_d = vec3_sub(rP[d], rP[A]);
    const Vec3 n_c = vec3_cross(e, to_c), n_d = vec3_cross(e, to_d), turn = vec3_cross(n_c, n_d);
    const double square = vec3_dot(e, e), length = std::sqrt(square);
    const double way = vec3_dot(turn, e) < 0.0 ? -length : length;
    rGradient[c] = vec3_scale(n_c, -way / vec3_dot(n_c, n_c));
    rGradient[d] = vec3_scale(n_d, way / vec3_dot(n_d, n_d));
    rGradient[B] = vec3_scale(vec3_add(vec3_scale(rGradient[c], vec3_dot(to_c, e)),
                                       vec3_scale(rGradient[d], vec3_dot(to_d, e))),
                              -1.0 / square);
    rGradient[A] = vec3_scale(vec3_add(rGradient[B], vec3_add(rGradient[c], rGradient[d])), -1.0);
    return std::atan2(std::sqrt(vec3_dot(turn, turn)), vec3_dot(n_c, n_d));
}

/**
 * @brief An angle, in degrees, that `tet_min_dihedral` of many tetrahedra is
 * compared with: which side of it one lies on is mostly told by the squares of
 * its cosines, with no square root nor arc cosine.
 */
class TetDihedralBar {
public:
    /// `Deg` in [0, 90]; with another one nothing is told ahead.
    explicit TetDihedralBar(double Deg) : mDeg(Deg) {
        if (Deg >= 0.0 && Deg <= 90.0) {
            const double c = std::cos(Deg / kTetRadToDeg);
            mAbove = c * c - kMargin;
            mBelow = c * c + kMargin;
        }
    }

    /// Whether the tetrahedron's least angle is at least the bar.
    bool Reached(const Vec3& rA, const Vec3& rB, const Vec3& rC, const Vec3& rD) const {
        double cs[6];
        if (!TetApexDihedrals({rB, rC, rD}, 0).Squares(rA, cs))
            return tet_min_dihedral(rA, rB, rC, rD) >= mDeg;
        const double most = tet_largest(cs);
        return most < mAbove ||
               (!(most > mBelow) && tet_min_dihedral_of(rA, rB, rC, rD, cs, most) >= mDeg);
    }

    /// Whether the tetrahedron's least angle is above the bar.
    bool Passed(const Vec3& rA, const Vec3& rB, const Vec3& rC, const Vec3& rD) const {
        double cs[6];
        if (!TetApexDihedrals({rB, rC, rD}, 0).Squares(rA, cs))
            return tet_min_dihedral(rA, rB, rC, rD) > mDeg;
        const double most = tet_largest(cs);
        return most < mAbove ||
               (!(most > mBelow) && tet_min_dihedral_of(rA, rB, rC, rD, cs, most) > mDeg);
    }

    /// `tet_min_dihedral` when that is above the bar, else a number that is not.
    double Over(const Vec3& rA, const Vec3& rB, const Vec3& rC, const Vec3& rD) const {
        double cs[6];
        if (!TetApexDihedrals({rB, rC, rD}, 0).Squares(rA, cs))
            return tet_min_dihedral(rA, rB, rC, rD);
        const double most = tet_largest(cs);
        return most > mBelow ? mDeg : tet_min_dihedral_of(rA, rB, rC, rD, cs, most);
    }

private:
    // Far over what `Squares` is off by, and far under any difference that matters.
    static constexpr double kMargin = 1e-8;

    double mDeg;
    double mAbove = -std::numeric_limits<double>::infinity();
    double mBelow = std::numeric_limits<double>::infinity();
};

/**
 * @brief The least and the largest dihedral angle of (A, B, C, D), in degrees,
 * from all six; both 0 for a degenerate tetrahedron.
 */
inline void tet_dihedral_range(const Vec3& rA, const Vec3& rB, const Vec3& rC, const Vec3& rD,
                               double& rMin, double& rMax) {
    const Vec3 p[4] = {rA, rB, rC, rD};
    constexpr int kEdge[6][4] = {{0, 1, 2, 3}, {0, 2, 1, 3}, {0, 3, 1, 2},
                                 {1, 2, 0, 3}, {1, 3, 0, 2}, {2, 3, 0, 1}};
    rMin = 180.0;
    rMax = 0.0;
    for (const auto& e : kEdge) {
        const Vec3& a = p[e[0]];
        const Vec3 ab = vec3_sub(p[e[1]], a);
        const Vec3 n1 = vec3_cross(ab, vec3_sub(p[e[2]], a));
        const Vec3 n2 = vec3_cross(ab, vec3_sub(p[e[3]], a));
        const double den = std::sqrt(vec3_dot(n1, n1) * vec3_dot(n2, n2));
        if (!(den > 0.0)) {
            rMin = rMax = 0.0;
            return;
        }
        const double angle =
            std::acos(std::clamp(vec3_dot(n1, n2) / den, -1.0, 1.0)) * kTetRadToDeg;
        rMin = std::min(rMin, angle);
        rMax = std::max(rMax, angle);
    }
}

/**
 * @brief The mean ratio `12 (3 V)^(2/3) / sum(l^2)` of (A, B, C, D): 1 for the
 * regular tetrahedron, falling to 0 as it flattens; 0 when the signed volume is
 * not positive. Liu and Joe's measure, the reciprocal of the conformal AMIPS
 * energy (`tet_amips`).
 */
inline double tet_mean_ratio(const Vec3& rA, const Vec3& rB, const Vec3& rC, const Vec3& rD) {
    const double v = tet_volume6(rA, rB, rC, rD) / 6.0;
    if (!(v > 0.0))
        return 0.0;
    const double l2 = vec3_norm_sq(vec3_sub(rB, rA)) + vec3_norm_sq(vec3_sub(rC, rA)) +
                      vec3_norm_sq(vec3_sub(rD, rA)) + vec3_norm_sq(vec3_sub(rC, rB)) +
                      vec3_norm_sq(vec3_sub(rD, rB)) + vec3_norm_sq(vec3_sub(rD, rC));
    if (!(l2 > 0.0))
        return 0.0;
    return 12.0 * std::cbrt(9.0 * v * v) / l2;
}

/**
 * @brief The conformal AMIPS energy of (A, B, C, D) against the regular
 * tetrahedron, `tr(J^T J) / (3 det(J)^(2/3))`: 1 for the regular tetrahedron,
 * growing without bound as it flattens, +infinity when the signed volume is
 * not positive. Equal to `1 / tet_mean_ratio` (Hu et al., "Fast Tetrahedral
 * Meshing in the Wild", 2020, use it as their quality).
 */
inline double tet_amips(const Vec3& rA, const Vec3& rB, const Vec3& rC, const Vec3& rD) {
    const double q = tet_mean_ratio(rA, rB, rC, rD);
    return q > 0.0 ? 1.0 / q : std::numeric_limits<double>::infinity();
}

/**
 * @brief P1 barycentric shape-function gradients and unsigned volume of the
 * tetrahedron `(p[0], p[1], p[2], p[3])` (roadmap 3.4.4 / 15.2.1).
 *
 * Each gradient `rGrad[i]` is constant on the cell and satisfies
 * `rGrad[i] . (p[j] - p[k]) = delta_{ij} - delta_{ik}`. Returns false when
 * the tetrahedron is degenerate (`|6V| <= 1e-30`).
 */
inline bool tet_p1_gradients(const Vec3 p[4], Vec3 pGrad[4], double& rVolume) {
    const double vol6 = tet_volume6(p[0], p[1], p[2], p[3]);
    const double abs_vol6 = std::abs(vol6);
    if (!(abs_vol6 > 1e-30)) {
        rVolume = 0.0;
        for (int i = 0; i < 4; ++i)
            pGrad[i] = {0.0, 0.0, 0.0};
        return false;
    }
    rVolume = abs_vol6 / 6.0;
    const double inv_vol6 = 1.0 / vol6;
    // Opposite face (j, k, l) oriented so that (p_k - p_j) x (p_l - p_j) points
    // inward toward p_i when vol6 > 0: grad phi_i = ((p_k - p_j) x (p_l - p_j)) / vol6.
    // Check: for p0=(0,0,0), p1=(1,0,0), p2=(0,1,0), p3=(0,0,1), vol6 = +1:
    //   grad phi_0 = (p2-p1) x (p3-p1) ... let's verify:
    //   (p3-p1) x (p2-p1) = (-1,0,1) x (-1,1,0) = (-1, -1, -1) -> dot(p0-p1) = +1.
    //   (p2-p0) x (p3-p0) = (0,1,0) x (0,0,1) = (1, 0, 0) -> grad phi_1.
    //   (p3-p0) x (p1-p0) = (0,0,1) x (1,0,0) = (0, 1, 0) -> grad phi_2.
    //   (p1-p0) x (p2-p0) = (1,0,0) x (0,1,0) = (0, 0, 1) -> grad phi_3.
    const Vec3 e1 = vec3_sub(p[1], p[0]);
    const Vec3 e2 = vec3_sub(p[2], p[0]);
    const Vec3 e3 = vec3_sub(p[3], p[0]);
    pGrad[1] = vec3_scale(vec3_cross(e2, e3), inv_vol6);
    pGrad[2] = vec3_scale(vec3_cross(e3, e1), inv_vol6);
    pGrad[3] = vec3_scale(vec3_cross(e1, e2), inv_vol6);
    pGrad[0] = {-(pGrad[1][0] + pGrad[2][0] + pGrad[3][0]),
                -(pGrad[1][1] + pGrad[2][1] + pGrad[3][1]),
                -(pGrad[1][2] + pGrad[2][2] + pGrad[3][2])};
    return true;
}

/**
 * @brief Local 4x4 P1 stiffness matrix `K_{ij} = |V| (grad phi_i . grad phi_j)`
 * for a tetrahedron, symmetric positive semi-definite with row sums zero.
 */
inline void tet_p1_stiffness(const Vec3 pGrad[4], double Volume, double pK[4][4]) {
    for (int i = 0; i < 4; ++i) {
        for (int j = i; j < 4; ++j) {
            const double val = Volume * vec3_dot(pGrad[i], pGrad[j]);
            pK[i][j] = val;
            pK[j][i] = val;
        }
    }
}

/**
 * @brief The unscaled P1 stiffness `K = B G^-1 B^T` of a simplex of dimension
 * `D` (1, 2 or 3: a segment, triangle or tetrahedron) in `R^Ambient`
 * (`Ambient <= 3`), from the edge Gram matrix `G = E E^T`, `E_k = x_k - x_0`:
 * the local stiffness is `|c| K`, `|c|` the measure the caller scales by. The
 * closed forms are written out per dimension so the operation order is fixed;
 * `D` is a template parameter so each dimension compiles to straight-line code.
 * @param pE the `D` edge vectors, row `k` at `pE[3 k .. 3 k + Ambient)`
 * @param rDet receives `det G` (`G` itself for a segment)
 * @param pK receives `(D + 1) x (D + 1)` entries, row-major; corner 0's row
 * and column are minus the sums of the others, `K[0][0]` the negated sum of
 * the first column
 * @return false (with `pK` unspecified) when `det G` is not finite and
 * positive, a degenerate simplex; the caller decides what that means
 */
template <int D>
MIO_ALWAYS_INLINE bool simplex_p1_stiffness(const double* pE, std::size_t Ambient, double& rDet,
                                            double* pK) {
    static_assert(D >= 1 && D <= 3, "a segment, a triangle or a tetrahedron");
    constexpr auto dim_size = static_cast<std::size_t>(D);
    double g[dim_size][dim_size];
    for (int i = 0; i < D; ++i)
        for (int j = 0; j < D; ++j) {
            double s = 0.0;
            for (std::size_t a = 0; a < Ambient; ++a)
                s += pE[static_cast<std::size_t>(3 * i) + a] *
                     pE[static_cast<std::size_t>(3 * j) + a];
            g[i][j] = s;
        }
    double inv[dim_size][dim_size];
    double det = 0.0;
    if constexpr (D == 1) {
        det = g[0][0];
        if (!(std::isfinite(det) && det > 0.0))
            return false;
        inv[0][0] = 1.0 / det;
    } else if constexpr (D == 2) {
        det = g[0][0] * g[1][1] - g[0][1] * g[1][0];
        if (!(std::isfinite(det) && det > 0.0))
            return false;
        inv[0][0] = g[1][1] / det;
        inv[0][1] = -g[0][1] / det;
        inv[1][0] = -g[1][0] / det;
        inv[1][1] = g[0][0] / det;
    } else {
        const double c00 = g[1][1] * g[2][2] - g[1][2] * g[2][1];
        const double c01 = -(g[1][0] * g[2][2] - g[1][2] * g[2][0]);
        const double c02 = g[1][0] * g[2][1] - g[1][1] * g[2][0];
        det = g[0][0] * c00 + g[0][1] * c01 + g[0][2] * c02;
        if (!(std::isfinite(det) && det > 0.0))
            return false;
        const double c10 = -(g[0][1] * g[2][2] - g[0][2] * g[2][1]);
        const double c11 = g[0][0] * g[2][2] - g[0][2] * g[2][0];
        const double c12 = -(g[0][0] * g[2][1] - g[0][1] * g[2][0]);
        const double c20 = g[0][1] * g[1][2] - g[0][2] * g[1][1];
        const double c21 = -(g[0][0] * g[1][2] - g[0][2] * g[1][0]);
        const double c22 = g[0][0] * g[1][1] - g[0][1] * g[1][0];
        // inverse = adjugate / det; adjugate = transpose of cofactors.
        inv[0][0] = c00 / det;
        inv[0][1] = c10 / det;
        inv[0][2] = c20 / det;
        inv[1][0] = c01 / det;
        inv[1][1] = c11 / det;
        inv[1][2] = c21 / det;
        inv[2][0] = c02 / det;
        inv[2][1] = c12 / det;
        inv[2][2] = c22 / det;
    }
    rDet = det;
    // B = [-1^T ; I_D]: local index 0 is the base corner, its row minus the sum of the others.
    constexpr int nv = D + 1;
    for (int a = 0; a < D; ++a)
        for (int b = 0; b < D; ++b)
            pK[(a + 1) * nv + (b + 1)] = inv[a][b];
    double s00 = 0.0;
    for (int a = 1; a <= D; ++a) {
        double s = 0.0;
        for (int b = 1; b <= D; ++b)
            s += pK[a * nv + b];
        pK[static_cast<std::ptrdiff_t>(a) * nv] = pK[a] = -s;
        s00 += s;
    }
    pK[0] = s00;
    return true;
}

/**
 * @brief Local 4x4 P1 consistent mass matrix `M_{ij} = |V| (1 + delta_{ij}) / 20`.
 */
inline void tet_p1_mass_consistent(double Volume, double pM[4][4]) {
    const double off = Volume / 20.0;
    const double diag = Volume / 10.0;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            pM[i][j] = (i == j) ? diag : off;
}

}  // namespace meshioplusplus::detail
