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
 * @file detail/math_utils.hpp
 * @brief `MathUtils`: the small vector and 3x3 algebra that operations used to
 * write out by hand (doc/geometry_kernels.md, roadmap §7).
 *
 * A Kratos-style utility class (`Kratos::MathUtils`): static inline members, no
 * state, called as `MathUtils::Cross(a, b)` in place of the copied block. The
 * `Vec3` members forward to `detail/geometry.hpp`'s `vec3_*` kernels; the
 * `const double*` overloads compute the same expressions in the same order, for
 * call sites that hold flat coordinate buffers.
 *
 * Every member keeps the exact floating-point arithmetic of the copies it
 * replaced, so a call site that switches to it produces the same bits (the core
 * builds with `-ffp-contract=off`, so an inlined expression rounds as the
 * hand-written one did). A copy whose arithmetic differs (a reciprocal where
 * this divides, another guard, another determinant expansion) is not folded in.
 *
 * A **core-private** header (not installed), so it adds nothing to the API or
 * the ABI.
 */

// System includes
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"
#include "always_inline.hpp"

namespace meshioplusplus::detail {

/// Static vector and small-matrix helpers over `Vec3` and flat `double` triples.
struct MathUtils {
    /// pi, as the copies spelled it (`3.14159265358979323846`).
    static constexpr double kPi = std::numbers::pi;

    ///@name Vectors
    ///@{

    /// `a - b`.
    static Vec3 Sub(const Vec3& rA, const Vec3& rB) { return vec3_sub(rA, rB); }

    /// `a - b` of two flat triples.
    static Vec3 Sub(const double* pA, const double* pB) {
        return {pA[0] - pB[0], pA[1] - pB[1], pA[2] - pB[2]};
    }

    /// `a + b`.
    static Vec3 Add(const Vec3& rA, const Vec3& rB) { return vec3_add(rA, rB); }

    /// `s * a`.
    static Vec3 Scale(const Vec3& rA, double S) { return vec3_scale(rA, S); }

    /// `a . b`, summed left to right.
    static double Dot(const Vec3& rA, const Vec3& rB) { return vec3_dot(rA, rB); }

    /// `a . b` of two flat triples, summed left to right.
    static double Dot(const double* pA, const double* pB) {
        return pA[0] * pB[0] + pA[1] * pB[1] + pA[2] * pB[2];
    }

    /// `a . b` of a flat triple and a `Vec3`, summed left to right.
    static double Dot(const double* pA, const Vec3& rB) {
        return pA[0] * rB[0] + pA[1] * rB[1] + pA[2] * rB[2];
    }

    /// `a x b`.
    static Vec3 Cross(const Vec3& rA, const Vec3& rB) { return vec3_cross(rA, rB); }

    /// `a x b` of two flat triples.
    static Vec3 Cross(const double* pA, const double* pB) {
        return {pA[1] * pB[2] - pA[2] * pB[1], pA[2] * pB[0] - pA[0] * pB[2],
                pA[0] * pB[1] - pA[1] * pB[0]};
    }

    /// `a x b` of two flat triples, written to `pOut` (which must not alias them).
    static void Cross(const double* pA, const double* pB, double* pOut) {
        pOut[0] = pA[1] * pB[2] - pA[2] * pB[1];
        pOut[1] = pA[2] * pB[0] - pA[0] * pB[2];
        pOut[2] = pA[0] * pB[1] - pA[1] * pB[0];
    }

    /// `|a|^2`.
    static double NormSq(const Vec3& rA) { return vec3_norm_sq(rA); }

    /// `|a|`.
    static double Norm(const Vec3& rA) { return vec3_norm(rA); }

    /// `|a - b|`.
    static double Distance(const Vec3& rA, const Vec3& rB) { return vec3_norm(vec3_sub(rA, rB)); }

    /// `|a - b|` of two flat triples.
    static double Distance(const double* pA, const double* pB) { return vec3_norm(Sub(pA, pB)); }

    /**
     * @brief `a / |a|`, each component divided by the length, or the zero
     * vector when `!(|a| > 0)` (a zero or NaN length).
     *
     * The division form, which `vec3_normalize`'s multiplication by the
     * reciprocal does not match bit for bit; it is the form `quad_layout`,
     * `feature_fit`, `cross_field`, `boundary_layer` and the external mesher's
     * STL normals used.
     */
    static Vec3 UnitByDivision(const Vec3& rA) {
        const double l = vec3_norm(rA);
        if (!(l > 0.0))
            return {0.0, 0.0, 0.0};
        return {rA[0] / l, rA[1] / l, rA[2] / l};
    }

    /**
     * @brief The angle between `a` and `b` in degrees, `atan2(|a x b|, a . b)`:
     * well conditioned near 0 and 180 degrees, where `acos` of the normalised
     * dot product is not.
     */
    static double AngleDeg(const Vec3& rA, const Vec3& rB) {
        return std::atan2(vec3_norm(vec3_cross(rA, rB)), vec3_dot(rA, rB)) * (180.0 / kPi);
    }

    ///@}
    ///@name Small matrices
    ///@{

    /**
     * @brief Solves the symmetric 3x3 system `M x = b` in closed cofactor
     * (adjugate) form.
     *
     * `M` is given by its upper triangle. The system counts as singular unless
     * `|det M| > 1e-12 * s^3`, `s` the largest magnitude of the six entries
     * (written `s * s * s`: `std::pow` rounds differently). On success writes
     * `x` to `pOut` and returns `true`; otherwise leaves `pOut` alone and
     * returns `false`. `decimate`'s optimal placement and `gradient`'s least
     * squares share it; the arithmetic is theirs, operation for operation.
     */
    static bool SolveSymmetric3(double M00, double M01, double M02, double M11, double M12,
                                double M22, const double* pB, double* pOut) {
        const double c00 = M11 * M22 - M12 * M12;
        const double c01 = M02 * M12 - M01 * M22;
        const double c02 = M01 * M12 - M02 * M11;
        const double det = M00 * c00 + M01 * c01 + M02 * c02;
        double scale = std::abs(M00);
        scale = std::max(scale, std::abs(M01));
        scale = std::max(scale, std::abs(M02));
        scale = std::max(scale, std::abs(M11));
        scale = std::max(scale, std::abs(M12));
        scale = std::max(scale, std::abs(M22));
        if (!(std::abs(det) > 1e-12 * (scale * scale * scale)))
            return false;
        const double c11 = M00 * M22 - M02 * M02;
        const double c12 = M01 * M02 - M00 * M12;
        const double c22 = M00 * M11 - M01 * M01;
        const double inv = 1.0 / det;
        pOut[0] = (c00 * pB[0] + c01 * pB[1] + c02 * pB[2]) * inv;
        pOut[1] = (c01 * pB[0] + c11 * pB[1] + c12 * pB[2]) * inv;
        pOut[2] = (c02 * pB[0] + c12 * pB[1] + c22 * pB[2]) * inv;
        return true;
    }

    /**
     * @brief Solves the general (non-symmetric) 3x3 system with rows
     * `rA0, rA1, rA2` and right-hand side `rB` by Cramer's rule.
     *
     * Sets `rOk = false` and returns `{0, 0, 0}` when `|det(A)| < Eps`.
     * Matches `quality_solve3` operation for operation.
     */
    static Vec3 Solve3(const Vec3& rA0, const Vec3& rA1, const Vec3& rA2, const Vec3& rB,
                       double Eps, bool& rOk) {
        auto det = [](const Vec3& r0, const Vec3& r1, const Vec3& r2) {
            return r0[0] * (r1[1] * r2[2] - r1[2] * r2[1]) -
                   r0[1] * (r1[0] * r2[2] - r1[2] * r2[0]) +
                   r0[2] * (r1[0] * r2[1] - r1[1] * r2[0]);
        };
        const double d = det(rA0, rA1, rA2);
        if (std::fabs(d) < Eps) {
            rOk = false;
            return {0.0, 0.0, 0.0};
        }
        rOk = true;
        Vec3 x;
        for (int k = 0; k < 3; ++k) {
            Vec3 c0 = rA0, c1 = rA1, c2 = rA2;
            c0[static_cast<std::size_t>(k)] = rB[0];
            c1[static_cast<std::size_t>(k)] = rB[1];
            c2[static_cast<std::size_t>(k)] = rB[2];
            x[static_cast<std::size_t>(k)] = det(c0, c1, c2) / d;
        }
        return x;
    }

    /**
     * @brief Exact cofactor/adjugate inverse `adj(M) / det(M)` of a row-major
     * 3x3 matrix `pM`, written to `pInv` (which must not alias `pM`).
     *
     * Writes `NaN` to all 9 entries when `det(M)` is zero or non-finite.
     * Matches `data_calc`'s `inv` and `tensor_invariants`' inverse operation
     * for operation.
     */
    MIO_ALWAYS_INLINE static void Invert3x3(const double* pM, double* pInv) {
        const double det =
            det3({pM[0], pM[1], pM[2]}, {pM[3], pM[4], pM[5]}, {pM[6], pM[7], pM[8]});
        if (!std::isfinite(det) || det == 0.0) {
            const double nan = std::numeric_limits<double>::quiet_NaN();
            for (int k = 0; k < 9; ++k)
                pInv[k] = nan;
            return;
        }
        pInv[0] = (pM[4] * pM[8] - pM[5] * pM[7]) / det;
        pInv[1] = (pM[2] * pM[7] - pM[1] * pM[8]) / det;
        pInv[2] = (pM[1] * pM[5] - pM[2] * pM[4]) / det;
        pInv[3] = (pM[5] * pM[6] - pM[3] * pM[8]) / det;
        pInv[4] = (pM[0] * pM[8] - pM[2] * pM[6]) / det;
        pInv[5] = (pM[2] * pM[3] - pM[0] * pM[5]) / det;
        pInv[6] = (pM[3] * pM[7] - pM[4] * pM[6]) / det;
        pInv[7] = (pM[1] * pM[6] - pM[0] * pM[7]) / det;
        pInv[8] = (pM[0] * pM[4] - pM[1] * pM[3]) / det;
    }

    /**
     * @brief Packs a row-major 3x3 tensor `pM` into `pOut`: 6-component
     * symmetric Voigt order (`xx yy zz xy yz zx`) when `Ncomp == 6`, or all 9
     * entries when `Ncomp == 9`.
     */
    MIO_ALWAYS_INLINE static void PackTensor3x3(const double* pM, std::size_t Ncomp, double* pOut) {
        if (Ncomp == 6) {
            pOut[0] = pM[0];
            pOut[1] = pM[4];
            pOut[2] = pM[8];
            pOut[3] = pM[1];
            pOut[4] = pM[5];
            pOut[5] = pM[2];
        } else {
            for (int k = 0; k < 9; ++k)
                pOut[k] = pM[k];
        }
    }

    ///@}

    ///@name Order statistics
    ///@{

    /// The median of a non-empty vector: the element at `n / 2`, the upper one
    /// of an even count. Reorders `rV` (a scratch vector).
    static double MedianUpper(std::vector<double>& rV) {
        const std::size_t mid = rV.size() / 2;
        std::nth_element(rV.begin(), rV.begin() + static_cast<std::ptrdiff_t>(mid), rV.end());
        return rV[mid];
    }

    /// The smallest value covering `Coverage` (0 to 1) of the values: the
    /// element at rank `ceil(Coverage * n) - 1`, no interpolation; 0 when empty.
    static double QuantileNearest(std::vector<double> Values, double Coverage) {
        if (Values.empty())
            return 0.0;
        const double want = std::ceil(Coverage * static_cast<double>(Values.size()));
        std::size_t k = want < 1.0 ? 0 : static_cast<std::size_t>(want) - 1;
        k = std::min(k, Values.size() - 1);
        std::nth_element(Values.begin(), Values.begin() + static_cast<std::ptrdiff_t>(k),
                         Values.end());
        return Values[k];
    }

    /// The linearly interpolated percentile `P` (0 to 100, clamped) of the
    /// values; NaN when empty. Sorts `rValues` in place.
    static double PercentileLinear(std::vector<double>& rValues, double P) {
        if (rValues.empty())
            return std::numeric_limits<double>::quiet_NaN();
        std::sort(rValues.begin(), rValues.end());
        const double pos =
            std::min(std::max(P, 0.0), 100.0) / 100.0 * static_cast<double>(rValues.size() - 1);
        const std::size_t lo = static_cast<std::size_t>(std::floor(pos));
        const std::size_t hi = std::min(lo + 1, rValues.size() - 1);
        const double frac = pos - static_cast<double>(lo);
        return rValues[lo] + frac * (rValues[hi] - rValues[lo]);
    }

    ///@}
};

}  // namespace meshioplusplus::detail
