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
#pragma once

/**
 * @file detail/closest_rotation.hpp
 * @brief The proper rotation nearest a 3x3 matrix, for the as-rigid-as-possible
 * deformation.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <array>
#include <cmath>
#include <cstddef>

// Project includes
#include "math_utils.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/sym3_eigen.hpp"

namespace meshioplusplus::detail {

/// A row-major 3x3 matrix.
using Mat3 = std::array<double, 9>;

/// `M v`.
inline Vec3 mat3_apply(const Mat3& rM, const Vec3& rV) {
    return {rM[0] * rV[0] + rM[1] * rV[1] + rM[2] * rV[2],
            rM[3] * rV[0] + rM[4] * rV[1] + rM[5] * rV[2],
            rM[6] * rV[0] + rM[7] * rV[1] + rM[8] * rV[2]};
}

/// `rM += a b^T`.
inline void mat3_add_outer(Mat3& rM, const Vec3& rA, const Vec3& rB) {
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            rM[3 * i + j] += rA[i] * rB[j];
}

/**
 * @brief The rotation `R`, `det R = +1`, that maximises `trace(R S)` for the
 * covariance `S = sum_k w_k a_k b_k^T`: the one that best takes the `a_k` to
 * the `b_k` (Kabsch).
 *
 * The singular vectors come from the eigenvectors of `S^T S`. Both frames are
 * completed by a cross product, so the smallest singular direction takes
 * whichever sign makes `R` a rotation, and a covariance of rank 2 (the star of
 * a flat vertex) is no special case. Of rank 1 the rotation is the smallest
 * that aligns the one direction; of rank 0 it is the identity.
 */
inline Mat3 closest_rotation(const Mat3& rS) {
    constexpr Mat3 identity{1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    double scale = 0.0;
    for (const double x : rS)
        scale = std::max(scale, std::fabs(x));
    if (!(scale > 0.0) || !std::isfinite(scale))
        return identity;
    Mat3 s = rS;
    for (double& x : s)
        x /= scale;
    // S^T S acts on the b side; its eigenvectors, largest first, are p and q.
    double t[6], values[3], vectors[9];
    const auto col = [&](std::size_t A, std::size_t B) {
        return s[A] * s[B] + s[3 + A] * s[3 + B] + s[6 + A] * s[6 + B];
    };
    t[0] = col(0, 0);
    t[1] = col(1, 1);
    t[2] = col(2, 2);
    t[3] = col(0, 1);
    t[4] = col(1, 2);
    t[5] = col(2, 0);
    sym3_eigen(t, values, vectors);
    const Vec3 p{vectors[2], vectors[5], vectors[8]};
    const Vec3 q{vectors[1], vectors[4], vectors[7]};
    const Vec3 u = MathUtils::UnitByDivision(mat3_apply(s, p));
    Vec3 v = mat3_apply(s, q);
    const double along = vec3_dot(u, v);
    v = {v[0] - along * u[0], v[1] - along * u[1], v[2] - along * u[2]};
    const double lv = vec3_norm(v);
    if (!(lv > 1e-9 * std::sqrt(values[2]))) {
        // One direction only: turn u onto p by the smallest rotation.
        const double c = vec3_dot(u, p);
        if (!(c > -1.0 + 1e-12))
            return identity;
        const Vec3 w = vec3_cross(u, p);
        const double k = 1.0 / (1.0 + c);
        return {c + k * w[0] * w[0],    k * w[0] * w[1] - w[2], k * w[0] * w[2] + w[1],
                k * w[1] * w[0] + w[2], c + k * w[1] * w[1],    k * w[1] * w[2] - w[0],
                k * w[2] * w[0] - w[1], k * w[2] * w[1] + w[0], c + k * w[2] * w[2]};
    }
    v = {v[0] / lv, v[1] / lv, v[2] / lv};
    const Vec3 w = vec3_cross(u, v), r = vec3_cross(p, q);
    // R takes (u, v, w), directions of the a side, to (p, q, r).
    Mat3 out{};
    mat3_add_outer(out, p, u);
    mat3_add_outer(out, q, v);
    mat3_add_outer(out, r, w);
    return out;
}

/// `closest_rotation` among the rotations about the z axis, for a mesh in the
/// plane: a triangle turned over is a fold there, not a rotation.
inline Mat3 closest_rotation_plane(const Mat3& rS) {
    const double c = rS[0] + rS[4], s = rS[1] - rS[3];
    const double l = std::sqrt(c * c + s * s);
    if (!(l > 0.0))
        return {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    return {c / l, -s / l, 0.0, s / l, c / l, 0.0, 0.0, 0.0, 1.0};
}

}  // namespace meshioplusplus::detail
