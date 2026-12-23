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
 * @file detail/quadric_minimiser.hpp
 * @brief The point that minimises a quadric error, solved from a point near
 * the answer with the ill-determined directions left alone.
 *
 * The quadric is a sum of squared distances to planes, `x^T A x + 2 b . x + c`
 * with `x` measured from `rFrom`. Where the planes are nearly parallel the
 * full solve has a tiny determinant and lands far away along the direction the
 * planes do not fix. Following Lindstrom ("Out-of-core simplification of large
 * polygonal models", SIGGRAPH 2000) and Ju, Losasso, Schaefer and Warren
 * ("Dual contouring of Hermite data", SIGGRAPH 2002) the solve goes through
 * the eigenvalues of `A`: a direction whose eigenvalue is small against the
 * largest keeps `rFrom`'s coordinate, so the result is the minimiser nearest
 * to `rFrom` over the directions the planes do fix.
 *
 * Shared by the feature points of `wrap` (`detail/implicit_surface.cpp`) and
 * the cluster representatives of `remesh(metric="quadric")`.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <array>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"

namespace meshioplusplus {
namespace detail {

/// What `quadric_minimise` found.
struct QuadricMinimum {
    Vec3 mPoint{0.0, 0.0, 0.0};
    /// How many directions the quadric fixes: 1 on a plane, 2 on a crease, 3
    /// at a corner.
    int mRank = 0;
    /// With rank 2, the direction of the crease (unit).
    Vec3 mFree{0.0, 0.0, 0.0};
};

/**
 * @brief Minimise `d^T A d - 2 rB . d` over the step `d` from @p rFrom.
 * @param A the symmetric 3x3 matrix, row-major.
 * @param rB the right-hand side of `A d = b`, relative to @p rFrom.
 * @param rFrom where the step starts.
 * @param Rank a direction counts when its eigenvalue exceeds this fraction of
 *        the largest.
 * @param MaxStep when positive, the longest step: while the step is longer,
 *        the direction with the smallest eigenvalue left is dropped too.
 */
QuadricMinimum quadric_minimise(std::array<double, 9> A, const Vec3& rB, const Vec3& rFrom,
                                double Rank, double MaxStep = 0.0);

}  // namespace detail
}  // namespace meshioplusplus
