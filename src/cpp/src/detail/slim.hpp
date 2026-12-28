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
 * @file detail/slim.hpp
 * @brief Free-boundary flattening of a disc without a flipped triangle, by the
 * symmetric Dirichlet energy (Rabinovich, Poranne, Panozzo and Sorkine-Hornung,
 * "Scalable locally injective mappings", ACM TOG 36(2), 2017).
 *
 * The energy `sum_t A_t (s1^2 + s1^-2 + s2^2 + s2^-2)`, `s` the singular values
 * of the triangle's Jacobian, is 4 per unit area for an isometry and infinite
 * for a triangle of no area. Each iteration minimises a quadratic that agrees
 * with it to first order (a rotation and a 2x2 weight per triangle), solved by
 * one sparse factorisation, and moves toward the minimum by a step short of the
 * first triangle to lose its area, halved until the energy falls. A start
 * without a flipped triangle therefore stays without one. The map is locally
 * injective: two far parts of the boundary may still overlap.
 *
 * A **core-private** header: nothing installed names it. Every sum runs over
 * fixed chunks, so the result is the same on every backend and thread count.
 */

// System includes
#include <cstddef>
#include <vector>

// Project includes (private, not installed)
#include "patch_flatten.hpp"

namespace meshioplusplus::detail {

/// The symmetric Dirichlet energy of a map over that of an isometry: 1 for a
/// map that keeps lengths, infinite when a triangle is flipped or flat.
double slim_distortion(const std::vector<PatchVec>& rPts, const std::vector<PatchTri>& rTris,
                       const std::vector<double>& rU, const std::vector<double>& rV);

/**
 * @brief Tutte's embedding with equal weights, the boundary on a circle by arc
 * length: without a flipped triangle for any disc, up to rounding.
 * @return false when the patch is not a disc or the system could not be solved.
 */
bool slim_tutte(const std::vector<PatchVec>& rPts, const std::vector<PatchTri>& rTris,
                std::vector<double>& rU, std::vector<double>& rV);

/**
 * @brief Lower the energy of the map in @p rU and @p rV, which must flip no
 * triangle and wind every one counter-clockwise.
 * @param Iterations at most this many; fewer when the energy stops falling.
 * @return the iterations taken.
 */
std::size_t slim_minimise(const std::vector<PatchVec>& rPts, const std::vector<PatchTri>& rTris,
                          std::size_t Iterations, std::vector<double>& rU, std::vector<double>& rV);

}  // namespace meshioplusplus::detail
