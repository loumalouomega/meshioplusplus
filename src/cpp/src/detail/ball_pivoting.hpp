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
 * @file detail/ball_pivoting.hpp
 * @brief The ball-pivoting surface through a point cloud (Bernardini, Mittleman,
 * Rushmeier, Silva and Taubin, "The ball-pivoting algorithm for surface
 * reconstruction", IEEE TVCG 5(4), 1999).
 *
 * A ball rolls over the samples; three it rests on without holding a fourth
 * make a triangle, and from each open edge it pivots to the next sample it
 * touches. Radii run from the smallest up, each going on from where the last
 * one stopped. The vertices are the samples themselves.
 *
 * Samples that lie on one ball (a regular lattice, a machined face) are all
 * touched at once: those within rounding of the first hit are tried in turn, so
 * such a face is triangulated once and not over itself.
 *
 * **The result is a 2-manifold**, with boundary: a triangle whose edge is taken
 * already in its direction, or that would touch a vertex the surface has closed
 * around, is not made, and where two fans still meet at a vertex the smaller one
 * is taken out.
 *
 * A **core-private** header: nothing installed names it. Serial, every choice
 * tied to the lowest index: the result is the same everywhere.
 */

// System includes
#include <array>
#include <cstdint>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"

// Project includes (private, not installed)
#include "point_knn.hpp"

namespace meshioplusplus::detail {

/**
 * @brief The triangles over the points of @p rCloud, wound the way the
 * normals point.
 * @param rNormals a unit normal per point.
 * @param rRadii the balls' radii, ascending and positive.
 */
std::vector<std::array<std::int64_t, 3>> ball_pivoting(const PointKnn& rCloud,
                                                       const std::vector<Vec3>& rNormals,
                                                       const std::vector<double>& rRadii);

}  // namespace meshioplusplus::detail
