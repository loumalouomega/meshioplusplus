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
 * @file detail/tet_fan.hpp
 * @brief Whether the narrow edge between two triangles of a surface forces a flat
 * tetrahedron: a proof, by the shortest path between the two.
 *
 * Whatever tetrahedra fill the inside, those on an edge `A B` of the surface make a fan:
 * from the triangle `A B C` over points `P1 .. Pk` to the triangle `A B D`, each on `A B`
 * and two points that follow one another. Their angles at the edge add up to the angle
 * `W` there. When none is flat, each of them is `a` or more, and so are their other
 * angles. That limits how much two neighbours can differ:
 *
 *  - Let `p` and `q` be the angles at `A` between the edge and two neighbours, and `t` the
 *    tetrahedron's angle at the edge. In the spherical triangle that it cuts out around
 *    `A`, the angle at the first neighbour is `a` or more exactly when
 *    `cot q <= cot p cos t + sin t cot a / sin p`, and that at the second one when the
 *    same holds with `p` and `q` exchanged. With `y = cot p`, `1 / sin p` is
 *    `sqrt(1 + y^2)`.
 *  - The same goes for the angles at `B`.
 *  - The right-hand side grows with `t`, so for two neighbours there is a least `t`.
 *
 * So each point of the fan is a place in a plane, its two cotangents, a step between two
 * places costs `a` or the least `t`, whichever is more, and the fan is a path that costs `W`
 * at most. If the shortest path from `C` to `D` costs more, one of the tetrahedra on the
 * edge is flat in every mesh. (The cotangents are the point's place along the edge over
 * its distance from it, from either end; their sum is more than 0.)
 *
 * The plane is cut into boxes, finer and finer, and the path goes from box to box at the
 * least cost for any two places in them. The right-hand side is convex in `y`, so over a
 * box it is largest at an end. The boxes' path never costs more than the true one.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <cstdint>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"

namespace meshioplusplus::detail {

/**
 * @brief Whether every fan of tetrahedra around the edge @p rA @p rB, from the triangle
 * with @p rC to that with @p rD through an angle of @p Angle (radians), has one with a
 * dihedral angle under @p LeastDeg degrees.
 *
 * @param rWork how much may still be done, in steps from box to box; what is used is
 * taken off.
 * @return false too when it cannot be told.
 */
bool tet_fan_is_flat(const Vec3& rA, const Vec3& rB, const Vec3& rC, const Vec3& rD, double Angle,
                     double LeastDeg, std::int64_t& rWork);

}  // namespace meshioplusplus::detail
