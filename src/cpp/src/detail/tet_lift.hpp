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
 * @file detail/tet_lift.hpp
 * @brief Raises the least dihedral angle of a patch of tetrahedra by moving all of its
 * inner points at once, the connectivity as it is.
 *
 * Moved one at a time, a point stops where the tetrahedron it helps and one it harms are
 * as flat as each other, though both could gain if a neighbour followed. So the points
 * move together. Each step asks for the move `z` of them all that makes
 *
 *     min over the angles of (log a_i + g_i z)  -  |z|^2 / (2 D)
 *
 * largest: `a_i` are the angles that are small now and `g_i` how their logarithms change,
 * a point's move being counted in the least height of a tetrahedron on it. Logarithms
 * and heights make a tetrahedron of a thousandth of a degree as easy as one of half a
 * degree: it grows by a factor at a time. The dual of the problem is a quadratic one over
 * weights of the angles that add up to 1, solved by moving weight from one angle to
 * another. A step that does not raise the least angle, or turns a tetrahedron over, is
 * taken back and tried shorter: `D` goes up and down as steps do and do not pay.
 *
 * This is the proximal bundle step for a largest minimum; for one point it is the
 * smoothing of Freitag and Ollivier-Gooch (1997).
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"

namespace meshioplusplus::detail {

struct TetLiftPatch {
    std::vector<Vec3> mPoints;
    std::vector<std::uint8_t> mFree;  ///< of each point: whether it may move
    std::vector<std::array<std::int64_t, 4>> mTets;
    /// Of each tetrahedron: whether its angles count. The others only have to stay
    /// positive.
    std::vector<std::uint8_t> mCounts;
};

/**
 * @brief Moves the free points of @p rPatch until every angle that counts is @p GoalDeg
 * or more, or no step gains.
 * @param Steps the most steps, those taken back included.
 * @param rWork how many angles may still be followed along a way, less those that were:
 * 100 million of them are about a second. It ends when none are left.
 * @return the least angle that counts, in degrees; what it was when nothing moved.
 */
double tet_lift(TetLiftPatch& rPatch, double GoalDeg, int Steps, std::int64_t& rWork);

}  // namespace meshioplusplus::detail
