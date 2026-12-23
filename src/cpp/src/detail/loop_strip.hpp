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
#pragma once

/**
 * @file detail/loop_strip.hpp
 * @brief The strip of triangles of least area between two closed loops (Fuchs, Kedem
 * and Uselton, "Optimal Surface Reconstruction from Planar Contours", Commun. ACM
 * 20(10), 1977).
 *
 * A **core-private** header (the `crease_edges.hpp` precedent): no installed
 * header names it, and it adds nothing to the API or the ABI.
 *
 * The loops are given as a patch filling each one would walk them, so that the strip
 * runs along the first and against the second. It starts at the closest pair of
 * points; from there it is the cheapest path through the grid of pairs (dynamic
 * programming, O(n m)). The cost of a triangle is its area and, to choose between the
 * many strips of equal area a flat gap has, a hundredth of the squared length of the edge
 * it adds across.
 */

// System includes
#include <array>
#include <cstdint>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"

namespace meshioplusplus::detail {

/// The triangles as positions: `0..n-1` in @p rA, `n..n+m-1` in @p rB. Empty when a
/// loop has fewer than three points or the grid more than 2^26 entries.
std::vector<std::array<std::int64_t, 3>> loop_strip(const std::vector<Vec3>& rA,
                                                    const std::vector<Vec3>& rB);

}  // namespace meshioplusplus::detail
