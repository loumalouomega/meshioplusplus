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
 * @file detail/component_nesting.hpp
 * @brief Which closed components of a surface lie inside an odd number of the
 * others: the walls of cavities, whose normals should point inward for the
 * whole to bound one solid.
 *
 * A **core-private** header (the `crease_edges.hpp` precedent): no installed
 * header names it, and it adds nothing to the API or the ABI.
 *
 * Every closed, consistently wound component adds +1 or -1 to the winding
 * number of a point inside it and 0 outside, so the winding number of a point of
 * component C with respect to all the *other* components has the parity of the
 * number of components containing it, however each is oriented. One
 * `tri_bvh.hpp` tree over all of them answers that in logarithmic time per
 * component; C's own share is subtracted exactly. No pair of components is ever
 * compared, so a foam of many cavities stays near-linear.
 *
 * The points tried are C's six extreme vertices. A component whose box leaves
 * another's has one of them outside it, so two bodies that merely overlap are
 * not taken for nested. A point lying on another component gives no integer and
 * is passed over.
 */

// System includes
#include <cstdint>
#include <vector>

// Project includes
#include "meshioplusplus/detail/surface_distance.hpp"

namespace meshioplusplus::detail {

/**
 * @brief Per component, 1 when it lies inside an odd number of the others.
 * @param rSoup the triangles of the closed components, component by component
 *        (only `mCorners` and `mSourceCell` are read).
 * @param rStart per component its first triangle, and the triangle count last.
 */
std::vector<std::uint8_t> odd_nesting(const TriangleSoup& rSoup,
                                      const std::vector<std::int64_t>& rStart);

}  // namespace meshioplusplus::detail
