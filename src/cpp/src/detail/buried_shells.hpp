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
 * @file detail/buried_shells.hpp
 * @brief The shells of a surface that lie inside the solid and bound nothing
 * (`octree_mesh`, `remesh_volume`).
 *
 * A shell inside another one that faces the same way has the solid on both of
 * its sides, and so has what such a shell holds. The generalized winding number
 * a little off each triangle tells: a shell with one triangle that has the
 * outside on a side stays whole, so a cavity does, and so does one of two
 * equal shells.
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
#include "meshioplusplus/detail/surface_distance.hpp"

// Project includes (private, not installed)
#include "tri_bvh.hpp"

namespace meshioplusplus::detail {

/// How `buried_triangles` tells the inside.
struct BuriedShellsSpec {
    double mWindingSign = 1.0;  ///< -1 for a surface wound inside out
    double mThreshold = 0.5;    ///< a winding number above it is inside
    double mBeta = 2.0;         ///< as for `fast_windings`
    double mDiagonal = 0.0;     ///< of the surface
};

/// -1 where the surface encloses a negative volume (wound inside out), else 1.
double soup_winding_sign(const TriangleSoup& rSoup);

/// A point just off the centroid of @p Triangle: on its inner side for a
/// positive @p Inward, on its outer side for a negative one.
Vec3 soup_beside(const TriangleSoup& rSoup, std::size_t Triangle, double Inward,
                 const BuriedShellsSpec& rSpec);

/**
 * @brief Per triangle, 1 when its shell bounds nothing; empty when none does.
 * @param rTris the triangles' vertices, which join them into shells.
 * @param NumPoints of those vertices.
 * @param pBvh of @p rSoup, or null to build one when there is more than one shell.
 */
std::vector<std::uint8_t> buried_triangles(const TriangleSoup& rSoup,
                                           const std::vector<std::array<std::int64_t, 3>>& rTris,
                                           std::size_t NumPoints, const TriBvh* pBvh,
                                           const BuriedShellsSpec& rSpec);

/// Take the triangles marked in @p rDrop out of @p rSoup; its points stay.
void soup_drop_triangles(TriangleSoup& rSoup, const std::vector<std::uint8_t>& rDrop);

}  // namespace meshioplusplus::detail
