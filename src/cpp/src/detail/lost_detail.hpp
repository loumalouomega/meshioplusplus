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
 * @file detail/lost_detail.hpp
 * @brief What a mesher that starts from a grid lost of the skin it was given.
 *
 * Such a mesher sees what its cells can resolve. A fin thinner than a cell is left out,
 * and two walls with less than a cell between them are joined; neither is an error, and
 * the cells that are there look good. Two things tell:
 *
 *  - **Skin with nothing near it.** The share of the skin's area whose triangles have
 *    their centre further than a cell from the mesh's boundary.
 *  - **Holes through the solid.** The genus of both surfaces, summed over their parts.
 *    Joined walls make holes and closed ones take them away, however little the boundary
 *    moves. Only where every part of both surfaces is closed and manifold.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <array>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"

namespace meshioplusplus::detail {

struct LostDetail {
    double mShare = 0.0;     ///< of the skin's area, with its centres further than a cell away
    double mFarthest = 0.0;  ///< the largest of those centres' distances; 0 without one
    bool mNothing = false;   ///< the mesh is empty
    /// Only where the numbers of points, triangles and parts leave them open to differ.
    std::optional<std::int64_t> mSkinGenus, mMeshGenus;
};

/// Triangles, points that coincide being one.
struct LostDetailSurface {
    const std::vector<Vec3>& mrPoints;
    const std::vector<std::array<std::int64_t, 3>>& mrTriangles;
};

/**
 * @brief Compares a mesh's boundary with the skin it was made from.
 *
 * Where nothing is lost it costs little: most of the skin has a vertex of the boundary
 * near it, which a grid of the cells' size tells, and as many holes as the plain counts
 * say. The distances and the connectivity are only looked at for the rest.
 *
 * @param rSkin the skin.
 * @param rBoundary the mesh's, with the interfaces that stand for inner shells.
 * @param Cell the edge of the cells at the skin.
 */
LostDetail lost_detail(const LostDetailSurface& rSkin, const LostDetailSurface& rBoundary,
                       double Cell);

/// A sentence for each thing lost; none when nothing worth telling is.
std::vector<std::string> lost_detail_warnings(const LostDetail& rLost, double Cell);

/// Whether @p rWarning has one of these sentences in it.
bool is_lost_detail_warning(const std::string& rWarning);

}  // namespace meshioplusplus::detail
