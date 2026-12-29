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
 * @file detail/tet_native.hpp
 * @brief The native tetrahedral mesher of `tetrahedralize`: `TetPlc`'s cells,
 * filled with graded interior points and optimised.
 *
 * The size asked for at a point is the least, over the surface's vertices, of
 * the mean length of the edges there plus `mGrading` times the distance to it,
 * and never more than `mMaxSize`. An octree is split until no leaf is larger
 * than the size at its centre by more than a third; its corners and centres,
 * a body-centred cubic lattice where the leaves are equal (F. Labelle and
 * J. R. Shewchuk's choice for its good angles), are the points put in, but for
 * those too close to the surface or to a point there is. `optimize_volume`
 * then improves the worst angles, the surface's and the interfaces' points
 * held still.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <array>
#include <cstdint>
#include <utility>
#include <vector>

// Project includes (private, not installed)
#include "tet_plc.hpp"

namespace meshioplusplus::detail {

struct TetNativeOptions {
    double mMaxSize = 0.0;  ///< the largest edge asked for; 0: none
    double mGrading = 0.3;
    int mOptimizeSteps = 3;
    std::int64_t mMaxCells = 0;
    /// Last, put points on the surface's edges where that clears flat tetrahedra
    /// (`tet_split_surface`); they count in `Counts::mPointsLeft`.
    bool mSplitSurface = false;
};

/// `TetPlc::Result`, its components numbered as `TetPlc` does, and what the
/// steps did.
struct TetNativeResult {
    TetPlc::Result mCells;
    TetPlc::Counts mCounts;
    /// Of each input triangle: the components its normal points into, and
    /// away from.
    std::vector<std::array<std::int32_t, 2>> mSides;
    /// Of each input triangle: the first that coincides with it (`mCells.mParent`
    /// names no other), and whether that one faces the other way.
    std::vector<std::pair<std::int64_t, bool>> mStandsFor;
    /// Of each input point: the first that coincides with it (itself, for one
    /// that no triangle uses).
    std::vector<std::int64_t> mCanonical;
};

/// A tetrahedron with a dihedral angle under this one is flat (degrees).
constexpr double kTetFlatDeg = 1.0;

/**
 * @brief Of each tetrahedron: 0, or 1 when it is flat, or 2 when it is and the
 * surface forces it, so that whatever tetrahedra fill the component have one
 * under `kTetFlatDeg` there too. Two things show that:
 *
 *  - at one of its edges the whole component's angle is under it;
 *  - it is on a triangle of the surface with another part of the surface just
 *    behind. A tetrahedron on a triangle whose dihedral angles there are all `a`
 *    or more holds the low pyramid on it whose sides rise at `a`: a point of that
 *    is seen from each edge at no more than `a`. So if the surface runs through
 *    the pyramid's inside, there is no such tetrahedron. The pyramid's top is
 *    over the triangle's incentre, as high as its inradius times `tan(a)`.
 *
 * @param rSurface the surface's triangles, on both sides of which that is asked.
 */
template <class TComponent>
std::vector<std::uint8_t> tet_flat_cells(const std::vector<Vec3>& rPoints,
                                         const std::vector<std::array<std::int64_t, 4>>& rTets,
                                         const std::vector<TComponent>& rComponent,
                                         const std::vector<std::array<std::int64_t, 3>>& rSurface);

/// Tests only: leave the points put on the surface's edges where they are, so
/// that a result with split triangles can be had. Not thread-safe.
void tet_native_keep_edge_points(bool Keep);

/**
 * @throws std::runtime_error naming what is wrong with the surface, or the step
 * that could not finish; std::length_error for more than `mMaxCells`.
 */
TetNativeResult tet_native_mesh(const std::vector<Vec3>& rPoints,
                                const std::vector<std::array<std::int64_t, 3>>& rTriangles,
                                const TetNativeOptions& rOptions);

}  // namespace meshioplusplus::detail
