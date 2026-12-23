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
 * @file detail/tet_cavity.hpp
 * @brief The two expensive repairs of a tetrahedral mesh's worst cells, for
 * those flips, edge removal and smoothing leave behind: vertex insertion
 * (Klingner and Shewchuk 2007) and small polyhedron reconnection (Marot and
 * Remacle 2020). Written from the papers.
 *
 * Both replace a small connected set of tetrahedra, the cavity, whose outer
 * faces stay, and only when the least dihedral angle of what replaces it is
 * strictly larger than that of what it replaces.
 *
 *  - **Insertion** puts a point in the middle of a bad tetrahedron and digs the
 *    cavity around it: while the new tetrahedron on some face is the worst one,
 *    the only way to be rid of it is to take in the tetrahedron across that
 *    face, so that is what is done; the best cavity met on the way is an optimal
 *    one. The new point is then smoothed, and the cavity dug again from there.
 *  - **Reconnection** searches every triangulation of the cavity that uses all
 *    its vertices, by branch and bound on the least angle: the face with the
 *    fewest usable vertices is filled first. A set of positively oriented
 *    tetrahedra whose faces cancel out but for the cavity's own covers every
 *    point of the cavity once, by the winding number, so no intersection test
 *    is needed to be right; the ones made only cut the search short.
 *
 * Both run serially over the bad tetrahedra, worst first with ties by vertex
 * ids, so the result does not depend on the backend or the thread count.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <array>
#include <cstdint>
#include <vector>

// Project includes (private, not installed)
#include "tet_flips.hpp"

namespace meshioplusplus {
namespace detail {

/// Where an inserted vertex took its data from: weights over four vertices, all
/// of them older than it.
struct TetInsertedVertex {
    std::array<std::int64_t, 4> mFrom{};
    std::array<double, 4> mWeight{};
};

struct TetCavityOptions {
    /// Only tetrahedra whose least dihedral angle is below this are tried (degrees).
    double mBelow = 20.0;
    double mMinImprovement = 1e-6;
    double mEpsVol6 = 0.0;
    /// Reconnection: the largest cavity in tetrahedra, and the most search nodes spent on one.
    std::int32_t mMaxCavity = 28;
    std::int64_t mMaxNodes = 2000;
    /// Insertion: the largest cavity in tetrahedra.
    std::int32_t mMaxInsertCavity = 64;
};

/**
 * @brief Insert vertices in the bad tetrahedra of @p rTets where that raises
 * the least angle. The new points are appended to @p rXyz, and one record each
 * to @p rInserted. @return the vertices inserted.
 */
std::int64_t tet_cavity_insert(std::vector<double>& rXyz, std::vector<TetFlipTet>& rTets,
                               const TetCavityOptions& rOptions,
                               std::vector<TetInsertedVertex>& rInserted);

/**
 * @brief Reconnect small cavities around the bad tetrahedra of @p rTets where
 * that raises the least angle. @return the cavities replaced.
 */
std::int64_t tet_cavity_reconnect(const std::vector<double>& rXyz, std::vector<TetFlipTet>& rTets,
                                  const TetCavityOptions& rOptions);

}  // namespace detail
}  // namespace meshioplusplus
