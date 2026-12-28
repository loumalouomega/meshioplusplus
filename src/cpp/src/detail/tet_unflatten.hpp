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
 * @file detail/tet_unflatten.hpp
 * @brief Clears the flat tetrahedra that `optimize_volume` leaves in a mesh of
 * `TetPlc`'s: those with a dihedral angle under `kTetFlatDeg`.
 *
 * One move does it. A point is chosen, and the cavity it sees is dug from the
 * flat tetrahedron: while the tetrahedron on some facet of the cavity at that
 * point is turned over or flat, the only way to be rid of it is to take in the
 * one across that facet (as Klingner and Shewchuk's insertion does). The best
 * cavity met on the way is filled from the point. That is judged by a sum over
 * the tetrahedra, not by the worst of them, so that a cavity may hold one that
 * nothing helps and still lose the others.
 *
 * The point may be a new one, one that is there (then the move is a flip, or the
 * removal of an edge or a facet), or one inside that moves. Points inside that
 * the cavity takes in whole are gone: where the surface's edges were split,
 * points lie in rows a thousand times closer than its triangles are large, and
 * nothing but fewer of them leaves room.
 *
 * Runs serially over a patch around the flat tetrahedra, so its result does not
 * depend on the backend or the thread count, and its time on their number.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <cstddef>
#include <cstdint>

// Project includes (private, not installed)
#include "tet_plc.hpp"

namespace meshioplusplus::detail {

/**
 * @brief Clears the flat tetrahedra of @p rCells that the surface does not force
 * (`tet_flat_cells`). The surface's points and triangles stay as they are, and
 * so does everything when there is no such tetrahedron. Points that no cell is
 * left on are dropped, but for the first @p NumKept.
 *
 * @return the cavities filled.
 */
std::int64_t tet_unflatten(TetPlc::Result& rCells, std::size_t NumKept);

/**
 * @brief The same when tetrahedra are turned over: `TetPlc`'s, once points on the
 * surface's edges are rounded. A turned one counts more than any flat one, and no
 * cavity that would hold one is filled. The flat ones are cleared as well, which
 * makes the room.
 *
 * @return how many are left turned over. With none, the cells mesh the surface as
 * its points are rounded: every facet but the surface's is shared by two of them,
 * and all are positive.
 */
std::size_t tet_untangle(TetPlc::Result& rCells, std::size_t NumKept);

}  // namespace meshioplusplus::detail
