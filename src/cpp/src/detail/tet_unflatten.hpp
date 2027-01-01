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
 * Where no cavity gains, flat tetrahedra side by side want different points. Then
 * a cavity that loses is filled, what clears the flat ones it leaves follows, and
 * all of it is taken back unless together it gains. That search ends after so many
 * tetrahedra judged, never after a time.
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
 * left on are dropped, but for the first @p NumKept. @p Effort scales the work
 * that the search over several cavities may take; with 0 there is none. Nothing
 * changes when that would end in more than @p MaxCells tetrahedra (0: any number).
 * @p pJudged, when given, gets the tetrahedra judged in that search. Its end depends on
 * them, so they are the same for every number of threads.
 *
 * @return whether anything changed.
 */
bool tet_unflatten(TetPlc::Result& rCells, std::size_t NumKept, double Effort = 1.0,
                   std::size_t MaxCells = 0, std::int64_t* pJudged = nullptr);

/**
 * @brief Raises the angles of the tetrahedra with a dihedral angle under 5 degrees, by the
 * same move, each cavity judged by how small the angles in it are, not by whether they are
 * flat. The least angle does not fall, and there are no more flat tetrahedra than before.
 * The surface's points and triangles stay as they are, and so does everything when there
 * is no such tetrahedron. Points and @p MaxCells as in `tet_unflatten`.
 *
 * @return whether anything changed.
 */
bool tet_raise_angles(TetPlc::Result& rCells, std::size_t NumKept, std::size_t MaxCells = 0);

/// Drops the points that no tetrahedron is left on, but for the first @p NumKept.
void tet_drop_unused(TetPlc::Result& rCells, std::size_t NumKept);

/**
 * @brief Puts points on the surface's edges at the flat tetrahedra that are left,
 * the forced ones as well, each where it takes a flat one away and nowhere else.
 * The triangles on such an edge are split, with their `mParent`; an interface gets
 * the same point from both sides. Nothing changes unless fewer are left in all, in
 * no more than @p MaxCells tetrahedra (0: any number).
 *
 * @return the points added.
 */
std::int64_t tet_split_surface(TetPlc::Result& rCells, std::size_t NumKept,
                               std::size_t MaxCells = 0);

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
