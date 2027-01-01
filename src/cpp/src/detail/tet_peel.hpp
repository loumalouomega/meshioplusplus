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
 * @file detail/tet_peel.hpp
 * @brief Tetrahedra put on the surface's awkward triangles before the rest is
 * meshed, so that what is left has a better surface.
 *
 * A tetrahedron on a triangle of the surface, a cap, takes that triangle off the
 * surface and leaves its three other facets there. With the right caps the mesher
 * never sees the triangle that gets it stuck. Two kinds:
 *
 *  - **Dents**, for a large triangle over a thin gap. A tetrahedron on it with
 *    dihedral angles of a degree is at least `tan(1 deg)` times the inradius high,
 *    and in a mesh as fine as the other side of the gap no single change of
 *    connectivity makes room for one. So the triangle gets a cap over its
 *    incentre, and so do the cap's three facets, until each has room for what
 *    follows. Where the gap is too low for a cap that is not flat, one is given up
 *    as flat, and lies so low that it takes no room from the others.
 *
 *  - **Ladders**, for a needle whose three corners are almost in line. Seen along
 *    it, a needle is a tiny segment between two half-lines that are longer by a
 *    ratio `R`. A triangle whose angles are `a` or more has sides that differ by no
 *    more than a factor of `sin(b) / sin(a)`, `b` being the angle between them, so
 *    the points around each end have to turn from the needle to the surface beside
 *    it in many small steps, each further out than the last by the same ratio. The
 *    ladder is that fan, once around either long side, joined to both ends of the
 *    needle.
 *
 * What is left is checked with `find_intersections`: caps that meet the surface, or
 * one another, are made smaller or left out.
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

struct TetPeelOptions {
    /// A triangle is dented where the gap over it is lower than so many times the
    /// least height of a tetrahedron on it that is not flat.
    double mRoom = 8.0;
    /// Lower than so many times, the dent's tetrahedron is given up as flat.
    double mFree = 3.0;
    /// How far a ladder goes out, of the needle's shorter part.
    double mReach = 0.03;
    /// The angle a ladder leaves beside the surface on either side (degrees).
    double mLeave = 20.0;
};

struct TetPeel {
    std::vector<Vec3> mPoints;                            ///< those given, then the caps'
    std::vector<std::array<std::int64_t, 3>> mTriangles;  ///< the surface that is left
    std::vector<std::int64_t> mSource;  ///< of each: the triangle given, or -1 for a cap's facet
    std::vector<std::array<std::int64_t, 4>> mCaps;  ///< positively oriented
    std::vector<std::int64_t> mCapOf;                ///< of each: the triangle given it is on
};

/// The pairs of triangles that cross, no more than @p Most (0: all of them).
std::vector<std::array<std::int64_t, 2>> tet_crossings(
    const std::vector<Vec3>& rPoints, const std::vector<std::array<std::int64_t, 3>>& rTriangles,
    std::int64_t Most);

/**
 * @brief Puts caps on those of @p rTriangles that @p rWanted marks and that need
 * them. The triangles are wound with their normal away from the inside, and no two
 * are on the same points.
 *
 * @return false when none got any.
 */
bool tet_peel(const std::vector<Vec3>& rPoints,
              const std::vector<std::array<std::int64_t, 3>>& rTriangles,
              const std::vector<std::uint8_t>& rWanted, const TetPeelOptions& rOptions,
              TetPeel& rOut);

/**
 * @brief Places for the top of a cap on triangle @p Of of a closed surface whose
 * triangles are wound with their normal away from the inside: the cap is not flat and
 * no other triangle runs into it. Those that leave the cap's three other facets the most
 * room to the surface come first, no two of them close to one another, @p Most at most.
 */
std::vector<Vec3> tet_cap_tops(const std::vector<Vec3>& rPoints,
                               const std::vector<std::array<std::int64_t, 3>>& rTriangles,
                               std::size_t Of, std::size_t Most);

/**
 * @brief The triangles of the surface at the flat tetrahedra, those of @p rFlat
 * that are not 0: the ones they are on, and the next one either way along the
 * normal of the largest facet.
 */
std::vector<std::uint8_t> tet_peel_wanted(
    const std::vector<Vec3>& rPoints, const std::vector<std::array<std::int64_t, 4>>& rTets,
    const std::vector<std::uint8_t>& rFlat,
    const std::vector<std::array<std::int64_t, 3>>& rTriangles);

}  // namespace meshioplusplus::detail
