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
 * @file detail/intrinsic_tri.hpp
 * @brief The intrinsic Delaunay triangulation of a triangle surface: edges are
 * flipped in the metric of their lengths alone (Bobenko and Springborn 2007;
 * Fisher et al. 2007), so no point moves, appears or changes its number, and
 * every interior edge ends with a non-negative cotangent weight.
 *
 * `make_intrinsic_delaunay` rewrites the triangles of a `SurfaceFem` in place:
 * corners, cotangents, doubled areas and the mean edge length. What reads
 * those (`surface_fem_assemble`) works unchanged; what reads `mPoints` must not
 * be handed the result, because a flipped edge is a geodesic across the old
 * triangles, not the segment between its end points (`intrinsic_layout` gives
 * a triangle's corners in its own plane instead).
 *
 * The result is a gluing of triangles, not a simplicial complex: two edges may
 * join the same two points and an edge may join a point to itself. An edge used
 * by one triangle (a boundary) or by more than two, and an edge across which a
 * non-orientable piece cannot be oriented, is never flipped.
 *
 * Serial, first in first out from the edges in `(lo, hi)` order, so the result
 * is the same on every backend. A **core-private** header (not installed).
 */

// System includes
#include <array>
#include <cstdint>
#include <vector>

// Project includes
#include "surface_fem.hpp"

namespace meshioplusplus {
namespace detail {

/// What `make_intrinsic_delaunay` did.
struct IntrinsicTriReport {
    std::int64_t mNumFlips = 0;
    /// Edges between two triangles, the ones that may be flipped.
    std::int64_t mNumInteriorEdges = 0;
    /// Edges of one triangle.
    std::int64_t mNumBoundaryEdges = 0;
    /// Edges of three or more triangles, or where the orientation conflicts.
    std::int64_t mNumFixedEdges = 0;
    /// Interior edges with a negative weight beyond the tolerance.
    std::int64_t mNumNegativeBefore = 0;
    std::int64_t mNumNegativeAfter = 0;
    /// The least interior weight `(cot a + cot b) / 2`; 0 without an interior edge.
    double mMinWeightBefore = 0.0;
    double mMinWeightAfter = 0.0;
    /// False when the flip cap stopped the loop.
    bool mConverged = true;
    /// Per triangle, the length of the side opposite each corner.
    std::vector<std::array<double, 3>> mLengths;
};

/**
 * @brief Make @p rFem's triangles intrinsically Delaunay (see the file comment).
 * @param MaxFlips the flip cap; 0 takes 10^8 plus 1000 per triangle.
 */
IntrinsicTriReport make_intrinsic_delaunay(SurfaceFem& rFem, std::int64_t MaxFlips = 0);

/// The corners of a triangle laid out in the plane z = 0: corner 0 at the
/// origin, corner 1 on the x axis at @p Length01, corner 2 above it.
std::array<std::array<double, 3>, 3> intrinsic_layout(const SurfaceFemTriangle& rTriangle,
                                                      double Length01);

}  // namespace detail
}  // namespace meshioplusplus
