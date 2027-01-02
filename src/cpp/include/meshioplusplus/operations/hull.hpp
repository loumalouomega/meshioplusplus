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
 * @file operations/hull.hpp
 * @brief The convex hull and the Delaunay triangulations, planar and spatial,
 * of a point set (roadmap 7.5.1 and 23.2): scattered points from an `xyz`,
 * `pcd` or `ply` scan turned into a footprint, a closed hull, a terrain or a
 * body.
 *
 * They read the mesh's points (its cells are ignored, but for the `line` cells
 * `delaunay_2d` is asked to recover), and every decision is one of the exact
 * predicates of `detail/predicates.hpp`, so the result depends on the
 * coordinates alone and is the same on every platform.
 *
 * - `convex_hull(mesh, {dimension})`: in 3-D (quickhull, C. B. Barber, D. P.
 *   Dobkin and H. Huhdanpaa, ACM TOMS 22(4), 1996, with exact `orient3d`
 *   visibility), a closed `triangle` surface wound outward; in 2-D (Andrew's
 *   monotone chain over the `x, y` coordinates with exact `orient2d`), a
 *   counter-clockwise closed `line` loop. Only the extreme points are
 *   vertices: a point on a facet or an edge is not. The output holds the hull
 *   vertices alone, in ascending input order, with their point data gathered
 *   and `hull:point_id` (Int64) naming the input point each came from; field
 *   data rides along. `dimension` 0 picks 2-D for 2-D points and for 3-D
 *   points whose `z` are all equal, else 3-D. Coplanar 3-D points and
 *   collinear 2-D ones span no hull and are refused by name.
 * - `delaunay_2d(mesh)`: the Delaunay triangulation of the points' `x, y`
 *   (the constrained triangulation of `detail/cdt2d.hpp` with the convex hull's
 *   edges as its only constraints, which are Delaunay edges, so the result is
 *   the Delaunay triangulation; among cocircular points the choice is
 *   deterministic). The output keeps every input point, its coordinates
 *   (a terrain keeps its `z`) and its point data, with one counter-clockwise
 *   `triangle` block; a point that coincides in `x, y` with an earlier one is
 *   in no triangle (`mNumDuplicates`). Fewer than three distinct points, or
 *   collinear ones, are refused by name.
 * - `delaunay_2d(mesh, options)`: the same, then in this order: the mesh's
 *   `line` cells recovered as edges, the triangles whose circumradius exceeds
 *   `alpha` taken away (H. Edelsbrunner and E. P. Muecke, "Three-dimensional
 *   alpha shapes", ACM Trans. Graph. 13(1), 1994, in the plane), and what is
 *   left refined to `min_angle` and `max_size` (Ruppert's algorithm,
 *   `Cdt2d::Refine`), the points added taking interpolated `z` and data.
 * - `delaunay_3d(mesh, {alpha})`: the Delaunay tetrahedra of the points
 *   (`detail/dt3d.hpp`: Bowyer-Watson insertion with exact predicates;
 *   cospherical points by the symbolic perturbation of Devillers and Teillaud,
 *   so the tetrahedra are unique, never flat, and do not depend on the order
 *   of the points). The output keeps every input point and its data, with one
 *   positively oriented `tetra` block. With `alpha` > 0 only the tetrahedra of
 *   circumradius at most `alpha` stay, so a cloud gives a body rather than its
 *   hull. Points that all lie in one plane are refused by name.
 *
 * Coordinates must be finite; the triangulations also need each within the
 * exact range of `detail::cdt2d_in_range` (zero, or a magnitude in
 * [2^-128, 2^128]). Sequential and deterministic.
 */

// System includes
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {

/// Point data on a hull: Int64, the input point each hull vertex is.
inline constexpr const char* kHullPointIdName = "hull:point_id";

/// What `convex_hull` builds.
struct ConvexHullOptions {
    /// 2 (the hull of the `x, y` coordinates), 3, or 0 to decide from the
    /// points (see the file comment).
    std::int32_t mDimension = 0;
};

/// What `convex_hull` built.
struct ConvexHullResult {
    /// The hull: a `triangle` surface (3-D) or a `line` loop (2-D).
    Mesh mMesh;
    /// The dimension used, 2 or 3.
    std::int32_t mDimension = 0;
    /// Hull vertices (extreme points).
    std::int64_t mNumVertices = 0;
    /// Triangles (3-D) or edges (2-D).
    std::int64_t mNumFacets = 0;
    /// 2-D: the enclosed area; 3-D: the surface area.
    double mArea = 0.0;
    /// 3-D: the enclosed volume; 2-D: 0.
    double mVolume = 0.0;
    /// 2-D: the perimeter; 3-D: 0.
    double mPerimeter = 0.0;
};

/**
 * @brief The convex hull of a mesh's points (see the file comment).
 * @throws std::invalid_argument on a non-finite coordinate, a dimension other
 *         than 0, 2 or 3, 1-D points, too few distinct points, or points that
 *         span no hull (collinear in 2-D, coplanar in 3-D).
 */
MESHIOPLUSPLUS_API ConvexHullResult convex_hull(const Mesh& rMesh,
                                                const ConvexHullOptions& rOptions = {});

/// What `delaunay_2d` built.
struct Delaunay2dResult {
    /// Every input point, one `triangle` block.
    Mesh mMesh;
    std::int64_t mNumTriangles = 0;
    /// Points coinciding in `x, y` with an earlier point (in no triangle).
    std::int64_t mNumDuplicates = 0;
    /// Points on the convex hull's boundary (its vertices and the points
    /// on its edges).
    std::int64_t mNumBoundary = 0;
};

/**
 * @brief The Delaunay triangulation of a mesh's points in the `x, y` plane
 * (see the file comment).
 * @throws std::invalid_argument on a non-finite or out-of-range coordinate,
 *         1-D points, fewer than three distinct points, or collinear points.
 */
MESHIOPLUSPLUS_API Delaunay2dResult delaunay_2d(const Mesh& rMesh);

/// What the second overload of `delaunay_2d` does besides triangulating; the
/// defaults do nothing more.
struct Delaunay2dOptions {
    /// Keep only the triangles of circumradius at most this; 0 keeps all.
    double mAlpha = 0.0;
    /// Recover the mesh's `line` cells as edges.
    bool mConstraints = false;
    /// Refine until no angle is under this many degrees (at most 60); 0 does not.
    double mMinAngle = 0.0;
    /// Refine until no edge is longer than this; 0 does not.
    double mMaxSize = 0.0;
    /// The most points the refinement may add.
    std::int64_t mMaxPoints = 1000000;
};

/// What `delaunay_2d` built with options.
struct Delaunay2dOptionsResult {
    /// Every input point then the added ones, one `triangle` block and, with
    /// `mConstraints`, one `line` block: the recovered edges, in pieces where a
    /// point lies on them.
    Mesh mMesh;
    std::int64_t mNumTriangles = 0;
    std::int64_t mNumDuplicates = 0;
    /// Points on the boundary of the triangles kept.
    std::int64_t mNumBoundary = 0;
    /// Triangles `mAlpha` took away.
    std::int64_t mNumTrimmed = 0;
    /// Distinct input points in no triangle.
    std::int64_t mNumUnused = 0;
    /// Edges of the `line` block.
    std::int64_t mNumConstraintEdges = 0;
    /// Points the refinement added.
    std::int64_t mNumAdded = 0;
    /// Triangles still past `mMinAngle` or `mMaxSize`: because a small angle of
    /// the outline or of the constraints forces them, and otherwise (the
    /// budget of points).
    std::int64_t mNumForced = 0;
    std::int64_t mNumUnresolved = 0;
    /// The least angle, in degrees, and the longest edge of the result.
    double mLeastAngle = 0.0;
    double mLongestEdge = 0.0;
    /// What was asked for and not reached, in words.
    std::vector<std::string> mWarnings;
};

/**
 * @brief `delaunay_2d` with options (see the file comment).
 * @throws std::invalid_argument also on an option out of range, a `line` cell
 *         that crosses another or names a point out of range, and an `alpha`
 *         that keeps no triangle.
 */
MESHIOPLUSPLUS_API Delaunay2dOptionsResult delaunay_2d(const Mesh& rMesh,
                                                       const Delaunay2dOptions& rOptions);

/// What `delaunay_3d` builds.
struct Delaunay3dOptions {
    /// Keep only the tetrahedra of circumradius at most this; 0 keeps all.
    double mAlpha = 0.0;
};

/// What `delaunay_3d` built.
struct Delaunay3dResult {
    /// Every input point, one `tetra` block.
    Mesh mMesh;
    std::int64_t mNumTetrahedra = 0;
    /// Points coinciding with an earlier point (in no tetrahedron).
    std::int64_t mNumDuplicates = 0;
    /// Tetrahedra `mAlpha` took away, and the distinct points left in none.
    std::int64_t mNumTrimmed = 0;
    std::int64_t mNumUnused = 0;
    /// Triangles of the convex hull, as the tetrahedra cut it.
    std::int64_t mNumHullFacets = 0;
    /// Triangles of the boundary of the tetrahedra kept, and its edges that
    /// one, or more than two, of them share.
    std::int64_t mNumBoundaryFacets = 0;
    std::int64_t mNumOpenEdges = 0;
    std::int64_t mNumNonManifoldEdges = 0;
    /// The volume of the tetrahedra kept.
    double mVolume = 0.0;
    std::vector<std::string> mWarnings;
};

/**
 * @brief The Delaunay tetrahedra of a mesh's points (see the file comment).
 * @throws std::invalid_argument on a non-finite or out-of-range coordinate,
 *         points without three coordinates, points that all lie in one plane
 *         (naming `delaunay_2d`), a negative or non-finite `alpha`, or one that
 *         keeps no tetrahedron.
 */
MESHIOPLUSPLUS_API Delaunay3dResult delaunay_3d(const Mesh& rMesh,
                                                const Delaunay3dOptions& rOptions = {});

}  // namespace meshioplusplus
