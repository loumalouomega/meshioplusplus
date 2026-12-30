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
 * @file detail/surface_distance.hpp
 * @brief The signed-distance kernel: a triangle soup, its pseudonormal tables,
 * a bounding-volume-hierarchy accelerator, and the nearest-point query over them.
 *
 * `operations/sdf.cpp` is the driver; everything geometric lives here so that it
 * can be tested against closed-form distance fields with no grid, no mesh
 * generation and no binding in the way.
 *
 * ### The accelerator is a BVH, and it is unobservable
 *
 * Every comparison the nearest-triangle search makes is totally ordered --
 * `(distance squared, triangle id)` -- so its answer is the minimum over every
 * triangle, whatever the accelerator visits and in what order. Until ABI 40
 * the accelerator was a uniform bucket grid searched in Chebyshev shells, kept
 * over a BVH because a BVH's visit order was thought to make the
 * equidistant-triangle tie-break observable; the total order answers that, and
 * measured on the same queries a bounding-volume hierarchy of axis-aligned
 * boxes was 2 to 4 times faster than even the grid with an occupancy pyramid
 * over it, its build included (roadmap 5.3, `doc/benchmarks.md`). The grid's
 * bound is a cell's, so a point far from the surface still visits every
 * bucket of a patch around its nearest one; a box is as tight as its
 * triangles. `SurfaceDistanceOptions::mGridCellSize` sized the grid's buckets
 * and is accepted and ignored since. `test_surface_distance.cpp` compares the
 * search with a scan of every triangle, bit for bit, ties included.
 *
 * ### The sign
 *
 * `closest_point_on_triangle` reports which feature of the triangle the nearest
 * point lies on, and that selects the normal:
 *
 *  - face   -> the triangle's own normal;
 *  - edge   -> the sum of the two incident triangles' unit normals;
 *  - vertex -> the angle-weighted sum of the incident triangles' unit normals.
 *
 * Using the nearest *triangle's* normal in all three cases is the classic bug:
 * exactly right on convex geometry, exactly wrong on the concave side of every
 * crease, and it renders beautifully either way.
 *
 * Building those tables is the one place with a floating-point ordering hazard,
 * because summing unit normals in a non-deterministic order changes the last
 * bits and a last-bit change can flip a sign at a near-tangent query point. The
 * tables are therefore accumulated by a **serial** pass in ascending
 * (triangle, corner) order -- the phase-split idiom `surface.cpp` uses.
 */

// System includes
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/point_triangle.hpp"
#include "meshioplusplus/operations/sdf.hpp"

namespace meshioplusplus {
namespace detail {

/**
 * @brief A surface reduced to triangles, with each triangle remembering which
 * input cell it came from.
 *
 * The provenance matters because `sdf:closest_cell` must name a cell of the
 * mesh the caller passed in, not of a triangulation they never saw.
 */
struct TriangleSoup {
    /// Corner coordinates, three per triangle, in `(a, b, c)` order.
    std::vector<Vec3> mCorners;
    /// Per triangle, the global (block-major) index of the input cell it came from.
    std::vector<std::int64_t> mSourceCell;
    /// Per triangle, the three vertex ids -- the INPUT MESH's own point ids.
    /// `build_triangle_soup` does not weld: it copies every mesh point verbatim,
    /// so `mPoints[i]` is mesh point `i`, index for index, orphans included.
    /// Two coincident-but-distinct points therefore read as two vertices here,
    /// which is why an edge between them counts as a boundary edge and why
    /// `repair` offers `mWeldTolerance` to merge points before it looks at
    /// orientation or holes.
    std::vector<std::array<std::int64_t, 3>> mVertices;
    /// Every input point, in the input's own order (see `mVertices`).
    std::vector<Vec3> mPoints;

    std::size_t NumTriangles() const { return mSourceCell.size(); }
};

/**
 * @brief Reduce a surface mesh to a triangle soup.
 * @param rSurface the mesh; `triangle` blocks are taken as they are, `quad` and
 *        rectangular `polygon` blocks are fanned exactly as
 *        `convert_cells(Simplexify)` fans them so the two cannot disagree.
 * @param rRegion restrict to this named `Cell` region; empty takes everything.
 * @throws std::invalid_argument on a 3-D or polyhedron block (pointing at
 *         `extract_surface`), on a higher-order block (pointing at `linearize`),
 *         and on an unknown region name.
 */
MESHIOPLUSPLUS_API TriangleSoup build_triangle_soup(const Mesh& rSurface,
                                                    const std::string& rRegion);

/// An undirected edge, as the sorted pair of its endpoints' vertex ids.
using SurfaceEdgeKey = std::array<std::int64_t, 2>;

/// Hash for `SurfaceEdgeKey`, the `GridKeyHash` mixing constant and shape.
struct SurfaceEdgeKeyHash {
    std::size_t operator()(const SurfaceEdgeKey& rKey) const {
        std::size_t h = 0;
        for (std::int64_t v : rKey)
            h ^= std::hash<std::int64_t>{}(v) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        return h;
    }
};

/**
 * @brief What one undirected edge of a soup is used by.
 *
 * `mUsed` is how many triangles reference the edge and `mForward` how many
 * traverse it low->high. A consistently wound closed surface has `mUsed == 2`
 * and `mForward == 1` on every edge: the two triangles walk their shared edge
 * in opposite directions, which is exactly what "they agree about which side
 * is out" means. `mUsed == 1` is a boundary edge, `mUsed > 2` non-manifold,
 * and `mUsed == 2 && mForward != 1` a wound-the-same-way pair.
 *
 * `mFirstTriangle` is the lowest-indexed triangle using the edge, which is
 * what lets a caller walk the face dual without building a second incidence
 * structure.
 */
struct SurfaceEdgeRecord {
    std::int64_t mUsed = 0;
    std::int64_t mForward = 0;
    std::int64_t mFirstTriangle = -1;
};

/**
 * @brief Every undirected edge of a soup, with its use record, **sorted by key**
 * (binary-search it with `std::lower_bound` on `.first`). A sorted vector, not
 * an `unordered_map`, since v16.16.0 (ABI 18): it is built by a parallel sort
 * of (edge, triangle corner) records, with exactly the counts and first
 * triangles the serial map insert gave.
 */
using SurfaceEdgeMap = std::vector<std::pair<SurfaceEdgeKey, SurfaceEdgeRecord>>;

/**
 * @brief The per-edge use record of a soup.
 *
 * `soup_quality` is a fold over this, and it is what a reorientation BFS walks
 * and what a boundary-loop walk starts from -- so the three cannot disagree
 * about what a boundary edge is. Hoisted out of `soup_quality`'s body, which
 * built exactly this map and then discarded it.
 */
MESHIOPLUSPLUS_API SurfaceEdgeMap build_surface_edges(const TriangleSoup& rSoup);

/// The four edge defect counts of a soup, and the resulting verdict.
MESHIOPLUSPLUS_API SurfaceQuality soup_quality(const TriangleSoup& rSoup);

/// `soup_quality` over an edge map the caller already built for @p rSoup with
/// `build_surface_edges` (v16.18.0), so it is not built twice.
MESHIOPLUSPLUS_API SurfaceQuality soup_quality(const TriangleSoup& rSoup,
                                               const SurfaceEdgeMap& rEdges);

/**
 * @brief One node of a `SurfaceBvh`, in preorder: the left child is the next
 * node and the right child `mRight` (-1 for a leaf, whose triangles are
 * `mOrder[mBegin, mBegin + mCount)`); the box bounds every corner below it.
 */
struct SurfaceBvhNode {
    Vec3 mLo{0.0, 0.0, 0.0};
    Vec3 mHi{0.0, 0.0, 0.0};
    std::int64_t mBegin = 0;
    std::int64_t mCount = 0;
    std::int64_t mRight = -1;
};

/**
 * @brief The nearest-triangle accelerator (since ABI 40): a binary tree of
 * axis-aligned boxes over the triangles, sorted by the Morton key of their
 * bounding-box centres (ties by triangle id) and split at the median count, so
 * its shape depends on the triangles alone, never on the thread count.
 */
struct SurfaceBvh {
    /// Soup triangle ids in leaf order.
    std::vector<std::int64_t> mOrder;
    /// The nodes in preorder; node 0 is the root (empty for an empty soup).
    std::vector<SurfaceBvhNode> mNodes;
};

/**
 * @brief A soup prepared for querying: the accelerator plus the normal tables.
 *
 * Held by value and moved; building one is O(triangles) and is paid once per
 * call rather than once per query, which is why the public API is a batch one.
 */
struct DistanceQuery {
    const TriangleSoup* mpSoup = nullptr;
    /// The bounding-volume hierarchy over the triangles. A frozen bucket grid
    /// (`BucketTable`, ABI 23) until ABI 40; see the file comment.
    SurfaceBvh mBvh;
    /// Per triangle, its unnormalized normal (`cross(ab, ac)`).
    std::vector<Vec3> mFaceNormal;
    /// Per welded vertex, the weighted sum of incident unit face normals.
    std::vector<Vec3> mVertexNormal;
    /// Per triangle corner -- entry `3 t + i` is triangle `t`'s edge from
    /// corner `i` to corner `i + 1` -- the index of that edge's normal in
    /// `mEdgeNormals`, or -1 when no non-degenerate triangle uses the edge.
    /// (Before v16.16.0, ABI 18: a hash map keyed by the edge.)
    std::vector<std::int64_t> mEdgeOfCorner;
    /// Per edge used by a non-degenerate triangle, the sum of its incident unit
    /// face normals, added in ascending (triangle, corner) order.
    std::vector<Vec3> mEdgeNormals;
};

/// Build the accelerator and normal tables for @p rSoup.
MESHIOPLUSPLUS_API DistanceQuery build_distance_query(const TriangleSoup& rSoup,
                                                      const SurfaceDistanceOptions& rOptions);

/// What a single query point resolved to.
struct DistanceHit {
    double mSignedDistance = 0.0;   ///< Negative inside, per the usual convention.
    std::int64_t mSourceCell = -1;  ///< Nearest input cell, or -1 outside the band.
    bool mInBand = true;            ///< False when the value was clamped to the band.
};

/**
 * @brief Distances from @p rPoints to the soup @p rQuery was built from.
 *
 * Parallel over query points, which are independent; each point's own search is
 * serial and totally ordered, so the result does not depend on thread count.
 */
MESHIOPLUSPLUS_API std::vector<DistanceHit> query_distances(const DistanceQuery& rQuery,
                                                            const std::vector<Vec3>& rPoints,
                                                            const SurfaceDistanceOptions& rOptions);

/// What `query_closest_points` resolved a single query point to. A new,
/// additive type (Tier C) rather than a field added to `DistanceHit` -- see
/// that function's own doc comment for why.
struct ClosestPointHit {
    Vec3 mPoint{0.0, 0.0, 0.0};     ///< The nearest point on the soup.
    double mDistance = 0.0;         ///< Its distance from the query (unsigned).
    std::int64_t mSourceCell = -1;  ///< The input cell it came from, or -1 (empty soup only).
    bool mFound = false;            ///< False only when the soup has no triangles at all.
};

/**
 * @brief The actual nearest POINT on the soup to each of @p rPoints, not just
 * its distance.
 *
 * `query_distances`'s own `PointTriangleHit` already computes this internally
 * (`best_hit.mPoint`) and then discards it, keeping only the distance and the
 * sign -- which is all `sample_distance`/`distance_to_surface` ever needed.
 * `remesh_volume`'s warp step is the first caller that needs the point itself
 * (to move a lattice vertex onto the surface, not merely learn how far it
 * is), hence this sibling function rather than growing `DistanceHit`, whose
 * layout is an ABI boundary (`doc/abi.md`) this header already participates
 * in. Both functions share the identical nearest-triangle search
 * (`sd_nearest_triangle`, private to `surface_distance.cpp`) so they cannot
 * disagree about which triangle is nearest.
 *
 * No banding and no sign here -- a warp threshold is the caller's own
 * decision (`remesh_volume.cpp`'s own threshold, compared against
 * `mDistance` after the fact), and a warp target has no notion of inside or
 * outside to report.
 *
 * @param rQuery the accelerator built by `build_distance_query`.
 * @param rPoints the query points.
 * @return one hit per query point, `mFound == false` only when the soup this
 *         query was built from has no triangles (impossible in practice,
 *         since `build_distance_query` itself refuses an empty soup, but the
 *         field exists so a caller need not assume).
 */
MESHIOPLUSPLUS_API std::vector<ClosestPointHit> query_closest_points(
    const DistanceQuery& rQuery, const std::vector<Vec3>& rPoints);

/// What `query_surface_projections` resolved a single query point to. A
/// second additive sibling (Tier C), for the same reason `ClosestPointHit` is
/// one: `ClosestPointHit`'s layout is installed-header state, and `shrinkwrap`
/// needs three things it does not carry -- the soup-local triangle, the
/// feature the hit landed on, and that feature's pseudonormal.
struct SurfaceProjection {
    Vec3 mPoint{0.0, 0.0, 0.0};  ///< The nearest point on the soup.
    /// The UNNORMALIZED pseudonormal of the hit FEATURE, read straight from
    /// the `DistanceQuery` tables: the face's cross product for a face hit, the
    /// sum of the two incident unit normals for an edge hit, the weighted sum
    /// of the incident unit normals for a vertex hit. Zero only when every
    /// triangle touching the feature is degenerate.
    Vec3 mNormal{0.0, 0.0, 0.0};
    double mDistance = 0.0;                            ///< Its distance from the query (unsigned).
    std::int64_t mTriangle = -1;                       ///< The soup-local triangle the hit is on.
    std::int64_t mSourceCell = -1;                     ///< The input cell it came from.
    TriangleFeature mFeature = TriangleFeature::Face;  ///< Which feature was nearest.
    bool mFound = false;  ///< False only when the soup has no triangles at all.
};

/**
 * @brief The nearest point on the soup to each of @p rPoints, together with
 * the feature it lies on and that feature's pseudonormal.
 *
 * `shrinkwrap`'s primitive. It runs the identical `sd_nearest_triangle` search
 * `query_distances`/`query_closest_points` run and reads the feature normal
 * through the same lookup `query_distances`' pseudonormal sign uses
 * (`sd_feature_normal`), so the three cannot disagree about which triangle is
 * nearest or which way its feature faces. The normal is the FEATURE's -- at an
 * edge or vertex hit the offset surface's normal is the bisector, which is a
 * property of the feature and not of whichever of the equidistant triangles
 * won the tie-break -- and it is returned unnormalized so a caller can tell a
 * degenerate feature (zero) from a genuine direction.
 */
MESHIOPLUSPLUS_API std::vector<SurfaceProjection> query_surface_projections(
    const DistanceQuery& rQuery, const std::vector<Vec3>& rPoints);

/// Which soup triangles query @p Query (an index into the points) may land
/// on; see `query_surface_projections_filtered`.
using TriangleFilter = std::function<bool(std::size_t Query, std::int64_t Triangle)>;

/**
 * @brief `query_surface_projections` over only the triangles @p rAccept
 * accepts for each query, and only within @p MaxDistance.
 *
 * The nearest accepted triangle under the same total order (distance squared,
 * then triangle id), so the result does not depend on the accelerator's visit
 * order either; a filter that accepts everything gives exactly what
 * `query_surface_projections` gives. A query whose every accepted triangle is
 * farther than @p MaxDistance (or that has none) comes back with `mFound`
 * false. `deviation`'s far-side rule (a nearest triangle whose normal turns
 * away from the query's is skipped, so a thin wall is not measured to its back
 * face) and `thickness`'s sphere method (the facet's own neighbourhood
 * excluded) are its callers.
 */
MESHIOPLUSPLUS_API std::vector<SurfaceProjection> query_surface_projections_filtered(
    const DistanceQuery& rQuery, const std::vector<Vec3>& rPoints, const TriangleFilter& rAccept,
    double MaxDistance);

}  // namespace detail
}  // namespace meshioplusplus
