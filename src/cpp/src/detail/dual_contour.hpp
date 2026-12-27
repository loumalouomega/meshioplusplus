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
 * @file detail/dual_contour.hpp
 * @brief Dual contouring of a field on any conforming complex of polyhedra:
 * one vertex per cell and surface component, one polygon per interior edge
 * whose ends differ in sign.
 *
 * Ju, Losasso, Schaefer and Warren, "Dual contouring of Hermite data",
 * SIGGRAPH 2002, with one vertex per *component* of the surface in a cell
 * (Nielson, "Dual marching cubes", IEEE Visualization 2004; Schaefer, Ju and
 * Warren, "Manifold dual contouring", IEEE TVCG 13(3), 2007).
 *
 * **The components need no case table.** On each face the crossed edges are
 * paired into arcs, once for both cells of the face. In a cell whose faces are
 * wound outward each crossed edge is walked up (from the negative node to the
 * other) by one of its two faces and down by the other, so the arcs, directed
 * from the edge walked up to the edge walked down, form a permutation; its
 * cycles are the components. This holds for any polyhedron, so a grid, a
 * mixed mesh and an octree with hanging nodes (`dual_octree_contour.hpp`) go
 * through the same code.
 *
 * **The result is a manifold by construction.** Around a vertex the polygons
 * follow the cycle of arcs of its component: one fan. Across an arc lie the
 * polygons of its two edges, so an edge of the output is shared by two
 * polygons unless two arcs join the same two components, which happens when a
 * component of each cell passes twice through their common face (cases 16 and
 * 19 of marching cubes back to back). Such arcs get a vertex of their own
 * between their two crossings, and the polygons beside them one more corner.
 * That vertex takes the place of the clustering test of Schaefer et al.: it
 * works for every cell shape and is never needed on a surface the grid
 * resolves.
 *
 * An edge on the boundary of the complex has no ring of cells and gives no
 * polygon: the surface ends in the centres of the boundary cells.
 *
 * A node whose value is exactly zero is on the positive side, as in
 * `detail/marching.hpp`. Everything is numbered by sorted keys, so the output
 * is identical across backends and thread counts.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <vector>

// Project includes
#include "meshioplusplus/detail/face_mesh.hpp"
#include "meshioplusplus/detail/geometry.hpp"

namespace meshioplusplus::detail {

/// The topology of a dual contour. Offsets are CSR, with one entry more than
/// there are rows.
struct DualContour {
    /// The crossed edges `{lo, hi}` (node ids, `lo < hi`), ascending.
    std::vector<std::array<std::int64_t, 2>> mCrossings;
    /// The cell of each vertex, ascending; a vertex on an arc has the cell on
    /// one side of it, and comes after all the others.
    std::vector<std::int64_t> mVertexCell;
    /// The crossings around each vertex: the cycle of its component, or the
    /// two ends of its arc.
    std::vector<std::int64_t> mVertexStart{0};
    std::vector<std::int64_t> mVertexCrossings;
    /// The polygons, in the order of the edges they cross, wound so that the
    /// normal points toward the increasing field.
    std::vector<std::int64_t> mPolygonStart{0};
    std::vector<std::int64_t> mPolygonVertices;
    std::vector<std::int64_t> mPolygonCrossing;
    /// Vertices added on arcs to keep the surface a manifold.
    std::int64_t mNumArcVertices = 0;
    /// Crossed edges on the boundary of the complex, which have no polygon.
    std::int64_t mNumOpen = 0;

    std::size_t NumVertices() const { return mVertexCell.size(); }
    std::size_t NumPolygons() const { return mPolygonCrossing.size(); }
};

/**
 * @brief Contour the zero level of @p rValues on the complex @p rCells.
 *
 * Of @p rCells the faces with their owner and neighbour are read (each face
 * wound out of its owner); every edge must be shared by all faces that touch
 * it, so a hanging node is a node of every face it lies on.
 */
DualContour dual_contour(const GlobalFaces& rCells, const std::vector<double>& rValues);

/**
 * @brief A vector per node taken to the crossings: linear along each crossed
 * edge, at the point where the field, linear too, is zero. The nodes'
 * positions give the crossings themselves.
 */
std::vector<Vec3> dual_contour_at_crossings(const DualContour& rContour,
                                            const std::vector<double>& rValues,
                                            const std::vector<Vec3>& rNodal);

/// Where the edges cross the surface, and the field's gradient there.
struct DualContourHermite {
    std::vector<Vec3> mAt;
    std::vector<Vec3> mNormals;
};

/**
 * @brief The crossings from the values *and* the gradients at both ends of
 * each edge (Hermite data), where `dual_contour_at_crossings` takes the field
 * to be linear.
 *
 * Between two ends whose gradients turn by more than 30 degrees the field is
 * taken to have a crease: its two tangent planes meet inside the edge, the
 * zero lies on one of them, and the crossing and the normal are that plane's.
 * Elsewhere, and where the planes contradict the values, the crossing is the
 * linear one, with the gradients' interpolation as the normal: on a curved
 * surface its error and that of the least-squares vertex have opposite signs,
 * so a better crossing would give a worse vertex.
 */
DualContourHermite dual_contour_hermite(const DualContour& rContour,
                                        const std::vector<double>& rValues,
                                        const std::vector<Vec3>& rPoints,
                                        const std::vector<Vec3>& rGradients);

/**
 * @brief The field's gradient at every crossing, from the values alone: at
 * each end the least-squares fit over the edges of the complex that meet
 * there (exact for a linear field), then linear along the edge. Zero where the
 * neighbours do not span space.
 */
std::vector<Vec3> dual_contour_gradients(const DualContour& rContour, const GlobalFaces& rCells,
                                         const std::vector<Vec3>& rPoints,
                                         const std::vector<double>& rValues);

/// Moves a vertex of @p Cell from the first point, inside the cell, toward the
/// second as far as the cell reaches.
using DualContourClamp = std::function<Vec3(std::int64_t Cell, const Vec3&, const Vec3&)>;

/**
 * @brief Place the vertices: each at the least-squares meeting point of the
 * planes through its crossings (`quadric_minimise` from the mean of the
 * crossings), held in its cell by @p rClamp. With @p Slide, a vertex on a
 * crease whose point leaves the cell goes along the crease back into it.
 * @param rNormals the direction of the field's gradient at each crossing, of
 *        any length; a zero vector contributes no plane.
 * @param Rank as for `quadric_minimise`: what counts as a crease.
 * @param pCrease receives each vertex's crease (unit), zero for one on none.
 */
std::vector<Vec3> dual_contour_place(const DualContour& rContour,
                                     const std::vector<Vec3>& rCrossings,
                                     const std::vector<Vec3>& rNormals, double Rank,
                                     const DualContourClamp& rClamp, bool Slide = false,
                                     std::vector<Vec3>* pCrease = nullptr);

/// Replace every polygon that is neither a triangle nor a quadrilateral by
/// triangles: the fan with the best least angle, or, where one of its
/// diagonals is already an edge of the surface, a fan round a new vertex.
/// @p rPoints receives the new vertices.
struct DualContourFaces {
    /// Corners, 3 or 4 per face; the fourth is -1 for a triangle.
    std::vector<std::array<std::int64_t, 4>> mFaces;
    /// The crossing each face belongs to.
    std::vector<std::int64_t> mCrossing;
    /// For each vertex added, the polygon it is the centre of.
    std::vector<std::int64_t> mCentreOf;
};
DualContourFaces dual_contour_faces(const DualContour& rContour, std::vector<Vec3>& rPoints);

/// What `dual_contour_uncross` did.
struct DualContourUncrossed {
    std::int64_t mNumPulled = 0;         ///< vertices drawn back
    std::int64_t mNumCrossingFaces = 0;  ///< faces that still pass through others
};

/**
 * @brief Take back the vertices of faces that pass through each other.
 *
 * A vertex held inside its cell can still fold the faces around it when the
 * cell holds a corner sharper than itself. The vertices of every face that
 * meets another away from a shared corner go half way to the mean of their
 * crossings, then half of the rest, and at the fourth time all the way, until
 * no face crosses another or no vertex is left to move. The faces are tested
 * exactly, as `find_intersections` tests them, a quadrilateral cut from its
 * first corner; one that folds over its diagonal is cut along the other first,
 * its corners turned by one.
 *
 * With @p rCrease (`dual_contour_place`'s), a vertex on a crease goes to the
 * point of the crease nearest to its crossings first, which leaves it on the
 * crease; it does not count as drawn back. @p rPoints holds the vertices of @p rContour on input
 * and those of the faces on output; where nothing crosses the result is `dual_contour_faces`' own.
 */
DualContourFaces dual_contour_uncross(const DualContour& rContour,
                                      const std::vector<Vec3>& rCrossings,
                                      std::vector<Vec3>& rPoints, DualContourUncrossed& rReport,
                                      const std::vector<Vec3>& rCrease = {});

}  // namespace meshioplusplus::detail
