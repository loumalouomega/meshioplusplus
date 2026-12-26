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
 * @file detail/voronoi_clip.hpp
 * @brief The Voronoi cells of the vertices of a tetrahedral mesh, clipped by the
 * mesh's skin and by the interfaces between its regions: `tet_to_poly`'s
 * `dual="voronoi"`.
 *
 * The design is `doc/voronoi_plan.md`. The skin is cut into the cells that meet
 * it, walking from each cell to its neighbours across each triangle (the walk
 * D.-M. Yan, W. Wang, B. Levy and Y. Liu describe in "Efficient computation of
 * clipped Voronoi diagram for mesh generation", Computer-Aided Design 45(4),
 * 2013); the rest follows from it:
 *
 *  - **Vertices are symbols.** A vertex of the result is an input vertex, a
 *    bisector on an edge of the skin, a Voronoi edge (three seeds) through a
 *    triangle of the skin, or a Voronoi vertex (a Delaunay tetrahedron). Each
 *    is named by what defines it, never found by its coordinates, so the faces
 *    on both sides of an edge share it by construction.
 *  - **The decisions are exact.** Which side of a bisector an input vertex, an
 *    edge's crossing or a triangle's crossing lies on, and which of two
 *    triangles a Voronoi edge meets first, are signs of polynomials of the
 *    coordinates: evaluated in doubles with a running error bound, then in
 *    expansions (`expansion.hpp`).
 *  - **There are no ties.** Where a sign is zero, the seeds' heights are raised
 *    by the infinitesimals `Dt3d` breaks its own ties with, the largest for the
 *    lexicographically greatest seed. Each of these polynomials is linear in
 *    the heights, so the sign is that of its first non-zero coefficient, and
 *    all of them together are the decisions of one diagram in general position.
 *    A circumcentre exactly on the skin, as every box has, needs no case.
 *  - **Inside is counted.** A Voronoi edge changes region at each triangle it
 *    crosses, so the regions of the Voronoi vertices follow from the crossings
 *    by walking along the edges from the outside. No point is located.
 *  - **Then what coincides is merged.** Vertices the perturbation had held
 *    apart become one, and faces left without an area go; an edge along such a
 *    face is cut at the vertices on it, in every face that has it, so the
 *    result stays conforming.
 *
 * Everything is numbered in a fixed order, so the output is identical across
 * backends and thread counts. A **core-private** header: nothing installed names
 * it.
 */

// System includes
#include <array>
#include <cstdint>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"

namespace meshioplusplus::detail {

/// The tetrahedra to take the cells of.
struct VoronoiClipInput {
    /// Every point; those no tetrahedron uses are no seeds.
    std::vector<Vec3> mPoints;
    /// The tetrahedra.
    std::vector<std::array<std::int64_t, 4>> mTets;
    /// The region of each, 0 and up.
    std::vector<std::int32_t> mRegion;
    /// The triangles between two regions, or a region and the outside.
    struct Skin {
        std::array<std::int64_t, 3> mNodes;  ///< its normal points out of `mBehind`
        std::int32_t mBehind;                ///< the region behind it
        std::int32_t mBefore;                ///< the region before it, -1 for none
        std::int64_t mTag;                   ///< triangles of one tag may share a face
    };
    std::vector<Skin> mSkin;
    /// Triangles of the skin next to each other share a face of a cell while
    /// the cosine of the angle between their normals is at least this.
    double mCosFlat = 1.0;
    /// Collapse the edges shorter than this share of the tetrahedra's median
    /// edge; 0 for none.
    double mCollapse = 0.0;
};

/// The clipped cells. Points: those of the input, then the new ones.
struct VoronoiClipCells {
    std::vector<Vec3> mNewPoints;
    /// What the data of each new point comes from: input points and weights
    /// that sum to 1 (a point of -1 has no weight).
    std::vector<std::array<std::int64_t, 4>> mSource;
    std::vector<std::array<double, 4>> mWeight;

    /// The faces, CSR over `mFaceNodes`, wound outward from `mFaceCell[0]`.
    std::vector<std::int64_t> mFaceStart{0};
    std::vector<std::int64_t> mFaceNodes;
    /// The cells on both sides; the second is -1 on the outside.
    std::vector<std::array<std::int64_t, 2>> mFaceCell;
    /// Of a face on the skin, its first triangle; -1 for the others.
    std::vector<std::int64_t> mFaceSkin;
    /// The triangles of the skin under each face, CSR.
    std::vector<std::int64_t> mSkinStart{0};
    std::vector<std::int64_t> mSkinOf;

    /// Per cell, ascending by (region, seed, part): its seed (an input point)
    /// and its region.
    std::vector<std::int64_t> mCellSeed;
    std::vector<std::int32_t> mCellRegion;

    /// Seeds with more than one cell: on an interface, or in several parts.
    std::int64_t mNumSplit = 0;
    /// Cells that are a second part (or more) of their seed's in one region.
    std::int64_t mNumParts = 0;
    std::int64_t mNumNonConvex = 0;
    std::int64_t mNumCollapsed = 0;
    /// The largest angle between a face and the line of its cells' seeds, less
    /// 90 degrees: 0 where every face is orthogonal.
    double mMaxTiltDeg = 0.0;
};

/**
 * @brief Clip the Voronoi cells of the mesh's vertices.
 * @throws std::invalid_argument when two vertices coincide, when coordinates are
 *         out of the predicates' range, or when the tetrahedra overlap.
 */
VoronoiClipCells voronoi_clip(const VoronoiClipInput& rIn);

}  // namespace meshioplusplus::detail
