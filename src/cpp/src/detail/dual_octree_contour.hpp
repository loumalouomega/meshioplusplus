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
 * @file detail/dual_octree_contour.hpp
 * @brief The level set of a field sampled at the corners of an adaptive
 * octree, by dual contouring.
 *
 * Ju, Losasso, Schaefer and Warren (SIGGRAPH 2002) emit one polygon per
 * *minimal* edge, an edge of a leaf that holds no smaller one, so leaves of
 * different sizes meet without a crack. Here that comes from the complex
 * itself: every leaf is a polyhedron whose faces are the minimal faces around
 * it, with the hanging corners on their edges, so the leaves form a conforming
 * complex, and `detail/dual_contour.hpp` contours it as it does any other. No
 * balance is needed; a leaf beside much smaller ones is a polyhedron with more
 * faces, and one the surface crosses several times has several vertices.
 *
 * Made for a caller that has a tree and values at its corners (screened
 * Poisson reconstruction, roadmap 17.2.1): build the complex, evaluate the
 * field at `Point(i)`, contour.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <array>
#include <cstdint>
#include <vector>

// Project includes (private, not installed)
#include "dual_contour.hpp"
#include "linear_octree.hpp"

namespace meshioplusplus::detail {

/// The leaves of an octree as polyhedra that meet face to face.
struct OctreeComplex {
    /// The corners of the leaves on the finest lattice, in lexicographic order.
    std::vector<std::array<std::int64_t, 3>> mCorners;
    /// Minimal faces with the leaves on both sides (-1 outside the forest).
    /// Only the faces and their owners are filled, which is what
    /// `dual_contour` reads.
    GlobalFaces mCells;
};

/// Build the complex of @p rTree, which need not be balanced.
OctreeComplex octree_complex(const LinearOctree& rTree);

/**
 * @brief The part of the complex a level set needs, much smaller.
 * @param Corners the corners of the leaves marked, in lexicographic order.
 * @param rValues the values at them; a face with one sign is left out.
 * @param rMark per leaf, whether it gives its faces. Mark every leaf that owns
 *        a face the level set crosses: when the value at a hanging corner is
 *        the mean of the corners it hangs on, those with corners of both signs.
 */
OctreeComplex octree_complex(const LinearOctree& rTree,
                             std::vector<std::array<std::int64_t, 3>> Corners,
                             const std::vector<double>& rValues, const std::vector<char>& rMark);

/// A contoured octree.
struct OctreeContour {
    DualContour mContour;
    std::vector<Vec3> mPoints;
    DualContourFaces mFaces;
};

/**
 * @brief Contour the zero level of @p rValues, one per corner of
 * @p rComplex.
 * @param rOrigin,Step the position of the finest lattice.
 * @param pGradients the field's gradient at the corners; null takes it from
 *        the values.
 * @param Rank what counts as a crease; see `quadric_minimise`.
 */
OctreeContour dual_octree_contour(const LinearOctree& rTree, const OctreeComplex& rComplex,
                                  const Vec3& rOrigin, double Step,
                                  const std::vector<double>& rValues,
                                  const std::vector<Vec3>* pGradients = nullptr,
                                  double Rank = 0.02);

}  // namespace meshioplusplus::detail
