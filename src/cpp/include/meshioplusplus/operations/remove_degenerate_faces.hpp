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
#pragma once

/**
 * @file operations/remove_degenerate_faces.hpp
 * @brief Remove needles and caps from a surface by collapsing and flipping edges.
 *
 * A *needle* has a shortest edge below a fraction of its longest; a *cap* has an
 * angle near 180 degrees. Both spoil what is computed on the surface though it is
 * closed and correct. After the classification of Botsch and Kobbelt, "A Robust
 * Procedure to Eliminate Degenerate Faces from Triangle Meshes", VMV 2001:
 *
 *  - a needle's short edge is **collapsed**, to its midpoint, or to the end that
 *    is held by a boundary or a feature;
 *  - a cap's long edge is **flipped**, which makes two triangles of the cap and the
 *    face across it; where that turns a face, or the edge is a feature, the cap's
 *    apex first moves onto the edge. A cap on a boundary is removed with its apex
 *    moved onto the boundary.
 *
 * Every step is refused when it would change the topology (the link condition),
 * turn a neighbour over, or lose a feature. Passes repeat until nothing is left,
 * nothing changes, or `mMaxIterations`.
 *
 * Quads and polygons are cut into triangles when there is something to remove.
 *
 * @see doc/remove_degenerate_faces.md
 */

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/repair_step.hpp"

namespace meshioplusplus {

/// Options for `remove_degenerate_faces`.
struct RemoveDegenerateFacesOptions {
    /// A triangle is a needle below this ratio of its shortest to its longest edge.
    double mNeedleRatio = 0.01;
    /// A triangle is a cap from this angle on, in degrees.
    double mCapAngle = 177.0;
    int mMaxIterations = 10;
    /// Keep the boundary where it is.
    bool mPreserveBoundary = true;
    /// Keep the edges where the faces meet at more than `mFeatureAngle`.
    bool mPreserveFeatures = true;
    double mFeatureAngle = 30.0;  ///< degrees
    /// Attach `repair:parent_cell` and `repair:source_point`.
    bool mRecordParentIds = false;
};

/**
 * @brief Remove the needles and caps of the 2-D cells of @p rMesh.
 * @return counts: `num_needles_before`, `num_caps_before`, `num_needles_after`,
 *         `num_caps_after`, `num_edges_collapsed`, `num_edges_flipped`,
 *         `num_faces_removed`, `num_points_removed`, `iterations`; the faces left
 *         as the examples `remaining_cells` (at most 100).
 * @throws std::invalid_argument for a higher-order surface cell or an option out
 *         of range.
 */
MESHIOPLUSPLUS_API RepairStepResult
remove_degenerate_faces(const Mesh& rMesh, const RemoveDegenerateFacesOptions& rOptions = {});

}  // namespace meshioplusplus
