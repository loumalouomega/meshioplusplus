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
 * @file operations/stitch.hpp
 * @brief Close the seams of a surface: join boundary edges that lie on each other
 * and cut the long side of a T-junction so that it can be joined.
 *
 * ### Pairs
 *
 * Two boundary edges are joined when each end of one is within the tolerance of
 * the opposite end of the other and their faces run along them in opposite
 * directions. Of the candidates the closest go first (then those of the lower
 * faces), and the lower point of each pair stays, with its position and its data.
 * A join is refused when it would bring two corners of one face together, give an
 * edge a third face, or lay two faces on each other. Edges that run the same way
 * are not joined: `orient` first.
 *
 * ### T-junctions
 *
 * A boundary edge with a boundary point of another edge on it, within the
 * tolerance, where that other edge runs back along it, is cut there: a triangle
 * into a fan from the opposite corner, a polygon by a further corner in its ring.
 *
 * Both repeat until neither finds anything to do.
 *
 * Unlike a weld (`clean`), which joins any two points that are close, this only
 * joins points at the two ends of a seam, so it can take a larger tolerance
 * without collapsing thin parts.
 *
 * @see doc/stitch.md
 */

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/repair_step.hpp"

namespace meshioplusplus {

/// Options for `stitch`.
struct StitchOptions {
    /// How far apart two points may be to be joined.
    double mTolerance = 1e-6;
    /// `mTolerance` is a fraction of the mesh's bounding-box diagonal.
    bool mRelative = true;
    /// Cut edges at T-junctions.
    bool mTJunctions = true;
    /// Join only edges of one connected component.
    bool mOnlyWithinComponent = false;
    /// Attach `repair:parent_cell` and `repair:source_point`.
    bool mRecordParentIds = false;
};

/**
 * @brief Join the boundary edges of the 2-D cells of @p rMesh that lie on each other.
 * @return counts: `num_boundary_edges_before`, `num_boundary_edges_after`,
 *         `num_edges_stitched`, `num_points_merged`, `num_t_junctions_split`,
 *         `num_pairs_refused`, `num_same_direction`, `rounds`.
 * @throws std::invalid_argument for a higher-order surface cell or a tolerance
 *         that is negative or not finite.
 */
MESHIOPLUSPLUS_API RepairStepResult stitch(const Mesh& rMesh, const StitchOptions& rOptions = {});

}  // namespace meshioplusplus
