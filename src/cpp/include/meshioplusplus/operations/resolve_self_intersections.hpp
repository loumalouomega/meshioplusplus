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
 * @file operations/resolve_self_intersections.hpp
 * @brief Cut out the faces of a surface that pass through each other and close
 * what that leaves with patches.
 *
 * In rounds: the faces of `find_intersections`' pairs and the faces round them
 * (`mRing` rings) are removed, small pieces that fall off with them, the points
 * that are left with several fans are split, and the holes are filled with curved
 * patches (`fill_holes`). A round that does not lower the number of pairs is taken
 * back and tried once more with flat patches, then with a wider ring; after three
 * of those the operation stops and reports the pairs that remain. After the
 * approach of Attene, "A lightweight approach to repairing digitized polygon
 * meshes", The Visual Computer 26 (2010).
 *
 * This removes geometry where the surface is wrong; it is no union of solids.
 * A component that would lose more than half its faces is left alone: use
 * `mesh_boolean`, `wrap`, or `tetrahedralize` and `extract_surface` for bodies
 * that overlap in earnest. Holes the surface had before stay open.
 *
 * @see doc/resolve_self_intersections.md
 */

// System includes
#include <cstdint>
#include <limits>
#include <string>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/repair_step.hpp"

namespace meshioplusplus {

/// Options for `resolve_self_intersections`.
struct ResolveSelfIntersectionsOptions {
    int mRing = 1;            ///< rings of faces to remove round the intersecting ones
    int mMaxIterations = 10;  ///< rounds at most
    /// The longest hole to close; a round that leaves a longer one is taken back.
    std::int64_t mMaxHoleEdges = 100;
    /// The floating-point data of the new cells.
    double mFillValue = std::numeric_limits<double>::quiet_NaN();
    /// The Cell region the new cells join; empty for none.
    std::string mRegionForNewCells;
    /// Attach `repair:parent_cell` and `repair:source_point`.
    bool mRecordParentIds = false;
};

/**
 * @brief Remove the self-intersections of the 2-D cells of @p rMesh.
 * @return counts: `num_pairs_before`, `num_pairs_after`, `num_faces_removed`,
 *         `num_faces_added`, `num_points_added`, `iterations`; the pairs left as
 *         the examples `remaining_pairs` (at most 100).
 * @throws std::invalid_argument for a higher-order surface cell or an option out
 *         of range.
 */
MESHIOPLUSPLUS_API RepairStepResult
resolve_self_intersections(const Mesh& rMesh, const ResolveSelfIntersectionsOptions& rOptions = {});

}  // namespace meshioplusplus
