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
 * @file operations/split_non_manifold.hpp
 * @brief Cut a surface apart where it is not a manifold: at edges used by more
 * than two faces, and at vertices whose faces form several fans.
 *
 * ### Edges
 *
 * The faces on an edge with more than two uses are ordered by their angle round
 * it, compared with the exact orientation predicate, and paired: always the two
 * that run along the edge in opposite directions and enclose the smallest angle
 * among those not yet paired. When two angles agree to 1e-9 the pair with the
 * solid between them goes first, then the one with the lower face. Each pair
 * becomes a sheet of its own; a face left over becomes a boundary.
 *
 * ### Vertices
 *
 * The faces at a vertex, joined across the edges above, form fans. The fan of the
 * lowest face keeps the vertex and each other fan gets a copy, added after the
 * existing points. The same edge can still join two pairs when both its ends lie
 * in one fan each; that pair is then cut out of its surroundings, which opens
 * edges next to it (`num_edges_cut`).
 *
 * Nothing moves and no cell is added or removed. Afterwards the surface has no
 * non-manifold edge or vertex. Implemented from the published description of the
 * non-manifold cutting in Attene, "A lightweight approach to repairing digitized
 * polygon meshes", The Visual Computer 26 (2010).
 *
 * @see doc/split_non_manifold.md
 */

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/repair_step.hpp"

namespace meshioplusplus {

/// Options for `split_non_manifold`.
struct SplitNonManifoldOptions {
    /// Split every vertex whose faces form several fans.
    bool mVertices = true;
    /// Split the edges used by more than two faces.
    bool mEdges = true;
    /// Attach `repair:parent_cell` and `repair:source_point`.
    bool mRecordParentIds = false;
};

/**
 * @brief Split the non-manifold edges and vertices of the 2-D cells of @p rMesh.
 * @return counts: `num_non_manifold_edges_before`, `num_non_manifold_vertices_before`,
 *         `num_non_manifold_edges_after`, `num_non_manifold_vertices_after`,
 *         `num_vertices_split`, `num_points_added`, `num_edges_cut`.
 * @throws std::invalid_argument for a higher-order surface cell or bad input.
 */
MESHIOPLUSPLUS_API RepairStepResult
split_non_manifold(const Mesh& rMesh, const SplitNonManifoldOptions& rOptions = {});

}  // namespace meshioplusplus
