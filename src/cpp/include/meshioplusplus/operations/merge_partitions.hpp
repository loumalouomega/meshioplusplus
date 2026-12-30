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
 * @file operations/merge_partitions.hpp
 * @brief The pieces of a decomposition put back together: halo cells dropped,
 *        then merged by global id (roadmap 10.4).
 *
 * The pieces `partition` returns (with or without ghost layers), the pieces of a
 * `.pvtu` read with `piece=`, or the members of a Nemesis family: each piece's
 * halo is dropped (`partition:ghost > 0`, or the `DUPLICATECELL` bit of
 * `vtkGhostType` when there is no `partition:ghost`), and the owned cells are
 * merged by `global:node_id`/`global:cell_id`. A piece without the `global:`
 * ids uses `partition:original_point_id`/`partition:original_cell_id` (0-based,
 * as `partition(..., record_ids=True)` writes them) instead, so a ghosted
 * partition comes back as the mesh it was cut from: points in original order,
 * each cell type's cells in original order. The per-piece arrays
 * (`partition:ghost`, `partition:owner`, `partition:original_*`,
 * `vtkGhostType`, an input `partition:part`) are not carried; the result's
 * `partition:part` names the piece each cell came from. See
 * [ghosts, owners and global ids](ghosts.md).
 */

// System includes
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {

/** @brief Options of `merge_partitions`. */
struct MergePartitionsOptions {
    /// Drop each piece's halo cells before merging (`partition:ghost > 0`, or
    /// `vtkGhostType`'s `DUPLICATECELL` bit). Off, a cell two pieces hold is kept
    /// once, from the first piece that has it.
    bool mDropGhosts = true;
};

/** @brief What `merge_partitions` returns. */
struct MergePartitionsResult {
    Mesh mMesh;                          ///< the merged mesh
    std::int64_t mNumPieces = 0;         ///< pieces merged
    std::int64_t mNumGhostCells = 0;     ///< halo cells dropped over all pieces
    std::vector<std::string> mWarnings;  ///< arrays not carried, and why
};

/**
 * @brief Merge the pieces of a decomposition into one mesh.
 * @param rPieces the pieces, in piece order (non-null; at least one).
 * @param rOptions see `MergePartitionsOptions`.
 * @throws std::invalid_argument on an empty list or a null piece.
 */
MESHIOPLUSPLUS_API MergePartitionsResult merge_partitions(
    const std::vector<const Mesh*>& rPieces, const MergePartitionsOptions& rOptions = {});

}  // namespace meshioplusplus
