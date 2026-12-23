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
 * @file operations/fix_cell_orientation.hpp
 * @brief Turn volume cells that are inside out the right way round by
 * renumbering their nodes.
 *
 * A cell is *mirrored* when the Jacobian determinant is negative at every corner
 * that has a sign: it is a good cell whose nodes are listed for the opposite
 * handedness, and the node permutation of its type (`detail/cell_flip.hpp`)
 * mends it without moving a point. A cell with corners of both signs is
 * *tangled*: no renumbering helps, so it is left as it is and reported, and
 * `untangle` moves its points.
 *
 * Covered: tetra, pyramid, wedge and hexahedron with their quadratic forms, which
 * are judged by their corners and keep their mid-side nodes in place. The cells
 * keep their position and data; the entries of a Side region move to the facet
 * the turn makes of theirs.
 *
 * @see doc/fix_cell_orientation.md
 */

// System includes
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/repair_step.hpp"

namespace meshioplusplus {

/// Options for `fix_cell_orientation`.
struct FixCellOrientationOptions {
    /// The cell types to look at, by name; empty for all.
    std::vector<std::string> mTypes;
};

/**
 * @brief Turn the mirrored volume cells of @p rMesh.
 * @return counts: `num_cells_checked`, `num_mirrored_before`,
 *         `num_mirrored_after`, `num_flipped`, `num_tangled`, `num_flat`; the
 *         tangled cells as the examples `tangled_cells` (at most 100).
 * @throws std::invalid_argument for a name in `mTypes` that is no volume type
 *         with a corner frame.
 */
MESHIOPLUSPLUS_API RepairStepResult
fix_cell_orientation(const Mesh& rMesh, const FixCellOrientationOptions& rOptions = {});

}  // namespace meshioplusplus
