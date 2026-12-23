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
 * @file detail/cell_classes.hpp
 * @brief The classes of cells a remeshing operation must keep apart: cells of
 * one input block, in the same cell regions, with the same material values.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {
namespace detail {

/// A class of cells: the input block, the cell regions and the material values
/// a cell carries, all inherited by every cell made from it.
struct CellClass {
    std::size_t mBlock = 0;
    std::vector<std::int32_t> mRegions;    ///< cell-region indices, ascending
    std::vector<std::int64_t> mMaterials;  ///< one value per material array
    std::int64_t mRepresentative = 0;      ///< a local input cell of mBlock with these values
    std::string mLabel;
};

/// The classes of a mesh's cells.
struct CellClasses {
    std::vector<CellClass> mClasses;          ///< in order of first cell
    std::vector<std::int32_t> mClassOfCell;   ///< per global cell
    std::vector<std::string> mMaterialNames;  ///< the material arrays that were read
};

/**
 * @brief Class the cells of @p rMesh.
 * @param rMaterialArrays integer cell_data arrays that name materials; empty
 *        takes the known names that are present (`octree_mesh:material`,
 *        `medit:ref`, `gmsh:physical`, `gmsh:geometrical`, `cell_tags`).
 * @param rPrefix starts the messages.
 * @throws std::invalid_argument for a material array that is missing or is not
 *         one integer per cell.
 */
CellClasses read_cell_classes(const Mesh& rMesh, const std::vector<std::string>& rMaterialArrays,
                              const std::string& rPrefix);

}  // namespace detail
}  // namespace meshioplusplus
