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
 * @file detail/mesh_edit.hpp
 * @brief Rebuild a mesh after a local change of its cells: some points appended
 * or moved, some cells gone, some new ones, each with the cell it stands for.
 *
 * A **core-private** header: nothing installed names it. `clean_quads`,
 * `pillow_hex` and `sweep_hex` work out new connectivity on flat arrays and
 * leave to this the part they share: points in the input's type, point and cell
 * data gathered from the parents, `Point` and `Cell` regions from the same
 * parents, property sets. `Side` entries depend on the change, so the caller
 * maps each through a callback.
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/region.hpp"

namespace meshioplusplus::detail {

/// One block of the rebuilt mesh.
struct EditBlock {
    /// The input block its cells and their data come from.
    std::size_t mParentBlock = 0;
    /// Copy the input block as it is; the rest is then unused.
    bool mVerbatim = true;
    std::string mType;
    std::size_t mNodesPerCell = 0;
    std::vector<std::int64_t> mConn;
    /// Per cell, the cell of the parent block it takes data and regions from.
    std::vector<std::int64_t> mParents;
};

/// Maps the `Side` entry (global input cell, facet) to entries of the output,
/// appended to the last argument as (global cell, facet) pairs.
using EditSideMap = std::function<void(std::int64_t, std::int64_t, std::vector<std::int64_t>&)>;

/**
 * @brief The mesh of @p rBlocks on the points @p rX (packed xyz).
 * @param rPointSource per output point, the input point whose data it takes.
 * @param rPointRegion per output point, the input point it *is* for `Point`
 *        regions, or -1 for a new one.
 * @param rSides maps the `Side` entries; an empty function leaves every region
 *        to the caller.
 * @param rOp the operation, for the warning on `Side` entries lost.
 *
 * Coordinates keep a floating-point type and the input's dimension; integer
 * ones become Float64. A cell-data array gets one array per output block.
 */
Mesh mesh_edit_build(const Mesh& rMesh, const std::vector<double>& rX,
                     const std::vector<std::int64_t>& rPointSource,
                     const std::vector<std::int64_t>& rPointRegion,
                     const std::vector<EditBlock>& rBlocks, const EditSideMap& rSides,
                     const std::string& rOp);

/// Add @p rFrom to @p rOut with the entries @p rEntries, as @p Kind; not when
/// none is left of a region that had some.
void mesh_edit_add_region(const Region& rFrom, RegionKind Kind,
                          const std::vector<std::int64_t>& rEntries, Mesh& rOut);

/// The face of a solid cell with exactly the local corners @p Corners, or -1.
std::int64_t mesh_edit_local_facet(CellType Solid, std::vector<int> Corners);

/// The points of @p rMesh as packed xyz (z = 0 in 2-D).
std::vector<double> mesh_edit_points(const Mesh& rMesh);

}  // namespace meshioplusplus::detail
