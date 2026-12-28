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
 * @file detail/lumped_measures.hpp
 * @brief `lumped_point_measures`: each cell's measure shared equally among its
 * nodes, the lumped mass of a mesh of any cell type (on simplices, the P1
 * lumped mass `mesh_operator` returns). Shared by `prepare_metric`,
 * `sequence_pod` and `sequence_dmd`.
 *
 * A **core-private** header (doc/common_utilities.md).
 */

// System includes
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/node_adjacency.hpp"
#include "meshioplusplus/mesh_api.hpp"

namespace meshioplusplus::detail {

/// A block's topological dimension: 3 for polyhedra, 2 for ragged polygons.
inline int block_dimension(const Mesh::CellView& rBlock) {
    return rBlock.IsRagged() ? (rBlock.IsPolyhedron() ? 3 : 2)
                             : cell_type_dimension(cell_type_from_name(rBlock.Type()));
}

/// The greatest `block_dimension` over the non-empty blocks, or -1.
inline int mesh_cell_dimension(const Mesh& rMesh) {
    int dim = -1;
    for (const auto cb : rMesh.CellRange())
        if (cb.NumCells() > 0)
            dim = std::max(dim, block_dimension(cb));
    return dim;
}

/// Per point, the measures of the @p Dim -dimensional cells at it, each split
/// equally among the cell's distinct nodes. A cell without a finite measure
/// gives nothing.
inline std::vector<double> lumped_point_measures(const Mesh& rMesh, int Dim) {
    const std::size_t n = rMesh.NumPoints();
    std::vector<double> weight(n, 0.0);
    std::vector<std::int64_t> ids;
    for (const auto cb : rMesh.CellRange()) {
        if (block_dimension(cb) != Dim)
            continue;
        for (std::size_t c = 0; c < cb.NumCells(); ++c) {
            const double meas = cell_measure(rMesh.Points(), rMesh.PointDim(), cb, c);
            if (!std::isfinite(meas))
                continue;
            cell_node_ids(cb, c, n, ids);
            std::sort(ids.begin(), ids.end());
            ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
            for (const std::int64_t v : ids)
                weight[static_cast<std::size_t>(v)] += meas / static_cast<double>(ids.size());
        }
    }
    return weight;
}

}  // namespace meshioplusplus::detail
