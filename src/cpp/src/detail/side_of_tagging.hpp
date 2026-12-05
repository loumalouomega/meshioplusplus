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
 * @file detail/side_of_tagging.hpp
 * @brief Tag a file's own facet blocks with `cell_data["meshio:side_of"]` (roadmap 8.4).
 *
 * A format that stores data on faces or edges it lists as elements (CGNS
 * `FaceCenter` solutions and `BCDataSet_t`, UGRID `location="face"` in a
 * volume topology) reads those facets as lower-dimensional cell blocks; this
 * finds each facet's owner, `(global_cell, local_facet)` in the numbering a
 * `Side` region uses, by its corner nodes (`FacetIndex`), which is the
 * convention `cells_to_sides` reads. The Python twin is `attach_side_of` in
 * `_facets.py`.
 */

// System includes
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <set>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/facet_index.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/side_data.hpp"

namespace meshioplusplus::detail {

/**
 * @brief Add `cell_data["meshio:side_of"]`: each row of a block in @p rFacetBlocks gets the
 *        `(global_cell, local_facet)` that owns its corners, every other row `(-1, -1)`.
 * @return The number of facet rows no cell owns (left `(-1, -1)`); nothing is added, and 0
 *         returned, when @p rFacetBlocks is empty or the mesh already has the array.
 */
inline std::size_t attach_side_of(Mesh& rMesh, const std::set<std::size_t>& rFacetBlocks) {
    if (rFacetBlocks.empty() || rMesh.HasCellData(kSideOfName))
        return 0;
    const FacetIndex index(rMesh);
    std::vector<NDArray> blocks;
    std::size_t missing = 0;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cb = rMesh.Cells(b);
        const std::size_t n = cb.NumCells();
        NDArray so(DType::Int64, {n, 2});
        std::int64_t* d = so.As<std::int64_t>();
        std::fill(d, d + 2 * n, std::int64_t{-1});
        const int corners = cell_corner_count(cell_type_from_name(std::string(cb.Type())));
        if (rFacetBlocks.count(b) && !cb.IsRagged() && corners >= 2 && corners <= 4) {
            const NDArray& conn = cb.Conn();
            const std::size_t npc = cb.NodesPerCell();
            std::array<std::int64_t, 4> key{};
            for (std::size_t c = 0; c < n; ++c) {
                for (int j = 0; j < corners; ++j)
                    key[static_cast<std::size_t>(j)] =
                        read_int(conn, c * npc + static_cast<std::size_t>(j));
                const FacetHit* hit = index.Find(key.data(), static_cast<std::size_t>(corners));
                if (hit) {
                    d[2 * c] = hit->mFirst.mCell;
                    d[2 * c + 1] = hit->mFirst.mFacet;
                } else {
                    ++missing;
                }
            }
        }
        blocks.push_back(std::move(so));
    }
    rMesh.AddCellData(kSideOfName, std::move(blocks));
    return missing;
}

}  // namespace meshioplusplus::detail
