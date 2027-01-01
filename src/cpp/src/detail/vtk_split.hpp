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
 * @file detail/vtk_split.hpp
 * @brief VTK's cells that stand for several (or no) meshio++ cells.
 *
 * A **core-private** header (the `typed_view.hpp` precedent): no installed
 * header names it, and it adds nothing to the API or the ABI.
 *
 * A poly-vertex (type 2), a poly-line (4) and a triangle strip (6) have no cell
 * type of their own in meshio++: they are read as the `vertex`, `line` and
 * `triangle` cells they are made of, each with its parent's row of every cell
 * array. An empty cell (type 0) is read as nothing.
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <vector>

// Project includes
#include "meshioplusplus/ndarray.hpp"

namespace meshioplusplus::detail {

/// A cell stream without the types that split, and where its cells came from.
struct VtkSplitCells {
    std::vector<std::int64_t> mConn;
    std::vector<std::int64_t> mOffsets;  ///< end offsets into `mConn`
    std::vector<std::int64_t> mTypes;
    std::vector<std::size_t> mParent;  ///< the file cell each cell is a part of
};

/// Whether a VTK cell type id is one `vtk_split_cells` takes apart.
inline bool vtk_type_splits(std::int64_t VtkType) {
    return VtkType == 0 || VtkType == 2 || VtkType == 4 || VtkType == 6;
}

/// The cells a cell of @p VtkType with @p NumNodes nodes is read as.
std::size_t vtk_split_count(std::int64_t VtkType, std::size_t NumNodes);

/**
 * @brief Take apart every cell of a stream that has no type of its own.
 * @param rOffsets end offsets into @p pConn, checked by the caller
 * @return false, with @p rOut untouched, when the stream holds none
 */
bool vtk_split_cells(const std::int64_t* pConn, const std::vector<std::int64_t>& rOffsets,
                     const std::vector<std::int64_t>& rTypes, VtkSplitCells& rOut);

/// The VTK type of a PolyData cell of @p Size nodes: @p Kind is VTK's order of the
/// sections, 0 vertices, 1 lines, 2 polygons, 3 strips.
inline std::int64_t vtk_poly_cell_type(std::size_t Kind, std::size_t Size) {
    switch (Kind) {
        case 0:
            return Size == 1 ? 1 : 2;
        case 1:
            return Size == 2 ? 3 : 4;
        case 2:
            return Size == 3 ? 5 : (Size == 4 ? 9 : 7);
        default:
            return 6;
    }
}

/// Rows @p rIdx of @p rA (any rank >= 1), as an owning array.
NDArray vtk_gather_rows(const NDArray& rA, const std::vector<std::size_t>& rIdx);

}  // namespace meshioplusplus::detail
