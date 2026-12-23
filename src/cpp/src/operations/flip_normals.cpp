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
// Reverse the winding of cells (roadmap 7.8.2). See operations/flip_normals.hpp.

// System includes
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/operations/flip_normals.hpp"
#include "../detail/cell_flip.hpp"
#include "../detail/cell_region_mask.hpp"

namespace meshioplusplus {

FlipNormalsResult flip_normals(const Mesh& rMesh, const std::string& rRegion) {
    std::size_t ncells = 0;
    for (const auto cb : rMesh.CellRange())
        ncells += cb.NumCells();
    const std::vector<std::uint8_t> mask =
        detail::cell_region_mask(rMesh, rRegion, ncells, "meshio++: flip_normals: ");
    for (const auto cb : rMesh.CellRange())
        (void)detail::block_flip(cb, "flip_normals");  // refuse a type without a flip up front

    FlipNormalsResult result;
    for (const std::uint8_t m : mask)
        result.mNumFlipped += m != 0 ? 1 : 0;
    result.mMesh = detail::flip_cells(rMesh, mask, "flip_normals");
    return result;
}

}  // namespace meshioplusplus
