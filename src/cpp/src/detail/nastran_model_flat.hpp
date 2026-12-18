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
 * @file detail/nastran_model_flat.hpp
 * @brief Core-private flat-map overload of `nastran_add_cells` avoiding
 * per-node/per-element `unordered_map` heap allocations.
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <unordered_set>
#include <vector>

// Project includes
#include "flat_id_map.hpp"
#include "meshioplusplus/detail/nastran_model.hpp"

namespace meshioplusplus::detail {

struct NastranCellsFlat {
    FlatIdMap<std::size_t> mCellIndex;
    std::vector<std::size_t> mOffsets;
    std::vector<std::size_t> mSizes;
    std::size_t mNumCells = 0;
};

NastranCellsFlat nastran_add_cells_flat(Mesh& rMesh, const std::vector<NastranCardRows>& rCards,
                                        const FlatIdMap<std::size_t>& rGridIndex,
                                        const std::unordered_set<std::int64_t>& rScalarPoints,
                                        const std::map<std::int64_t, std::string>& rPtype,
                                        const std::string& rWho,
                                        const std::vector<std::vector<std::int64_t>>& rComps,
                                        const std::vector<std::vector<double>>& rBar,
                                        NastranCellIds* pIds);

}  // namespace meshioplusplus::detail
