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
 * @file detail/ansys_model_flat.hpp
 * @brief Core-private flat CSR model and `ansys_build_mesh_flat` avoiding
 * per-element `mNodes`/`mSlots` vectors and per-node `unordered_map` nodes.
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <map>
#include <span>
#include <string_view>
#include <vector>

// Project includes
#include "flat_id_map.hpp"
#include "meshioplusplus/detail/ansys_model.hpp"

namespace meshioplusplus::detail {

struct AnsysElementFlat {
    std::int64_t mId = 0;
    int mSlot = 0;
    std::int64_t mMat = 0;
    std::int64_t mReal = 0;
    std::int64_t mSecnum = 0;
    std::size_t mNodeOffset = 0;
    std::size_t mNodeCount = 0;
};

struct AnsysModelFlat {
    std::vector<std::int64_t> mNodeIds;
    std::vector<double> mCoords;
    std::vector<AnsysElementFlat> mElements;
    std::vector<std::int64_t> mAllElemNodes;
    std::map<int, int> mRoutine;
    std::map<int, std::map<int, int>> mKeyopt;
    std::vector<AnsysComponent> mComponents;
};

struct AnsysCellLocationFlat {
    std::int64_t mBlock = -1;
    std::int64_t mRow = -1;
    std::span<const int> mSlots;
};

Mesh ansys_build_mesh_flat(const AnsysModelFlat& rModel, bool Lenient, std::string_view Label,
                             AnsysInfo& rInfo, FlatIdMap<std::int64_t>& rNodeIndex,
                             std::vector<AnsysCellLocationFlat>& rCells);

}  // namespace meshioplusplus::detail
