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
 * @file detail/xdmf_mixed.hpp
 * @brief Rows of an XDMF `Mixed` topology: the type's index (twice for a vertex or a
 * line, whose node count XDMF spells out), then the cell's nodes.
 *
 * A **core-private** header (the `slot_runs.hpp` precedent), shared by the
 * whole-mesh `pack_mixed_topology` and `BlockWriter`'s XDMF.
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <string>

// Project includes
#include "meshioplusplus/ndarray.hpp"

namespace meshioplusplus::xdmfcommon {

/// Values per row of a cell type.
std::size_t mixed_row_items(const std::string& rType, std::size_t NodesPerCell);

/// Packs the cells `rConn` to @p pOut; returns the values written. Throws a
/// `WriteError` for a type with no `Mixed` index.
std::size_t pack_mixed_rows(const std::string& rType, const NDArray& rConn, std::int64_t* pOut);

}  // namespace meshioplusplus::xdmfcommon
