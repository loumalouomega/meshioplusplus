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
 * @file detail/corner_point.hpp
 * @brief A corner-point grid between its file arrays and a mesh of hexahedra; what
 * `formats/grdecl.cpp` and `formats/egrid.cpp` share. Python twin: `_corner_point.py`.
 *
 * Core-private (not installed).
 */

// System includes
#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/eclipse.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/ndarray.hpp"

namespace meshioplusplus::detail {

/// The arrays of a corner-point file, in the file's order.
struct CornerPointGrid {
    std::array<std::int64_t, 3> mDims{};
    std::vector<double> mCoord;         ///< 6 per pillar: top x, y, z, bottom x, y, z
    std::vector<double> mZcorn;         ///< 8 per cell
    std::vector<std::int32_t> mActnum;  ///< one per cell, or empty when all are active
    std::vector<double> mMapAxes;       ///< 6, or empty
    std::vector<std::int64_t> mNnc;     ///< pairs of 0-based cells
    std::vector<double> mNncTrans;      ///< one per pair, or empty
    /// Arrays with one row per cell of the full grid.
    std::vector<std::pair<std::string, NDArray>> mProperties;

    std::size_t NumCells() const {
        return static_cast<std::size_t>(mDims[0]) * static_cast<std::size_t>(mDims[1]) *
               static_cast<std::size_t>(mDims[2]);
    }
    std::size_t NumPillars() const {
        return static_cast<std::size_t>(mDims[0] + 1) * static_cast<std::size_t>(mDims[1] + 1);
    }
    /// The place in `mZcorn` of corner (A, B, C), each 0 or 1, of cell (I, J, K).
    std::size_t Corner(std::size_t I, std::size_t J, std::size_t K, std::size_t A, std::size_t B,
                       std::size_t C) const {
        const auto nx = static_cast<std::size_t>(mDims[0]);
        const auto ny = static_cast<std::size_t>(mDims[1]);
        return ((2 * K + C) * 2 * ny + 2 * J + B) * 2 * nx + 2 * I + A;
    }
};

/// Throws ReadError unless the dimensions are positive and 8 corners per cell fit an
/// index of 32 bits per pillar and 63 in all.
void corner_point_check_dims(const std::array<std::int64_t, 3>& rDims, const char* pFormat);

/// The mesh of a grid whose `mCoord` and `mZcorn` are complete.
Mesh corner_point_mesh(CornerPointGrid&& rGrid, const EclipseReadOptions& rOptions,
                       const char* pFormat);

/// The grid of a mesh: the inverse of `corner_point_mesh`, or WriteError. Cell data whose
/// name is not a keyword is left out with a warning.
CornerPointGrid corner_point_grid(const Mesh& rMesh,
                                  const std::optional<std::array<std::int64_t, 3>>& rDims,
                                  const char* pFormat);

/// Whether an Eclipse integer array has this name: `ACTNUM`, `SATNUM`, `FIPNUM`...
bool corner_point_is_integer(std::string_view Keyword);

}  // namespace meshioplusplus::detail
