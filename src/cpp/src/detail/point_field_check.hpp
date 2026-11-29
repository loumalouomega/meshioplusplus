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
 * @file detail/point_field_check.hpp
 * @brief The validation `gradient` and `hessian` share before any work: the
 * named array must be point data, with the messages both have always given.
 * Always inlined (roadmap 3.4.11): an out-of-line call in place of the inline
 * throws cost the callers' instruction counts.
 */

// System includes
#include <stdexcept>
#include <string>

// Project includes
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/data_common.hpp"

#include "always_inline.hpp"

namespace meshioplusplus {
namespace detail {

/**
 * @brief Throws `std::invalid_argument`, prefixed by @p pPrefix, unless
 * @p rName names a point-data array and @p Location is a mesh location:
 * an empty name, a `Field` location, a cell-data array (piecewise constant,
 * so no derivative; the message names the fix) and an unknown key each have
 * their own message.
 */
MIO_ALWAYS_INLINE void require_point_field(const Mesh& rMesh, const std::string& rName,
                                           DataLocation Location, const char* pPrefix) {
    if (rName.empty())
        throw std::invalid_argument(std::string(pPrefix) + "an array name is required");
    if (Location == DataLocation::Field)
        throw std::invalid_argument(std::string(pPrefix) +
                                    "field_data has no location on the mesh; the result must be "
                                    "'point' or 'cell'");
    if (!rMesh.HasPointData(rName)) {
        // A cell_data field is piecewise constant and has no derivative. Name
        // the fix, exactly as isosurface does for the same reason.
        if (rMesh.HasCellData(rName))
            throw std::invalid_argument(
                std::string(pPrefix) + "'" + rName +
                "' is cell_data, which is piecewise constant and has no derivative; convert it "
                "first with cell_data_to_point_data (CLI: meshioplusplus data to-point)");
        throw std::invalid_argument(std::string(pPrefix) +
                                    data_unknown_key_message(rMesh, DataLocation::Point, rName));
    }
}

}  // namespace detail
}  // namespace meshioplusplus
