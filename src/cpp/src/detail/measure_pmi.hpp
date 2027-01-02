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
 * @file detail/measure_pmi.hpp
 * @brief The `"pmi"` member of a `measure` spec: a CAD file's own callouts
 * (`step:pmi`, `detail/step_pmi.hpp`) as elements, dimensions and tolerances.
 *
 * A **core-private** header: no installed header names it, and it adds nothing
 * to the API or the ABI.
 */

// System includes
#include <optional>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/mesh.hpp"

// Project includes (private, not installed)
#include "json_value.hpp"

namespace meshioplusplus::detail {

/// A spec with its callouts written out.
struct PmiPlan {
    JsonValue mSpec;
    /// The scan with the reference's regions, when the callouts are another file's.
    std::optional<Mesh> mMesh;
    /// Callouts that cannot be measured, with the reason.
    std::vector<std::pair<std::string, std::string>> mSkipped;
};

/**
 * @brief Expand `rSpec`'s `"pmi"` for the scan @p rMesh.
 *
 * `true` takes the callouts and regions @p rMesh carries. A path, or an object
 * with `"reference"` (and `"max_distance"`, `"max_angle"`, `"tolerance"`),
 * takes another file's: the scan, already registered to it, gets its regions by
 * the nearest surface. Every element the expansion adds is marked
 * `"optional"`: one that cannot be fitted is reported, not thrown.
 * @throws std::invalid_argument on a malformed member or a reference without callouts.
 */
PmiPlan plan_pmi(const Mesh& rMesh, const JsonValue& rSpec);

}  // namespace meshioplusplus::detail
