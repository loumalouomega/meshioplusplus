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
 * @file detail/step_pmi.hpp
 * @brief The semantic product and manufacturing information of an AP242 (or
 * AP214, AP203) STEP file: datums, geometric tolerances and dimensions, tied
 * to the cells of the faces they are on.
 *
 * `attach_step_pmi` adds the field data `step:pmi`, JSON text as UInt8 bytes
 * (the `measure:table` convention), and a cell region `pmi:<name>` for each set
 * of faces a callout names. Lengths are millimetres and angles degrees:
 *
 *     {"datums":     [{"name": "A", "region": "pmi:A"}],
 *      "tolerances": [{"name": "position_1", "type": "position", "limit": 0.2,
 *                      "region": "pmi:face402", "datums": ["A", "B"],
 *                      "modifiers": ["maximum_material_requirement"],
 *                      "zone": "cylindrical or circular"}],
 *      "dimensions": [{"name": "diameter_1", "type": "diameter",
 *                      "regions": ["pmi:face402"], "nominal": 12.0,
 *                      "lower": -0.05, "upper": 0.1}]}
 *
 * A **core-private** header: no installed header names it, and it adds nothing
 * to the API or the ABI. Python twin: `step/_pmi.py`.
 */

// Project includes
#include "meshioplusplus/mesh.hpp"

// Project includes (private, not installed)
#include "step_part21.hpp"

namespace meshioplusplus::detail {

/// The field data the callouts are kept in.
inline constexpr const char* kStepPmiName = "step:pmi";

/// Adds @p rFile's callouts to @p rMesh, whose cell data `step:face` tells the
/// B-rep face of each cell; nothing when the file has none.
void attach_step_pmi(Mesh& rMesh, const StepFile& rFile);

}  // namespace meshioplusplus::detail
