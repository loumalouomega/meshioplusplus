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
 * @file detail/step_ap242.hpp
 * @brief The tessellated geometry of an AP242 STEP file, read without a CAD
 * kernel (ISO 10303-42's `TESSELLATED_SOLID`, `TESSELLATED_SHELL` and the
 * faces under them), with its assembly structure.
 *
 * A **core-private** header: no installed header names it, and it adds nothing
 * to the API or the ABI. Python twin: `step/_tessellated.py`.
 */

// System includes
#include <cstdint>
#include <string>

// Project includes
#include "meshioplusplus/mesh.hpp"

// Project includes (private, not installed)
#include "step_part21.hpp"

namespace meshioplusplus::detail {

/// What kinds of geometry a STEP file holds.
struct StepContent {
    bool mTessellated = false;  ///< triangulated faces or surface sets
    bool mBrep = false;         ///< solids, shells or wires a CAD kernel evaluates
};

StepContent step_content(const StepFile& rFile);

/**
 * @brief The file's triangulated faces as one `triangle` block, in millimetres.
 *
 * A body (a solid, a shell, a set, or a face on its own) is read once for each
 * place the assembly puts it, its coincident points welded, and becomes a cell
 * region. Cell data: `cad:id`, `cad:index`, `cad:kind` (0) as `read_step` gives
 * them, `step:body`, and `step:face`, the instance number of the B-rep face a
 * triangle lies on, or of its own face when the file links none.
 * @throws ReadError when the file holds no triangle, or on a malformed one.
 */
Mesh read_step_tessellation(const StepFile& rFile);

/// The B-rep face the tessellated face @p Id lies on, or @p Id itself.
std::int64_t step_linked_face(const StepFile& rFile, std::int64_t Id);

/// The unit @p Unit in millimetres (a length) or radians (a plane angle), 0
/// when it is neither.
double step_unit_factor(const StepFile& rFile, std::int64_t Unit);

}  // namespace meshioplusplus::detail
