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
 * @file operations/repair_step.hpp
 * @brief What every single repair operation returns: `split_non_manifold`,
 * `fill_holes`, `stitch`, `remove_degenerate_faces`,
 * `resolve_self_intersections`, `fix_cell_orientation` and `wrap`.
 *
 * One type, so a ladder of steps (`repair_ladder`) and every binding treat them
 * alike: the mesh, the maps from the input to it, the counts under the names the
 * JSON report uses, and what was left alone and why.
 */

// System includes
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/ndarray.hpp"

namespace meshioplusplus {

/// The `Int8` cell data an operation that makes faces adds: 1 on those faces.
inline constexpr const char* kRepairCreatedName = "repair:created";
/// The `Int64` cell data of `record_parent_ids`: the input cell, -1 for a new face.
inline constexpr const char* kRepairParentCellName = "repair:parent_cell";
/// The `Int64` point data of `record_parent_ids`: the input point a point is or
/// was copied from, -1 for a new one.
inline constexpr const char* kRepairSourcePointName = "repair:source_point";

/// Something an operation left alone.
struct RepairSkipped {
    std::string mWhat;    ///< e.g. "2 holes"
    std::string mReason;  ///< e.g. "longer than max_hole_edges"
};

/// The entities of one kind a report names, e.g. the pairs that still intersect.
struct RepairExamples {
    std::string mName;
    std::int64_t mWidth = 1;  ///< ids per entry
    std::vector<std::int64_t> mIds;
};

/// What one repair operation did.
struct RepairStepReport {
    /// Nothing needed doing: the mesh is a copy of the input.
    bool mUnchanged = true;
    /// The operation left some of what it is there to mend: the command lines exit
    /// with 1.
    bool mDefectsRemain = false;
    /// The counts, in the order and under the names of the JSON report.
    std::vector<std::pair<std::string, std::int64_t>> mCounts;
    std::vector<RepairExamples> mExamples;
    std::vector<RepairSkipped> mSkipped;
    std::vector<std::string> mWarnings;

    /// The count named @p rName; 0 when the operation does not report it.
    std::int64_t Count(const std::string& rName) const {
        for (const auto& [name, value] : mCounts)
            if (name == rName)
                return value;
        return 0;
    }
};

/// The outcome of one repair operation.
struct RepairStepResult : RepairStepReport {
    Mesh mMesh;
    /// Int64 `(points_in,)`: input point -> output point, -1 when dropped.
    NDArray mPointMap;
    /// Per input block, Int64 `(cells,)`: input cell -> its first output cell in
    /// that block, -1 when dropped.
    std::vector<NDArray> mCellMaps;
};

/**
 * @brief The report as JSON, the one text every binding and both command lines
 * return: the counts, `defects_remain`, `examples`, `skipped` and `warnings`.
 * @param Indent spaces per level; 0 writes one line.
 */
MESHIOPLUSPLUS_API std::string repair_step_report_json(const RepairStepReport& rReport,
                                                       int Indent = 4);

/// The report as text for a terminal: one line per count that is not zero.
MESHIOPLUSPLUS_API std::string repair_step_summary(const RepairStepReport& rReport);

}  // namespace meshioplusplus
