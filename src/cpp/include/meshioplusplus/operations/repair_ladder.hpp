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
 * @file operations/repair_ladder.hpp
 * @brief The repair operations in sequence, in rounds, with a diagnosis before and
 * after: `repair(steps=...)`.
 *
 * Each step can make work for another (joining points makes faces degenerate,
 * filling a hole decides an orientation), so the steps repeat while `diagnose`
 * counts fewer defects than the round before, and at most `mMaxRounds` times. A
 * round that leaves more defects than it found is taken back.
 *
 * The step names are `clean`, `split_non_manifold`, `orient`, `stitch`,
 * `fill_holes`, `orient_outward`, `remove_degenerate_faces`,
 * `resolve_self_intersections`, `remove_islands` and `remove_orphans`;
 * `repair_ladder_default_steps` gives the default order. After the rounds, `mFallback`
 * can wrap what is left: a step named `wrap`, reported like the others.
 *
 * @see doc/repair.md
 */

// System includes
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/fill_holes.hpp"
#include "meshioplusplus/operations/remove_degenerate_faces.hpp"
#include "meshioplusplus/operations/remove_islands.hpp"
#include "meshioplusplus/operations/repair_step.hpp"
#include "meshioplusplus/operations/resolve_self_intersections.hpp"
#include "meshioplusplus/operations/stitch.hpp"
#include "meshioplusplus/operations/wrap.hpp"

namespace meshioplusplus {

/// What `repair_ladder` does when the rounds leave defects.
enum class RepairFallback : std::uint8_t {
    None,   ///< nothing
    Local,  ///< `wrap` with `mLocal`: rebuild the places with defects
    Full    ///< `wrap`: a new surface with the data and Cell regions of the nearest input
};

/// The fallback called `none`, `local` or `full`.
/// @throws std::invalid_argument for another name.
MESHIOPLUSPLUS_API RepairFallback repair_fallback_from_name(const std::string& rName);

/// Options for `repair_ladder`.
struct RepairLadderOptions {
    /// The steps of a round, in order; empty for the default ones.
    std::vector<std::string> mSteps;
    int mMaxRounds = 3;
    /// The distance within which `clean` joins points and `diagnose` calls them
    /// duplicates.
    double mWeldTolerance = 1e-9;
    /// `mWeldTolerance` is a fraction of the mesh's bounding-box diagonal.
    bool mRelative = true;
    /// Check for self-intersections before, between and after the rounds.
    bool mCheckIntersections = true;
    /// Add `resolve_self_intersections` to the default steps.
    bool mResolveSelfIntersections = false;
    /// Add `remove_islands` to the default steps.
    bool mRemoveIslands = false;
    StitchOptions mStitch;
    FillHolesOptions mFillHoles;
    RemoveDegenerateFacesOptions mDegenerate;
    ResolveSelfIntersectionsOptions mIntersections;
    RemoveIslandsOptions mIslands;
    /// Wrap what the rounds leave with defects; the outcome is kept when it is not empty
    /// and has fewer. `Full` cannot honour `mFillHoles.mKeepBoundaries` and needs a mesh
    /// of surface cells alone, and refuses otherwise.
    RepairFallback mFallback = RepairFallback::None;
    /// For the fallback, which sets `mLocal` and `mTransferData` itself and takes
    /// `mMaxHoleSize` and `mKeepBoundaries` from `mFillHoles`.
    WrapOptions mWrap;
    /// Attach `repair:parent_cell` and `repair:source_point`, which name the cells
    /// and points of the input. The options above cannot ask for them.
    bool mRecordParentIds = false;
};

/// What one step of one round did.
struct RepairLadderStep : RepairStepReport {
    int mRound = 1;
    std::string mName;
};

/// The outcome of `repair_ladder`.
struct RepairLadderResult {
    Mesh mMesh;
    NDArray mPointMap;               ///< as `RepairStepResult::mPointMap`
    std::vector<NDArray> mCellMaps;  ///< as `RepairStepResult::mCellMaps`
    DiagnoseReport mBefore;
    DiagnoseReport mAfter;
    std::vector<RepairLadderStep> mSteps;
    int mRounds = 0;
    /// `diagnose` finds nothing wrong with the result.
    bool mFullyRepaired = false;
};

/// The steps of a round of `repair_ladder` when none are named.
MESHIOPLUSPLUS_API std::vector<std::string> repair_ladder_default_steps(
    const RepairLadderOptions& rOptions);

/**
 * @brief Repair the surface cells of @p rMesh in rounds.
 * @throws std::invalid_argument for an unknown step, an option out of range, or a
 *         higher-order surface cell.
 */
MESHIOPLUSPLUS_API RepairLadderResult repair_ladder(const Mesh& rMesh,
                                                    const RepairLadderOptions& rOptions = {});

/**
 * @brief The report as JSON: `before` and `after` as `diagnose` reports them,
 * `steps` (each `round`, `step` and that operation's report), `rounds` and
 * `fully_repaired`.
 */
MESHIOPLUSPLUS_API std::string repair_ladder_report_json(const RepairLadderResult& rResult,
                                                         int Indent = 4);

/// The report as text for a terminal: what each step changed, then both verdicts
/// and what is left.
MESHIOPLUSPLUS_API std::string repair_ladder_summary(const RepairLadderResult& rResult);

}  // namespace meshioplusplus
