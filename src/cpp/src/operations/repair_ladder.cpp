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
// The repair operations in rounds. See operations/repair_ladder.hpp.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/operations/clean.hpp"
#include "meshioplusplus/operations/repair_ladder.hpp"
#include "meshioplusplus/operations/split_non_manifold.hpp"

// Project includes (private, not installed)
#include "../detail/json_value.hpp"
#include "../detail/repair_chain.hpp"
#include "../detail/surface_outward.hpp"

namespace meshioplusplus {

namespace {

constexpr std::array<const char*, 10> kRldSteps = {"clean",
                                                   "split_non_manifold",
                                                   "orient",
                                                   "stitch",
                                                   "fill_holes",
                                                   "orient_outward",
                                                   "remove_degenerate_faces",
                                                   "resolve_self_intersections",
                                                   "remove_islands",
                                                   "remove_orphans"};

DiagnoseReport rld_diagnose(const Mesh& rMesh, const RepairLadderOptions& rOptions) {
    DiagnoseOptions o;
    o.mTolerance = rOptions.mWeldTolerance;
    o.mRelative = rOptions.mRelative;
    o.mCheckIntersections = rOptions.mCheckIntersections;
    o.mNeedleRatio = rOptions.mDegenerate.mNeedleRatio;
    o.mCapAngle = rOptions.mDegenerate.mCapAngle;
    return diagnose(rMesh, o);
}

// Everything a step can mend, counted.
std::int64_t rld_defects(const DiagnoseReport& rReport) {
    if (!rReport.mSurface)
        return 0;
    const DiagnoseSurface& s = *rReport.mSurface;
    return s.mNumUnreferencedPoints + s.mNumDuplicatePoints + s.mNumDegenerateCells +
           s.mNumZeroAreaCells + s.mNumNeedles + s.mNumCaps + s.mNumDuplicateCells +
           s.mNumBoundaryEdges + s.mNumNonManifoldEdges + s.mNumNonManifoldVertices +
           s.mNumInconsistentEdges + s.mNumInsideOutComponents +
           s.mNumSelfIntersectingPairs.value_or(0) + s.mNumTJunctions;
}

RepairLadderStep rld_clean(detail::RepairChain& rChain, const CleanOptions& rOptions) {
    RepairLadderStep step;
    CleanResult r = clean(rChain.Current(), rOptions);
    step.mCounts = {{"points_welded", r.mPointsWelded},
                    {"points_removed_orphan", r.mPointsRemovedOrphan},
                    {"cells_dropped_degenerate", r.mCellsDroppedDegenerate},
                    {"cells_dropped_duplicate", r.mCellsDroppedDuplicate}};
    step.mUnchanged = r.mPointsWelded + r.mPointsRemovedOrphan + r.mCellsDroppedDegenerate +
                          r.mCellsDroppedDuplicate ==
                      0;
    if (!step.mUnchanged)
        rChain.Take(std::move(r.mMesh), r.mPointMap, r.mCellMaps);
    return step;
}

RepairLadderStep rld_islands(detail::RepairChain& rChain, const RemoveIslandsOptions& rOptions) {
    RepairLadderStep step;
    RemoveIslandsOptions o = rOptions;
    o.mDryRun = false;
    const Mesh& r_in = rChain.Current();
    RemoveIslandsResult r = remove_islands(detail::RepairIdTags::Tagged(r_in), o);
    step.mCounts = {{"num_components", r.mNumComponents},
                    {"num_removed", r.mNumRemoved},
                    {"num_cells_removed", r.mNumCellsRemoved},
                    {"num_points_removed", r.mNumPointsRemoved}};
    step.mUnchanged = r.mNumRemoved == 0;
    if (step.mUnchanged)
        return step;
    std::vector<std::size_t> cells;
    for (const auto cb : r_in.CellRange())
        cells.push_back(cb.NumCells());
    NDArray point_map;
    std::vector<NDArray> cell_maps;
    Mesh next =
        detail::RepairIdTags::Untagged(r.mMesh, r_in.NumPoints(), cells, point_map, cell_maps);
    rChain.Take(std::move(next), point_map, cell_maps);
    return step;
}

RepairLadderStep rld_step(detail::RepairChain& rChain, const std::string& rName,
                          const RepairLadderOptions& rOptions) {
    const Mesh& r_mesh = rChain.Current();
    if (rName == "clean") {
        CleanOptions o;
        o.weld = true;
        (rOptions.mRelative ? o.rtol : o.atol) = rOptions.mWeldTolerance;
        if (rOptions.mRelative && !(o.rtol > 0.0))
            o.atol = 0.0;
        return rld_clean(rChain, o);
    }
    if (rName == "remove_orphans") {
        CleanOptions o;
        o.drop_degenerate = false;
        o.drop_duplicate_cells = false;
        return rld_clean(rChain, o);
    }
    if (rName == "remove_islands")
        return rld_islands(rChain, rOptions.mIslands);
    RepairStepResult r;
    if (rName == "split_non_manifold") {
        r = split_non_manifold(r_mesh);
    } else if (rName == "orient" || rName == "orient_outward") {
        r = detail::orient_surface_cells(r_mesh, rName == "orient_outward");
    } else if (rName == "stitch") {
        StitchOptions o = rOptions.mStitch;
        o.mRecordParentIds = false;
        r = stitch(r_mesh, o);
    } else if (rName == "fill_holes") {
        FillHolesOptions o = rOptions.mFillHoles;
        o.mRecordParentIds = false;
        r = fill_holes(r_mesh, o);
    } else if (rName == "remove_degenerate_faces") {
        RemoveDegenerateFacesOptions o = rOptions.mDegenerate;
        o.mRecordParentIds = false;
        r = remove_degenerate_faces(r_mesh, o);
    } else {
        ResolveSelfIntersectionsOptions o = rOptions.mIntersections;
        o.mRecordParentIds = false;
        r = resolve_self_intersections(r_mesh, o);
    }
    RepairLadderStep step;
    static_cast<RepairStepReport&>(step) = static_cast<const RepairStepReport&>(r);
    rChain.Take(std::move(r));
    return step;
}

}  // namespace

std::vector<std::string> repair_ladder_default_steps(const RepairLadderOptions& rOptions) {
    std::vector<std::string> out{
        "clean",          "split_non_manifold",     "orient", "stitch", "fill_holes",
        "orient_outward", "remove_degenerate_faces"};
    if (rOptions.mResolveSelfIntersections)
        out.emplace_back("resolve_self_intersections");
    if (rOptions.mRemoveIslands)
        out.emplace_back("remove_islands");
    out.emplace_back("remove_orphans");
    return out;
}

RepairLadderResult repair_ladder(const Mesh& rMesh, const RepairLadderOptions& rOptions) {
    if (rOptions.mMaxRounds < 1)
        throw std::invalid_argument("meshio++: repair: max_rounds must be at least 1");
    if (!std::isfinite(rOptions.mWeldTolerance) || rOptions.mWeldTolerance < 0.0)
        throw std::invalid_argument(
            "meshio++: repair: the weld tolerance must be a finite number that is not negative");
    const std::vector<std::string> steps =
        rOptions.mSteps.empty() ? repair_ladder_default_steps(rOptions) : rOptions.mSteps;
    for (const std::string& r_step : steps)
        if (std::find(kRldSteps.begin(), kRldSteps.end(), r_step) == kRldSteps.end()) {
            std::string names;
            for (const char* p_name : kRldSteps)
                names.append(names.empty() ? "" : ", ").append(p_name);
            throw std::invalid_argument(std::string("meshio++: repair: unknown step '")
                                            .append(r_step)
                                            .append("'; the steps are ")
                                            .append(names));
        }
    RepairLadderResult out;
    out.mBefore = rld_diagnose(rMesh, rOptions);
    std::int64_t defects = rld_defects(out.mBefore);
    out.mAfter = out.mBefore;
    Mesh seeded;
    if (rOptions.mRecordParentIds) {
        seeded = detail::clone_mesh(rMesh);
        detail::seed_parent_ids(seeded);
    }
    detail::RepairChain chain(rOptions.mRecordParentIds ? seeded : rMesh);
    while (out.mRounds < rOptions.mMaxRounds) {
        detail::RepairChain round(chain.Current());
        for (const std::string& r_name : steps) {
            RepairLadderStep step = rld_step(round, r_name, rOptions);
            step.mRound = out.mRounds + 1;
            step.mName = r_name;
            out.mSteps.push_back(std::move(step));
        }
        ++out.mRounds;
        if (!round.HasChanged())
            break;
        DiagnoseReport report = rld_diagnose(round.Current(), rOptions);
        const std::int64_t left = rld_defects(report);
        // The steps one by one keep what the user asked for even when the count
        // stays: only a round that made things worse is taken back.
        if (left > defects) {
            RepairStepReport& r_last = out.mSteps.back();
            r_last.mWarnings.push_back("round " + std::to_string(out.mRounds) +
                                       " was taken back: it left " + std::to_string(left) +
                                       " defects where there were " + std::to_string(defects));
            break;
        }
        RepairStepResult done;
        round.Finish(done, false);
        chain.Take(std::move(done.mMesh), done.mPointMap, done.mCellMaps);
        out.mAfter = std::move(report);
        const bool fewer = left < defects;
        defects = left;
        if (!fewer || defects == 0)
            break;
    }
    out.mFullyRepaired = out.mAfter.mVerdict == DiagnoseVerdict::Clean;
    RepairStepResult last;
    chain.Finish(last, rOptions.mRecordParentIds);
    out.mMesh = std::move(last.mMesh);
    out.mPointMap = std::move(last.mPointMap);
    out.mCellMaps = std::move(last.mCellMaps);
    return out;
}

std::string repair_ladder_report_json(const RepairLadderResult& rResult, int Indent) {
    using detail::JsonValue;
    const auto parsed = [](const std::string& rText) {
        return detail::parse_json(rText, "repair");
    };
    JsonValue out = JsonValue::Object();
    out.Add("before", parsed(diagnose_report_json(rResult.mBefore, 0)));
    out.Add("after", parsed(diagnose_report_json(rResult.mAfter, 0)));
    JsonValue steps = JsonValue::Array();
    for (const RepairLadderStep& r_step : rResult.mSteps) {
        JsonValue& r_entry = steps.Push(JsonValue::Object());
        r_entry.Add("round", JsonValue::Integer(r_step.mRound));
        r_entry.Add("step", JsonValue::String(r_step.mName));
        r_entry.Add("report", parsed(repair_step_report_json(r_step, 0)));
    }
    out.Add("steps", std::move(steps));
    out.Add("rounds", JsonValue::Integer(rResult.mRounds));
    out.Add("fully_repaired", JsonValue::Boolean(rResult.mFullyRepaired));
    return detail::write_json(out, Indent);
}

std::string repair_ladder_summary(const RepairLadderResult& rResult) {
    std::string out;
    for (const RepairLadderStep& r_step : rResult.mSteps)
        if (!r_step.mUnchanged)
            out += "round " + std::to_string(r_step.mRound) + ", " + r_step.mName + "\n" +
                   repair_step_summary(r_step);
    out += "before: " + diagnose_summary(rResult.mBefore);
    out += "after: " + diagnose_summary(rResult.mAfter);
    return out;
}

}  // namespace meshioplusplus
