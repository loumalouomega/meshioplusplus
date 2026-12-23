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
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/operations/clean.hpp"
#include "meshioplusplus/operations/repair_ladder.hpp"
#include "meshioplusplus/operations/split_non_manifold.hpp"

// Project includes (private, not installed)
#include "../detail/json_value.hpp"
#include "../detail/repair_chain.hpp"
#include "../detail/surface_edit.hpp"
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

// Needles and caps, which are ugly but no defect to `diagnose`.
std::int64_t rld_shapes(const DiagnoseReport& rReport) {
    return rReport.mSurface ? rReport.mSurface->mNumNeedles + rReport.mSurface->mNumCaps : 0;
}

// Everything a step can mend, counted.
std::int64_t rld_defects(const DiagnoseReport& rReport) {
    if (!rReport.mSurface)
        return 0;
    const DiagnoseSurface& s = *rReport.mSurface;
    return s.mNumUnreferencedPoints + s.mNumDuplicatePoints + s.mNumDegenerateCells +
           s.mNumZeroAreaCells + rld_shapes(rReport) + s.mNumDuplicateCells + s.mNumBoundaryEdges +
           s.mNumNonManifoldEdges + s.mNumNonManifoldVertices + s.mNumInconsistentEdges +
           s.mNumInsideOutComponents + s.mNumSelfIntersectingPairs.value_or(0) + s.mNumTJunctions;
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

void rld_check_fallback(const Mesh& rMesh, const RepairLadderOptions& rOptions) {
    if (rOptions.mFallback != RepairFallback::Full)
        return;
    if (!rOptions.mFillHoles.mKeepBoundaries.empty())
        throw std::invalid_argument(
            "meshio++: repair: fallback full makes a closed surface, so it cannot go with "
            "keep_boundaries: use fallback local");
    for (const auto cb : rMesh.CellRange())
        if (cb.NumCells() > 0 && cell_type_dimension(cell_type_from_name(cb.Type())) != 2)
            throw std::invalid_argument(
                std::string("meshio++: repair: fallback full would drop the cells of type ")
                    .append(cb.Type())
                    .append(": use fallback local"));
}

// No cell or point of a full wrap is one of the input's.
void rld_forget_origin(const Mesh& rFrom, WrapResult& rResult) {
    const auto none = [](std::size_t N) {
        NDArray a(DType::Int64, {N});
        std::fill_n(a.As<std::int64_t>(), N, std::int64_t{-1});
        return a;
    };
    rResult.mPointMap = none(rFrom.NumPoints());
    for (const auto cb : rFrom.CellRange())
        rResult.mCellMaps.push_back(none(cb.NumCells()));
    if (!rFrom.HasPointData(kRepairSourcePointName))
        return;
    rResult.mMesh.AddPointData(kRepairSourcePointName, none(rResult.mMesh.NumPoints()));
    std::vector<NDArray> blocks;
    for (const auto cb : rResult.mMesh.CellRange())
        blocks.push_back(none(cb.NumCells()));
    rResult.mMesh.AddCellData(kRepairParentCellName, std::move(blocks));
}

// Wrap what is left, and mend the needles and caps of that when the steps do so.
void rld_fallback(detail::RepairChain& rChain, const std::vector<std::string>& rSteps,
                  const RepairLadderOptions& rOptions, std::int64_t Defects,
                  RepairLadderResult& rResult) {
    const Mesh& r_in = rChain.Current();
    WrapOptions o = rOptions.mWrap;
    o.mLocal = rOptions.mFallback == RepairFallback::Local;
    o.mTransferData = true;
    o.mKeepBoundaries = rOptions.mFillHoles.mKeepBoundaries;
    o.mMaxHoleSize = rOptions.mFillHoles.mMaxHoleSize;
    if (rOptions.mFillHoles.mRelative != o.mRelative) {
        const double diagonal =
            detail::SurfaceEdit(r_in, "repair", detail::SurfaceFaces::AsStored).Diagonal();
        if (diagonal > 0.0)
            o.mMaxHoleSize = o.mRelative ? o.mMaxHoleSize / diagonal : o.mMaxHoleSize * diagonal;
    }
    detail::RepairChain trial(r_in);
    const auto log = [&](const char* pName, const RepairStepReport& rReport) {
        RepairLadderStep step;
        static_cast<RepairStepReport&>(step) = rReport;
        step.mRound = rResult.mRounds;
        step.mName = pName;
        rResult.mSteps.push_back(std::move(step));
    };
    WrapResult wrapped = wrap(r_in, o);
    log("wrap", wrapped);
    const std::size_t at = rResult.mSteps.size() - 1;
    const auto back = [&](const std::string& rWhy) {
        rResult.mSteps[at].mWarnings.push_back("the wrap was taken back: " + rWhy);
    };
    if (wrapped.mMesh.NumPoints() == 0)
        return back("the surface encloses nothing");
    if (!o.mLocal)
        rld_forget_origin(r_in, wrapped);
    trial.Take(std::move(wrapped));
    if (!trial.HasChanged())
        return;
    if (std::find(rSteps.begin(), rSteps.end(), "remove_degenerate_faces") != rSteps.end())
        log("remove_degenerate_faces", rld_step(trial, "remove_degenerate_faces", rOptions));
    DiagnoseReport report = rld_diagnose(trial.Current(), rOptions);
    // A new surface may have more needles and caps: these do not weigh against holes.
    const std::int64_t left = rld_defects(report) - rld_shapes(report);
    if (left >= Defects)
        return back("it left " + std::to_string(left) + " defects where there were " +
                    std::to_string(Defects));
    RepairStepResult done;
    trial.Finish(done, false);
    rChain.Take(std::move(done.mMesh), done.mPointMap, done.mCellMaps);
    rResult.mAfter = std::move(report);
}

}  // namespace

RepairFallback repair_fallback_from_name(const std::string& rName) {
    if (rName == "none")
        return RepairFallback::None;
    if (rName == "local")
        return RepairFallback::Local;
    if (rName == "full")
        return RepairFallback::Full;
    throw std::invalid_argument(std::string("meshio++: repair: unknown fallback '")
                                    .append(rName)
                                    .append("'; it is none, local or full"));
}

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
    rld_check_fallback(rMesh, rOptions);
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
    defects -= rld_shapes(out.mAfter);
    if (rOptions.mFallback != RepairFallback::None && defects > 0)
        rld_fallback(chain, steps, rOptions, defects, out);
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
