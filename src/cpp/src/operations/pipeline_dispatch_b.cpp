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

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <numbers>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <string>
#include <utility>
#include <variant>
#include <vector>
#include <unordered_set>

// Project includes
#include "meshioplusplus/operations/pipeline.hpp"
#include "meshioplusplus/detail/length_unit.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/registry.hpp"
#include "meshioplusplus/skin.hpp"
#include "meshioplusplus/operations/agglomerate.hpp"
#include "meshioplusplus/operations/clean.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/operations/dec_operators.hpp"
#include "meshioplusplus/operations/error_metric.hpp"
#include "meshioplusplus/operations/vector_field_topology.hpp"
#include "meshioplusplus/operations/vortex_criteria.hpp"
#include "meshioplusplus/operations/render.hpp"
#include "meshioplusplus/operations/curvature.hpp"
#include "meshioplusplus/operations/feature_edges.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/operations/iga.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "meshioplusplus/operations/boundary_layer.hpp"
#include "meshioplusplus/operations/extrude.hpp"
#include "meshioplusplus/operations/clean_quads.hpp"
#include "meshioplusplus/operations/pillow_hex.hpp"
#include "meshioplusplus/operations/sweep_hex.hpp"
#include "meshioplusplus/operations/sweep_path.hpp"
#include "meshioplusplus/operations/untangle_curved.hpp"
#include "meshioplusplus/operations/mirror.hpp"
#include "meshioplusplus/operations/tetrahedralize.hpp"
#include "meshioplusplus/operations/project_to_cad.hpp"
#include "meshioplusplus/formats/cad_json.hpp"
#include "meshioplusplus/formats/iges.hpp"
#include "meshioplusplus/formats/mfem.hpp"
#include "meshioplusplus/formats/step.hpp"
#include "meshioplusplus/operations/fit_primitives.hpp"
#include "meshioplusplus/operations/refine_patches.hpp"
#include "meshioplusplus/operations/segment.hpp"
#include "meshioplusplus/operations/select.hpp"
#include "meshioplusplus/operations/tessellate.hpp"
#include "meshioplusplus/operations/tet_poly.hpp"
#include "meshioplusplus/operations/interfaces.hpp"
#include "meshioplusplus/operations/normals.hpp"
#include "meshioplusplus/operations/quality_gate.hpp"
#include "meshioplusplus/operations/check_conformity.hpp"
#include "meshioplusplus/operations/check_tetrahedra.hpp"
#include "meshioplusplus/operations/find_intersections.hpp"
#include "meshioplusplus/operations/thickness.hpp"
#include "meshioplusplus/operations/deviation.hpp"
#include "meshioplusplus/operations/bake_texture.hpp"
#include "meshioplusplus/operations/colorize.hpp"
#include "meshioplusplus/operations/region_ops.hpp"
#include "meshioplusplus/operations/repair.hpp"
#include "meshioplusplus/operations/split_non_manifold.hpp"
#include "meshioplusplus/operations/fill_holes.hpp"
#include "meshioplusplus/operations/fix_cell_orientation.hpp"
#include "meshioplusplus/operations/stitch.hpp"
#include "meshioplusplus/operations/remove_degenerate_faces.hpp"
#include "meshioplusplus/operations/resolve_self_intersections.hpp"
#include "meshioplusplus/operations/wrap.hpp"
#include "meshioplusplus/operations/repair_ladder.hpp"
#include "meshioplusplus/operations/coordinates.hpp"
#include "meshioplusplus/operations/hull.hpp"
#include "meshioplusplus/operations/filter_points.hpp"
#include "meshioplusplus/operations/point_normals.hpp"
#include "meshioplusplus/operations/reconstruct_surface.hpp"
#include "meshioplusplus/operations/remesh_quads.hpp"
#include "meshioplusplus/operations/cut.hpp"
#include "meshioplusplus/operations/streamlines.hpp"
#include "meshioplusplus/operations/registration.hpp"
#include "meshioplusplus/operations/auto_align.hpp"
#include "meshioplusplus/operations/fit_curves.hpp"
#include "meshioplusplus/operations/silhouette.hpp"
#include "meshioplusplus/operations/measure.hpp"
#include "meshioplusplus/operations/remove_islands.hpp"
#include "meshioplusplus/operations/flip_normals.hpp"
#include "meshioplusplus/operations/clip.hpp"
#include "meshioplusplus/operations/offset_surface.hpp"
#include "meshioplusplus/operations/constrain_primitives.hpp"
#include "meshioplusplus/operations/fit_cad_loop.hpp"
#include "meshioplusplus/operations/profile_solid.hpp"
#include "meshioplusplus/operations/eigenmodes.hpp"
#include "meshioplusplus/operations/deform_arap.hpp"
#include "meshioplusplus/operations/deform_cage.hpp"
#include "meshioplusplus/operations/morph.hpp"
#include "meshioplusplus/operations/untangle.hpp"
#include "meshioplusplus/operations/metric.hpp"
#include "meshioplusplus/operations/geodesic.hpp"
#include "meshioplusplus/operations/parameterize.hpp"
#include "meshioplusplus/operations/sobolev_deform.hpp"
#include "meshioplusplus/operations/crop.hpp"
#include "meshioplusplus/operations/data_average.hpp"
#include "meshioplusplus/operations/data_calc.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/operations/data_condition.hpp"
#include "meshioplusplus/operations/tensor_invariants.hpp"
#include "meshioplusplus/operations/data_manage.hpp"
#include "meshioplusplus/operations/decimate.hpp"
#include "meshioplusplus/operations/decimate_volume.hpp"
#include "meshioplusplus/operations/error.hpp"
#include "meshioplusplus/operations/error_size.hpp"
#include "meshioplusplus/operations/gradient.hpp"
#include "meshioplusplus/operations/hessian.hpp"
#include "meshioplusplus/operations/isosurface.hpp"
#include "meshioplusplus/operations/sdf.hpp"
#include "meshioplusplus/operations/voxelize.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/octree.hpp"
#include "meshioplusplus/operations/octree_mesh.hpp"
#include "meshioplusplus/operations/partition.hpp"
#include "meshioplusplus/operations/merge.hpp"
#include "meshioplusplus/operations/interpolate.hpp"
#include "meshioplusplus/operations/split.hpp"
#include "meshioplusplus/operations/undo_green.hpp"
#include "meshioplusplus/operations/quality.hpp"
#include "meshioplusplus/operations/refine.hpp"
#include "meshioplusplus/operations/reorder.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "meshioplusplus/operations/slice.hpp"
#include "meshioplusplus/operations/smooth.hpp"
#include "meshioplusplus/operations/sniff.hpp"
#include "meshioplusplus/operations/subdivide.hpp"
#include "meshioplusplus/operations/subdivide_surface.hpp"
#include "meshioplusplus/operations/units.hpp"
#include "meshioplusplus/operations/mesh_boolean.hpp"
#include "meshioplusplus/operations/surface.hpp"
#include "meshioplusplus/operations/transform.hpp"
#include "meshioplusplus/operations/mmg.hpp"
#include "meshioplusplus/operations/remesh.hpp"
#include "meshioplusplus/operations/remesh_volume.hpp"
#include "meshioplusplus/operations/optimize_volume.hpp"
#include "meshioplusplus/operations/adapt_surface.hpp"
#include "meshioplusplus/operations/adapt_volume.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "../detail/ghost_names.hpp"

#include "pipeline_table.hpp"
#include "../detail/text_utils.hpp"

#include "pipeline_internal.hpp"

namespace meshioplusplus::detail {

namespace {

/// `num_faces_added` -> `NumFacesAdded`: a report's count as a pipeline counter.
std::string pipe_b_counter_name(const std::string& rName) {
    std::string out;
    bool start = true;
    for (const char c : rName) {
        if (c == '_') {
            start = true;
            continue;
        }
        out += start && c >= 'a' && c <= 'z' ? static_cast<char>(c - 'a' + 'A') : c;
        start = false;
    }
    return out;
}

}  // namespace

std::optional<Mesh> pipe_try_dispatch_b(Mesh& mesh, const PipelineStep& rStep,
                                        PipelineReport& rReport) {
    const std::string& op = rStep.mOp;
    if (op == "EditRegions") {
        // One edit per step: a pipeline value is flat, and a list of edits is
        // just a list of steps.
        RegionEdit edit;
        edit.mOp = region_op_from_name(pipe_text(rStep, "Edit", ""));
        const std::string kind = pipe_text(rStep, "Kind", "");
        for (const std::string& name : pipe_svec(rStep, "Inputs")) {
            RegionSelector sel;
            sel.mName = name;
            if (!kind.empty())
                sel.mKind = static_cast<std::int32_t>(region_kind_from_name(kind));
            edit.mInputs.push_back(sel);
        }
        edit.mOutputName = pipe_text(rStep, "Output", "");
        if (pipe_find(rStep, "Dim"))
            edit.mOutputDim = static_cast<std::int64_t>(pipe_number(rStep, "Dim", -1.0));
        if (pipe_find(rStep, "Tag"))
            edit.mOutputTag = static_cast<std::int64_t>(pipe_number(rStep, "Tag", -1.0));
        edit.mKeepInputs = pipe_flag(rStep, "KeepInputs", true);
        Mesh out = edit_regions(mesh, {edit});
        pipe_push_step(rReport, rStep, {{"NumRegions", static_cast<double>(out.NumRegions())}});
        return out;
    }
    if (op == "RegionAdjacency") {
        std::vector<RegionSelector> selectors;
        for (const std::string& name : pipe_svec(rStep, "Regions")) {
            RegionSelector selector;
            selector.mName = name;
            selector.mKind = static_cast<std::int32_t>(RegionKind::Cell);
            selectors.push_back(std::move(selector));
        }
        Mesh out = region_adjacency(mesh, selectors);
        std::int64_t facets = 0;
        double measure = 0.0;
        for (std::size_t b = 0; b < out.NumCellBlocks(); ++b) {
            facets += static_cast<std::int64_t>(out.Cells(b).NumCells());
            const NDArray& values = out.CellData("interface:measure", b);
            for (std::size_t i = 0; i < values.Size(); ++i)
                measure += detail::read_double(values, i);
        }
        pipe_push_step(rReport, rStep,
                       {{"NumFacets", static_cast<double>(facets)}, {"Measure", measure}});
        return out;
    }
    if (op == "FindInterface") {
        RegionSelector region_a, region_b;
        region_a.mName = pipe_text(rStep, "RegionA", "");
        region_a.mKind = static_cast<std::int32_t>(RegionKind::Cell);
        region_b.mName = pipe_text(rStep, "RegionB", "");
        region_b.mKind = static_cast<std::int32_t>(RegionKind::Cell);
        FindInterfaceOptions options;
        const std::string mode = pipe_text(rStep, "Mode", "conforming");
        if (mode == "conforming")
            options.mMode = InterfaceMode::Conforming;
        else if (mode == "proximity")
            options.mMode = InterfaceMode::Proximity;
        else
            throw std::invalid_argument(
                "meshio++: pipeline: FindInterface Mode must be conforming or proximity");
        const std::string master = pipe_text(rStep, "Master", "a");
        if (master == "a")
            options.mMaster = InterfaceMaster::A;
        else if (master == "b")
            options.mMaster = InterfaceMaster::B;
        else
            throw std::invalid_argument("meshio++: pipeline: FindInterface Master must be a or b");
        options.mGapTolerance = pipe_number(rStep, "GapTolerance", 0.0);
        options.mAngleTolerance = pipe_number(rStep, "AngleTolerance", 30.0);
        options.mOverlapTolerance = pipe_number(rStep, "OverlapTolerance", 0.0);
        FindInterfaceResult result = find_interface(mesh, region_a, region_b, options);
        pipe_push_step(rReport, rStep,
                       {{"NumPairs", static_cast<double>(result.mReport.mNumPairs)},
                        {"Area", result.mReport.mArea},
                        {"MaxGap", result.mReport.mMaxGap},
                        {"UnmatchedA", static_cast<double>(result.mReport.mUnmatchedA)},
                        {"UnmatchedB", static_cast<double>(result.mReport.mUnmatchedB)}});
        return std::move(result.mMesh);
    }
    if (op == "SplitInterface") {
        RegionSelector side;
        side.mName = pipe_text(rStep, "Region", "");
        side.mKind = static_cast<std::int32_t>(RegionKind::Side);
        SplitInterfaceOptions options;
        options.mAddCohesive = pipe_flag(rStep, "AddCohesive", false);
        SplitInterfaceResult result = split_interface(mesh, side, options);
        pipe_push_step(rReport, rStep,
                       {{"NumDuplicatedPoints", static_cast<double>(result.mNumDuplicatedPoints)},
                        {"NumCohesiveCells", static_cast<double>(result.mNumCohesiveCells)}});
        return std::move(result.mMesh);
    }
    if (op == "Normals") {
        // An absent SplitAngle means one smooth normal per point; a number is
        // the crease angle in degrees, and the split appends points.
        NormalsOptions opts;
        opts.mPointNormals = pipe_flag(rStep, "PointNormals", true);
        opts.mCellNormals = pipe_flag(rStep, "CellNormals", false);
        opts.mWeight = sdf_weight_from_name(pipe_text(rStep, "Weight", "angle"));
        if (pipe_find(rStep, "SplitAngle")) {
            opts.mSplit = true;
            opts.mSplitAngle = pipe_number(rStep, "SplitAngle", 30.0);
        }
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        opts.mRegion = pipe_text(rStep, "Region", "");
        NormalsResult nr = compute_normals(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumIsolated", static_cast<double>(nr.mNumIsolated)},
                        {"NumUndefined", static_cast<double>(nr.mNumUndefined)},
                        {"NumDegenerate", static_cast<double>(nr.mNumDegenerate)},
                        {"NumSplitPoints", static_cast<double>(nr.mNumSplitPoints)},
                        {"NumAddedPoints", static_cast<double>(nr.mNumAddedPoints)}});
        if (nr.mQuality.mInconsistentPairs > 0 && !opts.mSplit)
            rReport.mWarnings.push_back(
                "normals: " + std::to_string(nr.mQuality.mInconsistentPairs) +
                " edge pair(s) wind the same way, so the normals there average faces that "
                "disagree about which side is out");
        return std::move(nr.mMesh);
    }
    if (op == "Repair") {
        RepairOptions opts;
        opts.mFixOrientation = pipe_flag(rStep, "FixOrientation", true);
        opts.mOrientOutward = pipe_flag(rStep, "OrientOutward", true);
        opts.mFillHoles = pipe_flag(rStep, "FillHoles", true);
        opts.mSplitNonManifold = pipe_flag(rStep, "SplitNonManifold", true);
        opts.mMaxHoleEdges = static_cast<std::int64_t>(pipe_number(rStep, "MaxHoleEdges", 10));
        opts.mWeldTolerance = pipe_number(rStep, "WeldTolerance", 0.0);
        opts.mRecordProvenance = pipe_flag(rStep, "RecordProvenance", false);
        opts.mFillStyle = repair_fill_style_from_name(pipe_text(rStep, "FillStyle", "fan"));
        opts.mOrient = pipe_text(rStep, "Orient", "");
        opts.mMaxHoleSize = pipe_number(rStep, "MaxHoleSize", 0.0);
        opts.mRefineHoles = pipe_flag(rStep, "Refine", true);
        RepairResult rr = repair(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumFlipped", static_cast<double>(rr.mNumFlipped)},
                        {"NumComponents", static_cast<double>(rr.mNumComponents)},
                        {"NumVerticesSplit", static_cast<double>(rr.mNumVerticesSplit)},
                        {"NumHolesFilled", static_cast<double>(rr.mNumHolesFilled)},
                        {"NumHolesSkipped", static_cast<double>(rr.mNumHolesSkipped)},
                        {"NumFacesAdded", static_cast<double>(rr.mNumFacesAdded)},
                        {"NumPointsAdded", static_cast<double>(rr.mNumPointsAdded)},
                        {"PointsWelded", static_cast<double>(rr.mPointsWelded)}});
        // What repair could NOT fix is worth saying: a component whose
        // orientation has no consistent assignment, and non-manifold edges,
        // which are counted rather than split.
        if (rr.mNumUnorientable > 0)
            rReport.mWarnings.push_back(
                "repair: " + std::to_string(rr.mNumUnorientable) +
                " component(s) are not orientable; their winding is a best effort");
        if (rr.mQualityAfter.mNonManifoldEdges > 0)
            rReport.mWarnings.push_back(
                "repair: " + std::to_string(rr.mQualityAfter.mNonManifoldEdges) +
                " non-manifold edge(s) remain; repair counts them, it does not split them");
        return std::move(rr.mMesh);
    }
    // The repair operations: every count of the report is a counter, and what was
    // skipped or warned about joins the pipeline's warnings.
    const auto repair_done = [&](const RepairStepReport& rR) {
        std::vector<std::pair<std::string, double>> counters;
        counters.reserve(rR.mCounts.size());
        for (const auto& [name, value] : rR.mCounts)
            counters.emplace_back(pipe_b_counter_name(name), static_cast<double>(value));
        pipe_push_step(rReport, rStep, std::move(counters));
        for (const RepairSkipped& r_s : rR.mSkipped)
            rReport.mWarnings.push_back(std::string(op)
                                            .append(": skipped ")
                                            .append(r_s.mWhat)
                                            .append(": ")
                                            .append(r_s.mReason));
        for (const std::string& r_w : rR.mWarnings)
            rReport.mWarnings.push_back(std::string(op).append(": ").append(r_w));
    };
    if (op == "SplitNonManifold") {
        SplitNonManifoldOptions opts;
        opts.mVertices = pipe_flag(rStep, "Vertices", true);
        opts.mEdges = pipe_flag(rStep, "Edges", true);
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        RepairStepResult r = split_non_manifold(mesh, opts);
        repair_done(r);
        return std::move(r.mMesh);
    }
    if (op == "FillHoles") {
        FillHolesOptions opts;
        opts.mMaxHoleEdges = static_cast<std::int64_t>(pipe_number(rStep, "MaxHoleEdges", 100));
        opts.mMaxHoleSize = pipe_number(rStep, "MaxHoleSize", 0.1);
        opts.mRelative = pipe_flag(rStep, "Relative", true);
        opts.mFillStyle = repair_fill_style_from_name(pipe_text(rStep, "FillStyle", "curved"));
        opts.mRefine = pipe_flag(rStep, "Refine", true);
        opts.mDensity = pipe_number(rStep, "Density", std::numbers::sqrt2);
        opts.mKeepBoundaries = pipe_svec(rStep, "KeepBoundaries");
        opts.mFillValue = pipe_number(rStep, "FillValue", std::numeric_limits<double>::quiet_NaN());
        opts.mRegionForNewCells = pipe_text(rStep, "RegionForNewCells", "");
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        RepairStepResult r = fill_holes(mesh, opts);
        repair_done(r);
        return std::move(r.mMesh);
    }
    if (op == "FixCellOrientation") {
        FixCellOrientationOptions opts;
        opts.mTypes = pipe_svec(rStep, "Types");
        RepairStepResult r = fix_cell_orientation(mesh, opts);
        repair_done(r);
        return std::move(r.mMesh);
    }
    if (op == "Stitch") {
        StitchOptions opts;
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-06);
        opts.mRelative = pipe_flag(rStep, "Relative", true);
        opts.mTJunctions = pipe_flag(rStep, "TJunctions", true);
        opts.mOnlyWithinComponent = pipe_flag(rStep, "OnlyWithinComponent", false);
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        RepairStepResult r = stitch(mesh, opts);
        repair_done(r);
        return std::move(r.mMesh);
    }
    if (op == "RemoveDegenerateFaces") {
        RemoveDegenerateFacesOptions opts;
        opts.mNeedleRatio = pipe_number(rStep, "NeedleRatio", 0.01);
        opts.mCapAngle = pipe_number(rStep, "CapAngle", 177.0);
        opts.mMaxIterations = static_cast<int>(pipe_number(rStep, "MaxIterations", 10));
        opts.mPreserveBoundary = pipe_flag(rStep, "PreserveBoundary", true);
        opts.mPreserveFeatures = pipe_flag(rStep, "PreserveFeatures", true);
        opts.mFeatureAngle = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        RepairStepResult r = remove_degenerate_faces(mesh, opts);
        repair_done(r);
        return std::move(r.mMesh);
    }
    if (op == "ResolveSelfIntersections") {
        ResolveSelfIntersectionsOptions opts;
        opts.mRing = static_cast<int>(pipe_number(rStep, "Ring", 1));
        opts.mMaxIterations = static_cast<int>(pipe_number(rStep, "MaxIterations", 10));
        opts.mMaxHoleEdges = static_cast<std::int64_t>(pipe_number(rStep, "MaxHoleEdges", 100));
        opts.mFillValue = pipe_number(rStep, "FillValue", std::numeric_limits<double>::quiet_NaN());
        opts.mRegionForNewCells = pipe_text(rStep, "RegionForNewCells", "");
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        RepairStepResult r = resolve_self_intersections(mesh, opts);
        repair_done(r);
        return std::move(r.mMesh);
    }
    if (op == "Wrap") {
        WrapOptions opts;
        opts.mCellSize = pipe_number(rStep, "CellSize", 0.01);
        opts.mOffset = pipe_number(rStep, "Offset", 0.0);
        opts.mRelative = pipe_flag(rStep, "Relative", true);
        opts.mIsovalue = pipe_number(rStep, "Isovalue", 0.5);
        opts.mProject = pipe_flag(rStep, "Project", true);
        opts.mMaxCells = static_cast<std::int64_t>(pipe_number(rStep, "MaxCells", 20000000));
        opts.mSharpEdges = pipe_flag(rStep, "SharpEdges", false);
        opts.mFeatureAngle = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mCloseGaps = pipe_number(rStep, "CloseGaps", 0.0);
        opts.mTransferData = pipe_flag(rStep, "TransferData", false);
        opts.mLocal = pipe_flag(rStep, "Local", false);
        opts.mRings = static_cast<int>(pipe_number(rStep, "Rings", 1));
        opts.mMaxHoleSize = pipe_number(rStep, "MaxHoleSize", 0.1);
        opts.mKeepBoundaries = pipe_svec(rStep, "KeepBoundaries");
        WrapResult r = wrap(mesh, opts);
        repair_done(r);
        return std::move(r.mMesh);
    }
    if (op == "RepairLadder") {
        RepairLadderOptions opts;
        opts.mSteps = pipe_svec(rStep, "Steps");
        opts.mMaxRounds = static_cast<int>(pipe_number(rStep, "MaxRounds", 3));
        opts.mWeldTolerance = pipe_number(rStep, "WeldTolerance", 1e-09);
        opts.mRelative = pipe_flag(rStep, "Relative", true);
        opts.mCheckIntersections = pipe_flag(rStep, "CheckIntersections", true);
        opts.mResolveSelfIntersections = pipe_flag(rStep, "ResolveSelfIntersections", false);
        opts.mRemoveIslands = pipe_flag(rStep, "RemoveIslands", false);
        opts.mStitch.mTolerance = pipe_number(rStep, "StitchTolerance", 1e-06);
        opts.mFillHoles.mMaxHoleEdges =
            static_cast<std::int64_t>(pipe_number(rStep, "MaxHoleEdges", 100));
        opts.mFillHoles.mMaxHoleSize = pipe_number(rStep, "MaxHoleSize", 0.1);
        opts.mFillHoles.mFillStyle =
            repair_fill_style_from_name(pipe_text(rStep, "FillStyle", "curved"));
        opts.mFillHoles.mKeepBoundaries = pipe_svec(rStep, "KeepBoundaries");
        opts.mDegenerate.mNeedleRatio = pipe_number(rStep, "NeedleRatio", 0.01);
        opts.mDegenerate.mCapAngle = pipe_number(rStep, "CapAngle", 177.0);
        opts.mDegenerate.mFeatureAngle = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mIntersections.mRing = static_cast<int>(pipe_number(rStep, "Ring", 1));
        opts.mIslands.mMinDiagonal = pipe_number(rStep, "MinIslandDiagonal", 0.01);
        opts.mFillHoles.mFillValue =
            pipe_number(rStep, "FillValue", std::numeric_limits<double>::quiet_NaN());
        opts.mFillHoles.mRegionForNewCells = pipe_text(rStep, "RegionForNewCells", "");
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        opts.mFallback = repair_fallback_from_name(pipe_text(rStep, "Fallback", "none"));
        opts.mWrap.mCellSize = pipe_number(rStep, "FallbackCellSize", 0.01);
        opts.mWrap.mSharpEdges = pipe_flag(rStep, "FallbackSharpEdges", false);
        RepairLadderResult r = repair_ladder(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"Rounds", static_cast<double>(r.mRounds)},
                        {"NumStepsRun", static_cast<double>(r.mSteps.size())},
                        {"VerdictBefore", static_cast<double>(r.mBefore.mVerdict)},
                        {"VerdictAfter", static_cast<double>(r.mAfter.mVerdict)},
                        {"FullyRepaired", r.mFullyRepaired ? 1.0 : 0.0}});
        return std::move(r.mMesh);
    }
    if (op == "SobolevDeform") {
        SobolevOptions opts;
        opts.mArrayName = pipe_text(rStep, "Array", "");
        opts.mLengthScale = pipe_number(rStep, "LengthScale", 0.0);
        opts.mFixedPointsArray = pipe_text(rStep, "FixedPointsArray", "");
        opts.mFixBoundary = pipe_flag(rStep, "FixBoundary", false);
        opts.mRecordFiltered = pipe_flag(rStep, "RecordFiltered", false);
        opts.mMaxIterations = static_cast<int>(pipe_number(rStep, "MaxIterations", 128));
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-10);
        SobolevResult sr = sobolev_deform(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumIterations", static_cast<double>(sr.mNumIterations)},
                        {"Residual", sr.mResidual},
                        {"Converged", sr.mConverged ? 1.0 : 0.0},
                        {"NumFixed", static_cast<double>(sr.mNumFixed)},
                        {"NumIsolated", static_cast<double>(sr.mNumIsolated)},
                        {"MaxDisplacement", sr.mMaxDisplacement}});
        if (!sr.mConverged)
            rReport.mWarnings.push_back("sobolev_deform: conjugate gradients did not converge in " +
                                        std::to_string(sr.mNumIterations) +
                                        " iteration(s); the last iterate is returned");
        return std::move(sr.mMesh);
    }
    if (op == "ConvexHull") {
        ConvexHullOptions opts;
        const double dimension = pipe_number(rStep, "Dimension", 0.0);
        opts.mDimension = static_cast<std::int32_t>(dimension);
        if (static_cast<double>(opts.mDimension) != dimension)
            throw std::invalid_argument("pipeline: ConvexHull: Dimension must be 0, 2 or 3");
        ConvexHullResult hr = convex_hull(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"Dimension", static_cast<double>(hr.mDimension)},
                        {"NumVertices", static_cast<double>(hr.mNumVertices)},
                        {"NumFacets", static_cast<double>(hr.mNumFacets)},
                        {"Area", hr.mArea},
                        {"Volume", hr.mVolume}});
        return std::move(hr.mMesh);
    }
    if (op == "PrepareMetric") {
        PrepareMetricOptions opts;
        opts.mArrays = pipe_svec(rStep, "Arrays");
        opts.mOutput = pipe_text(rStep, "Output", "metric");
        opts.mTargetVertices = pipe_number(rStep, "TargetVertices", 0.0);
        opts.mNorm = pipe_number(rStep, "Norm", 2.0);
        opts.mHmin = pipe_number(rStep, "Hmin", 0.0);
        opts.mHmax = pipe_number(rStep, "Hmax", 0.0);
        opts.mGradation = pipe_number(rStep, "Gradation", 0.0);
        const double sweeps = pipe_number(rStep, "MaxSweeps", 100.0);
        opts.mMaxSweeps = static_cast<std::int64_t>(sweeps);
        if (static_cast<double>(opts.mMaxSweeps) != sweeps)
            throw std::invalid_argument(pipe_err(rStep, "'MaxSweeps' must be an integer"));
        PrepareMetricResult pr = prepare_metric(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"ComplexityBefore", pr.mComplexityBefore},
                        {"ComplexityAfter", pr.mComplexityAfter},
                        {"NumGraded", static_cast<double>(pr.mNumGraded)}});
        return std::move(pr.mMesh);
    }
    // Math on meshes.
    if (op == "ErrorMetric") {
        ErrorMetricOptions opts;
        opts.mArrayName = pipe_text(rStep, "Array", "");
        opts.mTargetVertices = pipe_number(rStep, "TargetVertices", 0.0);
        opts.mNorm = pipe_number(rStep, "Norm", 2.0);
        opts.mHmin = pipe_number(rStep, "Hmin", 0.0);
        opts.mHmax = pipe_number(rStep, "Hmax", 0.0);
        opts.mGradation = pipe_number(rStep, "Gradation", 0.0);
        opts.mOutput = pipe_text(rStep, "Output", "metric");
        opts.mOverwrite = pipe_flag(rStep, "Overwrite", false);
        ErrorMetricResult r = error_metric(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"Complexity", r.mComplexity},
                        {"MaxAnisotropy", r.mMaxAnisotropy},
                        {"NumGraded", static_cast<double>(r.mNumGraded)},
                        {"NumUnrecovered", static_cast<double>(r.mNumUnrecovered)}});
        return std::move(r.mMesh);
    }
    if (op == "CheckCurvedJacobian") {
        CheckCurvedJacobianOptions opts;
        opts.mAttach = pipe_flag(rStep, "Attach", true);
        opts.mTighten = pipe_flag(rStep, "Tighten", false);
        opts.mMaxParts =
            pipe_integer<std::int64_t>(rStep, "MaxParts", pipe_number(rStep, "MaxParts", 4096.0));
        CheckCurvedJacobianResult r = check_curved_jacobian(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumChecked", static_cast<double>(r.mNumChecked)},
                        {"NumValid", static_cast<double>(r.mNumValid)},
                        {"NumInvalid", static_cast<double>(r.mNumInvalid)},
                        {"NumUndecided", static_cast<double>(r.mNumUndecided)},
                        {"NumSkipped", static_cast<double>(r.mNumSkipped)},
                        {"MinBound", r.mMinBound},
                        {"MinSampled", r.mMinSampled},
                        {"MinScaled", r.mMinScaled}});
        return std::move(r.mMesh);
    }
    if (op == "UntangleCurved") {
        UntangleCurvedOptions opts;
        opts.mFixBoundary = pipe_flag(rStep, "FixBoundary", true);
        opts.mMoveCorners = pipe_flag(rStep, "MoveCorners", true);
        opts.mTarget = pipe_number(rStep, "Target", 0.1);
        opts.mMaxIterations = pipe_integer<std::int64_t>(
            rStep, "MaxIterations", pipe_number(rStep, "MaxIterations", 100.0));
        opts.mRings = pipe_integer<std::int64_t>(rStep, "Rings", pipe_number(rStep, "Rings", 1.0));
        UntangleCurvedResult r = untangle_curved(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumChecked", static_cast<double>(r.mNumChecked)},
                        {"NumSkipped", static_cast<double>(r.mNumSkipped)},
                        {"NumInvalidBefore", static_cast<double>(r.mNumInvalidBefore)},
                        {"NumInvalidAfter", static_cast<double>(r.mNumInvalidAfter)},
                        {"NumMoved", static_cast<double>(r.mNumMoved)},
                        {"Iterations", static_cast<double>(r.mIterations)},
                        {"MinScaledBefore", r.mMinScaledBefore},
                        {"MinScaledAfter", r.mMinScaledAfter},
                        {"MaxDisplacement", r.mMaxDisplacement}});
        return std::move(r.mMesh);
    }
    if (op == "SweepPath") {
        SweepPathOptions opts;
        const std::vector<double> rail = pipe_dvec(rStep, "RailPoints");
        if (rail.size() % 3 != 0)
            throw std::invalid_argument(pipe_err(rStep, "'RailPoints' must be x, y, z triples"));
        for (std::size_t i = 0; i < rail.size(); i += 3)
            opts.mRailPoints.push_back({rail[i], rail[i + 1], rail[i + 2]});
        opts.mSmoothRailBspline = pipe_flag(rStep, "SmoothRail", false);
        opts.mSubdivisions = pipe_integer<std::int32_t>(rStep, "Subdivisions",
                                                        pipe_number(rStep, "Subdivisions", 0.0));
        opts.mScaleStart = pipe_number(rStep, "ScaleStart", 1.0);
        opts.mScaleEnd = pipe_number(rStep, "ScaleEnd", 1.0);
        opts.mTwistDeg = pipe_number(rStep, "Twist", 0.0);
        opts.mClosed = pipe_flag(rStep, "Closed", false);
        opts.mCapEnds = pipe_flag(rStep, "CapEnds", true);
        if (pipe_find(rStep, "Up"))
            pipe_vec3(rStep, "Up", opts.mUp.data());
        opts.mInPlace = pipe_flag(rStep, "InPlace", false);
        opts.mAllowFolded = pipe_flag(rStep, "AllowFolded", false);
        opts.mRecordLayers = pipe_flag(rStep, "RecordLayers", false);
        opts.mMaxCells = pipe_integer<std::int64_t>(rStep, "MaxCells",
                                                    pipe_number(rStep, "MaxCells", 20000000.0));
        SweepPathResult r = sweep_path(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumLayers", static_cast<double>(r.mNumLayers)},
                        {"NumCells", static_cast<double>(r.mSweep.mNumCells)},
                        {"NumHexahedra", static_cast<double>(r.mSweep.mNumHexahedra)},
                        {"NumWedges", static_cast<double>(r.mSweep.mNumWedges)},
                        {"NumQuads", static_cast<double>(r.mSweep.mNumQuads)},
                        {"NumCapTriangles", static_cast<double>(r.mNumCapTriangles)},
                        {"NumFlipped", static_cast<double>(r.mSweep.mNumFlipped)},
                        {"NumFolded", static_cast<double>(r.mNumFolded)},
                        {"Length", r.mLength},
                        {"Holonomy", r.mHolonomyDeg},
                        {"MinScaledJacobian", r.mSweep.mMinScaledJacobian}});
        return std::move(r.mSweep.mMesh);
    }
    if (op == "SweepHex") {
        SweepHexOptions opts;
        opts.mSourceRegion = pipe_text(rStep, "Source", "source");
        opts.mTargetRegion = pipe_text(rStep, "Target", "target");
        opts.mWallRegion = pipe_text(rStep, "Wall", "");
        opts.mCopyTarget = pipe_flag(rStep, "CopyTarget", false);
        opts.mUntangle = pipe_flag(rStep, "Untangle", true);
        opts.mRecordLayers = pipe_flag(rStep, "RecordLayers", false);
        opts.mMaxCells = pipe_integer<std::int64_t>(rStep, "MaxCells",
                                                    pipe_number(rStep, "MaxCells", 20000000.0));
        SweepHexResult r = sweep_hex(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumLayers", static_cast<double>(r.mNumLayers)},
                        {"NumLoops", static_cast<double>(r.mNumLoops)},
                        {"NumHexahedra", static_cast<double>(r.mNumHexahedra)},
                        {"NumWedges", static_cast<double>(r.mNumWedges)},
                        {"NumNewPoints", static_cast<double>(r.mNumNewPoints)},
                        {"NumInvertedPlaced", static_cast<double>(r.mNumInvertedPlaced)},
                        {"NumInverted", static_cast<double>(r.mNumInverted)},
                        {"MinScaledJacobian", r.mMinScaledJacobian}});
        return std::move(r.mMesh);
    }
    if (op == "CleanQuads") {
        CleanQuadsOptions opts;
        opts.mDoublets = pipe_flag(rStep, "Doublets", true);
        opts.mFlatCorners = pipe_flag(rStep, "FlatCorners", true);
        opts.mValence = pipe_flag(rStep, "Valence", true);
        opts.mFeatureAngleDeg = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mFlatCornerDeg = pipe_number(rStep, "FlatCornerAngle", 165.0);
        opts.mMinQuality = pipe_number(rStep, "MinQuality", 0.2);
        opts.mMaxIterations = pipe_integer<std::int32_t>(rStep, "MaxIterations",
                                                         pipe_number(rStep, "MaxIterations", 20.0));
        CleanQuadsResult r = clean_quads(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumDoublets", static_cast<double>(r.mNumDoublets)},
                        {"NumFlatCorners", static_cast<double>(r.mNumFlatCorners)},
                        {"NumCollapsed", static_cast<double>(r.mNumCollapsed)},
                        {"NumOpened", static_cast<double>(r.mNumOpened)},
                        {"NumSwapped", static_cast<double>(r.mNumSwapped)},
                        {"NumDoubletsLeft", static_cast<double>(r.mNumDoubletsLeft)},
                        {"NumIrregularBefore", static_cast<double>(r.mNumIrregularBefore)},
                        {"NumIrregularAfter", static_cast<double>(r.mNumIrregularAfter)},
                        {"DefectBefore", static_cast<double>(r.mDefectBefore)},
                        {"DefectAfter", static_cast<double>(r.mDefectAfter)},
                        {"Iterations", static_cast<double>(r.mIterations)},
                        {"MinQualityBefore", r.mMinQualityBefore},
                        {"MinQualityAfter", r.mMinQualityAfter}});
        return std::move(r.mMesh);
    }
    if (op == "PillowHex") {
        PillowHexOptions opts;
        opts.mRegion = pipe_text(rStep, "Region", "");
        opts.mThickness = pipe_number(rStep, "Thickness", 0.3);
        opts.mIterations =
            pipe_integer<std::int32_t>(rStep, "Iterations", pipe_number(rStep, "Iterations", 3.0));
        opts.mRings = pipe_integer<std::int32_t>(rStep, "Rings", pipe_number(rStep, "Rings", 4.0));
        opts.mHoldInterfaces = pipe_flag(rStep, "HoldInterfaces", true);
        opts.mRecordLayer = pipe_flag(rStep, "RecordLayer", false);
        PillowHexResult r = pillow_hex(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumPillows", static_cast<double>(r.mNumPillows)},
                        {"NumNewPoints", static_cast<double>(r.mNumNewPoints)},
                        {"NumAdded", static_cast<double>(r.mNumAdded)},
                        {"NumMultiFaceBefore", static_cast<double>(r.mNumMultiFaceBefore)},
                        {"NumMultiFaceAfter", static_cast<double>(r.mNumMultiFaceAfter)},
                        {"MinScaledJacobianBefore", r.mMinScaledJacobianBefore},
                        {"MinScaledJacobianAfter", r.mMinScaledJacobianAfter}});
        return std::move(r.mMesh);
    }
    if (op == "VortexCriteria") {
        VortexCriteriaOptions opts;
        opts.mVelocityField = pipe_text(rStep, "Velocity", "");
        if (const auto names = pipe_svec(rStep, "Criteria"); !names.empty()) {
            opts.mCriteria = 0;
            for (const std::string& r_name : names)
                opts.mCriteria |= vortex_criterion_from_name(r_name);
        }
        opts.mGradientMethod = gradient_method_from_name(pipe_text(rStep, "Method", "green-gauss"));
        opts.mLocation = data_location_from_name(pipe_text(rStep, "Location", "cell"));
        opts.mDynamicViscosity = pipe_number(rStep, "Viscosity", 1.0);
        opts.mWallRegions = pipe_svec(rStep, "WallRegions");
        opts.mWallFacets = pipe_flag(rStep, "WallFacets", false);
        opts.mOverwrite = pipe_flag(rStep, "Overwrite", false);
        VortexCriteriaResult r = vortex_criteria(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumSkipped", static_cast<double>(r.mNumSkipped)},
                        {"NumFallback", static_cast<double>(r.mNumFallback)},
                        {"NumWallFacets", static_cast<double>(r.mNumWallFacets)},
                        {"NumWallSkipped", static_cast<double>(r.mNumWallSkipped)},
                        {"WallArea", r.mWallArea}});
        return std::move(r.mMesh);
    }
    if (op == "VectorFieldTopology") {
        VectorFieldTopologyOptions opts;
        opts.mArray = pipe_text(rStep, "Array", "");
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-10);
        const double max_iterations = pipe_number(rStep, "MaxIterations", 50.0);
        opts.mMaxIterations = static_cast<decltype(opts.mMaxIterations)>(max_iterations);
        if (static_cast<double>(opts.mMaxIterations) != max_iterations)
            throw std::invalid_argument(pipe_err(rStep, "'MaxIterations' must be an integer"));
        opts.mMergeTolerance = pipe_number(rStep, "MergeTolerance", 1e-06);
        opts.mCenterTolerance = pipe_number(rStep, "CenterTolerance", 0.01);
        opts.mOffset = pipe_number(rStep, "Offset", 0.001);
        opts.mMaxLength = pipe_number(rStep, "MaxLength", 2.0);
        const double max_steps = pipe_number(rStep, "MaxSteps", 0.0);
        opts.mMaxSteps = static_cast<decltype(opts.mMaxSteps)>(max_steps);
        if (static_cast<double>(opts.mMaxSteps) != max_steps)
            throw std::invalid_argument(pipe_err(rStep, "'MaxSteps' must be an integer"));
        opts.mTraceSeparatrices = pipe_flag(rStep, "Separatrices", true);
        VectorFieldTopologyResult r = vector_field_topology(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumAttractingNodes", static_cast<double>(r.mNumAttractingNodes)},
                        {"NumRepellingNodes", static_cast<double>(r.mNumRepellingNodes)},
                        {"NumAttractingFoci", static_cast<double>(r.mNumAttractingFoci)},
                        {"NumRepellingFoci", static_cast<double>(r.mNumRepellingFoci)},
                        {"NumSaddles", static_cast<double>(r.mNumSaddles)},
                        {"NumCenters", static_cast<double>(r.mNumCenters)},
                        {"NumDegenerate", static_cast<double>(r.mNumDegenerate)},
                        {"NumSeparatrices", static_cast<double>(r.mNumSeparatrices)},
                        {"NumConnected", static_cast<double>(r.mNumConnected)},
                        {"NumSkipped", static_cast<double>(r.mNumSkipped)}});
        return std::move(r.mMesh);
    }
    if (op == "HelmholtzHodge") {
        HelmholtzHodgeOptions opts;
        opts.mArray = pipe_text(rStep, "Array", "");
        opts.mLocation = data_location_from_name(pipe_text(rStep, "Location", "point"));
        opts.mStar = dec_star_from_name(pipe_text(rStep, "Star", "cotan"));
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-13);
        opts.mOverwrite = pipe_flag(rStep, "Overwrite", false);
        HelmholtzHodgeResult r = helmholtz_hodge(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"Energy", r.mEnergy},
                        {"EnergyExact", r.mEnergyExact},
                        {"EnergyCoexact", r.mEnergyCoexact},
                        {"EnergyHarmonic", r.mEnergyHarmonic},
                        {"NumEdges", static_cast<double>(r.mNumEdges)},
                        {"NumClamped", static_cast<double>(r.mNumClamped)}});
        return std::move(r.mMesh);
    }
    // End of math on meshes.
    if (op == "Untangle") {
        UntangleOptions opts;
        opts.mFixBoundary = pipe_flag(rStep, "FixBoundary", true);
        opts.mSmooth = pipe_flag(rStep, "Smooth", false);
        const double rings = pipe_number(rStep, "Rings", 2.0);
        const double sweeps = pipe_number(rStep, "MaxSweeps", 100.0);
        opts.mRings = static_cast<std::int64_t>(rings);
        opts.mMaxSweeps = static_cast<std::int64_t>(sweeps);
        if (static_cast<double>(opts.mRings) != rings ||
            static_cast<double>(opts.mMaxSweeps) != sweeps)
            throw std::invalid_argument(
                pipe_err(rStep, "'Rings' and 'MaxSweeps' must be integers"));
        UntangleResult ur = untangle(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumInvertedBefore", static_cast<double>(ur.mNumInvertedBefore)},
                        {"NumInvertedAfter", static_cast<double>(ur.mNumInvertedAfter)},
                        {"MinQualityAfter", ur.mMinQualityAfter},
                        {"Sweeps", static_cast<double>(ur.mSweeps)},
                        {"NumQuadraticChecked", static_cast<double>(ur.mNumQuadraticChecked)},
                        {"NumQuadraticInvalid", static_cast<double>(ur.mNumQuadraticInvalid)}});
        if (ur.mNumInvertedAfter > 0)
            rReport.mWarnings.emplace_back("untangle: cells are still inverted after MaxSweeps");
        return std::move(ur.mMesh);
    }
    if (op == "Morph") {
        MorphOptions opts;
        opts.mArray = pipe_text(rStep, "Array", "");
        opts.mFixBoundary = pipe_flag(rStep, "FixBoundary", true);
        opts.mConstrainedArray = pipe_text(rStep, "ConstrainedArray", "");
        opts.mStiffening = pipe_number(rStep, "Stiffening", 1.0);
        const double steps = pipe_number(rStep, "Steps", 1.0);
        const double iters = pipe_number(rStep, "MaxIterations", 0.0);
        opts.mSteps = static_cast<std::int64_t>(steps);
        opts.mMaxIterations = static_cast<std::int64_t>(iters);
        if (static_cast<double>(opts.mSteps) != steps ||
            static_cast<double>(opts.mMaxIterations) != iters)
            throw std::invalid_argument(
                pipe_err(rStep, "'Steps' and 'MaxIterations' must be integers"));
        opts.mAllowInverted = pipe_flag(rStep, "AllowInverted", false);
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-10);
        MorphResult mr = morph(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumConstrained", static_cast<double>(mr.mNumConstrained)},
                        {"NumInverted", static_cast<double>(mr.mNumInverted)},
                        {"MaxDisplacement", mr.mMaxDisplacement},
                        {"Converged", mr.mConverged ? 1.0 : 0.0}});
        if (!mr.mConverged)
            rReport.mWarnings.emplace_back(
                "morph: a solve hit its iteration cap; the motion is "
                "approximate");
        return std::move(mr.mMesh);
    }
    if (op == "DeformArap") {
        ArapOptions opts;
        opts.mHandleArray = pipe_text(rStep, "HandleArray", "");
        opts.mHandlePoints = pipe_ivec(rStep, "HandlePoints");
        opts.mHandlePositions = pipe_dvec(rStep, "HandlePositions");
        opts.mFixedRegion = pipe_text(rStep, "FixedRegion", "");
        opts.mFixedPoints = pipe_ivec(rStep, "FixedPoints");
        opts.mMaxIterations = pipe_integer<std::int64_t>(rStep, "MaxIterations",
                                                         pipe_number(rStep, "MaxIterations", 25.0));
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-5);
        opts.mSpokesAndRims = pipe_flag(rStep, "SpokesAndRims", true);
        ArapResult ar = deform_arap(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumHandles", static_cast<double>(ar.mNumHandles)},
                        {"NumFixed", static_cast<double>(ar.mNumFixed)},
                        {"NumFree", static_cast<double>(ar.mNumFree)},
                        {"NumInverted", static_cast<double>(ar.mNumInverted)},
                        {"MaxDisplacement", ar.mMaxDisplacement},
                        {"Iterations", static_cast<double>(ar.mIterations)},
                        {"Converged", ar.mConverged ? 1.0 : 0.0},
                        {"Energy", ar.mEnergy}});
        return std::move(ar.mMesh);
    }
    if (op == "DeformCage") {
        const std::string cage = pipe_text(rStep, "Cage", "");
        const std::string moved = pipe_text(rStep, "CageDeformed", "");
        if (cage.empty() || moved.empty())
            throw std::invalid_argument(
                pipe_err(rStep, "needs 'Cage' and 'CageDeformed', the two meshes of the cage"));
        CageOptions opts;
        opts.mCoordinates =
            cage_coordinates_from_name(pipe_text(rStep, "Coordinates", "mean_value"));
        CageResult cr = deform_cage(mesh, pipe_read_extra(cage), pipe_read_extra(moved), opts);
        pipe_push_step(rReport, rStep,
                       {{"NumNodesMoved", static_cast<double>(cr.mNumNodesMoved)},
                        {"NumInverted", static_cast<double>(cr.mNumInverted)},
                        {"NumOutside", static_cast<double>(cr.mNumOutside)},
                        {"MaxDisplacement", cr.mMaxDisplacement}});
        return std::move(cr.mMesh);
    }
    if (op == "LaplacianEigenmodes") {
        EigenmodeOptions opts;
        const double modes = pipe_number(rStep, "NumModes", 10.0);
        const double iters = pipe_number(rStep, "MaxIterations", 0.0);
        opts.mNumModes = static_cast<std::int64_t>(modes);
        opts.mMaxIterations = static_cast<std::int64_t>(iters);
        if (static_cast<double>(opts.mNumModes) != modes ||
            static_cast<double>(opts.mMaxIterations) != iters)
            throw std::invalid_argument(
                pipe_err(rStep, "'NumModes' and 'MaxIterations' must be integers"));
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-8);
        opts.mIntrinsicDelaunay = pipe_flag(rStep, "IntrinsicDelaunay", false);
        EigenmodeResult er = laplacian_eigenmodes(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"Iterations", static_cast<double>(er.mIterations)},
                        {"MaxResidual", er.mMaxResidual},
                        {"Converged", er.mConverged ? 1.0 : 0.0}});
        if (!er.mConverged)
            rReport.mWarnings.emplace_back(
                "laplacian_eigenmodes: no convergence within MaxIterations; the modes are the "
                "last iterate");
        return std::move(er.mMesh);
    }
    if (op == "RegisterRigid") {
        const std::string target = pipe_text(rStep, "Target", "");
        if (target.empty())
            throw std::invalid_argument(
                pipe_err(rStep, "needs 'Target', the mesh to register onto"));
        RegistrationOptions opts;
        opts.mMethod = registration_method_from_name(pipe_text(rStep, "Method", "point_to_point"));
        const double iters = pipe_number(rStep, "MaxIterations", 50.0);
        opts.mMaxIterations = static_cast<std::int64_t>(iters);
        if (static_cast<double>(opts.mMaxIterations) != iters)
            throw std::invalid_argument(pipe_err(rStep, "'MaxIterations' must be an integer"));
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-10);
        opts.mMaxDistance = pipe_number(rStep, "MaxDistance", 0.0);
        const std::string initial = pipe_text(rStep, "Initial", "identity");
        if (initial == "auto")
            opts.mInitialMode = RegistrationInitial::Auto;
        else if (initial != "identity")
            throw std::invalid_argument(pipe_err(rStep, "Initial must be 'identity' or 'auto'"));
        opts.mSymmetricCheck = pipe_flag(rStep, "SymmetricCheck", false);
        opts.mSourceRegion = pipe_text(rStep, "SourceRegion", "");
        opts.mTargetRegion = pipe_text(rStep, "TargetRegion", "");
        opts.mAdaptiveTrim = pipe_number(rStep, "AdaptiveTrim", 0.0);
        const RegistrationResult rr = register_rigid(mesh, pipe_read_extra(target), opts);
        for (const std::string& w : rr.mWarnings)
            rReport.mWarnings.push_back("register_rigid: " + w);
        if (!rr.mConverged)
            rReport.mWarnings.emplace_back(
                "register_rigid: no convergence within MaxIterations; the transform is the last "
                "iterate");
        Mesh moved = transform(mesh, transform_from_matrix(rr.mMatrix.data()),
                               pipe_flag(rStep, "RotateData", false));
        pipe_push_step(rReport, rStep,
                       {{"NumRejected", static_cast<double>(rr.mNumRejected)},
                        {"InitialRms", rr.mInitialRms},
                        {"Rms", rr.mRms},
                        {"Iterations", static_cast<double>(rr.mIterations)},
                        {"Converged", rr.mConverged ? 1.0 : 0.0}});
        return moved;
    }
    if (op == "RegisterLandmarks") {
        const std::vector<double> src = pipe_dvec(rStep, "SourcePoints");
        const std::vector<double> dst = pipe_dvec(rStep, "TargetPoints");
        if (src.empty() || src.size() % 3 != 0 || dst.size() != src.size())
            throw std::invalid_argument(
                pipe_err(rStep, "SourcePoints and TargetPoints hold as many x, y, z triples"));
        std::vector<std::array<double, 3>> sp, tp;
        for (std::size_t k = 0; k + 2 < src.size(); k += 3) {
            sp.push_back({src[k], src[k + 1], src[k + 2]});
            tp.push_back({dst[k], dst[k + 1], dst[k + 2]});
        }
        const LandmarkResult lr = register_landmarks(sp, tp, pipe_dvec(rStep, "Weights"));
        Mesh moved = transform(mesh, transform_from_matrix(lr.mMatrix.data()),
                               pipe_flag(rStep, "RotateData", false));
        pipe_push_step(rReport, rStep, {{"Rms", lr.mRms}});
        return moved;
    }
    if (op == "AutoAlign") {
        AutoAlignOptions opts;
        opts.mAngleToleranceDeg = pipe_number(rStep, "AngleTolerance", 10.0);
        const double sub = pipe_number(rStep, "Subdivisions", 3.0);
        opts.mSubdivisions = static_cast<std::int64_t>(sub);
        if (static_cast<double>(opts.mSubdivisions) != sub)
            throw std::invalid_argument(pipe_err(rStep, "Subdivisions must be an integer"));
        opts.mRegion = pipe_text(rStep, "Region", "");
        opts.mRotateVectorData = pipe_flag(rStep, "RotateData", false);
        AutoAlignResult ar = auto_align(mesh, opts);
        for (const std::string& w : ar.mWarnings)
            rReport.mWarnings.push_back("auto_align: " + w);
        pipe_push_step(rReport, rStep,
                       {{"Share", ar.mShare}, {"AxisMode", ar.mMode == "axis" ? 1.0 : 0.0}});
        return std::move(ar.mMesh);
    }
    if (op == "EstimateNormals") {
        PointNormalsOptions opts;
        const double k = pipe_number(rStep, "K", 16.0);
        opts.mK = static_cast<std::int64_t>(k);
        if (static_cast<double>(opts.mK) != k)
            throw std::invalid_argument("pipeline: EstimateNormals: K must be an integer");
        opts.mOrientation =
            normal_orientation_from_name(pipe_text(rStep, "Orientation", "consistent"));
        if (pipe_find(rStep, "Viewpoint"))
            pipe_vec3(rStep, "Viewpoint", opts.mViewpoint.data());
        opts.mRecordVariation = pipe_flag(rStep, "RecordVariation", false);
        PointNormalsResult nr = estimate_normals(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumDegenerate", static_cast<double>(nr.mNumDegenerate)},
                        {"NumComponents", static_cast<double>(nr.mNumComponents)}});
        return std::move(nr.mMesh);
    }
    if (op == "FilterPoints") {
        PointFilterOptions opts;
        const auto integer = [&](const char* pKey, std::int64_t Fallback) {
            const double v = pipe_number(rStep, pKey, static_cast<double>(Fallback));
            const auto i = static_cast<std::int64_t>(v);
            if (static_cast<double>(i) != v)
                throw std::invalid_argument(std::string("pipeline: FilterPoints: ") + pKey +
                                            " must be an integer");
            return i;
        };
        opts.mStatisticalK = integer("StatisticalK", 0);
        opts.mStdRatio = pipe_number(rStep, "StdRatio", 1.0);
        opts.mRadius = pipe_number(rStep, "Radius", 0.0);
        opts.mMinNeighbors = integer("MinNeighbors", 4);
        opts.mVoxelSize = pipe_number(rStep, "VoxelSize", 0.0);
        opts.mMinDistance = pipe_number(rStep, "MinDistance", 0.0);
        const std::string vmode = pipe_text(rStep, "VoxelMode", "nearest");
        if (vmode == "nearest")
            opts.mVoxelMode = VoxelMode::Nearest;
        else if (vmode == "average")
            opts.mVoxelMode = VoxelMode::Average;
        else
            throw std::invalid_argument(
                "pipeline: FilterPoints: VoxelMode must be 'nearest' or 'average'");
        PointFilterResult fr = filter_points(mesh, opts);
        for (const std::string& w : fr.mWarnings)
            rReport.mWarnings.push_back("filter_points: " + w);
        pipe_push_step(rReport, rStep,
                       {{"NumRemovedStatistical", static_cast<double>(fr.mNumRemovedStatistical)},
                        {"NumRemovedRadius", static_cast<double>(fr.mNumRemovedRadius)},
                        {"NumRemovedVoxel", static_cast<double>(fr.mNumRemovedVoxel)},
                        {"NumRemovedPoisson", static_cast<double>(fr.mNumRemovedPoisson)}});
        return std::move(fr.mMesh);
    }
    if (op == "ReconstructSurface") {
        ReconstructSurfaceOptions opts;
        const auto integer = [&](const char* pKey, std::int64_t Fallback) {
            const double v = pipe_number(rStep, pKey, static_cast<double>(Fallback));
            const auto i = static_cast<std::int64_t>(v);
            if (static_cast<double>(i) != v)
                throw std::invalid_argument(std::string("pipeline: ReconstructSurface: ") + pKey +
                                            " must be an integer");
            return i;
        };
        opts.mNormalsName = pipe_text(rStep, "Normals", "normals");
        opts.mK = integer("K", opts.mK);
        opts.mCellSize = pipe_number(rStep, "CellSize", 0.0);
        opts.mResolution = integer("Resolution", 0);
        opts.mMaxDistance = pipe_number(rStep, "MaxDistance", 0.0);
        opts.mEstimateNormals = pipe_flag(rStep, "EstimateNormals", true);
        opts.mNormalsK = integer("NormalsK", opts.mNormalsK);
        opts.mMaxCells = integer("MaxCells", opts.mMaxCells);
        opts.mMethod = reconstruct_method_from_name(pipe_text(rStep, "Method", "tangent_plane"));
        opts.mDepth = integer("Depth", opts.mDepth);
        opts.mPointWeight = pipe_number(rStep, "PointWeight", 4.0);
        opts.mSamplesPerNode = pipe_number(rStep, "SamplesPerNode", 1.5);
        opts.mRadii = pipe_dvec(rStep, "Radii");
        ReconstructSurfaceResult rr = reconstruct_surface(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumSamples", static_cast<double>(rr.mNumSamples)},
                        {"Spacing", rr.mSpacing},
                        {"CellSize", rr.mCellSize},
                        {"MaxDistance", rr.mMaxDistance},
                        {"NumLatticePoints", static_cast<double>(rr.mNumLatticePoints)},
                        {"NumUndefined", static_cast<double>(rr.mNumUndefined)},
                        {"NumTriangles", static_cast<double>(rr.mNumTriangles)},
                        {"NumComponents", static_cast<double>(rr.mNumComponents)},
                        {"EstimatedNormals", rr.mEstimatedNormals ? 1.0 : 0.0},
                        {"Depth", static_cast<double>(rr.mDepth)},
                        {"NumLeaves", static_cast<double>(rr.mNumLeaves)},
                        {"IsoValue", rr.mIsoValue},
                        {"NumUnused", static_cast<double>(rr.mNumUnused)}});
        return std::move(rr.mMesh);
    }
    if (op == "Delaunay2D") {
        Delaunay2dOptions opts;
        opts.mMaxSize = pipe_number(rStep, "MaxSize", 0.0);
        opts.mMinAngle = pipe_number(rStep, "MinAngle", 0.0);
        opts.mAlpha = pipe_number(rStep, "Alpha", 0.0);
        opts.mConstraints = pipe_flag(rStep, "Constraints", false);
        opts.mMaxPoints = static_cast<std::int64_t>(pipe_number(rStep, "MaxPoints", 1000000.0));
        Delaunay2dOptionsResult dr = delaunay_2d(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumTriangles", static_cast<double>(dr.mNumTriangles)},
                        {"NumDuplicates", static_cast<double>(dr.mNumDuplicates)},
                        {"NumTrimmed", static_cast<double>(dr.mNumTrimmed)},
                        {"NumAdded", static_cast<double>(dr.mNumAdded)},
                        {"NumForced", static_cast<double>(dr.mNumForced)},
                        {"NumUnresolved", static_cast<double>(dr.mNumUnresolved)},
                        {"LeastAngle", dr.mLeastAngle},
                        {"LongestEdge", dr.mLongestEdge}});
        for (const std::string& w : dr.mWarnings)
            rReport.mWarnings.push_back("delaunay_2d: " + w);
        return std::move(dr.mMesh);
    }

    if (op == "Delaunay3D") {
        Delaunay3dOptions opts;
        opts.mAlpha = pipe_number(rStep, "Alpha", 0.0);
        Delaunay3dResult dr = delaunay_3d(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumTetrahedra", static_cast<double>(dr.mNumTetrahedra)},
                        {"NumDuplicates", static_cast<double>(dr.mNumDuplicates)},
                        {"NumTrimmed", static_cast<double>(dr.mNumTrimmed)},
                        {"NumUnused", static_cast<double>(dr.mNumUnused)},
                        {"NumBoundaryFacets", static_cast<double>(dr.mNumBoundaryFacets)},
                        {"Volume", dr.mVolume}});
        for (const std::string& w : dr.mWarnings)
            rReport.mWarnings.push_back("delaunay_3d: " + w);
        return std::move(dr.mMesh);
    }
    if (op == "ConvertCoordinates") {
        CoordinateOptions opts;
        opts.mSystem = coordinate_system_from_name(pipe_text(rStep, "System", "cylindrical"));
        if (pipe_find(rStep, "Axis"))
            pipe_vec3(rStep, "Axis", opts.mAxis.data());
        if (pipe_find(rStep, "Origin"))
            pipe_vec3(rStep, "Origin", opts.mOrigin.data());
        if (pipe_find(rStep, "Reference"))
            pipe_vec3(rStep, "Reference", opts.mReference.data());
        opts.mArrays = pipe_svec(rStep, "Arrays");
        opts.mInverse = pipe_flag(rStep, "Inverse", false);
        opts.mRecordCoordinates = pipe_flag(rStep, "RecordCoordinates", true);
        opts.mTargetCrs = pipe_text(rStep, "TargetCrs", "");
        CoordinateResult cr = convert_coordinates(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumArrays", static_cast<double>(cr.mNumArrays)},
                        {"NumSingular", static_cast<double>(cr.mNumSingular)}});
        return std::move(cr.mMesh);
    }
    if (op == "GeodesicDistance") {
        GeodesicOptions opts;
        opts.mSources = pipe_ivec(rStep, "Sources");
        opts.mSourceRegion = pipe_text(rStep, "SourceRegion", "");
        opts.mTimeFactor = pipe_number(rStep, "TimeFactor", 1.0);
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-10);
        opts.mMaxIterations = static_cast<std::int64_t>(pipe_number(rStep, "MaxIterations", 0));
        opts.mIntrinsicDelaunay = pipe_flag(rStep, "IntrinsicDelaunay", false);
        GeodesicResult gr = geodesic_distance(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumSources", static_cast<double>(gr.mNumSources)},
                        {"NumUnreached", static_cast<double>(gr.mNumUnreached)},
                        {"MaxDistance", gr.mMaxDistance},
                        {"Converged", gr.mConverged ? 1.0 : 0.0}});
        if (!gr.mConverged)
            rReport.mWarnings.emplace_back(
                "geodesic_distance: a solve hit its iteration cap; the distance is approximate");
        return std::move(gr.mMesh);
    }
    if (op == "Parameterize") {
        ParameterizeOptions opts;
        opts.mPadding = pipe_number(rStep, "Padding", 0.02);
        opts.mMaxDepth = static_cast<std::int64_t>(pipe_number(rStep, "MaxDepth", 8));
        opts.mMaxStretch = pipe_number(rStep, "MaxStretch", 2.0);
        opts.mMethod = parameterize_method_from_name(pipe_text(rStep, "Method", "lscm"));
        opts.mSlimIterations = pipe_integer<std::int64_t>(
            rStep, "SlimIterations", pipe_number(rStep, "SlimIterations", 20.0));
        opts.mPackMethod = pack_method_from_name(pipe_text(rStep, "PackMethod", "shelf"));
        ParameterizeResult pr = parameterize(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumCharts", static_cast<double>(pr.mNumCharts)},
                        {"NumFlipped", static_cast<double>(pr.mNumFlipped)},
                        {"Stretch", pr.mStretch},
                        {"PackingEfficiency", pr.mPackingEfficiency},
                        {"Distortion", pr.mDistortion}});
        return std::move(pr.mMesh);
    }
    if (op == "EstimateError") {
        // A pure data step: geometry is untouched, so the pipeline carries the
        // mesh straight through with the indicator (and, if requested, the
        // marking) array attached.
        ErrorOptions opts;
        opts.mArrayName = pipe_text(rStep, "Array", "");
        opts.mMethod = error_method_from_name(pipe_text(rStep, "Method", "zz"));
        opts.mMarking = error_marking_from_name(pipe_text(rStep, "Marking", "none"));
        opts.mMarkingValue = pipe_number(rStep, "MarkingValue", 0.0);
        opts.mOutputName = pipe_text(rStep, "Output", "");
        opts.mMarkedName = pipe_text(rStep, "Marked", "");
        opts.mOverwrite = true;
        ErrorResult er = estimate_error(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"GlobalError", er.mGlobalError},
                        {"NumSkipped", static_cast<double>(er.mNumSkipped)},
                        {"NumMarked", static_cast<double>(er.mNumMarked)}});
        if (er.mNumSkipped > 0)
            rReport.mWarnings.push_back("estimate_error: " + std::to_string(er.mNumSkipped) +
                                        " cell(s) could not be evaluated and are NaN");
        return std::move(er.mMesh);
    }
    if (op == "ErrorSize") {
        // A pure data step (roadmap 6.10.2): EstimateError's per-cell
        // indicator becomes the per-point size a later mesh_cad_surface's
        // background reads. Geometry is untouched.
        ErrorSizeOptions opts;
        opts.mErrorArray = pipe_text(rStep, "Array", "error:zz");
        opts.mTargetError = pipe_number(rStep, "TargetError", 0.0);
        opts.mOrder = pipe_number(rStep, "Order", 1.0);
        opts.mMinSize = pipe_number(rStep, "MinSize", 0.0);
        opts.mMaxSize = pipe_number(rStep, "MaxSize", 0.0);
        opts.mOutputName = pipe_text(rStep, "Output", kErrorSizeName);
        opts.mOverwrite = true;
        ErrorSizeResult sr = error_size(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumCells", static_cast<double>(sr.mNumCells)},
                        {"NumSkipped", static_cast<double>(sr.mNumSkipped)},
                        {"NumClamped", static_cast<double>(sr.mNumClamped)},
                        {"MinSize", sr.mMinSize},
                        {"MaxSize", sr.mMaxSize}});
        if (sr.mNumSkipped > 0)
            rReport.mWarnings.push_back("error_size: " + std::to_string(sr.mNumSkipped) +
                                        " cell(s) have no finite size and size no point");
        return std::move(sr.mMesh);
    }
    if (op == "Adapt") {
        // MMG (roadmap 3.2.1): new points and connectivity, regions by name.
        AdaptOptions opts;
        opts.mParameters = pipe_mmg_parameters(rStep, mesh);
        opts.mHsiz = pipe_number(rStep, "Hsiz", -1.0);
        opts.mSize = pipe_text(rStep, "Size", "");
        opts.mMetric = pipe_text(rStep, "Metric", "");
        AdaptResult ar = adapt(mesh, opts);
        pipe_mmg_report(rReport, rStep, ar.mReport);
        return std::move(ar.mMesh);
    }
    if (op == "DiscretizeLevelset") {
        // MMG (roadmap 3.2.2): the level set's isovalue becomes a conformal interface.
        DiscretizeLevelsetOptions opts;
        opts.mParameters = pipe_mmg_parameters(rStep, mesh);
        opts.mLevelSet = pipe_text(rStep, "LevelSet", "");
        if (opts.mLevelSet.empty())
            throw std::invalid_argument(pipe_err(rStep, "parameter 'LevelSet' is required"));
        opts.mIsovalue = pipe_number(rStep, "Isovalue", 0.0);
        opts.mRemoveSmallComponents = pipe_number(rStep, "RemoveSmallComponents", -1.0);
        const std::vector<double> mats = pipe_dvec(rStep, "Materials");
        if (mats.size() % 4 != 0)
            throw std::invalid_argument(
                pipe_err(rStep,
                         "parameter 'Materials' must hold Ref, Split, RefInside, RefOutside "
                         "per material"));
        for (std::size_t k = 0; k < mats.size(); k += 4)
            opts.mMaterials.push_back(MmgMaterial{
                static_cast<std::int64_t>(mats[k]), mats[k + 1] != 0.0,
                static_cast<std::int64_t>(mats[k + 2]), static_cast<std::int64_t>(mats[k + 3])});
        DiscretizeLevelsetResult lr = discretize_levelset(mesh, opts);
        pipe_mmg_report(rReport, rStep, lr.mReport);
        return std::move(lr.mMesh);
    }
    if (op == "Move") {
        // MMG (roadmap 3.2.4): the Lagrangian mode, with ELAS.
        MoveOptions opts;
        opts.mParameters = pipe_mmg_parameters(rStep, mesh);
        opts.mDisplacement = pipe_text(rStep, "Displacement", "");
        if (opts.mDisplacement.empty())
            throw std::invalid_argument(pipe_err(rStep, "parameter 'Displacement' is required"));
        opts.mMoving = pipe_svec(rStep, "Moving");
        if (opts.mMoving.empty())
            throw std::invalid_argument(pipe_err(rStep, "parameter 'Moving' is required"));
        opts.mLagrangian = static_cast<int>(pipe_number(rStep, "Lagrangian", 1.0));
        AdaptResult mr = meshioplusplus::move(mesh, opts);
        pipe_mmg_report(rReport, rStep, mr.mReport);
        return std::move(mr.mMesh);
    }
    if (op == "MeshDomain") {
        // MMG (roadmap 3.2.3): the planar domain the line cells bound, triangulated.
        MeshDomainOptions opts;
        opts.mParameters = pipe_mmg_parameters(rStep, mesh);
        opts.mHsiz = pipe_number(rStep, "Hsiz", -1.0);
        opts.mSize = pipe_text(rStep, "Size", "");
        opts.mHoles = pipe_dvec(rStep, "Holes");
        if (opts.mHoles.size() % 2 != 0)
            throw std::invalid_argument(
                pipe_err(rStep, "parameter 'Holes' must hold x, y per hole"));
        MeshDomainResult dr = mesh_domain(mesh, opts);
        pipe_mmg_report(rReport, rStep, dr.mReport,
                        {{"NumSubdomains", static_cast<double>(dr.mNumSubdomains)},
                         {"NumHoles", static_cast<double>(dr.mNumHoles)}});
        return std::move(dr.mMesh);
    }
    if (op == "Remesh") {
        // Unlike every other step, the output has NO correspondence to the
        // input: new points, new connectivity. point_data/cell_data/regions
        // are dropped (remesh's own contract), field_data carries through.
        RemeshOptions opts;
        opts.mNumClusters = static_cast<std::int64_t>(pipe_number(rStep, "NumClusters", 0));
        opts.mSubdivide = static_cast<int>(pipe_number(rStep, "Subdivide", -1));
        opts.mSubsampleRatio = pipe_number(rStep, "SubsampleRatio", 10.0);
        opts.mMaxSubdivide = static_cast<int>(pipe_number(rStep, "MaxSubdivide", 4));
        opts.mMaxIterations = static_cast<int>(pipe_number(rStep, "MaxIterations", 100));
        opts.mMaxRepairPasses = static_cast<int>(pipe_number(rStep, "MaxRepairPasses", 10));
        opts.mMetric = remesh_metric_from_name(pipe_text(rStep, "Metric", "isotropic"));
        opts.mGradation = pipe_number(rStep, "Gradation", 0.0);
        opts.mPreserveBoundary = pipe_flag(rStep, "PreserveBoundary", true);
        opts.mMaxAnisotropy = pipe_number(rStep, "MaxAnisotropy", kRemeshDefaultMaxAnisotropy);
        RemeshResult rr = remesh(mesh, opts);
        pipe_push_step(
            rReport, rStep,
            {{"NumClusters", static_cast<double>(rr.mNumClusters)},
             {"NumIterations", static_cast<double>(rr.mNumIterations)},
             {"SubdivideApplied", static_cast<double>(rr.mSubdivideApplied)},
             {"NumIsolatedClusters", static_cast<double>(rr.mNumIsolatedClusters)},
             {"NumNonManifoldVertices", static_cast<double>(rr.mNumNonManifoldVertices)}});
        if (rr.mNumIsolatedClusters > 0 || rr.mNumNonManifoldVertices > 0)
            rReport.mWarnings.push_back(
                "remesh: " + std::to_string(rr.mNumIsolatedClusters) + " isolated cluster(s), " +
                std::to_string(rr.mNumNonManifoldVertices) +
                " non-manifold vertex/vertices could not be repaired; output may be "
                "non-manifold near them");
        return std::move(rr.mMesh);
    }
    if (op == "RemeshVolume") {
        // Remesh's volumetric sibling: same no-correspondence-with-the-input
        // contract, same lattice-sizing vocabulary as Voxelize/ComputeSdf.
        RemeshVolumeOptions opts;
        const std::vector<std::int64_t> resolution = pipe_ivec(rStep, "Resolution");
        if (resolution.size() == 3)
            opts.mResolution =
                std::array<std::int64_t, 3>{{resolution[0], resolution[1], resolution[2]}};
        if (pipe_find(rStep, "CellSize") != nullptr)
            opts.mCellSize = pipe_number(rStep, "CellSize", 0.0);
        const std::vector<double> bounds = pipe_dvec(rStep, "Bounds");
        if (bounds.size() == 6)
            opts.mBounds = std::array<double, 6>{
                {bounds[0], bounds[1], bounds[2], bounds[3], bounds[4], bounds[5]}};
        opts.mPadding = pipe_number(rStep, "Padding", 0.0);
        opts.mPaddingRelative = pipe_number(rStep, "PaddingRelative", 0.1);
        opts.mMaxCells = static_cast<std::int64_t>(pipe_number(rStep, "MaxCells", 20000000.0));
        opts.mMaxTets = static_cast<std::int64_t>(pipe_number(rStep, "MaxTets", 20000000.0));
        opts.mWarpFraction = pipe_number(rStep, "WarpFraction", 0.35);
        opts.mDistance.mSign = sdf_sign_from_name(pipe_text(rStep, "Sign", "pseudonormal"));
        opts.mDistance.mWatertightCheck =
            sdf_watertight_check_from_name(pipe_text(rStep, "WatertightCheck", "warn"));
        const RemeshVolumeMethod how =
            remesh_volume_method_from_name(pipe_text(rStep, "Method", "stuffing"));
        RemeshVolumeResult rv = remesh_volume(mesh, opts, how);
        pipe_push_step(rReport, rStep,
                       {{"NumTets", static_cast<double>(rv.mNumTets)},
                        {"NumVerticesWarped", static_cast<double>(rv.mNumVerticesWarped)},
                        {"NumTetsRejected", static_cast<double>(rv.mNumTetsRejected)},
                        {"NumNonManifoldEdges", static_cast<double>(rv.mNumNonManifoldEdges)},
                        {"NumWarpRefused", static_cast<double>(rv.mNumWarpRefused)},
                        {"MinDihedral", rv.mMinDihedral},
                        {"MaxDihedral", rv.mMaxDihedral}});
        for (const std::string& w : rv.mWarnings)
            rReport.mWarnings.push_back("remesh_volume: " + w);
        return std::move(rv.mMesh);
    }
    if (op == "OptimizeVolume") {
        // ODT remeshing: relocate vertices AND flip connectivity (2-3/3-2). The
        // point set is invariant, so point_data/field_data and Point regions
        // carry; cell_data + Cell/Side regions are dropped (a flip has no cell
        // map).
        OptimizeVolumeOptions opts;
        opts.mMaxIterations = static_cast<int>(pipe_number(rStep, "MaxIterations", 10.0));
        opts.mRelocate = pipe_flag(rStep, "Relocate", true);
        opts.mFlip = pipe_flag(rStep, "Flip", true);
        opts.mPreserveBoundary = pipe_flag(rStep, "PreserveBoundary", true);
        opts.mMinImprovement = pipe_number(rStep, "MinImprovement", 1e-6);
        opts.mObjective =
            optimize_volume_objective_from_name(pipe_text(rStep, "Objective", "worst"));
        opts.mMaxRingSize = static_cast<std::int32_t>(pipe_number(rStep, "MaxRingSize", 7.0));
        opts.mInsertVertices = pipe_flag(rStep, "InsertVertices", false);
        opts.mReconnect = pipe_flag(rStep, "Reconnect", false);
        opts.mImproveBelow = pipe_number(rStep, "ImproveBelow", 20.0);
        OptimizeVolumeResult ov = optimize_volume(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumFlips", static_cast<double>(ov.mNumFlips)},
                        {"Num23Flips", static_cast<double>(ov.mNum23Flips)},
                        {"Num32Flips", static_cast<double>(ov.mNum32Flips)},
                        {"NumVerticesMoved", static_cast<double>(ov.mNumVerticesMoved)},
                        {"NumTets", static_cast<double>(ov.mNumTets)},
                        {"MinQualityBefore", ov.mMinQualityBefore},
                        {"MinQualityAfter", ov.mMinQualityAfter},
                        {"NumEdgeRemovals", static_cast<double>(ov.mNumEdgeRemovals)},
                        {"NumMultiFaceRemovals", static_cast<double>(ov.mNumMultiFaceRemovals)},
                        {"NumWorstSmoothed", static_cast<double>(ov.mNumWorstSmoothed)},
                        {"NumInserted", static_cast<double>(ov.mNumInserted)},
                        {"NumReconnected", static_cast<double>(ov.mNumReconnected)},
                        {"MinDihedralBefore", ov.mMinDihedralBefore},
                        {"MinDihedralAfter", ov.mMinDihedralAfter}});
        return std::move(ov.mMesh);
    }
    if (op == "AdaptVolume") {
        // Size-field tetrahedral remeshing: new points and tetrahedra; material
        // cell_data and every region carried, other cell_data dropped.
        AdaptVolumeOptions opts;
        opts.mHmin = pipe_number(rStep, "Hmin", 0.0);
        opts.mHmax = pipe_number(rStep, "Hmax", 0.0);
        opts.mHgrad = pipe_number(rStep, "Hgrad", 1.3);
        opts.mHausd = pipe_number(rStep, "Hausd", 0.0);
        opts.mHausdRelative = pipe_flag(rStep, "HausdRelative", false);
        opts.mSizeArray = pipe_text(rStep, "SizeArray", "");
        opts.mCurvatureSizing = pipe_flag(rStep, "CurvatureSizing", false);
        opts.mFeatureAngle = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mCornerAngle = pipe_number(rStep, "CornerAngle", 30.0);
        opts.mMaxNormalDeviation = pipe_number(rStep, "MaxNormalDeviation", 30.0);
        opts.mPreserveBoundary = pipe_flag(rStep, "PreserveBoundary", false);
        opts.mPreserveFeatures = pipe_flag(rStep, "PreserveFeatures", true);
        opts.mQualityMetric =
            adapt_volume_quality_from_name(pipe_text(rStep, "QualityMetric", "min_dihedral"));
        opts.mQualityMin = pipe_number(rStep, "QualityMin", -1.0);
        opts.mMaxIterations = static_cast<int>(pipe_number(rStep, "MaxIterations", 10.0));
        opts.mTargetMinDihedral = pipe_number(rStep, "TargetMinDihedral", 0.0);
        opts.mEnableCollapse = pipe_flag(rStep, "Collapse", true);
        opts.mEnableSplit = pipe_flag(rStep, "Split", true);
        opts.mEnableSwap = pipe_flag(rStep, "Swap", true);
        opts.mEnableSmooth = pipe_flag(rStep, "Smooth", true);
        opts.mBoundarySizing =
            adapt_volume_boundary_sizing_from_name(pipe_text(rStep, "BoundarySizing", "input"));
        opts.mInsertVertices = pipe_flag(rStep, "InsertVertices", false);
        opts.mReconnect = pipe_flag(rStep, "Reconnect", false);
        opts.mImproveBelow = pipe_number(rStep, "ImproveBelow", 20.0);
        AdaptVolumeResult av = adapt_volume(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumTetsBefore", static_cast<double>(av.mNumTetsBefore)},
                        {"NumTetsAfter", static_cast<double>(av.mNumTetsAfter)},
                        {"NumPointsBefore", static_cast<double>(av.mNumPointsBefore)},
                        {"NumPointsAfter", static_cast<double>(av.mNumPointsAfter)},
                        {"NumCollapsed", static_cast<double>(av.mNumCollapsed)},
                        {"NumSplit", static_cast<double>(av.mNumSplit)},
                        {"NumSwapped", static_cast<double>(av.mNumSwapped)},
                        {"NumSmoothed", static_cast<double>(av.mNumSmoothed)},
                        {"NumInserted", static_cast<double>(av.mNumInserted)},
                        {"NumReconnected", static_cast<double>(av.mNumReconnected)},
                        {"MinDihedralBefore", av.mMinDihedralBefore},
                        {"MinDihedralAfter", av.mMinDihedralAfter},
                        {"MaxDihedralAfter", av.mMaxDihedralAfter},
                        {"MaxBoundaryDeviation", av.mMaxBoundaryDeviation},
                        {"Iterations", static_cast<double>(av.mIterations)}});
        return std::move(av.mMesh);
    }

    if (op == "AdaptSurface") {
        // Size-field surface remeshing: new points and triangles, data and
        // regions carried.
        AdaptSurfaceOptions opts;
        opts.mHmin = pipe_number(rStep, "Hmin", 0.0);
        opts.mHmax = pipe_number(rStep, "Hmax", 0.0);
        opts.mHgrad = pipe_number(rStep, "Hgrad", 1.3);
        opts.mHausd = pipe_number(rStep, "Hausd", 0.0);
        opts.mHausdRelative = pipe_flag(rStep, "HausdRelative", false);
        opts.mSizeArray = pipe_text(rStep, "SizeArray", "");
        opts.mSizing = adapt_surface_sizing_from_name(pipe_text(rStep, "Sizing", "geometry"));
        opts.mMinAngle = pipe_number(rStep, "MinAngle", 30.0);
        opts.mFeatureAngle = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mCornerAngle = pipe_number(rStep, "CornerAngle", 30.0);
        opts.mMaxNormalDeviation = pipe_number(rStep, "MaxNormalDeviation", 30.0);
        opts.mPreserveBoundary = pipe_flag(rStep, "PreserveBoundary", false);
        opts.mPreserveFeatures = pipe_flag(rStep, "PreserveFeatures", true);
        opts.mMaxIterations = static_cast<int>(pipe_number(rStep, "MaxIterations", 10.0));
        opts.mEnableCollapse = pipe_flag(rStep, "Collapse", true);
        opts.mEnableSplit = pipe_flag(rStep, "Split", true);
        opts.mEnableSwap = pipe_flag(rStep, "Swap", true);
        opts.mEnableSmooth = pipe_flag(rStep, "Smooth", true);
        opts.mAvoidIntersections = pipe_flag(rStep, "AvoidIntersections", false);
        opts.mMaterialArrays = pipe_svec(rStep, "MaterialArrays");
        AdaptSurfaceResult as = adapt_surface(mesh, opts);
        pipe_push_step(
            rReport, rStep,
            {{"NumTrianglesBefore", static_cast<double>(as.mNumTrianglesBefore)},
             {"NumTrianglesAfter", static_cast<double>(as.mNumTrianglesAfter)},
             {"NumPointsBefore", static_cast<double>(as.mNumPointsBefore)},
             {"NumPointsAfter", static_cast<double>(as.mNumPointsAfter)},
             {"NumCollapsed", static_cast<double>(as.mNumCollapsed)},
             {"NumSplit", static_cast<double>(as.mNumSplit)},
             {"NumSwapped", static_cast<double>(as.mNumSwapped)},
             {"NumSmoothed", static_cast<double>(as.mNumSmoothed)},
             {"NumRejectedByIntersection", static_cast<double>(as.mNumRejectedByIntersection)},
             {"MinAngleBefore", as.mMinAngleBefore},
             {"MinAngleAfter", as.mMinAngleAfter},
             {"NumBelowMinAngle", static_cast<double>(as.mNumBelowMinAngle)},
             {"MaxDeviation", as.mMaxDeviation},
             {"Iterations", static_cast<double>(as.mIterations)}});
        for (const std::string& w : as.mWarnings)
            rReport.mWarnings.push_back("adapt_surface: " + w);
        return std::move(as.mMesh);
    }
    if (op == "Generate") {
        // A mesh from parameters (operations/primitives.hpp). Like Voxelize it
        // REPLACES the geometry rather than transforming it; unlike Voxelize it
        // does not read the incoming mesh at all, which is what lets a document
        // omit Input when this is its first step.
        const std::string shape = pipe_text(rStep, "Shape", "");
        const std::int64_t max_cells =
            static_cast<std::int64_t>(pipe_number(rStep, "MaxCells", 20000000.0));
        const int order = static_cast<int>(pipe_number(rStep, "Order", 1.0));
        const bool complete = pipe_flag(rStep, "Complete", false);
        auto triple = [&](const char* pKey, std::array<double, 3> Default, bool PadZero) {
            std::vector<double> v = pipe_dvec(rStep, pKey);
            if (v.empty())
                return Default;
            if (v.size() == 2 && PadZero)
                v.push_back(0.0);
            if (v.size() != 3)
                throw std::invalid_argument(
                    pipe_err(rStep, std::string("'") + pKey + "' expects three values"));
            return std::array<double, 3>{{v[0], v[1], v[2]}};
        };
        auto count = [&](const char* pKey, std::int64_t Default) {
            return static_cast<std::int64_t>(
                pipe_number(rStep, pKey, static_cast<double>(Default)));
        };
        auto dims_of = [&](std::size_t N, std::int64_t Default) {
            std::vector<std::int64_t> v = pipe_ivec(rStep, "Dims");
            if (v.empty())
                return std::vector<std::int64_t>(N, Default);
            if (v.size() != N)
                throw std::invalid_argument(
                    pipe_err(rStep, "'Dims' expects " + std::to_string(N) + " counts"));
            return v;
        };
        const std::array<double, 3> zero = {{0.0, 0.0, 0.0}};
        const std::array<double, 3> ones = {{1.0, 1.0, 1.0}};
        Mesh out;
        if (shape == "rectangle") {
            const auto d = dims_of(2, 1);
            const std::vector<double> size = pipe_dvec(rStep, "Size");
            if (!size.empty() && size.size() != 2)
                throw std::invalid_argument(pipe_err(rStep, "'Size' expects two values"));
            out = rectangle({{d[0], d[1]}},
                            size.empty() ? std::array<double, 2>{{1.0, 1.0}}
                                         : std::array<double, 2>{{size[0], size[1]}},
                            triple("Origin", zero, true), pipe_text(rStep, "CellType", "quad"),
                            pipe_text(rStep, "Split", "zigzag"), order, max_cells, complete);
        } else if (shape == "box") {
            const auto d = dims_of(3, 1);
            out = box({{d[0], d[1], d[2]}}, triple("Size", {{1.0, 1.0, 1.0}}, false),
                      triple("Origin", zero, false), pipe_text(rStep, "CellType", "hexahedron"),
                      order, max_cells, complete);
        } else if (shape == "disk") {
            out = disk(pipe_number(rStep, "Radius", 1.0), count("N", 8),
                       triple("Center", zero, false), pipe_text(rStep, "CellType", "quad"), order,
                       max_cells, complete);
        } else if (shape == "uv_sphere") {
            out = uv_sphere(pipe_number(rStep, "Radius", 1.0), count("Nu", 16), count("Nv", 8),
                            triple("Center", zero, false), pipe_text(rStep, "CellType", "triangle"),
                            order, max_cells, complete);
        } else if (shape == "icosa_sphere") {
            out = icosa_sphere(pipe_number(rStep, "Radius", 1.0), count("Subdivisions", 2),
                               triple("Center", zero, false), order, max_cells, complete);
        } else if (shape == "cylinder") {
            out = cylinder(pipe_number(rStep, "Radius", 1.0), pipe_number(rStep, "Height", 1.0),
                           count("Nxy", 8), count("Nz", 8), triple("Center", zero, false),
                           pipe_text(rStep, "CellType", "hexahedron"), order, max_cells, complete);
        } else if (shape == "reference_triangle") {
            const std::vector<double> size = pipe_dvec(rStep, "Size");
            if (!size.empty() && size.size() != 2)
                throw std::invalid_argument(pipe_err(rStep, "'Size' expects two values"));
            out = reference_triangle(count("N", 4),
                                     size.empty() ? std::array<double, 2>{{1.0, 1.0}}
                                                  : std::array<double, 2>{{size[0], size[1]}},
                                     triple("Origin", zero, true), order, max_cells, complete);
        } else if (shape == "ngon") {
            out = ngon(count("Sides", 6), pipe_number(rStep, "Radius", 1.0), count("Rings", 1),
                       triple("Center", zero, false), order, max_cells, complete);
        } else if (shape == "annulus") {
            out = annulus(pipe_number(rStep, "InnerRadius", 0.5),
                          pipe_number(rStep, "OuterRadius", 1.0), count("Ntheta", 16),
                          count("Nr", 4), pipe_number(rStep, "Angle", 6.283185307179586),
                          triple("Center", zero, false), pipe_text(rStep, "CellType", "quad"),
                          order, max_cells, complete);
        } else if (shape == "lshape") {
            out = lshape(count("N", 4), pipe_number(rStep, "Size", 2.0),
                         triple("Center", zero, false), pipe_text(rStep, "CellType", "quad"), order,
                         max_cells, complete);
        } else if (shape == "plate_with_hole") {
            out =
                plate_with_hole(pipe_number(rStep, "Radius", 0.25), pipe_number(rStep, "Size", 1.0),
                                count("Nt", 8), count("Nr", 4), triple("Center", zero, false),
                                pipe_text(rStep, "CellType", "quad"), order, max_cells, complete);
        } else if (shape == "line") {
            out = line(count("N", 8), triple("Start", zero, false),
                       triple("End", {{1.0, 0.0, 0.0}}, false), order, max_cells, complete);
        } else if (shape == "circle") {
            out = circle(pipe_number(rStep, "Radius", 1.0), count("N", 16),
                         triple("Center", zero, false), order, max_cells, complete);
        } else if (shape == "helix") {
            out = helix(pipe_number(rStep, "Radius", 1.0), pipe_number(rStep, "Pitch", 1.0),
                        pipe_number(rStep, "Turns", 2.0), count("N", 32),
                        triple("Center", zero, false), order, max_cells, complete);
        } else if (shape == "sphere_points") {
            out = sphere_points(count("N", 100), pipe_number(rStep, "Radius", 1.0),
                                triple("Center", zero, false), max_cells);
        } else if (shape == "box_points") {
            out = box_points(
                count("N", 100), triple("Size", ones, false), triple("Origin", zero, false),
                static_cast<std::uint64_t>(pipe_number(rStep, "Seed", 0.0)), max_cells);
        } else if (shape == "tetra_sphere") {
            out = tetra_sphere(pipe_number(rStep, "Radius", 1.0), count("Subdivisions", 3),
                               triple("Center", zero, false), order, max_cells, complete);
        } else if (shape == "octa_sphere") {
            out = octa_sphere(pipe_number(rStep, "Radius", 1.0), count("Subdivisions", 2),
                              triple("Center", zero, false), order, max_cells, complete);
        } else if (shape == "cube_sphere") {
            out = cube_sphere(pipe_number(rStep, "Radius", 1.0), count("N", 4),
                              triple("Center", zero, false), pipe_text(rStep, "CellType", "quad"),
                              order, max_cells, complete);
        } else if (shape == "geo_sphere") {
            out = geo_sphere(pipe_number(rStep, "Radius", 1.0), count("N", 4),
                             triple("Center", zero, false), order, max_cells, complete);
        } else if (shape == "torus") {
            out = torus(pipe_number(rStep, "MajorRadius", 1.0),
                        pipe_number(rStep, "MinorRadius", 0.25), count("Nu", 32), count("Nv", 16),
                        triple("Center", zero, false), pipe_text(rStep, "CellType", "quad"), order,
                        max_cells, complete);
        } else if (shape == "moebius") {
            out = moebius(pipe_number(rStep, "Radius", 1.0), pipe_number(rStep, "Width", 0.5),
                          count("Nu", 32), count("Nv", 4), count("NumTwists", 1),
                          triple("Center", zero, false), pipe_text(rStep, "CellType", "quad"),
                          order, max_cells, complete);
        } else if (shape == "tube" || shape == "cone") {
            out = (shape == "tube" ? &tube : &cone)(
                pipe_number(rStep, "Radius", 1.0), pipe_number(rStep, "Height", 1.0),
                count("Ntheta", 16), count("Nz", 4), triple("Center", zero, false),
                pipe_text(rStep, "CellType", "quad"), order, max_cells, complete);
        } else if (shape == "capsule") {
            out = capsule(pipe_number(rStep, "Radius", 0.5), pipe_number(rStep, "Height", 1.0),
                          count("Ntheta", 16), count("Nz", 4), count("Ncap", 4),
                          triple("Center", zero, false), pipe_text(rStep, "CellType", "quad"),
                          order, max_cells, complete);
        } else if (shape == "box_surface") {
            const auto d = dims_of(3, 1);
            out = box_surface({{d[0], d[1], d[2]}}, triple("Size", ones, false),
                              triple("Origin", zero, false), pipe_text(rStep, "CellType", "quad"),
                              order, max_cells, complete);
        } else if (shape == "platonic") {
            out =
                platonic(pipe_text(rStep, "Name", "icosahedron"), pipe_number(rStep, "Radius", 1.0),
                         triple("Center", zero, false), max_cells);
        } else if (shape == "ball") {
            out = ball(pipe_number(rStep, "Radius", 1.0), count("N", 4),
                       triple("Center", zero, false), pipe_text(rStep, "CellType", "hexahedron"),
                       order, max_cells, complete);
        } else if (shape == "spherical_shell") {
            out = spherical_shell(pipe_number(rStep, "InnerRadius", 0.5),
                                  pipe_number(rStep, "OuterRadius", 1.0), count("N", 4),
                                  count("Nr", 2), pipe_number(rStep, "Ratio", 1.0),
                                  triple("Center", zero, false), order, max_cells, complete);
        } else if (shape == "pipe") {
            out =
                pipe(pipe_number(rStep, "InnerRadius", 0.5), pipe_number(rStep, "OuterRadius", 1.0),
                     pipe_number(rStep, "Height", 1.0), count("Ntheta", 16), count("Nr", 2),
                     count("Nz", 4), pipe_number(rStep, "Ratio", 1.0),
                     triple("Center", zero, false), order, max_cells, complete);
        } else if (shape == "fichera") {
            out = fichera(count("N", 2), pipe_number(rStep, "Size", 2.0),
                          triple("Center", zero, false), pipe_text(rStep, "CellType", "hexahedron"),
                          order, max_cells, complete);
        } else if (shape == "solid_torus") {
            out =
                solid_torus(pipe_number(rStep, "MajorRadius", 1.0),
                            pipe_number(rStep, "MinorRadius", 0.25), count("N", 4), count("Nu", 32),
                            triple("Center", zero, false), order, max_cells, complete);
        } else if (shape == "honeycomb") {
            const auto d = dims_of(2, 4);
            out = honeycomb({{d[0], d[1]}}, pipe_number(rStep, "Edge", 1.0),
                            triple("Origin", zero, true), max_cells);
        } else if (shape == "reference_cells") {
            out = reference_cells(pipe_svec(rStep, "Types"), pipe_flag(rStep, "Pairs", false));
        } else {
            throw std::invalid_argument(
                pipe_err(rStep,
                         "'Shape' must be one of rectangle, box, disk, uv_sphere, icosa_sphere, "
                         "cylinder, reference_triangle, ngon, annulus, lshape, plate_with_hole, "
                         "honeycomb, reference_cells, line, circle, helix, sphere_points, "
                         "box_points, tetra_sphere, octa_sphere, cube_sphere, geo_sphere, torus, "
                         "moebius, tube, cone, capsule, box_surface, platonic, ball, "
                         "spherical_shell, pipe, fichera, solid_torus, not '" +
                             shape + "'"));
        }
        std::size_t cells = 0;
        for (std::size_t b = 0; b < out.NumCellBlocks(); ++b)
            cells += out.Cells(b).NumCells();
        pipe_push_step(rReport, rStep,
                       {{"NumPoints", static_cast<double>(out.NumPoints())},
                        {"NumCells", static_cast<double>(cells)}});
        return out;
    }

    if (op == "Voxelize") {
        // A regular grid around the mesh. Unlike every other step this one does
        // not transform its input's geometry -- it replaces it -- which is
        // exactly why it is useful as a pipeline step: read a skin, voxelize it,
        // write a grid.
        VoxelOptions opts;
        const std::vector<std::int64_t> resolution = pipe_ivec(rStep, "Resolution");
        if (resolution.size() == 3)
            opts.mResolution =
                std::array<std::int64_t, 3>{{resolution[0], resolution[1], resolution[2]}};
        else if (resolution.size() == 2)  // 2-D pixels, as `[nx, ny, 0]` is
            opts.mResolution = std::array<std::int64_t, 3>{{resolution[0], resolution[1], 0}};
        if (pipe_find(rStep, "CellSize") != nullptr)
            opts.mCellSize = pipe_number(rStep, "CellSize", 0.0);
        const std::vector<double> bounds = pipe_dvec(rStep, "Bounds");
        if (bounds.size() == 6)
            opts.mBounds = std::array<double, 6>{
                {bounds[0], bounds[1], bounds[2], bounds[3], bounds[4], bounds[5]}};
        opts.mPadding = pipe_number(rStep, "Padding", 0.0);
        opts.mPaddingRelative = pipe_number(rStep, "PaddingRelative", 0.0);
        opts.mFill = voxel_fill_from_name(pipe_text(rStep, "Fill", "all"));
        opts.mAttachOccupancy = pipe_flag(rStep, "AttachOccupancy", false);
        opts.mMaxCells = static_cast<std::int64_t>(pipe_number(rStep, "MaxCells", 20000000.0));
        opts.mDistance.mSign = sdf_sign_from_name(pipe_text(rStep, "Sign", "pseudonormal"));
        opts.mPlane = detail::planar_plane_from_name(pipe_text(rStep, "Plane", "auto"));
        VoxelResult r = voxelize(mesh, opts);
        pipe_push_step(rReport, rStep, {{"NumOccupied", static_cast<double>(r.mNumOccupied)}});
        return std::move(r.mMesh);
    }

    if (op == "OctreeMesh") {
        // A volume mesh of the skin's inside: it replaces its input's geometry.
        OctreeMeshOptions opts;
        opts.mOutput = octree_mesh_output_from_name(pipe_text(rStep, "Output", "tet"));
        opts.mMinSize = pipe_number(rStep, "MinSize", 0.0);
        opts.mMaxSize = pipe_number(rStep, "MaxSize", 0.0);
        opts.mMaxLevel = static_cast<std::int64_t>(pipe_number(rStep, "MaxLevel", -1.0));
        const std::vector<double> bounds = pipe_dvec(rStep, "Bounds");
        if (bounds.size() == 6)
            opts.mBounds = std::array<double, 6>{
                {bounds[0], bounds[1], bounds[2], bounds[3], bounds[4], bounds[5]}};
        opts.mPadding = pipe_number(rStep, "Padding", 0.0);
        opts.mPaddingRelative = pipe_number(rStep, "PaddingRelative", 0.1);
        opts.mCurvatureAngle = pipe_number(rStep, "CurvatureAngle", 15.0);
        opts.mFeatureAngle = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mCornerAngle = pipe_number(rStep, "CornerAngle", 30.0);
        opts.mFeatureSize = pipe_number(rStep, "FeatureSize", 0.0);
        opts.mGapCells = pipe_number(rStep, "GapCells", 2.0);
        opts.mGapOutside = pipe_flag(rStep, "GapOutside", false);
        opts.mSizeArray = pipe_text(rStep, "SizeArray", "");
        opts.mSurfaceRegion = pipe_text(rStep, "SurfaceRegion", "");
        opts.mGradingLayers = static_cast<std::int64_t>(pipe_number(rStep, "GradingLayers", 1.0));
        opts.mSkinGrading =
            octree_mesh_skin_grading_from_name(pipe_text(rStep, "SkinGrading", "graded"));
        opts.mSurfaceSize = pipe_number(rStep, "SurfaceSize", 0.0);
        opts.mWindingThreshold = pipe_number(rStep, "WindingThreshold", 0.5);
        opts.mWindingBeta = pipe_number(rStep, "WindingBeta", 2.0);
        opts.mConformity =
            octree_mesh_conformity_from_name(pipe_text(rStep, "Conformity", "stuffing"));
        opts.mAlphaLong = pipe_number(rStep, "AlphaLong", 0.24799);
        opts.mAlphaShort = pipe_number(rStep, "AlphaShort", 0.40173);
        opts.mPreserveFeatures = pipe_flag(rStep, "PreserveFeatures", true);
        opts.mFitIterations = static_cast<std::int64_t>(pipe_number(rStep, "FitIterations", 5.0));
        opts.mDihedralFloorGuard = pipe_flag(rStep, "DihedralFloorGuard", true);
        opts.mFill = octree_mesh_fill_from_name(pipe_text(rStep, "Fill", "inside"));
        opts.mKeepOutside = pipe_flag(rStep, "KeepOutside", false);
        opts.mAttachDistance = pipe_flag(rStep, "AttachDistance", true);
        opts.mAttachQuality = pipe_flag(rStep, "AttachQuality", false);
        opts.mPillow = pipe_flag(rStep, "Pillow", true);
        opts.mHexGrading =
            octree_mesh_hex_grading_from_name(pipe_text(rStep, "HexGrading", "uniform"));
        opts.mUntangleIterations =
            static_cast<std::int64_t>(pipe_number(rStep, "UntangleIterations", 50.0));
        opts.mMaxCells = static_cast<std::int64_t>(pipe_number(rStep, "MaxCells", 20000000.0));
        opts.mMaxTets = static_cast<std::int64_t>(pipe_number(rStep, "MaxTets", 100000000.0));
        opts.mVolumeFix = pipe_flag(rStep, "VolumeFix", true);
        opts.mZeroVolumeFactor = pipe_number(rStep, "ZeroVolumeFactor", 1.0e-6);
        opts.mCapFlatness = pipe_number(rStep, "CapFlatness", 0.01);
        opts.mCrossingMargin = pipe_number(rStep, "CrossingMargin", 0.01);
        opts.mCrossingGap = pipe_number(rStep, "CrossingGap", 0.05);
        opts.mHexRetries = static_cast<std::int64_t>(pipe_number(rStep, "HexRetries", 4.0));
        opts.mHexBalance =
            octree_mesh_hex_balance_from_name(pipe_text(rStep, "HexBalance", "strong"));
        opts.mPostAdapt = pipe_flag(rStep, "PostAdapt", false);
        opts.mAdapt.mHmin = pipe_number(rStep, "AdaptHmin", 0.0);
        opts.mAdapt.mHmax = pipe_number(rStep, "AdaptHmax", 0.0);
        opts.mAdapt.mHgrad = pipe_number(rStep, "AdaptHgrad", 1.3);
        opts.mAdapt.mHausd = pipe_number(rStep, "AdaptHausd", 0.0);
        opts.mAdapt.mMaxIterations =
            static_cast<int>(pipe_number(rStep, "AdaptMaxIterations", 10.0));
        opts.mAdapt.mPreserveBoundary = pipe_flag(rStep, "AdaptPreserveBoundary", false);
        opts.mAdapt.mBoundarySizing = adapt_volume_boundary_sizing_from_name(
            pipe_text(rStep, "AdaptBoundarySizing", "input"));
        OctreeMeshResult r = octree_mesh(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumLeaves", static_cast<double>(r.mNumLeaves)},
                        {"NumCells", static_cast<double>(r.mNumCells)},
                        {"NumInside", static_cast<double>(r.mNumInside)},
                        {"NumSurrogateFaces", static_cast<double>(r.mNumSurrogateFaces)},
                        {"NumHanging", static_cast<double>(r.mNumHanging)},
                        {"NumInverted", static_cast<double>(r.mNumInverted)},
                        {"MinDihedral", r.mMinDihedral},
                        {"MinScaledJacobian", r.mMinScaledJacobian}});
        return std::move(r.mMesh);
    }
    if (op == "Octree") {
        // Voxelize's adaptive sibling: it likewise replaces its input's geometry.
        OctreeOptions opts;
        const std::vector<std::int64_t> roots = pipe_ivec(rStep, "RootCells");
        if (roots.size() == 3)
            opts.mRootCells = std::array<std::int64_t, 3>{{roots[0], roots[1], roots[2]}};
        opts.mMinLevel = static_cast<std::int64_t>(pipe_number(rStep, "MinLevel", 0.0));
        opts.mMaxLevel = static_cast<std::int64_t>(pipe_number(rStep, "MaxLevel", 4.0));
        const std::vector<double> bounds = pipe_dvec(rStep, "Bounds");
        if (bounds.size() == 6)
            opts.mBounds = std::array<double, 6>{
                {bounds[0], bounds[1], bounds[2], bounds[3], bounds[4], bounds[5]}};
        opts.mPadding = pipe_number(rStep, "Padding", 0.0);
        opts.mPaddingRelative = pipe_number(rStep, "PaddingRelative", 0.0);
        opts.mDimension = static_cast<std::int64_t>(pipe_number(rStep, "Dimension", 0.0));
        opts.mSampleDistance = pipe_number(rStep, "SampleDistance", 0.0);
        opts.mBalance = octree_balance_from_name(pipe_text(rStep, "Balance", "face"));
        opts.mFill = voxel_fill_from_name(pipe_text(rStep, "Fill", "all"));
        opts.mAttachDistance = pipe_flag(rStep, "AttachDistance", false);
        opts.mEvenOdd = pipe_flag(rStep, "EvenOdd", false);
        opts.mMaxCells = static_cast<std::int64_t>(pipe_number(rStep, "MaxCells", 20000000.0));
        opts.mDistance.mSign = sdf_sign_from_name(pipe_text(rStep, "Sign", "pseudonormal"));
        opts.mTransition = octree_transition_from_name(pipe_text(rStep, "Transition", "hanging"));
        opts.mSnap = pipe_flag(rStep, "Snap", false);
        opts.mSurfaceLevel = static_cast<std::int64_t>(pipe_number(rStep, "SurfaceLevel", -1.0));
        opts.mCurvatureThreshold = pipe_number(rStep, "CurvatureThreshold", 0.0);
        opts.mFeatureAngle = pipe_number(rStep, "FeatureAngle", 0.0);
        opts.mSizeArray = pipe_text(rStep, "SizeArray", "");
        opts.mPlane = detail::planar_plane_from_name(pipe_text(rStep, "Plane", "auto"));
        OctreeResult r = octree(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumLeaves", static_cast<double>(r.mNumLeaves)},
                        {"NumHanging", static_cast<double>(r.mNumHanging)},
                        {"NumSnapped", static_cast<double>(r.mNumSnapped)},
                        {"NumRefused", static_cast<double>(r.mNumRefused)}});
        return std::move(r.mMesh);
    }

    if (op == "ComputeSdf") {
        // Voxelize's sibling: it likewise REPLACES the input's geometry, taking
        // a surface in and handing a filled grid back, which is exactly the
        // shape a single-mesh chain wants.
        SdfOptions opts;
        opts.mStructure = sdf_structure_from_name(pipe_text(rStep, "Structure", "voxel"));
        const std::vector<std::int64_t> resolution = pipe_ivec(rStep, "Resolution");
        if (resolution.size() == 3)
            opts.mResolution =
                std::array<std::int64_t, 3>{{resolution[0], resolution[1], resolution[2]}};
        if (pipe_find(rStep, "CellSize") != nullptr)
            opts.mCellSize = pipe_number(rStep, "CellSize", 0.0);
        const std::vector<double> bounds = pipe_dvec(rStep, "Bounds");
        if (bounds.size() == 6)
            opts.mBounds = std::array<double, 6>{
                {bounds[0], bounds[1], bounds[2], bounds[3], bounds[4], bounds[5]}};
        opts.mPadding = pipe_number(rStep, "Padding", 0.0);
        opts.mPaddingRelative = pipe_number(rStep, "PaddingRelative", 0.1);
        opts.mRootResolution = static_cast<std::int64_t>(pipe_number(rStep, "RootResolution", 8.0));
        opts.mMaxDepth = static_cast<std::int64_t>(pipe_number(rStep, "MaxDepth", 4.0));
        opts.mBandCells = pipe_number(rStep, "BandCells", 1.0);
        opts.mRecordLevels = pipe_flag(rStep, "RecordLevels", true);
        opts.mMaxCells = static_cast<std::int64_t>(pipe_number(rStep, "MaxCells", 20000000.0));
        opts.mDistance.mSign = sdf_sign_from_name(pipe_text(rStep, "Sign", "pseudonormal"));
        opts.mDistance.mLocation = sdf_location_from_name(pipe_text(rStep, "Location", "corner"));
        opts.mDistance.mBand = pipe_number(rStep, "Band", 0.0);
        SdfResult r = compute_sdf(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"MaxDepth", static_cast<double>(r.mMaxDepth)},
                        {"NumBanded", static_cast<double>(r.mNumBanded)}});
        return std::move(r.mMesh);
    }

    if (op == "Isosurface") {
        // The level set of a scalar point_data field -- slice's data-driven
        // sibling, a surface one topological dimension lower.
        IsosurfaceOptions opts;
        opts.mArrayName = pipe_text(rStep, "Array", "");
        opts.mIsovalues = pipe_dvec(rStep, "Isovalues");
        if (opts.mIsovalues.empty())
            opts.mIsovalues.push_back(pipe_number(rStep, "Isovalue", 0.0));
        const int comp = static_cast<int>(pipe_number(rStep, "Component", -1.0));
        if (comp >= 0)
            opts.mComponent = comp;
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        const IsosurfaceMethod how =
            isosurface_method_from_name(pipe_text(rStep, "Method", "tetra"));
        Mesh contour = isosurface(mesh, opts, how, pipe_text(rStep, "Gradient", ""));
        pipe_push_step(rReport, rStep,
                       {{"ContourCells", static_cast<double>(pipe_total_cells(contour))}});
        if (pipe_total_cells(contour) == 0)
            rReport.mWarnings.emplace_back(
                "the contour is empty; the isovalue lies outside the field's range");
        return contour;
    }
    if (op == "Transform")
        return pipe_apply_transform(mesh, rStep, rReport);
    if (op == "ConvertCells") {
        ConvertCellsOptions opts;
        opts.mMode = convert_cells_mode_from_name(pipe_text(rStep, "Mode", "linearize"));
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        const int order = static_cast<int>(pipe_number(rStep, "Order", 0));
        opts.mOrder = order > 0 ? order : (opts.mMode == ConvertCellsMode::Reduce ? 1 : 2);
        opts.mFull = pipe_flag(rStep, "Full", false);
        auto result = convert_cells(mesh, opts);
        pipe_push_step(rReport, rStep);
        return std::move(result.mMesh);
    }
    if (op == "SubdivideSurface") {
        SubdivideSurfaceOptions opts;
        opts.mScheme = subdivision_scheme_from_name(pipe_text(rStep, "Scheme", "loop"));
        opts.mLevels = static_cast<int>(pipe_number(rStep, "Levels", 1));
        opts.mCreaseAngle = pipe_number(rStep, "CreaseAngle", 60.0);
        opts.mPreserveBoundary = pipe_flag(rStep, "PreserveBoundary", true);
        opts.mInterpolatePointData = pipe_flag(rStep, "InterpolatePointData", true);
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        SubdivideSurfaceResult sr = subdivide_surface(mesh, opts);
        for (const std::string& r_w : sr.mWarnings)
            rReport.mWarnings.push_back("subdivide_surface: " + r_w);
        pipe_push_step(rReport, rStep,
                       {{"NumCreaseEdges", static_cast<double>(sr.mNumCreaseEdges)},
                        {"NumBoundaryEdges", static_cast<double>(sr.mNumBoundaryEdges)}});
        return std::move(sr.mMesh);
    }
    if (op == "ConvertUnits") {
        ConvertUnitsOptions opts;
        opts.mSystem = pipe_text(rStep, "System", "SI");
        opts.mStrict = pipe_flag(rStep, "Strict", true);
        ConvertUnitsResult ur = convert_units(mesh, opts);
        for (const std::string& r_w : ur.mWarnings)
            rReport.mWarnings.push_back("convert_units: " + r_w);
        pipe_push_step(rReport, rStep,
                       {{"NumArraysConverted", static_cast<double>(ur.mNumArraysConverted)}});
        return std::move(ur.mMesh);
    }
    if (op == "Subdivide") {
        SubdivideOptions opts;
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        auto result = subdivide(mesh, opts);
        pipe_push_step(rReport, rStep);
        return std::move(result.mMesh);
    }
    if (op == "Tessellate") {
        TessellateOptions opts;
        opts.mLevels = static_cast<std::int64_t>(pipe_number(rStep, "Levels", 2.0));
        opts.mCurved = pipe_flag(rStep, "Curved", true);
        opts.mFields = pipe_flag(rStep, "Fields", true);
        opts.mRecordStencil = pipe_flag(rStep, "RecordStencil", false);
        TessellateResult tr = tessellate(mesh, opts);
        pipe_push_step(
            rReport, rStep,
            {{"NumCurvedSourceCells", static_cast<double>(tr.mNumCurvedSourceCells)},
             {"NumPassThroughSourceCells", static_cast<double>(tr.mNumPassThroughSourceCells)},
             {"NumPoints", static_cast<double>(tr.mNumPoints)},
             {"NumCells", static_cast<double>(tr.mNumCells)},
             {"NumFacetsWithBadCount", static_cast<double>(tr.mNumFacetsWithBadCount)}});
        return std::move(tr.mMesh);
    }
    if (op == "Agglomerate") {
        AgglomerateOptions opts;
        opts.mTargetGroupSize =
            static_cast<std::size_t>(pipe_number(rStep, "TargetGroupSize", 8.0));
        opts.mMergeCoplanarFaces = pipe_flag(rStep, "MergeCoplanarFaces", false);
        opts.mCoplanarAngleDeg = pipe_number(rStep, "CoplanarAngle", 1.0);
        opts.mMinSphericity = pipe_number(rStep, "MinSphericity", 0.0);
        auto result = agglomerate(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumFacesMerged", static_cast<double>(result.mNumFacesMerged)},
                        {"NumRejected", static_cast<double>(result.mNumRejected)}});
        return std::move(result.mMesh);
    }
    if (op == "TetToPoly") {
        TetToPolyOptions opts;
        opts.mFeatureAngleDeg = pipe_number(rStep, "FeatureAngle", 1.0);
        opts.mPointDataToCellData = pipe_flag(rStep, "PointDataToCellData", false);
        opts.mRecordVertexIds = pipe_flag(rStep, "RecordVertexIds", false);
        opts.mDual = tet_to_poly_dual_from_name(pipe_text(rStep, "Dual", "median"));
        opts.mCollapseEdges = pipe_number(rStep, "CollapseEdges", 0.0);
        auto result = tet_to_poly(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumNewPoints", static_cast<double>(result.mNumNewPoints)},
                        {"NumBoundaryFaces", static_cast<double>(result.mNumBoundaryFaces)},
                        {"NumSplitVertices", static_cast<double>(result.mNumSplitVertices)},
                        {"NumParts", static_cast<double>(result.mNumParts)},
                        {"NumNonConvex", static_cast<double>(result.mNumNonConvex)},
                        {"NumCollapsedEdges", static_cast<double>(result.mNumCollapsedEdges)},
                        {"MaxTiltDeg", result.mMaxTiltDeg}});
        return std::move(result.mMesh);
    }
    if (op == "PolyToTet") {
        PolyToTetOptions opts;
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        auto result = poly_to_tet(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumExactTets", static_cast<double>(result.mNumExactTets)},
                        {"NumFannedCells", static_cast<double>(result.mNumFannedCells)}});
        return std::move(result.mMesh);
    }
    if (op == "Crop") {
        const CropMode mode =
            pipe_text(rStep, "Mode", "all") == "any" ? CropMode::Any : CropMode::All;
        const bool record = pipe_flag(rStep, "RecordIds", false);
        const bool has_bbox = pipe_find(rStep, "Bbox") != nullptr;
        const bool has_plane = pipe_find(rStep, "Point") || pipe_find(rStep, "Normal");
        const bool has_where = pipe_find(rStep, "Where") != nullptr;
        if (static_cast<int>(has_bbox) + static_cast<int>(has_plane) +
                static_cast<int>(has_where) !=
            1)
            throw std::invalid_argument(
                pipe_err(rStep, "give one of 'Bbox', 'Point'+'Normal' or 'Where'"));
        if (has_where && pipe_find(rStep, "Mode") != nullptr)
            throw std::invalid_argument(
                pipe_err(rStep,
                         "'Mode' applies to 'Bbox' and 'Point'+'Normal', which test "
                         "points; a 'Where' predicate is already one value per cell "
                         "and has nothing to reduce"));
        CropResult result = [&] {
            if (has_where)
                return crop_predicate(mesh, pipe_text(rStep, "Where", ""),
                                      refine_compare_from_name(pipe_text(rStep, "Compare", "<")),
                                      pipe_number(rStep, "Value", 0.0), record);
            if (has_bbox) {
                std::vector<double> b = pipe_dvec(rStep, "Bbox");
                if (b.size() != 6)
                    throw std::invalid_argument(
                        pipe_err(rStep, "'Bbox' must be [xmin, ymin, zmin, xmax, ymax, zmax]"));
                const double lo[3] = {b[0], b[1], b[2]};
                const double hi[3] = {b[3], b[4], b[5]};
                return crop_bbox(mesh, lo, hi, mode, record);
            }
            double point[3];
            double normal[3];
            pipe_vec3(rStep, "Point", point);
            pipe_vec3(rStep, "Normal", normal);
            return crop_halfspace(mesh, point, normal, mode, record);
        }();
        pipe_push_step(rReport, rStep,
                       {{"CellsKept", static_cast<double>(pipe_total_cells(result.mMesh))}});
        return std::move(result.mMesh);
    }
    if (op == "ExtractSurface") {
        Mesh out = extract_surface(mesh, pipe_flag(rStep, "RecordParentIds", false));
        pipe_push_step(rReport, rStep);
        return out;
    }
    if (op == "ExtractSkin") {
        Mesh out = extract_skin(mesh, pipe_flag(rStep, "Linearize", false));
        pipe_push_step(rReport, rStep);
        return out;
    }
    if (op == "Reorder") {
        auto result = reorder(mesh, reorder_method_from_name(pipe_text(rStep, "Method", "rcm")));
        pipe_push_step(rReport, rStep);
        return std::move(result.mMesh);
    }
    if (op == "DataDrop" || op == "DataKeep" || op == "DataRename")
        return pipe_apply_data_manage(std::move(mesh), rStep, rReport);
    if (op == "SetsToData" || op == "DataToSets") {
        const auto location = data_location_from_name(pipe_text(rStep, "Location", "cell"));
        Mesh out;
        if (op == "SetsToData") {
            std::optional<std::string> name;
            if (pipe_find(rStep, "Name"))
                name = pipe_text(rStep, "Name", "");
            out = sets_to_data(mesh, location, name, pipe_text(rStep, "Join", "-"),
                               pipe_svec(rStep, "Order"));
        } else {
            if (!pipe_find(rStep, "Key"))
                throw std::invalid_argument(pipe_err(rStep, "'DataToSets' requires 'Key'"));
            out = data_to_sets(mesh, location, pipe_text(rStep, "Key", ""));
        }
        pipe_push_step(rReport, rStep);
        return out;
    }
    if (op == "DataCalc") {
        const std::string spec = pipe_text(rStep, "Expr", "");
        // "NAME = EXPR" splits on the FIRST '=' (the CLI's documented rule):
        // the expression side may itself contain none, and the name side may
        // carry any character but '='.
        const std::size_t pos = spec.find('=');
        if (pos == std::string::npos)
            throw std::invalid_argument(pipe_err(rStep, "'Expr' must be 'NAME = EXPRESSION'"));
        DataCalcOptions opts;
        opts.output = pipe_trim(spec.substr(0, pos));
        opts.location = data_location_from_name(pipe_text(rStep, "Location", "point"));
        opts.overwrite = pipe_flag(rStep, "Overwrite", false);
        if (opts.output.empty())
            throw std::invalid_argument(pipe_err(rStep, "'Expr' has an empty output name"));
        Mesh out = data_calc(mesh, pipe_trim(spec.substr(pos + 1)), opts);
        pipe_push_step(rReport, rStep);
        return out;
    }
    if (op == "DataCondition") {
        DataConditionOptions opts;
        opts.mode = condition_mode_from_name(pipe_text(rStep, "Mode", "clamp"));
        opts.location = data_location_from_name(pipe_text(rStep, "Location", "point"));
        opts.names = pipe_svec(rStep, "Names");
        opts.scope = condition_scope_from_name(pipe_text(rStep, "Scope", "component"));
        opts.lo = pipe_number(rStep, "Lo", 0.0);
        opts.hi = pipe_number(rStep, "Hi", 1.0);
        opts.nan_policy = nan_policy_from_name(pipe_text(rStep, "NanPolicy", "ignore"));
        opts.nan_replacement = pipe_number(rStep, "NanReplacement", 0.0);
        opts.suffix = pipe_text(rStep, "Suffix", "");
        Mesh out = data_condition(mesh, opts);
        pipe_push_step(rReport, rStep);
        return out;
    }
    if (op == "TensorInvariants") {
        TensorInvariantsOptions opts;
        opts.location = data_location_from_name(pipe_text(rStep, "Location", "point"));
        opts.names = pipe_svec(rStep, "Names");
        const std::string outputs_str = pipe_text(rStep, "Outputs", "");
        opts.outputs =
            outputs_str.empty() ? TensorInvariant::All : tensor_invariant_from_name(outputs_str);
        opts.prefix = pipe_text(rStep, "Prefix", "");
        opts.suffix = pipe_text(rStep, "Suffix", "");
        opts.overwrite = pipe_flag(rStep, "Overwrite", true);
        Mesh out = tensor_invariants(mesh, opts);
        pipe_push_step(rReport, rStep);
        return out;
    }
    if (op == "ToCell" || op == "ToPoint") {
        DataAverageOptions opts;
        opts.names = pipe_svec(rStep, "Names");
        Mesh out;
        if (op == "ToCell") {
            out = point_data_to_cell_data(mesh, opts);
        } else {
            opts.weight = cell_point_weight_from_name(pipe_text(rStep, "Weight", "uniform"));
            out = cell_data_to_point_data(mesh, opts);
        }
        pipe_push_step(rReport, rStep);
        return out;
    }

    return std::nullopt;
}

}  // namespace meshioplusplus::detail
