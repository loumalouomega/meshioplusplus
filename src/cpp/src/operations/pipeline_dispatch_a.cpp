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
#include "meshioplusplus/operations/render.hpp"
#include "meshioplusplus/operations/curvature.hpp"
#include "meshioplusplus/operations/feature_edges.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/operations/iga.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "meshioplusplus/operations/boundary_layer.hpp"
#include "meshioplusplus/operations/extrude.hpp"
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
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/find_intersections.hpp"
#include "meshioplusplus/operations/thickness.hpp"
#include "meshioplusplus/operations/deviation.hpp"
#include "meshioplusplus/operations/bake_texture.hpp"
#include "meshioplusplus/operations/colorize.hpp"
#include "meshioplusplus/operations/region_ops.hpp"
#include "meshioplusplus/operations/repair.hpp"
#include "meshioplusplus/operations/coordinates.hpp"
#include "meshioplusplus/operations/hull.hpp"
#include "meshioplusplus/operations/filter_points.hpp"
#include "meshioplusplus/operations/point_normals.hpp"
#include "meshioplusplus/operations/recognize_holes.hpp"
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
#include "meshioplusplus/operations/adapt_volume.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "../detail/ghost_names.hpp"

#include "pipeline_table.hpp"
#include "../detail/text_utils.hpp"

#include "pipeline_internal.hpp"

namespace meshioplusplus::detail {

std::optional<Mesh> pipe_try_dispatch_a(Mesh& mesh, const PipelineStep& rStep,
                                        PipelineReport& rReport, PipeModel* pModel) {
    const std::string& op = rStep.mOp;
    if (op == "BoundaryLayer") {
        if (!pipe_find(rStep, "FirstHeight"))
            throw std::invalid_argument(pipe_err(rStep, "'FirstHeight' is required"));
        BoundaryLayerOptions o;
        o.mFirstHeight = pipe_number(rStep, "FirstHeight", 0.0);
        o.mNumLayers = static_cast<std::int32_t>(
            pipe_number(rStep, "NumLayers", static_cast<double>(o.mNumLayers)));
        o.mGrowth = pipe_number(rStep, "Growth", o.mGrowth);
        o.mReverse = pipe_flag(rStep, "Reverse", o.mReverse);
        o.mCollisionFraction = pipe_number(rStep, "CollisionFraction", o.mCollisionFraction);
        o.mSmoothIterations = static_cast<std::int32_t>(
            pipe_number(rStep, "SmoothIterations", static_cast<double>(o.mSmoothIterations)));
        o.mMaxShrink = static_cast<std::int32_t>(
            pipe_number(rStep, "MaxShrink", static_cast<double>(o.mMaxShrink)));
        const std::string collapse = pipe_text(rStep, "Collapse", "points");
        if (collapse == "points")
            o.mCollapse = BoundaryLayerCollapse::Points;
        else if (collapse == "layers")
            o.mCollapse = BoundaryLayerCollapse::Layers;
        else
            throw std::invalid_argument(
                pipe_err(rStep, "'Collapse' must be 'points' or 'layers', not '" + collapse + "'"));
        o.mNormalSmoothIterations = static_cast<std::int32_t>(pipe_number(
            rStep, "NormalSmoothIterations", static_cast<double>(o.mNormalSmoothIterations)));
        o.mFrontCheck = pipe_flag(rStep, "FrontCheck", o.mFrontCheck);
        BoundaryLayerResult r = boundary_layer(mesh, o);
        pipe_push_step(rReport, rStep,
                       {{"NumCells", static_cast<double>(r.mNumCells)},
                        {"NumShrunk", static_cast<double>(r.mNumShrunk)},
                        {"NumCollapsed", static_cast<double>(r.mNumCollapsed)},
                        {"NumFewerLayers", static_cast<double>(r.mNumFewerLayers)},
                        {"NumFrontCrossings", static_cast<double>(r.mNumFrontCrossings)},
                        {"MinScaledJacobian", r.mMinScaledJacobian}});
        return std::move(r.mMesh);
    }

    if (op == "Extrude") {
        ExtrudeOptions o;
        if (pipe_find(rStep, "Direction"))
            pipe_vec3(rStep, "Direction", o.mDirection.data());
        o.mNumLayers = static_cast<std::int32_t>(
            pipe_number(rStep, "NumLayers", static_cast<double>(o.mNumLayers)));
        o.mRatio = pipe_number(rStep, "Ratio", o.mRatio);
        if (pipe_find(rStep, "Offsets"))
            o.mOffsets = pipe_dvec(rStep, "Offsets");
        o.mRecordLayers = pipe_flag(rStep, "RecordLayers", o.mRecordLayers);
        o.mMaxCells = static_cast<std::int64_t>(
            pipe_number(rStep, "MaxCells", static_cast<double>(o.mMaxCells)));
        SweepResult r = extrude(mesh, o);
        pipe_push_step(rReport, rStep,
                       {{"NumCells", static_cast<double>(r.mNumCells)},
                        {"NumFlipped", static_cast<double>(r.mNumFlipped)},
                        {"MinScaledJacobian", r.mMinScaledJacobian}});
        return std::move(r.mMesh);
    }

    if (op == "Revolve") {
        RevolveOptions o;
        if (pipe_find(rStep, "Axis"))
            pipe_vec3(rStep, "Axis", o.mAxis.data());
        if (pipe_find(rStep, "AxisPoint"))
            pipe_vec3(rStep, "AxisPoint", o.mAxisPoint.data());
        o.mAngle = pipe_number(rStep, "Angle", o.mAngle);
        o.mNumLayers = static_cast<std::int32_t>(
            pipe_number(rStep, "NumLayers", static_cast<double>(o.mNumLayers)));
        o.mTolerance = pipe_number(rStep, "Tolerance", o.mTolerance);
        o.mRecordLayers = pipe_flag(rStep, "RecordLayers", o.mRecordLayers);
        o.mMaxCells = static_cast<std::int64_t>(
            pipe_number(rStep, "MaxCells", static_cast<double>(o.mMaxCells)));
        SweepResult r = revolve(mesh, o);
        pipe_push_step(rReport, rStep,
                       {{"NumCells", static_cast<double>(r.mNumCells)},
                        {"NumOnAxis", static_cast<double>(r.mNumOnAxis)},
                        {"MinScaledJacobian", r.mMinScaledJacobian}});
        return std::move(r.mMesh);
    }

    if (op == "Mirror") {
        MirrorOptions o;
        if (pipe_find(rStep, "Point"))
            pipe_vec3(rStep, "Point", o.mOrigin.data());
        if (pipe_find(rStep, "Normal"))
            pipe_vec3(rStep, "Normal", o.mNormal.data());
        o.mKeepOriginal = pipe_flag(rStep, "KeepOriginal", o.mKeepOriginal);
        o.mWeld = pipe_flag(rStep, "Weld", o.mWeld);
        o.mTolerance = pipe_number(rStep, "Tolerance", o.mTolerance);
        o.mReflectVectorData = pipe_flag(rStep, "ReflectData", o.mReflectVectorData);
        const std::string plane = pipe_text(rStep, "Plane", "");
        if (!plane.empty() && plane != "auto")
            throw std::invalid_argument(pipe_err(rStep, "Plane must be '' or 'auto'"));
        double share = 0.0;
        if (plane == "auto") {
            const SymmetryPlaneResult sp = find_symmetry_plane(mesh);
            o.mOrigin = sp.mOrigin;
            o.mNormal = sp.mNormal;
            share = sp.mShare;
        }
        MirrorResult r = mirror(mesh, o);
        std::vector<std::pair<std::string, double>> counters{
            {"NumFlippedCells", static_cast<double>(r.mNumFlippedCells)},
            {"NumPointsOnPlane", static_cast<double>(r.mNumPointsOnPlane)},
            {"NumDroppedCells", static_cast<double>(r.mNumDroppedCells)}};
        if (plane == "auto")
            counters.emplace_back("SymmetryShare", share);
        pipe_push_step(rReport, rStep, std::move(counters));
        return std::move(r.mMesh);
    }

    if (op == "Tetrahedralize") {
        TetrahedralizeOptions o;
        const std::string backend = pipe_text(rStep, "Backend", "auto");
        if (backend == "auto")
            o.mBackend = TetrahedralizeBackend::Auto;
        else if (backend == "netgen")
            o.mBackend = TetrahedralizeBackend::Netgen;
        else if (backend == "octree")
            o.mBackend = TetrahedralizeBackend::Octree;
        else if (!backend.empty()) {
            // A named mesher (roadmap 7.7.2): the installed tetgen, gmsh or ftetwild.
            o.mBackend = TetrahedralizeBackend::Named;
            o.mProvider = backend;
        } else
            throw std::invalid_argument(pipe_err(
                rStep,
                "'Backend' must be 'auto', 'netgen', 'octree', 'native' or a mesher's name"));
        o.mMaxSize = pipe_number(rStep, "MaxSize", o.mMaxSize);
        o.mMaxVolume = pipe_number(rStep, "MaxVolume", o.mMaxVolume);
        o.mGrading = pipe_number(rStep, "Grading", o.mGrading);
        o.mOptimizeSteps = static_cast<std::int32_t>(
            pipe_number(rStep, "OptimizeSteps", static_cast<double>(o.mOptimizeSteps)));
        o.mMaxCells = static_cast<std::int64_t>(
            pipe_number(rStep, "MaxCells", static_cast<double>(o.mMaxCells)));
        o.mFaceArray = pipe_text(rStep, "FaceArray", o.mFaceArray.c_str());
        o.mPostOptimize = pipe_flag(rStep, "PostOptimize", false);
        o.mStrictBoundary = pipe_flag(rStep, "StrictBoundary", false);
        o.mResolveIntersections = pipe_flag(rStep, "ResolveIntersections", false);
        o.mSplitSurface = pipe_flag(rStep, "SplitSurface", false);
        TetrahedralizeResult r = tetrahedralize(mesh, o);
        for (const std::string& w : r.mWarnings)
            rReport.mWarnings.push_back("Tetrahedralize: " + w);
        pipe_push_step(
            rReport, rStep,
            {{"NumTetrahedra", static_cast<double>(r.mNumTetrahedra)},
             {"NumPoints", static_cast<double>(r.mNumPoints)},
             {"NumNewPoints", static_cast<double>(r.mNumNewPoints)},
             {"NumRegions", static_cast<double>(r.mNumRegions)},
             {"NumBoundaryTriangles", static_cast<double>(r.mNumBoundaryTriangles)},
             {"BoundaryPreserved", r.mBoundaryPreserved ? 1.0 : 0.0},
             {"BoundarySubdivided", r.mBoundarySubdivided ? 1.0 : 0.0},
             {"NumBoundaryPointsAdded", static_cast<double>(r.mNumBoundaryPointsAdded)},
             {"SurfaceChanged", r.mSurfaceChanged ? 1.0 : 0.0},
             {"NumIntersectionsResolved", static_cast<double>(r.mNumIntersectionsResolved)},
             {"SurfaceDeviation", r.mSurfaceDeviation},
             {"NumFlatTetrahedra", static_cast<double>(r.mNumFlatTetrahedra)},
             {"NumForcedFlatTetrahedra", static_cast<double>(r.mNumForcedFlatTetrahedra)},
             {"HausdorffToSurface", r.mHausdorffToSurface},
             {"MinDihedralDeg", r.mMinDihedralDeg},
             {"MaxDihedralDeg", r.mMaxDihedralDeg},
             {"Volume", r.mVolume}});
        return std::move(r.mMesh);
    }

    if (op == "RemeshQuads") {
        // Field-aligned quads through an installed remesher (roadmap 7.7.3).
        RemeshQuadsOptions o;
        o.mTargetFaces = static_cast<std::int64_t>(
            pipe_number(rStep, "TargetFaces", static_cast<double>(o.mTargetFaces)));
        o.mBackend = pipe_text(rStep, "Backend", "auto");
        if (o.mBackend.empty())
            throw std::invalid_argument(
                pipe_err(rStep, "'Backend' must be 'auto' or a quad remesher's name"));
        o.mSharp = pipe_flag(rStep, "Sharp", o.mSharp);
        o.mBoundary = pipe_flag(rStep, "Boundary", o.mBoundary);
        o.mAdaptive = pipe_flag(rStep, "Adaptive", o.mAdaptive);
        o.mDominant = pipe_flag(rStep, "Dominant", o.mDominant);
        o.mSeed =
            static_cast<std::int32_t>(pipe_number(rStep, "Seed", static_cast<double>(o.mSeed)));
        o.mMaxCells = static_cast<std::int64_t>(
            pipe_number(rStep, "MaxCells", static_cast<double>(o.mMaxCells)));
        RemeshQuadsResult r = remesh_quads(mesh, o);
        for (const std::string& w : r.mWarnings)
            rReport.mWarnings.push_back("RemeshQuads: " + w);
        pipe_push_step(rReport, rStep,
                       {{"NumQuads", static_cast<double>(r.mNumQuads)},
                        {"NumTriangles", static_cast<double>(r.mNumTriangles)},
                        {"NumPoints", static_cast<double>(r.mNumPoints)},
                        {"MinScaledJacobian", r.mMinScaledJacobian},
                        {"MeanScaledJacobian", r.mMeanScaledJacobian},
                        {"HausdorffToSurface", r.mHausdorffToSurface}});
        return std::move(r.mMesh);
    }

    if (op == "CutLevelSet") {
        CutOptions o;
        o.mLevelSets = pipe_svec(rStep, "LevelSets");
        const std::vector<double> planes = pipe_dvec(rStep, "Planes");
        if (planes.size() % 6 != 0)
            throw std::invalid_argument(
                pipe_err(rStep, "'Planes' must hold six numbers per plane (origin, then normal)"));
        for (std::size_t i = 0; i < planes.size(); i += 6) {
            CutPlane pl;
            pl.mOrigin = {planes[i], planes[i + 1], planes[i + 2]};
            pl.mNormal = {planes[i + 3], planes[i + 4], planes[i + 5]};
            o.mPlanes.push_back(pl);
        }
        o.mSelection = pipe_text(rStep, "Selection", "");
        o.mIncludeUncut = pipe_flag(rStep, "IncludeUncut", o.mIncludeUncut);
        o.mBackend = pipe_text(rStep, "Backend", "auto");
        o.mDegree =
            static_cast<std::int32_t>(pipe_number(rStep, "Degree", static_cast<double>(o.mDegree)));
        o.mTriangulate = pipe_flag(rStep, "Triangulate", o.mTriangulate);
        o.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", o.mRecordParentIds);
        CutLevelSetResult r = cut_level_set(mesh, o);
        for (const std::string& w : r.mWarnings)
            rReport.mWarnings.push_back("CutLevelSet: " + w);
        pipe_push_step(rReport, rStep,
                       {{"NumCells", static_cast<double>(r.mNumCells)},
                        {"NumCutCells", static_cast<double>(r.mNumCutCells)},
                        {"NumUncutCells", static_cast<double>(r.mNumUncutCells)},
                        {"NumPieces", static_cast<double>(r.mNumPieces)},
                        {"Dimension", static_cast<double>(r.mDimension)},
                        {"Measure", r.mMeasure}});
        return std::move(r.mMesh);
    }

    if (op == "Streamlines") {
        StreamlinesOptions o;
        o.mArray = pipe_text(rStep, "Array", "");
        o.mSeeds = static_cast<std::int64_t>(pipe_number(rStep, "Seeds", 40.0));
        const std::string dir = pipe_text(rStep, "Direction", "both");
        if (dir == "both")
            o.mDirection = StreamlineDirection::Both;
        else if (dir == "forward")
            o.mDirection = StreamlineDirection::Forward;
        else if (dir == "backward")
            o.mDirection = StreamlineDirection::Backward;
        else
            throw std::invalid_argument(
                pipe_err(rStep, "'Direction' must be 'both', 'forward' or 'backward'"));
        const std::string integ = pipe_text(rStep, "Integrator", "rk4");
        if (integ == "rk4")
            o.mIntegrator = StreamlineIntegrator::RK4;
        else if (integ == "rk45")
            o.mIntegrator = StreamlineIntegrator::RK45;
        else
            throw std::invalid_argument(pipe_err(rStep, "'Integrator' must be 'rk4' or 'rk45'"));
        o.mStep = pipe_number(rStep, "Step", 0.0);
        o.mMaxLength = pipe_number(rStep, "MaxLength", 0.5);
        o.mMaxSteps = static_cast<std::int64_t>(pipe_number(rStep, "MaxSteps", 0.0));
        o.mTerminalSpeed = pipe_number(rStep, "TerminalSpeed", 0.0);
        o.mTolerance = pipe_number(rStep, "Tolerance", 1e-6);
        StreamlinesResult r = streamlines(mesh, o);
        pipe_push_step(rReport, rStep,
                       {{"NumLines", static_cast<double>(r.mNumLines)},
                        {"NumSeedsOutside", static_cast<double>(r.mNumSeedsOutside)}});
        return std::move(r.mMesh);
    }

    if (op == "ProjectToCad") {
        BrepInfo owned;
        const BrepInfo* p_brep = nullptr;
        if (pipe_find(rStep, "Model")) {
            const std::string path = pipe_text(rStep, "Model", "");
            const std::string fmt = resolve_format(path, "");
            if (fmt == "cad_json")
                (void)read_cad_json(path, owned);
            else if (fmt == "step")
                (void)read_step(path, owned);
            else if (fmt == "iges")
                (void)read_iges(path, owned);
            else
                throw std::invalid_argument(pipe_err(
                    rStep, "'Model' must be a CAD JSON, STEP or IGES file, not '" + fmt + "'"));
            p_brep = &owned;
        } else if (pModel && pModel->mBrep) {
            p_brep = &*pModel->mBrep;
        } else {
            throw std::invalid_argument(pipe_err(
                rStep,
                "needs 'Model' (a CAD JSON, STEP or IGES file), or the B-rep a CAD Input "
                "carries while no step has changed the mesh" +
                    std::string(pModel && !pModel->mWhy.empty() ? ": " + pModel->mWhy : "")));
        }
        ProjectToCadOptions o;
        o.mFaceArray = pipe_text(rStep, "FaceArray", o.mFaceArray.c_str());
        o.mEdgeArray = pipe_text(rStep, "EdgeArray", o.mEdgeArray.c_str());
        o.mMaxDistance = pipe_number(rStep, "MaxDistance", o.mMaxDistance);
        o.mTrimSamples = static_cast<std::int32_t>(
            pipe_number(rStep, "TrimSamples", static_cast<double>(o.mTrimSamples)));
        ProjectToCadResult r = project_to_cad(mesh, *p_brep, o);
        pipe_push_step(rReport, rStep,
                       {{"NumProjected", static_cast<double>(r.mNumProjected)},
                        {"NumOnEdges", static_cast<double>(r.mNumOnEdges)},
                        {"NumOnCurves", static_cast<double>(r.mNumOnCurves)},
                        {"NumOutsideTrim", static_cast<double>(r.mNumOutsideTrim)},
                        {"MaxMove", r.mMaxMove}});
        return std::move(r.mMesh);
    }

    if (op == "Quality") {
        Mesh out = attach_quality(mesh);
        pipe_push_step(rReport, rStep);
        return out;
    }
    if (op == "Clean") {
        CleanOptions opts;
        opts.weld = pipe_flag(rStep, "Weld", false);
        opts.atol = pipe_number(rStep, "Atol", 1e-8);
        opts.remove_orphans = pipe_flag(rStep, "RemoveOrphans", true);
        opts.drop_degenerate = pipe_flag(rStep, "DropDegenerate", true);
        opts.drop_duplicate_cells = pipe_flag(rStep, "DropDuplicateCells", true);
        opts.rtol = pipe_number(rStep, "Rtol", 0.0);
        opts.degenerate_area = pipe_number(rStep, "DegenerateArea", -1.0);
        opts.point_data_merge = pipe_text(rStep, "PointDataMerge", "first");
        auto result = clean(mesh, opts);
        pipe_push_step(
            rReport, rStep,
            {{"PointsWelded", static_cast<double>(result.mPointsWelded)},
             {"PointsRemovedOrphan", static_cast<double>(result.mPointsRemovedOrphan)},
             {"CellsDroppedDegenerate", static_cast<double>(result.mCellsDroppedDegenerate)},
             {"CellsDroppedDuplicate", static_cast<double>(result.mCellsDroppedDuplicate)}});
        return std::move(result.mMesh);
    }
    if (op == "Smooth") {
        SmoothOptions opts;
        opts.mMethod = smooth_method_from_name(pipe_text(rStep, "Method", "taubin"));
        opts.mIterations = static_cast<int>(pipe_number(rStep, "Iterations", 10));
        opts.mLambda = pipe_number(rStep, "Lambda", -1.0);
        opts.mMu = pipe_number(rStep, "Mu", -0.34);
        opts.mFixBoundary = pipe_flag(rStep, "FixBoundary", true);
        opts.mPreserveFeatures = pipe_flag(rStep, "PreserveFeatures", true);
        opts.mFeatureAngleDeg = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mGuardInversion = pipe_flag(rStep, "GuardInversion", true);
        auto result = smooth(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumNodesMoved", static_cast<double>(result.mNumNodesMoved)},
                        {"MaxDisplacement", result.mMaxDisplacement},
                        {"NumSkippedInversion", static_cast<double>(result.mNumSkippedInversion)}});
        return std::move(result.mMesh);
    }
    if (op == "Refine") {
        RefineOptions opts;
        opts.mLevels = static_cast<int>(pipe_number(rStep, "Levels", 1));
        opts.mRecordLevels = pipe_flag(rStep, "RecordLevels", false);
        opts.mRecordHierarchy = pipe_flag(rStep, "RecordHierarchy", false);
        opts.mUndoGreenFirst = pipe_flag(rStep, "UndoGreenFirst", false);
        opts.mClosure = refine_closure_from_name(pipe_text(rStep, "Closure", "redgreen"));
        opts.mCells = pipe_ivec(rStep, "Cells");
        opts.mRegion = pipe_text(rStep, "Region", "");
        opts.mPredicateArray = pipe_text(rStep, "Array", "");
        if (!opts.mPredicateArray.empty()) {
            // `Compare`, not `Op`: `Op` is the step's own discriminant.
            opts.mPredicateOp = refine_compare_from_name(pipe_text(rStep, "Compare", "<"));
            opts.mPredicateValue = pipe_number(rStep, "Value", 0.0);
        }
        auto result = refine(mesh, opts);
        pipe_push_step(rReport, rStep);
        return std::move(result.mMesh);
    }
    if (op == "Decimate") {
        DecimateOptions opts;
        opts.mTargetRatio = pipe_number(rStep, "Ratio", -1.0);
        const double faces = pipe_number(rStep, "TargetFaces", -1.0);
        opts.mTargetFaces =
            faces < 0.0 ? static_cast<std::int64_t>(-1) : static_cast<std::int64_t>(faces);
        opts.mMaxError = pipe_number(rStep, "MaxError", -1.0);
        opts.mMaxDeviation = pipe_number(rStep, "MaxDeviation", -1.0);
        opts.mCoverage = pipe_number(rStep, "Coverage", 0.999);
        const double max_faces = pipe_number(rStep, "MaxFaces", -1.0);
        opts.mMaxFaces =
            max_faces < 0.0 ? static_cast<std::int64_t>(-1) : static_cast<std::int64_t>(max_faces);
        const bool bounded = opts.mMaxDeviation >= 0.0 || opts.mMaxFaces >= 0;
        if (opts.mTargetRatio < 0.0 && opts.mTargetFaces < 0 && opts.mMaxError < 0.0 && !bounded)
            opts.mTargetRatio = 0.5;  // a usable pipeline-chip default
        opts.mPlacement = decimate_placement_from_name(pipe_text(rStep, "Placement", "optimal"));
        opts.mPreserveBoundary = pipe_flag(rStep, "PreserveBoundary", true);
        opts.mPreserveFeatures = pipe_flag(rStep, "PreserveFeatures", true);
        opts.mFeatureAngleDeg = pipe_number(rStep, "FeatureAngle", 30.0);
        auto result = decimate(mesh, opts);
        if (!bounded) {
            pipe_push_step(rReport, rStep,
                           {{"FacesRemoved", static_cast<double>(result.mFacesRemoved)},
                            {"CollapsesRejected", static_cast<double>(result.mCollapsesRejected)}});
        } else {
            pipe_push_step(rReport, rStep,
                           {{"FacesRemoved", static_cast<double>(result.mFacesRemoved)},
                            {"CollapsesRejected", static_cast<double>(result.mCollapsesRejected)},
                            {"Deviation", result.mDeviation},
                            {"DeviationMet", result.mDeviationMet ? 1.0 : 0.0},
                            {"Rounds", static_cast<double>(result.mRounds)}});
            if (!result.mDeviationMet)
                rReport.mWarnings.emplace_back(
                    "decimate: max_faces forbids max_deviation; the step's Deviation is what "
                    "the result keeps");
        }
        return std::move(result.mMesh);
    }
    if (op == "DecimateVolume") {
        DecimateVolumeOptions opts;
        opts.mTargetRatio = pipe_number(rStep, "Ratio", -1.0);
        const double cells = pipe_number(rStep, "TargetCells", -1.0);
        opts.mTargetCells =
            cells < 0.0 ? static_cast<std::int64_t>(-1) : static_cast<std::int64_t>(cells);
        opts.mMaxError = pipe_number(rStep, "MaxError", -1.0);
        if (opts.mTargetRatio < 0.0 && opts.mTargetCells < 0 && opts.mMaxError < 0.0)
            opts.mTargetRatio = 0.5;  // a usable pipeline-chip default
        opts.mPlacement = decimate_placement_from_name(pipe_text(rStep, "Placement", "optimal"));
        opts.mPreserveBoundary = pipe_flag(rStep, "PreserveBoundary", false);
        opts.mPreserveFeatures = pipe_flag(rStep, "PreserveFeatures", true);
        opts.mFeatureAngleDeg = pipe_number(rStep, "FeatureAngle", 30.0);
        auto result = decimate_volume(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"TetsRemoved", static_cast<double>(result.mTetsRemoved)},
                        {"CollapsesRejected", static_cast<double>(result.mCollapsesRejected)}});
        return std::move(result.mMesh);
    }
    if (op == "Partition") {
        PartitionOptions opts;
        opts.mNParts = static_cast<int>(pipe_number(rStep, "Nparts", 2));
        // By name: a registered graph partitioner ("metis", "scotch") resolves too.
        opts.mMethodName = pipe_text(rStep, "Method", "auto");
        opts.mImbalance = pipe_number(rStep, "Imbalance", 0.03);
        opts.mMode = partition_mode_from_name(pipe_text(rStep, "Mode", "eco"));
        opts.mSeed = static_cast<int>(pipe_number(rStep, "Seed", 0));
        opts.mWeightsKey = pipe_text(rStep, "WeightsKey", "");
        opts.mConnectedParts = pipe_flag(rStep, "ConnectedParts", false);
        // Attach the assignment as cell data rather than splitting into
        // pieces: a pipeline chains one mesh, and colour-by-part is what the
        // browser viewer's partition chip always meant.
        auto labels = partition_labels(mesh, opts);
        mesh.AddCellData(detail::kPartitionPart, std::move(labels));
        pipe_push_step(rReport, rStep, {{"Nparts", pipe_number(rStep, "Nparts", 2)}});
        return std::move(mesh);
    }
    if (op == "Slice" || op == "Section") {
        // The planar cross-section: slice() intersects the mesh with the plane
        // and returns a surface (triangle/quad) one dimension lower.
        SliceOptions opts;
        pipe_vec3(rStep, "Point", opts.mOrigin.data());
        pipe_vec3(rStep, "Normal", opts.mNormal.data());
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        opts.mChain = pipe_flag(rStep, "Chain", false);
        opts.mMinLength = pipe_number(rStep, "MinLength", 0.0);
        Mesh section = slice(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"SectionFaces", static_cast<double>(pipe_total_cells(section))}});
        if (pipe_total_cells(section) == 0)
            rReport.mWarnings.emplace_back(
                "the section is empty; the plane misses the mesh -- move or flip it");
        return section;
    }
    if (op == "RemoveIslands") {
        RemoveIslandsOptions o;
        o.mConnectivity = island_connectivity_from_name(pipe_text(rStep, "Connectivity", "edge"));
        o.mMinDiagonal = pipe_number(rStep, "MinDiagonal", 0.01);
        o.mMinArea = pipe_number(rStep, "MinArea", 0.0);
        o.mMinCells = static_cast<std::int64_t>(pipe_number(rStep, "MinCells", 0.0));
        o.mRelative = pipe_flag(rStep, "Relative", true);
        o.mDryRun = pipe_flag(rStep, "DryRun", false);
        RemoveIslandsResult rr = remove_islands(mesh, o);
        pipe_push_step(rReport, rStep,
                       {{"NumComponents", static_cast<double>(rr.mNumComponents)},
                        {"NumRemoved", static_cast<double>(rr.mNumRemoved)},
                        {"NumCellsRemoved", static_cast<double>(rr.mNumCellsRemoved)}});
        return std::move(rr.mMesh);
    }
    if (op == "FlipNormals") {
        FlipNormalsResult fr = flip_normals(mesh, pipe_text(rStep, "Region", ""));
        pipe_push_step(rReport, rStep, {{"NumFlipped", static_cast<double>(fr.mNumFlipped)}});
        return std::move(fr.mMesh);
    }
    if (op == "Clip") {
        ClipOptions o;
        if (pipe_find(rStep, "Origin"))
            pipe_vec3(rStep, "Origin", o.mOrigin.data());
        if (pipe_find(rStep, "Normal"))
            pipe_vec3(rStep, "Normal", o.mNormal.data());
        const std::string keep = pipe_text(rStep, "Keep", "below");
        if (keep != "below" && keep != "above")
            throw std::invalid_argument(pipe_err(rStep, "Keep is below or above"));
        o.mKeepBelow = keep == "below";
        o.mCap = pipe_flag(rStep, "Cap", true);
        ClipResult cr = clip(mesh, o);
        for (const std::string& w : cr.mWarnings)
            rReport.mWarnings.push_back("clip: " + w);
        pipe_push_step(rReport, rStep,
                       {{"NumSplit", static_cast<double>(cr.mNumSplit)},
                        {"NumCapTriangles", static_cast<double>(cr.mNumCapTriangles)},
                        {"NumLoops", static_cast<double>(cr.mNumLoops)}});
        return std::move(cr.mMesh);
    }
    if (op == "ProfileSolid") {
        ProfileSolidOptions o;
        o.mFeatures = profile_features_from_text(pipe_text(rStep, "Features", ""));
        o.mProvider = pipe_text(rStep, "Provider", "");
        o.mDeflection = pipe_number(rStep, "Deflection", 0.0);
        const std::string scan_path = pipe_text(rStep, "Scan", "");
        Mesh scan;
        if (!scan_path.empty())
            scan = pipe_read_extra(scan_path);
        ProfileSolidResult r = profile_solid(mesh, pipe_text(rStep, "Step", ""), o,
                                             scan_path.empty() ? nullptr : &scan);
        for (const std::string& w : r.mWarnings)
            rReport.mWarnings.push_back("profile_solid: " + w);
        pipe_push_step(rReport, rStep,
                       {{"Volume", r.mVolume},
                        {"NumFaces", static_cast<double>(r.mNumFaces)},
                        {"Valid", r.mValid ? 1.0 : 0.0}});
        return std::move(r.mMesh);
    }
    if (op == "ConstrainPrimitives") {
        ConstrainPrimitivesOptions o;
        o.mFaceTolerance = pipe_number(rStep, "FaceTolerance", 0.0);
        o.mAngleToleranceDeg = pipe_number(rStep, "AngleTolerance", -1.0);
        o.mDistanceTolerance = pipe_number(rStep, "DistanceTolerance", -1.0);
        o.mMinFraction = pipe_number(rStep, "MinFraction", -1.0);
        // "A:B:REL" texts separated by commas.
        const auto relations = [&](const std::string& rText, const char* pKey) {
            std::vector<PrimitiveRelation> out;
            const std::string& text = rText;
            std::size_t at = 0;
            while (at < text.size()) {
                std::size_t end = text.find(',', at);
                if (end == std::string::npos)
                    end = text.size();
                const std::string item = text.substr(at, end - at);
                const std::size_t i = item.find(':');
                const std::size_t j = i == std::string::npos ? i : item.find(':', i + 1);
                if (j == std::string::npos)
                    throw std::invalid_argument(
                        pipe_err(rStep, std::string(pKey) + " is A:B:RELATION, comma-separated"));
                out.push_back({std::stoll(item.substr(0, i)),
                               std::stoll(item.substr(i + 1, j - i - 1)),
                               primitive_relation_from_name(item.substr(j + 1))});
                at = end + 1;
            }
            return out;
        };
        o.mForce = relations(pipe_text(rStep, "Force", ""), "Force");
        o.mForbid = relations(pipe_text(rStep, "Forbid", ""), "Forbid");
        ConstrainPrimitivesResult r = constrain_primitives(mesh, o);
        pipe_push_step(rReport, rStep,
                       {{"NumConstrained", static_cast<double>(r.mNumConstrained)},
                        {"NumGroups", static_cast<double>(r.mNumGroups)},
                        {"NumRelations", static_cast<double>(r.mRelations.size())},
                        {"NumUnmet", static_cast<double>(r.mUnmet.size())}});
        return std::move(r.mMesh);
    }
    if (op == "FaceSupport") {
        const std::string scan_path = pipe_text(rStep, "Scan", "");
        if (scan_path.empty())
            throw std::invalid_argument(pipe_err(rStep, "needs Scan, the scan's path"));
        FaceSupportOptions o;
        o.mTolerance = pipe_number(rStep, "Tolerance", 0.0);
        o.mMeasuredShare = pipe_number(rStep, "MeasuredShare", 0.9);
        o.mInferredShare = pipe_number(rStep, "InferredShare", 0.1);
        o.mHoleData = pipe_text(rStep, "HoleData", "repair:hole");
        FaceSupportResult r = face_support(mesh, pipe_read_extra(scan_path), o);
        pipe_push_step(rReport, rStep,
                       {{"NumMeasured", static_cast<double>(r.mNumMeasured)},
                        {"NumPartial", static_cast<double>(r.mNumPartial)},
                        {"NumInferred", static_cast<double>(r.mNumInferred)},
                        {"ShareWithin", r.mShareWithin}});
        return std::move(r.mMesh);
    }
    if (op == "RecognizeHoles") {
        RecognizeHolesOptions o;
        o.mTolerance = pipe_number(rStep, "Tolerance", 0.0);
        o.mAngleToleranceDeg = pipe_number(rStep, "AngleTolerance", 1.0);
        o.mUnits = pipe_text(rStep, "Units", "");
        const std::string solid_path = pipe_text(rStep, "Solid", "");
        RecognizeHolesResult r = solid_path.empty()
                                     ? recognize_holes(mesh, o)
                                     : recognize_holes(mesh, pipe_read_extra(solid_path), o);
        pipe_push_step(rReport, rStep,
                       {{"NumHoles", static_cast<double>(r.mHoles.size())},
                        {"NumClassified", static_cast<double>(r.mNumClassified)},
                        {"NumPatterns", static_cast<double>(r.mPatterns.size())},
                        {"NumBosses", static_cast<double>(r.mNumBosses)}});
        return std::move(r.mMesh);
    }
    if (op == "FitCadIterate") {
        FitCadIterateOptions o;
        o.mPartClass = fit_cad_part_class_from_name(pipe_text(rStep, "PartClass", "any"));
        o.mTargetWithin = pipe_number(rStep, "TargetWithin", 0.0);
        o.mTargetExplained = pipe_number(rStep, "TargetExplained", 0.0);
        o.mSegmentTolerance = pipe_number(rStep, "SegmentTolerance", 0.0);
        o.mFitTolerance = pipe_number(rStep, "FitTolerance", 0.0);
        o.mMaxRounds = static_cast<std::int64_t>(pipe_number(rStep, "MaxRounds", 4));
        o.mWorstFaces = static_cast<std::int64_t>(pipe_number(rStep, "WorstFaces", 3));
        o.mRefineFactor = pipe_number(rStep, "RefineFactor", 0.25);
        const std::string backend = pipe_text(rStep, "Backend", "auto");
        if (backend == "native")
            o.mFitCad.mBackend = FitCadBackend::Native;
        else if (backend == "occt")
            o.mFitCad.mBackend = FitCadBackend::Occt;
        else if (backend != "auto")
            throw std::invalid_argument(pipe_err(rStep, "Backend is auto, occt or native"));
        FitCadIterateResult r = fit_cad_iterate(mesh, pipe_text(rStep, "Step", ""), o);
        pipe_push_step(
            rReport, rStep,
            {{"NumRounds", static_cast<double>(r.mRounds.size())},
             {"BestRound", static_cast<double>(r.mBestRound)},
             {"TargetMet", r.mTargetMet ? 1.0 : 0.0},
             {"ShareWithin", r.mRounds[static_cast<std::size_t>(r.mBestRound)].mShareWithin}});
        return std::move(r.mSupport.mMesh);
    }
    if (op == "OffsetSurface" || op == "Thicken" || op == "Hollow") {
        const char* amount = op == "OffsetSurface" ? "Distance"
                             : op == "Thicken"     ? "Thickness"
                                                   : "Wall";
        if (!pipe_find(rStep, amount))
            throw std::invalid_argument(pipe_err(rStep, std::string("needs ") + amount));
        const double value = pipe_number(rStep, amount, 0.0);
        const int smooth = static_cast<int>(pipe_number(rStep, "SmoothIterations", 0.0));
        OffsetSurfaceResult r;
        if (op == "OffsetSurface") {
            r = offset_surface(mesh, {value, smooth});
        } else if (op == "Thicken") {
            ThickenOptions o;
            o.mThickness = value;
            o.mSide = thicken_side_from_name(pipe_text(rStep, "Side", "inward"));
            o.mSmoothIterations = smooth;
            r = thicken(mesh, o);
        } else {
            r = hollow(mesh, value, smooth);
        }
        for (const std::string& w : r.mWarnings)
            rReport.mWarnings.push_back(w);
        pipe_push_step(rReport, rStep,
                       {{"MaxMove", r.mMaxMove},
                        {"NumFolded", static_cast<double>(r.mNumFolded)},
                        {"NumRimQuads", static_cast<double>(r.mNumRimQuads)}});
        return std::move(r.mMesh);
    }
    if (op == "Measure") {
        std::string spec = pipe_text(rStep, "Spec", "");
        const std::size_t first = spec.find_first_not_of(" \t\r\n");
        if (first == std::string::npos)
            throw std::invalid_argument("meshio++: pipeline: Measure needs a Spec");
        // Inline JSON starts with an opening brace (0x7B); anything else is a path.
        if (spec[first] != 0x7B) {
            auto in = detail::make_classic_ifstream(spec);
            if (!in)
                throw std::invalid_argument("meshio++: pipeline: Measure: cannot open '" + spec +
                                            "'");
            spec.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
        }
        MeasureResult mr = measure(mesh, spec);
        for (const std::string& w : mr.mWarnings)
            rReport.mWarnings.push_back("measure: " + w);
        if (pipe_flag(rStep, "Require", false) && mr.mNumFail > 0)
            throw std::runtime_error(
                "meshio++: pipeline: Measure failed: " + std::to_string(mr.mNumFail) +
                " dimension(s) or tolerance(s) outside their limits");
        pipe_push_step(rReport, rStep,
                       {{"NumElements", static_cast<double>(mr.mElements.size())},
                        {"NumDimensions", static_cast<double>(mr.mDimensions.size())},
                        {"NumTolerances", static_cast<double>(mr.mTolerances.size())},
                        {"NumFail", static_cast<double>(mr.mNumFail)}});
        return std::move(mr.mMesh);
    }
    if (op == "AlignDatums") {
        AlignDatumsResult ar =
            align_datums(mesh, pipe_text(rStep, "Primary", ""), pipe_text(rStep, "Secondary", ""),
                         pipe_text(rStep, "Origin", ""));
        pipe_push_step(rReport, rStep, {});
        return std::move(ar.mMesh);
    }
    if (op == "Silhouette") {
        SilhouetteOptions opts;
        if (pipe_find(rStep, "Normal"))
            pipe_vec3(rStep, "Normal", opts.mNormal.data());
        opts.mClearance = pipe_number(rStep, "Clearance", 0.0);
        opts.mRoundAngleDeg = pipe_number(rStep, "RoundAngle", 180.0);
        const double segs = pipe_number(rStep, "ArcSegments", 64.0);
        opts.mArcSegments = static_cast<std::int64_t>(segs);
        if (static_cast<double>(opts.mArcSegments) != segs)
            throw std::invalid_argument(pipe_err(rStep, "ArcSegments must be an integer"));
        opts.mExtrude = pipe_flag(rStep, "Extrude", false);
        opts.mRegion = pipe_text(rStep, "Region", "");
        opts.mMergeTolerance = pipe_number(rStep, "MergeTolerance", 1e-9);
        SilhouetteResult sr = silhouette(mesh, opts);
        for (const std::string& w : sr.mWarnings)
            rReport.mWarnings.push_back("silhouette: " + w);
        pipe_push_step(rReport, rStep,
                       {{"NumLoops", static_cast<double>(sr.mNumLoops)},
                        {"NumHoles", static_cast<double>(sr.mNumHoles)},
                        {"Area", sr.mArea},
                        {"Perimeter", sr.mPerimeter}});
        return std::move(sr.mMesh);
    }
    if (op == "FitCurves") {
        FitCurvesOptions opts;
        opts.mTolerance = pipe_number(rStep, "Tolerance", 0.0);
        opts.mSnapAngleDeg = pipe_number(rStep, "SnapAngle", 0.0);
        if (pipe_find(rStep, "Normal"))
            pipe_vec3(rStep, "Normal", opts.mNormal.data());
        const double pts = pipe_number(rStep, "MinArcPoints", 4.0);
        opts.mMinArcPoints = static_cast<std::int64_t>(pts);
        if (static_cast<double>(opts.mMinArcPoints) != pts)
            throw std::invalid_argument(pipe_err(rStep, "MinArcPoints must be an integer"));
        opts.mMinArcSweepDeg = pipe_number(rStep, "MinArcSweep", 5.0);
        FitCurvesResult fr = fit_curves(mesh, opts);
        for (const std::string& w : fr.mWarnings)
            rReport.mWarnings.push_back("fit_curves: " + w);
        pipe_push_step(rReport, rStep,
                       {{"NumLines", static_cast<double>(fr.mNumLines)},
                        {"NumArcs", static_cast<double>(fr.mNumArcs)},
                        {"NumCircles", static_cast<double>(fr.mNumCircles)},
                        {"MaxResidual", fr.mMaxResidual}});
        return std::move(fr.mMesh);
    }
    if (op == "Sections") {
        SectionsOptions opts;
        if (pipe_find(rStep, "Direction"))
            pipe_vec3(rStep, "Direction", opts.mDirection.data());
        opts.mOffsets = pipe_dvec(rStep, "Offsets");
        if (opts.mOffsets.empty())
            throw std::invalid_argument(pipe_err(rStep, "needs Offsets, the planes' distances"));
        opts.mMinLength = pipe_number(rStep, "MinLength", 0.0);
        opts.mRecordParentIds = pipe_flag(rStep, "RecordParentIds", false);
        Mesh out = sections(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"SectionCells", static_cast<double>(pipe_total_cells(out))}});
        if (pipe_total_cells(out) == 0)
            rReport.mWarnings.emplace_back("the sections are empty; no plane meets the surface");
        return out;
    }
    if (op == "Gradient") {
        // A pure data step: geometry is untouched, so the pipeline carries the
        // mesh straight through with one new array attached.
        GradientOptions opts;
        opts.mArrayName = pipe_text(rStep, "Array", "");
        opts.mOperator = gradient_operator_from_name(pipe_text(rStep, "Operator", "gradient"));
        opts.mMethod = gradient_method_from_name(pipe_text(rStep, "Method", "green-gauss"));
        opts.mLocation = data_location_from_name(pipe_text(rStep, "Location", "cell"));
        opts.mOutputName = pipe_text(rStep, "Output", "");
        const int gcomp = static_cast<int>(pipe_number(rStep, "Component", -1.0));
        if (gcomp >= 0)
            opts.mComponent = gcomp;
        opts.mOverwrite = true;
        GradientResult gr = gradient(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumSkipped", static_cast<double>(gr.mNumSkipped)},
                        {"NumFallback", static_cast<double>(gr.mNumFallback)}});
        if (gr.mNumSkipped > 0)
            rReport.mWarnings.push_back("gradient: " + std::to_string(gr.mNumSkipped) +
                                        " cell(s) could not be differentiated and are NaN");
        return std::move(gr.mMesh);
    }
    if (op == "Hessian") {
        // A pure data step: geometry is untouched, so the pipeline carries the
        // mesh straight through with one new (n,9) array attached.
        HessianOptions opts;
        opts.mArrayName = pipe_text(rStep, "Array", "");
        opts.mMethod = gradient_method_from_name(pipe_text(rStep, "Method", "green-gauss"));
        opts.mLocation = data_location_from_name(pipe_text(rStep, "Location", "cell"));
        opts.mOutputName = pipe_text(rStep, "Output", "");
        opts.mOverwrite = true;
        HessianResult hr = hessian(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumSkipped", static_cast<double>(hr.mNumSkipped)},
                        {"NumFallback", static_cast<double>(hr.mNumFallback)}});
        if (hr.mNumSkipped > 0)
            rReport.mWarnings.push_back("hessian: " + std::to_string(hr.mNumSkipped) +
                                        " cell(s) could not be evaluated and are NaN");
        return std::move(hr.mMesh);
    }
    if (op == "Curvature") {
        // A pure data step: geometry is untouched, so the pipeline carries the
        // mesh straight through with the curvature arrays attached.
        CurvatureOptions opts;
        opts.mMean = pipe_flag(rStep, "Mean", true);
        opts.mGaussian = pipe_flag(rStep, "Gaussian", true);
        opts.mDualArea =
            curvature_dual_area_from_name(pipe_text(rStep, "DualArea", "mixed-voronoi"));
        opts.mIncludeBoundary = pipe_flag(rStep, "IncludeBoundary", false);
        opts.mRecordArea = pipe_flag(rStep, "RecordArea", false);
        opts.mRecordPrincipal = pipe_flag(rStep, "RecordPrincipal", false);
        opts.mRegion = pipe_text(rStep, "Region", "");
        CurvatureResult cr = compute_curvature(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumBoundary", static_cast<double>(cr.mNumBoundary)},
                        {"NumIsolated", static_cast<double>(cr.mNumIsolated)},
                        {"NumDegenerate", static_cast<double>(cr.mNumDegenerate)},
                        {"TotalAngleDefect", cr.mTotalAngleDefect}});
        // H's sign comes from the surface's own winding, so a mesh whose facets
        // disagree about which side is out yields sign-flipped patches with no
        // error raised. Say so rather than letting it pass silently.
        if (cr.mQuality.mInconsistentPairs > 0)
            rReport.mWarnings.push_back(
                "curvature: " + std::to_string(cr.mQuality.mInconsistentPairs) +
                " edge pair(s) wind the same way, so the sign of 'curvature:mean' is not "
                "trustworthy");
        return std::move(cr.mMesh);
    }
    if (op == "FeatureEdges") {
        FeatureEdgeOptions opts;
        opts.mFeatureAngleDeg = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mFeature = pipe_flag(rStep, "Feature", true);
        opts.mBoundary = pipe_flag(rStep, "Boundary", true);
        opts.mNonManifold = pipe_flag(rStep, "NonManifold", true);
        opts.mInconsistent = pipe_flag(rStep, "Inconsistent", true);
        opts.mRegion = pipe_text(rStep, "Region", "");
        FeatureEdgeResult fr = feature_edges(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumFeature", static_cast<double>(fr.mNumFeature)},
                        {"NumBoundary", static_cast<double>(fr.mNumBoundary)},
                        {"NumNonManifold", static_cast<double>(fr.mNumNonManifold)},
                        {"NumInconsistent", static_cast<double>(fr.mNumInconsistent)}});
        return std::move(fr.mMesh);
    }
    if (op == "Segment") {
        // A data step: the cells are labelled and grouped, never moved.
        SegmentOptions opts;
        opts.mFeatureAngleDeg = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mNormalToleranceDeg = pipe_number(rStep, "NormalTolerance", 0.0);
        opts.mCurvatureTolerance = pipe_number(rStep, "CurvatureTolerance", 0.0);
        opts.mMinPatchCells = static_cast<std::int64_t>(pipe_number(rStep, "MinPatchCells", 1.0));
        opts.mRegion = pipe_text(rStep, "Region", "");
        opts.mPrefix = pipe_text(rStep, "Prefix", "patch");
        const std::string method = pipe_text(rStep, "Method", "angle");
        if (method == "primitive")
            opts.mMethod = SegmentMethod::Primitive;
        else if (method != "angle")
            throw std::invalid_argument(pipe_err(rStep, "'Method' must be 'angle' or 'primitive'"));
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-3);
        SegmentResult sr = segment(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumPatches", static_cast<double>(sr.mNumPatches)},
                        {"NumMerged", static_cast<double>(sr.mNumMerged)},
                        {"NumFeatureEdges", static_cast<double>(sr.mNumFeatureEdges)},
                        {"NumBoundaryEdges", static_cast<double>(sr.mNumBoundaryEdges)}});
        return std::move(sr.mMesh);
    }
    if (op == "Select") {
        // A data step: one named region is written, nothing moves.
        SelectOptions opts;
        opts.mName = pipe_text(rStep, "Name", "");
        opts.mKind = region_kind_from_name(pipe_text(rStep, "Kind", "cell"));
        opts.mTag = static_cast<std::int64_t>(pipe_number(rStep, "Tag", -1.0));
        opts.mMode = select_mode_from_name(pipe_text(rStep, "Mode", "all"));
        opts.mBoundaryOnly = pipe_flag(rStep, "BoundaryOnly", true);
        if (pipe_find(rStep, "Bbox") != nullptr) {
            const std::vector<double> b = pipe_dvec(rStep, "Bbox");
            if (b.size() != 6)
                throw std::invalid_argument(
                    pipe_err(rStep, "'Bbox' must be [xmin, ymin, zmin, xmax, ymax, zmax]"));
            opts.mBox = true;
            opts.mBoxLo = {b[0], b[1], b[2]};
            opts.mBoxHi = {b[3], b[4], b[5]};
        }
        if (pipe_find(rStep, "Point") != nullptr || pipe_find(rStep, "Normal") != nullptr) {
            opts.mPlane = true;
            pipe_vec3(rStep, "Point", opts.mPlanePoint.data());
            pipe_vec3(rStep, "Normal", opts.mPlaneNormal.data());
        }
        if (pipe_find(rStep, "Center") != nullptr || pipe_find(rStep, "Radius") != nullptr) {
            opts.mSphere = true;
            pipe_vec3(rStep, "Center", opts.mSphereCenter.data());
            opts.mSphereRadius = pipe_number(rStep, "Radius", 0.0);
        }
        if (pipe_find(rStep, "Where") != nullptr) {
            opts.mWhereArray = pipe_text(rStep, "Where", "");
            opts.mWhereOp = refine_compare_from_name(pipe_text(rStep, "Compare", "<"));
            opts.mWhereValue = pipe_number(rStep, "Value", 0.0);
        }
        if (pipe_find(rStep, "Quality") != nullptr) {
            opts.mQualityMetric = pipe_text(rStep, "Quality", "");
            opts.mQualityOp = refine_compare_from_name(pipe_text(rStep, "QualityCompare", "<"));
            opts.mQualityValue = pipe_number(rStep, "QualityValue", 0.0);
        }
        opts.mComponent = static_cast<std::int64_t>(pipe_number(rStep, "Component", -1.0));
        if (pipe_find(rStep, "Seed") != nullptr) {
            opts.mSeed = true;
            pipe_vec3(rStep, "Seed", opts.mSeedPoint.data());
        }
        opts.mFeatureAngleDeg = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mNormalToleranceDeg = pipe_number(rStep, "NormalTolerance", 0.0);
        SelectResult sr = select_region(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumCandidates", static_cast<double>(sr.mNumCandidates)},
                        {"NumSelected", static_cast<double>(sr.mNumSelected)},
                        {"NumGrown", static_cast<double>(sr.mNumGrown)},
                        {"NumComponents", static_cast<double>(sr.mNumComponents)}});
        return std::move(sr.mMesh);
    }
    if (op == "FitPrimitives") {
        FitPrimitivesOptions opts;
        opts.mPatchData = pipe_text(rStep, "PatchData", "segment:patch");
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-3);
        opts.mRelative = pipe_flag(rStep, "Relative", true);
        opts.mMinInlierFraction = pipe_number(rStep, "MinInlierFraction", 0.9);
        opts.mMaxIterations = static_cast<std::int64_t>(pipe_number(rStep, "MaxIterations", 50.0));
        if (!pipe_svec(rStep, "Types").empty())
            opts.mTypes = pipe_fit_types(rStep);
        opts.mRegion = pipe_text(rStep, "Region", "");
        const std::vector<double> seeds = pipe_dvec(rStep, "Seeds");
        if (seeds.size() % 3 != 0)
            throw std::invalid_argument(
                "meshio++: pipeline: FitPrimitives: Seeds holds x, y, z triples");
        for (std::size_t k = 0; k + 2 < seeds.size(); k += 3)
            opts.mSeeds.push_back({seeds[k], seeds[k + 1], seeds[k + 2]});
        opts.mFeatureAngleDeg = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mRimAngleDeg = pipe_number(rStep, "RimAngle", 15.0);
        opts.mOutputRegion = pipe_text(rStep, "OutputRegion", "fit:feature");
        {
            const std::string u = pipe_text(rStep, "UsedPoints", "auto");
            opts.mUsedPoints = u == "all"      ? FitUsedPoints::All
                               : u == "3sigma" ? FitUsedPoints::Sigma3
                               : u == "2sigma" ? FitUsedPoints::Sigma2
                               : u == "1sigma" ? FitUsedPoints::Sigma1
                                               : FitUsedPoints::Auto;
            if (u != "auto" && opts.mUsedPoints == FitUsedPoints::Auto)
                throw std::invalid_argument(
                    "meshio++: pipeline: FitPrimitives: UsedPoints must be auto, all, 3sigma, "
                    "2sigma or 1sigma");
        }
        opts.mCriterion = fit_criterion_from_name(pipe_text(rStep, "Criterion", "least_squares"));
        FitPrimitivesResult fr = fit_primitives(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumPatches", static_cast<double>(fr.mNumPatches)},
                        {"NumPlane", static_cast<double>(fr.mNumPlane)},
                        {"NumSphere", static_cast<double>(fr.mNumSphere)},
                        {"NumCylinder", static_cast<double>(fr.mNumCylinder)},
                        {"NumCone", static_cast<double>(fr.mNumCone)},
                        {"NumTorus", static_cast<double>(fr.mNumTorus)},
                        {"NumUnfitted", static_cast<double>(fr.mNumUnfitted)},
                        {"NumFeatureCells", static_cast<double>(fr.mNumFeatureCells)}});
        return std::move(fr.mMesh);
    }
    if (op == "FitCad") {
        // The fitted skin becomes a CAD solid, written to `Path` when given; the
        // mesh continues as the solid re-meshed.
        FitCadOptions opts;
        opts.mTolerance = pipe_number(rStep, "Tolerance", 0.0);
        opts.mExactEdges = pipe_flag(rStep, "ExactEdges", true);
        opts.mMeshDeflection = pipe_number(rStep, "MeshDeflection", 0.0);
        opts.mMaxDemotionRounds =
            static_cast<std::int64_t>(pipe_number(rStep, "MaxDemotionRounds", 8.0));
        if (pipe_find(rStep, "Types"))
            opts.mTypes = pipe_fit_types(rStep);
        opts.mFreeform = pipe_flag(rStep, "Freeform", true);
        opts.mFreeformDegree = static_cast<std::int32_t>(pipe_number(rStep, "FreeformDegree", 3.0));
        opts.mFreeformMaxControl =
            static_cast<std::int64_t>(pipe_number(rStep, "FreeformMaxControl", 64.0));
        opts.mFreeformSplit = pipe_flag(rStep, "FreeformSplit", true);
        opts.mFillets = pipe_flag(rStep, "Fillets", true);
        opts.mThreads = pipe_flag(rStep, "Threads", true);
        opts.mMergeFaces = pipe_flag(rStep, "MergeFaces", true);
        const std::string backend = pipe_text(rStep, "Backend", "auto");
        if (backend == "occt")
            opts.mBackend = FitCadBackend::Occt;
        else if (backend == "native")
            opts.mBackend = FitCadBackend::Native;
        else if (backend != "auto")
            throw std::invalid_argument(
                pipe_err(rStep, "'Backend' must be 'auto', 'occt' or 'native'"));
        opts.mRefineSegmentation = pipe_flag(rStep, "RefineSegmentation", false);
        opts.mRefine.mMaxIterations =
            static_cast<std::int64_t>(pipe_number(rStep, "MaxRefineIterations", 10.0));
        opts.mRefine.mEpsilon = pipe_number(rStep, "RefineEpsilon", 1e-3);
        opts.mRefine.mNormalWeight = pipe_number(rStep, "NormalWeight", 1.0);
        opts.mRefine.mAllowMerge = pipe_flag(rStep, "AllowMerge", true);
        opts.mRefine.mAllowSplit = pipe_flag(rStep, "AllowSplit", true);
        opts.mRefine.mRansacSeed = pipe_seed(rStep, "RansacSeed", kRefineDefaultSeed);
        opts.mRefine.mTolerance = pipe_number(rStep, "RefineTolerance", 1e-3);
        opts.mRefine.mRelative = pipe_flag(rStep, "RelativeTolerance", true);
        opts.mFreeformGeneral = pipe_flag(rStep, "FreeformGeneral", false);
        opts.mFreeformTolerance = pipe_number(rStep, "FreeformTolerance", 0.0);
        opts.mFreeformSmoothing = pipe_number(rStep, "FreeformSmoothing", 1e-12);
        opts.mMaxFreeformPoles =
            static_cast<std::int64_t>(pipe_number(rStep, "MaxFreeformPoles", 40.0));
        opts.mMaxFreeformIterations =
            static_cast<std::int64_t>(pipe_number(rStep, "MaxFreeformIterations", 30.0));
        opts.mMaxFreeformSplits =
            static_cast<std::int64_t>(pipe_number(rStep, "MaxFreeformSplits", 2.0));
        opts.mSewTolerance = pipe_number(rStep, "SewTolerance", 0.0);
        opts.mExtendSurfaces = pipe_flag(rStep, "ExtendSurfaces", false);
        opts.mSnapJunctions = pipe_flag(rStep, "SnapJunctions", false);
        opts.mFaceDeviation = pipe_flag(rStep, "FaceDeviation", false);
        // The freeform modes (v17.12.0): a keyword's position in its list.
        const auto keyword = [&](const char* pKey, const char* pDefault,
                                 std::initializer_list<const char*> Words) {
            const std::string v = pipe_text(rStep, pKey, pDefault);
            std::int32_t i = 0;
            for (const char* w : Words) {
                if (v == w)
                    return i;
                ++i;
            }
            throw std::invalid_argument(
                pipe_err(rStep, std::string("unknown '") + pKey + "' '" + v + "'"));
        };
        opts.mFreeformMode = static_cast<FitCadFreeformMode>(
            keyword("FreeformMode", "legacy", {"legacy", "adaptive", "network", "auto"}));
        opts.mFreeformParameterization = static_cast<FitCadParameterization>(keyword(
            "FreeformParameterization", "auto", {"auto", "projection", "lscm", "harmonic"}));
        opts.mExtraordinaryVertex = static_cast<FitCadExtraordinaryVertex>(
            keyword("ExtraordinaryVertex", "g1x", {"g0", "g1", "g1x", "g1xx"}));
        opts.mLocalRefine =
            static_cast<FitCadLocalRefine>(keyword("LocalRefine", "knots", {"knots", "thb"}));
        opts.mFreeformFitSchedule = static_cast<FitCadFreeformFitSchedule>(
            keyword("FreeformFitSchedule", "legacy", {"legacy", "continuation"}));
        opts.mFreeformObjective = static_cast<FitCadFreeformObjective>(
            keyword("FreeformObjective", "default", {"default", "pdm", "tdm", "sdm"}));
        opts.mFreeformG1ToleranceDeg = pipe_number(rStep, "FreeformG1ToleranceDeg", 1.0);
        opts.mFreeformMaxControlPoints =
            static_cast<std::int64_t>(pipe_number(rStep, "FreeformMaxControlPoints", 400.0));
        opts.mLayoutTargetPatchSize = pipe_number(rStep, "LayoutTargetPatchSize", 0.1);
        opts.mLayoutMaxValenceDeviation =
            static_cast<std::int64_t>(pipe_number(rStep, "LayoutMaxValenceDeviation", 2.0));
        opts.mResegmentRounds =
            static_cast<std::int64_t>(pipe_number(rStep, "ResegmentRounds", 2.0));
        opts.mLayoutSnapToFeatures = pipe_flag(rStep, "LayoutSnapToFeatures", true);
        opts.mValidateBySurfaceSampling = pipe_flag(rStep, "ValidateBySurfaceSampling", true);
        opts.mConstrainPrimitives = pipe_flag(rStep, "ConstrainPrimitives", false);
        opts.mValidationReport = pipe_flag(rStep, "ValidationReport", false);
        opts.mValidationAcceptance = pipe_flag(rStep, "ValidationAcceptance", false);
        opts.mKinematicSurfaces = pipe_flag(rStep, "KinematicSurfaces", false);
        opts.mFreeformG1Solve = static_cast<FitCadNetworkG1Solve>(
            keyword("FreeformG1Solve", "sweeps", {"sweeps", "coupled"}));
        FitCadResult cr = fit_cad(mesh, pipe_text(rStep, "Path", ""), opts);
        std::vector<std::pair<std::string, double>> counters = {
            {"Valid", cr.mValid ? 1.0 : 0.0},
            {"Native", cr.mBackend == FitCadBackend::Native ? 1.0 : 0.0},
            {"VolumeRatio", cr.mVolumeRatio},
            {"MaxDeviation", cr.mMaxDeviation},
            {"NumFaces", static_cast<double>(cr.mCounts.mNumFaces)},
            {"NumFacetedFaces", static_cast<double>(cr.mCounts.mNumFacetedFaces)},
            {"NumBspline", static_cast<double>(cr.mNumBspline)},
            {"NumSplitPatches", static_cast<double>(cr.mNumSplitPatches)},
            {"NumFillet", static_cast<double>(cr.mNumFillet)},
            {"NumHelical", static_cast<double>(cr.mNumHelical)},
            {"NumVariableFillet", static_cast<double>(cr.mNumVariableFillet)},
            {"NumBlend", static_cast<double>(cr.mNumBlend)},
            {"NumRoundedThread", static_cast<double>(cr.mNumRoundedThread)},
            {"NumVertexBlend", static_cast<double>(cr.mNumVertexBlend)},
            {"NumChamfer", static_cast<double>(cr.mNumChamfer)},
            {"NumConicBlend", static_cast<double>(cr.mNumConicBlend)},
            {"NumTaperedThread", static_cast<double>(cr.mNumTaperedThread)},
            {"NumVariablePitchThread", static_cast<double>(cr.mNumVariablePitchThread)},
            {"NumDemoted", static_cast<double>(cr.mCounts.mNumDemoted)},
            {"Closed", cr.mClosed ? 1.0 : 0.0}};
        // Only a run that refined reports the refinement, so a report without
        // `RefineSegmentation` stays what it was before the option existed.
        if (cr.mRefined) {
            counters.emplace_back("Refined", 1.0);
            counters.emplace_back("NumRefineSplits", static_cast<double>(cr.mNumRefineSplits));
            counters.emplace_back("NumRefineMerges", static_cast<double>(cr.mNumRefineMerges));
            counters.emplace_back("ExplainedAreaFraction", cr.mExplainedAreaFraction);
            counters.emplace_back("RefinementKept", cr.mRefinementKept ? 1.0 : 0.0);
        }
        // Likewise each Phase 3 option reports only when it is set.
        if (opts.mFreeformGeneral) {
            counters.emplace_back("NumFreeformGeneral",
                                  static_cast<double>(cr.mNumFreeformGeneral));
            counters.emplace_back("NumFreeformRefinements",
                                  static_cast<double>(cr.mNumFreeformRefinements));
            counters.emplace_back("AvgFreeformPoles", cr.mAvgFreeformPoles);
        }
        if (opts.mExtendSurfaces)
            counters.emplace_back("NumExtendedEdges", static_cast<double>(cr.mNumExtendedEdges));
        if (opts.mSnapJunctions)
            counters.emplace_back("NumSnappedJunctions",
                                  static_cast<double>(cr.mNumSnappedJunctions));
        if (opts.mFaceDeviation) {
            counters.emplace_back("HausdorffMax", cr.mHausdorffMax);
            counters.emplace_back("HausdorffRms", cr.mHausdorffRms);
        }
        if (opts.mConstrainPrimitives) {
            counters.emplace_back("NumConstrainedPrimitives",
                                  static_cast<double>(cr.mNumConstrainedPrimitives));
            counters.emplace_back("NumConstraintGroups",
                                  static_cast<double>(cr.mNumConstraintGroups));
        }
        if (opts.mValidationReport) {
            counters.emplace_back("CadToMeshMax", cr.mCadToMeshMax);
            counters.emplace_back("CadToMeshP95", cr.mCadToMeshP95);
            counters.emplace_back("MeshToCadMax", cr.mMeshToCadMax);
            counters.emplace_back("MeshToCadP95", cr.mMeshToCadP95);
            counters.emplace_back("NormalDeviationMaxDeg", cr.mNormalDeviationMaxDeg);
            counters.emplace_back("StepRoundTripChecked", cr.mStepRoundTripChecked ? 1.0 : 0.0);
            counters.emplace_back("StepRoundTripValid", cr.mStepRoundTripValid ? 1.0 : 0.0);
        }
        if (opts.mKinematicSurfaces) {
            counters.emplace_back("NumExtrusion", static_cast<double>(cr.mNumExtrusion));
            counters.emplace_back("NumRevolution", static_cast<double>(cr.mNumRevolution));
            counters.emplace_back("NumKinematicHelical",
                                  static_cast<double>(cr.mNumKinematicHelical));
        }
        // The freeform modes (v17.12.0) report only outside the legacy mode.
        if (opts.mFreeformMode != FitCadFreeformMode::Legacy) {
            counters.emplace_back("BrepChecked", cr.mBrepChecked ? 1.0 : 0.0);
            counters.emplace_back("FacetAreaFraction", cr.mFacetAreaFraction);
            counters.emplace_back("NumFreeformAdaptive",
                                  static_cast<double>(cr.mNumFreeformAdaptive));
            counters.emplace_back("NumNetworkPatches", static_cast<double>(cr.mNumNetworkPatches));
            counters.emplace_back("NumNetworkEdges", static_cast<double>(cr.mNumNetworkEdges));
            counters.emplace_back("NumExtraordinaryVertices",
                                  static_cast<double>(cr.mNumExtraordinaryVertices));
            counters.emplace_back("NumResegmented", static_cast<double>(cr.mNumResegmented));
            counters.emplace_back("NumEscalations", static_cast<double>(cr.mNumEscalations));
            counters.emplace_back("MaxG1AngleDeg", cr.mMaxG1AngleDeg);
            counters.emplace_back("MaxG1AngleAwayDeg", cr.mMaxG1AngleAwayDeg);
            counters.emplace_back("MaxG1AngleAtEvDeg", cr.mMaxG1AngleAtEvDeg);
            counters.emplace_back("NumCoupledRegions", static_cast<double>(cr.mNumCoupledRegions));
        }
        pipe_push_step(rReport, rStep, std::move(counters));
        // The fitted solid is the model the rest of the run carries, when the
        // backend gave one (the native legacy mode gives none).
        if (pModel) {
            if (!cr.mBrep.mFaces.empty()) {
                pModel->mNurbs.reset();
                pModel->mBrep = std::move(cr.mBrep);
            } else {
                pModel->Drop("'FitCad' gave no B-rep (its native legacy freeform mode fits none)");
            }
        }
        return std::move(cr.mMesh);
    }
    if (op == "RefinePatches") {
        // A data step: the `segment:patch` labels are refined, the cells never move.
        RefinePatchesOptions opts;
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-3);
        opts.mRelative = pipe_flag(rStep, "Relative", true);
        opts.mNormalWeight = pipe_number(rStep, "NormalWeight", 1.0);
        opts.mEpsilon = pipe_number(rStep, "Epsilon", 1e-3);
        opts.mFeatureAngleDeg = pipe_number(rStep, "FeatureAngle", 30.0);
        opts.mMaxIterations = static_cast<std::int64_t>(pipe_number(rStep, "MaxIterations", 10.0));
        opts.mMinPatchCells = static_cast<std::int64_t>(pipe_number(rStep, "MinPatchCells", 3.0));
        opts.mRansacSeed = pipe_seed(rStep, "RansacSeed", kRefineDefaultSeed);
        if (pipe_find(rStep, "Types"))
            opts.mTypes = pipe_fit_types(rStep);
        opts.mAllowSplit = pipe_flag(rStep, "AllowSplit", true);
        opts.mAllowMerge = pipe_flag(rStep, "AllowMerge", true);
        opts.mPrefix = pipe_text(rStep, "Prefix", "patch");
        RefinePatchesResult rr = refine_patches(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumPatches", static_cast<double>(rr.mNumPatches)},
                        {"NumIterations", static_cast<double>(rr.mNumIterations)},
                        {"NumSplits", static_cast<double>(rr.mNumSplits)},
                        {"NumMerges", static_cast<double>(rr.mNumMerges)},
                        {"NumPrimitive", static_cast<double>(rr.mNumPrimitive)},
                        {"NumFreeform", static_cast<double>(rr.mNumFreeform)},
                        {"ExplainedAreaFraction", rr.mExplainedAreaFraction},
                        {"HausdorffMax", rr.mHausdorffMax},
                        {"Stop", pipe_refine_stop(rr.mStop)}});
        return std::move(rr.mMesh);
    }
    if (op == "Snapshot") {
        // A side output, not a transform: the mesh passes through untouched and
        // the frame is written to `Path` (.png, .txt, .ansi, .html or .cast).
        const std::string path = pipe_text(rStep, "Path", "");
        if (path.empty())
            throw std::invalid_argument(pipe_err(rStep, "'Path' is required"));
        const RenderOptions render_options = pipe_snap_render_options(rStep);
        SnapshotOptions snapshot_options;
        snapshot_options.mPngCompress = static_cast<int>(pipe_number(rStep, "PngCompress", 0.0));
        write_snapshot(path, mesh, render_options, pipe_snap_text_options(rStep), snapshot_options);
        pipe_push_step(rReport, rStep,
                       {{"Width", static_cast<double>(render_options.mWidth)},
                        {"Height", static_cast<double>(render_options.mHeight)}});
        return std::move(mesh);
    }
    if (op == "QualityGate") {
        // A gate, not a transform: the mesh passes through untouched, and a
        // failed check stops the pipeline with the summary as the error.
        QualityGateOptions opts;
        for (const std::string& spec : pipe_svec(rStep, "Require")) {
            std::vector<QualityThreshold> t = parse_quality_thresholds(spec);
            opts.mThresholds.insert(opts.mThresholds.end(), t.begin(), t.end());
        }
        opts.mMaxInverted = static_cast<std::int64_t>(pipe_number(rStep, "MaxInverted", 0.0));
        opts.mMaxDegenerate = static_cast<std::int64_t>(pipe_number(rStep, "MaxDegenerate", 0.0));
        const QualityGateResult qr = check_quality(mesh, opts);
        std::int64_t failed = 0;
        for (const QualityCheck& c : qr.mChecks)
            failed += c.mPassed ? 0 : 1;
        if (!qr.mPassed)
            throw std::runtime_error("meshio++: pipeline: QualityGate failed\n" +
                                     quality_gate_summary(qr));
        pipe_push_step(rReport, rStep,
                       {{"NumChecks", static_cast<double>(qr.mChecks.size())},
                        {"NumFailed", static_cast<double>(failed)}});
        return std::move(mesh);
    }
    if (op == "CheckConformity") {
        // A gate by default: a mesh that is not conforming stops the pipeline;
        // with Require false it only reports. AttachFlags writes
        // conformity:hanging onto the mesh that flows on.
        ConformityOptions opts;
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-9);
        opts.mAttachFlags = pipe_flag(rStep, "AttachFlags", false);
        ConformityResult cr = check_conformity(mesh, opts);
        if (pipe_flag(rStep, "Require", true) && !cr.mConforming)
            throw std::runtime_error(
                "meshio++: pipeline: CheckConformity failed: " +
                std::to_string(cr.mNumHangingNodes) + " hanging node(s), " +
                std::to_string(cr.mNumTJunctions) + " T-junction(s), " +
                std::to_string(cr.mNumPartialOverlaps) + " partial overlap(s), " +
                std::to_string(cr.mNumUnweldedFacets) + " unwelded facet pair(s)");
        pipe_push_step(rReport, rStep,
                       {{"NumHangingNodes", static_cast<double>(cr.mNumHangingNodes)},
                        {"NumTJunctions", static_cast<double>(cr.mNumTJunctions)},
                        {"NumPartialOverlaps", static_cast<double>(cr.mNumPartialOverlaps)},
                        {"NumUnweldedFacets", static_cast<double>(cr.mNumUnweldedFacets)}});
        if (opts.mAttachFlags)
            return std::move(cr.mMesh);
        return std::move(mesh);
    }
    if (op == "Diagnose") {
        // A gate by default: a mesh that is not clean (or whose counts named in FailOn
        // are not all zero) stops the pipeline with the summary as the error; with
        // Require false it only reports. The mesh flows on unchanged.
        DiagnoseOptions opts;
        opts.mTolerance = pipe_number(rStep, "Tolerance", 1e-9);
        opts.mRelative = pipe_flag(rStep, "Relative", true);
        opts.mCheckIntersections = pipe_flag(rStep, "CheckIntersections", true);
        opts.mNeedleRatio = pipe_number(rStep, "NeedleRatio", 0.01);
        opts.mCapAngle = pipe_number(rStep, "CapAngle", 177.0);
        opts.mQuality = false;
        opts.mMaxListed = 0;
        const DiagnoseReport dr = diagnose(mesh, opts);
        const std::vector<std::string> failed = diagnose_failures(dr, pipe_svec(rStep, "FailOn"));
        if (pipe_flag(rStep, "Require", true) && !failed.empty())
            throw std::runtime_error("meshio++: pipeline: Diagnose failed\n" +
                                     diagnose_summary(dr));
        pipe_push_step(rReport, rStep,
                       {{"Verdict", static_cast<double>(dr.mVerdict)},
                        {"NumFailed", static_cast<double>(failed.size())}});
        return std::move(mesh);
    }
    if (op == "CheckTetrahedra") {
        // A gate by default: a mesh with an inverted or degenerate tetrahedron or an overlap
        // stops the pipeline; with Require false it only reports. The mesh flows on unchanged.
        TetrahedraCheckOptions opts;
        opts.mZeroVolumeFactor = pipe_number(rStep, "ZeroVolumeFactor", 1e-6);
        const TetrahedraCheckResult tr = check_tetrahedra(mesh, opts);
        if (pipe_flag(rStep, "Require", true) && !tr.mValid)
            throw std::runtime_error(
                "meshio++: pipeline: CheckTetrahedra failed: " + std::to_string(tr.mNumInverted) +
                " inverted, " + std::to_string(tr.mNumDegenerate) + " degenerate and " +
                std::to_string(tr.mNumOverlaps) + " overlapping pair(s)");
        pipe_push_step(rReport, rStep,
                       {{"NumTetrahedra", static_cast<double>(tr.mNumTetrahedra)},
                        {"NumInverted", static_cast<double>(tr.mNumInverted)},
                        {"NumDegenerate", static_cast<double>(tr.mNumDegenerate)},
                        {"NumOverlaps", static_cast<double>(tr.mNumOverlaps)}});
        return std::move(mesh);
    }
    if (op == "FindIntersections") {
        // A gate by default, like CheckConformity: a surface that intersects
        // itself (or meets `Other`) stops the pipeline; with Require false it
        // only reports. AttachFlags writes intersections:count onto the mesh.
        FindIntersectionsOptions opts;
        opts.mRegion = pipe_text(rStep, "Region", "");
        opts.mRegionB = pipe_text(rStep, "RegionOther", "");
        opts.mAttachFlags = pipe_flag(rStep, "AttachFlags", false);
        opts.mSegments = false;
        const std::string other_path = pipe_text(rStep, "Other", "");
        FindIntersectionsResult fr =
            other_path.empty() ? find_intersections(mesh, opts)
                               : find_intersections(mesh, pipe_read_extra(other_path), opts);
        if (pipe_flag(rStep, "Require", true) && !fr.mClean)
            throw std::runtime_error("meshio++: pipeline: FindIntersections failed: " +
                                     std::to_string(fr.mNumPairs) + " intersecting cell pair(s)");
        pipe_push_step(rReport, rStep,
                       {{"NumPairs", static_cast<double>(fr.mNumPairs)},
                        {"NumTrianglePairs", static_cast<double>(fr.mNumTrianglePairs)},
                        {"NumCoplanar", static_cast<double>(fr.mNumCoplanar)}});
        if (opts.mAttachFlags)
            return std::move(fr.mMesh);
        return std::move(mesh);
    }
    if (op == "Thickness") {
        // thickness:distance and thickness:hit_cell flow on; with Min, a cell
        // below it stops the pipeline unless Require is false.
        ThicknessOptions opts;
        const std::string dir = pipe_text(rStep, "Direction", "auto");
        if (dir == "inward")
            opts.mDirection = ThicknessDirection::Inward;
        else if (dir == "outward")
            opts.mDirection = ThicknessDirection::Outward;
        else if (dir != "auto")
            throw std::invalid_argument(
                "meshio++: pipeline: Thickness: Direction must be auto, inward or outward");
        opts.mMaxDistance = pipe_number(rStep, "MaxDistance", 0.0);
        opts.mThreshold = pipe_number(rStep, "Min", 0.0);
        opts.mRegion = pipe_text(rStep, "Region", "");
        opts.mRegionTarget = pipe_text(rStep, "RegionOther", "");
        opts.mMethod = thickness_method_from_name(pipe_text(rStep, "Method", "ray"));
        opts.mConeAngleDeg = pipe_number(rStep, "ConeAngle", 15.0);
        const double rays = pipe_number(rStep, "ConeRays", 16.0);
        opts.mConeRays = static_cast<std::int64_t>(rays);
        if (static_cast<double>(opts.mConeRays) != rays)
            throw std::invalid_argument(pipe_err(rStep, "ConeRays must be an integer"));
        opts.mTwoSided = pipe_flag(rStep, "TwoSided", false);
        opts.mMaxNormalDeviationDeg = pipe_number(rStep, "MaxNormalDeviation", 90.0);
        const std::string other_path = pipe_text(rStep, "Other", "");
        ThicknessResult tr = other_path.empty()
                                 ? thickness(mesh, opts)
                                 : thickness(mesh, pipe_read_extra(other_path), opts);
        if (opts.mThreshold > 0.0 && pipe_flag(rStep, "Require", true) && tr.mNumBelow > 0)
            throw std::runtime_error("meshio++: pipeline: Thickness failed: " +
                                     std::to_string(tr.mNumBelow) + " cell(s) below Min");
        pipe_push_step(rReport, rStep,
                       {{"NumHit", static_cast<double>(tr.mNumHit)},
                        {"NumMissed", static_cast<double>(tr.mNumMissed)},
                        {"NumBelow", static_cast<double>(tr.mNumBelow)},
                        {"Min", tr.mMin},
                        {"Max", tr.mMax},
                        {"Mean", tr.mMean},
                        {"P2", tr.mP2},
                        {"P95", tr.mP95}});
        return std::move(tr.mMesh);
    }
    if (op == "Deviation") {
        // deviation:distance flows on; with Tolerance and MinShare, a share
        // within tolerance below MinShare stops the pipeline unless Require
        // is false.
        DeviationOptions opts;
        opts.mTolerance = pipe_number(rStep, "Tolerance", 0.0);
        opts.mBins = static_cast<std::int64_t>(pipe_number(rStep, "Bins", 20.0));
        opts.mMaxNormalAngleDeg = pipe_number(rStep, "MaxNormalAngle", 90.0);
        opts.mReferenceRegion = pipe_text(rStep, "ReferenceRegion", "");
        opts.mRegister = pipe_flag(rStep, "Register", false);
        const std::string ref_path = pipe_text(rStep, "Reference", "");
        const std::string element = pipe_text(rStep, "Element", "");
        if (ref_path.empty() && element.empty())
            throw std::invalid_argument("meshio++: pipeline: Deviation needs a Reference");
        // An element of the Reference's table, or of the mesh's own (roadmap 7.4.2).
        const Mesh ref = ref_path.empty() ? Mesh() : pipe_read_extra(ref_path);
        const double patch = pipe_number(rStep, "Patch", -1.0);
        DeviationResult dr;
        if (!element.empty()) {
            const auto [type, params] =
                measure_element_primitive(measure_element(ref_path.empty() ? mesh : ref, element));
            dr = deviation_to_primitive(mesh, type, params, opts);
        } else if (patch >= 0.0) {
            if (!ref.HasFieldData("fit:patch_params") || !ref.HasFieldData("fit:patch_id"))
                throw std::invalid_argument(
                    "meshio++: pipeline: Deviation: the Reference carries no fit:patch_params");
            const NDArray& ids = ref.FieldData("fit:patch_id");
            std::size_t row = ids.Size();
            for (std::size_t r = 0; r < ids.Size(); ++r)
                if (detail::read_int(ids, r) == static_cast<std::int64_t>(patch))
                    row = r;
            if (row == ids.Size())
                throw std::invalid_argument("meshio++: pipeline: Deviation: no fitted patch " +
                                            std::to_string(static_cast<std::int64_t>(patch)));
            std::array<double, 10> params{};
            for (std::size_t k = 0; k < 10; ++k)
                params[k] = detail::read_double(ref.FieldData("fit:patch_params"), row * 10 + k);
            dr = deviation_to_primitive(
                mesh, detail::read_int(ref.FieldData("fit:patch_type"), row), params, opts);
        } else {
            dr = deviation(mesh, ref, opts);
        }
        const double min_share = pipe_number(rStep, "MinShare", 0.0);
        if (opts.mTolerance > 0.0 && min_share > 0.0 && pipe_flag(rStep, "Require", true) &&
            !(dr.mShareWithin >= min_share))
            throw std::runtime_error(
                "meshio++: pipeline: Deviation failed: the share within Tolerance is below "
                "MinShare");
        std::vector<std::pair<std::string, double>> counters{
            {"NumMeasured", static_cast<double>(dr.mNumMeasured)},
            {"Min", dr.mMin},
            {"Max", dr.mMax},
            {"Mean", dr.mMean},
            {"Rms", dr.mRms},
            {"Sigma", dr.mSigma},
            {"ShareWithin", dr.mShareWithin}};
        if (dr.mRegistered)
            counters.emplace_back("RegistrationRms", dr.mRegistrationRms);
        pipe_push_step(rReport, rStep, std::move(counters));
        return std::move(dr.mMesh);
    }
    if (op == "DeviationRegions") {
        DeviationRegionsOptions opts;
        opts.mTolerance = pipe_number(rStep, "Tolerance", 0.0);
        opts.mField = pipe_text(rStep, "Field", kDeviationDistanceName);
        opts.mPrefix = pipe_text(rStep, "Prefix", "deviation:");
        opts.mMinArea = pipe_number(rStep, "MinArea", 0.0);
        DeviationRegionsResult rr = deviation_regions(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumExcess", static_cast<double>(rr.mNumExcess)},
                        {"NumMissing", static_cast<double>(rr.mNumMissing)},
                        {"NumDropped", static_cast<double>(rr.mNumDropped)}});
        return std::move(rr.mMesh);
    }
    if (op == "Exaggerate") {
        ExaggerateOptions opts;
        opts.mField = pipe_text(rStep, "Field", kDeviationDistanceName);
        opts.mScale = pipe_number(rStep, "Scale", 10.0);
        opts.mClamp = pipe_number(rStep, "Clamp", 0.0);
        opts.mSmoothFraction = pipe_number(rStep, "SmoothFraction", 0.01);
        ExaggerateResult er = exaggerate(mesh, opts);
        pipe_push_step(rReport, rStep,
                       {{"NumMoved", static_cast<double>(er.mNumMoved)}, {"Clamp", er.mClamp}});
        return std::move(er.mMesh);
    }
    if (op == "Colorize") {
        ColorizeOptions opts;
        opts.mField = pipe_text(rStep, "Field", "");
        opts.mCmap = pipe_text(rStep, "Cmap", "viridis");
        opts.mVMin = pipe_number(rStep, "VMin", 0.0);
        opts.mVMax = pipe_number(rStep, "VMax", 0.0);
        opts.mSymmetric = pipe_flag(rStep, "Symmetric", false);
        opts.mSteps = static_cast<std::int64_t>(pipe_number(rStep, "Steps", 0.0));
        opts.mNanColor = pipe_text(rStep, "NanColor", "#808080");
        opts.mComponent = static_cast<std::int64_t>(pipe_number(rStep, "Component", -1.0));
        ColorizeResult cr = colorize(mesh, opts);
        pipe_push_step(rReport, rStep, {{"VMin", cr.mVMin}, {"VMax", cr.mVMax}});
        return std::move(cr.mMesh);
    }
    if (op == "BakeTexture") {
        BakeTextureOptions opts;
        opts.mArray = pipe_text(rStep, "Array", "");
        opts.mWidth = static_cast<std::int64_t>(pipe_number(rStep, "Width", 512.0));
        opts.mHeight = static_cast<std::int64_t>(pipe_number(rStep, "Height", 512.0));
        opts.mCmap = pipe_text(rStep, "Cmap", "viridis");
        if (pipe_find(rStep, "VMin"))
            opts.mVMin = pipe_number(rStep, "VMin", 0.0);
        if (pipe_find(rStep, "VMax"))
            opts.mVMax = pipe_number(rStep, "VMax", 0.0);
        opts.mComponent = static_cast<std::int64_t>(pipe_number(rStep, "Component", -1.0));
        BakeTextureResult br = bake_texture(mesh, opts);
        for (const std::string& w : br.mWarnings)
            rReport.mWarnings.push_back(w);
        pipe_push_step(rReport, rStep,
                       {{"VMin", br.mVMin},
                        {"VMax", br.mVMax},
                        {"CoveredPixels", static_cast<double>(br.mCoveredPixels)}});
        return std::move(br.mMesh);
    }

    return std::nullopt;
}

}  // namespace meshioplusplus::detail
