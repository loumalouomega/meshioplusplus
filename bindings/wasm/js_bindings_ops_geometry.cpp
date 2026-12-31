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

// The JS API's deformation, registration, point clouds, hulls and volume remeshers.
// System includes
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// External includes
#include <emscripten/bind.h>
#include <emscripten/val.h>

// Project includes
#include "meshioplusplus/operations/agglomerate.hpp"
#include "meshioplusplus/operations/tet_poly.hpp"
#include "meshioplusplus/operations/filter_points.hpp"
#include "meshioplusplus/operations/subsample_points.hpp"
#include "meshioplusplus/operations/coordinates.hpp"
#include "meshioplusplus/operations/hull.hpp"
#include "meshioplusplus/operations/point_normals.hpp"
#include "meshioplusplus/operations/reconstruct_surface.hpp"
#include "meshioplusplus/operations/remesh_quads.hpp"
#include "meshioplusplus/operations/cut.hpp"
#include "meshioplusplus/operations/auto_align.hpp"
#include "meshioplusplus/operations/registration.hpp"
#include "meshioplusplus/operations/deform.hpp"
#include "meshioplusplus/operations/deform_arap.hpp"
#include "meshioplusplus/operations/deform_cage.hpp"
#include "meshioplusplus/operations/evaluate_cells.hpp"
#include "meshioplusplus/operations/critical_points.hpp"
#include "meshioplusplus/operations/geodesic.hpp"
#include "meshioplusplus/operations/parameterize.hpp"
#include "meshioplusplus/operations/decimate.hpp"
#include "meshioplusplus/operations/decimate_volume.hpp"
#include "meshioplusplus/operations/refine.hpp"
#include "meshioplusplus/operations/split.hpp"
#include "meshioplusplus/operations/subdivide.hpp"
#include "meshioplusplus/operations/optimize_volume.hpp"
#include "meshioplusplus/operations/adapt_surface.hpp"
#include "meshioplusplus/operations/adapt_volume.hpp"
#include "js_bindings_internal.hpp"

namespace meshioplusplus_js {

val deform_ffd_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FfdOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("gridDims")) {
                val arr = rOptions["gridDims"];
                for (std::size_t k = 0; k < 3; ++k)
                    options.mGridDims[k] = static_cast<std::int64_t>(arr[js_num(k)].as<double>());
            }
            if (rOptions.hasOwnProperty("degrees")) {
                val arr = rOptions["degrees"];
                for (std::size_t k = 0; k < 3; ++k)
                    options.mDegrees[k] = static_cast<std::int64_t>(arr[js_num(k)].as<double>());
            }
            if (rOptions.hasOwnProperty("displacements")) {
                val arr = rOptions["displacements"];
                const std::size_t n = js_size(arr["length"]);
                options.mDisplacements.resize(n);
                for (std::size_t i = 0; i < n; ++i)
                    options.mDisplacements[i] = arr[js_num(i)].as<double>();
            }
            if (rOptions.hasOwnProperty("region"))
                options.mRegion = rOptions["region"].as<std::string>();
        }
        auto r = meshioplusplus::deform_ffd(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numInverted", static_cast<double>(r.mNumInverted));
        out.set("maxDisplacement", r.mMaxDisplacement);
        return out;
    });
}

val deform_rbf_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RbfOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("controlPoints")) {
                val arr = rOptions["controlPoints"];
                const std::size_t n = js_size(arr["length"]);
                options.mControlPoints.resize(n);
                for (std::size_t i = 0; i < n; ++i)
                    options.mControlPoints[i] = arr[js_num(i)].as<double>();
            }
            if (rOptions.hasOwnProperty("displacements")) {
                val arr = rOptions["displacements"];
                const std::size_t n = js_size(arr["length"]);
                options.mDisplacements.resize(n);
                for (std::size_t i = 0; i < n; ++i)
                    options.mDisplacements[i] = arr[js_num(i)].as<double>();
            }
            if (rOptions.hasOwnProperty("kernel"))
                options.mKernel =
                    meshioplusplus::rbf_kernel_from_name(rOptions["kernel"].as<std::string>());
            if (rOptions.hasOwnProperty("polynomial"))
                options.mPolynomial = rOptions["polynomial"].as<bool>();
            if (rOptions.hasOwnProperty("radius"))
                options.mRadius = rOptions["radius"].as<double>();
            if (rOptions.hasOwnProperty("regularization"))
                options.mRegularization = rOptions["regularization"].as<double>();
            if (rOptions.hasOwnProperty("region"))
                options.mRegion = rOptions["region"].as<std::string>();
        }
        auto r = meshioplusplus::deform_rbf(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numInverted", static_cast<double>(r.mNumInverted));
        out.set("maxDisplacement", r.mMaxDisplacement);
        return out;
    });
}

val change_basis_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ChangeBasisOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("target"))
                options.mTarget =
                    meshioplusplus::basis_target_from_name(rOptions["target"].as<std::string>());
            if (rOptions.hasOwnProperty("transformFields"))
                options.mTransformFields = rOptions["transformFields"].as<bool>();
        }
        auto r = meshioplusplus::change_basis(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numConverted", static_cast<double>(r.mNumConverted));
        return out;
    });
}

val critical_points_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::CriticalPointsOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("array"))
                options.mArray = rOptions["array"].as<std::string>();
            if (rOptions.hasOwnProperty("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("maxIterations"))
                options.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxIterations"].as<double>());
            if (rOptions.hasOwnProperty("mergeTolerance"))
                options.mMergeTolerance = rOptions["mergeTolerance"].as<double>();
            if (rOptions.hasOwnProperty("seedSubdivisions"))
                options.mSeedSubdivisions =
                    static_cast<std::int64_t>(rOptions["seedSubdivisions"].as<double>());
        }
        auto r = meshioplusplus::critical_points(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numMinima", static_cast<double>(r.mNumMinima));
        out.set("numMaxima", static_cast<double>(r.mNumMaxima));
        out.set("numSaddles", static_cast<double>(r.mNumSaddles));
        return out;
    });
}

/**
 * @brief Rigid registration by iterative closest points. @p rOptions is
 * `{method, maxIterations, tolerance, maxDistance, initial}`, every key
 * optional (`initial` 16 numbers, row-major). See operations/registration.hpp.
 */
val register_rigid_js(const val& rSource, const val& rTarget, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RegistrationOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("method"))
                options.mMethod = meshioplusplus::registration_method_from_name(
                    rOptions["method"].as<std::string>());
            if (rOptions.hasOwnProperty("maxIterations"))
                options.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxIterations"].as<double>());
            if (rOptions.hasOwnProperty("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("maxDistance"))
                options.mMaxDistance = rOptions["maxDistance"].as<double>();
            if (rOptions.hasOwnProperty("initial")) {
                if (rOptions["initial"].isString()) {
                    options.mInitialMode = meshioplusplus::registration_initial_from_name(
                        rOptions["initial"].as<std::string>());
                } else {
                    const std::vector<double> m =
                        emscripten::vecFromJSArray<double>(rOptions["initial"]);
                    if (m.size() != 16)
                        throw std::invalid_argument("registerRigid: initial takes 16 numbers");
                    std::copy(m.begin(), m.end(), options.mInitial.begin());
                }
            }
            if (rOptions.hasOwnProperty("symmetricCheck"))
                options.mSymmetricCheck = rOptions["symmetricCheck"].as<bool>();
            if (rOptions.hasOwnProperty("symmetricTolerance"))
                options.mSymmetricTolerance = rOptions["symmetricTolerance"].as<double>();
            if (rOptions.hasOwnProperty("sourceRegion"))
                options.mSourceRegion = rOptions["sourceRegion"].as<std::string>();
            if (rOptions.hasOwnProperty("targetRegion"))
                options.mTargetRegion = rOptions["targetRegion"].as<std::string>();
            if (rOptions.hasOwnProperty("adaptiveTrim"))
                options.mAdaptiveTrim = rOptions["adaptiveTrim"].as<double>();
        }
        const meshioplusplus::RegistrationResult r =
            meshioplusplus::register_rigid(val_to_mesh(rSource), val_to_mesh(rTarget), options);
        val matrix = val::array();
        for (std::size_t k = 0; k < 16; ++k)
            matrix.call<void>("push", r.mMatrix[k]);
        val out = val::object();
        out.set("matrix", matrix);
        out.set("initialRms", r.mInitialRms);
        out.set("rms", r.mRms);
        out.set("iterations", static_cast<double>(r.mIterations));
        out.set("numPairs", static_cast<double>(r.mNumPairs));
        out.set("converged", r.mConverged);
        out.set("numRejected", static_cast<double>(r.mNumRejected));
        out.set("candidateRms", float64_array_from(r.mCandidateRms.data(), r.mCandidateRms.size()));
        out.set("chosenCandidate", static_cast<double>(r.mChosenCandidate));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

val js_reg_matrix(const std::array<double, 16>& rM) {
    val matrix = val::array();
    for (std::size_t k = 0; k < 16; ++k)
        matrix.call<void>("push", rM[k]);
    return matrix;
}

namespace {

std::vector<std::array<double, 3>> js_reg_points(const val& rPts, const char* pWhat) {
    const std::vector<double> flat = emscripten::vecFromJSArray<double>(rPts);
    if (flat.size() % 3 != 0)
        throw std::invalid_argument(std::string("meshio++: registerLandmarks: ") + pWhat +
                                    " must be flat xyz triples");
    std::vector<std::array<double, 3>> out(flat.size() / 3);
    for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = {flat[3 * i], flat[3 * i + 1], flat[3 * i + 2]};
    return out;
}

}  // namespace

/**
 * @brief Landmark registration (roadmap 7.3.2): flat xyz arrays of picked
 * source and target points, optional `weights`. Returns
 * `{matrix, residuals, rms}`.
 */
val register_landmarks_js(const val& rSource, const val& rTarget, const val& rWeights) {
    return with_js_errors([&]() -> val {
        std::vector<double> w;
        if (!rWeights.isUndefined() && !rWeights.isNull())
            w = emscripten::vecFromJSArray<double>(rWeights);
        const meshioplusplus::LandmarkResult r = meshioplusplus::register_landmarks(
            js_reg_points(rSource, "source"), js_reg_points(rTarget, "target"), w);
        val out = val::object();
        out.set("matrix", js_reg_matrix(r.mMatrix));
        out.set("residuals", float64_array_from(r.mResiduals.data(), r.mResiduals.size()));
        out.set("rms", r.mRms);
        return out;
    });
}

/**
 * @brief The symmetry plane (roadmap 7.3.6). @p rOptions is
 * `{seedOrigin, seedNormal, tolerance, minShare, maxSamples, maxIterations}`.
 */
val find_symmetry_plane_js(const val& rMesh, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SymmetryPlaneOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the findSymmetryPlane options",
                                {"seedOrigin", "seedNormal", "tolerance", "minShare", "maxSamples",
                                 "maxIterations"});
            if (rOptions.hasOwnProperty("seedOrigin"))
                o.mSeedOrigin = prim_js_vec3(rOptions["seedOrigin"], {{0.0, 0.0, 0.0}}, false);
            if (rOptions.hasOwnProperty("seedNormal"))
                o.mSeedNormal = prim_js_vec3(rOptions["seedNormal"], {{0.0, 0.0, 0.0}}, false);
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("minShare"))
                o.mMinShare = rOptions["minShare"].as<double>();
            if (rOptions.hasOwnProperty("maxSamples"))
                o.mMaxSamples = static_cast<std::int64_t>(rOptions["maxSamples"].as<double>());
            if (rOptions.hasOwnProperty("maxIterations"))
                o.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxIterations"].as<double>());
        }
        const meshioplusplus::SymmetryPlaneResult r =
            meshioplusplus::find_symmetry_plane(val_to_mesh(rMesh), o);
        val out = val::object();
        val origin = val::array(), normal = val::array();
        for (std::size_t k = 0; k < 3; ++k) {
            origin.call<void>("push", r.mOrigin[k]);
            normal.call<void>("push", r.mNormal[k]);
        }
        out.set("origin", origin);
        out.set("normal", normal);
        out.set("rms", r.mRms);
        out.set("share", r.mShare);
        out.set("tolerance", r.mTolerance);
        out.set("candidateRms", float64_array_from(r.mCandidateRms.data(), r.mCandidateRms.size()));
        out.set("chosenCandidate", static_cast<double>(r.mChosenCandidate));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief Auto-align from the scan alone (roadmap 7.3.5). @p rOptions is
 * `{angleTolerance, subdivisions, region, rotateVectorData}`.
 */
val auto_align_js(const val& rMesh, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::AutoAlignOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the autoAlign options",
                                {"angleTolerance", "subdivisions", "region", "rotateVectorData"});
            if (rOptions.hasOwnProperty("angleTolerance"))
                o.mAngleToleranceDeg = rOptions["angleTolerance"].as<double>();
            if (rOptions.hasOwnProperty("subdivisions"))
                o.mSubdivisions = static_cast<std::int64_t>(rOptions["subdivisions"].as<double>());
            if (rOptions.hasOwnProperty("region"))
                o.mRegion = rOptions["region"].as<std::string>();
            if (rOptions.hasOwnProperty("rotateVectorData"))
                o.mRotateVectorData = rOptions["rotateVectorData"].as<bool>();
        }
        meshioplusplus::AutoAlignResult r = meshioplusplus::auto_align(val_to_mesh(rMesh), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("matrix", js_reg_matrix(r.mMatrix));
        out.set("mode", r.mMode);
        val pr = val::array(), se = val::array();
        for (std::size_t k = 0; k < 3; ++k) {
            pr.call<void>("push", r.mPrimary[k]);
            se.call<void>("push", r.mSecondary[k]);
        }
        out.set("primary", pr);
        out.set("secondary", se);
        out.set("share", r.mShare);
        out.set("faceShare", r.mFaceShare);
        out.set("axisShare", r.mAxisShare);
        out.set("openingArea", r.mOpeningArea);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief Normals of a point cloud by local plane fits. @p rOptions is
 * `{k, orientation, viewpoint, recordVariation}`, every key optional. See
 * operations/point_normals.hpp.
 */
val estimate_normals_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::PointNormalsOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("k"))
                options.mK = static_cast<std::int64_t>(rOptions["k"].as<double>());
            if (rOptions.hasOwnProperty("orientation"))
                options.mOrientation = meshioplusplus::normal_orientation_from_name(
                    rOptions["orientation"].as<std::string>());
            if (rOptions.hasOwnProperty("viewpoint")) {
                const std::vector<double> v =
                    emscripten::vecFromJSArray<double>(rOptions["viewpoint"]);
                if (v.size() != 3)
                    throw std::invalid_argument("estimateNormals: viewpoint takes three numbers");
                options.mViewpoint = {v[0], v[1], v[2]};
            }
            if (rOptions.hasOwnProperty("recordVariation"))
                options.mRecordVariation = rOptions["recordVariation"].as<bool>();
        }
        meshioplusplus::PointNormalsResult r =
            meshioplusplus::estimate_normals(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numDegenerate", static_cast<double>(r.mNumDegenerate));
        out.set("numComponents", static_cast<double>(r.mNumComponents));
        return out;
    });
}

/**
 * @brief Outlier removal and thinning of a point cloud. @p rOptions is
 * `{statisticalK, stdRatio, radius, minNeighbors, voxelSize, minDistance}`,
 * every key optional (a step is off at 0). Returns `{mesh, pointMap,
 * numRemoved, warnings}`: `pointMap` is an `Int32Array` of each output point's
 * 0-based input point. See operations/filter_points.hpp.
 */
val filter_points_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::PointFilterOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "filterPoints options",
                                {"statisticalK", "stdRatio", "radius", "minNeighbors", "voxelSize",
                                 "minDistance", "voxelMode"});
            if (rOptions.hasOwnProperty("statisticalK"))
                options.mStatisticalK =
                    static_cast<std::int64_t>(rOptions["statisticalK"].as<double>());
            if (rOptions.hasOwnProperty("stdRatio"))
                options.mStdRatio = rOptions["stdRatio"].as<double>();
            if (rOptions.hasOwnProperty("radius"))
                options.mRadius = rOptions["radius"].as<double>();
            if (rOptions.hasOwnProperty("minNeighbors"))
                options.mMinNeighbors =
                    static_cast<std::int64_t>(rOptions["minNeighbors"].as<double>());
            if (rOptions.hasOwnProperty("voxelSize"))
                options.mVoxelSize = rOptions["voxelSize"].as<double>();
            if (rOptions.hasOwnProperty("minDistance"))
                options.mMinDistance = rOptions["minDistance"].as<double>();
            if (rOptions.hasOwnProperty("voxelMode")) {
                const std::string vm = rOptions["voxelMode"].as<std::string>();
                if (vm == "nearest")
                    options.mVoxelMode = meshioplusplus::VoxelMode::Nearest;
                else if (vm == "average")
                    options.mVoxelMode = meshioplusplus::VoxelMode::Average;
                else
                    throw std::invalid_argument(
                        "meshio++: filterPoints: voxelMode must be 'nearest' or 'average'");
            }
        }
        meshioplusplus::PointFilterResult r =
            meshioplusplus::filter_points(val_to_mesh(rMeshObj), options);
        std::vector<std::int32_t> map(r.mPointMap.begin(), r.mPointMap.end());
        val removed = val::object();
        removed.set("statistical", static_cast<double>(r.mNumRemovedStatistical));
        removed.set("radius", static_cast<double>(r.mNumRemovedRadius));
        removed.set("voxel", static_cast<double>(r.mNumRemovedVoxel));
        removed.set("poisson", static_cast<double>(r.mNumRemovedPoisson));
        val warnings = val::array();
        for (std::size_t i = 0; i < r.mWarnings.size(); ++i)
            warnings.set(static_cast<unsigned>(i), r.mWarnings[i]);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("pointMap", int32_array_from(map.data(), map.size()));
        out.set("numRemoved", removed);
        out.set("warnings", warnings);
        return out;
    });
}

val subsample_points_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SubsamplePointsOptions options;
        if (rOptions.isUndefined() || rOptions.isNull())
            throw std::invalid_argument("meshio++: subsamplePoints: options with count required");
        check_settings_keys(
            rOptions, "subsamplePoints options",
            {"count", "method", "seed", "start", "bounds", "maxCells", "recordIds"});
        if (!rOptions.hasOwnProperty("count"))
            throw std::invalid_argument("meshio++: subsamplePoints: count is required");
        options.mCount = static_cast<std::int64_t>(rOptions["count"].as<double>());
        if (rOptions.hasOwnProperty("method")) {
            const std::string m = rOptions["method"].as<std::string>();
            if (m == "farthest")
                options.mMethod = meshioplusplus::SubsampleMethod::Farthest;
            else if (m == "grid")
                options.mMethod = meshioplusplus::SubsampleMethod::Grid;
            else if (m == "random")
                options.mMethod = meshioplusplus::SubsampleMethod::Random;
            else
                throw std::invalid_argument(
                    "meshio++: subsamplePoints: method must be 'farthest', 'grid' or 'random'");
        }
        if (rOptions.hasOwnProperty("seed"))
            options.mSeed = static_cast<std::int64_t>(rOptions["seed"].as<double>());
        if (rOptions.hasOwnProperty("start"))
            options.mStart = static_cast<std::int64_t>(rOptions["start"].as<double>());
        if (rOptions.hasOwnProperty("bounds") && !rOptions["bounds"].isNull() &&
            !rOptions["bounds"].isUndefined()) {
            const std::vector<double> b = js_flat_doubles(rOptions["bounds"]);
            if (b.size() != 6)
                throw std::invalid_argument("meshio++: subsamplePoints: bounds must have 6 values");
            options.mHasBounds = true;
            for (std::size_t k = 0; k < 6; ++k)
                options.mBounds[k] = b[k];
        }
        if (rOptions.hasOwnProperty("maxCells"))
            options.mMaxCells = static_cast<std::int64_t>(rOptions["maxCells"].as<double>());
        if (rOptions.hasOwnProperty("recordIds"))
            options.mRecordIds = rOptions["recordIds"].as<bool>();
        meshioplusplus::SubsamplePointsResult r =
            meshioplusplus::subsample_points(val_to_mesh(rMeshObj), options);
        std::vector<std::int32_t> map(r.mPointMap.begin(), r.mPointMap.end());
        val warnings = val::array();
        for (std::size_t i = 0; i < r.mWarnings.size(); ++i)
            warnings.set(static_cast<unsigned>(i), r.mWarnings[i]);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("pointMap", int32_array_from(map.data(), map.size()));
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief A triangle surface through an oriented point cloud. @p rOptions is
 * `{normals, k, cellSize, resolution, maxDistance, estimateNormals, normalsK,
 * maxCells, method, depth, pointWeight, samplesPerNode, radii}`, every key
 * optional. See operations/reconstruct_surface.hpp.
 */
val reconstruct_surface_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ReconstructSurfaceOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            const auto integer = [&](const char* pKey, std::int64_t& rOut) {
                if (rOptions.hasOwnProperty(pKey))
                    rOut = static_cast<std::int64_t>(rOptions[pKey].as<double>());
            };
            const auto number = [&](const char* pKey, double& rOut) {
                if (rOptions.hasOwnProperty(pKey))
                    rOut = rOptions[pKey].as<double>();
            };
            if (rOptions.hasOwnProperty("normals"))
                options.mNormalsName = rOptions["normals"].as<std::string>();
            integer("k", options.mK);
            number("cellSize", options.mCellSize);
            integer("resolution", options.mResolution);
            number("maxDistance", options.mMaxDistance);
            if (rOptions.hasOwnProperty("estimateNormals"))
                options.mEstimateNormals = rOptions["estimateNormals"].as<bool>();
            integer("normalsK", options.mNormalsK);
            integer("maxCells", options.mMaxCells);
            if (rOptions.hasOwnProperty("method"))
                options.mMethod = meshioplusplus::reconstruct_method_from_name(
                    rOptions["method"].as<std::string>());
            integer("depth", options.mDepth);
            number("pointWeight", options.mPointWeight);
            number("samplesPerNode", options.mSamplesPerNode);
            if (rOptions.hasOwnProperty("radii"))
                options.mRadii = js_flat_doubles(rOptions["radii"]);
        }
        meshioplusplus::ReconstructSurfaceResult r =
            meshioplusplus::reconstruct_surface(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numSamples", static_cast<double>(r.mNumSamples));
        out.set("spacing", r.mSpacing);
        out.set("cellSize", r.mCellSize);
        out.set("maxDistance", r.mMaxDistance);
        out.set("numLatticePoints", static_cast<double>(r.mNumLatticePoints));
        out.set("numUndefined", static_cast<double>(r.mNumUndefined));
        out.set("numTriangles", static_cast<double>(r.mNumTriangles));
        out.set("numComponents", static_cast<double>(r.mNumComponents));
        out.set("estimatedNormals", r.mEstimatedNormals);
        out.set("depth", static_cast<double>(r.mDepth));
        out.set("numLeaves", static_cast<double>(r.mNumLeaves));
        out.set("isoValue", r.mIsoValue);
        out.set("radii", float64_array_from(r.mRadii.data(), r.mRadii.size()));
        out.set("numUnused", static_cast<double>(r.mNumUnused));
        return out;
    });
}

/**
 * @brief Field-aligned quad remeshing (roadmap 7.7.3). @p rOptions is
 * `{targetFaces, backend, sharp, boundary, adaptive, dominant, seed, maxCells}`,
 * every key optional. The remeshers are installed programs run as separate
 * processes, which WebAssembly has none of: the call is refused naming them.
 * See operations/remesh_quads.hpp.
 */
val remesh_quads_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RemeshQuadsOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the remeshQuads options",
                                {"targetFaces", "backend", "sharp", "boundary", "adaptive",
                                 "dominant", "seed", "maxCells"});
            const auto flag = [&](const char* pKey, bool& rOut) {
                if (rOptions.hasOwnProperty(pKey))
                    rOut = rOptions[pKey].as<bool>();
            };
            if (rOptions.hasOwnProperty("targetFaces"))
                options.mTargetFaces =
                    static_cast<std::int64_t>(rOptions["targetFaces"].as<double>());
            if (rOptions.hasOwnProperty("backend"))
                options.mBackend = rOptions["backend"].as<std::string>();
            flag("sharp", options.mSharp);
            flag("boundary", options.mBoundary);
            flag("adaptive", options.mAdaptive);
            flag("dominant", options.mDominant);
            if (rOptions.hasOwnProperty("seed"))
                options.mSeed = static_cast<std::int32_t>(rOptions["seed"].as<double>());
            if (rOptions.hasOwnProperty("maxCells"))
                options.mMaxCells = static_cast<std::int64_t>(rOptions["maxCells"].as<double>());
        }
        meshioplusplus::RemeshQuadsResult r =
            meshioplusplus::remesh_quads(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numQuads", static_cast<double>(r.mNumQuads));
        out.set("numTriangles", static_cast<double>(r.mNumTriangles));
        out.set("numPoints", static_cast<double>(r.mNumPoints));
        out.set("minScaledJacobian", r.mMinScaledJacobian);
        out.set("meanScaledJacobian", r.mMeanScaledJacobian);
        out.set("hausdorffToSurface", r.mHausdorffToSurface);
        out.set("backend", r.mBackend);
        return out;
    });
}

/**
 * @brief The level-set cut options of cutLevelSet and cutQuadrature (doc/cut.md):
 * {levelSets, planes (flat, six per plane), selection, includeUncut, backend,
 * degree, triangulate, order, recordParentIds}.
 */
meshioplusplus::CutOptions cut_options_js(const val& rOptions, const char* pWhere) {
    meshioplusplus::CutOptions o;
    if (rOptions.isUndefined() || rOptions.isNull())
        return o;
    check_settings_keys(rOptions, pWhere,
                        {"levelSets", "planes", "selection", "includeUncut", "backend", "degree",
                         "triangulate", "order", "recordParentIds"});
    if (rOptions.hasOwnProperty("levelSets"))
        o.mLevelSets = emscripten::vecFromJSArray<std::string>(rOptions["levelSets"]);
    if (rOptions.hasOwnProperty("planes")) {
        const std::vector<double> flat = emscripten::vecFromJSArray<double>(rOptions["planes"]);
        if (flat.size() % 6 != 0)
            throw std::invalid_argument(
                "meshio++: cut: planes must hold six numbers per plane (origin, then normal)");
        for (std::size_t i = 0; i < flat.size(); i += 6) {
            meshioplusplus::CutPlane pl;
            pl.mOrigin = {flat[i], flat[i + 1], flat[i + 2]};
            pl.mNormal = {flat[i + 3], flat[i + 4], flat[i + 5]};
            o.mPlanes.push_back(pl);
        }
    }
    if (rOptions.hasOwnProperty("selection"))
        o.mSelection = rOptions["selection"].as<std::string>();
    if (rOptions.hasOwnProperty("includeUncut"))
        o.mIncludeUncut = rOptions["includeUncut"].as<bool>();
    if (rOptions.hasOwnProperty("backend"))
        o.mBackend = rOptions["backend"].as<std::string>();
    if (rOptions.hasOwnProperty("degree"))
        o.mDegree = static_cast<std::int32_t>(rOptions["degree"].as<double>());
    if (rOptions.hasOwnProperty("triangulate"))
        o.mTriangulate = rOptions["triangulate"].as<bool>();
    if (rOptions.hasOwnProperty("order"))
        o.mOrder = static_cast<std::int32_t>(rOptions["order"].as<double>());
    if (rOptions.hasOwnProperty("recordParentIds"))
        o.mRecordParentIds = rOptions["recordParentIds"].as<bool>();
    return o;
}

/**
 * @brief The part of a mesh that level sets select, through CutCells. Neither
 * WebAssembly artifact links CutCells yet, so this throws naming it there.
 * See operations/cut.hpp.
 */
val cut_level_set_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const meshioplusplus::CutOptions o = cut_options_js(rOptions, "the cutLevelSet options");
        meshioplusplus::CutLevelSetResult r =
            meshioplusplus::cut_level_set(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numCells", static_cast<double>(r.mNumCells));
        out.set("numCutCells", static_cast<double>(r.mNumCutCells));
        out.set("numUncutCells", static_cast<double>(r.mNumUncutCells));
        out.set("numPieces", static_cast<double>(r.mNumPieces));
        out.set("dimension", r.mDimension);
        out.set("measure", r.mMeasure);
        out.set("selection", r.mSelection);
        out.set("backend", r.mBackend);
        return out;
    });
}

/** @brief Quadrature rules on that part. See operations/cut.hpp. */
val cut_quadrature_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const meshioplusplus::CutOptions o = cut_options_js(rOptions, "the cutQuadrature options");
        meshioplusplus::CutQuadratureResult r =
            meshioplusplus::cut_quadrature(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numRules", static_cast<double>(r.mNumRules));
        out.set("numPoints", static_cast<double>(r.mNumPoints));
        out.set("sumWeights", r.mSumWeights);
        out.set("dimension", r.mDimension);
        out.set("selection", r.mSelection);
        out.set("backend", r.mBackend);
        return out;
    });
}

bool has_cutcells_js() {
    return meshioplusplus::cut_has_cutcells();
}

/**
 * @brief The convex hull of a mesh's points. @p rOptions is `{dimension}`
 * (optional: 2, 3, or 0 to decide). See operations/hull.hpp.
 */
val convex_hull_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ConvexHullOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull() && rOptions.hasOwnProperty("dimension"))
            options.mDimension = rOptions["dimension"].as<int>();
        meshioplusplus::ConvexHullResult r =
            meshioplusplus::convex_hull(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("dimension", r.mDimension);
        out.set("numVertices", static_cast<double>(r.mNumVertices));
        out.set("numFacets", static_cast<double>(r.mNumFacets));
        out.set("area", r.mArea);
        out.set("volume", r.mVolume);
        out.set("perimeter", r.mPerimeter);
        return out;
    });
}

/// The Delaunay triangulation of a mesh's points in the x, y plane.
val delaunay_2d_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::Delaunay2dOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the delaunay2d options",
                                {"maxSize", "minAngle", "alpha", "constraints", "maxPoints"});
            if (rOptions.hasOwnProperty("maxSize"))
                o.mMaxSize = rOptions["maxSize"].as<double>();
            if (rOptions.hasOwnProperty("minAngle"))
                o.mMinAngle = rOptions["minAngle"].as<double>();
            if (rOptions.hasOwnProperty("alpha"))
                o.mAlpha = rOptions["alpha"].as<double>();
            if (rOptions.hasOwnProperty("constraints"))
                o.mConstraints = rOptions["constraints"].as<bool>();
            if (rOptions.hasOwnProperty("maxPoints"))
                o.mMaxPoints = static_cast<std::int64_t>(rOptions["maxPoints"].as<double>());
        }
        meshioplusplus::Delaunay2dOptionsResult r =
            meshioplusplus::delaunay_2d(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numTriangles", static_cast<double>(r.mNumTriangles));
        out.set("numDuplicates", static_cast<double>(r.mNumDuplicates));
        out.set("numBoundary", static_cast<double>(r.mNumBoundary));
        out.set("numTrimmed", static_cast<double>(r.mNumTrimmed));
        out.set("numUnused", static_cast<double>(r.mNumUnused));
        out.set("numConstraintEdges", static_cast<double>(r.mNumConstraintEdges));
        out.set("numAdded", static_cast<double>(r.mNumAdded));
        out.set("numForced", static_cast<double>(r.mNumForced));
        out.set("numUnresolved", static_cast<double>(r.mNumUnresolved));
        out.set("leastAngle", r.mLeastAngle);
        out.set("longestEdge", r.mLongestEdge);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/** @brief Delaunay tetrahedra of a mesh's points (`delaunay3d`). See doc/hull.md. */
val delaunay_3d_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::Delaunay3dOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the delaunay3d options", {"alpha"});
            if (rOptions.hasOwnProperty("alpha"))
                o.mAlpha = rOptions["alpha"].as<double>();
        }
        meshioplusplus::Delaunay3dResult r = meshioplusplus::delaunay_3d(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numTetrahedra", static_cast<double>(r.mNumTetrahedra));
        out.set("numDuplicates", static_cast<double>(r.mNumDuplicates));
        out.set("numTrimmed", static_cast<double>(r.mNumTrimmed));
        out.set("numUnused", static_cast<double>(r.mNumUnused));
        out.set("numHullFacets", static_cast<double>(r.mNumHullFacets));
        out.set("numBoundaryFacets", static_cast<double>(r.mNumBoundaryFacets));
        out.set("numOpenEdges", static_cast<double>(r.mNumOpenEdges));
        out.set("numNonManifoldEdges", static_cast<double>(r.mNumNonManifoldEdges));
        out.set("volume", r.mVolume);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief Cylindrical / spherical components about an axis. @p rOptions is
 * `{system, axis, origin, reference, arrays, inverse, recordCoordinates}`,
 * every key optional. See operations/coordinates.hpp.
 */
val convert_coordinates_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::CoordinateOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("system"))
                options.mSystem = meshioplusplus::coordinate_system_from_name(
                    rOptions["system"].as<std::string>());
            const auto vec3 = [&](const char* pKey, std::array<double, 3>& rOut) {
                if (!rOptions.hasOwnProperty(pKey))
                    return;
                const std::vector<double> v = emscripten::vecFromJSArray<double>(rOptions[pKey]);
                if (v.size() != 3)
                    throw std::invalid_argument(std::string("convertCoordinates: ") + pKey +
                                                " takes three numbers");
                rOut = {v[0], v[1], v[2]};
            };
            vec3("axis", options.mAxis);
            vec3("origin", options.mOrigin);
            vec3("reference", options.mReference);
            if (rOptions.hasOwnProperty("arrays"))
                options.mArrays = emscripten::vecFromJSArray<std::string>(rOptions["arrays"]);
            if (rOptions.hasOwnProperty("inverse"))
                options.mInverse = rOptions["inverse"].as<bool>();
            if (rOptions.hasOwnProperty("recordCoordinates"))
                options.mRecordCoordinates = rOptions["recordCoordinates"].as<bool>();
            if (rOptions.hasOwnProperty("targetCrs"))
                options.mTargetCrs = rOptions["targetCrs"].as<std::string>();
        }
        meshioplusplus::CoordinateResult r =
            meshioplusplus::convert_coordinates(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numArrays", static_cast<double>(r.mNumArrays));
        out.set("numSingular", static_cast<double>(r.mNumSingular));
        return out;
    });
}

/**
 * @brief Geodesic distance by the heat method. @p rOptions is `{sourceRegion,
 * timeFactor, tolerance, maxIterations}`, every key optional. See
 * operations/geodesic.hpp.
 */
val geodesic_distance_js(const val& rMeshObj, const val& rSources, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::GeodesicOptions options;
        for (const double id : emscripten::vecFromJSArray<double>(rSources))
            options.mSources.push_back(static_cast<std::int64_t>(id));
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("sourceRegion"))
                options.mSourceRegion = rOptions["sourceRegion"].as<std::string>();
            if (rOptions.hasOwnProperty("timeFactor"))
                options.mTimeFactor = rOptions["timeFactor"].as<double>();
            if (rOptions.hasOwnProperty("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("maxIterations"))
                options.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxIterations"].as<double>());
            if (rOptions.hasOwnProperty("intrinsicDelaunay"))
                options.mIntrinsicDelaunay = rOptions["intrinsicDelaunay"].as<bool>();
        }
        meshioplusplus::GeodesicResult r =
            meshioplusplus::geodesic_distance(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numSources", static_cast<double>(r.mNumSources));
        out.set("numUnreached", static_cast<double>(r.mNumUnreached));
        out.set("numDegenerate", static_cast<double>(r.mNumDegenerate));
        out.set("maxDistance", r.mMaxDistance);
        out.set("timeStep", r.mTimeStep);
        out.set("heatIterations", static_cast<double>(r.mHeatIterations));
        out.set("poissonIterations", static_cast<double>(r.mPoissonIterations));
        out.set("converged", r.mConverged);
        return out;
    });
}

/**
 * @brief A UV atlas of a triangle surface. @p rOptions is `{padding, maxDepth,
 * maxStretch, method, slimIterations, packMethod}`, every key optional. See
 * operations/parameterize.hpp.
 */
val parameterize_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ParameterizeOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("padding"))
                options.mPadding = rOptions["padding"].as<double>();
            if (rOptions.hasOwnProperty("maxDepth"))
                options.mMaxDepth = static_cast<std::int64_t>(rOptions["maxDepth"].as<double>());
            if (rOptions.hasOwnProperty("maxStretch"))
                options.mMaxStretch = rOptions["maxStretch"].as<double>();
            if (rOptions.hasOwnProperty("method"))
                options.mMethod = meshioplusplus::parameterize_method_from_name(
                    rOptions["method"].as<std::string>());
            if (rOptions.hasOwnProperty("slimIterations"))
                options.mSlimIterations =
                    static_cast<std::int64_t>(rOptions["slimIterations"].as<double>());
            if (rOptions.hasOwnProperty("packMethod"))
                options.mPackMethod =
                    meshioplusplus::pack_method_from_name(rOptions["packMethod"].as<std::string>());
        }
        meshioplusplus::ParameterizeResult r =
            meshioplusplus::parameterize(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numCharts", static_cast<double>(r.mNumCharts));
        out.set("numFlipped", static_cast<double>(r.mNumFlipped));
        out.set("stretch", r.mStretch);
        out.set("packingEfficiency", r.mPackingEfficiency);
        out.set("numSeamPoints", static_cast<double>(r.mNumSeamPoints));
        out.set("distortion", r.mDistortion);
        return out;
    });
}

/**
 * @brief As-rigid-as-possible deformation. @p rOptions is `{handlePoints,
 * handlePositions, handleArray, fixedRegion, fixedPoints, maxIterations,
 * tolerance, spokesAndRims}`. See operations/deform_arap.hpp.
 */
val deform_arap_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ArapOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("handlePoints"))
                options.mHandlePoints = val_to_int64_ids(rOptions["handlePoints"]);
            if (rOptions.hasOwnProperty("handlePositions"))
                options.mHandlePositions = js_flat_doubles(rOptions["handlePositions"]);
            if (rOptions.hasOwnProperty("handleArray"))
                options.mHandleArray = rOptions["handleArray"].as<std::string>();
            if (rOptions.hasOwnProperty("fixedRegion"))
                options.mFixedRegion = rOptions["fixedRegion"].as<std::string>();
            if (rOptions.hasOwnProperty("fixedPoints"))
                options.mFixedPoints = val_to_int64_ids(rOptions["fixedPoints"]);
            if (rOptions.hasOwnProperty("maxIterations"))
                options.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxIterations"].as<double>());
            if (rOptions.hasOwnProperty("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("spokesAndRims"))
                options.mSpokesAndRims = rOptions["spokesAndRims"].as<bool>();
        }
        const meshioplusplus::ArapResult r =
            meshioplusplus::deform_arap(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numNodesMoved", static_cast<double>(r.mNumNodesMoved));
        out.set("maxDisplacement", r.mMaxDisplacement);
        out.set("numInverted", static_cast<double>(r.mNumInverted));
        out.set("numHandles", static_cast<double>(r.mNumHandles));
        out.set("numFixed", static_cast<double>(r.mNumFixed));
        out.set("numFree", static_cast<double>(r.mNumFree));
        out.set("iterations", static_cast<double>(r.mIterations));
        out.set("converged", r.mConverged);
        out.set("energy", r.mEnergy);
        return out;
    });
}

/**
 * @brief A mesh carried along from a cage to its deformed twin. @p rOptions is
 * `{coordinates}`. See operations/deform_cage.hpp.
 */
val deform_cage_js(const val& rMeshObj, const val& rCage, const val& rCageDeformed,
                   const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::CageOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull() && rOptions.hasOwnProperty("coordinates"))
            options.mCoordinates = meshioplusplus::cage_coordinates_from_name(
                rOptions["coordinates"].as<std::string>());
        const meshioplusplus::CageResult r = meshioplusplus::deform_cage(
            val_to_mesh(rMeshObj), val_to_mesh(rCage), val_to_mesh(rCageDeformed), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numNodesMoved", static_cast<double>(r.mNumNodesMoved));
        out.set("maxDisplacement", r.mMaxDisplacement);
        out.set("numInverted", static_cast<double>(r.mNumInverted));
        out.set("numOutside", static_cast<double>(r.mNumOutside));
        return out;
    });
}

val optimize_volume_js(const val& rMeshObj, double maxIterations, bool relocate, bool flip,
                       bool preserveBoundary, double minImprovement, const std::string& rObjective,
                       double maxRingSize, bool insertVertices, bool reconnect,
                       double improveBelow) {
    return with_js_errors([&]() -> val {
        meshioplusplus::OptimizeVolumeOptions options;
        options.mObjective = meshioplusplus::optimize_volume_objective_from_name(rObjective);
        options.mMaxRingSize = static_cast<std::int32_t>(maxRingSize);
        options.mMaxIterations = static_cast<int>(maxIterations);
        options.mRelocate = relocate;
        options.mFlip = flip;
        options.mPreserveBoundary = preserveBoundary;
        options.mMinImprovement = minImprovement;
        options.mInsertVertices = insertVertices;
        options.mReconnect = reconnect;
        options.mImproveBelow = improveBelow;
        meshioplusplus::OptimizeVolumeResult r =
            meshioplusplus::optimize_volume(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numFlips", static_cast<double>(r.mNumFlips));
        out.set("num23Flips", static_cast<double>(r.mNum23Flips));
        out.set("num32Flips", static_cast<double>(r.mNum32Flips));
        out.set("numVerticesMoved", static_cast<double>(r.mNumVerticesMoved));
        out.set("numTets", static_cast<double>(r.mNumTets));
        out.set("minQualityBefore", r.mMinQualityBefore);
        out.set("minQualityAfter", r.mMinQualityAfter);
        out.set("numEdgeRemovals", static_cast<double>(r.mNumEdgeRemovals));
        out.set("numMultiFaceRemovals", static_cast<double>(r.mNumMultiFaceRemovals));
        out.set("numWorstSmoothed", static_cast<double>(r.mNumWorstSmoothed));
        out.set("minDihedralBefore", r.mMinDihedralBefore);
        out.set("minDihedralAfter", r.mMinDihedralAfter);
        out.set("numInserted", static_cast<double>(r.mNumInserted));
        out.set("numReconnected", static_cast<double>(r.mNumReconnected));
        return out;
    });
}

/**
 * @brief Size-field tetrahedral remeshing (`adaptVolume`): collapse, split,
 * swap and smooth to a graded isotropic size field under a boundary Hausdorff
 * bound. Every option is optional, camelCase. See doc/adapt_volume.md.
 */
val adapt_volume_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::AdaptVolumeOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            const auto number = [&](const char* pKey, double& rOut) {
                if (rOptions.hasOwnProperty(pKey))
                    rOut = rOptions[pKey].as<double>();
            };
            const auto flag = [&](const char* pKey, bool& rOut) {
                if (rOptions.hasOwnProperty(pKey))
                    rOut = rOptions[pKey].as<bool>();
            };
            number("hmin", options.mHmin);
            number("hmax", options.mHmax);
            number("hgrad", options.mHgrad);
            number("hausd", options.mHausd);
            flag("hausdRelative", options.mHausdRelative);
            if (rOptions.hasOwnProperty("sizeArray"))
                options.mSizeArray = rOptions["sizeArray"].as<std::string>();
            flag("curvatureSizing", options.mCurvatureSizing);
            number("featureAngle", options.mFeatureAngle);
            number("cornerAngle", options.mCornerAngle);
            number("maxNormalDeviation", options.mMaxNormalDeviation);
            flag("preserveBoundary", options.mPreserveBoundary);
            flag("preserveFeatures", options.mPreserveFeatures);
            if (rOptions.hasOwnProperty("qualityMetric"))
                options.mQualityMetric = meshioplusplus::adapt_volume_quality_from_name(
                    rOptions["qualityMetric"].as<std::string>());
            number("qualityMin", options.mQualityMin);
            if (rOptions.hasOwnProperty("maxIterations"))
                options.mMaxIterations = static_cast<int>(rOptions["maxIterations"].as<double>());
            number("targetMinDihedral", options.mTargetMinDihedral);
            flag("collapse", options.mEnableCollapse);
            flag("split", options.mEnableSplit);
            flag("swap", options.mEnableSwap);
            flag("smooth", options.mEnableSmooth);
            flag("insertVertices", options.mInsertVertices);
            flag("reconnect", options.mReconnect);
            number("improveBelow", options.mImproveBelow);
            if (rOptions.hasOwnProperty("boundarySizing"))
                options.mBoundarySizing = meshioplusplus::adapt_volume_boundary_sizing_from_name(
                    rOptions["boundarySizing"].as<std::string>());
        }
        meshioplusplus::AdaptVolumeResult r =
            meshioplusplus::adapt_volume(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numTetsBefore", static_cast<double>(r.mNumTetsBefore));
        out.set("numTetsAfter", static_cast<double>(r.mNumTetsAfter));
        out.set("numPointsBefore", static_cast<double>(r.mNumPointsBefore));
        out.set("numPointsAfter", static_cast<double>(r.mNumPointsAfter));
        out.set("numCollapsed", static_cast<double>(r.mNumCollapsed));
        out.set("numSplit", static_cast<double>(r.mNumSplit));
        out.set("numSwapped", static_cast<double>(r.mNumSwapped));
        out.set("numSmoothed", static_cast<double>(r.mNumSmoothed));
        out.set("numRejectedByLink", static_cast<double>(r.mNumRejectedByLink));
        out.set("numRejectedByInversion", static_cast<double>(r.mNumRejectedByInversion));
        out.set("numRejectedByQuality", static_cast<double>(r.mNumRejectedByQuality));
        out.set("numRejectedByLength", static_cast<double>(r.mNumRejectedByLength));
        out.set("numRejectedByClass", static_cast<double>(r.mNumRejectedByClass));
        out.set("numRejectedByHausdorff", static_cast<double>(r.mNumRejectedByHausdorff));
        out.set("numRejectedByNormal", static_cast<double>(r.mNumRejectedByNormal));
        out.set("minDihedralBefore", r.mMinDihedralBefore);
        out.set("minDihedralAfter", r.mMinDihedralAfter);
        out.set("maxDihedralBefore", r.mMaxDihedralBefore);
        out.set("maxDihedralAfter", r.mMaxDihedralAfter);
        out.set("meanQualityBefore", r.mMeanQualityBefore);
        out.set("meanQualityAfter", r.mMeanQualityAfter);
        out.set("maxBoundaryDeviation", r.mMaxBoundaryDeviation);
        out.set("hmin", r.mHmin);
        out.set("hmax", r.mHmax);
        out.set("hausd", r.mHausd);
        out.set("volumeBefore", r.mVolumeBefore);
        out.set("volumeAfter", r.mVolumeAfter);
        out.set("numCorners", static_cast<double>(r.mNumCorners));
        out.set("numRidgeVertices", static_cast<double>(r.mNumRidgeVertices));
        out.set("numChains", static_cast<double>(r.mNumChains));
        out.set("numPatches", static_cast<double>(r.mNumPatches));
        out.set("iterations", static_cast<double>(r.mIterations));
        out.set("numInserted", static_cast<double>(r.mNumInserted));
        out.set("numReconnected", static_cast<double>(r.mNumReconnected));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief Surface remeshing to a graded size field within a distance
 * (`adaptSurface`). Every option is optional, camelCase; an unknown key is an
 * error. See doc/adapt_surface.md.
 */
val adapt_surface_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::AdaptSurfaceOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the adaptSurface options",
                {"hmin", "hmax", "hgrad", "hausd", "hausdRelative", "sizeArray", "sizing",
                 "minAngle", "featureAngle", "cornerAngle", "maxNormalDeviation",
                 "preserveBoundary", "preserveFeatures", "maxIterations", "collapse", "split",
                 "swap", "smooth", "avoidIntersections"});
            const auto has = [&](const char* pKey) { return rOptions.hasOwnProperty(pKey); };
            if (has("hmin"))
                o.mHmin = rOptions["hmin"].as<double>();
            if (has("hmax"))
                o.mHmax = rOptions["hmax"].as<double>();
            if (has("hgrad"))
                o.mHgrad = rOptions["hgrad"].as<double>();
            if (has("hausd"))
                o.mHausd = rOptions["hausd"].as<double>();
            if (has("hausdRelative"))
                o.mHausdRelative = rOptions["hausdRelative"].as<bool>();
            if (has("sizeArray"))
                o.mSizeArray = rOptions["sizeArray"].as<std::string>();
            if (has("sizing"))
                o.mSizing = meshioplusplus::adapt_surface_sizing_from_name(
                    rOptions["sizing"].as<std::string>());
            if (has("minAngle"))
                o.mMinAngle = rOptions["minAngle"].as<double>();
            if (has("featureAngle"))
                o.mFeatureAngle = rOptions["featureAngle"].as<double>();
            if (has("cornerAngle"))
                o.mCornerAngle = rOptions["cornerAngle"].as<double>();
            if (has("maxNormalDeviation"))
                o.mMaxNormalDeviation = rOptions["maxNormalDeviation"].as<double>();
            if (has("preserveBoundary"))
                o.mPreserveBoundary = rOptions["preserveBoundary"].as<bool>();
            if (has("preserveFeatures"))
                o.mPreserveFeatures = rOptions["preserveFeatures"].as<bool>();
            if (has("maxIterations"))
                o.mMaxIterations = static_cast<int>(rOptions["maxIterations"].as<double>());
            if (has("collapse"))
                o.mEnableCollapse = rOptions["collapse"].as<bool>();
            if (has("split"))
                o.mEnableSplit = rOptions["split"].as<bool>();
            if (has("swap"))
                o.mEnableSwap = rOptions["swap"].as<bool>();
            if (has("smooth"))
                o.mEnableSmooth = rOptions["smooth"].as<bool>();
            if (has("avoidIntersections"))
                o.mAvoidIntersections = rOptions["avoidIntersections"].as<bool>();
        }
        meshioplusplus::AdaptSurfaceResult r =
            meshioplusplus::adapt_surface(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numTrianglesBefore", static_cast<double>(r.mNumTrianglesBefore));
        out.set("numTrianglesAfter", static_cast<double>(r.mNumTrianglesAfter));
        out.set("numPointsBefore", static_cast<double>(r.mNumPointsBefore));
        out.set("numPointsAfter", static_cast<double>(r.mNumPointsAfter));
        out.set("numCollapsed", static_cast<double>(r.mNumCollapsed));
        out.set("numSplit", static_cast<double>(r.mNumSplit));
        out.set("numSwapped", static_cast<double>(r.mNumSwapped));
        out.set("numSmoothed", static_cast<double>(r.mNumSmoothed));
        out.set("numRejectedByLink", static_cast<double>(r.mNumRejectedByLink));
        out.set("numRejectedByInversion", static_cast<double>(r.mNumRejectedByInversion));
        out.set("numRejectedByQuality", static_cast<double>(r.mNumRejectedByQuality));
        out.set("numRejectedByLength", static_cast<double>(r.mNumRejectedByLength));
        out.set("numRejectedByClass", static_cast<double>(r.mNumRejectedByClass));
        out.set("numRejectedByHausdorff", static_cast<double>(r.mNumRejectedByHausdorff));
        out.set("numRejectedByNormal", static_cast<double>(r.mNumRejectedByNormal));
        out.set("numRejectedByIntersection", static_cast<double>(r.mNumRejectedByIntersection));
        out.set("minAngleBefore", r.mMinAngleBefore);
        out.set("minAngleAfter", r.mMinAngleAfter);
        out.set("maxAngleBefore", r.mMaxAngleBefore);
        out.set("maxAngleAfter", r.mMaxAngleAfter);
        out.set("meanMinAngleBefore", r.mMeanMinAngleBefore);
        out.set("meanMinAngleAfter", r.mMeanMinAngleAfter);
        out.set("numBelowMinAngle", static_cast<double>(r.mNumBelowMinAngle));
        out.set("numBelowAtSharpCorners", static_cast<double>(r.mNumBelowAtSharpCorners));
        out.set("maxDeviation", r.mMaxDeviation);
        out.set("hmin", r.mHmin);
        out.set("hmax", r.mHmax);
        out.set("hausd", r.mHausd);
        out.set("areaBefore", r.mAreaBefore);
        out.set("areaAfter", r.mAreaAfter);
        out.set("numCorners", static_cast<double>(r.mNumCorners));
        out.set("numRidgeVertices", static_cast<double>(r.mNumRidgeVertices));
        out.set("numChains", static_cast<double>(r.mNumChains));
        out.set("numPatches", static_cast<double>(r.mNumPatches));
        out.set("iterations", static_cast<double>(r.mIterations));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief Split a mesh into pieces (by "type" / "component" / "region"|"tag").
 * Returns a JS array of `{key, mesh}` objects, plus `pointMap`/`cellMaps` per
 * piece when `returnMaps` is set. `tagName` selects the integer cell_data for
 * the tag criterion (empty = auto-detect).
 */
val split_js(const val& rMeshObj, const std::string& rBy, const std::string& rTagName,
             bool returnMaps) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SplitResult r = meshioplusplus::split(
            val_to_mesh(rMeshObj), meshioplusplus::split_by_from_name(rBy), rTagName);
        val out = val::array();
        for (meshioplusplus::SplitPiece& p : r.mPieces) {
            val piece = val::object();
            piece.set("key", p.mKey);
            piece.set("mesh", mesh_to_val(p.mMesh));
            if (returnMaps) {
                piece.set("pointMap", ndarray_to_int32_array(p.mPointMap));
                piece.set("cellMaps", cell_maps_to_val(p.mCellMaps));
            }
            out.call<void>("push", piece);
        }
        return out;
    });
}

/**
 * @brief Polyhedrally refine a mesh: one polyhedral child per face of every
 * eligible 3D cell, connected to a new interior point. Needs no per-type
 * template table -- tabulated types (reduced to corners for a quadratic
 * variant) and existing polyhedron blocks are handled uniformly.
 * Automatically conforming, unlike `refine`. Returns the subdivided mesh (use
 * `recordParentIds` for the `subdivide:parent_cell` cell_data instead), or
 * `{mesh, cellMaps}` when `returnMaps` is set -- there is no point map at
 * all, unlike `convertCells`, since subdivide never prunes or renumbers an
 * original point.
 */
val subdivide_js(const val& rMeshObj, bool recordParentIds, bool returnMaps) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SubdivideOptions options;
        options.mRecordParentIds = recordParentIds;
        meshioplusplus::SubdivideResult r =
            meshioplusplus::subdivide(val_to_mesh(rMeshObj), options);
        if (!returnMaps)
            return mesh_to_val(r.mMesh);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("cellMaps", cell_maps_to_val(r.mCellMaps));
        return out;
    });
}

/**
 * @brief Polyhedrally coarsen a mesh: merge groups of cells into single
 * larger polyhedral cells via greedy seed-and-grow over the shared-face
 * dual. Non-volume blocks pass through unchanged; points are never pruned or
 * renumbered (`clean(mesh, ..., true)` is the follow-up for a minimal point
 * set). Returns the coarsened mesh, or `{mesh, cellMap}` when `returnMaps` is
 * set -- `cellMap` is a single **flat** array (global input cell index ->
 * global output cell index), unlike the other ops' per-block `cellMaps`,
 * since an output cell's index depends on which group it joined, not which
 * input block it came from, plus `numFacesMerged` and `numRejected`.
 * `options` is an optional `{mergeCoplanarFaces, coplanarAngle,
 * minSphericity}` (see doc/agglomerate.md).
 */
val agglomerate_js(const val& rMeshObj, int targetGroupSize, bool returnMaps, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::AgglomerateOptions options;
        options.mTargetGroupSize = static_cast<std::size_t>(targetGroupSize);
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the agglomerate options",
                                {"mergeCoplanarFaces", "coplanarAngle", "minSphericity"});
            if (!rOptions["mergeCoplanarFaces"].isUndefined())
                options.mMergeCoplanarFaces = rOptions["mergeCoplanarFaces"].as<bool>();
            if (!rOptions["coplanarAngle"].isUndefined())
                options.mCoplanarAngleDeg = rOptions["coplanarAngle"].as<double>();
            if (!rOptions["minSphericity"].isUndefined())
                options.mMinSphericity = rOptions["minSphericity"].as<double>();
        }
        meshioplusplus::AgglomerateResult r =
            meshioplusplus::agglomerate(val_to_mesh(rMeshObj), options);
        if (!returnMaps)
            return mesh_to_val(r.mMesh);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("cellMap", ndarray_to_int32_array(r.mCellMap));
        out.set("numFacesMerged", static_cast<double>(r.mNumFacesMerged));
        out.set("numRejected", static_cast<double>(r.mNumRejected));
        return out;
    });
}

/**
 * @brief Convert a tetrahedral mesh into its polyhedral (median) dual: one
 * polyhedron per vertex (see doc/tet_poly.md). `options` is an optional
 * `{featureAngle, pointDataToCellData, recordVertexIds, dual, collapseEdges}`.
 * Returns the dual mesh, or `{mesh, vertexMap, numNewPoints, numBoundaryFaces,
 * numSplitVertices, numParts, numNonConvex, numCollapsedEdges, maxTiltDeg}` when `returnMaps` is
 * set -- `vertexMap` is a single flat array, output global cell -> input vertex (0-based).
 */
val tet_to_poly_js(const val& rMeshObj, const val& rOptions, bool returnMaps) {
    return with_js_errors([&]() -> val {
        meshioplusplus::TetToPolyOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the tetToPoly options",
                                {"featureAngle", "pointDataToCellData", "recordVertexIds", "dual",
                                 "collapseEdges"});
            if (!rOptions["featureAngle"].isUndefined())
                options.mFeatureAngleDeg = rOptions["featureAngle"].as<double>();
            if (!rOptions["pointDataToCellData"].isUndefined())
                options.mPointDataToCellData = rOptions["pointDataToCellData"].as<bool>();
            if (!rOptions["recordVertexIds"].isUndefined())
                options.mRecordVertexIds = rOptions["recordVertexIds"].as<bool>();
            if (!rOptions["dual"].isUndefined())
                options.mDual =
                    meshioplusplus::tet_to_poly_dual_from_name(rOptions["dual"].as<std::string>());
            if (!rOptions["collapseEdges"].isUndefined())
                options.mCollapseEdges = rOptions["collapseEdges"].as<double>();
        }
        meshioplusplus::TetToPolyResult r =
            meshioplusplus::tet_to_poly(val_to_mesh(rMeshObj), options);
        if (!returnMaps)
            return mesh_to_val(r.mMesh);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("vertexMap", ndarray_to_int32_array(r.mVertexMap));
        out.set("numNewPoints", static_cast<double>(r.mNumNewPoints));
        out.set("numBoundaryFaces", static_cast<double>(r.mNumBoundaryFaces));
        out.set("numSplitVertices", static_cast<double>(r.mNumSplitVertices));
        out.set("numParts", static_cast<double>(r.mNumParts));
        out.set("numNonConvex", static_cast<double>(r.mNumNonConvex));
        out.set("numCollapsedEdges", static_cast<double>(r.mNumCollapsedEdges));
        out.set("maxTiltDeg", r.mMaxTiltDeg);
        return out;
    });
}

/**
 * @brief Decompose a polyhedral (or mixed) mesh into tetrahedra:
 * `convertCells(mesh, "simplexify")`, except that a polyhedron that already is
 * a tetrahedron becomes that one tetra. Returns the mesh, or `{mesh,
 * pointMap, cellMaps, numExactTets, numFannedCells}` when `returnMaps` is set.
 */
val poly_to_tet_js(const val& rMeshObj, bool recordParentIds, bool returnMaps) {
    return with_js_errors([&]() -> val {
        meshioplusplus::PolyToTetOptions options;
        options.mRecordParentIds = recordParentIds;
        meshioplusplus::PolyToTetResult r =
            meshioplusplus::poly_to_tet(val_to_mesh(rMeshObj), options);
        if (!returnMaps)
            return mesh_to_val(r.mMesh);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("pointMap", ndarray_to_int32_array(r.mPointMap));
        out.set("cellMaps", cell_maps_to_val(r.mCellMaps));
        out.set("numExactTets", static_cast<double>(r.mNumExactTets));
        out.set("numFannedCells", static_cast<double>(r.mNumFannedCells));
        return out;
    });
}

/**
 * @brief Refine a mesh, subdividing cells into same-type children (line -> 2,
 * triangle -> 4, quad -> 4, tetra -> 8, wedge -> 8, hexahedron -> 8). Returns
 * the refined mesh (use `recordParentIds` for the `refine:parent_cell`
 * cell_data instead), or `{mesh, pointMap, cellMaps}` when `returnMaps` is
 * set.
 *
 * `options` is an optional object selecting a SUBSET of the cells to refine —
 * `{cells, region, array/op/value, closure, recordLevels, recordHierarchy}`,
 * at most one selector — in which case the hanging nodes that leaves are
 * resolved by the closure and the output is still conforming. Omit it to
 * refine every cell.
 *
 * `recordHierarchy` attaches the `refine:cell_id`/`refine:parent_id`
 * cell_data arrays -- the persistent parent/child hierarchy a multigrid
 * caller resolves across the sequence of meshes it keeps. Also forces
 * `refine:entity` to be attached even when the closure leaves no hanging
 * node, since it already records the coarse corners each new fine node is
 * the mean of -- the multigrid prolongation weights.
 */
val refine_js(const val& rMeshObj, int levels, bool recordParentIds, const val& rOptions,
              bool returnMaps) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RefineOptions options;
        options.mLevels = levels;
        options.mRecordParentIds = recordParentIds;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            const auto text = [&rOptions](const char* key, const char* fallback) {
                val v = rOptions[key];
                return v.isUndefined() || v.isNull() ? std::string(fallback) : v.as<std::string>();
            };
            val cells = rOptions["cells"];
            if (!cells.isUndefined() && !cells.isNull()) {
                const unsigned n = cells["length"].as<unsigned>();
                options.mCells.reserve(n);
                for (unsigned i = 0; i < n; ++i)
                    options.mCells.push_back(static_cast<std::int64_t>(cells[i].as<double>()));
            }
            options.mRegion = text("region", "");
            options.mPredicateArray = text("array", "");
            if (!options.mPredicateArray.empty()) {
                options.mPredicateOp =
                    meshioplusplus::refine_compare_from_name(text("compare", "<"));
                val value = rOptions["value"];
                options.mPredicateValue =
                    value.isUndefined() || value.isNull() ? 0.0 : value.as<double>();
            }
            options.mClosure = meshioplusplus::refine_closure_from_name(text("closure", ""));
            val levels_flag = rOptions["recordLevels"];
            options.mRecordLevels =
                !levels_flag.isUndefined() && !levels_flag.isNull() && levels_flag.as<bool>();
            val hierarchy_flag = rOptions["recordHierarchy"];
            options.mRecordHierarchy = !hierarchy_flag.isUndefined() && !hierarchy_flag.isNull() &&
                                       hierarchy_flag.as<bool>();
            val undo_flag = rOptions["undoGreenFirst"];
            options.mUndoGreenFirst =
                !undo_flag.isUndefined() && !undo_flag.isNull() && undo_flag.as<bool>();
        }
        meshioplusplus::RefineResult r = meshioplusplus::refine(val_to_mesh(rMeshObj), options);
        if (!returnMaps)
            return mesh_to_val(r.mMesh);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("pointMap", ndarray_to_int32_array(r.mPointMap));
        out.set("cellMaps", cell_maps_to_val(r.mCellMaps));
        return out;
    });
}

/**
 * @brief Decimate a SURFACE mesh by quadric-error-metric edge collapse — the
 * resolution-reducing inverse of `refine`. Exactly one of `ratio` (fraction of
 * faces to keep, in (0, 1]), `targetFaces` and `maxError` must be non-negative.
 * `frozen` is an optional array of 0-based point ids to pin outright. Returns
 * an object `{mesh, facesRemoved, pointsRemoved, collapsesRejected,
 * maxErrorApplied}`, plus `pointMap`/`cellMaps` when `returnMaps` is set.
 * `rBounded` is `{maxDeviation, coverage, maxFaces}` (roadmap 7.8.5), adding
 * `deviation`, `deviationMet` and `rounds` when either bound is set.
 */
val decimate_js(const val& rMeshObj, double ratio, double targetFaces, double maxError,
                const std::string& rPlacement, bool preserveBoundary, bool preserveFeatures,
                double featureAngle, const val& rFrozen, bool returnMaps, const val& rBounded) {
    return with_js_errors([&]() -> val {
        Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::DecimateOptions options;
        // Roadmap 7.8.5: `{maxDeviation, coverage, maxFaces}`.
        if (!rBounded.isUndefined() && !rBounded.isNull()) {
            check_settings_keys(rBounded, "the decimate bounds",
                                {"maxDeviation", "coverage", "maxFaces"});
            if (rBounded.hasOwnProperty("maxDeviation"))
                options.mMaxDeviation = rBounded["maxDeviation"].as<double>();
            if (rBounded.hasOwnProperty("coverage"))
                options.mCoverage = rBounded["coverage"].as<double>();
            if (rBounded.hasOwnProperty("maxFaces"))
                options.mMaxFaces = static_cast<std::int64_t>(rBounded["maxFaces"].as<double>());
        }
        options.mTargetRatio = ratio;
        options.mTargetFaces = targetFaces < 0.0 ? static_cast<std::int64_t>(-1)
                                                 : static_cast<std::int64_t>(targetFaces);
        options.mMaxError = maxError;
        options.mPlacement = meshioplusplus::decimate_placement_from_name(rPlacement);
        options.mPreserveBoundary = preserveBoundary;
        options.mPreserveFeatures = preserveFeatures;
        options.mFeatureAngleDeg = featureAngle;
        options.mFrozen = frozen_mask_from_val(rFrozen, mesh.NumPoints(), "decimate");
        meshioplusplus::DecimateResult r = meshioplusplus::decimate(std::move(mesh), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("facesRemoved", static_cast<double>(r.mFacesRemoved));
        out.set("pointsRemoved", static_cast<double>(r.mPointsRemoved));
        out.set("collapsesRejected", static_cast<double>(r.mCollapsesRejected));
        out.set("maxErrorApplied", r.mMaxErrorApplied);
        if (options.mMaxDeviation >= 0.0 || options.mMaxFaces >= 0) {
            out.set("deviation", r.mDeviation);
            out.set("deviationMet", r.mDeviationMet);
            out.set("rounds", static_cast<double>(r.mRounds));
        }
        if (returnMaps) {
            out.set("pointMap", ndarray_to_int32_array(r.mPointMap));
            out.set("cellMaps", cell_maps_to_val(r.mCellMaps));
        }
        return out;
    });
}

/**
 * @brief Decimate a tetrahedral VOLUME mesh by quadric-error-metric tet-edge
 * collapse. Exactly one of `ratio`, `targetCells` and `maxError` must be
 * non-negative. `frozen` is an optional array of 0-based point ids to pin
 * outright. Returns an object `{mesh, tetsRemoved, pointsRemoved,
 * collapsesRejected, maxErrorApplied}`, plus `pointMap`/`cellMaps` when
 * `returnMaps` is set.
 */
val decimate_volume_js(const val& rMeshObj, double ratio, double targetCells, double maxError,
                       const std::string& rPlacement, bool preserveBoundary, bool preserveFeatures,
                       double featureAngle, const val& rFrozen, bool returnMaps) {
    return with_js_errors([&]() -> val {
        Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::DecimateVolumeOptions options;
        options.mTargetRatio = ratio;
        options.mTargetCells = targetCells < 0.0 ? static_cast<std::int64_t>(-1)
                                                 : static_cast<std::int64_t>(targetCells);
        options.mMaxError = maxError;
        options.mPlacement = meshioplusplus::decimate_placement_from_name(rPlacement);
        options.mPreserveBoundary = preserveBoundary;
        options.mPreserveFeatures = preserveFeatures;
        options.mFeatureAngleDeg = featureAngle;
        options.mFrozen = frozen_mask_from_val(rFrozen, mesh.NumPoints(), "decimateVolume");
        meshioplusplus::DecimateVolumeResult r =
            meshioplusplus::decimate_volume(std::move(mesh), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("tetsRemoved", static_cast<double>(r.mTetsRemoved));
        out.set("pointsRemoved", static_cast<double>(r.mPointsRemoved));
        out.set("collapsesRejected", static_cast<double>(r.mCollapsesRejected));
        out.set("maxErrorApplied", r.mMaxErrorApplied);
        if (returnMaps) {
            out.set("pointMap", ndarray_to_int32_array(r.mPointMap));
            out.set("cellMaps", cell_maps_to_val(r.mCellMaps));
        }
        return out;
    });
}

void init_js_ops_geometry() {
    emscripten::function("optimizeVolume", &optimize_volume_js);
    emscripten::function("adaptVolume", &adapt_volume_js);
    emscripten::function("adaptSurface", &adapt_surface_js);
    emscripten::function("filterPoints", &filter_points_js);
    emscripten::function("subsamplePoints", &subsample_points_js);
    emscripten::function("geodesicDistance", &geodesic_distance_js);
    emscripten::function("parameterize", &parameterize_js);
    emscripten::function("convertCoordinates", &convert_coordinates_js);
    emscripten::function("deformFfd", &deform_ffd_js);
    emscripten::function("deformRbf", &deform_rbf_js);
    emscripten::function("deformArap", &deform_arap_js);
    emscripten::function("deformCage", &deform_cage_js);
    emscripten::function("changeBasis", &change_basis_js);
    emscripten::function("criticalPoints", &critical_points_js);
    emscripten::function("registerRigid", &register_rigid_js);
    emscripten::function("registerLandmarks", &register_landmarks_js);
    emscripten::function("findSymmetryPlane", &find_symmetry_plane_js);
    emscripten::function("autoAlign", &auto_align_js);
    emscripten::function("estimateNormals", &estimate_normals_js);
    emscripten::function("reconstructSurface", &reconstruct_surface_js);
    emscripten::function("remeshQuads", &remesh_quads_js);
    emscripten::function("cutLevelSet", &cut_level_set_js);
    emscripten::function("cutQuadrature", &cut_quadrature_js);
    emscripten::function("hasCutcells", &has_cutcells_js);
    emscripten::function("convexHull", &convex_hull_js);
    emscripten::function("delaunay2d", &delaunay_2d_js);
    emscripten::function("delaunay3d", &delaunay_3d_js);
    emscripten::function("split", &split_js);
    emscripten::function("subdivide", &subdivide_js);
    emscripten::function("agglomerate", &agglomerate_js);
    emscripten::function("tetToPoly", &tet_to_poly_js);
    emscripten::function("polyToTet", &poly_to_tet_js);
    emscripten::function("refine", &refine_js);
    emscripten::function("decimate", &decimate_js);
    emscripten::function("decimateVolume", &decimate_volume_js);
}

}  // namespace meshioplusplus_js
