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

// The JS API's normals, segmentation, CAD fitting, NURBS and rendering.
// System includes
#include <algorithm>
#include <cctype>
#include <cmath>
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
#include "meshioplusplus/brep.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/operations/curvature.hpp"
#include "meshioplusplus/operations/feature_edges.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/operations/fit_primitives.hpp"
#include "meshioplusplus/operations/refine_patches.hpp"
#include "meshioplusplus/operations/iga.hpp"
#include "meshioplusplus/operations/segment.hpp"
#include "meshioplusplus/operations/tessellate.hpp"
#include "meshioplusplus/operations/render.hpp"
#include "meshioplusplus/operations/normals.hpp"
#include "meshioplusplus/operations/quality_gate.hpp"
#include "meshioplusplus/operations/quality.hpp"
#include "meshioplusplus/operations/sdf.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "js_bindings_internal.hpp"

namespace meshioplusplus_js {

/**
 * @brief ODT-remesh a tetrahedral mesh: relocate vertices AND flip connectivity
 * (2-3/3-2, predicate-free). The point set is invariant, so point_data/
 * field_data and Point regions carry; cell_data + Cell/Side regions are
 * dropped. See operations/optimize_volume.hpp and doc/optimize_volume.md.
 */
/**
 * @brief Per-vertex mean and Gaussian curvature of a surface -- K by the
 * angle defect, H by the cotangent Laplace-Beltrami operator. The result
 * carries `totalAngleDefect` (2*pi*chi for a closed surface, 4*pi for a
 * sphere) as the Gauss-Bonnet oracle, and the input's `quality` since H's
 * sign is orientation-dependent.
 */
val compute_curvature_js(const val& rMeshObj, bool mean, bool gaussian,
                         const std::string& rDualArea, bool includeBoundary, bool recordArea,
                         bool recordPrincipal, const std::string& rRegion) {
    return with_js_errors([&]() -> val {
        meshioplusplus::CurvatureOptions options;
        options.mMean = mean;
        options.mGaussian = gaussian;
        options.mDualArea = meshioplusplus::curvature_dual_area_from_name(rDualArea);
        options.mIncludeBoundary = includeBoundary;
        options.mRecordArea = recordArea;
        options.mRecordPrincipal = recordPrincipal;
        options.mRegion = rRegion;
        meshioplusplus::CurvatureResult r =
            meshioplusplus::compute_curvature(val_to_mesh(rMeshObj), options);
        val quality = val::object();
        quality.set("boundaryEdges", static_cast<double>(r.mQuality.mBoundaryEdges));
        quality.set("nonManifoldEdges", static_cast<double>(r.mQuality.mNonManifoldEdges));
        quality.set("inconsistentPairs", static_cast<double>(r.mQuality.mInconsistentPairs));
        quality.set("degenerateTriangles", static_cast<double>(r.mQuality.mDegenerateTriangles));
        quality.set("watertight", r.mQuality.mWatertight);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numBoundary", static_cast<double>(r.mNumBoundary));
        out.set("numIsolated", static_cast<double>(r.mNumIsolated));
        out.set("numDegenerate", static_cast<double>(r.mNumDegenerate));
        out.set("totalAngleDefect", r.mTotalAngleDefect);
        out.set("quality", quality);
        return out;
    });
}

val quality_to_val(const meshioplusplus::SurfaceQuality& rQuality) {
    val quality = val::object();
    quality.set("boundaryEdges", static_cast<double>(rQuality.mBoundaryEdges));
    quality.set("nonManifoldEdges", static_cast<double>(rQuality.mNonManifoldEdges));
    quality.set("inconsistentPairs", static_cast<double>(rQuality.mInconsistentPairs));
    quality.set("degenerateTriangles", static_cast<double>(rQuality.mDegenerateTriangles));
    quality.set("watertight", rQuality.mWatertight);
    return quality;
}

/**
 * @brief Point and cell normals of a surface, optionally splitting vertices at
 * creases. A negative `splitAngle` means "no split"; otherwise it is the
 * largest dihedral angle in degrees still treated as smooth. The copies a split
 * makes are appended after the original points. See operations/normals.hpp.
 */
val compute_normals_js(const val& rMeshObj, bool pointNormals, bool cellNormals,
                       const std::string& rWeight, double splitAngle, bool recordParentIds,
                       const std::string& rRegion) {
    return with_js_errors([&]() -> val {
        meshioplusplus::NormalsOptions options;
        options.mPointNormals = pointNormals;
        options.mCellNormals = cellNormals;
        options.mWeight = meshioplusplus::sdf_weight_from_name(rWeight);
        options.mSplit = splitAngle >= 0.0;
        options.mSplitAngle = options.mSplit ? splitAngle : 30.0;
        options.mRecordParentIds = recordParentIds;
        options.mRegion = rRegion;
        meshioplusplus::NormalsResult r =
            meshioplusplus::compute_normals(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numIsolated", static_cast<double>(r.mNumIsolated));
        out.set("numUndefined", static_cast<double>(r.mNumUndefined));
        out.set("numDegenerate", static_cast<double>(r.mNumDegenerate));
        out.set("numSplitPoints", static_cast<double>(r.mNumSplitPoints));
        out.set("numAddedPoints", static_cast<double>(r.mNumAddedPoints));
        out.set("quality", quality_to_val(r.mQuality));
        return out;
    });
}

/**
 * @brief Quality gate: thresholds (the specification text) and inverted /
 * degenerate count limits over compute_quality's per-cell metrics. See
 * operations/quality_gate.hpp.
 */
val check_quality_js(const val& rMeshObj, const std::string& rRequire, double maxInverted,
                     double maxDegenerate) {
    return with_js_errors([&]() -> val {
        meshioplusplus::QualityGateOptions options;
        options.mThresholds = meshioplusplus::parse_quality_thresholds(rRequire);
        options.mMaxInverted = static_cast<std::int64_t>(maxInverted);
        options.mMaxDegenerate = static_cast<std::int64_t>(maxDegenerate);
        const meshioplusplus::QualityGateResult r =
            meshioplusplus::check_quality(val_to_mesh(rMeshObj), options);
        val checks = val::array();
        for (const meshioplusplus::QualityCheck& c : r.mChecks) {
            val o = val::object();
            o.set("name", c.mName);
            o.set("metric", c.mMetric);
            o.set("min", c.mMin);
            o.set("max", c.mMax);
            o.set("maxFraction", c.mMaxFraction);
            o.set("evaluated", static_cast<double>(c.mEvaluated));
            o.set("violations", static_cast<double>(c.mViolations));
            o.set("fraction", c.mFraction);
            o.set("worst", c.mWorst);
            o.set("worstCell", static_cast<double>(c.mWorstCell));
            o.set("passed", c.mPassed);
            checks.call<void>("push", o);
        }
        val out = val::object();
        out.set("passed", r.mPassed);
        out.set("numCells", static_cast<double>(r.mReport.mNumCells));
        out.set("numInverted", static_cast<double>(r.mReport.mNumInverted));
        out.set("numDegenerate", static_cast<double>(r.mReport.mNumDegenerate));
        out.set("checks", checks);
        out.set("summary", meshioplusplus::quality_gate_summary(r));
        return out;
    });
}

/**
 * @brief Sharp, open, non-manifold and inconsistently wound edges as a line
 * mesh. See operations/feature_edges.hpp.
 */
val feature_edges_js(const val& rMeshObj, double featureAngle, bool feature, bool boundary,
                     bool nonManifold, bool inconsistent, const std::string& rRegion) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FeatureEdgeOptions options;
        options.mFeatureAngleDeg = featureAngle;
        options.mFeature = feature;
        options.mBoundary = boundary;
        options.mNonManifold = nonManifold;
        options.mInconsistent = inconsistent;
        options.mRegion = rRegion;
        meshioplusplus::FeatureEdgeResult r =
            meshioplusplus::feature_edges(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numFeature", static_cast<double>(r.mNumFeature));
        out.set("numBoundary", static_cast<double>(r.mNumBoundary));
        out.set("numNonManifold", static_cast<double>(r.mNumNonManifold));
        out.set("numInconsistent", static_cast<double>(r.mNumInconsistent));
        return out;
    });
}

/**
 * @brief Smooth patches by region growing. See operations/segment.hpp.
 */
val segment_js(const val& rMeshObj, double featureAngle, double normalTolerance,
               double curvatureTolerance, double minPatchCells, const std::string& rRegion,
               const std::string& rPrefix, const std::string& rMethod, double tolerance) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SegmentOptions options;
        if (rMethod == "primitive")
            options.mMethod = meshioplusplus::SegmentMethod::Primitive;
        else if (rMethod != "angle")
            throw std::invalid_argument(
                "meshio++: segment: the method must be 'angle' or 'primitive'");
        options.mTolerance = tolerance;
        options.mFeatureAngleDeg = featureAngle;
        options.mNormalToleranceDeg = normalTolerance;
        options.mCurvatureTolerance = curvatureTolerance;
        options.mMinPatchCells = static_cast<std::int64_t>(minPatchCells);
        options.mRegion = rRegion;
        options.mPrefix = rPrefix;
        meshioplusplus::SegmentResult r = meshioplusplus::segment(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numPatches", static_cast<double>(r.mNumPatches));
        out.set("numMerged", static_cast<double>(r.mNumMerged));
        out.set("numFeatureEdges", static_cast<double>(r.mNumFeatureEdges));
        out.set("numBoundaryEdges", static_cast<double>(r.mNumBoundaryEdges));
        out.set("numNonManifoldEdges", static_cast<double>(r.mNumNonManifoldEdges));
        return out;
    });
}

/**
 * @brief Plane/sphere/cylinder/cone/torus fits per patch. See
 * operations/fit_primitives.hpp. `types` is an array of type names.
 */
val fit_primitives_js(const val& rMeshObj, const std::string& rPatchData, double tolerance,
                      bool relative, double minInlierFraction, const val& rTypes,
                      double maxIterations, const val& rExtra) {
    return with_js_errors([&]() -> val {
        static const char* const kNames[] = {"plane", "sphere", "cylinder", "cone", "torus"};
        meshioplusplus::FitPrimitivesOptions options;
        options.mPatchData = rPatchData;
        options.mTolerance = tolerance;
        options.mRelative = relative;
        options.mMinInlierFraction = minInlierFraction;
        options.mMaxIterations = static_cast<std::int64_t>(maxIterations);
        options.mTypes = 0;
        const unsigned n = rTypes["length"].as<unsigned>();
        for (unsigned i = 0; i < n; ++i) {
            const std::string name = rTypes[i].as<std::string>();
            bool found = false;
            for (int t = 0; t < 5; ++t)
                if (name == kNames[t]) {
                    options.mTypes |= 1u << (t + 1);
                    found = true;
                }
            if (!found)
                throw std::invalid_argument("meshio++: fit_primitives: unknown primitive type '" +
                                            name + "'");
        }
        // Roadmap 7.1: {region, seeds: [[x, y, z], ...], featureAngle,
        // rimAngle, outputRegion, usedPoints, criterion}.
        if (!rExtra.isUndefined() && !rExtra.isNull()) {
            check_settings_keys(rExtra, "the fitPrimitives options",
                                {"region", "seeds", "featureAngle", "rimAngle", "outputRegion",
                                 "usedPoints", "criterion"});
            if (rExtra.hasOwnProperty("criterion"))
                options.mCriterion =
                    meshioplusplus::fit_criterion_from_name(rExtra["criterion"].as<std::string>());
            if (rExtra.hasOwnProperty("region"))
                options.mRegion = rExtra["region"].as<std::string>();
            if (rExtra.hasOwnProperty("seeds")) {
                const val seeds = rExtra["seeds"];
                const unsigned ns = seeds["length"].as<unsigned>();
                for (unsigned k = 0; k < ns; ++k) {
                    const val p = seeds[k];
                    if (p["length"].as<unsigned>() != 3)
                        throw std::invalid_argument(
                            "meshio++: fit_primitives: a seed is [x, y, z]");
                    options.mSeeds.push_back(
                        {p[0].as<double>(), p[1].as<double>(), p[2].as<double>()});
                }
            }
            if (rExtra.hasOwnProperty("featureAngle"))
                options.mFeatureAngleDeg = rExtra["featureAngle"].as<double>();
            if (rExtra.hasOwnProperty("rimAngle"))
                options.mRimAngleDeg = rExtra["rimAngle"].as<double>();
            if (rExtra.hasOwnProperty("outputRegion"))
                options.mOutputRegion = rExtra["outputRegion"].as<std::string>();
            if (rExtra.hasOwnProperty("usedPoints")) {
                const std::string u = rExtra["usedPoints"].as<std::string>();
                using meshioplusplus::FitUsedPoints;
                if (u == "auto")
                    options.mUsedPoints = FitUsedPoints::Auto;
                else if (u == "all")
                    options.mUsedPoints = FitUsedPoints::All;
                else if (u == "3sigma")
                    options.mUsedPoints = FitUsedPoints::Sigma3;
                else if (u == "2sigma")
                    options.mUsedPoints = FitUsedPoints::Sigma2;
                else if (u == "1sigma")
                    options.mUsedPoints = FitUsedPoints::Sigma1;
                else
                    throw std::invalid_argument(
                        "meshio++: fit_primitives: usedPoints must be auto, all, 3sigma, "
                        "2sigma or 1sigma");
            }
        }
        meshioplusplus::FitPrimitivesResult r =
            meshioplusplus::fit_primitives(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numPatches", static_cast<double>(r.mNumPatches));
        out.set("numPlane", static_cast<double>(r.mNumPlane));
        out.set("numSphere", static_cast<double>(r.mNumSphere));
        out.set("numCylinder", static_cast<double>(r.mNumCylinder));
        out.set("numCone", static_cast<double>(r.mNumCone));
        out.set("numTorus", static_cast<double>(r.mNumTorus));
        out.set("numUnfitted", static_cast<double>(r.mNumUnfitted));
        out.set("numFeatureCells", static_cast<double>(r.mNumFeatureCells));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// The `1 << FitPrimitiveType` mask of a JS array of primitive names.
std::uint32_t js_fit_types(const val& rTypes, const char* pOp) {
    static const char* const kNames[] = {"plane", "sphere", "cylinder", "cone", "torus"};
    std::uint32_t mask = 0;
    const unsigned n = rTypes["length"].as<unsigned>();
    for (unsigned i = 0; i < n; ++i) {
        const std::string name = rTypes[i].as<std::string>();
        bool found = false;
        for (int t = 0; t < 5; ++t)
            if (name == kNames[t]) {
                mask |= 1u << (t + 1);
                found = true;
            }
        if (!found)
            throw std::invalid_argument(std::string("meshio++: ") + pOp +
                                        ": unknown primitive type '" + name + "'");
    }
    return mask;
}

/// A `ransacSeed`: a JS number holds an integer exactly only up to 2^53.
std::uint64_t js_ransac_seed(const val& rSeed, const char* pOp) {
    const double v = rSeed.as<double>();
    if (!(v >= 0.0 && v <= 9007199254740992.0) || v != std::floor(v))
        throw std::invalid_argument(std::string("meshio++: ") + pOp +
                                    ": ransacSeed must be an integer in [0, 2^53]");
    return static_cast<std::uint64_t>(v);
}

/// Why refinement stopped, as the reports name it.
const char* js_refine_stop_name(meshioplusplus::RefineStop Stop) {
    switch (Stop) {
        case meshioplusplus::RefineStop::Unchanged:
            return "unchanged";
        case meshioplusplus::RefineStop::SmallGain:
            return "small_gain";
        case meshioplusplus::RefineStop::IterationCap:
            return "iteration_cap";
        case meshioplusplus::RefineStop::EnergyRose:
            return "energy_rose";
    }
    return "unchanged";
}

/**
 * @brief Refine the `segment:patch` labels of a surface by variational shape
 * approximation: `refine_patches`. See operations/refine_patches.hpp. Needs
 * no OpenCASCADE, so both artifacts carry it.
 *
 * @param rOptions `{tolerance, relative, normalWeight, epsilon, featureAngle,
 *   maxIterations, minPatchCells, ransacSeed, types, allowSplit, allowMerge,
 *   prefix}`, every key optional; `ransacSeed` an integer in [0, 2^53].
 * @return `mesh` and every `RefinePatchesResult` counter in camelCase, `stop`
 *   one of `'unchanged'`, `'small_gain'`, `'iteration_cap'`, `'energy_rose'`.
 */
val refine_patches_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RefinePatchesOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the refinePatches options",
                                {"tolerance", "relative", "normalWeight", "epsilon", "featureAngle",
                                 "maxIterations", "minPatchCells", "ransacSeed", "types",
                                 "allowSplit", "allowMerge", "prefix"});
            const auto has = [&](const char* pKey) {
                return rOptions.hasOwnProperty(pKey) && !rOptions[pKey].isUndefined();
            };
            if (has("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
            if (has("relative"))
                options.mRelative = rOptions["relative"].as<bool>();
            if (has("normalWeight"))
                options.mNormalWeight = rOptions["normalWeight"].as<double>();
            if (has("epsilon"))
                options.mEpsilon = rOptions["epsilon"].as<double>();
            if (has("featureAngle"))
                options.mFeatureAngleDeg = rOptions["featureAngle"].as<double>();
            if (has("maxIterations"))
                options.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxIterations"].as<double>());
            if (has("minPatchCells"))
                options.mMinPatchCells =
                    static_cast<std::int64_t>(rOptions["minPatchCells"].as<double>());
            if (has("ransacSeed"))
                options.mRansacSeed = js_ransac_seed(rOptions["ransacSeed"], "refine_patches");
            if (has("types"))
                options.mTypes = js_fit_types(rOptions["types"], "refine_patches");
            if (has("allowSplit"))
                options.mAllowSplit = rOptions["allowSplit"].as<bool>();
            if (has("allowMerge"))
                options.mAllowMerge = rOptions["allowMerge"].as<bool>();
            if (has("prefix"))
                options.mPrefix = rOptions["prefix"].as<std::string>();
        }
        const meshioplusplus::RefinePatchesResult r =
            meshioplusplus::refine_patches(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        const std::pair<const char*, std::int64_t> counters[] = {
            {"numPatches", r.mNumPatches},   {"numIterations", r.mNumIterations},
            {"numSplits", r.mNumSplits},     {"numMerges", r.mNumMerges},
            {"numAbsorbed", r.mNumAbsorbed}, {"numPrimitive", r.mNumPrimitive},
            {"numFreeform", r.mNumFreeform}, {"numFacets", r.mNumFacets},
        };
        for (const auto& [name, value] : counters)
            out.set(name, static_cast<double>(value));
        out.set("tolerance", r.mTolerance);
        out.set("explainedAreaFraction", r.mExplainedAreaFraction);
        out.set("initialExplainedAreaFraction", r.mInitialExplainedAreaFraction);
        out.set("hausdorffMax", r.mHausdorffMax);
        out.set("hausdorffRms", r.mHausdorffRms);
        out.set("initialEnergy", r.mInitialEnergy);
        out.set("energy", r.mEnergy);
        out.set("stop", std::string(js_refine_stop_name(r.mStop)));
        return out;
    });
}

/**
 * @brief A CAD solid from the fitted patches of a closed skin: `fit_cad`. See
 * operations/fit_cad.hpp and doc/fit_cad.md. The full artifact links
 * OpenCASCADE; the lean one runs the kernel-free native backend (v17.9.0),
 * and `backend: 'occt'` throws there by name.
 *
 * @param rOptions `{stepPath, tolerance, exactEdges, types, meshDeflection,
 *   maxDemotionRounds, freeform, freeformDegree, freeformMaxControl,
 *   freeformSplit, fillets, threads, mergeFaces, backend, refineSegmentation,
 *   maxRefineIterations, refineEpsilon, normalWeight, allowMerge, allowSplit,
 *   ransacSeed, refineTolerance, relativeTolerance, freeformGeneral,
 *   freeformTolerance, freeformSmoothing, maxFreeformPoles,
 *   maxFreeformIterations, maxFreeformSplits, sewTolerance, extendSurfaces,
 *   snapJunctions, faceDeviation, the freeform-mode keys,
 *   constrainPrimitives, validationReport, validationAcceptance,
 *   freeformFitSchedule ('legacy' | 'continuation'), freeformObjective
 *   ('default' | 'pdm' | 'tdm' | 'sdm'), kinematicSurfaces and
 *   freeformG1Solve ('sweeps' | 'coupled')}`, every key optional;
 *   `types` is an array of `'plane'`, `'sphere'`, `'cylinder'`, `'cone'`,
 *   `'torus'`, `backend` one of `'auto'`, `'occt'`, `'native'`; the
 *   `refine*` keys, `normalWeight`, `allow*` and `ransacSeed` set
 *   `FitCadOptions::mRefine`, used when `refineSegmentation` is true; the
 *   rest set the `FitCadOptions` members of the same name (v17.11.0).
 * @return every `FitCadResult` counter in camelCase, `mesh` (the solid
 *   re-meshed, with the `fit_cad:*` cell data, and with `faceDeviation` the
 *   `fit_cad:face_hausdorff` and `fit_cad:face_rms` field data) and `info`
 *   (its B-rep, in CAD JSON's shape, for `writeMesh(path, mesh, 'cad_json',
 *   {info})`).
 */
val fit_cad_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FitCadOptions options;
        std::string step_path;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the fitCad options",
                                {"stepPath",
                                 "tolerance",
                                 "exactEdges",
                                 "types",
                                 "meshDeflection",
                                 "maxDemotionRounds",
                                 "freeform",
                                 "freeformDegree",
                                 "freeformMaxControl",
                                 "freeformSplit",
                                 "fillets",
                                 "threads",
                                 "mergeFaces",
                                 "backend",
                                 "refineSegmentation",
                                 "maxRefineIterations",
                                 "refineEpsilon",
                                 "normalWeight",
                                 "allowMerge",
                                 "allowSplit",
                                 "ransacSeed",
                                 "refineTolerance",
                                 "relativeTolerance",
                                 "freeformGeneral",
                                 "freeformTolerance",
                                 "freeformSmoothing",
                                 "maxFreeformPoles",
                                 "maxFreeformIterations",
                                 "maxFreeformSplits",
                                 "sewTolerance",
                                 "extendSurfaces",
                                 "snapJunctions",
                                 "faceDeviation",
                                 "freeformMode",
                                 "freeformParameterization",
                                 "extraordinaryVertex",
                                 "localRefine",
                                 "freeformG1ToleranceDeg",
                                 "freeformMaxControlPoints",
                                 "layoutTargetPatchSize",
                                 "layoutMaxValenceDeviation",
                                 "resegmentRounds",
                                 "layoutSnapToFeatures",
                                 "validateBySurfaceSampling",
                                 "constrainPrimitives",
                                 "validationReport",
                                 "validationAcceptance",
                                 "freeformFitSchedule",
                                 "freeformObjective",
                                 "kinematicSurfaces",
                                 "freeformG1Solve"});
            const auto has = [&](const char* pKey) {
                return rOptions.hasOwnProperty(pKey) && !rOptions[pKey].isUndefined();
            };
            if (has("stepPath"))
                step_path = rOptions["stepPath"].as<std::string>();
            if (has("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
            if (has("exactEdges"))
                options.mExactEdges = rOptions["exactEdges"].as<bool>();
            if (has("meshDeflection"))
                options.mMeshDeflection = rOptions["meshDeflection"].as<double>();
            if (has("maxDemotionRounds"))
                options.mMaxDemotionRounds =
                    static_cast<std::int64_t>(rOptions["maxDemotionRounds"].as<double>());
            if (has("freeform"))
                options.mFreeform = rOptions["freeform"].as<bool>();
            if (has("freeformDegree"))
                options.mFreeformDegree =
                    static_cast<std::int32_t>(rOptions["freeformDegree"].as<double>());
            if (has("freeformMaxControl"))
                options.mFreeformMaxControl =
                    static_cast<std::int64_t>(rOptions["freeformMaxControl"].as<double>());
            if (has("freeformSplit"))
                options.mFreeformSplit = rOptions["freeformSplit"].as<bool>();
            if (has("fillets"))
                options.mFillets = rOptions["fillets"].as<bool>();
            if (has("threads"))
                options.mThreads = rOptions["threads"].as<bool>();
            if (has("mergeFaces"))
                options.mMergeFaces = rOptions["mergeFaces"].as<bool>();
            if (has("backend")) {
                const std::string backend = rOptions["backend"].as<std::string>();
                if (backend == "auto")
                    options.mBackend = meshioplusplus::FitCadBackend::Auto;
                else if (backend == "occt")
                    options.mBackend = meshioplusplus::FitCadBackend::Occt;
                else if (backend == "native")
                    options.mBackend = meshioplusplus::FitCadBackend::Native;
                else
                    throw std::invalid_argument(
                        "meshio++: fit_cad: backend must be 'auto', 'occt' or 'native'");
            }
            if (has("types"))
                options.mTypes = js_fit_types(rOptions["types"], "fit_cad");
            if (has("refineSegmentation"))
                options.mRefineSegmentation = rOptions["refineSegmentation"].as<bool>();
            if (has("maxRefineIterations"))
                options.mRefine.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxRefineIterations"].as<double>());
            if (has("refineEpsilon"))
                options.mRefine.mEpsilon = rOptions["refineEpsilon"].as<double>();
            if (has("normalWeight"))
                options.mRefine.mNormalWeight = rOptions["normalWeight"].as<double>();
            if (has("allowMerge"))
                options.mRefine.mAllowMerge = rOptions["allowMerge"].as<bool>();
            if (has("allowSplit"))
                options.mRefine.mAllowSplit = rOptions["allowSplit"].as<bool>();
            if (has("ransacSeed"))
                options.mRefine.mRansacSeed = js_ransac_seed(rOptions["ransacSeed"], "fit_cad");
            if (has("refineTolerance"))
                options.mRefine.mTolerance = rOptions["refineTolerance"].as<double>();
            if (has("relativeTolerance"))
                options.mRefine.mRelative = rOptions["relativeTolerance"].as<bool>();
            if (has("freeformGeneral"))
                options.mFreeformGeneral = rOptions["freeformGeneral"].as<bool>();
            if (has("freeformTolerance"))
                options.mFreeformTolerance = rOptions["freeformTolerance"].as<double>();
            if (has("freeformSmoothing"))
                options.mFreeformSmoothing = rOptions["freeformSmoothing"].as<double>();
            if (has("maxFreeformPoles"))
                options.mMaxFreeformPoles =
                    static_cast<std::int64_t>(rOptions["maxFreeformPoles"].as<double>());
            if (has("maxFreeformIterations"))
                options.mMaxFreeformIterations =
                    static_cast<std::int64_t>(rOptions["maxFreeformIterations"].as<double>());
            if (has("maxFreeformSplits"))
                options.mMaxFreeformSplits =
                    static_cast<std::int64_t>(rOptions["maxFreeformSplits"].as<double>());
            if (has("sewTolerance"))
                options.mSewTolerance = rOptions["sewTolerance"].as<double>();
            if (has("extendSurfaces"))
                options.mExtendSurfaces = rOptions["extendSurfaces"].as<bool>();
            if (has("snapJunctions"))
                options.mSnapJunctions = rOptions["snapJunctions"].as<bool>();
            if (has("faceDeviation"))
                options.mFaceDeviation = rOptions["faceDeviation"].as<bool>();
            // The freeform modes (v17.12.0): keywords by position.
            const auto keyword = [&](const char* pKey, std::initializer_list<const char*> Words) {
                const std::string v = rOptions[pKey].as<std::string>();
                std::int32_t i = 0;
                std::string list;
                for (const char* w : Words) {
                    if (v == w)
                        return i;
                    list += (i ? ", '" : "'") + std::string(w) + "'";
                    ++i;
                }
                throw std::invalid_argument(std::string("meshio++: fit_cad: ") + pKey +
                                            " must be one of " + list);
            };
            if (has("freeformMode"))
                options.mFreeformMode = static_cast<meshioplusplus::FitCadFreeformMode>(
                    keyword("freeformMode", {"legacy", "adaptive", "network", "auto"}));
            if (has("freeformParameterization"))
                options.mFreeformParameterization =
                    static_cast<meshioplusplus::FitCadParameterization>(keyword(
                        "freeformParameterization", {"auto", "projection", "lscm", "harmonic"}));
            if (has("extraordinaryVertex"))
                options.mExtraordinaryVertex =
                    static_cast<meshioplusplus::FitCadExtraordinaryVertex>(
                        keyword("extraordinaryVertex", {"g0", "g1", "g1x", "g1xx"}));
            if (has("localRefine"))
                options.mLocalRefine = static_cast<meshioplusplus::FitCadLocalRefine>(
                    keyword("localRefine", {"knots", "thb"}));
            if (has("freeformFitSchedule"))
                options.mFreeformFitSchedule =
                    static_cast<meshioplusplus::FitCadFreeformFitSchedule>(
                        keyword("freeformFitSchedule", {"legacy", "continuation"}));
            if (has("freeformObjective"))
                options.mFreeformObjective = static_cast<meshioplusplus::FitCadFreeformObjective>(
                    keyword("freeformObjective", {"default", "pdm", "tdm", "sdm"}));
            if (has("freeformG1Solve"))
                options.mFreeformG1Solve = static_cast<meshioplusplus::FitCadNetworkG1Solve>(
                    keyword("freeformG1Solve", {"sweeps", "coupled"}));
            if (has("freeformG1ToleranceDeg"))
                options.mFreeformG1ToleranceDeg = rOptions["freeformG1ToleranceDeg"].as<double>();
            if (has("freeformMaxControlPoints"))
                options.mFreeformMaxControlPoints =
                    static_cast<std::int64_t>(rOptions["freeformMaxControlPoints"].as<double>());
            if (has("layoutTargetPatchSize"))
                options.mLayoutTargetPatchSize = rOptions["layoutTargetPatchSize"].as<double>();
            if (has("layoutMaxValenceDeviation"))
                options.mLayoutMaxValenceDeviation =
                    static_cast<std::int64_t>(rOptions["layoutMaxValenceDeviation"].as<double>());
            if (has("resegmentRounds"))
                options.mResegmentRounds =
                    static_cast<std::int64_t>(rOptions["resegmentRounds"].as<double>());
            if (has("layoutSnapToFeatures"))
                options.mLayoutSnapToFeatures = rOptions["layoutSnapToFeatures"].as<bool>();
            if (has("validateBySurfaceSampling"))
                options.mValidateBySurfaceSampling =
                    rOptions["validateBySurfaceSampling"].as<bool>();
            if (has("constrainPrimitives"))
                options.mConstrainPrimitives = rOptions["constrainPrimitives"].as<bool>();
            if (has("validationReport"))
                options.mValidationReport = rOptions["validationReport"].as<bool>();
            if (has("validationAcceptance"))
                options.mValidationAcceptance = rOptions["validationAcceptance"].as<bool>();
            if (has("kinematicSurfaces"))
                options.mKinematicSurfaces = rOptions["kinematicSurfaces"].as<bool>();
        }
        if (options.mBackend == meshioplusplus::FitCadBackend::Occt &&
            !meshioplusplus::fit_cad_has_occt())
            throw meshioplusplus::Unsupported(
                "meshio++: fitCad's OpenCASCADE backend needs the full artifact: "
                "loadMeshioPlusPlus({}, {full: true})");
        const meshioplusplus::FitCadResult r =
            meshioplusplus::fit_cad(val_to_mesh(rMeshObj), step_path, options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("valid", r.mValid);
        out.set("tolerance", r.mTolerance);
        out.set("volume", r.mVolume);
        out.set("skinVolume", r.mSkinVolume);
        out.set("volumeRatio", r.mVolumeRatio);
        out.set("maxDeviation", r.mMaxDeviation);
        const std::pair<const char*, std::int64_t> counters[] = {
            {"numFaces", r.mCounts.mNumFaces},
            {"numPlane", r.mCounts.mNumPlane},
            {"numSphere", r.mCounts.mNumSphere},
            {"numCylinder", r.mCounts.mNumCylinder},
            {"numCone", r.mCounts.mNumCone},
            {"numTorus", r.mCounts.mNumTorus},
            {"numFacetedFaces", r.mCounts.mNumFacetedFaces},
            {"numPatches", r.mCounts.mNumPatches},
            {"numDemoted", r.mCounts.mNumDemoted},
            {"numExactEdges", r.mNumExactEdges},
            {"numApproxEdges", r.mNumApproxEdges},
            {"numSolids", r.mNumSolids},
            {"numBspline", r.mNumBspline},
            {"numSplitPatches", r.mNumSplitPatches},
            {"numFillet", r.mNumFillet},
            {"numHelical", r.mNumHelical},
            {"numVariableFillet", r.mNumVariableFillet},
            {"numBlend", r.mNumBlend},
            {"numRoundedThread", r.mNumRoundedThread},
            {"numVertexBlend", r.mNumVertexBlend},
            {"numChamfer", r.mNumChamfer},
            {"numConicBlend", r.mNumConicBlend},
            {"numTaperedThread", r.mNumTaperedThread},
            {"numVariablePitchThread", r.mNumVariablePitchThread},
            {"refineIterations", r.mRefineIterations},
            {"numRefineSplits", r.mNumRefineSplits},
            {"numRefineMerges", r.mNumRefineMerges},
            {"numFreeformGeneral", r.mNumFreeformGeneral},
            {"numFreeformRefinements", r.mNumFreeformRefinements},
            {"numExtendedEdges", r.mNumExtendedEdges},
            {"numSnappedJunctions", r.mNumSnappedJunctions},
            {"numFreeformAdaptive", r.mNumFreeformAdaptive},
            {"numNetworkPatches", r.mNumNetworkPatches},
            {"numNetworkEdges", r.mNumNetworkEdges},
            {"numExtraordinaryVertices", r.mNumExtraordinaryVertices},
            {"numResegmented", r.mNumResegmented},
            {"numEscalations", r.mNumEscalations},
            {"numConstrainedPrimitives", r.mNumConstrainedPrimitives},
            {"numConstraintGroups", r.mNumConstraintGroups},
            {"totalFreeformControlPoints", r.mTotalFreeformControlPoints},
            {"numExtrusion", r.mNumExtrusion},
            {"numRevolution", r.mNumRevolution},
            {"numKinematicHelical", r.mNumKinematicHelical},
            {"numCoupledRegions", r.mNumCoupledRegions},
        };
        for (const auto& [name, value] : counters)
            out.set(name, static_cast<double>(value));
        // The refinement's report: false and zeros when it did not run.
        out.set("refined", r.mRefined);
        out.set("refinementKept", r.mRefinementKept);
        out.set("initialExplainedAreaFraction", r.mInitialExplainedAreaFraction);
        out.set("explainedAreaFraction", r.mExplainedAreaFraction);
        // The Phase 3 report (v17.11.0): zeros when an option is off, and the
        // Hausdorff distances NaN unless `faceDeviation` measured them.
        out.set("avgFreeformPoles", r.mAvgFreeformPoles);
        out.set("hausdorffMax", r.mHausdorffMax);
        out.set("hausdorffRms", r.mHausdorffRms);
        out.set("closed", r.mClosed);
        // The freeform-mode report (v17.12.0); `faces` outside the legacy mode.
        static const char* const kModes[] = {"legacy", "adaptive", "network", "auto"};
        static const char* const kParams[] = {"none", "plane",     "cylinder",
                                              "lscm", "meanValue", "square"};
        static const char* const kReasons[] = {"none",
                                               "paramNotInjective",
                                               "hausdorffExceeded",
                                               "trimFailed",
                                               "sewFailed",
                                               "brepCheckFailed",
                                               "tooSmall",
                                               "nonDisc",
                                               "kernelMeshCoarse",
                                               "budgetExceeded",
                                               "other"};
        out.set("brepChecked", r.mBrepChecked);
        out.set("freeformMode", std::string(kModes[static_cast<int>(r.mFreeformMode) & 3]));
        out.set("facetAreaFraction", r.mFacetAreaFraction);
        out.set("maxG1AngleDeg", r.mMaxG1AngleDeg);
        out.set("maxG1AngleAwayDeg", r.mMaxG1AngleAwayDeg);
        out.set("maxG1AngleAtEvDeg", r.mMaxG1AngleAtEvDeg);
        out.set("maxFreeformDistance", r.mMaxFreeformDistance);
        out.set("rmsFreeformDistance", r.mRmsFreeformDistance);
        // The validation report (unreleased): NaN and false unless
        // `validationReport` measured it.
        out.set("validationReported", r.mValidationReported);
        out.set("cadToMeshMax", r.mCadToMeshMax);
        out.set("cadToMeshP95", r.mCadToMeshP95);
        out.set("cadToMeshP99", r.mCadToMeshP99);
        out.set("meshToCadMax", r.mMeshToCadMax);
        out.set("meshToCadP95", r.mMeshToCadP95);
        out.set("meshToCadP99", r.mMeshToCadP99);
        out.set("normalDeviationMaxDeg", r.mNormalDeviationMaxDeg);
        out.set("normalDeviationP95Deg", r.mNormalDeviationP95Deg);
        out.set("stepRoundTripChecked", r.mStepRoundTripChecked);
        out.set("stepRoundTripValid", r.mStepRoundTripValid);
        out.set("stepRoundTripVolumeRatio", r.mStepRoundTripVolumeRatio);
        if (r.mFreeformMode != meshioplusplus::FitCadFreeformMode::Legacy) {
            val faces = val::array();
            for (std::size_t i = 0; i < r.mFaces.size(); ++i) {
                const meshioplusplus::FitCadFaceRecord& f = r.mFaces[i];
                val o = val::object();
                o.set("patch", static_cast<double>(f.mPatch));
                o.set("face", static_cast<double>(f.mFace));
                o.set("kind", static_cast<double>(f.mKind));
                o.set("paramMethod", std::string(kParams[static_cast<int>(f.mParamMethod)]));
                o.set("numCtrl", static_cast<double>(f.mNumControl));
                o.set("iterations", static_cast<double>(f.mIterations));
                o.set("refinements", static_cast<double>(f.mRefinements));
                o.set("maxDist", f.mMaxDist);
                o.set("rmsDist", f.mRmsDist);
                o.set("reverseMaxDist", f.mReverseMaxDist);
                o.set("maxG1AngleDeg", f.mMaxG1AngleDeg);
                o.set("escalationSteps", static_cast<double>(f.mEscalationSteps));
                o.set("demotionReason", std::string(kReasons[static_cast<int>(f.mDemotionReason)]));
                faces.set(static_cast<unsigned>(i), o);
            }
            out.set("faces", faces);
        }
        out.set("info", brep_info_to_val(r.mBrep));
        out.set(
            "backend",
            std::string(r.mBackend == meshioplusplus::FitCadBackend::Native ? "native" : "occt"));
        return out;
    });
}

// ---------------------------------------------------------------------
// The isogeometric layer (v16.43.0): `igaRefine`, `igaSample` and
// `igaEvaluate` act on the side-channel object `readMeshSelective(path,
// {info: true}).info` of an MFEM NURBS mesh (`format: 'mfem'`) or a B-rep
// (`format: 'cad_json'`). See operations/iga.hpp and doc/iga.md.
// ---------------------------------------------------------------------
std::int32_t iga_js_int(const val& rOptions, const char* pKey, std::int32_t Default) {
    if (rOptions.isUndefined() || rOptions.isNull() || !rOptions.hasOwnProperty(pKey))
        return Default;
    const double v = rOptions[pKey].as<double>();
    if (!std::isfinite(v) || v != std::floor(v) || std::fabs(v) > 1e9)
        throw std::invalid_argument(std::string("meshio++: iga: '") + pKey +
                                    "' must be an integer");
    return static_cast<std::int32_t>(v);
}

bool iga_js_bool(const val& rOptions, const char* pKey, bool Default) {
    if (rOptions.isUndefined() || rOptions.isNull() || !rOptions.hasOwnProperty(pKey))
        return Default;
    return rOptions[pKey].as<bool>();
}

// `{subdivisions, elevate}`: a number or an array of up to three numbers each.
std::array<std::int32_t, 3> iga_js_triple(const val& rOptions, const char* pKey,
                                          std::int32_t Default) {
    std::array<std::int32_t, 3> out{Default, Default, Default};
    if (rOptions.isUndefined() || rOptions.isNull() || !rOptions.hasOwnProperty(pKey))
        return out;
    const val v = rOptions[pKey];
    if (v.typeOf().as<std::string>() == "number") {
        out.fill(iga_js_int(rOptions, pKey, Default));
        return out;
    }
    const auto n = js_size(v["length"]);
    if (n < 1 || n > 3)
        throw std::invalid_argument(std::string("meshio++: iga: '") + pKey +
                                    "' must be a number or one to three numbers");
    for (std::size_t d = 0; d < 3; ++d)
        out[d] =
            static_cast<std::int32_t>(v[static_cast<unsigned>(std::min(d, n - 1))].as<double>());
    return out;
}

meshioplusplus::IgaSampleOptions iga_js_sample_options(const val& rOptions) {
    meshioplusplus::IgaSampleOptions so;
    so.mSubdivisions = iga_js_int(rOptions, "sampleSubdivisions", 0);
    so.mTrimSamples = iga_js_int(rOptions, "trimSamples", 16);
    so.mEdges = iga_js_bool(rOptions, "edges", true);
    so.mTrim = iga_js_bool(rOptions, "trim", true);
    return so;
}

std::string iga_js_format(const val& rInfo) {
    if (rInfo.isUndefined() || rInfo.isNull() || !rInfo.hasOwnProperty("format"))
        throw std::invalid_argument("meshio++: iga: the info object has no 'format'");
    const std::string f = rInfo["format"].as<std::string>();
    if (f != "mfem" && f != "cad_json")
        throw std::invalid_argument("meshio++: iga: a '" + f +
                                    "' side channel is not a NURBS model (mfem or cad_json)");
    return f;
}

val iga_refine_js(const val& rInfo, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const std::string fmt = iga_js_format(rInfo);
        meshioplusplus::IgaRefineOptions ro;
        ro.mSubdivisions = iga_js_triple(rOptions, "subdivisions", 1);
        ro.mElevate = iga_js_triple(rOptions, "elevate", 0);
        const meshioplusplus::IgaSampleOptions so = iga_js_sample_options(rOptions);
        val out = val::object();
        if (fmt == "mfem") {
            const meshioplusplus::NurbsInfo refined =
                meshioplusplus::iga_refine(val_to_nurbs_info(rInfo), ro);
            meshioplusplus::NurbsInfo mapped;
            out.set("mesh", mesh_to_val(meshioplusplus::iga_sample(refined, so, &mapped)));
            out.set("info", nurbs_info_to_val(mapped));
        } else {
            const meshioplusplus::BrepInfo refined =
                meshioplusplus::iga_refine(val_to_brep_info(rInfo), ro);
            out.set("mesh", mesh_to_val(meshioplusplus::iga_sample(refined, so)));
            out.set("info", brep_info_to_val(refined));
        }
        return out;
    });
}

val iga_sample_js(const val& rInfo, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const std::string fmt = iga_js_format(rInfo);
        const meshioplusplus::IgaSampleOptions so = iga_js_sample_options(rOptions);
        val out = val::object();
        if (fmt == "mfem") {
            meshioplusplus::NurbsInfo mapped;
            out.set("mesh",
                    mesh_to_val(meshioplusplus::iga_sample(val_to_nurbs_info(rInfo), so, &mapped)));
            out.set("info", nurbs_info_to_val(mapped));
        } else {
            const meshioplusplus::BrepInfo brep = val_to_brep_info(rInfo);
            out.set("mesh", mesh_to_val(meshioplusplus::iga_sample(brep, so)));
            out.set("info", brep_info_to_val(brep));
        }
        return out;
    });
}

// `igaClosestPoint(info, patch, points)`: the closest point of one patch (0-based)
// of an MFEM NURBS model to each query point (`points` flat, `spaceDim` numbers each).
val iga_closest_point_js(const val& rInfo, double patch, const val& rPoints) {
    return with_js_errors([&]() -> val {
        if (iga_js_format(rInfo) != "mfem")
            throw std::invalid_argument(
                "meshio++: iga: the closest point takes a NURBS model, not a B-rep");
        if (!std::isfinite(patch) || patch != std::floor(patch) || patch < 0)
            throw std::invalid_argument("meshio++: iga: patch must be a non-negative integer");
        const auto index = static_cast<std::size_t>(patch);
        const meshioplusplus::NurbsInfo nurbs = val_to_nurbs_info(rInfo);
        if (index >= nurbs.mPatches.size())
            throw std::invalid_argument("meshio++: iga: patch out of range");
        const std::size_t sdim = nurbs.mPatches[index].mControlPoints.Shape()[1];
        const NDArray points = nurbs_js_doubles(rPoints, sdim, "points");
        const meshioplusplus::IgaClosestPoint r =
            meshioplusplus::iga_closest_point(nurbs, index, points);
        val out = val::object();
        out.set("paramDim", static_cast<double>(cols_of(r.mParams)));
        out.set("spaceDim", static_cast<double>(sdim));
        out.set("params", ndarray_to_typed_array(r.mParams));
        out.set("points", ndarray_to_typed_array(r.mPoints));
        out.set("distances", ndarray_to_typed_array(r.mDistances));
        return out;
    });
}

// `igaRemoveKnots(info, options)`: knot removal on one patch (0-based) of an
// MFEM NURBS model; `options` is `{direction, knots, tolerance, patch,
// sampleSubdivisions}`. Returns `{mesh, info, report}`.
val iga_remove_knots_js(const val& rInfo, const val& rOptions) {
    return with_js_errors([&]() -> val {
        if (iga_js_format(rInfo) != "mfem")
            throw std::invalid_argument(
                "meshio++: iga: knot removal takes a NURBS model, not a B-rep");
        const std::int32_t direction = iga_js_int(rOptions, "direction", 0);
        const std::int32_t patch = iga_js_int(rOptions, "patch", 0);
        if (patch < 0)
            throw std::invalid_argument("meshio++: iga: the patch index is negative");
        double tolerance = 0.0;
        if (!rOptions.isUndefined() && !rOptions.isNull() && rOptions.hasOwnProperty("tolerance"))
            tolerance = rOptions["tolerance"].as<double>();
        std::vector<double> knots;
        if (!rOptions.isUndefined() && !rOptions.isNull() && rOptions.hasOwnProperty("knots")) {
            const val k = rOptions["knots"];
            const auto n = js_size(k["length"]);
            for (std::size_t i = 0; i < n; ++i)
                knots.push_back(k[static_cast<unsigned>(i)].as<double>());
        }
        const meshioplusplus::IgaSampleOptions so = iga_js_sample_options(rOptions);
        meshioplusplus::IgaRemoveKnotsReport report;
        const meshioplusplus::NurbsInfo reduced = meshioplusplus::iga_remove_knots(
            val_to_nurbs_info(rInfo), static_cast<std::size_t>(patch), direction, knots, tolerance,
            &report);
        meshioplusplus::NurbsInfo mapped;
        val out = val::object();
        out.set("mesh", mesh_to_val(meshioplusplus::iga_sample(reduced, so, &mapped)));
        out.set("info", nurbs_info_to_val(mapped));
        val rep = val::object();
        val rk = val::array(), rq = val::array(), rr = val::array();
        for (std::size_t i = 0; i < report.mKnots.size(); ++i) {
            rk.call<void>("push", report.mKnots[i]);
            rq.call<void>("push", static_cast<int>(report.mRequested[i]));
            rr.call<void>("push", static_cast<int>(report.mRemoved[i]));
        }
        rep.set("knots", rk);
        rep.set("requested", rq);
        rep.set("removed", rr);
        rep.set("numRemoved", static_cast<int>(report.mNumRemoved));
        out.set("report", rep);
        return out;
    });
}

// `igaBezierExtract(info, patch)`: one patch (0-based) of an MFEM NURBS model as
// VTK Bezier cells (operations/iga.hpp `iga_bezier_extract`).
val iga_bezier_extract_js(const val& rInfo, int Patch) {
    return with_js_errors([&]() -> val {
        if (iga_js_format(rInfo) != "mfem")
            throw std::invalid_argument(
                "meshio++: iga: Bezier extraction takes a NURBS model, not a B-rep");
        if (Patch < 0)
            throw std::invalid_argument("meshio++: iga: the patch index is negative");
        return mesh_to_val(meshioplusplus::iga_bezier_extract(val_to_nurbs_info(rInfo),
                                                              static_cast<std::size_t>(Patch)));
    });
}

// Mesh generation from CAD (v17.13.0): `meshCadSurface` triangulates the faces
// of the B-rep side-channel object `readMeshSelective(path, {info: true}).info`
// of a Kratos CAD JSON file (or STEP/IGES in the full build). See
// operations/mesh_cad.hpp and doc/mesh_cad.md.
val mesh_cad_surface_js(const val& rInfo, const val& rOptions) {
    return with_js_errors([&]() -> val {
        if (rInfo.isUndefined() || rInfo.isNull() || !rInfo.hasOwnProperty("faces"))
            throw std::invalid_argument(
                "meshio++: mesh_cad_surface: the info object is not a B-rep (no 'faces')");
        if (rOptions.isUndefined() || rOptions.isNull())
            throw std::invalid_argument(
                "meshio++: mesh_cad_surface: the options need 'targetSize'");
        check_settings_keys(rOptions, "the meshCadSurface options",
                            {"targetSize",
                             "maxChordalDeviation",
                             "minPointsPerEdge",
                             "tolerance",
                             "recordFaceIds",
                             "edges",
                             "matchUnreferencedTrims",
                             "strict",
                             "maxPoints",
                             "minAngle",
                             "smoothIterations",
                             "smoothMethod",
                             "order",
                             "grading",
                             "curvatureDeviation",
                             "cellsAcrossGaps",
                             "poleRings",
                             "faceSizes",
                             "edgeSizes",
                             "background",
                             "backgroundArray",
                             "metric",
                             "virtualEdges",
                             "reparamConditionNumber",
                             "modelTolerances",
                             "virtualFaces",
                             "lopCorners",
                             "metricBackground",
                             "metricArray",
                             "metricError",
                             "untangle",
                             "quads",
                             "quadPairs"});
        const auto has = [&](const char* pKey) {
            return rOptions.hasOwnProperty(pKey) && !rOptions[pKey].isUndefined() &&
                   !rOptions[pKey].isNull();
        };
        meshioplusplus::MeshCadSurfaceOptions o;
        if (has("targetSize"))
            o.mTargetSize = rOptions["targetSize"].as<double>();
        if (has("maxChordalDeviation"))
            o.mMaxChordalDeviation = rOptions["maxChordalDeviation"].as<double>();
        if (has("minPointsPerEdge"))
            o.mMinPointsPerEdge =
                static_cast<std::int64_t>(rOptions["minPointsPerEdge"].as<double>());
        if (has("tolerance"))
            o.mGeometricTolerance = rOptions["tolerance"].as<double>();
        if (has("recordFaceIds"))
            o.mRecordFaceIds = rOptions["recordFaceIds"].as<bool>();
        if (has("edges"))
            o.mEdges = rOptions["edges"].as<bool>();
        if (has("matchUnreferencedTrims"))
            o.mMatchUnreferencedTrims = rOptions["matchUnreferencedTrims"].as<bool>();
        if (has("strict"))
            o.mStrict = rOptions["strict"].as<bool>();
        if (has("maxPoints"))
            o.mMaxPoints = static_cast<std::int64_t>(rOptions["maxPoints"].as<double>());
        if (has("minAngle"))
            o.mMinAngleDeg = rOptions["minAngle"].as<double>();
        if (has("smoothIterations"))
            o.mSmoothIterations =
                static_cast<std::int64_t>(rOptions["smoothIterations"].as<double>());
        if (has("smoothMethod")) {
            const std::string m = rOptions["smoothMethod"].as<std::string>();
            if (m == "laplacian")
                o.mSmoothMethod = meshioplusplus::MeshCadSmoothing::Laplacian;
            else if (m == "odt")
                o.mSmoothMethod = meshioplusplus::MeshCadSmoothing::Odt;
            else
                throw std::invalid_argument(
                    "meshio++: mesh_cad_surface: smoothMethod must be 'laplacian' or 'odt'");
        }
        if (has("order")) {
            const double order = rOptions["order"].as<double>();
            if (order != 1.0 && order != 2.0 && order != 3.0)
                throw std::invalid_argument("meshio++: mesh_cad_surface: order must be 1, 2 or 3");
            o.mOrder = static_cast<std::int32_t>(order);
        }
        if (has("grading"))
            o.mGrading = rOptions["grading"].as<double>();
        if (has("curvatureDeviation"))
            o.mCurvatureDeviation = rOptions["curvatureDeviation"].as<double>();
        if (has("cellsAcrossGaps"))
            o.mCellsAcrossGaps = rOptions["cellsAcrossGaps"].as<double>();
        if (has("poleRings"))
            o.mPoleRings = static_cast<std::int32_t>(rOptions["poleRings"].as<double>());
        if (has("metric")) {
            const std::string m = rOptions["metric"].as<std::string>();
            if (m == "mean")
                o.mMetric = meshioplusplus::MeshCadMetric::Mean;
            else if (m == "varying")
                o.mMetric = meshioplusplus::MeshCadMetric::Varying;
            else
                throw std::invalid_argument(
                    "meshio++: mesh_cad_surface: metric must be 'mean' or 'varying'");
        }
        // Given sizes (v17.19.0): an object {index: size} (0-based indices).
        meshioplusplus::MeshCadSizeSources sources;
        const auto pairs = [&](const char* pKey) {
            std::vector<std::pair<std::int64_t, double>> v;
            if (!has(pKey))
                return v;
            const val keys = val::global("Object").call<val>("keys", rOptions[pKey]);
            const unsigned n = keys["length"].as<unsigned>();
            for (unsigned i = 0; i < n; ++i) {
                const std::string k = keys[i].as<std::string>();
                v.emplace_back(std::stoll(k), rOptions[pKey][k].as<double>());
            }
            return v;
        };
        sources.mFaceSizes = pairs("faceSizes");
        sources.mEdgeSizes = pairs("edgeSizes");
        if (has("virtualEdges"))
            sources.mVirtualEdges = rOptions["virtualEdges"].as<bool>();
        meshioplusplus::Mesh background;
        if (has("background")) {
            background = val_to_mesh(rOptions["background"]);
            sources.pBackground = &background;
            sources.mBackgroundArray =
                has("backgroundArray") ? rOptions["backgroundArray"].as<std::string>() : "size";
        }
        // A metric from a field's Hessian (roadmap 6.10.2).
        meshioplusplus::Mesh metric_background;
        if (has("metricBackground")) {
            metric_background = val_to_mesh(rOptions["metricBackground"]);
            sources.pMetricBackground = &metric_background;
        }
        if (has("metricArray"))
            sources.mMetricArray = rOptions["metricArray"].as<std::string>();
        if (has("metricError"))
            sources.mMetricError = rOptions["metricError"].as<double>();
        // v17.20.0: the reparametrisation, model tolerances and virtual faces.
        if (has("reparamConditionNumber"))
            o.mReparamConditionNumber = rOptions["reparamConditionNumber"].as<double>();
        meshioplusplus::MeshCadSurfaceExtras extras;
        if (has("modelTolerances"))
            extras.mModelTolerances = rOptions["modelTolerances"].as<bool>();
        if (has("virtualFaces"))
            extras.mVirtualFaces = rOptions["virtualFaces"].as<bool>();
        if (has("lopCorners"))
            extras.mLopCorners = rOptions["lopCorners"].as<bool>();
        // Roadmap 6.6.3 and 6.8.
        if (has("untangle"))
            extras.mUntangle = rOptions["untangle"].as<bool>();
        if (has("quads")) {
            const std::string q = rOptions["quads"].as<std::string>();
            if (q == "none")
                extras.mQuads = meshioplusplus::MeshCadQuads::None;
            else if (q == "dominant")
                extras.mQuads = meshioplusplus::MeshCadQuads::Dominant;
            else if (q == "all")
                extras.mQuads = meshioplusplus::MeshCadQuads::All;
            else
                throw std::invalid_argument(
                    "meshio++: mesh_cad_surface: quads must be 'none', 'dominant' or 'all'");
        }
        // Roadmap 6.8.1.
        if (has("quadPairs")) {
            const std::string q = rOptions["quadPairs"].as<std::string>();
            if (q == "matching")
                extras.mQuadPairs = meshioplusplus::MeshCadQuadPairs::Matching;
            else if (q == "greedy")
                extras.mQuadPairs = meshioplusplus::MeshCadQuadPairs::Greedy;
            else
                throw std::invalid_argument(
                    "meshio++: mesh_cad_surface: quadPairs must be 'matching' or 'greedy'");
        }
        meshioplusplus::MeshCadSizeReport size_report;
        meshioplusplus::MeshCadSurfaceExtrasReport extras_report;
        meshioplusplus::MeshCadSurfaceResult r = meshioplusplus::mesh_cad_surface(
            val_to_brep_info(rInfo), o, sources, extras, &size_report, &extras_report);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numPoints", static_cast<double>(r.mNumPoints));
        out.set("numTriangles", static_cast<double>(r.mNumTriangles));
        out.set("numEdgeSegments", static_cast<double>(r.mNumEdgeSegments));
        out.set("numFaces", static_cast<double>(r.mNumFaces));
        out.set("numFailed", static_cast<double>(r.mNumFailed));
        out.set("numEdges", static_cast<double>(r.mNumEdges));
        out.set("numOpenEdges", static_cast<double>(r.mNumOpenEdges));
        out.set("numNonManifoldEdges", static_cast<double>(r.mNumNonManifoldEdges));
        out.set("numMisorientedEdges", static_cast<double>(r.mNumMisorientedEdges));
        out.set("numDegenerateDropped", static_cast<double>(r.mNumDegenerateDropped));
        out.set("tolerance", r.mTolerance);
        out.set("minAngleDeg", r.mMinAngleDeg);
        out.set("maxAngleDeg", r.mMaxAngleDeg);
        out.set("minEdge", r.mMinEdge);
        out.set("maxEdge", r.mMaxEdge);
        out.set("maxEdgeGap", r.mMaxEdgeGap);
        val faces = val::array();
        for (std::size_t i = 0; i < r.mFaces.size(); ++i) {
            const meshioplusplus::MeshCadFaceRecord& f = r.mFaces[i];
            val d = val::object();
            d.set("face", static_cast<double>(f.mFace));
            d.set("id", static_cast<double>(f.mId));
            d.set("status", std::string(meshioplusplus::mesh_cad_face_status_name(f.mStatus)));
            d.set("reason", f.mReason);
            d.set("numTriangles", static_cast<double>(f.mNumTriangles));
            d.set("numInteriorPoints", static_cast<double>(f.mNumInteriorPoints));
            d.set("numDegenerateDropped", static_cast<double>(f.mNumDegenerateDropped));
            d.set("minAngleDeg", f.mMinAngleDeg);
            d.set("maxAngleDeg", f.mMaxAngleDeg);
            d.set("minEdge", f.mMinEdge);
            d.set("maxEdge", f.mMaxEdge);
            d.set("numRefinementPoints", static_cast<double>(f.mNumRefinementPoints));
            d.set("numSmoothed", static_cast<double>(f.mNumSmoothed));
            d.set("minInputAngleDeg", f.mMinInputAngleDeg);
            d.set("belowBound", f.mBelowBound);
            d.set("boundDeg", f.mBoundDeg);
            val corners = val::array();
            for (std::size_t k = 0; k < f.mSmallAngleCorners.size(); ++k) {
                const meshioplusplus::MeshCadCorner& c = f.mSmallAngleCorners[k];
                val cv = val::object();
                cv.set("face", static_cast<double>(c.mFace));
                cv.set("point", static_cast<double>(c.mPoint));
                cv.set("u", c.mU);
                cv.set("v", c.mV);
                val x = val::array();
                for (unsigned j = 0; j < 3; ++j)
                    x.set(j, c.mX[j]);
                cv.set("x", x);
                cv.set("angleDeg", c.mAngleDeg);
                cv.set("minForcedDeg", c.mMinForcedDeg);
                cv.set("reach", c.mReach);
                cv.set("pole", c.mPole);
                corners.set(static_cast<unsigned>(k), cv);
            }
            d.set("corners", corners);
            val limits = val::array();
            if (i < size_report.mLimitedByEdges.size())
                for (std::size_t k = 0; k < size_report.mLimitedByEdges[i].size(); ++k)
                    limits.set(static_cast<unsigned>(k),
                               static_cast<double>(size_report.mLimitedByEdges[i][k]));
            d.set("limitedByEdges", limits);
            faces.set(static_cast<unsigned>(i), d);
        }
        out.set("faces", faces);
        out.set("numRefinementPoints", static_cast<double>(r.mNumRefinementPoints));
        out.set("numFacesBelowBound", static_cast<double>(r.mNumFacesBelowBound));
        out.set("numSmoothed", static_cast<double>(r.mNumSmoothed));
        out.set("numCurvedStraightened", static_cast<double>(r.mNumCurvedStraightened));
        val histogram = val::array();
        for (std::size_t b = 0; b < r.mAngleHistogram.size(); ++b)
            histogram.set(static_cast<unsigned>(b), static_cast<double>(r.mAngleHistogram[b]));
        out.set("angleHistogram", histogram);
        val warnings = val::array();
        for (std::size_t i = 0; i < r.mWarnings.size(); ++i)
            warnings.set(static_cast<unsigned>(i), r.mWarnings[i]);
        out.set("warnings", warnings);
        val virtual_edges = val::array();
        for (std::size_t i = 0; i < size_report.mVirtualEdges.size(); ++i) {
            val chain = val::array();
            for (std::size_t k = 0; k < size_report.mVirtualEdges[i].size(); ++k)
                chain.set(static_cast<unsigned>(k),
                          static_cast<double>(size_report.mVirtualEdges[i][k]));
            virtual_edges.set(static_cast<unsigned>(i), chain);
        }
        out.set("virtualEdges", virtual_edges);
        val reparametrised = val::array();
        for (std::size_t i = 0; i < extras_report.mReparametrised.size(); ++i) {
            const auto& r_f = extras_report.mReparametrised[i];
            val d = val::object();
            d.set("face", static_cast<double>(r_f.mFace));
            d.set("conditionNumber", r_f.mConditionNumber);
            d.set("conditionNumberDisc", r_f.mConditionNumberDisc);
            d.set("taken", r_f.mTaken);
            d.set("method", std::string(r_f.mMethod == 1   ? "conformal"
                                        : r_f.mMethod == 2 ? "mean_value"
                                        : r_f.mMethod == 3 ? "annulus"
                                                           : "none"));
            d.set("reason", r_f.mReason);
            reparametrised.set(static_cast<unsigned>(i), d);
        }
        out.set("reparametrised", reparametrised);
        val merged = val::array();
        for (std::size_t i = 0; i < extras_report.mMergedFaces.size(); ++i) {
            const auto& r_m = extras_report.mMergedFaces[i];
            val d = val::object();
            d.set("sliver", static_cast<double>(r_m.mSliver));
            d.set("host", static_cast<double>(r_m.mHost));
            d.set("width", r_m.mWidth);
            val shared = val::array();
            for (std::size_t k = 0; k < r_m.mEdges.size(); ++k)
                shared.set(static_cast<unsigned>(k), static_cast<double>(r_m.mEdges[k]));
            d.set("edges", shared);
            d.set("merged", r_m.mMerged);
            d.set("reason", r_m.mReason);
            merged.set(static_cast<unsigned>(i), d);
        }
        out.set("mergedFaces", merged);
        val tolerance_uses = val::array();
        for (std::size_t i = 0; i < extras_report.mToleranceUses.size(); ++i) {
            const auto& r_t = extras_report.mToleranceUses[i];
            val d = val::object();
            d.set("edge", static_cast<double>(r_t.mEdge));
            d.set("declared", r_t.mDeclared);
            d.set("gap", r_t.mGap);
            d.set("where", r_t.mWhere);
            tolerance_uses.set(static_cast<unsigned>(i), d);
        }
        out.set("toleranceUses", tolerance_uses);
        val lopped = val::array();
        for (std::size_t i = 0; i < extras_report.mLoppedCorners.size(); ++i) {
            const auto& r_c = extras_report.mLoppedCorners[i];
            val d = val::object();
            d.set("face", static_cast<double>(r_c.mFace));
            d.set("point", static_cast<double>(r_c.mPoint));
            d.set("angleDeg", r_c.mAngleDeg);
            d.set("lfs0", r_c.mLfs0);
            d.set("lopRadius", r_c.mLopRadius);
            d.set("turningDeg", r_c.mTurningDeg);
            d.set("statedBoundDeg", r_c.mStatedBoundDeg);
            d.set("numForced", static_cast<double>(r_c.mNumForced));
            d.set("minForcedDeg", r_c.mMinForcedDeg);
            d.set("withinTwoRadii", r_c.mWithinTwoRadii);
            d.set("guaranteed", r_c.mGuaranteed);
            d.set("reason", r_c.mReason);
            lopped.set(static_cast<unsigned>(i), d);
        }
        out.set("loppedCorners", lopped);
        out.set("numUntangled", static_cast<double>(extras_report.mNumUntangled));
        out.set("numQuads", static_cast<double>(extras_report.mNumQuads));
        out.set("numLeftoverTriangles", static_cast<double>(extras_report.mNumLeftoverTriangles));
        out.set("minQuadScaledJacobian", extras_report.mMinQuadScaledJacobian);
        out.set("minMetricAngle", extras_report.mMinMetricAngleDeg);
        return out;
    });
}

val iga_evaluate_js(const val& rInfo, double patch, const val& rParams, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const std::string fmt = iga_js_format(rInfo);
        if (!std::isfinite(patch) || patch != std::floor(patch) || patch < 0)
            throw std::invalid_argument("meshio++: iga: patch must be a non-negative integer");
        const std::int32_t derivatives = iga_js_int(rOptions, "derivatives", 0);
        const std::int32_t trim_samples = iga_js_int(rOptions, "trimSamples", 16);
        const auto index = static_cast<std::size_t>(patch);
        // `params`: a flat array/typed array, `d` numbers per point.
        const std::size_t dim =
            fmt == "mfem" ? 0 : 2;  // an mfem patch's own dimension is read below
        meshioplusplus::NurbsInfo nurbs;
        meshioplusplus::BrepInfo brep;
        std::size_t d = dim;
        if (fmt == "mfem") {
            nurbs = val_to_nurbs_info(rInfo);
            if (index >= nurbs.mPatches.size())
                throw std::invalid_argument("meshio++: iga: patch out of range");
            d = nurbs.mPatches[index].mDegrees.size();
        } else {
            brep = val_to_brep_info(rInfo);
        }
        const NDArray params = nurbs_js_doubles(rParams, d, "params");
        meshioplusplus::IgaEvaluation e =
            fmt == "mfem"
                ? meshioplusplus::iga_evaluate(nurbs, index, params, derivatives)
                : meshioplusplus::iga_evaluate(brep, index, params, derivatives, trim_samples);
        val out = val::object();
        out.set("spaceDim", static_cast<double>(cols_of(e.mPoints)));
        out.set("points", ndarray_to_typed_array(e.mPoints));
        val fields = val::array();
        val comps = val::array();
        for (const NDArray& f : e.mFields) {
            fields.call<void>("push", ndarray_to_typed_array(f));
            comps.call<void>("push", static_cast<double>(cols_of(f)));
        }
        out.set("fields", fields);
        out.set("fieldComponents", comps);
        if (e.mDerivatives.Size())
            out.set("derivatives", ndarray_to_typed_array(e.mDerivatives));
        if (e.mNormals.Size())
            out.set("normals", ndarray_to_typed_array(e.mNormals));
        if (e.mSecondDerivatives.Size())
            out.set("secondDerivatives", ndarray_to_typed_array(e.mSecondDerivatives));
        if (fmt == "cad_json")
            out.set("inside", ndarray_to_typed_array(e.mInside));
        return out;
    });
}

/**
 * @brief Isoparametric tessellation of curved (quadratic) cells. See
 * operations/tessellate.hpp.
 */
val tessellate_js(const val& rMeshObj, double levels, bool curved, bool fields,
                  bool recordStencil) {
    return with_js_errors([&]() -> val {
        // A non-integer count would truncate silently, and a NaN, infinite or
        // huge one is undefined behaviour in the cast below; the core range
        // check (0..20) handles the rest.
        if (!std::isfinite(levels) || levels != std::floor(levels) ||
            std::fabs(levels) > 9007199254740992.0)
            throw std::invalid_argument("meshio++: tessellate: levels must be an integer");
        meshioplusplus::TessellateOptions options;
        options.mLevels = static_cast<std::int64_t>(levels);
        options.mCurved = curved;
        options.mFields = fields;
        options.mRecordStencil = recordStencil;
        meshioplusplus::TessellateResult r =
            meshioplusplus::tessellate(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numSourcePoints", static_cast<double>(r.mNumSourcePoints));
        out.set("numSourceCells", static_cast<double>(r.mNumSourceCells));
        out.set("numCurvedSourceCells", static_cast<double>(r.mNumCurvedSourceCells));
        out.set("numPassThroughSourceCells", static_cast<double>(r.mNumPassThroughSourceCells));
        out.set("numPoints", static_cast<double>(r.mNumPoints));
        out.set("numCells", static_cast<double>(r.mNumCells));
        out.set("numBoundaryFacets", static_cast<double>(r.mNumBoundaryFacets));
        out.set("numInteriorFacets", static_cast<double>(r.mNumInteriorFacets));
        out.set("numFacetsWithBadCount", static_cast<double>(r.mNumFacetsWithBadCount));
        return out;
    });
}

// ---------------------------------------------------------------------
// Software rendering (v16.33.0, field rendering v16.34.0): a deterministic
// rasterizer that needs no WebGL (a server-side preview, a Node script). The
// options travel as one JS object with the camelCase names of the TypeScript
// `RenderOptions`; an unknown key is an error naming the ones that exist, so a
// typo never silently does nothing. The graphics-protocol encodings and the
// terminal loop are CLI features and are not exported here.
// ---------------------------------------------------------------------
meshioplusplus::RenderColor js_render_color(const val& rV, const std::string& rKey) {
    auto channel = [&](double c) {
        if (!(c >= 0.0 && c <= 255.0))
            throw std::invalid_argument("meshio++: render: '" + rKey +
                                        "' channels must lie in 0-255");
        return static_cast<std::uint8_t>(c);
    };
    if (rV.typeOf().as<std::string>() == "number") {
        const double v = rV.as<double>();
        if (!(v >= 0.0 && v <= 4294967295.0))
            throw std::invalid_argument("meshio++: render: '" + rKey +
                                        "' must lie in [0, 2^32 - 1]");
        const std::uint32_t u = static_cast<std::uint32_t>(v);
        return {static_cast<std::uint8_t>(u >> 24), static_cast<std::uint8_t>(u >> 16),
                static_cast<std::uint8_t>(u >> 8), static_cast<std::uint8_t>(u)};
    }
    const unsigned n = rV["length"].as<unsigned>();
    if (n != 3 && n != 4)
        throw std::invalid_argument("meshio++: render: '" + rKey +
                                    "' must be 0xRRGGBBAA or [r, g, b, a?]");
    meshioplusplus::RenderColor c = {0, 0, 0, 255};
    for (unsigned k = 0; k < n; ++k)
        c[k] = channel(rV[k].as<double>());
    return c;
}

std::vector<double> js_number_list(const val& rV) {
    std::vector<double> out;
    const unsigned n = rV["length"].as<unsigned>();
    for (unsigned k = 0; k < n; ++k)
        out.push_back(rV[k].as<double>());
    return out;
}

meshioplusplus::RenderOptions js_render_options(const val& rOpts) {
    static const char* const kKnown[] = {
        "width",        "height",        "pixelAspect",  "supersample",    "azimuth",
        "elevation",    "roll",          "view",         "projection",     "fov",
        "zoom",         "pan",           "shading",      "twoSided",       "ambient",
        "lightDir",     "splitAngle",    "edges",        "featureAngle",   "edgeColor",
        "fillColor",    "lineColor",     "background",   "pointRadius",    "colorBy",
        "component",    "cmap",          "vmin",         "vmax",           "nanColor",
        "colorbar",     "axes",          "scaleBar",     "reduce",         "expr",
        "clip",         "symmetric",     "scale",        "scaleThreshold", "categorical",
        "colorRegions", "categoryEdges", "isolines",     "isoLevels",      "isoColor",
        "vectors",      "vectorCount",   "vectorLength", "vectorColor",    "warp",
        "warpScale",    "warpOutline",   "outlineColor", "diagnostic",     "qualityMetric",
        "cutaway",      "cutawayTint",   "streamlines",  "streamSeeds",    "streamLength",
        "streamColor"};
    meshioplusplus::RenderOptions o;
    if (rOpts.isUndefined() || rOpts.isNull())
        return o;
    const val keys = val::global("Object").call<val>("keys", rOpts);
    const unsigned num_keys = keys["length"].as<unsigned>();
    for (unsigned i = 0; i < num_keys; ++i) {
        const std::string key = keys[i].as<std::string>();
        const val v = rOpts[key];
        if (v.isUndefined() || v.isNull())
            continue;
        bool known = false;
        for (const char* k : kKnown)
            known = known || key == k;
        if (!known) {
            std::string names;
            for (const char* k : kKnown)
                names += (names.empty() ? "" : ", ") + std::string(k);
            throw std::invalid_argument("meshio++: render: unknown option '" + key +
                                        "' (expected one of: " + names + ")");
        }
        auto str = [&]() { return v.as<std::string>(); };
        auto num = [&]() { return v.as<double>(); };
        auto flag = [&]() { return v.as<bool>(); };
        auto choice = [&](const std::vector<std::string>& rNames) {
            const std::string name = str();
            for (std::size_t k = 0; k < rNames.size(); ++k)
                if (rNames[k] == name)
                    return static_cast<int>(k);
            std::string all;
            for (const std::string& n : rNames)
                all += (all.empty() ? "" : ", ") + n;
            throw std::invalid_argument("meshio++: render: " + key + " must be one of " + all +
                                        ", not '" + name + "'");
        };
        if (key == "width")
            o.mWidth = static_cast<int>(num());
        else if (key == "height")
            o.mHeight = static_cast<int>(num());
        else if (key == "pixelAspect")
            o.mPixelAspect = num();
        else if (key == "supersample")
            o.mSupersample = static_cast<int>(num());
        else if (key == "azimuth")
            o.mAzimuth = num();
        else if (key == "elevation")
            o.mElevation = num();
        else if (key == "roll")
            o.mRoll = num();
        else if (key == "view")
            o.mView = str();
        else if (key == "projection")
            o.mProjection = choice({"orthographic", "perspective"}) == 1
                                ? meshioplusplus::RenderProjection::Perspective
                                : meshioplusplus::RenderProjection::Orthographic;
        else if (key == "fov")
            o.mFovDeg = num();
        else if (key == "zoom")
            o.mZoom = num();
        else if (key == "pan") {
            const std::vector<double> pan = js_number_list(v);
            if (pan.size() != 2)
                throw std::invalid_argument("meshio++: render: pan must be [x, y]");
            o.mPanX = pan[0];
            o.mPanY = pan[1];
        } else if (key == "shading")
            o.mShading =
                static_cast<meshioplusplus::RenderShading>(choice({"none", "flat", "smooth"}));
        else if (key == "twoSided")
            o.mTwoSided = flag();
        else if (key == "ambient")
            o.mAmbient = num();
        else if (key == "lightDir") {
            const std::vector<double> d = js_number_list(v);
            if (d.size() != 3)
                throw std::invalid_argument("meshio++: render: lightDir must be [x, y, z]");
            o.mLightDir = {d[0], d[1], d[2]};
        } else if (key == "splitAngle")
            o.mSplitAngle = num();
        else if (key == "edges")
            o.mEdges = static_cast<meshioplusplus::RenderEdges>(choice({"none", "all", "feature"}));
        else if (key == "featureAngle")
            o.mFeatureAngle = num();
        else if (key == "edgeColor")
            o.mEdgeColor = js_render_color(v, key);
        else if (key == "fillColor")
            o.mFillColor = js_render_color(v, key);
        else if (key == "lineColor")
            o.mLineColor = js_render_color(v, key);
        else if (key == "background")
            o.mBackground = js_render_color(v, key);
        else if (key == "pointRadius")
            o.mPointRadius = num();
        else if (key == "colorBy")
            o.mColorBy = str();
        else if (key == "component")
            o.mComponent = static_cast<int>(num());
        else if (key == "cmap")
            o.mCmap = str();
        else if (key == "vmin")
            o.mVMin = num();
        else if (key == "vmax")
            o.mVMax = num();
        else if (key == "nanColor")
            o.mNanColor = js_render_color(v, key);
        else if (key == "colorbar")
            o.mColorbar = flag();
        else if (key == "axes")
            o.mAxes = flag();
        else if (key == "scaleBar")
            o.mScaleBar = flag();
        else if (key == "reduce")
            o.mReduce = str();
        else if (key == "expr")
            o.mExpr = str();
        else if (key == "clip") {
            if (v["length"].as<unsigned>() != 2)
                throw std::invalid_argument(
                    "meshio++: render: clip must be [low, high] percentiles; "
                    "null for either end");
            if (!v[0].isNull() && !v[0].isUndefined())
                o.mClipLow = v[0].as<double>();
            if (!v[1].isNull() && !v[1].isUndefined())
                o.mClipHigh = v[1].as<double>();
        } else if (key == "symmetric")
            o.mSymmetric = flag();
        else if (key == "scale")
            o.mScale =
                static_cast<meshioplusplus::RenderScale>(choice({"linear", "log", "symlog"}));
        else if (key == "scaleThreshold")
            o.mScaleThreshold = num();
        else if (key == "categorical")
            o.mCategorical = flag();
        else if (key == "colorRegions")
            o.mColorRegions = flag();
        else if (key == "categoryEdges")
            o.mCategoryEdges = flag();
        else if (key == "isolines")
            o.mIsolines = static_cast<std::int32_t>(num());
        else if (key == "isoLevels")
            o.mIsoLevels = js_number_list(v);
        else if (key == "isoColor")
            o.mIsoColor = js_render_color(v, key);
        else if (key == "vectors")
            o.mVectors = str();
        else if (key == "vectorCount")
            o.mVectorCount = static_cast<std::int32_t>(num());
        else if (key == "vectorLength")
            o.mVectorLength = num();
        else if (key == "vectorColor")
            o.mVectorColor = js_render_color(v, key);
        else if (key == "warp")
            o.mWarp = str();
        else if (key == "warpScale")
            o.mWarpScale = num();
        else if (key == "warpOutline")
            o.mWarpOutline = flag();
        else if (key == "outlineColor")
            o.mOutlineColor = js_render_color(v, key);
        else if (key == "diagnostic")
            o.mDiagnostic = static_cast<meshioplusplus::RenderDiagnostic>(
                choice({"none", "quality", "inverted", "degenerate", "orientation", "free_edges",
                        "edge_length"}));
        else if (key == "qualityMetric")
            o.mQualityMetric = str();
        else if (key == "cutaway") {
            // One plane as six numbers, or an array of up to two such arrays.
            std::vector<std::vector<double>> planes;
            if (v["length"].as<unsigned>() > 0 && v[0].typeOf().as<std::string>() == "number")
                planes.push_back(js_number_list(v));
            else
                for (unsigned p = 0; p < v["length"].as<unsigned>(); ++p)
                    planes.push_back(js_number_list(v[p]));
            for (const std::vector<double>& six : planes) {
                if (six.size() != 6)
                    throw std::invalid_argument(
                        "meshio++: render: each cutaway is six numbers: a point, then the normal "
                        "of the side kept");
                meshioplusplus::RenderCutaway plane;
                plane.mPoint = {six[0], six[1], six[2]};
                plane.mNormal = {six[3], six[4], six[5]};
                o.mCutaways.push_back(plane);
            }
        } else if (key == "cutawayTint")
            o.mCutawayTint = js_render_color(v, key);
        else if (key == "streamlines")
            o.mStreamlines = str();
        else if (key == "streamSeeds")
            o.mStreamSeeds = static_cast<std::int32_t>(num());
        else if (key == "streamLength")
            o.mStreamLength = num();
        else if (key == "streamColor")
            o.mStreamColor = js_render_color(v, key);
    }
    return o;
}

meshioplusplus::TextOptions js_text_options(const val& rText) {
    meshioplusplus::TextOptions t;
    if (rText.isUndefined() || rText.isNull())
        return t;
    static const char* const kKnown[] = {"encoding", "colorDepth", "format", "cols",
                                         "rows",     "cellAspect", "notes"};
    const val keys = val::global("Object").call<val>("keys", rText);
    const unsigned n = keys["length"].as<unsigned>();
    for (unsigned i = 0; i < n; ++i) {
        const std::string key = keys[i].as<std::string>();
        const val v = rText[key];
        if (v.isUndefined() || v.isNull())
            continue;
        auto choice = [&](const std::vector<std::string>& rNames) {
            const std::string name = v.as<std::string>();
            for (std::size_t k = 0; k < rNames.size(); ++k)
                if (rNames[k] == name)
                    return static_cast<int>(k);
            std::string all;
            for (const std::string& s : rNames)
                all += (all.empty() ? "" : ", ") + s;
            throw std::invalid_argument("meshio++: render: " + key + " must be one of " + all +
                                        ", not '" + name + "'");
        };
        if (key == "encoding")
            t.mEncoding = static_cast<meshioplusplus::TextEncoding>(
                choice({"halfblock", "quadrant", "sextant", "braille", "ascii"}));
        else if (key == "colorDepth")
            t.mDepth =
                static_cast<meshioplusplus::ColorDepth>(choice({"truecolor", "256", "16", "mono"}));
        else if (key == "format")
            t.mFormat = static_cast<meshioplusplus::TextFormat>(choice({"ansi", "plain", "html"}));
        else if (key == "cols")
            t.mCols = v.as<int>();
        else if (key == "rows")
            t.mRows = v.as<int>();
        else if (key == "cellAspect")
            t.mCellAspect = v.as<double>();
        else if (key == "notes")
            t.mNotes = v.as<bool>();
        else {
            std::string names;
            for (const char* k : kKnown)
                names += (names.empty() ? "" : ", ") + std::string(k);
            throw std::invalid_argument("meshio++: render: unknown text option '" + key +
                                        "' (expected one of: " + names + ")");
        }
    }
    return t;
}

/**
 * @brief Render a mesh into an RGBA frame: `{width, height, rgba, cellIds,
 * range, notes}`, where `rgba` is a `Uint8ClampedArray` an `ImageData` takes
 * directly. See operations/render.hpp.
 */
val render_js(const val& rMeshObj, const val& rOpts) {
    return with_js_errors([&]() -> val {
        const meshioplusplus::RenderOptions options = js_render_options(rOpts);
        const meshioplusplus::Frame f = meshioplusplus::render(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("width", f.mWidth);
        out.set("height", f.mHeight);
        val rgba = val::global("Uint8ClampedArray").new_(js_num(f.mRgba.size()));
        rgba.call<void>("set", val(emscripten::typed_memory_view(f.mRgba.size(), f.mRgba.data())));
        out.set("rgba", rgba);
        std::vector<double> ids(f.mCellIds.begin(), f.mCellIds.end());
        out.set("cellIds", float64_array_from(ids.data(), ids.size()));
        if (f.mColored) {
            val range = val::array();
            range.call<void>("push", f.mVMin);
            range.call<void>("push", f.mVMax);
            out.set("range", range);
        } else {
            out.set("range", val::null());
        }
        val notes = val::array();
        for (const std::string& n : f.mNotes)
            notes.call<void>("push", val(n));
        out.set("notes", notes);
        return out;
    });
}

/** @brief Render a mesh as terminal-cell text sized `cols` x `rows`. */
std::string render_text_js(const val& rMeshObj, const val& rOpts, const val& rText) {
    return with_js_errors([&]() -> std::string {
        return meshioplusplus::render_text(val_to_mesh(rMeshObj), js_render_options(rOpts),
                                           js_text_options(rText));
    });
}

/** @brief Render a mesh and encode it as an RGBA PNG (`Uint8Array`). */
val render_png_js(const val& rMeshObj, const val& rOpts, int compress) {
    return with_js_errors([&]() -> val {
        const meshioplusplus::Frame f =
            meshioplusplus::render(val_to_mesh(rMeshObj), js_render_options(rOpts));
        const std::string png = meshioplusplus::encode_png(f, compress);
        val arr = val::global("Uint8Array").new_(js_num(png.size()));
        arr.call<void>("set", val(emscripten::typed_memory_view(
                                  png.size(), reinterpret_cast<const std::uint8_t*>(png.data()))));
        return arr;
    });
}

void init_js_ops_surface() {
    emscripten::function("computeCurvature", &compute_curvature_js);
    emscripten::function("computeNormals", &compute_normals_js);
    emscripten::function("featureEdges", &feature_edges_js);
    emscripten::function("segment", &segment_js);
    emscripten::function("fitPrimitives", &fit_primitives_js);
    emscripten::function("fitCad", &fit_cad_js);
    emscripten::function("refinePatches", &refine_patches_js);
    emscripten::function("tessellate", &tessellate_js);
    emscripten::function("igaRefine", &iga_refine_js);
    emscripten::function("igaSample", &iga_sample_js);
    emscripten::function("meshCadSurface", &mesh_cad_surface_js);
    emscripten::function("igaEvaluate", &iga_evaluate_js);
    emscripten::function("igaBezierExtract", &iga_bezier_extract_js);
    emscripten::function("igaRemoveKnots", &iga_remove_knots_js);
    emscripten::function("igaClosestPoint", &iga_closest_point_js);
    emscripten::function("render", &render_js);
    emscripten::function("renderText", &render_text_js);
    emscripten::function("renderPng", &render_png_js);
    emscripten::function("checkQuality", &check_quality_js);
}

}  // namespace meshioplusplus_js
