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

// The JS API's operations on cells and blocks, slicing and measuring.
// System includes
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
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/step.hpp"
#include "meshioplusplus/operations/clean.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/operations/recognize_holes.hpp"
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
#include "meshioplusplus/operations/crop.hpp"
#include "meshioplusplus/operations/merge.hpp"
#include "meshioplusplus/operations/quality.hpp"
#include "meshioplusplus/operations/refine.hpp"
#include "meshioplusplus/operations/reorder.hpp"
#include "meshioplusplus/operations/slice.hpp"
#include "meshioplusplus/operations/smooth.hpp"
#include "meshioplusplus/operations/detect.hpp"
#include "meshioplusplus/operations/sniff.hpp"
#include "meshioplusplus/operations/surface.hpp"
#include "meshioplusplus/operations/transform.hpp"
#include "meshioplusplus/operations/tile.hpp"
#include "meshioplusplus/operations/merge_partitions.hpp"
#include "meshioplusplus/skin.hpp"
#include "js_bindings_internal.hpp"

namespace meshioplusplus_js {

// ---------------------------------------------------------------------
// Mesh operations (computations on a mesh, not file formats).
// ---------------------------------------------------------------------

/** @brief Extract the boundary (volume -> faces, surface -> edges). */
val extract_surface_js(const val& rMeshObj, bool recordParentIds) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::extract_surface(val_to_mesh(rMeshObj), recordParentIds));
    });
}

/** @brief Extract the boundary skin of a volume mesh. */
val extract_skin_js(const val& rMeshObj, bool linearize) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::extract_skin(val_to_mesh(rMeshObj), linearize));
    });
}

/** @brief Attach per-cell quality metrics as cell_data. */
val attach_quality_js(const val& rMeshObj) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::attach_quality(val_to_mesh(rMeshObj)));
    });
}

/** @brief Guess a mesh file's format from its contents ("" if undetermined). */
std::string sniff_format_js(const std::string& rPath) {
    return with_js_errors([&]() -> std::string { return meshioplusplus::sniff_format(rPath); });
}

/** @brief A ranked detection report: `[{format, confidence, reason}]` (roadmap 2.4.9). */
emscripten::val detect_js(const std::string& rPath) {
    return with_js_errors([&]() -> emscripten::val {
        emscripten::val out = emscripten::val::array();
        for (const auto& c : meshioplusplus::detect_format(rPath)) {
            emscripten::val entry = emscripten::val::object();
            entry.set("format", c.mFormat);
            entry.set("confidence", c.mConfidence);
            entry.set("reason", c.mReason);
            out.call<void>("push", entry);
        }
        return out;
    });
}

/**
 * @brief Renumber a mesh (method: "rcm", "morton", or "hilbert"). Returns an
 * object `{mesh, nodePermutation, cellPermutations}` (permutations old->new).
 */
val reorder_js(const val& rMeshObj, const std::string& rMethod) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ReorderResult res = meshioplusplus::reorder(
            val_to_mesh(rMeshObj), meshioplusplus::reorder_method_from_name(rMethod));
        val out = val::object();
        out.set("mesh", mesh_to_val(res.mMesh));
        out.set("nodePermutation", ndarray_to_int32_array(res.mNodePermutation));
        val cell_perms = val::array();
        for (const NDArray& a : res.mCellPermutations)
            cell_perms.call<void>("push", ndarray_to_int32_array(a));
        out.set("cellPermutations", cell_perms);
        return out;
    });
}

/**
 * @brief Merge a JS array of mesh objects into one (concatenate, optional
 * welding). `dataPolicy` is "intersection" (default) or "fill". Returns a
 * plain JS mesh object (point_sets/cell_sets are not carried, as elsewhere in
 * JS), or `{mesh, pointMaps, cellMaps}` when `returnMaps` is set -- one array
 * per input mesh, in input order (`merge`'s maps are per-INPUT, unlike every
 * other op's per-input-BLOCK `cellMaps`).
 */
val merge_js(const val& rMeshes, bool weld, double atol, bool sourceTag,
             const std::string& rDataPolicy, bool dropDuplicateCells, bool returnMaps) {
    return with_js_errors([&]() -> val {
        const unsigned n = rMeshes["length"].as<unsigned>();
        std::vector<Mesh> owned;
        owned.reserve(n);
        for (unsigned i = 0; i < n; ++i)
            owned.push_back(val_to_mesh(rMeshes[i]));
        std::vector<const Mesh*> ptrs;
        ptrs.reserve(owned.size());
        for (const Mesh& mm : owned)
            ptrs.push_back(&mm);
        meshioplusplus::MergeOptions opts;
        opts.weld = weld;
        opts.atol = atol;
        opts.source_tag = sourceTag;
        opts.drop_duplicate_cells = dropDuplicateCells;
        opts.data_policy = (rDataPolicy == "fill") ? meshioplusplus::MergeDataPolicy::Fill
                                                   : meshioplusplus::MergeDataPolicy::Intersection;
        meshioplusplus::MergeResult r = meshioplusplus::merge(ptrs, opts);
        if (!returnMaps)
            return mesh_to_val(r.mMesh);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("pointMaps", cell_maps_to_val(r.mPointMaps));
        out.set("cellMaps", cell_maps_to_val(r.mCellMaps));
        return out;
    });
}

/**
 * @brief Merge the pieces of a decomposition back into one mesh (roadmap
 * 10.4): each piece's halo is dropped unless `dropGhosts` is false, and the
 * owned cells are merged by global ids. Returns `{mesh, numPieces,
 * numGhostCells}`.
 */
val merge_partitions_js(const val& rPieces, bool dropGhosts) {
    return with_js_errors([&]() -> val {
        const unsigned n = rPieces["length"].as<unsigned>();
        std::vector<Mesh> owned;
        owned.reserve(n);
        for (unsigned i = 0; i < n; ++i)
            owned.push_back(val_to_mesh(rPieces[i]));
        std::vector<const Mesh*> ptrs;
        ptrs.reserve(owned.size());
        for (const Mesh& mm : owned)
            ptrs.push_back(&mm);
        meshioplusplus::MergePartitionsOptions opts;
        opts.mDropGhosts = dropGhosts;
        meshioplusplus::MergePartitionsResult r = meshioplusplus::merge_partitions(ptrs, opts);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numPieces", static_cast<double>(r.mNumPieces));
        out.set("numGhostCells", static_cast<double>(r.mNumGhostCells));
        return out;
    });
}

/**
 * @brief Apply an affine transform to a mesh's point coordinates. `matrix` is a
 * JS array of 16 numbers (row-major 4x4). Returns the transformed mesh object.
 */
val transform_js(const val& rMeshObj, const val& rMatrix, bool rotateVectorData) {
    return with_js_errors([&]() -> val {
        const unsigned n = rMatrix["length"].as<unsigned>();
        if (n != 16)
            throw meshioplusplus::WriteError("transform: matrix must have 16 elements (4x4)");
        double m[16];
        for (unsigned i = 0; i < 16; ++i)
            m[i] = rMatrix[i].as<double>();
        meshioplusplus::AffineTransform xf = meshioplusplus::transform_from_matrix(m);
        return mesh_to_val(meshioplusplus::transform(val_to_mesh(rMeshObj), xf, rotateVectorData));
    });
}

/**
 * @brief Clean a mesh (weld / prune / de-dup). Returns an object
 * `{mesh, pointsWelded, pointsRemovedOrphan, cellsDroppedDegenerate,
 * cellsDroppedDuplicate}`, plus `pointMap`/`cellMaps` when `returnMaps` is
 * set (named point/cell sets are still not carried, as elsewhere in JS).
 */
val clean_js(const val& rMeshObj, bool weld, double atol, bool removeOrphans, bool dropDegenerate,
             bool dropDuplicateCells, bool returnMaps, double rtol, double degenerateArea,
             const std::string& rPointDataMerge) {
    return with_js_errors([&]() -> val {
        meshioplusplus::CleanOptions opts;
        opts.weld = weld;
        opts.atol = atol;
        opts.remove_orphans = removeOrphans;
        opts.drop_degenerate = dropDegenerate;
        opts.drop_duplicate_cells = dropDuplicateCells;
        opts.rtol = rtol;
        opts.degenerate_area = degenerateArea;
        opts.point_data_merge = rPointDataMerge;
        meshioplusplus::CleanResult r = meshioplusplus::clean(val_to_mesh(rMeshObj), opts);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("pointsWelded", static_cast<double>(r.mPointsWelded));
        out.set("pointsRemovedOrphan", static_cast<double>(r.mPointsRemovedOrphan));
        out.set("cellsDroppedDegenerate", static_cast<double>(r.mCellsDroppedDegenerate));
        out.set("cellsDroppedDuplicate", static_cast<double>(r.mCellsDroppedDuplicate));
        out.set("weldTolerance", r.mWeldTolerance);
        if (returnMaps) {
            out.set("pointMap", ndarray_to_int32_array(r.mPointMap));
            out.set("cellMaps", cell_maps_to_val(r.mCellMaps));
        }
        return out;
    });
}

std::vector<std::uint8_t> frozen_mask_from_val(const val& rIds, std::size_t numPoints,
                                               const char* pOp) {
    std::vector<std::uint8_t> mask;
    if (rIds.isNull() || rIds.isUndefined())
        return mask;
    std::vector<std::int64_t> ids = emscripten::vecFromJSArray<std::int64_t>(rIds);
    mask.assign(numPoints, 0);
    for (std::int64_t id : ids) {
        if (id < 0 || static_cast<std::size_t>(id) >= numPoints)
            throw meshioplusplus::WriteError("meshio++ (wasm): " + std::string(pOp) +
                                             ": frozen node id " + std::to_string(id) +
                                             " is out of range");
        mask[static_cast<std::size_t>(id)] = 1;
    }
    return mask;
}

/**
 * @brief Smooth a mesh's point coordinates (`"laplacian"` / `"taubin"`),
 * leaving connectivity and every data array untouched. A negative `lambda`
 * means "this method's own default" (0.5 Laplacian, 0.33 Taubin) and is passed
 * through unchanged. `frozen` is an optional array of 0-based point ids to
 * pin outright (unioned with any boundary/feature pins). Returns an object
 * `{mesh, numNodesMoved, maxDisplacement, numSkippedInversion}`.
 */
val smooth_js(const val& rMeshObj, const std::string& rMethod, int iterations, double lambda,
              double mu, bool fixBoundary, bool preserveFeatures, double featureAngle,
              bool guardInversion, const val& rFrozen) {
    return with_js_errors([&]() -> val {
        Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::SmoothOptions options;
        options.mMethod = meshioplusplus::smooth_method_from_name(rMethod);
        options.mIterations = iterations;
        options.mLambda = lambda;
        options.mMu = mu;
        options.mFixBoundary = fixBoundary;
        options.mPreserveFeatures = preserveFeatures;
        options.mFeatureAngleDeg = featureAngle;
        options.mGuardInversion = guardInversion;
        options.mFrozen = frozen_mask_from_val(rFrozen, mesh.NumPoints(), "smooth");
        meshioplusplus::SmoothResult r = meshioplusplus::smooth(std::move(mesh), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numNodesMoved", static_cast<double>(r.mNumNodesMoved));
        out.set("maxDisplacement", r.mMaxDisplacement);
        out.set("numSkippedInversion", static_cast<double>(r.mNumSkippedInversion));
        return out;
    });
}

// Every crop_*_js below shares this result shape: the bare mesh, or
// `{mesh, pointMap, cellMaps}` when `returnMaps` is set.
val crop_result_to_val(meshioplusplus::CropResult&& rResult, bool returnMaps) {
    if (!returnMaps)
        return mesh_to_val(rResult.mMesh);
    val out = val::object();
    out.set("mesh", mesh_to_val(rResult.mMesh));
    out.set("pointMap", ndarray_to_int32_array(rResult.mPointMap));
    out.set("cellMaps", cell_maps_to_val(rResult.mCellMaps));
    return out;
}

/**
 * @brief Crop a mesh to a bounding box (`lo`/`hi` are 3-element JS arrays).
 * `mode` is "all" (default) or "any". Returns the pruned mesh, or
 * `{mesh, pointMap, cellMaps}` when `returnMaps` is set.
 */
val crop_bbox_js(const val& rMeshObj, const val& rLo, const val& rHi, const std::string& rMode,
                 bool recordIds, bool returnMaps) {
    return with_js_errors([&]() -> val {
        double lo[3], hi[3];
        for (unsigned i = 0; i < 3; ++i) {
            lo[i] = rLo[i].as<double>();
            hi[i] = rHi[i].as<double>();
        }
        meshioplusplus::CropMode m =
            (rMode == "any") ? meshioplusplus::CropMode::Any : meshioplusplus::CropMode::All;
        return crop_result_to_val(
            meshioplusplus::crop_bbox(val_to_mesh(rMeshObj), lo, hi, m, recordIds), returnMaps);
    });
}

/**
 * @brief Crop to the cells whose scalar `cell_data` value satisfies a comparison.
 *
 * There is deliberately no `mode`: `cropBbox`/`cropPlane` test points and then
 * need an all/any rule, whereas a `cell_data` predicate is already one value per
 * cell and has nothing to reduce. Returns the pruned mesh, or
 * `{mesh, pointMap, cellMaps}` when `returnMaps` is set.
 */
val crop_predicate_js(const val& rMeshObj, const std::string& rArray, const std::string& rCompare,
                      double value, bool recordIds, bool returnMaps) {
    return with_js_errors([&]() -> val {
        return crop_result_to_val(
            meshioplusplus::crop_predicate(val_to_mesh(rMeshObj), rArray,
                                           meshioplusplus::refine_compare_from_name(rCompare),
                                           value, recordIds),
            returnMaps);
    });
}

/**
 * @brief Crop a mesh to the half-space (p - point) . normal >= 0 (`point`/
 * `normal` are 3-element JS arrays). Returns the pruned mesh, or
 * `{mesh, pointMap, cellMaps}` when `returnMaps` is set.
 */
val crop_plane_js(const val& rMeshObj, const val& rPoint, const val& rNormal,
                  const std::string& rMode, bool recordIds, bool returnMaps) {
    return with_js_errors([&]() -> val {
        double point[3], normal[3];
        for (unsigned i = 0; i < 3; ++i) {
            point[i] = rPoint[i].as<double>();
            normal[i] = rNormal[i].as<double>();
        }
        meshioplusplus::CropMode m =
            (rMode == "any") ? meshioplusplus::CropMode::Any : meshioplusplus::CropMode::All;
        return crop_result_to_val(
            meshioplusplus::crop_halfspace(val_to_mesh(rMeshObj), point, normal, m, recordIds),
            returnMaps);
    });
}

/**
 * @brief Planar cross-section of a mesh (marching tetrahedra on a simplexified
 * input). Returns a new mesh one dimension below the cut cells: a triangle/quad
 * surface for a volume mesh, a line mesh for a 2D surface mesh.
 */
val slice_js(const val& rMeshObj, const val& rOrigin, const val& rNormal, bool recordParentIds,
             bool Chain, double MinLength) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SliceOptions options;
        for (unsigned i = 0; i < 3; ++i) {
            options.mOrigin[i] = rOrigin[i].as<double>();
            options.mNormal[i] = rNormal[i].as<double>();
        }
        options.mRecordParentIds = recordParentIds;
        options.mChain = Chain;
        options.mMinLength = MinLength;
        return mesh_to_val(meshioplusplus::slice(val_to_mesh(rMeshObj), options));
    });
}

/// Cut by a plane, keep a side, cap it (roadmap 7.8.3). @p rOptions is
/// `{keepBelow, cap}`.
val clip_js(const val& rMeshObj, const val& rOrigin, const val& rNormal, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ClipOptions o;
        o.mOrigin = prim_js_vec3(rOrigin, {{0.0, 0.0, 0.0}}, false);
        o.mNormal = prim_js_vec3(rNormal, {{0.0, 0.0, 1.0}}, false);
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the clip options", {"keepBelow", "cap"});
            if (rOptions.hasOwnProperty("keepBelow"))
                o.mKeepBelow = rOptions["keepBelow"].as<bool>();
            if (rOptions.hasOwnProperty("cap"))
                o.mCap = rOptions["cap"].as<bool>();
        }
        meshioplusplus::ClipResult r = meshioplusplus::clip(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numKept", static_cast<double>(r.mNumKept));
        out.set("numSplit", static_cast<double>(r.mNumSplit));
        out.set("numCapTriangles", static_cast<double>(r.mNumCapTriangles));
        out.set("numLoops", static_cast<double>(r.mNumLoops));
        out.set("numOpenChains", static_cast<double>(r.mNumOpenChains));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// Roadmap 7.7.4: `rFeatures` in text form; `rOptions` `{stepPath, scan,
/// provider, deflection}`.
val profile_solid_js(const val& rSketch, const std::string& rFeatures, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ProfileSolidOptions o;
        o.mFeatures = meshioplusplus::profile_features_from_text(rFeatures);
        std::string step;
        meshioplusplus::Mesh scan;
        bool has_scan = false;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the profile options",
                                {"stepPath", "scan", "provider", "deflection"});
            if (rOptions.hasOwnProperty("stepPath"))
                step = rOptions["stepPath"].as<std::string>();
            if (rOptions.hasOwnProperty("provider"))
                o.mProvider = rOptions["provider"].as<std::string>();
            if (rOptions.hasOwnProperty("deflection"))
                o.mDeflection = rOptions["deflection"].as<double>();
            if (rOptions.hasOwnProperty("scan") && !rOptions["scan"].isNull()) {
                scan = val_to_mesh(rOptions["scan"]);
                has_scan = true;
            }
        }
        meshioplusplus::ProfileSolidResult r = meshioplusplus::profile_solid(
            val_to_mesh(rSketch), step, o, has_scan ? &scan : nullptr);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("volume", r.mVolume);
        out.set("area", r.mArea);
        out.set("numFaces", static_cast<double>(r.mNumFaces));
        out.set("valid", r.mValid);
        out.set("provider", r.mProvider);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// Roadmap 7.7.3: `{faceTolerance, angleTolerance, distanceTolerance,
/// minFraction, force, forbid}`, the relations `[[a, b, 'coaxial'], ...]`.
val constrain_primitives_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ConstrainPrimitivesOptions o;
        const auto relations = [](const val& rList) {
            std::vector<meshioplusplus::PrimitiveRelation> out;
            const auto n = rList["length"].as<unsigned>();
            for (unsigned i = 0; i < n; ++i) {
                const val item = rList[i];
                out.push_back(
                    {static_cast<std::int64_t>(item[0].as<double>()),
                     static_cast<std::int64_t>(item[1].as<double>()),
                     meshioplusplus::primitive_relation_from_name(item[2].as<std::string>())});
            }
            return out;
        };
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the constrain options",
                                {"faceTolerance", "angleTolerance", "distanceTolerance",
                                 "minFraction", "force", "forbid"});
            if (rOptions.hasOwnProperty("faceTolerance"))
                o.mFaceTolerance = rOptions["faceTolerance"].as<double>();
            if (rOptions.hasOwnProperty("angleTolerance"))
                o.mAngleToleranceDeg = rOptions["angleTolerance"].as<double>();
            if (rOptions.hasOwnProperty("distanceTolerance"))
                o.mDistanceTolerance = rOptions["distanceTolerance"].as<double>();
            if (rOptions.hasOwnProperty("minFraction"))
                o.mMinFraction = rOptions["minFraction"].as<double>();
            if (rOptions.hasOwnProperty("force"))
                o.mForce = relations(rOptions["force"]);
            if (rOptions.hasOwnProperty("forbid"))
                o.mForbid = relations(rOptions["forbid"]);
        }
        meshioplusplus::ConstrainPrimitivesResult r =
            meshioplusplus::constrain_primitives(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numConstrained", static_cast<double>(r.mNumConstrained));
        out.set("numGroups", static_cast<double>(r.mNumGroups));
        out.set("faceTolerance", r.mFaceTolerance);
        val rel = val::array();
        for (const auto& r_rec : r.mRelations) {
            val d = val::object();
            d.set("patchA", static_cast<double>(r_rec.mPatchA));
            d.set("patchB", static_cast<double>(r_rec.mPatchB));
            d.set("relation", std::string(meshioplusplus::primitive_relation_name(r_rec.mKind)));
            d.set("angleDeg", r_rec.mAngleDeg);
            d.set("distance", r_rec.mDistance);
            d.set("forced", r_rec.mForced);
            rel.call<void>("push", d);
        }
        out.set("relations", rel);
        val unmet = val::array();
        for (const auto& r_rel : r.mUnmet) {
            val t = val::array();
            t.call<void>("push", static_cast<double>(r_rel.mPatchA));
            t.call<void>("push", static_cast<double>(r_rel.mPatchB));
            t.call<void>("push", std::string(meshioplusplus::primitive_relation_name(r_rel.mKind)));
            unmet.call<void>("push", t);
        }
        out.set("unmet", unmet);
        return out;
    });
}

/// A JS array of the numbers in `rList`.
template <class TList>
val numbers_to_js(const TList& rList) {
    val out = val::array();
    for (const auto v : rList)
        out.call<void>("push", static_cast<double>(v));
    return out;
}

/// Roadmap 17.5: `{solid, tolerance, angleTolerance, units}`.
val recognize_holes_js(const val& rSkin, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RecognizeHolesOptions o;
        val solid = val::null();
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the hole options",
                                {"solid", "tolerance", "angleTolerance", "units"});
            if (rOptions.hasOwnProperty("solid"))
                solid = rOptions["solid"];
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("angleTolerance"))
                o.mAngleToleranceDeg = rOptions["angleTolerance"].as<double>();
            if (rOptions.hasOwnProperty("units"))
                o.mUnits = rOptions["units"].as<std::string>();
        }
        const bool alone = solid.isUndefined() || solid.isNull();
        const meshioplusplus::RecognizeHolesResult r =
            alone ? meshioplusplus::recognize_holes(val_to_mesh(rSkin), o)
                  : meshioplusplus::recognize_holes(val_to_mesh(rSkin), val_to_mesh(solid), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        val holes = val::array();
        for (const meshioplusplus::RecognizedHole& r_hole : r.mHoles) {
            val d = val::object();
            d.set("kind", std::string(hole_kind_name(r_hole.mKind)));
            d.set("reason", std::string(hole_reason_name(r_hole.mReason)));
            d.set("through", r_hole.mThrough);
            d.set("axis", numbers_to_js(r_hole.mAxis));
            d.set("centre", numbers_to_js(r_hole.mCentre));
            d.set("diameter", r_hole.mDiameter);
            d.set("depth", r_hole.mDepth);
            val steps = val::array();
            for (const meshioplusplus::HoleStep& r_step : r_hole.mSteps) {
                val s = val::object();
                s.set("diameter", r_step.mDiameter);
                s.set("depth", r_step.mDepth);
                steps.call<void>("push", s);
            }
            d.set("steps", steps);
            d.set("residual", r_hole.mResidual);
            d.set("support", std::string(hole_support_name(r_hole.mSupport)));
            d.set("pattern", static_cast<double>(r_hole.mPattern));
            d.set("patches", numbers_to_js(r_hole.mPatches));
            d.set("faces", numbers_to_js(r_hole.mFaces));
            holes.call<void>("push", d);
        }
        out.set("holes", holes);
        val patterns = val::array();
        for (const meshioplusplus::HolePattern& r_pat : r.mPatterns) {
            val d = val::object();
            d.set("model", std::string(hole_pattern_model_name(r_pat.mModel)));
            d.set("axis", numbers_to_js(r_pat.mAxis));
            d.set("diameter", r_pat.mDiameter);
            d.set("depth", r_pat.mDepth);
            d.set("residual", r_pat.mResidual);
            d.set("members", numbers_to_js(r_pat.mMembers));
            val missing = val::array();
            for (const auto& r_site : r_pat.mMissing)
                missing.call<void>("push", numbers_to_js(r_site));
            d.set("missing", missing);
            val outliers = val::array();
            for (const meshioplusplus::HoleOutlier& r_out : r_pat.mOutliers) {
                val q = val::object();
                q.set("hole", static_cast<double>(r_out.mHole));
                q.set("distance", r_out.mDistance);
                q.set("site", numbers_to_js(r_out.mSite));
                outliers.call<void>("push", q);
            }
            d.set("outliers", outliers);
            d.set("grid", val::null());
            if (r_pat.mModel != meshioplusplus::HolePatternModel::Circle) {
                val g = val::object();
                g.set("count", numbers_to_js(r_pat.mGridCount));
                g.set("pitch", numbers_to_js(r_pat.mGridPitch));
                g.set("origin", numbers_to_js(r_pat.mGridOrigin));
                g.set("direction", numbers_to_js(r_pat.mGridDirection));
                d.set("grid", g);
            }
            d.set("circle", val::null());
            if (r_pat.mModel != meshioplusplus::HolePatternModel::Grid) {
                val c = val::object();
                c.set("count", static_cast<double>(r_pat.mCircleCount));
                c.set("radius", r_pat.mCircleRadius);
                c.set("centre", numbers_to_js(r_pat.mCircleCentre));
                c.set("start", numbers_to_js(r_pat.mCircleStart));
                d.set("circle", c);
            }
            patterns.call<void>("push", d);
        }
        out.set("patterns", patterns);
        out.set("numClassified", static_cast<double>(r.mNumClassified));
        out.set("numBosses", static_cast<double>(r.mNumBosses));
        out.set("tolerance", r.mTolerance);
        out.set("units", r.mUnits);
        return out;
    });
}

/// Roadmap 7.7.1: `{tolerance, measuredShare, inferredShare, holeData}`.
val face_support_js(const val& rSolid, const val& rScan, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FaceSupportOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the face support options",
                                {"tolerance", "measuredShare", "inferredShare", "holeData"});
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("measuredShare"))
                o.mMeasuredShare = rOptions["measuredShare"].as<double>();
            if (rOptions.hasOwnProperty("inferredShare"))
                o.mInferredShare = rOptions["inferredShare"].as<double>();
            if (rOptions.hasOwnProperty("holeData"))
                o.mHoleData = rOptions["holeData"].as<std::string>();
        }
        meshioplusplus::FaceSupportResult r =
            meshioplusplus::face_support(val_to_mesh(rSolid), val_to_mesh(rScan), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numMeasured", static_cast<double>(r.mNumMeasured));
        out.set("numPartial", static_cast<double>(r.mNumPartial));
        out.set("numInferred", static_cast<double>(r.mNumInferred));
        out.set("shareWithin", r.mShareWithin);
        out.set("tolerance", r.mTolerance);
        val share = val::array();
        for (const double v : r.mFaceShare)
            share.call<void>("push", v);
        out.set("faceShare", share);
        return out;
    });
}

/// Roadmap 7.7.2: `{stepPath, partClass, targetWithin, targetExplained,
/// segmentTolerance, fitTolerance, maxRounds, worstFaces, refineFactor,
/// backend}`.
val fit_cad_iterate_js(const val& rScan, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FitCadIterateOptions o;
        std::string step;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the iterate options",
                {"stepPath", "partClass", "targetWithin", "targetExplained", "segmentTolerance",
                 "fitTolerance", "maxRounds", "worstFaces", "refineFactor", "backend"});
            if (rOptions.hasOwnProperty("stepPath"))
                step = rOptions["stepPath"].as<std::string>();
            if (rOptions.hasOwnProperty("partClass"))
                o.mPartClass = meshioplusplus::fit_cad_part_class_from_name(
                    rOptions["partClass"].as<std::string>());
            if (rOptions.hasOwnProperty("targetWithin"))
                o.mTargetWithin = rOptions["targetWithin"].as<double>();
            if (rOptions.hasOwnProperty("targetExplained"))
                o.mTargetExplained = rOptions["targetExplained"].as<double>();
            if (rOptions.hasOwnProperty("segmentTolerance"))
                o.mSegmentTolerance = rOptions["segmentTolerance"].as<double>();
            if (rOptions.hasOwnProperty("fitTolerance"))
                o.mFitTolerance = rOptions["fitTolerance"].as<double>();
            if (rOptions.hasOwnProperty("maxRounds"))
                o.mMaxRounds = static_cast<std::int64_t>(rOptions["maxRounds"].as<double>());
            if (rOptions.hasOwnProperty("worstFaces"))
                o.mWorstFaces = static_cast<std::int64_t>(rOptions["worstFaces"].as<double>());
            if (rOptions.hasOwnProperty("refineFactor"))
                o.mRefineFactor = rOptions["refineFactor"].as<double>();
            if (rOptions.hasOwnProperty("backend")) {
                const std::string b = rOptions["backend"].as<std::string>();
                if (b == "native")
                    o.mFitCad.mBackend = meshioplusplus::FitCadBackend::Native;
                else if (b == "occt")
                    o.mFitCad.mBackend = meshioplusplus::FitCadBackend::Occt;
                else if (b != "auto")
                    throw std::invalid_argument("fitCadIterate: backend is auto, occt or native");
            }
        }
        meshioplusplus::FitCadIterateResult r =
            meshioplusplus::fit_cad_iterate(val_to_mesh(rScan), step, o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mSupport.mMesh));
        val rounds = val::array();
        for (const auto& r_r : r.mRounds) {
            val d = val::object();
            d.set("shareWithin", r_r.mShareWithin);
            d.set("explained", r_r.mExplained);
            d.set("hausdorffMax", r_r.mHausdorffMax);
            d.set("numFaces", static_cast<double>(r_r.mNumFaces));
            d.set("numPatches", static_cast<double>(r_r.mNumPatches));
            rounds.call<void>("push", d);
        }
        out.set("rounds", rounds);
        out.set("bestRound", static_cast<double>(r.mBestRound));
        out.set("targetWithin", r.mTargetWithin);
        out.set("targetMet", r.mTargetMet);
        out.set("stopReason", r.mStopReason);
        out.set("numMeasured", static_cast<double>(r.mSupport.mNumMeasured));
        out.set("numInferred", static_cast<double>(r.mSupport.mNumInferred));
        return out;
    });
}

/// Offset, thicken or hollow a surface (roadmap 7.8.4): @p rKind is
/// "offset", "thicken" or "hollow", @p Amount the distance, thickness or
/// wall, @p rOptions `{side, smoothIterations}`.
val offset_surface_js(const val& rMeshObj, const std::string& rKind, double Amount,
                      const val& rOptions) {
    return with_js_errors([&]() -> val {
        std::string side = "inward";
        int smooth = 0;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the offset options", {"side", "smoothIterations"});
            if (rOptions.hasOwnProperty("side"))
                side = rOptions["side"].as<std::string>();
            if (rOptions.hasOwnProperty("smoothIterations"))
                smooth = rOptions["smoothIterations"].as<int>();
        }
        const meshioplusplus::Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::OffsetSurfaceResult r;
        if (rKind == "offset") {
            r = meshioplusplus::offset_surface(mesh, {Amount, smooth});
        } else if (rKind == "thicken") {
            meshioplusplus::ThickenOptions o;
            o.mThickness = Amount;
            o.mSide = meshioplusplus::thicken_side_from_name(side);
            o.mSmoothIterations = smooth;
            r = meshioplusplus::thicken(mesh, o);
        } else if (rKind == "hollow") {
            r = meshioplusplus::hollow(mesh, Amount, smooth);
        } else {
            throw std::invalid_argument(
                "meshio++: offsetSurface: kind is offset, thicken or hollow");
        }
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numNotVisible", static_cast<double>(r.mNumNotVisible));
        out.set("numClamped", static_cast<double>(r.mNumClamped));
        out.set("numFolded", static_cast<double>(r.mNumFolded));
        out.set("numRimQuads", static_cast<double>(r.mNumRimQuads));
        out.set("maxMove", r.mMaxMove);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// Reverse the winding of cells (roadmap 7.8.2): `{mesh, numFlipped}`.
val flip_normals_js(const val& rMeshObj, const std::string& rRegion) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FlipNormalsResult r =
            meshioplusplus::flip_normals(val_to_mesh(rMeshObj), rRegion);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numFlipped", static_cast<double>(r.mNumFlipped));
        return out;
    });
}

/**
 * @brief Remove a scan's crumbs (roadmap 7.8.1). @p rOptions is
 * `{connectivity, minDiagonal, minArea, minCells, relative, dryRun}`.
 */
val remove_islands_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RemoveIslandsOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the removeIslands options",
                {"connectivity", "minDiagonal", "minArea", "minCells", "relative", "dryRun"});
            if (rOptions.hasOwnProperty("connectivity"))
                o.mConnectivity = meshioplusplus::island_connectivity_from_name(
                    rOptions["connectivity"].as<std::string>());
            if (rOptions.hasOwnProperty("minDiagonal"))
                o.mMinDiagonal = rOptions["minDiagonal"].as<double>();
            if (rOptions.hasOwnProperty("minArea"))
                o.mMinArea = rOptions["minArea"].as<double>();
            if (rOptions.hasOwnProperty("minCells"))
                o.mMinCells = static_cast<std::int64_t>(rOptions["minCells"].as<double>());
            if (rOptions.hasOwnProperty("relative"))
                o.mRelative = rOptions["relative"].as<bool>();
            if (rOptions.hasOwnProperty("dryRun"))
                o.mDryRun = rOptions["dryRun"].as<bool>();
        }
        meshioplusplus::RemoveIslandsResult r =
            meshioplusplus::remove_islands(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numComponents", static_cast<double>(r.mNumComponents));
        out.set("numRemoved", static_cast<double>(r.mNumRemoved));
        out.set("numCellsRemoved", static_cast<double>(r.mNumCellsRemoved));
        out.set("numPointsRemoved", static_cast<double>(r.mNumPointsRemoved));
        return out;
    });
}

/**
 * @brief Elements, dimensions and GD&T (roadmap 7.2) by a JSON spec (text).
 * Returns `{mesh, report, numFail, warnings}`, `report` the JSON text.
 */
val measure_js(const val& rMeshObj, const std::string& rSpec) {
    return with_js_errors([&]() -> val {
        meshioplusplus::MeasureResult r = meshioplusplus::measure(val_to_mesh(rMeshObj), rSpec);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("report", r.mReportJson);
        out.set("numFail", static_cast<double>(r.mNumFail));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// The 3-2-1 datum alignment (roadmap 7.3.4): `{mesh, matrix}` (row-major 16).
val align_datums_js(const val& rMeshObj, const std::string& rPrimary, const std::string& rSecondary,
                    const std::string& rOrigin) {
    return with_js_errors([&]() -> val {
        meshioplusplus::AlignDatumsResult r =
            meshioplusplus::align_datums(val_to_mesh(rMeshObj), rPrimary, rSecondary, rOrigin);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("matrix", float64_array_from(r.mMatrix.data(), 16));
        return out;
    });
}

/// A measured element as a fitted primitive (roadmap 7.4.2): `{type, params}`.
val measure_element_primitive_js(const val& rMeshObj, const std::string& rName) {
    return with_js_errors([&]() -> val {
        const auto [type, params] = meshioplusplus::measure_element_primitive(
            meshioplusplus::measure_element(val_to_mesh(rMeshObj), rName));
        val out = val::object();
        out.set("type", static_cast<double>(type));
        out.set("params", float64_array_from(params.data(), 10));
        return out;
    });
}

/**
 * @brief Fitted primitives as STEP elements (roadmap 7.6.5), written to
 * @p rPath in the virtual file system. @p rOptions is `{patches, segments}`.
 */
val write_step_elements_js(const std::string& rPath, const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::StepElementsOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the writeStepElements options", {"patches", "segments"});
            if (rOptions.hasOwnProperty("patches")) {
                for (const double v : emscripten::vecFromJSArray<double>(rOptions["patches"]))
                    o.mPatches.push_back(static_cast<std::int64_t>(v));
            }
            if (rOptions.hasOwnProperty("segments"))
                o.mSegments = static_cast<std::int64_t>(rOptions["segments"].as<double>());
        }
        const meshioplusplus::StepElementsResult r =
            meshioplusplus::write_step_elements(rPath, val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("numPlanes", static_cast<double>(r.mNumPlanes));
        out.set("numSpheres", static_cast<double>(r.mNumSpheres));
        out.set("numCylinders", static_cast<double>(r.mNumCylinders));
        out.set("numCones", static_cast<double>(r.mNumCones));
        out.set("numTori", static_cast<double>(r.mNumTori));
        out.set("numSkipped", static_cast<double>(r.mNumSkipped));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief A surface as OGC 3D Tiles (roadmap 4.22), returned as its files rather
 * than written. @p rOptions is `{maxTriangles, maxDepth, featureAngle, scale,
 * upAxis, fields, normals, arrays, compression}`.
 */
val tile_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::TileOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the tile options",
                                {"maxTriangles", "maxDepth", "featureAngle", "scale", "upAxis",
                                 "fields", "normals", "arrays", "compression"});
            if (rOptions.hasOwnProperty("maxTriangles"))
                o.mMaxTriangles = static_cast<std::int64_t>(rOptions["maxTriangles"].as<double>());
            if (rOptions.hasOwnProperty("maxDepth"))
                o.mMaxDepth = static_cast<std::int64_t>(rOptions["maxDepth"].as<double>());
            if (rOptions.hasOwnProperty("featureAngle"))
                o.mFeatureAngle = rOptions["featureAngle"].as<double>();
            if (rOptions.hasOwnProperty("scale"))
                o.mScale = rOptions["scale"].as<double>();
            if (rOptions.hasOwnProperty("upAxis"))
                o.mUpAxis =
                    meshioplusplus::tile_up_axis_from_name(rOptions["upAxis"].as<std::string>());
            if (rOptions.hasOwnProperty("fields"))
                o.mFields = rOptions["fields"].as<bool>();
            if (rOptions.hasOwnProperty("normals"))
                o.mNormals = rOptions["normals"].as<bool>();
            if (rOptions.hasOwnProperty("arrays"))
                o.mArrays = emscripten::vecFromJSArray<std::string>(rOptions["arrays"]);
            if (rOptions.hasOwnProperty("compression"))
                o.mCompression = meshioplusplus::gltf_compression_from_name(
                    rOptions["compression"].as<std::string>());
        }
        const meshioplusplus::TileFiles r = meshioplusplus::tile_files(val_to_mesh(rMeshObj), o);
        val files = val::array();
        for (const meshioplusplus::TileFile& f : r.mFiles) {
            val entry = val::object();
            entry.set("path", f.mPath);
            entry.set("bytes", val(emscripten::typed_memory_view(
                                       f.mBytes.size(),
                                       reinterpret_cast<const std::uint8_t*>(f.mBytes.data())))
                                   .call<val>("slice"));
            files.call<void>("push", entry);
        }
        val out = val::object();
        out.set("files", files);
        out.set("numTiles", static_cast<double>(r.mReport.mNumTiles));
        out.set("numLeaves", static_cast<double>(r.mReport.mNumLeaves));
        out.set("numLevels", static_cast<double>(r.mReport.mNumLevels));
        out.set("numTriangles", static_cast<double>(r.mReport.mNumTriangles));
        out.set("numTileTriangles", static_cast<double>(r.mReport.mNumTileTriangles));
        out.set("numRootTriangles", static_cast<double>(r.mReport.mNumRootTriangles));
        out.set("numOversized", static_cast<double>(r.mReport.mNumOversized));
        out.set("numBytes", static_cast<double>(r.mReport.mNumBytes));
        out.set("rootError", r.mReport.mRootError);
        val warnings = val::array();
        for (const std::string& w : r.mReport.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief The outline of a part along a direction (roadmap 7.6.3). @p rOptions
 * is `{normal, clearance, roundAngle, arcSegments, extrude, region,
 * mergeTolerance}`.
 */
val silhouette_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SilhouetteOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the silhouette options",
                                {"normal", "clearance", "roundAngle", "arcSegments", "extrude",
                                 "region", "mergeTolerance"});
            if (rOptions.hasOwnProperty("normal"))
                o.mNormal = prim_js_vec3(rOptions["normal"], {{0.0, 0.0, 1.0}}, false);
            if (rOptions.hasOwnProperty("clearance"))
                o.mClearance = rOptions["clearance"].as<double>();
            if (rOptions.hasOwnProperty("roundAngle"))
                o.mRoundAngleDeg = rOptions["roundAngle"].as<double>();
            if (rOptions.hasOwnProperty("arcSegments"))
                o.mArcSegments = static_cast<std::int64_t>(rOptions["arcSegments"].as<double>());
            if (rOptions.hasOwnProperty("extrude"))
                o.mExtrude = rOptions["extrude"].as<bool>();
            if (rOptions.hasOwnProperty("region"))
                o.mRegion = rOptions["region"].as<std::string>();
            if (rOptions.hasOwnProperty("mergeTolerance"))
                o.mMergeTolerance = rOptions["mergeTolerance"].as<double>();
        }
        meshioplusplus::SilhouetteResult r = meshioplusplus::silhouette(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numLoops", static_cast<double>(r.mNumLoops));
        out.set("numOuter", static_cast<double>(r.mNumOuter));
        out.set("numHoles", static_cast<double>(r.mNumHoles));
        out.set("numTriangles", static_cast<double>(r.mNumTriangles));
        out.set("area", r.mArea);
        out.set("perimeter", r.mPerimeter);
        out.set("minHeight", r.mMinHeight);
        out.set("maxHeight", r.mMaxHeight);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief Lines, arcs and circles from chained sections (roadmap 7.6.2).
 * @p rOptions is `{tolerance, snapAngle, normal, minArcPoints, minArcSweep}`.
 */
val fit_curves_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FitCurvesOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the fitCurves options",
                {"tolerance", "snapAngle", "normal", "minArcPoints", "minArcSweep"});
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("snapAngle"))
                o.mSnapAngleDeg = rOptions["snapAngle"].as<double>();
            if (rOptions.hasOwnProperty("normal"))
                o.mNormal = prim_js_vec3(rOptions["normal"], {{0.0, 0.0, 0.0}}, false);
            if (rOptions.hasOwnProperty("minArcPoints"))
                o.mMinArcPoints = static_cast<std::int64_t>(rOptions["minArcPoints"].as<double>());
            if (rOptions.hasOwnProperty("minArcSweep"))
                o.mMinArcSweepDeg = rOptions["minArcSweep"].as<double>();
        }
        meshioplusplus::FitCurvesResult r = meshioplusplus::fit_curves(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        val pieces = val::array();
        for (const meshioplusplus::SketchPiece& p : r.mPieces) {
            val d = val::object();
            d.set("type", std::string(meshioplusplus::sketch_piece_type_name(p.mType)));
            val st = val::array(), en = val::array(), ce = val::array();
            for (std::size_t k = 0; k < 2; ++k) {
                st.call<void>("push", p.mStart[k]);
                en.call<void>("push", p.mEnd[k]);
                ce.call<void>("push", p.mCentre[k]);
            }
            d.set("start", st);
            d.set("end", en);
            d.set("centre", ce);
            d.set("radius", p.mRadius);
            d.set("sweep", p.mSweepDeg);
            d.set("residual", p.mResidual);
            d.set("numPoints", static_cast<double>(p.mNumPoints));
            d.set("chain", static_cast<double>(p.mChain));
            d.set("frame", static_cast<double>(p.mFrame));
            pieces.call<void>("push", d);
        }
        out.set("pieces", pieces);
        val frames = val::array();
        for (const auto& f : r.mFrames)
            frames.call<void>("push", float64_array_from(f.data(), 16));
        out.set("frames", frames);
        out.set("numLines", static_cast<double>(r.mNumLines));
        out.set("numArcs", static_cast<double>(r.mNumArcs));
        out.set("numCircles", static_cast<double>(r.mNumCircles));
        out.set("maxResidual", r.mMaxResidual);
        out.set("tolerance", r.mTolerance);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief Chained sections at parallel planes (roadmap 7.6.1): `direction`,
 * `offsets`, `minLength`, `recordParentIds`.
 */
val sections_js(const val& rMeshObj, const val& rDirection, const val& rOffsets, double MinLength,
                bool recordParentIds) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SectionsOptions o;
        for (unsigned i = 0; i < 3; ++i)
            o.mDirection[i] = rDirection[i].as<double>();
        o.mOffsets = emscripten::vecFromJSArray<double>(rOffsets);
        o.mMinLength = MinLength;
        o.mRecordParentIds = recordParentIds;
        return mesh_to_val(meshioplusplus::sections(val_to_mesh(rMeshObj), o));
    });
}

void init_js_ops_topology() {
    emscripten::function("extractSurface", &extract_surface_js);
    emscripten::function("extractSkin", &extract_skin_js);
    emscripten::function("attachQuality", &attach_quality_js);
    emscripten::function("sniffFormat", &sniff_format_js);
    emscripten::function("detect", &detect_js);
    emscripten::function("reorder", &reorder_js);
    emscripten::function("merge", &merge_js);
    emscripten::function("mergePartitions", &merge_partitions_js);
    emscripten::function("transform", &transform_js);
    emscripten::function("clean", &clean_js);
    emscripten::function("smooth", &smooth_js);
    emscripten::function("slice", &slice_js);
    emscripten::function("sections", &sections_js);
    emscripten::function("fitCurves", &fit_curves_js);
    emscripten::function("silhouette", &silhouette_js);
    emscripten::function("writeStepElements", &write_step_elements_js);
    emscripten::function("tile", &tile_js);
    emscripten::function("measure", &measure_js);
    emscripten::function("removeIslands", &remove_islands_js);
    emscripten::function("flipNormals", &flip_normals_js);
    emscripten::function("clip", &clip_js);
    emscripten::function("offsetSurface", &offset_surface_js);
    emscripten::function("profileSolid", &profile_solid_js);
    emscripten::function("constrainPrimitives", &constrain_primitives_js);
    emscripten::function("recognizeHoles", &recognize_holes_js);
    emscripten::function("faceSupport", &face_support_js);
    emscripten::function("fitCadIterate", &fit_cad_iterate_js);
    emscripten::function("alignDatums", &align_datums_js);
    emscripten::function("measureElementPrimitive", &measure_element_primitive_js);
    emscripten::function("cropBbox", &crop_bbox_js);
    emscripten::function("cropPlane", &crop_plane_js);
    emscripten::function("cropPredicate", &crop_predicate_js);
}

}  // namespace meshioplusplus_js
