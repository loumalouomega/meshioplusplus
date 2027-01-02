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

// The JS API's volume meshers, units, series writers and readers, and provenance.
// System includes
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// External includes
#include <emscripten/bind.h>
#include <emscripten/val.h>

// Project includes
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/exodus.hpp"
#include "meshioplusplus/formats/xdmf_time_series.hpp"
#include "meshioplusplus/formats/exodus.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/operations/subdivide_surface.hpp"
#include "meshioplusplus/operations/units.hpp"
#include "meshioplusplus/operations/mesh_boolean.hpp"
#include "meshioplusplus/detail/crs.hpp"
#include "meshioplusplus/operations/partition.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "meshioplusplus/operations/quality.hpp"
#include "meshioplusplus/operations/tetrahedralize.hpp"
#include "meshioplusplus/operations/project_to_cad.hpp"
#include "meshioplusplus/operations/undo_green.hpp"
#include "meshioplusplus/providers.hpp"
#include "meshioplusplus/operations/mmg.hpp"
#include "meshioplusplus/read_options.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "js_bindings_internal.hpp"

namespace meshioplusplus_js {

// tetrahedralize (roadmap 6.7): tetrahedra filling a closed triangle surface;
// options {backend ("auto" | "netgen" | "octree" | "native"), maxSize, maxVolume,
// grading, optimizeSteps, maxCells, faceArray, postOptimize}, all optional. The full
// artifact links Netgen (`hasNetgen()` is true), so "auto" keeps the
// surface's triangles there; the lean one has none, so "auto" is the native
// octree backend, its boundary fitted, and "netgen" throws pointing at the
// full artifact. "native" keeps the surface's triangles in both.
val tetrahedralize_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::TetrahedralizeOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the tetrahedralize options",
                                {"backend", "maxSize", "maxVolume", "grading", "optimizeSteps",
                                 "maxCells", "faceArray", "postOptimize", "strictBoundary",
                                 "resolveIntersections", "splitSurface"});
            if (rOptions.hasOwnProperty("backend")) {
                const std::string b = rOptions["backend"].as<std::string>();
                if (b == "auto")
                    o.mBackend = meshioplusplus::TetrahedralizeBackend::Auto;
                else if (b == "netgen")
                    o.mBackend = meshioplusplus::TetrahedralizeBackend::Netgen;
                else if (b == "octree")
                    o.mBackend = meshioplusplus::TetrahedralizeBackend::Octree;
                else if (b == "native")
                    o.mBackend = meshioplusplus::TetrahedralizeBackend::Native;
                else if (!b.empty()) {
                    // A named mesher: the external tetgen and gmsh never run in
                    // WebAssembly, so the core refuses it, naming what is here.
                    o.mBackend = meshioplusplus::TetrahedralizeBackend::Named;
                    o.mProvider = b;
                } else
                    throw std::invalid_argument(
                        "meshio++: tetrahedralize: backend must be 'auto', 'netgen', 'octree' or "
                        "'native'");
            }
            if (rOptions.hasOwnProperty("maxSize"))
                o.mMaxSize = rOptions["maxSize"].as<double>();
            if (rOptions.hasOwnProperty("maxVolume"))
                o.mMaxVolume = rOptions["maxVolume"].as<double>();
            if (rOptions.hasOwnProperty("grading"))
                o.mGrading = rOptions["grading"].as<double>();
            if (rOptions.hasOwnProperty("optimizeSteps"))
                o.mOptimizeSteps = rOptions["optimizeSteps"].as<int>();
            if (rOptions.hasOwnProperty("maxCells"))
                o.mMaxCells = static_cast<std::int64_t>(rOptions["maxCells"].as<double>());
            if (rOptions.hasOwnProperty("faceArray"))
                o.mFaceArray = rOptions["faceArray"].as<std::string>();
            if (rOptions.hasOwnProperty("postOptimize"))
                o.mPostOptimize = rOptions["postOptimize"].as<bool>();
            if (rOptions.hasOwnProperty("strictBoundary"))
                o.mStrictBoundary = rOptions["strictBoundary"].as<bool>();
            if (rOptions.hasOwnProperty("resolveIntersections"))
                o.mResolveIntersections = rOptions["resolveIntersections"].as<bool>();
            if (rOptions.hasOwnProperty("splitSurface"))
                o.mSplitSurface = rOptions["splitSurface"].as<bool>();
        }
        if (o.mBackend == meshioplusplus::TetrahedralizeBackend::Netgen &&
            !meshioplusplus::tetrahedralize_has_netgen())
            throw meshioplusplus::Unsupported(
                "meshio++: tetrahedralize: this artifact has no Netgen; the full one carries "
                "it: loadMeshioPlusPlus({}, {full: true})");
        meshioplusplus::TetrahedralizeResult r =
            meshioplusplus::tetrahedralize(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numTetrahedra", static_cast<double>(r.mNumTetrahedra));
        out.set("numPoints", static_cast<double>(r.mNumPoints));
        out.set("numNewPoints", static_cast<double>(r.mNumNewPoints));
        out.set("numRegions", static_cast<double>(r.mNumRegions));
        out.set("numBoundaryTriangles", static_cast<double>(r.mNumBoundaryTriangles));
        out.set("boundaryPreserved", r.mBoundaryPreserved);
        out.set("hausdorffToSurface", r.mHausdorffToSurface);
        out.set("minDihedralDeg", r.mMinDihedralDeg);
        out.set("maxDihedralDeg", r.mMaxDihedralDeg);
        out.set("volume", r.mVolume);
        out.set("backend", r.mBackend);
        out.set("numBoundaryPointsAdded", static_cast<double>(r.mNumBoundaryPointsAdded));
        out.set("boundarySubdivided", r.mBoundarySubdivided);
        out.set("surfaceChanged", r.mSurfaceChanged);
        out.set("numIntersectionsResolved", static_cast<double>(r.mNumIntersectionsResolved));
        out.set("surfaceDeviation", r.mSurfaceDeviation);
        out.set("numFlatTetrahedra", static_cast<double>(r.mNumFlatTetrahedra));
        out.set("numForcedFlatTetrahedra", static_cast<double>(r.mNumForcedFlatTetrahedra));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// Whether tetrahedralize's Netgen backend is linked in: in the full
/// artifact only (the octree backend always is).
bool has_netgen_js() {
    return meshioplusplus::tetrahedralize_has_netgen();
}

// The MMG backend: linked statically into the full artifact (roadmap 3.1.8),
// absent from the lean one, where every MMG operation throws by name.
bool has_mmg_js() {
    return meshioplusplus::mmg_available();
}

/// Whether MMG has ELAS, which `move` needs: never in either artifact (ELAS is
/// GPL-3.0, so the full artifact links MMG without it).
bool has_mmg_elas_js() {
    return meshioplusplus::mmg_has_elas();
}

namespace {

// The shared MMG parameters from an options object (the C API's
// mio_mmg_params, camelCased); `frozen` is a list of point ids.
void mmg_js_parameters(const val& rOptions, std::size_t NumPoints,
                       meshioplusplus::MmgParameters& rParams) {
    const auto has = [&](const char* pKey) {
        return rOptions.hasOwnProperty(pKey) && !rOptions[pKey].isUndefined() &&
               !rOptions[pKey].isNull();
    };
    const auto num = [&](const char* pKey, double& rOut) {
        if (has(pKey))
            rOut = rOptions[pKey].as<double>();
    };
    const auto flag = [&](const char* pKey, bool& rOut) {
        if (has(pKey))
            rOut = rOptions[pKey].as<bool>();
    };
    num("hmin", rParams.mHmin);
    num("hmax", rParams.mHmax);
    num("hausd", rParams.mHausd);
    num("hgrad", rParams.mHgrad);
    num("hgradreq", rParams.mHgradreq);
    num("angleDetection", rParams.mAngleDetection);
    flag("optim", rParams.mOptim);
    flag("noInsert", rParams.mNoInsert);
    flag("noSwap", rParams.mNoSwap);
    flag("noMove", rParams.mNoMove);
    flag("noSurf", rParams.mNoSurf);
    flag("nreg", rParams.mNreg);
    flag("opnbdy", rParams.mOpnbdy);
    if (has("mem"))
        rParams.mMem = static_cast<std::int64_t>(rOptions["mem"].as<double>());
    if (has("verbose"))
        rParams.mVerbose = rOptions["verbose"].as<int>();
    if (has("frozen")) {
        rParams.mFrozen.assign(NumPoints, 0);
        for (double id : emscripten::vecFromJSArray<double>(rOptions["frozen"])) {
            if (!(id >= 0.0 && id < static_cast<double>(NumPoints)))
                throw std::invalid_argument("meshio++: mmg: a frozen point id is out of range");
            rParams.mFrozen[static_cast<std::size_t>(id)] = 1;
        }
    }
    if (has("required"))
        rParams.mRequired = emscripten::vecFromJSArray<std::string>(rOptions["required"]);
    if (has("local")) {
        const val local = rOptions["local"];
        const int n = local["length"].as<int>();
        for (int i = 0; i < n; ++i) {
            const val e = local[i];
            meshioplusplus::MmgLocalParameter p;
            p.mRegion = e["region"].as<std::string>();
            if (e.hasOwnProperty("hmin"))
                p.mHmin = e["hmin"].as<double>();
            if (e.hasOwnProperty("hmax"))
                p.mHmax = e["hmax"].as<double>();
            if (e.hasOwnProperty("hausd"))
                p.mHausd = e["hausd"].as<double>();
            rParams.mLocal.push_back(std::move(p));
        }
    }
}

const std::vector<std::string> kMmgJsParameterKeys = {
    "hmin",   "hmax",     "hausd",   "hgrad",  "hgradreq", "angleDetection",
    "optim",  "noInsert", "noSwap",  "noMove", "noSurf",   "nreg",
    "opnbdy", "mem",      "verbose", "frozen", "required", "local"};

// check_settings_keys over the shared parameters and an operation's own keys.
void mmg_js_check_keys(const val& rOptions, const char* pWhat,
                       std::initializer_list<const char*> Own) {
    val keys = val::global("Object").call<val>("keys", rOptions);
    const unsigned n = keys["length"].as<unsigned>();
    for (unsigned i = 0; i < n; ++i) {
        const std::string key = keys[i].as<std::string>();
        const bool known =
            std::find(kMmgJsParameterKeys.begin(), kMmgJsParameterKeys.end(), key) !=
                kMmgJsParameterKeys.end() ||
            std::any_of(Own.begin(), Own.end(), [&](const char* k) { return key == k; });
        if (!known)
            throw meshioplusplus::ReadError("meshio++ (wasm): unknown key '" + key + "' in " +
                                            pWhat);
    }
}

val mmg_js_report(const meshioplusplus::MmgReport& rReport) {
    val out = val::object();
    out.set("status",
            std::string(rReport.mStatus == meshioplusplus::MmgStatus::Success ? "success"
                                                                              : "lowFailure"));
    out.set("library", rReport.mLibrary);
    out.set("numPointsIn", static_cast<double>(rReport.mNumPointsIn));
    out.set("numPointsOut", static_cast<double>(rReport.mNumPointsOut));
    out.set("numElementsIn", static_cast<double>(rReport.mNumElementsIn));
    out.set("numElementsOut", static_cast<double>(rReport.mNumElementsOut));
    val q = val::object();
    q.set("min", rReport.mQuality.mMin);
    q.set("max", rReport.mQuality.mMax);
    q.set("mean", rReport.mQuality.mMean);
    q.set("count", static_cast<double>(rReport.mQuality.mCount));
    out.set("quality", q);
    val warnings = val::array();
    for (const std::string& w : rReport.mWarnings)
        warnings.call<void>("push", w);
    out.set("warnings", warnings);
    return out;
}

// The lean artifact has no MMG: say where it is, as tetrahedralize does.
void mmg_js_require(const char* pOp) {
    if (!meshioplusplus::mmg_available())
        throw meshioplusplus::Unsupported(std::string("meshio++: ") + pOp +
                                          ": this artifact has no MMG; the full one carries "
                                          "it: loadMeshioPlusPlus({}, {full: true})");
}

bool mmg_js_has(const val& rOptions, const char* pKey) {
    return !rOptions.isUndefined() && !rOptions.isNull() && rOptions.hasOwnProperty(pKey) &&
           !rOptions[pKey].isUndefined() && !rOptions[pKey].isNull();
}

}  // namespace

// adapt: remesh to a size (hsiz, or a point_data `size`) or a `metric`
// (operations/mmg.hpp). The full artifact only; the lean one throws by name.
val adapt_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        mmg_js_require("adapt");
        const meshioplusplus::Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::AdaptOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            mmg_js_check_keys(rOptions, "the adapt options", {"hsiz", "size", "metric"});
            mmg_js_parameters(rOptions, mesh.NumPoints(), o.mParameters);
            if (mmg_js_has(rOptions, "hsiz"))
                o.mHsiz = rOptions["hsiz"].as<double>();
            if (mmg_js_has(rOptions, "size"))
                o.mSize = rOptions["size"].as<std::string>();
            if (mmg_js_has(rOptions, "metric"))
                o.mMetric = rOptions["metric"].as<std::string>();
        }
        meshioplusplus::AdaptResult r = meshioplusplus::adapt(mesh, o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("report", mmg_js_report(r.mReport));
        return out;
    });
}

// discretizeLevelset: the zero (or `isovalue`) set of a point_data level set
// inserted as a conforming interface. The full artifact only.
val discretize_levelset_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        mmg_js_require("discretizeLevelset");
        const meshioplusplus::Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::DiscretizeLevelsetOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            mmg_js_check_keys(rOptions, "the discretizeLevelset options",
                              {"levelSet", "isovalue", "removeSmallComponents", "materials"});
            mmg_js_parameters(rOptions, mesh.NumPoints(), o.mParameters);
            if (mmg_js_has(rOptions, "levelSet"))
                o.mLevelSet = rOptions["levelSet"].as<std::string>();
            if (mmg_js_has(rOptions, "isovalue"))
                o.mIsovalue = rOptions["isovalue"].as<double>();
            if (mmg_js_has(rOptions, "removeSmallComponents"))
                o.mRemoveSmallComponents = rOptions["removeSmallComponents"].as<double>();
            if (mmg_js_has(rOptions, "materials")) {
                const val mats = rOptions["materials"];
                const int n = mats["length"].as<int>();
                for (int i = 0; i < n; ++i) {
                    const val e = mats[i];
                    meshioplusplus::MmgMaterial m;
                    m.mRef = static_cast<std::int64_t>(e["ref"].as<double>());
                    if (e.hasOwnProperty("split"))
                        m.mSplit = e["split"].as<bool>();
                    if (e.hasOwnProperty("refInside"))
                        m.mRefInside = static_cast<std::int64_t>(e["refInside"].as<double>());
                    if (e.hasOwnProperty("refOutside"))
                        m.mRefOutside = static_cast<std::int64_t>(e["refOutside"].as<double>());
                    o.mMaterials.push_back(m);
                }
            }
        }
        meshioplusplus::DiscretizeLevelsetResult r = meshioplusplus::discretize_levelset(mesh, o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("report", mmg_js_report(r.mReport));
        return out;
    });
}

// meshDomain: a planar domain meshed from its boundary lines (mmg2d). The full
// artifact only.
val mesh_domain_js(const val& rBoundaryObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        mmg_js_require("meshDomain");
        const meshioplusplus::Mesh boundary = val_to_mesh(rBoundaryObj);
        meshioplusplus::MeshDomainOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            mmg_js_check_keys(rOptions, "the meshDomain options", {"hsiz", "size", "holes"});
            mmg_js_parameters(rOptions, boundary.NumPoints(), o.mParameters);
            if (mmg_js_has(rOptions, "hsiz"))
                o.mHsiz = rOptions["hsiz"].as<double>();
            if (mmg_js_has(rOptions, "size"))
                o.mSize = rOptions["size"].as<std::string>();
            if (mmg_js_has(rOptions, "holes"))
                o.mHoles = emscripten::vecFromJSArray<double>(rOptions["holes"]);
        }
        meshioplusplus::MeshDomainResult r = meshioplusplus::mesh_domain(boundary, o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("report", mmg_js_report(r.mReport));
        out.set("numSubdomains", static_cast<double>(r.mNumSubdomains));
        out.set("numHoles", static_cast<double>(r.mNumHoles));
        return out;
    });
}

// move: a Lagrangian motion by a point_data displacement. Needs MMG with ELAS,
// which neither artifact has: it throws by name.
val move_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        mmg_js_require("move");
        const meshioplusplus::Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::MoveOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            mmg_js_check_keys(rOptions, "the move options",
                              {"displacement", "moving", "lagrangian"});
            mmg_js_parameters(rOptions, mesh.NumPoints(), o.mParameters);
            if (mmg_js_has(rOptions, "displacement"))
                o.mDisplacement = rOptions["displacement"].as<std::string>();
            if (mmg_js_has(rOptions, "moving"))
                o.mMoving = emscripten::vecFromJSArray<std::string>(rOptions["moving"]);
            if (mmg_js_has(rOptions, "lagrangian"))
                o.mLagrangian = rOptions["lagrangian"].as<int>();
        }
        meshioplusplus::AdaptResult r = meshioplusplus::move(mesh, o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("report", mmg_js_report(r.mReport));
        return out;
    });
}

// metricFromHessian: a point_data metric from a Hessian and a target error,
// for adapt's `metric`. No MMG needed: both artifacts.
val metric_from_hessian_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::MetricFromHessianOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the metricFromHessian options",
                                {"hessian", "error", "hmin", "hmax", "output"});
            if (mmg_js_has(rOptions, "hessian"))
                o.mHessian = rOptions["hessian"].as<std::string>();
            if (mmg_js_has(rOptions, "error"))
                o.mError = rOptions["error"].as<double>();
            if (mmg_js_has(rOptions, "hmin"))
                o.mHmin = rOptions["hmin"].as<double>();
            if (mmg_js_has(rOptions, "hmax"))
                o.mHmax = rOptions["hmax"].as<double>();
            if (mmg_js_has(rOptions, "output"))
                o.mOutput = rOptions["output"].as<std::string>();
        }
        return mesh_to_val(meshioplusplus::metric_from_hessian(val_to_mesh(rMeshObj), o));
    });
}

// project_to_cad (roadmap 6.10.1): every point of a mesh onto the CAD face or
// edge its cells name; options {faceArray, edgeArray, maxDistance,
// trimSamples}, all optional.
val project_to_cad_js(const val& rMeshObj, const val& rInfo, const val& rOptions) {
    return with_js_errors([&]() -> val {
        if (rInfo.isUndefined() || rInfo.isNull() || !rInfo.hasOwnProperty("faces"))
            throw std::invalid_argument(
                "meshio++: project_to_cad: the info object is not a B-rep (no 'faces')");
        meshioplusplus::ProjectToCadOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the projectToCad options",
                                {"faceArray", "edgeArray", "maxDistance", "trimSamples"});
            if (rOptions.hasOwnProperty("faceArray"))
                o.mFaceArray = rOptions["faceArray"].as<std::string>();
            if (rOptions.hasOwnProperty("edgeArray"))
                o.mEdgeArray = rOptions["edgeArray"].as<std::string>();
            if (rOptions.hasOwnProperty("maxDistance"))
                o.mMaxDistance = rOptions["maxDistance"].as<double>();
            if (rOptions.hasOwnProperty("trimSamples"))
                o.mTrimSamples = rOptions["trimSamples"].as<int>();
        }
        meshioplusplus::ProjectToCadResult r =
            meshioplusplus::project_to_cad(val_to_mesh(rMeshObj), val_to_brep_info(rInfo), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numProjected", static_cast<double>(r.mNumProjected));
        out.set("numOnEdges", static_cast<double>(r.mNumOnEdges));
        out.set("numOnCurves", static_cast<double>(r.mNumOnCurves));
        out.set("numCorners", static_cast<double>(r.mNumCorners));
        out.set("numAmbiguous", static_cast<double>(r.mNumAmbiguous));
        out.set("numTooFar", static_cast<double>(r.mNumTooFar));
        out.set("numFailed", static_cast<double>(r.mNumFailed));
        out.set("numOutsideTrim", static_cast<double>(r.mNumOutsideTrim));
        out.set("maxMove", r.mMaxMove);
        val outside = val::array();
        for (const std::int64_t i : r.mOutsideTrim)
            outside.call<void>("push", static_cast<double>(i));
        out.set("outsideTrim", outside);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief Decompose a mesh into `nparts` balanced pieces (`"sfc"` / `"kahip"` /
 * `"auto"`). Returns a JS array of `{partId, mesh}` objects, exactly `nparts`
 * entries (pieces may be empty; blocks kept 1:1 with the input, unlike
 * `split`), plus `pointMap`/`cellMaps` per piece when `returnMaps` is set (use
 * `recordIds` for the `partition:original_*_id` arrays, or `partitionLabels`
 * for the assignment). KaHIP is never compiled into the WASM build, so
 * `method: "kahip"` throws the error naming `MESHIOPLUSPLUS_WITH_KAHIP`.
 *
 * `connectedParts` (roadmap 9.7.3) makes every non-empty part one
 * facet-connected piece; `method` also names a registered graph partitioner.
 */
val partition_ex_js(const val& rMeshObj, int nparts, const std::string& rMethod, double imbalance,
                    const std::string& rMode, int seed, bool recordIds, int ghostLayers,
                    const std::string& rWeightsKey, bool returnMaps, bool connectedParts) {
    return with_js_errors([&]() -> val {
        meshioplusplus::PartitionOptions options = partition_options_js(
            nparts, rMethod, imbalance, rMode, seed, recordIds, ghostLayers, rWeightsKey);
        options.mConnectedParts = connectedParts;
        meshioplusplus::PartitionResult r =
            meshioplusplus::partition(val_to_mesh(rMeshObj), options);
        val out = val::array();
        for (meshioplusplus::PartitionPiece& p : r.mPieces) {
            val piece = val::object();
            piece.set("partId", p.mPartId);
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

/** @brief The names of every registered graph partitioner, sorted. */
val graph_partitioner_names_js() {
    return with_js_errors([&]() -> val {
        val out = val::array();
        for (const std::string& r_name : meshioplusplus::graph_partitioner_names())
            out.call<void>("push", r_name);
        return out;
    });
}

/**
 * @brief Convert the element representation of a mesh: `"linearize"`,
 * `"simplexify"`, `"elevate"` or `"reduce"`, with the element order and
 * family (roadmap 9.5): `order` <= 0 is the mode's default (2 for elevate, 1
 * for reduce). Returns the converted mesh, or `{mesh, pointMap, cellMaps}`
 * when `returnMaps` is set.
 */
val convert_cells_ex_js(const val& rMeshObj, const std::string& rMode, bool recordParentIds,
                        bool returnMaps, int order, bool full) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ConvertCellsOptions options;
        options.mMode = meshioplusplus::convert_cells_mode_from_name(rMode);
        options.mRecordParentIds = recordParentIds;
        if (order > 0)
            options.mOrder = order;
        else if (options.mMode == meshioplusplus::ConvertCellsMode::Reduce)
            options.mOrder = 1;
        options.mFull = full;
        meshioplusplus::ConvertCellsResult r =
            meshioplusplus::convert_cells(val_to_mesh(rMeshObj), options);
        if (!returnMaps)
            return mesh_to_val(r.mMesh);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("pointMap", ndarray_to_int32_array(r.mPointMap));
        out.set("cellMaps", cell_maps_to_val(r.mCellMaps));
        return out;
    });
}

/** @brief The single-mesh `undoGreen` (roadmap 9.6.1): from the fine mesh's hierarchy. */
val undo_green_fine_js(const val& rFineObj) {
    return with_js_errors([&]() -> val {
        meshioplusplus::UndoGreenResult r = meshioplusplus::undo_green(val_to_mesh(rFineObj));
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numGroupsUndone", static_cast<double>(r.mNumGroupsUndone));
        out.set("numCellsRemoved", static_cast<double>(r.mNumCellsRemoved));
        return out;
    });
}

val js_string_array(const std::vector<std::string>& rItems) {
    val out = val::array();
    for (std::size_t i = 0; i < rItems.size(); ++i)
        out.set(static_cast<unsigned>(i), rItems[i]);
    return out;
}

/**
 * @brief Loop or Catmull-Clark subdivision (roadmap 9.2). @p rOptions is
 * `{scheme, levels, creaseAngle, preserveBoundary, interpolatePointData,
 * recordParentIds}`, every key optional. See operations/subdivide_surface.hpp.
 */
val subdivide_surface_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SubdivideSurfaceOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "subdivideSurface options",
                                {"scheme", "levels", "creaseAngle", "preserveBoundary",
                                 "interpolatePointData", "recordParentIds"});
            if (rOptions.hasOwnProperty("scheme"))
                options.mScheme = meshioplusplus::subdivision_scheme_from_name(
                    rOptions["scheme"].as<std::string>());
            if (rOptions.hasOwnProperty("levels"))
                options.mLevels = rOptions["levels"].as<int>();
            if (rOptions.hasOwnProperty("creaseAngle"))
                options.mCreaseAngle = rOptions["creaseAngle"].as<double>();
            if (rOptions.hasOwnProperty("preserveBoundary"))
                options.mPreserveBoundary = rOptions["preserveBoundary"].as<bool>();
            if (rOptions.hasOwnProperty("interpolatePointData"))
                options.mInterpolatePointData = rOptions["interpolatePointData"].as<bool>();
            if (rOptions.hasOwnProperty("recordParentIds"))
                options.mRecordParentIds = rOptions["recordParentIds"].as<bool>();
        }
        meshioplusplus::SubdivideSurfaceResult r =
            meshioplusplus::subdivide_surface(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numCreaseEdges", static_cast<double>(r.mNumCreaseEdges));
        out.set("numBoundaryEdges", static_cast<double>(r.mNumBoundaryEdges));
        out.set("warnings", js_string_array(r.mWarnings));
        return out;
    });
}

/**
 * @brief Convert declared fields to a consistent unit system (roadmap 9.10.1).
 * @p rOptions is `{system, strict}`.
 */
val convert_units_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ConvertUnitsOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "convertUnits options", {"system", "strict"});
            if (rOptions.hasOwnProperty("system"))
                options.mSystem = rOptions["system"].as<std::string>();
            if (rOptions.hasOwnProperty("strict"))
                options.mStrict = rOptions["strict"].as<bool>();
        }
        meshioplusplus::ConvertUnitsResult r =
            meshioplusplus::convert_units(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numArraysConverted", static_cast<double>(r.mNumArraysConverted));
        out.set("warnings", js_string_array(r.mWarnings));
        return out;
    });
}

/** @brief The mesh with `array`'s unit declared from a unit name ("MPa", "mm", ...). */
val set_field_unit_js(const val& rMeshObj, const std::string& rArray, const std::string& rUnit) {
    return with_js_errors([&]() -> val {
        Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::set_field_unit(mesh, rArray, meshioplusplus::field_unit_from_name(rUnit));
        return mesh_to_val(mesh);
    });
}

/** @brief `[scale_to_SI, m, kg, s, K, A, mol, cd]` of `array`, or null when undeclared. */
val field_unit_js(const val& rMeshObj, const std::string& rArray) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FieldUnit unit;
        if (!meshioplusplus::get_field_unit(val_to_mesh(rMeshObj), rArray, unit))
            return val::null();
        val out = val::array();
        out.set(0u, unit.mScale);
        for (unsigned k = 0; k < 7; ++k)
            out.set(k + 1, unit.mExponents[k]);
        return out;
    });
}

/** @brief The CRS the mesh records (`field_data["meshio:crs"]`), "" when none. */
std::string mesh_crs_js(const val& rMeshObj) {
    return meshioplusplus::detail::mesh_crs(val_to_mesh(rMeshObj));
}

/** @brief The mesh with `crs` recorded as its CRS. */
val set_mesh_crs_js(const val& rMeshObj, const std::string& rCrs) {
    return with_js_errors([&]() -> val {
        Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::detail::set_mesh_crs(mesh, rCrs);
        return mesh_to_val(mesh);
    });
}

/**
 * @brief A surface boolean through the registered provider (roadmap 9.1).
 * @p rOptions is `{op, backend}`; `op` is "union", "difference" or "intersection".
 */
val mesh_boolean_js(const val& rAObj, const val& rBObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::MeshBooleanOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "meshBoolean options", {"op", "backend"});
            if (rOptions.hasOwnProperty("op"))
                options.mOp =
                    meshioplusplus::boolean_op_from_name(rOptions["op"].as<std::string>());
            if (rOptions.hasOwnProperty("backend"))
                options.mBackend = rOptions["backend"].as<std::string>();
        }
        meshioplusplus::MeshBooleanResult r =
            meshioplusplus::mesh_boolean(val_to_mesh(rAObj), val_to_mesh(rBObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("backend", r.mBackend);
        out.set("numTriangles", static_cast<double>(r.mNumTriangles));
        return out;
    });
}

bool has_boolean_provider_js() {
    return meshioplusplus::has_boolean_provider();
}

val undo_green_js(const val& rCoarseObj, const val& rFineObj) {
    return with_js_errors([&]() -> val {
        meshioplusplus::UndoGreenResult r =
            meshioplusplus::undo_green(val_to_mesh(rCoarseObj), val_to_mesh(rFineObj));
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numGroupsUndone", static_cast<double>(r.mNumGroupsUndone));
        out.set("numCellsRemoved", static_cast<double>(r.mNumCellsRemoved));
        return out;
    });
}

// ---------------------------------------------------------------------
// Transient (time-series) XDMF -- the one *stateful* binding in this file.
//
// Every other export here is a pure function over plain JS values: read a
// path, get an object; hand back an object, get a file. A series is not that
// shape at all -- the mesh is written once and each solve appends a step, and
// the `.xdmf` light data only lands at `Finalize()` -- so it needs an object
// that survives between calls.
//
// Shape chosen: an **opaque integer handle plus free functions**, not an
// embind `class_`. Three reasons, in order of weight:
//
//   1. This file's stated contract is that `NDArray`/`CellBlock`/`Mesh` stay
//      entirely internal and "JS only ever sees plain objects of typed
//      arrays". An embind `class_` hands JS a live C++ object whose lifetime
//      the caller manages with Emscripten's `.delete()` -- exactly the kind of
//      leaked C++ handle the rest of the API avoids, and a concept that has no
//      counterpart anywhere else in `@meshioplusplus/wasm`.
//   2. Free functions keep every export uniform: `src/wasm/src/index.mjs` can
//      wrap them the same way it wraps everything else (defaults + an
//      ergonomic object), and each one goes through `with_js_errors`, so a
//      `WriteError` is a readable JS `Error` here as it is everywhere else.
//      A bound member function would surface as a bare, message-less
//      `WebAssembly.Exception`.
//   3. It matches the C API (`mio_xdmf_series*`), so the two flat bindings
//      describe the same object the same way.
//
// The handle is an index into a module-local table rather than a
// `reinterpret_cast` pointer: JS numbers are trivially forgeable and a series
// is explicitly closed, so a stale handle must be a thrown `Error`, never a
// use-after-free inside linear memory.
std::unordered_map<int, std::unique_ptr<meshioplusplus::XdmfTimeSeriesWriter>>&
xdmf_series_table() {
    static std::unordered_map<int, std::unique_ptr<meshioplusplus::XdmfTimeSeriesWriter>> table;
    return table;
}

#ifdef MESHIOPLUSPLUS_HAS_NETCDF
std::unordered_map<int, std::unique_ptr<meshioplusplus::ExodusTimeSeriesWriter>>&
exodus_series_table() {
    static std::unordered_map<int, std::unique_ptr<meshioplusplus::ExodusTimeSeriesWriter>> table;
    return table;
}
#endif

int exodus_series_create_js(const std::string& rPath) {
    return with_js_errors([&]() -> int {
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
        static int next_handle = 1;
        auto writer = std::make_unique<meshioplusplus::ExodusTimeSeriesWriter>(rPath);
        const int handle = next_handle++;
        exodus_series_table().emplace(handle, std::move(writer));
        return handle;
#else
        (void)rPath;
        throw meshioplusplus::WriteError("Exodus series requires -DMESHIOPLUSPLUS_WITH_NETCDF=ON");
#endif
    });
}

val exodus_series_action_js(int handle, const std::string& rAction, double time, const val& rMesh) {
    return with_js_errors([&]() -> val {
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
        auto it = exodus_series_table().find(handle);
        if (it == exodus_series_table().end())
            throw meshioplusplus::WriteError("invalid or closed Exodus series handle");
        auto& writer = *it->second;
        if (rAction == "grid")
            writer.WritePointsCells(val_to_mesh(rMesh));
        else if (rAction == "data")
            writer.WriteData(time, val_to_mesh(rMesh));
        else if (rAction == "flush")
            writer.Flush();
        else if (rAction == "finalize")
            writer.Finalize();
        else if (rAction == "steps")
            return val(static_cast<double>(writer.NumSteps()));
        else if (rAction == "finalized")
            return val(writer.Finalized());
        else if (rAction == "free")
            exodus_series_table().erase(it);
        else
            throw meshioplusplus::WriteError("unknown Exodus series action");
        return val::undefined();
#else
        (void)handle;
        (void)rAction;
        (void)time;
        (void)rMesh;
        throw meshioplusplus::WriteError("Exodus series requires -DMESHIOPLUSPLUS_WITH_NETCDF=ON");
#endif
    });
}

/// Resolve a handle or throw. Never returns null.
meshioplusplus::XdmfTimeSeriesWriter& xdmf_series_lookup(int handle) {
    auto it = xdmf_series_table().find(handle);
    if (it == xdmf_series_table().end())
        throw meshioplusplus::WriteError(
            "meshio++ (wasm): invalid or already-closed XDMF time-series handle " +
            std::to_string(handle));
    return *it->second;
}

/**
 * @brief Open a transient XDMF series on the virtual filesystem.
 * @param rPath virtual FS path of the `.xdmf` light-data file.
 * @param rDataFormat "HDF" (companion `<base>.h5`; this build has HDF5),
 *   "XML" (numbers inline, one file) or "Binary" (sibling `<base><n>.bin`).
 * @param gzipLevel gzip level for "HDF" datasets; negative = uncompressed.
 * @return an opaque handle to pass to the other `xdmfSeries*` functions.
 * @throws meshioplusplus::WriteError on an unknown data format.
 */
int xdmf_series_create_js(const std::string& rPath, const std::string& rDataFormat, int gzipLevel,
                          const std::string& rMode, bool autoFlush) {
    return with_js_errors([&]() -> int {
        static int next_handle = 1;
        if (rMode != "truncate" && rMode != "append")
            throw meshioplusplus::WriteError(
                "meshio++ (wasm): mode must be 'truncate' or "
                "'append', got '" +
                rMode + "'");
        auto writer = std::make_unique<meshioplusplus::XdmfTimeSeriesWriter>(
            rPath, rDataFormat, gzipLevel,
            rMode == "append" ? meshioplusplus::XdmfSeriesMode::Append
                              : meshioplusplus::XdmfSeriesMode::Truncate);
        writer->SetAutoFlush(autoFlush);
        const int handle = next_handle++;
        xdmf_series_table().emplace(handle, std::move(writer));
        return handle;
    });
}

/** @brief Write the static grid (points + cells) every step shares. Once. */
void xdmf_series_write_points_cells_js(int handle, const val& rMeshObj) {
    with_js_errors([&]() { xdmf_series_lookup(handle).WritePointsCells(val_to_mesh(rMeshObj)); });
}

/** @brief Append one step's `point_data`/`cell_data` at simulation time `time`. */
void xdmf_series_write_data_js(int handle, double time, const val& rMeshObj) {
    with_js_errors([&]() { xdmf_series_lookup(handle).WriteData(time, val_to_mesh(rMeshObj)); });
}

/**
 * @brief Append one step from `{name: Float64Array}` objects, with no mesh.
 *
 * The granularity a solver has once `xdmfSeriesWritePointsCells` has fixed the
 * geometry. Components come from an optional parallel `{name: n}` object,
 * defaulting to 1, since a flat typed array carries no shape of its own.
 */
void xdmf_series_write_data_arrays_js(int handle, double time, const val& rPointData,
                                      const val& rCellData, const val& rComponents) {
    with_js_errors([&]() {
        const auto convert = [&](const val& rSrc) {
            std::vector<meshioplusplus::XdmfTimeSeriesWriter::NamedArray> out;
            if (rSrc.isNull() || rSrc.isUndefined())
                return out;
            const val keys = val::global("Object").call<val>("keys", rSrc);
            const unsigned n = keys["length"].as<unsigned>();
            for (unsigned i = 0; i < n; ++i) {
                const std::string name = keys[i].as<std::string>();
                meshioplusplus::XdmfTimeSeriesWriter::NamedArray a;
                a.mName = name;
                a.mNumComponents = 1;
                if (!rComponents.isNull() && !rComponents.isUndefined()) {
                    const val nc = rComponents[name];
                    if (!nc.isUndefined() && !nc.isNull())
                        a.mNumComponents = static_cast<std::size_t>(nc.as<double>());
                }
                a.mValues.resize(js_size(rSrc[name]["length"]));
                js_fill_from(rSrc[name], a.mValues.data(), a.mValues.size());
                out.push_back(std::move(a));
            }
            return out;
        };
        xdmf_series_lookup(handle).WriteData(time, convert(rPointData), convert(rCellData));
    });
}

/**
 * @brief Write the `.xdmf` as it stands, without finalizing.
 *
 * So a run that is killed or still going leaves a readable file covering every
 * flushed step. Safe to call repeatedly; a no-op once finalized.
 */
void xdmf_series_flush_js(int handle) {
    with_js_errors([&]() { xdmf_series_lookup(handle).Flush(); });
}

/** @brief Write the `.xdmf` light data and close the heavy-data container.
 *  Idempotent; the handle stays valid (and queryable) afterwards. */
void xdmf_series_finalize_js(int handle) {
    with_js_errors([&]() { xdmf_series_lookup(handle).Finalize(); });
}

/** @brief How many steps have been written so far. */
double xdmf_series_num_steps_js(int handle) {
    return with_js_errors(
        [&]() -> double { return static_cast<double>(xdmf_series_lookup(handle).NumSteps()); });
}

/** @brief Whether `Finalize()` has already run for this handle. */
bool xdmf_series_finalized_js(int handle) {
    return with_js_errors([&]() -> bool { return xdmf_series_lookup(handle).Finalized(); });
}

/**
 * @brief Destroy the writer, finalizing it first if it has not been.
 *
 * Deliberately tolerant of an unknown handle (double-close is a no-op) --
 * a JS wrapper's `close()` runs in `finally` blocks, where throwing on the
 * second call would mask the original error. Note the destructor swallows a
 * finalize failure (it must not throw); call `xdmfSeriesFinalize` first to
 * see one.
 */
void xdmf_series_free_js(int handle) {
    xdmf_series_table().erase(handle);
}

namespace {

struct SequenceHandleState {
    std::vector<meshioplusplus::SequenceEntry> mEntries;
    std::string mFormat;
};

std::unordered_map<int, SequenceHandleState>& sequence_table() {
    static std::unordered_map<int, SequenceHandleState> table;
    return table;
}

/// Resolve a handle or throw. Never returns null.
SequenceHandleState& sequence_lookup(int handle) {
    auto it = sequence_table().find(handle);
    if (it == sequence_table().end())
        throw meshioplusplus::ReadError(
            "meshio++ (wasm): invalid or already-closed sequence handle " + std::to_string(handle));
    return it->second;
}

const meshioplusplus::SequenceEntry& sequence_entry_at(const SequenceHandleState& rState,
                                                       int index) {
    if (index < 0 || static_cast<std::size_t>(index) >= rState.mEntries.size())
        throw meshioplusplus::ReadError("meshio++ (wasm): sequence index " + std::to_string(index) +
                                        " is out of range (count " +
                                        std::to_string(rState.mEntries.size()) + ")");
    return rState.mEntries[static_cast<std::size_t>(index)];
}

/**
 * @brief Plan a sequence and open a handle to it (no heavy data read yet).
 * @param rSource glob pattern string or array of MEMFS paths (see
 *   `val_to_sequence_input`).
 * @param rOptions `{format, times, timeFrom, sort}`, as `sequenceEntries`.
 * @return an opaque handle to pass to the other `sequence*` functions.
 * @throws meshioplusplus::ReadError if the pattern matches nothing or a
 *         listed path does not exist.
 */
int sequence_open_js(const val& rSource, const val& rOptions) {
    return with_js_errors([&]() -> int {
        static int next_handle = 1;
        meshioplusplus::SequenceInput in = val_to_sequence_input(rSource, rOptions);
        SequenceHandleState state;
        state.mEntries = meshioplusplus::sequence_expand(in);
        state.mFormat = in.mFormat;
        const int handle = next_handle++;
        sequence_table().emplace(handle, std::move(state));
        return handle;
    });
}

double sequence_count_js(int handle) {
    return with_js_errors(
        [&]() -> double { return static_cast<double>(sequence_lookup(handle).mEntries.size()); });
}

std::string sequence_path_js(int handle, int index) {
    return with_js_errors(
        [&]() -> std::string { return sequence_entry_at(sequence_lookup(handle), index).mPath; });
}

double sequence_step_js(int handle, int index) {
    return with_js_errors([&]() -> double {
        return static_cast<double>(sequence_entry_at(sequence_lookup(handle), index).mStep);
    });
}

double sequence_time_js(int handle, int index) {
    return with_js_errors(
        [&]() -> double { return sequence_entry_at(sequence_lookup(handle), index).mTime; });
}

std::string sequence_time_source_js(int handle, int index) {
    return with_js_errors([&]() -> std::string {
        return std::string(meshioplusplus::sequence_time_source_name(
            sequence_entry_at(sequence_lookup(handle), index).mTimeSource));
    });
}

/**
 * @brief Read one entry's mesh.
 * @param rOptions optional `{pointsOnly, arrays, lenient}`, as
 *   `readMeshSelective` -- the entry's own step index overrides any
 *   `timeStep`, which is what makes fan-out work.
 * @throws meshioplusplus::ReadError if `index` is out of range.
 */
val sequence_read_js(int handle, int index, const val& rOptions) {
    return with_js_errors([&]() -> val {
        SequenceHandleState& state = sequence_lookup(handle);
        sequence_entry_at(state, index);  // bounds check with the shared message
        meshioplusplus::ReadOptions opts;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the sequence read options",
                                {"pointsOnly", "arrays", "lenient"});
            val points_only = rOptions["pointsOnly"];
            opts.mPointsOnly =
                !points_only.isUndefined() && !points_only.isNull() && points_only.as<bool>();
            val arrays = rOptions["arrays"];
            if (!arrays.isUndefined() && !arrays.isNull())
                opts.mDataArrays = emscripten::vecFromJSArray<std::string>(arrays);
            val lenient = rOptions["lenient"];
            opts.mLenient = !lenient.isUndefined() && !lenient.isNull() && lenient.as<bool>();
        }
        return mesh_to_val(meshioplusplus::sequence_read_step(
            state.mEntries, static_cast<std::size_t>(index), state.mFormat, opts));
    });
}

/// Deliberately tolerant of an unknown handle (double-close is a no-op), the
/// same reasoning as `xdmf_series_free_js`.
void sequence_free_js(int handle) {
    sequence_table().erase(handle);
}

std::vector<std::unique_ptr<meshioplusplus::detail::ProvenanceScope>>& js_provenance_stack() {
    static std::vector<std::unique_ptr<meshioplusplus::detail::ProvenanceScope>> stack;
    return stack;
}

void provenance_begin_js(int mode) {
    with_js_errors([&]() {
        if (mode < 0 || mode > 2)
            throw meshioplusplus::WriteError("meshio++: unknown provenance mode " +
                                             std::to_string(mode));
        js_provenance_stack().push_back(std::make_unique<meshioplusplus::detail::ProvenanceScope>(
            static_cast<meshioplusplus::detail::ProvenanceMode>(mode)));
        return 0;
    });
}

void provenance_end_js() {
    auto& stack = js_provenance_stack();
    if (!stack.empty())
        stack.pop_back();
}

void provenance_note_js(std::string category, std::string detail) {
    meshioplusplus::detail::provenance_note(category, detail);
}

void provenance_set_source_js(std::string path, std::string format) {
    meshioplusplus::detail::provenance_set_source(path, format);
}

void provenance_set_target_js(std::string format, std::string encoding, std::string codec,
                              std::string float_format) {
    meshioplusplus::detail::provenance_set_target(format, encoding, codec, float_format);
}

val read_provenance_js(std::string path) {
    return with_js_errors([&]() -> val {
        auto found = meshioplusplus::detail::read_provenance_lines(path);
        val lines = val::array();
        for (std::size_t i = 0; i < found.mLines.size(); ++i)
            lines.set(js_num(i), found.mLines[i]);
        val out = val::object();
        out.set("lines", lines);
        out.set("recognised", found.mRecognised);
        return out;
    });
}

}  // namespace

void init_js_ops_volume() {
    emscripten::function("undoGreen", &undo_green_js);
    emscripten::function("undoGreenFine", &undo_green_fine_js);
    emscripten::function("graphPartitionerNames", &graph_partitioner_names_js);
    emscripten::function("subdivideSurface", &subdivide_surface_js);
    emscripten::function("convertUnits", &convert_units_js);
    emscripten::function("setFieldUnit", &set_field_unit_js);
    emscripten::function("fieldUnit", &field_unit_js);
    emscripten::function("meshCrs", &mesh_crs_js);
    emscripten::function("setMeshCrs", &set_mesh_crs_js);
    emscripten::function("meshBoolean", &mesh_boolean_js);
    emscripten::function("hasBooleanProvider", &has_boolean_provider_js);
    emscripten::function("projectToCad", &project_to_cad_js);
    emscripten::function("tetrahedralize", &tetrahedralize_js);
    emscripten::function("hasNetgen", &has_netgen_js);
    emscripten::function("hasMmg", &has_mmg_js);
    emscripten::function("hasMmgElas", &has_mmg_elas_js);
    emscripten::function("adapt", &adapt_js);
    emscripten::function("discretizeLevelset", &discretize_levelset_js);
    emscripten::function("meshDomain", &mesh_domain_js);
    emscripten::function("move", &move_js);
    emscripten::function("metricFromHessian", &metric_from_hessian_js);
    emscripten::function("convertCells", &convert_cells_ex_js);
    emscripten::function("partition", &partition_ex_js);
    emscripten::function("provenanceBegin", &provenance_begin_js);
    emscripten::function("provenanceEnd", &provenance_end_js);
    emscripten::function("provenanceNote", &provenance_note_js);
    emscripten::function("provenanceSetSource", &provenance_set_source_js);
    emscripten::function("provenanceSetTarget", &provenance_set_target_js);
    emscripten::function("readProvenance", &read_provenance_js);
    // Transient XDMF: the one stateful surface -- an opaque handle plus these
    // seven calls (see the block comment above their definitions for why it is
    // not an embind class_).
    emscripten::function("xdmfSeriesCreate", &xdmf_series_create_js);
    emscripten::function("exodusSeriesCreate", &exodus_series_create_js);
    emscripten::function("exodusSeriesAction", &exodus_series_action_js);
    emscripten::function("xdmfSeriesWritePointsCells", &xdmf_series_write_points_cells_js);
    emscripten::function("xdmfSeriesWriteData", &xdmf_series_write_data_js);
    emscripten::function("xdmfSeriesWriteDataArrays", &xdmf_series_write_data_arrays_js);
    emscripten::function("xdmfSeriesFlush", &xdmf_series_flush_js);
    emscripten::function("xdmfSeriesFinalize", &xdmf_series_finalize_js);
    emscripten::function("xdmfSeriesNumSteps", &xdmf_series_num_steps_js);
    emscripten::function("xdmfSeriesFinalized", &xdmf_series_finalized_js);
    emscripten::function("xdmfSeriesFree", &xdmf_series_free_js);
    // Stateful sequence reader: an opaque handle plus these eight calls (see
    // the block comment above their definitions for why it is not an
    // embind class_).
    emscripten::function("sequenceOpen", &sequence_open_js);
    emscripten::function("sequenceCount", &sequence_count_js);
    emscripten::function("sequencePath", &sequence_path_js);
    emscripten::function("sequenceStep", &sequence_step_js);
    emscripten::function("sequenceTime", &sequence_time_js);
    emscripten::function("sequenceTimeSource", &sequence_time_source_js);
    emscripten::function("sequenceRead", &sequence_read_js);
    emscripten::function("sequenceFree", &sequence_free_js);
}

}  // namespace meshioplusplus_js
