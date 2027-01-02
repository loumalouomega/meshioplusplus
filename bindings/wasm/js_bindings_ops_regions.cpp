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

// The JS API's ray casting, regions, contacts, graphs, deformation and field analysis.
// System includes
#include <cctype>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// External includes
#include <emscripten/bind.h>
#include <emscripten/val.h>

// Project includes
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/operations/interfaces.hpp"
#include "meshioplusplus/operations/hausdorff.hpp"
#include "meshioplusplus/operations/cast_rays.hpp"
#include "meshioplusplus/operations/surface_query.hpp"
#include "meshioplusplus/operations/locate_points.hpp"
#include "meshioplusplus/operations/mass_properties.hpp"
#include "meshioplusplus/operations/adjacency.hpp"
#include "meshioplusplus/operations/multiscale_graph.hpp"
#include "meshioplusplus/operations/eigenmodes.hpp"
#include "meshioplusplus/operations/intrinsic_delaunay.hpp"
#include "meshioplusplus/operations/mesh_operator.hpp"
#include "meshioplusplus/operations/smooth_field.hpp"
#include "meshioplusplus/operations/streamlines.hpp"
#include "meshioplusplus/operations/transfer_operator.hpp"
#include "meshioplusplus/operations/spectral_descriptors.hpp"
#include "meshioplusplus/operations/fvm_quality.hpp"
#include "meshioplusplus/operations/denoise_surface.hpp"
#include "meshioplusplus/operations/skeleton.hpp"
#include "meshioplusplus/operations/shortest_path.hpp"
#include "meshioplusplus/operations/dec_operators.hpp"
#include "meshioplusplus/operations/error_metric.hpp"
#include "meshioplusplus/operations/modal_decomposition.hpp"
#include "meshioplusplus/operations/mortar_interface.hpp"
#include "meshioplusplus/operations/vector_field_topology.hpp"
#include "meshioplusplus/operations/vortex_criteria.hpp"
#include "meshioplusplus/operations/morph.hpp"
#include "meshioplusplus/operations/untangle.hpp"
#include "meshioplusplus/operations/metric.hpp"
#include "meshioplusplus/operations/periodic.hpp"
#include "meshioplusplus/operations/region_ops.hpp"
#include "meshioplusplus/operations/repair.hpp"
#include "meshioplusplus/operations/shrinkwrap.hpp"
#include "meshioplusplus/operations/sobolev_deform.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/operations/sdf.hpp"
#include "meshioplusplus/operations/gradient.hpp"
#include "meshioplusplus/operations/transform.hpp"
#include "js_bindings_internal.hpp"

namespace meshioplusplus_js {

/**
 * @brief The (sampled) Hausdorff distance between two surfaces. See
 * operations/hausdorff.hpp.
 */
val hausdorff_distance_js(const val& rA, const val& rB, double faceSamples,
                          const std::string& rRegionA, const std::string& rRegionB) {
    return with_js_errors([&]() -> val {
        meshioplusplus::HausdorffOptions options;
        options.mFaceSamples = static_cast<std::int64_t>(faceSamples);
        options.mRegionA = rRegionA;
        options.mRegionB = rRegionB;
        const meshioplusplus::HausdorffResult r =
            meshioplusplus::hausdorff_distance(val_to_mesh(rA), val_to_mesh(rB), options);
        val out = val::object();
        out.set("distance", r.mDistance);
        out.set("aToB", r.mAtoB);
        out.set("bToA", r.mBtoA);
        out.set("meanAToB", r.mMeanAtoB);
        out.set("rmsAToB", r.mRmsAtoB);
        out.set("meanBToA", r.mMeanBtoA);
        out.set("rmsBToA", r.mRmsBtoA);
        out.set("numSamplesA", static_cast<double>(r.mNumSamplesA));
        out.set("numSamplesB", static_cast<double>(r.mNumSamplesB));
        out.set("worstPointA", float64_array_from(r.mWorstPointA.data(), 3));
        out.set("worstPointB", float64_array_from(r.mWorstPointB.data(), 3));
        return out;
    });
}

std::vector<double> js_flat_doubles(const val& rArr) {
    const unsigned n = rArr["length"].as<unsigned>();
    std::vector<double> out(n);
    for (unsigned i = 0; i < n; ++i)
        out[i] = rArr[i].as<double>();
    return out;
}

/**
 * @brief The nearest surface hit of a batch of rays. See operations/cast_rays.hpp.
 * `origins` and `directions` are flat `[x, y, z, ...]` arrays (`directions` of
 * length 3 serves every ray). Returns `{hit, distance, point, normal, cell,
 * numHits}`: `hit` and `cell` are `Int32Array`s (`cell` the 0-based input cell,
 * -1 on a miss), the rest `Float64Array`s.
 */
// A CastRaysResult as the object `castRays` and `surfaceQueryCastRays` return.
val cast_rays_result_to_val(const meshioplusplus::CastRaysResult& r, bool allHits) {
    std::vector<std::int32_t> hit(r.mHit.begin(), r.mHit.end());
    std::vector<std::int32_t> cell(r.mCell.begin(), r.mCell.end());
    val out = val::object();
    out.set("hit", int32_array_from(hit.data(), hit.size()));
    out.set("distance", float64_array_from(r.mDistance.data(), r.mDistance.size()));
    out.set("point", float64_array_from(r.mPoint.data(), r.mPoint.size()));
    out.set("normal", float64_array_from(r.mNormal.data(), r.mNormal.size()));
    out.set("cell", int32_array_from(cell.data(), cell.size()));
    out.set("numHits", static_cast<double>(r.mNumHits));
    if (allHits) {
        std::vector<std::int32_t> ro(r.mRayOffset.begin(), r.mRayOffset.end());
        out.set("rayOffset", int32_array_from(ro.data(), ro.size()));
    }
    return out;
}

val cast_rays_js(const val& rMesh, const val& rOrigins, const val& rDirections, double maxDistance,
                 const std::string& rRegion, bool allHits) {
    return with_js_errors([&]() -> val {
        meshioplusplus::CastRaysOptions options;
        options.mMaxDistance = maxDistance;
        options.mRegion = rRegion;
        options.mAllHits = allHits;
        const meshioplusplus::CastRaysResult r = meshioplusplus::cast_rays(
            val_to_mesh(rMesh), js_flat_doubles(rOrigins), js_flat_doubles(rDirections), options);
        return cast_rays_result_to_val(r, allHits);
    });
}

// The surface query handles (roadmap 9.3.2): an integer handle into a
// module-local table, as the sequence and series handles are.
std::unordered_map<int, meshioplusplus::SurfaceQuery>& surface_query_table() {
    static std::unordered_map<int, meshioplusplus::SurfaceQuery> table;
    return table;
}

const meshioplusplus::SurfaceQuery& surface_query_lookup(int handle) {
    auto it = surface_query_table().find(handle);
    if (it == surface_query_table().end())
        throw std::invalid_argument("meshio++ (wasm): invalid or already-freed surface query " +
                                    std::to_string(handle));
    return it->second;
}

int surface_query_create_js(const val& rMesh, const std::string& rRegion) {
    return with_js_errors([&]() -> int {
        static int next_handle = 1;
        meshioplusplus::SurfaceQuery query(val_to_mesh(rMesh), rRegion);
        const int handle = next_handle++;
        surface_query_table().emplace(handle, std::move(query));
        return handle;
    });
}

double surface_query_num_triangles_js(int handle) {
    return with_js_errors([&]() -> double {
        return static_cast<double>(surface_query_lookup(handle).NumTriangles());
    });
}

val surface_query_cast_rays_js(int handle, const val& rOrigins, const val& rDirections,
                               double maxDistance, bool allHits) {
    return with_js_errors([&]() -> val {
        meshioplusplus::CastRaysOptions options;
        options.mMaxDistance = maxDistance;
        options.mAllHits = allHits;
        return cast_rays_result_to_val(
            surface_query_lookup(handle).CastRays(js_flat_doubles(rOrigins),
                                                  js_flat_doubles(rDirections), options),
            allHits);
    });
}

val surface_query_closest_points_js(int handle, const val& rPoints) {
    return with_js_errors([&]() -> val {
        const meshioplusplus::SurfaceClosestResult r =
            surface_query_lookup(handle).ClosestPoints(js_flat_doubles(rPoints));
        std::vector<std::int32_t> cell(r.mCell.begin(), r.mCell.end());
        val out = val::object();
        out.set("point", float64_array_from(r.mPoint.data(), r.mPoint.size()));
        out.set("distance", float64_array_from(r.mDistance.data(), r.mDistance.size()));
        out.set("cell", int32_array_from(cell.data(), cell.size()));
        return out;
    });
}

void surface_query_free_js(int handle) {
    surface_query_table().erase(handle);
}

/**
 * @brief The cell containing each point. See operations/locate_points.hpp.
 * `points` is a flat `[x, y, z, ...]` array. Returns `{cell, nodes,
 * barycentric, numLocated}`: `cell` (0-based input cell, -1 outside) and
 * `nodes` (four 0-based point ids per point, -1 for none or padding) are
 * `Int32Array`s, `barycentric` (four weights per point) a `Float64Array`.
 */
val locate_points_js(const val& rMesh, const val& rPoints, double tolerance) {
    return with_js_errors([&]() -> val {
        meshioplusplus::LocatePointsOptions options;
        options.mTolerance = tolerance;
        const meshioplusplus::LocatePointsResult r =
            meshioplusplus::locate_points(val_to_mesh(rMesh), js_flat_doubles(rPoints), options);
        std::vector<std::int32_t> cell(r.mCell.begin(), r.mCell.end());
        std::vector<std::int32_t> nodes(r.mNodes.begin(), r.mNodes.end());
        val out = val::object();
        out.set("cell", int32_array_from(cell.data(), cell.size()));
        out.set("nodes", int32_array_from(nodes.data(), nodes.size()));
        out.set("barycentric", float64_array_from(r.mBarycentric.data(), r.mBarycentric.size()));
        out.set("numLocated", static_cast<double>(r.mNumLocated));
        return out;
    });
}

/**
 * @brief Mass, centre of mass and inertia of a body. See
 * operations/mass_properties.hpp.
 */
val mass_entry_to_js(const meshioplusplus::MassProperties& rP) {
    val out = val::object();
    out.set("name", rP.mName);
    out.set("numCells", static_cast<double>(rP.mNumCells));
    out.set("measure", rP.mMeasure);
    out.set("mass", rP.mMass);
    out.set("centre", float64_array_from(rP.mCentre.data(), 3));
    out.set("inertia", float64_array_from(rP.mInertia.data(), 6));
    out.set("principalMoments", float64_array_from(rP.mPrincipalMoments.data(), 3));
    out.set("principalAxes", float64_array_from(rP.mPrincipalAxes.data(), 9));
    out.set("gyrationRadii", float64_array_from(rP.mGyrationRadii.data(), 3));
    return out;
}

val mass_properties_js(const val& rMesh, double density, const std::string& rDensityArray,
                       const std::string& rRegion, double thickness, const std::string& rAbout) {
    return with_js_errors([&]() -> val {
        meshioplusplus::MassPropertiesOptions options;
        options.mDensity = density;
        options.mDensityArray = rDensityArray;
        options.mRegion = rRegion;
        options.mThickness = thickness;
        options.mAbout = meshioplusplus::mass_about_from_name(rAbout);
        const meshioplusplus::MassPropertiesReport r =
            meshioplusplus::mass_properties(val_to_mesh(rMesh), options);
        val out = val::object();
        out.set("kind", r.mKind);
        out.set("total", mass_entry_to_js(r.mTotal));
        val regions = val::array();
        for (std::size_t i = 0; i < r.mRegions.size(); ++i)
            regions.set(static_cast<unsigned>(i), mass_entry_to_js(r.mRegions[i]));
        out.set("regions", regions);
        val warnings = val::array();
        for (std::size_t i = 0; i < r.mWarnings.size(); ++i)
            warnings.set(static_cast<unsigned>(i), r.mWarnings[i]);
        out.set("warnings", warnings);
        return out;
    });
}

// A region selector from a JS string (a name) or {name, kind?, dim?, tag?}.
meshioplusplus::RegionSelector js_region_selector(const val& rSel) {
    meshioplusplus::RegionSelector s;
    if (rSel.isString()) {
        s.mName = rSel.as<std::string>();
        return s;
    }
    s.mName = rSel["name"].as<std::string>();
    const val kind = rSel["kind"];
    if (!kind.isUndefined() && !kind.isNull())
        s.mKind = static_cast<std::int32_t>(
            meshioplusplus::region_kind_from_name(kind.as<std::string>()));
    const val dim = rSel["dim"];
    if (!dim.isUndefined() && !dim.isNull())
        s.mDim = static_cast<std::int64_t>(dim.as<double>());
    const val tag = rSel["tag"];
    if (!tag.isUndefined() && !tag.isNull())
        s.mTag = static_cast<std::int64_t>(tag.as<double>());
    return s;
}

/**
 * @brief Region set algebra and bookkeeping: `edits` is an array of
 * {op, inputs, output?, dim?, tag?, keepInputs?}. See
 * operations/region_ops.hpp.
 */
val edit_regions_js(const val& rMeshObj, const val& rEdits) {
    return with_js_errors([&]() -> val {
        std::vector<meshioplusplus::RegionEdit> edits;
        const std::size_t n = js_size(rEdits["length"]);
        for (std::size_t i = 0; i < n; ++i) {
            const val e = rEdits[js_num(i)];
            meshioplusplus::RegionEdit edit;
            edit.mOp = meshioplusplus::region_op_from_name(e["op"].as<std::string>());
            const val inputs = e["inputs"];
            const std::size_t ni = js_size(inputs["length"]);
            for (std::size_t k = 0; k < ni; ++k)
                edit.mInputs.push_back(js_region_selector(inputs[js_num(k)]));
            const val output = e["output"];
            if (!output.isUndefined() && !output.isNull())
                edit.mOutputName = output.as<std::string>();
            const val dim = e["dim"];
            if (!dim.isUndefined() && !dim.isNull())
                edit.mOutputDim = static_cast<std::int64_t>(dim.as<double>());
            const val tag = e["tag"];
            if (!tag.isUndefined() && !tag.isNull())
                edit.mOutputTag = static_cast<std::int64_t>(tag.as<double>());
            const val keep = e["keepInputs"];
            if (!keep.isUndefined() && !keep.isNull())
                edit.mKeepInputs = keep.as<bool>();
            edits.push_back(std::move(edit));
        }
        return mesh_to_val(meshioplusplus::edit_regions(val_to_mesh(rMeshObj), edits));
    });
}

/** @brief Conforming shared facets between selected regions or cell blocks. */
val region_adjacency_js(const val& rMeshObj, const val& rRegions) {
    return with_js_errors([&]() -> val {
        std::vector<meshioplusplus::RegionSelector> selectors;
        if (!rRegions.isUndefined() && !rRegions.isNull()) {
            const std::size_t n = js_size(rRegions["length"]);
            selectors.reserve(n);
            for (std::size_t i = 0; i < n; ++i)
                selectors.push_back(js_region_selector(rRegions[js_num(i)]));
        }
        return mesh_to_val(meshioplusplus::region_adjacency(val_to_mesh(rMeshObj), selectors));
    });
}

val find_interface_js(const val& rMeshA, const val& rRegionA, const val& rRegionB,
                      const val& rOptions) {
    return with_js_errors([&]() -> val {
        const val mesh_b_obj = rOptions["meshB"];
        meshioplusplus::FindInterfaceOptions options;
        const val mode = rOptions["mode"];
        if (!mode.isUndefined() && !mode.isNull()) {
            const std::string name = mode.as<std::string>();
            if (name == "conforming")
                options.mMode = meshioplusplus::InterfaceMode::Conforming;
            else if (name == "proximity")
                options.mMode = meshioplusplus::InterfaceMode::Proximity;
            else
                throw std::invalid_argument(
                    "meshio++: find_interface: mode must be conforming or proximity");
        }
        const val master = rOptions["master"];
        if (!master.isUndefined() && !master.isNull()) {
            const std::string name = master.as<std::string>();
            if (name == "a")
                options.mMaster = meshioplusplus::InterfaceMaster::A;
            else if (name == "b")
                options.mMaster = meshioplusplus::InterfaceMaster::B;
            else
                throw std::invalid_argument("meshio++: find_interface: master must be a or b");
        }
        const val gap = rOptions["gapTolerance"];
        const val angle = rOptions["angleTolerance"];
        const val overlap = rOptions["overlapTolerance"];
        if (!gap.isUndefined() && !gap.isNull())
            options.mGapTolerance = gap.as<double>();
        if (!angle.isUndefined() && !angle.isNull())
            options.mAngleTolerance = angle.as<double>();
        if (!overlap.isUndefined() && !overlap.isNull())
            options.mOverlapTolerance = overlap.as<double>();
        const meshioplusplus::Mesh mesh_a = val_to_mesh(rMeshA);
        const meshioplusplus::RegionSelector selector_a = js_region_selector(rRegionA);
        const meshioplusplus::RegionSelector selector_b = js_region_selector(rRegionB);
        meshioplusplus::FindInterfaceResult result =
            mesh_b_obj.isUndefined() || mesh_b_obj.isNull()
                ? meshioplusplus::find_interface(mesh_a, selector_a, selector_b, options)
                : meshioplusplus::find_interface(mesh_a, selector_a, val_to_mesh(mesh_b_obj),
                                                 selector_b, options);
        auto side_to_val = [](const meshioplusplus::Region& rSide) {
            val entries = val::array();
            for (std::size_t i = 0; i < rSide.mEntries.Shape()[0]; ++i) {
                val entry = val::array();
                entry.call<void>("push",
                                 static_cast<double>(rSide.mEntries.As<std::int64_t>()[2 * i]));
                entry.call<void>("push",
                                 static_cast<double>(rSide.mEntries.As<std::int64_t>()[2 * i + 1]));
                entries.call<void>("push", entry);
            }
            return entries;
        };
        val report = val::object();
        report.set("numPairs", static_cast<double>(result.mReport.mNumPairs));
        report.set("area", result.mReport.mArea);
        report.set("maxGap", result.mReport.mMaxGap);
        report.set("unmatchedA", static_cast<double>(result.mReport.mUnmatchedA));
        report.set("unmatchedB", static_cast<double>(result.mReport.mUnmatchedB));
        report.set("sideA", side_to_val(result.mSideA));
        report.set("sideB", side_to_val(result.mSideB));
        val out = val::object();
        out.set("mesh", mesh_to_val(result.mMesh));
        out.set("report", report);
        return out;
    });
}

val contact_pairs_js(const val& rSlaveObj, const val& rSlavePoints, const val& rMasterCells,
                     const val& rOptions) {
    return with_js_errors([&]() -> val {
        const val master_mesh_obj = rOptions["masterMesh"];
        meshioplusplus::ContactPairsOptions options;
        const val tolerance = rOptions["tolerance"];
        const val complete = rOptions["requireComplete"];
        if (!tolerance.isUndefined() && !tolerance.isNull())
            options.mTolerance = tolerance.as<double>();
        if (!complete.isUndefined() && !complete.isNull())
            options.mRequireComplete = complete.as<bool>();
        const meshioplusplus::Mesh slave = val_to_mesh(rSlaveObj);
        const meshioplusplus::Mesh master =
            master_mesh_obj.isUndefined() || master_mesh_obj.isNull()
                ? slave
                : val_to_mesh(master_mesh_obj);
        const meshioplusplus::ContactPairsResult result =
            meshioplusplus::contact_pairs(slave, js_region_selector(rSlavePoints), master,
                                          js_region_selector(rMasterCells), options);
        val out = val::object();
        out.set("slavePoint", ndarray_to_int32_array(result.mSlavePoint));
        out.set("masterCell", ndarray_to_int32_array(result.mMasterCell));
        out.set("masterFacet", ndarray_to_int32_array(result.mMasterFacet));
        out.set("masterSubfacet", ndarray_to_int32_array(result.mMasterSubfacet));
        out.set("localCoordinates", ndarray_to_float64_array(result.mLocalCoordinates));
        out.set("closestPoint", ndarray_to_float64_array(result.mClosestPoint));
        out.set("gap", ndarray_to_float64_array(result.mGap));
        out.set("normal", ndarray_to_float64_array(result.mNormal));
        out.set("unmatched", ndarray_to_int32_array(result.mUnmatched));
        return out;
    });
}

val split_interface_js(const val& rMeshObj, const val& rSide, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SplitInterfaceOptions options;
        const val add_cohesive = rOptions["addCohesive"];
        if (!add_cohesive.isUndefined() && !add_cohesive.isNull())
            options.mAddCohesive = add_cohesive.as<bool>();
        const meshioplusplus::SplitInterfaceResult result = meshioplusplus::split_interface(
            val_to_mesh(rMeshObj), js_region_selector(rSide), options);
        val report = val::object();
        report.set("numDuplicatedPoints", static_cast<double>(result.mNumDuplicatedPoints));
        report.set("numCohesiveCells", static_cast<double>(result.mNumCohesiveCells));
        val out = val::object();
        out.set("mesh", mesh_to_val(result.mMesh));
        out.set("report", report);
        return out;
    });
}

/**
 * @brief Periodic node pairs between two regions under a row-major 4x4
 * affine `matrix` (16 numbers). See operations/periodic.hpp.
 */
val match_periodic_nodes_js(const val& rMeshObj, const val& rSlave, const val& rMaster,
                            const val& rMatrix, double atol, bool requireComplete) {
    return with_js_errors([&]() -> val {
        const std::vector<double> m = emscripten::vecFromJSArray<double>(rMatrix);
        if (m.size() != 16)
            throw std::invalid_argument(
                "meshio++: match_periodic_nodes: the matrix must be 16 numbers (row-major 4x4)");
        meshioplusplus::PeriodicOptions options;
        options.mTransform = meshioplusplus::transform_from_matrix(m.data());
        options.mAtol = atol;
        options.mRequireComplete = requireComplete;
        const meshioplusplus::PeriodicPairs r =
            meshioplusplus::match_periodic_nodes(val_to_mesh(rMeshObj), js_region_selector(rSlave),
                                                 js_region_selector(rMaster), options);
        val out = val::object();
        out.set("slave", ndarray_to_int32_array(r.mSlave));
        out.set("master", ndarray_to_int32_array(r.mMaster));
        out.set("unmatched", ndarray_to_int32_array(r.mUnmatched));
        out.set("numFixed", static_cast<double>(r.mNumFixed));
        out.set("maxResidual", r.mMaxResidual);
        return out;
    });
}

/**
 * @brief The node / clique / cell graph in CSR form (0-based, Int32Array --
 * throws past 2^31 entries). See operations/adjacency.hpp.
 */
val adjacency_js(const val& rMeshObj, const std::string& rKind) {
    return with_js_errors([&]() -> val {
        const meshioplusplus::AdjacencyKind kind =
            meshioplusplus::adjacency_kind_from_name(rKind.empty() ? "node" : rKind);
        const meshioplusplus::Adjacency g = meshioplusplus::adjacency(val_to_mesh(rMeshObj), kind);
        val out = val::object();
        out.set("indptr", ndarray_to_int32_array(g.mIndptr));
        out.set("indices", ndarray_to_int32_array(g.mIndices));
        return out;
    });
}

/**
 * @brief The mesh's graph and its coarsenings; ids are Int32Array (throws past 2^31).
 * See operations/multiscale_graph.hpp.
 */
val multiscale_graph_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::MultiscaleGraphOptions options;
        const auto given = [&](const char* pKey) {
            return !rOptions.isUndefined() && !rOptions.isNull() && !rOptions[pKey].isUndefined() &&
                   !rOptions[pKey].isNull();
        };
        if (given("numLevels"))
            options.mNumLevels = static_cast<std::int64_t>(rOptions["numLevels"].as<double>());
        if (given("coarsening"))
            options.mCoarsening = meshioplusplus::multiscale_coarsening_from_name(
                rOptions["coarsening"].as<std::string>());
        if (given("kind"))
            options.mKind =
                meshioplusplus::adjacency_kind_from_name(rOptions["kind"].as<std::string>());
        else if (options.mCoarsening == meshioplusplus::MultiscaleCoarsening::Agglomerate)
            options.mKind = meshioplusplus::AdjacencyKind::Cell;
        if (given("ratio"))
            options.mRatio = rOptions["ratio"].as<double>();
        if (given("edgeFeatures"))
            options.mEdgeFeatures = rOptions["edgeFeatures"].as<bool>();
        if (given("worldRadius"))
            options.mWorldRadius = rOptions["worldRadius"].as<double>();
        const meshioplusplus::MultiscaleGraph g =
            meshioplusplus::multiscale_graph(val_to_mesh(rMeshObj), options);
        const auto ints = [](const meshioplusplus::NDArray& rValues) {
            return rValues.Shape().empty() ? val::null() : ndarray_to_int32_array(rValues);
        };
        const auto reals = [](const meshioplusplus::NDArray& rValues) {
            return rValues.Shape().empty() ? val::null() : ndarray_to_float64_array(rValues);
        };
        val levels = val::array();
        for (const meshioplusplus::MultiscaleGraphLevel& r_level : g.mLevels) {
            val level = val::object();
            level.set("points", reals(r_level.mPoints));
            level.set("pointDim", static_cast<double>(r_level.mPoints.Shape()[1]));
            level.set("edgeIndex", ints(r_level.mEdgeIndex));
            level.set("edgeFeatures", reals(r_level.mEdgeFeatures));
            level.set("ids", ints(r_level.mIds));
            level.set("indptr", ints(r_level.mIndptr));
            level.set("indices", ints(r_level.mIndices));
            level.set("weights", reals(r_level.mWeights));
            levels.call<void>("push", level);
        }
        val out = val::object();
        out.set("levels", levels);
        out.set("worldEdgeIndex", ints(g.mWorldEdgeIndex));
        out.set("worldEdgeFeatures", reals(g.mWorldEdgeFeatures));
        return out;
    });
}

/**
 * @brief Writes the mesh's graph to @p rPath (in MEMFS) as a METIS or Scotch
 * graph file; an empty @p rFormat infers it from the extension.
 */
val write_graph_js(const val& rMeshObj, const std::string& rPath, const std::string& rKind,
                   const std::string& rFormat) {
    return with_js_errors([&]() -> val {
        const meshioplusplus::AdjacencyKind kind =
            meshioplusplus::adjacency_kind_from_name(rKind.empty() ? "node" : rKind);
        const meshioplusplus::GraphFormat format =
            rFormat.empty() ? meshioplusplus::graph_format_for_path(rPath)
                            : meshioplusplus::graph_format_from_name(rFormat);
        const meshioplusplus::GraphSummary s = meshioplusplus::write_graph(
            rPath, meshioplusplus::adjacency(val_to_mesh(rMeshObj), kind), format);
        val out = val::object();
        out.set("format",
                std::string(format == meshioplusplus::GraphFormat::Metis ? "metis" : "scotch"));
        out.set("numVertices", static_cast<double>(s.mNumVertices));
        out.set("numEdges", static_cast<double>(s.mNumEdges));
        out.set("maxDegree", static_cast<double>(s.mMaxDegree));
        return out;
    });
}

/**
 * @brief Surface repair: orientation by the topological half-edge rule,
 * fan-filled holes wound to agree with the surrounding surface, and bowtie
 * splitting. See operations/repair.hpp.
 */
val repair_js(const val& rMeshObj, bool fixOrientation, bool orientOutward, bool fillHoles,
              bool splitNonManifold, double maxHoleEdges, double weldTolerance,
              bool recordProvenance, const std::string& rFillStyle, const std::string& rOrient,
              double maxHoleSize, bool refine) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RepairOptions options;
        options.mFillStyle = meshioplusplus::repair_fill_style_from_name(rFillStyle);
        options.mOrient = rOrient;
        options.mMaxHoleSize = maxHoleSize;
        options.mRefineHoles = refine;
        options.mFixOrientation = fixOrientation;
        options.mOrientOutward = orientOutward;
        options.mFillHoles = fillHoles;
        options.mSplitNonManifold = splitNonManifold;
        options.mMaxHoleEdges = static_cast<std::int64_t>(maxHoleEdges);
        options.mWeldTolerance = weldTolerance;
        options.mRecordProvenance = recordProvenance;
        meshioplusplus::RepairResult r = meshioplusplus::repair(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("qualityBefore", quality_to_val(r.mQualityBefore));
        out.set("qualityAfter", quality_to_val(r.mQualityAfter));
        out.set("numFlipped", static_cast<double>(r.mNumFlipped));
        out.set("numComponents", static_cast<double>(r.mNumComponents));
        out.set("largestComponent", static_cast<double>(r.mLargestComponent));
        out.set("numOrientedOutward", static_cast<double>(r.mNumOrientedOutward));
        out.set("numUnorientable", static_cast<double>(r.mNumUnorientable));
        out.set("numVerticesSplit", static_cast<double>(r.mNumVerticesSplit));
        out.set("numHolesDetected", static_cast<double>(r.mNumHolesDetected));
        out.set("numHolesFilled", static_cast<double>(r.mNumHolesFilled));
        out.set("numHolesSkipped", static_cast<double>(r.mNumHolesSkipped));
        out.set("numFacesAdded", static_cast<double>(r.mNumFacesAdded));
        out.set("numPointsAdded", static_cast<double>(r.mNumPointsAdded));
        out.set("pointsWelded", static_cast<double>(r.mPointsWelded));
        return out;
    });
}

/**
 * @brief Project a mesh's points onto a target triangle surface. One
 * projection, offset along the hit FEATURE's pseudonormal. See
 * operations/shrinkwrap.hpp.
 */
val shrinkwrap_js(const val& rMeshObj, const val& rTargetObj, double offset, double maxDistance,
                  const std::string& rWeights, const std::string& rTargetRegion,
                  const std::string& rNormalWeight, bool recordDistance, bool recordClosestCell) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ShrinkwrapOptions options;
        options.mOffset = offset;
        options.mMaxDistance = maxDistance;
        options.mWeights = rWeights;
        options.mTargetRegion = rTargetRegion;
        options.mNormalWeight = meshioplusplus::sdf_weight_from_name(rNormalWeight);
        options.mRecordDistance = recordDistance;
        options.mRecordClosestCell = recordClosestCell;
        meshioplusplus::ShrinkwrapResult r =
            meshioplusplus::shrinkwrap(val_to_mesh(rMeshObj), val_to_mesh(rTargetObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("quality", quality_to_val(r.mQuality));
        out.set("numProjected", static_cast<double>(r.mNumProjected));
        out.set("numMissed", static_cast<double>(r.mNumMissed));
        out.set("numSkipped", static_cast<double>(r.mNumSkipped));
        out.set("maxDisplacement", r.mMaxDisplacement);
        return out;
    });
}

/**
 * @brief Sobolev (Helmholtz-filtered) deformation over the mesh's own P1
 * operators. See operations/sobolev_deform.hpp.
 */
val sobolev_deform_js(const val& rMeshObj, const std::string& rArray, double lengthScale,
                      const std::string& rFixedPointsArray, bool fixBoundary, bool recordFiltered,
                      double maxIterations, double tolerance) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SobolevOptions options;
        options.mArrayName = rArray;
        options.mLengthScale = lengthScale;
        options.mFixedPointsArray = rFixedPointsArray;
        options.mFixBoundary = fixBoundary;
        options.mRecordFiltered = recordFiltered;
        options.mMaxIterations = static_cast<int>(maxIterations);
        options.mTolerance = tolerance;
        meshioplusplus::SobolevResult r =
            meshioplusplus::sobolev_deform(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numIterations", static_cast<double>(r.mNumIterations));
        out.set("residual", r.mResidual);
        out.set("converged", r.mConverged);
        out.set("numFixed", static_cast<double>(r.mNumFixed));
        out.set("numIsolated", static_cast<double>(r.mNumIsolated));
        out.set("maxDisplacement", r.mMaxDisplacement);
        return out;
    });
}

/**
 * @brief The metric toolbox. @p rOptions is `{arrays (required), output,
 * targetVertices, norm, hmin, hmax, gradation, maxSweeps}`. See
 * operations/metric.hpp.
 */
val prepare_metric_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::PrepareMetricOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("arrays"))
                options.mArrays = emscripten::vecFromJSArray<std::string>(rOptions["arrays"]);
            if (rOptions.hasOwnProperty("output"))
                options.mOutput = rOptions["output"].as<std::string>();
            const auto number = [&](const char* pKey, double& rOut) {
                if (rOptions.hasOwnProperty(pKey))
                    rOut = rOptions[pKey].as<double>();
            };
            number("targetVertices", options.mTargetVertices);
            number("norm", options.mNorm);
            number("hmin", options.mHmin);
            number("hmax", options.mHmax);
            number("gradation", options.mGradation);
            if (rOptions.hasOwnProperty("maxSweeps"))
                options.mMaxSweeps = static_cast<std::int64_t>(rOptions["maxSweeps"].as<double>());
        }
        meshioplusplus::PrepareMetricResult r =
            meshioplusplus::prepare_metric(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("complexityBefore", r.mComplexityBefore);
        out.set("complexityAfter", r.mComplexityAfter);
        out.set("numGraded", static_cast<double>(r.mNumGraded));
        out.set("sweeps", static_cast<double>(r.mSweeps));
        return out;
    });
}

/**
 * @brief Untangle tetrahedra and hexahedra. @p rOptions is `{fixBoundary,
 * frozen (a 0/1 array), rings, smooth, maxSweeps}`, every key optional. See
 * operations/untangle.hpp.
 */
val untangle_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::UntangleOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("fixBoundary"))
                options.mFixBoundary = rOptions["fixBoundary"].as<bool>();
            if (rOptions.hasOwnProperty("frozen")) {
                const std::vector<double> m =
                    emscripten::vecFromJSArray<double>(rOptions["frozen"]);
                for (const double v : m)
                    options.mFrozen.push_back(v != 0.0 ? 1 : 0);
            }
            if (rOptions.hasOwnProperty("rings"))
                options.mRings = static_cast<std::int64_t>(rOptions["rings"].as<double>());
            if (rOptions.hasOwnProperty("smooth"))
                options.mSmooth = rOptions["smooth"].as<bool>();
            if (rOptions.hasOwnProperty("maxSweeps"))
                options.mMaxSweeps = static_cast<std::int64_t>(rOptions["maxSweeps"].as<double>());
        }
        meshioplusplus::UntangleResult r = meshioplusplus::untangle(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numInvertedBefore", static_cast<double>(r.mNumInvertedBefore));
        out.set("numInvertedAfter", static_cast<double>(r.mNumInvertedAfter));
        out.set("minQualityBefore", r.mMinQualityBefore);
        out.set("minQualityAfter", r.mMinQualityAfter);
        out.set("sweeps", static_cast<double>(r.mSweeps));
        out.set("moves", static_cast<double>(r.mMoves));
        out.set("numQuadraticChecked", static_cast<double>(r.mNumQuadraticChecked));
        out.set("numQuadraticInvalid", static_cast<double>(r.mNumQuadraticInvalid));
        return out;
    });
}

/**
 * @brief Boundary-driven morphing. @p rOptions is `{array (required),
 * fixBoundary, constrainedArray, constrained (a 0/1 array), stiffening, steps,
 * allowInverted, tolerance, maxIterations}`. See operations/morph.hpp.
 */
val morph_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::MorphOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("array"))
                options.mArray = rOptions["array"].as<std::string>();
            if (rOptions.hasOwnProperty("fixBoundary"))
                options.mFixBoundary = rOptions["fixBoundary"].as<bool>();
            if (rOptions.hasOwnProperty("constrainedArray"))
                options.mConstrainedArray = rOptions["constrainedArray"].as<std::string>();
            if (rOptions.hasOwnProperty("constrained")) {
                const std::vector<double> m =
                    emscripten::vecFromJSArray<double>(rOptions["constrained"]);
                options.mConstrained.reserve(m.size());
                for (const double v : m)
                    options.mConstrained.push_back(v != 0.0 ? 1 : 0);
            }
            if (rOptions.hasOwnProperty("stiffening"))
                options.mStiffening = rOptions["stiffening"].as<double>();
            if (rOptions.hasOwnProperty("steps"))
                options.mSteps = static_cast<std::int64_t>(rOptions["steps"].as<double>());
            if (rOptions.hasOwnProperty("allowInverted"))
                options.mAllowInverted = rOptions["allowInverted"].as<bool>();
            if (rOptions.hasOwnProperty("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("maxIterations"))
                options.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxIterations"].as<double>());
        }
        meshioplusplus::MorphResult r = meshioplusplus::morph(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numConstrained", static_cast<double>(r.mNumConstrained));
        out.set("numFree", static_cast<double>(r.mNumFree));
        out.set("numInverted", static_cast<double>(r.mNumInverted));
        out.set("iterations", static_cast<double>(r.mIterations));
        out.set("maxDisplacement", r.mMaxDisplacement);
        out.set("converged", r.mConverged);
        return out;
    });
}

/**
 * @brief The lowest eigenpairs of a surface's Laplace-Beltrami operator.
 * @p rOptions is `{numModes, tolerance, maxIterations}`, every key optional.
 * See operations/eigenmodes.hpp.
 */
val laplacian_eigenmodes_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::EigenmodeOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("numModes"))
                options.mNumModes = static_cast<std::int64_t>(rOptions["numModes"].as<double>());
            if (rOptions.hasOwnProperty("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("maxIterations"))
                options.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxIterations"].as<double>());
            if (rOptions.hasOwnProperty("intrinsicDelaunay"))
                options.mIntrinsicDelaunay = rOptions["intrinsicDelaunay"].as<bool>();
        }
        meshioplusplus::EigenmodeResult r =
            meshioplusplus::laplacian_eigenmodes(val_to_mesh(rMeshObj), options);
        val values = val::array();
        for (const double v : r.mEigenvalues)
            values.call<void>("push", v);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("eigenvalues", values);
        out.set("iterations", static_cast<double>(r.mIterations));
        out.set("maxResidual", r.mMaxResidual);
        out.set("converged", r.mConverged);
        return out;
    });
}

namespace {

val sparse_op_to_val(const meshioplusplus::MeshOperatorResult& rOp) {
    val out = val::object();
    out.set("rows", static_cast<double>(rOp.mRows));
    out.set("cols", static_cast<double>(rOp.mCols));
    out.set("nnz", static_cast<double>(rOp.mValues.size()));
    val indptr = val::array();
    for (std::int64_t v : rOp.mIndptr)
        indptr.call<void>("push", static_cast<double>(v));
    val indices = val::array();
    for (std::int64_t v : rOp.mIndices)
        indices.call<void>("push", static_cast<double>(v));
    val values = val::array();
    for (double v : rOp.mValues)
        values.call<void>("push", v);
    out.set("indptr", indptr);
    out.set("indices", indices);
    out.set("values", values);
    return out;
}

meshioplusplus::MeshOperatorKind wasm_mesh_operator_kind_from_name(const std::string& rName) {
    if (rName == "laplacian")
        return meshioplusplus::MeshOperatorKind::Laplacian;
    if (rName == "mass_lumped")
        return meshioplusplus::MeshOperatorKind::MassLumped;
    if (rName == "mass_consistent")
        return meshioplusplus::MeshOperatorKind::MassConsistent;
    if (rName == "gradient")
        return meshioplusplus::MeshOperatorKind::Gradient;
    throw std::invalid_argument("meshOperator: unknown kind '" + rName + "'");
}

meshioplusplus::StreamlineDirection wasm_streamline_direction_from_name(const std::string& rName) {
    if (rName == "both")
        return meshioplusplus::StreamlineDirection::Both;
    if (rName == "forward")
        return meshioplusplus::StreamlineDirection::Forward;
    if (rName == "backward")
        return meshioplusplus::StreamlineDirection::Backward;
    throw std::invalid_argument("streamlines: unknown direction '" + rName + "'");
}

meshioplusplus::StreamlineIntegrator wasm_streamline_integrator_from_name(
    const std::string& rName) {
    if (rName == "rk4")
        return meshioplusplus::StreamlineIntegrator::RK4;
    if (rName == "rk45")
        return meshioplusplus::StreamlineIntegrator::RK45;
    throw std::invalid_argument("streamlines: unknown integrator '" + rName + "'");
}

}  // namespace

val mesh_operator_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::MeshOperatorOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("kind"))
                options.mKind =
                    wasm_mesh_operator_kind_from_name(rOptions["kind"].as<std::string>());
            if (rOptions.hasOwnProperty("intrinsicDelaunay"))
                options.mIntrinsicDelaunay = rOptions["intrinsicDelaunay"].as<bool>();
        }
        return sparse_op_to_val(meshioplusplus::mesh_operator(val_to_mesh(rMeshObj), options));
    });
}

/**
 * The cotangent Laplacian and lumped mass over a surface's intrinsic Delaunay
 * triangulation. See operations/intrinsic_delaunay.hpp.
 */
val intrinsic_delaunay_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::IntrinsicDelaunayOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("maxFlips"))
                options.mMaxFlips = static_cast<std::int64_t>(rOptions["maxFlips"].as<double>());
        }
        const meshioplusplus::IntrinsicDelaunayResult r =
            meshioplusplus::intrinsic_delaunay(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("laplacian", sparse_op_to_val(r.mLaplacian));
        out.set("mass", sparse_op_to_val(r.mMass));
        out.set("numFlips", static_cast<double>(r.mNumFlips));
        out.set("numInteriorEdges", static_cast<double>(r.mNumInteriorEdges));
        out.set("numBoundaryEdges", static_cast<double>(r.mNumBoundaryEdges));
        out.set("numFixedEdges", static_cast<double>(r.mNumFixedEdges));
        out.set("numNegativeBefore", static_cast<double>(r.mNumNegativeBefore));
        out.set("numNegativeAfter", static_cast<double>(r.mNumNegativeAfter));
        out.set("minCotanWeightBefore", r.mMinCotanWeightBefore);
        out.set("minCotanWeightAfter", r.mMinCotanWeightAfter);
        out.set("numDegenerate", static_cast<double>(r.mNumDegenerate));
        out.set("converged", r.mConverged);
        return out;
    });
}

namespace {

/// A string, or an array of them.
std::vector<std::string> wasm_math_names(const val& rNames) {
    if (rNames.isUndefined() || rNames.isNull())
        return {};
    if (rNames.isString())
        return {rNames.as<std::string>()};
    return emscripten::vecFromJSArray<std::string>(rNames);
}

/// An array of meshes as the steps of a sequence, `times` one per step.
meshioplusplus::SnapshotSource wasm_math_snapshots(const val& rMeshes, const val& rOptions) {
    meshioplusplus::SnapshotSource out;
    out.mNumSteps = js_size(rMeshes["length"]);
    if (!rOptions.isUndefined() && !rOptions.isNull() && rOptions.hasOwnProperty("times"))
        out.mTimes = js_flat_doubles(rOptions["times"]);
    out.mVisit = [rMeshes](std::size_t Index,
                           const std::function<void(const meshioplusplus::Mesh&)>& rUse) {
        rUse(val_to_mesh(rMeshes[js_num(Index)]));
    };
    return out;
}

val wasm_math_ids(const std::vector<std::int64_t>& rIds) {
    const std::vector<std::int32_t> ids(rIds.begin(), rIds.end());
    return val::global("Int32Array").new_(emscripten::typed_memory_view(ids.size(), ids.data()));
}

val wasm_math_values(const std::vector<double>& rValues) {
    return val::global("Float64Array")
        .new_(emscripten::typed_memory_view(rValues.size(), rValues.data()));
}

}  // namespace

/// Size a mesh from a field's recovered Hessian. See doc/error_metric.md.
val error_metric_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ErrorMetricOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("array"))
                options.mArrayName = rOptions["array"].as<std::string>();
            if (rOptions.hasOwnProperty("targetVertices"))
                options.mTargetVertices = rOptions["targetVertices"].as<double>();
            if (rOptions.hasOwnProperty("norm"))
                options.mNorm = rOptions["norm"].as<double>();
            if (rOptions.hasOwnProperty("hmin"))
                options.mHmin = rOptions["hmin"].as<double>();
            if (rOptions.hasOwnProperty("hmax"))
                options.mHmax = rOptions["hmax"].as<double>();
            if (rOptions.hasOwnProperty("gradation"))
                options.mGradation = rOptions["gradation"].as<double>();
            if (rOptions.hasOwnProperty("output"))
                options.mOutput = rOptions["output"].as<std::string>();
            if (rOptions.hasOwnProperty("overwrite"))
                options.mOverwrite = rOptions["overwrite"].as<bool>();
        }
        const meshioplusplus::ErrorMetricResult r =
            meshioplusplus::error_metric(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("complexity", r.mComplexity);
        out.set("maxAnisotropy", r.mMaxAnisotropy);
        out.set("numGraded", static_cast<double>(r.mNumGraded));
        out.set("numUnrecovered", static_cast<double>(r.mNumUnrecovered));
        return out;
    });
}

/// Vortex criteria and wall shear stress. See doc/vortex_criteria.md.
val vortex_criteria_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::VortexCriteriaOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("velocity"))
                options.mVelocityField = rOptions["velocity"].as<std::string>();
            if (rOptions.hasOwnProperty("criteria")) {
                options.mCriteria = 0;
                for (const std::string& name : wasm_math_names(rOptions["criteria"]))
                    options.mCriteria |= meshioplusplus::vortex_criterion_from_name(name);
            }
            if (rOptions.hasOwnProperty("method"))
                options.mGradientMethod =
                    meshioplusplus::gradient_method_from_name(rOptions["method"].as<std::string>());
            if (rOptions.hasOwnProperty("location"))
                options.mLocation =
                    meshioplusplus::data_location_from_name(rOptions["location"].as<std::string>());
            if (rOptions.hasOwnProperty("viscosity"))
                options.mDynamicViscosity = rOptions["viscosity"].as<double>();
            if (rOptions.hasOwnProperty("wallRegions"))
                options.mWallRegions = wasm_math_names(rOptions["wallRegions"]);
            if (rOptions.hasOwnProperty("wallFacets"))
                options.mWallFacets = rOptions["wallFacets"].as<bool>();
            if (rOptions.hasOwnProperty("overwrite"))
                options.mOverwrite = rOptions["overwrite"].as<bool>();
        }
        const meshioplusplus::VortexCriteriaResult r =
            meshioplusplus::vortex_criteria(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numSkipped", static_cast<double>(r.mNumSkipped));
        out.set("numFallback", static_cast<double>(r.mNumFallback));
        out.set("numWallFacets", static_cast<double>(r.mNumWallFacets));
        out.set("numWallSkipped", static_cast<double>(r.mNumWallSkipped));
        out.set("wallArea", r.mWallArea);
        val wallForce = val::array();
        for (const double v : r.mWallForce)
            wallForce.call<void>("push", v);
        out.set("wallForce", wallForce);
        return out;
    });
}

/// Critical points and separatrices of a vector field. See doc/vector_field_topology.md.
val vector_field_topology_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::VectorFieldTopologyOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("array"))
                options.mArray = rOptions["array"].as<std::string>();
            if (rOptions.hasOwnProperty("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("maxIterations"))
                options.mMaxIterations = static_cast<decltype(options.mMaxIterations)>(
                    rOptions["maxIterations"].as<double>());
            if (rOptions.hasOwnProperty("mergeTolerance"))
                options.mMergeTolerance = rOptions["mergeTolerance"].as<double>();
            if (rOptions.hasOwnProperty("centerTolerance"))
                options.mCenterTolerance = rOptions["centerTolerance"].as<double>();
            if (rOptions.hasOwnProperty("offset"))
                options.mOffset = rOptions["offset"].as<double>();
            if (rOptions.hasOwnProperty("maxLength"))
                options.mMaxLength = rOptions["maxLength"].as<double>();
            if (rOptions.hasOwnProperty("maxSteps"))
                options.mMaxSteps =
                    static_cast<decltype(options.mMaxSteps)>(rOptions["maxSteps"].as<double>());
            if (rOptions.hasOwnProperty("separatrices"))
                options.mTraceSeparatrices = rOptions["separatrices"].as<bool>();
        }
        const meshioplusplus::VectorFieldTopologyResult r =
            meshioplusplus::vector_field_topology(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numAttractingNodes", static_cast<double>(r.mNumAttractingNodes));
        out.set("numRepellingNodes", static_cast<double>(r.mNumRepellingNodes));
        out.set("numAttractingFoci", static_cast<double>(r.mNumAttractingFoci));
        out.set("numRepellingFoci", static_cast<double>(r.mNumRepellingFoci));
        out.set("numSaddles", static_cast<double>(r.mNumSaddles));
        out.set("numCenters", static_cast<double>(r.mNumCenters));
        out.set("numDegenerate", static_cast<double>(r.mNumDegenerate));
        out.set("numSeparatrices", static_cast<double>(r.mNumSeparatrices));
        out.set("numConnected", static_cast<double>(r.mNumConnected));
        out.set("numSkipped", static_cast<double>(r.mNumSkipped));
        return out;
    });
}

/// Helmholtz-Hodge decomposition. See doc/dec_operators.md.
val helmholtz_hodge_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::HelmholtzHodgeOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("array"))
                options.mArray = rOptions["array"].as<std::string>();
            if (rOptions.hasOwnProperty("location"))
                options.mLocation =
                    meshioplusplus::data_location_from_name(rOptions["location"].as<std::string>());
            if (rOptions.hasOwnProperty("star"))
                options.mStar =
                    meshioplusplus::dec_star_from_name(rOptions["star"].as<std::string>());
            if (rOptions.hasOwnProperty("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("overwrite"))
                options.mOverwrite = rOptions["overwrite"].as<bool>();
        }
        const meshioplusplus::HelmholtzHodgeResult r =
            meshioplusplus::helmholtz_hodge(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("energy", r.mEnergy);
        out.set("energyExact", r.mEnergyExact);
        out.set("energyCoexact", r.mEnergyCoexact);
        out.set("energyHarmonic", r.mEnergyHarmonic);
        out.set("numEdges", static_cast<double>(r.mNumEdges));
        out.set("numClamped", static_cast<double>(r.mNumClamped));
        return out;
    });
}

/// Proper orthogonal decomposition of a sequence. See doc/modal_decomposition.md.
val sequence_pod_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SequencePodOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("field"))
                options.mField = rOptions["field"].as<std::string>();
            if (rOptions.hasOwnProperty("location"))
                options.mLocation =
                    meshioplusplus::data_location_from_name(rOptions["location"].as<std::string>());
            if (rOptions.hasOwnProperty("numModes"))
                options.mNumModes =
                    static_cast<decltype(options.mNumModes)>(rOptions["numModes"].as<double>());
            if (rOptions.hasOwnProperty("method"))
                options.mMethod =
                    meshioplusplus::pod_method_from_name(rOptions["method"].as<std::string>());
            if (rOptions.hasOwnProperty("oversampling"))
                options.mOversampling = static_cast<decltype(options.mOversampling)>(
                    rOptions["oversampling"].as<double>());
            if (rOptions.hasOwnProperty("powerIterations"))
                options.mPowerIterations = static_cast<decltype(options.mPowerIterations)>(
                    rOptions["powerIterations"].as<double>());
            if (rOptions.hasOwnProperty("seed"))
                options.mSeed = static_cast<decltype(options.mSeed)>(rOptions["seed"].as<double>());
            if (rOptions.hasOwnProperty("maxSnapshots"))
                options.mMaxSnapshots = static_cast<decltype(options.mMaxSnapshots)>(
                    rOptions["maxSnapshots"].as<double>());
            if (rOptions.hasOwnProperty("subtractMean"))
                options.mSubtractMean = rOptions["subtractMean"].as<bool>();
            if (rOptions.hasOwnProperty("massWeighted"))
                options.mMassWeighted = rOptions["massWeighted"].as<bool>();
        }
        const meshioplusplus::SequencePodResult r =
            meshioplusplus::sequence_pod(wasm_math_snapshots(rMeshObj, rOptions), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numSteps", static_cast<double>(r.mNumSteps));
        out.set("numModes", static_cast<double>(r.mNumModes));
        out.set("numReads", static_cast<double>(r.mNumReads));
        out.set("totalEnergy", r.mTotalEnergy);
        out.set("capturedEnergy", r.mCapturedEnergy);
        out.set("method", std::string(meshioplusplus::pod_method_name(r.mMethod)));
        return out;
    });
}

/// Dynamic mode decomposition of a sequence. See doc/modal_decomposition.md.
val sequence_dmd_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SequenceDmdOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("field"))
                options.mField = rOptions["field"].as<std::string>();
            if (rOptions.hasOwnProperty("location"))
                options.mLocation =
                    meshioplusplus::data_location_from_name(rOptions["location"].as<std::string>());
            if (rOptions.hasOwnProperty("rank"))
                options.mRank = static_cast<decltype(options.mRank)>(rOptions["rank"].as<double>());
            if (rOptions.hasOwnProperty("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("delays"))
                options.mDelays =
                    static_cast<decltype(options.mDelays)>(rOptions["delays"].as<double>());
            if (rOptions.hasOwnProperty("sparsity"))
                options.mSparsity = rOptions["sparsity"].as<double>();
            if (rOptions.hasOwnProperty("timeStep"))
                options.mTimeStep = rOptions["timeStep"].as<double>();
            if (rOptions.hasOwnProperty("method"))
                options.mMethod =
                    meshioplusplus::pod_method_from_name(rOptions["method"].as<std::string>());
            if (rOptions.hasOwnProperty("oversampling"))
                options.mOversampling = static_cast<decltype(options.mOversampling)>(
                    rOptions["oversampling"].as<double>());
            if (rOptions.hasOwnProperty("powerIterations"))
                options.mPowerIterations = static_cast<decltype(options.mPowerIterations)>(
                    rOptions["powerIterations"].as<double>());
            if (rOptions.hasOwnProperty("seed"))
                options.mSeed = static_cast<decltype(options.mSeed)>(rOptions["seed"].as<double>());
            if (rOptions.hasOwnProperty("maxSnapshots"))
                options.mMaxSnapshots = static_cast<decltype(options.mMaxSnapshots)>(
                    rOptions["maxSnapshots"].as<double>());
            if (rOptions.hasOwnProperty("maxDirections"))
                options.mMaxDirections = static_cast<decltype(options.mMaxDirections)>(
                    rOptions["maxDirections"].as<double>());
            if (rOptions.hasOwnProperty("subtractMean"))
                options.mSubtractMean = rOptions["subtractMean"].as<bool>();
            if (rOptions.hasOwnProperty("massWeighted"))
                options.mMassWeighted = rOptions["massWeighted"].as<bool>();
        }
        const meshioplusplus::SequenceDmdResult r =
            meshioplusplus::sequence_dmd(wasm_math_snapshots(rMeshObj, rOptions), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numSteps", static_cast<double>(r.mNumSteps));
        out.set("rank", static_cast<double>(r.mRank));
        out.set("numModes", static_cast<double>(r.mNumModes));
        out.set("numReads", static_cast<double>(r.mNumReads));
        out.set("timeStep", r.mTimeStep);
        out.set("residual", r.mResidual);
        return out;
    });
}

/// The mortar matrices between two non-matching surfaces. See doc/mortar_interface.md.
val mortar_interface_js(const val& rSlave, const val& rMaster, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::MortarInterfaceOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("slaveRegion"))
                options.mSlaveRegion = rOptions["slaveRegion"].as<std::string>();
            if (rOptions.hasOwnProperty("masterRegion"))
                options.mMasterRegion = rOptions["masterRegion"].as<std::string>();
            if (rOptions.hasOwnProperty("basis"))
                options.mBasis =
                    meshioplusplus::mortar_basis_from_name(rOptions["basis"].as<std::string>());
            if (rOptions.hasOwnProperty("maxGap"))
                options.mMaxGap = rOptions["maxGap"].as<double>();
            if (rOptions.hasOwnProperty("normalAngle"))
                options.mNormalAngle = rOptions["normalAngle"].as<double>();
            if (rOptions.hasOwnProperty("order"))
                options.mOrder =
                    static_cast<decltype(options.mOrder)>(rOptions["order"].as<double>());
            if (rOptions.hasOwnProperty("returnQuadrature"))
                options.mReturnQuadrature = rOptions["returnQuadrature"].as<bool>();
        }
        const meshioplusplus::MortarInterfaceResult r =
            meshioplusplus::mortar_interface(val_to_mesh(rSlave), val_to_mesh(rMaster), options);
        val out = val::object();
        out.set("d", sparse_op_to_val(r.mD));
        out.set("m", sparse_op_to_val(r.mM));
        out.set("p", sparse_op_to_val(r.mP));
        out.set("quadrature", options.mReturnQuadrature ? mesh_to_val(r.mQuadrature) : val::null());
        out.set("numSlaveFacets", static_cast<double>(r.mNumSlaveFacets));
        out.set("numMasterFacets", static_cast<double>(r.mNumMasterFacets));
        out.set("numPairs", static_cast<double>(r.mNumPairs));
        out.set("numQuadrature", static_cast<double>(r.mNumQuadrature));
        out.set("numPartial", static_cast<double>(r.mNumPartial));
        out.set("numUncovered", static_cast<double>(r.mNumUncovered));
        out.set("numLumped", static_cast<double>(r.mNumLumped));
        out.set("slaveArea", r.mSlaveArea);
        out.set("masterArea", r.mMasterArea);
        out.set("overlapArea", r.mOverlapArea);
        out.set("gap", r.mGap);
        out.set("maxGap", r.mMaxGap);
        return out;
    });
}

/// The exterior derivatives and Hodge stars of a mesh. See doc/dec_operators.md.
val dec_operators_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DecOperatorsOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("star"))
                options.mStar =
                    meshioplusplus::dec_star_from_name(rOptions["star"].as<std::string>());
            if (rOptions.hasOwnProperty("positive"))
                options.mPositive = rOptions["positive"].as<bool>();
        }
        const meshioplusplus::DecOperatorsResult r =
            meshioplusplus::dec_operators(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("dim", r.mDim);
        out.set("edges", wasm_math_ids(r.mEdges));
        out.set("faces", wasm_math_ids(r.mFaces));
        out.set("d0", sparse_op_to_val(r.mD0));
        out.set("d1", sparse_op_to_val(r.mD1));
        out.set("d2", sparse_op_to_val(r.mD2));
        out.set("star0", wasm_math_values(r.mStar0));
        out.set("star1", wasm_math_values(r.mStar1));
        out.set("star2", wasm_math_values(r.mStar2));
        out.set("star3", wasm_math_values(r.mStar3));
        out.set("numClamped", static_cast<double>(r.mNumClamped));
        out.set("numDegenerate", static_cast<double>(r.mNumDegenerate));
        return out;
    });
}

val smooth_field_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SmoothFieldOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("array"))
                options.mArray = rOptions["array"].as<std::string>();
            if (rOptions.hasOwnProperty("output"))
                options.mOutput = rOptions["output"].as<std::string>();
            if (rOptions.hasOwnProperty("length"))
                options.mLength = rOptions["length"].as<double>();
            if (rOptions.hasOwnProperty("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("maxIterations"))
                options.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxIterations"].as<double>());
        }
        auto r = meshioplusplus::smooth_field(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numDegenerate", static_cast<double>(r.mNumDegenerate));
        out.set("iterations", static_cast<double>(r.mIterations));
        out.set("converged", r.mConverged);
        return out;
    });
}

val streamlines_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::StreamlinesOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("array"))
                options.mArray = rOptions["array"].as<std::string>();
            if (rOptions.hasOwnProperty("seeds"))
                options.mSeeds = static_cast<std::int64_t>(rOptions["seeds"].as<double>());
            if (rOptions.hasOwnProperty("seedPoints")) {
                val arr = rOptions["seedPoints"];
                const std::size_t n = js_size(arr["length"]);
                options.mSeedPoints.resize(n);
                for (std::size_t i = 0; i < n; ++i)
                    options.mSeedPoints[i] = arr[js_num(i)].as<double>();
            }
            if (rOptions.hasOwnProperty("direction"))
                options.mDirection =
                    wasm_streamline_direction_from_name(rOptions["direction"].as<std::string>());
            if (rOptions.hasOwnProperty("integrator"))
                options.mIntegrator =
                    wasm_streamline_integrator_from_name(rOptions["integrator"].as<std::string>());
            if (rOptions.hasOwnProperty("maxLength"))
                options.mMaxLength = rOptions["maxLength"].as<double>();
            if (rOptions.hasOwnProperty("stepSize"))
                options.mStep = rOptions["stepSize"].as<double>();
            if (rOptions.hasOwnProperty("step"))
                options.mStep = rOptions["step"].as<double>();
            if (rOptions.hasOwnProperty("maxSteps"))
                options.mMaxSteps = static_cast<std::int64_t>(rOptions["maxSteps"].as<double>());
            if (rOptions.hasOwnProperty("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
        }
        auto r = meshioplusplus::streamlines(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numLines", static_cast<double>(r.mNumLines));
        out.set("numSeedsOutside", static_cast<double>(r.mNumSeedsOutside));
        out.set("dim", static_cast<double>(r.mDim));
        return out;
    });
}

val transfer_operator_js(const val& rCoarseObj, const val& rFineObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::TransferOperatorOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("mode"))
                options.mMode = meshioplusplus::transfer_operator_mode_from_name(
                    rOptions["mode"].as<std::string>());
            if (rOptions.hasOwnProperty("transpose"))
                options.mTranspose = rOptions["transpose"].as<bool>();
            if (rOptions.hasOwnProperty("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("fallbackNearest"))
                options.mFallbackNearest = rOptions["fallbackNearest"].as<bool>();
        }
        return sparse_op_to_val(meshioplusplus::transfer_operator(val_to_mesh(rCoarseObj),
                                                                  val_to_mesh(rFineObj), options));
    });
}

val spectral_descriptors_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SpectralDescriptorsOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("kind"))
                options.mKind = meshioplusplus::spectral_descriptor_kind_from_name(
                    rOptions["kind"].as<std::string>());
            if (rOptions.hasOwnProperty("numModes"))
                options.mNumModes = static_cast<std::int64_t>(rOptions["numModes"].as<double>());
            if (rOptions.hasOwnProperty("numScales"))
                options.mNumScales = static_cast<std::int64_t>(rOptions["numScales"].as<double>());
            if (rOptions.hasOwnProperty("scaleInvariant"))
                options.mScaleInvariant = rOptions["scaleInvariant"].as<bool>();
            if (rOptions.hasOwnProperty("reuseEigenmodes"))
                options.mReuseEigenmodes = rOptions["reuseEigenmodes"].as<bool>();
            if (rOptions.hasOwnProperty("wksVariance"))
                options.mWksVariance = rOptions["wksVariance"].as<double>();
            if (rOptions.hasOwnProperty("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("maxIterations"))
                options.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxIterations"].as<double>());
            if (rOptions.hasOwnProperty("intrinsicDelaunay"))
                options.mIntrinsicDelaunay = rOptions["intrinsicDelaunay"].as<bool>();
            if (rOptions.hasOwnProperty("output"))
                options.mOutput = rOptions["output"].as<std::string>();
        }
        auto r = meshioplusplus::spectral_descriptors(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numModesUsed", static_cast<double>(r.mNumModesUsed));
        out.set("reusedEigenmodes", r.mReusedEigenmodes);
        val scales = val::array();
        for (double s : r.mScales)
            scales.call<void>("push", s);
        out.set("scales", scales);
        return out;
    });
}

val attach_fvm_quality_js(const val& rMeshObj) {
    return with_js_errors([&]() -> val {
        const auto mesh = val_to_mesh(rMeshObj);
        const auto report = meshioplusplus::compute_fvm_quality(mesh);
        auto out_mesh = meshioplusplus::attach_fvm_quality(mesh);
        val out = val::object();
        out.set("mesh", mesh_to_val(out_mesh));
        out.set("numInteriorFaces", static_cast<double>(report.mNumInteriorFaces));
        out.set("numCells", static_cast<double>(report.mNumCells));
        out.set("numNegativePyramids", static_cast<double>(report.mNumNegativePyramids));
        return out;
    });
}

val denoise_surface_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DenoiseSurfaceOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("method"))
                options.mMethod =
                    meshioplusplus::denoise_method_from_name(rOptions["method"].as<std::string>());
            if (rOptions.hasOwnProperty("normalIterations"))
                options.mNormalIterations =
                    static_cast<std::int64_t>(rOptions["normalIterations"].as<double>());
            if (rOptions.hasOwnProperty("vertexIterations"))
                options.mVertexIterations =
                    static_cast<std::int64_t>(rOptions["vertexIterations"].as<double>());
            if (rOptions.hasOwnProperty("sigmaSpatial"))
                options.mSigmaSpatial = rOptions["sigmaSpatial"].as<double>();
            if (rOptions.hasOwnProperty("sigmaNormal"))
                options.mSigmaNormal = rOptions["sigmaNormal"].as<double>();
            if (rOptions.hasOwnProperty("fixBoundary"))
                options.mFixBoundary = rOptions["fixBoundary"].as<bool>();
            if (rOptions.hasOwnProperty("guardFoldover"))
                options.mGuardFoldover = rOptions["guardFoldover"].as<bool>();
            if (rOptions.hasOwnProperty("region"))
                options.mRegion = rOptions["region"].as<std::string>();
        }
        auto r = meshioplusplus::denoise_surface(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numNodesMoved", static_cast<double>(r.mNumNodesMoved));
        out.set("maxDisplacement", r.mMaxDisplacement);
        out.set("numSkippedFoldover", static_cast<double>(r.mNumSkippedFoldover));
        out.set("sigmaSpatialUsed", r.mSigmaSpatialUsed);
        return out;
    });
}

val extract_skeleton_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SkeletonOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("maxIterations"))
                options.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxIterations"].as<double>());
            if (rOptions.hasOwnProperty("contractionWeight"))
                options.mContractionWeight = rOptions["contractionWeight"].as<double>();
            if (rOptions.hasOwnProperty("attractionWeight"))
                options.mAttractionWeight = rOptions["attractionWeight"].as<double>();
            if (rOptions.hasOwnProperty("volumeTolerance"))
                options.mVolumeTolerance = rOptions["volumeTolerance"].as<double>();
            if (rOptions.hasOwnProperty("mergeTolerance"))
                options.mMergeTolerance = rOptions["mergeTolerance"].as<double>();
            if (rOptions.hasOwnProperty("recenter"))
                options.mRecenter = rOptions["recenter"].as<bool>();
        }
        auto r = meshioplusplus::extract_skeleton(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("contractionIterations", static_cast<double>(r.mContractionIterations));
        out.set("volumeRatio", r.mVolumeRatio);
        out.set("numNodes", static_cast<double>(r.mNumNodes));
        out.set("numSegments", static_cast<double>(r.mNumSegments));
        out.set("numBranches", static_cast<double>(r.mNumBranches));
        return out;
    });
}

val shortest_path_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ShortestPathOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("source"))
                options.mSource = static_cast<std::int64_t>(rOptions["source"].as<double>());
            if (rOptions.hasOwnProperty("target"))
                options.mTarget = static_cast<std::int64_t>(rOptions["target"].as<double>());
            if (rOptions.hasOwnProperty("method"))
                options.mMethod = meshioplusplus::shortest_path_method_from_name(
                    rOptions["method"].as<std::string>());
            if (rOptions.hasOwnProperty("timeFactor"))
                options.mTimeFactor = rOptions["timeFactor"].as<double>();
        }
        auto r = meshioplusplus::shortest_path(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("totalLength", r.mTotalLength);
        out.set("numSegments", static_cast<double>(r.mNumSegments));
        out.set("reached", r.mReached);
        return out;
    });
}

val geodesic_voronoi_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::GeodesicVoronoiOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("sources")) {
                val arr = rOptions["sources"];
                const std::size_t n = js_size(arr["length"]);
                options.mSources.resize(n);
                for (std::size_t i = 0; i < n; ++i)
                    options.mSources[i] = static_cast<std::int64_t>(arr[js_num(i)].as<double>());
            }
            if (rOptions.hasOwnProperty("attachCellLabels"))
                options.mAttachCellLabels = rOptions["attachCellLabels"].as<bool>();
        }
        auto r = meshioplusplus::geodesic_voronoi(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numSources", static_cast<double>(r.mNumSources));
        out.set("numUnreached", static_cast<double>(r.mNumUnreached));
        return out;
    });
}

void init_js_ops_regions() {
    emscripten::function("hausdorffDistance", &hausdorff_distance_js);
    emscripten::function("massProperties", &mass_properties_js);
    emscripten::function("castRays", &cast_rays_js);
    emscripten::function("surfaceQueryCreate", &surface_query_create_js);
    emscripten::function("surfaceQueryNumTriangles", &surface_query_num_triangles_js);
    emscripten::function("surfaceQueryCastRays", &surface_query_cast_rays_js);
    emscripten::function("surfaceQueryClosestPoints", &surface_query_closest_points_js);
    emscripten::function("surfaceQueryFree", &surface_query_free_js);
    emscripten::function("locatePoints", &locate_points_js);
    emscripten::function("editRegions", &edit_regions_js);
    emscripten::function("regionAdjacency", &region_adjacency_js);
    emscripten::function("findInterface", &find_interface_js);
    emscripten::function("contactPairs", &contact_pairs_js);
    emscripten::function("splitInterface", &split_interface_js);
    emscripten::function("matchPeriodicNodes", &match_periodic_nodes_js);
    emscripten::function("adjacency", &adjacency_js);
    emscripten::function("multiscaleGraph", &multiscale_graph_js);
    emscripten::function("writeGraph", &write_graph_js);
    emscripten::function("repair", &repair_js);
    emscripten::function("shrinkwrap", &shrinkwrap_js);
    emscripten::function("sobolevDeform", &sobolev_deform_js);
    emscripten::function("prepareMetric", &prepare_metric_js);
    emscripten::function("errorMetric", &error_metric_js);
    emscripten::function("vortexCriteria", &vortex_criteria_js);
    emscripten::function("vectorFieldTopology", &vector_field_topology_js);
    emscripten::function("helmholtzHodge", &helmholtz_hodge_js);
    emscripten::function("sequencePod", &sequence_pod_js);
    emscripten::function("sequenceDmd", &sequence_dmd_js);
    emscripten::function("mortarInterface", &mortar_interface_js);
    emscripten::function("decOperators", &dec_operators_js);
    emscripten::function("untangle", &untangle_js);
    emscripten::function("morph", &morph_js);
    emscripten::function("laplacianEigenmodes", &laplacian_eigenmodes_js);
    emscripten::function("intrinsicDelaunay", &intrinsic_delaunay_js);
    emscripten::function("meshOperator", &mesh_operator_js);
    emscripten::function("smoothField", &smooth_field_js);
    emscripten::function("streamlines", &streamlines_js);
    emscripten::function("transferOperator", &transfer_operator_js);
    emscripten::function("spectralDescriptors", &spectral_descriptors_js);
    emscripten::function("attachFvmQuality", &attach_fvm_quality_js);
    emscripten::function("denoiseSurface", &denoise_surface_js);
    emscripten::function("extractSkeleton", &extract_skeleton_js);
    emscripten::function("shortestPath", &shortest_path_js);
    emscripten::function("geodesicVoronoi", &geodesic_voronoi_js);
}

}  // namespace meshioplusplus_js
