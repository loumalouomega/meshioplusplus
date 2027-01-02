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

// The `_core` bindings of the queries between surfaces, and the surface and volume meshers.
// System includes
#include <array>
#include <cmath>
#include <cstring>
#include <string>
#include <vector>

// External includes
#include <pybind11/pybind11.h>

// Project includes
#include "../../src/cpp/src/detail/farthest_points.hpp"
#include "meshioplusplus/operations/check_tetrahedra.hpp"
#include "meshioplusplus/operations/neighbors.hpp"
#include "meshioplusplus/operations/find_intersections.hpp"
#include "meshioplusplus/operations/remesh_quads.hpp"
#include "meshioplusplus/operations/cut.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "meshioplusplus/operations/octree_mesh.hpp"
#include "meshioplusplus/operations/tetrahedralize.hpp"
#include "meshioplusplus/operations/thickness.hpp"
#include "meshioplusplus/operations/deviation.hpp"
#include "meshioplusplus/operations/colorize.hpp"
#include "meshioplusplus/operations/project_to_cad.hpp"
#include "meshioplusplus/operations/remesh_volume.hpp"
#include "meshioplusplus/operations/optimize_volume.hpp"
#include "meshioplusplus/operations/adapt_surface.hpp"
#include "meshioplusplus/operations/adapt_volume.hpp"
#include "_core_internal.hpp"

namespace meshioplusplus_py {

void bind_core_ops_remesh(py::module_& m) {
    // find_intersections (roadmap 3.1.2): a surface's self-intersections, or
    // two surfaces' interpenetration, by exact triangle-triangle tests.
    // Returns a dict {mesh, mesh_b, segments, pairs, num_pairs, ...}. See
    // operations/find_intersections.hpp.
    m.def(
        "find_intersections",
        [](py::object pymesh, py::object pyother, const std::string& region,
           const std::string& region_other, bool attach_flags, bool segments,
           std::int64_t max_pairs) {
            meshioplusplus_py::PyMeshRefs refs, refs_b;
            meshioplusplus::Mesh mesh = meshioplusplus_py::py_to_mesh(
                pymesh, refs, /*lenient_field_data=*/true, /*allow_ragged=*/true);
            const bool two = !pyother.is_none();
            meshioplusplus::Mesh other;
            if (two)
                other = meshioplusplus_py::py_to_mesh(pyother, refs_b,
                                                      /*lenient_field_data=*/true,
                                                      /*allow_ragged=*/true);
            meshioplusplus::FindIntersectionsOptions o;
            o.mRegion = region;
            o.mRegionB = region_other;
            o.mAttachFlags = attach_flags;
            o.mSegments = segments;
            o.mMaxPairs = max_pairs;
            meshioplusplus::FindIntersectionsResult r = core_nogil([&] {
                return two ? meshioplusplus::find_intersections(mesh, other, o)
                           : meshioplusplus::find_intersections(mesh, o);
            });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["mesh_b"] =
                two ? meshioplusplus_py::mesh_to_py(std::move(r.mMeshB)) : py::object(py::none());
            out["segments"] = segments ? meshioplusplus_py::mesh_to_py(std::move(r.mSegments))
                                       : py::object(py::none());
            const auto np = static_cast<py::ssize_t>(r.mPairs.size());
            py::array_t<std::int64_t> pairs({np, static_cast<py::ssize_t>(2)});
            std::int64_t* p_pairs = pairs.mutable_data();
            for (std::size_t i = 0; i < r.mPairs.size(); ++i) {
                p_pairs[2 * i] = r.mPairs[i][0];
                p_pairs[2 * i + 1] = r.mPairs[i][1];
            }
            out["pairs"] = pairs;
            out["num_pairs"] = r.mNumPairs;
            out["num_triangle_pairs"] = r.mNumTrianglePairs;
            out["num_coplanar"] = r.mNumCoplanar;
            out["num_segments"] = r.mNumSegments;
            out["num_cells_a"] = r.mNumCellsA;
            out["num_cells_b"] = r.mNumCellsB;
            out["truncated"] = r.mTruncated;
            out["clean"] = r.mClean;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("other") = py::none(), py::arg("region") = std::string(),
        py::arg("region_other") = std::string(), py::arg("attach_flags") = true,
        py::arg("segments") = true, py::arg("max_pairs") = 0);

    // thickness (roadmap 3.1.4): wall thickness or clearance per facet, by a
    // ray along its normal. Returns a dict {mesh, direction, num_hit, min,
    // ...}. See operations/thickness.hpp.
    m.def(
        "thickness",
        [](py::object pymesh, py::object pyother, const std::string& direction, double max_distance,
           double threshold, const std::string& region, const std::string& region_target,
           bool attach, const std::string& method, double cone_angle, std::int64_t cone_rays,
           bool two_sided, double max_normal_deviation) {
            meshioplusplus_py::PyMeshRefs refs, refs_b;
            meshioplusplus::Mesh mesh = meshioplusplus_py::py_to_mesh(
                pymesh, refs, /*lenient_field_data=*/true, /*allow_ragged=*/true);
            const bool two = !pyother.is_none();
            meshioplusplus::Mesh other;
            if (two)
                other = meshioplusplus_py::py_to_mesh(pyother, refs_b,
                                                      /*lenient_field_data=*/true,
                                                      /*allow_ragged=*/true);
            meshioplusplus::ThicknessOptions o;
            if (direction == "auto")
                o.mDirection = meshioplusplus::ThicknessDirection::Auto;
            else if (direction == "inward")
                o.mDirection = meshioplusplus::ThicknessDirection::Inward;
            else if (direction == "outward")
                o.mDirection = meshioplusplus::ThicknessDirection::Outward;
            else
                throw std::invalid_argument(
                    "meshio++: thickness: direction must be 'auto', 'inward' or 'outward', got '" +
                    direction + "'");
            o.mMaxDistance = max_distance;
            o.mThreshold = threshold;
            o.mRegion = region;
            o.mRegionTarget = region_target;
            o.mAttach = attach;
            o.mMethod = meshioplusplus::thickness_method_from_name(method);
            o.mConeAngleDeg = cone_angle;
            o.mConeRays = cone_rays;
            o.mTwoSided = two_sided;
            o.mMaxNormalDeviationDeg = max_normal_deviation;
            meshioplusplus::ThicknessResult r = core_nogil([&] {
                return two ? meshioplusplus::thickness(mesh, other, o)
                           : meshioplusplus::thickness(mesh, o);
            });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["direction"] =
                r.mDirection == meshioplusplus::ThicknessDirection::Outward ? "outward" : "inward";
            out["num_cells"] = r.mNumCells;
            out["num_hit"] = r.mNumHit;
            out["num_missed"] = r.mNumMissed;
            out["num_below"] = r.mNumBelow;
            out["min"] = r.mMin;
            out["max"] = r.mMax;
            out["mean"] = r.mMean;
            out["min_cell"] = r.mMinCell;
            out["min_point"] = py::make_tuple(r.mMinPoint[0], r.mMinPoint[1], r.mMinPoint[2]);
            out["max_distance"] = r.mMaxDistance;
            out["warnings"] = r.mWarnings;
            out["method"] = r.mMethod == meshioplusplus::ThicknessMethod::Sphere ? "sphere"
                            : r.mMethod == meshioplusplus::ThicknessMethod::Cone ? "cone"
                                                                                 : "ray";
            out["p2"] = r.mP2;
            out["p95"] = r.mP95;
            return out;
        },
        py::arg("mesh"), py::arg("other") = py::none(), py::arg("direction") = "auto",
        py::arg("max_distance") = 0.0, py::arg("threshold") = 0.0,
        py::arg("region") = std::string(), py::arg("region_target") = std::string(),
        py::arg("attach") = true, py::arg("method") = "ray", py::arg("cone_angle") = 15.0,
        py::arg("cone_rays") = 16, py::arg("two_sided") = false,
        py::arg("max_normal_deviation") = 90.0);

    // deviation (roadmap 7.4.1, 7.4.2): the signed distance of every scan
    // point to a reference surface, or to a fitted primitive when `reference`
    // is None and `primitive_type` is set, and its statistics. Returns a dict
    // {mesh, num_measured, min, max, mean, rms, sigma, percentiles, ...}.
    m.def(
        "deviation",
        [](py::object pyscan, py::object pyref, std::int64_t primitive_type,
           std::vector<double> primitive_params, double tolerance, std::int64_t bins,
           double range_min, double range_max, double max_normal_angle,
           const std::string& reference_region, bool attach, bool do_register) {
            meshioplusplus_py::PyMeshRefs refs, refs_b;
            meshioplusplus::Mesh scan = meshioplusplus_py::py_to_mesh(
                pyscan, refs, /*lenient_field_data=*/true, /*allow_ragged=*/true);
            meshioplusplus::DeviationOptions o;
            o.mTolerance = tolerance;
            o.mBins = bins;
            o.mRangeMin = range_min;
            o.mRangeMax = range_max;
            o.mMaxNormalAngleDeg = max_normal_angle;
            o.mReferenceRegion = reference_region;
            o.mAttach = attach;
            o.mRegister = do_register;
            meshioplusplus::DeviationResult r;
            if (pyref.is_none()) {
                if (primitive_params.size() != 10)
                    throw std::invalid_argument(
                        "meshio++: deviation: a primitive takes ten parameters");
                std::array<double, 10> params{};
                std::copy(primitive_params.begin(), primitive_params.end(), params.begin());
                r = core_nogil([&] {
                    return meshioplusplus::deviation_to_primitive(scan, primitive_type, params, o);
                });
            } else {
                meshioplusplus::Mesh ref = meshioplusplus_py::py_to_mesh(
                    pyref, refs_b, /*lenient_field_data=*/true, /*allow_ragged=*/true);
                r = core_nogil([&] { return meshioplusplus::deviation(scan, ref, o); });
            }
            return core_deviation_dict(std::move(r));
        },
        py::arg("scan"), py::arg("reference") = py::none(), py::arg("primitive_type") = 0,
        py::arg("primitive_params") = std::vector<double>(), py::arg("tolerance") = 0.0,
        py::arg("bins") = 20, py::arg("range_min") = 0.0, py::arg("range_max") = 0.0,
        py::arg("max_normal_angle") = 90.0, py::arg("reference_region") = std::string(),
        py::arg("attach") = true, py::arg("register") = false);

    // deviation_regions (roadmap 7.4.3): the connected regions beyond
    // +-tolerance of a measured surface. Returns {mesh, regions, ...}.
    m.def(
        "deviation_regions",
        [](py::object pymesh, double tolerance, const std::string& field, const std::string& prefix,
           double min_area) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh mesh = meshioplusplus_py::py_to_mesh(
                pymesh, refs, /*lenient_field_data=*/true, /*allow_ragged=*/true);
            meshioplusplus::DeviationRegionsOptions o;
            o.mTolerance = tolerance;
            o.mField = field;
            o.mPrefix = prefix;
            o.mMinArea = min_area;
            meshioplusplus::DeviationRegionsResult r =
                core_nogil([&] { return meshioplusplus::deviation_regions(mesh, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            py::list regions;
            for (const meshioplusplus::DeviationRegionRecord& rec : r.mRegions) {
                py::dict d;
                d["name"] = rec.mName;
                d["sign"] = rec.mSign;
                d["num_cells"] = rec.mNumCells;
                d["area"] = rec.mArea;
                d["extreme"] = rec.mExtreme;
                d["mean"] = rec.mMean;
                d["volume"] = rec.mVolume;
                d["centroid"] =
                    py::make_tuple(rec.mCentroid[0], rec.mCentroid[1], rec.mCentroid[2]);
                d["bounds"] = py::make_tuple(rec.mBounds[0], rec.mBounds[1], rec.mBounds[2],
                                             rec.mBounds[3], rec.mBounds[4], rec.mBounds[5]);
                regions.append(d);
            }
            out["regions"] = regions;
            out["num_excess"] = r.mNumExcess;
            out["num_missing"] = r.mNumMissing;
            out["num_dropped"] = r.mNumDropped;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("tolerance"), py::arg("field") = "deviation:distance",
        py::arg("prefix") = "deviation:", py::arg("min_area") = 0.0);

    // exaggerate (roadmap 7.4.4): points displaced along their normals by a
    // scaled, clamped, smoothed deviation. Returns {mesh, clamp, radius, ...}.
    m.def(
        "exaggerate",
        [](py::object pymesh, const std::string& field, double scale, double clamp,
           double smooth_fraction) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh mesh = meshioplusplus_py::py_to_mesh(
                pymesh, refs, /*lenient_field_data=*/true, /*allow_ragged=*/true);
            meshioplusplus::ExaggerateOptions o;
            o.mField = field;
            o.mScale = scale;
            o.mClamp = clamp;
            o.mSmoothFraction = smooth_fraction;
            meshioplusplus::ExaggerateResult r =
                core_nogil([&] { return meshioplusplus::exaggerate(mesh, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["clamp"] = r.mClamp;
            out["radius"] = r.mRadius;
            out["num_moved"] = r.mNumMoved;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("field") = "deviation:distance", py::arg("scale") = 10.0,
        py::arg("clamp") = 0.0, py::arg("smooth_fraction") = 0.01);

    // colorize (roadmap 7.4.4): a field baked into UInt8 red/green/blue data
    // through a colormap. Returns {mesh, vmin, vmax, location}.
    m.def(
        "colorize",
        [](py::object pymesh, const std::string& field, const std::string& cmap, double vmin,
           double vmax, bool symmetric, std::int64_t steps, const std::string& nan_color,
           std::int64_t component) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh mesh = meshioplusplus_py::py_to_mesh(
                pymesh, refs, /*lenient_field_data=*/true, /*allow_ragged=*/true);
            meshioplusplus::ColorizeOptions o;
            o.mField = field;
            o.mCmap = cmap;
            o.mVMin = vmin;
            o.mVMax = vmax;
            o.mSymmetric = symmetric;
            o.mSteps = steps;
            o.mNanColor = nan_color;
            o.mComponent = component;
            meshioplusplus::ColorizeResult r =
                core_nogil([&] { return meshioplusplus::colorize(mesh, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["vmin"] = r.mVMin;
            out["vmax"] = r.mVMax;
            out["location"] = r.mLocation;
            return out;
        },
        py::arg("mesh"), py::arg("field"), py::arg("cmap") = "viridis", py::arg("vmin") = 0.0,
        py::arg("vmax") = 0.0, py::arg("symmetric") = false, py::arg("steps") = 0,
        py::arg("nan_color") = "#808080", py::arg("component") = -1);

    // Tetrahedra filling a closed triangle surface (roadmap 6.7): through
    // Netgen, its triangles kept, or the native octree backend, its boundary
    // fitted. Returns a dict {mesh, num_tetrahedra, ...}; backend="netgen"
    // without Netgen raises NotImplementedError naming
    // MESHIOPLUSPLUS_WITH_NETGEN. See operations/tetrahedralize.hpp.
    m.def(
        "tetrahedralize",
        [](py::object pymesh, const std::string& backend, double max_size, double max_volume,
           double grading, int optimize_steps, std::int64_t max_cells,
           const std::string& face_array, bool post_optimize, bool strict_boundary,
           bool resolve_intersections, bool split_surface) {
            auto mesh_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = mesh_in.mRefs;
            auto& mesh = mesh_in.mMesh;
            meshioplusplus::TetrahedralizeOptions o;
            if (backend == "auto")
                o.mBackend = meshioplusplus::TetrahedralizeBackend::Auto;
            else if (backend == "netgen")
                o.mBackend = meshioplusplus::TetrahedralizeBackend::Netgen;
            else if (backend == "octree")
                o.mBackend = meshioplusplus::TetrahedralizeBackend::Octree;
            else if (!backend.empty()) {
                // A named mesher (roadmap 7.7.2): the installed tetgen or
                // gmsh, a plugin's; an unknown name is Unsupported, listing
                // the available ones.
                o.mBackend = meshioplusplus::TetrahedralizeBackend::Named;
                o.mProvider = backend;
            } else
                throw py::value_error(
                    "meshio++: tetrahedralize: backend must be 'auto', 'netgen', 'octree', "
                    "'native' or a "
                    "mesher's name");
            o.mMaxSize = max_size;
            o.mMaxVolume = max_volume;
            o.mGrading = grading;
            o.mOptimizeSteps = optimize_steps;
            o.mMaxCells = max_cells;
            o.mFaceArray = face_array;
            o.mPostOptimize = post_optimize;
            o.mStrictBoundary = strict_boundary;
            o.mResolveIntersections = resolve_intersections;
            o.mSplitSurface = split_surface;
            meshioplusplus::TetrahedralizeResult r =
                core_nogil([&] { return meshioplusplus::tetrahedralize(mesh, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_tetrahedra"] = r.mNumTetrahedra;
            out["num_points"] = r.mNumPoints;
            out["num_new_points"] = r.mNumNewPoints;
            out["num_regions"] = r.mNumRegions;
            out["num_boundary_triangles"] = r.mNumBoundaryTriangles;
            out["boundary_preserved"] = r.mBoundaryPreserved;
            out["boundary_subdivided"] = r.mBoundarySubdivided;
            out["num_boundary_points_added"] = r.mNumBoundaryPointsAdded;
            out["surface_changed"] = r.mSurfaceChanged;
            out["num_intersections_resolved"] = r.mNumIntersectionsResolved;
            out["surface_deviation"] = r.mSurfaceDeviation;
            out["num_flat_tetrahedra"] = r.mNumFlatTetrahedra;
            out["num_forced_flat_tetrahedra"] = r.mNumForcedFlatTetrahedra;
            out["hausdorff_to_surface"] = r.mHausdorffToSurface;
            out["min_dihedral_deg"] = r.mMinDihedralDeg;
            out["max_dihedral_deg"] = r.mMaxDihedralDeg;
            out["volume"] = r.mVolume;
            out["backend"] = r.mBackend;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("backend") = "auto", py::arg("max_size") = 0.0,
        py::arg("max_volume") = 0.0, py::arg("grading") = 0.3, py::arg("optimize_steps") = 3,
        py::arg("max_cells") = std::int64_t{50000000}, py::arg("face_array") = "cad:face",
        py::arg("post_optimize") = false, py::arg("strict_boundary") = false,
        py::arg("resolve_intersections") = false, py::arg("split_surface") = false);
    m.def(
        "tetrahedralize_backends", [] { return meshioplusplus::tetrahedralize_backends(); },
        "The backend names tetrahedralize accepts besides auto (roadmap 7.7.2).");

    // Field-aligned quad remeshing (roadmap 7.7.3) through an installed
    // QuadriFlow or Instant Meshes. Returns a dict {mesh, num_quads, ...}; no
    // remesher raises NotImplementedError. See operations/remesh_quads.hpp.
    m.def(
        "remesh_quads",
        [](py::object pymesh, std::int64_t target_faces, const std::string& backend, bool sharp,
           bool boundary, bool adaptive, bool dominant, std::int32_t seed, std::int64_t max_cells) {
            auto mesh_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = mesh_in.mRefs;
            auto& mesh = mesh_in.mMesh;
            meshioplusplus::RemeshQuadsOptions o;
            o.mTargetFaces = target_faces;
            o.mBackend = backend;
            o.mSharp = sharp;
            o.mBoundary = boundary;
            o.mAdaptive = adaptive;
            o.mDominant = dominant;
            o.mSeed = seed;
            o.mMaxCells = max_cells;
            meshioplusplus::RemeshQuadsResult r =
                core_nogil([&] { return meshioplusplus::remesh_quads(mesh, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_quads"] = r.mNumQuads;
            out["num_triangles"] = r.mNumTriangles;
            out["num_points"] = r.mNumPoints;
            out["min_scaled_jacobian"] = r.mMinScaledJacobian;
            out["mean_scaled_jacobian"] = r.mMeanScaledJacobian;
            out["hausdorff_to_surface"] = r.mHausdorffToSurface;
            out["backend"] = r.mBackend;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("target_faces") = std::int64_t{0}, py::arg("backend") = "auto",
        py::arg("sharp") = false, py::arg("boundary") = true, py::arg("adaptive") = false,
        py::arg("dominant") = false, py::arg("seed") = 0,
        py::arg("max_cells") = std::int64_t{50000000});
    m.def(
        "remesh_quads_backends", [] { return meshioplusplus::remesh_quads_backends(); },
        "The quad remeshers remesh_quads accepts besides auto (roadmap 7.7.3).");

    // Level-set cutting and cut-cell quadrature through CutCells (doc/cut.md).
    // Both return a dict {mesh, ...report}; a build without CutCells raises
    // NotImplementedError. See operations/cut.hpp.
    {
        const auto cut_options =
            [](const std::vector<std::string>& level_sets,
               const std::vector<std::pair<std::array<double, 3>, std::array<double, 3>>>& planes,
               const std::string& selection, bool include_uncut, const std::string& backend,
               std::int32_t degree, bool triangulate, std::int32_t order, bool record_parent_ids) {
                meshioplusplus::CutOptions o;
                o.mLevelSets = level_sets;
                for (const auto& [origin, normal] : planes) {
                    meshioplusplus::CutPlane pl;
                    pl.mOrigin = origin;
                    pl.mNormal = normal;
                    o.mPlanes.push_back(pl);
                }
                o.mSelection = selection;
                o.mIncludeUncut = include_uncut;
                o.mBackend = backend;
                o.mDegree = degree;
                o.mTriangulate = triangulate;
                o.mOrder = order;
                o.mRecordParentIds = record_parent_ids;
                return o;
            };
        // The two share a signature but for the rule: `degree` (the level set's
        // polynomial degree) for cut_level_set, `order` (the quadrature order)
        // for cut_quadrature; the other is fixed at 2.
        const auto def_cut = [&m, cut_options](const char* pName, const char* pRuleKey,
                                               bool RuleIsDegree, auto run) {
            m.def(
                pName,
                [cut_options, RuleIsDegree, run](
                    py::object pymesh, const std::vector<std::string>& level_sets,
                    const std::vector<std::pair<std::array<double, 3>, std::array<double, 3>>>&
                        planes,
                    const std::string& selection, bool include_uncut, const std::string& backend,
                    std::int32_t rule, bool triangulate, bool record_parent_ids) {
                    auto mesh_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
                    [[maybe_unused]] auto& refs = mesh_in.mRefs;
                    auto& mesh = mesh_in.mMesh;
                    const meshioplusplus::CutOptions o =
                        cut_options(level_sets, planes, selection, include_uncut, backend,
                                    RuleIsDegree ? rule : 2, triangulate, RuleIsDegree ? 2 : rule,
                                    record_parent_ids);
                    return run(mesh, o);
                },
                py::arg("mesh"), py::arg("level_sets") = std::vector<std::string>{},
                py::arg("planes") =
                    std::vector<std::pair<std::array<double, 3>, std::array<double, 3>>>{},
                py::arg("selection") = "", py::arg("include_uncut") = true,
                py::arg("backend") = "auto", py::arg(pRuleKey) = 2, py::arg("triangulate") = false,
                py::arg("record_parent_ids") = true);
        };
        def_cut("cut_level_set", "degree", /*RuleIsDegree=*/true,
                [](const meshioplusplus::Mesh& rMesh, const meshioplusplus::CutOptions& rO) {
                    meshioplusplus::CutLevelSetResult r =
                        core_nogil([&] { return meshioplusplus::cut_level_set(rMesh, rO); });
                    py::dict out;
                    out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
                    out["num_cells"] = r.mNumCells;
                    out["num_cut_cells"] = r.mNumCutCells;
                    out["num_uncut_cells"] = r.mNumUncutCells;
                    out["num_pieces"] = r.mNumPieces;
                    out["dimension"] = r.mDimension;
                    out["measure"] = r.mMeasure;
                    out["selection"] = r.mSelection;
                    out["backend"] = r.mBackend;
                    out["warnings"] = r.mWarnings;
                    return out;
                });
        def_cut("cut_quadrature", "order", /*RuleIsDegree=*/false,
                [](const meshioplusplus::Mesh& rMesh, const meshioplusplus::CutOptions& rO) {
                    meshioplusplus::CutQuadratureResult r =
                        core_nogil([&] { return meshioplusplus::cut_quadrature(rMesh, rO); });
                    py::dict out;
                    out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
                    out["num_rules"] = r.mNumRules;
                    out["num_points"] = r.mNumPoints;
                    out["sum_weights"] = r.mSumWeights;
                    out["dimension"] = r.mDimension;
                    out["selection"] = r.mSelection;
                    out["backend"] = r.mBackend;
                    out["warnings"] = r.mWarnings;
                    return out;
                });
    }

    // Projection back onto the CAD (roadmap 6.10.1): every point of a mesh
    // whose cells name their CAD face and edge moved onto it. Returns a dict
    // {mesh, num_projected, ...}. See operations/project_to_cad.hpp.
    m.def(
        "project_to_cad",
        [](py::object pymesh, py::object brep, const std::string& face_array,
           const std::string& edge_array, double max_distance, int trim_samples) {
            auto mesh_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = mesh_in.mRefs;
            auto& mesh = mesh_in.mMesh;
            const meshioplusplus::BrepInfo info = core_brep_from_py(brep);
            meshioplusplus::ProjectToCadOptions o;
            o.mFaceArray = face_array;
            o.mEdgeArray = edge_array;
            o.mMaxDistance = max_distance;
            o.mTrimSamples = trim_samples;
            meshioplusplus::ProjectToCadResult r =
                core_nogil([&] { return meshioplusplus::project_to_cad(mesh, info, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_projected"] = r.mNumProjected;
            out["num_on_edges"] = r.mNumOnEdges;
            out["num_on_curves"] = r.mNumOnCurves;
            out["num_corners"] = r.mNumCorners;
            out["num_ambiguous"] = r.mNumAmbiguous;
            out["num_too_far"] = r.mNumTooFar;
            out["num_failed"] = r.mNumFailed;
            out["num_outside_trim"] = r.mNumOutsideTrim;
            out["max_move"] = r.mMaxMove;
            out["outside_trim"] = r.mOutsideTrim;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("brep"), py::arg("face_array") = "cad:face",
        py::arg("edge_array") = "cad:edge", py::arg("max_distance") = 0.0,
        py::arg("trim_samples") = 16);

    // Mesh generation from CAD: a conforming triangulation of a B-rep's faces
    // (the BrepInfo dict of mesh.info["brep"]), and the planar CDT under it.
    m.def(
        "mesh_cad_surface",
        [](py::object brep, double target_size, double max_chordal_deviation,
           std::int64_t min_points_per_edge, double tolerance, bool record_face_ids, bool edges,
           bool match_unreferenced_trims, bool strict, std::int64_t max_points, double min_angle,
           std::int64_t smooth_iterations, const std::string& smooth_method, int order,
           double grading, double curvature_deviation, double cells_across_gaps, int pole_rings,
           py::object face_sizes, py::object edge_sizes, py::object background,
           const std::string& background_array, bool virtual_edges, const std::string& metric,
           double reparam_condition_number, bool model_tolerances, bool virtual_faces,
           bool lop_corners, py::object metric_background, const std::string& metric_array,
           double metric_error, bool untangle, const std::string& quads,
           const std::string& quad_pairs) {
            const meshioplusplus::BrepInfo info = core_brep_from_py(brep);
            // Given sizes (6.3.1): sequences of (index, size) pairs, already
            // validated and sorted by the Python wrapper.
            meshioplusplus::MeshCadSizeSources sources;
            const auto pairs = [](py::object rSeq, const char* pName) {
                std::vector<std::pair<std::int64_t, double>> v;
                if (rSeq.is_none())
                    return v;
                for (py::handle h : rSeq) {
                    const py::sequence pair = py::reinterpret_borrow<py::sequence>(h);
                    if (py::len(pair) != 2)
                        throw std::invalid_argument(std::string("meshio++: mesh_cad_surface: ") +
                                                    pName + " must hold (index, size) pairs");
                    v.emplace_back(pair[0].cast<std::int64_t>(), pair[1].cast<double>());
                }
                return v;
            };
            sources.mFaceSizes = pairs(face_sizes, "face_sizes");
            sources.mEdgeSizes = pairs(edge_sizes, "edge_sizes");
            sources.mVirtualEdges = virtual_edges;
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh bg;
            if (!background.is_none()) {
                bg = meshioplusplus_py::py_to_mesh(background, refs, /*lenient_field_data=*/true,
                                                   /*allow_ragged=*/false);
                sources.pBackground = &bg;
                sources.mBackgroundArray = background_array;
            }
            // A metric from a Hessian (6.10.2).
            meshioplusplus::Mesh metric_bg;
            if (!metric_background.is_none()) {
                metric_bg = meshioplusplus_py::py_to_mesh(metric_background, refs,
                                                          /*lenient_field_data=*/true,
                                                          /*allow_ragged=*/false);
                sources.pMetricBackground = &metric_bg;
            }
            sources.mMetricArray = metric_array;
            sources.mMetricError = metric_error;
            meshioplusplus::MeshCadSurfaceOptions o;
            o.mTargetSize = target_size;
            o.mMaxChordalDeviation = max_chordal_deviation;
            o.mMinPointsPerEdge = min_points_per_edge;
            o.mGeometricTolerance = tolerance;
            o.mRecordFaceIds = record_face_ids;
            o.mEdges = edges;
            o.mMatchUnreferencedTrims = match_unreferenced_trims;
            o.mStrict = strict;
            o.mMaxPoints = max_points;
            o.mMinAngleDeg = min_angle;
            o.mSmoothIterations = smooth_iterations;
            if (smooth_method == "laplacian")
                o.mSmoothMethod = meshioplusplus::MeshCadSmoothing::Laplacian;
            else if (smooth_method == "odt")
                o.mSmoothMethod = meshioplusplus::MeshCadSmoothing::Odt;
            else
                throw std::invalid_argument(
                    "meshio++: mesh_cad_surface: smooth_method must be 'laplacian' or 'odt'");
            o.mOrder = order;
            o.mGrading = grading;
            o.mCurvatureDeviation = curvature_deviation;
            o.mCellsAcrossGaps = cells_across_gaps;
            o.mPoleRings = pole_rings;
            if (metric == "mean")
                o.mMetric = meshioplusplus::MeshCadMetric::Mean;
            else if (metric == "varying")
                o.mMetric = meshioplusplus::MeshCadMetric::Varying;
            else
                throw std::invalid_argument(
                    "meshio++: mesh_cad_surface: metric must be 'mean' or 'varying'");
            o.mReparamConditionNumber = reparam_condition_number;
            meshioplusplus::MeshCadSurfaceExtras extras;
            extras.mModelTolerances = model_tolerances;
            extras.mVirtualFaces = virtual_faces;
            extras.mLopCorners = lop_corners;
            extras.mUntangle = untangle;
            if (quads == "none")
                extras.mQuads = meshioplusplus::MeshCadQuads::None;
            else if (quads == "dominant")
                extras.mQuads = meshioplusplus::MeshCadQuads::Dominant;
            else if (quads == "all")
                extras.mQuads = meshioplusplus::MeshCadQuads::All;
            else
                throw std::invalid_argument(
                    "meshio++: mesh_cad_surface: quads must be 'none', 'dominant' or 'all'");
            if (quad_pairs == "greedy")
                extras.mQuadPairs = meshioplusplus::MeshCadQuadPairs::Greedy;
            else if (quad_pairs == "matching")
                extras.mQuadPairs = meshioplusplus::MeshCadQuadPairs::Matching;
            else
                throw std::invalid_argument(
                    "meshio++: mesh_cad_surface: quad_pairs must be 'greedy' or 'matching'");
            meshioplusplus::MeshCadSizeReport size_report;
            meshioplusplus::MeshCadSurfaceExtrasReport extras_report;
            meshioplusplus::MeshCadSurfaceResult r = core_nogil([&] {
                return meshioplusplus::mesh_cad_surface(info, o, sources, extras, &size_report,
                                                        &extras_report);
            });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_points"] = r.mNumPoints;
            out["num_triangles"] = r.mNumTriangles;
            out["num_edge_segments"] = r.mNumEdgeSegments;
            out["num_faces"] = r.mNumFaces;
            out["num_failed"] = r.mNumFailed;
            out["num_edges"] = r.mNumEdges;
            out["num_open_edges"] = r.mNumOpenEdges;
            out["num_non_manifold_edges"] = r.mNumNonManifoldEdges;
            out["num_misoriented_edges"] = r.mNumMisorientedEdges;
            out["num_degenerate_dropped"] = r.mNumDegenerateDropped;
            out["tolerance"] = r.mTolerance;
            out["min_angle_deg"] = r.mMinAngleDeg;
            out["max_angle_deg"] = r.mMaxAngleDeg;
            out["min_edge"] = r.mMinEdge;
            out["max_edge"] = r.mMaxEdge;
            out["max_edge_gap"] = r.mMaxEdgeGap;
            py::list faces;
            for (const meshioplusplus::MeshCadFaceRecord& f : r.mFaces) {
                py::dict d;
                d["face"] = f.mFace;
                d["id"] = f.mId;
                d["status"] = meshioplusplus::mesh_cad_face_status_name(f.mStatus);
                d["reason"] = f.mReason;
                d["num_triangles"] = f.mNumTriangles;
                d["num_interior_points"] = f.mNumInteriorPoints;
                d["num_degenerate_dropped"] = f.mNumDegenerateDropped;
                d["min_angle_deg"] = f.mMinAngleDeg;
                d["max_angle_deg"] = f.mMaxAngleDeg;
                d["min_edge"] = f.mMinEdge;
                d["max_edge"] = f.mMaxEdge;
                d["num_refinement_points"] = f.mNumRefinementPoints;
                d["num_smoothed"] = f.mNumSmoothed;
                d["min_input_angle_deg"] = f.mMinInputAngleDeg;
                d["below_bound"] = f.mBelowBound;
                d["bound_deg"] = f.mBoundDeg;
                py::list corners;
                for (const meshioplusplus::MeshCadCorner& c : f.mSmallAngleCorners) {
                    py::dict cd;
                    cd["face"] = c.mFace;
                    cd["point"] = c.mPoint;
                    cd["u"] = c.mU;
                    cd["v"] = c.mV;
                    cd["x"] = py::make_tuple(c.mX[0], c.mX[1], c.mX[2]);
                    cd["angle_deg"] = c.mAngleDeg;
                    cd["min_forced_deg"] = c.mMinForcedDeg;
                    cd["reach"] = c.mReach;
                    cd["pole"] = c.mPole;
                    corners.append(cd);
                }
                d["corners"] = corners;
                const auto face = static_cast<std::size_t>(f.mFace);
                d["limited_by_edges"] = face < size_report.mLimitedByEdges.size()
                                            ? size_report.mLimitedByEdges[face]
                                            : std::vector<std::int64_t>{};
                faces.append(d);
            }
            out["faces"] = faces;
            out["warnings"] = r.mWarnings;
            out["num_refinement_points"] = r.mNumRefinementPoints;
            out["num_faces_below_bound"] = r.mNumFacesBelowBound;
            out["num_smoothed"] = r.mNumSmoothed;
            out["angle_histogram"] =
                std::vector<std::int64_t>(r.mAngleHistogram.begin(), r.mAngleHistogram.end());
            out["num_curved_straightened"] = r.mNumCurvedStraightened;
            out["virtual_edges"] = size_report.mVirtualEdges;
            py::list reparametrised;
            for (const auto& r_f : extras_report.mReparametrised) {
                py::dict d;
                d["face"] = r_f.mFace;
                d["condition_number"] = r_f.mConditionNumber;
                d["condition_number_disc"] = r_f.mConditionNumberDisc;
                d["taken"] = r_f.mTaken;
                d["method"] = r_f.mMethod == 1   ? "conformal"
                              : r_f.mMethod == 2 ? "mean_value"
                              : r_f.mMethod == 3 ? "annulus"
                                                 : "none";
                d["reason"] = r_f.mReason;
                reparametrised.append(d);
            }
            out["reparametrised"] = reparametrised;
            py::list merged;
            for (const auto& r_m : extras_report.mMergedFaces) {
                py::dict d;
                d["sliver"] = r_m.mSliver;
                d["host"] = r_m.mHost;
                d["width"] = r_m.mWidth;
                d["edges"] = r_m.mEdges;
                d["merged"] = r_m.mMerged;
                d["reason"] = r_m.mReason;
                merged.append(d);
            }
            out["merged_faces"] = merged;
            py::list tolerance_uses;
            for (const auto& r_t : extras_report.mToleranceUses) {
                py::dict d;
                d["edge"] = r_t.mEdge;
                d["declared"] = r_t.mDeclared;
                d["gap"] = r_t.mGap;
                d["where"] = r_t.mWhere;
                tolerance_uses.append(d);
            }
            out["tolerance_uses"] = tolerance_uses;
            py::list lopped;
            for (const auto& r_c : extras_report.mLoppedCorners) {
                py::dict d;
                d["face"] = r_c.mFace;
                d["point"] = r_c.mPoint;
                d["angle_deg"] = r_c.mAngleDeg;
                d["lfs0"] = r_c.mLfs0;
                d["lop_radius"] = r_c.mLopRadius;
                d["turning_deg"] = r_c.mTurningDeg;
                d["stated_bound_deg"] = r_c.mStatedBoundDeg;
                d["num_forced"] = r_c.mNumForced;
                d["min_forced_deg"] = r_c.mMinForcedDeg;
                d["within_two_radii"] = r_c.mWithinTwoRadii;
                d["guaranteed"] = r_c.mGuaranteed;
                d["reason"] = r_c.mReason;
                lopped.append(d);
            }
            out["lopped_corners"] = lopped;
            out["num_untangled"] = extras_report.mNumUntangled;
            out["num_quads"] = extras_report.mNumQuads;
            out["num_leftover_triangles"] = extras_report.mNumLeftoverTriangles;
            out["min_quad_scaled_jacobian"] = extras_report.mMinQuadScaledJacobian;
            out["min_metric_angle"] = extras_report.mMinMetricAngleDeg;
            return out;
        },
        py::arg("brep"), py::arg("target_size"), py::arg("max_chordal_deviation") = 0.0,
        py::arg("min_points_per_edge") = 0, py::arg("tolerance") = 0.0,
        py::arg("record_face_ids") = true, py::arg("edges") = true,
        py::arg("match_unreferenced_trims") = true, py::arg("strict") = false,
        py::arg("max_points") = 50000000, py::arg("min_angle") = 0.0,
        py::arg("smooth_iterations") = 0, py::arg("smooth_method") = "laplacian",
        py::arg("order") = 1, py::arg("grading") = 0.0, py::arg("curvature_deviation") = 0.0,
        py::arg("cells_across_gaps") = 0.0, py::arg("pole_rings") = 0,
        py::arg("face_sizes") = py::none(), py::arg("edge_sizes") = py::none(),
        py::arg("background") = py::none(), py::arg("background_array") = "size",
        py::arg("virtual_edges") = false, py::arg("metric") = "mean",
        py::arg("reparam_condition_number") = 0.0, py::arg("model_tolerances") = true,
        py::arg("virtual_faces") = true, py::arg("lop_corners") = false,
        py::arg("metric_background") = py::none(), py::arg("metric_array") = "",
        py::arg("metric_error") = 0.0, py::arg("untangle") = false, py::arg("quads") = "none",
        py::arg("quad_pairs") = "matching");
    m.def(
        "triangulate_polygon_2d",
        [](py::list loops, double target_size, double min_angle, std::int64_t max_points) {
            std::vector<std::vector<std::array<double, 2>>> in;
            for (py::handle h : loops) {
                auto a = py::array_t<double, py::array::c_style | py::array::forcecast>::ensure(h);
                if (!a || a.ndim() != 2 || a.shape(1) != 2)
                    throw std::invalid_argument(
                        "meshio++: triangulate_polygon_2d: every loop must be an (n, 2) array");
                std::vector<std::array<double, 2>> loop(static_cast<std::size_t>(a.shape(0)));
                for (py::ssize_t i = 0; i < a.shape(0); ++i)
                    loop[static_cast<std::size_t>(i)] = {a.at(i, 0), a.at(i, 1)};
                in.push_back(std::move(loop));
            }
            meshioplusplus::TriangulatePolygon2dOptions o;
            o.mTargetSize = target_size;
            o.mMinAngleDeg = min_angle;
            o.mMaxPoints = max_points;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::triangulate_polygon_2d(in, o); }));
        },
        py::arg("loops"), py::arg("target_size") = 0.0, py::arg("min_angle") = 0.0,
        py::arg("max_points") = 1000000);

    // A volume mesh of the inside of a skin on a balanced octree.
    m.def(
        "octree_mesh",
        [](py::object pymesh, const std::string& output, double min_size, double max_size,
           std::int64_t max_level, py::object bounds, double padding, double padding_relative,
           double curvature_angle, double feature_angle, double corner_angle, double feature_size,
           double gap_cells, bool gap_outside, const std::string& size_array,
           const std::string& surface_region, std::int64_t grading_layers,
           const std::string& skin_grading, double surface_size, double winding_threshold,
           double winding_beta, const std::string& conformity, double alpha_long,
           double alpha_short, bool preserve_features, std::int64_t fit_iterations,
           bool dihedral_floor_guard, const std::string& fill, bool keep_outside,
           bool attach_distance, bool attach_quality, bool pillow, const std::string& hex_grading,
           std::int64_t untangle_iterations, std::int64_t max_cells, std::int64_t max_tets,
           bool volume_fix, double zero_volume_factor, double cap_flatness, double crossing_margin,
           double crossing_gap, bool post_adapt, py::dict adapt, std::int64_t hex_retries,
           const std::string& hex_balance) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::OctreeMeshOptions o;
            o.mOutput = meshioplusplus::octree_mesh_output_from_name(output);
            o.mMinSize = min_size;
            o.mMaxSize = max_size;
            o.mMaxLevel = max_level;
            if (!bounds.is_none())
                o.mBounds = bounds.cast<std::array<double, 6>>();
            o.mPadding = padding;
            o.mPaddingRelative = padding_relative;
            o.mCurvatureAngle = curvature_angle;
            o.mFeatureAngle = feature_angle;
            o.mCornerAngle = corner_angle;
            o.mFeatureSize = feature_size;
            o.mGapCells = gap_cells;
            o.mGapOutside = gap_outside;
            o.mSizeArray = size_array;
            o.mSurfaceRegion = surface_region;
            o.mGradingLayers = grading_layers;
            o.mSkinGrading = meshioplusplus::octree_mesh_skin_grading_from_name(skin_grading);
            o.mSurfaceSize = surface_size;
            o.mWindingThreshold = winding_threshold;
            o.mWindingBeta = winding_beta;
            o.mConformity = meshioplusplus::octree_mesh_conformity_from_name(conformity);
            o.mAlphaLong = alpha_long;
            o.mAlphaShort = alpha_short;
            o.mPreserveFeatures = preserve_features;
            o.mFitIterations = fit_iterations;
            o.mDihedralFloorGuard = dihedral_floor_guard;
            o.mFill = meshioplusplus::octree_mesh_fill_from_name(fill);
            o.mKeepOutside = keep_outside;
            o.mAttachDistance = attach_distance;
            o.mAttachQuality = attach_quality;
            o.mPillow = pillow;
            o.mHexGrading = meshioplusplus::octree_mesh_hex_grading_from_name(hex_grading);
            o.mUntangleIterations = untangle_iterations;
            o.mMaxCells = max_cells;
            o.mMaxTets = max_tets;
            o.mVolumeFix = volume_fix;
            o.mZeroVolumeFactor = zero_volume_factor;
            o.mCapFlatness = cap_flatness;
            o.mCrossingMargin = crossing_margin;
            o.mCrossingGap = crossing_gap;
            o.mPostAdapt = post_adapt;
            o.mHexRetries = hex_retries;
            o.mHexBalance = meshioplusplus::octree_mesh_hex_balance_from_name(hex_balance);
            o.mAdapt = core_adapt_volume_options(adapt);
            meshioplusplus::OctreeMeshResult r =
                core_nogil([&] { return meshioplusplus::octree_mesh(cpp, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["output"] = meshioplusplus::octree_mesh_output_name(r.mOutput);
            out["origin"] = r.mOrigin;
            out["root_size"] = r.mRootSize;
            out["root_cells"] = r.mRootCells;
            out["max_level"] = r.mMaxLevel;
            out["finest_level"] = r.mFinestLevel;
            out["surface_level"] = r.mSurfaceLevel;
            out["min_size"] = r.mMinSize;
            out["max_size"] = r.mMaxSize;
            out["num_leaves"] = r.mNumLeaves;
            out["leaves_per_level"] = r.mLeavesPerLevel;
            out["num_points"] = r.mNumPoints;
            out["num_cells"] = r.mNumCells;
            out["num_hexahedra"] = r.mNumHexahedra;
            out["num_tetrahedra"] = r.mNumTetrahedra;
            out["num_inside"] = r.mNumInside;
            out["num_boundary_cells"] = r.mNumBoundaryCells;
            out["num_surrogate_faces"] = r.mNumSurrogateFaces;
            out["num_hanging"] = r.mNumHanging;
            out["num_cut_points"] = r.mNumCutPoints;
            out["num_warped"] = r.mNumWarped;
            out["num_warp_refused"] = r.mNumWarpRefused;
            out["min_dihedral"] = r.mMinDihedral;
            out["max_dihedral"] = r.mMaxDihedral;
            out["min_scaled_jacobian"] = r.mMinScaledJacobian;
            out["num_inverted"] = r.mNumInverted;
            out["hausdorff_to_skin"] = r.mHausdorffToSkin;
            out["num_boundary_edges_open"] = r.mNumBoundaryEdgesOpen;
            out["num_non_manifold_boundary_edges"] = r.mNumNonManifoldBoundaryEdges;
            out["num_corners"] = r.mNumCorners;
            out["num_corners_snapped"] = r.mNumCornersSnapped;
            out["num_feature_chains"] = r.mNumFeatureChains;
            out["num_feature_chains_missed"] = r.mNumFeatureChainsMissed;
            out["num_feature_moves"] = r.mNumFeatureMoves;
            out["num_optimized_moves"] = r.mNumOptimizedMoves;
            out["num_flips"] = r.mNumFlips;
            out["guarantee_applies"] = r.mGuaranteeApplies;
            out["num_winding_rechecks"] = r.mNumWindingRechecks;
            out["num_winding_skipped"] = r.mNumWindingSkipped;
            out["num_gaps_filled"] = r.mNumGapsFilled;
            out["num_gaps_skipped"] = r.mNumGapsSkipped;
            out["num_collapsed"] = r.mNumCollapsed;
            out["num_reordered"] = r.mNumReordered;
            out["num_overlaps"] = r.mNumOverlaps;
            out["num_caps_removed"] = r.mNumCapsRemoved;
            out["num_split"] = r.mNumSplit;
            out["num_slivers"] = r.mNumSlivers;
            out["num_untangled"] = r.mNumUntangled;
            out["num_hex_retries"] = r.mNumHexRetries;
            py::dict quality;
            core_quality_dict(quality, r.mQuality);
            out["quality"] = quality;
            py::list timings;
            for (const auto& t : r.mTimings)
                timings.append(py::make_tuple(t.first, t.second));
            out["timings"] = timings;
            out["warnings"] = r.mWarnings;
            if (r.mAdapted)
                out["adapt"] = core_adapt_volume_report(r.mAdapt);
            return out;
        },
        py::arg("mesh"), py::arg("output") = "tet", py::arg("min_size") = 0.0,
        py::arg("max_size") = 0.0, py::arg("max_level") = -1, py::arg("bounds") = py::none(),
        py::arg("padding") = 0.0, py::arg("padding_relative") = 0.1,
        py::arg("curvature_angle") = 15.0, py::arg("feature_angle") = 30.0,
        py::arg("corner_angle") = 30.0, py::arg("feature_size") = 0.0, py::arg("gap_cells") = 2.0,
        py::arg("gap_outside") = false, py::arg("size_array") = "", py::arg("surface_region") = "",
        py::arg("grading_layers") = 1, py::arg("skin_grading") = "graded",
        py::arg("surface_size") = 0.0, py::arg("winding_threshold") = 0.5,
        py::arg("winding_beta") = 2.0, py::arg("conformity") = "stuffing",
        py::arg("alpha_long") = 0.24799, py::arg("alpha_short") = 0.40173,
        py::arg("preserve_features") = true, py::arg("fit_iterations") = 5,
        py::arg("dihedral_floor_guard") = true, py::arg("fill") = "inside",
        py::arg("keep_outside") = false, py::arg("attach_distance") = true,
        py::arg("attach_quality") = false, py::arg("pillow") = true,
        py::arg("hex_grading") = "uniform", py::arg("untangle_iterations") = 50,
        py::arg("max_cells") = 20000000, py::arg("max_tets") = 100000000,
        py::arg("volume_fix") = true, py::arg("zero_volume_factor") = 1.0e-6,
        py::arg("cap_flatness") = 0.01, py::arg("crossing_margin") = 0.01,
        py::arg("crossing_gap") = 0.05, py::arg("post_adapt") = false,
        py::arg("adapt") = py::dict(), py::arg("hex_retries") = 4,
        py::arg("hex_balance") = "strong");

    // adapt_surface: isotropic remeshing of a surface within a distance of it.
    // Core only (doc/adapt_surface.md); the keywords are the shim's.
    m.def(
        "adapt_surface",
        [](py::object pymesh, double hmin, double hmax, double hgrad, double hausd,
           bool hausd_relative, const std::string& size_array, const std::string& sizing,
           double min_angle, double feature_angle, double corner_angle, double max_normal_deviation,
           bool preserve_boundary, bool preserve_features, int max_iterations, py::object frozen,
           const std::vector<std::string>& material_arrays, bool collapse, bool split, bool swap,
           bool smooth, bool avoid_intersections) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::AdaptSurfaceOptions o;
            o.mHmin = hmin;
            o.mHmax = hmax;
            o.mHgrad = hgrad;
            o.mHausd = hausd;
            o.mHausdRelative = hausd_relative;
            o.mSizeArray = size_array;
            o.mSizing = meshioplusplus::adapt_surface_sizing_from_name(sizing);
            o.mMinAngle = min_angle;
            o.mFeatureAngle = feature_angle;
            o.mCornerAngle = corner_angle;
            o.mMaxNormalDeviation = max_normal_deviation;
            o.mPreserveBoundary = preserve_boundary;
            o.mPreserveFeatures = preserve_features;
            o.mMaxIterations = max_iterations;
            if (!frozen.is_none())
                o.mFrozen = frozen.cast<std::vector<std::uint8_t>>();
            o.mMaterialArrays = material_arrays;
            o.mEnableCollapse = collapse;
            o.mEnableSplit = split;
            o.mEnableSwap = swap;
            o.mEnableSmooth = smooth;
            o.mAvoidIntersections = avoid_intersections;
            meshioplusplus::AdaptSurfaceResult r =
                core_nogil([&] { return meshioplusplus::adapt_surface(cpp, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_triangles_before"] = r.mNumTrianglesBefore;
            out["num_triangles_after"] = r.mNumTrianglesAfter;
            out["num_points_before"] = r.mNumPointsBefore;
            out["num_points_after"] = r.mNumPointsAfter;
            out["num_collapsed"] = r.mNumCollapsed;
            out["num_split"] = r.mNumSplit;
            out["num_swapped"] = r.mNumSwapped;
            out["num_smoothed"] = r.mNumSmoothed;
            out["num_rejected_by_link"] = r.mNumRejectedByLink;
            out["num_rejected_by_inversion"] = r.mNumRejectedByInversion;
            out["num_rejected_by_quality"] = r.mNumRejectedByQuality;
            out["num_rejected_by_length"] = r.mNumRejectedByLength;
            out["num_rejected_by_class"] = r.mNumRejectedByClass;
            out["num_rejected_by_hausdorff"] = r.mNumRejectedByHausdorff;
            out["num_rejected_by_normal"] = r.mNumRejectedByNormal;
            out["num_rejected_by_intersection"] = r.mNumRejectedByIntersection;
            out["min_angle_before"] = r.mMinAngleBefore;
            out["min_angle_after"] = r.mMinAngleAfter;
            out["max_angle_before"] = r.mMaxAngleBefore;
            out["max_angle_after"] = r.mMaxAngleAfter;
            out["mean_min_angle_before"] = r.mMeanMinAngleBefore;
            out["mean_min_angle_after"] = r.mMeanMinAngleAfter;
            out["num_below_min_angle"] = r.mNumBelowMinAngle;
            out["num_below_at_sharp_corners"] = r.mNumBelowAtSharpCorners;
            out["max_deviation"] = r.mMaxDeviation;
            out["hmin"] = r.mHmin;
            out["hmax"] = r.mHmax;
            out["hausd"] = r.mHausd;
            out["area_before"] = r.mAreaBefore;
            out["area_after"] = r.mAreaAfter;
            out["num_corners"] = r.mNumCorners;
            out["num_ridge_vertices"] = r.mNumRidgeVertices;
            out["num_chains"] = r.mNumChains;
            out["num_patches"] = r.mNumPatches;
            out["iterations"] = r.mIterations;
            py::list timings;
            for (const auto& t : r.mTimings)
                timings.append(py::make_tuple(t.first, t.second));
            out["timings"] = timings;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("hmin") = 0.0, py::arg("hmax") = 0.0, py::arg("hgrad") = 1.3,
        py::arg("hausd") = 0.0, py::arg("hausd_relative") = false, py::arg("size_array") = "",
        py::arg("sizing") = "geometry", py::arg("min_angle") = 30.0,
        py::arg("feature_angle") = 30.0, py::arg("corner_angle") = 30.0,
        py::arg("max_normal_deviation") = 30.0, py::arg("preserve_boundary") = false,
        py::arg("preserve_features") = true, py::arg("max_iterations") = 10,
        py::arg("frozen") = py::none(), py::arg("material_arrays") = std::vector<std::string>{},
        py::arg("collapse") = true, py::arg("split") = true, py::arg("swap") = true,
        py::arg("smooth") = true, py::arg("avoid_intersections") = false);

    // Size-field tetrahedral remeshing (operations/adapt_volume.hpp,
    // doc/adapt_volume.md): every option is a keyword, read by
    // core_adapt_volume_options.
    m.def(
        "adapt_volume",
        [](py::object pymesh, py::kwargs opts) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            const meshioplusplus::AdaptVolumeOptions o = core_adapt_volume_options(opts);
            meshioplusplus::AdaptVolumeResult r =
                core_nogil([&] { return meshioplusplus::adapt_volume(cpp, o); });
            py::dict out = core_adapt_volume_report(r);
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            return out;
        },
        py::arg("mesh"));

    // Distance to a surface. `sample_distance` takes bare query points;
    // `distance_to_surface` attaches the result to a mesh as ordinary data.
    m.def(
        "neighbor_pairs",
        [](py::array points, const std::string& method, double radius, std::int64_t k,
           std::vector<double> box, double cell_size) {
            // proximity_graph's pair search (operations/neighbors.hpp); the
            // Python layer wraps periodic positions and assembles the graph.
            meshioplusplus::NeighborOptions options;
            if (method == "radius")
                options.mMethod = meshioplusplus::NeighborMethod::Radius;
            else if (method == "knn")
                options.mMethod = meshioplusplus::NeighborMethod::KNearest;
            else
                throw std::invalid_argument("meshio++: neighbor_pairs: unknown method '" + method +
                                            "'");
            options.mRadius = radius;
            options.mK = k;
            options.mBox = std::move(box);
            options.mCellSize = cell_size;
            meshioplusplus_py::PyMeshRefs refs;
            py::array contiguous = meshioplusplus_py::ensure_contiguous(points, refs);
            meshioplusplus::NDArray pts = meshioplusplus_py::view_from_numpy(contiguous);
            meshioplusplus::NeighborPairs pairs =
                core_nogil([&] { return meshioplusplus::neighbor_pairs(pts, options); });
            return py::make_tuple(meshioplusplus_py::numpy_from_ndarray(std::move(pairs.mSource)),
                                  meshioplusplus_py::numpy_from_ndarray(std::move(pairs.mTarget)));
        },
        py::arg("points"), py::arg("method"), py::arg("radius") = 0.0, py::arg("k") = 0,
        py::arg("box") = std::vector<double>{}, py::arg("cell_size") = 0.0);
    m.def(
        "farthest_point_order",
        [](py::array_t<double, py::array::c_style | py::array::forcecast> points,
           std::int64_t count, std::int64_t first) {
            // select_points(method="farthest")'s greedy loop
            // (src/cpp/src/detail/farthest_points.hpp); the Python layer
            // validates and raises. Returns (order, selected).
            if (points.ndim() != 2 || points.shape(1) != 3)
                throw std::invalid_argument(
                    "meshio++: farthest_point_order: points must be (N, 3)");
            const auto n = static_cast<std::size_t>(points.shape(0));
            if (count < 1 || static_cast<std::size_t>(count) > n || first < 0 ||
                static_cast<std::size_t>(first) >= n)
                throw std::invalid_argument(
                    "meshio++: farthest_point_order: count or first out of range");
            const double* xyz = points.data();
            meshioplusplus::detail::FarthestPoints fps = core_nogil([&] {
                return meshioplusplus::detail::farthest_point_order(
                    xyz, n, static_cast<std::size_t>(count), static_cast<std::size_t>(first));
            });
            py::array_t<std::int64_t> order(static_cast<py::ssize_t>(fps.mOrder.size()));
            std::copy(fps.mOrder.begin(), fps.mOrder.end(), order.mutable_data());
            return py::make_tuple(order, static_cast<std::int64_t>(fps.mSelected));
        },
        py::arg("points"), py::arg("count"), py::arg("first"));
    m.def(
        "sample_distance",
        [](py::object pysurface, py::array points, const std::string& sign,
           const std::string& weight, double band, const std::string& watertight_check,
           const std::string& surface_region, double grid_cell_size, double max_winding_work) {
            auto surface_in = core_mesh_in(pysurface, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = surface_in.mRefs;
            auto& surface = surface_in.mMesh;
            meshioplusplus::SurfaceDistanceOptions options;
            core_distance_options(options, sign, weight, nullptr, watertight_check, surface_region,
                                  grid_cell_size, max_winding_work);
            options.mBand = band;
            meshioplusplus_py::PyMeshRefs qrefs;
            py::array contiguous = meshioplusplus_py::ensure_contiguous(points, qrefs);
            meshioplusplus::NDArray query = meshioplusplus_py::view_from_numpy(contiguous);
            return meshioplusplus_py::numpy_from_ndarray(core_nogil(
                [&] { return meshioplusplus::sample_distance(surface, query, options); }));
        },
        py::arg("surface"), py::arg("points"), py::arg("sign") = "pseudonormal",
        py::arg("weight") = "angle", py::arg("band") = 0.0, py::arg("watertight_check") = "warn",
        py::arg("surface_region") = "", py::arg("grid_cell_size") = 0.0,
        py::arg("max_winding_work") = 2.0e9);

    m.def(
        "distance_to_surface",
        [](py::object pyquery, py::object pysurface, const std::string& sign,
           const std::string& weight, const std::string& location, double band,
           bool record_closest_cell, bool record_inside, const std::string& watertight_check,
           const std::string& surface_region, double grid_cell_size, double max_winding_work) {
            auto query_in = core_mesh_in(pyquery, /*allow_ragged=*/true);
            [[maybe_unused]] auto& qrefs = query_in.mRefs;
            auto& query = query_in.mMesh;
            auto surface_in = core_mesh_in(pysurface, /*allow_ragged=*/true);
            [[maybe_unused]] auto& srefs = surface_in.mRefs;
            auto& surface = surface_in.mMesh;
            meshioplusplus::SurfaceDistanceOptions options;
            core_distance_options(options, sign, weight, &location, watertight_check,
                                  surface_region, grid_cell_size, max_winding_work);
            options.mBand = band;
            options.mRecordClosestCell = record_closest_cell;
            options.mRecordInside = record_inside;
            meshioplusplus::SurfaceDistanceResult r = core_nogil(
                [&] { return meshioplusplus::distance_to_surface(query, surface, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_banded"] = r.mNumBanded;
            out["quality"] = core_surface_quality_dict(r.mQuality);
            return out;
        },
        py::arg("query"), py::arg("surface"), py::arg("sign") = "pseudonormal",
        py::arg("weight") = "angle", py::arg("location") = "corner", py::arg("band") = 0.0,
        py::arg("record_closest_cell") = false, py::arg("record_inside") = false,
        py::arg("watertight_check") = "warn", py::arg("surface_region") = "",
        py::arg("grid_cell_size") = 0.0, py::arg("max_winding_work") = 2.0e9);

    m.def(
        "surface_watertight_check",
        [](py::object pysurface) {
            auto surface_in = core_mesh_in(pysurface, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = surface_in.mRefs;
            auto& surface = surface_in.mMesh;
            const meshioplusplus::SurfaceQuality q =
                core_nogil([&] { return meshioplusplus::surface_watertight_check(surface); });
            py::dict out;
            out["boundary_edges"] = q.mBoundaryEdges;
            out["non_manifold_edges"] = q.mNonManifoldEdges;
            out["inconsistent_pairs"] = q.mInconsistentPairs;
            out["degenerate_triangles"] = q.mDegenerateTriangles;
            out["watertight"] = q.mWatertight;
            return out;
        },
        py::arg("surface"));

    // Inverted, degenerate and overlapping tetrahedra (operations/check_tetrahedra.hpp).
    m.def(
        "check_tetrahedra",
        [](py::object pymesh, double zero_volume_factor) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::TetrahedraCheckOptions o;
            o.mZeroVolumeFactor = zero_volume_factor;
            const meshioplusplus::TetrahedraCheckResult r =
                core_nogil([&] { return meshioplusplus::check_tetrahedra(cpp, o); });
            py::dict out;
            out["num_tetrahedra"] = r.mNumTetrahedra;
            out["num_inverted"] = r.mNumInverted;
            out["num_degenerate"] = r.mNumDegenerate;
            out["num_overlaps"] = r.mNumOverlaps;
            out["min_volume"] = r.mMinVolume;
            out["max_volume"] = r.mMaxVolume;
            out["valid"] = r.mValid;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("zero_volume_factor") = 1.0e-6);

    // The umbrella: generate a grid over the surface and fill it with signed
    // distances. `structure` picks a dense lattice or an adaptive octree; the
    // octree's finest cell is root/2^depth, so resolution/cell_size are a
    // voxel-only pair and an error with 'octree'. See operations/sdf.hpp.
    m.def(
        "compute_sdf",
        [](py::object pysurface, const std::string& structure, py::object resolution,
           py::object cell_size, py::object bounds, double padding, double padding_relative,
           std::int64_t root_resolution, std::int64_t max_depth, double band_cells,
           bool record_levels, std::int64_t max_cells, const std::string& sign,
           const std::string& weight, const std::string& location, double band,
           bool record_closest_cell, bool record_inside, const std::string& watertight_check,
           const std::string& surface_region, double grid_cell_size, double max_winding_work) {
            auto surface_in = core_mesh_in(pysurface, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = surface_in.mRefs;
            auto& surface = surface_in.mMesh;
            meshioplusplus::SdfOptions options;
            options.mStructure = meshioplusplus::sdf_structure_from_name(structure);
            core_grid_extent(options, resolution, cell_size, bounds, padding, padding_relative);
            options.mRootResolution = root_resolution;
            options.mMaxDepth = max_depth;
            options.mBandCells = band_cells;
            options.mRecordLevels = record_levels;
            options.mMaxCells = max_cells;
            core_distance_options(options.mDistance, sign, weight, &location, watertight_check,
                                  surface_region, grid_cell_size, max_winding_work);
            options.mDistance.mBand = band;
            options.mDistance.mRecordClosestCell = record_closest_cell;
            options.mDistance.mRecordInside = record_inside;
            meshioplusplus::SdfResult r =
                core_nogil([&] { return meshioplusplus::compute_sdf(surface, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["dims"] = r.mDims;
            out["origin"] = r.mOrigin;
            out["spacing"] = r.mSpacing;
            out["max_depth"] = r.mMaxDepth;
            out["num_banded"] = r.mNumBanded;
            out["quality"] = core_surface_quality_dict(r.mQuality);
            return out;
        },
        py::arg("surface"), py::arg("structure") = "voxel", py::arg("resolution") = py::none(),
        py::arg("cell_size") = py::none(), py::arg("bounds") = py::none(), py::arg("padding") = 0.0,
        py::arg("padding_relative") = 0.1, py::arg("root_resolution") = 8, py::arg("max_depth") = 4,
        py::arg("band_cells") = 1.0, py::arg("record_levels") = true,
        py::arg("max_cells") = 20000000, py::arg("sign") = "pseudonormal",
        py::arg("weight") = "angle", py::arg("location") = "corner", py::arg("band") = 0.0,
        py::arg("record_closest_cell") = false, py::arg("record_inside") = false,
        py::arg("watertight_check") = "warn", py::arg("surface_region") = "",
        py::arg("grid_cell_size") = 0.0, py::arg("max_winding_work") = 2.0e9);

    // Volumetric retetrahedralization by isosurface stuffing -- the
    // volumetric sibling of `remesh`, generating an entirely new tet mesh
    // (no point/cell maps, point_data/cell_data/regions dropped) rather than
    // working on the input's own cells. Same lattice-sizing and distance
    // kwargs as `compute_sdf`, since it is a lattice generator too. See
    // operations/remesh_volume.hpp and doc/remesh_volume.md.
    m.def(
        "remesh_volume",
        [](py::object pymesh, py::object resolution, py::object cell_size, py::object bounds,
           double padding, double padding_relative, std::int64_t max_cells, std::int64_t max_tets,
           double warp_fraction, const std::string& sign, const std::string& weight,
           const std::string& watertight_check, const std::string& surface_region,
           double grid_cell_size, double max_winding_work, const std::string& method) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            const auto how = meshioplusplus::remesh_volume_method_from_name(method);
            meshioplusplus::RemeshVolumeOptions options;
            core_grid_extent(options, resolution, cell_size, bounds, padding, padding_relative);
            options.mMaxCells = max_cells;
            options.mMaxTets = max_tets;
            options.mWarpFraction = warp_fraction;
            core_distance_options(options.mDistance, sign, weight, nullptr, watertight_check,
                                  surface_region, grid_cell_size, max_winding_work);
            meshioplusplus::RemeshVolumeResult r =
                core_nogil([&] { return meshioplusplus::remesh_volume(cpp, options, how); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["input_quality"] = core_surface_quality_dict(r.mQuality);
            out["num_tets"] = r.mNumTets;
            out["num_vertices_warped"] = r.mNumVerticesWarped;
            out["num_tets_rejected"] = r.mNumTetsRejected;
            out["num_non_manifold_edges"] = r.mNumNonManifoldEdges;
            out["num_warp_refused"] = r.mNumWarpRefused;
            out["min_dihedral"] = r.mMinDihedral;
            out["max_dihedral"] = r.mMaxDihedral;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("resolution") = py::none(), py::arg("cell_size") = py::none(),
        py::arg("bounds") = py::none(), py::arg("padding") = 0.0, py::arg("padding_relative") = 0.1,
        py::arg("max_cells") = 20000000, py::arg("max_tets") = 20000000,
        py::arg("warp_fraction") = 0.35, py::arg("sign") = "pseudonormal",
        py::arg("weight") = "angle", py::arg("watertight_check") = "warn",
        py::arg("surface_region") = "", py::arg("grid_cell_size") = 0.0,
        py::arg("max_winding_work") = 2.0e9, py::arg("method") = "stuffing");

    // ODT remeshing: raise a tet mesh's worst element quality by relocating
    // vertices AND flipping connectivity (2-3/3-2, predicate-free). The point
    // set is invariant, so point_data/field_data and Point regions carry;
    // cell_data + Cell/Side regions are dropped. See
    // operations/optimize_volume.hpp and doc/optimize_volume.md.
    m.def(
        "optimize_volume",
        [](py::object pymesh, int max_iterations, bool relocate, bool flip, bool preserve_boundary,
           double min_improvement, py::object frozen, const std::string& objective,
           int max_ring_size, bool insert_vertices, bool reconnect, double improve_below) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::OptimizeVolumeOptions options;
            options.mObjective = meshioplusplus::optimize_volume_objective_from_name(objective);
            options.mMaxRingSize = max_ring_size;
            options.mInsertVertices = insert_vertices;
            options.mReconnect = reconnect;
            options.mImproveBelow = improve_below;
            options.mMaxIterations = max_iterations;
            options.mRelocate = relocate;
            options.mFlip = flip;
            options.mPreserveBoundary = preserve_boundary;
            options.mMinImprovement = min_improvement;
            if (!frozen.is_none())
                options.mFrozen = frozen.cast<std::vector<std::uint8_t>>();
            meshioplusplus::OptimizeVolumeResult r =
                core_nogil([&] { return meshioplusplus::optimize_volume(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_flips"] = r.mNumFlips;
            out["num_23_flips"] = r.mNum23Flips;
            out["num_32_flips"] = r.mNum32Flips;
            out["num_vertices_moved"] = r.mNumVerticesMoved;
            out["num_tets"] = r.mNumTets;
            out["min_quality_before"] = r.mMinQualityBefore;
            out["min_quality_after"] = r.mMinQualityAfter;
            out["num_edge_removals"] = r.mNumEdgeRemovals;
            out["num_multi_face_removals"] = r.mNumMultiFaceRemovals;
            out["num_worst_smoothed"] = r.mNumWorstSmoothed;
            out["num_inserted"] = r.mNumInserted;
            out["num_reconnected"] = r.mNumReconnected;
            out["min_dihedral_before"] = r.mMinDihedralBefore;
            out["min_dihedral_after"] = r.mMinDihedralAfter;
            return out;
        },
        py::arg("mesh"), py::arg("max_iterations") = 10, py::arg("relocate") = true,
        py::arg("flip") = true, py::arg("preserve_boundary") = true,
        py::arg("min_improvement") = 1e-6, py::arg("frozen") = py::none(),
        py::arg("objective") = "worst", py::arg("max_ring_size") = 7,
        py::arg("insert_vertices") = false, py::arg("reconnect") = false,
        py::arg("improve_below") = 20.0);
}

}  // namespace meshioplusplus_py
