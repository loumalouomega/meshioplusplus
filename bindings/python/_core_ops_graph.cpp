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

// The `_core` bindings of graphs, deformation, units, booleans, points, rays and spectra.
// System includes
#include <array>
#include <cmath>
#include <cstring>
#include <string>
#include <vector>

// External includes
#include <pybind11/pybind11.h>

// Project includes
#include "meshioplusplus/operations/repair.hpp"
#include "meshioplusplus/operations/shrinkwrap.hpp"
#include "meshioplusplus/operations/sobolev_deform.hpp"
#include "meshioplusplus/operations/adjacency.hpp"
#include "meshioplusplus/operations/coordinates.hpp"
#include "meshioplusplus/operations/geodesic.hpp"
#include "meshioplusplus/operations/intrinsic_delaunay.hpp"
#include "meshioplusplus/operations/mesh_operator.hpp"
#include "meshioplusplus/operations/hull.hpp"
#include "meshioplusplus/operations/cast_rays.hpp"
#include "meshioplusplus/operations/filter_points.hpp"
#include "meshioplusplus/operations/subsample_points.hpp"
#include "meshioplusplus/operations/units.hpp"
#include "meshioplusplus/operations/mesh_boolean.hpp"
#include "meshioplusplus/operations/surface_query.hpp"
#include "meshioplusplus/providers.hpp"
#include "meshioplusplus/operations/locate_points.hpp"
#include "meshioplusplus/operations/mass_properties.hpp"
#include "meshioplusplus/operations/point_normals.hpp"
#include "meshioplusplus/operations/reconstruct_surface.hpp"
#include "meshioplusplus/operations/registration.hpp"
#include "meshioplusplus/operations/auto_align.hpp"
#include "meshioplusplus/operations/eigenmodes.hpp"
#include "meshioplusplus/operations/morph.hpp"
#include "meshioplusplus/operations/multiscale_graph.hpp"
#include "meshioplusplus/operations/untangle.hpp"
#include "meshioplusplus/operations/metric.hpp"
#include "_core_internal.hpp"

namespace meshioplusplus_py {

void bind_core_ops_graph(py::module_& m) {
    // The node / clique / cell graph in CSR form, and the METIS / Scotch
    // graph files written from one. See operations/adjacency.hpp.
    m.def(
        "adjacency",
        [](py::object pymesh, const std::string& kind) {
            const meshioplusplus::AdjacencyKind k = meshioplusplus::adjacency_kind_from_name(kind);
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::Adjacency g =
                core_nogil([&] { return meshioplusplus::adjacency(cpp, k); });
            return py::make_tuple(meshioplusplus_py::numpy_from_ndarray(std::move(g.mIndptr)),
                                  meshioplusplus_py::numpy_from_ndarray(std::move(g.mIndices)));
        },
        py::arg("mesh"), py::arg("kind") = "node");
    m.def(
        "multiscale_graph",
        [](py::object pymesh, std::int64_t num_levels, const std::string& coarsening,
           const std::string& kind, double ratio, bool edge_features, double world_radius) {
            meshioplusplus::MultiscaleGraphOptions options;
            options.mNumLevels = num_levels;
            options.mCoarsening = meshioplusplus::multiscale_coarsening_from_name(coarsening);
            options.mKind = meshioplusplus::adjacency_kind_from_name(kind);
            options.mRatio = ratio;
            options.mEdgeFeatures = edge_features;
            options.mWorldRadius = world_radius;
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::MultiscaleGraph g =
                core_nogil([&] { return meshioplusplus::multiscale_graph(cpp, options); });
            // An absent array has no shape; one without rows has.
            const auto array = [](meshioplusplus::NDArray& rValues) -> py::object {
                if (rValues.Shape().empty())
                    return py::none();
                return meshioplusplus_py::numpy_from_ndarray(std::move(rValues));
            };
            py::list levels;
            for (meshioplusplus::MultiscaleGraphLevel& l : g.mLevels)
                levels.append(py::make_tuple(
                    array(l.mPoints), array(l.mEdgeIndex), array(l.mEdgeFeatures), array(l.mIds),
                    array(l.mIndptr), array(l.mIndices), array(l.mWeights)));
            return py::make_tuple(levels, array(g.mWorldEdgeIndex), array(g.mWorldEdgeFeatures));
        },
        py::arg("mesh"), py::arg("num_levels"), py::arg("coarsening"), py::arg("kind"),
        py::arg("ratio"), py::arg("edge_features"), py::arg("world_radius"));
    m.def(
        "bistride_hierarchy",
        [](py::array edge_index, py::array positions, std::int64_t num_levels) {
            meshioplusplus::MultiscaleGraphOptions options;
            options.mNumLevels = num_levels;
            options.mEdgeFeatures = false;
            meshioplusplus_py::PyMeshRefs refs;
            py::array edges_np = meshioplusplus_py::ensure_contiguous(edge_index, refs);
            py::array points_np = meshioplusplus_py::ensure_contiguous(positions, refs);
            const meshioplusplus::NDArray edges = meshioplusplus_py::view_from_numpy(edges_np);
            const meshioplusplus::NDArray points = meshioplusplus_py::view_from_numpy(points_np);
            meshioplusplus::MultiscaleGraph g = core_nogil(
                [&] { return meshioplusplus::bistride_hierarchy(edges, points, options); });
            py::list levels, ids;
            for (meshioplusplus::MultiscaleGraphLevel& l : g.mLevels) {
                levels.append(meshioplusplus_py::numpy_from_ndarray(std::move(l.mEdgeIndex)));
                if (!l.mIds.Shape().empty())
                    ids.append(meshioplusplus_py::numpy_from_ndarray(std::move(l.mIds)));
            }
            return py::make_tuple(levels, ids);
        },
        py::arg("edge_index"), py::arg("positions"), py::arg("num_levels"));
    m.def(
        "write_graph",
        [](const std::string& path,
           py::array_t<std::int64_t, py::array::c_style | py::array::forcecast> indptr,
           py::array_t<std::int64_t, py::array::c_style | py::array::forcecast> indices,
           const std::string& format) {
            const meshioplusplus::GraphFormat f =
                format.empty() ? meshioplusplus::graph_format_for_path(path)
                               : meshioplusplus::graph_format_from_name(format);
            if (indptr.ndim() != 1 || indices.ndim() != 1)
                throw std::invalid_argument(
                    "meshio++: write_graph: indptr and indices must be 1-D arrays");
            meshioplusplus::Adjacency g;
            g.mIndptr = meshioplusplus_py::view_from_numpy(indptr);
            g.mIndices = meshioplusplus_py::view_from_numpy(indices);
            const meshioplusplus::GraphSummary s =
                core_nogil([&] { return meshioplusplus::write_graph(path, g, f); });
            py::dict out;
            out["format"] = f == meshioplusplus::GraphFormat::Metis ? "metis" : "scotch";
            out["num_vertices"] = s.mNumVertices;
            out["num_edges"] = s.mNumEdges;
            out["max_degree"] = s.mMaxDegree;
            return out;
        },
        py::arg("path"), py::arg("indptr"), py::arg("indices"), py::arg("format") = "");

    // Surface repair: orientation, holes, bowties. {mesh, point_map, cell_maps,
    // counters, quality_before, quality_after}. See operations/repair.hpp.
    m.def(
        "repair",
        [](py::object pymesh, bool fix_orientation, bool orient_outward, bool fill_holes,
           bool split_non_manifold, std::int64_t max_hole_edges, double weld_tolerance,
           bool record_provenance, const std::string& fill_style, const std::string& orient,
           double max_hole_size, bool refine) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::RepairOptions options;
            options.mOrient = orient;
            options.mMaxHoleSize = max_hole_size;
            options.mRefineHoles = refine;
            options.mFillStyle = meshioplusplus::repair_fill_style_from_name(fill_style);
            options.mFixOrientation = fix_orientation;
            options.mOrientOutward = orient_outward;
            options.mFillHoles = fill_holes;
            options.mSplitNonManifold = split_non_manifold;
            options.mMaxHoleEdges = max_hole_edges;
            options.mWeldTolerance = weld_tolerance;
            options.mRecordProvenance = record_provenance;
            meshioplusplus::RepairResult r =
                core_nogil([&] { return meshioplusplus::repair(cpp, options); });
            auto quality = [](const meshioplusplus::SurfaceQuality& q) {
                py::dict d;
                d["boundary_edges"] = q.mBoundaryEdges;
                d["non_manifold_edges"] = q.mNonManifoldEdges;
                d["inconsistent_pairs"] = q.mInconsistentPairs;
                d["degenerate_triangles"] = q.mDegenerateTriangles;
                d["watertight"] = q.mWatertight;
                return d;
            };
            py::dict out = core_mesh_maps_dict(r);
            out["quality_before"] = quality(r.mQualityBefore);
            out["quality_after"] = quality(r.mQualityAfter);
            out["num_flipped"] = r.mNumFlipped;
            out["num_components"] = r.mNumComponents;
            out["largest_component"] = r.mLargestComponent;
            out["num_oriented_outward"] = r.mNumOrientedOutward;
            out["num_unorientable"] = r.mNumUnorientable;
            out["num_vertices_split"] = r.mNumVerticesSplit;
            out["num_holes_detected"] = r.mNumHolesDetected;
            out["num_holes_filled"] = r.mNumHolesFilled;
            out["num_holes_skipped"] = r.mNumHolesSkipped;
            out["num_faces_added"] = r.mNumFacesAdded;
            out["num_points_added"] = r.mNumPointsAdded;
            out["points_welded"] = r.mPointsWelded;
            return out;
        },
        py::arg("mesh"), py::arg("fix_orientation") = true, py::arg("orient_outward") = true,
        py::arg("fill_holes") = true, py::arg("split_non_manifold") = true,
        py::arg("max_hole_edges") = 10, py::arg("weld_tolerance") = 0.0,
        py::arg("record_provenance") = false, py::arg("fill_style") = "fan", py::arg("orient") = "",
        py::arg("max_hole_size") = 0.0, py::arg("refine") = true);

    // Shrinkwrap: one projection of the source's points onto the target
    // surface. {mesh, quality (of the target), counters}. See
    // operations/shrinkwrap.hpp.
    m.def(
        "shrinkwrap",
        [](py::object pymesh, py::object pytarget, double offset, double max_distance,
           const std::string& weights, const std::string& target_region,
           const std::string& normal_weight, bool record_distance, bool record_closest_cell,
           double grid_cell_size) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            auto target_in =
                core_mesh_in(pytarget, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& trefs = target_in.mRefs;
            auto& target = target_in.mMesh;
            meshioplusplus::ShrinkwrapOptions options;
            options.mOffset = offset;
            options.mMaxDistance = max_distance;
            options.mWeights = weights;
            options.mTargetRegion = target_region;
            options.mNormalWeight = meshioplusplus::sdf_weight_from_name(normal_weight);
            options.mRecordDistance = record_distance;
            options.mRecordClosestCell = record_closest_cell;
            options.mGridCellSize = grid_cell_size;
            meshioplusplus::ShrinkwrapResult r =
                core_nogil([&] { return meshioplusplus::shrinkwrap(cpp, target, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_projected"] = r.mNumProjected;
            out["num_missed"] = r.mNumMissed;
            out["num_skipped"] = r.mNumSkipped;
            out["max_displacement"] = r.mMaxDisplacement;
            out["quality"] = core_surface_quality_dict(r.mQuality);
            return out;
        },
        py::arg("mesh"), py::arg("target"), py::arg("offset") = 0.0, py::arg("max_distance") = 0.0,
        py::arg("weights") = "", py::arg("target_region") = "", py::arg("normal_weight") = "angle",
        py::arg("record_distance") = false, py::arg("record_closest_cell") = false,
        py::arg("grid_cell_size") = 0.0);

    // Sobolev deformation: a Helmholtz-filtered displacement over the mesh's
    // P1 operators. {mesh, counters}. `fixed_points` is a numpy array of point
    // ids (smooth's `frozen` shape); `fixed_points_array` names a point_data
    // mask. See operations/sobolev_deform.hpp.
    m.def(
        "sobolev_deform",
        [](py::object pymesh, const std::string& array, double length_scale,
           py::object fixed_points, const std::string& fixed_points_array, bool fix_boundary,
           bool record_filtered, int max_iterations, double tolerance) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::SobolevOptions options;
            options.mArrayName = array;
            options.mLengthScale = length_scale;
            options.mFixedPointsArray = fixed_points_array;
            options.mFixBoundary = fix_boundary;
            options.mRecordFiltered = record_filtered;
            options.mMaxIterations = max_iterations;
            options.mTolerance = tolerance;
            if (!fixed_points.is_none()) {
                py::array_t<std::int64_t> ids =
                    py::cast<py::array_t<std::int64_t>>(py::array::ensure(fixed_points));
                options.mFixedPoints.assign(cpp.NumPoints(), 0);
                auto v = ids.unchecked<1>();
                for (py::ssize_t k = 0; k < v.shape(0); ++k) {
                    const std::int64_t id = v(k);
                    if (id < 0 || static_cast<std::size_t>(id) >= cpp.NumPoints())
                        throw std::invalid_argument("meshio++: sobolev_deform: fixed point id " +
                                                    std::to_string(id) + " is out of range");
                    options.mFixedPoints[static_cast<std::size_t>(id)] = 1;
                }
            }
            meshioplusplus::SobolevResult r =
                core_nogil([&] { return meshioplusplus::sobolev_deform(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_iterations"] = r.mNumIterations;
            out["residual"] = r.mResidual;
            out["converged"] = r.mConverged;
            out["num_fixed"] = r.mNumFixed;
            out["num_isolated"] = r.mNumIsolated;
            out["max_displacement"] = r.mMaxDisplacement;
            return out;
        },
        py::arg("mesh"), py::arg("array"), py::arg("length_scale"),
        py::arg("fixed_points") = py::none(), py::arg("fixed_points_array") = "",
        py::arg("fix_boundary") = false, py::arg("record_filtered") = false,
        py::arg("max_iterations") = 128, py::arg("tolerance") = 1e-10);

    // Cylindrical / spherical components about an axis. {mesh, num_arrays,
    // num_singular}. See operations/coordinates.hpp.
    m.def(
        "convert_coordinates",
        [](py::object pymesh, const std::string& system, std::array<double, 3> axis,
           std::array<double, 3> origin, std::array<double, 3> reference,
           std::vector<std::string> arrays, bool inverse, bool record_coordinates,
           const std::string& target_crs) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::CoordinateOptions options;
            options.mSystem = meshioplusplus::coordinate_system_from_name(system);
            options.mAxis = axis;
            options.mOrigin = origin;
            options.mReference = reference;
            options.mArrays = std::move(arrays);
            options.mInverse = inverse;
            options.mRecordCoordinates = record_coordinates;
            options.mTargetCrs = target_crs;
            meshioplusplus::CoordinateResult r =
                core_nogil([&] { return meshioplusplus::convert_coordinates(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_arrays"] = r.mNumArrays;
            out["num_singular"] = r.mNumSingular;
            return out;
        },
        py::arg("mesh"), py::arg("system") = "cylindrical",
        py::arg("axis") = std::array<double, 3>{0.0, 0.0, 1.0},
        py::arg("origin") = std::array<double, 3>{0.0, 0.0, 0.0},
        py::arg("reference") = std::array<double, 3>{1.0, 0.0, 0.0},
        py::arg("arrays") = std::vector<std::string>{}, py::arg("inverse") = false,
        py::arg("record_coordinates") = true, py::arg("target_crs") = "");

    // Consistent physical unit-system conversion. See operations/units.hpp.
    m.def(
        "convert_units",
        [](py::object pymesh, const std::string& system, bool strict) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::ConvertUnitsOptions options;
            options.mSystem = system;
            options.mStrict = strict;
            meshioplusplus::ConvertUnitsResult r =
                core_nogil([&] { return meshioplusplus::convert_units(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_arrays_converted"] = r.mNumArraysConverted;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("system") = "SI", py::arg("strict") = true);

    m.def(
        "field_unit_from_name",
        [](const std::string& name) {
            auto u = meshioplusplus::field_unit_from_name(name);
            return std::array<double, 8>{
                u.mScale,        u.mExponents[0], u.mExponents[1], u.mExponents[2],
                u.mExponents[3], u.mExponents[4], u.mExponents[5], u.mExponents[6],
            };
        },
        py::arg("name"));

    // A file's unit string (lenient) and the reverse lookup; see units.hpp.
    m.def(
        "field_unit_from_text",
        [](const std::string& text) -> py::object {
            meshioplusplus::FieldUnit u;
            if (!meshioplusplus::field_unit_from_text(text, u))
                return py::none();
            return py::cast(std::array<double, 8>{
                u.mScale,
                u.mExponents[0],
                u.mExponents[1],
                u.mExponents[2],
                u.mExponents[3],
                u.mExponents[4],
                u.mExponents[5],
                u.mExponents[6],
            });
        },
        py::arg("text"));
    m.def(
        "field_unit_name",
        [](const std::array<double, 8>& unit) {
            meshioplusplus::FieldUnit u;
            u.mScale = unit[0];
            for (std::size_t k = 0; k < 7; ++k)
                u.mExponents[k] = unit[k + 1];
            return meshioplusplus::field_unit_name(u);
        },
        py::arg("unit"));
    m.def("has_crs_provider", [] { return static_cast<bool>(meshioplusplus::crs_provider()); });
    m.def("graph_partitioner_names", [] { return meshioplusplus::graph_partitioner_names(); });

    // Surface mesh booleans via BooleanProvider. See operations/mesh_boolean.hpp.
    m.def(
        "mesh_boolean",
        [](py::object pymesh_a, py::object pymesh_b, const std::string& op,
           const std::string& backend) {
            auto cpp_a = core_mesh_in(pymesh_a, /*allow_ragged=*/false);
            auto cpp_b = core_mesh_in(pymesh_b, /*allow_ragged=*/false);
            [[maybe_unused]] auto& refs_a = cpp_a.mRefs;
            [[maybe_unused]] auto& refs_b = cpp_b.mRefs;
            meshioplusplus::MeshBooleanOptions options;
            options.mOp = meshioplusplus::boolean_op_from_name(op);
            options.mBackend = backend;
            meshioplusplus::MeshBooleanResult r = core_nogil(
                [&] { return meshioplusplus::mesh_boolean(cpp_a.mMesh, cpp_b.mMesh, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["backend"] = r.mBackend;
            out["num_triangles"] = r.mNumTriangles;
            return out;
        },
        py::arg("a"), py::arg("b"), py::arg("op") = "union", py::arg("backend") = "");

    m.def("has_boolean_provider", &meshioplusplus::has_boolean_provider);

    // The metric toolbox: intersect, normalise, clamp, grade. {mesh, counters}.
    // See operations/metric.hpp.
    m.def(
        "prepare_metric",
        [](py::object pymesh, std::vector<std::string> arrays, const std::string& output,
           double target_vertices, double norm, double hmin, double hmax, double gradation,
           std::int64_t max_sweeps) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::PrepareMetricOptions options;
            options.mArrays = std::move(arrays);
            options.mOutput = output;
            options.mTargetVertices = target_vertices;
            options.mNorm = norm;
            options.mHmin = hmin;
            options.mHmax = hmax;
            options.mGradation = gradation;
            options.mMaxSweeps = max_sweeps;
            meshioplusplus::PrepareMetricResult r =
                core_nogil([&] { return meshioplusplus::prepare_metric(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["complexity_before"] = r.mComplexityBefore;
            out["complexity_after"] = r.mComplexityAfter;
            out["num_graded"] = r.mNumGraded;
            out["sweeps"] = r.mSweeps;
            return out;
        },
        py::arg("mesh"), py::arg("arrays"), py::arg("output") = "metric",
        py::arg("target_vertices") = 0.0, py::arg("norm") = 2.0, py::arg("hmin") = 0.0,
        py::arg("hmax") = 0.0, py::arg("gradation") = 0.0, py::arg("max_sweeps") = 100);

    // Untangling inverted tetrahedra and hexahedra. {mesh, counters}. See
    // operations/untangle.hpp.
    m.def(
        "untangle",
        [](py::object pymesh, bool fix_boundary, std::vector<std::uint8_t> frozen,
           std::int64_t rings, bool smooth, std::int64_t max_sweeps) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::UntangleOptions options;
            options.mFixBoundary = fix_boundary;
            options.mFrozen = std::move(frozen);
            options.mRings = rings;
            options.mSmooth = smooth;
            options.mMaxSweeps = max_sweeps;
            meshioplusplus::UntangleResult r =
                core_nogil([&] { return meshioplusplus::untangle(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_inverted_before"] = r.mNumInvertedBefore;
            out["num_inverted_after"] = r.mNumInvertedAfter;
            out["min_quality_before"] = r.mMinQualityBefore;
            out["min_quality_after"] = r.mMinQualityAfter;
            out["sweeps"] = r.mSweeps;
            out["moves"] = r.mMoves;
            out["num_quadratic_checked"] = r.mNumQuadraticChecked;
            out["num_quadratic_invalid"] = r.mNumQuadraticInvalid;
            return out;
        },
        py::arg("mesh"), py::arg("fix_boundary") = true,
        py::arg("frozen") = std::vector<std::uint8_t>{}, py::arg("rings") = 2,
        py::arg("smooth") = false, py::arg("max_sweeps") = 100);

    // Boundary-driven morphing by harmonic extension. {mesh, counters}. See
    // operations/morph.hpp.
    m.def(
        "morph",
        [](py::object pymesh, const std::string& array, bool fix_boundary,
           std::vector<std::uint8_t> constrained, const std::string& constrained_array,
           double stiffening, std::int64_t steps, bool allow_inverted, double tolerance,
           std::int64_t max_iterations) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::MorphOptions options;
            options.mArray = array;
            options.mFixBoundary = fix_boundary;
            options.mConstrained = std::move(constrained);
            options.mConstrainedArray = constrained_array;
            options.mStiffening = stiffening;
            options.mSteps = steps;
            options.mAllowInverted = allow_inverted;
            options.mTolerance = tolerance;
            options.mMaxIterations = max_iterations;
            meshioplusplus::MorphResult r =
                core_nogil([&] { return meshioplusplus::morph(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_constrained"] = r.mNumConstrained;
            out["num_free"] = r.mNumFree;
            out["num_inverted"] = r.mNumInverted;
            out["iterations"] = r.mIterations;
            out["max_displacement"] = r.mMaxDisplacement;
            out["converged"] = r.mConverged;
            return out;
        },
        py::arg("mesh"), py::arg("array"), py::arg("fix_boundary") = true,
        py::arg("constrained") = std::vector<std::uint8_t>{}, py::arg("constrained_array") = "",
        py::arg("stiffening") = 1.0, py::arg("steps") = 1, py::arg("allow_inverted") = false,
        py::arg("tolerance") = 1e-10, py::arg("max_iterations") = 0);

    // Laplace-Beltrami eigenmodes of a triangle surface. {mesh, counters}. See
    // operations/eigenmodes.hpp.
    m.def(
        "laplacian_eigenmodes",
        [](py::object pymesh, std::int64_t num_modes, double tolerance, std::int64_t max_iterations,
           bool intrinsic_delaunay) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::EigenmodeOptions options;
            options.mNumModes = num_modes;
            options.mTolerance = tolerance;
            options.mMaxIterations = max_iterations;
            options.mIntrinsicDelaunay = intrinsic_delaunay;
            meshioplusplus::EigenmodeResult r =
                core_nogil([&] { return meshioplusplus::laplacian_eigenmodes(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["eigenvalues"] = r.mEigenvalues;
            out["iterations"] = r.mIterations;
            out["max_residual"] = r.mMaxResidual;
            out["converged"] = r.mConverged;
            out["num_degenerate"] = r.mNumDegenerate;
            return out;
        },
        py::arg("mesh"), py::arg("num_modes") = 10, py::arg("tolerance") = 1e-8,
        py::arg("max_iterations") = 0, py::arg("intrinsic_delaunay") = false);

    // Rigid registration by iterative closest points. {matrix (16, row-major),
    // counters}. See operations/registration.hpp.
    m.def(
        "register_rigid",
        [](py::object pysource, py::object pytarget, const std::string& method,
           std::int64_t max_iterations, double tolerance, double max_distance,
           std::array<double, 16> initial, const std::string& initial_mode, bool symmetric_check,
           double symmetric_tolerance, const std::string& source_region,
           const std::string& target_region, double adaptive_trim) {
            auto source_in = core_mesh_in(pysource, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs_s = source_in.mRefs;
            auto& source = source_in.mMesh;
            auto target_in = core_mesh_in(pytarget, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs_t = target_in.mRefs;
            auto& target = target_in.mMesh;
            meshioplusplus::RegistrationOptions options;
            options.mMethod = meshioplusplus::registration_method_from_name(method);
            options.mMaxIterations = max_iterations;
            options.mTolerance = tolerance;
            options.mMaxDistance = max_distance;
            options.mInitial = initial;
            options.mInitialMode = meshioplusplus::registration_initial_from_name(initial_mode);
            options.mSymmetricCheck = symmetric_check;
            options.mSymmetricTolerance = symmetric_tolerance;
            options.mSourceRegion = source_region;
            options.mTargetRegion = target_region;
            options.mAdaptiveTrim = adaptive_trim;
            const meshioplusplus::RegistrationResult r =
                core_nogil([&] { return meshioplusplus::register_rigid(source, target, options); });
            py::dict out;
            out["matrix"] = std::vector<double>(r.mMatrix.begin(), r.mMatrix.end());
            out["initial_rms"] = r.mInitialRms;
            out["rms"] = r.mRms;
            out["iterations"] = r.mIterations;
            out["num_pairs"] = r.mNumPairs;
            out["converged"] = r.mConverged;
            out["num_rejected"] = r.mNumRejected;
            out["candidate_rms"] = r.mCandidateRms;
            out["chosen_candidate"] = r.mChosenCandidate;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("source"), py::arg("target"), py::arg("method") = "point_to_point",
        py::arg("max_iterations") = 50, py::arg("tolerance") = 1e-10, py::arg("max_distance") = 0.0,
        py::arg("initial") = std::array<double, 16>{1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1},
        py::arg("initial_mode") = "matrix", py::arg("symmetric_check") = false,
        py::arg("symmetric_tolerance") = 0.05, py::arg("source_region") = std::string(),
        py::arg("target_region") = std::string(), py::arg("adaptive_trim") = 0.0);

    // Landmark registration (roadmap 7.3.2): the weighted Horn solve on picked
    // pairs. {matrix, residuals, rms}.
    m.def(
        "register_landmarks",
        [](std::vector<std::array<double, 3>> source, std::vector<std::array<double, 3>> target,
           std::vector<double> weights) {
            const meshioplusplus::LandmarkResult r =
                meshioplusplus::register_landmarks(source, target, weights);
            py::dict out;
            out["matrix"] = std::vector<double>(r.mMatrix.begin(), r.mMatrix.end());
            out["residuals"] = r.mResiduals;
            out["rms"] = r.mRms;
            return out;
        },
        py::arg("source"), py::arg("target"), py::arg("weights") = std::vector<double>());

    // Symmetry plane (roadmap 7.3.6). {origin, normal, rms, share, ...}.
    m.def(
        "find_symmetry_plane",
        [](py::object pymesh, std::array<double, 3> seed_origin, std::array<double, 3> seed_normal,
           double tolerance, double min_share, std::int64_t max_samples,
           std::int64_t max_iterations) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& mesh = cpp_in.mMesh;
            meshioplusplus::SymmetryPlaneOptions o;
            o.mSeedOrigin = seed_origin;
            o.mSeedNormal = seed_normal;
            o.mTolerance = tolerance;
            o.mMinShare = min_share;
            o.mMaxSamples = max_samples;
            o.mMaxIterations = max_iterations;
            const meshioplusplus::SymmetryPlaneResult r =
                core_nogil([&] { return meshioplusplus::find_symmetry_plane(mesh, o); });
            py::dict out;
            out["origin"] = std::vector<double>(r.mOrigin.begin(), r.mOrigin.end());
            out["normal"] = std::vector<double>(r.mNormal.begin(), r.mNormal.end());
            out["rms"] = r.mRms;
            out["share"] = r.mShare;
            out["tolerance"] = r.mTolerance;
            out["candidate_rms"] = r.mCandidateRms;
            out["chosen_candidate"] = r.mChosenCandidate;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("seed_origin") = std::array<double, 3>{0, 0, 0},
        py::arg("seed_normal") = std::array<double, 3>{0, 0, 0}, py::arg("tolerance") = 0.0,
        py::arg("min_share") = 0.9, py::arg("max_samples") = 4000, py::arg("max_iterations") = 50);

    // Auto-align from the scan alone (roadmap 7.3.5). {mesh, matrix, mode, ...}.
    m.def(
        "auto_align",
        [](py::object pymesh, double angle_tolerance, std::int64_t subdivisions,
           const std::string& region, bool rotate_vector_data) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh mesh = meshioplusplus_py::py_to_mesh(
                pymesh, refs, /*lenient_field_data=*/true, /*allow_ragged=*/true);
            meshioplusplus::AutoAlignOptions o;
            o.mAngleToleranceDeg = angle_tolerance;
            o.mSubdivisions = subdivisions;
            o.mRegion = region;
            o.mRotateVectorData = rotate_vector_data;
            meshioplusplus::AutoAlignResult r =
                core_nogil([&] { return meshioplusplus::auto_align(mesh, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["matrix"] = std::vector<double>(r.mMatrix.begin(), r.mMatrix.end());
            out["mode"] = r.mMode;
            out["primary"] = std::vector<double>(r.mPrimary.begin(), r.mPrimary.end());
            out["secondary"] = std::vector<double>(r.mSecondary.begin(), r.mSecondary.end());
            out["share"] = r.mShare;
            out["face_share"] = r.mFaceShare;
            out["axis_share"] = r.mAxisShare;
            out["opening_area"] = r.mOpeningArea;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("angle_tolerance") = 10.0, py::arg("subdivisions") = 3,
        py::arg("region") = std::string(), py::arg("rotate_vector_data") = false);

    // Outlier removal and thinning of a point cloud. {mesh, point_map, counts}.
    // See operations/filter_points.hpp.
    m.def(
        "filter_points",
        [](py::object pymesh, std::int64_t statistical_k, double std_ratio, double radius,
           std::int64_t min_neighbors, double voxel_size, double min_distance,
           const std::string& voxel_mode) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::PointFilterOptions options;
            options.mStatisticalK = statistical_k;
            options.mStdRatio = std_ratio;
            options.mRadius = radius;
            options.mMinNeighbors = min_neighbors;
            options.mVoxelSize = voxel_size;
            options.mMinDistance = min_distance;
            if (voxel_mode == "nearest")
                options.mVoxelMode = meshioplusplus::VoxelMode::Nearest;
            else if (voxel_mode == "average")
                options.mVoxelMode = meshioplusplus::VoxelMode::Average;
            else
                throw std::invalid_argument(
                    "meshio++: filter_points: voxel_mode must be 'nearest' or 'average'");
            meshioplusplus::PointFilterResult r =
                core_nogil([&] { return meshioplusplus::filter_points(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["point_map"] = py::array_t<std::int64_t>(
                static_cast<py::ssize_t>(r.mPointMap.size()), r.mPointMap.data());
            out["num_input"] = r.mNumInput;
            out["num_removed_statistical"] = r.mNumRemovedStatistical;
            out["num_removed_radius"] = r.mNumRemovedRadius;
            out["num_removed_voxel"] = r.mNumRemovedVoxel;
            out["num_removed_poisson"] = r.mNumRemovedPoisson;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("statistical_k") = 0, py::arg("std_ratio") = 1.0,
        py::arg("radius") = 0.0, py::arg("min_neighbors") = 4, py::arg("voxel_size") = 0.0,
        py::arg("min_distance") = 0.0, py::arg("voxel_mode") = std::string("nearest"));

    m.def(
        "subsample_points",
        [](py::object pymesh, std::int64_t count, const std::string& method, std::int64_t seed,
           py::object start, py::object bounds, std::int64_t max_cells, bool record_ids) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::SubsamplePointsOptions options;
            options.mCount = count;
            if (method == "farthest")
                options.mMethod = meshioplusplus::SubsampleMethod::Farthest;
            else if (method == "grid")
                options.mMethod = meshioplusplus::SubsampleMethod::Grid;
            else if (method == "random")
                options.mMethod = meshioplusplus::SubsampleMethod::Random;
            else
                throw std::invalid_argument("meshio++: subsample_points: unknown method '" +
                                            method + "' (expected farthest, grid or random)");
            options.mSeed = seed;
            options.mStart = start.is_none() ? -1 : start.cast<std::int64_t>();
            if (!bounds.is_none()) {
                auto seq = bounds.cast<std::vector<double>>();
                if (seq.size() != 6)
                    throw std::invalid_argument(
                        "meshio++: subsample_points: bounds must be six numbers");
                options.mHasBounds = true;
                for (std::size_t k = 0; k < 6; ++k)
                    options.mBounds[k] = seq[k];
            }
            options.mMaxCells = max_cells;
            options.mRecordIds = record_ids;
            meshioplusplus::SubsamplePointsResult r =
                core_nogil([&] { return meshioplusplus::subsample_points(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["point_map"] = py::array_t<std::int64_t>(
                static_cast<py::ssize_t>(r.mPointMap.size()), r.mPointMap.data());
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("count"), py::arg("method") = std::string("farthest"),
        py::arg("seed") = 0, py::arg("start") = 0, py::arg("bounds") = py::none(),
        py::arg("max_cells") = 16000000, py::arg("record_ids") = false);

    // Rays against a surface and point location in a mesh: arrays in, arrays
    // out. See operations/cast_rays.hpp and operations/locate_points.hpp.
    m.def(
        "cast_rays",
        [](py::object pymesh,
           py::array_t<double, py::array::c_style | py::array::forcecast> origins,
           py::array_t<double, py::array::c_style | py::array::forcecast> directions,
           double max_distance, const std::string& region, bool all_hits) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            const auto rays = core_ray_arrays(origins, directions);
            meshioplusplus::CastRaysOptions options;
            options.mMaxDistance = max_distance;
            options.mRegion = region;
            options.mAllHits = all_hits;
            const meshioplusplus::CastRaysResult r = core_nogil(
                [&] { return meshioplusplus::cast_rays(cpp, rays.first, rays.second, options); });
            return core_cast_rays_dict(r, all_hits);
        },
        py::arg("mesh"), py::arg("origins"), py::arg("directions"), py::arg("max_distance") = 0.0,
        py::arg("region") = std::string(), py::arg("all_hits") = false);
    // A reusable surface query handle (roadmap 9.3.2): the soup and its
    // hierarchies built once, queried many times. See operations/surface_query.hpp.
    py::class_<meshioplusplus::SurfaceQuery>(m, "SurfaceQuery")
        .def(py::init([](py::object pymesh, const std::string& region) {
                 auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
                 [[maybe_unused]] auto& refs = cpp_in.mRefs;
                 auto& cpp = cpp_in.mMesh;
                 return core_nogil([&] { return meshioplusplus::SurfaceQuery(cpp, region); });
             }),
             py::arg("mesh"), py::arg("region") = std::string())
        .def_property_readonly("num_triangles", &meshioplusplus::SurfaceQuery::NumTriangles)
        .def(
            "cast_rays",
            [](const meshioplusplus::SurfaceQuery& self,
               py::array_t<double, py::array::c_style | py::array::forcecast> origins,
               py::array_t<double, py::array::c_style | py::array::forcecast> directions,
               double max_distance, bool all_hits) {
                const auto rays = core_ray_arrays(origins, directions);
                meshioplusplus::CastRaysOptions options;
                options.mMaxDistance = max_distance;
                options.mAllHits = all_hits;
                const meshioplusplus::CastRaysResult r =
                    core_nogil([&] { return self.CastRays(rays.first, rays.second, options); });
                return core_cast_rays_dict(r, all_hits);
            },
            py::arg("origins"), py::arg("directions"), py::arg("max_distance") = 0.0,
            py::arg("all_hits") = false)
        .def(
            "closest_points",
            [](const meshioplusplus::SurfaceQuery& self,
               py::array_t<double, py::array::c_style | py::array::forcecast> points) {
                if (points.ndim() != 2 || points.shape(1) != 3)
                    throw std::invalid_argument(
                        "meshio++: SurfaceQuery.closest_points: points must be (N, 3)");
                const std::vector<double> p(points.data(), points.data() + points.size());
                const meshioplusplus::SurfaceClosestResult r =
                    core_nogil([&] { return self.ClosestPoints(p); });
                const auto n = static_cast<py::ssize_t>(r.mDistance.size());
                py::dict out;
                out["point"] = py::array_t<double>({n, py::ssize_t{3}}, r.mPoint.data());
                out["distance"] = py::array_t<double>(n, r.mDistance.data());
                out["cell"] = py::array_t<std::int64_t>(n, r.mCell.data());
                return out;
            },
            py::arg("points"));
    m.def(
        "locate_points",
        [](py::object pymesh, py::array_t<double, py::array::c_style | py::array::forcecast> points,
           double tolerance) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            if (points.ndim() != 2 || points.shape(1) != 3)
                throw std::invalid_argument("meshio++: locate_points: points must be (N, 3)");
            const std::vector<double> p(points.data(), points.data() + points.size());
            meshioplusplus::LocatePointsOptions options;
            options.mTolerance = tolerance;
            const meshioplusplus::LocatePointsResult r =
                core_nogil([&] { return meshioplusplus::locate_points(cpp, p, options); });
            const auto n = static_cast<py::ssize_t>(r.mCell.size());
            py::dict out;
            out["cell"] = py::array_t<std::int64_t>(n, r.mCell.data());
            out["nodes"] = py::array_t<std::int64_t>({n, py::ssize_t{4}}, r.mNodes.data());
            out["barycentric"] = py::array_t<double>({n, py::ssize_t{4}}, r.mBarycentric.data());
            out["num_located"] = r.mNumLocated;
            return out;
        },
        py::arg("mesh"), py::arg("points"), py::arg("tolerance") = 1e-12);

    // Mass, centre of mass and inertia of a body. A dict report. See
    // operations/mass_properties.hpp.
    m.def(
        "mass_properties",
        [](py::object pymesh, double density, const std::string& density_array,
           const std::string& region, double thickness, const std::string& about) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::MassPropertiesOptions options;
            options.mDensity = density;
            options.mDensityArray = density_array;
            options.mRegion = region;
            options.mThickness = thickness;
            options.mAbout = meshioplusplus::mass_about_from_name(about);
            const meshioplusplus::MassPropertiesReport r =
                core_nogil([&] { return meshioplusplus::mass_properties(cpp, options); });
            const auto entry = [](const meshioplusplus::MassProperties& rP) {
                py::dict d;
                d["name"] = rP.mName;
                d["num_cells"] = rP.mNumCells;
                d["measure"] = rP.mMeasure;
                d["mass"] = rP.mMass;
                d["centre"] = std::vector<double>(rP.mCentre.begin(), rP.mCentre.end());
                d["inertia"] = std::vector<double>(rP.mInertia.begin(), rP.mInertia.end());
                d["principal_moments"] =
                    std::vector<double>(rP.mPrincipalMoments.begin(), rP.mPrincipalMoments.end());
                d["principal_axes"] =
                    std::vector<double>(rP.mPrincipalAxes.begin(), rP.mPrincipalAxes.end());
                d["gyration_radii"] =
                    std::vector<double>(rP.mGyrationRadii.begin(), rP.mGyrationRadii.end());
                return d;
            };
            py::dict out;
            out["kind"] = r.mKind;
            out["total"] = entry(r.mTotal);
            py::list regions;
            for (const auto& rp : r.mRegions)
                regions.append(entry(rp));
            out["regions"] = regions;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("density") = 1.0, py::arg("density_array") = std::string(),
        py::arg("region") = std::string(), py::arg("thickness") = 0.0,
        py::arg("about") = "centroid");

    // Point-cloud normals by local plane fits. {mesh, counters}. See
    // operations/point_normals.hpp.
    m.def(
        "estimate_normals",
        [](py::object pymesh, std::int64_t k, const std::string& orientation,
           std::array<double, 3> viewpoint, bool record_variation) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::PointNormalsOptions options;
            options.mK = k;
            options.mOrientation = meshioplusplus::normal_orientation_from_name(orientation);
            options.mViewpoint = viewpoint;
            options.mRecordVariation = record_variation;
            meshioplusplus::PointNormalsResult r =
                core_nogil([&] { return meshioplusplus::estimate_normals(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_degenerate"] = r.mNumDegenerate;
            out["num_components"] = r.mNumComponents;
            return out;
        },
        py::arg("mesh"), py::arg("k") = 16, py::arg("orientation") = "consistent",
        py::arg("viewpoint") = std::array<double, 3>{0.0, 0.0, 0.0},
        py::arg("record_variation") = false);

    // A triangle surface from an oriented point cloud. {mesh, counters}. See
    // operations/reconstruct_surface.hpp.
    m.def(
        "reconstruct_surface",
        [](py::object pymesh, const std::string& normals, std::int64_t k, double cell_size,
           std::int64_t resolution, double max_distance, bool estimate_normals,
           std::int64_t normals_k, std::int64_t max_cells, const std::string& method,
           std::int64_t depth, double point_weight, double samples_per_node,
           std::vector<double> radii) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::ReconstructSurfaceOptions options;
            options.mMethod = meshioplusplus::reconstruct_method_from_name(method);
            options.mDepth = depth;
            options.mPointWeight = point_weight;
            options.mSamplesPerNode = samples_per_node;
            options.mRadii = std::move(radii);
            options.mNormalsName = normals;
            options.mK = k;
            options.mCellSize = cell_size;
            options.mResolution = resolution;
            options.mMaxDistance = max_distance;
            options.mEstimateNormals = estimate_normals;
            options.mNormalsK = normals_k;
            options.mMaxCells = max_cells;
            meshioplusplus::ReconstructSurfaceResult r =
                core_nogil([&] { return meshioplusplus::reconstruct_surface(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_samples"] = r.mNumSamples;
            out["spacing"] = r.mSpacing;
            out["cell_size"] = r.mCellSize;
            out["max_distance"] = r.mMaxDistance;
            out["num_lattice_points"] = r.mNumLatticePoints;
            out["num_undefined"] = r.mNumUndefined;
            out["num_triangles"] = r.mNumTriangles;
            out["num_components"] = r.mNumComponents;
            out["estimated_normals"] = r.mEstimatedNormals;
            out["depth"] = r.mDepth;
            out["num_leaves"] = r.mNumLeaves;
            out["iso_value"] = r.mIsoValue;
            out["radii"] = r.mRadii;
            out["num_unused"] = r.mNumUnused;
            return out;
        },
        py::arg("mesh"), py::arg("normals") = "normals", py::arg("k") = 8,
        py::arg("cell_size") = 0.0, py::arg("resolution") = 0, py::arg("max_distance") = 0.0,
        py::arg("estimate_normals") = true, py::arg("normals_k") = 16,
        py::arg("max_cells") = 20000000, py::arg("method") = "tangent_plane", py::arg("depth") = 8,
        py::arg("point_weight") = 4.0, py::arg("samples_per_node") = 1.5,
        py::arg("radii") = std::vector<double>{});

    // Convex hull and planar Delaunay triangulation of the points. {mesh,
    // counters}. See operations/hull.hpp.
    m.def(
        "convex_hull",
        [](py::object pymesh, std::int32_t dimension) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::ConvexHullOptions options;
            options.mDimension = dimension;
            meshioplusplus::ConvexHullResult r =
                core_nogil([&] { return meshioplusplus::convex_hull(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["dimension"] = r.mDimension;
            out["num_vertices"] = r.mNumVertices;
            out["num_facets"] = r.mNumFacets;
            out["area"] = r.mArea;
            out["volume"] = r.mVolume;
            out["perimeter"] = r.mPerimeter;
            return out;
        },
        py::arg("mesh"), py::arg("dimension") = 0);
    m.def(
        "delaunay_2d",
        [](py::object pymesh, double alpha, bool constraints, double min_angle, double max_size,
           std::int64_t max_points) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::Delaunay2dOptions o;
            o.mAlpha = alpha;
            o.mConstraints = constraints;
            o.mMinAngle = min_angle;
            o.mMaxSize = max_size;
            o.mMaxPoints = max_points;
            meshioplusplus::Delaunay2dOptionsResult r =
                core_nogil([&] { return meshioplusplus::delaunay_2d(cpp, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_triangles"] = r.mNumTriangles;
            out["num_duplicates"] = r.mNumDuplicates;
            out["num_boundary"] = r.mNumBoundary;
            out["num_trimmed"] = r.mNumTrimmed;
            out["num_unused"] = r.mNumUnused;
            out["num_constraint_edges"] = r.mNumConstraintEdges;
            out["num_added"] = r.mNumAdded;
            out["num_forced"] = r.mNumForced;
            out["num_unresolved"] = r.mNumUnresolved;
            out["least_angle"] = r.mLeastAngle;
            out["longest_edge"] = r.mLongestEdge;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("alpha") = 0.0, py::arg("constraints") = false,
        py::arg("min_angle") = 0.0, py::arg("max_size") = 0.0, py::arg("max_points") = 1000000);
    m.def(
        "delaunay_3d",
        [](py::object pymesh, double alpha) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::Delaunay3dOptions o;
            o.mAlpha = alpha;
            meshioplusplus::Delaunay3dResult r =
                core_nogil([&] { return meshioplusplus::delaunay_3d(cpp, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_tetrahedra"] = r.mNumTetrahedra;
            out["num_duplicates"] = r.mNumDuplicates;
            out["num_trimmed"] = r.mNumTrimmed;
            out["num_unused"] = r.mNumUnused;
            out["num_hull_facets"] = r.mNumHullFacets;
            out["num_boundary_facets"] = r.mNumBoundaryFacets;
            out["num_open_edges"] = r.mNumOpenEdges;
            out["num_non_manifold_edges"] = r.mNumNonManifoldEdges;
            out["volume"] = r.mVolume;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("alpha") = 0.0);

    // Geodesic distance by the heat method. {mesh, counters}. See
    // operations/geodesic.hpp.
    m.def(
        "geodesic_distance",
        [](py::object pymesh, std::vector<std::int64_t> sources, const std::string& source_region,
           double time_factor, double tolerance, std::int64_t max_iterations,
           bool intrinsic_delaunay) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::GeodesicOptions options;
            options.mSources = std::move(sources);
            options.mSourceRegion = source_region;
            options.mTimeFactor = time_factor;
            options.mTolerance = tolerance;
            options.mMaxIterations = max_iterations;
            options.mIntrinsicDelaunay = intrinsic_delaunay;
            meshioplusplus::GeodesicResult r =
                core_nogil([&] { return meshioplusplus::geodesic_distance(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_sources"] = r.mNumSources;
            out["num_unreached"] = r.mNumUnreached;
            out["num_degenerate"] = r.mNumDegenerate;
            out["max_distance"] = r.mMaxDistance;
            out["time_step"] = r.mTimeStep;
            out["heat_iterations"] = r.mHeatIterations;
            out["poisson_iterations"] = r.mPoissonIterations;
            out["converged"] = r.mConverged;
            return out;
        },
        py::arg("mesh"), py::arg("sources") = std::vector<std::int64_t>{},
        py::arg("source_region") = "", py::arg("time_factor") = 1.0, py::arg("tolerance") = 1e-10,
        py::arg("max_iterations") = 0, py::arg("intrinsic_delaunay") = false);

    // The mesh's P1 operators (cotangent Laplacian, masses, per-triangle
    // gradient) as a compressed-row matrix. See operations/mesh_operator.hpp.
    m.def(
        "mesh_operator",
        [](py::object pymesh, int kind, bool intrinsic_delaunay) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::MeshOperatorOptions options;
            options.mKind = static_cast<meshioplusplus::MeshOperatorKind>(kind);
            options.mIntrinsicDelaunay = intrinsic_delaunay;
            meshioplusplus::MeshOperatorResult r =
                core_nogil([&] { return meshioplusplus::mesh_operator(cpp, options); });
            return core_operator_to_py(r);
        },
        py::arg("mesh"), py::arg("kind") = 0, py::arg("intrinsic_delaunay") = false);

    // The same operators over the intrinsic Delaunay triangulation, with it.
    // See operations/intrinsic_delaunay.hpp.
    m.def(
        "intrinsic_delaunay",
        [](py::object pymesh, std::int64_t max_flips) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::IntrinsicDelaunayOptions options;
            options.mMaxFlips = max_flips;
            meshioplusplus::IntrinsicDelaunayResult r =
                core_nogil([&] { return meshioplusplus::intrinsic_delaunay(cpp, options); });
            const std::array<py::ssize_t, 2> shape = {
                static_cast<py::ssize_t>(r.mTriangles.size() / 3), 3};
            py::dict out;
            out["laplacian"] = core_operator_to_py(r.mLaplacian);
            out["mass"] = core_operator_to_py(r.mMass);
            out["triangles"] = py::array_t<std::int64_t>(shape, r.mTriangles.data());
            out["edge_lengths"] = py::array_t<double>(shape, r.mEdgeLengths.data());
            out["num_flips"] = r.mNumFlips;
            out["num_interior_edges"] = r.mNumInteriorEdges;
            out["num_boundary_edges"] = r.mNumBoundaryEdges;
            out["num_fixed_edges"] = r.mNumFixedEdges;
            out["num_negative_before"] = r.mNumNegativeBefore;
            out["num_negative_after"] = r.mNumNegativeAfter;
            out["min_cotan_weight_before"] = r.mMinCotanWeightBefore;
            out["min_cotan_weight_after"] = r.mMinCotanWeightAfter;
            out["num_degenerate"] = r.mNumDegenerate;
            out["converged"] = r.mConverged;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("max_flips") = 0);
}

}  // namespace meshioplusplus_py
