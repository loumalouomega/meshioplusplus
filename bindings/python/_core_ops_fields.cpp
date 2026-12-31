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

// The `_core` bindings of fields, shortest paths, curved elements, flow and decomposition.
// System includes
#include <array>
#include <cmath>
#include <cstring>
#include <string>
#include <tuple>
#include <vector>

// External includes
#include <pybind11/pybind11.h>

// Project includes
#include "meshioplusplus/operations/mesh_operator.hpp"
#include "meshioplusplus/operations/smooth_field.hpp"
#include "meshioplusplus/operations/streamlines.hpp"
#include "meshioplusplus/operations/critical_points.hpp"
#include "meshioplusplus/operations/error_metric.hpp"
#include "meshioplusplus/operations/clean_quads.hpp"
#include "meshioplusplus/operations/pillow_hex.hpp"
#include "meshioplusplus/operations/sweep_hex.hpp"
#include "meshioplusplus/operations/sweep_path.hpp"
#include "meshioplusplus/operations/untangle_curved.hpp"
#include "meshioplusplus/operations/vortex_criteria.hpp"
#include "meshioplusplus/operations/vector_field_topology.hpp"
#include "meshioplusplus/operations/dec_operators.hpp"
#include "meshioplusplus/operations/modal_decomposition.hpp"
#include "meshioplusplus/operations/mortar_interface.hpp"
#include "meshioplusplus/operations/deform.hpp"
#include "meshioplusplus/operations/deform_arap.hpp"
#include "meshioplusplus/operations/deform_cage.hpp"
#include "meshioplusplus/operations/denoise_surface.hpp"
#include "meshioplusplus/operations/evaluate_cells.hpp"
#include "meshioplusplus/operations/fvm_quality.hpp"
#include "meshioplusplus/operations/shortest_path.hpp"
#include "meshioplusplus/operations/skeleton.hpp"
#include "meshioplusplus/operations/spectral_descriptors.hpp"
#include "meshioplusplus/operations/transfer_operator.hpp"
#include "meshioplusplus/operations/parameterize.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/operations/pipeline.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "meshioplusplus/operations/error.hpp"
#include "meshioplusplus/operations/error_size.hpp"
#include "meshioplusplus/operations/gradient.hpp"
#include "meshioplusplus/operations/hessian.hpp"
#include "meshioplusplus/operations/bake_texture.hpp"
#include "meshioplusplus/operations/extrude.hpp"
#include "meshioplusplus/operations/remesh.hpp"
#include "_core_internal.hpp"

namespace meshioplusplus_py {

void bind_core_ops_fields(py::module_& m) {
    // Screened-Poisson smoothing of a point field on a triangle surface.
    // {mesh, counters}. See operations/smooth_field.hpp.
    m.def(
        "smooth_field",
        [](py::object pymesh, const std::string& array, double length, const std::string& output,
           double tolerance, std::int64_t max_iterations) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::SmoothFieldOptions options;
            options.mArray = array;
            options.mLength = length;
            options.mOutput = output;
            options.mTolerance = tolerance;
            options.mMaxIterations = max_iterations;
            meshioplusplus::SmoothFieldResult r =
                core_nogil([&] { return meshioplusplus::smooth_field(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_degenerate"] = r.mNumDegenerate;
            out["iterations"] = r.mIterations;
            out["converged"] = r.mConverged;
            return out;
        },
        py::arg("mesh"), py::arg("array"), py::arg("length"), py::arg("output") = "",
        py::arg("tolerance") = 1e-12, py::arg("max_iterations") = 0);

    // Streamlines of a point vector field as a mesh of line segments.
    // {mesh, counters, per-line seed ids and end reasons}. See
    // operations/streamlines.hpp.
    m.def(
        "streamlines",
        [](py::object pymesh, const std::string& array, std::int64_t seeds,
           std::vector<double> seed_points, const std::string& direction,
           const std::string& integrator, double step, double max_length, std::int64_t max_steps,
           double terminal_speed, double tolerance) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::StreamlinesOptions options;
            options.mArray = array;
            options.mSeeds = seeds;
            options.mSeedPoints = std::move(seed_points);
            if (direction == "both")
                options.mDirection = meshioplusplus::StreamlineDirection::Both;
            else if (direction == "forward")
                options.mDirection = meshioplusplus::StreamlineDirection::Forward;
            else if (direction == "backward")
                options.mDirection = meshioplusplus::StreamlineDirection::Backward;
            else
                throw std::invalid_argument(
                    "meshio++: streamlines: direction must be 'both', 'forward' or 'backward'");
            if (integrator == "rk4")
                options.mIntegrator = meshioplusplus::StreamlineIntegrator::RK4;
            else if (integrator == "rk45")
                options.mIntegrator = meshioplusplus::StreamlineIntegrator::RK45;
            else
                throw std::invalid_argument(
                    "meshio++: streamlines: integrator must be 'rk4' or 'rk45'");
            options.mStep = step;
            options.mMaxLength = max_length;
            options.mMaxSteps = max_steps;
            options.mTerminalSpeed = terminal_speed;
            options.mTolerance = tolerance;
            meshioplusplus::StreamlinesResult r =
                core_nogil([&] { return meshioplusplus::streamlines(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_lines"] = r.mNumLines;
            out["num_seeds_outside"] = r.mNumSeedsOutside;
            out["seed_ids"] = r.mSeedIds;
            out["end_backward"] = r.mEndBackward;
            out["end_forward"] = r.mEndForward;
            out["dim"] = r.mDim;
            return out;
        },
        py::arg("mesh"), py::arg("array"), py::arg("seeds") = 40,
        py::arg("seed_points") = std::vector<double>{}, py::arg("direction") = "both",
        py::arg("integrator") = "rk4", py::arg("step") = 0.0, py::arg("max_length") = 0.5,
        py::arg("max_steps") = 0, py::arg("terminal_speed") = 0.0, py::arg("tolerance") = 1e-6);

    // Spectral shape descriptors (HKS / WKS). See operations/spectral_descriptors.hpp.
    m.def(
        "spectral_descriptors",
        [](py::object pymesh, const std::string& kind, std::int64_t num_modes,
           std::int64_t num_scales, bool scale_invariant, bool reuse_eigenmodes,
           double wks_variance, double tolerance, std::int64_t max_iterations,
           const std::string& output, bool intrinsic_delaunay) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::SpectralDescriptorsOptions options;
            options.mKind = meshioplusplus::spectral_descriptor_kind_from_name(kind);
            options.mNumModes = num_modes;
            options.mNumScales = num_scales;
            options.mScaleInvariant = scale_invariant;
            options.mReuseEigenmodes = reuse_eigenmodes;
            options.mWksVariance = wks_variance;
            options.mTolerance = tolerance;
            options.mMaxIterations = max_iterations;
            options.mOutput = output;
            options.mIntrinsicDelaunay = intrinsic_delaunay;
            auto r = core_nogil(
                [&] { return meshioplusplus::spectral_descriptors(cpp_in.mMesh, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["scales"] = py::array_t<double>(r.mScales.size(), r.mScales.data());
            out["num_modes_used"] = r.mNumModesUsed;
            out["reused_eigenmodes"] = r.mReusedEigenmodes;
            return out;
        },
        py::arg("mesh"), py::arg("kind") = "hks", py::arg("num_modes") = 32,
        py::arg("num_scales") = 16, py::arg("scale_invariant") = false,
        py::arg("reuse_eigenmodes") = true, py::arg("wks_variance") = 0.0,
        py::arg("tolerance") = 1e-8, py::arg("max_iterations") = 0, py::arg("output") = "",
        py::arg("intrinsic_delaunay") = false);

    // Inter-mesh sparse CSR prolongation / restriction operator. See
    // operations/transfer_operator.hpp.
    m.def(
        "transfer_operator",
        [](py::object pycoarse, py::object pyfine, const std::string& mode, bool transpose,
           double tolerance, bool fallback_nearest) {
            auto c_in = core_mesh_in(pycoarse, /*allow_ragged=*/true);
            auto f_in = core_mesh_in(pyfine, /*allow_ragged=*/true);
            [[maybe_unused]] auto& rc = c_in.mRefs;
            [[maybe_unused]] auto& rf = f_in.mRefs;
            meshioplusplus::TransferOperatorOptions options;
            options.mMode = meshioplusplus::transfer_operator_mode_from_name(mode);
            options.mTranspose = transpose;
            options.mTolerance = tolerance;
            options.mFallbackNearest = fallback_nearest;
            auto r = core_nogil(
                [&] { return meshioplusplus::transfer_operator(c_in.mMesh, f_in.mMesh, options); });
            py::dict out;
            out["rows"] = r.mRows;
            out["cols"] = r.mCols;
            out["indptr"] = py::array_t<std::int64_t>(r.mIndptr.size(), r.mIndptr.data());
            out["indices"] = py::array_t<std::int64_t>(r.mIndices.size(), r.mIndices.data());
            out["values"] = py::array_t<double>(r.mValues.size(), r.mValues.data());
            out["num_unlocated"] = r.mNumDegenerate;
            return out;
        },
        py::arg("coarse"), py::arg("fine"), py::arg("mode") = "auto", py::arg("transpose") = false,
        py::arg("tolerance") = 1e-12, py::arg("fallback_nearest") = false);

    // FVM face-pair quality diagnostics. See operations/fvm_quality.hpp.
    m.def(
        "compute_fvm_quality",
        [](py::object pymesh) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto r = core_nogil([&] { return meshioplusplus::compute_fvm_quality(cpp_in.mMesh); });
            py::dict out;
            out["num_cells"] = r.mNumCells;
            out["num_faces"] = r.mNumFaces;
            out["num_interior_faces"] = r.mNumInteriorFaces;
            out["num_severe_non_ortho"] = r.mNumSevereNonOrtho;
            out["num_negative_pyramids"] = r.mNumNegativePyramids;
            py::dict metrics;
            for (const auto& [name, s] : r.mMetrics) {
                py::dict md;
                md["min"] = s.mMin;
                md["max"] = s.mMax;
                md["mean"] = s.mMean;
                md["count"] = s.mCount;
                md["histogram"] =
                    py::array_t<std::int64_t>(s.mHistogram.size(), s.mHistogram.data());
                metrics[py::str(name)] = md;
            }
            out["metrics"] = metrics;
            py::dict arrays;
            for (auto& [name, blocks] : r.mCellArrays) {
                py::list blist;
                for (auto& a : blocks)
                    blist.append(meshioplusplus_py::numpy_from_ndarray(std::move(a)));
                arrays[py::str(name)] = blist;
            }
            out["cell_arrays"] = arrays;
            return out;
        },
        py::arg("mesh"));

    m.def(
        "attach_fvm_quality",
        [](py::object pymesh) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto m_out =
                core_nogil([&] { return meshioplusplus::attach_fvm_quality(cpp_in.mMesh); });
            return meshioplusplus_py::mesh_to_py(std::move(m_out));
        },
        py::arg("mesh"));

    // Feature-preserving surface denoising. See operations/denoise_surface.hpp.
    m.def(
        "denoise_surface",
        [](py::object pymesh, const std::string& method, std::int64_t normal_iterations,
           std::int64_t vertex_iterations, double sigma_spatial, double sigma_normal,
           bool fix_boundary, bool guard_foldover, const std::string& region) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::DenoiseSurfaceOptions options;
            options.mMethod = meshioplusplus::denoise_method_from_name(method);
            options.mNormalIterations = normal_iterations;
            options.mVertexIterations = vertex_iterations;
            options.mSigmaSpatial = sigma_spatial;
            options.mSigmaNormal = sigma_normal;
            options.mFixBoundary = fix_boundary;
            options.mGuardFoldover = guard_foldover;
            options.mRegion = region;
            auto r =
                core_nogil([&] { return meshioplusplus::denoise_surface(cpp_in.mMesh, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_nodes_moved"] = r.mNumNodesMoved;
            out["max_displacement"] = r.mMaxDisplacement;
            out["num_skipped_foldover"] = r.mNumSkippedFoldover;
            out["sigma_spatial_used"] = r.mSigmaSpatialUsed;
            return out;
        },
        py::arg("mesh"), py::arg("method") = "bilateral", py::arg("normal_iterations") = 10,
        py::arg("vertex_iterations") = 10, py::arg("sigma_spatial") = 0.0,
        py::arg("sigma_normal") = 0.35, py::arg("fix_boundary") = true,
        py::arg("guard_foldover") = true, py::arg("region") = "");

    // Curve-skeleton and centerline extraction. See operations/skeleton.hpp.
    m.def(
        "extract_skeleton",
        [](py::object pymesh, std::int64_t max_iterations, double contraction_weight,
           double attraction_weight, double volume_tolerance, double merge_tolerance,
           bool recenter) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::SkeletonOptions options;
            options.mMaxIterations = max_iterations;
            options.mContractionWeight = contraction_weight;
            options.mAttractionWeight = attraction_weight;
            options.mVolumeTolerance = volume_tolerance;
            options.mMergeTolerance = merge_tolerance;
            options.mRecenter = recenter;
            auto r =
                core_nogil([&] { return meshioplusplus::extract_skeleton(cpp_in.mMesh, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["contraction_iterations"] = r.mContractionIterations;
            out["volume_ratio"] = r.mVolumeRatio;
            out["num_nodes"] = r.mNumNodes;
            out["num_segments"] = r.mNumSegments;
            out["num_branches"] = r.mNumBranches;
            out["num_endpoints"] = r.mNumEndpoints;
            return out;
        },
        py::arg("mesh"), py::arg("max_iterations") = 10, py::arg("contraction_weight") = 1.0,
        py::arg("attraction_weight") = 1.0, py::arg("volume_tolerance") = 1e-4,
        py::arg("merge_tolerance") = 0.0, py::arg("recenter") = true);

    // Shortest geodesic path & geodesic Voronoi. See operations/shortest_path.hpp.
    m.def(
        "shortest_path",
        [](py::object pymesh, std::int64_t source, std::int64_t target,
           std::vector<double> source_point, std::vector<double> target_point,
           const std::string& method, double time_factor) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::ShortestPathOptions options;
            options.mSource = source;
            options.mTarget = target;
            if (source_point.size() == 3) {
                options.mHasSourcePoint = true;
                options.mSourcePoint = {source_point[0], source_point[1], source_point[2]};
            } else if (!source_point.empty()) {
                throw std::invalid_argument("shortest_path: source_point must have length 3");
            }
            if (target_point.size() == 3) {
                options.mHasTargetPoint = true;
                options.mTargetPoint = {target_point[0], target_point[1], target_point[2]};
            } else if (!target_point.empty()) {
                throw std::invalid_argument("shortest_path: target_point must have length 3");
            }
            options.mMethod = meshioplusplus::shortest_path_method_from_name(method);
            options.mTimeFactor = time_factor;
            auto r =
                core_nogil([&] { return meshioplusplus::shortest_path(cpp_in.mMesh, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["total_length"] = r.mTotalLength;
            out["num_segments"] = r.mNumSegments;
            out["source_vertex"] = r.mSourceVertex;
            out["target_vertex"] = r.mTargetVertex;
            out["reached"] = r.mReached;
            return out;
        },
        py::arg("mesh"), py::arg("source") = -1, py::arg("target") = -1,
        py::arg("source_point") = std::vector<double>{},
        py::arg("target_point") = std::vector<double>{}, py::arg("method") = "dijkstra",
        py::arg("time_factor") = 1.0);

    m.def(
        "geodesic_voronoi",
        [](py::object pymesh, std::vector<std::int64_t> sources, std::vector<double> seed_points,
           bool attach_cell_labels) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::GeodesicVoronoiOptions options;
            options.mSources = std::move(sources);
            options.mSeedPoints = std::move(seed_points);
            options.mAttachCellLabels = attach_cell_labels;
            auto r =
                core_nogil([&] { return meshioplusplus::geodesic_voronoi(cpp_in.mMesh, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_sources"] = r.mNumSources;
            out["num_unreached"] = r.mNumUnreached;
            out["max_distance"] = r.mMaxDistance;
            return out;
        },
        py::arg("mesh"), py::arg("sources") = std::vector<std::int64_t>{},
        py::arg("seed_points") = std::vector<double>{}, py::arg("attach_cell_labels") = true);

    // Parametric FFD & RBF morphing. See operations/deform.hpp.
    m.def(
        "deform_ffd",
        [](py::object pymesh, std::array<std::int64_t, 3> grid_dims,
           std::vector<double> displacements, std::array<std::int64_t, 3> degrees,
           std::vector<double> box_min, std::vector<double> box_max, const std::string& region) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::FfdOptions options;
            options.mGridDims = grid_dims;
            options.mDegrees = degrees;
            options.mDisplacements = std::move(displacements);
            if (box_min.size() == 3 && box_max.size() == 3) {
                options.mHasBounds = true;
                options.mBoxMin = {box_min[0], box_min[1], box_min[2]};
                options.mBoxMax = {box_max[0], box_max[1], box_max[2]};
            }
            options.mRegion = region;
            auto r = core_nogil([&] { return meshioplusplus::deform_ffd(cpp_in.mMesh, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_nodes_moved"] = r.mNumNodesMoved;
            out["num_inverted"] = r.mNumInverted;
            out["max_displacement"] = r.mMaxDisplacement;
            return out;
        },
        py::arg("mesh"), py::arg("grid_dims"), py::arg("displacements"),
        py::arg("degrees") = std::array<std::int64_t, 3>{-1, -1, -1},
        py::arg("box_min") = std::vector<double>{}, py::arg("box_max") = std::vector<double>{},
        py::arg("region") = "");

    m.def(
        "deform_rbf",
        [](py::object pymesh, std::vector<double> control_points, std::vector<double> displacements,
           const std::string& kernel, double radius, bool polynomial, double regularization,
           const std::string& region) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::RbfOptions options;
            options.mControlPoints = std::move(control_points);
            options.mDisplacements = std::move(displacements);
            options.mKernel = meshioplusplus::rbf_kernel_from_name(kernel);
            options.mRadius = radius;
            options.mPolynomial = polynomial;
            options.mRegularization = regularization;
            options.mRegion = region;
            auto r = core_nogil([&] { return meshioplusplus::deform_rbf(cpp_in.mMesh, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_nodes_moved"] = r.mNumNodesMoved;
            out["num_inverted"] = r.mNumInverted;
            out["max_displacement"] = r.mMaxDisplacement;
            return out;
        },
        py::arg("mesh"), py::arg("control_points"), py::arg("displacements"),
        py::arg("kernel") = "tps", py::arg("radius") = 0.0, py::arg("polynomial") = true,
        py::arg("regularization") = 0.0, py::arg("region") = "");

    // As-rigid-as-possible deformation. See operations/deform_arap.hpp.
    m.def(
        "deform_arap",
        [](py::object pymesh, std::vector<std::int64_t> handle_points,
           std::vector<double> handle_positions, const std::string& handle_array,
           const std::string& fixed_region, std::vector<std::int64_t> fixed_points,
           std::int64_t max_iterations, double tolerance, bool spokes_and_rims) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::ArapOptions options;
            options.mHandlePoints = std::move(handle_points);
            options.mHandlePositions = std::move(handle_positions);
            options.mHandleArray = handle_array;
            options.mFixedRegion = fixed_region;
            options.mFixedPoints = std::move(fixed_points);
            options.mMaxIterations = max_iterations;
            options.mTolerance = tolerance;
            options.mSpokesAndRims = spokes_and_rims;
            auto r = core_nogil([&] { return meshioplusplus::deform_arap(cpp_in.mMesh, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_nodes_moved"] = r.mNumNodesMoved;
            out["max_displacement"] = r.mMaxDisplacement;
            out["num_inverted"] = r.mNumInverted;
            out["num_handles"] = r.mNumHandles;
            out["num_fixed"] = r.mNumFixed;
            out["num_free"] = r.mNumFree;
            out["iterations"] = r.mIterations;
            out["converged"] = r.mConverged;
            out["energy"] = r.mEnergy;
            return out;
        },
        py::arg("mesh"), py::arg("handle_points") = std::vector<std::int64_t>{},
        py::arg("handle_positions") = std::vector<double>{}, py::arg("handle_array") = "",
        py::arg("fixed_region") = "", py::arg("fixed_points") = std::vector<std::int64_t>{},
        py::arg("max_iterations") = 25, py::arg("tolerance") = 1e-5,
        py::arg("spokes_and_rims") = true);

    // Deformation by a cage. See operations/deform_cage.hpp.
    m.def(
        "deform_cage",
        [](py::object pymesh, py::object pycage, py::object pydeformed,
           const std::string& coordinates) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            auto cage_in = core_mesh_in(pycage, /*allow_ragged=*/true);
            auto deformed_in = core_mesh_in(pydeformed, /*allow_ragged=*/true);
            meshioplusplus::CageOptions options;
            options.mCoordinates = meshioplusplus::cage_coordinates_from_name(coordinates);
            auto r = core_nogil([&] {
                return meshioplusplus::deform_cage(cpp_in.mMesh, cage_in.mMesh, deformed_in.mMesh,
                                                   options);
            });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_nodes_moved"] = r.mNumNodesMoved;
            out["max_displacement"] = r.mMaxDisplacement;
            out["num_inverted"] = r.mNumInverted;
            out["num_outside"] = r.mNumOutside;
            return out;
        },
        py::arg("mesh"), py::arg("cage"), py::arg("cage_deformed"),
        py::arg("coordinates") = "mean_value");

    // High-order cell evaluation, change of basis, and critical points (roadmap 15.3).
    m.def(
        "evaluate_cells",
        [](py::object pymesh, std::vector<std::int64_t> cells, std::vector<double> reference_points,
           std::vector<std::string> fields, bool derivatives) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::EvaluateCellsOptions options;
            options.mCells = std::move(cells);
            options.mReferencePoints = std::move(reference_points);
            options.mFields = std::move(fields);
            options.mDerivatives = derivatives;
            auto r =
                core_nogil([&] { return meshioplusplus::evaluate_cells(cpp_in.mMesh, options); });
            py::dict out;
            out["points"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mPoints));
            py::dict vals;
            for (auto& [k, a] : r.mValues)
                vals[py::str(k)] = meshioplusplus_py::numpy_from_ndarray(std::move(a));
            out["values"] = vals;
            py::dict grads;
            for (auto& [k, a] : r.mGradients)
                grads[py::str(k)] = meshioplusplus_py::numpy_from_ndarray(std::move(a));
            out["gradients"] = grads;
            out["num_evaluated"] = r.mNumEvaluated;
            return out;
        },
        py::arg("mesh"), py::arg("cells"), py::arg("reference_points"),
        py::arg("fields") = std::vector<std::string>{}, py::arg("derivatives") = false);

    m.def(
        "change_basis",
        [](py::object pymesh, const std::string& target, bool transform_fields) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::ChangeBasisOptions options;
            options.mTarget = meshioplusplus::basis_target_from_name(target);
            options.mTransformFields = transform_fields;
            auto r =
                core_nogil([&] { return meshioplusplus::change_basis(cpp_in.mMesh, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_converted"] = r.mNumConverted;
            return out;
        },
        py::arg("mesh"), py::arg("target") = "bezier", py::arg("transform_fields") = true);

    m.def(
        "critical_points",
        [](py::object pymesh, const std::string& array, double tolerance,
           std::int64_t max_iterations, double merge_tolerance, std::int64_t seed_subdivisions) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::CriticalPointsOptions options;
            options.mArray = array;
            options.mTolerance = tolerance;
            options.mMaxIterations = max_iterations;
            options.mMergeTolerance = merge_tolerance;
            options.mSeedSubdivisions = seed_subdivisions;
            auto r =
                core_nogil([&] { return meshioplusplus::critical_points(cpp_in.mMesh, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_minima"] = r.mNumMinima;
            out["num_maxima"] = r.mNumMaxima;
            out["num_saddles"] = r.mNumSaddles;
            out["num_degenerate"] = r.mNumDegenerate;
            return out;
        },
        py::arg("mesh"), py::arg("array"), py::arg("tolerance") = 1e-10,
        py::arg("max_iterations") = 30, py::arg("merge_tolerance") = 1e-6,
        py::arg("seed_subdivisions") = 0);

    // --- math on meshes (roadmap 15): see operations/{error_metric,vortex_criteria,
    // vector_field_topology,dec_operators,modal_decomposition,mortar_interface}.hpp.

    m.def(
        "error_metric",
        [](py::object pymesh, const std::string& array, double target_vertices, double norm,
           double hmin, double hmax, double gradation, const std::string& output, bool overwrite) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::ErrorMetricOptions options;
            options.mArrayName = array;
            options.mTargetVertices = target_vertices;
            options.mNorm = norm;
            options.mHmin = hmin;
            options.mHmax = hmax;
            options.mGradation = gradation;
            options.mOutput = output;
            options.mOverwrite = overwrite;
            meshioplusplus::ErrorMetricResult r =
                core_nogil([&] { return meshioplusplus::error_metric(cpp_in.mMesh, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["complexity"] = r.mComplexity;
            out["max_anisotropy"] = r.mMaxAnisotropy;
            out["num_graded"] = r.mNumGraded;
            out["num_unrecovered"] = r.mNumUnrecovered;
            return out;
        },
        py::arg("mesh"), py::arg("array"), py::arg("target_vertices"), py::arg("norm") = 2.0,
        py::arg("hmin") = 0.0, py::arg("hmax") = 0.0, py::arg("gradation") = 0.0,
        py::arg("output") = "metric", py::arg("overwrite") = false);

    m.def(
        "check_curved_jacobian",
        [](py::object pymesh, bool attach, bool tighten, std::int64_t max_parts) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::CheckCurvedJacobianOptions o;
            o.mAttach = attach;
            o.mTighten = tighten;
            o.mMaxParts = max_parts;
            meshioplusplus::CheckCurvedJacobianResult r =
                core_nogil([&] { return meshioplusplus::check_curved_jacobian(cpp_in.mMesh, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_checked"] = r.mNumChecked;
            out["num_valid"] = r.mNumValid;
            out["num_invalid"] = r.mNumInvalid;
            out["num_undecided"] = r.mNumUndecided;
            out["num_skipped"] = r.mNumSkipped;
            out["worst_cell"] = r.mWorstCell;
            out["min_bound"] = r.mMinBound;
            out["min_sampled"] = r.mMinSampled;
            out["min_scaled"] = r.mMinScaled;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("attach") = true, py::arg("tighten") = false,
        py::arg("max_parts") = 4096);

    m.def(
        "untangle_curved",
        [](py::object pymesh, bool fix_boundary, const std::vector<std::uint8_t>& frozen,
           bool move_corners, double target, std::int64_t max_iterations, std::int64_t rings) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::UntangleCurvedOptions o;
            o.mFixBoundary = fix_boundary;
            o.mFrozen = frozen;
            o.mMoveCorners = move_corners;
            o.mTarget = target;
            o.mMaxIterations = max_iterations;
            o.mRings = rings;
            meshioplusplus::UntangleCurvedResult r =
                core_nogil([&] { return meshioplusplus::untangle_curved(cpp_in.mMesh, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_checked"] = r.mNumChecked;
            out["num_skipped"] = r.mNumSkipped;
            out["num_invalid_before"] = r.mNumInvalidBefore;
            out["num_invalid_after"] = r.mNumInvalidAfter;
            out["num_moved"] = r.mNumMoved;
            out["iterations"] = r.mIterations;
            out["min_scaled_before"] = r.mMinScaledBefore;
            out["min_scaled_after"] = r.mMinScaledAfter;
            out["max_displacement"] = r.mMaxDisplacement;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("fix_boundary") = true,
        py::arg("frozen") = std::vector<std::uint8_t>(), py::arg("move_corners") = true,
        py::arg("target") = 0.1, py::arg("max_iterations") = 100, py::arg("rings") = 1);

    m.def(
        "sweep_path",
        [](py::object pymesh, py::object pyrail,
           const std::vector<std::array<double, 3>>& rail_points, bool smooth_rail,
           std::int32_t subdivisions, double scale_start, double scale_end, double twist,
           bool closed, bool cap_ends, const std::array<double, 3>& up, bool in_place,
           bool allow_folded, bool record_layers, std::int64_t max_cells) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::SweepPathOptions o;
            o.mRailPoints = rail_points;
            o.mSmoothRailBspline = smooth_rail;
            o.mSubdivisions = subdivisions;
            o.mScaleStart = scale_start;
            o.mScaleEnd = scale_end;
            o.mTwistDeg = twist;
            o.mClosed = closed;
            o.mCapEnds = cap_ends;
            o.mUp = up;
            o.mInPlace = in_place;
            o.mAllowFolded = allow_folded;
            o.mRecordLayers = record_layers;
            o.mMaxCells = max_cells;
            std::optional<decltype(core_mesh_in(pyrail, true))> rail;
            if (!pyrail.is_none())
                rail.emplace(core_mesh_in(pyrail, /*allow_ragged=*/true));
            meshioplusplus::SweepPathResult r = core_nogil([&] {
                return rail ? meshioplusplus::sweep_path(cpp_in.mMesh, rail->mMesh, o)
                            : meshioplusplus::sweep_path(cpp_in.mMesh, o);
            });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mSweep.mMesh));
            out["num_layers"] = r.mNumLayers;
            out["num_cells"] = r.mSweep.mNumCells;
            out["num_hexahedra"] = r.mSweep.mNumHexahedra;
            out["num_wedges"] = r.mSweep.mNumWedges;
            out["num_quads"] = r.mSweep.mNumQuads;
            out["num_cap_triangles"] = r.mNumCapTriangles;
            out["num_flipped"] = r.mSweep.mNumFlipped;
            out["num_folded"] = r.mNumFolded;
            out["length"] = r.mLength;
            out["holonomy"] = r.mHolonomyDeg;
            out["min_scaled_jacobian"] = r.mSweep.mMinScaledJacobian;
            out["warnings"] = r.mSweep.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("rail"), py::arg("rail_points"), py::arg("smooth_rail") = false,
        py::arg("subdivisions") = 0, py::arg("scale_start") = 1.0, py::arg("scale_end") = 1.0,
        py::arg("twist") = 0.0, py::arg("closed") = false, py::arg("cap_ends") = true,
        py::arg("up") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("in_place") = false,
        py::arg("allow_folded") = false, py::arg("record_layers") = false,
        py::arg("max_cells") = 20000000);

    m.def(
        "loft",
        [](const std::vector<py::object>& pysections, std::int32_t subdivisions_per_span,
           const std::string& interpolation, bool closed, bool cap_ends, bool allow_folded,
           bool record_layers, std::int64_t max_cells) {
            std::vector<decltype(core_mesh_in(std::declval<py::object>(), true))> held;
            held.reserve(pysections.size());
            for (const py::object& r_s : pysections)
                held.push_back(core_mesh_in(r_s, /*allow_ragged=*/true));
            std::vector<const meshioplusplus::Mesh*> sections;
            for (const auto& r_h : held)
                sections.push_back(&r_h.mMesh);
            meshioplusplus::LoftOptions o;
            o.mSubdivisionsPerSpan = subdivisions_per_span;
            o.mInterpolation = meshioplusplus::loft_interpolation_from_name(interpolation);
            o.mClosed = closed;
            o.mCapEnds = cap_ends;
            o.mAllowFolded = allow_folded;
            o.mRecordLayers = record_layers;
            o.mMaxCells = max_cells;
            meshioplusplus::SweepPathResult r =
                core_nogil([&] { return meshioplusplus::loft(sections, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mSweep.mMesh));
            out["num_layers"] = r.mNumLayers;
            out["num_cells"] = r.mSweep.mNumCells;
            out["num_hexahedra"] = r.mSweep.mNumHexahedra;
            out["num_wedges"] = r.mSweep.mNumWedges;
            out["num_quads"] = r.mSweep.mNumQuads;
            out["num_cap_triangles"] = r.mNumCapTriangles;
            out["num_flipped"] = r.mSweep.mNumFlipped;
            out["num_folded"] = r.mNumFolded;
            out["length"] = r.mLength;
            out["min_scaled_jacobian"] = r.mSweep.mMinScaledJacobian;
            out["warnings"] = r.mSweep.mWarnings;
            return out;
        },
        py::arg("sections"), py::arg("subdivisions_per_span") = 4,
        py::arg("interpolation") = "catmull-rom", py::arg("closed") = false,
        py::arg("cap_ends") = true, py::arg("allow_folded") = false,
        py::arg("record_layers") = false, py::arg("max_cells") = 20000000);

    m.def(
        "sweep_hex",
        [](py::object pymesh, const std::string& source, const std::string& target,
           const std::string& wall, bool copy_target, bool untangle, bool record_layers,
           std::int64_t max_cells) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::SweepHexOptions o;
            o.mSourceRegion = source;
            o.mTargetRegion = target;
            o.mWallRegion = wall;
            o.mCopyTarget = copy_target;
            o.mUntangle = untangle;
            o.mRecordLayers = record_layers;
            o.mMaxCells = max_cells;
            meshioplusplus::SweepHexResult r =
                core_nogil([&] { return meshioplusplus::sweep_hex(cpp_in.mMesh, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_layers"] = r.mNumLayers;
            out["num_loops"] = r.mNumLoops;
            out["num_hexahedra"] = r.mNumHexahedra;
            out["num_wedges"] = r.mNumWedges;
            out["num_new_points"] = r.mNumNewPoints;
            out["num_inverted_placed"] = r.mNumInvertedPlaced;
            out["num_inverted"] = r.mNumInverted;
            out["min_scaled_jacobian"] = r.mMinScaledJacobian;
            out["target_copied"] = r.mTargetCopied;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("source") = "source", py::arg("target") = "target",
        py::arg("wall") = "", py::arg("copy_target") = false, py::arg("untangle") = true,
        py::arg("record_layers") = false, py::arg("max_cells") = 20000000);

    m.def(
        "clean_quads",
        [](py::object pymesh, bool doublets, bool flat_corners, bool valence, double feature_angle,
           double flat_corner_angle, double min_quality, std::int32_t max_iterations) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::CleanQuadsOptions o;
            o.mDoublets = doublets;
            o.mFlatCorners = flat_corners;
            o.mValence = valence;
            o.mFeatureAngleDeg = feature_angle;
            o.mFlatCornerDeg = flat_corner_angle;
            o.mMinQuality = min_quality;
            o.mMaxIterations = max_iterations;
            meshioplusplus::CleanQuadsResult r =
                core_nogil([&] { return meshioplusplus::clean_quads(cpp_in.mMesh, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_doublets"] = r.mNumDoublets;
            out["num_flat_corners"] = r.mNumFlatCorners;
            out["num_collapsed"] = r.mNumCollapsed;
            out["num_opened"] = r.mNumOpened;
            out["num_swapped"] = r.mNumSwapped;
            out["num_doublets_left"] = r.mNumDoubletsLeft;
            out["num_irregular_before"] = r.mNumIrregularBefore;
            out["num_irregular_after"] = r.mNumIrregularAfter;
            out["defect_before"] = r.mDefectBefore;
            out["defect_after"] = r.mDefectAfter;
            out["iterations"] = r.mIterations;
            out["min_quality_before"] = r.mMinQualityBefore;
            out["min_quality_after"] = r.mMinQualityAfter;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("doublets") = true, py::arg("flat_corners") = true,
        py::arg("valence") = true, py::arg("feature_angle") = 30.0,
        py::arg("flat_corner_angle") = 165.0, py::arg("min_quality") = 0.2,
        py::arg("max_iterations") = 20);

    m.def(
        "pillow_hex",
        [](py::object pymesh, const std::string& region, double thickness, std::int32_t iterations,
           std::int32_t rings, bool hold_interfaces, bool record_layer) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::PillowHexOptions o;
            o.mRegion = region;
            o.mThickness = thickness;
            o.mIterations = iterations;
            o.mRings = rings;
            o.mHoldInterfaces = hold_interfaces;
            o.mRecordLayer = record_layer;
            meshioplusplus::PillowHexResult r =
                core_nogil([&] { return meshioplusplus::pillow_hex(cpp_in.mMesh, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_pillows"] = r.mNumPillows;
            out["num_new_points"] = r.mNumNewPoints;
            out["num_added"] = r.mNumAdded;
            out["num_multi_face_before"] = r.mNumMultiFaceBefore;
            out["num_multi_face_after"] = r.mNumMultiFaceAfter;
            out["min_scaled_jacobian_before"] = r.mMinScaledJacobianBefore;
            out["min_scaled_jacobian_after"] = r.mMinScaledJacobianAfter;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("region") = "", py::arg("thickness") = 0.3,
        py::arg("iterations") = 3, py::arg("rings") = 4, py::arg("hold_interfaces") = true,
        py::arg("record_layer") = false);

    m.def(
        "vortex_criteria",
        [](py::object pymesh, const std::string& velocity, const std::vector<std::string>& criteria,
           const std::string& method, const std::string& location, double viscosity,
           const std::vector<std::string>& wall_regions, bool wall_facets, bool overwrite) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::VortexCriteriaOptions options;
            options.mVelocityField = velocity;
            options.mCriteria = 0;
            for (const std::string& name : criteria)
                options.mCriteria |= meshioplusplus::vortex_criterion_from_name(name);
            if (criteria.empty())
                options.mCriteria = meshioplusplus::kVortexVolumeCriteria;
            options.mGradientMethod = meshioplusplus::gradient_method_from_name(method);
            options.mLocation = meshioplusplus::data_location_from_name(location);
            options.mDynamicViscosity = viscosity;
            options.mWallRegions = wall_regions;
            options.mWallFacets = wall_facets;
            options.mOverwrite = overwrite;
            meshioplusplus::VortexCriteriaResult r =
                core_nogil([&] { return meshioplusplus::vortex_criteria(cpp_in.mMesh, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_skipped"] = r.mNumSkipped;
            out["num_fallback"] = r.mNumFallback;
            out["num_wall_facets"] = r.mNumWallFacets;
            out["num_wall_skipped"] = r.mNumWallSkipped;
            out["wall_area"] = r.mWallArea;
            out["wall_force"] = py::make_tuple(r.mWallForce[0], r.mWallForce[1], r.mWallForce[2]);
            return out;
        },
        py::arg("mesh"), py::arg("velocity"), py::arg("criteria") = std::vector<std::string>(),
        py::arg("method") = "green-gauss", py::arg("location") = "cell", py::arg("viscosity") = 1.0,
        py::arg("wall_regions") = std::vector<std::string>(), py::arg("wall_facets") = false,
        py::arg("overwrite") = false);

    m.def(
        "vector_field_topology",
        [](py::object pymesh, const std::string& array, double tolerance,
           std::int64_t max_iterations, double merge_tolerance, double center_tolerance,
           double offset, double max_length, std::int64_t max_steps, bool separatrices) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::VectorFieldTopologyOptions options;
            options.mArray = array;
            options.mTolerance = tolerance;
            options.mMaxIterations = static_cast<decltype(options.mMaxIterations)>(max_iterations);
            options.mMergeTolerance = merge_tolerance;
            options.mCenterTolerance = center_tolerance;
            options.mOffset = offset;
            options.mMaxLength = max_length;
            options.mMaxSteps = static_cast<decltype(options.mMaxSteps)>(max_steps);
            options.mTraceSeparatrices = separatrices;
            meshioplusplus::VectorFieldTopologyResult r = core_nogil(
                [&] { return meshioplusplus::vector_field_topology(cpp_in.mMesh, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_attracting_nodes"] = r.mNumAttractingNodes;
            out["num_repelling_nodes"] = r.mNumRepellingNodes;
            out["num_attracting_foci"] = r.mNumAttractingFoci;
            out["num_repelling_foci"] = r.mNumRepellingFoci;
            out["num_saddles"] = r.mNumSaddles;
            out["num_centers"] = r.mNumCenters;
            out["num_degenerate"] = r.mNumDegenerate;
            out["num_separatrices"] = r.mNumSeparatrices;
            out["num_connected"] = r.mNumConnected;
            out["num_skipped"] = r.mNumSkipped;
            return out;
        },
        py::arg("mesh"), py::arg("array"), py::arg("tolerance") = 1e-10,
        py::arg("max_iterations") = 50, py::arg("merge_tolerance") = 1e-06,
        py::arg("center_tolerance") = 0.01, py::arg("offset") = 0.001, py::arg("max_length") = 2.0,
        py::arg("max_steps") = 0, py::arg("separatrices") = true);

    m.def(
        "helmholtz_hodge",
        [](py::object pymesh, const std::string& array, const std::string& location,
           const std::string& star, double tolerance, bool overwrite) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::HelmholtzHodgeOptions options;
            options.mArray = array;
            options.mLocation = meshioplusplus::data_location_from_name(location);
            options.mStar = meshioplusplus::dec_star_from_name(star);
            options.mTolerance = tolerance;
            options.mOverwrite = overwrite;
            meshioplusplus::HelmholtzHodgeResult r =
                core_nogil([&] { return meshioplusplus::helmholtz_hodge(cpp_in.mMesh, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["energy"] = r.mEnergy;
            out["energy_exact"] = r.mEnergyExact;
            out["energy_coexact"] = r.mEnergyCoexact;
            out["energy_harmonic"] = r.mEnergyHarmonic;
            out["num_edges"] = r.mNumEdges;
            out["num_clamped"] = r.mNumClamped;
            return out;
        },
        py::arg("mesh"), py::arg("array"), py::arg("location") = "point", py::arg("star") = "cotan",
        py::arg("tolerance") = 1e-13, py::arg("overwrite") = false);

    m.def(
        "sequence_pod",
        [](const std::vector<double>& times, py::function read, const std::string& field,
           const std::string& location, std::int64_t num_modes, const std::string& method,
           std::int64_t oversampling, std::int64_t power_iterations, std::int64_t seed,
           std::int64_t max_snapshots, bool subtract_mean, bool mass_weighted) {
            meshioplusplus::SequencePodOptions options;
            options.mField = field;
            options.mLocation = meshioplusplus::data_location_from_name(location);
            options.mNumModes = static_cast<decltype(options.mNumModes)>(num_modes);
            options.mMethod = meshioplusplus::pod_method_from_name(method);
            options.mOversampling = static_cast<decltype(options.mOversampling)>(oversampling);
            options.mPowerIterations =
                static_cast<decltype(options.mPowerIterations)>(power_iterations);
            options.mSeed = static_cast<decltype(options.mSeed)>(seed);
            options.mMaxSnapshots = static_cast<decltype(options.mMaxSnapshots)>(max_snapshots);
            options.mSubtractMean = subtract_mean;
            options.mMassWeighted = mass_weighted;
            const meshioplusplus::SnapshotSource source = core_snapshots(times, std::move(read));
            meshioplusplus::SequencePodResult r =
                core_nogil([&] { return meshioplusplus::sequence_pod(source, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_steps"] = r.mNumSteps;
            out["num_modes"] = r.mNumModes;
            out["num_reads"] = r.mNumReads;
            out["total_energy"] = r.mTotalEnergy;
            out["captured_energy"] = r.mCapturedEnergy;
            out["method"] = meshioplusplus::pod_method_name(r.mMethod);
            return out;
        },
        py::arg("times"), py::arg("read"), py::arg("field"), py::arg("location") = "point",
        py::arg("num_modes") = 10, py::arg("method") = "auto", py::arg("oversampling") = 10,
        py::arg("power_iterations") = 1, py::arg("seed") = 0, py::arg("max_snapshots") = 64,
        py::arg("subtract_mean") = true, py::arg("mass_weighted") = true);

    m.def(
        "sequence_dmd",
        [](const std::vector<double>& times, py::function read, const std::string& field,
           const std::string& location, std::int64_t rank, double tolerance, std::int64_t delays,
           double sparsity, double time_step, const std::string& method, std::int64_t oversampling,
           std::int64_t power_iterations, std::int64_t seed, std::int64_t max_snapshots,
           std::int64_t max_directions, bool subtract_mean, bool mass_weighted) {
            meshioplusplus::SequenceDmdOptions options;
            options.mField = field;
            options.mLocation = meshioplusplus::data_location_from_name(location);
            options.mRank = static_cast<decltype(options.mRank)>(rank);
            options.mTolerance = tolerance;
            options.mDelays = static_cast<decltype(options.mDelays)>(delays);
            options.mSparsity = sparsity;
            options.mTimeStep = time_step;
            options.mMethod = meshioplusplus::pod_method_from_name(method);
            options.mOversampling = static_cast<decltype(options.mOversampling)>(oversampling);
            options.mPowerIterations =
                static_cast<decltype(options.mPowerIterations)>(power_iterations);
            options.mSeed = static_cast<decltype(options.mSeed)>(seed);
            options.mMaxSnapshots = static_cast<decltype(options.mMaxSnapshots)>(max_snapshots);
            options.mMaxDirections = static_cast<decltype(options.mMaxDirections)>(max_directions);
            options.mSubtractMean = subtract_mean;
            options.mMassWeighted = mass_weighted;
            const meshioplusplus::SnapshotSource source = core_snapshots(times, std::move(read));
            meshioplusplus::SequenceDmdResult r =
                core_nogil([&] { return meshioplusplus::sequence_dmd(source, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_steps"] = r.mNumSteps;
            out["rank"] = r.mRank;
            out["num_modes"] = r.mNumModes;
            out["num_reads"] = r.mNumReads;
            out["time_step"] = r.mTimeStep;
            out["residual"] = r.mResidual;
            return out;
        },
        py::arg("times"), py::arg("read"), py::arg("field"), py::arg("location") = "point",
        py::arg("rank") = 0, py::arg("tolerance") = 1e-10, py::arg("delays") = 1,
        py::arg("sparsity") = 0.0, py::arg("time_step") = 0.0, py::arg("method") = "auto",
        py::arg("oversampling") = 10, py::arg("power_iterations") = 1, py::arg("seed") = 0,
        py::arg("max_snapshots") = 64, py::arg("max_directions") = 64,
        py::arg("subtract_mean") = false, py::arg("mass_weighted") = true);

    m.def(
        "mortar_interface",
        [](py::object pyslave, py::object pymaster, const std::string& slave_region,
           const std::string& master_region, const std::string& basis, double max_gap,
           double normal_angle, std::int64_t order, bool return_quadrature) {
            auto slave = core_mesh_in(pyslave, /*allow_ragged=*/true);
            auto master = core_mesh_in(pymaster, /*allow_ragged=*/true);
            meshioplusplus::MortarInterfaceOptions options;
            options.mSlaveRegion = slave_region;
            options.mMasterRegion = master_region;
            options.mBasis = meshioplusplus::mortar_basis_from_name(basis);
            options.mMaxGap = max_gap;
            options.mNormalAngle = normal_angle;
            options.mOrder = static_cast<decltype(options.mOrder)>(order);
            options.mReturnQuadrature = return_quadrature;
            meshioplusplus::MortarInterfaceResult r = core_nogil([&] {
                return meshioplusplus::mortar_interface(slave.mMesh, master.mMesh, options);
            });
            py::dict out;
            out["d"] = core_operator_to_py(r.mD);
            out["m"] = core_operator_to_py(r.mM);
            out["p"] = core_operator_to_py(r.mP);
            out["quadrature"] = return_quadrature
                                    ? meshioplusplus_py::mesh_to_py(std::move(r.mQuadrature))
                                    : py::none();
            out["num_slave_facets"] = r.mNumSlaveFacets;
            out["num_master_facets"] = r.mNumMasterFacets;
            out["num_pairs"] = r.mNumPairs;
            out["num_quadrature"] = r.mNumQuadrature;
            out["num_partial"] = r.mNumPartial;
            out["num_uncovered"] = r.mNumUncovered;
            out["num_lumped"] = r.mNumLumped;
            out["slave_area"] = r.mSlaveArea;
            out["master_area"] = r.mMasterArea;
            out["overlap_area"] = r.mOverlapArea;
            out["gap"] = r.mGap;
            out["max_gap"] = r.mMaxGap;
            return out;
        },
        py::arg("slave"), py::arg("master"), py::arg("slave_region") = "",
        py::arg("master_region") = "", py::arg("basis") = "dual", py::arg("max_gap") = 0.0,
        py::arg("normal_angle") = 45.0, py::arg("order") = 0, py::arg("return_quadrature") = false);

    m.def(
        "dec_operators",
        [](py::object pymesh, const std::string& star, bool positive) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::DecOperatorsOptions options;
            options.mStar = meshioplusplus::dec_star_from_name(star);
            options.mPositive = positive;
            const meshioplusplus::DecOperatorsResult r =
                core_nogil([&] { return meshioplusplus::dec_operators(cpp_in.mMesh, options); });
            const auto rows = [](const std::vector<std::int64_t>& rIds, py::ssize_t Width) {
                const std::array<py::ssize_t, 2> shape = {
                    static_cast<py::ssize_t>(rIds.size()) / Width, Width};
                return py::array_t<std::int64_t>(shape, rIds.data());
            };
            const auto column = [](const std::vector<double>& rValues) {
                return py::array_t<double>(rValues.size(), rValues.data());
            };
            py::dict out;
            out["dim"] = r.mDim;
            out["edges"] = rows(r.mEdges, 2);
            out["faces"] = rows(r.mFaces, 3);
            out["d0"] = core_operator_to_py(r.mD0);
            out["d1"] = core_operator_to_py(r.mD1);
            out["d2"] = core_operator_to_py(r.mD2);
            out["star0"] = column(r.mStar0);
            out["star1"] = column(r.mStar1);
            out["star2"] = column(r.mStar2);
            out["star3"] = column(r.mStar3);
            out["num_clamped"] = r.mNumClamped;
            out["num_degenerate"] = r.mNumDegenerate;
            return out;
        },
        py::arg("mesh"), py::arg("star") = "cotan", py::arg("positive") = false);
    // --- end of math on meshes ---

    // A UV atlas of a triangle surface. {mesh, counters}. See
    // operations/parameterize.hpp.
    m.def(
        "parameterize",
        [](py::object pymesh, double padding, std::int64_t max_depth, double max_stretch,
           const std::string& method, std::int64_t slim_iterations,
           const std::string& pack_method) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::ParameterizeOptions options;
            options.mPadding = padding;
            options.mMaxDepth = max_depth;
            options.mMaxStretch = max_stretch;
            options.mMethod = meshioplusplus::parameterize_method_from_name(method);
            options.mSlimIterations = slim_iterations;
            options.mPackMethod = meshioplusplus::pack_method_from_name(pack_method);
            meshioplusplus::ParameterizeResult r =
                core_nogil([&] { return meshioplusplus::parameterize(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_charts"] = r.mNumCharts;
            out["num_flipped"] = r.mNumFlipped;
            out["stretch"] = r.mStretch;
            out["packing_efficiency"] = r.mPackingEfficiency;
            out["num_seam_points"] = r.mNumSeamPoints;
            out["distortion"] = r.mDistortion;
            return out;
        },
        py::arg("mesh"), py::arg("padding") = 0.02, py::arg("max_depth") = 8,
        py::arg("max_stretch") = 2.0, py::arg("method") = "lscm", py::arg("slim_iterations") = 20,
        py::arg("pack_method") = "shelf");

    m.def(
        "bake_texture",
        [](py::object pymesh, const std::string& array, std::int64_t width, std::int64_t height,
           const std::string& cmap, std::optional<double> vmin, std::optional<double> vmax,
           std::int64_t component) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::BakeTextureOptions options;
            options.mArray = array;
            options.mWidth = width;
            options.mHeight = height;
            options.mCmap = cmap;
            options.mVMin = vmin;
            options.mVMax = vmax;
            options.mComponent = component;
            meshioplusplus::BakeTextureResult r =
                core_nogil([&] { return meshioplusplus::bake_texture(cpp, options); });
            py::dict out;
            out["image"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mImage));
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["vmin"] = r.mVMin;
            out["vmax"] = r.mVMax;
            out["covered_pixels"] = r.mCoveredPixels;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("array"), py::arg("width") = 512, py::arg("height") = 512,
        py::arg("cmap") = "viridis", py::arg("vmin") = py::none(), py::arg("vmax") = py::none(),
        py::arg("component") = -1);

    m.def(
        "hessian",
        [](py::object pymesh, const std::string& array, const std::string& method,
           const std::string& location, const std::string& output, bool overwrite) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::HessianOptions options;
            options.mArrayName = array;
            options.mMethod = meshioplusplus::gradient_method_from_name(method);
            options.mLocation = meshioplusplus::data_location_from_name(location);
            options.mOutputName = output;
            options.mOverwrite = overwrite;
            meshioplusplus::HessianResult r =
                core_nogil([&] { return meshioplusplus::hessian(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_skipped"] = r.mNumSkipped;
            out["num_fallback"] = r.mNumFallback;
            return out;
        },
        py::arg("mesh"), py::arg("array"), py::arg("method") = "green-gauss",
        py::arg("location") = "cell", py::arg("output") = "", py::arg("overwrite") = false);

    // A size field from a per-cell error indicator (roadmap 6.10.2): the
    // Zienkiewicz-Zhu (1987) adaptive procedure. See operations/error_size.hpp.
    m.def(
        "error_size",
        [](py::object pymesh, const std::string& error_array, double target_error, double order,
           double min_size, double max_size, const std::string& output, bool overwrite) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::ErrorSizeOptions options;
            options.mErrorArray = error_array;
            options.mTargetError = target_error;
            options.mOrder = order;
            options.mMinSize = min_size;
            options.mMaxSize = max_size;
            options.mOutputName = output;
            options.mOverwrite = overwrite;
            meshioplusplus::ErrorSizeResult r =
                core_nogil([&] { return meshioplusplus::error_size(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_cells"] = r.mNumCells;
            out["num_skipped"] = r.mNumSkipped;
            out["num_clamped"] = r.mNumClamped;
            out["min_size"] = r.mMinSize;
            out["max_size"] = r.mMaxSize;
            return out;
        },
        py::arg("mesh"), py::arg("error_array") = "error:zz", py::arg("target_error") = 0.0,
        py::arg("order") = 1.0, py::arg("min_size") = 0.0, py::arg("max_size") = 0.0,
        py::arg("output") = "size", py::arg("overwrite") = false);

    // The Zienkiewicz-Zhu recovery-based error estimator plus marking, built
    // entirely as a composition of `gradient` + the two `data_average`
    // directions. See operations/error.hpp for the indicator/marking contract.
    m.def(
        "estimate_error",
        [](py::object pymesh, const std::string& array, const std::string& method,
           const std::string& marking, double marking_value, const std::string& output,
           const std::string& marked_name, bool overwrite) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::ErrorOptions options;
            options.mArrayName = array;
            options.mMethod = meshioplusplus::error_method_from_name(method);
            options.mMarking = meshioplusplus::error_marking_from_name(marking);
            options.mMarkingValue = marking_value;
            options.mOutputName = output;
            options.mMarkedName = marked_name;
            options.mOverwrite = overwrite;
            meshioplusplus::ErrorResult r =
                core_nogil([&] { return meshioplusplus::estimate_error(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["global_error"] = r.mGlobalError;
            out["num_skipped"] = r.mNumSkipped;
            out["num_marked"] = r.mNumMarked;
            return out;
        },
        py::arg("mesh"), py::arg("array"), py::arg("method") = "zz", py::arg("marking") = "none",
        py::arg("marking_value") = 0.0, py::arg("output") = "", py::arg("marked_name") = "",
        py::arg("overwrite") = false);

    // Isotropic / feature-preserving surface remeshing by approximated
    // centroidal Voronoi diagram clustering. Output is a brand-new,
    // unrelated mesh (no point/cell maps, unlike decimate_volume) with
    // point_data/cell_data/regions dropped, so the dict carries only the
    // mesh plus the run's scalar counters. See operations/remesh.hpp.
    m.def(
        "remesh",
        [](py::object pymesh, std::int64_t num_clusters, int subdivide, double subsample_ratio,
           int max_subdivide, int max_iterations, int max_repair_passes, const std::string& metric,
           double gradation, bool preserve_boundary, double max_anisotropy) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::RemeshOptions options;
            options.mNumClusters = num_clusters;
            options.mSubdivide = subdivide;
            options.mSubsampleRatio = subsample_ratio;
            options.mMaxSubdivide = max_subdivide;
            options.mMaxIterations = max_iterations;
            options.mMaxRepairPasses = max_repair_passes;
            options.mMetric = meshioplusplus::remesh_metric_from_name(metric);
            options.mGradation = gradation;
            options.mPreserveBoundary = preserve_boundary;
            options.mMaxAnisotropy = max_anisotropy;
            meshioplusplus::RemeshResult r =
                core_nogil([&] { return meshioplusplus::remesh(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_clusters"] = r.mNumClusters;
            out["num_iterations"] = r.mNumIterations;
            out["subdivide_applied"] = r.mSubdivideApplied;
            out["num_isolated_clusters"] = r.mNumIsolatedClusters;
            out["num_non_manifold_vertices"] = r.mNumNonManifoldVertices;
            return out;
        },
        py::arg("mesh"), py::arg("num_clusters"), py::arg("subdivide") = -1,
        py::arg("subsample_ratio") = 10.0, py::arg("max_subdivide") = 4,
        py::arg("max_iterations") = 100, py::arg("max_repair_passes") = 10,
        py::arg("metric") = "isotropic", py::arg("gradation") = 0.0,
        py::arg("preserve_boundary") = true,
        py::arg("max_anisotropy") = meshioplusplus::kRemeshDefaultMaxAnisotropy);

    // The settings.json pipeline (read -> operation chain -> write), run
    // entirely in C++ against file paths. Bound for parity tests and for
    // symmetry with the flat bindings -- the public Python `run_pipeline`
    // (`_pipeline.py`) dispatches over the Python API instead, which is what
    // gives it the per-format Python fallbacks. Both return the same report
    // shape {steps: [{op, ...counters}], warnings: [...]}, PascalCase counter
    // keys. See operations/pipeline.hpp and doc/pipeline.md.
    {
        auto report_to_py = [](const meshioplusplus::PipelineReport& r) {
            py::list steps;
            for (const auto& entry : r.mSteps) {
                py::dict step;
                step["op"] = entry.mOp;
                for (const auto& counter : entry.mCounters)
                    step[py::str(counter.first)] = counter.second;
                steps.append(step);
            }
            py::list warnings;
            for (const auto& warning : r.mWarnings)
                warnings.append(warning);
            py::dict out;
            out["steps"] = steps;
            out["warnings"] = warnings;
            return out;
        };
        m.def(
            "run_pipeline_file",
            [report_to_py](const std::string& path) {
                return report_to_py(
                    core_nogil([&] { return meshioplusplus::run_pipeline_file(path); }));
            },
            py::arg("path"));
        m.def(
            "run_pipeline_json",
            [report_to_py](const std::string& text) {
                return report_to_py(
                    core_nogil([&] { return meshioplusplus::run_pipeline_json(text); }));
            },
            py::arg("text"));
        // The step vocabulary (op -> parameter keys), for pinning the pure
        // Python runner's transcribed table (the refine_mask_table precedent).
        m.def("pipeline_op_table", []() {
            py::dict out;
            for (const auto& entry : meshioplusplus::pipeline_op_table()) {
                py::list keys;
                for (const auto& key : entry.second)
                    keys.append(key);
                out[py::str(entry.first)] = keys;
            }
            return out;
        });
        m.def("pipeline_v2_op_table", []() {
            py::dict out;
            for (const auto& entry : meshioplusplus::pipeline_v2_op_table())
                out[py::str(entry.first)] = py::cast(entry.second);
            return out;
        });

        // The sequence document (a whole transient run: glob/list input, the
        // chain applied per step, fan-out/fan-in output). Same relationship to
        // the public Python `run_sequence_pipeline` as above.
        m.def(
            "run_sequence_file",
            [report_to_py](const std::string& path) {
                return report_to_py(
                    core_nogil([&] { return meshioplusplus::run_sequence_file(path); }));
            },
            py::arg("path"));
        m.def(
            "run_sequence_json",
            [report_to_py](const std::string& text) {
                return report_to_py(
                    core_nogil([&] { return meshioplusplus::run_sequence_json(text); }));
            },
            py::arg("text"));
    }
}

}  // namespace meshioplusplus_py
