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

// The `_core` bindings of the operations on cells and blocks, slicing and measuring.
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
#include "meshioplusplus/detail/cell_subdivision.hpp"
#include "meshioplusplus/detail/refine_templates.hpp"
#include "meshioplusplus/operations/agglomerate.hpp"
#include "meshioplusplus/operations/clean.hpp"
#include "meshioplusplus/operations/conservative_interpolate.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/operations/blend.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/operations/tet_poly.hpp"
#include "meshioplusplus/operations/crop.hpp"
#include "meshioplusplus/operations/subdivide_surface.hpp"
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
#include "meshioplusplus/operations/decimate.hpp"
#include "meshioplusplus/operations/decimate_volume.hpp"
#include "meshioplusplus/operations/interpolate.hpp"
#include "meshioplusplus/operations/merge.hpp"
#include "meshioplusplus/operations/merge_partitions.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "meshioplusplus/operations/refine.hpp"
#include "meshioplusplus/operations/reorder.hpp"
#include "meshioplusplus/operations/isosurface.hpp"
#include "meshioplusplus/operations/slice.hpp"
#include "meshioplusplus/operations/smooth.hpp"
#include "meshioplusplus/operations/split.hpp"
#include "meshioplusplus/operations/subdivide.hpp"
#include "meshioplusplus/operations/transform.hpp"
#include "meshioplusplus/operations/undo_green.hpp"
#include "_core_internal.hpp"

namespace meshioplusplus_py {

void bind_core_ops_topology(py::module_& m) {
    // Mesh renumbering (RCM / Morton / Hilbert). Returns a dict with the
    // permuted mesh and the applied node/cell permutations (old->new).
    m.def(
        "reorder",
        [](py::object pymesh, const std::string& method) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::ReorderResult res = core_nogil([&] {
                return meshioplusplus::reorder(cpp,
                                               meshioplusplus::reorder_method_from_name(method));
            });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(res.mMesh));
            out["node_permutation"] =
                meshioplusplus_py::numpy_from_ndarray(std::move(res.mNodePermutation));
            py::list cell_perms;
            for (meshioplusplus::NDArray& a : res.mCellPermutations)
                cell_perms.append(meshioplusplus_py::numpy_from_ndarray(std::move(a)));
            out["cell_permutations"] = cell_perms;
            return out;
        },
        py::arg("mesh"), py::arg("method") = "rcm");

    // Connectivity bandwidth (max |i - j| over node pairs sharing a cell).
    m.def(
        "compute_bandwidth",
        [](py::object pymesh) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            return core_nogil([&] { return meshioplusplus::compute_bandwidth(cpp); });
        },
        py::arg("mesh"));

    // Mesh merge/weld. Takes a sequence of meshes and returns a dict with the
    // combined mesh and the per-input point/cell index maps (so the Python shim
    // can remap the shim-only point_sets/cell_sets). See operations/merge.hpp.
    m.def(
        "merge",
        [](py::sequence pymeshes, bool weld, double atol, bool source_tag,
           const std::string& data_policy, bool drop_duplicate_cells) {
            // Convert every input, keeping its numpy buffers alive for the call.
            std::vector<meshioplusplus_py::PyMeshRefs> refs(py::len(pymeshes));
            std::vector<meshioplusplus::Mesh> owned;
            owned.reserve(py::len(pymeshes));
            std::size_t idx = 0;
            for (py::handle h : pymeshes) {
                owned.push_back(meshioplusplus_py::py_to_mesh(
                    py::reinterpret_borrow<py::object>(h), refs[idx],
                    /*lenient_field_data=*/false, /*allow_ragged=*/true));
                ++idx;
            }
            std::vector<const meshioplusplus::Mesh*> ptrs;
            ptrs.reserve(owned.size());
            for (const meshioplusplus::Mesh& mm : owned)
                ptrs.push_back(&mm);

            meshioplusplus::MergeOptions opts;
            opts.weld = weld;
            opts.atol = atol;
            opts.source_tag = source_tag;
            opts.drop_duplicate_cells = drop_duplicate_cells;
            opts.data_policy = (data_policy == "fill")
                                   ? meshioplusplus::MergeDataPolicy::Fill
                                   : meshioplusplus::MergeDataPolicy::Intersection;
            meshioplusplus::MergeResult r =
                core_nogil([&] { return meshioplusplus::merge(ptrs, opts); });

            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            py::list point_maps, cell_maps;
            for (meshioplusplus::NDArray& a : r.mPointMaps)
                point_maps.append(meshioplusplus_py::numpy_from_ndarray(std::move(a)));
            for (meshioplusplus::NDArray& a : r.mCellMaps)
                cell_maps.append(meshioplusplus_py::numpy_from_ndarray(std::move(a)));
            out["point_maps"] = point_maps;
            out["cell_maps"] = cell_maps;
            return out;
        },
        py::arg("meshes"), py::arg("weld") = false, py::arg("atol") = 1e-8,
        py::arg("source_tag") = true, py::arg("data_policy") = "intersection",
        py::arg("drop_duplicate_cells") = false);

    // The pieces of a decomposition merged back by global id, halo dropped
    // (roadmap 10.4). See operations/merge_partitions.hpp.
    m.def(
        "merge_partitions",
        [](py::sequence pypieces, bool drop_ghosts) {
            std::vector<meshioplusplus_py::PyMeshRefs> refs(py::len(pypieces));
            std::vector<meshioplusplus::Mesh> owned;
            owned.reserve(py::len(pypieces));
            std::size_t idx = 0;
            for (py::handle h : pypieces) {
                owned.push_back(meshioplusplus_py::py_to_mesh(
                    py::reinterpret_borrow<py::object>(h), refs[idx],
                    /*lenient_field_data=*/false, /*allow_ragged=*/true));
                ++idx;
            }
            std::vector<const meshioplusplus::Mesh*> ptrs;
            ptrs.reserve(owned.size());
            for (const meshioplusplus::Mesh& mm : owned)
                ptrs.push_back(&mm);
            meshioplusplus::MergePartitionsOptions opts;
            opts.mDropGhosts = drop_ghosts;
            meshioplusplus::MergePartitionsResult r =
                core_nogil([&] { return meshioplusplus::merge_partitions(ptrs, opts); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_pieces"] = r.mNumPieces;
            out["num_ghost_cells"] = r.mNumGhostCells;
            return out;
        },
        py::arg("pieces"), py::arg("drop_ghosts") = true);

    // Affine transform of point coordinates. Takes a row-major 4x4 matrix (16
    // doubles) and returns the transformed mesh. See operations/transform.hpp.
    m.def(
        "transform",
        [](py::object pymesh, const std::vector<double>& matrix, bool rotate_vector_data) {
            if (matrix.size() != 16)
                throw std::invalid_argument("transform: matrix must have 16 elements (4x4)");
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::AffineTransform xf =
                meshioplusplus::transform_from_matrix(matrix.data());
            meshioplusplus::Mesh out =
                core_nogil([&] { return meshioplusplus::transform(cpp, xf, rotate_vector_data); });
            return meshioplusplus_py::mesh_to_py(std::move(out));
        },
        py::arg("mesh"), py::arg("matrix"), py::arg("rotate_vector_data") = false);

    // Mesh cleanup (weld / prune / de-dup). Returns a dict with the cleaned mesh,
    // the point/cell index maps, and the removal counts. See operations/clean.hpp.
    m.def(
        "clean",
        [](py::object pymesh, bool weld, double atol, bool remove_orphans, bool drop_degenerate,
           bool drop_duplicate_cells, double rtol, double degenerate_area,
           const std::string& point_data_merge) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::CleanOptions opts;
            opts.weld = weld;
            opts.atol = atol;
            opts.remove_orphans = remove_orphans;
            opts.drop_degenerate = drop_degenerate;
            opts.drop_duplicate_cells = drop_duplicate_cells;
            opts.rtol = rtol;
            opts.degenerate_area = degenerate_area;
            opts.point_data_merge = point_data_merge;
            meshioplusplus::CleanResult r =
                core_nogil([&] { return meshioplusplus::clean(cpp, opts); });
            py::dict out = core_mesh_maps_dict(r);
            out["points_welded"] = r.mPointsWelded;
            out["points_removed_orphan"] = r.mPointsRemovedOrphan;
            out["cells_dropped_degenerate"] = r.mCellsDroppedDegenerate;
            out["cells_dropped_duplicate"] = r.mCellsDroppedDuplicate;
            return out;
        },
        py::arg("mesh"), py::arg("weld") = false, py::arg("atol") = 1e-8,
        py::arg("remove_orphans") = true, py::arg("drop_degenerate") = true,
        py::arg("drop_duplicate_cells") = true, py::arg("rtol") = 0.0,
        py::arg("degenerate_area") = -1.0, py::arg("point_data_merge") = "first");

    // Crop by bounding box / half-space. Return a dict with the pruned mesh and
    // the point/cell index maps. See operations/crop.hpp.
    auto crop_result_to_dict = [](meshioplusplus::CropResult&& r) {
        return core_mesh_maps_dict(r);
    };
    m.def(
        "crop_bbox",
        [crop_result_to_dict](py::object pymesh, const std::vector<double>& lo,
                              const std::vector<double>& hi, const std::string& mode,
                              bool record_ids) {
            if (lo.size() != 3 || hi.size() != 3)
                throw std::invalid_argument("crop_bbox: lo/hi must have 3 elements");
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::CropMode m =
                (mode == "any") ? meshioplusplus::CropMode::Any : meshioplusplus::CropMode::All;
            return crop_result_to_dict(core_nogil([&] {
                return meshioplusplus::crop_bbox(cpp, lo.data(), hi.data(), m, record_ids);
            }));
        },
        py::arg("mesh"), py::arg("lo"), py::arg("hi"), py::arg("mode") = "all",
        py::arg("record_ids") = false);
    m.def(
        "crop_plane",
        [crop_result_to_dict](py::object pymesh, const std::vector<double>& point,
                              const std::vector<double>& normal, const std::string& mode,
                              bool record_ids) {
            if (point.size() != 3 || normal.size() != 3)
                throw std::invalid_argument("crop_plane: point/normal must have 3 elements");
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::CropMode m =
                (mode == "any") ? meshioplusplus::CropMode::Any : meshioplusplus::CropMode::All;
            return crop_result_to_dict(core_nogil([&] {
                return meshioplusplus::crop_halfspace(cpp, point.data(), normal.data(), m,
                                                      record_ids);
            }));
        },
        py::arg("mesh"), py::arg("point"), py::arg("normal"), py::arg("mode") = "all",
        py::arg("record_ids") = false);

    // The predicate crop: keep cells whose scalar cell_data satisfies a
    // comparison. No `mode` -- a cell_data value is already one per cell, so
    // there is nothing for CropMode's all/any to reduce. See operations/crop.hpp.
    m.def(
        "crop_predicate",
        [crop_result_to_dict](py::object pymesh, const std::string& array,
                              const std::string& compare, double value, bool record_ids) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            return crop_result_to_dict(core_nogil([&] {
                return meshioplusplus::crop_predicate(
                    cpp, array, meshioplusplus::refine_compare_from_name(compare), value,
                    record_ids);
            }));
        },
        py::arg("mesh"), py::arg("array"), py::arg("compare") = "<", py::arg("value") = 0.0,
        py::arg("record_ids") = false);

    // Split into pieces (by type / component / integer cell_data tag). Returns a
    // list of dicts {key, mesh, point_map, cell_maps}. See operations/split.hpp.
    m.def(
        "split",
        [](py::object pymesh, const std::string& by, const std::string& tag_name) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::SplitResult r = core_nogil([&] {
                return meshioplusplus::split(cpp, meshioplusplus::split_by_from_name(by), tag_name);
            });
            py::list pieces;
            for (meshioplusplus::SplitPiece& p : r.mPieces) {
                py::dict d;
                d["key"] = p.mKey;
                d["mesh"] = meshioplusplus_py::mesh_to_py(std::move(p.mMesh));
                d["point_map"] = meshioplusplus_py::numpy_from_ndarray(std::move(p.mPointMap));
                py::list cell_maps;
                for (meshioplusplus::NDArray& a : p.mCellMaps)
                    cell_maps.append(meshioplusplus_py::numpy_from_ndarray(std::move(a)));
                d["cell_maps"] = cell_maps;
                pieces.append(d);
            }
            return pieces;
        },
        py::arg("mesh"), py::arg("by"), py::arg("tag_name") = "");

    // Convert the element representation (linearize / simplexify / elevate).
    // Returns a dict {mesh, point_map, cell_maps}. See operations/convert_cells.hpp.
    m.def(
        "convert_cells",
        [](py::object pymesh, const std::string& mode, bool record_parent_ids, int order,
           bool full) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::ConvertCellsOptions options;
            options.mMode = meshioplusplus::convert_cells_mode_from_name(mode);
            options.mRecordParentIds = record_parent_ids;
            options.mOrder = order;
            options.mFull = full;
            meshioplusplus::ConvertCellsResult r =
                core_nogil([&] { return meshioplusplus::convert_cells(cpp, options); });
            return core_mesh_maps_dict(r);
        },
        py::arg("mesh"), py::arg("mode") = "linearize", py::arg("record_parent_ids") = false,
        py::arg("order") = 2, py::arg("full") = false);

    m.def(
        "subdivide_surface",
        [](py::object pymesh, const std::string& scheme, int levels, double crease_angle,
           bool preserve_boundary, bool interpolate_point_data, bool record_parent_ids) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::SubdivideSurfaceOptions opts;
            opts.mScheme = meshioplusplus::subdivision_scheme_from_name(scheme);
            opts.mLevels = levels;
            opts.mCreaseAngle = crease_angle;
            opts.mPreserveBoundary = preserve_boundary;
            opts.mInterpolatePointData = interpolate_point_data;
            opts.mRecordParentIds = record_parent_ids;
            meshioplusplus::SubdivideSurfaceResult r =
                core_nogil([&] { return meshioplusplus::subdivide_surface(cpp, opts); });
            py::dict rep;
            rep["num_crease_edges"] = r.mNumCreaseEdges;
            rep["num_boundary_edges"] = r.mNumBoundaryEdges;
            rep["warnings"] = r.mWarnings;
            return py::make_tuple(meshioplusplus_py::mesh_to_py(std::move(r.mMesh)), rep);
        },
        py::arg("mesh"), py::arg("scheme") = "loop", py::arg("levels") = 1,
        py::arg("crease_angle") = 60.0, py::arg("preserve_boundary") = true,
        py::arg("interpolate_point_data") = true, py::arg("record_parent_ids") = false);

    // Polyhedral coarsening: merge groups of cells into single larger
    // polyhedral cells. Returns a dict {mesh, cell_map} -- a single FLAT
    // array (unlike subdivide's per-block cell_maps), since an output cell's
    // index is a function of which group it joined, not which input block it
    // came from. See operations/agglomerate.hpp.
    m.def(
        "agglomerate",
        [](py::object pymesh, std::size_t target_group_size, bool merge_coplanar_faces,
           double coplanar_angle, double min_sphericity) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::AgglomerateOptions options;
            options.mTargetGroupSize = target_group_size;
            options.mMergeCoplanarFaces = merge_coplanar_faces;
            options.mCoplanarAngleDeg = coplanar_angle;
            options.mMinSphericity = min_sphericity;
            meshioplusplus::AgglomerateResult r =
                core_nogil([&] { return meshioplusplus::agglomerate(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["cell_map"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mCellMap));
            out["num_faces_merged"] = r.mNumFacesMerged;
            out["num_rejected"] = r.mNumRejected;
            return out;
        },
        py::arg("mesh"), py::arg("target_group_size") = 8, py::arg("merge_coplanar_faces") = false,
        py::arg("coplanar_angle") = 1.0, py::arg("min_sphericity") = 0.0);

    // Tetrahedral -> polyhedral: the median or the clipped Voronoi dual, one
    // polyhedron per vertex. Returns a dict {mesh, vertex_map, num_new_points,
    // num_boundary_faces, num_split_vertices, num_parts, num_non_convex,
    // num_collapsed_edges, max_tilt_deg}. See operations/tet_poly.hpp.
    m.def(
        "tet_to_poly",
        [](py::object pymesh, double feature_angle, bool point_data_to_cell_data,
           bool record_vertex_ids, const std::string& rDual, double collapse_edges) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::TetToPolyOptions options;
            options.mFeatureAngleDeg = feature_angle;
            options.mPointDataToCellData = point_data_to_cell_data;
            options.mRecordVertexIds = record_vertex_ids;
            options.mDual = meshioplusplus::tet_to_poly_dual_from_name(rDual);
            options.mCollapseEdges = collapse_edges;
            meshioplusplus::TetToPolyResult r =
                core_nogil([&] { return meshioplusplus::tet_to_poly(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["vertex_map"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mVertexMap));
            out["num_new_points"] = r.mNumNewPoints;
            out["num_boundary_faces"] = r.mNumBoundaryFaces;
            out["num_split_vertices"] = r.mNumSplitVertices;
            out["num_parts"] = r.mNumParts;
            out["num_non_convex"] = r.mNumNonConvex;
            out["num_collapsed_edges"] = r.mNumCollapsedEdges;
            out["max_tilt_deg"] = r.mMaxTiltDeg;
            return out;
        },
        py::arg("mesh"), py::arg("feature_angle") = 1.0, py::arg("point_data_to_cell_data") = false,
        py::arg("record_vertex_ids") = false, py::arg("dual") = "median",
        py::arg("collapse_edges") = 0.0);

    // Polyhedral -> tetrahedral: simplexify, emitting a polyhedron that already
    // is a tetrahedron as that one tetra. Returns a dict {mesh, point_map,
    // cell_maps, num_exact_tets, num_fanned_cells}. See operations/tet_poly.hpp.
    m.def(
        "poly_to_tet",
        [](py::object pymesh, bool record_parent_ids) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::PolyToTetOptions options;
            options.mRecordParentIds = record_parent_ids;
            meshioplusplus::PolyToTetResult r =
                core_nogil([&] { return meshioplusplus::poly_to_tet(cpp, options); });
            py::dict out = core_mesh_maps_dict(r);
            out["num_exact_tets"] = r.mNumExactTets;
            out["num_fanned_cells"] = r.mNumFannedCells;
            return out;
        },
        py::arg("mesh"), py::arg("record_parent_ids") = false);

    // Linear interpolation between two steps of one mesh. See
    // operations/blend.hpp.
    m.def(
        "blend_steps",
        [](py::object pya, py::object pyb, double w, bool blend_points) {
            auto a_in = core_mesh_in(pya, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& ra = a_in.mRefs;
            auto& a = a_in.mMesh;
            auto b_in = core_mesh_in(pyb, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& rb = b_in.mRefs;
            auto& b = b_in.mMesh;
            meshioplusplus::BlendOptions options;
            options.mBlendPoints = blend_points;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::blend_steps(a, b, w, options); }));
        },
        py::arg("a"), py::arg("b"), py::arg("w"), py::arg("blend_points") = false);

    // Which source steps make each resampled time. See
    // operations/sequence.hpp's resample_plan.
    m.def(
        "resample_plan",
        [](const std::vector<double>& source, const std::vector<double>& targets,
           const std::string& method, bool clamp) {
            const auto plan = core_nogil([&] {
                return meshioplusplus::resample_plan(
                    source, targets, meshioplusplus::resample_method_from_name(method),
                    clamp ? meshioplusplus::ResampleExtrapolate::Clamp
                          : meshioplusplus::ResampleExtrapolate::Error);
            });
            py::list out;
            for (const auto& slot : plan)
                out.append(py::make_tuple(slot.mLo, slot.mHi, slot.mWeight));
            return out;
        },
        py::arg("source"), py::arg("targets"), py::arg("method") = "linear",
        py::arg("clamp") = false);

    // Polyhedral refinement: one polyhedral child per face, connected to a new
    // interior point. Returns a dict {mesh, cell_maps} -- no point_map, since
    // this never prunes or renumbers an original point. See
    // operations/subdivide.hpp.
    m.def(
        "subdivide",
        [](py::object pymesh, bool record_parent_ids) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::SubdivideOptions options;
            options.mRecordParentIds = record_parent_ids;
            meshioplusplus::SubdivideResult r =
                core_nogil([&] { return meshioplusplus::subdivide(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            py::list cell_maps;
            for (meshioplusplus::NDArray& a : r.mCellMaps)
                cell_maps.append(meshioplusplus_py::numpy_from_ndarray(std::move(a)));
            out["cell_maps"] = cell_maps;
            return out;
        },
        py::arg("mesh"), py::arg("record_parent_ids") = false);

    // Green-element undo: restore `fine`'s transitional (closure-only) cells
    // back to their original parent, read verbatim from `coarse` (never
    // reconstructed). Returns a dict {mesh, cell_maps, num_groups_undone,
    // num_cells_removed}. See operations/undo_green.hpp.
    m.def(
        "undo_green",
        [](py::object pycoarse, py::object pyfine) {
            auto fine_in = core_mesh_in(pyfine, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs_fine = fine_in.mRefs;
            auto& fine = fine_in.mMesh;
            meshioplusplus::UndoGreenResult r;
            if (pycoarse.is_none()) {
                r = core_nogil([&] { return meshioplusplus::undo_green(fine); });
            } else {
                auto coarse_in = core_mesh_in(pycoarse, /*allow_ragged=*/true);
                [[maybe_unused]] auto& refs_coarse = coarse_in.mRefs;
                auto& coarse = coarse_in.mMesh;
                r = core_nogil([&] { return meshioplusplus::undo_green(coarse, fine); });
            }
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            py::list cell_maps;
            for (meshioplusplus::NDArray& a : r.mCellMaps)
                cell_maps.append(meshioplusplus_py::numpy_from_ndarray(std::move(a)));
            out["cell_maps"] = cell_maps;
            out["num_groups_undone"] = r.mNumGroupsUndone;
            out["num_cells_removed"] = r.mNumCellsRemoved;
            return out;
        },
        py::arg("coarse"), py::arg("fine"));

    // Refinement: subdivide every cell (uniform) or a selected subset with a
    // conforming closure (selective) into same-type children. Returns a dict
    // {mesh, point_map, cell_maps}. See operations/refine.hpp.
    m.def(
        "refine",
        [](py::object pymesh, int levels, bool record_parent_ids, py::object cells,
           const std::string& region, const std::string& predicate_array,
           const std::string& predicate_op, double predicate_value, const std::string& closure,
           bool record_levels, bool record_hierarchy, bool undo_green_first) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::RefineOptions options;
            options.mLevels = levels;
            options.mRecordParentIds = record_parent_ids;
            if (!cells.is_none()) {
                auto ids = cells.cast<
                    py::array_t<std::int64_t, py::array::c_style | py::array::forcecast>>();
                options.mCells.assign(ids.data(), ids.data() + ids.size());
            }
            options.mRegion = region;
            options.mPredicateArray = predicate_array;
            options.mPredicateOp = meshioplusplus::refine_compare_from_name(predicate_op);
            options.mPredicateValue = predicate_value;
            options.mClosure = meshioplusplus::refine_closure_from_name(closure);
            options.mRecordLevels = record_levels;
            options.mRecordHierarchy = record_hierarchy;
            options.mUndoGreenFirst = undo_green_first;
            meshioplusplus::RefineResult r =
                core_nogil([&] { return meshioplusplus::refine(cpp, options); });
            return core_mesh_maps_dict(r);
        },
        py::arg("mesh"), py::arg("levels") = 1, py::arg("record_parent_ids") = false,
        py::arg("cells") = py::none(), py::arg("region") = "", py::arg("predicate_array") = "",
        py::arg("predicate_op") = "<", py::arg("predicate_value") = 0.0,
        py::arg("closure") = "redgreen", py::arg("record_levels") = false,
        py::arg("record_hierarchy") = false, py::arg("undo_green_first") = false);

    // The selective-refinement subdivision table for one cell type, as
    // {mask: [[child node ids], ...]} plus the tie-break metadata. Exported so
    // the numpy reference implementation is pinned against the C++ tables
    // rather than merely transcribed from them -- the colormap_table precedent.
    m.def(
        "refine_mask_table",
        [](const std::string& type_name) {
            const meshioplusplus::CellType type = meshioplusplus::cell_type_from_name(type_name);
            py::dict out;
            const std::size_t nedges = meshioplusplus::detail::cell_refine_edges(type).size();
            for (std::uint32_t mask = 0; mask < (1u << nedges); ++mask) {
                const meshioplusplus::detail::RefineMaskTemplate& tpl =
                    meshioplusplus::detail::refine_mask_template(type,
                                                                 static_cast<std::uint16_t>(mask));
                if (!tpl.IsAdmissible())
                    continue;
                py::dict entry;
                const auto rows = [](const std::vector<std::vector<std::uint8_t>>& children) {
                    py::list out_rows;
                    for (const std::vector<std::uint8_t>& child : children) {
                        py::list row;
                        for (std::uint8_t n : child)
                            row.append(static_cast<int>(n));
                        out_rows.append(row);
                    }
                    return out_rows;
                };
                entry["children"] = rows(tpl.mChildren);
                entry["children_alt"] = rows(tpl.mChildrenAlt);
                entry["tie_a"] = static_cast<int>(tpl.mTieA);
                entry["tie_b"] = static_cast<int>(tpl.mTieB);
                out[py::int_(mask)] = entry;
            }
            return out;
        },
        py::arg("cell_type"));

    // The smallest admissible split-edge mask containing `mask` -- the closure
    // operator selective refinement iterates. See detail/refine_templates.hpp.
    m.def(
        "refine_promote_mask",
        [](const std::string& type_name, int mask, bool propagate) {
            return static_cast<int>(meshioplusplus::detail::refine_promote_mask(
                meshioplusplus::cell_type_from_name(type_name), static_cast<std::uint16_t>(mask),
                propagate));
        },
        py::arg("cell_type"), py::arg("mask"), py::arg("propagate") = false);

    // Quadric-error-metric surface decimation. Returns a dict {mesh, point_map,
    // cell_maps, faces_removed, points_removed, collapses_rejected,
    // max_error_applied}. See operations/decimate.hpp.
    core_def_decimate<meshioplusplus::DecimateOptions>(
        m, "decimate", "target_faces", &meshioplusplus::DecimateOptions::mTargetFaces,
        "faces_removed", /*PreserveBoundary=*/true,
        [](const meshioplusplus::Mesh& rIn, const meshioplusplus::DecimateOptions& rOpts) {
            return meshioplusplus::decimate(rIn, rOpts);
        },
        [](const meshioplusplus::DecimateResult& rR) { return rR.mFacesRemoved; });

    // decimate with max_deviation / coverage / max_faces (roadmap 7.8.5): the
    // same dict plus deviation, deviation_met and rounds. Core-only.
    m.def(
        "decimate_bounded",
        [](py::object pymesh, double target_ratio, std::int64_t target_faces, double max_error,
           const std::string& placement, bool preserve_boundary, bool preserve_features,
           double feature_angle, py::object frozen, double max_deviation, double coverage,
           std::int64_t max_faces) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::DecimateOptions options;
            options.mTargetRatio = target_ratio;
            options.mTargetFaces = target_faces;
            options.mMaxError = max_error;
            options.mPlacement = meshioplusplus::decimate_placement_from_name(placement);
            options.mPreserveBoundary = preserve_boundary;
            options.mPreserveFeatures = preserve_features;
            options.mFeatureAngleDeg = feature_angle;
            options.mMaxDeviation = max_deviation;
            options.mCoverage = coverage;
            options.mMaxFaces = max_faces;
            core_frozen_flags(options.mFrozen, frozen, cpp.NumPoints(), "decimate");
            auto r = core_nogil([&] { return meshioplusplus::decimate(cpp, options); });
            py::dict out = core_mesh_maps_dict(r);
            out["faces_removed"] = r.mFacesRemoved;
            out["points_removed"] = r.mPointsRemoved;
            out["collapses_rejected"] = r.mCollapsesRejected;
            out["max_error_applied"] = r.mMaxErrorApplied;
            out["deviation"] = r.mDeviation;
            out["deviation_met"] = r.mDeviationMet;
            out["rounds"] = r.mRounds;
            return out;
        },
        py::arg("mesh"), py::arg("target_ratio") = -1.0, py::arg("target_faces") = -1,
        py::arg("max_error") = -1.0, py::arg("placement") = "optimal",
        py::arg("preserve_boundary") = true, py::arg("preserve_features") = true,
        py::arg("feature_angle") = 30.0, py::arg("frozen") = py::none(),
        py::arg("max_deviation") = -1.0, py::arg("coverage") = 0.999, py::arg("max_faces") = -1);

    // Quadric-error-metric tet-edge collapse volume decimation. Returns a dict
    // {mesh, point_map, cell_maps, tets_removed, points_removed,
    // collapses_rejected, max_error_applied}. See operations/decimate_volume.hpp.
    // A separate operation from `decimate` -- boundary vertices participate by
    // default (`preserve_boundary` defaults False here, unlike `decimate`'s True).
    core_def_decimate<meshioplusplus::DecimateVolumeOptions>(
        m, "decimate_volume", "target_cells", &meshioplusplus::DecimateVolumeOptions::mTargetCells,
        "tets_removed", /*PreserveBoundary=*/false,
        [](const meshioplusplus::Mesh& rIn, const meshioplusplus::DecimateVolumeOptions& rOpts) {
            return meshioplusplus::decimate_volume(rIn, rOpts);
        },
        [](const meshioplusplus::DecimateVolumeResult& rR) { return rR.mTetsRemoved; });

    // Laplacian / Taubin smoothing. Returns a dict with the smoothed mesh and
    // the run summary. A coordinates-only change. See operations/smooth.hpp.
    m.def(
        "smooth",
        [](py::object pymesh, const std::string& method, int iterations, double lambda, double mu,
           bool fix_boundary, bool preserve_features, double feature_angle, bool guard_inversion,
           py::object frozen) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::SmoothOptions options;
            options.mMethod = meshioplusplus::smooth_method_from_name(method);
            options.mIterations = iterations;
            options.mLambda = lambda;
            options.mMu = mu;
            options.mFixBoundary = fix_boundary;
            options.mPreserveFeatures = preserve_features;
            options.mFeatureAngleDeg = feature_angle;
            options.mGuardInversion = guard_inversion;
            core_frozen_flags(options.mFrozen, frozen, cpp.NumPoints(), "smooth");
            meshioplusplus::SmoothResult r =
                core_nogil([&] { return meshioplusplus::smooth(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_nodes_moved"] = r.mNumNodesMoved;
            out["max_displacement"] = r.mMaxDisplacement;
            out["num_skipped_inversion"] = r.mNumSkippedInversion;
            return out;
        },
        py::arg("mesh"), py::arg("method") = "taubin", py::arg("iterations") = 10,
        py::arg("lambda_") = -1.0, py::arg("mu") = -0.34, py::arg("fix_boundary") = true,
        py::arg("preserve_features") = true, py::arg("feature_angle") = 30.0,
        py::arg("guard_inversion") = true, py::arg("frozen") = py::none());

    // Cross-mesh field transfer: sample the source's data arrays onto the
    // target. Returns the target copy as a plain mesh (no maps/counters).
    // See operations/interpolate.hpp.
    m.def(
        "interpolate",
        [](py::object pysource, py::object pytarget, const std::string& method, py::object arrays,
           bool extrapolate, double default_value, const std::string& on_conflict) {
            auto src_in = core_mesh_in(pysource, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs_src = src_in.mRefs;
            auto& src = src_in.mMesh;
            auto tgt_in = core_mesh_in(pytarget, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs_tgt = tgt_in.mRefs;
            auto& tgt = tgt_in.mMesh;
            meshioplusplus::InterpolateOptions options;
            options.mMethod = meshioplusplus::interpolate_method_from_name(method);
            if (!arrays.is_none())
                options.mArrays = py::cast<std::vector<std::string>>(arrays);
            options.mExtrapolate = extrapolate;
            options.mDefaultValue = default_value;
            options.mOnConflict = meshioplusplus::interpolate_conflict_from_name(on_conflict);
            meshioplusplus::Mesh out =
                core_nogil([&] { return meshioplusplus::interpolate(src, tgt, options); });
            return meshioplusplus_py::mesh_to_py(std::move(out));
        },
        py::arg("source"), py::arg("target"), py::arg("method") = "nearest",
        py::arg("arrays") = py::none(), py::arg("extrapolate") = false,
        py::arg("default_value") = 0.0, py::arg("on_conflict") = "error");

    // Planar cross-section (marching tetrahedra on a simplexified input).
    // Returns a plain new mesh one dimension below the cut cells. See
    // operations/slice.hpp.
    m.def(
        "slice",
        [](py::object pymesh, const std::vector<double>& origin, const std::vector<double>& normal,
           bool record_parent_ids, bool chain, double min_length) {
            if (origin.size() != 3 || normal.size() != 3)
                throw std::invalid_argument("slice: origin and normal must each have 3 elements");
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::SliceOptions options;
            options.mOrigin = {origin[0], origin[1], origin[2]};
            options.mNormal = {normal[0], normal[1], normal[2]};
            options.mRecordParentIds = record_parent_ids;
            options.mChain = chain;
            options.mMinLength = min_length;
            meshioplusplus::Mesh out =
                core_nogil([&] { return meshioplusplus::slice(cpp, options); });
            return meshioplusplus_py::mesh_to_py(std::move(out));
        },
        py::arg("mesh"), py::arg("origin"), py::arg("normal"), py::arg("record_parent_ids") = false,
        py::arg("chain") = false, py::arg("min_length") = 0.0);

    // Roadmap 7.7.4: a profile solid through a provider. `features` is a list
    // of dicts: kind ("extrude", "revolve", "fillet", "chamfer", "shell"),
    // distance, symmetric, angle, axis_origin, axis_direction, radius.
    m.def(
        "profile_solid",
        [](py::object pysketch, py::list features, const std::string& step_path,
           const std::string& provider, double deflection, py::object pyscan) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh sketch = meshioplusplus_py::py_to_mesh(pysketch, refs, true, true);
            meshioplusplus::ProfileSolidOptions o;
            o.mProvider = provider;
            o.mDeflection = deflection;
            for (const py::handle item : features) {
                const py::dict d = py::reinterpret_borrow<py::dict>(item);
                meshioplusplus::ProfileFeature f;
                for (const auto& [key, value] : d) {
                    const std::string k = py::str(key);
                    if (k == "kind")
                        f.mKind = meshioplusplus::profile_feature_from_name(py::str(value));
                    else if (k == "distance")
                        f.mDistance = value.cast<double>();
                    else if (k == "symmetric")
                        f.mSymmetric = value.cast<bool>();
                    else if (k == "angle")
                        f.mAngleDeg = value.cast<double>();
                    else if (k == "axis_origin")
                        f.mAxisOrigin = value.cast<std::array<double, 3>>();
                    else if (k == "axis_direction")
                        f.mAxisDirection = value.cast<std::array<double, 3>>();
                    else if (k == "radius")
                        f.mRadius = value.cast<double>();
                    else
                        throw py::value_error("profile_solid: a feature has no key '" + k + "'");
                }
                o.mFeatures.push_back(f);
            }
            meshioplusplus::Mesh scan;
            const bool has_scan = !pyscan.is_none();
            if (has_scan)
                scan = meshioplusplus_py::py_to_mesh(pyscan, refs, true, true);
            meshioplusplus::ProfileSolidResult r = core_nogil([&] {
                return meshioplusplus::profile_solid(sketch, step_path, o,
                                                     has_scan ? &scan : nullptr);
            });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["volume"] = r.mVolume;
            out["area"] = r.mArea;
            out["num_faces"] = r.mNumFaces;
            out["valid"] = r.mValid;
            out["provider"] = r.mProvider;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("sketch"), py::arg("features"), py::arg("step_path") = "", py::arg("provider") = "",
        py::arg("deflection") = 0.0, py::arg("scan") = py::none());
    m.def("profile_solid_provider_names",
          [] { return meshioplusplus::profile_solid_provider_names(); });

    // Roadmap 7.7.3: constrain fitted primitives under control. `force` and
    // `forbid` are lists of (patch_a, patch_b, relation name).
    m.def(
        "constrain_primitives",
        [](py::object pymesh, double face_tolerance, double angle_tolerance,
           double distance_tolerance, double min_fraction,
           const std::vector<std::tuple<std::int64_t, std::int64_t, std::string>>& force,
           const std::vector<std::tuple<std::int64_t, std::int64_t, std::string>>& forbid) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh mesh = meshioplusplus_py::py_to_mesh(
                pymesh, refs, /*lenient_field_data=*/true, /*allow_ragged=*/true);
            meshioplusplus::ConstrainPrimitivesOptions o;
            o.mFaceTolerance = face_tolerance;
            o.mAngleToleranceDeg = angle_tolerance;
            o.mDistanceTolerance = distance_tolerance;
            o.mMinFraction = min_fraction;
            for (const auto& [a, b, k] : force)
                o.mForce.push_back({a, b, meshioplusplus::primitive_relation_from_name(k)});
            for (const auto& [a, b, k] : forbid)
                o.mForbid.push_back({a, b, meshioplusplus::primitive_relation_from_name(k)});
            meshioplusplus::ConstrainPrimitivesResult r =
                core_nogil([&] { return meshioplusplus::constrain_primitives(mesh, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_constrained"] = r.mNumConstrained;
            out["num_groups"] = r.mNumGroups;
            out["face_tolerance"] = r.mFaceTolerance;
            py::list rel;
            for (const auto& r_rec : r.mRelations) {
                py::dict d;
                d["patch_a"] = r_rec.mPatchA;
                d["patch_b"] = r_rec.mPatchB;
                d["relation"] = meshioplusplus::primitive_relation_name(r_rec.mKind);
                d["angle_deg"] = r_rec.mAngleDeg;
                d["distance"] = r_rec.mDistance;
                d["forced"] = r_rec.mForced;
                rel.append(d);
            }
            out["relations"] = rel;
            py::list unmet;
            for (const auto& r_rel : r.mUnmet)
                unmet.append(py::make_tuple(r_rel.mPatchA, r_rel.mPatchB,
                                            meshioplusplus::primitive_relation_name(r_rel.mKind)));
            out["unmet"] = unmet;
            return out;
        },
        py::arg("mesh"), py::arg("face_tolerance") = 0.0, py::arg("angle_tolerance") = -1.0,
        py::arg("distance_tolerance") = -1.0, py::arg("min_fraction") = -1.0,
        py::arg("force") = std::vector<std::tuple<std::int64_t, std::int64_t, std::string>>{},
        py::arg("forbid") = std::vector<std::tuple<std::int64_t, std::int64_t, std::string>>{});

    // Roadmap 7.7.1: the scan's support of each face of a fit_cad solid.
    m.def(
        "face_support",
        [](py::object pysolid, py::object pyscan, double tolerance, double measured_share,
           double inferred_share, const std::string& hole_data) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh solid = meshioplusplus_py::py_to_mesh(pysolid, refs, true, true);
            meshioplusplus::Mesh scan = meshioplusplus_py::py_to_mesh(pyscan, refs, true, true);
            meshioplusplus::FaceSupportOptions o;
            o.mTolerance = tolerance;
            o.mMeasuredShare = measured_share;
            o.mInferredShare = inferred_share;
            o.mHoleData = hole_data;
            meshioplusplus::FaceSupportResult r =
                core_nogil([&] { return meshioplusplus::face_support(solid, scan, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["face_share"] = r.mFaceShare;
            out["face_class"] = r.mFaceClass;
            out["num_measured"] = r.mNumMeasured;
            out["num_partial"] = r.mNumPartial;
            out["num_inferred"] = r.mNumInferred;
            out["share_within"] = r.mShareWithin;
            out["tolerance"] = r.mTolerance;
            return out;
        },
        py::arg("solid"), py::arg("scan"), py::arg("tolerance") = 0.0,
        py::arg("measured_share") = 0.9, py::arg("inferred_share") = 0.1,
        py::arg("hole_data") = "repair:hole");

    // Roadmap 17.5: the holes of a fitted skin and the patterns they make.
    m.def(
        "recognize_holes",
        [](py::object pyskin, py::object pysolid, double tolerance, double angle_tolerance,
           const std::string& units) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh skin = meshioplusplus_py::py_to_mesh(pyskin, refs, true, true);
            meshioplusplus::RecognizeHolesOptions o;
            o.mTolerance = tolerance;
            o.mAngleToleranceDeg = angle_tolerance;
            o.mUnits = units;
            meshioplusplus::RecognizeHolesResult r;
            if (pysolid.is_none()) {
                r = core_nogil([&] { return meshioplusplus::recognize_holes(skin, o); });
            } else {
                meshioplusplus::Mesh solid =
                    meshioplusplus_py::py_to_mesh(pysolid, refs, true, true);
                r = core_nogil([&] { return meshioplusplus::recognize_holes(skin, solid, o); });
            }
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            py::list holes;
            for (const auto& r_hole : r.mHoles) {
                py::dict d;
                d["kind"] = meshioplusplus::hole_kind_name(r_hole.mKind);
                d["reason"] = meshioplusplus::hole_reason_name(r_hole.mReason);
                d["through"] = r_hole.mThrough;
                d["axis"] = r_hole.mAxis;
                d["centre"] = r_hole.mCentre;
                d["diameter"] = r_hole.mDiameter;
                d["depth"] = r_hole.mDepth;
                py::list steps;
                for (const auto& r_step : r_hole.mSteps) {
                    py::dict s;
                    s["diameter"] = r_step.mDiameter;
                    s["depth"] = r_step.mDepth;
                    steps.append(s);
                }
                d["steps"] = steps;
                d["residual"] = r_hole.mResidual;
                d["support"] = meshioplusplus::hole_support_name(r_hole.mSupport);
                d["pattern"] = r_hole.mPattern;
                d["patches"] = r_hole.mPatches;
                d["faces"] = r_hole.mFaces;
                holes.append(d);
            }
            out["holes"] = holes;
            py::list patterns;
            for (const auto& r_pat : r.mPatterns) {
                py::dict d;
                d["model"] = meshioplusplus::hole_pattern_model_name(r_pat.mModel);
                d["axis"] = r_pat.mAxis;
                d["diameter"] = r_pat.mDiameter;
                d["depth"] = r_pat.mDepth;
                d["residual"] = r_pat.mResidual;
                d["members"] = r_pat.mMembers;
                d["missing"] = r_pat.mMissing;
                py::list outliers;
                for (const auto& r_out : r_pat.mOutliers) {
                    py::dict q;
                    q["hole"] = r_out.mHole;
                    q["distance"] = r_out.mDistance;
                    q["site"] = r_out.mSite;
                    outliers.append(q);
                }
                d["outliers"] = outliers;
                d["grid"] = py::none();
                if (r_pat.mModel != meshioplusplus::HolePatternModel::Circle) {
                    py::dict g;
                    g["count"] = r_pat.mGridCount;
                    g["pitch"] = r_pat.mGridPitch;
                    g["origin"] = r_pat.mGridOrigin;
                    g["direction"] = r_pat.mGridDirection;
                    d["grid"] = g;
                }
                d["circle"] = py::none();
                if (r_pat.mModel != meshioplusplus::HolePatternModel::Grid) {
                    py::dict c;
                    c["count"] = r_pat.mCircleCount;
                    c["radius"] = r_pat.mCircleRadius;
                    c["centre"] = r_pat.mCircleCentre;
                    c["start"] = r_pat.mCircleStart;
                    d["circle"] = c;
                }
                patterns.append(d);
            }
            out["patterns"] = patterns;
            out["num_classified"] = r.mNumClassified;
            out["num_bosses"] = r.mNumBosses;
            out["tolerance"] = r.mTolerance;
            out["units"] = r.mUnits;
            return out;
        },
        py::arg("skin"), py::arg("solid") = py::none(), py::arg("tolerance") = 0.0,
        py::arg("angle_tolerance") = 1.0, py::arg("units") = "");

    // Roadmap 7.7.2: segment, fit and build in rounds towards a target.
    m.def(
        "fit_cad_iterate",
        [](py::object pyscan, const std::string& step_path, double segment_tolerance,
           double fit_tolerance, double target_within, double target_explained,
           const std::string& part_class, std::int64_t max_rounds, std::int64_t worst_faces,
           double refine_factor, std::int64_t min_patch_cells, const std::string& backend) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh scan = meshioplusplus_py::py_to_mesh(pyscan, refs, true, true);
            meshioplusplus::FitCadIterateOptions o;
            o.mSegmentTolerance = segment_tolerance;
            o.mFitTolerance = fit_tolerance;
            o.mTargetWithin = target_within;
            o.mTargetExplained = target_explained;
            o.mPartClass = meshioplusplus::fit_cad_part_class_from_name(part_class);
            o.mMaxRounds = max_rounds;
            o.mWorstFaces = worst_faces;
            o.mRefineFactor = refine_factor;
            o.mMinPatchCells = min_patch_cells;
            if (backend == "native")
                o.mFitCad.mBackend = meshioplusplus::FitCadBackend::Native;
            else if (backend == "occt")
                o.mFitCad.mBackend = meshioplusplus::FitCadBackend::Occt;
            else if (backend != "auto")
                throw py::value_error("fit_cad_iterate: backend is auto, occt or native");
            meshioplusplus::FitCadIterateResult r =
                core_nogil([&] { return meshioplusplus::fit_cad_iterate(scan, step_path, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mSupport.mMesh));
            out["skin"] = meshioplusplus_py::mesh_to_py(std::move(r.mSkin));
            py::list rounds;
            for (const auto& r_r : r.mRounds) {
                py::dict d;
                d["share_within"] = r_r.mShareWithin;
                d["explained"] = r_r.mExplained;
                d["hausdorff_max"] = r_r.mHausdorffMax;
                d["segment_tolerance"] = r_r.mSegmentTolerance;
                d["num_patches"] = r_r.mNumPatches;
                d["num_faces"] = r_r.mNumFaces;
                d["resegmented"] = r_r.mResegmented;
                rounds.append(d);
            }
            out["rounds"] = rounds;
            out["best_round"] = r.mBestRound;
            out["target_within"] = r.mTargetWithin;
            out["target_met"] = r.mTargetMet;
            out["stop_reason"] = r.mStopReason;
            out["num_measured"] = r.mSupport.mNumMeasured;
            out["num_partial"] = r.mSupport.mNumPartial;
            out["num_inferred"] = r.mSupport.mNumInferred;
            out["valid"] = r.mFit.mValid;
            out["num_faces"] = r.mFit.mCounts.mNumFaces;
            return out;
        },
        py::arg("scan"), py::arg("step_path") = "", py::arg("segment_tolerance") = 0.0,
        py::arg("fit_tolerance") = 0.0, py::arg("target_within") = 0.0,
        py::arg("target_explained") = 0.0, py::arg("part_class") = "any", py::arg("max_rounds") = 4,
        py::arg("worst_faces") = 3, py::arg("refine_factor") = 0.25, py::arg("min_patch_cells") = 1,
        py::arg("backend") = "auto");

    // Offset, thicken and hollow (roadmap 7.8.4); `kind` is "offset",
    // "thicken" or "hollow", `amount` the distance, thickness or wall.
    m.def(
        "offset_surface",
        [](py::object pymesh, const std::string& kind, double amount, const std::string& side,
           int smooth_iterations) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh mesh = meshioplusplus_py::py_to_mesh(
                pymesh, refs, /*lenient_field_data=*/true, /*allow_ragged=*/true);
            meshioplusplus::OffsetSurfaceResult r;
            if (kind == "offset") {
                r = core_nogil([&] {
                    return meshioplusplus::offset_surface(mesh, {amount, smooth_iterations});
                });
            } else if (kind == "thicken") {
                meshioplusplus::ThickenOptions o;
                o.mThickness = amount;
                o.mSide = meshioplusplus::thicken_side_from_name(side);
                o.mSmoothIterations = smooth_iterations;
                r = core_nogil([&] { return meshioplusplus::thicken(mesh, o); });
            } else if (kind == "hollow") {
                r = core_nogil(
                    [&] { return meshioplusplus::hollow(mesh, amount, smooth_iterations); });
            } else {
                throw py::value_error("offset_surface: kind is offset, thicken or hollow");
            }
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_not_visible"] = r.mNumNotVisible;
            out["num_clamped"] = r.mNumClamped;
            out["num_folded"] = r.mNumFolded;
            out["num_rim_quads"] = r.mNumRimQuads;
            out["max_move"] = r.mMaxMove;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("kind"), py::arg("amount"), py::arg("side") = "inward",
        py::arg("smooth_iterations") = 0);

    // Cut by a plane, keep a side and cap it (roadmap 7.8.3).
    m.def(
        "clip",
        [](py::object pymesh, std::array<double, 3> origin, std::array<double, 3> normal,
           bool keep_below, bool cap) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh mesh = meshioplusplus_py::py_to_mesh(
                pymesh, refs, /*lenient_field_data=*/true, /*allow_ragged=*/true);
            meshioplusplus::ClipOptions o;
            o.mOrigin = origin;
            o.mNormal = normal;
            o.mKeepBelow = keep_below;
            o.mCap = cap;
            meshioplusplus::ClipResult r =
                core_nogil([&] { return meshioplusplus::clip(mesh, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_kept"] = r.mNumKept;
            out["num_split"] = r.mNumSplit;
            out["num_cap_triangles"] = r.mNumCapTriangles;
            out["num_loops"] = r.mNumLoops;
            out["num_open_chains"] = r.mNumOpenChains;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("origin"), py::arg("normal"), py::arg("keep_below") = true,
        py::arg("cap") = true);

    // Reverse the winding of cells (roadmap 7.8.2).
    m.def(
        "flip_normals",
        [](py::object pymesh, const std::string& region) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh mesh = meshioplusplus_py::py_to_mesh(
                pymesh, refs, /*lenient_field_data=*/true, /*allow_ragged=*/true);
            meshioplusplus::FlipNormalsResult r =
                core_nogil([&] { return meshioplusplus::flip_normals(mesh, region); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_flipped"] = r.mNumFlipped;
            return out;
        },
        py::arg("mesh"), py::arg("region") = std::string());

    // Drop a scan's crumbs (roadmap 7.8.1).
    m.def(
        "remove_islands",
        [](py::object pymesh, const std::string& connectivity, double min_diagonal, double min_area,
           std::int64_t min_cells, bool relative, bool dry_run) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh mesh = meshioplusplus_py::py_to_mesh(
                pymesh, refs, /*lenient_field_data=*/true, /*allow_ragged=*/true);
            meshioplusplus::RemoveIslandsOptions o;
            o.mConnectivity = meshioplusplus::island_connectivity_from_name(connectivity);
            o.mMinDiagonal = min_diagonal;
            o.mMinArea = min_area;
            o.mMinCells = min_cells;
            o.mRelative = relative;
            o.mDryRun = dry_run;
            meshioplusplus::RemoveIslandsResult r =
                core_nogil([&] { return meshioplusplus::remove_islands(mesh, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_components"] = r.mNumComponents;
            out["num_removed"] = r.mNumRemoved;
            out["num_cells_removed"] = r.mNumCellsRemoved;
            out["num_points_removed"] = r.mNumPointsRemoved;
            out["component_cells"] = r.mComponentCells;
            out["component_diagonal"] = r.mComponentDiagonal;
            out["component_area"] = r.mComponentArea;
            out["component_removed"] =
                std::vector<int>(r.mComponentRemoved.begin(), r.mComponentRemoved.end());
            return out;
        },
        py::arg("mesh"), py::arg("connectivity") = "edge", py::arg("min_diagonal") = 0.01,
        py::arg("min_area") = 0.0, py::arg("min_cells") = 0, py::arg("relative") = true,
        py::arg("dry_run") = false);

    // Elements, dimensions and GD&T (roadmap 7.2) and datum alignment (7.3.4).
    m.def(
        "measure",
        [](py::object pymesh, const std::string& spec) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh mesh = meshioplusplus_py::py_to_mesh(
                pymesh, refs, /*lenient_field_data=*/true, /*allow_ragged=*/true);
            meshioplusplus::MeasureResult r =
                core_nogil([&] { return meshioplusplus::measure(mesh, spec); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["report"] = r.mReportJson;
            out["table"] = r.mTableJson;
            out["num_fail"] = r.mNumFail;
            return out;
        },
        py::arg("mesh"), py::arg("spec"));
    m.def(
        "align_datums",
        [](py::object pymesh, const std::string& primary, const std::string& secondary,
           const std::string& origin) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh mesh = meshioplusplus_py::py_to_mesh(
                pymesh, refs, /*lenient_field_data=*/true, /*allow_ragged=*/true);
            meshioplusplus::AlignDatumsResult r = core_nogil(
                [&] { return meshioplusplus::align_datums(mesh, primary, secondary, origin); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["matrix"] = std::vector<double>(r.mMatrix.begin(), r.mMatrix.end());
            return out;
        },
        py::arg("mesh"), py::arg("primary"), py::arg("secondary"), py::arg("origin") = "");
    m.def(
        "measure_element_primitive",
        [](py::object pymesh, const std::string& name) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh mesh = meshioplusplus_py::py_to_mesh(
                pymesh, refs, /*lenient_field_data=*/true, /*allow_ragged=*/true);
            const auto [type, params] = meshioplusplus::measure_element_primitive(
                meshioplusplus::measure_element(mesh, name));
            return py::make_tuple(type, std::vector<double>(params.begin(), params.end()));
        },
        py::arg("mesh"), py::arg("name"));

    // The outline of a part along a direction (roadmap 7.6.3).
    m.def(
        "silhouette",
        [](py::object pymesh, std::array<double, 3> normal, double clearance, double round_angle,
           std::int64_t arc_segments, bool extrude, const std::string& region,
           double merge_tolerance) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh mesh = meshioplusplus_py::py_to_mesh(
                pymesh, refs, /*lenient_field_data=*/true, /*allow_ragged=*/true);
            meshioplusplus::SilhouetteOptions o;
            o.mNormal = normal;
            o.mClearance = clearance;
            o.mRoundAngleDeg = round_angle;
            o.mArcSegments = arc_segments;
            o.mExtrude = extrude;
            o.mRegion = region;
            o.mMergeTolerance = merge_tolerance;
            meshioplusplus::SilhouetteResult r =
                core_nogil([&] { return meshioplusplus::silhouette(mesh, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_loops"] = r.mNumLoops;
            out["num_outer"] = r.mNumOuter;
            out["num_holes"] = r.mNumHoles;
            out["num_triangles"] = r.mNumTriangles;
            out["area"] = r.mArea;
            out["perimeter"] = r.mPerimeter;
            out["min_height"] = r.mMinHeight;
            out["max_height"] = r.mMaxHeight;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("normal") = std::array<double, 3>{0, 0, 1},
        py::arg("clearance") = 0.0, py::arg("round_angle") = 180.0, py::arg("arc_segments") = 64,
        py::arg("extrude") = false, py::arg("region") = std::string(),
        py::arg("merge_tolerance") = 1e-9);

    // Lines, arcs and circles from chained sections (roadmap 7.6.2).
    m.def(
        "fit_curves",
        [](py::object pymesh, double tolerance, double snap_angle, std::array<double, 3> normal,
           std::int64_t min_arc_points, double min_arc_sweep) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh mesh = meshioplusplus_py::py_to_mesh(
                pymesh, refs, /*lenient_field_data=*/true, /*allow_ragged=*/true);
            meshioplusplus::FitCurvesOptions o;
            o.mTolerance = tolerance;
            o.mSnapAngleDeg = snap_angle;
            o.mNormal = normal;
            o.mMinArcPoints = min_arc_points;
            o.mMinArcSweepDeg = min_arc_sweep;
            meshioplusplus::FitCurvesResult r =
                core_nogil([&] { return meshioplusplus::fit_curves(mesh, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            py::list pieces;
            for (const meshioplusplus::SketchPiece& p : r.mPieces) {
                py::dict d;
                d["type"] = meshioplusplus::sketch_piece_type_name(p.mType);
                d["start"] = py::make_tuple(p.mStart[0], p.mStart[1]);
                d["end"] = py::make_tuple(p.mEnd[0], p.mEnd[1]);
                d["centre"] = py::make_tuple(p.mCentre[0], p.mCentre[1]);
                d["radius"] = p.mRadius;
                d["sweep"] = p.mSweepDeg;
                d["residual"] = p.mResidual;
                d["num_points"] = p.mNumPoints;
                d["chain"] = p.mChain;
                d["frame"] = p.mFrame;
                pieces.append(d);
            }
            out["pieces"] = pieces;
            py::list frames;
            for (const auto& f : r.mFrames)
                frames.append(std::vector<double>(f.begin(), f.end()));
            out["frames"] = frames;
            out["num_lines"] = r.mNumLines;
            out["num_arcs"] = r.mNumArcs;
            out["num_circles"] = r.mNumCircles;
            out["max_residual"] = r.mMaxResidual;
            out["tolerance"] = r.mTolerance;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("tolerance") = 0.0, py::arg("snap_angle") = 0.0,
        py::arg("normal") = std::array<double, 3>{0, 0, 0}, py::arg("min_arc_points") = 4,
        py::arg("min_arc_sweep") = 5.0);

    // Chained sections at parallel planes (roadmap 7.6.1).
    m.def(
        "sections",
        [](py::object pymesh, std::array<double, 3> direction, std::vector<double> offsets,
           double min_length, bool record_parent_ids) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            meshioplusplus::SectionsOptions o;
            o.mDirection = direction;
            o.mOffsets = std::move(offsets);
            o.mMinLength = min_length;
            o.mRecordParentIds = record_parent_ids;
            meshioplusplus::Mesh out =
                core_nogil([&] { return meshioplusplus::sections(cpp_in.mMesh, o); });
            return meshioplusplus_py::mesh_to_py(std::move(out));
        },
        py::arg("mesh"), py::arg("direction"), py::arg("offsets"), py::arg("min_length") = 0.0,
        py::arg("record_parent_ids") = false);

    // Mass-preserving cross-mesh field transfer: exact overlap-measure
    // weighted remap (as opposed to interpolate's pointwise sampling).
    // Returns the target copy as a plain mesh (no maps/counters). See
    // operations/conservative_interpolate.hpp.
    m.def(
        "conservative_interpolate",
        [](py::object pysource, py::object pytarget, py::object arrays, double default_value,
           const std::string& on_conflict) {
            auto src_in = core_mesh_in(pysource, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs_src = src_in.mRefs;
            auto& src = src_in.mMesh;
            auto tgt_in = core_mesh_in(pytarget, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs_tgt = tgt_in.mRefs;
            auto& tgt = tgt_in.mMesh;
            meshioplusplus::ConservativeInterpolateOptions options;
            if (!arrays.is_none())
                options.mArrays = py::cast<std::vector<std::string>>(arrays);
            options.mDefaultValue = default_value;
            options.mOnConflict =
                meshioplusplus::conservative_interpolate_conflict_from_name(on_conflict);
            meshioplusplus::Mesh out = core_nogil(
                [&] { return meshioplusplus::conservative_interpolate(src, tgt, options); });
            return meshioplusplus_py::mesh_to_py(std::move(out));
        },
        py::arg("source"), py::arg("target"), py::arg("arrays") = py::none(),
        py::arg("default_value") = 0.0, py::arg("on_conflict") = "error");

    // Isosurfaces / contours: the level set of a scalar point_data field, cut
    // with the same marching tetrahedra as slice. `component` is negative for
    // the row magnitude. See operations/isosurface.hpp.
    m.def(
        "isosurface",
        [](py::object pymesh, const std::string& array, const std::vector<double>& isovalues,
           int component, bool record_parent_ids, const std::string& method,
           const std::string& gradient, bool return_report) -> py::object {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            const auto how = meshioplusplus::isosurface_method_from_name(method);
            meshioplusplus::IsosurfaceOptions options;
            options.mArrayName = array;
            options.mIsovalues = isovalues;
            if (component >= 0)
                options.mComponent = component;
            options.mRecordParentIds = record_parent_ids;
            meshioplusplus::IsosurfaceReport report;
            meshioplusplus::Mesh out = core_nogil(
                [&] { return meshioplusplus::isosurface(cpp, options, how, gradient, report); });
            py::object result = meshioplusplus_py::mesh_to_py(std::move(out));
            if (!return_report)
                return result;
            py::dict counts;
            counts["num_vertices_pulled"] = report.mNumVerticesPulled;
            counts["num_crossing_faces"] = report.mNumCrossingFaces;
            return py::make_tuple(result, counts);
        },
        py::arg("mesh"), py::arg("array"), py::arg("isovalues"), py::arg("component") = -1,
        py::arg("record_parent_ids") = false, py::arg("method") = "tetra", py::arg("gradient") = "",
        py::arg("return_report") = false);
}

}  // namespace meshioplusplus_py
