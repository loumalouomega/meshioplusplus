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
#include <array>
#include <cmath>
#include <cstring>
#include <limits>
#include <memory>
#include <set>
#include <string>
#include <tuple>
#include <vector>

// External includes
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

// Project includes
#include "meshioplusplus/arrow_c_data.hpp"
#include "meshioplusplus/detail/colormap.hpp"
#include "meshioplusplus/detail/compressed_input.hpp"
#include "meshioplusplus/detail/nastran_model.hpp"
#include "meshioplusplus/detail/node_order.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/read_guard.hpp"
#include "meshioplusplus/detail/cell_subdivision.hpp"
#include "meshioplusplus/detail/refine_templates.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/version.hpp"
#include "../../src/cpp/cli/tui/loop.hpp"
#include "../../src/cpp/src/detail/farthest_points.hpp"
#include "../../src/cpp/cli/tui/series.hpp"
#include "meshioplusplus/formats/abaqus.hpp"
#include "meshioplusplus/formats/amrex.hpp"
#include "meshioplusplus/formats/cad_json.hpp"
#include <chrono>
#include "meshioplusplus/progress.hpp"
#include "meshioplusplus/formats/iges.hpp"
#include "meshioplusplus/formats/openscad.hpp"
#include "meshioplusplus/formats/frd.hpp"
#include "meshioplusplus/formats/lsdyna.hpp"
#include "meshioplusplus/formats/lsdyna_binout.hpp"
#include "meshioplusplus/formats/lsdyna_d3plot.hpp"
#include "meshioplusplus/formats/code_aster.hpp"
#include "meshioplusplus/formats/patran.hpp"
#include "meshioplusplus/formats/libmesh.hpp"
#include "meshioplusplus/formats/abaqus_fil.hpp"
#include "meshioplusplus/formats/z88.hpp"
#include "meshioplusplus/formats/radioss.hpp"
#include "meshioplusplus/formats/radioss_anim.hpp"
#include "meshioplusplus/formats/radioss_th.hpp"
#include "meshioplusplus/formats/vtx.hpp"
#include "meshioplusplus/formats/szplt.hpp"
#include "meshioplusplus/formats/elmer.hpp"
#include "meshioplusplus/formats/febio.hpp"
#include "meshioplusplus/formats/femap.hpp"
#include "meshioplusplus/formats/xplt.hpp"
#include "meshioplusplus/formats/ansys.hpp"
#include "meshioplusplus/formats/ansys_rst.hpp"
#include "meshioplusplus/formats/ansysinp.hpp"
#include "meshioplusplus/formats/avsucd.hpp"
#include "meshioplusplus/formats/block_writer.hpp"
#ifdef MESHIOPLUSPLUS_HAS_HDF5
#include "meshioplusplus/formats/cgns.hpp"
#include "meshioplusplus/formats/h5m.hpp"
#include "meshioplusplus/formats/hmf.hpp"
#include "meshioplusplus/formats/med.hpp"
#include "meshioplusplus/formats/vtkhdf.hpp"
#include "meshioplusplus/formats/vtkhdf_time_series.hpp"
#endif
#include "meshioplusplus/formats/dolfin.hpp"
#include "meshioplusplus/formats/ensight.hpp"
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
#include "meshioplusplus/formats/exodus.hpp"
#include "meshioplusplus/formats/ugrid_nc.hpp"
#endif
#include "meshioplusplus/formats/dex.hpp"
#include "meshioplusplus/formats/dxf.hpp"
#include "meshioplusplus/formats/e57.hpp"
#include "meshioplusplus/formats/plot3d.hpp"
#include "meshioplusplus/formats/adcirc.hpp"
#include "meshioplusplus/formats/gifti.hpp"
#include "meshioplusplus/formats/threemf.hpp"
#include "meshioplusplus/formats/las.hpp"
#include "meshioplusplus/formats/freesurfer.hpp"
#include "meshioplusplus/formats/selafin.hpp"
#include "meshioplusplus/formats/flac3d.hpp"
#include "meshioplusplus/formats/fluent_h5.hpp"
#include "meshioplusplus/formats/flux.hpp"
#include "meshioplusplus/formats/freefem.hpp"
#include "meshioplusplus/formats/gid.hpp"
#include "meshioplusplus/formats/gmsh.hpp"
#include "meshioplusplus/formats/ip.hpp"
#include "meshioplusplus/formats/marc.hpp"
#include "meshioplusplus/formats/mdpa.hpp"
#include "meshioplusplus/formats/medit.hpp"
#include "meshioplusplus/formats/mfem.hpp"
#include "meshioplusplus/formats/mff.hpp"
#include "meshioplusplus/formats/mfm.hpp"
#include "meshioplusplus/formats/mphtxt.hpp"
#include "meshioplusplus/formats/nastran.hpp"
#include "meshioplusplus/formats/nastran_h5.hpp"
#include "meshioplusplus/formats/pyfr.hpp"
#include "meshioplusplus/formats/nastran_op2.hpp"
#include "meshioplusplus/formats/nek5000.hpp"
#include "meshioplusplus/formats/netgen.hpp"
#include "meshioplusplus/formats/obj_off.hpp"
#include "meshioplusplus/formats/openfoam.hpp"
#include "meshioplusplus/formats/pcd.hpp"
#include "meshioplusplus/formats/permas.hpp"
#include "meshioplusplus/formats/ply.hpp"
#include "meshioplusplus/formats/stl.hpp"
#include "meshioplusplus/formats/su2.hpp"
#include "meshioplusplus/formats/gltf.hpp"
#include "meshioplusplus/formats/step.hpp"
#include "meshioplusplus/formats/svg.hpp"
#include "meshioplusplus/formats/tecplot.hpp"
#include "meshioplusplus/formats/tetgen.hpp"
#include "meshioplusplus/formats/triangle.hpp"
#include "meshioplusplus/formats/vtp.hpp"
#include "meshioplusplus/formats/tikz.hpp"
#include "meshioplusplus/formats/ugrid.hpp"
#include "meshioplusplus/formats/unv.hpp"
#include "meshioplusplus/formats/openvdb.hpp"
#include "meshioplusplus/formats/vti.hpp"
#include "meshioplusplus/formats/vts.hpp"
#include "meshioplusplus/formats/vtr.hpp"
#include "meshioplusplus/formats/pvd.hpp"
#include "meshioplusplus/formats/pvtp.hpp"
#include "meshioplusplus/formats/pvtk_structured.hpp"
#include "meshioplusplus/formats/pvtu.hpp"
#include "meshioplusplus/formats/vtm.hpp"
#include "meshioplusplus/formats/vtpc.hpp"
#include "meshioplusplus/formats/vtpd.hpp"
#include "meshioplusplus/formats/vtk.hpp"
#include "meshioplusplus/formats/wkt.hpp"
#include "meshioplusplus/formats/vtu.hpp"
#include "meshioplusplus/formats/xdmf.hpp"
#include "meshioplusplus/formats/xdmf_time_series.hpp"
#include "meshioplusplus/formats/neuroglancer.hpp"
#include "meshioplusplus/formats/xyz.hpp"
#include "meshioplusplus/operations/agglomerate.hpp"
#include "meshioplusplus/operations/check_conformity.hpp"
#include "meshioplusplus/operations/check_tetrahedra.hpp"
#include "meshioplusplus/operations/clean.hpp"
#include "meshioplusplus/operations/conservative_interpolate.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/operations/curvature.hpp"
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/split_non_manifold.hpp"
#include "meshioplusplus/operations/fill_holes.hpp"
#include "meshioplusplus/operations/fix_cell_orientation.hpp"
#include "meshioplusplus/operations/stitch.hpp"
#include "meshioplusplus/operations/remove_degenerate_faces.hpp"
#include "meshioplusplus/operations/resolve_self_intersections.hpp"
#include "meshioplusplus/operations/wrap.hpp"
#include "meshioplusplus/operations/repair_ladder.hpp"
#include "meshioplusplus/operations/neighbors.hpp"
#include "meshioplusplus/operations/blend.hpp"
#include "meshioplusplus/operations/feature_edges.hpp"
#include "meshioplusplus/operations/find_intersections.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/operations/fit_primitives.hpp"
#include "meshioplusplus/operations/iga.hpp"
#include "meshioplusplus/operations/refine_patches.hpp"
#include "meshioplusplus/operations/segment.hpp"
#include "meshioplusplus/operations/select.hpp"
#include "meshioplusplus/operations/tessellate.hpp"
#include "meshioplusplus/operations/tet_poly.hpp"
#include "meshioplusplus/operations/render.hpp"
#include "meshioplusplus/operations/interfaces.hpp"
#include "meshioplusplus/operations/hausdorff.hpp"
#include "meshioplusplus/operations/periodic.hpp"
#include "meshioplusplus/operations/quality_gate.hpp"
#include "meshioplusplus/operations/region_ops.hpp"
#include "meshioplusplus/operations/normals.hpp"
#include "meshioplusplus/operations/repair.hpp"
#include "meshioplusplus/operations/shrinkwrap.hpp"
#include "meshioplusplus/operations/sobolev_deform.hpp"
#include "meshioplusplus/operations/crop.hpp"
#include "meshioplusplus/operations/data_average.hpp"
#include "meshioplusplus/operations/adjacency.hpp"
#include "meshioplusplus/operations/coordinates.hpp"
#include "meshioplusplus/operations/geodesic.hpp"
#include "meshioplusplus/operations/intrinsic_delaunay.hpp"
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
#include "meshioplusplus/operations/hull.hpp"
#include "meshioplusplus/operations/cast_rays.hpp"
#include "meshioplusplus/operations/filter_points.hpp"
#include "meshioplusplus/operations/subdivide_surface.hpp"
#include "meshioplusplus/operations/subsample_points.hpp"
#include "meshioplusplus/operations/units.hpp"
#include "meshioplusplus/operations/mesh_boolean.hpp"
#include "meshioplusplus/operations/surface_query.hpp"
#include "meshioplusplus/providers.hpp"
#include "meshioplusplus/detail/crs.hpp"
#include "meshioplusplus/operations/locate_points.hpp"
#include "meshioplusplus/operations/mass_properties.hpp"
#include "meshioplusplus/operations/point_normals.hpp"
#include "meshioplusplus/operations/recognize_holes.hpp"
#include "meshioplusplus/operations/reconstruct_surface.hpp"
#include "meshioplusplus/operations/remesh_quads.hpp"
#include "meshioplusplus/operations/cut.hpp"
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
#include "meshioplusplus/operations/decimate.hpp"
#include "meshioplusplus/operations/decimate_volume.hpp"
#include "meshioplusplus/operations/data_calc.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/operations/data_condition.hpp"
#include "meshioplusplus/operations/tensor_invariants.hpp"
#include "meshioplusplus/operations/data_info.hpp"
#include "meshioplusplus/operations/data_integrate.hpp"
#include "meshioplusplus/operations/data_manage.hpp"
#include "meshioplusplus/operations/diff.hpp"
#include "meshioplusplus/operations/interpolate.hpp"
#include "meshioplusplus/operations/merge.hpp"
#include "meshioplusplus/operations/merge_partitions.hpp"
#include "meshioplusplus/operations/partition.hpp"
#include "meshioplusplus/operations/pipeline.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "meshioplusplus/operations/quality.hpp"
#include "meshioplusplus/operations/refine.hpp"
#include "meshioplusplus/operations/reorder.hpp"
#include "meshioplusplus/operations/isosurface.hpp"
#include "meshioplusplus/operations/voxelize.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/octree.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "meshioplusplus/operations/octree_mesh.hpp"
#include "meshioplusplus/operations/error.hpp"
#include "meshioplusplus/operations/error_size.hpp"
#include "meshioplusplus/operations/gradient.hpp"
#include "meshioplusplus/operations/hessian.hpp"
#include "meshioplusplus/operations/slice.hpp"
#include "meshioplusplus/operations/smooth.hpp"
#include "meshioplusplus/operations/bake_texture.hpp"
#include "meshioplusplus/operations/detect.hpp"
#include "meshioplusplus/operations/sniff.hpp"
#include "meshioplusplus/operations/split.hpp"
#include "meshioplusplus/operations/stats.hpp"
#include "meshioplusplus/operations/ip_ops.hpp"
#include "meshioplusplus/operations/side_data.hpp"
#include "meshioplusplus/operations/subdivide.hpp"
#include "meshioplusplus/operations/surface.hpp"
#include "meshioplusplus/operations/transform.hpp"
#include "meshioplusplus/operations/boundary_layer.hpp"
#include "meshioplusplus/operations/extrude.hpp"
#include "meshioplusplus/operations/mirror.hpp"
#include "meshioplusplus/operations/tetrahedralize.hpp"
#include "meshioplusplus/operations/thickness.hpp"
#include "meshioplusplus/operations/tile.hpp"
#include "meshioplusplus/operations/deviation.hpp"
#include "meshioplusplus/operations/colorize.hpp"
#include "meshioplusplus/operations/project_to_cad.hpp"
#include "meshioplusplus/operations/undo_green.hpp"
#include "meshioplusplus/operations/mmg.hpp"
#include "meshioplusplus/operations/remesh.hpp"
#include "meshioplusplus/operations/remesh_volume.hpp"
#include "meshioplusplus/operations/optimize_volume.hpp"
#include "meshioplusplus/operations/adapt_surface.hpp"
#include "meshioplusplus/operations/adapt_volume.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/read_options.hpp"
#include "meshioplusplus/registry.hpp"
#include "meshioplusplus/skin.hpp"
#include "meshioplusplus/types.hpp"
#include "np_conversions.hpp"

namespace py = pybind11;

namespace meshioplusplus_py {

/**
 * @brief The thread-local stack of open provenance scopes bridged in from
 * Python (see `_provenance.scope` and the `provenance_scope_push`/`_pop`
 * bindings at the bottom of this file).
 *
 * Owning `unique_ptr`s so a pushed scope stays alive -- and its RAII
 * destructor therefore does NOT fire -- until the matching pop, at which
 * point popping the vector destroys it and its destructor restores the
 * previous C++-side state exactly as a directly-nested `ProvenanceScope`
 * would.
 */
inline std::vector<std::unique_ptr<meshioplusplus::detail::ProvenanceScope>>&
provenance_scope_stack() {
    thread_local std::vector<std::unique_ptr<meshioplusplus::detail::ProvenanceScope>> stack;
    return stack;
}

}  // namespace meshioplusplus_py

namespace {

meshioplusplus::RegionSelector core_region_selector(py::handle h,
                                                    meshioplusplus::RegionKind DefaultKind) {
    meshioplusplus::RegionSelector selector;
    selector.mKind = static_cast<std::int32_t>(DefaultKind);
    if (py::isinstance<py::str>(h)) {
        selector.mName = py::cast<std::string>(h);
        return selector;
    }
    if (!py::isinstance<py::dict>(h))
        throw py::type_error("meshio++: a region selector must be a name or a selector dictionary");
    const py::dict d = py::reinterpret_borrow<py::dict>(h);
    if (!d.contains("name"))
        throw py::value_error("meshio++: a region selector needs a 'name'");
    selector.mName = d["name"].cast<std::string>();
    if (d.contains("kind") && !d["kind"].is_none())
        selector.mKind = static_cast<std::int32_t>(
            meshioplusplus::region_kind_from_name(d["kind"].cast<std::string>()));
    if (d.contains("dim") && !d["dim"].is_none())
        selector.mDim = d["dim"].cast<std::int64_t>();
    if (d.contains("tag") && !d["tag"].is_none())
        selector.mTag = d["tag"].cast<std::int64_t>();
    return selector;
}

/** @brief `ghosts=` keyword -> `GhostPolicy` (`"keep"` / `"drop"`; anything else is a ValueError).
 */
meshioplusplus::GhostPolicy core_ghost_policy(const std::string& rGhosts) {
    if (rGhosts == "keep")
        return meshioplusplus::GhostPolicy::Keep;
    if (rGhosts == "drop")
        return meshioplusplus::GhostPolicy::Drop;
    // py::value_error, not std::invalid_argument: this runs inside guard_read,
    // which would otherwise report a bad keyword as a malformed file.
    throw py::value_error("meshio++: ghosts must be 'keep' or 'drop', got '" + rGhosts + "'");
}

/**
 * @brief Wraps a `*_read` binding so a parser's std:: exception leaves as ReadError.
 *
 * detail/read_guard.hpp has the reasoning. pybind11's own exceptions
 * (`py::value_error` for a bad keyword, `py::error_already_set` from a Python
 * callback, cast errors) pass through untouched: they describe the call, not
 * the file. Deduces the lambda's signature so pybind11 still sees the
 * argument types it needs for `py::arg` defaults.
 */
template <class TFn, class TRet, class... TArgs>
auto core_guard_read_impl(const char* pFormat, TFn fn, TRet (TFn::*)(TArgs...) const) {
    return [pFormat, fn = std::move(fn)](TArgs... args) -> TRet {
        try {
            // TArgs are the lambda's declared parameter types: forward moves the
            // by-value ones and passes the reference ones on as they were bound,
            // which std::move would not.
            return fn(std::forward<TArgs>(args)...);  // NOSONAR(cpp:S5417)
        } catch (const py::builtin_exception&) {
            throw;
        } catch (const py::error_already_set&) {
            throw;
        } catch (...) {
            meshioplusplus::detail::rethrow_as_read_error(pFormat);
        }
    };
}

template <class TFn>
auto guard_read(const char* pFormat, TFn fn) {
    return core_guard_read_impl(pFormat, std::move(fn), &TFn::operator());
}

/**
 * @brief Runs `fn` with the GIL released, so other Python threads run while
 * the core reads, writes or computes (roadmap 3.4.1).
 *
 * `fn` must not create, copy, destroy or call any Python object: convert the
 * arguments before it, build the result after it. Views `py_to_mesh` took
 * stay valid because their `PyMeshRefs` outlives the call. An exception
 * thrown inside re-acquires the GIL while it unwinds.
 *
 * The formats that reach HDF5, netCDF, ADIOS2, TecIO or gidpost -- libraries
 * that are not thread-safe -- serialise themselves on the core's library lock
 * (`detail/library_lock.hpp`), so no binding needs to keep the GIL for them.
 * The lock is only ever taken with the GIL released, which is what keeps the
 * two from deadlocking; the one path back into Python from under it
 * (`gid_write_series`' callback) re-acquires the GIL itself.
 */
struct CoreCancelToken {
    std::atomic<bool> mCancelled{false};
};

struct CorePyProgressSlot {
    PyObject* mCallback = nullptr;
    std::shared_ptr<CoreCancelToken> mToken;
};

thread_local CorePyProgressSlot gCorePyProgress;

struct CoreNogilProgress {
    PyObject* mCallback = nullptr;
    std::chrono::steady_clock::time_point mLastSignalCheck;
    meshioplusplus::ProgressContext mCtx{};
};

inline bool core_nogil_progress_cb(double Fraction, const char* pStage, void* pUserData) {
    auto* pState = static_cast<CoreNogilProgress*>(pUserData);
    if (pState->mCallback != nullptr) {
        py::gil_scoped_acquire gil;
        if (PyErr_CheckSignals() != 0)
            return false;
        try {
            py::object res = py::reinterpret_borrow<py::object>(pState->mCallback)(
                Fraction, pStage ? pStage : "");
            if (py::isinstance<py::bool_>(res) && !res.cast<bool>())
                return false;
        } catch (py::error_already_set& e) {
            e.restore();
            return false;
        }
        return true;
    }
    const auto now = std::chrono::steady_clock::now();
    if (now - pState->mLastSignalCheck >= std::chrono::milliseconds(100)) {
        pState->mLastSignalCheck = now;
        py::gil_scoped_acquire gil;
        if (PyErr_CheckSignals() != 0)
            return false;
    }
    return true;
}

// A compressed-row operator as {rows, cols, indptr, indices, values, num_degenerate}.
py::dict core_operator_to_py(const meshioplusplus::MeshOperatorResult& rOperator) {
    const auto& r = rOperator;
    py::dict out;
    out["rows"] = r.mRows;
    out["cols"] = r.mCols;
    out["indptr"] = py::array_t<std::int64_t>(r.mIndptr.size(), r.mIndptr.data());
    out["indices"] = py::array_t<std::int64_t>(r.mIndices.size(), r.mIndices.data());
    out["values"] = py::array_t<double>(r.mValues.size(), r.mValues.data());
    out["num_degenerate"] = r.mNumDegenerate;
    return out;
}

template <class TFn>
decltype(auto) core_nogil(TFn&& fn) {
    CoreNogilProgress prog;
    prog.mCallback = gCorePyProgress.mCallback;
    prog.mLastSignalCheck = std::chrono::steady_clock::now();
    prog.mCtx.mCancel = gCorePyProgress.mToken ? &gCorePyProgress.mToken->mCancelled : nullptr;
    prog.mCtx.mCallback = &core_nogil_progress_cb;
    prog.mCtx.mUserData = &prog;
    const bool already_set = meshioplusplus::current_progress_context() != nullptr;
    meshioplusplus::ScopedProgressContext guard(
        already_set ? meshioplusplus::current_progress_context() : &prog.mCtx);
    py::gil_scoped_release release;
    return std::forward<TFn>(fn)();
}

/**
 * @brief A Python mesh converted by `py_to_mesh`, with the `PyMeshRefs` that
 * keep its views alive.
 *
 * `mRefs` is declared first, so it is filled before `mMesh` is built and
 * destroyed after it. Keep the result in a named object and take references to
 * its members (`auto in = core_mesh_in(pymesh); auto& cpp = in.mMesh;`), not a
 * structured binding: see the note on `core_mesh_in`.
 */
struct CoreMeshIn {
    meshioplusplus_py::PyMeshRefs mRefs;
    meshioplusplus::Mesh mMesh;

    CoreMeshIn(py::handle pymesh, bool allow_ragged, bool lenient_field_data)
        : mMesh(meshioplusplus_py::py_to_mesh(pymesh, mRefs, lenient_field_data, allow_ragged)) {}
};

/// `py_to_mesh(pymesh, refs, lenient_field_data, allow_ragged)` with its refs held alongside.
/// Bind the result to a named object and take references to its members, never
/// to a structured binding: a lambda nested in a binding's scope may capture it,
/// and MSVC hits an internal compiler error on a structured binding captured by a
/// nested lambda (it did at `medit_sol_read_into`).
CoreMeshIn core_mesh_in(py::handle pymesh, bool allow_ragged = false,
                        bool lenient_field_data = false) {
    return CoreMeshIn(pymesh, allow_ragged, lenient_field_data);
}

/// The steps of a sequence read by a Python callable, `read(index) -> mesh`.
/// The core calls it with the GIL released, one step at a time.
meshioplusplus::SnapshotSource core_snapshots(const std::vector<double>& rTimes,
                                              py::function Read) {
    meshioplusplus::SnapshotSource out;
    out.mNumSteps = rTimes.size();
    out.mTimes = rTimes;
    out.mVisit = [Read = std::move(Read)](
                     std::size_t Index,
                     const std::function<void(const meshioplusplus::Mesh&)>& rUse) {
        py::gil_scoped_acquire gil;
        py::object pymesh = Read(Index);
        auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
        py::gil_scoped_release release;
        rUse(cpp_in.mMesh);
    };
    return out;
}

// --------------------------------------------------------------------------
// The software rasterizer (operations/render.hpp). Options travel as dicts
// with snake_case keys, the names of the Python API; an unknown key is an
// error naming the ones that exist, so a typo never silently does nothing.
// --------------------------------------------------------------------------

meshioplusplus::RenderColor render_py_color(py::handle h, const char* pKey) {
    const std::vector<int> v = py::cast<std::vector<int>>(h);
    if (v.size() != 3 && v.size() != 4)
        throw std::invalid_argument(std::string("meshio++: render: ") + pKey +
                                    " must be (r, g, b) or (r, g, b, a) with values 0-255");
    meshioplusplus::RenderColor c = {0, 0, 0, 255};
    for (std::size_t k = 0; k < v.size(); ++k) {
        if (v[k] < 0 || v[k] > 255)
            throw std::invalid_argument(std::string("meshio++: render: ") + pKey +
                                        " values must lie in 0-255");
        c[k] = static_cast<std::uint8_t>(v[k]);
    }
    return c;
}

void render_py_unknown(const py::dict& rD, const std::vector<std::string>& rKnown,
                       const char* pWhat) {
    for (auto item : rD) {
        const std::string key = py::cast<std::string>(item.first);
        if (std::find(rKnown.begin(), rKnown.end(), key) == rKnown.end()) {
            std::string names;
            for (const std::string& k : rKnown)
                names += (names.empty() ? "" : ", ") + k;
            throw std::invalid_argument("meshio++: render: unknown " + std::string(pWhat) +
                                        " option '" + key + "' (expected one of: " + names + ")");
        }
    }
}

meshioplusplus::RenderOptions render_py_options(const py::dict& rD) {
    render_py_unknown(rD,
                      {"width",
                       "height",
                       "pixel_aspect",
                       "supersample",
                       "azimuth",
                       "elevation",
                       "roll",
                       "view",
                       "projection",
                       "fov",
                       "zoom",
                       "pan",
                       "shading",
                       "two_sided",
                       "ambient",
                       "light_dir",
                       "split_angle",
                       "edges",
                       "feature_angle",
                       "edge_color",
                       "fill_color",
                       "line_color",
                       "background",
                       "point_radius",
                       "color_by",
                       "component",
                       "cmap",
                       "vmin",
                       "vmax",
                       "nan_color",
                       "colorbar",
                       "axes",
                       "scale_bar",
                       "reduce",
                       "expr",
                       "clip",
                       "symmetric",
                       "scale",
                       "scale_threshold",
                       "categorical",
                       "color_regions",
                       "category_edges",
                       "isolines",
                       "iso_levels",
                       "iso_color",
                       "vectors",
                       "vector_count",
                       "vector_length",
                       "vector_color",
                       "warp",
                       "warp_scale",
                       "warp_outline",
                       "outline_color",
                       "diagnostic",
                       "quality_metric",
                       "cutaway",
                       "cutaway_tint",
                       "streamlines",
                       "stream_seeds",
                       "stream_length",
                       "stream_color",
                       "theme",
                       "scanlines",
                       "bloom",
                       "fringe",
                       "grid_floor",
                       "theme_phase"},
                      "render");
    meshioplusplus::RenderOptions o;
    auto get = [&](const char* pKey) -> py::object {
        return rD.contains(pKey) ? py::reinterpret_borrow<py::object>(rD[pKey]) : py::none();
    };
    py::object v;
    if (!(v = get("width")).is_none())
        o.mWidth = v.cast<int>();
    if (!(v = get("height")).is_none())
        o.mHeight = v.cast<int>();
    if (!(v = get("pixel_aspect")).is_none())
        o.mPixelAspect = v.cast<double>();
    if (!(v = get("supersample")).is_none())
        o.mSupersample = v.cast<int>();
    if (!(v = get("azimuth")).is_none())
        o.mAzimuth = v.cast<double>();
    if (!(v = get("elevation")).is_none())
        o.mElevation = v.cast<double>();
    if (!(v = get("roll")).is_none())
        o.mRoll = v.cast<double>();
    if (!(v = get("view")).is_none())
        o.mView = v.cast<std::string>();
    if (!(v = get("projection")).is_none()) {
        const std::string name = v.cast<std::string>();
        if (name == "orthographic")
            o.mProjection = meshioplusplus::RenderProjection::Orthographic;
        else if (name == "perspective")
            o.mProjection = meshioplusplus::RenderProjection::Perspective;
        else
            throw std::invalid_argument(
                "meshio++: render: projection must be 'orthographic' or 'perspective', not '" +
                name + "'");
    }
    if (!(v = get("fov")).is_none())
        o.mFovDeg = v.cast<double>();
    if (!(v = get("zoom")).is_none())
        o.mZoom = v.cast<double>();
    if (!(v = get("pan")).is_none()) {
        const std::vector<double> pan = v.cast<std::vector<double>>();
        if (pan.size() != 2)
            throw std::invalid_argument("meshio++: render: pan must be (x, y)");
        o.mPanX = pan[0];
        o.mPanY = pan[1];
    }
    if (!(v = get("shading")).is_none()) {
        const std::string name = v.cast<std::string>();
        if (name == "none")
            o.mShading = meshioplusplus::RenderShading::None;
        else if (name == "flat")
            o.mShading = meshioplusplus::RenderShading::Flat;
        else if (name == "smooth")
            o.mShading = meshioplusplus::RenderShading::Smooth;
        else
            throw std::invalid_argument(
                "meshio++: render: shading must be 'none', 'flat' or 'smooth', not '" + name + "'");
    }
    if (!(v = get("two_sided")).is_none())
        o.mTwoSided = v.cast<bool>();
    if (!(v = get("ambient")).is_none())
        o.mAmbient = v.cast<double>();
    if (!(v = get("light_dir")).is_none()) {
        const std::vector<double> d = v.cast<std::vector<double>>();
        if (d.size() != 3)
            throw std::invalid_argument("meshio++: render: light_dir must be (x, y, z)");
        o.mLightDir = {d[0], d[1], d[2]};
    }
    if (!(v = get("split_angle")).is_none())
        o.mSplitAngle = v.cast<double>();
    if (!(v = get("edges")).is_none()) {
        const std::string name = v.cast<std::string>();
        if (name == "none")
            o.mEdges = meshioplusplus::RenderEdges::None;
        else if (name == "all")
            o.mEdges = meshioplusplus::RenderEdges::All;
        else if (name == "feature")
            o.mEdges = meshioplusplus::RenderEdges::Feature;
        else
            throw std::invalid_argument(
                "meshio++: render: edges must be 'none', 'all' or 'feature', not '" + name + "'");
    }
    if (!(v = get("feature_angle")).is_none())
        o.mFeatureAngle = v.cast<double>();
    if (!(v = get("edge_color")).is_none())
        o.mEdgeColor = render_py_color(v, "edge_color");
    if (!(v = get("fill_color")).is_none())
        o.mFillColor = render_py_color(v, "fill_color");
    if (!(v = get("line_color")).is_none())
        o.mLineColor = render_py_color(v, "line_color");
    if (!(v = get("background")).is_none())
        o.mBackground = render_py_color(v, "background");
    if (!(v = get("point_radius")).is_none())
        o.mPointRadius = v.cast<double>();
    if (!(v = get("color_by")).is_none())
        o.mColorBy = v.cast<std::string>();
    if (!(v = get("component")).is_none())
        o.mComponent = v.cast<int>();
    if (!(v = get("cmap")).is_none())
        o.mCmap = v.cast<std::string>();
    if (!(v = get("vmin")).is_none())
        o.mVMin = v.cast<double>();
    if (!(v = get("vmax")).is_none())
        o.mVMax = v.cast<double>();
    if (!(v = get("nan_color")).is_none())
        o.mNanColor = render_py_color(v, "nan_color");
    if (!(v = get("colorbar")).is_none())
        o.mColorbar = v.cast<bool>();
    if (!(v = get("axes")).is_none())
        o.mAxes = v.cast<bool>();
    if (!(v = get("scale_bar")).is_none())
        o.mScaleBar = v.cast<bool>();
    if (!(v = get("reduce")).is_none())
        o.mReduce = v.cast<std::string>();
    if (!(v = get("expr")).is_none())
        o.mExpr = v.cast<std::string>();
    if (!(v = get("clip")).is_none()) {
        const std::vector<py::object> clip = v.cast<std::vector<py::object>>();
        if (clip.size() != 2)
            throw std::invalid_argument(
                "meshio++: render: clip must be (low, high) percentiles; "
                "use None for either end");
        if (!clip[0].is_none())
            o.mClipLow = clip[0].cast<double>();
        if (!clip[1].is_none())
            o.mClipHigh = clip[1].cast<double>();
    }
    if (!(v = get("symmetric")).is_none())
        o.mSymmetric = v.cast<bool>();
    if (!(v = get("scale")).is_none()) {
        const std::string name = v.cast<std::string>();
        if (name == "linear")
            o.mScale = meshioplusplus::RenderScale::Linear;
        else if (name == "log")
            o.mScale = meshioplusplus::RenderScale::Log;
        else if (name == "symlog")
            o.mScale = meshioplusplus::RenderScale::Symlog;
        else
            throw std::invalid_argument(
                "meshio++: render: scale must be 'linear', 'log' or 'symlog', not '" + name + "'");
    }
    if (!(v = get("scale_threshold")).is_none())
        o.mScaleThreshold = v.cast<double>();
    if (!(v = get("categorical")).is_none())
        o.mCategorical = v.cast<bool>();
    if (!(v = get("color_regions")).is_none())
        o.mColorRegions = v.cast<bool>();
    if (!(v = get("category_edges")).is_none())
        o.mCategoryEdges = v.cast<bool>();
    if (!(v = get("isolines")).is_none())
        o.mIsolines = v.cast<std::int32_t>();
    if (!(v = get("iso_levels")).is_none())
        o.mIsoLevels = v.cast<std::vector<double>>();
    if (!(v = get("iso_color")).is_none())
        o.mIsoColor = render_py_color(v, "iso_color");
    if (!(v = get("vectors")).is_none())
        o.mVectors = v.cast<std::string>();
    if (!(v = get("vector_count")).is_none())
        o.mVectorCount = v.cast<std::int32_t>();
    if (!(v = get("vector_length")).is_none())
        o.mVectorLength = v.cast<double>();
    if (!(v = get("vector_color")).is_none())
        o.mVectorColor = render_py_color(v, "vector_color");
    if (!(v = get("warp")).is_none())
        o.mWarp = v.cast<std::string>();
    if (!(v = get("warp_scale")).is_none())
        o.mWarpScale = v.cast<double>();
    if (!(v = get("warp_outline")).is_none())
        o.mWarpOutline = v.cast<bool>();
    if (!(v = get("outline_color")).is_none())
        o.mOutlineColor = render_py_color(v, "outline_color");
    if (!(v = get("diagnostic")).is_none()) {
        const std::string name = v.cast<std::string>();
        static const std::pair<const char*, meshioplusplus::RenderDiagnostic> table[] = {
            {"none", meshioplusplus::RenderDiagnostic::None},
            {"quality", meshioplusplus::RenderDiagnostic::Quality},
            {"inverted", meshioplusplus::RenderDiagnostic::Inverted},
            {"degenerate", meshioplusplus::RenderDiagnostic::Degenerate},
            {"orientation", meshioplusplus::RenderDiagnostic::Orientation},
            {"free_edges", meshioplusplus::RenderDiagnostic::FreeEdges},
            {"edge_length", meshioplusplus::RenderDiagnostic::EdgeLength}};
        bool found = false;
        for (const auto& e : table)
            if (name == e.first) {
                o.mDiagnostic = e.second;
                found = true;
            }
        if (!found)
            throw std::invalid_argument(
                "meshio++: render: diagnostic must be one of none, quality, inverted, degenerate, "
                "orientation, free_edges, edge_length; not '" +
                name + "'");
    }
    if (!(v = get("quality_metric")).is_none())
        o.mQualityMetric = v.cast<std::string>();
    if (!(v = get("cutaway")).is_none()) {
        for (py::handle item : v) {
            const std::vector<double> six = py::cast<std::vector<double>>(item);
            if (six.size() != 6)
                throw std::invalid_argument(
                    "meshio++: render: each cutaway is six numbers: a point, then the normal of "
                    "the side kept");
            meshioplusplus::RenderCutaway plane;
            plane.mPoint = {six[0], six[1], six[2]};
            plane.mNormal = {six[3], six[4], six[5]};
            o.mCutaways.push_back(plane);
        }
    }
    if (!(v = get("cutaway_tint")).is_none())
        o.mCutawayTint = render_py_color(v, "cutaway_tint");
    if (!(v = get("streamlines")).is_none())
        o.mStreamlines = v.cast<std::string>();
    if (!(v = get("stream_seeds")).is_none())
        o.mStreamSeeds = v.cast<std::int32_t>();
    if (!(v = get("stream_length")).is_none())
        o.mStreamLength = v.cast<double>();
    if (!(v = get("stream_color")).is_none())
        o.mStreamColor = render_py_color(v, "stream_color");
    if (!(v = get("theme")).is_none()) {
        const std::string name = v.cast<std::string>();
        if (name == "synthwave")
            o.mTheme = meshioplusplus::RenderTheme::Synthwave;
        else if (name == "none")
            o.mTheme = meshioplusplus::RenderTheme::None;
        else
            throw std::invalid_argument(
                "meshio++: render: theme must be one of none, synthwave; not '" + name + "'");
    }
    if (!(v = get("scanlines")).is_none())
        o.mScanlines = v.cast<bool>();
    if (!(v = get("bloom")).is_none())
        o.mBloom = v.cast<bool>();
    if (!(v = get("fringe")).is_none())
        o.mFringe = v.cast<bool>();
    if (!(v = get("grid_floor")).is_none())
        o.mGridFloor = v.cast<bool>();
    if (!(v = get("theme_phase")).is_none())
        o.mThemePhase = v.cast<std::int32_t>();
    return o;
}

meshioplusplus::TextOptions render_py_text(const py::dict& rD) {
    render_py_unknown(rD,
                      {"encoding", "color_depth", "format", "cols", "rows", "cell_aspect",
                       "cell_pixels", "tmux", "notes"},
                      "text");
    meshioplusplus::TextOptions t;
    if (rD.contains("encoding")) {
        const std::string name = py::cast<std::string>(rD["encoding"]);
        static const std::pair<const char*, meshioplusplus::TextEncoding> table[] = {
            {"halfblock", meshioplusplus::TextEncoding::HalfBlock},
            {"quadrant", meshioplusplus::TextEncoding::Quadrant},
            {"sextant", meshioplusplus::TextEncoding::Sextant},
            {"braille", meshioplusplus::TextEncoding::Braille},
            {"ascii", meshioplusplus::TextEncoding::Ascii},
            {"kitty", meshioplusplus::TextEncoding::Kitty},
            {"iterm2", meshioplusplus::TextEncoding::ITerm2},
            {"sixel", meshioplusplus::TextEncoding::Sixel}};
        bool found = false;
        for (const auto& e : table)
            if (name == e.first) {
                t.mEncoding = e.second;
                found = true;
            }
        if (!found)
            throw std::invalid_argument(
                "meshio++: render: encoding must be one of halfblock, quadrant, sextant, "
                "braille, ascii, kitty, iterm2, sixel; not '" +
                name + "'");
    }
    if (rD.contains("color_depth")) {
        const std::string name = py::cast<std::string>(rD["color_depth"]);
        if (name == "truecolor")
            t.mDepth = meshioplusplus::ColorDepth::TrueColor;
        else if (name == "256")
            t.mDepth = meshioplusplus::ColorDepth::Palette256;
        else if (name == "16")
            t.mDepth = meshioplusplus::ColorDepth::Ansi16;
        else if (name == "mono")
            t.mDepth = meshioplusplus::ColorDepth::Mono;
        else
            throw std::invalid_argument(
                "meshio++: render: color_depth must be 'truecolor', '256', '16' or 'mono', not '" +
                name + "'");
    }
    if (rD.contains("format")) {
        const std::string name = py::cast<std::string>(rD["format"]);
        if (name == "ansi")
            t.mFormat = meshioplusplus::TextFormat::Ansi;
        else if (name == "plain")
            t.mFormat = meshioplusplus::TextFormat::Plain;
        else if (name == "html")
            t.mFormat = meshioplusplus::TextFormat::Html;
        else
            throw std::invalid_argument(
                "meshio++: render: format must be 'ansi', 'plain' or 'html', not '" + name + "'");
    }
    if (rD.contains("cols"))
        t.mCols = py::cast<int>(rD["cols"]);
    if (rD.contains("rows"))
        t.mRows = py::cast<int>(rD["rows"]);
    if (rD.contains("cell_aspect"))
        t.mCellAspect = py::cast<double>(rD["cell_aspect"]);
    if (rD.contains("cell_pixels")) {
        const std::vector<int> px = py::cast<std::vector<int>>(rD["cell_pixels"]);
        if (px.size() != 2)
            throw std::invalid_argument("meshio++: render: cell_pixels must be (width, height)");
        t.mCellPixelWidth = px[0];
        t.mCellPixelHeight = px[1];
    }
    if (rD.contains("tmux"))
        t.mTmuxPassthrough = py::cast<bool>(rD["tmux"]);
    if (rD.contains("notes"))
        t.mNotes = py::cast<bool>(rD["notes"]);
    return t;
}

meshioplusplus::SnapshotOptions render_py_snapshot(const py::dict& rD) {
    render_py_unknown(rD, {"png_compress", "cast_frames", "cast_fps", "cast_degrees"}, "snapshot");
    meshioplusplus::SnapshotOptions s;
    if (rD.contains("png_compress"))
        s.mPngCompress = py::cast<int>(rD["png_compress"]);
    if (rD.contains("cast_frames"))
        s.mCastFrames = py::cast<int>(rD["cast_frames"]);
    if (rD.contains("cast_fps"))
        s.mCastFps = py::cast<double>(rD["cast_fps"]);
    if (rD.contains("cast_degrees"))
        s.mCastDegrees = py::cast<double>(rD["cast_degrees"]);
    return s;
}

// A frame from an (H, W, 4) uint8 array (C-contiguous after the cast).
meshioplusplus::Frame render_py_frame(
    py::array_t<std::uint8_t, py::array::c_style | py::array::forcecast> rImage,
    const std::vector<std::string>& rNotes) {
    if (rImage.ndim() != 3 || rImage.shape(2) != 4 || rImage.shape(0) <= 0 || rImage.shape(1) <= 0)
        throw std::invalid_argument("meshio++: render: an image must be an (H, W, 4) uint8 array");
    meshioplusplus::Frame f;
    f.mHeight = static_cast<int>(rImage.shape(0));
    f.mWidth = static_cast<int>(rImage.shape(1));
    f.mRgba.assign(rImage.data(), rImage.data() + rImage.size());
    f.mCellIds.assign(static_cast<std::size_t>(f.mWidth) * static_cast<std::size_t>(f.mHeight), -1);
    f.mNotes = rNotes;
    return f;
}

py::dict render_py_result(meshioplusplus::Frame&& rFrame) {
    const py::ssize_t h = rFrame.mHeight;
    const py::ssize_t w = rFrame.mWidth;
    py::array_t<std::uint8_t> image({h, w, static_cast<py::ssize_t>(4)});
    std::copy(rFrame.mRgba.begin(), rFrame.mRgba.end(), image.mutable_data());
    py::array_t<std::int64_t> ids({h, w});
    std::copy(rFrame.mCellIds.begin(), rFrame.mCellIds.end(), ids.mutable_data());
    py::dict out;
    out["image"] = image;
    out["cell_ids"] = ids;
    out["colored"] = rFrame.mColored;
    out["vmin"] = rFrame.mColored ? py::object(py::float_(rFrame.mVMin)) : py::object(py::none());
    out["vmax"] = rFrame.mColored ? py::object(py::float_(rFrame.mVMax)) : py::object(py::none());
    out["notes"] = rFrame.mNotes;
    return out;
}

/**
 * @brief Deleter for the time-series writer classes: destroys the writer with
 * the GIL released, because its destructor finalizes the file under the
 * library lock and must not wait for it while holding the GIL.
 *
 * Skipped while the interpreter finalizes, when the thread state is going away.
 */
struct CoreNogilDelete {
    template <class T>
    void operator()(T* pPtr) const {
        if (!pPtr)
            return;
#if PY_VERSION_HEX >= 0x030D0000
        const bool finalizing = Py_IsFinalizing();
#else
        const bool finalizing = _Py_IsFinalizing();
#endif
        if (!finalizing && PyGILState_Check()) {
            py::gil_scoped_release release;
            delete pPtr;
        } else {
            delete pPtr;
        }
    }
};

template <class T>
using CoreNogilPtr = std::unique_ptr<T, CoreNogilDelete>;

/**
 * @brief Build a `ReadOptions` from the reader bindings' keyword arguments.
 *
 * `arrays=None` means every array; an empty list means none. Passing them
 * through as `std::optional` keeps that distinction intact -- collapsing it
 * would make `arrays=[]` silently mean "everything".
 */
meshioplusplus::ReadOptions core_read_options(bool points_only, const py::object& rArrays,
                                              int time_step = 0,
                                              const py::object& rPiece = py::none(),
                                              bool lenient = false,
                                              const std::string& rGhosts = "keep") {
    meshioplusplus::ReadOptions opts;
    opts.mPointsOnly = points_only;
    opts.mTimeStep = time_step;
    opts.mLenient = lenient;
    opts.mGhosts = core_ghost_policy(rGhosts);
    if (!rPiece.is_none()) {
        opts.mPiece = rPiece.cast<std::int64_t>();
        opts.mPieceSet = true;
    }
    if (!rArrays.is_none())
        opts.mDataArrays = rArrays.cast<std::vector<std::string>>();
    return opts;
}

/** @brief `--codec` / `compression=` name -> VtkCodec. */
meshioplusplus::detail::VtkCodec core_codec_from_name(const std::string& rName) {
    using meshioplusplus::detail::VtkCodec;
    if (rName.empty() || rName == "none")
        return VtkCodec::None;
    if (rName == "zlib")
        return VtkCodec::Zlib;
    if (rName == "lz4")
        return VtkCodec::LZ4;
    if (rName == "zstd")
        return VtkCodec::ZSTD;
    if (rName == "lzma")
        return VtkCodec::LZMA;
    throw meshioplusplus::WriteError("meshio++: unknown codec '" + rName +
                                     "' (expected zlib, lz4, zstd, lzma or none)");
}

/// Binds `pName(path, mesh)` (positional, no keywords): the mesh converted
/// rectangular, then `write_fn(path, mesh)` with the GIL released.
template <class TWrite>
void core_def_write(py::module_& rM, const char* pName, TWrite write_fn) {
    rM.def(pName, [write_fn](const std::string& path, py::object pymesh) {
        meshioplusplus_py::PyMeshRefs refs;
        core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
            return write_fn(path, mesh);
        });
    });
}

/// Binds `pName(path)` (positional, no keywords): `read_fn(path)` with the GIL
/// released, guarded by `guard_read(pFormat, ...)`, returned as a Python mesh.
template <class TRead>
void core_def_read(py::module_& rM, const char* pName, const char* pFormat, TRead read_fn) {
    rM.def(pName, guard_read(pFormat, [read_fn](const std::string& path) {
               return meshioplusplus_py::mesh_to_py(core_nogil([&] { return read_fn(path); }));
           }));
}

/// Binds `pName(path, mesh, binary=True, codec="zlib")`: the mesh converted
/// (ragged when `allow_ragged`), then `write_fn(path, mesh, binary, codec)`
/// with the GIL released.
template <class TWrite>
void core_def_write_codec(py::module_& rM, const char* pName, bool allow_ragged, TWrite write_fn) {
    rM.def(
        pName,
        [write_fn, allow_ragged](const std::string& path, py::object pymesh, bool binary,
                                 const std::string& codec) {
            auto cpp_in = core_mesh_in(pymesh, allow_ragged);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            core_nogil([&] { return write_fn(path, cpp, binary, core_codec_from_name(codec)); });
        },
        py::arg("path"), py::arg("mesh"), py::arg("binary") = true, py::arg("codec") = "zlib");
}

/// Binds `pName(path, mesh, binary, flag)` (positional, no keywords): the mesh
/// converted (ragged when `allow_ragged`), then `write_fn(path, mesh, binary,
/// flag)` with the GIL released.
template <class TWrite>
void core_def_write_flags(py::module_& rM, const char* pName, bool allow_ragged, TWrite write_fn) {
    rM.def(pName, [write_fn, allow_ragged](const std::string& path, py::object pymesh, bool binary,
                                           bool flag) {
        auto cpp_in = core_mesh_in(pymesh, allow_ragged);
        [[maybe_unused]] auto& refs = cpp_in.mRefs;
        auto& cpp = cpp_in.mMesh;
        core_nogil([&] { return write_fn(path, cpp, binary, flag); });
    });
}

/// Binds `pName(path, points_only=False, arrays=None)`: `read_fn(path, opts)`
/// with the GIL released, guarded by `guard_read(pFormat, ...)`.
template <class TRead>
void core_def_read_options(py::module_& rM, const char* pName, const char* pFormat, TRead read_fn) {
    rM.def(pName,
           guard_read(pFormat,
                      [read_fn](const std::string& path, bool points_only, py::object arrays) {
                          return meshioplusplus_py::mesh_to_py(
                              core_nogil([&, opts = core_read_options(points_only, arrays)] {
                                  return read_fn(path, opts);
                              }));
                      }),
           py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none());
}

/// `core_def_read_options` for a format whose files are several pieces:
/// `pName(path, points_only=False, arrays=None, piece=None)`.
template <class TRead>
void core_def_read_piece(py::module_& rM, const char* pName, const char* pFormat, TRead read_fn) {
    rM.def(
        pName,
        guard_read(pFormat,
                   [read_fn](const std::string& path, bool points_only, py::object arrays,
                             py::object piece) {
                       return meshioplusplus_py::mesh_to_py(core_nogil(
                           [&, opts = core_read_options(points_only, arrays, 0, piece, false,
                                                        "keep")] { return read_fn(path, opts); }));
                   }),
        py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
        py::arg("piece") = py::none());
}

/// Binds a VTK XML format's `<fmt>_write_codec`, `<fmt>_write` and `<fmt>_read`,
/// in that order; the reader takes `piece` when @p pieces. `pFormat` must be a string literal:
/// `guard_read` keeps it.
template <class TWriteCodec, class TWrite, class TRead>
void core_def_vtk_xml(py::module_& rM, const char* pFormat, bool allow_ragged,
                      TWriteCodec write_codec_fn, TWrite write_fn, TRead read_fn,
                      bool pieces = false) {
    const std::string name(pFormat);
    core_def_write_codec(rM, (name + "_write_codec").c_str(), allow_ragged, write_codec_fn);
    core_def_write_flags(rM, (name + "_write").c_str(), allow_ragged, write_fn);
    if (pieces)
        core_def_read_piece(rM, (name + "_read").c_str(), pFormat, read_fn);
    else
        core_def_read_options(rM, (name + "_read").c_str(), pFormat, read_fn);
}

/// Binds `pName(args...)` to a function that builds a mesh from plain
/// arguments (the primitives): `fn(args...)` with the GIL released, the result
/// converted. The parameter types are `fn`'s, so the Python signature follows
/// them; `extra` is the `py::arg` list.
template <class... TArgs, class... TExtra>
void core_def_mesh_fn(py::module_& rM, const char* pName, meshioplusplus::Mesh (*fn)(TArgs...),
                      const TExtra&... extra) {
    rM.def(
        pName,
        [fn](TArgs... args) {
            return meshioplusplus_py::mesh_to_py(core_nogil([&] { return fn(args...); }));
        },
        extra...);
}

/// Adds a step-by-step series writer's `write(time, mesh)`, `num_steps()` and
/// `finalize()` -- the interface every `<Format>SeriesWriter` that takes a whole
/// mesh per step shares -- and returns the class, so its other methods chain on.
template <class TWriter>
py::class_<TWriter> core_def_step_writer(py::class_<TWriter> cls) {
    cls.def(
           "write",
           [](TWriter& rSelf, double time, py::object pymesh) {
               meshioplusplus_py::PyMeshRefs refs;
               rSelf.Write(time, meshioplusplus_py::py_to_mesh(pymesh, refs));
           },
           py::arg("time"), py::arg("mesh"))
        .def("num_steps", &TWriter::NumSteps)
        .def("finalize", &TWriter::Finalize);
    return cls;
}

/// Binds a transient format's `<fmt>_read(path, points_only, arrays, time_step)`
/// and `<fmt>_time_values(path)`. `pFormat` must be a string literal:
/// `guard_read` keeps it.
template <class TRead, class TTimes>
void core_def_time_series_read(py::module_& rM, const char* pFormat, TRead read_fn,
                               TTimes times_fn) {
    const std::string name(pFormat);
    rM.def((name + "_read").c_str(),
           guard_read(pFormat,
                      [read_fn](const std::string& path, bool points_only, py::object arrays,
                                int time_step) {
                          return meshioplusplus_py::mesh_to_py(core_nogil(
                              [&, opts = core_read_options(points_only, arrays, time_step)] {
                                  return read_fn(path, opts);
                              }));
                      }),
           py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
           py::arg("time_step") = 0);
    rM.def((name + "_time_values").c_str(), [times_fn](const std::string& path) {
        return core_nogil([&] { return times_fn(path); });
    });
}

/// Adds `__enter__` and an `__exit__` that finalizes unconditionally, the
/// context-manager protocol of the multi-step writers (`ExodusTimeSeriesWriter`,
/// `XdmfTimeSeriesWriter`, `VtkhdfTimeSeriesWriter`). Returning False never
/// suppresses the body's exception; if Finalize() also fails, Python chains
/// the two. Returns the class so its definition ends here.
template <class TClass>
TClass core_def_finalizing_context(TClass cls) {
    using TWriter = typename TClass::type;
    cls.def("__enter__", [](py::object self) { return self; })
        .def("__exit__",
             [](TWriter& rSelf, const py::object&, const py::object&, const py::object&) {
                 core_nogil([&] { return rSelf.Finalize(); });
                 return false;
             });
    return cls;
}

/// A `name -> array` dict as a writer's `NamedArray`s, in dict order: float64
/// values, the components in the trailing dimension (the rule the rest of the
/// repo uses for a multi-component array).
template <class TNamedArray>
std::vector<TNamedArray> core_named_arrays(const py::dict& rSrc) {
    std::vector<TNamedArray> out;
    for (const auto& r_item : rSrc) {
        auto arr = py::array_t<double, py::array::c_style | py::array::forcecast>(
            py::reinterpret_borrow<py::object>(r_item.second));
        TNamedArray a;
        a.mName = py::cast<std::string>(r_item.first);
        a.mNumComponents =
            arr.ndim() >= 2 ? static_cast<std::size_t>(arr.shape(arr.ndim() - 1)) : 1u;
        a.mValues.assign(arr.data(), arr.data() + arr.size());
        out.push_back(std::move(a));
    }
    return out;
}

/// Binds a partitioned VTK XML format's `<fmt>_write_codec(path, mesh, binary,
/// codec, part_key)`, `<fmt>_write_pieces_codec(path, pieces, binary, codec)` and
/// `<fmt>_read(path, points_only, arrays, piece, ghosts)`, in that order: the
/// `.pvtu` and `.pvtp` bindings, which differ only in the functions bound.
/// `pFormat` must be a string literal: `guard_read` keeps it.
template <class TWriteCodec, class TWritePieces, class TRead>
void core_def_parallel_xml(py::module_& rM, const char* pFormat, TWriteCodec write_codec_fn,
                           TWritePieces write_pieces_fn, TRead read_fn) {
    const std::string name(pFormat);
    rM.def((name + "_write_codec").c_str(),
           [write_codec_fn](const std::string& path, py::object pymesh, bool binary,
                            const std::string& codec, const std::string& part_key) {
               auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
               [[maybe_unused]] auto& refs = cpp_in.mRefs;
               auto& cpp = cpp_in.mMesh;
               core_nogil([&] {
                   return write_codec_fn(path, cpp, binary, core_codec_from_name(codec), part_key);
               });
           },
           py::arg("path"), py::arg("mesh"), py::arg("binary") = true, py::arg("codec") = "zlib",
           py::arg("part_key") = meshioplusplus::kPvtuPartKey);

    rM.def((name + "_write_pieces_codec").c_str(),
           [write_pieces_fn](const std::string& path, py::list pieces, bool binary,
                             const std::string& codec) {
               meshioplusplus_py::PyMeshRefs refs;
               std::vector<meshioplusplus::Mesh> meshes;
               meshes.reserve(pieces.size());
               for (py::handle piece : pieces)
                   meshes.push_back(meshioplusplus_py::py_to_mesh(piece, refs,
                                                                  /*lenient_field_data=*/false,
                                                                  /*allow_ragged=*/true));
               std::vector<const meshioplusplus::Mesh*> ptrs;
               ptrs.reserve(meshes.size());
               for (const meshioplusplus::Mesh& piece : meshes)
                   ptrs.push_back(&piece);
               core_nogil([&] {
                   return write_pieces_fn(path, ptrs, binary, core_codec_from_name(codec));
               });
           },
           py::arg("path"), py::arg("pieces"), py::arg("binary") = true, py::arg("codec") = "zlib");

    rM.def(
        (name + "_read").c_str(),
        guard_read(pFormat,
                   [read_fn](const std::string& path, bool points_only, py::object arrays,
                             py::object piece, const std::string& ghosts) {
                       return meshioplusplus_py::mesh_to_py(core_nogil(
                           [&, opts = core_read_options(points_only, arrays, 0, piece, false,
                                                        ghosts)] { return read_fn(path, opts); }));
                   }),
        py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
        py::arg("piece") = py::none(), py::arg("ghosts") = "keep");
}

/** @brief `MeshMetadata` -> the dict shape the Python layer exposes. */
py::dict core_metadata_to_py(const meshioplusplus::MeshMetadata& rMeta) {
    py::list blocks;
    for (const meshioplusplus::CellBlockInfo& block : rMeta.mCellBlocks) {
        py::dict entry;
        entry["type"] = block.mType;
        entry["num_cells"] = block.mNumCells;
        entry["nodes_per_cell"] = block.mNodesPerCell;
        entry["ragged"] = block.mRagged;
        blocks.append(std::move(entry));
    }

    py::dict out;
    out["num_points"] = rMeta.mNumPoints;
    out["point_dim"] = rMeta.mPointDim;
    out["num_cells"] = rMeta.NumCells();
    out["cell_blocks"] = std::move(blocks);
    out["point_data_names"] = rMeta.mPointDataNames;
    out["cell_data_names"] = rMeta.mCellDataNames;
    out["field_data_names"] = rMeta.mFieldDataNames;
    out["fell_back_to_full_read"] = rMeta.mFellBackToFullRead;
    out["format"] = rMeta.mFormat;
    // Always present (empty for a format with no time concept), so a caller can
    // write `len(meta["time_values"])` without first testing for the key.
    out["time_values"] = rMeta.mTimeValues;
    // Always present too (empty on a native metadata path, or for a format
    // with no regions), so a caller can iterate without testing the key.
    py::list regions;
    for (const meshioplusplus::RegionSummary& r : rMeta.mRegions) {
        py::dict entry;
        entry["name"] = r.mName;
        entry["kind"] = std::string(meshioplusplus::region_kind_name(r.mKind));
        entry["dim"] = r.mDim;
        entry["tag"] = r.mTag;
        entry["num_entries"] = r.mNumEntries;
        regions.append(std::move(entry));
    }
    out["regions"] = std::move(regions);
    // Always present too (empty for a file carrying no block), matching
    // time_values/regions above, so a caller can iterate without a key test.
    out["provenance"] = rMeta.mProvenance;
    out["provenance_recognised"] = rMeta.mProvenanceRecognised;
    // Absent rather than None-valued when not computed, so callers must ask
    // for it explicitly instead of accidentally treating "not computed" as a
    // real box at the origin.
    if (rMeta.mHasBBox) {
        out["bbox_min"] = py::make_tuple(rMeta.mBBoxMin[0], rMeta.mBBoxMin[1], rMeta.mBBoxMin[2]);
        out["bbox_max"] = py::make_tuple(rMeta.mBBoxMax[0], rMeta.mBBoxMax[1], rMeta.mBBoxMax[2]);
    }
    return out;
}

// --- MdpaInfo <-> dict ------------------------------------------------------
// The MDPA side channel crosses as plain dicts/lists of numpy arrays: nothing
// here has a Python class of its own, and the pure-Python reference keeps its
// own (different) misc_data shape, which this deliberately does not imitate.

py::dict core_mdpa_value_to_py(const meshioplusplus::PropertyValue& rValue) {
    py::dict out;
    out["key"] = rValue.mKey;
    out["is_table"] = rValue.mIsTable;
    if (rValue.IsText() && !rValue.mIsTable) {
        out["text"] = rValue.mText;
        out["values"] = py::none();
    } else {
        out["text"] = py::none();
        out["values"] =
            meshioplusplus_py::numpy_from_ndarray(meshioplusplus::NDArray(rValue.mValues));
    }
    return out;
}

meshioplusplus::PropertyValue core_mdpa_value_from_py(py::handle rObj) {
    const py::dict d = py::cast<py::dict>(rObj);
    meshioplusplus::PropertyValue out;
    out.mKey = py::cast<std::string>(d["key"]);
    out.mIsTable = d.contains("is_table") && py::cast<bool>(d["is_table"]);
    if (d.contains("text") && !d["text"].is_none()) {
        out.mText = py::cast<std::string>(d["text"]);
        return out;
    }
    const auto arr =
        py::cast<py::array_t<double, py::array::c_style | py::array::forcecast>>(d["values"]);
    std::vector<std::size_t> shape(arr.shape(), arr.shape() + arr.ndim());
    if (shape.empty())
        shape = {1};
    out.mValues = meshioplusplus::NDArray(meshioplusplus::DType::Float64, shape);
    std::copy(arr.data(), arr.data() + arr.size(), out.mValues.As<double>());
    return out;
}

py::list core_mdpa_values_to_py(const std::vector<meshioplusplus::PropertyValue>& rValues) {
    py::list out;
    for (const auto& v : rValues)
        out.append(core_mdpa_value_to_py(v));
    return out;
}

std::vector<meshioplusplus::PropertyValue> core_mdpa_values_from_py(py::handle rObj) {
    std::vector<meshioplusplus::PropertyValue> out;
    if (!rObj.is_none())
        for (py::handle v : py::cast<py::sequence>(rObj))
            out.push_back(core_mdpa_value_from_py(v));
    return out;
}

py::array core_mdpa_ids_to_py(const std::vector<std::int64_t>& rIds) {
    return py::array_t<std::int64_t>(static_cast<py::ssize_t>(rIds.size()), rIds.data());
}

std::vector<std::int64_t> core_mdpa_ids_from_py(py::handle rObj) {
    if (rObj.is_none())
        return {};
    const auto arr =
        py::cast<py::array_t<std::int64_t, py::array::c_style | py::array::forcecast>>(rObj);
    return std::vector<std::int64_t>(arr.data(), arr.data() + arr.size());
}

/// `d.get(key)` as a handle, `None` when absent.
py::object core_dict_get(const py::dict& rDict, const char* pKey) {
    return rDict.contains(pKey) ? py::object(rDict[pKey]) : py::object(py::none());
}

py::dict core_mdpa_info_to_py(const meshioplusplus::MdpaInfo& rInfo) {
    py::dict out;
    py::list props;
    for (const auto& ps : rInfo.mProperties) {
        py::dict p;
        p["id"] = ps.mId;
        p["values"] = core_mdpa_values_to_py(ps.mValues);
        props.append(p);
    }
    out["properties"] = props;
    py::list names;
    for (const auto& en : rInfo.mEntityNames)
        names.append(py::make_tuple(en.mName, en.mIsCondition));
    out["entity_names"] = names;
    out["skipped"] = rInfo.mSkippedConstructs;
    out["model_part_data"] = core_mdpa_values_to_py(rInfo.mModelPartData);
    out["tables"] = core_mdpa_values_to_py(rInfo.mTables);
    py::list geos;
    for (const auto& g : rInfo.mGeometries) {
        py::dict d;
        d["name"] = g.mName;
        d["type"] = g.mType;
        d["conn"] = meshioplusplus_py::numpy_from_ndarray(meshioplusplus::NDArray(g.mConn));
        d["ids"] = core_mdpa_ids_to_py(g.mIds);
        geos.append(d);
    }
    out["geometries"] = geos;
    py::list meshes;
    for (const auto& mb : rInfo.mMeshBlocks) {
        py::dict d;
        d["id"] = mb.mId;
        d["data"] = core_mdpa_values_to_py(mb.mData);
        d["nodes"] = core_mdpa_ids_to_py(mb.mNodes);
        d["element_ids"] = core_mdpa_ids_to_py(mb.mElementIds);
        d["condition_ids"] = core_mdpa_ids_to_py(mb.mConditionIds);
        meshes.append(d);
    }
    out["mesh_blocks"] = meshes;
    py::list smps;
    for (const auto& smp : rInfo.mSubModelParts) {
        py::dict d;
        d["name"] = smp.mName;
        d["data"] = core_mdpa_values_to_py(smp.mData);
        d["tables"] = core_mdpa_ids_to_py(smp.mTables);
        d["geometry_ids"] = core_mdpa_ids_to_py(smp.mGeometryIds);
        d["constraint_ids"] = core_mdpa_ids_to_py(smp.mConstraintIds);
        smps.append(d);
    }
    out["submodelparts"] = smps;
    py::list raws;
    for (const auto& r : rInfo.mRawBlocks) {
        py::dict d;
        d["header"] = r.mHeader;
        d["body"] = r.mBody;
        d["end"] = r.mEnd;
        raws.append(d);
    }
    out["raw_blocks"] = raws;
    return out;
}

meshioplusplus::MdpaInfo core_mdpa_info_from_py(const py::dict& rInfo) {
    meshioplusplus::MdpaInfo info;
    const py::object props = core_dict_get(rInfo, "properties");
    if (!props.is_none())
        for (py::handle h : py::cast<py::sequence>(props)) {
            const py::dict d = py::cast<py::dict>(h);
            meshioplusplus::PropertySet ps;
            ps.mId = py::cast<std::int64_t>(d["id"]);
            ps.mValues = core_mdpa_values_from_py(core_dict_get(d, "values"));
            info.mProperties.push_back(std::move(ps));
        }
    const py::object names = core_dict_get(rInfo, "entity_names");
    if (!names.is_none())
        for (py::handle h : py::cast<py::sequence>(names)) {
            const auto t = py::cast<py::sequence>(h);
            info.mEntityNames.push_back(
                meshioplusplus::MdpaEntityName{py::cast<std::string>(t[0]), py::cast<bool>(t[1])});
        }
    info.mModelPartData = core_mdpa_values_from_py(core_dict_get(rInfo, "model_part_data"));
    info.mTables = core_mdpa_values_from_py(core_dict_get(rInfo, "tables"));
    for (auto& t : info.mTables)
        t.mIsTable = true;
    const py::object geos = core_dict_get(rInfo, "geometries");
    if (!geos.is_none())
        for (py::handle h : py::cast<py::sequence>(geos)) {
            const py::dict d = py::cast<py::dict>(h);
            meshioplusplus::MdpaGeometryBlock g;
            const py::object name = core_dict_get(d, "name");
            g.mName = name.is_none() ? std::string() : py::cast<std::string>(name);
            g.mType = py::cast<std::string>(d["type"]);
            const auto conn =
                py::cast<py::array_t<std::int64_t, py::array::c_style | py::array::forcecast>>(
                    d["conn"]);
            if (conn.ndim() != 2)
                throw py::value_error("meshio++: an MDPA geometry's conn must be 2-D");
            g.mConn = meshioplusplus::NDArray(
                meshioplusplus::DType::Int64,
                {static_cast<std::size_t>(conn.shape(0)), static_cast<std::size_t>(conn.shape(1))});
            std::copy(conn.data(), conn.data() + conn.size(), g.mConn.As<std::int64_t>());
            g.mIds = core_mdpa_ids_from_py(core_dict_get(d, "ids"));
            info.mGeometries.push_back(std::move(g));
        }
    const py::object meshes = core_dict_get(rInfo, "mesh_blocks");
    if (!meshes.is_none())
        for (py::handle h : py::cast<py::sequence>(meshes)) {
            const py::dict d = py::cast<py::dict>(h);
            meshioplusplus::MdpaMeshBlock mb;
            mb.mId = py::cast<std::int64_t>(d["id"]);
            mb.mData = core_mdpa_values_from_py(core_dict_get(d, "data"));
            mb.mNodes = core_mdpa_ids_from_py(core_dict_get(d, "nodes"));
            mb.mElementIds = core_mdpa_ids_from_py(core_dict_get(d, "element_ids"));
            mb.mConditionIds = core_mdpa_ids_from_py(core_dict_get(d, "condition_ids"));
            info.mMeshBlocks.push_back(std::move(mb));
        }
    const py::object smps = core_dict_get(rInfo, "submodelparts");
    if (!smps.is_none())
        for (py::handle h : py::cast<py::sequence>(smps)) {
            const py::dict d = py::cast<py::dict>(h);
            info.mSubModelParts.push_back(meshioplusplus::MdpaSubModelPart{
                py::cast<std::string>(d["name"]),
                core_mdpa_values_from_py(core_dict_get(d, "data")),
                core_mdpa_ids_from_py(core_dict_get(d, "tables")),
                core_mdpa_ids_from_py(core_dict_get(d, "geometry_ids")),
                core_mdpa_ids_from_py(core_dict_get(d, "constraint_ids"))});
        }
    const py::object raws = core_dict_get(rInfo, "raw_blocks");
    if (!raws.is_none())
        for (py::handle h : py::cast<py::sequence>(raws)) {
            const py::dict d = py::cast<py::dict>(h);
            info.mRawBlocks.push_back(meshioplusplus::MdpaRawBlock{
                py::cast<std::string>(d["header"]), py::cast<std::string>(d["body"]),
                py::cast<std::string>(d["end"])});
        }
    return info;
}

// ---------------------------------------------------------------------------
// BrepInfo <-> `mesh.info["brep"]` (see meshioplusplus/cad_json/_cad_json.py
// for the dict layout; both engines build it the same way).
// ---------------------------------------------------------------------------

[[noreturn]] void core_brep_bad(const std::string& rWhat) {
    throw py::value_error("mesh.info['brep']: " + rWhat);
}

py::object core_brep_key(py::handle d, const char* pKey) {
    if (!py::isinstance<py::dict>(d) || !d.cast<py::dict>().contains(pKey))
        core_brep_bad(std::string("missing '") + pKey + "'");
    return d.cast<py::dict>()[pKey];
}

meshioplusplus::NDArray core_brep_doubles(py::handle a, const char* pWhat) {
    auto arr = py::array_t<double, py::array::c_style | py::array::forcecast>::ensure(a);
    if (!arr)
        core_brep_bad(std::string("'") + pWhat + "' is not numeric");
    meshioplusplus::NDArray out = meshioplusplus_py::view_from_numpy(arr);
    out.MakeOwned();
    return out;
}

meshioplusplus::NDArray core_brep_ints(py::handle a, const char* pWhat) {
    auto src = py::array::ensure(a);
    if (!src || (src.size() && src.dtype().kind() != 'i' && src.dtype().kind() != 'u'))
        core_brep_bad(std::string("'") + pWhat + "' is not integer");
    auto arr = py::array_t<std::int64_t, py::array::c_style | py::array::forcecast>::ensure(src);
    meshioplusplus::NDArray out = meshioplusplus_py::view_from_numpy(arr);
    out.MakeOwned();
    return out;
}

std::vector<double> core_brep_vector(py::handle a, const char* pWhat) {
    const meshioplusplus::NDArray v = core_brep_doubles(a, pWhat);
    return std::vector<double>(v.As<double>(), v.As<double>() + v.Size());
}

py::array core_brep_array(const std::vector<double>& rV) {
    return py::array_t<double>(static_cast<py::ssize_t>(rV.size()), rV.data());
}

py::dict core_brep_curve_to_py(meshioplusplus::BrepCurve&& rC) {
    using meshioplusplus_py::numpy_from_ndarray;
    py::dict c;
    c["degree"] = rC.mDegree;
    c["knots"] = core_brep_array(rC.mKnots);
    c["reduced_knots"] = rC.mReducedKnots;
    c["rational"] = rC.mRational;
    c["control_points"] = numpy_from_ndarray(std::move(rC.mControlPoints));
    c["weights"] = numpy_from_ndarray(std::move(rC.mWeights));
    c["ids"] = numpy_from_ndarray(std::move(rC.mIds));
    c["active_range"] = py::cast(rC.mActiveRange);
    c["extra"] = rC.mExtra;
    return c;
}

meshioplusplus::BrepCurve core_brep_curve_from_py(py::handle d) {
    meshioplusplus::BrepCurve c;
    c.mDegree = py::cast<std::int32_t>(core_brep_key(d, "degree"));
    c.mKnots = core_brep_vector(core_brep_key(d, "knots"), "knots");
    c.mReducedKnots = py::cast<bool>(core_brep_key(d, "reduced_knots"));
    c.mRational = py::cast<bool>(core_brep_key(d, "rational"));
    c.mControlPoints = core_brep_doubles(core_brep_key(d, "control_points"), "control_points");
    c.mWeights = core_brep_doubles(core_brep_key(d, "weights"), "weights");
    c.mIds = core_brep_ints(core_brep_key(d, "ids"), "ids");
    c.mActiveRange = py::cast<std::vector<double>>(core_brep_key(d, "active_range"));
    c.mExtra = py::cast<std::string>(core_brep_key(d, "extra"));
    return c;
}

py::list core_brep_trims_to_py(std::vector<meshioplusplus::BrepTrim>&& rTrims) {
    py::list out;
    for (auto& t : rTrims) {
        py::dict d;
        d["trim_index"] = t.mTrimIndex;
        d["direction"] = t.mDirection;
        d["curve"] = core_brep_curve_to_py(std::move(t.mCurve));
        d["extra"] = t.mExtra;
        out.append(std::move(d));
    }
    return out;
}

std::vector<meshioplusplus::BrepTrim> core_brep_trims_from_py(py::handle l) {
    std::vector<meshioplusplus::BrepTrim> out;
    for (py::handle d : py::cast<py::sequence>(l)) {
        meshioplusplus::BrepTrim t;
        t.mTrimIndex = py::cast<std::int64_t>(core_brep_key(d, "trim_index"));
        t.mDirection = py::cast<bool>(core_brep_key(d, "direction"));
        t.mCurve = core_brep_curve_from_py(core_brep_key(d, "curve"));
        t.mExtra = py::cast<std::string>(core_brep_key(d, "extra"));
        out.push_back(std::move(t));
    }
    return out;
}

py::list core_brep_refs_to_py(std::vector<meshioplusplus::BrepRef>&& rRefs) {
    py::list out;
    for (auto& r : rRefs) {
        py::dict d;
        d["id"] = r.mId;
        d["name"] = r.mName;
        d["trim_index"] = r.mTrimIndex;
        d["relative_direction"] = r.mRelativeDirection;
        d["local_coordinates"] = py::cast(r.mLocalCoordinates);
        d["extra"] = r.mExtra;
        out.append(std::move(d));
    }
    return out;
}

std::vector<meshioplusplus::BrepRef> core_brep_refs_from_py(py::handle l) {
    std::vector<meshioplusplus::BrepRef> out;
    for (py::handle d : py::cast<py::sequence>(l)) {
        meshioplusplus::BrepRef r;
        r.mId = py::cast<std::int64_t>(core_brep_key(d, "id"));
        r.mName = py::cast<std::string>(core_brep_key(d, "name"));
        r.mTrimIndex = py::cast<std::int64_t>(core_brep_key(d, "trim_index"));
        r.mRelativeDirection = py::cast<std::int32_t>(core_brep_key(d, "relative_direction"));
        r.mLocalCoordinates = py::cast<std::vector<double>>(core_brep_key(d, "local_coordinates"));
        r.mExtra = py::cast<std::string>(core_brep_key(d, "extra"));
        out.push_back(std::move(r));
    }
    return out;
}

py::dict core_brep_to_py(meshioplusplus::BrepInfo&& rInfo) {
    using meshioplusplus_py::numpy_from_ndarray;
    py::list patches;
    for (auto& patch : rInfo.mPatches) {
        py::dict p;
        p["degrees"] = py::array_t<std::int32_t>(static_cast<py::ssize_t>(patch.mDegrees.size()),
                                                 patch.mDegrees.data());
        py::list knots;
        for (const auto& k : patch.mKnots)
            knots.append(core_brep_array(k));
        p["knots"] = std::move(knots);
        p["control_points"] = numpy_from_ndarray(std::move(patch.mControlPoints));
        p["weights"] = numpy_from_ndarray(std::move(patch.mWeights));
        py::list fields;
        for (auto& f : patch.mFields)
            fields.append(numpy_from_ndarray(std::move(f)));
        p["fields"] = std::move(fields);
        patches.append(std::move(p));
    }
    py::list breps;
    for (auto& b : rInfo.mBreps) {
        py::dict d;
        d["id"] = b.mId;
        d["name"] = b.mName;
        d["faces"] = py::cast(b.mFaces);
        d["edges"] = py::cast(b.mEdges);
        d["vertices"] = py::cast(b.mVertices);
        d["extra"] = b.mExtra;
        breps.append(std::move(d));
    }
    py::list faces;
    for (auto& f : rInfo.mFaces) {
        py::dict d;
        d["id"] = f.mId;
        d["name"] = f.mName;
        d["patch"] = f.mPatch;
        d["swapped_normal"] = f.mSwappedNormal;
        d["trimmed"] = f.mTrimmed;
        d["rational"] = f.mRational;
        d["reduced_knots"] = f.mReducedKnots;
        d["control_point_ids"] = numpy_from_ndarray(std::move(f.mControlPointIds));
        py::list loops;
        for (auto& l : f.mLoops) {
            py::dict ld;
            ld["type"] = l.mType;
            ld["trims"] = core_brep_trims_to_py(std::move(l.mTrims));
            ld["extra"] = l.mExtra;
            loops.append(std::move(ld));
        }
        d["loops"] = std::move(loops);
        d["embedded_edges"] = core_brep_trims_to_py(std::move(f.mEmbeddedEdges));
        d["surface_extra"] = f.mSurfaceExtra;
        d["extra"] = f.mExtra;
        faces.append(std::move(d));
    }
    py::list edges;
    for (auto& e : rInfo.mEdges) {
        py::dict d;
        d["id"] = e.mId;
        d["name"] = e.mName;
        d["curve"] = e.mHasCurve ? py::object(core_brep_curve_to_py(std::move(e.mCurve)))
                                 : py::object(py::none());
        d["topology"] = core_brep_refs_to_py(std::move(e.mTopology));
        d["extra"] = e.mExtra;
        edges.append(std::move(d));
    }
    py::list vertices;
    for (auto& v : rInfo.mVertices) {
        py::dict d;
        d["id"] = v.mId;
        d["name"] = v.mName;
        d["topology"] = core_brep_refs_to_py(std::move(v.mTopology));
        d["extra"] = v.mExtra;
        vertices.append(std::move(d));
    }
    py::dict out;
    out["patches"] = std::move(patches);
    out["breps"] = std::move(breps);
    out["faces"] = std::move(faces);
    out["edges"] = std::move(edges);
    out["vertices"] = std::move(vertices);
    out["extra"] = rInfo.mExtra;
    return out;
}

meshioplusplus::BrepInfo core_brep_from_py(py::handle obj) {
    meshioplusplus::BrepInfo info;
    for (py::handle p : py::cast<py::sequence>(core_brep_key(obj, "patches"))) {
        meshioplusplus::NurbsPatch patch;
        for (py::handle d : py::cast<py::sequence>(core_brep_key(p, "degrees")))
            patch.mDegrees.push_back(py::cast<std::int32_t>(d));
        for (py::handle k : py::cast<py::sequence>(core_brep_key(p, "knots")))
            patch.mKnots.push_back(core_brep_vector(k, "knots"));
        patch.mControlPoints =
            core_brep_doubles(core_brep_key(p, "control_points"), "control_points");
        patch.mWeights = core_brep_doubles(core_brep_key(p, "weights"), "weights");
        const py::dict pd = py::cast<py::dict>(p);
        if (pd.contains("fields"))
            for (py::handle f : py::cast<py::sequence>(pd["fields"]))
                patch.mFields.push_back(core_brep_doubles(f, "fields"));
        info.mPatches.push_back(std::move(patch));
    }
    for (py::handle d : py::cast<py::sequence>(core_brep_key(obj, "breps"))) {
        meshioplusplus::Brep b;
        b.mId = py::cast<std::int64_t>(core_brep_key(d, "id"));
        b.mName = py::cast<std::string>(core_brep_key(d, "name"));
        b.mFaces = py::cast<std::vector<std::int64_t>>(core_brep_key(d, "faces"));
        b.mEdges = py::cast<std::vector<std::int64_t>>(core_brep_key(d, "edges"));
        b.mVertices = py::cast<std::vector<std::int64_t>>(core_brep_key(d, "vertices"));
        b.mExtra = py::cast<std::string>(core_brep_key(d, "extra"));
        info.mBreps.push_back(std::move(b));
    }
    for (py::handle d : py::cast<py::sequence>(core_brep_key(obj, "faces"))) {
        meshioplusplus::BrepFace f;
        f.mId = py::cast<std::int64_t>(core_brep_key(d, "id"));
        f.mName = py::cast<std::string>(core_brep_key(d, "name"));
        f.mPatch = py::cast<std::int64_t>(core_brep_key(d, "patch"));
        f.mSwappedNormal = py::cast<bool>(core_brep_key(d, "swapped_normal"));
        f.mTrimmed = py::cast<bool>(core_brep_key(d, "trimmed"));
        f.mRational = py::cast<bool>(core_brep_key(d, "rational"));
        f.mReducedKnots = py::cast<bool>(core_brep_key(d, "reduced_knots"));
        f.mControlPointIds =
            core_brep_ints(core_brep_key(d, "control_point_ids"), "control_point_ids");
        for (py::handle l : py::cast<py::sequence>(core_brep_key(d, "loops"))) {
            meshioplusplus::BrepLoop loop;
            loop.mType = py::cast<std::string>(core_brep_key(l, "type"));
            loop.mTrims = core_brep_trims_from_py(core_brep_key(l, "trims"));
            loop.mExtra = py::cast<std::string>(core_brep_key(l, "extra"));
            f.mLoops.push_back(std::move(loop));
        }
        f.mEmbeddedEdges = core_brep_trims_from_py(core_brep_key(d, "embedded_edges"));
        f.mSurfaceExtra = py::cast<std::string>(core_brep_key(d, "surface_extra"));
        f.mExtra = py::cast<std::string>(core_brep_key(d, "extra"));
        info.mFaces.push_back(std::move(f));
    }
    for (py::handle d : py::cast<py::sequence>(core_brep_key(obj, "edges"))) {
        meshioplusplus::BrepEdge e;
        e.mId = py::cast<std::int64_t>(core_brep_key(d, "id"));
        e.mName = py::cast<std::string>(core_brep_key(d, "name"));
        const py::object curve = core_brep_key(d, "curve");
        e.mHasCurve = !curve.is_none();
        if (e.mHasCurve)
            e.mCurve = core_brep_curve_from_py(curve);
        e.mTopology = core_brep_refs_from_py(core_brep_key(d, "topology"));
        e.mExtra = py::cast<std::string>(core_brep_key(d, "extra"));
        info.mEdges.push_back(std::move(e));
    }
    for (py::handle d : py::cast<py::sequence>(core_brep_key(obj, "vertices"))) {
        meshioplusplus::BrepVertex v;
        v.mId = py::cast<std::int64_t>(core_brep_key(d, "id"));
        v.mName = py::cast<std::string>(core_brep_key(d, "name"));
        v.mTopology = core_brep_refs_from_py(core_brep_key(d, "topology"));
        v.mExtra = py::cast<std::string>(core_brep_key(d, "extra"));
        info.mVertices.push_back(std::move(v));
    }
    info.mExtra = py::cast<std::string>(core_brep_key(obj, "extra"));
    return info;
}

// Sampling options, checked here so a bad one is a ValueError, as in Python.
meshioplusplus::CadJsonReadOptions core_brep_options(int Subdivisions, int TrimSamples, bool Edges,
                                                     bool Trim) {
    if (Subdivisions < 0 || Subdivisions > 64)
        throw py::value_error("meshio++: sample_brep: subdivisions must be 0 (automatic) to 64");
    if (TrimSamples < 2 || TrimSamples > 4096)
        throw py::value_error("meshio++: sample_brep: trim_samples must be 2 to 4096");
    meshioplusplus::CadJsonReadOptions o;
    o.mSubdivisions = Subdivisions;
    o.mTrimSamples = TrimSamples;
    o.mEdges = Edges;
    o.mTrim = Trim;
    return o;
}

// Attach a B-rep to a Python mesh as `info["brep"]`.
void core_attach_brep(py::object& rPyMesh, meshioplusplus::BrepInfo&& rInfo) {
    py::object existing = rPyMesh.attr("info");
    py::dict d = existing.is_none() ? py::dict() : py::dict(existing);
    d["brep"] = core_brep_to_py(std::move(rInfo));
    rPyMesh.attr("info") = std::move(d);
}

/// The shared MMG parameters from the dict the Python wrappers build (roadmap 3.2).
meshioplusplus::MmgParameters py_mmg_parameters(const py::dict& rP, std::size_t NumPoints,
                                                const char* pOp) {
    meshioplusplus::MmgParameters p;
    const auto num = [&](const char* pKey, double& rOut) {
        if (rP.contains(pKey) && !rP[pKey].is_none())
            rOut = py::cast<double>(rP[pKey]);
    };
    const auto flag = [&](const char* pKey, bool& rOut) {
        if (rP.contains(pKey))
            rOut = py::cast<bool>(rP[pKey]);
    };
    num("hmin", p.mHmin);
    num("hmax", p.mHmax);
    num("hausd", p.mHausd);
    num("hgrad", p.mHgrad);
    num("hgradreq", p.mHgradreq);
    if (rP.contains("angle_detection")) {
        // None or False: detection off.
        const py::object a = rP["angle_detection"];
        p.mAngleDetection = a.is_none() || (py::isinstance<py::bool_>(a) && !py::cast<bool>(a))
                                ? -1.0
                                : py::cast<double>(a);
    }
    flag("optim", p.mOptim);
    flag("noinsert", p.mNoInsert);
    flag("noswap", p.mNoSwap);
    flag("nomove", p.mNoMove);
    flag("nosurf", p.mNoSurf);
    flag("nreg", p.mNreg);
    flag("opnbdy", p.mOpnbdy);
    if (rP.contains("mem") && !rP["mem"].is_none())
        p.mMem = py::cast<std::int64_t>(rP["mem"]);
    if (rP.contains("verbose"))
        p.mVerbose = py::cast<int>(rP["verbose"]);
    if (rP.contains("frozen") && !rP["frozen"].is_none()) {
        py::array_t<std::int64_t> ids =
            py::cast<py::array_t<std::int64_t>>(py::array::ensure(rP["frozen"]));
        p.mFrozen.assign(NumPoints, 0);
        const auto v = ids.unchecked<1>();
        for (py::ssize_t k = 0; k < v.shape(0); ++k) {
            const std::int64_t id = v(k);
            if (id < 0 || static_cast<std::size_t>(id) >= NumPoints)
                throw std::invalid_argument(std::string("meshio++: ") + pOp + ": frozen point id " +
                                            std::to_string(id) + " is out of range");
            p.mFrozen[static_cast<std::size_t>(id)] = 1;
        }
    }
    if (rP.contains("required") && !rP["required"].is_none())
        p.mRequired = py::cast<std::vector<std::string>>(rP["required"]);
    if (rP.contains("local") && !rP["local"].is_none()) {
        for (const auto& [key, value] : py::cast<py::dict>(rP["local"])) {
            meshioplusplus::MmgLocalParameter lp;
            lp.mRegion = py::cast<std::string>(key);
            const py::dict d = py::cast<py::dict>(value);
            for (const auto& [k, v] : d) {
                const std::string name = py::cast<std::string>(k);
                const double x = py::cast<double>(v);
                if (name == "hmin")
                    lp.mHmin = x;
                else if (name == "hmax")
                    lp.mHmax = x;
                else if (name == "hausd")
                    lp.mHausd = x;
                else
                    throw std::invalid_argument(
                        std::string("meshio++: ") + pOp +
                        ": a local parameter is hmin, hmax or hausd, not '" + name + "'");
            }
            p.mLocal.push_back(std::move(lp));
        }
    }
    return p;
}

/// One quality metric's summary as `compute_quality` reports it: min, max,
/// mean, count and the histogram's bins.
py::dict core_metric_summary_dict(const meshioplusplus::QualityMetricSummary& rS) {
    py::dict d;
    d["min"] = rS.mMin;
    d["max"] = rS.mMax;
    d["mean"] = rS.mMean;
    d["count"] = rS.mCount;
    py::list hist;
    for (std::int64_t h : rS.mHistogram)
        hist.append(h);
    d["histogram"] = hist;
    return d;
}

// adapt_volume's options from the keyword dictionary the Python layer
// builds (every key optional, the C++ defaults otherwise); shared by
// `adapt_volume` and `octree_mesh(post_adapt=True)`.
meshioplusplus::AdaptVolumeOptions core_adapt_volume_options(const py::dict& rOpts) {
    meshioplusplus::AdaptVolumeOptions o;
    auto num = [&](const char* pKey, double& rField) {
        if (rOpts.contains(pKey))
            rField = rOpts[pKey].cast<double>();
    };
    auto flag = [&](const char* pKey, bool& rField) {
        if (rOpts.contains(pKey))
            rField = rOpts[pKey].cast<bool>();
    };
    num("hmin", o.mHmin);
    num("hmax", o.mHmax);
    num("hgrad", o.mHgrad);
    num("hausd", o.mHausd);
    flag("hausd_relative", o.mHausdRelative);
    if (rOpts.contains("size_array") && !rOpts["size_array"].is_none())
        o.mSizeArray = rOpts["size_array"].cast<std::string>();
    flag("curvature_sizing", o.mCurvatureSizing);
    num("feature_angle", o.mFeatureAngle);
    num("corner_angle", o.mCornerAngle);
    num("max_normal_deviation", o.mMaxNormalDeviation);
    flag("preserve_boundary", o.mPreserveBoundary);
    flag("preserve_features", o.mPreserveFeatures);
    if (rOpts.contains("quality_metric"))
        o.mQualityMetric = meshioplusplus::adapt_volume_quality_from_name(
            rOpts["quality_metric"].cast<std::string>());
    num("quality_min", o.mQualityMin);
    if (rOpts.contains("max_iterations"))
        o.mMaxIterations = rOpts["max_iterations"].cast<int>();
    num("target_min_dihedral", o.mTargetMinDihedral);
    if (rOpts.contains("frozen") && !rOpts["frozen"].is_none())
        o.mFrozen = rOpts["frozen"].cast<std::vector<std::uint8_t>>();
    if (rOpts.contains("material_arrays") && !rOpts["material_arrays"].is_none())
        o.mMaterialArrays = rOpts["material_arrays"].cast<std::vector<std::string>>();
    flag("collapse", o.mEnableCollapse);
    flag("split", o.mEnableSplit);
    flag("swap", o.mEnableSwap);
    flag("smooth", o.mEnableSmooth);
    if (rOpts.contains("boundary_sizing"))
        o.mBoundarySizing = meshioplusplus::adapt_volume_boundary_sizing_from_name(
            rOpts["boundary_sizing"].cast<std::string>());
    flag("insert_vertices", o.mInsertVertices);
    flag("reconnect", o.mReconnect);
    num("improve_below", o.mImproveBelow);
    return o;
}

// adapt_volume's report, every field but the mesh.
py::dict core_adapt_volume_report(const meshioplusplus::AdaptVolumeResult& rR) {
    py::dict out;
    out["num_tets_before"] = rR.mNumTetsBefore;
    out["num_tets_after"] = rR.mNumTetsAfter;
    out["num_points_before"] = rR.mNumPointsBefore;
    out["num_points_after"] = rR.mNumPointsAfter;
    out["num_collapsed"] = rR.mNumCollapsed;
    out["num_split"] = rR.mNumSplit;
    out["num_swapped"] = rR.mNumSwapped;
    out["num_smoothed"] = rR.mNumSmoothed;
    out["num_rejected_by_link"] = rR.mNumRejectedByLink;
    out["num_rejected_by_inversion"] = rR.mNumRejectedByInversion;
    out["num_rejected_by_quality"] = rR.mNumRejectedByQuality;
    out["num_rejected_by_length"] = rR.mNumRejectedByLength;
    out["num_rejected_by_class"] = rR.mNumRejectedByClass;
    out["num_rejected_by_hausdorff"] = rR.mNumRejectedByHausdorff;
    out["num_rejected_by_normal"] = rR.mNumRejectedByNormal;
    out["min_dihedral_before"] = rR.mMinDihedralBefore;
    out["min_dihedral_after"] = rR.mMinDihedralAfter;
    out["max_dihedral_before"] = rR.mMaxDihedralBefore;
    out["max_dihedral_after"] = rR.mMaxDihedralAfter;
    out["mean_quality_before"] = rR.mMeanQualityBefore;
    out["mean_quality_after"] = rR.mMeanQualityAfter;
    out["max_boundary_deviation"] = rR.mMaxBoundaryDeviation;
    out["hmin"] = rR.mHmin;
    out["hmax"] = rR.mHmax;
    out["hausd"] = rR.mHausd;
    out["volume_before"] = rR.mVolumeBefore;
    out["volume_after"] = rR.mVolumeAfter;
    py::list regions;
    for (const auto& [label, dv] : rR.mRegionVolumeChange)
        regions.append(py::make_tuple(label, dv));
    out["region_volume_change"] = regions;
    out["num_corners"] = rR.mNumCorners;
    out["num_ridge_vertices"] = rR.mNumRidgeVertices;
    out["num_chains"] = rR.mNumChains;
    out["num_patches"] = rR.mNumPatches;
    out["num_inserted"] = rR.mNumInserted;
    out["num_reconnected"] = rR.mNumReconnected;
    out["iterations"] = rR.mIterations;
    py::list timings;
    for (const auto& t : rR.mTimings)
        timings.append(py::make_tuple(t.first, t.second));
    out["timings"] = timings;
    out["warnings"] = rR.mWarnings;
    return out;
}

/// A quality report's counts and per-metric summaries, into @p rOut.
void core_quality_dict(py::dict& rOut, const meshioplusplus::QualityReport& rRep) {
    rOut["num_cells"] = rRep.mNumCells;
    rOut["num_inverted"] = rRep.mNumInverted;
    rOut["num_degenerate"] = rRep.mNumDegenerate;
    py::dict metrics;
    for (const auto& entry : rRep.mMetrics)
        metrics[py::str(entry.first)] = core_metric_summary_dict(entry.second);
    rOut["metrics"] = metrics;
}

/// An MMG operation's report as a dict.
py::dict py_mmg_report(const meshioplusplus::MmgReport& rR) {
    py::dict out;
    out["status"] = rR.mStatus == meshioplusplus::MmgStatus::Success ? "success" : "low_failure";
    out["library"] = rR.mLibrary;
    out["num_points_in"] = rR.mNumPointsIn;
    out["num_points_out"] = rR.mNumPointsOut;
    out["num_elements_in"] = rR.mNumElementsIn;
    out["num_elements_out"] = rR.mNumElementsOut;
    out["quality"] = core_metric_summary_dict(rR.mQuality);
    out["warnings"] = rR.mWarnings;
    return out;
}

/// An MMG operation's result: its report dict with the mesh, moved out of `rR`, under "mesh".
template <class TResult>
py::dict core_mmg_result_dict(TResult& rR) {
    py::dict out = py_mmg_report(rR.mReport);
    out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(rR.mMesh));
    return out;
}

/// The "mesh", "point_map" and "cell_maps" of a result, moved out of `rR`, as
/// the first keys of a dict the caller may extend.
template <class TResult>
py::dict core_mesh_maps_dict(TResult& rR) {
    py::dict out;
    out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(rR.mMesh));
    out["point_map"] = meshioplusplus_py::numpy_from_ndarray(std::move(rR.mPointMap));
    py::list cell_maps;
    for (meshioplusplus::NDArray& a : rR.mCellMaps)
        cell_maps.append(meshioplusplus_py::numpy_from_ndarray(std::move(a)));
    out["cell_maps"] = cell_maps;
    return out;
}

/// One repair operation's outcome: the mesh, its report as the core's own JSON
/// text and as text for a terminal, and whether defects remain.
template <class TResult>
py::dict core_repair_step_dict(TResult& rR) {
    py::dict out;
    out["json"] = meshioplusplus::repair_step_report_json(rR);
    out["summary"] = meshioplusplus::repair_step_summary(rR);
    out["defects_remain"] = rR.mDefectsRemain;
    out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(rR.mMesh));
    return out;
}

/// A surface-quality summary (boundary / non-manifold edges, inconsistent
/// pairs, degenerate triangles, watertight) as a dict.
template <class TQuality>
py::dict core_surface_quality_dict(const TQuality& rQ) {
    py::dict q;
    q["boundary_edges"] = rQ.mBoundaryEdges;
    q["non_manifold_edges"] = rQ.mNonManifoldEdges;
    q["inconsistent_pairs"] = rQ.mInconsistentPairs;
    q["degenerate_triangles"] = rQ.mDegenerateTriangles;
    q["watertight"] = rQ.mWatertight;
    return q;
}

/// Fills `rFrozen` (one flag per point) from the optional array of frozen
/// point ids, rejecting an id outside [0, num_points) with an error naming `pOp`.
template <class TFlags>
void core_frozen_flags(TFlags& rFrozen, const py::object& rIds, std::size_t num_points,
                       const char* pOp) {
    if (rIds.is_none())
        return;
    py::array_t<std::int64_t> ids = py::cast<py::array_t<std::int64_t>>(py::array::ensure(rIds));
    rFrozen.assign(num_points, 0);
    auto v = ids.unchecked<1>();
    for (py::ssize_t k = 0; k < v.shape(0); ++k) {
        const std::int64_t id = v(k);
        if (id < 0 || static_cast<std::size_t>(id) >= num_points)
            throw std::invalid_argument(std::string("meshio++: ") + pOp + ": frozen node id " +
                                        std::to_string(id) + " is out of range");
        rFrozen[static_cast<std::size_t>(id)] = 1;
    }
}

/// Sets the distance options every distance-based binding takes, converting
/// the names in the order the bindings always did (sign, weight, location when
/// @p pLocation is given, watertight check), so the first bad name still names
/// itself; the caller sets the band and the record flags it has.
void core_distance_options(meshioplusplus::SurfaceDistanceOptions& rOptions,
                           const std::string& rSign, const std::string& rWeight,
                           const std::string* pLocation, const std::string& rWatertightCheck,
                           const std::string& rSurfaceRegion, double GridCellSize,
                           double MaxWindingWork) {
    rOptions.mSign = meshioplusplus::sdf_sign_from_name(rSign);
    rOptions.mWeight = meshioplusplus::sdf_weight_from_name(rWeight);
    if (pLocation != nullptr)
        rOptions.mLocation = meshioplusplus::sdf_location_from_name(*pLocation);
    rOptions.mWatertightCheck = meshioplusplus::sdf_watertight_check_from_name(rWatertightCheck);
    rOptions.mSurfaceRegion = rSurfaceRegion;
    rOptions.mGridCellSize = GridCellSize;
    rOptions.mMaxWindingWork = MaxWindingWork;
}

/// Sets a lattice's optional resolution, cell size and bounds, and its padding.
template <class TOptions>
void core_grid_extent(TOptions& rOptions, const py::object& rResolution,
                      const py::object& rCellSize, const py::object& rBounds, double padding,
                      double padding_relative) {
    if (!rResolution.is_none())
        rOptions.mResolution = rResolution.cast<std::array<std::int64_t, 3>>();
    if (!rCellSize.is_none())
        rOptions.mCellSize = rCellSize.cast<double>();
    if (!rBounds.is_none())
        rOptions.mBounds = rBounds.cast<std::array<double, 6>>();
    rOptions.mPadding = padding;
    rOptions.mPaddingRelative = padding_relative;
}

/**
 * @brief Binds `decimate` or `decimate_volume`: `(mesh, target_ratio,
 * <pCountKey>, max_error, placement, preserve_boundary, preserve_features,
 * feature_angle, frozen)` to a dict of the mesh, its maps, `<pRemovedKey>`,
 * `points_removed`, `collapses_rejected` and `max_error_applied`. The two
 * differ in the count's name and member, `preserve_boundary`'s default, the
 * operation and the removed count (`rRemoved(result)`).
 */
template <class TOptions, class TOp, class TRemoved>
void core_def_decimate(py::module_& rM, const char* pName, const char* pCountKey,
                       std::int64_t TOptions::*pCount, const char* pRemovedKey,
                       bool PreserveBoundary, TOp op, TRemoved rRemoved) {
    rM.def(
        pName,
        [pName, pCount, pRemovedKey, op, rRemoved](
            py::object pymesh, double target_ratio, std::int64_t target_count, double max_error,
            const std::string& placement, bool preserve_boundary, bool preserve_features,
            double feature_angle, py::object frozen) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            TOptions options;
            options.mTargetRatio = target_ratio;
            options.*pCount = target_count;
            options.mMaxError = max_error;
            options.mPlacement = meshioplusplus::decimate_placement_from_name(placement);
            options.mPreserveBoundary = preserve_boundary;
            options.mPreserveFeatures = preserve_features;
            options.mFeatureAngleDeg = feature_angle;
            core_frozen_flags(options.mFrozen, frozen, cpp.NumPoints(), pName);
            auto r = core_nogil([&] { return op(cpp, options); });
            py::dict out = core_mesh_maps_dict(r);
            out[pRemovedKey] = rRemoved(r);
            out["points_removed"] = r.mPointsRemoved;
            out["collapses_rejected"] = r.mCollapsesRejected;
            out["max_error_applied"] = r.mMaxErrorApplied;
            return out;
        },
        py::arg("mesh"), py::arg("target_ratio") = -1.0, py::arg(pCountKey) = -1,
        py::arg("max_error") = -1.0, py::arg("placement") = "optimal",
        py::arg("preserve_boundary") = PreserveBoundary, py::arg("preserve_features") = true,
        py::arg("feature_angle") = 30.0, py::arg("frozen") = py::none());
}

/// The dict `deviation` and its relatives return.
py::dict core_deviation_dict(meshioplusplus::DeviationResult&& rR) {
    py::dict out;
    out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(rR.mMesh));
    out["num_points"] = rR.mNumPoints;
    out["num_measured"] = rR.mNumMeasured;
    out["min"] = rR.mMin;
    out["max"] = rR.mMax;
    out["mean"] = rR.mMean;
    out["rms"] = rR.mRms;
    out["sigma"] = rR.mSigma;
    py::dict pct;
    const int levels[5] = {1, 5, 50, 95, 99};
    for (std::size_t k = 0; k < 5; ++k)
        pct[py::str("p" + std::to_string(levels[k]))] = rR.mPercentiles[k];
    out["percentiles"] = pct;
    out["histogram_edges"] = rR.mHistogramEdges;
    out["histogram_counts"] = rR.mHistogramCounts;
    out["num_outside_range"] = rR.mNumOutsideRange;
    out["share_within"] = rR.mShareWithin;
    out["suggested_range"] = rR.mSuggestedRange;
    out["num_without_normal"] = rR.mNumWithoutNormal;
    out["warnings"] = rR.mWarnings;
    out["registered"] = rR.mRegistered;
    out["matrix"] = std::vector<double>(rR.mMatrix.begin(), rR.mMatrix.end());
    out["registration_rms"] = rR.mRegistrationRms;
    return out;
}

}  // namespace

namespace {

// A CastRaysResult as the dict `cast_rays` and `SurfaceQuery.cast_rays` return.
py::dict core_cast_rays_dict(const meshioplusplus::CastRaysResult& r, bool all_hits) {
    const auto n = static_cast<py::ssize_t>(r.mHit.size());
    const auto m = static_cast<py::ssize_t>(r.mDistance.size());
    py::array_t<bool> hit(n);
    for (py::ssize_t i = 0; i < n; ++i)
        hit.mutable_data()[i] = r.mHit[static_cast<std::size_t>(i)] != 0;
    py::array_t<double> point({m, py::ssize_t{3}}, r.mPoint.data());
    py::array_t<double> normal({m, py::ssize_t{3}}, r.mNormal.data());
    py::dict out;
    out["hit"] = hit;
    out["distance"] = py::array_t<double>(m, r.mDistance.data());
    out["point"] = point;
    out["normal"] = normal;
    out["cell"] = py::array_t<std::int64_t>(m, r.mCell.data());
    out["num_hits"] = r.mNumHits;
    if (all_hits) {
        const auto ro_n = static_cast<py::ssize_t>(r.mRayOffset.size());
        out["ray_offset"] = py::array_t<std::int64_t>(ro_n, r.mRayOffset.data());
    }
    return out;
}

// The (N, 3) ray origins and the (3,) or (N, 3) directions, flattened.
std::pair<std::vector<double>, std::vector<double>> core_ray_arrays(
    const py::array_t<double, py::array::c_style | py::array::forcecast>& origins,
    const py::array_t<double, py::array::c_style | py::array::forcecast>& directions) {
    if (origins.ndim() != 2 || origins.shape(1) != 3)
        throw std::invalid_argument("meshio++: cast_rays: origins must be (N, 3)");
    if (!(directions.ndim() == 1 && directions.shape(0) == 3) &&
        (directions.ndim() != 2 || directions.shape(1) != 3))
        throw std::invalid_argument("meshio++: cast_rays: directions must be (3,) or (N, 3)");
    return {std::vector<double>(origins.data(), origins.data() + origins.size()),
            std::vector<double>(directions.data(), directions.data() + directions.size())};
}

}  // namespace

namespace {

// ------------------------------------------------------- Arrow C Data Interface

using meshioplusplus_py::ensure_contiguous;
using meshioplusplus_py::PyMeshRefs;
using meshioplusplus_py::ragged_cellblock_from_py;
using meshioplusplus_py::view_from_numpy;

// Python references an export holds: dropped by whichever thread releases it,
// under the GIL, and leaked when the interpreter has gone first.
meshioplusplus::ArrowOwner core_arrow_owner(PyMeshRefs Refs) {
    return {new PyMeshRefs(std::move(Refs)), [](PyMeshRefs* pRefs) {
                if (Py_IsInitialized() == 0)
                    return;
                const py::gil_scoped_acquire gil;
                delete pRefs;
            }};
}

// The capsules of the Arrow PyCapsule interface: a consumer moves the structure
// out, which leaves nothing for the destructor to release.
template <class TStruct>
py::capsule core_arrow_capsule(std::unique_ptr<TStruct> pStruct, const char* pName) {
    py::capsule out(pStruct.get(), pName, [](PyObject* pCapsule) {
        auto* p_struct =
            static_cast<TStruct*>(PyCapsule_GetPointer(pCapsule, PyCapsule_GetName(pCapsule)));
        if (p_struct != nullptr && p_struct->release != nullptr)
            p_struct->release(p_struct);
        delete p_struct;
    });
    pStruct.release();
    return out;
}

struct CoreArrowExport {
    std::unique_ptr<ArrowSchema> mpSchema = std::make_unique<ArrowSchema>();
    std::unique_ptr<ArrowArray> mpArray = std::make_unique<ArrowArray>();

    py::tuple Capsules() {
        // Capsules first: they release what they hold if the second one fails.
        py::capsule schema = core_arrow_capsule(std::move(mpSchema), "arrow_schema");
        return py::make_tuple(schema, core_arrow_capsule(std::move(mpArray), "arrow_array"));
    }
    py::capsule Stream() {
        auto p_stream = std::make_unique<ArrowArrayStream>();
        meshioplusplus::export_arrow_stream(mpSchema.get(), mpArray.get(), p_stream.get());
        return core_arrow_capsule(std::move(p_stream), "arrow_array_stream");
    }
};

// `[(name, values, offsets or None), ...]` as one struct array.
CoreArrowExport core_arrow_columns(const py::list& rColumns,
                                   const meshioplusplus::ArrowMetadata& rMetadata) {
    PyMeshRefs refs;
    std::vector<meshioplusplus::ArrowColumn> columns;
    for (const py::handle column : rColumns) {
        const auto item = column.cast<py::tuple>();
        meshioplusplus::ArrowColumn& r_out = columns.emplace_back();
        r_out.mName = item[0].cast<std::string>();
        r_out.mValues = view_from_numpy(ensure_contiguous(item[1], refs));
        if (!item[2].is_none())
            r_out.mOffsets = view_from_numpy(ensure_contiguous(item[2], refs));
    }
    CoreArrowExport out;
    meshioplusplus::export_columns_to_arrow(std::move(columns), rMetadata,
                                            core_arrow_owner(std::move(refs)), out.mpSchema.get(),
                                            out.mpArray.get());
    return out;
}

// A numeric array: points, or the connectivity of a rectangular block.
CoreArrowExport core_arrow_array(const py::array& rValues) {
    PyMeshRefs refs;
    const meshioplusplus::NDArray view = view_from_numpy(ensure_contiguous(rValues, refs));
    CoreArrowExport out;
    meshioplusplus::export_ndarray_to_arrow(view, core_arrow_owner(std::move(refs)),
                                            out.mpSchema.get(), out.mpArray.get());
    return out;
}

// A ragged cell block, whose Python form is a list of rows: the export holds
// the flat arrays made from it.
CoreArrowExport core_arrow_ragged(const std::string& rType, const py::object& rRows) {
    auto p_mesh = std::make_shared<meshioplusplus::Mesh>();
    p_mesh->mCells.push_back(ragged_cellblock_from_py(rType, rRows));
    CoreArrowExport out;
    meshioplusplus::export_cells_to_arrow(*p_mesh, 0, p_mesh, out.mpSchema.get(),
                                          out.mpArray.get());
    return out;
}

void core_def_arrow(py::module_& m) {
    m.def(
        "arrow_columns",
        [](const py::list& columns, const meshioplusplus::ArrowMetadata& metadata, bool stream) {
            CoreArrowExport out = core_arrow_columns(columns, metadata);
            return stream ? py::object(out.Stream()) : py::object(out.Capsules());
        },
        py::arg("columns"), py::arg("metadata"), py::arg("stream") = false);
    m.def(
        "arrow_array",
        [](const py::array& values, bool stream) {
            CoreArrowExport out = core_arrow_array(values);
            return stream ? py::object(out.Stream()) : py::object(out.Capsules());
        },
        py::arg("values"), py::arg("stream") = false);
    m.def(
        "arrow_ragged",
        [](const std::string& cell_type, const py::object& rows, bool stream) {
            CoreArrowExport out = core_arrow_ragged(cell_type, rows);
            return stream ? py::object(out.Stream()) : py::object(out.Capsules());
        },
        py::arg("cell_type"), py::arg("rows"), py::arg("stream") = false);
}

}  // namespace

PYBIND11_MODULE(_core, m, py::mod_gil_not_used()) {
    core_def_arrow(m);
    m.doc() = "meshio++ C++ core (pybind11)";
    m.attr("__cpp_core__") = true;

    // Build-time capability flags: the HDF5/netCDF formats are optional and
    // compile out when the libraries are absent (Python is the fallback).
#ifdef MESHIOPLUSPLUS_HAS_HDF5
    m.attr("__has_hdf5__") = true;
#else
    m.attr("__has_hdf5__") = false;
#endif
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
    m.attr("__has_netcdf__") = true;
#else
    m.attr("__has_netcdf__") = false;
#endif
#ifdef MESHIOPLUSPLUS_HAS_CGNSLIB
    m.attr("__has_cgnslib__") = true;
#else
    m.attr("__has_cgnslib__") = false;
#endif
#ifdef MESHIOPLUSPLUS_HAS_ZLIB
    m.attr("__has_zlib__") = true;
#else
    m.attr("__has_zlib__") = false;
#endif
#ifdef MESHIOPLUSPLUS_HAS_ZSTD
    m.attr("__has_zstd__") = true;
#else
    m.attr("__has_zstd__") = false;
#endif
#ifdef MESHIOPLUSPLUS_HAS_BZIP2
    m.attr("__has_bzip2__") = true;
#else
    m.attr("__has_bzip2__") = false;
#endif
#ifdef MESHIOPLUSPLUS_HAS_ADIOS2
    m.attr("__has_adios2__") = true;
#else
    m.attr("__has_adios2__") = false;
#endif
#ifdef MESHIOPLUSPLUS_HAS_TECIO
    m.attr("__has_tecio__") = true;
#else
    m.attr("__has_tecio__") = false;
#endif
#ifdef MESHIOPLUSPLUS_HAS_LZ4
    m.attr("__has_lz4__") = true;
#else
    m.attr("__has_lz4__") = false;
#endif
#ifdef MESHIOPLUSPLUS_HAS_LZMA
    m.attr("__has_lzma__") = true;
#else
    m.attr("__has_lzma__") = false;
#endif
#ifdef MESHIOPLUSPLUS_HAS_DRACO
    m.attr("__has_draco__") = true;
#else
    m.attr("__has_draco__") = false;
#endif
#ifdef MESHIOPLUSPLUS_HAS_MESHOPT
    m.attr("__has_meshopt__") = true;
#else
    m.attr("__has_meshopt__") = false;
#endif
#ifdef MESHIOPLUSPLUS_HAS_KAHIP
    m.attr("__has_kahip__") = true;
#else
    m.attr("__has_kahip__") = false;
#endif
    m.attr("__has_cutcells__") = meshioplusplus::cut_has_cutcells();
    // The capabilities a provider supplies -- the CAD kernel (OpenCASCADE), the
    // Netgen tetrahedral mesher, the MMG remesher and whether its MMG has ELAS
    // for move, and MMG's index width. Read live through the module's
    // __getattr__, not fixed at import: the meshioplusplus-occt, -netgen and
    // -mmg add-ons register their providers after this module is loaded.
    m.attr("__getattr__") = py::cpp_function(
        [](const std::string& rName) -> py::object {
            if (rName == "__has_occt__")
                return py::bool_(meshioplusplus::cad_read_has_occt());
            if (rName == "__has_netgen__")
                return py::bool_(meshioplusplus::tetrahedralize_has_netgen());
            if (rName == "__has_mmg__")
                return py::bool_(meshioplusplus::mmg_available());
            if (rName == "__has_mmg_elas__")
                return py::bool_(meshioplusplus::mmg_has_elas());
            if (rName == "__mmg_index_bits__")
                return py::int_(meshioplusplus::mmg_index_bits());
            // The kernel version fit_cad's STEP bytes depend on ("" without a kernel).
            if (rName == "__occt_version__")
                return py::str(std::string(meshioplusplus::fit_cad_occt_version()));
            throw py::attribute_error("module 'meshioplusplus._core' has no attribute '" + rName +
                                      "'");
        },
        py::arg("name"));

    // adapt (roadmap 3.2.1): MMG remeshes to a size or a metric. Returns the
    // report dict with the mesh under "mesh". See operations/mmg.hpp.
    m.def(
        "adapt",
        [](py::object pymesh, double hsiz, const std::string& size, const std::string& metric,
           const py::dict& params) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::AdaptOptions o;
            o.mParameters = py_mmg_parameters(params, cpp.NumPoints(), "adapt");
            o.mHsiz = hsiz;
            o.mSize = size;
            o.mMetric = metric;
            meshioplusplus::AdaptResult r =
                core_nogil([&] { return meshioplusplus::adapt(cpp, o); });
            return core_mmg_result_dict(r);
        },
        py::arg("mesh"), py::arg("hsiz") = -1.0, py::arg("size") = "", py::arg("metric") = "",
        py::arg("params") = py::dict());

    // discretize_levelset (roadmap 3.2.2): MMG embeds a level set. Returns the
    // report dict with the mesh under "mesh".
    m.def(
        "discretize_levelset",
        [](py::object pymesh, const std::string& level_set, double isovalue,
           double remove_small_components, const py::list& materials, const py::dict& params) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::DiscretizeLevelsetOptions o;
            o.mParameters = py_mmg_parameters(params, cpp.NumPoints(), "discretize_levelset");
            o.mLevelSet = level_set;
            o.mIsovalue = isovalue;
            o.mRemoveSmallComponents = remove_small_components;
            for (const auto& item : materials) {
                const auto t = py::cast<py::tuple>(item);
                if (t.size() != 4)
                    throw std::invalid_argument(
                        "meshio++: discretize_levelset: a material is (ref, split, ref_inside, "
                        "ref_outside)");
                o.mMaterials.push_back({py::cast<std::int64_t>(t[0]), py::cast<bool>(t[1]),
                                        py::cast<std::int64_t>(t[2]),
                                        py::cast<std::int64_t>(t[3])});
            }
            meshioplusplus::DiscretizeLevelsetResult r =
                core_nogil([&] { return meshioplusplus::discretize_levelset(cpp, o); });
            return core_mmg_result_dict(r);
        },
        py::arg("mesh"), py::arg("level_set"), py::arg("isovalue") = 0.0,
        py::arg("remove_small_components") = -1.0, py::arg("materials") = py::list(),
        py::arg("params") = py::dict());

    // mesh_domain (roadmap 3.2.3): MMG triangulates a planar domain from its
    // boundary lines. Returns the report dict with the mesh under "mesh".
    m.def(
        "mesh_domain",
        [](py::object pymesh, double hsiz, const std::string& size,
           const std::vector<double>& holes, const py::dict& params) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::MeshDomainOptions o;
            o.mParameters = py_mmg_parameters(params, cpp.NumPoints(), "mesh_domain");
            o.mHsiz = hsiz;
            o.mSize = size;
            o.mHoles = holes;
            meshioplusplus::MeshDomainResult r =
                core_nogil([&] { return meshioplusplus::mesh_domain(cpp, o); });
            py::dict out = py_mmg_report(r.mReport);
            out["num_subdomains"] = r.mNumSubdomains;
            out["num_holes"] = r.mNumHoles;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            return out;
        },
        py::arg("mesh"), py::arg("hsiz") = -1.0, py::arg("size") = "",
        py::arg("holes") = std::vector<double>(), py::arg("params") = py::dict());

    // move (roadmap 3.2.4): MMG's Lagrangian mode, with ELAS. Returns the
    // report dict with the mesh under "mesh".
    m.def(
        "move",
        [](py::object pymesh, const std::string& displacement,
           const std::vector<std::string>& moving, int lagrangian, const py::dict& params) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::MoveOptions o;
            o.mParameters = py_mmg_parameters(params, cpp.NumPoints(), "move");
            o.mDisplacement = displacement;
            o.mMoving = moving;
            o.mLagrangian = lagrangian;
            meshioplusplus::AdaptResult r =
                core_nogil([&] { return meshioplusplus::move(cpp, o); });
            return core_mmg_result_dict(r);
        },
        py::arg("mesh"), py::arg("displacement"), py::arg("moving"), py::arg("lagrangian") = 1,
        py::arg("params") = py::dict());

    // metric_from_hessian (roadmap 3.2.1.1): an anisotropic metric for adapt.
    m.def(
        "metric_from_hessian",
        [](py::object pymesh, const std::string& hessian, double error, double hmin, double hmax,
           const std::string& output) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::MetricFromHessianOptions o;
            o.mHessian = hessian;
            o.mError = error;
            o.mHmin = hmin;
            o.mHmax = hmax;
            o.mOutput = output;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::metric_from_hessian(cpp, o); }));
        },
        py::arg("mesh"), py::arg("hessian"), py::arg("error") = 1e-2, py::arg("hmin") = 1e-3,
        py::arg("hmax") = 1.0, py::arg("output") = "metric");
#ifdef MESHIOPLUSPLUS_HAS_GIDPOST
    m.attr("__has_gidpost__") = true;
#else
    m.attr("__has_gidpost__") = false;
#endif
#ifdef MESHIOPLUSPLUS_HAS_GIDPOST_HDF5
    m.attr("__has_gidpost_hdf5__") = true;
#else
    m.attr("__has_gidpost_hdf5__") = false;
#endif
#ifdef MESHIOPLUSPLUS_HAS_JSON
    m.attr("__has_json__") = true;
#else
    m.attr("__has_json__") = false;
#endif
    // Active compile-time parallel backend ("seq"/"stl"/"openmp"/"tbb"): lets
    // callers verify that parallel_for actually threads (STL without TBB is
    // effectively sequential).
    m.attr("__parallel_backend__") = meshioplusplus::parallel_backend_name();
    // Active compile-time mesh backend — always "meshio" here (the Python
    // extension refuses to build against any other; see CMakeLists.txt),
    // exposed for symmetry with the standalone/WASM builds.
    m.attr("__mesh_backend__") = meshioplusplus::mesh_backend_name();
    // The release this extension was compiled against (MESHIOPLUSPLUS_VERSION_STRING),
    // so the Python-side provenance tag (meshioplusplus._provenance.TAG, built from
    // installed package metadata) can be pinned against what the C++ core actually
    // compiled with, rather than the two silently drifting.
    m.attr("__version__") = MESHIOPLUSPLUS_VERSION_STRING;

    // Read the memoized environment switches now, while the GIL is held: their
    // first read is a getenv, which would race with a write to os.environ once
    // a binding has released the GIL (see core_nogil).
    (void)meshioplusplus::log::threshold();
    (void)meshioplusplus::detail::default_provenance_mode();

    // Translate C++ I/O errors to the existing Python exception classes.
    py::register_exception_translator([](std::exception_ptr p) {
        try {
            if (p)
                std::rethrow_exception(p);
        } catch (const meshioplusplus::ReadError& e) {
            py::object exc = py::module_::import("meshioplusplus").attr("ReadError");
            PyErr_SetString(exc.ptr(), e.what());
        } catch (const meshioplusplus::WriteError& e) {
            py::object exc = py::module_::import("meshioplusplus").attr("WriteError");
            PyErr_SetString(exc.ptr(), e.what());
        } catch (const meshioplusplus::Unsupported& e) {
            // An operation's recognised decline: core_op_declined's signal.
            PyErr_SetString(PyExc_NotImplementedError, e.what());
        } catch (const meshioplusplus::CancelledError& e) {
            if (!PyErr_Occurred()) {
                py::object exc = py::module_::import("meshioplusplus").attr("CancelledError");
                PyErr_SetString(exc.ptr(), e.what());
            }
        }
    });

    py::class_<CoreCancelToken, std::shared_ptr<CoreCancelToken>>(m, "CancelToken")
        .def(py::init<>())
        .def(
            "cancel",
            [](CoreCancelToken& rSelf) { rSelf.mCancelled.store(true, std::memory_order_relaxed); })
        .def("reset",
             [](CoreCancelToken& rSelf) {
                 rSelf.mCancelled.store(false, std::memory_order_relaxed);
             })
        .def_property_readonly("is_cancelled", [](const CoreCancelToken& rSelf) {
            return rSelf.mCancelled.load(std::memory_order_relaxed);
        });

    m.def("_push_progress_context", [](py::object cb, std::shared_ptr<CoreCancelToken> token) {
        py::object prev_cb = gCorePyProgress.mCallback
                                 ? py::reinterpret_steal<py::object>(gCorePyProgress.mCallback)
                                 : py::none();
        std::shared_ptr<CoreCancelToken> prev_tok = std::move(gCorePyProgress.mToken);
        gCorePyProgress.mCallback = cb.is_none() ? nullptr : cb.inc_ref().ptr();
        gCorePyProgress.mToken = std::move(token);
        return py::make_tuple(prev_cb, prev_tok);
    });

    m.def("_pop_progress_context", [](py::tuple prev) {
        if (gCorePyProgress.mCallback != nullptr) {
            Py_DECREF(gCorePyProgress.mCallback);
            gCorePyProgress.mCallback = nullptr;
        }
        py::object prev_cb = prev[0];
        gCorePyProgress.mCallback = prev_cb.is_none() ? nullptr : prev_cb.inc_ref().ptr();
        gCorePyProgress.mToken =
            prev[1].is_none() ? nullptr : prev[1].cast<std::shared_ptr<CoreCancelToken>>();
    });

    // Shared cell-type metadata (single source of truth with Python).
    m.def("num_nodes_per_cell", []() { return meshioplusplus::num_nodes_per_cell(); });
    m.def("topological_dimension", []() { return meshioplusplus::topological_dimension(); });

    // Debug helper: Python mesh -> C++ mesh (zero-copy views) -> Python mesh
    // (capsule-backed arrays). Exercises both conversion directions. With
    // allow_ragged=True it also round-trips polyhedron / jagged-polygon blocks
    // through the C++ ragged CellBlock representation (a copy).
    m.def(
        "_roundtrip",
        [](py::object pymesh, bool allow_ragged) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::Mesh cpp =
                meshioplusplus_py::py_to_mesh(pymesh, refs,
                                              /*lenient_field_data=*/false, allow_ragged);
            return meshioplusplus_py::mesh_to_py(std::move(cpp));
        },
        py::arg("pymesh"), py::arg("allow_ragged") = false);

    // VTU writer (ascii / binary / zlib), zero-copy input from the Python mesh.
    // `share_faces` also turns the ragged conversion on: without it a polyhedral
    // mesh is declined here and written by the Python reference.
    m.def(
        "vtu_write_codec",
        [](const std::string& path, py::object pymesh, bool binary, const std::string& codec,
           bool share_faces) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/share_faces);
            core_nogil([&] {
                return meshioplusplus::write_vtu_codec(path, cpp_in.mMesh, binary,
                                                       core_codec_from_name(codec), share_faces);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("binary") = true, py::arg("codec") = "zlib",
        py::arg("share_faces") = false);

    m.def(
        "vtu_write_appended",
        [](const std::string& path, py::object pymesh, const std::string& codec, bool share_faces) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/share_faces);
            core_nogil([&] {
                return meshioplusplus::write_vtu_appended(
                    path, cpp_in.mMesh, core_codec_from_name(codec), share_faces);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("codec") = "zlib",
        py::arg("share_faces") = false);

    core_def_write_flags(m, "vtu_write", /*allow_ragged=*/false, &meshioplusplus::write_vtu);

    // VTI (ImageData) writer / reader. A lattice is rectangular by definition,
    // so allow_ragged stays false like VTU's.
    core_def_vtk_xml(m, "vti", /*allow_ragged=*/false, &meshioplusplus::write_vti_codec,
                     &meshioplusplus::write_vti, &meshioplusplus::read_vti);

    // VTS (StructuredGrid) writer / reader (v11.6.0, roadmap §1 tier B4). Same
    // dense-lattice requirement on write as VTI; allow_ragged stays false.
    core_def_vtk_xml(m, "vts", /*allow_ragged=*/false, &meshioplusplus::write_vts_codec,
                     &meshioplusplus::write_vts, &meshioplusplus::read_vts);

    // VTR (RectilinearGrid) writer / reader (v11.6.0, roadmap §1 tier B4). The
    // writer needs a UNIFORM dense lattice (same requirement as VTI/VTS); the
    // reader is fully general (any monotonic per-axis coordinates).
    core_def_vtk_xml(m, "vtr", /*allow_ragged=*/false, &meshioplusplus::write_vtr_codec,
                     &meshioplusplus::write_vtr, &meshioplusplus::read_vtr);

    // VTM (MultiBlock) writer / reader (v11.6.0, roadmap §1 tier B4, part 3 of
    // 3). Each CellBlock becomes its own .vtu piece, so allow_ragged=true like
    // VTP -- a jagged/polyhedron block is legal in a piece, and the C++ writer
    // (via write_vtu_codec) is the one that actually validates it.
    core_def_vtk_xml(m, "vtm", /*allow_ragged=*/true, &meshioplusplus::write_vtm_codec,
                     &meshioplusplus::write_vtm, &meshioplusplus::read_vtm);
    core_def_vtk_xml(m, "vtpc", /*allow_ragged=*/true, &meshioplusplus::write_vtpc_codec,
                     &meshioplusplus::write_vtpc, &meshioplusplus::read_vtpc, /*pieces=*/true);
    core_def_vtk_xml(m, "vtpd", /*allow_ragged=*/true, &meshioplusplus::write_vtpd_codec,
                     &meshioplusplus::write_vtpd, &meshioplusplus::read_vtpd, /*pieces=*/true);

    // ParaView parallel indices (.pvtu / .pvtp, v15.0.0): an index
    // plus one .vtu/.vtp piece per part. allow_ragged=true like vtm -- a piece is a
    // standalone file that may hold jagged blocks. `write_pieces_codec` takes the
    // list `partition` returns; `ghosts` is "keep" or "drop".
    // OpenVDB (.vdb): dispatched through the runtime openvdb_provider()
    // (`meshioplusplus-openvdb` add-on or `-DMESHIOPLUSPLUS_WITH_OPENVDB=ON`).
    m.def(
        "openvdb_read",
        [](const std::string& path) {
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::read_openvdb(path); }));
        },
        py::arg("path"), "Read an OpenVDB (.vdb) sparse-volume file.");
    m.def(
        "openvdb_write",
        [](const std::string& path, py::object pymesh) {
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                meshioplusplus::write_openvdb(path, mesh);
            });
        },
        py::arg("path"), py::arg("mesh"), "Write a uniform 3D lattice mesh to OpenVDB (.vdb).");

    // Parallel indexes of structured data (.pvti / .pvtr / .pvts): every piece
    // placed by its Extent on read; split by partition:part box on write.
    for (const auto& [name, format, fn] :
         {std::tuple{"pvti_read", "pvti", &meshioplusplus::read_pvti},
          std::tuple{"pvtr_read", "pvtr", &meshioplusplus::read_pvtr},
          std::tuple{"pvts_read", "pvts", &meshioplusplus::read_pvts}})
        core_def_read_piece(m, name, format, fn);
    for (const auto& [name, fn] : {std::pair{"pvti_write", &meshioplusplus::write_pvti},
                                   std::pair{"pvtr_write", &meshioplusplus::write_pvtr},
                                   std::pair{"pvts_write", &meshioplusplus::write_pvts}}) {
        m.def(
            name,
            [fn](const std::string& path, py::object py_mesh, bool binary) {
                meshioplusplus_py::PyMeshRefs refs;
                const auto mesh = meshioplusplus_py::py_to_mesh(py_mesh, refs);
                core_nogil([&] { fn(path, mesh, binary); });
            },
            py::arg("path"), py::arg("mesh"), py::arg("binary") = true);
    }
    core_def_parallel_xml(m, "pvtu", &meshioplusplus::write_pvtu_codec,
                          &meshioplusplus::write_pvtu_pieces_codec, &meshioplusplus::read_pvtu);
    core_def_parallel_xml(m, "pvtp", &meshioplusplus::write_pvtp_codec,
                          &meshioplusplus::write_pvtp_pieces_codec, &meshioplusplus::read_pvtp);

    // ParaView collection (.pvd): one .vtu per step. `time_step` selects the step
    // (the distinct `timestep=` values), `piece` one part of it.
    core_def_write_codec(m, "pvd_write_codec", /*allow_ragged=*/true,
                         &meshioplusplus::write_pvd_codec);

    m.def("pvd_read",
          guard_read("pvd",
                     [](const std::string& path, bool points_only, py::object arrays, int time_step,
                        py::object piece, const std::string& ghosts) {
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&, opts = core_read_options(points_only, arrays, time_step,
                                                                     piece, false, ghosts)] {
                                 return meshioplusplus::read_pvd(path, opts);
                             }));
                     }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("time_step") = 0, py::arg("piece") = py::none(), py::arg("ghosts") = "keep");

    // VTP (PolyData) writer / reader; allow_ragged so jagged polygon blocks
    // reach the C++ writer (they are legal PolyData Polys rows).
    core_def_vtk_xml(m, "vtp", /*allow_ragged=*/true, &meshioplusplus::write_vtp_codec,
                     &meshioplusplus::write_vtp, &meshioplusplus::read_vtp);

    // VTU reader -> Python mesh (zero-copy capsule-backed arrays).
    core_def_read_options(m, "vtu_read", "vtu", &meshioplusplus::read_vtu);

    // VTK writer (version 5.1 or 4.2; ascii or big-endian binary).
    core_def_write_flags(m, "vtk_write", /*allow_ragged=*/false, &meshioplusplus::write_vtk);

    // VTK 5.1 reader -> Python mesh (zero-copy capsule-backed arrays).
    core_def_read(m, "vtk_read", "vtk", &meshioplusplus::read_vtk);

    // Boundary-skin extraction (volume mesh -> surface mesh).
    m.def(
        "extract_skin",
        [](py::object pymesh, bool linearize) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::extract_skin(cpp, linearize); }));
        },
        py::arg("mesh"), py::arg("linearize") = false);

    // Surface/boundary extraction (auto: volume -> faces, surface -> edges).
    m.def(
        "extract_surface",
        [](py::object pymesh, bool record_parent_ids) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            return meshioplusplus_py::mesh_to_py(core_nogil(
                [&] { return meshioplusplus::extract_surface(cpp, record_parent_ids); }));
        },
        py::arg("mesh"), py::arg("record_parent_ids") = false);

    // Mesh quality: attach per-cell metrics as cell_data.
    m.def(
        "attach_quality",
        [](py::object pymesh) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::attach_quality(cpp); }));
        },
        py::arg("mesh"));

    // Mesh quality: full per-cell report (summaries + arrays + counts).
    m.def(
        "compute_quality",
        [](py::object pymesh) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::QualityReport rep =
                core_nogil([&] { return meshioplusplus::compute_quality(cpp); });
            py::dict out;
            core_quality_dict(out, rep);
            py::dict cell_arrays;
            for (auto& entry : rep.mCellArrays) {
                py::list lst;
                for (meshioplusplus::NDArray& a : entry.second)
                    lst.append(meshioplusplus_py::numpy_from_ndarray(std::move(a)));
                cell_arrays[py::str(entry.first)] = lst;
            }
            out["cell_arrays"] = cell_arrays;
            return out;
        },
        py::arg("mesh"));

    // Content-based format detection ("" if unsure).
    m.def(
        "sniff_format",
        [](const std::string& path) {
            return core_nogil([&] { return meshioplusplus::sniff_format(path); });
        },
        py::arg("path"));

    // A ranked detection report: [(format, confidence, reason)] (roadmap 2.4.9).
    m.def(
        "detect_format",
        [](const std::string& path) {
            const auto found = core_nogil([&] { return meshioplusplus::detect_format(path); });
            py::list out;
            for (const auto& c : found)
                out.append(py::make_tuple(c.mFormat, c.mConfidence, c.mReason));
            return out;
        },
        py::arg("path"));

    // The native decompression a registry read of `cube.msh.gz` goes through,
    // for the Python twin's codecs the standard library lacks (zstd before
    // Python 3.14). See detail/compressed_input.hpp.
    m.def(
        "decompress",
        [](const std::string& suffix, const py::bytes& data) {
            const meshioplusplus::detail::Compression kind =
                meshioplusplus::detail::compression_from_suffix("x" + suffix);
            if (kind == meshioplusplus::detail::Compression::None)
                throw std::invalid_argument("meshio++: decompress: unknown suffix '" + suffix +
                                            "' (expected .gz, .bz2, .xz, .zst or .zip)");
            const std::string in = data;
            std::string out =
                core_nogil([&] { return meshioplusplus::detail::decompress_bytes(kind, in); });
            return py::bytes(out);
        },
        py::arg("suffix"), py::arg("data"));
    m.def("compression_available", [](const std::string& suffix) {
        const meshioplusplus::detail::Compression kind =
            meshioplusplus::detail::compression_from_suffix("x" + suffix);
        return kind != meshioplusplus::detail::Compression::None &&
               meshioplusplus::detail::compression_available(kind);
    });

    // Lightweight file summary: counts, cell-block shapes and data-array names
    // without materializing the heavy arrays. Formats lacking a native metadata
    // path are read in full and report fell_back_to_full_read=True -- the
    // answer is always correct, and always honest about whether it was cheap.
    m.def("read_metadata",
          guard_read("metadata",
                     [](const std::string& path, const std::string& format) {
                         std::string fmt = format;
                         if (fmt.empty()) {
                             try {
                                 fmt = meshioplusplus::resolve_format(path, "");
                             } catch (const meshioplusplus::ReadError&) {
                                 fmt = meshioplusplus::sniff_format(path);  // read-only fallback
                                 if (fmt.empty())
                                     throw;
                             }
                         }
                         return core_metadata_to_py(core_nogil([&] {
                             return meshioplusplus::registry_read_metadata(
                                 path, fmt, meshioplusplus::ReadOptions{});
                         }));
                     }),
          py::arg("path"), py::arg("format") = "");

    // The native registry's own lists, the way WASM's availableFormats reports
    // them: what reads, what writes, and the extension defaults. The drift guard
    // in tests/python/test_conformance.py holds them against Python's registry.
    m.def("registry_formats", []() {
        // A format may read only through the options-aware table.
        std::set<std::string> read_names;
        for (const auto& entry : meshioplusplus::registry_readers())
            read_names.insert(entry.first);
        for (const auto& entry : meshioplusplus::registry_readers_ex())
            read_names.insert(entry.first);
        py::list readable;
        for (const std::string& name : read_names)
            readable.append(name);
        py::list writable;
        for (const auto& entry : meshioplusplus::registry_writers())
            writable.append(entry.first);
        py::dict extensions;
        for (const auto& [ext, fmt] : meshioplusplus::registry_extension_defaults())
            extensions[py::str(ext)] = fmt;
        py::dict out;
        out["readable"] = readable;
        out["writable"] = writable;
        out["extensions"] = extensions;
        return out;
    });
    m.def(
        "resolve_write_format",
        [](const std::string& path, const std::string& format) {
            return meshioplusplus::resolve_write_format(path, format);
        },
        py::arg("path"), py::arg("format") = "");

    // Whether `format` has a native selective-read path (rather than being read
    // whole and filtered afterwards).
    m.def(
        "reader_supports_options",
        [](const std::string& format) {
            return meshioplusplus::registry_reader_supports_options(format);
        },
        py::arg("format"));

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

    // Regular grids. `grid` builds a lattice from nothing -- the library's first
    // mesh *generator* -- and `voxelize` builds one around a mesh, optionally
    // keeping only the cells its surface passes through or encloses.
    core_def_mesh_fn(m, "grid",
                     static_cast<meshioplusplus::Mesh (*)(
                         const std::array<std::int64_t, 3>&, const std::array<double, 3>&,
                         const std::array<double, 3>&, std::int64_t)>(&meshioplusplus::grid),
                     py::arg("dims"), py::arg("origin") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("spacing") = std::array<double, 3>{{1.0, 1.0, 1.0}},
                     py::arg("max_cells") = 20000000);

    // Parametric generators (operations/primitives.hpp): `grid`'s siblings.
    core_def_mesh_fn(m, "rectangle",
                     static_cast<meshioplusplus::Mesh (*)(
                         const std::array<std::int64_t, 2>&, const std::array<double, 2>&,
                         const std::array<double, 3>&, const std::string&, const std::string&, int,
                         std::int64_t, bool)>(&meshioplusplus::rectangle),
                     py::arg("dims") = std::array<std::int64_t, 2>{{1, 1}},
                     py::arg("size") = std::array<double, 2>{{1.0, 1.0}},
                     py::arg("origin") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("cell_type") = "quad", py::arg("split") = "zigzag",
                     py::arg("order") = 1, py::arg("max_cells") = 20000000,
                     py::arg("complete") = false);
    core_def_mesh_fn(
        m, "box",
        static_cast<meshioplusplus::Mesh (*)(
            const std::array<std::int64_t, 3>&, const std::array<double, 3>&,
            const std::array<double, 3>&, const std::string&, int, std::int64_t, bool)>(
            &meshioplusplus::box),
        py::arg("dims") = std::array<std::int64_t, 3>{{1, 1, 1}},
        py::arg("size") = std::array<double, 3>{{1.0, 1.0, 1.0}},
        py::arg("origin") = std::array<double, 3>{{0.0, 0.0, 0.0}},
        py::arg("cell_type") = "hexahedron", py::arg("order") = 1, py::arg("max_cells") = 20000000,
        py::arg("complete") = false);
    core_def_mesh_fn(
        m, "disk",
        static_cast<meshioplusplus::Mesh (*)(double, std::int64_t, const std::array<double, 3>&,
                                             const std::string&, int, std::int64_t, bool)>(
            &meshioplusplus::disk),
        py::arg("radius") = 1.0, py::arg("n") = 8,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("cell_type") = "quad",
        py::arg("order") = 1, py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(m, "uv_sphere",
                     static_cast<meshioplusplus::Mesh (*)(
                         double, std::int64_t, std::int64_t, const std::array<double, 3>&,
                         const std::string&, int, std::int64_t, bool)>(&meshioplusplus::uv_sphere),
                     py::arg("radius") = 1.0, py::arg("nu") = 16, py::arg("nv") = 8,
                     py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("cell_type") = "triangle", py::arg("order") = 1,
                     py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "icosa_sphere",
        static_cast<meshioplusplus::Mesh (*)(double, std::int64_t, const std::array<double, 3>&,
                                             int, std::int64_t, bool)>(
            &meshioplusplus::icosa_sphere),
        py::arg("radius") = 1.0, py::arg("subdivisions") = 2,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("order") = 1,
        py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(m, "cylinder",
                     static_cast<meshioplusplus::Mesh (*)(
                         double, double, std::int64_t, std::int64_t, const std::array<double, 3>&,
                         const std::string&, int, std::int64_t, bool)>(&meshioplusplus::cylinder),
                     py::arg("radius") = 1.0, py::arg("height") = 1.0, py::arg("nxy") = 8,
                     py::arg("nz") = 8, py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("cell_type") = "hexahedron", py::arg("order") = 1,
                     py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(m, "reference_triangle",
                     static_cast<meshioplusplus::Mesh (*)(
                         std::int64_t, const std::array<double, 2>&, const std::array<double, 3>&,
                         int, std::int64_t, bool)>(&meshioplusplus::reference_triangle),
                     py::arg("n") = 4, py::arg("size") = std::array<double, 2>{{1.0, 1.0}},
                     py::arg("origin") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("order") = 1, py::arg("max_cells") = 20000000,
                     py::arg("complete") = false);
    core_def_mesh_fn(m, "ngon",
                     static_cast<meshioplusplus::Mesh (*)(
                         std::int64_t, double, std::int64_t, const std::array<double, 3>&, int,
                         std::int64_t, bool)>(&meshioplusplus::ngon),
                     py::arg("sides") = 6, py::arg("radius") = 1.0, py::arg("rings") = 1,
                     py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("order") = 1, py::arg("max_cells") = 20000000,
                     py::arg("complete") = false);
    core_def_mesh_fn(
        m, "annulus",
        static_cast<meshioplusplus::Mesh (*)(double, double, std::int64_t, std::int64_t, double,
                                             const std::array<double, 3>&, const std::string&, int,
                                             std::int64_t, bool)>(&meshioplusplus::annulus),
        py::arg("inner_radius") = 0.5, py::arg("outer_radius") = 1.0, py::arg("ntheta") = 16,
        py::arg("nr") = 4, py::arg("angle") = 6.283185307179586,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("cell_type") = "quad",
        py::arg("order") = 1, py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "lshape",
        static_cast<meshioplusplus::Mesh (*)(std::int64_t, double, const std::array<double, 3>&,
                                             const std::string&, int, std::int64_t, bool)>(
            &meshioplusplus::lshape),
        py::arg("n") = 4, py::arg("size") = 2.0,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("cell_type") = "quad",
        py::arg("order") = 1, py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "plate_with_hole",
        static_cast<meshioplusplus::Mesh (*)(double, double, std::int64_t, std::int64_t,
                                             const std::array<double, 3>&, const std::string&, int,
                                             std::int64_t, bool)>(&meshioplusplus::plate_with_hole),
        py::arg("radius") = 0.25, py::arg("size") = 1.0, py::arg("nt") = 8, py::arg("nr") = 4,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("cell_type") = "quad",
        py::arg("order") = 1, py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "honeycomb",
        static_cast<meshioplusplus::Mesh (*)(const std::array<std::int64_t, 2>&, double,
                                             const std::array<double, 3>&, std::int64_t)>(
            &meshioplusplus::honeycomb),
        py::arg("dims") = std::array<std::int64_t, 2>{{4, 4}}, py::arg("edge") = 1.0,
        py::arg("origin") = std::array<double, 3>{{0.0, 0.0, 0.0}},
        py::arg("max_cells") = 20000000);
    core_def_mesh_fn(m, "reference_cells",
                     static_cast<meshioplusplus::Mesh (*)(const std::vector<std::string>&, bool)>(
                         &meshioplusplus::reference_cells),
                     py::arg("types") = std::vector<std::string>{}, py::arg("pairs") = false);
    core_def_mesh_fn(m, "line",
                     static_cast<meshioplusplus::Mesh (*)(
                         std::int64_t, const std::array<double, 3>&, const std::array<double, 3>&,
                         int, std::int64_t, bool)>(&meshioplusplus::line),
                     py::arg("n") = 8, py::arg("start") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("end") = std::array<double, 3>{{1.0, 0.0, 0.0}}, py::arg("order") = 1,
                     py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "circle",
        static_cast<meshioplusplus::Mesh (*)(double, std::int64_t, const std::array<double, 3>&,
                                             int, std::int64_t, bool)>(&meshioplusplus::circle),
        py::arg("radius") = 1.0, py::arg("n") = 16,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("order") = 1,
        py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(m, "helix",
                     static_cast<meshioplusplus::Mesh (*)(
                         double, double, double, std::int64_t, const std::array<double, 3>&, int,
                         std::int64_t, bool)>(&meshioplusplus::helix),
                     py::arg("radius") = 1.0, py::arg("pitch") = 1.0, py::arg("turns") = 2.0,
                     py::arg("n") = 32, py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("order") = 1, py::arg("max_cells") = 20000000,
                     py::arg("complete") = false);
    core_def_mesh_fn(
        m, "sphere_points",
        static_cast<meshioplusplus::Mesh (*)(std::int64_t, double, const std::array<double, 3>&,
                                             std::int64_t)>(&meshioplusplus::sphere_points),
        py::arg("n") = 100, py::arg("radius") = 1.0,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
        py::arg("max_cells") = 20000000);
    core_def_mesh_fn(m, "box_points",
                     static_cast<meshioplusplus::Mesh (*)(
                         std::int64_t, const std::array<double, 3>&, const std::array<double, 3>&,
                         std::uint64_t, std::int64_t)>(&meshioplusplus::box_points),
                     py::arg("n") = 100, py::arg("size") = std::array<double, 3>{{1.0, 1.0, 1.0}},
                     py::arg("origin") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("seed") = 0, py::arg("max_cells") = 20000000);
    core_def_mesh_fn(
        m, "tetra_sphere",
        static_cast<meshioplusplus::Mesh (*)(double, std::int64_t, const std::array<double, 3>&,
                                             int, std::int64_t, bool)>(
            &meshioplusplus::tetra_sphere),
        py::arg("radius") = 1.0, py::arg("subdivisions") = 3,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("order") = 1,
        py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "octa_sphere",
        static_cast<meshioplusplus::Mesh (*)(double, std::int64_t, const std::array<double, 3>&,
                                             int, std::int64_t, bool)>(
            &meshioplusplus::octa_sphere),
        py::arg("radius") = 1.0, py::arg("subdivisions") = 2,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("order") = 1,
        py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "cube_sphere",
        static_cast<meshioplusplus::Mesh (*)(double, std::int64_t, const std::array<double, 3>&,
                                             const std::string&, int, std::int64_t, bool)>(
            &meshioplusplus::cube_sphere),
        py::arg("radius") = 1.0, py::arg("n") = 4,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("cell_type") = "quad",
        py::arg("order") = 1, py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "geo_sphere",
        static_cast<meshioplusplus::Mesh (*)(double, std::int64_t, const std::array<double, 3>&,
                                             int, std::int64_t, bool)>(&meshioplusplus::geo_sphere),
        py::arg("radius") = 1.0, py::arg("n") = 4,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("order") = 1,
        py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "torus",
        static_cast<meshioplusplus::Mesh (*)(double, double, std::int64_t, std::int64_t,
                                             const std::array<double, 3>&, const std::string&, int,
                                             std::int64_t, bool)>(&meshioplusplus::torus),
        py::arg("major_radius") = 1.0, py::arg("minor_radius") = 0.25, py::arg("nu") = 32,
        py::arg("nv") = 16, py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
        py::arg("cell_type") = "quad", py::arg("order") = 1, py::arg("max_cells") = 20000000,
        py::arg("complete") = false);
    core_def_mesh_fn(
        m, "moebius",
        static_cast<meshioplusplus::Mesh (*)(
            double, double, std::int64_t, std::int64_t, std::int64_t, const std::array<double, 3>&,
            const std::string&, int, std::int64_t, bool)>(&meshioplusplus::moebius),
        py::arg("radius") = 1.0, py::arg("width") = 0.5, py::arg("nu") = 32, py::arg("nv") = 4,
        py::arg("num_twists") = 1, py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
        py::arg("cell_type") = "quad", py::arg("order") = 1, py::arg("max_cells") = 20000000,
        py::arg("complete") = false);
    core_def_mesh_fn(m, "tube",
                     static_cast<meshioplusplus::Mesh (*)(
                         double, double, std::int64_t, std::int64_t, const std::array<double, 3>&,
                         const std::string&, int, std::int64_t, bool)>(&meshioplusplus::tube),
                     py::arg("radius") = 1.0, py::arg("height") = 1.0, py::arg("ntheta") = 16,
                     py::arg("nz") = 4, py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("cell_type") = "quad", py::arg("order") = 1,
                     py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(m, "cone",
                     static_cast<meshioplusplus::Mesh (*)(
                         double, double, std::int64_t, std::int64_t, const std::array<double, 3>&,
                         const std::string&, int, std::int64_t, bool)>(&meshioplusplus::cone),
                     py::arg("radius") = 1.0, py::arg("height") = 1.0, py::arg("ntheta") = 16,
                     py::arg("nz") = 4, py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("cell_type") = "quad", py::arg("order") = 1,
                     py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "capsule",
        static_cast<meshioplusplus::Mesh (*)(
            double, double, std::int64_t, std::int64_t, std::int64_t, const std::array<double, 3>&,
            const std::string&, int, std::int64_t, bool)>(&meshioplusplus::capsule),
        py::arg("radius") = 0.5, py::arg("height") = 1.0, py::arg("ntheta") = 16, py::arg("nz") = 4,
        py::arg("ncap") = 4, py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
        py::arg("cell_type") = "quad", py::arg("order") = 1, py::arg("max_cells") = 20000000,
        py::arg("complete") = false);
    core_def_mesh_fn(
        m, "box_surface",
        static_cast<meshioplusplus::Mesh (*)(
            const std::array<std::int64_t, 3>&, const std::array<double, 3>&,
            const std::array<double, 3>&, const std::string&, int, std::int64_t, bool)>(
            &meshioplusplus::box_surface),
        py::arg("dims") = std::array<std::int64_t, 3>{{1, 1, 1}},
        py::arg("size") = std::array<double, 3>{{1.0, 1.0, 1.0}},
        py::arg("origin") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("cell_type") = "quad",
        py::arg("order") = 1, py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(m, "platonic",
                     static_cast<meshioplusplus::Mesh (*)(
                         const std::string&, double, const std::array<double, 3>&, std::int64_t)>(
                         &meshioplusplus::platonic),
                     py::arg("name") = "icosahedron", py::arg("radius") = 1.0,
                     py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("max_cells") = 20000000);
    core_def_mesh_fn(
        m, "ball",
        static_cast<meshioplusplus::Mesh (*)(double, std::int64_t, const std::array<double, 3>&,
                                             const std::string&, int, std::int64_t, bool)>(
            &meshioplusplus::ball),
        py::arg("radius") = 1.0, py::arg("n") = 4,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
        py::arg("cell_type") = "hexahedron", py::arg("order") = 1, py::arg("max_cells") = 20000000,
        py::arg("complete") = false);
    core_def_mesh_fn(
        m, "spherical_shell",
        static_cast<meshioplusplus::Mesh (*)(double, double, std::int64_t, std::int64_t, double,
                                             const std::array<double, 3>&, int, std::int64_t,
                                             bool)>(&meshioplusplus::spherical_shell),
        py::arg("inner_radius") = 0.5, py::arg("outer_radius") = 1.0, py::arg("n") = 4,
        py::arg("nr") = 2, py::arg("ratio") = 1.0,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("order") = 1,
        py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "pipe",
        static_cast<meshioplusplus::Mesh (*)(double, double, double, std::int64_t, std::int64_t,
                                             std::int64_t, double, const std::array<double, 3>&,
                                             int, std::int64_t, bool)>(&meshioplusplus::pipe),
        py::arg("inner_radius") = 0.5, py::arg("outer_radius") = 1.0, py::arg("height") = 1.0,
        py::arg("ntheta") = 16, py::arg("nr") = 2, py::arg("nz") = 4, py::arg("ratio") = 1.0,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("order") = 1,
        py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "fichera",
        static_cast<meshioplusplus::Mesh (*)(std::int64_t, double, const std::array<double, 3>&,
                                             const std::string&, int, std::int64_t, bool)>(
            &meshioplusplus::fichera),
        py::arg("n") = 2, py::arg("size") = 2.0,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
        py::arg("cell_type") = "hexahedron", py::arg("order") = 1, py::arg("max_cells") = 20000000,
        py::arg("complete") = false);
    core_def_mesh_fn(
        m, "solid_torus",
        static_cast<meshioplusplus::Mesh (*)(double, double, std::int64_t, std::int64_t,
                                             const std::array<double, 3>&, int, std::int64_t,
                                             bool)>(&meshioplusplus::solid_torus),
        py::arg("major_radius") = 1.0, py::arg("minor_radius") = 0.25, py::arg("n") = 4,
        py::arg("nu") = 32, py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
        py::arg("order") = 1, py::arg("max_cells") = 20000000, py::arg("complete") = false);

    m.def(
        "voxelize",
        [](py::object pymesh, py::object resolution, py::object cell_size, py::object bounds,
           double padding, double padding_relative, const std::string& fill, bool attach_occupancy,
           std::int64_t max_cells, const std::string& sign, const std::string& watertight_check,
           const std::string& plane) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::VoxelOptions options;
            options.mPlane = meshioplusplus::detail::planar_plane_from_name(plane);
            core_grid_extent(options, resolution, cell_size, bounds, padding, padding_relative);
            options.mFill = meshioplusplus::voxel_fill_from_name(fill);
            options.mAttachOccupancy = attach_occupancy;
            options.mMaxCells = max_cells;
            options.mDistance.mSign = meshioplusplus::sdf_sign_from_name(sign);
            options.mDistance.mWatertightCheck =
                meshioplusplus::sdf_watertight_check_from_name(watertight_check);
            meshioplusplus::VoxelResult r =
                core_nogil([&] { return meshioplusplus::voxelize(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["dims"] = r.mDims;
            out["origin"] = r.mOrigin;
            out["spacing"] = r.mSpacing;
            out["num_occupied"] = r.mNumOccupied;
            return out;
        },
        py::arg("mesh"), py::arg("resolution") = py::none(), py::arg("cell_size") = py::none(),
        py::arg("bounds") = py::none(), py::arg("padding") = 0.0, py::arg("padding_relative") = 0.0,
        py::arg("fill") = "all", py::arg("attach_occupancy") = false,
        py::arg("max_cells") = 20000000, py::arg("sign") = "pseudonormal",
        py::arg("watertight_check") = "warn", py::arg("plane") = "auto");

    // Octree / quadtree leaves around a skin.
    m.def(
        "octree",
        [](py::object pymesh, std::array<std::int64_t, 3> root_cells, std::int64_t min_level,
           std::int64_t max_level, py::object bounds, double padding, double padding_relative,
           std::int64_t dimension, double sample_distance, const std::string& balance,
           const std::string& fill, bool attach_distance, bool even_odd, std::int64_t max_cells,
           const std::string& sign, const std::string& watertight_check,
           const std::string& transition, bool snap, std::int64_t surface_level,
           double curvature_threshold, double feature_angle, const std::string& size_array,
           const std::string& plane) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::OctreeOptions options;
            options.mTransition = meshioplusplus::octree_transition_from_name(transition);
            options.mSnap = snap;
            options.mSurfaceLevel = surface_level;
            options.mCurvatureThreshold = curvature_threshold;
            options.mFeatureAngle = feature_angle;
            options.mSizeArray = size_array;
            options.mPlane = meshioplusplus::detail::planar_plane_from_name(plane);
            options.mRootCells = root_cells;
            options.mMinLevel = min_level;
            options.mMaxLevel = max_level;
            if (!bounds.is_none())
                options.mBounds = bounds.cast<std::array<double, 6>>();
            options.mPadding = padding;
            options.mPaddingRelative = padding_relative;
            options.mDimension = dimension;
            options.mSampleDistance = sample_distance;
            options.mBalance = meshioplusplus::octree_balance_from_name(balance);
            options.mFill = meshioplusplus::voxel_fill_from_name(fill);
            options.mAttachDistance = attach_distance;
            options.mEvenOdd = even_odd;
            options.mMaxCells = max_cells;
            options.mDistance.mSign = meshioplusplus::sdf_sign_from_name(sign);
            options.mDistance.mWatertightCheck =
                meshioplusplus::sdf_watertight_check_from_name(watertight_check);
            meshioplusplus::OctreeResult r =
                core_nogil([&] { return meshioplusplus::octree(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["dimension"] = r.mDimension;
            out["origin"] = r.mOrigin;
            out["root_size"] = r.mRootSize;
            out["num_leaves"] = r.mNumLeaves;
            out["num_hanging"] = r.mNumHanging;
            out["finest_level"] = r.mFinestLevel;
            out["num_snapped"] = r.mNumSnapped;
            out["num_refused"] = r.mNumRefused;
            return out;
        },
        py::arg("mesh"), py::arg("root_cells") = std::array<std::int64_t, 3>{{1, 1, 1}},
        py::arg("min_level") = 0, py::arg("max_level") = 4, py::arg("bounds") = py::none(),
        py::arg("padding") = 0.0, py::arg("padding_relative") = 0.0, py::arg("dimension") = 0,
        py::arg("sample_distance") = 0.0, py::arg("balance") = "face", py::arg("fill") = "all",
        py::arg("attach_distance") = false, py::arg("even_odd") = false,
        py::arg("max_cells") = 20000000, py::arg("sign") = "pseudonormal",
        py::arg("watertight_check") = "warn", py::arg("transition") = "hanging",
        py::arg("snap") = false, py::arg("surface_level") = -1,
        py::arg("curvature_threshold") = 0.0, py::arg("feature_angle") = 0.0,
        py::arg("size_array") = "", py::arg("plane") = "auto");

    // Boundary layers (roadmap 6.9): prisms grown from a surface along its
    // most normal normals. Returns a dict {mesh, num_cells, ...}. See
    // operations/boundary_layer.hpp.
    m.def(
        "boundary_layer",
        [](py::object pymesh, double first_height, double growth, int num_layers, bool reverse,
           double collision_fraction, int smooth_iterations, int max_shrink,
           const std::string& collapse, int normal_smooth_iterations, bool front_check) {
            auto mesh_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = mesh_in.mRefs;
            auto& mesh = mesh_in.mMesh;
            meshioplusplus::BoundaryLayerOptions o;
            o.mFirstHeight = first_height;
            o.mGrowth = growth;
            o.mNumLayers = num_layers;
            o.mReverse = reverse;
            o.mCollisionFraction = collision_fraction;
            o.mSmoothIterations = smooth_iterations;
            o.mMaxShrink = max_shrink;
            if (collapse == "points")
                o.mCollapse = meshioplusplus::BoundaryLayerCollapse::Points;
            else if (collapse == "layers")
                o.mCollapse = meshioplusplus::BoundaryLayerCollapse::Layers;
            else
                throw py::value_error(
                    "meshio++: boundary_layer: collapse must be 'points' or 'layers', not '" +
                    collapse + "'");
            o.mNormalSmoothIterations = normal_smooth_iterations;
            o.mFrontCheck = front_check;
            meshioplusplus::BoundaryLayerResult r =
                core_nogil([&] { return meshioplusplus::boundary_layer(mesh, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_cells"] = r.mNumCells;
            out["num_wedges"] = r.mNumWedges;
            out["num_hexahedra"] = r.mNumHexahedra;
            out["num_pyramids"] = r.mNumPyramids;
            out["num_tetrahedra"] = r.mNumTetrahedra;
            out["num_shrunk"] = r.mNumShrunk;
            out["num_collapsed"] = r.mNumCollapsed;
            out["num_not_visible"] = r.mNumNotVisible;
            out["num_fewer_layers"] = r.mNumFewerLayers;
            out["num_front_crossings"] = r.mNumFrontCrossings;
            out["min_scaled_jacobian"] = r.mMinScaledJacobian;
            out["min_thickness"] = r.mMinThickness;
            out["max_thickness"] = r.mMaxThickness;
            out["cap_closed"] = r.mCapClosed;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("first_height"), py::arg("growth") = 1.2,
        py::arg("num_layers") = 3, py::arg("reverse") = false, py::arg("collision_fraction") = 0.45,
        py::arg("smooth_iterations") = 5, py::arg("max_shrink") = 6, py::arg("collapse") = "points",
        py::arg("normal_smooth_iterations") = 0, py::arg("front_check") = true);

    // extrude / revolve (roadmap 3.1.2, 3.1.3): a surface swept into a volume
    // or a curve into a surface, along a vector or around an axis. Return a
    // dict {mesh, num_cells, ...}. See operations/extrude.hpp.
    const auto sweep_report = [](meshioplusplus::SweepResult& rR) {
        py::dict out;
        out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(rR.mMesh));
        out["num_cells"] = rR.mNumCells;
        out["num_hexahedra"] = rR.mNumHexahedra;
        out["num_wedges"] = rR.mNumWedges;
        out["num_pyramids"] = rR.mNumPyramids;
        out["num_tetrahedra"] = rR.mNumTetrahedra;
        out["num_quads"] = rR.mNumQuads;
        out["num_triangles"] = rR.mNumTriangles;
        out["num_flipped"] = rR.mNumFlipped;
        out["num_on_axis"] = rR.mNumOnAxis;
        out["min_scaled_jacobian"] = rR.mMinScaledJacobian;
        out["full"] = rR.mFull;
        out["warnings"] = rR.mWarnings;
        return out;
    };
    m.def(
        "extrude",
        [sweep_report](py::object pymesh, const std::array<double, 3>& direction, int num_layers,
                       double ratio, const std::vector<double>& offsets, bool record_layers,
                       std::int64_t max_cells) {
            auto mesh_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = mesh_in.mRefs;
            auto& mesh = mesh_in.mMesh;
            meshioplusplus::ExtrudeOptions o;
            o.mDirection = direction;
            o.mNumLayers = num_layers;
            o.mRatio = ratio;
            o.mOffsets = offsets;
            o.mRecordLayers = record_layers;
            o.mMaxCells = max_cells;
            meshioplusplus::SweepResult r =
                core_nogil([&] { return meshioplusplus::extrude(mesh, o); });
            return sweep_report(r);
        },
        py::arg("mesh"), py::arg("direction") = std::array<double, 3>{{0.0, 0.0, 1.0}},
        py::arg("num_layers") = 1, py::arg("ratio") = 1.0,
        py::arg("offsets") = std::vector<double>{}, py::arg("record_layers") = false,
        py::arg("max_cells") = 20000000);
    m.def(
        "revolve",
        [sweep_report](py::object pymesh, const std::array<double, 3>& axis,
                       const std::array<double, 3>& axis_point, double angle, int num_layers,
                       double tolerance, bool record_layers, std::int64_t max_cells) {
            auto mesh_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = mesh_in.mRefs;
            auto& mesh = mesh_in.mMesh;
            meshioplusplus::RevolveOptions o;
            o.mAxis = axis;
            o.mAxisPoint = axis_point;
            o.mAngle = angle;
            o.mNumLayers = num_layers;
            o.mTolerance = tolerance;
            o.mRecordLayers = record_layers;
            o.mMaxCells = max_cells;
            meshioplusplus::SweepResult r =
                core_nogil([&] { return meshioplusplus::revolve(mesh, o); });
            return sweep_report(r);
        },
        py::arg("mesh"), py::arg("axis") = std::array<double, 3>{{0.0, 1.0, 0.0}},
        py::arg("axis_point") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("angle") = 360.0,
        py::arg("num_layers") = 16, py::arg("tolerance") = 1e-9, py::arg("record_layers") = false,
        py::arg("max_cells") = 20000000);

    // mirror (roadmap 3.2.5): reflect across a plane with every cell right
    // side out. Returns a dict {mesh, num_flipped_cells, ...}. See
    // operations/mirror.hpp.
    m.def(
        "mirror",
        [](py::object pymesh, const std::array<double, 3>& origin,
           const std::array<double, 3>& normal, bool keep_original, bool weld, double tolerance,
           bool reflect_vector_data) {
            auto mesh_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = mesh_in.mRefs;
            auto& mesh = mesh_in.mMesh;
            meshioplusplus::MirrorOptions o;
            o.mOrigin = origin;
            o.mNormal = normal;
            o.mKeepOriginal = keep_original;
            o.mWeld = weld;
            o.mTolerance = tolerance;
            o.mReflectVectorData = reflect_vector_data;
            meshioplusplus::MirrorResult r =
                core_nogil([&] { return meshioplusplus::mirror(mesh, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_flipped_cells"] = r.mNumFlippedCells;
            out["num_points_on_plane"] = r.mNumPointsOnPlane;
            out["num_dropped_cells"] = r.mNumDroppedCells;
            out["num_dropped_sides"] = r.mNumDroppedSides;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("origin") = std::array<double, 3>{{0.0, 0.0, 0.0}},
        py::arg("normal") = std::array<double, 3>{{1.0, 0.0, 0.0}},
        py::arg("keep_original") = false, py::arg("weld") = true, py::arg("tolerance") = 1e-9,
        py::arg("reflect_vector_data") = false);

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

    // Field differential operators: the gradient / divergence / curl of a
    // point_data field, by Green-Gauss or least squares. `component` is negative
    // for "every component" -- note this is the OPPOSITE of isosurface's
    // sentinel, where negative means the row magnitude. An empty `output` name
    // selects the operator's default suffix. See operations/gradient.hpp.
    m.def(
        "gradient",
        [](py::object pymesh, const std::string& array, const std::string& op,
           const std::string& method, const std::string& location, const std::string& output,
           int component, bool overwrite) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::GradientOptions options;
            options.mArrayName = array;
            options.mOperator = meshioplusplus::gradient_operator_from_name(op);
            options.mMethod = meshioplusplus::gradient_method_from_name(method);
            options.mLocation = meshioplusplus::data_location_from_name(location);
            options.mOutputName = output;
            if (component >= 0)
                options.mComponent = component;
            options.mOverwrite = overwrite;
            meshioplusplus::GradientResult r =
                core_nogil([&] { return meshioplusplus::gradient(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_skipped"] = r.mNumSkipped;
            out["num_fallback"] = r.mNumFallback;
            return out;
        },
        py::arg("mesh"), py::arg("array"), py::arg("operator_") = "gradient",
        py::arg("method") = "green-gauss", py::arg("location") = "cell", py::arg("output") = "",
        py::arg("component") = -1, py::arg("overwrite") = false);

    // The Hessian (second derivative) of a scalar point_data field, built
    // entirely as a composition of two `gradient` calls. See
    // operations/hessian.hpp for the exactness argument and the scalar-only
    // scope.
    // Per-vertex mean and Gaussian curvature of a surface. The result carries
    // `total_angle_defect` on purpose: for a closed surface it is `2*pi*chi`
    // whatever the tessellation and whichever dual area, so the Gauss-Bonnet
    // invariant is checkable from Python and not only from a gtest. See
    // operations/curvature.hpp.
    m.def(
        "compute_curvature",
        [](py::object pymesh, bool mean, bool gaussian, const std::string& dual_area,
           bool include_boundary, bool record_area, bool record_principal,
           const std::string& region) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::CurvatureOptions options;
            options.mMean = mean;
            options.mGaussian = gaussian;
            options.mDualArea = meshioplusplus::curvature_dual_area_from_name(dual_area);
            options.mIncludeBoundary = include_boundary;
            options.mRecordArea = record_area;
            options.mRecordPrincipal = record_principal;
            options.mRegion = region;
            meshioplusplus::CurvatureResult r =
                core_nogil([&] { return meshioplusplus::compute_curvature(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_boundary"] = r.mNumBoundary;
            out["num_isolated"] = r.mNumIsolated;
            out["num_degenerate"] = r.mNumDegenerate;
            out["total_angle_defect"] = r.mTotalAngleDefect;
            out["quality"] = core_surface_quality_dict(r.mQuality);
            return out;
        },
        py::arg("mesh"), py::arg("mean") = true, py::arg("gaussian") = true,
        py::arg("dual_area") = "mixed-voronoi", py::arg("include_boundary") = false,
        py::arg("record_area") = false, py::arg("record_principal") = false,
        py::arg("region") = "");

    // Point and cell normals of a surface, optionally splitting vertices at
    // creases. See operations/normals.hpp.
    m.def(
        "compute_normals",
        [](py::object pymesh, bool point_normals, bool cell_normals, const std::string& weight,
           bool split, double split_angle, bool record_parent_ids, const std::string& region) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::NormalsOptions options;
            options.mPointNormals = point_normals;
            options.mCellNormals = cell_normals;
            options.mWeight = meshioplusplus::sdf_weight_from_name(weight);
            options.mSplit = split;
            options.mSplitAngle = split_angle;
            options.mRecordParentIds = record_parent_ids;
            options.mRegion = region;
            meshioplusplus::NormalsResult r =
                core_nogil([&] { return meshioplusplus::compute_normals(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_isolated"] = r.mNumIsolated;
            out["num_undefined"] = r.mNumUndefined;
            out["num_degenerate"] = r.mNumDegenerate;
            out["num_split_points"] = r.mNumSplitPoints;
            out["num_added_points"] = r.mNumAddedPoints;
            out["quality"] = core_surface_quality_dict(r.mQuality);
            return out;
        },
        py::arg("mesh"), py::arg("point_normals") = true, py::arg("cell_normals") = false,
        py::arg("weight") = "angle", py::arg("split") = false, py::arg("split_angle") = 30.0,
        py::arg("record_parent_ids") = false, py::arg("region") = "");

    // The software rasterizer and its encodings. See operations/render.hpp;
    // the Python API is meshioplusplus/_render.py.
    m.def(
        "render",
        [](py::object pymesh, py::dict options) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            const meshioplusplus::RenderOptions o = render_py_options(options);
            meshioplusplus::Frame f = core_nogil([&] { return meshioplusplus::render(cpp, o); });
            return render_py_result(std::move(f));
        },
        py::arg("mesh"), py::arg("options") = py::dict());
    m.def(
        "render_text",
        [](py::object pymesh, py::dict options, py::dict text) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            const meshioplusplus::RenderOptions o = render_py_options(options);
            const meshioplusplus::TextOptions t = render_py_text(text);
            return core_nogil([&] { return meshioplusplus::render_text(cpp, o, t); });
        },
        py::arg("mesh"), py::arg("options") = py::dict(), py::arg("text") = py::dict());
    m.def(
        "encode_text",
        [](py::array_t<std::uint8_t, py::array::c_style | py::array::forcecast> image,
           py::dict text, const std::vector<std::string>& notes) {
            const meshioplusplus::Frame f = render_py_frame(image, notes);
            const meshioplusplus::TextOptions t = render_py_text(text);
            return meshioplusplus::encode_text(f, t);
        },
        py::arg("image"), py::arg("text") = py::dict(),
        py::arg("notes") = std::vector<std::string>());
    m.def(
        "encode_png",
        [](py::array_t<std::uint8_t, py::array::c_style | py::array::forcecast> image,
           int compress) {
            const meshioplusplus::Frame f = render_py_frame(image, {});
            const std::string png = meshioplusplus::encode_png(f, compress);
            return py::bytes(png);
        },
        py::arg("image"), py::arg("compress") = 0);
    m.def(
        "text_frame_size",
        [](py::dict text) {
            double aspect = 1.0;
            const std::array<int, 2> size =
                meshioplusplus::text_frame_size(render_py_text(text), aspect);
            return py::make_tuple(size[0], size[1], aspect);
        },
        py::arg("text") = py::dict());
    m.def(
        "detect_color_depth",
        [](py::object no_color, py::object color_term, py::object term) {
            auto opt = [](py::object o) -> std::optional<std::string> {
                if (o.is_none())
                    return std::nullopt;
                return o.cast<std::string>();
            };
            const auto a = opt(no_color);
            const auto b = opt(color_term);
            const auto c = opt(term);
            switch (meshioplusplus::detect_color_depth(
                a ? a->c_str() : nullptr, b ? b->c_str() : nullptr, c ? c->c_str() : nullptr)) {
                case meshioplusplus::ColorDepth::TrueColor:
                    return std::string("truecolor");
                case meshioplusplus::ColorDepth::Palette256:
                    return std::string("256");
                case meshioplusplus::ColorDepth::Ansi16:
                    return std::string("16");
                default:
                    return std::string("mono");
            }
        },
        py::arg("no_color") = py::none(), py::arg("color_term") = py::none(),
        py::arg("term") = py::none());
    m.def(
        "encode_cast",
        [](py::object pymesh, py::dict options, py::dict text, py::dict snapshot) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            const meshioplusplus::RenderOptions o = render_py_options(options);
            const meshioplusplus::TextOptions t = render_py_text(text);
            const meshioplusplus::SnapshotOptions s = render_py_snapshot(snapshot);
            return core_nogil([&] { return meshioplusplus::encode_cast(cpp, o, t, s); });
        },
        py::arg("mesh"), py::arg("options") = py::dict(), py::arg("text") = py::dict(),
        py::arg("snapshot") = py::dict());
    m.def(
        "write_snapshot",
        [](const std::string& path, py::object pymesh, py::dict options, py::dict text,
           py::dict snapshot) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            const meshioplusplus::RenderOptions o = render_py_options(options);
            const meshioplusplus::TextOptions t = render_py_text(text);
            const meshioplusplus::SnapshotOptions s = render_py_snapshot(snapshot);
            core_nogil([&] { meshioplusplus::write_snapshot(path, cpp, o, t, s); });
        },
        py::arg("path"), py::arg("mesh"), py::arg("options") = py::dict(),
        py::arg("text") = py::dict(), py::arg("snapshot") = py::dict());

    // The interactive terminal viewer (roadmap 7.2): the same loop as the native
    // `tui` verb, compiled from src/cpp/cli/tui. With `replay` (bytes) it plays a
    // recorded input stream on a screen of cols x rows and returns what it wrote,
    // which is how the tests and the documentation figures drive it; without, it
    // takes over the terminal until the user quits.
    m.def(
        "tui",
        [](py::object pymesh, py::dict options, py::dict text, const std::string& title,
           py::object replay, int cols, int rows, py::object pycompare,
           const std::string& compare_title, bool diff, bool shared_range,
           const std::vector<std::string>& paths, const std::string& pattern,
           const std::string& input_format, int follow_ms, int settle_ms, double fps,
           const std::string& session, py::dict music) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus_py::PyMeshRefs compare_refs;
            meshioplusplus::Mesh cpp;
            if (!pymesh.is_none())
                cpp = meshioplusplus_py::py_to_mesh(pymesh, refs, /*lenient_field_data=*/true,
                                                    /*allow_ragged=*/true);
            meshioplusplus::Mesh other;
            meshioplusplus::cli::tui::TuiOptions t;
            if (!pycompare.is_none()) {
                other = meshioplusplus_py::py_to_mesh(pycompare, compare_refs,
                                                      /*lenient_field_data=*/true,
                                                      /*allow_ragged=*/true);
                t.mpCompare = &other;
                t.mCompareTitle = compare_title;
            }
            t.mRender = render_py_options(options);
            t.mText = render_py_text(text);
            t.mText.mNotes = false;  // the loop draws the notes itself
            if (text.contains("cell_aspect"))
                t.mCellAspectFromTerminal = false;
            t.mTitle = title;
            t.mDiff = diff;
            t.mSharedRange = shared_range;
            t.mFollowMs = follow_ms;
            t.mFollowSettleMs = settle_ms;
            t.mPlayFps = fps;
            t.mSessionPath = session;
            if (!paths.empty() || !pattern.empty())
                t.mpSeries = std::make_shared<meshioplusplus::cli::tui::PathSeries>(paths, pattern,
                                                                                    input_format);
            else if (pymesh.is_none())
                throw std::invalid_argument("meshio++: tui: give a mesh or a series");
            // The optional soundtrack and the theme's beat (see doc/tui.md).
            meshioplusplus::detail::SynthOptions synth;
            double volume = 0.3;
            if (music.contains("tempo"))
                synth.mTempo = music["tempo"].cast<double>();
            if (music.contains("seed"))
                synth.mSeed = music["seed"].cast<std::uint32_t>();
            if (music.contains("key"))
                synth.mKey = music["key"].cast<int>();
            if (music.contains("volume"))
                volume = music["volume"].cast<double>();
            if (!(volume >= 0.05 && volume <= 0.9))
                throw std::invalid_argument(
                    "meshio++: tui: the volume must lie in [0.05, 0.9] (the default is 0.3)");
            synth.mGain = volume;
            const bool play = music.contains("enabled") && music["enabled"].cast<bool>();
            const std::string music_out =
                music.contains("out") ? music["out"].cast<std::string>() : std::string();
            meshioplusplus::detail::synth_synthwave(synth);  // refuses a tempo or key out of range
            if (!music_out.empty())
                meshioplusplus::cli::tui::music_write_wav(music_out, synth);
            const bool reduced =
                (music.contains("reduced_motion") && music["reduced_motion"].cast<bool>()) ||
                meshioplusplus::cli::tui::reduced_motion_requested();
            const bool pulse = music.contains("pulse") && music["pulse"].cast<bool>();
            if (t.mRender.mTheme != meshioplusplus::RenderTheme::None && !reduced &&
                (pulse || play))
                t.mPulseTempo = synth.mTempo;
            meshioplusplus::cli::tui::MusicPlayer player(synth, volume);
            std::string music_message;
            if (play && replay.is_none()) {
                std::string why;
                if (!meshioplusplus::cli::tui::music_allowed(
                        music.contains("over_ssh") && music["over_ssh"].cast<bool>(), why))
                    music_message = "music: " + why + "; the viewer goes on silently";
                else if (player.Start(music_message)) {
                    t.mpMusic = &player;
                    music_message.clear();  // only a refusal is worth saying
                }
            }
            meshioplusplus::cli::tui::TuiReport report;
            py::dict out;
            if (!replay.is_none()) {
                const std::string script = py::cast<std::string>(replay);
                meshioplusplus::cli::tui::ScriptedIo io(script, cols, rows);
                report = core_nogil([&] {
                    meshioplusplus::cli::tui::TuiSession session_run(cpp, t);
                    return session_run.Run(io);
                });
                out["output"] = py::bytes(io.Output());
            } else {
                report =
                    core_nogil([&] { return meshioplusplus::cli::tui::run_on_terminal(cpp, t); });
                if (!report.mError.empty())
                    throw std::runtime_error(report.mError);
            }
            out["exit"] = report.mExit;
            out["frames"] = report.mFrames;
            out["status"] = report.mStatus;
            out["azimuth"] = report.mFinal.mAzimuth;
            out["elevation"] = report.mFinal.mElevation;
            out["zoom"] = report.mFinal.mZoom;
            out["pan_x"] = report.mFinal.mPanX;
            out["pan_y"] = report.mFinal.mPanY;
            out["step"] = report.mStep;
            out["probe"] = report.mProbe;
            out["error"] = report.mError;
            out["music"] = music_message;
            return out;
        },
        py::arg("mesh") = py::none(), py::arg("options") = py::dict(), py::arg("text") = py::dict(),
        py::arg("title") = "", py::arg("replay") = py::none(), py::arg("cols") = 100,
        py::arg("rows") = 40, py::arg("compare") = py::none(), py::arg("compare_title") = "",
        py::arg("diff") = false, py::arg("shared_range") = true,
        py::arg("paths") = std::vector<std::string>{}, py::arg("pattern") = "",
        py::arg("input_format") = "", py::arg("follow_ms") = 0, py::arg("settle_ms") = 300,
        py::arg("fps") = 4.0, py::arg("session") = "", py::arg("music") = py::dict());

    // Sharp, open, non-manifold and inconsistently wound edges as a line mesh.
    // See operations/feature_edges.hpp.
    m.def(
        "feature_edges",
        [](py::object pymesh, double feature_angle, bool feature, bool boundary, bool non_manifold,
           bool inconsistent, const std::string& region) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::FeatureEdgeOptions options;
            options.mFeatureAngleDeg = feature_angle;
            options.mFeature = feature;
            options.mBoundary = boundary;
            options.mNonManifold = non_manifold;
            options.mInconsistent = inconsistent;
            options.mRegion = region;
            meshioplusplus::FeatureEdgeResult r =
                core_nogil([&] { return meshioplusplus::feature_edges(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_feature"] = r.mNumFeature;
            out["num_boundary"] = r.mNumBoundary;
            out["num_non_manifold"] = r.mNumNonManifold;
            out["num_inconsistent"] = r.mNumInconsistent;
            return out;
        },
        py::arg("mesh"), py::arg("feature_angle") = 30.0, py::arg("feature") = true,
        py::arg("boundary") = true, py::arg("non_manifold") = true, py::arg("inconsistent") = true,
        py::arg("region") = "");

    // Hanging nodes, T-junctions and partial overlaps. See
    // operations/check_conformity.hpp.
    m.def(
        "check_conformity",
        [](py::object pymesh, double tolerance, bool attach_flags) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::ConformityOptions options;
            options.mTolerance = tolerance;
            options.mAttachFlags = attach_flags;
            meshioplusplus::ConformityResult r =
                core_nogil([&] { return meshioplusplus::check_conformity(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["dimension"] = r.mDimension;
            out["num_hanging_nodes"] = r.mNumHangingNodes;
            out["num_t_junctions"] = r.mNumTJunctions;
            out["num_partial_overlaps"] = r.mNumPartialOverlaps;
            out["num_unwelded_facets"] = r.mNumUnweldedFacets;
            out["num_boundary_facets"] = r.mNumBoundaryFacets;
            out["num_non_manifold_facets"] = r.mNumNonManifoldFacets;
            out["conforming"] = r.mConforming;
            out["interface_mode"] = r.mInterfaceMode;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("tolerance") = 1e-9, py::arg("attach_flags") = true);

    // Every defect in one report, as the core's own JSON text, with the terminal
    // summary and the gate the CLI and the pipeline share. See operations/diagnose.hpp.
    m.def(
        "diagnose",
        [](py::object pymesh, double tolerance, bool relative, bool check_intersections,
           bool quality, double needle_ratio, double cap_angle, std::int64_t max_listed,
           const std::vector<std::string>& fail_on) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::DiagnoseOptions options;
            options.mTolerance = tolerance;
            options.mRelative = relative;
            options.mCheckIntersections = check_intersections;
            options.mQuality = quality;
            options.mNeedleRatio = needle_ratio;
            options.mCapAngle = cap_angle;
            options.mMaxListed = max_listed;
            const meshioplusplus::DiagnoseReport r =
                core_nogil([&] { return meshioplusplus::diagnose(cpp, options); });
            py::dict out;
            out["json"] = meshioplusplus::diagnose_report_json(r);
            out["summary"] = meshioplusplus::diagnose_summary(r);
            out["verdict"] = static_cast<int>(r.mVerdict);
            out["failed"] = meshioplusplus::diagnose_failures(r, fail_on);
            return out;
        },
        py::arg("mesh"), py::arg("tolerance") = 1e-9, py::arg("relative") = true,
        py::arg("check_intersections") = true, py::arg("quality") = true,
        py::arg("needle_ratio") = 0.01, py::arg("cap_angle") = 177.0, py::arg("max_listed") = 100,
        py::arg("fail_on") = std::vector<std::string>{});

    // Cut a surface apart where it is not manifold. See operations/split_non_manifold.hpp.
    m.def(
        "split_non_manifold",
        [](py::object pymesh, bool vertices, bool edges, bool record_parent_ids) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::SplitNonManifoldOptions options;
            options.mVertices = vertices;
            options.mEdges = edges;
            options.mRecordParentIds = record_parent_ids;
            meshioplusplus::RepairStepResult r =
                core_nogil([&] { return meshioplusplus::split_non_manifold(cpp, options); });
            return core_repair_step_dict(r);
        },
        py::arg("mesh"), py::arg("vertices"), py::arg("edges"), py::arg("record_parent_ids"));

    // Close the holes of a surface with patches. See operations/fill_holes.hpp.
    m.def(
        "fill_holes",
        [](py::object pymesh, std::int64_t max_hole_edges, double max_hole_size, bool relative,
           const std::string& fill_style, bool refine, double density,
           const std::vector<std::string>& keep_boundaries, double fill_value,
           const std::string& region_for_new_cells, bool record_parent_ids) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::FillHolesOptions options;
            options.mMaxHoleEdges = max_hole_edges;
            options.mMaxHoleSize = max_hole_size;
            options.mRelative = relative;
            options.mFillStyle = meshioplusplus::repair_fill_style_from_name(fill_style);
            options.mRefine = refine;
            options.mDensity = density;
            options.mKeepBoundaries = keep_boundaries;
            options.mFillValue = fill_value;
            options.mRegionForNewCells = region_for_new_cells;
            options.mRecordParentIds = record_parent_ids;
            meshioplusplus::RepairStepResult r =
                core_nogil([&] { return meshioplusplus::fill_holes(cpp, options); });
            return core_repair_step_dict(r);
        },
        py::arg("mesh"), py::arg("max_hole_edges"), py::arg("max_hole_size"), py::arg("relative"),
        py::arg("fill_style"), py::arg("refine"), py::arg("density"), py::arg("keep_boundaries"),
        py::arg("fill_value"), py::arg("region_for_new_cells"), py::arg("record_parent_ids"));

    // Turn the mirrored volume cells of a mesh right side out. See
    // operations/fix_cell_orientation.hpp.
    m.def(
        "fix_cell_orientation",
        [](py::object pymesh, const std::vector<std::string>& types) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::FixCellOrientationOptions options;
            options.mTypes = types;
            meshioplusplus::RepairStepResult r =
                core_nogil([&] { return meshioplusplus::fix_cell_orientation(cpp, options); });
            return core_repair_step_dict(r);
        },
        py::arg("mesh"), py::arg("types"));

    // Join the boundary edges of a surface that lie on each other. See operations/stitch.hpp.
    m.def(
        "stitch",
        [](py::object pymesh, double tolerance, bool relative, bool t_junctions,
           bool only_within_component, bool record_parent_ids) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::StitchOptions options;
            options.mTolerance = tolerance;
            options.mRelative = relative;
            options.mTJunctions = t_junctions;
            options.mOnlyWithinComponent = only_within_component;
            options.mRecordParentIds = record_parent_ids;
            meshioplusplus::RepairStepResult r =
                core_nogil([&] { return meshioplusplus::stitch(cpp, options); });
            return core_repair_step_dict(r);
        },
        py::arg("mesh"), py::arg("tolerance"), py::arg("relative"), py::arg("t_junctions"),
        py::arg("only_within_component"), py::arg("record_parent_ids"));

    // Remove the needles and caps of a triangle surface. See
    // operations/remove_degenerate_faces.hpp.
    m.def(
        "remove_degenerate_faces",
        [](py::object pymesh, double needle_ratio, double cap_angle, int max_iterations,
           bool preserve_boundary, bool preserve_features, double feature_angle,
           bool record_parent_ids) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::RemoveDegenerateFacesOptions options;
            options.mNeedleRatio = needle_ratio;
            options.mCapAngle = cap_angle;
            options.mMaxIterations = max_iterations;
            options.mPreserveBoundary = preserve_boundary;
            options.mPreserveFeatures = preserve_features;
            options.mFeatureAngle = feature_angle;
            options.mRecordParentIds = record_parent_ids;
            meshioplusplus::RepairStepResult r =
                core_nogil([&] { return meshioplusplus::remove_degenerate_faces(cpp, options); });
            return core_repair_step_dict(r);
        },
        py::arg("mesh"), py::arg("needle_ratio"), py::arg("cap_angle"), py::arg("max_iterations"),
        py::arg("preserve_boundary"), py::arg("preserve_features"), py::arg("feature_angle"),
        py::arg("record_parent_ids"));

    // Cut the self-intersections out of a surface and close the gaps. See
    // operations/resolve_self_intersections.hpp.
    m.def(
        "resolve_self_intersections",
        [](py::object pymesh, int ring, int max_iterations, std::int64_t max_hole_edges,
           double fill_value, const std::string& region_for_new_cells, bool record_parent_ids) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::ResolveSelfIntersectionsOptions options;
            options.mRing = ring;
            options.mMaxIterations = max_iterations;
            options.mMaxHoleEdges = max_hole_edges;
            options.mFillValue = fill_value;
            options.mRegionForNewCells = region_for_new_cells;
            options.mRecordParentIds = record_parent_ids;
            meshioplusplus::RepairStepResult r = core_nogil(
                [&] { return meshioplusplus::resolve_self_intersections(cpp, options); });
            return core_repair_step_dict(r);
        },
        py::arg("mesh"), py::arg("ring"), py::arg("max_iterations"), py::arg("max_hole_edges"),
        py::arg("fill_value"), py::arg("region_for_new_cells"), py::arg("record_parent_ids"));

    // A new closed manifold surface round what a surface encloses. See operations/wrap.hpp.
    m.def(
        "wrap",
        [](py::object pymesh, double cell_size, double offset, bool relative, double isovalue,
           bool project, std::int64_t max_cells, bool sharp_edges, double feature_angle,
           double close_gaps, bool transfer_data, bool local, int rings, double max_hole_size,
           const std::vector<std::string>& keep_boundaries) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::WrapOptions options;
            options.mCellSize = cell_size;
            options.mOffset = offset;
            options.mRelative = relative;
            options.mIsovalue = isovalue;
            options.mProject = project;
            options.mMaxCells = max_cells;
            options.mSharpEdges = sharp_edges;
            options.mFeatureAngle = feature_angle;
            options.mCloseGaps = close_gaps;
            options.mTransferData = transfer_data;
            options.mLocal = local;
            options.mRings = rings;
            options.mMaxHoleSize = max_hole_size;
            options.mKeepBoundaries = keep_boundaries;
            meshioplusplus::WrapResult r =
                core_nogil([&] { return meshioplusplus::wrap(cpp, options); });
            return core_repair_step_dict(r);
        },
        py::arg("mesh"), py::arg("cell_size"), py::arg("offset"), py::arg("relative"),
        py::arg("isovalue"), py::arg("project"), py::arg("max_cells"), py::arg("sharp_edges"),
        py::arg("feature_angle"), py::arg("close_gaps"), py::arg("transfer_data"), py::arg("local"),
        py::arg("rings"), py::arg("max_hole_size"), py::arg("keep_boundaries"));

    // Repair a surface in rounds of steps, with a diagnosis before and after. See
    // operations/repair_ladder.hpp.
    m.def(
        "repair_ladder",
        [](py::object pymesh, const std::vector<std::string>& steps, int max_rounds,
           double weld_tolerance, bool relative, bool check_intersections,
           bool resolve_self_intersections, bool remove_islands, double stitch_tolerance,
           std::int64_t max_hole_edges, double max_hole_size, const std::string& fill_style,
           const std::vector<std::string>& keep_boundaries, double needle_ratio, double cap_angle,
           double feature_angle, int ring, double min_island_diagonal, double fill_value,
           const std::string& region_for_new_cells, bool record_parent_ids,
           const std::string& fallback, double fallback_cell_size, bool fallback_sharp_edges) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::RepairLadderOptions options;
            options.mSteps = steps;
            options.mMaxRounds = max_rounds;
            options.mWeldTolerance = weld_tolerance;
            options.mRelative = relative;
            options.mCheckIntersections = check_intersections;
            options.mResolveSelfIntersections = resolve_self_intersections;
            options.mRemoveIslands = remove_islands;
            options.mStitch.mTolerance = stitch_tolerance;
            options.mFillHoles.mMaxHoleEdges = max_hole_edges;
            options.mFillHoles.mMaxHoleSize = max_hole_size;
            options.mFillHoles.mFillStyle = meshioplusplus::repair_fill_style_from_name(fill_style);
            options.mFillHoles.mKeepBoundaries = keep_boundaries;
            options.mDegenerate.mNeedleRatio = needle_ratio;
            options.mDegenerate.mCapAngle = cap_angle;
            options.mDegenerate.mFeatureAngle = feature_angle;
            options.mIntersections.mRing = ring;
            options.mIslands.mMinDiagonal = min_island_diagonal;
            options.mFillHoles.mFillValue = fill_value;
            options.mFillHoles.mRegionForNewCells = region_for_new_cells;
            options.mRecordParentIds = record_parent_ids;
            options.mFallback = meshioplusplus::repair_fallback_from_name(fallback);
            options.mWrap.mCellSize = fallback_cell_size;
            options.mWrap.mSharpEdges = fallback_sharp_edges;
            meshioplusplus::RepairLadderResult r =
                core_nogil([&] { return meshioplusplus::repair_ladder(cpp, options); });
            py::dict out;
            out["json"] = meshioplusplus::repair_ladder_report_json(r);
            out["summary"] = meshioplusplus::repair_ladder_summary(r);
            out["defects_remain"] = !r.mFullyRepaired;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            return out;
        },
        py::arg("mesh"), py::arg("steps"), py::arg("max_rounds"), py::arg("weld_tolerance"),
        py::arg("relative"), py::arg("check_intersections"), py::arg("resolve_self_intersections"),
        py::arg("remove_islands"), py::arg("stitch_tolerance"), py::arg("max_hole_edges"),
        py::arg("max_hole_size"), py::arg("fill_style"), py::arg("keep_boundaries"),
        py::arg("needle_ratio"), py::arg("cap_angle"), py::arg("feature_angle"), py::arg("ring"),
        py::arg("min_island_diagonal"), py::arg("fill_value"), py::arg("region_for_new_cells"),
        py::arg("record_parent_ids"), py::arg("fallback"), py::arg("fallback_cell_size"),
        py::arg("fallback_sharp_edges"));

    // Isoparametric tessellation of curved cells. See operations/tessellate.hpp.
    m.def(
        "tessellate",
        [](py::object pymesh, std::int64_t levels, bool curved, bool fields, bool record_stencil) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::TessellateOptions options;
            options.mLevels = levels;
            options.mCurved = curved;
            options.mFields = fields;
            options.mRecordStencil = record_stencil;
            meshioplusplus::TessellateResult r =
                core_nogil([&] { return meshioplusplus::tessellate(cpp, options); });
            const std::size_t np = static_cast<std::size_t>(r.mNumPoints);
            const std::size_t width = meshioplusplus::kTessellateStencilWidth;
            py::array_t<std::int64_t> stencil({np, width});
            py::array_t<double> weights({np, width});
            if (np) {
                std::memcpy(stencil.mutable_data(), r.mStencil.data(),
                            r.mStencil.size() * sizeof(std::int64_t));
                std::memcpy(weights.mutable_data(), r.mWeights.data(),
                            r.mWeights.size() * sizeof(double));
            }
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["stencil"] = stencil;
            out["weights"] = weights;
            out["num_source_points"] = r.mNumSourcePoints;
            out["num_source_cells"] = r.mNumSourceCells;
            out["num_curved_source_cells"] = r.mNumCurvedSourceCells;
            out["num_pass_through_source_cells"] = r.mNumPassThroughSourceCells;
            out["num_points"] = r.mNumPoints;
            out["num_cells"] = r.mNumCells;
            out["num_boundary_facets"] = r.mNumBoundaryFacets;
            out["num_interior_facets"] = r.mNumInteriorFacets;
            out["num_facets_with_bad_count"] = r.mNumFacetsWithBadCount;
            return out;
        },
        py::arg("mesh"), py::arg("levels") = 2, py::arg("curved") = true, py::arg("fields") = true,
        py::arg("record_stencil") = false);

    // Smooth patches by region growing. See operations/segment.hpp.
    m.def(
        "segment",
        [](py::object pymesh, double feature_angle, double normal_tolerance,
           double curvature_tolerance, std::int64_t min_patch_cells, const std::string& region,
           const std::string& prefix, const std::string& method, double tolerance) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::SegmentOptions options;
            options.mFeatureAngleDeg = feature_angle;
            options.mNormalToleranceDeg = normal_tolerance;
            options.mCurvatureTolerance = curvature_tolerance;
            options.mMinPatchCells = min_patch_cells;
            options.mRegion = region;
            options.mPrefix = prefix;
            if (method == "angle")
                options.mMethod = meshioplusplus::SegmentMethod::Angle;
            else if (method == "primitive")
                options.mMethod = meshioplusplus::SegmentMethod::Primitive;
            else
                throw py::value_error(
                    "meshio++: segment: the method must be 'angle' or 'primitive'");
            options.mTolerance = tolerance;
            meshioplusplus::SegmentResult r =
                core_nogil([&] { return meshioplusplus::segment(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_patches"] = r.mNumPatches;
            out["num_merged"] = r.mNumMerged;
            out["num_feature_edges"] = r.mNumFeatureEdges;
            out["num_boundary_edges"] = r.mNumBoundaryEdges;
            out["num_non_manifold_edges"] = r.mNumNonManifoldEdges;
            return out;
        },
        py::arg("mesh"), py::arg("feature_angle") = 30.0, py::arg("normal_tolerance") = 0.0,
        py::arg("curvature_tolerance") = 0.0, py::arg("min_patch_cells") = 1,
        py::arg("region") = "", py::arg("prefix") = "patch", py::arg("method") = "angle",
        py::arg("tolerance") = 1e-3);

    // A named region chosen by geometry, data, quality, component or growth.
    // See operations/select.hpp. Each optional criterion arrives as None or a
    // tuple: box (lo, hi), plane (point, normal), sphere (center, radius),
    // where/quality (name, op, value), seed (x, y, z).
    m.def(
        "select_region",
        [](py::object pymesh, const std::string& name, const std::string& kind, std::int64_t tag,
           const std::string& mode, bool boundary_only, py::object box, py::object plane,
           py::object sphere, py::object where, py::object quality, std::int64_t component,
           py::object seed, double feature_angle, double normal_tolerance) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            const auto vec3 = [](py::handle h, const char* what) {
                const auto v = h.cast<std::vector<double>>();
                if (v.size() != 3)
                    throw py::value_error(std::string("meshio++: select: ") + what +
                                          " must have three components");
                return std::array<double, 3>{v[0], v[1], v[2]};
            };
            meshioplusplus::SelectOptions o;
            o.mName = name;
            o.mKind = meshioplusplus::region_kind_from_name(kind);
            o.mTag = tag;
            o.mMode = meshioplusplus::select_mode_from_name(mode);
            o.mBoundaryOnly = boundary_only;
            if (!box.is_none()) {
                const auto t = box.cast<py::sequence>();
                o.mBox = true;
                o.mBoxLo = vec3(t[0], "the box's lower corner");
                o.mBoxHi = vec3(t[1], "the box's upper corner");
            }
            if (!plane.is_none()) {
                const auto t = plane.cast<py::sequence>();
                o.mPlane = true;
                o.mPlanePoint = vec3(t[0], "the plane's point");
                o.mPlaneNormal = vec3(t[1], "the plane's normal");
            }
            if (!sphere.is_none()) {
                const auto t = sphere.cast<py::sequence>();
                o.mSphere = true;
                o.mSphereCenter = vec3(t[0], "the sphere's centre");
                o.mSphereRadius = t[1].cast<double>();
            }
            if (!where.is_none()) {
                const auto t = where.cast<py::sequence>();
                o.mWhereArray = t[0].cast<std::string>();
                o.mWhereOp = meshioplusplus::refine_compare_from_name(t[1].cast<std::string>());
                o.mWhereValue = t[2].cast<double>();
            }
            if (!quality.is_none()) {
                const auto t = quality.cast<py::sequence>();
                o.mQualityMetric = t[0].cast<std::string>();
                o.mQualityOp = meshioplusplus::refine_compare_from_name(t[1].cast<std::string>());
                o.mQualityValue = t[2].cast<double>();
            }
            o.mComponent = component;
            if (!seed.is_none()) {
                o.mSeed = true;
                o.mSeedPoint = vec3(seed, "the seed");
            }
            o.mFeatureAngleDeg = feature_angle;
            o.mNormalToleranceDeg = normal_tolerance;
            meshioplusplus::SelectResult r =
                core_nogil([&] { return meshioplusplus::select_region(cpp, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_candidates"] = r.mNumCandidates;
            out["num_selected"] = r.mNumSelected;
            out["num_grown"] = r.mNumGrown;
            out["num_components"] = r.mNumComponents;
            return out;
        },
        py::arg("mesh"), py::arg("name"), py::arg("kind") = "cell", py::arg("tag") = -1,
        py::arg("mode") = "all", py::arg("boundary_only") = true, py::arg("box") = py::none(),
        py::arg("plane") = py::none(), py::arg("sphere") = py::none(),
        py::arg("where") = py::none(), py::arg("quality") = py::none(), py::arg("component") = -1,
        py::arg("seed") = py::none(), py::arg("feature_angle") = 30.0,
        py::arg("normal_tolerance") = 0.0);

    // Plane/sphere/cylinder/cone/torus fits per patch. See operations/fit_primitives.hpp.
    m.def(
        "fit_primitives",
        [](py::object pymesh, const std::string& patch_data, double tolerance, bool relative,
           double min_inlier_fraction, std::uint32_t types, std::int64_t max_iterations,
           const std::string& region, const std::vector<std::array<double, 3>>& seeds,
           double feature_angle, double rim_angle, const std::string& output_region,
           const std::string& used_points, const std::string& criterion) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::FitPrimitivesOptions options;
            options.mCriterion = meshioplusplus::fit_criterion_from_name(criterion);
            options.mPatchData = patch_data;
            options.mTolerance = tolerance;
            options.mRelative = relative;
            options.mMinInlierFraction = min_inlier_fraction;
            options.mTypes = types;
            options.mMaxIterations = max_iterations;
            options.mRegion = region;
            options.mSeeds = seeds;
            options.mFeatureAngleDeg = feature_angle;
            options.mRimAngleDeg = rim_angle;
            options.mOutputRegion = output_region;
            using meshioplusplus::FitUsedPoints;
            if (used_points == "auto")
                options.mUsedPoints = FitUsedPoints::Auto;
            else if (used_points == "all")
                options.mUsedPoints = FitUsedPoints::All;
            else if (used_points == "3sigma")
                options.mUsedPoints = FitUsedPoints::Sigma3;
            else if (used_points == "2sigma")
                options.mUsedPoints = FitUsedPoints::Sigma2;
            else if (used_points == "1sigma")
                options.mUsedPoints = FitUsedPoints::Sigma1;
            else
                throw std::invalid_argument(
                    "meshio++: fit_primitives: used_points must be auto, all, 3sigma, 2sigma or "
                    "1sigma, got '" +
                    used_points + "'");
            meshioplusplus::FitPrimitivesResult r =
                core_nogil([&] { return meshioplusplus::fit_primitives(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_patches"] = r.mNumPatches;
            out["num_plane"] = r.mNumPlane;
            out["num_sphere"] = r.mNumSphere;
            out["num_cylinder"] = r.mNumCylinder;
            out["num_cone"] = r.mNumCone;
            out["num_torus"] = r.mNumTorus;
            out["num_unfitted"] = r.mNumUnfitted;
            out["num_feature_cells"] = r.mNumFeatureCells;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("patch_data") = "segment:patch", py::arg("tolerance") = 1e-3,
        py::arg("relative") = true, py::arg("min_inlier_fraction") = 0.9,
        py::arg("types") = meshioplusplus::kFitAllTypes, py::arg("max_iterations") = 50,
        py::arg("region") = std::string(), py::arg("seeds") = std::vector<std::array<double, 3>>(),
        py::arg("feature_angle") = 30.0, py::arg("rim_angle") = 15.0,
        py::arg("output_region") = "fit:feature", py::arg("used_points") = "auto",
        py::arg("criterion") = "least_squares");

    // Variational shape approximation of a segmentation. See
    // operations/refine_patches.hpp.
    m.def(
        "refine_patches",
        [](py::object pymesh, double tolerance, bool relative, double normal_weight, double epsilon,
           double feature_angle, std::int64_t max_iterations, std::int64_t min_patch_cells,
           std::uint64_t ransac_seed, std::uint32_t types, bool allow_split, bool allow_merge,
           const std::string& prefix) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::RefinePatchesOptions options;
            options.mTolerance = tolerance;
            options.mRelative = relative;
            options.mNormalWeight = normal_weight;
            options.mEpsilon = epsilon;
            options.mFeatureAngleDeg = feature_angle;
            options.mMaxIterations = max_iterations;
            options.mMinPatchCells = min_patch_cells;
            options.mRansacSeed = ransac_seed;
            options.mTypes = types;
            options.mAllowSplit = allow_split;
            options.mAllowMerge = allow_merge;
            options.mPrefix = prefix;
            meshioplusplus::RefinePatchesResult r =
                core_nogil([&] { return meshioplusplus::refine_patches(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_patches"] = r.mNumPatches;
            out["num_iterations"] = r.mNumIterations;
            out["num_splits"] = r.mNumSplits;
            out["num_merges"] = r.mNumMerges;
            out["num_absorbed"] = r.mNumAbsorbed;
            out["num_primitive"] = r.mNumPrimitive;
            out["num_freeform"] = r.mNumFreeform;
            out["num_facets"] = r.mNumFacets;
            out["tolerance"] = r.mTolerance;
            out["explained_area_fraction"] = r.mExplainedAreaFraction;
            out["initial_explained_area_fraction"] = r.mInitialExplainedAreaFraction;
            out["hausdorff_max"] = r.mHausdorffMax;
            out["hausdorff_rms"] = r.mHausdorffRms;
            out["initial_energy"] = r.mInitialEnergy;
            out["energy"] = r.mEnergy;
            switch (r.mStop) {
                case meshioplusplus::RefineStop::Unchanged:
                    out["stop"] = "unchanged";
                    break;
                case meshioplusplus::RefineStop::SmallGain:
                    out["stop"] = "small_gain";
                    break;
                case meshioplusplus::RefineStop::IterationCap:
                    out["stop"] = "iteration_cap";
                    break;
                case meshioplusplus::RefineStop::EnergyRose:
                    out["stop"] = "energy_rose";
                    break;
            }
            return out;
        },
        py::arg("mesh"), py::arg("tolerance") = 1e-3, py::arg("relative") = true,
        py::arg("normal_weight") = 1.0, py::arg("epsilon") = 1e-3, py::arg("feature_angle") = 30.0,
        py::arg("max_iterations") = 10, py::arg("min_patch_cells") = 3,
        py::arg("ransac_seed") = meshioplusplus::kRefineDefaultSeed,
        py::arg("types") = meshioplusplus::kFitAllTypes, py::arg("allow_split") = true,
        py::arg("allow_merge") = true, py::arg("prefix") = "patch");

    // Analytic CAD faces sewn into a solid (OpenCASCADE). See operations/fit_cad.hpp.
    m.def(
        "fit_cad",
        [](py::object pymesh, const std::string& path, double tolerance, bool exact_edges,
           std::uint32_t types, double mesh_deflection, std::int64_t max_demotion_rounds,
           bool freeform, std::int32_t freeform_degree, std::int64_t freeform_max_control,
           bool freeform_split, bool fillets, bool threads, bool merge_faces,
           const std::string& backend, bool refine_segmentation, double refine_tolerance,
           bool relative_tolerance, double normal_weight, double refine_epsilon,
           std::int64_t max_refine_iterations, bool allow_split, bool allow_merge,
           std::uint64_t ransac_seed, bool freeform_general, double freeform_tolerance,
           double freeform_smoothing, std::int64_t max_freeform_poles,
           std::int64_t max_freeform_iterations, std::int64_t max_freeform_splits,
           double sew_tolerance, bool extend_surfaces, bool snap_junctions, bool face_deviation,
           const std::string& freeform_mode, const std::string& freeform_parameterization,
           const std::string& extraordinary_vertex, const std::string& local_refine,
           double freeform_g1_tolerance_deg, std::int64_t freeform_max_control_points,
           double layout_target_patch_size, std::int64_t layout_max_valence_deviation,
           std::int64_t resegment_rounds, bool layout_snap_to_features,
           bool validate_by_surface_sampling, bool constrain_primitives, bool validation_report,
           bool validation_acceptance, const std::string& freeform_fit_schedule,
           const std::string& freeform_objective, bool kinematic_surfaces,
           const std::string& freeform_g1_solve) {
            // A keyword option's position in its list, or a ValueError naming it.
            const auto keyword = [](const std::string& rValue, const char* pName,
                                    std::initializer_list<const char*> Words) {
                std::int32_t i = 0;
                for (const char* w : Words) {
                    if (rValue == w)
                        return i;
                    ++i;
                }
                throw py::value_error(std::string("meshio++: fit_cad: unknown ") + pName + " '" +
                                      rValue + "'");
            };
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::FitCadOptions options;
            options.mTolerance = tolerance;
            options.mExactEdges = exact_edges;
            options.mTypes = types;
            options.mMeshDeflection = mesh_deflection;
            options.mMaxDemotionRounds = max_demotion_rounds;
            options.mFreeform = freeform;
            options.mFreeformDegree = freeform_degree;
            options.mFreeformMaxControl = freeform_max_control;
            options.mFreeformSplit = freeform_split;
            options.mFillets = fillets;
            options.mThreads = threads;
            options.mMergeFaces = merge_faces;
            if (backend == "auto")
                options.mBackend = meshioplusplus::FitCadBackend::Auto;
            else if (backend == "occt")
                options.mBackend = meshioplusplus::FitCadBackend::Occt;
            else if (backend == "native")
                options.mBackend = meshioplusplus::FitCadBackend::Native;
            else
                throw py::value_error(
                    "meshio++: fit_cad: backend must be 'auto', 'occt' or 'native'");
            options.mRefineSegmentation = refine_segmentation;
            options.mRefine.mTolerance = refine_tolerance;
            options.mRefine.mRelative = relative_tolerance;
            options.mRefine.mNormalWeight = normal_weight;
            options.mRefine.mEpsilon = refine_epsilon;
            options.mRefine.mMaxIterations = max_refine_iterations;
            options.mRefine.mAllowSplit = allow_split;
            options.mRefine.mAllowMerge = allow_merge;
            options.mRefine.mRansacSeed = ransac_seed;
            options.mFreeformGeneral = freeform_general;
            options.mFreeformTolerance = freeform_tolerance;
            options.mFreeformSmoothing = freeform_smoothing;
            options.mMaxFreeformPoles = max_freeform_poles;
            options.mMaxFreeformIterations = max_freeform_iterations;
            options.mMaxFreeformSplits = max_freeform_splits;
            options.mSewTolerance = sew_tolerance;
            options.mExtendSurfaces = extend_surfaces;
            options.mSnapJunctions = snap_junctions;
            options.mFaceDeviation = face_deviation;
            options.mFreeformMode = static_cast<meshioplusplus::FitCadFreeformMode>(
                keyword(freeform_mode, "freeform_mode", {"legacy", "adaptive", "network", "auto"}));
            options.mFreeformParameterization = static_cast<meshioplusplus::FitCadParameterization>(
                keyword(freeform_parameterization, "freeform_parameterization",
                        {"auto", "projection", "lscm", "harmonic"}));
            options.mExtraordinaryVertex = static_cast<meshioplusplus::FitCadExtraordinaryVertex>(
                keyword(extraordinary_vertex, "extraordinary_vertex", {"g0", "g1", "g1x", "g1xx"}));
            options.mLocalRefine = static_cast<meshioplusplus::FitCadLocalRefine>(
                keyword(local_refine, "local_refine", {"knots", "thb"}));
            options.mFreeformG1ToleranceDeg = freeform_g1_tolerance_deg;
            options.mFreeformMaxControlPoints = freeform_max_control_points;
            options.mLayoutTargetPatchSize = layout_target_patch_size;
            options.mLayoutMaxValenceDeviation = layout_max_valence_deviation;
            options.mResegmentRounds = resegment_rounds;
            options.mLayoutSnapToFeatures = layout_snap_to_features;
            options.mValidateBySurfaceSampling = validate_by_surface_sampling;
            options.mConstrainPrimitives = constrain_primitives;
            options.mValidationReport = validation_report;
            options.mKinematicSurfaces = kinematic_surfaces;
            options.mValidationAcceptance = validation_acceptance;
            options.mFreeformFitSchedule =
                static_cast<meshioplusplus::FitCadFreeformFitSchedule>(keyword(
                    freeform_fit_schedule, "freeform_fit_schedule", {"legacy", "continuation"}));
            options.mFreeformObjective =
                static_cast<meshioplusplus::FitCadFreeformObjective>(keyword(
                    freeform_objective, "freeform_objective", {"default", "pdm", "tdm", "sdm"}));
            options.mFreeformG1Solve = static_cast<meshioplusplus::FitCadNetworkG1Solve>(
                keyword(freeform_g1_solve, "freeform_g1_solve", {"sweeps", "coupled"}));
            meshioplusplus::FitCadResult r =
                core_nogil([&] { return meshioplusplus::fit_cad(cpp, path, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["valid"] = r.mValid;
            out["tolerance"] = r.mTolerance;
            out["volume"] = r.mVolume;
            out["skin_volume"] = r.mSkinVolume;
            out["volume_ratio"] = r.mVolumeRatio;
            out["max_deviation"] = r.mMaxDeviation;
            out["num_faces"] = r.mCounts.mNumFaces;
            out["num_plane"] = r.mCounts.mNumPlane;
            out["num_sphere"] = r.mCounts.mNumSphere;
            out["num_cylinder"] = r.mCounts.mNumCylinder;
            out["num_cone"] = r.mCounts.mNumCone;
            out["num_torus"] = r.mCounts.mNumTorus;
            out["num_faceted_faces"] = r.mCounts.mNumFacetedFaces;
            out["num_patches"] = r.mCounts.mNumPatches;
            out["num_demoted"] = r.mCounts.mNumDemoted;
            out["num_exact_edges"] = r.mNumExactEdges;
            out["num_approx_edges"] = r.mNumApproxEdges;
            out["num_solids"] = r.mNumSolids;
            out["num_bspline"] = r.mNumBspline;
            out["num_split_patches"] = r.mNumSplitPatches;
            out["num_fillet"] = r.mNumFillet;
            out["num_helical"] = r.mNumHelical;
            out["num_variable_fillet"] = r.mNumVariableFillet;
            out["num_blend"] = r.mNumBlend;
            out["num_rounded_thread"] = r.mNumRoundedThread;
            out["num_vertex_blend"] = r.mNumVertexBlend;
            out["num_chamfer"] = r.mNumChamfer;
            out["num_conic_blend"] = r.mNumConicBlend;
            out["num_tapered_thread"] = r.mNumTaperedThread;
            out["num_variable_pitch_thread"] = r.mNumVariablePitchThread;
            out["brep"] = core_brep_to_py(std::move(r.mBrep));
            out["backend"] =
                r.mBackend == meshioplusplus::FitCadBackend::Native ? "native" : "occt";
            out["refined"] = r.mRefined;
            out["refinement_kept"] = r.mRefinementKept;
            out["refine_iterations"] = r.mRefineIterations;
            out["num_refine_splits"] = r.mNumRefineSplits;
            out["num_refine_merges"] = r.mNumRefineMerges;
            out["initial_explained_area_fraction"] = r.mInitialExplainedAreaFraction;
            out["explained_area_fraction"] = r.mExplainedAreaFraction;
            out["num_freeform_general"] = r.mNumFreeformGeneral;
            out["num_freeform_refinements"] = r.mNumFreeformRefinements;
            out["avg_freeform_poles"] = r.mAvgFreeformPoles;
            out["num_extended_edges"] = r.mNumExtendedEdges;
            out["num_snapped_junctions"] = r.mNumSnappedJunctions;
            out["hausdorff_max"] = r.mHausdorffMax;
            out["hausdorff_rms"] = r.mHausdorffRms;
            out["closed"] = r.mClosed;
            // The freeform-mode report (v17.12.0).
            static const char* const kModes[] = {"legacy", "adaptive", "network", "auto"};
            static const char* const kParams[] = {"none", "plane",      "cylinder",
                                                  "lscm", "mean_value", "square"};
            static const char* const kReasons[] = {"none",
                                                   "param_not_injective",
                                                   "hausdorff_exceeded",
                                                   "trim_failed",
                                                   "sew_failed",
                                                   "brep_check_failed",
                                                   "too_small",
                                                   "non_disc",
                                                   "kernel_mesh_coarse",
                                                   "budget_exceeded",
                                                   "other"};
            out["brep_checked"] = r.mBrepChecked;
            out["freeform_mode"] = kModes[static_cast<int>(r.mFreeformMode) & 3];
            out["facet_area_fraction"] = r.mFacetAreaFraction;
            out["num_freeform_adaptive"] = r.mNumFreeformAdaptive;
            out["num_network_patches"] = r.mNumNetworkPatches;
            out["num_network_edges"] = r.mNumNetworkEdges;
            out["num_extraordinary_vertices"] = r.mNumExtraordinaryVertices;
            out["num_resegmented"] = r.mNumResegmented;
            out["num_escalations"] = r.mNumEscalations;
            out["max_g1_angle_deg"] = r.mMaxG1AngleDeg;
            out["max_g1_angle_away_deg"] = r.mMaxG1AngleAwayDeg;
            out["max_g1_angle_at_ev_deg"] = r.mMaxG1AngleAtEvDeg;
            out["num_coupled_regions"] = r.mNumCoupledRegions;
            out["max_freeform_distance"] = r.mMaxFreeformDistance;
            out["rms_freeform_distance"] = r.mRmsFreeformDistance;
            out["num_constrained_primitives"] = r.mNumConstrainedPrimitives;
            out["num_constraint_groups"] = r.mNumConstraintGroups;
            // The validation report (unreleased).
            out["validation_reported"] = r.mValidationReported;
            out["cad_to_mesh_max"] = r.mCadToMeshMax;
            out["cad_to_mesh_p95"] = r.mCadToMeshP95;
            out["cad_to_mesh_p99"] = r.mCadToMeshP99;
            out["mesh_to_cad_max"] = r.mMeshToCadMax;
            out["mesh_to_cad_p95"] = r.mMeshToCadP95;
            out["mesh_to_cad_p99"] = r.mMeshToCadP99;
            out["normal_deviation_max_deg"] = r.mNormalDeviationMaxDeg;
            out["normal_deviation_p95_deg"] = r.mNormalDeviationP95Deg;
            out["step_round_trip_checked"] = r.mStepRoundTripChecked;
            out["step_round_trip_valid"] = r.mStepRoundTripValid;
            out["step_round_trip_volume_ratio"] = r.mStepRoundTripVolumeRatio;
            out["total_freeform_control_points"] = r.mTotalFreeformControlPoints;
            // The kinematic surfaces (unreleased).
            out["num_extrusion"] = r.mNumExtrusion;
            out["num_revolution"] = r.mNumRevolution;
            out["num_kinematic_helical"] = r.mNumKinematicHelical;
            py::list faces;
            for (const meshioplusplus::FitCadFaceRecord& f : r.mFaces) {
                py::dict row;
                row["patch"] = f.mPatch;
                row["face"] = f.mFace;
                row["kind"] = f.mKind;
                row["param_method"] = kParams[static_cast<int>(f.mParamMethod)];
                row["num_ctrl"] = f.mNumControl;
                row["iterations"] = f.mIterations;
                row["refinements"] = f.mRefinements;
                row["max_dist"] = f.mMaxDist;
                row["rms_dist"] = f.mRmsDist;
                row["reverse_max_dist"] = f.mReverseMaxDist;
                row["max_g1_angle_deg"] = f.mMaxG1AngleDeg;
                row["escalation_steps"] = f.mEscalationSteps;
                row["demotion_reason"] = kReasons[static_cast<int>(f.mDemotionReason)];
                faces.append(std::move(row));
            }
            out["faces"] = std::move(faces);
            return out;
        },
        py::arg("mesh"), py::arg("path") = "", py::arg("tolerance") = 0.0,
        py::arg("exact_edges") = true, py::arg("types") = meshioplusplus::kFitAllTypes,
        py::arg("mesh_deflection") = 0.0, py::arg("max_demotion_rounds") = 8,
        py::arg("freeform") = true, py::arg("freeform_degree") = 3,
        py::arg("freeform_max_control") = 64, py::arg("freeform_split") = true,
        py::arg("fillets") = true, py::arg("threads") = true, py::arg("merge_faces") = true,
        py::arg("backend") = "auto", py::arg("refine_segmentation") = false,
        py::arg("refine_tolerance") = 1e-3, py::arg("relative_tolerance") = true,
        py::arg("normal_weight") = 1.0, py::arg("refine_epsilon") = 1e-3,
        py::arg("max_refine_iterations") = 10, py::arg("allow_split") = true,
        py::arg("allow_merge") = true, py::arg("ransac_seed") = meshioplusplus::kRefineDefaultSeed,
        py::arg("freeform_general") = false, py::arg("freeform_tolerance") = 0.0,
        py::arg("freeform_smoothing") = 1e-12, py::arg("max_freeform_poles") = 40,
        py::arg("max_freeform_iterations") = 30, py::arg("max_freeform_splits") = 2,
        py::arg("sew_tolerance") = 0.0, py::arg("extend_surfaces") = false,
        py::arg("snap_junctions") = false, py::arg("face_deviation") = false,
        py::arg("freeform_mode") = "legacy", py::arg("freeform_parameterization") = "auto",
        py::arg("extraordinary_vertex") = "g1x", py::arg("local_refine") = "knots",
        py::arg("freeform_g1_tolerance_deg") = 1.0, py::arg("freeform_max_control_points") = 400,
        py::arg("layout_target_patch_size") = 0.1, py::arg("layout_max_valence_deviation") = 2,
        py::arg("resegment_rounds") = 2, py::arg("layout_snap_to_features") = true,
        py::arg("validate_by_surface_sampling") = true, py::arg("constrain_primitives") = false,
        py::arg("validation_report") = false, py::arg("validation_acceptance") = false,
        py::arg("freeform_fit_schedule") = "legacy", py::arg("freeform_objective") = "default",
        py::arg("kinematic_surfaces") = false, py::arg("freeform_g1_solve") = "sweeps");

    // Conforming shared facets between named Cell regions. `regions` is an
    // optional list of strings or selector dictionaries. See
    // operations/interfaces.hpp.
    m.def(
        "region_adjacency",
        [](py::object pymesh, py::object pyregions) {
            std::vector<meshioplusplus::RegionSelector> selectors;
            if (!pyregions.is_none()) {
                for (py::handle h : pyregions.cast<py::iterable>()) {
                    meshioplusplus::RegionSelector selector;
                    if (py::isinstance<py::str>(h)) {
                        selector.mName = py::cast<std::string>(h);
                        selector.mKind =
                            static_cast<std::int32_t>(meshioplusplus::RegionKind::Cell);
                    } else {
                        py::dict d = py::reinterpret_borrow<py::dict>(h);
                        selector.mName = d["name"].cast<std::string>();
                        selector.mKind =
                            static_cast<std::int32_t>(meshioplusplus::RegionKind::Cell);
                        if (d.contains("kind") && !d["kind"].is_none())
                            selector.mKind =
                                static_cast<std::int32_t>(meshioplusplus::region_kind_from_name(
                                    d["kind"].cast<std::string>()));
                        if (d.contains("dim") && !d["dim"].is_none())
                            selector.mDim = d["dim"].cast<std::int64_t>();
                        if (d.contains("tag") && !d["tag"].is_none())
                            selector.mTag = d["tag"].cast<std::int64_t>();
                    }
                    selectors.push_back(std::move(selector));
                }
            }
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::region_adjacency(cpp, selectors); }));
        },
        py::arg("mesh"), py::arg("regions") = py::none());

    m.def(
        "find_interface",
        [](py::object py_a, py::object py_region_a, py::object py_region_b, py::object py_b,
           const std::string& mode, const std::string& master, double gap_tolerance,
           double angle_tolerance, double overlap_tolerance) {
            meshioplusplus_py::PyMeshRefs refs_a, refs_b;
            meshioplusplus::Mesh a = meshioplusplus_py::py_to_mesh(
                py_a, refs_a, /*lenient_field_data=*/false, /*allow_ragged=*/true);
            const bool same = py_b.is_none();
            meshioplusplus::Mesh b =
                same ? meshioplusplus::Mesh{}
                     : meshioplusplus_py::py_to_mesh(py_b, refs_b, /*lenient_field_data=*/false,
                                                     /*allow_ragged=*/true);
            if (same)
                b = a;
            meshioplusplus::FindInterfaceOptions options;
            if (mode == "conforming")
                options.mMode = meshioplusplus::InterfaceMode::Conforming;
            else if (mode == "proximity")
                options.mMode = meshioplusplus::InterfaceMode::Proximity;
            else
                throw py::value_error(
                    "meshio++: find_interface mode must be 'conforming' or 'proximity'");
            if (master == "a")
                options.mMaster = meshioplusplus::InterfaceMaster::A;
            else if (master == "b")
                options.mMaster = meshioplusplus::InterfaceMaster::B;
            else
                throw py::value_error("meshio++: find_interface master must be 'a' or 'b'");
            options.mGapTolerance = gap_tolerance;
            options.mAngleTolerance = angle_tolerance;
            options.mOverlapTolerance = overlap_tolerance;
            const auto selector_a =
                core_region_selector(py_region_a, meshioplusplus::RegionKind::Cell);
            const auto selector_b =
                core_region_selector(py_region_b, meshioplusplus::RegionKind::Cell);
            auto result = core_nogil([&] {
                return same ? meshioplusplus::find_interface(a, selector_a, selector_b, options)
                            : meshioplusplus::find_interface(a, selector_a, b, selector_b, options);
            });
            py::dict report;
            report["num_pairs"] = result.mReport.mNumPairs;
            report["area"] = result.mReport.mArea;
            report["max_gap"] = result.mReport.mMaxGap;
            report["unmatched_a"] = result.mReport.mUnmatchedA;
            report["unmatched_b"] = result.mReport.mUnmatchedB;
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(result.mMesh));
            out["side_a"] =
                meshioplusplus_py::numpy_from_ndarray(std::move(result.mSideA.mEntries));
            out["side_b"] =
                meshioplusplus_py::numpy_from_ndarray(std::move(result.mSideB.mEntries));
            out["report"] = std::move(report);
            return out;
        },
        py::arg("mesh"), py::arg("region_a"), py::arg("region_b"), py::arg("mesh_b") = py::none(),
        py::arg("mode") = "conforming", py::arg("master") = "a", py::arg("gap_tolerance") = 0.0,
        py::arg("angle_tolerance") = 30.0, py::arg("overlap_tolerance") = 0.0);

    m.def(
        "contact_pairs",
        [](py::object py_slave, py::object py_slave_region, py::object py_master,
           py::object py_master_region, double tolerance, bool require_complete) {
            meshioplusplus_py::PyMeshRefs slave_refs, master_refs;
            meshioplusplus::Mesh slave = meshioplusplus_py::py_to_mesh(
                py_slave, slave_refs, /*lenient_field_data=*/false, /*allow_ragged=*/true);
            const bool same = py_slave.is(py_master);
            meshioplusplus::Mesh master =
                same ? slave
                     : meshioplusplus_py::py_to_mesh(py_master, master_refs,
                                                     /*lenient_field_data=*/false,
                                                     /*allow_ragged=*/true);
            meshioplusplus::ContactPairsOptions options;
            options.mTolerance = tolerance;
            options.mRequireComplete = require_complete;
            auto result = core_nogil([&,
                                      slave_selector = core_region_selector(
                                          py_slave_region, meshioplusplus::RegionKind::Point),
                                      master_selector = core_region_selector(
                                          py_master_region, meshioplusplus::RegionKind::Cell)] {
                return meshioplusplus::contact_pairs(slave, slave_selector, master, master_selector,
                                                     options);
            });
            py::dict out;
            out["slave_point"] =
                meshioplusplus_py::numpy_from_ndarray(std::move(result.mSlavePoint));
            out["master_cell"] =
                meshioplusplus_py::numpy_from_ndarray(std::move(result.mMasterCell));
            out["master_facet"] =
                meshioplusplus_py::numpy_from_ndarray(std::move(result.mMasterFacet));
            out["master_subfacet"] =
                meshioplusplus_py::numpy_from_ndarray(std::move(result.mMasterSubfacet));
            out["local_coordinates"] =
                meshioplusplus_py::numpy_from_ndarray(std::move(result.mLocalCoordinates));
            out["closest_point"] =
                meshioplusplus_py::numpy_from_ndarray(std::move(result.mClosestPoint));
            out["gap"] = meshioplusplus_py::numpy_from_ndarray(std::move(result.mGap));
            out["normal"] = meshioplusplus_py::numpy_from_ndarray(std::move(result.mNormal));
            out["unmatched"] = meshioplusplus_py::numpy_from_ndarray(std::move(result.mUnmatched));
            return out;
        },
        py::arg("slave_mesh"), py::arg("slave_points"), py::arg("master_mesh"),
        py::arg("master_cells"), py::arg("tolerance") = 0.0, py::arg("require_complete") = false);

    m.def(
        "split_interface",
        [](py::object pymesh, py::object py_side, bool add_cohesive) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::SplitInterfaceOptions options;
            options.mAddCohesive = add_cohesive;
            auto result = core_nogil([&, side_selector = core_region_selector(
                                             py_side, meshioplusplus::RegionKind::Side)] {
                return meshioplusplus::split_interface(cpp, side_selector, options);
            });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(result.mMesh));
            out["num_duplicated_points"] = result.mNumDuplicatedPoints;
            out["num_cohesive_cells"] = result.mNumCohesiveCells;
            return out;
        },
        py::arg("mesh"), py::arg("side"), py::arg("add_cohesive") = false);

    // Pass/fail thresholds over compute_quality's per-cell metrics. `thresholds`
    // is a list of {metric, min?, max?, max_fraction?}. See
    // operations/quality_gate.hpp.
    m.def(
        "check_quality",
        [](py::object pymesh, py::list thresholds, std::int64_t max_inverted,
           std::int64_t max_degenerate) {
            meshioplusplus::QualityGateOptions options;
            const double nan = std::numeric_limits<double>::quiet_NaN();
            for (py::handle h : thresholds) {
                py::dict d = py::reinterpret_borrow<py::dict>(h);
                meshioplusplus::QualityThreshold t;
                t.mMetric = d["metric"].cast<std::string>();
                t.mMin = d.contains("min") && !d["min"].is_none() ? d["min"].cast<double>() : nan;
                t.mMax = d.contains("max") && !d["max"].is_none() ? d["max"].cast<double>() : nan;
                if (d.contains("max_fraction") && !d["max_fraction"].is_none())
                    t.mMaxFraction = d["max_fraction"].cast<double>();
                options.mThresholds.push_back(t);
            }
            options.mMaxInverted = max_inverted;
            options.mMaxDegenerate = max_degenerate;
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            const meshioplusplus::QualityGateResult r =
                core_nogil([&] { return meshioplusplus::check_quality(cpp, options); });
            py::list checks;
            for (const meshioplusplus::QualityCheck& c : r.mChecks) {
                py::dict d;
                d["name"] = c.mName;
                d["metric"] = c.mMetric;
                d["min"] = c.mMin;
                d["max"] = c.mMax;
                d["max_fraction"] = c.mMaxFraction;
                d["evaluated"] = c.mEvaluated;
                d["violations"] = c.mViolations;
                d["fraction"] = c.mFraction;
                d["worst"] = c.mWorst;
                d["worst_cell"] = c.mWorstCell;
                d["passed"] = c.mPassed;
                checks.append(d);
            }
            py::dict out;
            out["passed"] = r.mPassed;
            out["num_cells"] = r.mReport.mNumCells;
            out["num_inverted"] = r.mReport.mNumInverted;
            out["num_degenerate"] = r.mReport.mNumDegenerate;
            out["checks"] = checks;
            return out;
        },
        py::arg("mesh"), py::arg("thresholds"), py::arg("max_inverted") = 0,
        py::arg("max_degenerate") = 0);

    m.def(
        "parse_quality_thresholds",
        [](const std::string& spec) {
            py::list out;
            for (const meshioplusplus::QualityThreshold& t :
                 meshioplusplus::parse_quality_thresholds(spec)) {
                py::dict d;
                d["metric"] = t.mMetric;
                d["min"] = std::isnan(t.mMin) ? py::object(py::none()) : py::float_(t.mMin);
                d["max"] = std::isnan(t.mMax) ? py::object(py::none()) : py::float_(t.mMax);
                d["max_fraction"] = t.mMaxFraction;
                out.append(d);
            }
            return out;
        },
        py::arg("spec"));

    // The (sampled) Hausdorff distance between two surfaces. See
    // operations/hausdorff.hpp.
    m.def(
        "hausdorff_distance",
        [](py::object pya, py::object pyb, std::int64_t face_samples, const std::string& region_a,
           const std::string& region_b, double grid_cell_size) {
            auto a_in = core_mesh_in(pya, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& refs_a = a_in.mRefs;
            auto& a = a_in.mMesh;
            auto b_in = core_mesh_in(pyb, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& refs_b = b_in.mRefs;
            auto& b = b_in.mMesh;
            meshioplusplus::HausdorffOptions options;
            options.mFaceSamples = face_samples;
            options.mRegionA = region_a;
            options.mRegionB = region_b;
            options.mGridCellSize = grid_cell_size;
            meshioplusplus::HausdorffResult r;
            {
                py::gil_scoped_release release;
                r = meshioplusplus::hausdorff_distance(a, b, options);
            }
            py::dict out;
            out["distance"] = r.mDistance;
            out["a_to_b"] = r.mAtoB;
            out["b_to_a"] = r.mBtoA;
            out["mean_a_to_b"] = r.mMeanAtoB;
            out["rms_a_to_b"] = r.mRmsAtoB;
            out["mean_b_to_a"] = r.mMeanBtoA;
            out["rms_b_to_a"] = r.mRmsBtoA;
            out["num_samples_a"] = r.mNumSamplesA;
            out["num_samples_b"] = r.mNumSamplesB;
            out["worst_point_a"] =
                py::make_tuple(r.mWorstPointA[0], r.mWorstPointA[1], r.mWorstPointA[2]);
            out["worst_point_b"] =
                py::make_tuple(r.mWorstPointB[0], r.mWorstPointB[1], r.mWorstPointB[2]);
            return out;
        },
        py::arg("a"), py::arg("b"), py::arg("face_samples") = 0, py::arg("region_a") = "",
        py::arg("region_b") = "", py::arg("grid_cell_size") = 0.0);

    // Region set algebra and bookkeeping. `edits` is a list of dicts
    // {op, inputs: [{name, kind?, dim?, tag?}], output?, dim?, tag?,
    // keep_inputs?}. See operations/region_ops.hpp.
    m.def(
        "edit_regions",
        [](py::object pymesh, py::list edits) {
            auto selector = [](py::handle h) {
                meshioplusplus::RegionSelector s;
                if (py::isinstance<py::str>(h)) {
                    s.mName = h.cast<std::string>();
                    return s;
                }
                py::dict d = py::reinterpret_borrow<py::dict>(h);
                s.mName = d["name"].cast<std::string>();
                if (d.contains("kind") && !d["kind"].is_none())
                    s.mKind = static_cast<std::int32_t>(
                        meshioplusplus::region_kind_from_name(d["kind"].cast<std::string>()));
                if (d.contains("dim") && !d["dim"].is_none())
                    s.mDim = d["dim"].cast<std::int64_t>();
                if (d.contains("tag") && !d["tag"].is_none())
                    s.mTag = d["tag"].cast<std::int64_t>();
                return s;
            };
            std::vector<meshioplusplus::RegionEdit> list;
            for (py::handle h : edits) {
                py::dict d = py::reinterpret_borrow<py::dict>(h);
                meshioplusplus::RegionEdit e;
                e.mOp = meshioplusplus::region_op_from_name(d["op"].cast<std::string>());
                for (py::handle in : d["inputs"])
                    e.mInputs.push_back(selector(in));
                if (d.contains("output") && !d["output"].is_none())
                    e.mOutputName = d["output"].cast<std::string>();
                if (d.contains("dim") && !d["dim"].is_none())
                    e.mOutputDim = d["dim"].cast<std::int64_t>();
                if (d.contains("tag") && !d["tag"].is_none())
                    e.mOutputTag = d["tag"].cast<std::int64_t>();
                if (d.contains("keep_inputs"))
                    e.mKeepInputs = d["keep_inputs"].cast<bool>();
                list.push_back(std::move(e));
            }
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::edit_regions(cpp, list); }));
        },
        py::arg("mesh"), py::arg("edits"));

    // Periodic node pairs between two regions under an affine transform. See
    // operations/periodic.hpp.
    m.def(
        "match_periodic_nodes",
        [](py::object pymesh, py::dict slave, py::dict master, std::vector<double> matrix,
           double atol, bool require_complete) {
            auto selector = [](const py::dict& d) {
                meshioplusplus::RegionSelector s;
                s.mName = d["name"].cast<std::string>();
                if (d.contains("kind") && !d["kind"].is_none())
                    s.mKind = static_cast<std::int32_t>(
                        meshioplusplus::region_kind_from_name(d["kind"].cast<std::string>()));
                if (d.contains("dim") && !d["dim"].is_none())
                    s.mDim = d["dim"].cast<std::int64_t>();
                if (d.contains("tag") && !d["tag"].is_none())
                    s.mTag = d["tag"].cast<std::int64_t>();
                return s;
            };
            if (matrix.size() != 16)
                throw std::invalid_argument(
                    "meshio++: match_periodic_nodes: the transform must be 16 numbers (a "
                    "row-major 4x4 matrix)");
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::PeriodicOptions options;
            options.mTransform = meshioplusplus::transform_from_matrix(matrix.data());
            options.mAtol = atol;
            options.mRequireComplete = require_complete;
            const meshioplusplus::RegionSelector slave_selector = selector(slave);
            const meshioplusplus::RegionSelector master_selector = selector(master);
            meshioplusplus::PeriodicPairs r = core_nogil([&] {
                return meshioplusplus::match_periodic_nodes(cpp, slave_selector, master_selector,
                                                            options);
            });
            py::dict out;
            out["slave"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mSlave));
            out["master"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mMaster));
            out["unmatched"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mUnmatched));
            out["num_fixed"] = r.mNumFixed;
            out["max_residual"] = r.mMaxResidual;
            return out;
        },
        py::arg("mesh"), py::arg("slave"), py::arg("master"), py::arg("matrix"),
        py::arg("atol") = 1e-8, py::arg("require_complete") = true);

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
            const auto [o, d] = core_ray_arrays(origins, directions);
            meshioplusplus::CastRaysOptions options;
            options.mMaxDistance = max_distance;
            options.mRegion = region;
            options.mAllHits = all_hits;
            const meshioplusplus::CastRaysResult r =
                core_nogil([&] { return meshioplusplus::cast_rays(cpp, o, d, options); });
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
                const auto [o, d] = core_ray_arrays(origins, directions);
                meshioplusplus::CastRaysOptions options;
                options.mMaxDistance = max_distance;
                options.mAllHits = all_hits;
                const meshioplusplus::CastRaysResult r =
                    core_nogil([&] { return self.CastRays(o, d, options); });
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

    // The sequence layer's pure units, exposed so the Python twins in
    // `_sequence.py` are pinned against these rather than transcribed and
    // hoped for (the `pipeline_op_table` / `refine_mask_table` / `colormap_table`
    // precedent). A natural-numeric comparator and a glob matcher that disagree
    // across the boundary would order a transient dataset differently depending
    // on which engine ran it -- silently.
    m.def("sequence_natural_less", &meshioplusplus::sequence_natural_less, py::arg("a"),
          py::arg("b"));
    m.def("sequence_glob_match", &meshioplusplus::sequence_glob_match, py::arg("pattern"),
          py::arg("name"));
    m.def("sequence_expand_pattern", &meshioplusplus::sequence_expand_pattern, py::arg("pattern"),
          py::arg("index"), py::arg("count"));

    // The plan for a sequence: the ordered entries with their time values and
    // where each came from. Reads no heavy data.
    m.def(
        "sequence_entries",
        [](const std::vector<std::string>& paths, const std::string& pattern,
           const std::string& file_format, const std::vector<double>& times,
           const std::string& time_from, bool sort) {
            meshioplusplus::SequenceInput in;
            in.mPaths = paths;
            in.mPattern = pattern;
            in.mFormat = file_format;
            in.mTimes = times;
            in.mTimeFrom = meshioplusplus::sequence_time_from_name(time_from);
            in.mSortExplicit = sort;
            py::list out;
            for (const meshioplusplus::SequenceEntry& e : meshioplusplus::sequence_expand(in)) {
                py::dict d;
                d["path"] = e.mPath;
                d["step"] = e.mStep;
                d["time"] = e.mTime;
                d["time_source"] = meshioplusplus::sequence_time_source_name(e.mTimeSource);
                out.append(d);
            }
            return out;
        },
        py::arg("paths") = std::vector<std::string>{}, py::arg("pattern") = "",
        py::arg("file_format") = "", py::arg("times") = std::vector<double>{},
        py::arg("time_from") = "auto", py::arg("sort") = false);

    // Partition into nparts balanced pieces (SFC or KaHIP). Returns a list of
    // dicts {part_id, mesh, point_map, cell_maps}. See operations/partition.hpp.
    m.def(
        "partition",
        [](py::object pymesh, int nparts, const std::string& method, double imbalance,
           const std::string& mode, int seed, bool record_ids, int ghost_layers,
           const std::string& weights_key, bool connected_parts) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::PartitionOptions options;
            options.mNParts = nparts;
            options.mMethodName = method;
            options.mImbalance = imbalance;
            options.mMode = meshioplusplus::partition_mode_from_name(mode);
            options.mSeed = seed;
            options.mRecordIds = record_ids;
            options.mGhostLayers = ghost_layers;
            options.mWeightsKey = weights_key;
            options.mConnectedParts = connected_parts;
            meshioplusplus::PartitionResult r =
                core_nogil([&] { return meshioplusplus::partition(cpp, options); });
            py::list pieces;
            for (meshioplusplus::PartitionPiece& p : r.mPieces) {
                py::dict d;
                d["part_id"] = p.mPartId;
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
        py::arg("mesh"), py::arg("nparts"), py::arg("method") = "auto", py::arg("imbalance") = 0.03,
        py::arg("mode") = "eco", py::arg("seed") = 0, py::arg("record_ids") = false,
        py::arg("ghost_layers") = 0, py::arg("weights_key") = "",
        py::arg("connected_parts") = false);

    // The per-cell part assignment only (block-aligned Int64 arrays). See
    // operations/partition.hpp.
    m.def(
        "partition_labels",
        [](py::object pymesh, int nparts, const std::string& method, double imbalance,
           const std::string& mode, int seed, const std::string& weights_key,
           bool connected_parts) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::PartitionOptions options;
            options.mNParts = nparts;
            options.mMethodName = method;
            options.mImbalance = imbalance;
            options.mMode = meshioplusplus::partition_mode_from_name(mode);
            options.mSeed = seed;
            options.mWeightsKey = weights_key;
            options.mConnectedParts = connected_parts;
            std::vector<meshioplusplus::NDArray> labels =
                core_nogil([&] { return meshioplusplus::partition_labels(cpp, options); });
            py::list out;
            for (meshioplusplus::NDArray& a : labels)
                out.append(meshioplusplus_py::numpy_from_ndarray(std::move(a)));
            return out;
        },
        py::arg("mesh"), py::arg("nparts"), py::arg("method") = "auto", py::arg("imbalance") = 0.03,
        py::arg("mode") = "eco", py::arg("seed") = 0, py::arg("weights_key") = "",
        py::arg("connected_parts") = false);

    // Geometric statistics (read-only). Returns a dict of the StatsReport fields.
    // See operations/stats.hpp.
    m.def(
        "compute_stats",
        [](py::object pymesh) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::StatsReport r =
                core_nogil([&] { return meshioplusplus::compute_stats(cpp); });
            py::dict out;
            out["num_points"] = r.mNumPoints;
            out["num_cells"] = r.mNumCells;
            out["bbox_min"] = py::make_tuple(r.mBBoxMin[0], r.mBBoxMin[1], r.mBBoxMin[2]);
            out["bbox_max"] = py::make_tuple(r.mBBoxMax[0], r.mBBoxMax[1], r.mBBoxMax[2]);
            out["extent"] = py::make_tuple(r.mExtent[0], r.mExtent[1], r.mExtent[2]);
            out["centroid"] = py::make_tuple(r.mCentroid[0], r.mCentroid[1], r.mCentroid[2]);
            py::dict counts;
            for (const auto& kv : r.mCellTypeCounts)
                counts[py::str(kv.first)] = kv.second;
            out["cell_type_counts"] = counts;
            out["total_area"] = r.mTotalArea;
            out["signed_volume"] = r.mSignedVolume;
            out["unsigned_volume"] = r.mUnsignedVolume;
            out["num_inverted"] = r.mNumInverted;
            return out;
        },
        py::arg("mesh"));

    // --- data operations ---------------------------------------------------
    // Operations on the point_data / cell_data / field_data arrays rather than
    // on the geometry. Enums cross as strings (the same names the CLIs and the
    // WASM binding use). See operations/data_*.hpp.

    // Array management: keep / drop / rename, applied in that order. Returns a
    // dict {mesh, dropped, renamed}. See operations/data_manage.hpp.
    m.def(
        "data_manage",
        [](py::object pymesh, const std::vector<std::pair<std::string, std::string>>& keep,
           const std::vector<std::pair<std::string, std::string>>& drop,
           const std::vector<std::tuple<std::string, std::string, std::string>>& rename,
           bool ignore_missing) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::DataManageOptions opts;
            opts.ignore_missing = ignore_missing;
            for (const auto& kv : keep)
                opts.keep.push_back(meshioplusplus::DataKey{
                    meshioplusplus::data_location_from_name(kv.first), kv.second});
            for (const auto& kv : drop)
                opts.drop.push_back(meshioplusplus::DataKey{
                    meshioplusplus::data_location_from_name(kv.first), kv.second});
            for (const auto& t : rename)
                opts.rename.push_back(meshioplusplus::DataRename{
                    meshioplusplus::data_location_from_name(std::get<0>(t)), std::get<1>(t),
                    std::get<2>(t)});
            meshioplusplus::DataManageResult r =
                core_nogil([&] { return meshioplusplus::data_manage(cpp, opts); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["dropped"] = py::cast(r.mDropped);
            py::list renamed;
            for (const auto& kv : r.mRenamed)
                renamed.append(py::make_tuple(kv.first, kv.second));
            out["renamed"] = renamed;
            return out;
        },
        py::arg("mesh"), py::arg("keep") = std::vector<std::pair<std::string, std::string>>{},
        py::arg("drop") = std::vector<std::pair<std::string, std::string>>{},
        py::arg("rename") = std::vector<std::tuple<std::string, std::string, std::string>>{},
        py::arg("ignore_missing") = false);

    // point_data -> cell_data averaging. See operations/data_average.hpp.
    m.def(
        "point_data_to_cell_data",
        [](py::object pymesh, const std::vector<std::string>& names, const std::string& prefix,
           const std::string& suffix, bool overwrite, const std::string& nan_policy,
           double nan_replacement) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::DataAverageOptions opts;
            opts.names = names;
            opts.prefix = prefix;
            opts.suffix = suffix;
            opts.overwrite = overwrite;
            opts.nan_policy = meshioplusplus::nan_policy_from_name(nan_policy);
            opts.nan_replacement = nan_replacement;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::point_data_to_cell_data(cpp, opts); }));
        },
        py::arg("mesh"), py::arg("names") = std::vector<std::string>{}, py::arg("prefix") = "",
        py::arg("suffix") = "", py::arg("overwrite") = true, py::arg("nan_policy") = "ignore",
        py::arg("nan_replacement") = 0.0);

    // cell_data -> point_data averaging. See operations/data_average.hpp.
    m.def(
        "cell_data_to_point_data",
        [](py::object pymesh, const std::vector<std::string>& names, const std::string& weight,
           const std::string& prefix, const std::string& suffix, bool overwrite,
           const std::string& nan_policy, double nan_replacement) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::DataAverageOptions opts;
            opts.names = names;
            opts.weight = meshioplusplus::cell_point_weight_from_name(weight);
            opts.prefix = prefix;
            opts.suffix = suffix;
            opts.overwrite = overwrite;
            opts.nan_policy = meshioplusplus::nan_policy_from_name(nan_policy);
            opts.nan_replacement = nan_replacement;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::cell_data_to_point_data(cpp, opts); }));
        },
        py::arg("mesh"), py::arg("names") = std::vector<std::string>{},
        py::arg("weight") = "uniform", py::arg("prefix") = "", py::arg("suffix") = "",
        py::arg("overwrite") = true, py::arg("nan_policy") = "ignore",
        py::arg("nan_replacement") = 0.0);

    // Elementwise expression evaluator. See operations/data_calc.hpp.
    m.def(
        "data_calc",
        [](py::object pymesh, const std::string& expression, const std::string& location,
           const std::string& output, bool overwrite) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::DataCalcOptions opts;
            opts.location = meshioplusplus::data_location_from_name(location);
            opts.output = output;
            opts.overwrite = overwrite;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::data_calc(cpp, expression, opts); }));
        },
        py::arg("mesh"), py::arg("expression"), py::arg("location") = "point",
        py::arg("output") = "", py::arg("overwrite") = false);

    // Value conditioning (clamp / normalize / standardize).
    // See operations/data_condition.hpp.
    m.def(
        "data_condition",
        [](py::object pymesh, const std::string& location, const std::vector<std::string>& names,
           const std::string& mode, const std::string& scope, double lo, double hi,
           const std::string& nan_policy, double nan_replacement, const std::string& suffix,
           bool preserve_dtype) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::DataConditionOptions opts;
            opts.location = meshioplusplus::data_location_from_name(location);
            opts.names = names;
            opts.mode = meshioplusplus::condition_mode_from_name(mode);
            opts.scope = meshioplusplus::condition_scope_from_name(scope);
            opts.lo = lo;
            opts.hi = hi;
            opts.nan_policy = meshioplusplus::nan_policy_from_name(nan_policy);
            opts.nan_replacement = nan_replacement;
            opts.suffix = suffix;
            opts.preserve_dtype = preserve_dtype;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::data_condition(cpp, opts); }));
        },
        py::arg("mesh"), py::arg("location") = "point",
        py::arg("names") = std::vector<std::string>{}, py::arg("mode") = "clamp",
        py::arg("scope") = "component", py::arg("lo") = 0.0, py::arg("hi") = 1.0,
        py::arg("nan_policy") = "ignore", py::arg("nan_replacement") = 0.0, py::arg("suffix") = "",
        py::arg("preserve_dtype") = true);

    // von Mises / principal / hydrostatic / deviatoric of a tensor array.
    // See operations/tensor_invariants.hpp.
    m.def(
        "tensor_invariants",
        [](py::object pymesh, const std::string& location, const std::vector<std::string>& names,
           const std::string& outputs, const std::string& prefix, const std::string& suffix,
           bool overwrite) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::TensorInvariantsOptions opts;
            opts.location = meshioplusplus::data_location_from_name(location);
            opts.names = names;
            opts.outputs = outputs.empty() ? meshioplusplus::TensorInvariant::All
                                           : meshioplusplus::tensor_invariant_from_name(outputs);
            opts.prefix = prefix;
            opts.suffix = suffix;
            opts.overwrite = overwrite;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::tensor_invariants(cpp, opts); }));
        },
        py::arg("mesh"), py::arg("location") = "point",
        py::arg("names") = std::vector<std::string>{}, py::arg("outputs") = "",
        py::arg("prefix") = "", py::arg("suffix") = "", py::arg("overwrite") = true);

    // Read-only per-array data summary. Returns a list of dicts, one per array.
    // See operations/data_info.hpp.
    m.def(
        "data_info",
        [](py::object pymesh) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::DataInfoReport r =
                core_nogil([&] { return meshioplusplus::data_info(cpp); });
            py::list arrays;
            for (const meshioplusplus::DataArrayInfo& a : r.mArrays) {
                py::dict d;
                d["location"] = meshioplusplus::data_location_name(a.mLocation);
                d["name"] = a.mName;
                d["dtype"] = meshioplusplus::dtype_numpy_str(a.mDtype);
                d["shape"] = py::cast(a.mShape);
                d["num_blocks"] = a.mNumBlocks;
                d["num_entries"] = a.mNumEntries;
                d["num_components"] = a.mNumComponents;
                d["num_values"] = a.mNumValues;
                d["min"] = a.mMin;
                d["max"] = a.mMax;
                d["mean"] = a.mMean;
                d["min_per_component"] = py::cast(a.mMinPerComponent);
                d["max_per_component"] = py::cast(a.mMaxPerComponent);
                d["mean_per_component"] = py::cast(a.mMeanPerComponent);
                d["num_nan"] = a.mNumNan;
                d["num_inf"] = a.mNumInf;
                d["num_finite"] = a.mNumFinite;
                d["inconsistent_blocks"] = a.mInconsistentBlocks;
                arrays.append(d);
            }
            return arrays;
        },
        py::arg("mesh"));

    // Cell-measure-weighted field integration (total/mean, whole mesh and
    // per named Cell region). Returns a list of dicts, one per array. See
    // operations/data_integrate.hpp.
    m.def(
        "data_integrate",
        [](py::object pymesh, py::object arrays) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::DataIntegrateOptions opts;
            if (!arrays.is_none())
                opts.mArrayNames = py::cast<std::vector<std::string>>(arrays);
            meshioplusplus::DataIntegrateReport r =
                core_nogil([&] { return meshioplusplus::data_integrate(cpp, opts); });

            auto region_dict = [](const meshioplusplus::FieldIntegralRegion& reg) {
                py::dict d;
                d["name"] = reg.mName;
                d["num_cells"] = reg.mNumCells;
                d["num_skipped"] = reg.mNumSkipped;
                d["domain_measure_per_component"] = py::cast(reg.mDomainMeasurePerComponent);
                d["total_per_component"] = py::cast(reg.mTotalPerComponent);
                d["mean_per_component"] = py::cast(reg.mMeanPerComponent);
                d["num_nan_per_component"] = py::cast(reg.mNumNanPerComponent);
                return d;
            };

            py::list out;
            for (const meshioplusplus::FieldIntegralArray& a : r.mArrays) {
                py::dict d;
                d["name"] = a.mName;
                d["num_components"] = a.mNumComponents;
                d["domain"] = region_dict(a.mDomain);
                py::list regions;
                for (const meshioplusplus::FieldIntegralRegion& reg : a.mRegions)
                    regions.append(region_dict(reg));
                d["regions"] = regions;
                out.append(d);
            }
            return out;
        },
        py::arg("mesh"), py::arg("arrays") = py::none());

    // Mesh comparison ("diff"). Returns a nested dict mirroring DiffReport, with
    // an overall verdict string. See operations/diff.hpp.
    m.def(
        "diff",
        [](py::object pymesh_a, py::object pymesh_b, double atol, double rtol, bool unordered,
           std::int64_t max_reported) {
            auto a_in = core_mesh_in(pymesh_a);
            [[maybe_unused]] auto& refs_a = a_in.mRefs;
            auto& a = a_in.mMesh;
            auto b_in = core_mesh_in(pymesh_b);
            [[maybe_unused]] auto& refs_b = b_in.mRefs;
            auto& b = b_in.mMesh;
            meshioplusplus::DiffOptions opts;
            opts.atol = atol;
            opts.rtol = rtol;
            opts.unordered = unordered;
            opts.max_reported = max_reported;
            meshioplusplus::DiffReport rep =
                core_nogil([&] { return meshioplusplus::diff(a, b, opts); });

            auto array_diff = [](const meshioplusplus::ArrayDiff& ad) {
                py::dict d;
                d["name"] = ad.mName;
                d["shape_mismatch"] = ad.mShapeMismatch;
                d["size_a"] = ad.mSizeA;
                d["size_b"] = ad.mSizeB;
                d["max_abs_error"] = ad.mMaxAbsError;
                d["max_rel_error"] = ad.mMaxRelError;
                d["worst_index"] = ad.mWorstIndex;
                d["num_exceeding"] = ad.mNumExceeding;
                d["exact"] = ad.mExact;
                return d;
            };
            auto data_diff = [&](const meshioplusplus::DataDiff& dd) {
                py::dict d;
                py::list only_a, only_b, shared;
                for (const std::string& s : dd.mOnlyInA)
                    only_a.append(s);
                for (const std::string& s : dd.mOnlyInB)
                    only_b.append(s);
                for (const meshioplusplus::ArrayDiff& ad : dd.mShared)
                    shared.append(array_diff(ad));
                d["only_in_a"] = only_a;
                d["only_in_b"] = only_b;
                d["shared"] = shared;
                return d;
            };

            py::dict out;
            out["verdict"] = meshioplusplus::diff_verdict_name(rep.mVerdict);
            out["unordered"] = rep.mUnordered;
            out["correspondence_failed"] = rep.mCorrespondenceFailed;
            out["point_count_mismatch"] = rep.mPointCountMismatch;
            out["num_points_a"] = rep.mNumPointsA;
            out["num_points_b"] = rep.mNumPointsB;
            out["points"] = array_diff(rep.mPoints);
            out["block_count_mismatch"] = rep.mBlockCountMismatch;
            out["num_blocks_a"] = rep.mNumBlocksA;
            out["num_blocks_b"] = rep.mNumBlocksB;
            py::list blocks;
            for (const meshioplusplus::BlockDiff& bd : rep.mBlocks) {
                py::dict d;
                d["block"] = bd.mBlock;
                d["type_a"] = bd.mTypeA;
                d["type_b"] = bd.mTypeB;
                d["count_a"] = bd.mCountA;
                d["count_b"] = bd.mCountB;
                d["type_mismatch"] = bd.mTypeMismatch;
                d["count_mismatch"] = bd.mCountMismatch;
                d["conn_mismatch_count"] = bd.mConnMismatchCount;
                py::list firsts;
                for (std::int64_t f : bd.mFirstMismatches)
                    firsts.append(f);
                d["first_mismatches"] = firsts;
                blocks.append(d);
            }
            out["blocks"] = blocks;
            out["point_data"] = data_diff(rep.mPointData);
            out["cell_data"] = data_diff(rep.mCellData);
            out["field_data"] = data_diff(rep.mFieldData);
            py::dict regions;
            regions["only_in_a"] = py::cast(rep.mRegions.mOnlyInA);
            regions["only_in_b"] = py::cast(rep.mRegions.mOnlyInB);
            regions["changed"] = py::cast(rep.mRegions.mChanged);
            out["regions"] = regions;
            py::list messages;
            for (const std::string& s : rep.mMessages)
                messages.append(s);
            out["messages"] = messages;
            return out;
        },
        py::arg("mesh_a"), py::arg("mesh_b"), py::arg("atol") = 1e-12, py::arg("rtol") = 1e-9,
        py::arg("unordered") = false, py::arg("max_reported") = 10);

    // Convenience boolean: are two meshes equal within tolerance (ordered)?
    m.def(
        "meshes_equal",
        [](py::object pymesh_a, py::object pymesh_b, double atol, double rtol) {
            auto a_in = core_mesh_in(pymesh_a);
            [[maybe_unused]] auto& refs_a = a_in.mRefs;
            auto& a = a_in.mMesh;
            auto b_in = core_mesh_in(pymesh_b);
            [[maybe_unused]] auto& refs_b = b_in.mRefs;
            auto& b = b_in.mMesh;
            return core_nogil([&] { return meshioplusplus::meshes_equal(a, b, atol, rtol); });
        },
        py::arg("mesh_a"), py::arg("mesh_b"), py::arg("atol") = 1e-12, py::arg("rtol") = 1e-9);

    // STL writer / reader (ascii or binary).
    m.def(
        "stl_write",
        [](const std::string& path, py::object pymesh, bool binary, bool skin) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            core_nogil([&] { return meshioplusplus::write_stl(path, cpp, binary, skin); });
        },
        py::arg("path"), py::arg("mesh"), py::arg("binary") = false, py::arg("skin") = true);
    core_def_read(m, "stl_read", "stl", &meshioplusplus::read_stl);

    // OFF writer / reader.
    // STEP B-rep (written without a kernel); ragged polygon blocks are facets too.
    // `faces`: "auto", "planar", "fitted" or "facet" (StepFaces).
    m.def(
        "step_write",
        [](const std::string& path, py::object pymesh, const std::string& faces, double tolerance) {
            meshioplusplus::StepWriteOptions options;
            if (faces == "auto")
                options.mFaces = meshioplusplus::StepFaces::Auto;
            else if (faces == "planar")
                options.mFaces = meshioplusplus::StepFaces::Planar;
            else if (faces == "fitted")
                options.mFaces = meshioplusplus::StepFaces::Fitted;
            else if (faces == "facet")
                options.mFaces = meshioplusplus::StepFaces::Facet;
            else
                throw py::value_error(
                    "meshio++: step: faces must be 'auto', 'planar', 'fitted' or 'facet'");
            options.mTolerance = tolerance;
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs,
                                                                /*lenient_field_data=*/true,
                                                                /*allow_ragged=*/true)] {
                return meshioplusplus::write_step(path, mesh, options);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("faces") = "auto", py::arg("tolerance") = 0.0);
    // Fitted primitives as STEP elements (roadmap 7.6.5).
    m.def(
        "step_write_elements",
        [](const std::string& path, py::object pymesh, std::vector<std::int64_t> patches,
           std::int64_t segments) {
            meshioplusplus::StepElementsOptions options;
            options.mPatches = std::move(patches);
            options.mSegments = segments;
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::StepElementsResult r =
                core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs,
                                                                    /*lenient_field_data=*/true,
                                                                    /*allow_ragged=*/true)] {
                    return meshioplusplus::write_step_elements(path, mesh, options);
                });
            py::dict out;
            out["num_planes"] = r.mNumPlanes;
            out["num_spheres"] = r.mNumSpheres;
            out["num_cylinders"] = r.mNumCylinders;
            out["num_cones"] = r.mNumCones;
            out["num_tori"] = r.mNumTori;
            out["num_skipped"] = r.mNumSkipped;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("path"), py::arg("mesh"), py::arg("patches") = std::vector<std::int64_t>{},
        py::arg("segments") = 64);
    // A surface as OGC 3D Tiles (roadmap 4.22).
    m.def(
        "tile",
        [](py::object pymesh, const std::string& directory, std::int64_t max_triangles,
           std::int64_t max_depth, double feature_angle, double scale, const std::string& up_axis,
           bool fields, bool normals, std::vector<std::string> arrays, bool overwrite) {
            meshioplusplus::TileOptions options;
            options.mMaxTriangles = max_triangles;
            options.mMaxDepth = max_depth;
            options.mFeatureAngle = feature_angle;
            options.mScale = scale;
            options.mUpAxis = meshioplusplus::tile_up_axis_from_name(up_axis);
            options.mFields = fields;
            options.mNormals = normals;
            options.mArrays = std::move(arrays);
            options.mOverwrite = overwrite;
            meshioplusplus_py::PyMeshRefs refs;
            const meshioplusplus::TileReport r =
                core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs,
                                                                    /*lenient_field_data=*/true,
                                                                    /*allow_ragged=*/true)] {
                    return meshioplusplus::tile(mesh, directory, options);
                });
            py::dict out;
            out["num_tiles"] = r.mNumTiles;
            out["num_leaves"] = r.mNumLeaves;
            out["num_levels"] = r.mNumLevels;
            out["num_triangles"] = r.mNumTriangles;
            out["num_tile_triangles"] = r.mNumTileTriangles;
            out["num_root_triangles"] = r.mNumRootTriangles;
            out["num_oversized"] = r.mNumOversized;
            out["num_bytes"] = r.mNumBytes;
            out["root_error"] = r.mRootError;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("directory"), py::arg("max_triangles") = 65536,
        py::arg("max_depth") = 20, py::arg("feature_angle") = 30.0, py::arg("scale") = 1.0,
        py::arg("up_axis") = "z", py::arg("fields") = true, py::arg("normals") = true,
        py::arg("arrays") = std::vector<std::string>{}, py::arg("overwrite") = false);
    core_def_write(m, "off_write", &meshioplusplus::write_off);
    core_def_read(m, "off_read", "off", &meshioplusplus::read_off);
    core_def_write(m, "dxf_write", &meshioplusplus::write_dxf);
    core_def_read(m, "dxf_read", "dxf", &meshioplusplus::read_dxf);
    core_def_write(m, "adcirc_write", &meshioplusplus::write_adcirc);
    m.def("adcirc_read",
          guard_read("adcirc",
                     [](const std::string& path, const std::vector<std::string>& results,
                        bool siblings, long long time_step) {
                         meshioplusplus::AdcircReadOptions o;
                         o.mResults = results;
                         o.mSiblings = siblings;
                         o.mTimeStep = time_step;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_adcirc(path, o); }));
                     }),
          py::arg("path"), py::arg("results") = std::vector<std::string>{},
          py::arg("siblings") = true, py::arg("time_step") = 0);
    m.def(
        "adcirc_time_values",
        [](const std::string& path) {
            return core_nogil(
                [&] { return meshioplusplus::read_adcirc_metadata(path, {}).mTimeValues; });
        },
        py::arg("path"));
    core_def_write(m, "las_write", &meshioplusplus::write_las);
    core_def_write(m, "laz_write", &meshioplusplus::write_laz);
#ifdef MESHIOPLUSPLUS_HAS_LAZ
    m.attr("__has_laz__") = true;
#else
    m.attr("__has_laz__") = false;
#endif
    core_def_write(m, "e57_write", &meshioplusplus::write_e57);
    m.def("e57_read",
          guard_read("e57",
                     [](const std::string& path, int scan, bool apply_pose) {
                         meshioplusplus::E57ReadOptions eopts;
                         eopts.mScan = scan;
                         eopts.mApplyPose = apply_pose;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_e57(path, eopts); }));
                     }),
          py::arg("path"), py::arg("scan") = -1, py::arg("apply_pose") = true);
#ifdef MESHIOPLUSPLUS_HAS_E57
    m.attr("__has_e57__") = true;
#else
    m.attr("__has_e57__") = false;
#endif
    m.def("las_read",
          guard_read(
              "las",
              [](const std::string& path, std::size_t every, py::object arrays, bool points_only) {
                  meshioplusplus::ReadOptions o;
                  o.mPointsOnly = points_only;
                  if (!arrays.is_none())
                      o.mDataArrays = arrays.cast<std::vector<std::string>>();
                  meshioplusplus::LasReadOptions las;
                  las.mEvery = every;
                  return meshioplusplus_py::mesh_to_py(
                      core_nogil([&] { return meshioplusplus::read_las(path, o, las); }));
              }),
          py::arg("path"), py::arg("every") = 1, py::arg("arrays") = py::none(),
          py::arg("points_only") = false);
    core_def_write(m, "threemf_write", &meshioplusplus::write_3mf);
    core_def_read(m, "threemf_read", "3mf", &meshioplusplus::read_3mf);
    core_def_write(m, "gifti_write", &meshioplusplus::write_gifti);
    core_def_read(m, "gifti_read", "gifti", &meshioplusplus::read_gifti);
    core_def_write(m, "freesurfer_write", &meshioplusplus::write_freesurfer);
    m.def(
        "freesurfer_write_curv",
        [](const std::string& path, const py::object& mesh, const std::string& array_name) {
            meshioplusplus_py::PyMeshRefs refs;
            auto m = meshioplusplus_py::py_to_mesh(mesh, refs);
            core_nogil([&] { meshioplusplus::write_freesurfer_curv(path, m, array_name); });
        },
        py::arg("path"), py::arg("mesh"), py::arg("array_name"));
    m.def(
        "freesurfer_write_annot",
        [](const std::string& path, const py::object& mesh, const std::string& array_name) {
            meshioplusplus_py::PyMeshRefs refs;
            auto m = meshioplusplus_py::py_to_mesh(mesh, refs);
            core_nogil([&] { meshioplusplus::write_freesurfer_annot(path, m, array_name); });
        },
        py::arg("path"), py::arg("mesh"), py::arg("array_name") = "freesurfer:annot");
    m.def("freesurfer_read",
          guard_read("freesurfer",
                     [](const std::string& path, const std::vector<std::string>& curv,
                        const std::string& annot) {
                         meshioplusplus::FreesurferReadOptions o;
                         o.mCurv = curv;
                         o.mAnnot = annot;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_freesurfer(path, o); }));
                     }),
          py::arg("path"), py::arg("curv") = std::vector<std::string>{}, py::arg("annot") = "");
    core_def_write(m, "selafin_write", &meshioplusplus::write_selafin);
    m.def("selafin_read",
          guard_read("selafin",
                     [](const std::string& path, long long time_step) {
                         meshioplusplus::ReadOptions o;
                         o.mTimeStep = time_step;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_selafin(path, o); }));
                     }),
          py::arg("path"), py::arg("time_step") = 0);
    m.def(
        "selafin_time_values",
        [](const std::string& path) {
            return core_nogil(
                [&] { return meshioplusplus::read_selafin_metadata(path, {}).mTimeValues; });
        },
        py::arg("path"));
    py::class_<meshioplusplus::SelafinSeriesWriter>(m, "SelafinSeriesWriter")
        .def(py::init<const std::string&>(), py::arg("path"))
        .def(
            "write",
            [](meshioplusplus::SelafinSeriesWriter& self, double time, py::object pymesh) {
                meshioplusplus_py::PyMeshRefs refs;
                const auto mesh = meshioplusplus_py::py_to_mesh(pymesh, refs);
                core_nogil([&] { self.Write(time, mesh); });
            },
            py::arg("time"), py::arg("mesh"))
        .def("close",
             [](meshioplusplus::SelafinSeriesWriter& self) { core_nogil([&] { self.Close(); }); })
        .def_property_readonly("num_steps", &meshioplusplus::SelafinSeriesWriter::NumSteps);
    core_def_write(m, "plot3d_write", &meshioplusplus::write_plot3d);
    m.def("plot3d_read",
          guard_read(
              "plot3d",
              [](const std::string& path, const std::string& solution, const std::string& function,
                 int precision, int multiblock, int iblank, int dimensions) {
                  meshioplusplus::Plot3dReadOptions o;
                  o.mSolution = solution;
                  o.mFunction = function;
                  o.mPrecision = precision;
                  o.mMultiblock = multiblock;
                  o.mIblank = iblank;
                  o.mDimensions = dimensions;
                  return meshioplusplus_py::mesh_to_py(
                      core_nogil([&] { return meshioplusplus::read_plot3d(path, o); }));
              }),
          py::arg("path"), py::arg("solution") = "", py::arg("function") = "",
          py::arg("precision") = 0, py::arg("multiblock") = -1, py::arg("iblank") = -1,
          py::arg("dimensions") = 0);

    // OBJ writer / reader.
    core_def_write(m, "obj_write", &meshioplusplus::write_obj);
    core_def_read(m, "obj_read", "obj", &meshioplusplus::read_obj);

    // PCD (PCL point clouds) writer / reader.
    m.def(
        "pcd_write",
        [](const std::string& path, py::object pymesh, const std::string& data,
           bool float64_points) {
            meshioplusplus::PcdData encoding;
            if (data == "ascii")
                encoding = meshioplusplus::PcdData::Ascii;
            else if (data == "binary")
                encoding = meshioplusplus::PcdData::Binary;
            else if (data == "binary_compressed")
                encoding = meshioplusplus::PcdData::BinaryCompressed;
            else
                throw meshioplusplus::WriteError(
                    "PCD: data must be one of ('ascii', 'binary', 'binary_compressed'), got '" +
                    data + "'");
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_pcd(path, mesh, encoding, float64_points);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("data") = "binary",
        py::arg("float64_points") = false);
    m.def("pcd_read",
          guard_read("pcd",
                     [](const std::string& path, bool drop_invalid) {
                         meshioplusplus::PcdReadOptions options;
                         options.mDropInvalid = drop_invalid;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_pcd(path, options); }));
                     }),
          py::arg("path"), py::arg("drop_invalid") = false);

    // XYZ (headerless ASCII point clouds) writer / reader.
    m.def(
        "xyz_write",
        [](const std::string& path, py::object pymesh, const std::string& float_fmt) {
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_xyz(path, mesh, float_fmt);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("float_fmt") = "");
    m.def("xyz_read",
          guard_read("xyz",
                     [](const std::string& path, const std::vector<std::string>& columns,
                        const std::string& delimiter) {
                         meshioplusplus::XyzReadOptions options;
                         options.mColumns = columns;
                         options.mDelimiter = delimiter;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_xyz(path, options); }));
                     }),
          py::arg("path"), py::arg("columns") = std::vector<std::string>{},
          py::arg("delimiter") = "");

    auto gmsh_info_from_py = [](py::object pymesh) {
        meshioplusplus::GmshInfo info;
        py::object periodic = pymesh.attr("gmsh_periodic");
        if (!periodic.is_none()) {
            for (py::handle item : py::cast<py::sequence>(periodic)) {
                auto row = py::cast<py::sequence>(item);
                if (py::len(row) != 4)
                    throw py::value_error("Gmsh periodic records must have four entries");
                meshioplusplus::GmshPeriodicLink link;
                auto tags = py::cast<std::array<std::int32_t, 2>>(row[1]);
                link.mEntityTags = {py::cast<std::int32_t>(row[0]), tags[0], tags[1]};
                if (!row[2].is_none()) {
                    auto affine =
                        py::array_t<double, py::array::c_style | py::array::forcecast>::ensure(
                            row[2]);
                    if (!affine || affine.ndim() != 1)
                        throw py::value_error("Gmsh periodic affine must be one-dimensional");
                    link.mAffine.assign(affine.data(), affine.data() + affine.size());
                }
                auto source = py::array::ensure(row[3]);
                if (!source || (source.dtype().kind() != 'i' && source.dtype().kind() != 'u'))
                    throw py::value_error("Gmsh periodic pairs must contain integer indices");
                auto pairs =
                    py::array_t<std::int64_t, py::array::c_style | py::array::forcecast>::ensure(
                        source);
                if (pairs.ndim() != 2 || pairs.shape(1) != 2)
                    throw py::value_error("Gmsh periodic pairs must have shape (N,2)");
                link.mNodePairs = meshioplusplus_py::view_from_numpy(pairs);
                link.mNodePairs.MakeOwned();
                info.mPeriodic.push_back(std::move(link));
            }
        }
        return info;
    };
    // Gmsh writers / reader.
    m.def("gmsh22_write",
          [gmsh_info_from_py](const std::string& path, py::object pymesh, bool binary) {
              auto cpp_in = core_mesh_in(pymesh);
              [[maybe_unused]] auto& refs = cpp_in.mRefs;
              auto& cpp = cpp_in.mMesh;
              core_nogil([&, gmsh_info = gmsh_info_from_py(pymesh)] {
                  return meshioplusplus::write_gmsh22(path, cpp, binary, gmsh_info);
              });
          });
    m.def(
        "gmsh41_write",
        [gmsh_info_from_py](const std::string& path, py::object pymesh, bool binary,
                            py::object bounding_entities) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            // The $Entities bounding entities cannot live on the C++ Mesh (they
            // are signed entity tags, not indices), so the shim hands them over
            // separately -- the read path's GmshInfo channel, in reverse.
            meshioplusplus::GmshInfo info = gmsh_info_from_py(pymesh);
            if (!bounding_entities.is_none()) {
                for (py::handle blk : py::cast<py::sequence>(bounding_entities)) {
                    std::vector<std::int32_t> tags;
                    if (!blk.is_none()) {
                        // forcecast: the shim may hand over a list or any
                        // integer-dtype array, not necessarily int32.
                        auto arr = py::cast<py::array_t<std::int32_t, py::array::forcecast>>(blk);
                        tags.assign(arr.data(), arr.data() + arr.size());
                    }
                    info.mBoundingEntities.push_back(std::move(tags));
                }
            }
            core_nogil([&] { return meshioplusplus::write_gmsh41(path, cpp, binary, info); });
        },
        py::arg("path"), py::arg("mesh"), py::arg("binary"),
        py::arg("bounding_entities") = py::none());
    m.def("gmsh_read",
          guard_read(
              "gmsh",
              [](const std::string& path, bool points_only, py::object arrays, int time_step) {
                  meshioplusplus::GmshInfo info;
                  py::object pymesh = meshioplusplus_py::mesh_to_py(
                      core_nogil([&, opts = core_read_options(points_only, arrays, time_step)] {
                          return meshioplusplus::read_gmsh(path, info, opts);
                      }));
                  // The 4.1 $Entities bounding entities are signed entity tags, not
                  // cell indices, so they ride the GmshInfo side channel and land in
                  // cell_sets here -- where the Mesh's own predicate routes them to
                  // the verbatim passthrough, exactly as the Python reference's do.
                  if (!info.mBoundingEntities.empty()) {
                      py::list blocks;
                      for (const auto& tags : info.mBoundingEntities)
                          blocks.append(py::array_t<std::int32_t>(
                              static_cast<py::ssize_t>(tags.size()), tags.data()));
                      pymesh.attr("cell_sets")["gmsh:bounding_entities"] = std::move(blocks);
                  }
                  if (!info.mPeriodic.empty()) {
                      py::list links;
                      for (auto& link : info.mPeriodic) {
                          py::list row;
                          row.append(link.mEntityTags[0]);
                          row.append(py::make_tuple(link.mEntityTags[1], link.mEntityTags[2]));
                          if (link.mAffine.empty())
                              row.append(py::none());
                          else
                              row.append(
                                  py::array_t<double>(static_cast<py::ssize_t>(link.mAffine.size()),
                                                      link.mAffine.data()));
                          row.append(
                              meshioplusplus_py::numpy_from_ndarray(std::move(link.mNodePairs)));
                          links.append(std::move(row));
                      }
                      pymesh.attr("gmsh_periodic") = std::move(links);
                  }
                  return pymesh;
              }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("time_step") = 0);

    // PLY writer / reader (ascii or binary).
    m.def(
        "ply_write",
        [](const std::string& path, py::object pymesh, bool binary, bool skin) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            core_nogil([&] { return meshioplusplus::write_ply(path, cpp, binary, skin); });
        },
        py::arg("path"), py::arg("mesh"), py::arg("binary") = true, py::arg("skin") = true);
    core_def_read(m, "ply_read", "ply", &meshioplusplus::read_ply);

    // Medit ascii writer / reader (.mesh).
    core_def_write(m, "medit_write_ascii", &meshioplusplus::write_medit_ascii);
    core_def_write(m, "medit_write_binary", &meshioplusplus::write_medit_binary);
    core_def_read(m, "medit_read_binary", "medit", &meshioplusplus::read_medit_binary);
    core_def_read(m, "medit_read_ascii", "medit", &meshioplusplus::read_medit_ascii);

    // Medit solution writer / readers (.sol ascii, .solb binary).
    core_def_write(m, "medit_sol_write", &meshioplusplus::write_medit_sol);
    core_def_read(m, "medit_sol_read", "medit_sol", &meshioplusplus::read_medit_sol);
    // The mesh with the solution's fields attached (a copy: the caller's mesh is untouched).
    m.def("medit_sol_read_into", [](const std::string& path, py::object pymesh) {
        auto mesh_in = core_mesh_in(pymesh, /*allow_ragged=*/true, /*lenient_field_data=*/true);
        [[maybe_unused]] auto& refs = mesh_in.mRefs;
        auto& mesh = mesh_in.mMesh;
        guard_read("medit_sol", [&](const std::string& rFile) {
            core_nogil([&] { meshioplusplus::read_medit_sol_into(rFile, mesh); });
            return 0;
        })(path);
        return meshioplusplus_py::mesh_to_py(std::move(mesh));
    });

    // Kratos MDPA writer / reader (.mdpa).
    m.def("mdpa_write", [](const std::string& path, py::object pymesh) {
        meshioplusplus_py::PyMeshRefs refs;
        core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
            return meshioplusplus::write_mdpa(path, mesh);
        });
    });
    m.def("mdpa_read", guard_read("mdpa", [](const std::string& path) {
              return meshioplusplus_py::mesh_to_py(
                  core_nogil([&] { return meshioplusplus::read_mdpa(path); }));
          }));
    // The MdpaInfo overloads: (mesh, info dict) out, (mesh, info dict) in. The
    // `mdpa.read` shim stays on the pure-Python reference (see its docstring);
    // these are the explicit route to the core's side channel.
    m.def("mdpa_read_info",
          guard_read("mdpa",
                     [](const std::string& path, bool lenient) {
                         meshioplusplus::ReadOptions opts;
                         opts.mLenient = lenient;
                         meshioplusplus::MdpaInfo info;
                         py::object pymesh = meshioplusplus_py::mesh_to_py(core_nogil(
                             [&] { return meshioplusplus::read_mdpa(path, info, opts); }));
                         return py::make_tuple(pymesh, core_mdpa_info_to_py(info));
                     }),
          py::arg("path"), py::arg("lenient") = false);
    m.def(
        "mdpa_write_info",
        [](const std::string& path, py::object pymesh, const py::dict& info) {
            meshioplusplus_py::PyMeshRefs refs;
            const meshioplusplus::MdpaInfo cpp_info = core_mdpa_info_from_py(info);
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_mdpa(path, mesh, cpp_info);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("info"));

    // Abaqus writer / reader (.inp).
    core_def_write(m, "abaqus_write", &meshioplusplus::write_abaqus);
    core_def_read(m, "abaqus_read", "abaqus", &meshioplusplus::read_abaqus);

    // LS-DYNA keyword deck writer / reader (.k / .key / .dyn).
    core_def_write(m, "lsdyna_write", &meshioplusplus::write_lsdyna);
    // CalculiX results (.frd). `time_step` selects the increment; `derived` adds
    // <NAME>_mises/<NAME>_principal beside each tensor. The writer writes one step
    // in the ASCII layout, I10 ids (`long_ids`) or the short I5 form, or with
    // `binary` the raw little-endian layout (int32 ids, float64 points, float32 results).
    m.def(
        "frd_write",
        [](const std::string& path, py::object pymesh, bool long_ids, bool binary) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::FrdWriteOptions opts;
            opts.mLongIds = long_ids;
            opts.mBinary = binary;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_frd(path, mesh, opts);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("long_ids") = true, py::arg("binary") = false);
    m.def("frd_read",
          guard_read("frd",
                     [](const std::string& path, bool points_only, py::object arrays, int time_step,
                        bool derived) {
                         meshioplusplus::FrdReadOptions frd_opts;
                         frd_opts.mDerived = derived;
                         return meshioplusplus_py::mesh_to_py(core_nogil(
                             [&, opts = core_read_options(points_only, arrays, time_step)] {
                                 return meshioplusplus::read_frd(path, opts, frd_opts);
                             }));
                     }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("time_step") = 0, py::arg("derived") = false);
    core_def_read(m, "lsdyna_read", "lsdyna", &meshioplusplus::read_lsdyna);

    // Code_Aster native mesh (.mail) writer / reader.
    core_def_write(m, "code_aster_write", &meshioplusplus::write_code_aster);
    core_def_read(m, "code_aster_read", "code_aster", &meshioplusplus::read_code_aster);

    // MFEM mesh (.mesh) and grid functions (.gf) writer / reader. A NURBS mesh's
    // patches travel as `mesh.info["nurbs"]` (the NurbsInfo side channel): a
    // dict of NumPy arrays laid out as the struct is, built by the reader and
    // checked here, key by key, before the writer sees it.
    auto nurbs_info_to_py = [](meshioplusplus::NurbsInfo&& rInfo) {
        using meshioplusplus_py::numpy_from_ndarray;
        py::list patches;
        for (auto& patch : rInfo.mPatches) {
            py::dict p;
            p["degrees"] = py::array_t<std::int32_t>(
                static_cast<py::ssize_t>(patch.mDegrees.size()), patch.mDegrees.data());
            py::list knots;
            for (const auto& k : patch.mKnots)
                knots.append(py::array_t<double>(static_cast<py::ssize_t>(k.size()), k.data()));
            p["knots"] = std::move(knots);
            p["control_points"] = numpy_from_ndarray(std::move(patch.mControlPoints));
            p["weights"] = numpy_from_ndarray(std::move(patch.mWeights));
            py::list fields;
            for (auto& f : patch.mFields)
                fields.append(numpy_from_ndarray(std::move(f)));
            p["fields"] = std::move(fields);
            patches.append(std::move(p));
        }
        py::dict out;
        out["patches"] = std::move(patches);
        out["field_names"] = py::cast(rInfo.mFieldNames);
        meshioplusplus::NurbsTopology& t = rInfo.mTopology;
        if (t.mDimension == 0) {
            out["topology"] = py::none();
        } else {
            py::dict topo;
            topo["dimension"] = t.mDimension;
            topo["num_vertices"] = t.mNumVertices;
            topo["patch_vertices"] = numpy_from_ndarray(std::move(t.mPatchVertices));
            topo["patch_attributes"] = numpy_from_ndarray(std::move(t.mPatchAttributes));
            topo["boundary_vertices"] = numpy_from_ndarray(std::move(t.mBoundaryVertices));
            topo["boundary_attributes"] = numpy_from_ndarray(std::move(t.mBoundaryAttributes));
            topo["edges"] = numpy_from_ndarray(std::move(t.mEdges));
            out["topology"] = std::move(topo);
        }
        out["cell_patch"] = numpy_from_ndarray(std::move(rInfo.mCellPatch));
        out["cell_span"] = numpy_from_ndarray(std::move(rInfo.mCellSpan));
        out["boundary_cell_patch"] = numpy_from_ndarray(std::move(rInfo.mBoundaryCellPatch));
        if (rInfo.mPatchTopology.has_value()) {
            py::dict pt;
            pt["vertex_to_knotspan"] =
                numpy_from_ndarray(std::move(rInfo.mPatchTopology->mVertexToKnotSpan));
            if (rInfo.mPatchTopology->mCoordinates.Size() > 0)
                pt["coordinates"] =
                    numpy_from_ndarray(std::move(rInfo.mPatchTopology->mCoordinates));
            else
                pt["coordinates"] = py::none();
            out["patch_topology"] = std::move(pt);
        } else {
            out["patch_topology"] = py::none();
        }
        return out;
    };
    auto nurbs_info_from_py = [](py::handle obj) {
        const auto key = [](py::handle d, const char* pKey) -> py::object {
            if (!py::isinstance<py::dict>(d) || !d.cast<py::dict>().contains(pKey))
                throw py::value_error(std::string("mesh.info['nurbs']: missing '") + pKey + "'");
            return d.cast<py::dict>()[pKey];
        };
        const auto doubles = [](py::handle a, const std::string& rWhat) {
            auto arr = py::array_t<double, py::array::c_style | py::array::forcecast>::ensure(a);
            if (!arr)
                throw py::value_error("mesh.info['nurbs']: '" + rWhat + "' is not numeric");
            meshioplusplus::NDArray out = meshioplusplus_py::view_from_numpy(arr);
            out.MakeOwned();
            return out;
        };
        const auto ints = [](py::handle a, const std::string& rWhat) {
            auto src = py::array::ensure(a);
            if (!src || (src.size() && src.dtype().kind() != 'i' && src.dtype().kind() != 'u'))
                throw py::value_error("mesh.info['nurbs']: '" + rWhat + "' is not integer");
            auto arr =
                py::array_t<std::int64_t, py::array::c_style | py::array::forcecast>::ensure(src);
            meshioplusplus::NDArray out = meshioplusplus_py::view_from_numpy(arr);
            out.MakeOwned();
            return out;
        };
        meshioplusplus::NurbsInfo info;
        for (py::handle p : py::cast<py::sequence>(key(obj, "patches"))) {
            meshioplusplus::NurbsPatch patch;
            for (py::handle d : py::cast<py::sequence>(key(p, "degrees")))
                patch.mDegrees.push_back(py::cast<std::int32_t>(d));
            for (py::handle k : py::cast<py::sequence>(key(p, "knots"))) {
                const meshioplusplus::NDArray a = doubles(k, "knots");
                patch.mKnots.emplace_back(a.As<double>(), a.As<double>() + a.Size());
            }
            patch.mControlPoints = doubles(key(p, "control_points"), "control_points");
            patch.mWeights = doubles(key(p, "weights"), "weights");
            for (py::handle f : py::cast<py::sequence>(key(p, "fields")))
                patch.mFields.push_back(doubles(f, "fields"));
            info.mPatches.push_back(std::move(patch));
        }
        info.mFieldNames = py::cast<std::vector<std::string>>(key(obj, "field_names"));
        py::object topo = key(obj, "topology");
        if (!topo.is_none()) {
            meshioplusplus::NurbsTopology& t = info.mTopology;
            t.mDimension = py::cast<std::int32_t>(key(topo, "dimension"));
            t.mNumVertices = py::cast<std::int64_t>(key(topo, "num_vertices"));
            t.mPatchVertices = ints(key(topo, "patch_vertices"), "patch_vertices");
            t.mPatchAttributes = ints(key(topo, "patch_attributes"), "patch_attributes");
            t.mBoundaryVertices = ints(key(topo, "boundary_vertices"), "boundary_vertices");
            t.mBoundaryAttributes = ints(key(topo, "boundary_attributes"), "boundary_attributes");
            t.mEdges = ints(key(topo, "edges"), "edges");
        }
        info.mCellPatch = ints(key(obj, "cell_patch"), "cell_patch");
        info.mCellSpan = ints(key(obj, "cell_span"), "cell_span");
        info.mBoundaryCellPatch = ints(key(obj, "boundary_cell_patch"), "boundary_cell_patch");
        if (py::isinstance<py::dict>(obj) && obj.cast<py::dict>().contains("patch_topology")) {
            py::object pt_obj = obj.cast<py::dict>()["patch_topology"];
            if (!pt_obj.is_none()) {
                meshioplusplus::NurbsPatchTopology pt;
                pt.mVertexToKnotSpan =
                    ints(key(pt_obj, "vertex_to_knotspan"), "vertex_to_knotspan");
                if (py::isinstance<py::dict>(pt_obj) &&
                    pt_obj.cast<py::dict>().contains("coordinates") &&
                    !pt_obj.cast<py::dict>()["coordinates"].is_none()) {
                    pt.mCoordinates =
                        doubles(pt_obj.cast<py::dict>()["coordinates"], "coordinates");
                }
                info.mPatchTopology = std::move(pt);
            }
        }
        return info;
    };
    m.def(
        "mfem_write",
        [nurbs_info_from_py](const std::string& path, py::object pymesh, bool grid_functions,
                             py::object nurbs) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::NurbsInfo info;
            if (!nurbs.is_none())
                info = nurbs_info_from_py(nurbs);
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_mfem(path, mesh, grid_functions, info);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("grid_functions") = false,
        py::arg("nurbs") = py::none());
    m.def("mfem_read",
          guard_read("mfem",
                     [nurbs_info_to_py](
                         const std::string& path,
                         const std::vector<std::pair<std::string, std::string>>& grid_functions,
                         py::object piece) {
                         std::vector<meshioplusplus::MfemGridFunction> gfs;
                         for (const auto& [name, gf] : grid_functions)
                             gfs.push_back({name, gf});
                         meshioplusplus::ReadOptions opts;
                         if (!piece.is_none()) {
                             opts.mPiece = piece.cast<std::int64_t>();
                             opts.mPieceSet = true;
                         }
                         meshioplusplus::NurbsInfo info;
                         py::object pymesh = meshioplusplus_py::mesh_to_py(core_nogil(
                             [&] { return meshioplusplus::read_mfem(path, gfs, opts, info); }));
                         if (!info.mPatches.empty()) {
                             py::object existing = pymesh.attr("info");
                             py::dict d = existing.is_none() ? py::dict() : py::dict(existing);
                             d["nurbs"] = nurbs_info_to_py(std::move(info));
                             pymesh.attr("info") = std::move(d);
                         }
                         return pymesh;
                     }),
          py::arg("path"),
          py::arg("grid_functions") = std::vector<std::pair<std::string, std::string>>{},
          py::arg("piece") = py::none());

    // Kratos CAD JSON (.cad.json): the sampled mesh, its B-rep as
    // `mesh.info["brep"]` (the BrepInfo side channel).
    m.def(
        "cad_json_read",
        [](const std::string& path, int subdivisions, int trim_samples, bool edges, bool trim) {
            const meshioplusplus::CadJsonReadOptions opts =
                core_brep_options(subdivisions, trim_samples, edges, trim);
            return guard_read("cad_json", [&opts](const std::string& p) {
                meshioplusplus::BrepInfo info;
                py::object pymesh = meshioplusplus_py::mesh_to_py(
                    core_nogil([&] { return meshioplusplus::read_cad_json(p, info, opts); }));
                core_attach_brep(pymesh, std::move(info));
                return pymesh;
            })(path);
        },
        py::arg("path"), py::arg("subdivisions") = 0, py::arg("trim_samples") = 16,
        py::arg("edges") = true, py::arg("trim") = true);
    m.def("mdpa_cad_json_path",
          [](const std::string& path) { return meshioplusplus::mdpa_cad_json_path(path); });
    m.def("cad_json_read_info", guard_read("cad_json", [](const std::string& path) {
              return core_brep_to_py(
                  core_nogil([&] { return meshioplusplus::read_cad_json_info(path); }));
          }));
    m.def(
        "cad_json_write",
        [](const std::string& path, py::object pymesh, py::object brep) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::BrepInfo info;
            if (!brep.is_none())
                info = core_brep_from_py(brep);
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_cad_json(path, mesh, info);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("brep") = py::none());

    // The isogeometric layer (operations/iga.hpp): a NURBS model is the
    // `mesh.info["nurbs"]` or `mesh.info["brep"]` dict, an evaluation a dict of
    // arrays, a refinement or sampling a mesh with the (refined) model attached.
    {
        const auto attach = [](py::object& rPyMesh, const char* pKey, py::object model) {
            py::object existing = rPyMesh.attr("info");
            py::dict d = existing.is_none() ? py::dict() : py::dict(existing);
            d[pKey] = std::move(model);
            rPyMesh.attr("info") = std::move(d);
        };
        const auto refine_options = [](std::array<std::int32_t, 3> subdivisions,
                                       std::array<std::int32_t, 3> elevate) {
            meshioplusplus::IgaRefineOptions o;
            o.mSubdivisions = subdivisions;
            o.mElevate = elevate;
            return o;
        };
        const auto params_view = [](py::handle a) {
            auto arr = py::array_t<double, py::array::c_style | py::array::forcecast>::ensure(a);
            if (!arr)
                throw py::value_error("iga: parameters are not numeric");
            meshioplusplus::NDArray out = meshioplusplus_py::view_from_numpy(arr);
            out.MakeOwned();
            return out;
        };
        const auto evaluation_to_py = [](meshioplusplus::IgaEvaluation&& rE, bool WithInside) {
            using meshioplusplus_py::numpy_from_ndarray;
            py::dict out;
            out["points"] = numpy_from_ndarray(std::move(rE.mPoints));
            if (rE.mDerivatives.Size())
                out["derivatives"] = numpy_from_ndarray(std::move(rE.mDerivatives));
            if (rE.mNormals.Size())
                out["normals"] = numpy_from_ndarray(std::move(rE.mNormals));
            if (rE.mSecondDerivatives.Size())
                out["second_derivatives"] = numpy_from_ndarray(std::move(rE.mSecondDerivatives));
            py::list fields;
            for (auto& f : rE.mFields)
                fields.append(numpy_from_ndarray(std::move(f)));
            out["fields"] = std::move(fields);
            if (WithInside)
                out["inside"] = numpy_from_ndarray(std::move(rE.mInside));
            return out;
        };
        m.def(
            "iga_refine_nurbs",
            [=](py::object nurbs, std::array<std::int32_t, 3> subdivisions,
                std::array<std::int32_t, 3> elevate, int sample_subdivisions) {
                const meshioplusplus::NurbsInfo in = nurbs_info_from_py(nurbs);
                meshioplusplus::IgaSampleOptions so;
                so.mSubdivisions = sample_subdivisions;
                meshioplusplus::NurbsInfo mapped;
                meshioplusplus::Mesh mesh = core_nogil([&] {
                    const meshioplusplus::NurbsInfo refined =
                        meshioplusplus::iga_refine(in, refine_options(subdivisions, elevate));
                    return meshioplusplus::iga_sample(refined, so, &mapped);
                });
                py::object pymesh = meshioplusplus_py::mesh_to_py(std::move(mesh));
                attach(pymesh, "nurbs", nurbs_info_to_py(std::move(mapped)));
                return pymesh;
            },
            py::arg("nurbs"), py::arg("subdivisions") = std::array<std::int32_t, 3>{1, 1, 1},
            py::arg("elevate") = std::array<std::int32_t, 3>{0, 0, 0},
            py::arg("sample_subdivisions") = 0);
        m.def(
            "iga_refine_brep",
            [=](py::object brep, std::array<std::int32_t, 3> subdivisions,
                std::array<std::int32_t, 3> elevate, int sample_subdivisions, int trim_samples,
                bool edges, bool trim) {
                const meshioplusplus::BrepInfo in = core_brep_from_py(brep);
                meshioplusplus::IgaSampleOptions so;
                so.mSubdivisions = sample_subdivisions;
                so.mTrimSamples = trim_samples;
                so.mEdges = edges;
                so.mTrim = trim;
                meshioplusplus::BrepInfo refined;
                meshioplusplus::Mesh mesh = core_nogil([&] {
                    refined = meshioplusplus::iga_refine(in, refine_options(subdivisions, elevate));
                    return meshioplusplus::iga_sample(refined, so);
                });
                py::object pymesh = meshioplusplus_py::mesh_to_py(std::move(mesh));
                attach(pymesh, "brep", core_brep_to_py(std::move(refined)));
                return pymesh;
            },
            py::arg("brep"), py::arg("subdivisions") = std::array<std::int32_t, 3>{1, 1, 1},
            py::arg("elevate") = std::array<std::int32_t, 3>{0, 0, 0},
            py::arg("sample_subdivisions") = 0, py::arg("trim_samples") = 16,
            py::arg("edges") = true, py::arg("trim") = true);
        m.def(
            "iga_sample_nurbs",
            [=](py::object nurbs, int subdivisions) {
                const meshioplusplus::NurbsInfo in = nurbs_info_from_py(nurbs);
                meshioplusplus::IgaSampleOptions so;
                so.mSubdivisions = subdivisions;
                meshioplusplus::NurbsInfo mapped;
                meshioplusplus::Mesh mesh =
                    core_nogil([&] { return meshioplusplus::iga_sample(in, so, &mapped); });
                py::object pymesh = meshioplusplus_py::mesh_to_py(std::move(mesh));
                attach(pymesh, "nurbs", nurbs_info_to_py(std::move(mapped)));
                return pymesh;
            },
            py::arg("nurbs"), py::arg("subdivisions") = 0);
        m.def(
            "iga_sample_brep",
            [=](py::object brep, int subdivisions, int trim_samples, bool edges, bool trim) {
                const meshioplusplus::BrepInfo in = core_brep_from_py(brep);
                meshioplusplus::IgaSampleOptions so;
                so.mSubdivisions = subdivisions;
                so.mTrimSamples = trim_samples;
                so.mEdges = edges;
                so.mTrim = trim;
                py::object pymesh = meshioplusplus_py::mesh_to_py(
                    core_nogil([&] { return meshioplusplus::iga_sample(in, so); }));
                attach(pymesh, "brep", core_brep_to_py(meshioplusplus::BrepInfo(in)));
                return pymesh;
            },
            py::arg("brep"), py::arg("subdivisions") = 0, py::arg("trim_samples") = 16,
            py::arg("edges") = true, py::arg("trim") = true);
        m.def(
            "iga_remove_knots_nurbs",
            [=](py::object nurbs, std::size_t patch, std::int32_t direction,
                std::vector<double> knots, double tolerance, int sample_subdivisions) {
                const meshioplusplus::NurbsInfo in = nurbs_info_from_py(nurbs);
                meshioplusplus::IgaSampleOptions so;
                so.mSubdivisions = sample_subdivisions;
                meshioplusplus::NurbsInfo mapped;
                meshioplusplus::IgaRemoveKnotsReport report;
                meshioplusplus::Mesh mesh = core_nogil([&] {
                    const meshioplusplus::NurbsInfo reduced = meshioplusplus::iga_remove_knots(
                        in, patch, direction, knots, tolerance, &report);
                    return meshioplusplus::iga_sample(reduced, so, &mapped);
                });
                py::object pymesh = meshioplusplus_py::mesh_to_py(std::move(mesh));
                attach(pymesh, "nurbs", nurbs_info_to_py(std::move(mapped)));
                py::dict rep;
                rep["knots"] = report.mKnots;
                rep["requested"] = report.mRequested;
                rep["removed"] = report.mRemoved;
                rep["num_removed"] = report.mNumRemoved;
                return py::make_tuple(std::move(pymesh), std::move(rep));
            },
            py::arg("nurbs"), py::arg("patch") = 0, py::arg("direction") = 0,
            py::arg("knots") = std::vector<double>{}, py::arg("tolerance") = 0.0,
            py::arg("sample_subdivisions") = 0);
        m.def(
            "iga_closest_point_nurbs",
            [=](py::object nurbs, std::size_t patch, py::object points) {
                const meshioplusplus::NurbsInfo in = nurbs_info_from_py(nurbs);
                const meshioplusplus::NDArray q = params_view(points);
                meshioplusplus::IgaClosestPoint r =
                    core_nogil([&] { return meshioplusplus::iga_closest_point(in, patch, q); });
                py::dict out;
                out["params"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mParams));
                out["points"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mPoints));
                out["distances"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mDistances));
                return out;
            },
            py::arg("nurbs"), py::arg("patch"), py::arg("points"));
        m.def(
            "iga_bezier_extract_nurbs",
            [=](py::object nurbs, std::size_t patch) {
                const meshioplusplus::NurbsInfo in = nurbs_info_from_py(nurbs);
                return meshioplusplus_py::mesh_to_py(
                    core_nogil([&] { return meshioplusplus::iga_bezier_extract(in, patch); }));
            },
            py::arg("nurbs"), py::arg("patch") = 0);
        m.def(
            "iga_bezier_extract_brep",
            [=](py::object brep, std::size_t face) {
                const meshioplusplus::BrepInfo in = core_brep_from_py(brep);
                return meshioplusplus_py::mesh_to_py(
                    core_nogil([&] { return meshioplusplus::iga_bezier_extract(in, face); }));
            },
            py::arg("brep"), py::arg("face") = 0);
        auto extraction_to_py = [](meshioplusplus::IgaBezierExtraction ex) {
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(ex.mMesh));
            py::list ops, cps;
            for (auto& op : ex.mOperators)
                ops.append(meshioplusplus_py::numpy_from_ndarray(std::move(op)));
            for (auto& cp : ex.mElementControlPoints)
                cps.append(meshioplusplus_py::numpy_from_ndarray(std::move(cp)));
            out["operators"] = std::move(ops);
            out["element_control_points"] = std::move(cps);
            return out;
        };
        m.def(
            "iga_bezier_extract_operators_nurbs",
            [=](py::object nurbs, std::size_t patch) {
                const meshioplusplus::NurbsInfo in = nurbs_info_from_py(nurbs);
                return extraction_to_py(core_nogil(
                    [&] { return meshioplusplus::iga_bezier_extract_operators(in, patch); }));
            },
            py::arg("nurbs"), py::arg("patch") = 0);
        m.def(
            "iga_bezier_extract_operators_brep",
            [=](py::object brep, std::size_t face) {
                const meshioplusplus::BrepInfo in = core_brep_from_py(brep);
                return extraction_to_py(core_nogil(
                    [&] { return meshioplusplus::iga_bezier_extract_operators(in, face); }));
            },
            py::arg("brep"), py::arg("face") = 0);
        m.def(
            "iga_remove_knots_brep",
            [=](py::object brep, std::size_t face, std::int32_t direction,
                std::vector<double> knots, double tolerance, int sample_subdivisions) {
                const meshioplusplus::BrepInfo in = core_brep_from_py(brep);
                meshioplusplus::IgaSampleOptions so;
                so.mSubdivisions = sample_subdivisions;
                meshioplusplus::IgaRemoveKnotsReport report;
                meshioplusplus::BrepInfo reduced;
                meshioplusplus::Mesh mesh = core_nogil([&] {
                    reduced = meshioplusplus::iga_remove_knots(in, face, direction, knots,
                                                               tolerance, &report);
                    return meshioplusplus::iga_sample(reduced, so);
                });
                py::object pymesh = meshioplusplus_py::mesh_to_py(std::move(mesh));
                attach(pymesh, "brep", core_brep_to_py(std::move(reduced)));
                py::dict rep;
                rep["knots"] = report.mKnots;
                rep["requested"] = report.mRequested;
                rep["removed"] = report.mRemoved;
                rep["num_removed"] = report.mNumRemoved;
                return py::make_tuple(std::move(pymesh), std::move(rep));
            },
            py::arg("brep"), py::arg("face") = 0, py::arg("direction") = 0,
            py::arg("knots") = std::vector<double>{}, py::arg("tolerance") = 0.0,
            py::arg("sample_subdivisions") = 0);
        m.def(
            "iga_closest_point_brep",
            [=](py::object brep, std::size_t face, py::object points) {
                const meshioplusplus::BrepInfo in = core_brep_from_py(brep);
                const meshioplusplus::NDArray q = params_view(points);
                meshioplusplus::IgaClosestPoint r =
                    core_nogil([&] { return meshioplusplus::iga_closest_point(in, face, q); });
                py::dict out;
                out["params"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mParams));
                out["points"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mPoints));
                out["distances"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mDistances));
                return out;
            },
            py::arg("brep"), py::arg("face"), py::arg("points"));
        m.def(
            "iga_evaluate_nurbs",
            [=](py::object nurbs, std::size_t patch, py::object params, int derivatives) {
                const meshioplusplus::NurbsInfo in = nurbs_info_from_py(nurbs);
                const meshioplusplus::NDArray p = params_view(params);
                return evaluation_to_py(
                    core_nogil(
                        [&] { return meshioplusplus::iga_evaluate(in, patch, p, derivatives); }),
                    false);
            },
            py::arg("nurbs"), py::arg("patch"), py::arg("params"), py::arg("derivatives") = 0);
        m.def(
            "iga_evaluate_brep",
            [=](py::object brep, std::size_t face, py::object params, int derivatives,
                int trim_samples) {
                const meshioplusplus::BrepInfo in = core_brep_from_py(brep);
                const meshioplusplus::NDArray p = params_view(params);
                return evaluation_to_py(core_nogil([&] {
                                            return meshioplusplus::iga_evaluate(
                                                in, face, p, derivatives, trim_samples);
                                        }),
                                        true);
            },
            py::arg("brep"), py::arg("face"), py::arg("params"), py::arg("derivatives") = 0,
            py::arg("trim_samples") = 16);
    }

    // STEP and IGES through the optional OpenCASCADE backend: the triangulated
    // shape, its B-rep as `mesh.info["brep"]`. Unsupported (NotImplementedError)
    // without the backend; there is no Python twin of a CAD kernel.
    for (const char* fmt : {"step", "iges"}) {
        const bool iges = std::string(fmt) == "iges";
        m.def((std::string(fmt) + "_read").c_str(),
              [iges](const std::string& path, double deflection, double angular, bool heal,
                     double sew_tolerance) {
                  meshioplusplus::CadReadOptions opts;
                  opts.mDeflection = deflection;
                  opts.mAngularDeflection = angular;
                  opts.mHeal = heal;
                  opts.mSewTolerance = sew_tolerance;
                  if (!std::isfinite(deflection) || !(angular > 0.0) || !std::isfinite(angular))
                      throw py::value_error(
                          "meshio++: the deflection must be finite and the "
                          "angular deflection positive");
                  if (!std::isfinite(sew_tolerance) || sew_tolerance < 0.0)
                      throw py::value_error(
                          "meshio++: the sewing tolerance must be finite and at least 0");
                  return guard_read(iges ? "iges" : "step", [&](const std::string& p) {
                      meshioplusplus::BrepInfo info;
                      py::object pymesh = meshioplusplus_py::mesh_to_py(core_nogil([&] {
                          return iges ? meshioplusplus::read_iges(p, info, opts)
                                      : meshioplusplus::read_step(p, info, opts);
                      }));
                      core_attach_brep(pymesh, std::move(info));
                      return pymesh;
                  })(path);
              },
              py::arg("path"), py::arg("deflection") = 0.0, py::arg("angular_deflection") = 0.5,
              py::arg("heal") = false, py::arg("sew_tolerance") = 0.0);
    }

    m.def(
        "openscad_read",
        [](const std::string& path, double deflection, double angular, bool heal,
           double sew_tolerance, std::int32_t use_max_fn,
           const std::vector<std::pair<std::string, std::string>>& defines,
           const std::string& backend, const std::vector<std::string>& library_paths,
           const std::string& binary, std::int32_t timeout_ms) {
            if (!std::isfinite(deflection) || !(angular > 0.0) || !std::isfinite(angular))
                throw py::value_error(
                    "meshio++: the deflection must be finite and the angular deflection positive");
            if (!std::isfinite(sew_tolerance) || sew_tolerance < 0.0)
                throw py::value_error(
                    "meshio++: the sewing tolerance must be finite and at least 0");
            if (use_max_fn < 0)
                throw py::value_error("meshio++: openscad: use_max_fn must be at least 0");
            meshioplusplus::OpenScadReadOptions opts;
            opts.mCad.mDeflection = deflection;
            opts.mCad.mAngularDeflection = angular;
            opts.mCad.mHeal = heal;
            opts.mCad.mSewTolerance = sew_tolerance;
            opts.mUseMaxFn = use_max_fn;
            opts.mDefines = defines;
            opts.mBackend = backend;
            opts.mLibraryPaths = library_paths;
            opts.mBinary = binary;
            opts.mTimeoutMs = timeout_ms;
            return guard_read("openscad", [&](const std::string& p) {
                meshioplusplus::BrepInfo info;
                py::object pymesh = meshioplusplus_py::mesh_to_py(
                    core_nogil([&] { return meshioplusplus::read_openscad(p, info, opts); }));
                core_attach_brep(pymesh, std::move(info));
                return pymesh;
            })(path);
        },
        py::arg("path"), py::arg("deflection") = 0.0, py::arg("angular_deflection") = 0.5,
        py::arg("heal") = false, py::arg("sew_tolerance") = 0.0, py::arg("use_max_fn") = 16,
        py::arg("defines") = std::vector<std::pair<std::string, std::string>>{},
        py::arg("backend") = std::string{}, py::arg("library_paths") = std::vector<std::string>{},
        py::arg("binary") = std::string{}, py::arg("timeout_ms") = 120000);

    m.def(
        "openscad_available",
        [](const std::string& binary) { return meshioplusplus::openscad_available(binary); },
        py::arg("binary") = std::string{});

    m.def(
        "brep_sample",
        [](py::object brep, int subdivisions, int trim_samples, bool edges, bool trim) {
            const meshioplusplus::CadJsonReadOptions opts =
                core_brep_options(subdivisions, trim_samples, edges, trim);
            const meshioplusplus::BrepInfo info = core_brep_from_py(brep);
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::sample_brep(info, opts); }));
        },
        py::arg("brep"), py::arg("subdivisions") = 0, py::arg("trim_samples") = 16,
        py::arg("edges") = true, py::arg("trim") = true);

    // Femap neutral file (.neu) reader / mesh writer.
    m.def(
        "femap_read",
        guard_read("femap",
                   [](const std::string& path, bool points_only, py::object arrays, int time_step) {
                       return meshioplusplus_py::mesh_to_py(core_nogil(
                           [&, opts = core_read_options(points_only, arrays, time_step)] {
                               return meshioplusplus::read_femap(path, opts);
                           }));
                   }),
        py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
        py::arg("time_step") = 0);
    core_def_write(m, "femap_write", &meshioplusplus::write_femap);
    m.def("femap_time_values", [](const std::string& path) {
        return core_nogil([&] { return meshioplusplus::femap_time_values(path); });
    });
    // A time series in one neutral file (v16.17.0): the core half of
    // `meshioplusplus.femap.SeriesWriter`.
    core_def_step_writer(py::class_<meshioplusplus::FemapSeriesWriter>(m, "FemapSeriesWriter")
                             .def(py::init<const std::string&>(), py::arg("path")));

#ifdef MESHIOPLUSPLUS_HAS_HDF5
    // A time series in one MED file: the core half of `meshioplusplus.med.SeriesWriter`.
    core_def_step_writer(py::class_<meshioplusplus::MedSeriesWriter>(m, "MedSeriesWriter")
                             .def(py::init<const std::string&>(), py::arg("path")));

    // A time series in one CGNS file: the core half of `meshioplusplus.cgns.SeriesWriter`.
    core_def_step_writer(
        py::class_<meshioplusplus::CgnsSeriesWriter>(m, "CgnsSeriesWriter")
            .def(py::init<const std::string&, int>(), py::arg("path"), py::arg("gzip_level") = 4));
#endif

    // A time series in one Tecplot ASCII file: the core half of
    // `meshioplusplus.tecplot.SeriesWriter`.
    core_def_step_writer(py::class_<meshioplusplus::TecplotSeriesWriter>(m, "TecplotSeriesWriter")
                             .def(py::init<const std::string&>(), py::arg("path")));

    // A time series as one EnSight case: the core half of `meshioplusplus.ensight.SeriesWriter`.
    core_def_step_writer(py::class_<meshioplusplus::EnsightSeriesWriter>(m, "EnsightSeriesWriter")
                             .def(py::init<const std::string&, bool, bool>(), py::arg("path"),
                                  py::arg("binary") = true, py::arg("fortran") = false));

    // A time series in one Gmsh file: the core half of `meshioplusplus.gmsh.SeriesWriter`.
    core_def_step_writer(py::class_<meshioplusplus::GmshSeriesWriter>(m, "GmshSeriesWriter")
                             .def(py::init<const std::string&, bool, bool>(), py::arg("path"),
                                  py::arg("version41") = true, py::arg("binary") = false));

    // A time series in one UNV file: the core half of `meshioplusplus.unv.SeriesWriter`.
    core_def_step_writer(py::class_<meshioplusplus::UnvSeriesWriter>(m, "UnvSeriesWriter")
                             .def(py::init<const std::string&, bool, int>(), py::arg("path"),
                                  py::arg("code_aster") = false, py::arg("node_dataset") = 2411));

    // A time series in one CalculiX result file (v16.39.0): the core half of
    // `meshioplusplus.frd.SeriesWriter`.
    core_def_step_writer(
        py::class_<meshioplusplus::FrdSeriesWriter>(m, "FrdSeriesWriter")
            .def(py::init([](const std::string& path, bool long_ids, bool binary) {
                     meshioplusplus::FrdWriteOptions opts;
                     opts.mLongIds = long_ids;
                     opts.mBinary = binary;
                     return std::make_unique<meshioplusplus::FrdSeriesWriter>(path, opts);
                 }),
                 py::arg("path"), py::arg("long_ids") = true, py::arg("binary") = false));

    // Abaqus results file (.fil) reader.
    core_def_time_series_read(m, "abaqus_fil", &meshioplusplus::read_abaqus_fil,
                              &meshioplusplus::abaqus_fil_time_values);

    // Nastran OP2 result file reader.
    core_def_time_series_read(m, "nastran_op2", &meshioplusplus::read_nastran_op2,
                              &meshioplusplus::nastran_op2_time_values);
    // Nastran OP2 writer, and the step-by-step series writer behind
    // `meshioplusplus.nastran_op2.SeriesWriter`.
    core_def_write(m, "nastran_op2_write", &meshioplusplus::write_nastran_op2);
#ifdef MESHIOPLUSPLUS_HAS_HDF5
    // Nastran HDF5 writer, and the step-by-step series writer behind
    // `meshioplusplus.nastran_h5.SeriesWriter`.
    core_def_write(m, "nastran_h5_write", &meshioplusplus::write_nastran_h5);
    core_def_step_writer(
        py::class_<meshioplusplus::NastranH5SeriesWriter>(m, "NastranH5SeriesWriter")
            .def(py::init<const std::string&>(), py::arg("path")));
#endif
    core_def_step_writer(
        py::class_<meshioplusplus::NastranOp2SeriesWriter>(m, "NastranOp2SeriesWriter")
            .def(py::init<const std::string&>(), py::arg("path")));

    // Abaqus results-file writer, and the increment-by-increment series writer behind
    // `meshioplusplus.abaqus_fil.SeriesWriter`.
    m.def(
        "abaqus_fil_write",
        [](const std::string& path, py::object pymesh, bool binary, bool big_endian,
           int marker_size) {
            meshioplusplus::AbaqusFilWriteOptions options;
            options.mBinary = binary;
            options.mBigEndian = big_endian;
            options.mMarkerSize = marker_size;
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_abaqus_fil(path, mesh, options);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("binary") = false, py::arg("big_endian") = false,
        py::arg("marker_size") = 4);
    core_def_step_writer(
        py::class_<meshioplusplus::AbaqusFilSeriesWriter>(m, "AbaqusFilSeriesWriter")
            .def(py::init([](const std::string& path, bool binary, bool big_endian,
                             int marker_size) {
                     meshioplusplus::AbaqusFilWriteOptions options;
                     options.mBinary = binary;
                     options.mBigEndian = big_endian;
                     options.mMarkerSize = marker_size;
                     return std::make_unique<meshioplusplus::AbaqusFilSeriesWriter>(path, options);
                 }),
                 py::arg("path"), py::arg("binary") = false, py::arg("big_endian") = false,
                 py::arg("marker_size") = 4));

    // LS-DYNA binout writer, and the step-by-step series writer behind
    // `meshioplusplus.lsdyna_binout.SeriesWriter`.
    m.def(
        "lsdyna_binout_write",
        [](const std::string& path, py::object pymesh, std::size_t split_size, int word_size,
           bool big_endian) {
            meshioplusplus::LsdynaBinoutWriteOptions options;
            options.mSplitSize = split_size;
            options.mWordSize = word_size;
            options.mBigEndian = big_endian;
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_lsdyna_binout(path, mesh, options);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("split_size") = 0, py::arg("word_size") = 8,
        py::arg("big_endian") = false);
    core_def_step_writer(
        py::class_<meshioplusplus::LsdynaBinoutSeriesWriter>(m, "LsdynaBinoutSeriesWriter")
            .def(py::init([](const std::string& path, std::size_t split_size, int word_size,
                             bool big_endian) {
                     meshioplusplus::LsdynaBinoutWriteOptions options;
                     options.mSplitSize = split_size;
                     options.mWordSize = word_size;
                     options.mBigEndian = big_endian;
                     return std::make_unique<meshioplusplus::LsdynaBinoutSeriesWriter>(path,
                                                                                       options);
                 }),
                 py::arg("path"), py::arg("split_size") = 0, py::arg("word_size") = 8,
                 py::arg("big_endian") = false));

    // LS-DYNA d3plot state database reader.
    core_def_time_series_read(m, "lsdyna_d3plot", &meshioplusplus::read_lsdyna_d3plot,
                              &meshioplusplus::lsdyna_d3plot_time_values);

    // LS-DYNA binout (LSDA) reader.
    core_def_time_series_read(m, "lsdyna_binout", &meshioplusplus::read_lsdyna_binout,
                              &meshioplusplus::lsdyna_binout_time_values);

    // libMesh .xda/.xdr reader.
    core_def_read(m, "libmesh_read", "libmesh", &meshioplusplus::read_libmesh);
    core_def_write(m, "libmesh_write", &meshioplusplus::write_libmesh);

    // OpenRadioss starter deck (.rad) reader.
    // MSC Marc input deck (.dat) and formatted post file (.t19) readers.
    core_def_read(m, "marc_read", "marc", &meshioplusplus::read_marc);
    m.def(
        "marc_write",
        [](const std::string& path, py::object pymesh) {
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_marc(path, mesh);
            });
        },
        py::arg("path"), py::arg("mesh"));
    m.def(
        "marc_t19_write",
        [](const std::string& path, py::object pymesh) {
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_marc_t19(path, mesh);
            });
        },
        py::arg("path"), py::arg("mesh"));
    core_def_step_writer(py::class_<meshioplusplus::MarcT19SeriesWriter>(m, "MarcT19SeriesWriter")
                             .def(py::init<const std::string&>(), py::arg("path")));
    m.def(
        "marc_t19_read",
        guard_read("marc_t19",
                   [](const std::string& path, bool points_only, py::object arrays, int time_step) {
                       return meshioplusplus_py::mesh_to_py(core_nogil(
                           [&, opts = core_read_options(points_only, arrays, time_step)] {
                               return meshioplusplus::read_marc_t19(path, opts);
                           }));
                   }),
        py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
        py::arg("time_step") = 0);
    m.def("marc_t19_time_values", [](const std::string& path) {
        return core_nogil([&] { return meshioplusplus::read_marc_t19_metadata(path); }).mTimeValues;
    });

    core_def_read(m, "radioss_read", "radioss", &meshioplusplus::read_radioss);
    m.def(
        "radioss_write",
        [](const std::string& path, py::object pymesh, bool stubs) {
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_radioss(path, mesh, stubs);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("stubs") = false);
    // OpenRadioss animation file (A001...) reader.
    // OpenRadioss time-history (T01) reader.
    core_def_time_series_read(m, "radioss_th", &meshioplusplus::read_radioss_th,
                              &meshioplusplus::radioss_th_time_values);
    // OpenRadioss time-history (T01) writer, and the output-by-output series writer
    // behind `meshioplusplus.radioss_th.SeriesWriter`.
    core_def_write(m, "radioss_th_write", &meshioplusplus::write_radioss_th);
    core_def_step_writer(
        py::class_<meshioplusplus::RadiossThSeriesWriter>(m, "RadiossThSeriesWriter")
            .def(py::init<const std::string&>(), py::arg("path")));

#ifdef MESHIOPLUSPLUS_HAS_ADIOS2
    // DOLFINx VTX (.bp directory) reader; ADIOS2 builds only.
    m.def("vtx_read",
          guard_read("vtx",
                     [](const std::string& path, bool points_only, py::object arrays, int time_step,
                        const std::string& ghosts) {
                         meshioplusplus::ReadOptions opts =
                             core_read_options(points_only, arrays, time_step);
                         opts.mGhosts = core_ghost_policy(ghosts);
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_vtx(path, opts); }));
                     }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("time_step") = 0, py::arg("ghosts") = "keep");
    m.def("vtx_time_values", [](const std::string& path) {
        return core_nogil([&] { return meshioplusplus::vtx_time_values(path); });
    });
    core_def_write(m, "vtx_write", &meshioplusplus::write_vtx);
    core_def_write(m, "fides_write", &meshioplusplus::write_fides);
    core_def_step_writer(py::class_<meshioplusplus::FidesSeriesWriter>(m, "FidesSeriesWriter")
                             .def(py::init<const std::string&>(), py::arg("path")));
    core_def_step_writer(
        py::class_<meshioplusplus::VtxSeriesWriter>(m, "VtxSeriesWriter")
            .def(py::init([](const std::string& path, const std::string& mesh_policy) {
                     if (mesh_policy != "update" && mesh_policy != "reuse")
                         throw py::value_error(
                             "meshio++: mesh_policy must be 'update' or 'reuse', got '" +
                             mesh_policy + "'");
                     return std::make_unique<meshioplusplus::VtxSeriesWriter>(
                         path, mesh_policy == "reuse" ? meshioplusplus::VtxMeshPolicy::Reuse
                                                      : meshioplusplus::VtxMeshPolicy::Update);
                 }),
                 py::arg("path"), py::arg("mesh_policy") = "update"));
#endif
#ifdef MESHIOPLUSPLUS_HAS_TECIO
    // Tecplot .szplt through a user-installed TecIO; TecIO builds only.
    m.def(
        "szplt_read",
        guard_read("szplt",
                   [](const std::string& path, bool points_only, py::object arrays, int time_step) {
                       const auto opts = core_read_options(points_only, arrays, time_step);
                       return meshioplusplus_py::mesh_to_py(
                           core_nogil([&] { return meshioplusplus::read_szplt(path, opts); }));
                   }),
        py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
        py::arg("time_step") = 0);
    m.def("szplt_time_values", [](const std::string& path) {
        return core_nogil([&] { return meshioplusplus::szplt_time_values(path); });
    });
    core_def_write(m, "szplt_write", &meshioplusplus::write_szplt);
    core_def_step_writer(py::class_<meshioplusplus::SzpltSeriesWriter>(m, "SzpltSeriesWriter")
                             .def(py::init<const std::string&>(), py::arg("path")));
#endif

    m.def(
        "lsdyna_d3plot_write",
        [](const std::string& path, py::object pymesh, std::size_t max_file_bytes, bool dbl) {
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_lsdyna_d3plot(path, mesh, max_file_bytes, dbl);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("max_file_bytes") = std::size_t{1} << 30,
        py::arg("double") = false);
    core_def_step_writer(
        py::class_<meshioplusplus::LsdynaD3plotSeriesWriter>(m, "LsdynaD3plotSeriesWriter")
            .def(py::init<const std::string&, std::size_t, bool>(), py::arg("path"),
                 py::arg("max_file_bytes") = std::size_t{1} << 30, py::arg("double") = false));

    core_def_write(m, "ansys_rst_write", &meshioplusplus::write_ansys_rst);
    core_def_step_writer(py::class_<meshioplusplus::AnsysRstSeriesWriter>(m, "AnsysRstSeriesWriter")
                             .def(py::init<const std::string&>(), py::arg("path")));

    m.def(
        "xplt_write",
        [](const std::string& path, py::object pymesh, bool compress) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::XpltWriteOptions options;
            options.mCompress = compress;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_xplt(path, mesh, options);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("compress") = false);
    core_def_step_writer(py::class_<meshioplusplus::XpltSeriesWriter>(m, "XpltSeriesWriter")
                             .def(py::init([](const std::string& path, bool compress) {
                                      meshioplusplus::XpltWriteOptions options;
                                      options.mCompress = compress;
                                      return std::make_unique<meshioplusplus::XpltSeriesWriter>(
                                          path, options);
                                  }),
                                  py::arg("path"), py::arg("compress") = false));
    core_def_write(m, "radioss_anim_write", &meshioplusplus::write_radioss_anim);
    core_def_step_writer(
        py::class_<meshioplusplus::RadiossAnimSeriesWriter>(m, "RadiossAnimSeriesWriter")
            .def(py::init<const std::string&>(), py::arg("path")));
    core_def_read(m, "radioss_anim_read", "radioss_anim", &meshioplusplus::read_radioss_anim);

    // Z88 structure file (z88i1.txt) reader / writer, with its results.
    m.def("z88_read",
          guard_read("z88",
                     [](const std::string& path, bool results) {
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_z88(path, results); }));
                     }),
          py::arg("path"), py::arg("results") = true);
    m.def(
        "z88_write",
        [](const std::string& path, py::object pymesh, bool stubs) {
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_z88(path, mesh, stubs);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("stubs") = false);

    // MSC Patran 2 neutral file (.pat/.out) writer / reader.
    core_def_write(m, "patran_write", &meshioplusplus::write_patran);
    m.def("patran_read",
          guard_read("patran",
                     [](const std::string& path,
                        const std::vector<std::pair<std::string, std::string>>& results) {
                         std::vector<meshioplusplus::PatranResultFile> files;
                         for (const auto& [name, file] : results)
                             files.push_back({name, file});
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_patran(path, files); }));
                     }),
          py::arg("path"), py::arg("results") = std::vector<std::pair<std::string, std::string>>{});

    // Elmer mesh directory writer / reader.
    m.def(
        "elmer_write",
        [](const std::string& path, py::object pymesh, bool halo) {
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_elmer(path, mesh, halo);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("halo") = false);
    m.def("elmer_read",
          guard_read("elmer",
                     [](const std::string& path, bool points_only, py::object arrays,
                        py::object piece, bool lenient) {
                         return meshioplusplus_py::mesh_to_py(core_nogil(
                             [&, opts = core_read_options(points_only, arrays, 0, piece, lenient)] {
                                 return meshioplusplus::read_elmer(path, opts);
                             }));
                     }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("piece") = py::none(), py::arg("lenient") = false);

    // AMReX plotfile (a directory) writer / reader.
    core_def_write(m, "amrex_write", &meshioplusplus::write_amrex);
    m.def("amrex_read",
          guard_read("amrex",
                     [](const std::string& path, bool points_only, py::object arrays,
                        int time_step) {
                         return meshioplusplus_py::mesh_to_py(core_nogil(
                             [&, opts = core_read_options(points_only, arrays, time_step)] {
                                 return meshioplusplus::read_amrex(path, opts);
                             }));
                     }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("time_step") = 0);

    // FEBio input (.feb) writer / reader: the mesh only.
    core_def_write(m, "febio_write", &meshioplusplus::write_febio);
    m.def("febio_read",
          guard_read(
              "febio",
              [](const std::string& path, bool points_only, py::object arrays, bool lenient) {
                  return meshioplusplus_py::mesh_to_py(core_nogil(
                      [&, opts = core_read_options(points_only, arrays, 0, py::none(), lenient)] {
                          return meshioplusplus::read_febio(path, opts);
                      }));
              }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("lenient") = false);

    // FEBio plot file (.xplt) reader: one state per read.
    m.def("xplt_read",
          guard_read("xplt",
                     [](const std::string& path, bool points_only, py::object arrays, int time_step,
                        bool lenient) {
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&, opts = core_read_options(points_only, arrays, time_step,
                                                                     py::none(), lenient)] {
                                 return meshioplusplus::read_xplt(path, opts);
                             }));
                     }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("time_step") = 0, py::arg("lenient") = false);
    m.def("xplt_time_values", [](const std::string& path) {
        return core_nogil([&] { return meshioplusplus::read_xplt_metadata(path); }).mTimeValues;
    });

    // Ansys MAPDL results (.rst/.rth) reader: one result set per read; `cyclic`
    // expands a static cyclic-symmetry model to the full rotor.
    m.def("ansys_rst_read",
          guard_read("ansys_rst",
                     [](const std::string& path, bool points_only, py::object arrays, int time_step,
                        bool lenient, bool cyclic) {
                         const auto options =
                             core_read_options(points_only, arrays, time_step, py::none(), lenient);
                         return meshioplusplus_py::mesh_to_py(core_nogil([&] {
                             return cyclic ? meshioplusplus::read_ansys_rst_cyclic(path, options)
                                           : meshioplusplus::read_ansys_rst(path, options);
                         }));
                     }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("time_step") = 0, py::arg("lenient") = false, py::arg("cyclic") = false);
    m.def("ansys_rst_time_values", [](const std::string& path) {
        return core_nogil([&] { return meshioplusplus::read_ansys_rst_metadata(path); })
            .mTimeValues;
    });

    // AVS-UCD writer / reader (.avs).
    core_def_write(m, "avsucd_write", &meshioplusplus::write_avsucd);
    core_def_read(m, "avsucd_read", "avsucd", &meshioplusplus::read_avsucd);

    // Nastran writer / reader (.bdf/.fem/.nas) — meshio++-C++ files only.
    core_def_write(m, "nastran_write", &meshioplusplus::write_nastran);
    m.def("nastran_read", guard_read("nastran", [](const std::string& path) {
              // The GRID and element ids ride along as the `points_id` /
              // `cells_id` attributes, as the Python reader sets them.
              struct Deck {
                  meshioplusplus::Mesh mMesh;
                  std::vector<std::int64_t> mGridIds, mCellIds;
              };
              Deck deck = core_nogil([&] {
                  Deck d;
                  d.mMesh = meshioplusplus::detail::nastran_read_deck(path, d.mGridIds, d.mCellIds);
                  return d;
              });
              std::vector<std::size_t> block_sizes;
              for (const auto cb : deck.mMesh.CellRange())
                  block_sizes.push_back(cb.NumCells());
              py::object out = meshioplusplus_py::mesh_to_py(std::move(deck.mMesh));
              out.attr("points_id") = py::array_t<std::int64_t>(
                  static_cast<py::ssize_t>(deck.mGridIds.size()), deck.mGridIds.data());
              py::list cells_id;
              std::size_t at = 0;
              for (std::size_t n : block_sizes) {
                  if (at + n > deck.mCellIds.size())
                      n = deck.mCellIds.size() > at ? deck.mCellIds.size() - at : 0;
                  cells_id.append(py::array_t<std::int64_t>(static_cast<py::ssize_t>(n),
                                                            deck.mCellIds.data() + at));
                  at += n;
              }
              out.attr("cells_id") = cells_id;
              return out;
          }));

    // Neuroglancer precomputed mesh fragment (no extension).
    core_def_write(m, "neuroglancer_write", &meshioplusplus::write_neuroglancer);
    core_def_read(m, "neuroglancer_read", "neuroglancer", &meshioplusplus::read_neuroglancer);

    // SU2 writer / reader (.su2).
    core_def_write(m, "su2_write", &meshioplusplus::write_su2);
    core_def_read(m, "su2_read", "su2", &meshioplusplus::read_su2);

    // Tecplot writer / reader (.dat/.tec). allow_ragged: polygon and polyhedron
    // blocks become FEPOLYGON / FEPOLYHEDRON zones.
    m.def("tecplot_write", [](const std::string& path, py::object pymesh) {
        meshioplusplus_py::PyMeshRefs refs;
        const meshioplusplus::Mesh cpp = meshioplusplus_py::py_to_mesh(
            pymesh, refs, /*lenient_field_data=*/false, /*allow_ragged=*/true);
        core_nogil([&] { return meshioplusplus::write_tecplot(path, cpp); });
    });
    m.def("tecplot_read",
          guard_read("tecplot",
                     [](const std::string& path, int time_step) {
                         meshioplusplus::ReadOptions opts;
                         opts.mTimeStep = time_step;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_tecplot(path, opts); }));
                     }),
          py::arg("path"), py::arg("time_step") = 0);

    // UGRID writer / reader (.ugrid, ascii + binary variants).
    core_def_write(m, "ugrid_write", &meshioplusplus::write_ugrid);
    core_def_read(m, "ugrid_read", "ugrid", &meshioplusplus::read_ugrid);

    // UNV (I-DEAS Universal) writer / reader (.unv / .uff). Groups travel as the mesh's
    // regions; `point_sets`/`cell_sets` are extra groups (the UnvInfo side channel).
    // `time_step` selects a step of the results (2414 / 55 / 56 / 58).
    m.def(
        "unv_write",
        [](const std::string& path, py::object pymesh,
           std::map<std::string, std::vector<std::int64_t>> point_sets,
           std::map<std::string, std::vector<std::vector<std::int64_t>>> cell_sets, bool code_aster,
           int node_dataset) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::UnvInfo info;
            info.mPointSets = std::move(point_sets);
            info.mCellSets = std::move(cell_sets);
            core_nogil([&] {
                return meshioplusplus::write_unv(path, cpp, info, code_aster, node_dataset);
            });
        },
        py::arg("path"), py::arg("mesh"),
        py::arg("point_sets") = std::map<std::string, std::vector<std::int64_t>>{},
        py::arg("cell_sets") = std::map<std::string, std::vector<std::vector<std::int64_t>>>{},
        py::arg("code_aster") = false, py::arg("node_dataset") = 2411);
    m.def(
        "unv_read",
        guard_read("unv",
                   [](const std::string& path, bool points_only, py::object arrays, int time_step) {
                       return meshioplusplus_py::mesh_to_py(core_nogil(
                           [&, opts = core_read_options(points_only, arrays, time_step)] {
                               return meshioplusplus::read_unv(path, opts);
                           }));
                   }),
        py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
        py::arg("time_step") = 0);

    // EnSight Gold writer / reader (.case/.geo pair, geometry only).
    m.def(
        "ensight_write",
        [](const std::string& path, py::object pymesh, bool binary, bool fortran) {
            meshioplusplus_py::PyMeshRefs refs;
            // nsided / nfaced are written natively, so jagged polygon and
            // polyhedron blocks are accepted (copied out of their Python lists).
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs,
                                                                /*lenient_field_data=*/false,
                                                                /*allow_ragged=*/true)] {
                return meshioplusplus::write_ensight(path, mesh, binary, fortran);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("binary") = true, py::arg("fortran") = false);
    m.def("ensight_read",
          guard_read("ensight",
                     [](const std::string& path, int time_step) {
                         meshioplusplus::ReadOptions opts;
                         opts.mTimeStep = time_step;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_ensight(path, opts); }));
                     }),
          py::arg("path"), py::arg("time_step") = 0);

    // TetGen writer / reader (.node/.ele pair).
    core_def_write(m, "tetgen_write", &meshioplusplus::write_tetgen);
    core_def_read(m, "tetgen_read", "tetgen", &meshioplusplus::read_tetgen);

    // Triangle writer / reader (.node/.ele pair or .poly).
    core_def_write(m, "triangle_write", &meshioplusplus::write_triangle);
    core_def_read(m, "triangle_read", "triangle", &meshioplusplus::read_triangle);

    // XDMF writer / reader (.xdmf/.xmf) — XML/Binary always; HDF when built
    // with HDF5.
    m.def(
        "xdmf_write",
        [](const std::string& path, py::object pymesh, const std::string& data_format,
           int gzip_level) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            core_nogil(
                [&] { return meshioplusplus::write_xdmf(path, cpp, data_format, gzip_level); });
        },
        py::arg("path"), py::arg("mesh"), py::arg("data_format"), py::arg("gzip_level") = -1);
    m.def(
        "xdmf_read",
        guard_read("xdmf",
                   [](const std::string& path, bool points_only, py::object arrays, int time_step) {
                       const auto opts = core_read_options(points_only, arrays, time_step);
                       return meshioplusplus_py::mesh_to_py(
                           core_nogil([&] { return meshioplusplus::read_xdmf(path, opts); }));
                   }),
        py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
        // XDMF is *the* multi-step format, and `read_xdmf` has honoured
        // ReadOptions::mTimeStep since v9.0.0 -- this binding simply never
        // passed it through, so a temporal collection was unreachable from
        // Python except through `xdmf.TimeSeriesReader`. Exposed in v9.12.0 for
        // the sequence layer's fan-out (0 = first step, negative counts from
        // the end, out of range is an error naming the count).
        py::arg("time_step") = 0);

    // Transient (time-series) XDMF — the C++ `XdmfTimeSeriesWriter`, exposed
    // ADDITIONALLY and EXPLICITLY rather than swapped in under the pure-Python
    // `meshioplusplus.xdmf.TimeSeriesWriter`.
    //
    // This is deliberately NOT the try-C++/fall-back-to-Python shim pattern
    // every *format* module uses, for the same reason `.mdpa` is not: the two
    // writers are not byte-for-byte interchangeable, and the Python one has a
    // documented, tested API (`write_points_cells(points, cells)` /
    // `write_data(t, point_data=, cell_data=)`, i.e. raw arrays) that this one
    // does not share (it takes whole `Mesh` objects). Quietly changing what a
    // tested public API writes is the failure mode to avoid; a caller who wants
    // the C++ writer asks for it by name.
    //
    // Two behavioural differences that make the swap unsafe, both intentional
    // on the C++ side: the `"HDF"` companion is a sibling of the `.xdmf`
    // (`<path minus extension>.h5`) rather than `<stem>.h5` in the process CWD,
    // and arrays are emitted in the uniform API's sorted-name order.
    //
    // No `#ifdef` guard: the class is always built (XML/Binary need no HDF5),
    // and `"HDF"` on a build without HDF5 throws `WriteError` from the
    // constructor, which the translator above turns into a clean
    // `meshioplusplus.WriteError` rather than a missing symbol or a crash.
    // One mesh written a slice at a time (roadmap 5.16); the public class is
    // `meshioplusplus.BlockWriter`, which parses the declaration.
    {
        using meshioplusplus::BlockWriter;
        using Specs = std::vector<std::tuple<std::string, py::dtype, std::vector<std::size_t>>>;
        const auto rows_def = [](auto Write) {
            return [Write](BlockWriter& rSelf, auto... Args) {
                auto args = std::make_tuple(Args...);
                constexpr std::size_t last = sizeof...(Args) - 1;
                meshioplusplus_py::PyMeshRefs refs;
                const auto rows = meshioplusplus_py::view_from_numpy(
                    meshioplusplus_py::ensure_contiguous(std::get<last>(args), refs));
                [&]<std::size_t... I>(std::index_sequence<I...>) {
                    core_nogil([&] { return (rSelf.*Write)(std::get<I>(args)..., rows); });
                }(std::make_index_sequence<last>{});
            };
        };
        py::class_<BlockWriter, CoreNogilPtr<BlockWriter>>(m, "BlockWriter")
            .def(py::init(
                [](const std::string& rPath, const std::string& rFormat, std::size_t NumPoints,
                   std::size_t PointDim, const py::dtype& rPointDtype,
                   const std::vector<std::tuple<std::string, std::size_t, py::dtype>>& rBlocks,
                   const Specs& rPointData, const Specs& rCellData, py::object Regions,
                   const py::dict& rFieldData, const std::string& rCodec, int GzipLevel,
                   const std::string& rDataFormat) {
                    using meshioplusplus_py::dtype_from_numpy;
                    meshioplusplus::BlockWriterHeader header;
                    header.mNumPoints = NumPoints;
                    header.mPointDim = PointDim;
                    header.mPointDtype = dtype_from_numpy(rPointDtype);
                    for (const auto& [type, count, dtype] : rBlocks)
                        header.mBlocks.push_back({type, count, dtype_from_numpy(dtype)});
                    for (const auto& [name, dtype, shape] : rPointData)
                        header.mPointData.push_back({name, dtype_from_numpy(dtype), shape});
                    for (const auto& [name, dtype, shape] : rCellData)
                        header.mCellData.push_back({name, dtype_from_numpy(dtype), shape});
                    meshioplusplus::Mesh regions;
                    meshioplusplus_py::py_regions_to_mesh(Regions, regions);
                    for (std::size_t i = 0; i < regions.NumRegions(); ++i)
                        header.mRegions.push_back(regions.Region(i));
                    meshioplusplus_py::PyMeshRefs refs;
                    for (const auto& r_item : rFieldData) {
                        header.mFieldData.emplace_back(
                            py::cast<std::string>(r_item.first),
                            meshioplusplus_py::view_from_numpy(
                                meshioplusplus_py::ensure_contiguous(r_item.second, refs)));
                        header.mFieldData.back().second.MakeOwned();
                    }
                    meshioplusplus::BlockWriterOptions options;
                    options.mCodec = core_codec_from_name(rCodec);
                    options.mGzipLevel = GzipLevel;
                    options.mDataFormat = rDataFormat;
                    return core_nogil([&] {
                        return CoreNogilPtr<BlockWriter>(
                            new BlockWriter(rPath, rFormat, std::move(header), options));
                    });
                }))
            .def("write_points", [def = rows_def(&BlockWriter::WritePoints)](
                                     BlockWriter& rSelf, py::object rows) { def(rSelf, rows); })
            .def("write_cells", [def = rows_def(&BlockWriter::WriteCells)](
                                    BlockWriter& rSelf, std::size_t Block,
                                    py::object rows) { def(rSelf, Block, rows); })
            .def("write_point_data", [def = rows_def(&BlockWriter::WritePointData)](
                                         BlockWriter& rSelf, std::string name,
                                         py::object rows) { def(rSelf, name, rows); })
            .def("write_cell_data", [def = rows_def(&BlockWriter::WriteCellData)](
                                        BlockWriter& rSelf, std::string name, std::size_t Block,
                                        py::object rows) { def(rSelf, name, Block, rows); })
            .def("finish", [](BlockWriter& rSelf) { core_nogil([&] { return rSelf.Finish(); }); })
            .def("abandon", [](BlockWriter& rSelf) { core_nogil([&] { return rSelf.Abandon(); }); })
            .def_property_readonly("finished", &BlockWriter::Finished);
    }
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
    core_def_finalizing_context(
        py::class_<meshioplusplus::ExodusTimeSeriesWriter,
                   CoreNogilPtr<meshioplusplus::ExodusTimeSeriesWriter>>(m,
                                                                         "ExodusTimeSeriesWriter")
            .def(py::init([](const std::string& rPath) {
                     return core_nogil([&] {
                         return CoreNogilPtr<meshioplusplus::ExodusTimeSeriesWriter>(
                             new meshioplusplus::ExodusTimeSeriesWriter(rPath));
                     });
                 }),
                 py::arg("path"))
            .def(
                "write_points_cells",
                [](meshioplusplus::ExodusTimeSeriesWriter& rSelf, py::object mesh) {
                    meshioplusplus_py::PyMeshRefs refs;
                    auto cpp = meshioplusplus_py::py_to_mesh(mesh, refs);
                    core_nogil([&] { return rSelf.WritePointsCells(cpp); });
                },
                py::arg("mesh"))
            .def(
                "write_data",
                [](meshioplusplus::ExodusTimeSeriesWriter& rSelf, double time, py::object mesh) {
                    meshioplusplus_py::PyMeshRefs refs;
                    auto cpp = meshioplusplus_py::py_to_mesh(mesh, refs);
                    core_nogil([&] { return rSelf.WriteData(time, cpp); });
                },
                py::arg("time"), py::arg("mesh"))
            .def("flush",
                 [](meshioplusplus::ExodusTimeSeriesWriter& rSelf) {
                     core_nogil([&] { return rSelf.Flush(); });
                 })
            .def("finalize",
                 [](meshioplusplus::ExodusTimeSeriesWriter& rSelf) {
                     core_nogil([&] { return rSelf.Finalize(); });
                 })
            .def_property_readonly("num_steps", &meshioplusplus::ExodusTimeSeriesWriter::NumSteps)
            .def_property_readonly("finalized",
                                   &meshioplusplus::ExodusTimeSeriesWriter::Finalized));
#endif
    core_def_finalizing_context(
        py::class_<meshioplusplus::XdmfTimeSeriesWriter,
                   CoreNogilPtr<meshioplusplus::XdmfTimeSeriesWriter>>(m, "XdmfTimeSeriesWriter",
                                                                       R"doc(
Transient XDMF3 writer: one static grid plus one <Grid> per time step.

The C++ core's writer, reachable explicitly. It is *not* what
``meshioplusplus.xdmf.TimeSeriesWriter`` uses — that one is the pure-Python
reference writer and keeps its own behaviour untouched.

Unlike the Python writer, both methods take a whole ``Mesh``:
``write_points_cells`` uses its points/cells/fixed regions, ``write_data`` its
``point_data``/``cell_data``. Usable as a context manager; ``__exit__``
finalizes.

>>> with _core.XdmfTimeSeriesWriter("out.xdmf") as w:
...     w.write_points_cells(mesh)
...     for k in range(3):
...         w.write_data(k * 0.5, mesh)
)doc")
            .def(py::init([](const std::string& rPath, const std::string& rDataFormat,
                             int gzip_level, const std::string& rMode) {
                     if (rMode != "truncate" && rMode != "append")
                         throw std::invalid_argument("mode must be 'truncate' or 'append', got '" +
                                                     rMode + "'");
                     return core_nogil([&] {
                         return CoreNogilPtr<meshioplusplus::XdmfTimeSeriesWriter>(
                             new meshioplusplus::XdmfTimeSeriesWriter(
                                 rPath, rDataFormat, gzip_level,
                                 rMode == "append" ? meshioplusplus::XdmfSeriesMode::Append
                                                   : meshioplusplus::XdmfSeriesMode::Truncate));
                     });
                 }),
                 py::arg("path"), py::arg("data_format") = "HDF", py::arg("gzip_level") = -1,
                 py::arg("mode") = "truncate")
            .def(
                "write_points_cells",
                [](meshioplusplus::XdmfTimeSeriesWriter& rSelf, py::object pymesh) {
                    auto cpp_in = core_mesh_in(pymesh);
                    [[maybe_unused]] auto& refs = cpp_in.mRefs;
                    auto& cpp = cpp_in.mMesh;
                    core_nogil([&] { return rSelf.WritePointsCells(cpp); });
                },
                py::arg("mesh"), "Write the static grid (points + cells). Once, before write_data.")
            .def(
                "write_data",
                [](meshioplusplus::XdmfTimeSeriesWriter& rSelf, double time, py::object pymesh) {
                    auto cpp_in = core_mesh_in(pymesh);
                    [[maybe_unused]] auto& refs = cpp_in.mRefs;
                    auto& cpp = cpp_in.mMesh;
                    core_nogil([&] { return rSelf.WriteData(time, cpp); });
                },
                py::arg("time"), py::arg("mesh"),
                "Append one step's point_data/cell_data at simulation time `time`.")
            .def(
                "write_data_arrays",
                [](meshioplusplus::XdmfTimeSeriesWriter& rSelf, double time,
                   const py::dict& rPointData, const py::dict& rCellData) {
                    const auto point_data =
                        core_named_arrays<meshioplusplus::XdmfTimeSeriesWriter::NamedArray>(
                            rPointData);
                    const auto cell_data =
                        core_named_arrays<meshioplusplus::XdmfTimeSeriesWriter::NamedArray>(
                            rCellData);
                    core_nogil([&] { return rSelf.WriteData(time, point_data, cell_data); });
                },
                py::arg("time"), py::arg("point_data"), py::arg("cell_data") = py::dict(),
                "Append one step from name -> array dicts, with no Mesh in between -- "
                "the granularity a solver has once write_points_cells has fixed the "
                "geometry. Arrays are emitted in dict order.")
            .def(
                "flush",
                [](meshioplusplus::XdmfTimeSeriesWriter& rSelf) {
                    core_nogil([&] { return rSelf.Flush(); });
                },
                "Write the .xdmf as it currently stands without finalizing, so a run "
                "that is killed or still going leaves a readable file covering every "
                "flushed step. Safe to call repeatedly.")
            .def_property(
                "auto_flush",
                [](const meshioplusplus::XdmfTimeSeriesWriter& rSelf) { return rSelf.AutoFlush(); },
                [](meshioplusplus::XdmfTimeSeriesWriter& rSelf, bool enable) {
                    rSelf.SetAutoFlush(enable);
                },
                "Flush after every write_data (default False). Off by default because "
                "a flush re-serializes the whole document, making per-step flushing "
                "quadratic in the step count.")
            .def(
                "finalize",
                [](meshioplusplus::XdmfTimeSeriesWriter& rSelf) {
                    core_nogil([&] { return rSelf.Finalize(); });
                },
                "Write the .xdmf light data and close the heavy-data container. "
                "Idempotent; the destructor would do this too, but only an explicit "
                "call can raise on failure.")
            .def_property_readonly(
                "num_steps",
                [](const meshioplusplus::XdmfTimeSeriesWriter& rSelf) { return rSelf.NumSteps(); },
                "How many steps have been written so far.")
            .def_property_readonly(
                "finalized",
                [](const meshioplusplus::XdmfTimeSeriesWriter& rSelf) { return rSelf.Finalized(); },
                "Whether finalize() has already run."));

#ifdef MESHIOPLUSPLUS_HAS_HDF5
    // CGNS writer / reader (.cgns).
    // `allow_ragged`: polygon/polyhedron blocks became NGON_n/NFACE_n
    // sections in v9.21.0, so they must reach the C++ writer rather than being
    // bounced back to the (deliberately NGON-less) Python twin.
    m.def("cgns_write", [](const std::string& path, py::object pymesh, int gzip_level) {
        auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
        [[maybe_unused]] auto& refs = cpp_in.mRefs;
        auto& cpp = cpp_in.mMesh;
        core_nogil([&] { return meshioplusplus::write_cgns(path, cpp, gzip_level); });
    });
    m.def("cgns_read",
          guard_read("cgns",
                     [](const std::string& path, int time_step) {
                         meshioplusplus::ReadOptions opts;
                         opts.mTimeStep = time_step;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_cgns(path, opts); }));
                     }),
          py::arg("path"), py::arg("time_step") = 0);
    m.def("cgns_read_base",
          guard_read("cgns",
                     [](const std::string& path, const std::string& base, int time_step) {
                         meshioplusplus::ReadOptions opts;
                         opts.mTimeStep = time_step;
                         return meshioplusplus_py::mesh_to_py(core_nogil(
                             [&] { return meshioplusplus::read_cgns_base(path, base, opts); }));
                     }),
          py::arg("path"), py::arg("base"), py::arg("time_step") = 0);

    // HMF writer / reader (.hmf).
    m.def("hmf_write", [](const std::string& path, py::object pymesh, int gzip_level) {
        auto cpp_in = core_mesh_in(pymesh);
        [[maybe_unused]] auto& refs = cpp_in.mRefs;
        auto& cpp = cpp_in.mMesh;
        core_nogil([&] { return meshioplusplus::write_hmf(path, cpp, gzip_level); });
    });
    core_def_read(m, "hmf_read", "hmf", &meshioplusplus::read_hmf);

    // MOAB h5m writer / reader (.h5m).
    m.def("h5m_write",
          [](const std::string& path, py::object pymesh, bool add_global_ids, int gzip_level) {
              auto cpp_in = core_mesh_in(pymesh);
              [[maybe_unused]] auto& refs = cpp_in.mRefs;
              auto& cpp = cpp_in.mMesh;
              core_nogil(
                  [&] { return meshioplusplus::write_h5m(path, cpp, add_global_ids, gzip_level); });
          });
    core_def_read(m, "h5m_read", "h5m", &meshioplusplus::read_h5m);

    // VTKHDF writer / reader (.vtkhdf). Ragged conversions are on
    // both ways: polyhedra and jagged polygons are first-class here. `piece` is
    // None (merge every piece, one region each) or an int (that piece alone).
    m.def(
        "vtkhdf_write",
        [](const std::string& path, py::object pymesh, int gzip_level,
           const std::string& dataset_type, py::object version, bool share_faces) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::VtkhdfType type;
            if (dataset_type == "UnstructuredGrid")
                type = meshioplusplus::VtkhdfType::UnstructuredGrid;
            else if (dataset_type == "PolyData")
                type = meshioplusplus::VtkhdfType::PolyData;
            else if (dataset_type == "PartitionedDataSetCollection")
                type = meshioplusplus::VtkhdfType::PartitionedDataSetCollection;
            else if (dataset_type == "MultiBlockDataSet")
                type = meshioplusplus::VtkhdfType::MultiBlockDataSet;
            else if (dataset_type == "ImageData")
                type = meshioplusplus::VtkhdfType::ImageData;
            else if (dataset_type == "RectilinearGrid")
                type = meshioplusplus::VtkhdfType::RectilinearGrid;
            else if (dataset_type == "StructuredGrid")
                type = meshioplusplus::VtkhdfType::StructuredGrid;
            else if (dataset_type == "OverlappingAMR")
                type = meshioplusplus::VtkhdfType::OverlappingAMR;
            else
                throw meshioplusplus::WriteError("meshio++: vtkhdf: unknown dataset_type '" +
                                                 dataset_type + "'");
            meshioplusplus::VtkhdfVersion v;
            if (!version.is_none()) {
                const auto pair = version.cast<std::pair<int, int>>();
                v.mMajor = pair.first;
                v.mMinor = pair.second;
            }
            core_nogil([&] {
                return meshioplusplus::write_vtkhdf(path, cpp, gzip_level, type, v, share_faces);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("gzip_level") = 4,
        py::arg("dataset_type") = "UnstructuredGrid", py::arg("version") = py::none(),
        py::arg("share_faces") = false);
    m.def("vtkhdf_read",
          guard_read("vtkhdf",
                     [](const std::string& path, bool points_only, py::object arrays, int time_step,
                        py::object piece, bool lenient) {
                         const auto opts =
                             core_read_options(points_only, arrays, time_step, piece, lenient);
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_vtkhdf(path, opts); }));
                     }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("time_step") = 0, py::arg("piece") = py::none(), py::arg("lenient") = false);
    // MSC Nastran HDF5 results (.h5): read-only. `time_step` selects the result
    // domain; `arrays`/`points_only` skip the result tables not asked for.
    m.def(
        "nastran_h5_read",
        guard_read("nastran_h5",
                   [](const std::string& path, bool points_only, py::object arrays, int time_step) {
                       const auto opts = core_read_options(points_only, arrays, time_step);
                       return meshioplusplus_py::mesh_to_py(
                           core_nogil([&] { return meshioplusplus::read_nastran_h5(path, opts); }));
                   }),
        py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
        py::arg("time_step") = 0);
    m.def("fluent_h5_read",
          guard_read("fluent_h5",
                     [](const std::string& path, const std::string& data, bool sibling_data) {
                         meshioplusplus::AnsysReadOptions o;
                         o.mData = data;
                         o.mSiblingData = sibling_data;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_fluent_h5(path, o); }));
                     }),
          py::arg("path"), py::arg("data") = "", py::arg("sibling_data") = true);
    m.def("fluent_h5_write", [](const std::string& path, py::object pymesh) {
        meshioplusplus_py::PyMeshRefs refs;
        // As ansys_write: polyhedra, polygons and the zone types of field_data.
        meshioplusplus::Mesh cpp = meshioplusplus_py::py_to_mesh(
            pymesh, refs, /*lenient_field_data=*/false, /*allow_ragged=*/true);
        core_nogil([&] { return meshioplusplus::write_fluent_h5(path, cpp); });
    });
    core_def_write(m, "pyfr_write", &meshioplusplus::write_pyfr);
    m.def("pyfr_read",
          guard_read("pyfr",
                     [](const std::string& path, const std::string& solution, bool discontinuous) {
                         meshioplusplus::PyfrReadOptions popts;
                         popts.mSolution = solution;
                         popts.mDiscontinuous = discontinuous;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_pyfr(path, popts); }));
                     }),
          py::arg("path"), py::arg("solution") = "", py::arg("discontinuous") = false);

    // Transient (time-series) VTKHDF -- the C++ `VtkhdfTimeSeriesWriter`, exposed
    // explicitly like `XdmfTimeSeriesWriter` above (no shim swap under the Python
    // `meshioplusplus.vtkhdf.TimeSeriesWriter`, whose documented API takes raw
    // arrays where this one takes a whole Mesh). Unlike XDMF's, every step lands in
    // the file as it is written, so `auto_flush` defaults to True.
    core_def_finalizing_context(
        py::class_<meshioplusplus::VtkhdfTimeSeriesWriter,
                   CoreNogilPtr<meshioplusplus::VtkhdfTimeSeriesWriter>>(m,
                                                                         "VtkhdfTimeSeriesWriter",
                                                                         R"doc(
Transient VTKHDF writer: one static grid, then one step at a time.

The C++ core's writer, reachable explicitly. Both methods take a whole ``Mesh``:
``write_points_cells`` uses its points/cells, ``write_data`` its point/cell/field
data. Usable as a context manager; ``__exit__`` finalizes.

>>> with _core.VtkhdfTimeSeriesWriter("out.vtkhdf") as w:
...     w.write_points_cells(mesh)
...     for k in range(3):
...         w.write_data(k * 0.5, mesh)
)doc")
            .def(py::init([](const std::string& rPath, int gzip_level, const std::string& rMode) {
                     if (rMode != "truncate" && rMode != "append")
                         throw std::invalid_argument("mode must be 'truncate' or 'append', got '" +
                                                     rMode + "'");
                     return core_nogil([&] {
                         return CoreNogilPtr<meshioplusplus::VtkhdfTimeSeriesWriter>(
                             new meshioplusplus::VtkhdfTimeSeriesWriter(
                                 rPath, gzip_level,
                                 rMode == "append" ? meshioplusplus::VtkhdfSeriesMode::Append
                                                   : meshioplusplus::VtkhdfSeriesMode::Truncate));
                     });
                 }),
                 py::arg("path"), py::arg("gzip_level") = -1, py::arg("mode") = "truncate")
            .def(
                "write_points_cells",
                [](meshioplusplus::VtkhdfTimeSeriesWriter& rSelf, py::object pymesh) {
                    auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
                    [[maybe_unused]] auto& refs = cpp_in.mRefs;
                    auto& cpp = cpp_in.mMesh;
                    core_nogil([&] { return rSelf.WritePointsCells(cpp); });
                },
                py::arg("mesh"), "Write the static grid (points + cells). Once, before write_data.")
            .def(
                "write_data",
                [](meshioplusplus::VtkhdfTimeSeriesWriter& rSelf, double time, py::object pymesh) {
                    auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
                    [[maybe_unused]] auto& refs = cpp_in.mRefs;
                    auto& cpp = cpp_in.mMesh;
                    core_nogil([&] { return rSelf.WriteData(time, cpp); });
                },
                py::arg("time"), py::arg("mesh"),
                "Append one step's point_data/cell_data/field_data at simulation time `time`.")
            .def(
                "write_data_arrays",
                [](meshioplusplus::VtkhdfTimeSeriesWriter& rSelf, double time,
                   const py::dict& rPointData, const py::dict& rCellData) {
                    const auto point_data =
                        core_named_arrays<meshioplusplus::VtkhdfTimeSeriesWriter::NamedArray>(
                            rPointData);
                    const auto cell_data =
                        core_named_arrays<meshioplusplus::VtkhdfTimeSeriesWriter::NamedArray>(
                            rCellData);
                    core_nogil([&] { return rSelf.WriteData(time, point_data, cell_data); });
                },
                py::arg("time"), py::arg("point_data"), py::arg("cell_data") = py::dict(),
                "Append one step from name -> array dicts, with no Mesh in between. Arrays "
                "are written in dict order.")
            .def(
                "flush",
                [](meshioplusplus::VtkhdfTimeSeriesWriter& rSelf) {
                    core_nogil([&] { return rSelf.Flush(); });
                },
                "H5Fflush: everything written so far is durable. Cheap.")
            .def_property(
                "auto_flush",
                [](const meshioplusplus::VtkhdfTimeSeriesWriter& rSelf) {
                    return rSelf.AutoFlush();
                },
                [](meshioplusplus::VtkhdfTimeSeriesWriter& rSelf, bool enable) {
                    rSelf.SetAutoFlush(enable);
                },
                "Flush after every write_data (default True: a flush here is cheap, and a "
                "run that is killed leaves a file ParaView opens).")
            .def(
                "finalize",
                [](meshioplusplus::VtkhdfTimeSeriesWriter& rSelf) {
                    core_nogil([&] { return rSelf.Finalize(); });
                },
                "Flush and close the file. Idempotent; the destructor would do this too, but "
                "only an explicit call can raise on failure.")
            .def_property_readonly(
                "num_steps",
                [](const meshioplusplus::VtkhdfTimeSeriesWriter& rSelf) {
                    return rSelf.NumSteps();
                },
                "How many steps have been written so far.")
            .def_property_readonly(
                "finalized",
                [](const meshioplusplus::VtkhdfTimeSeriesWriter& rSelf) {
                    return rSelf.Finalized();
                },
                "Whether finalize() has already run."));

    // MED/Salome writer / reader (.med). point_tags/cell_tags are custom Mesh
    // attributes and med:nom is a list of string-lists, so they travel outside
    // the Mesh conversion layer. Named regions (FAS/GRO group names) need no
    // such plumbing here -- write_med/read_med attach/consult them on the
    // Mesh directly (see med_attach_point_regions/med_attach_cell_regions and
    // med_point_regions_to_tags/med_cell_regions_to_tags in med.cpp), so they
    // already cross this binding through py_to_mesh/mesh_to_py's existing
    // `.regions` handling like every other format.
    m.def("med_write", [](const std::string& path, py::object pymesh,
                          std::map<std::int64_t, std::vector<std::string>> point_tags,
                          std::map<std::int64_t, std::vector<std::string>> cell_tags,
                          std::vector<std::vector<std::string>> med_nom, std::string mesh_name,
                          std::string description, std::string unit_time, std::string unit_coords,
                          std::map<std::int64_t, std::string> point_tag_groups,
                          std::map<std::int64_t, std::string> cell_tag_groups,
                          std::string med_version) {
        auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true, /*lenient_field_data=*/true);
        [[maybe_unused]] auto& refs = cpp_in.mRefs;
        auto& cpp = cpp_in.mMesh;
        meshioplusplus::MedInfo info;
        info.mPointTags = std::move(point_tags);
        info.mCellTags = std::move(cell_tags);
        info.mMedNom = std::move(med_nom);
        info.mMeshName = mesh_name.empty() ? "mesh" : std::move(mesh_name);
        info.mDescription = std::move(description);
        info.mUnitTime = std::move(unit_time);
        info.mUnitCoords = std::move(unit_coords);
        info.mPointTagGroups = std::move(point_tag_groups);
        info.mCellTagGroups = std::move(cell_tag_groups);
        core_nogil([&] { return meshioplusplus::write_med(path, cpp, info, med_version); });
    });
    m.def("med_mesh_names", [](const std::string& path) {
        return core_nogil([&] { return meshioplusplus::med_mesh_names(path); });
    });
    m.def(
        "med_read_named",
        [](const std::string& path, const std::string& name, int time_step) {
            meshioplusplus::ReadOptions options;
            options.mTimeStep = time_step;
            meshioplusplus::MedInfo info;
            auto out = meshioplusplus_py::mesh_to_py(core_nogil(
                [&] { return meshioplusplus::read_med_named(path, name, info, options); }));
            out.attr("mesh_name") = info.mMeshName;
            out.attr("description") = info.mDescription;
            out.attr("unit_time") = info.mUnitTime;
            out.attr("unit_coords") = info.mUnitCoords;
            out.attr("point_tags") = py::cast(info.mPointTags);
            out.attr("cell_tags") = py::cast(info.mCellTags);
            out.attr("point_tag_groups") = py::cast(info.mPointTagGroups);
            out.attr("cell_tag_groups") = py::cast(info.mCellTagGroups);
            if (!info.mMedNom.empty())
                out.attr("field_data")[py::str("med:nom")] = py::cast(info.mMedNom);
            py::dict units, steps;
            for (const auto& [field, pair] : info.mFieldUnits)
                units[py::str(field)] =
                    py::make_tuple(py::bytes(pair.first), py::bytes(pair.second));
            for (const auto& [field, meta] : info.mStepMeta) {
                const auto [ndt, nor, pdt] = meta;
                py::dict step;
                step["ndt"] = ndt;
                step["nor"] = nor;
                step["pdt"] = pdt;
                auto padded = [](std::int64_t value) {
                    auto text = std::to_string(value);
                    return py::str(text).attr("zfill")(20).cast<std::string>();
                };
                step["key"] = padded(ndt) + padded(nor);
                py::list values;
                values.append(step);
                steps[py::str(field)] = values;
            }
            if (!info.mFieldUnits.empty())
                out.attr("field_data")[py::str("med:field_units")] = units;
            if (!info.mStepMeta.empty())
                out.attr("field_data")[py::str("med:step_meta")] = steps;
            return out;
        },
        py::arg("path"), py::arg("name"), py::arg("time_step") = 0);
    m.def("med_write_multi", [](const std::string& path, py::list meshes,
                                const std::vector<std::string>& names, const std::string& version) {
        if (meshes.size() != names.size())
            throw py::value_error("MED: one name per mesh required");
        std::vector<meshioplusplus_py::PyMeshRefs> refs(meshes.size());
        std::vector<meshioplusplus::Mesh> converted;
        converted.reserve(meshes.size());
        std::vector<meshioplusplus::MedInfo> infos;
        for (std::size_t i = 0; i < meshes.size(); ++i) {
            auto mesh = meshes[i];
            converted.push_back(meshioplusplus_py::py_to_mesh(mesh, refs[i], true, true));
            infos.emplace_back();
            auto& info = infos.back();
            info.mMeshName = names[i];
            for (auto key : {"description", "unit_time", "unit_coords"}) {
                if (!py::hasattr(mesh, key))
                    continue;
                const auto value = py::cast<std::string>(mesh.attr(key));
                if (std::string(key) == "description")
                    info.mDescription = value;
                else if (std::string(key) == "unit_time")
                    info.mUnitTime = value;
                else
                    info.mUnitCoords = value;
            }
            if (py::hasattr(mesh, "point_tags"))
                info.mPointTags = py::cast<decltype(info.mPointTags)>(mesh.attr("point_tags"));
            if (py::hasattr(mesh, "cell_tags"))
                info.mCellTags = py::cast<decltype(info.mCellTags)>(mesh.attr("cell_tags"));
            if (py::hasattr(mesh, "point_tag_groups"))
                info.mPointTagGroups =
                    py::cast<decltype(info.mPointTagGroups)>(mesh.attr("point_tag_groups"));
            if (py::hasattr(mesh, "cell_tag_groups"))
                info.mCellTagGroups =
                    py::cast<decltype(info.mCellTagGroups)>(mesh.attr("cell_tag_groups"));
        }
        std::vector<const meshioplusplus::Mesh*> inputs;
        for (const auto& mesh : converted)
            inputs.push_back(&mesh);
        core_nogil([&] { return meshioplusplus::write_med_multi(path, inputs, infos, version); });
    });
    m.def("med_read",
          guard_read("med",
                     [](const std::string& path, int time_step, bool lenient) {
                         meshioplusplus::ReadOptions opts;
                         opts.mTimeStep = time_step;
                         opts.mLenient = lenient;
                         meshioplusplus::MedInfo info;
                         py::object pymesh = meshioplusplus_py::mesh_to_py(core_nogil(
                             [&] { return meshioplusplus::read_med(path, info, opts); }));
                         py::dict ptags, ctags, pgroups, cgroups;
                         for (const auto& kv : info.mPointTags)
                             ptags[py::int_(kv.first)] = kv.second;
                         for (const auto& kv : info.mCellTags)
                             ctags[py::int_(kv.first)] = kv.second;
                         for (const auto& kv : info.mPointTagGroups)
                             pgroups[py::int_(kv.first)] = kv.second;
                         for (const auto& kv : info.mCellTagGroups)
                             cgroups[py::int_(kv.first)] = kv.second;
                         pymesh.attr("point_tags") = ptags;
                         pymesh.attr("cell_tags") = ctags;
                         pymesh.attr("point_tag_groups") = pgroups;
                         pymesh.attr("cell_tag_groups") = cgroups;
                         pymesh.attr("mesh_name") = info.mMeshName;
                         pymesh.attr("description") = info.mDescription;
                         pymesh.attr("unit_time") = info.mUnitTime;
                         pymesh.attr("unit_coords") = info.mUnitCoords;
                         if (!info.mMedNom.empty())
                             pymesh.attr("field_data")[py::str("med:nom")] = py::cast(info.mMedNom);
                         return pymesh;
                     }),
          py::arg("path"), py::arg("time_step") = 0, py::arg("lenient") = false);
#endif

#ifdef MESHIOPLUSPLUS_HAS_NETCDF
    // Exodus II writer / reader (.e/.exo/.ex2).
    m.def("exodus_write", [](const std::string& path, py::object pymesh) {
        meshioplusplus_py::PyMeshRefs refs;
        // NSIDED and NFACED are written natively, so jagged polygon and polyhedron blocks are
        // accepted (copied out of their Python lists).
        const meshioplusplus::Mesh cpp = meshioplusplus_py::py_to_mesh(
            pymesh, refs, /*lenient_field_data=*/false, /*allow_ragged=*/true);
        // `mesh.info` and `mesh.qa_records` (the reader's side channel) as the
        // file's info and QA records.
        meshioplusplus::ExodusInfo info;
        const py::object pyinfo = py::getattr(pymesh, "info", py::none());
        if (!pyinfo.is_none())
            for (const py::handle line : pyinfo)
                info.mInfoRecords.push_back(py::str(line).cast<std::string>());
        const py::object pyqa = py::getattr(pymesh, "qa_records", py::none());
        if (!pyqa.is_none()) {
            for (const py::handle record : pyqa) {
                const auto fields = py::cast<std::vector<py::object>>(record);
                if (fields.size() != 4)
                    throw py::value_error(
                        "Exodus: a QA record holds four strings (code, version, date, time)");
                info.mQaRecords.push_back({py::str(fields[0]).cast<std::string>(),
                                           py::str(fields[1]).cast<std::string>(),
                                           py::str(fields[2]).cast<std::string>(),
                                           py::str(fields[3]).cast<std::string>()});
            }
        }
        const py::object pyasm = py::getattr(pymesh, "exodus_assemblies", py::none());
        if (!pyasm.is_none()) {
            for (const py::handle item : pyasm) {
                const py::dict d = py::reinterpret_borrow<py::dict>(item);
                meshioplusplus::ExodusAssembly a;
                a.mName = py::str(d["name"]).cast<std::string>();
                a.mId = d["id"].cast<std::int64_t>();
                a.mType = d["type"].cast<int>();
                for (const py::handle m : d["members"])
                    a.mMembers.push_back(py::str(m).cast<std::string>());
                info.mAssemblies.push_back(std::move(a));
            }
        }
        core_nogil([&] { return meshioplusplus::write_exodus(path, cpp, info); });
    });
    m.def("exodus_read",
          guard_read(
              "exodus",
              [](const std::string& path, int time_step, py::object piece) {
                  meshioplusplus::ReadOptions opts;
                  opts.mTimeStep = time_step;
                  // `piece` reads one member of a Nemesis family alone.
                  if (!piece.is_none()) {
                      opts.mPiece = piece.cast<std::int64_t>();
                      opts.mPieceSet = true;
                  }
                  meshioplusplus::ExodusInfo info;
                  py::object pymesh = meshioplusplus_py::mesh_to_py(
                      core_nogil([&] { return meshioplusplus::read_exodus(path, info, opts); }));
                  // qa_records/info_records are strings, which NDArray cannot hold --
                  // they ride the ExodusInfo side channel and land here, so the C++
                  // path produces the same `mesh.info` the Python reference does.
                  pymesh.attr("info") = py::cast(info.mInfoRecords);
                  py::list qa;
                  for (const auto& record : info.mQaRecords)
                      qa.append(py::cast(std::vector<std::string>(record.begin(), record.end())));
                  pymesh.attr("qa_records") = qa;
                  py::list assemblies;
                  for (const auto& a : info.mAssemblies) {
                      py::dict d;
                      d["name"] = a.mName;
                      d["id"] = a.mId;
                      d["type"] = a.mType;
                      d["members"] = py::cast(a.mMembers);
                      assemblies.append(d);
                  }
                  pymesh.attr("exodus_assemblies") = assemblies;
                  return pymesh;
              }),
          py::arg("path"), py::arg("time_step") = 0, py::arg("piece") = py::none());
    m.def("ugrid_nc_write", [](const std::string& path, py::object pymesh) {
        meshioplusplus_py::PyMeshRefs refs;
        const meshioplusplus::Mesh cpp = meshioplusplus_py::py_to_mesh(
            pymesh, refs, /*lenient_field_data=*/false, /*allow_ragged=*/true);
        core_nogil([&] { return meshioplusplus::write_ugrid_nc(path, cpp); });
    });
    m.def("ugrid_nc_read",
          guard_read("ugrid_nc",
                     [](const std::string& path, int time_step) {
                         meshioplusplus::ReadOptions opts;
                         opts.mTimeStep = time_step;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_ugrid_nc(path, opts); }));
                     }),
          py::arg("path"), py::arg("time_step") = 0);
    m.def(
        "ugrid_nc_time_values",
        [](const std::string& path) {
            return core_nogil(
                [&] { return meshioplusplus::read_ugrid_nc_metadata(path, {}).mTimeValues; });
        },
        py::arg("path"));
    py::class_<meshioplusplus::UgridNcSeriesWriter>(m, "UgridNcSeriesWriter")
        .def(py::init<const std::string&>(), py::arg("path"))
        .def("write_points_cells",
             [](meshioplusplus::UgridNcSeriesWriter& self, py::object pymesh) {
                 meshioplusplus_py::PyMeshRefs refs;
                 const meshioplusplus::Mesh cpp = meshioplusplus_py::py_to_mesh(
                     pymesh, refs, /*lenient_field_data=*/false, /*allow_ragged=*/true);
                 core_nogil([&] { self.WritePointsCells(cpp); });
             })
        .def("write_data",
             [](meshioplusplus::UgridNcSeriesWriter& self, double time, py::object pymesh) {
                 meshioplusplus_py::PyMeshRefs refs;
                 const meshioplusplus::Mesh cpp = meshioplusplus_py::py_to_mesh(
                     pymesh, refs, /*lenient_field_data=*/false, /*allow_ragged=*/true);
                 core_nogil([&] { self.WriteData(time, cpp); });
             })
        .def("write_step",
             [](meshioplusplus::UgridNcSeriesWriter& self, double time, py::object pymesh) {
                 meshioplusplus_py::PyMeshRefs refs;
                 const meshioplusplus::Mesh cpp = meshioplusplus_py::py_to_mesh(
                     pymesh, refs, /*lenient_field_data=*/false, /*allow_ragged=*/true);
                 core_nogil([&] { self.WriteStep(time, cpp); });
             })
        .def("close", [](meshioplusplus::UgridNcSeriesWriter& self) { self.Close(); });
#endif

    // DOLFIN XML writer / reader (.xml).
    core_def_write(m, "dolfin_write", &meshioplusplus::write_dolfin);
    core_def_read(m, "dolfin_read", "dolfin", &meshioplusplus::read_dolfin);

    // Nek5000 / NekRS binary .re2 mesh and #std .fld field format.
    core_def_write(m, "nek5000_write", &meshioplusplus::write_nek5000);
    m.def("nek5000_read",
          guard_read("nek5000",
                     [](const std::string& path, bool points_only, py::object arrays,
                        int time_step) {
                         return meshioplusplus_py::mesh_to_py(core_nogil(
                             [&, opts = core_read_options(points_only, arrays, time_step)] {
                                 return meshioplusplus::read_nek5000(path, opts);
                             }));
                     }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("time_step") = 0);
    m.def("nek5000_time_values", [](const std::string& path) {
        return core_nogil([&] { return meshioplusplus::read_nek5000_time_values(path); });
    });

    // Ansys/Fluent writer / reader (.msh, ascii + binary).
    m.def("ansys_write", [](const std::string& path, py::object pymesh, bool binary) {
        meshioplusplus_py::PyMeshRefs refs;
        // Faces carry polyhedra and polygons, so ragged blocks are welcome.
        meshioplusplus::Mesh cpp = meshioplusplus_py::py_to_mesh(
            pymesh, refs, /*lenient_field_data=*/false, /*allow_ragged=*/true);
        core_nogil([&] { return meshioplusplus::write_ansys(path, cpp, binary); });
    });
    m.def("ansys_read",
          guard_read("ansys",
                     [](const std::string& path, const std::string& data, bool sibling_data) {
                         meshioplusplus::AnsysReadOptions o;
                         o.mData = data;
                         o.mSiblingData = sibling_data;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_ansys(path, o); }));
                     }),
          py::arg("path"), py::arg("data") = "", py::arg("sibling_data") = true);

    // Ansys MAPDL coded database (.cdb/.inp). CMBLOCK components arrive as
    // point/cell regions (the Python point_sets/cell_sets views read them).
    m.def(
        "ansysinp_write",
        [](const std::string& path, py::object pymesh,
           std::map<std::string, std::vector<std::int64_t>> point_sets,
           std::map<std::string, std::vector<std::vector<std::int64_t>>> cell_sets) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::AnsysInfo info;
            info.mPointSets = std::move(point_sets);
            info.mCellSets = std::move(cell_sets);
            core_nogil([&] { return meshioplusplus::write_ansysinp(path, cpp, info); });
        },
        py::arg("path"), py::arg("mesh"),
        py::arg("point_sets") = std::map<std::string, std::vector<std::int64_t>>{},
        py::arg("cell_sets") = std::map<std::string, std::vector<std::vector<std::int64_t>>>{});
    m.def("ansysinp_read",
          guard_read("ansysinp",
                     [](const std::string& path, bool lenient) {
                         meshioplusplus::AnsysInfo info;
                         meshioplusplus::ReadOptions opts;
                         opts.mLenient = lenient;
                         return meshioplusplus_py::mesh_to_py(core_nogil(
                             [&] { return meshioplusplus::read_ansysinp(path, opts, info); }));
                     }),
          py::arg("path"), py::arg("lenient") = false);

    // OpenFOAM polyMesh reader. Boundary patch names and types are
    // mesh.cell_tags, carried through the OpenFoamInfo side-channel.
    // `region` selects one region of a multi-region case (v11.4.0, roadmap §1
    // tier B2): `<case>/constant/<region>/polyMesh`. `time_step`/`arrays`
    // (same tier) select a time directory and which of its fields to attach.
    m.def("openfoam_read_cloud",
          guard_read("openfoam",
                     [](const std::string& path, const std::string& cloud, bool points_only,
                        py::object arrays, int time_step) {
                         const meshioplusplus::ReadOptions opts =
                             core_read_options(points_only, arrays, time_step);
                         return meshioplusplus_py::mesh_to_py(core_nogil([&] {
                             return meshioplusplus::read_openfoam_cloud(path, cloud, opts);
                         }));
                     }),
          py::arg("path"), py::arg("cloud"), py::arg("points_only") = false,
          py::arg("arrays") = py::none(), py::arg("time_step") = 0);
    m.def("openfoam_read",
          guard_read("openfoam",
                     [](const std::string& path, const std::string& region, bool points_only,
                        py::object arrays, int time_step) {
                         meshioplusplus::OpenFoamInfo info;
                         info.mRegion = region;
                         const meshioplusplus::ReadOptions opts =
                             core_read_options(points_only, arrays, time_step);
                         py::object pymesh = meshioplusplus_py::mesh_to_py(core_nogil(
                             [&] { return meshioplusplus::read_openfoam(path, opts, info); }));
                         py::dict ctags;
                         for (const auto& kv : info.mCellTags)
                             ctags[py::int_(kv.first)] = kv.second;
                         pymesh.attr("cell_tags") = ctags;
                         pymesh.attr("point_tags") = py::dict();
                         py::dict ptypes;
                         for (const auto& kv : info.mPatchTypes)
                             ptypes[py::int_(kv.first)] = kv.second;
                         pymesh.attr("openfoam_patch_types") = ptypes;
                         return pymesh;
                     }),
          py::arg("path"), py::arg("region") = std::string(), py::arg("points_only") = false,
          py::arg("arrays") = py::none(), py::arg("time_step") = 0);

    // OpenFOAM polyMesh writer. `allow_ragged` is mandatory: a polyhedron block
    // is this format's native cell shape, and the reader emits them, so a
    // round-trip write would otherwise throw on our own output.
    const auto openfoam_info = [](py::dict cell_tags, py::dict patch_types) {
        meshioplusplus::OpenFoamInfo info;
        for (auto item : cell_tags) {
            std::vector<std::string> names;
            for (auto n : py::cast<py::iterable>(item.second))
                names.push_back(py::cast<std::string>(n));
            info.mCellTags[py::cast<std::int64_t>(item.first)] = std::move(names);
        }
        for (auto item : patch_types)
            info.mPatchTypes[py::cast<std::int64_t>(item.first)] =
                py::cast<std::string>(item.second);
        return info;
    };
    m.def(
        "openfoam_write",
        [openfoam_info](const std::string& path, py::object pymesh, py::dict cell_tags,
                        py::dict patch_types, bool binary, int label_bits, int scalar_bits,
                        const std::string& region, bool decomposed, bool compress) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            const meshioplusplus::OpenFoamInfo info = openfoam_info(cell_tags, patch_types);
            meshioplusplus::OpenFoamWriteOptions wopts;
            wopts.mBinary = binary;
            wopts.mLabelBits = label_bits;
            wopts.mScalarBits = scalar_bits;
            wopts.mCompress = compress;
            core_nogil([&] {
                if (decomposed)
                    return meshioplusplus::write_openfoam_decomposed(path, cpp, info, wopts);
                if (region.empty())
                    return meshioplusplus::write_openfoam(path, cpp, info, wopts);
                return meshioplusplus::write_openfoam_region(path, cpp, info, wopts, region);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("cell_tags") = py::dict(),
        py::arg("patch_types") = py::dict(), py::arg("binary") = false, py::arg("label_bits") = 32,
        py::arg("scalar_bits") = 64, py::arg("region") = std::string(),
        py::arg("decomposed") = false, py::arg("compress") = false);
    // `constant/regionProperties` of a multi-region case: {family: [regions]}, in dict order.
    m.def(
        "openfoam_write_region_properties",
        [](const std::string& path, py::dict regions) {
            std::vector<meshioplusplus::OpenFoamRegionGroup> groups;
            for (auto item : regions) {
                meshioplusplus::OpenFoamRegionGroup group;
                group.mFamily = py::cast<std::string>(item.first);
                if (py::isinstance<py::str>(item.second))
                    throw py::type_error("each family needs a list of region names, not a string");
                for (auto name : py::cast<py::iterable>(item.second))
                    group.mRegions.push_back(py::cast<std::string>(name));
                groups.push_back(std::move(group));
            }
            core_nogil(
                [&] { return meshioplusplus::write_openfoam_region_properties(path, groups); });
        },
        py::arg("path"), py::arg("regions"));
    m.def(
        "openfoam_read_region_properties",
        [](const std::string& path) {
            py::dict out;
            for (const auto& group :
                 core_nogil([&] { return meshioplusplus::read_openfoam_region_properties(path); }))
                out[py::str(group.mFamily)] = group.mRegions;
            return out;
        },
        py::arg("path"));
    py::class_<meshioplusplus::OpenFoamSeriesWriter>(m, "OpenFoamSeriesWriter")
        .def(py::init([openfoam_info](const std::string& path, py::dict cell_tags,
                                      py::dict patch_types, bool binary, int label_bits,
                                      int scalar_bits, const std::string& region, bool compress) {
                 meshioplusplus::OpenFoamWriteOptions wopts;
                 wopts.mBinary = binary;
                 wopts.mLabelBits = label_bits;
                 wopts.mScalarBits = scalar_bits;
                 wopts.mCompress = compress;
                 return std::make_unique<meshioplusplus::OpenFoamSeriesWriter>(
                     path, openfoam_info(cell_tags, patch_types), wopts, region);
             }),
             py::arg("path"), py::arg("cell_tags") = py::dict(),
             py::arg("patch_types") = py::dict(), py::arg("binary") = false,
             py::arg("label_bits") = 32, py::arg("scalar_bits") = 64,
             py::arg("region") = std::string(), py::arg("compress") = false)
        .def(
            "write",
            [](meshioplusplus::OpenFoamSeriesWriter& rSelf, double time, py::object pymesh) {
                meshioplusplus_py::PyMeshRefs refs;
                rSelf.Write(time, meshioplusplus_py::py_to_mesh(pymesh, refs,
                                                                /*lenient_field_data=*/false,
                                                                /*allow_ragged=*/true));
            },
            py::arg("time"), py::arg("mesh"))
        .def("num_steps", &meshioplusplus::OpenFoamSeriesWriter::NumSteps)
        .def("finalize", &meshioplusplus::OpenFoamSeriesWriter::Finalize);

    // WKT (TIN) writer / reader (.wkt).
    core_def_write(m, "wkt_write", &meshioplusplus::write_wkt);
    core_def_read(m, "wkt_read", "wkt", &meshioplusplus::read_wkt);

    // The node-ordering registry, exported so tests/python/test_node_order.py can
    // pin it against its `_node_order.py` twin (the colormap_table precedent).
    m.def("node_order_table", []() {
        py::dict out;
        for (const auto& [format, type] : meshioplusplus::detail::node_order_keys()) {
            const meshioplusplus::detail::NodeOrder* order =
                meshioplusplus::detail::node_order(format, type);
            out[py::make_tuple(std::string(format), std::string(type))] =
                py::make_tuple(order->mToMeshio, order->mFromMeshio);
        }
        return out;
    });

    // Built-in colormap tables, exported so tests/python/test_colormap.py can pin the
    // C++ table against its `_colormap.py` twin byte for byte (the two copies
    // are both emitted by tools/gen_colormaps.py).
    m.def(
        "colormap_table",
        [](const std::string& name) {
            const std::uint8_t* table = meshioplusplus::detail::colormap_table(name);
            return py::bytes(reinterpret_cast<const char*>(table),
                             meshioplusplus::detail::kColormapSize * 3);
        },
        py::arg("name"));
    m.def("colormap_names", []() { return meshioplusplus::detail::colormap_names(); });

    // The inverse sRGB transfer function of every byte, as float32 bit patterns
    // (what a colormap byte becomes in glTF's linear COLOR_0), exported so
    // test_colormap.py can pin it against _colormap.SRGB_TO_LINEAR_BITS.
    m.def("srgb_to_linear_table", []() {
        const std::uint32_t* bits = meshioplusplus::detail::srgb_to_linear_bits();
        return std::vector<std::uint32_t>(bits, bits + meshioplusplus::detail::kColormapSize);
    });

    // glTF 2.0 writer (write-only; .glb binary or .gltf + .bin, chosen by the
    // suffix unless `container` says otherwise). Every option is passed by
    // keyword from gltf/__init__.py; see formats/gltf.hpp.
    m.def(
        "gltf_write",
        [](const std::string& path, py::object pymesh, const std::string& container,
           const std::string& up_axis, const std::string& normal_weight, bool normals, bool fields,
           bool recenter, bool by_region, bool unlit, double split_angle, double scale,
           const std::string& color_by, const std::optional<int>& component,
           const std::string& cmap, const std::optional<double>& vmin,
           const std::optional<double>& vmax, const std::string& nan_color) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::GltfWriteOptions options;
            options.mContainer = meshioplusplus::gltf_container_from_name(container);
            options.mUpAxis = meshioplusplus::gltf_up_axis_from_name(up_axis);
            options.mNormalWeight = meshioplusplus::sdf_weight_from_name(normal_weight);
            options.mNormals = normals;
            options.mFields = fields;
            options.mRecenter = recenter;
            options.mByRegion = by_region;
            options.mUnlit = unlit;
            options.mSplitAngle = split_angle;
            options.mScale = scale;
            options.mColorBy = color_by;
            options.mComponent = component;
            options.mCmap = cmap;
            options.mVMin = vmin;
            options.mVMax = vmax;
            options.mNanColor = nan_color;
            core_nogil([&] { return meshioplusplus::write_gltf(path, cpp, options); });
        },
        py::arg("path"), py::arg("mesh"), py::arg("container") = "auto",
        py::arg("up_axis") = "auto", py::arg("normal_weight") = "angle", py::arg("normals") = true,
        py::arg("fields") = true, py::arg("recenter") = true, py::arg("by_region") = true,
        py::arg("unlit") = true, py::arg("split_angle") = 30.0, py::arg("scale") = 1.0,
        py::arg("color_by") = "", py::arg("component") = std::nullopt, py::arg("cmap") = "viridis",
        py::arg("vmin") = std::nullopt, py::arg("vmax") = std::nullopt,
        py::arg("nan_color") = "#808080");

    // SVG writer (3D input renders the projected
    // skin — camera args appended AFTER the existing ones, the Python shim
    // passes everything positionally).
    m.def(
        "svg_write",
        [](const std::string& path, py::object pymesh, const std::string& float_fmt,
           const std::optional<std::string>& stroke_width, const std::optional<double>& image_width,
           const std::string& fill, const std::string& stroke, double azimuth, double elevation,
           double roll, const std::string& color_by, const std::optional<int>& component,
           const std::string& cmap, const std::optional<double>& vmin,
           const std::optional<double>& vmax, const std::string& nan_color, bool colorbar) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            core_nogil([&] {
                return meshioplusplus::write_svg(
                    path, cpp,
                    meshioplusplus::SvgWriteOptions{
                        float_fmt, stroke_width, image_width, fill, stroke,
                        meshioplusplus::DrawingView{azimuth, elevation, roll},
                        meshioplusplus::DrawingColoring{color_by, component, cmap, vmin, vmax,
                                                        nan_color, colorbar}});
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("float_fmt") = ".3f",
        py::arg("stroke_width") = std::nullopt, py::arg("image_width") = 100.0,
        py::arg("fill") = "#c8c5bd", py::arg("stroke") = "#000080", py::arg("azimuth") = 45.0,
        py::arg("elevation") = 35.264389682754654, py::arg("roll") = 0.0, py::arg("color_by") = "",
        py::arg("component") = std::nullopt, py::arg("cmap") = "viridis",
        py::arg("vmin") = std::nullopt, py::arg("vmax") = std::nullopt,
        py::arg("nan_color") = "#808080", py::arg("colorbar") = false);

    // TikZ writer (LaTeX; 3D input renders the
    // projected skin — camera args appended AFTER the existing ones).
    m.def(
        "tikz_write",
        [](const std::string& path, py::object pymesh, const std::string& float_fmt,
           bool standalone, const std::optional<std::string>& line_width, const std::string& fill,
           const std::string& draw, const std::optional<double>& scale, double azimuth,
           double elevation, double roll, const std::string& color_by,
           const std::optional<int>& component, const std::string& cmap,
           const std::optional<double>& vmin, const std::optional<double>& vmax,
           const std::string& nan_color, bool colorbar) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            core_nogil([&] {
                return meshioplusplus::write_tikz(
                    path, cpp,
                    meshioplusplus::TikzWriteOptions{
                        float_fmt, standalone, line_width, fill, draw, scale,
                        meshioplusplus::DrawingView{azimuth, elevation, roll},
                        meshioplusplus::DrawingColoring{color_by, component, cmap, vmin, vmax,
                                                        nan_color, colorbar}});
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("float_fmt") = ".6f",
        py::arg("standalone") = true, py::arg("line_width") = std::nullopt,
        py::arg("fill") = "gray!30", py::arg("draw") = "black", py::arg("scale") = std::nullopt,
        py::arg("azimuth") = 45.0, py::arg("elevation") = 35.264389682754654, py::arg("roll") = 0.0,
        py::arg("color_by") = "", py::arg("component") = std::nullopt, py::arg("cmap") = "viridis",
        py::arg("vmin") = std::nullopt, py::arg("vmax") = std::nullopt,
        py::arg("nan_color") = "gray", py::arg("colorbar") = false);

    // glTF reader: a general glTF 2.0 / GLB reader; `weld` merges the vertices
    // the writer split per smooth fan.
    m.def("gltf_read",
          guard_read("gltf",
                     [](const std::string& path, bool points_only, py::object arrays, bool weld,
                        int time_step) {
                         meshioplusplus::GltfReadOptions gopts;
                         gopts.mWeld = weld;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&, opts = core_read_options(points_only, arrays, time_step,
                                                                     py::none(), false)] {
                                 return meshioplusplus::read_gltf(path, gopts, opts);
                             }));
                     }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("weld") = false, py::arg("time_step") = 0);

    core_def_step_writer(
        py::class_<meshioplusplus::GltfSeriesWriter>(m, "GltfSeriesWriter")
            .def(py::init([](const std::string& path, const std::string& container,
                             const std::string& up_axis, bool recenter, double scale,
                             bool by_region, double split_angle, const std::string& normal_weight,
                             bool normals, bool fields) {
                     meshioplusplus::GltfWriteOptions opts;
                     opts.mContainer = meshioplusplus::gltf_container_from_name(container);
                     opts.mUpAxis = meshioplusplus::gltf_up_axis_from_name(up_axis);
                     opts.mRecenter = recenter;
                     opts.mScale = scale;
                     opts.mByRegion = by_region;
                     opts.mSplitAngle = split_angle;
                     opts.mNormalWeight = meshioplusplus::sdf_weight_from_name(normal_weight);
                     opts.mNormals = normals;
                     opts.mFields = fields;
                     return std::make_unique<meshioplusplus::GltfSeriesWriter>(path, opts);
                 }),
                 py::arg("path"), py::arg("container") = "auto", py::arg("up_axis") = "auto",
                 py::arg("recenter") = true, py::arg("scale") = 1.0, py::arg("by_region") = true,
                 py::arg("split_angle") = 30.0, py::arg("normal_weight") = "angle",
                 py::arg("normals") = true, py::arg("fields") = true));

    // SVG / TikZ drawing readers: only the structure the writers above emit, as a
    // planar (z = 0) mesh. `strict=False` is ReadOptions::mLenient: read a
    // drawing that lacks the meshio++ marker.
    m.def("svg_read",
          guard_read(
              "svg",
              [](const std::string& path, bool points_only, py::object arrays, bool strict) {
                  return meshioplusplus_py::mesh_to_py(core_nogil(
                      [&, opts = core_read_options(points_only, arrays, 0, py::none(), !strict)] {
                          return meshioplusplus::read_svg(path, opts);
                      }));
              }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("strict") = true);
    m.def("tikz_read",
          guard_read(
              "tikz",
              [](const std::string& path, bool points_only, py::object arrays, bool strict) {
                  return meshioplusplus_py::mesh_to_py(core_nogil(
                      [&, opts = core_read_options(points_only, arrays, 0, py::none(), !strict)] {
                          return meshioplusplus::read_tikz(path, opts);
                      }));
              }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("strict") = true);

    // PERMAS writer / reader (.post/.dato).
    core_def_write(m, "permas_write", &meshioplusplus::write_permas);
    core_def_read(m, "permas_read", "permas", &meshioplusplus::read_permas);

    // FLAC3D writer / reader (.f3grid, ascii + binary, common path).
    m.def("flac3d_write", [](const std::string& path, py::object pymesh,
                             const std::string& float_fmt, bool binary) {
        auto cpp_in = core_mesh_in(pymesh);
        [[maybe_unused]] auto& refs = cpp_in.mRefs;
        auto& cpp = cpp_in.mMesh;
        core_nogil([&] { return meshioplusplus::write_flac3d(path, cpp, float_fmt, binary); });
    });
    core_def_read(m, "flac3d_read", "flac3d", &meshioplusplus::read_flac3d);

    // FLUX .pf3 writer / reader.
    core_def_write(m, "flux_write", &meshioplusplus::write_flux);
    core_def_read(m, "flux_read", "flux", &meshioplusplus::read_flux);

    // Modulef Formatted Field (.mff), FLUX field (.dex), ANSYS Fluent
    // interpolation (.ip) -- field-only formats read/written as geometry-less
    // meshes (point_data carried by the normal conversion layer).
    core_def_write(m, "mff_write", &meshioplusplus::write_mff);
    core_def_read(m, "mff_read", "mff", &meshioplusplus::read_mff);
    core_def_write(m, "dex_write", &meshioplusplus::write_dex);
    core_def_read(m, "dex_read", "dex", &meshioplusplus::read_dex);
    core_def_write(m, "ip_write", &meshioplusplus::write_ip);
    core_def_read(m, "ip_read", "ip", &meshioplusplus::read_ip);

    // COMSOL .mphtxt writer / reader.
    core_def_write(m, "mphtxt_write", &meshioplusplus::write_mphtxt);
    core_def_read(m, "mphtxt_read", "mphtxt", &meshioplusplus::read_mphtxt);
    core_def_write(m, "mphbin_write", &meshioplusplus::write_mphbin);
    core_def_read(m, "mphbin_read", "mphbin", &meshioplusplus::read_mphbin);

    // FreeFem++ writer / reader (.msh).
    core_def_write(m, "freefem_write", &meshioplusplus::write_freefem);
    core_def_read(m, "freefem_read", "freefem", &meshioplusplus::read_freefem);

    // GiD postprocess writer, on a vendored gidpost (write-only -- gidpost
    // has no read functions at all). `mode` is one of "auto"/"ascii"/
    // "binary"/"hdf5", the flat-binding spelling of GidMode.
    m.def(
        "gid_write",
        [](const std::string& path, py::object pymesh, const std::string& mode,
           const std::string& analysis_name, double step) {
            meshioplusplus_py::PyMeshRefs refs;
            const meshioplusplus::Mesh cpp = meshioplusplus_py::py_to_mesh(pymesh, refs);
            const auto gid_mode = meshioplusplus::gid_mode_from_name(mode);
            core_nogil([&] {
                return meshioplusplus::write_gid(path, cpp, gid_mode, analysis_name, step);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("mode") = "auto",
        py::arg("analysis_name") = "meshio++", py::arg("step") = 1.0);
    // GiD multi-step writer. Python's sequence engine (`_sequence.py`) is a
    // separate pure-Python implementation, not a shim over the C++ one, so it
    // cannot reach `sequence_to_timeseries`' own gid branch and needs this.
    // `next_step()` returns `(time, mesh)` or None when exhausted -- pull, not
    // push, so a generator drives it and only one mesh is ever alive.
    m.def(
        "gid_write_series",
        [](const std::string& path, const py::function& next_step, const std::string& mode,
           const std::string& analysis_name) {
            // The mesh py_to_mesh builds borrows the arrays its refs hold.
            // write_gid_series writes a step after this callback returns and
            // then keeps it as the previous mesh to compare the next step
            // with, so the refs of the current and the previous step both
            // outlive the callback (a local here freed an array the generator
            // held no other reference to before it was written).
            meshioplusplus_py::PyMeshRefs refs_prev, refs_cur;
            const auto gid_mode = meshioplusplus::gid_mode_from_name(mode);
            core_nogil([&] {
                return meshioplusplus::write_gid_series(
                    path,
                    [&](std::size_t, double& time, meshioplusplus::Mesh& mesh) {
                        // Back into Python from under the library lock: take the GIL.
                        py::gil_scoped_acquire gil;
                        py::object item = next_step();
                        if (item.is_none())
                            return false;
                        auto pair = item.cast<py::tuple>();
                        time = pair[0].cast<double>();
                        meshioplusplus_py::PyMeshRefs refs;
                        mesh = meshioplusplus_py::py_to_mesh(pair[1], refs);
                        refs_prev = std::move(refs_cur);
                        refs_cur = std::move(refs);
                        return true;
                    },
                    gid_mode, analysis_name);
            });
        },
        py::arg("path"), py::arg("next_step"), py::arg("mode") = "auto",
        py::arg("analysis_name") = "meshio++");
    // GiD postprocess reader. Needs no gidpost (that library is write-only),
    // so it is available in builds that cannot write the format at all.
    m.def("gid_read",
          guard_read("gid",
                     [](const std::string& path, int time_step) {
                         meshioplusplus::ReadOptions opts;
                         opts.mTimeStep = time_step;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_gid(path, opts); }));
                     }),
          py::arg("path"), py::arg("time_step") = 0);

    // MFM (Modulef Formatted Mesh) writer / reader (.mfm).
    m.def("mfm_write",
          [](const std::string& path, py::object pymesh, const std::string& float_fmt) {
              auto cpp_in = core_mesh_in(pymesh);
              [[maybe_unused]] auto& refs = cpp_in.mRefs;
              auto& cpp = cpp_in.mMesh;
              core_nogil([&] { return meshioplusplus::write_mfm(path, cpp, float_fmt); });
          });
    core_def_read(m, "mfm_read", "mfm", &meshioplusplus::read_mfm);

    // Region-backed sets/data conversions accept ragged geometry unchanged.
    m.def(
        "sets_to_data",
        [](py::object mesh, const std::string& location, const std::optional<std::string>& name,
           const std::string& join, const std::vector<std::string>& order) {
            meshioplusplus_py::PyMeshRefs refs;
            auto cpp = meshioplusplus_py::py_to_mesh(mesh, refs, true, true);
            return meshioplusplus_py::mesh_to_py(core_nogil([&] {
                return meshioplusplus::sets_to_data(
                    cpp, meshioplusplus::data_location_from_name(location), name, join, order);
            }));
        },
        py::arg("mesh"), py::arg("location"), py::arg("name") = py::none(), py::arg("join") = "-",
        py::arg("order") = std::vector<std::string>{});
    m.def(
        "data_to_sets",
        [](py::object mesh, const std::string& location, const std::string& key) {
            meshioplusplus_py::PyMeshRefs refs;
            auto cpp = meshioplusplus_py::py_to_mesh(mesh, refs, true, true);
            return meshioplusplus_py::mesh_to_py(core_nogil([&] {
                return meshioplusplus::data_to_sets(
                    cpp, meshioplusplus::data_location_from_name(location), key);
            }));
        },
        py::arg("mesh"), py::arg("location"), py::arg("key"));
    // Netgen's periodic arrays are numeric field data in the native Mesh. The
    // Python API keeps its historical mesh.info representation at this boundary.
    m.def("netgen_write",
          [](const std::string& path, py::object pymesh, const std::string& float_fmt) {
              auto cpp_in = core_mesh_in(pymesh);
              [[maybe_unused]] auto& refs = cpp_in.mRefs;
              auto& cpp = cpp_in.mMesh;
              const py::object info_obj = pymesh.attr("info");
              if (py::isinstance<py::dict>(info_obj)) {
                  const py::dict info = info_obj.cast<py::dict>();
                  for (const char* key : {"netgen:identifications", "netgen:identificationtypes"})
                      if (info.contains(key) && !info[key].is_none())
                          cpp.AddFieldData(
                              key, meshioplusplus_py::view_from_numpy(
                                       meshioplusplus_py::ensure_contiguous(info[key], refs)));
              }
              core_nogil([&] { return meshioplusplus::write_netgen(path, cpp, float_fmt); });
          });
    m.def("netgen_read", guard_read("netgen", [](const std::string& path) {
              py::object mesh = meshioplusplus_py::mesh_to_py(
                  core_nogil([&] { return meshioplusplus::read_netgen(path); }));
              py::dict fields = mesh.attr("field_data").cast<py::dict>();
              py::dict info;
              for (const char* key : {"netgen:identifications", "netgen:identificationtypes"})
                  if (fields.contains(key)) {
                      info[key] = fields[key];
                      fields.attr("pop")(key);
                  }
              if (!info.empty())
                  mesh.attr("info") = info;
              return mesh;
          }));

    // Provenance bridge (v10.16.0): keeps Python's `_provenance.scope` and the
    // C++ writers' `detail::ProvenanceScope` reading from the SAME thread-local
    // state, so a scope opened from Python is honoured by every `_core.<fmt>_write`
    // call -- without this, opting in from Python would silently produce Off-mode
    // output for every C++-backed writer (~40 of the 44 formats), since C++'s own
    // thread-local state is otherwise never told Python opened anything.
    //
    // A thread-local stack of owned scopes on this side mirrors Python's own list-
    // based stack one-for-one: `push` constructs and keeps one alive, `pop`
    // destroys the most recently pushed one (LIFO), which is what makes nesting
    // work identically to a plain `ProvenanceScope` used directly from C++.
    m.def("provenance_scope_push", [](int mode, py::dict record) {
        using meshioplusplus::detail::ProvenanceMode;
        using meshioplusplus::detail::ProvenanceNote;
        using meshioplusplus::detail::ProvenanceRecord;
        ProvenanceRecord rec;
        auto get_str = [&](const char* key) -> std::string {
            return record.contains(key) ? py::cast<std::string>(record[key]) : std::string();
        };
        rec.mSourcePath = get_str("source_path");
        rec.mSourceFormat = get_str("source_format");
        rec.mTargetFormat = get_str("target_format");
        rec.mEncoding = get_str("encoding");
        rec.mCodec = get_str("codec");
        rec.mFloatFormat = get_str("float_format");
        rec.mTimestamp = get_str("timestamp");
        if (record.contains("operations"))
            for (auto op : record["operations"])
                rec.mOperations.push_back(py::cast<std::string>(op));
        if (record.contains("notes"))
            for (auto n : record["notes"]) {
                auto pair = py::cast<py::tuple>(n);
                rec.mNotes.push_back(
                    ProvenanceNote{py::cast<std::string>(pair[0]), py::cast<std::string>(pair[1])});
            }
        meshioplusplus_py::provenance_scope_stack().push_back(
            std::make_unique<meshioplusplus::detail::ProvenanceScope>(
                static_cast<ProvenanceMode>(mode), std::move(rec)));
    });
    m.def("provenance_scope_pop", []() {
        auto& stack = meshioplusplus_py::provenance_scope_stack();
        if (!stack.empty())
            stack.pop_back();
    });
    m.def("provenance_note", [](const std::string& category, const std::string& detail) {
        meshioplusplus::detail::provenance_note(category, detail);
    });
    m.def("provenance_set_source", [](const std::string& path, const std::string& format) {
        meshioplusplus::detail::provenance_set_source(path, format);
    });
    m.def("provenance_set_target", [](const std::string& format, const std::string& encoding,
                                      const std::string& codec, const std::string& float_format) {
        meshioplusplus::detail::provenance_set_target(format, encoding, codec, float_format);
    });
    m.def("provenance_add_operation", [](const std::string& rendered) {
        meshioplusplus::detail::provenance_add_operation(rendered);
    });
    m.def("provenance_current_mode",
          []() { return static_cast<int>(meshioplusplus::detail::current_provenance_mode()); });
    m.def("provenance_begin_write", []() { meshioplusplus::detail::provenance_begin_write(); });
    m.def("provenance_default_mode",
          []() { return static_cast<int>(meshioplusplus::detail::default_provenance_mode()); });
    m.def("provenance_set_default_mode", [](int mode) {
        if (mode < 0 || mode > 2)
            throw std::invalid_argument("meshio++: unknown provenance mode " +
                                        std::to_string(mode));
        meshioplusplus::detail::set_default_provenance_mode(
            static_cast<meshioplusplus::detail::ProvenanceMode>(mode));
    });
    m.def("provenance_current_record", []() {
        const auto& rec = meshioplusplus::detail::current_provenance();
        py::dict out;
        out["source_path"] = rec.mSourcePath;
        out["source_format"] = rec.mSourceFormat;
        out["target_format"] = rec.mTargetFormat;
        out["encoding"] = rec.mEncoding;
        out["codec"] = rec.mCodec;
        out["float_format"] = rec.mFloatFormat;
        out["timestamp"] = rec.mTimestamp;
        out["operations"] = rec.mOperations;
        py::list notes;
        for (const auto& n : rec.mNotes)
            notes.append(py::make_tuple(n.mCategory, n.mDetail));
        out["notes"] = notes;
        return out;
    });
    m.def(
        "read_provenance_lines",
        [](const std::string& path, std::size_t max_bytes) {
            auto r = core_nogil(
                [&] { return meshioplusplus::detail::read_provenance_lines(path, max_bytes); });
            return py::make_tuple(r.mLines, r.mRecognised);
        },
        py::arg("path"), py::arg("max_bytes") = 8192);
    m.def("provenance_lines", [](int tier) {
        return meshioplusplus::detail::provenance_lines(
            static_cast<meshioplusplus::detail::SlotTier>(tier));
    });
    m.def(
        "sides_to_cells",
        [](py::handle pymesh, const std::string& region) {
            meshioplusplus_py::PyMeshRefs refs;
            auto m = meshioplusplus_py::py_to_mesh(pymesh, refs, /*lenient_field_data=*/true,
                                                   /*allow_ragged=*/true);
            meshioplusplus::SidesToCellsOptions opts;
            opts.mRegion = region;
            auto res = core_nogil([&] { return meshioplusplus::sides_to_cells(m, opts); });
            py::dict report;
            report["num_facets"] = res.mNumFacets;
            report["warnings"] = res.mWarnings;
            return py::make_tuple(meshioplusplus_py::mesh_to_py(std::move(res.mMesh)),
                                  std::move(report));
        },
        py::arg("mesh"), py::arg("region") = "");
    m.def(
        "cells_to_sides",
        [](py::handle pymesh, const std::string& region_name, bool drop_facet_blocks) {
            meshioplusplus_py::PyMeshRefs refs;
            auto m = meshioplusplus_py::py_to_mesh(pymesh, refs, /*lenient_field_data=*/true,
                                                   /*allow_ragged=*/true);
            meshioplusplus::CellsToSidesOptions opts;
            opts.mRegionName = region_name;
            opts.mDropFacetBlocks = drop_facet_blocks;
            auto res = core_nogil([&] { return meshioplusplus::cells_to_sides(m, opts); });
            py::dict report;
            report["num_sides"] = res.mNumSides;
            report["warnings"] = res.mWarnings;
            return py::make_tuple(meshioplusplus_py::mesh_to_py(std::move(res.mMesh)),
                                  std::move(report));
        },
        py::arg("mesh"), py::arg("region_name") = "", py::arg("drop_facet_blocks") = false);
    m.def(
        "ip_to_points",
        [](py::handle pymesh, const std::vector<std::string>& arrays, bool drop_source) {
            meshioplusplus_py::PyMeshRefs refs;
            auto m = meshioplusplus_py::py_to_mesh(pymesh, refs, /*lenient_field_data=*/true,
                                                   /*allow_ragged=*/true);
            meshioplusplus::IpToPointsOptions opts;
            opts.mArrays = arrays;
            opts.mDropSource = drop_source;
            auto res = core_nogil([&] { return meshioplusplus::ip_to_points(m, opts); });
            py::dict report;
            report["converted"] = res.mConverted;
            report["warnings"] = res.mWarnings;
            return py::make_tuple(meshioplusplus_py::mesh_to_py(std::move(res.mMesh)),
                                  std::move(report));
        },
        py::arg("mesh"), py::arg("arrays") = std::vector<std::string>{},
        py::arg("drop_source") = false);
    m.def(
        "ip_to_cells",
        [](py::handle pymesh, const std::vector<std::string>& arrays, bool drop_metadata) {
            meshioplusplus_py::PyMeshRefs refs;
            auto m = meshioplusplus_py::py_to_mesh(pymesh, refs, /*lenient_field_data=*/true,
                                                   /*allow_ragged=*/true);
            meshioplusplus::IpToCellsOptions opts;
            opts.mArrays = arrays;
            opts.mDropMetadata = drop_metadata;
            auto res = core_nogil([&] { return meshioplusplus::ip_to_cells(m, opts); });
            py::dict report;
            report["converted"] = res.mConverted;
            report["warnings"] = res.mWarnings;
            return py::make_tuple(meshioplusplus_py::mesh_to_py(std::move(res.mMesh)),
                                  std::move(report));
        },
        py::arg("mesh"), py::arg("arrays") = std::vector<std::string>{},
        py::arg("drop_metadata") = true);
    m.def(
        "points_to_ip",
        [](py::handle pymesh, const std::vector<std::string>& arrays, std::int64_t rule_id,
           bool drop_source) {
            meshioplusplus_py::PyMeshRefs refs;
            auto m = meshioplusplus_py::py_to_mesh(pymesh, refs, /*lenient_field_data=*/true,
                                                   /*allow_ragged=*/true);
            meshioplusplus::PointsToIpOptions opts;
            opts.mArrays = arrays;
            opts.mRuleId = rule_id;
            opts.mDropSource = drop_source;
            auto res = core_nogil([&] { return meshioplusplus::points_to_ip(m, opts); });
            py::dict report;
            report["converted"] = res.mConverted;
            report["warnings"] = res.mWarnings;
            return py::make_tuple(meshioplusplus_py::mesh_to_py(std::move(res.mMesh)),
                                  std::move(report));
        },
        py::arg("mesh"), py::arg("arrays") = std::vector<std::string>{}, py::arg("rule_id") = 2,
        py::arg("drop_source") = false);
}
