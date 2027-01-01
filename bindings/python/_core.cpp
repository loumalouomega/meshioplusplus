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

// The `_core` extension module: its flags, exceptions and progress context. The
// bindings are in the _core_*.cpp units beside it.
#include <cmath>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

// External includes
#include <pybind11/pybind11.h>

// Project includes
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/version.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/operations/cut.hpp"
#include "meshioplusplus/operations/tetrahedralize.hpp"
#include "meshioplusplus/operations/mmg.hpp"
#include "meshioplusplus/parallel.hpp"
#include "_core_internal.hpp"

/// Raises `pType` with a message that may quote bytes of a damaged file:
/// what is not UTF-8 in it is replaced, where `PyErr_SetString` would raise a
/// UnicodeDecodeError instead.
static void core_set_error(PyObject* pType, const char* pMessage) {
    const auto text = py::reinterpret_steal<py::object>(
        PyUnicode_DecodeUTF8(pMessage, static_cast<Py_ssize_t>(std::strlen(pMessage)), "replace"));
    if (text)
        PyErr_SetObject(pType, text.ptr());
}

PYBIND11_MODULE(_core, m, py::mod_gil_not_used()) {
    using namespace meshioplusplus_py;  // the helpers, and bind_core_*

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
    m.attr("__has_json__") = true;  // every build has the settings parser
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
            core_set_error(exc.ptr(), e.what());
        } catch (const meshioplusplus::WriteError& e) {
            py::object exc = py::module_::import("meshioplusplus").attr("WriteError");
            core_set_error(exc.ptr(), e.what());
        } catch (const meshioplusplus::Unsupported& e) {
            // An operation's recognised decline: core_op_declined's signal.
            core_set_error(PyExc_NotImplementedError, e.what());
        } catch (const meshioplusplus::CancelledError& e) {
            if (!PyErr_Occurred()) {
                py::object exc = py::module_::import("meshioplusplus").attr("CancelledError");
                core_set_error(exc.ptr(), e.what());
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

    bind_core_mesh(m);
    bind_core_ops_topology(m);
    bind_core_ops_generate(m);
    bind_core_ops_remesh(m);
    bind_core_ops_surface(m);
    bind_core_ops_graph(m);
    bind_core_ops_fields(m);
    bind_core_ops_data(m);
    bind_core_formats_a(m);
    bind_core_formats_b(m);
    bind_core_provenance(m);
    bind_core_mcp(m);
}
