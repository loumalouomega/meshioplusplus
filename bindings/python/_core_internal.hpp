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
#pragma once

/**
 * @file bindings/python/_core_internal.hpp
 * @brief What the units of the `_core` extension share: the conversions, the GIL
 * and progress handling and the `core_def_*` helpers that bind a family of functions.
 *
 * Not installed. `_core.cpp` makes the module and calls the `bind_core_*` functions
 * in the order their bindings had when they were one file: a signature in a
 * docstring names a class only after it is registered.
 */

// System includes
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

// External includes
#include <pybind11/pybind11.h>

// Project includes
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/read_guard.hpp"
#include "meshioplusplus/formats/cad_json.hpp"
#include "meshioplusplus/progress.hpp"
#include "meshioplusplus/formats/mdpa.hpp"
#include "meshioplusplus/formats/pvtu.hpp"
#include "meshioplusplus/operations/render.hpp"
#include "meshioplusplus/operations/region_ops.hpp"
#include "meshioplusplus/operations/mesh_operator.hpp"
#include "meshioplusplus/operations/modal_decomposition.hpp"
#include "meshioplusplus/operations/cast_rays.hpp"
#include "meshioplusplus/operations/decimate.hpp"
#include "meshioplusplus/operations/quality.hpp"
#include "meshioplusplus/operations/deviation.hpp"
#include "meshioplusplus/operations/mmg.hpp"
#include "meshioplusplus/operations/repair_step.hpp"
#include "meshioplusplus/operations/sdf.hpp"
#include "meshioplusplus/operations/adapt_volume.hpp"
#include "meshioplusplus/read_options.hpp"
#include "np_conversions.hpp"

namespace py = pybind11;

namespace meshioplusplus_py {

/**
 * @brief The thread-local stack of open provenance scopes bridged in from
 * Python (see `_provenance.scope` and the `provenance_scope_push`/`_pop`
 * bindings in _core_provenance.cpp).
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

meshioplusplus::RegionSelector core_region_selector(py::handle h,
                                                    meshioplusplus::RegionKind DefaultKind);

/** @brief `ghosts=` keyword -> `GhostPolicy` (`"keep"` / `"drop"`; anything else is a ValueError).
 */
inline meshioplusplus::GhostPolicy core_ghost_policy(const std::string& rGhosts) {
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

inline thread_local CorePyProgressSlot gCorePyProgress;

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
py::dict core_operator_to_py(const meshioplusplus::MeshOperatorResult& rOperator);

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
inline CoreMeshIn core_mesh_in(py::handle pymesh, bool allow_ragged = false,
                               bool lenient_field_data = false) {
    return CoreMeshIn(pymesh, allow_ragged, lenient_field_data);
}

/// The steps of a sequence read by a Python callable, `read(index) -> mesh`.
/// The core calls it with the GIL released, one step at a time.
meshioplusplus::SnapshotSource core_snapshots(const std::vector<double>& rTimes, py::function Read);

// --------------------------------------------------------------------------
// The software rasterizer (operations/render.hpp). Options travel as dicts
// with snake_case keys, the names of the Python API; an unknown key is an
// error naming the ones that exist, so a typo never silently does nothing.
// --------------------------------------------------------------------------

meshioplusplus::RenderColor render_py_color(py::handle h, const char* pKey);

void render_py_unknown(const py::dict& rD, const std::vector<std::string>& rKnown,
                       const char* pWhat);

meshioplusplus::RenderOptions render_py_options(const py::dict& rD);

meshioplusplus::TextOptions render_py_text(const py::dict& rD);

meshioplusplus::SnapshotOptions render_py_snapshot(const py::dict& rD);

// A frame from an (H, W, 4) uint8 array (C-contiguous after the cast).
meshioplusplus::Frame render_py_frame(
    py::array_t<std::uint8_t, py::array::c_style | py::array::forcecast> rImage,
    const std::vector<std::string>& rNotes);

py::dict render_py_result(meshioplusplus::Frame&& rFrame);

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
                                              const std::string& rGhosts = "keep");

/** @brief `--codec` / `compression=` name -> VtkCodec. */
meshioplusplus::detail::VtkCodec core_codec_from_name(const std::string& rName);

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
py::dict core_metadata_to_py(const meshioplusplus::MeshMetadata& rMeta);

// --- MdpaInfo <-> dict ------------------------------------------------------
// The MDPA side channel crosses as plain dicts/lists of numpy arrays: nothing
// here has a Python class of its own, and the pure-Python reference keeps its
// own (different) misc_data shape, which this deliberately does not imitate.

py::dict core_mdpa_value_to_py(const meshioplusplus::PropertyValue& rValue);

meshioplusplus::PropertyValue core_mdpa_value_from_py(py::handle rObj);

inline py::list core_mdpa_values_to_py(const std::vector<meshioplusplus::PropertyValue>& rValues) {
    py::list out;
    for (const auto& v : rValues)
        out.append(core_mdpa_value_to_py(v));
    return out;
}

inline std::vector<meshioplusplus::PropertyValue> core_mdpa_values_from_py(py::handle rObj) {
    std::vector<meshioplusplus::PropertyValue> out;
    if (!rObj.is_none())
        for (py::handle v : py::cast<py::sequence>(rObj))
            out.push_back(core_mdpa_value_from_py(v));
    return out;
}

inline py::array core_mdpa_ids_to_py(const std::vector<std::int64_t>& rIds) {
    return py::array_t<std::int64_t>(static_cast<py::ssize_t>(rIds.size()), rIds.data());
}

inline std::vector<std::int64_t> core_mdpa_ids_from_py(py::handle rObj) {
    if (rObj.is_none())
        return {};
    const auto arr =
        py::cast<py::array_t<std::int64_t, py::array::c_style | py::array::forcecast>>(rObj);
    return std::vector<std::int64_t>(arr.data(), arr.data() + arr.size());
}

/// `d.get(key)` as a handle, `None` when absent.
inline py::object core_dict_get(const py::dict& rDict, const char* pKey) {
    return rDict.contains(pKey) ? py::object(rDict[pKey]) : py::object(py::none());
}

py::dict core_mdpa_info_to_py(const meshioplusplus::MdpaInfo& rInfo);

meshioplusplus::MdpaInfo core_mdpa_info_from_py(const py::dict& rInfo);

// ---------------------------------------------------------------------------
// BrepInfo <-> `mesh.info["brep"]` (see meshioplusplus/cad_json/_cad_json.py
// for the dict layout; both engines build it the same way).
// ---------------------------------------------------------------------------

[[noreturn]] inline void core_brep_bad(const std::string& rWhat) {
    throw py::value_error("mesh.info['brep']: " + rWhat);
}

inline py::object core_brep_key(py::handle d, const char* pKey) {
    if (!py::isinstance<py::dict>(d) || !d.cast<py::dict>().contains(pKey))
        core_brep_bad(std::string("missing '") + pKey + "'");
    return d.cast<py::dict>()[pKey];
}

inline meshioplusplus::NDArray core_brep_doubles(py::handle a, const char* pWhat) {
    auto arr = py::array_t<double, py::array::c_style | py::array::forcecast>::ensure(a);
    if (!arr)
        core_brep_bad(std::string("'") + pWhat + "' is not numeric");
    meshioplusplus::NDArray out = meshioplusplus_py::view_from_numpy(arr);
    out.MakeOwned();
    return out;
}

inline meshioplusplus::NDArray core_brep_ints(py::handle a, const char* pWhat) {
    auto src = py::array::ensure(a);
    if (!src || (src.size() && src.dtype().kind() != 'i' && src.dtype().kind() != 'u'))
        core_brep_bad(std::string("'") + pWhat + "' is not integer");
    auto arr = py::array_t<std::int64_t, py::array::c_style | py::array::forcecast>::ensure(src);
    meshioplusplus::NDArray out = meshioplusplus_py::view_from_numpy(arr);
    out.MakeOwned();
    return out;
}

inline std::vector<double> core_brep_vector(py::handle a, const char* pWhat) {
    const meshioplusplus::NDArray v = core_brep_doubles(a, pWhat);
    return std::vector<double>(v.As<double>(), v.As<double>() + v.Size());
}

inline py::array core_brep_array(const std::vector<double>& rV) {
    return py::array_t<double>(static_cast<py::ssize_t>(rV.size()), rV.data());
}

py::dict core_brep_curve_to_py(meshioplusplus::BrepCurve&& rC);

meshioplusplus::BrepCurve core_brep_curve_from_py(py::handle d);

py::list core_brep_trims_to_py(std::vector<meshioplusplus::BrepTrim>&& rTrims);

std::vector<meshioplusplus::BrepTrim> core_brep_trims_from_py(py::handle l);

py::list core_brep_refs_to_py(std::vector<meshioplusplus::BrepRef>&& rRefs);

std::vector<meshioplusplus::BrepRef> core_brep_refs_from_py(py::handle l);

py::dict core_brep_to_py(meshioplusplus::BrepInfo&& rInfo);

meshioplusplus::BrepInfo core_brep_from_py(py::handle obj);

// Sampling options, checked here so a bad one is a ValueError, as in Python.
meshioplusplus::CadJsonReadOptions core_brep_options(int Subdivisions, int TrimSamples, bool Edges,
                                                     bool Trim);

// Attach a B-rep to a Python mesh as `info["brep"]`.
inline void core_attach_brep(py::object& rPyMesh, meshioplusplus::BrepInfo&& rInfo) {
    py::object existing = rPyMesh.attr("info");
    py::dict d = existing.is_none() ? py::dict() : py::dict(existing);
    d["brep"] = core_brep_to_py(std::move(rInfo));
    rPyMesh.attr("info") = std::move(d);
}

/// The shared MMG parameters from the dict the Python wrappers build (roadmap 3.2).
meshioplusplus::MmgParameters py_mmg_parameters(const py::dict& rP, std::size_t NumPoints,
                                                const char* pOp);

/// One quality metric's summary as `compute_quality` reports it: min, max,
/// mean, count and the histogram's bins.
py::dict core_metric_summary_dict(const meshioplusplus::QualityMetricSummary& rS);

// adapt_volume's options from the keyword dictionary the Python layer
// builds (every key optional, the C++ defaults otherwise); shared by
// `adapt_volume` and `octree_mesh(post_adapt=True)`.
meshioplusplus::AdaptVolumeOptions core_adapt_volume_options(const py::dict& rOpts);

// adapt_volume's report, every field but the mesh.
py::dict core_adapt_volume_report(const meshioplusplus::AdaptVolumeResult& rR);

/// A quality report's counts and per-metric summaries, into @p rOut.
inline void core_quality_dict(py::dict& rOut, const meshioplusplus::QualityReport& rRep) {
    rOut["num_cells"] = rRep.mNumCells;
    rOut["num_inverted"] = rRep.mNumInverted;
    rOut["num_degenerate"] = rRep.mNumDegenerate;
    py::dict metrics;
    for (const auto& entry : rRep.mMetrics)
        metrics[py::str(entry.first)] = core_metric_summary_dict(entry.second);
    rOut["metrics"] = metrics;
}

/// An MMG operation's report as a dict.
py::dict py_mmg_report(const meshioplusplus::MmgReport& rR);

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
                           double MaxWindingWork);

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
py::dict core_deviation_dict(meshioplusplus::DeviationResult&& rR);

// A CastRaysResult as the dict `cast_rays` and `SurfaceQuery.cast_rays` return.
py::dict core_cast_rays_dict(const meshioplusplus::CastRaysResult& r, bool all_hits);

// The (N, 3) ray origins and the (3,) or (N, 3) directions, flattened.
std::pair<std::vector<double>, std::vector<double>> core_ray_arrays(
    const py::array_t<double, py::array::c_style | py::array::forcecast>& origins,
    const py::array_t<double, py::array::c_style | py::array::forcecast>& directions);

/// Exports of arrays and ragged blocks over the Arrow PyCapsule interface.
void core_def_arrow(py::module_& m);

void bind_core_mesh(py::module_& m);
void bind_core_ops_topology(py::module_& m);
void bind_core_ops_generate(py::module_& m);
void bind_core_ops_remesh(py::module_& m);
void bind_core_ops_surface(py::module_& m);
void bind_core_ops_graph(py::module_& m);
void bind_core_ops_fields(py::module_& m);
void bind_core_ops_data(py::module_& m);
void bind_core_formats_a(py::module_& m);
void bind_core_formats_b(py::module_& m);
void bind_core_provenance(py::module_& m);
void bind_core_mcp(py::module_& m);

}  // namespace meshioplusplus_py
