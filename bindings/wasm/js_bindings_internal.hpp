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
#pragma once

/**
 * @file js_bindings_internal.hpp
 * @brief What the units of the embind bindings share: the conversions between JS
 *        values and meshes, the checks of an options object and the error wrapper.
 *
 * Not installed. `js_bindings.cpp` holds the one `EMSCRIPTEN_BINDINGS` block, which
 * calls each unit's `init_js_*`: a block per unit would run only if the linker kept
 * the unit.
 */
// System includes
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include <string>
#include <type_traits>
#include <vector>

// External includes
#include <emscripten/bind.h>
#include <emscripten/em_asm.h>
#include <emscripten/val.h>

// Project includes
#include "meshioplusplus/brep.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/formats/med.hpp"
#include "meshioplusplus/operations/partition.hpp"
#include "meshioplusplus/write_options.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "meshioplusplus/operations/sdf.hpp"
#include "meshioplusplus/read_options.hpp"
#include "meshioplusplus/registry.hpp"

using emscripten::val;

// A size crosses to JS and back as a Number, never as a `std::size_t`: a 64-bit
// build (`-m64`) would pass that one as a BigInt, which no typed-array
// constructor, `for` loop or existing caller takes. `js_num` and `js_size` are
// the two directions; a binding that forgets them fails to compile, in the
// 32-bit build as well.
template <>
struct emscripten::internal::TypeID<std::size_t> {
    template <class T = std::size_t>
    static constexpr TYPEID get() {
        static_assert(!std::is_same_v<T, std::size_t>,
                      "a std::size_t crosses the JS boundary: use js_num() or js_size()");
        return nullptr;
    }
};

namespace meshioplusplus_js {

inline double js_num(std::size_t Value) {
    return static_cast<double>(Value);
}

inline std::size_t js_size(const val& rValue) {
    return static_cast<std::size_t>(rValue.as<double>());
}

using meshioplusplus::DType;

using meshioplusplus::Mesh;

using meshioplusplus::NDArray;

// ---------------------------------------------------------------------
// Typed-array helpers: copy a C++ buffer into a genuinely JS-owned typed
// array (a transient emscripten::typed_memory_view over Module memory is
// only valid for the duration of this call; `.set()` copies it into `arr`'s
// own backing store immediately, so the returned val outlives the view).
// ---------------------------------------------------------------------
inline val float64_array_from(const double* pData, std::size_t n) {
    val arr = val::global("Float64Array").new_(js_num(n));
    arr.call<void>("set", val(emscripten::typed_memory_view(n, pData)));
    return arr;
}

inline val int32_array_from(const std::int32_t* pData, std::size_t n) {
    val arr = val::global("Int32Array").new_(js_num(n));
    arr.call<void>("set", val(emscripten::typed_memory_view(n, pData)));
    return arr;
}

inline std::size_t cols_of(const NDArray& rA) {
    return rA.Shape().size() >= 2 ? rA.Shape()[1] : 1;
}

// Any-dtype NDArray -> Float64Array (upcasts ints / lower-precision floats;
// every point/data array in the JS API is double-precision for simplicity).
val ndarray_to_float64_array(const NDArray& rA);

// Integer-dtype NDArray (mesh connectivity, always Int64 in the C++ core) ->
// Int32Array. Node/point counts for any mesh a browser can reasonably handle
// fit comfortably in 32 bits; Int32Array is far more JS-ergonomic than
// BigInt64Array for typical mesh-processing consumer code. Throws by value
// (rather than silently wrapping) if a source element does not survive the
// narrowing round-trip -- the round-trip check (cast down, cast back up,
// compare) catches overflow for both signed and unsigned source dtypes
// without a dtype-specific range comparison.
val ndarray_to_int32_array(const NDArray& rA);

// dtype -> the JS typed-array constructor name it round-trips through
// unchanged. WASM_BIGINT (on by default since Emscripten's embind bridges
// int64_t/uint64_t to/from JS `bigint` natively) is what makes the Int64/
// UInt64 rows below possible; see doc/wasm.md's "Data arrays" section.
const char* js_typed_array_ctor(DType dt);

// Any-dtype NDArray -> the JS typed-array class matching its dtype exactly
// (see `js_typed_array_ctor`), used for point_data/cell_data/field_data:
// unlike `ndarray_to_float64_array`, the dtype crosses the boundary as-is
// rather than upcasting to double (roadmap §1 "WASM parity": dtype carry).
inline val ndarray_to_typed_array(const NDArray& rA) {
    return meshioplusplus::detail::dispatch_dtype(rA.Dtype(), [&]<class T>() -> val {
        val arr = val::global(js_typed_array_ctor(rA.Dtype())).new_(js_num(rA.Size()));
        arr.call<void>("set", val(emscripten::typed_memory_view(rA.Size(), rA.As<T>())));
        return arr;
    });
}

// Per-input-block index maps (`std::vector<NDArray>`, one entry per block,
// each Int64 shape `(num_cells_in_block,)`) -> a JS array of Int32Array, for
// the `returnMaps` option every op below that prunes/renumbers cells offers.
val cell_maps_to_val(const std::vector<NDArray>& rMaps);

/**
 * @brief Convert a C++ `Mesh` into a plain JS object of typed arrays.
 *
 * Shape: `{ points: Float64Array, dim: number, cells: [{type, data:
 * Int32Array, nodesPerCell}], point_data: {name: DataArray}, cell_data:
 * {name: DataArray[]} (one array per cell block, same order as `cells`),
 * field_data: {name: DataArray} }` -- deliberately mirrors the Python
 * `Mesh`'s structure (points, a list of cell blocks, cell_data as one array
 * per block) for consistency with the rest of meshio++. `DataArray` is
 * whatever `ndarray_to_typed_array` returns for that array's dtype (see
 * `js_typed_array_ctor`) -- points and connectivity are always Float64Array/
 * Int32Array, but a data array's class follows its dtype, which the mesh's
 * own storage canonicalizes to Float64 (float kinds) or Int64 (integer
 * kinds): see doc/wasm.md's "Data array dtypes" section.
 *
 * Data arrays are flat, and a flat typed array carries no shape, so each of
 * the three data maps has a sibling `point_data_components` /
 * `cell_data_components` / `field_data_components` object giving the
 * per-entity width of any array that is not a scalar (the same device
 * `xdmfSeriesWriteDataArrays`' `components` argument uses). An array absent
 * from its `*_components` object has one component; only multi-component
 * arrays get an entry, so a scalar-only mesh emits three empty objects.
 * Before v9.9.0 there was no such metadata and every array round-tripped as
 * a scalar, silently reshaping an `(n,3)` vector field to `(3n,1)`.
 *
 * Ragged blocks cross as flat CSR instead of `data`/`nodesPerCell`: a polygon
 * block as `{data, rowOffsets}` and a polyhedron block as `{data, faceOffsets,
 * cellOffsets}`, discriminated by key presence. See doc/polyhedra.md.
 */
val mesh_to_val(const Mesh& rMesh);

// Bulk copies of JS arrays into the core's own buffers (roadmap 5.9).
//
// `emscripten::vecFromJSArray` crosses embind once per element and then the
// vector is copied again; for a typed array the engine can instead write the
// elements straight into the destination's memory: `set` on a typed-array view
// of that memory. That is taken when the source's element type converts to the
// destination's without changing a value (the same type, a narrower integer
// into a wider one, an integer or a float into a double); a plain `Array`, a
// BigInt array into anything but 64-bit integers, and any narrowing keep the
// element path, so every value and every error is what it was.

/// Whether `rV` is a typed array (an ArrayBuffer view); a plain `Array` is not.
inline bool js_is_typed_array(const val& rV) {
    return val::global("ArrayBuffer").call<bool>("isView", rV);
}

/// Whether a typed array of element type `S` converts to `T` value for value.
template <class S, class T>
constexpr bool js_set_is_exact() {
    if constexpr (std::is_same_v<S, T>) {
        return true;
    } else if constexpr (std::is_floating_point_v<T>) {
        return sizeof(S) < 8 || std::is_floating_point_v<S>;  // not a BigInt array
    } else if constexpr (std::is_integral_v<S> && sizeof(S) < 8) {
        return static_cast<long double>(std::numeric_limits<S>::lowest()) >=
                   static_cast<long double>(std::numeric_limits<T>::lowest()) &&
               static_cast<long double>(std::numeric_limits<S>::max()) <=
                   static_cast<long double>(std::numeric_limits<T>::max());
    } else {
        return false;
    }
}

/// Copy a typed array of element type `S` into `pDst` when that is exact.
template <class S, class T>
bool js_bulk_from(const val& rArr, T* pDst, std::size_t n) {
    if constexpr (js_set_is_exact<S, T>()) {
        if constexpr (std::is_same_v<S, T>) {
            val(emscripten::typed_memory_view(n, pDst)).template call<void>("set", rArr);
        } else {
            std::vector<S> tmp(n);
            val(emscripten::typed_memory_view(n, tmp.data())).template call<void>("set", rArr);
            std::transform(tmp.begin(), tmp.end(), pDst, [](S v) { return static_cast<T>(v); });
        }
        return true;
    } else {
        return false;
    }
}

/// The typed array `rArr` of exactly `n` elements into `pDst`, or false.
template <class T>
bool js_try_bulk_copy(const val& rArr, T* pDst, std::size_t n) {
    if (!js_is_typed_array(rArr) || js_size(rArr["length"]) != n)
        return false;
    const std::string ctor = rArr["constructor"]["name"].as<std::string>();
    if (ctor == "Float64Array")
        return js_bulk_from<double>(rArr, pDst, n);
    if (ctor == "Float32Array")
        return js_bulk_from<float>(rArr, pDst, n);
    if (ctor == "Int8Array")
        return js_bulk_from<std::int8_t>(rArr, pDst, n);
    if (ctor == "Int16Array")
        return js_bulk_from<std::int16_t>(rArr, pDst, n);
    if (ctor == "Int32Array")
        return js_bulk_from<std::int32_t>(rArr, pDst, n);
    if (ctor == "Uint8Array" || ctor == "Uint8ClampedArray")
        return js_bulk_from<std::uint8_t>(rArr, pDst, n);
    if (ctor == "Uint16Array")
        return js_bulk_from<std::uint16_t>(rArr, pDst, n);
    if (ctor == "Uint32Array")
        return js_bulk_from<std::uint32_t>(rArr, pDst, n);
    if (ctor == "BigInt64Array")
        return js_bulk_from<std::int64_t>(rArr, pDst, n);
    if (ctor == "BigUint64Array")
        return js_bulk_from<std::uint64_t>(rArr, pDst, n);
    return false;
}

/// Fill `n` elements at `pDst` from a JS array-like of numbers.
template <class T>
void js_fill_from(const val& rJsArr, T* pDst, std::size_t n) {
    if (js_try_bulk_copy(rJsArr, pDst, n))
        return;
    const std::vector<T> tmp = emscripten::vecFromJSArray<T>(rJsArr);
    std::copy_n(tmp.begin(), std::min(n, tmp.size()), pDst);
}

/**
 * @brief Convert a plain JS mesh object (see `mesh_to_val`'s shape) into a C++
 * `Mesh`, for `writeMesh`/`convert`.
 *
 * The optional `*_components` objects are honoured symmetrically with
 * `mesh_to_val`, so a mesh obtained from `readMesh` re-enters C++ with every
 * array's shape intact. Omitting them (or the whole object) means every array
 * is a scalar, which is what every pre-v9.9.0 caller expressed.
 *
 * Ragged blocks are accepted in the same flat-CSR shape `mesh_to_val` emits:
 * `rowOffsets` for a polygon block, `cellOffsets` + `faceOffsets` for a
 * polyhedron block. See doc/polyhedra.md.
 *
 * @throws meshioplusplus::WriteError on malformed input (points/cell-block
 *   lengths not divisible by their declared dim/nodesPerCell, a data array's
 *   length not divisible by its declared component count, a non-positive
 *   /non-integer component count, or CSR offsets that are empty or out of
 *   range).
 */
Mesh val_to_mesh(const val& rObj);

// Whether `rFormat` is a CAD format whose reader needs the OpenCASCADE kernel
// this artifact lacks. The registry keeps the `iges` reader in every build (it
// throws Unsupported naming the CMake flag, which the native surfaces want), so
// in WASM the lean artifact filters it out of its own reader set and points at
// the full artifact instead. `step` stays: the triangles an AP242 file stores
// need no kernel.
inline bool wasm_cad_reader_absent(const std::string& rFormat) {
    return rFormat == "iges" && !meshioplusplus::cad_read_has_occt();
}

// " (this build has no HDF5 support)" for extensions like `.med` whose format
// the registry knows but this build compiled out; "" otherwise.
inline std::string compiled_out_hint(const std::string& rFormat) {
    if (wasm_cad_reader_absent(rFormat))
        return " (this artifact has no OpenCASCADE; the full one reads it: "
               "loadMeshioPlusPlus({}, {full: true}))";
    const char* dep = meshioplusplus::registry_compiled_out(rFormat);
    return dep ? " (this build has no " + std::string(dep) + " support)" : "";
}

// Whether this artifact reads `rFormat`: the registry's reader set, without
// the CAD readers a lean artifact cannot run.
inline bool wasm_reads(const std::string& rFormat) {
    return meshioplusplus::registry_readers().count(rFormat) != 0 &&
           !wasm_cad_reader_absent(rFormat);
}

/// The format keys with a side-channel `info` object, read or write.
inline bool format_supports_info(const std::string& rFormat) {
    return rFormat == "openfoam" || rFormat == "med" || rFormat == "mdpa" ||
           rFormat == "ansysinp" || rFormat == "unv" || rFormat == "gmsh" || rFormat == "exodus" ||
           rFormat == "mfem" || rFormat == "cad_json";
}

/// The format keys whose reader returns an `info` object: the above, and the
/// CAD formats where OpenCASCADE is linked (the full artifact), whose B-rep
/// comes back in CAD JSON's shape (`format: 'cad_json'`). Their info is
/// read-only: the STEP writer writes faceted solids, and IGES has no writer.
inline bool format_reads_info(const std::string& rFormat) {
    if (rFormat == "step" || rFormat == "iges")
        return meshioplusplus::cad_read_has_occt();
    return format_supports_info(rFormat);
}

#ifdef MESHIOPLUSPLUS_HAS_HDF5
// --- MED -----------------------------------------------------------------
val med_info_to_val(const meshioplusplus::MedInfo& rInfo);
#endif

#ifdef MESHIOPLUSPLUS_HAS_HDF5
meshioplusplus::MedInfo val_to_med_info(const val& rInfo);
#endif

std::vector<std::int64_t> val_to_int64_ids(const val& rArr);

// --- MFEM NURBS (NurbsInfo, v16.40.0) ---------------------------------
// `{format: 'mfem', patches: [{degrees, knots, spaceDim, controlPoints,
// weights, fields}], fieldNames, fieldComponents, topology | null, cellPatch,
// cellSpan, boundaryCellPatch}`: flat typed arrays whose widths ride beside
// them (index.d.ts `MfemInfo`), every index 0-based like the other side
// channels. A mesh that is not NURBS has no patches.
val nurbs_info_to_val(const meshioplusplus::NurbsInfo& rInfo);

// A JS array or typed array (Number or BigInt elements) as `rows x Cols` doubles.
NDArray nurbs_js_doubles(const val& rArr, std::size_t Cols, const char* pWhat);

meshioplusplus::NurbsInfo val_to_nurbs_info(const val& rInfo);

val brep_info_to_val(const meshioplusplus::BrepInfo& rInfo);

meshioplusplus::BrepInfo val_to_brep_info(const val& rInfo);

/**
 * @brief Read `rPath` as `rFormat` through that format's own Info-bearing
 * reader, bypassing the generic registry. `rOptions` is honoured exactly by
 * the formats whose reader takes a `ReadOptions` (med, mdpa, gmsh, exodus,
 * and openfoam since v11.4.0 -- roadmap §1 tier B2's `timeStep`/`arrays`
 * time-directory fields, and unv since v15.6.0 -- the steps of its results);
 * ansysinp has no selective-read path with or without info.
 * @param rFormat must satisfy `format_reads_info`.
 * @param[out] rInfoOut the format's `info` object (`{format, ...}`).
 */
Mesh read_with_info(const std::string& rPath, const std::string& rFormat,
                    const meshioplusplus::ReadOptions& rOptions, val& rInfoOut,
                    const meshioplusplus::CadReadOptions& rCad = {});

/**
 * @brief Write `rMesh` to `rPath` as `rFormat`, honouring `rInfo` (a JS
 * object matching `read_with_info`'s own shape) through that format's own
 * Info-bearing writer.
 * @param rEncoding write_mesh's own `{encoding}` option; only gmsh's binary
 *   flag is Info-write-aware today (`write_gmsh41`'s `binary` parameter).
 * @throws meshioplusplus::WriteError if `rFormat` has no Info-bearing writer.
 */
void write_with_info(const std::string& rPath, const Mesh& rMesh, const std::string& rFormat,
                     const val& rInfo, meshioplusplus::WriteEncoding rEncoding);

// ---------------------------------------------------------------------
// Format dispatch goes through the shared registry (registry.hpp), the
// JS-side analogue of Python's extension_to_filetypes in _helpers.py --
// bindings/python/_core.cpp exposes one function per format and leaves dispatch
// entirely to Python, while the flat bindings (this file and bindings/c/)
// share the C++-level tables in src/cpp/src/registry.cpp. Parameterized writers
// get a fixed default there (documented per-entry); per-call overrides are a
// possible future API addition, deliberately out of scope for v1. Under
// Emscripten the HDF5/netCDF-conditional registry entries are compiled out,
// so the WASM format set is exactly the non-HDF5/netCDF one described in the
// file-level docs above.
// ---------------------------------------------------------------------
using meshioplusplus::registry_readers;

using meshioplusplus::registry_writers;

using meshioplusplus::resolve_format;

using meshioplusplus::resolve_write_format;

/// Strict key check for a settings/options object, mirroring the JSON
/// front-end's rule: an unknown key is an error naming it, never silently
/// ignored.
void check_settings_keys(const val& rObject, const char* pWhere,
                         std::initializer_list<const char*> rAllowed);

// Throw a genuine, message-carrying JS `Error` from C++. Emscripten's
// -fwasm-exceptions support lets a C++ exception unwind out of an exported
// function without aborting the module, but the resulting JS-side value is a
// bare, message-less `WebAssembly.Exception` -- not useful to a JS caller.
// EM_ASM executes an inline JS snippet synchronously; throwing inside it is a
// plain JS throw at that call site, which propagates normally to the caller
// of the exported function (the standard documented technique for surfacing
// a readable message across the boundary).
[[noreturn]] inline void throw_js_error(const std::string& rMsg) {
    EM_ASM({ throw new Error(UTF8ToString($0)); }, rMsg.c_str());
    __builtin_unreachable();  // EM_ASM's throw never returns; satisfies -Wreturn-type
}

// Wraps the body of an exported function so any meshioplusplus::ReadError/
// WriteError (or other std::exception) becomes a proper JS Error instead of
// a message-less WebAssembly.Exception at the JS boundary.
template <class F>
auto with_js_errors(F&& f) -> decltype(f()) {
    try {
        return f();
    } catch (const std::exception& e) {
        std::string message = e.what();
        // The core names a CMake flag; in WASM the kernel is in the full artifact.
        if (!meshioplusplus::cad_read_has_occt() &&
            message.find("needs a CAD kernel (OpenCASCADE)") != std::string::npos)
            message +=
                " (this artifact has no OpenCASCADE; the full one reads it: "
                "loadMeshioPlusPlus({}, {full: true}))";
        throw_js_error(message);
    } catch (...) {
        throw_js_error("meshio++ (wasm): unknown error");
    }
}

/// `{format, times, timeFrom, sort}` (all optional) + a source -> a
/// `SequenceInput`. `rSource` is a glob pattern string or an array of MEMFS
/// paths; a string containing `*`/`?` is a pattern, anything else a single
/// path -- the same rule the CLIs use.
meshioplusplus::SequenceInput val_to_sequence_input(const val& rSource, const val& rOptions);

/**
 * @brief Builds a per-point pin mask from a JS array of 0-based point ids, or
 * an empty mask if `rIds` is null/undefined (the "no extra pins" case every
 * `mFrozen`-accepting operation's options struct treats as unset).
 * Mirrors bindings/python/_core_internal.hpp's identical id-list -> mask conversion
 * (e.g. its `decimate` binding, ~line 967).
 * @throws meshioplusplus::WriteError naming `rOp` and the offending id if an
 *         id is out of `[0, numPoints)`.
 */
std::vector<std::uint8_t> frozen_mask_from_val(const val& rIds, std::size_t numPoints,
                                               const char* pOp);

// The parametric generators (operations/primitives.hpp): `grid`'s siblings, and
// like it bindings that take no input mesh. An absent (undefined / null) array
// takes the C++ default.
std::array<double, 3> prim_js_vec3(const val& rV, const std::array<double, 3>& rDefault,
                                   bool PadZero);

/// A SurfaceQuality as a plain JS object (the four counts plus the verdict).
val quality_to_val(const meshioplusplus::SurfaceQuality& rQuality);

/// A flat JS number array (`Float64Array` or plain array) as doubles.
std::vector<double> js_flat_doubles(const val& rArr);

val js_reg_matrix(const std::array<double, 16>& rM);

meshioplusplus::PartitionOptions partition_options_js(int nparts, const std::string& rMethod,
                                                      double imbalance, const std::string& rMode,
                                                      int seed, bool recordIds, int ghostLayers,
                                                      const std::string& rWeightsKey);

// The registrations of each unit, called from js_bindings.cpp.
void init_js_io();
void init_js_ops_topology();
void init_js_ops_generate();
void init_js_ops_surface();
void init_js_ops_regions();
void init_js_ops_geometry();
void init_js_ops_data();
void init_js_ops_volume();

}  // namespace meshioplusplus_js
