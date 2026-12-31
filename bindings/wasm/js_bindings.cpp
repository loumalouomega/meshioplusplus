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

/**
 * @file js_bindings.cpp
 * @brief Emscripten/embind entry point for the `@meshioplusplus/wasm` npm
 *        package. Compiled only under `MESHIOPLUSPLUS_BUILD_WASM` (see the
 *        `if(EMSCRIPTEN)` block in the top-level `CMakeLists.txt`).
 *
 * Unlike `bindings/_core.cpp` (which exposes one `<fmt>_read`/`<fmt>_write`
 * pair per format to Python, letting `_helpers.py` own extension-dispatch and
 * `np_conversions.hpp` own zero-copy numpy<->NDArray conversion), this file
 * exposes a small, flat, copy-based JS API: `readMesh`/`writeMesh`/`convert`
 * plus the two pure cell-type metadata tables. There is no zero-copy path
 * here by design -- WASM linear memory and the JS heap are different address
 * spaces, so every value crossing the boundary is copied once (mirroring how
 * the existing pybind11 layer already treats ragged cell blocks: "just copy,
 * it's fine"). `NDArray`/`CellBlock`/`Mesh` are therefore kept entirely
 * internal; JS only ever sees plain objects of typed arrays (see
 * `mesh_to_val`/`val_to_mesh` below for the exact shape). Note: the
 * JS-facing names bound below (`"readMesh"`, `"writeMesh"`, ...) are string
 * literals independent of the C++ function names/symbols on the other side
 * of each `emscripten::function(...)` call, so this file's internal C++
 * identifiers can follow the project's snake_case free-function convention
 * without changing the JS API surface.
 *
 * Format scope: whatever `registry.cpp` was compiled with -- this file has no
 * format table of its own, so it needs no edit when one is added or when an
 * optional dependency comes or goes. Since v8.0.0 that is every format the
 * core has, CGNS/H5M/HMF/MED/Exodus and XDMF's HDF data path included:
 * build/build-wasm-deps.sh produces the wasm32 HDF5/netCDF the build links
 * (see doc/wasm.md). Ambiguous extensions (`.msh` shared
 * by ansys/freefem/gmsh, `.inp` shared by abaqus/ansysinp) require an
 * explicit `format` argument, mirroring Python's `file_format=` kwarg;
 * `.msh` defaults to gmsh and `.inp` to abaqus when `format` is omitted.
 *
 * File I/O goes through Emscripten's virtual filesystem (`Module.FS`,
 * exposed via `-sEXPORTED_RUNTIME_METHODS=['FS']` in CMakeLists.txt) -- JS
 * callers write bytes into the virtual FS themselves before calling
 * `readMesh`, and read them back out after `writeMesh`/`convert`.
 *
 * Exceptions: `meshioplusplus::ReadError`/`WriteError` derive from
 * `std::exception`, so Emscripten's default (exceptions enabled) embind
 * configuration automatically surfaces them as catchable JS errors -- no
 * explicit translator is needed here (unlike `bindings/_core.cpp`'s
 * `py::register_exception_translator`, which exists because CPython has no
 * such automatic C++-exception-to-host-exception bridge).
 */

// System includes
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <system_error>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

// External includes
#include <emscripten/bind.h>
#include <emscripten/emscripten.h>
#include <emscripten/val.h>

// Project includes
#include "meshioplusplus/brep.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/vtk_xml.hpp"
#include "meshioplusplus/detail/vtu_binary.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/cad_json.hpp"
#include "meshioplusplus/formats/ansysinp.hpp"
#include "meshioplusplus/formats/cgns.hpp"
#include "meshioplusplus/formats/exodus.hpp"
#include "meshioplusplus/formats/gmsh.hpp"
#include "meshioplusplus/formats/iges.hpp"
#include "meshioplusplus/formats/openscad.hpp"
#include "meshioplusplus/formats/mfem.hpp"
#include "meshioplusplus/formats/mdpa.hpp"
#include "meshioplusplus/formats/med.hpp"
#include "meshioplusplus/formats/openfoam.hpp"
#include "meshioplusplus/formats/step.hpp"
#include "meshioplusplus/formats/unv.hpp"
#include "meshioplusplus/formats/xdmf_time_series.hpp"
#include "meshioplusplus/formats/exodus.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/properties.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/operations/agglomerate.hpp"
#include "meshioplusplus/operations/blend.hpp"
#include "meshioplusplus/operations/clean.hpp"
#include "meshioplusplus/operations/conservative_interpolate.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/operations/curvature.hpp"
#include "meshioplusplus/operations/feature_edges.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/operations/fit_primitives.hpp"
#include "meshioplusplus/operations/refine_patches.hpp"
#include "meshioplusplus/operations/iga.hpp"
#include "meshioplusplus/operations/segment.hpp"
#include "meshioplusplus/operations/select.hpp"
#include "meshioplusplus/operations/tessellate.hpp"
#include "meshioplusplus/operations/tet_poly.hpp"
#include "meshioplusplus/operations/render.hpp"
#include "meshioplusplus/operations/interfaces.hpp"
#include "meshioplusplus/operations/hausdorff.hpp"
#include "meshioplusplus/operations/cast_rays.hpp"
#include "meshioplusplus/operations/filter_points.hpp"
#include "meshioplusplus/operations/subsample_points.hpp"
#include "meshioplusplus/operations/subdivide_surface.hpp"
#include "meshioplusplus/operations/units.hpp"
#include "meshioplusplus/operations/mesh_boolean.hpp"
#include "meshioplusplus/operations/surface_query.hpp"
#include "meshioplusplus/detail/crs.hpp"
#include "meshioplusplus/operations/locate_points.hpp"
#include "meshioplusplus/operations/mass_properties.hpp"
#include "meshioplusplus/operations/normals.hpp"
#include "meshioplusplus/operations/adjacency.hpp"
#include "meshioplusplus/operations/coordinates.hpp"
#include "meshioplusplus/operations/hull.hpp"
#include "meshioplusplus/operations/point_normals.hpp"
#include "meshioplusplus/operations/recognize_holes.hpp"
#include "meshioplusplus/operations/reconstruct_surface.hpp"
#include "meshioplusplus/operations/remesh_quads.hpp"
#include "meshioplusplus/operations/cut.hpp"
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
#include "meshioplusplus/operations/registration.hpp"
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
#include "meshioplusplus/operations/deform.hpp"
#include "meshioplusplus/operations/deform_arap.hpp"
#include "meshioplusplus/operations/deform_cage.hpp"
#include "meshioplusplus/operations/evaluate_cells.hpp"
#include "meshioplusplus/operations/critical_points.hpp"
#include "meshioplusplus/operations/dec_operators.hpp"
#include "meshioplusplus/operations/error_metric.hpp"
#include "meshioplusplus/operations/modal_decomposition.hpp"
#include "meshioplusplus/operations/mortar_interface.hpp"
#include "meshioplusplus/operations/vector_field_topology.hpp"
#include "meshioplusplus/operations/clean_quads.hpp"
#include "meshioplusplus/operations/pillow_hex.hpp"
#include "meshioplusplus/operations/sweep_hex.hpp"
#include "meshioplusplus/operations/sweep_path.hpp"
#include "meshioplusplus/operations/untangle_curved.hpp"
#include "meshioplusplus/operations/vortex_criteria.hpp"
#include "meshioplusplus/operations/morph.hpp"
#include "meshioplusplus/operations/untangle.hpp"
#include "meshioplusplus/operations/metric.hpp"
#include "meshioplusplus/operations/geodesic.hpp"
#include "meshioplusplus/operations/parameterize.hpp"
#include "meshioplusplus/operations/periodic.hpp"
#include "meshioplusplus/operations/quality_gate.hpp"
#include "meshioplusplus/operations/region_ops.hpp"
#include "meshioplusplus/operations/repair.hpp"
#include "meshioplusplus/operations/shrinkwrap.hpp"
#include "meshioplusplus/operations/sobolev_deform.hpp"
#include "meshioplusplus/operations/crop.hpp"
#include "meshioplusplus/operations/data_average.hpp"
#include "meshioplusplus/operations/data_calc.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/operations/data_condition.hpp"
#include "meshioplusplus/operations/tensor_invariants.hpp"
#include "meshioplusplus/operations/data_info.hpp"
#include "meshioplusplus/operations/data_integrate.hpp"
#include "meshioplusplus/operations/data_manage.hpp"
#include "meshioplusplus/operations/decimate.hpp"
#include "meshioplusplus/operations/decimate_volume.hpp"
#include "meshioplusplus/operations/diff.hpp"
#include "meshioplusplus/operations/interpolate.hpp"
#include "meshioplusplus/operations/merge.hpp"
#include "meshioplusplus/operations/partition.hpp"
#include "meshioplusplus/operations/pipeline.hpp"
#include "meshioplusplus/write_options.hpp"
#include "meshioplusplus/formats/gltf.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "meshioplusplus/operations/quality.hpp"
#include "meshioplusplus/operations/refine.hpp"
#include "meshioplusplus/operations/reorder.hpp"
#include "meshioplusplus/operations/isosurface.hpp"
#include "meshioplusplus/operations/sdf.hpp"
#include "meshioplusplus/operations/voxelize.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/octree.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "meshioplusplus/operations/octree_mesh.hpp"
#include "meshioplusplus/operations/error.hpp"
#include "meshioplusplus/operations/error_size.hpp"
#include "meshioplusplus/operations/check_conformity.hpp"
#include "meshioplusplus/operations/check_tetrahedra.hpp"
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/split_non_manifold.hpp"
#include "meshioplusplus/operations/fill_holes.hpp"
#include "meshioplusplus/operations/fix_cell_orientation.hpp"
#include "meshioplusplus/operations/stitch.hpp"
#include "meshioplusplus/operations/remove_degenerate_faces.hpp"
#include "meshioplusplus/operations/resolve_self_intersections.hpp"
#include "meshioplusplus/operations/wrap.hpp"
#include "meshioplusplus/operations/repair_ladder.hpp"
#include "meshioplusplus/operations/gradient.hpp"
#include "meshioplusplus/operations/hessian.hpp"
#include "meshioplusplus/operations/slice.hpp"
#include "meshioplusplus/operations/smooth.hpp"
#include "meshioplusplus/operations/detect.hpp"
#include "meshioplusplus/operations/sniff.hpp"
#include "meshioplusplus/operations/split.hpp"
#include "meshioplusplus/operations/stats.hpp"
#include "meshioplusplus/operations/subdivide.hpp"
#include "meshioplusplus/operations/surface.hpp"
#include "meshioplusplus/operations/transform.hpp"
#include "meshioplusplus/operations/boundary_layer.hpp"
#include "meshioplusplus/operations/extrude.hpp"
#include "meshioplusplus/operations/mirror.hpp"
#include "meshioplusplus/operations/find_intersections.hpp"
#include "meshioplusplus/operations/thickness.hpp"
#include "meshioplusplus/operations/tile.hpp"
#include "meshioplusplus/operations/deviation.hpp"
#include "meshioplusplus/operations/bake_texture.hpp"
#include "meshioplusplus/operations/colorize.hpp"
#include "meshioplusplus/operations/tetrahedralize.hpp"
#include "meshioplusplus/operations/project_to_cad.hpp"
#include "meshioplusplus/operations/undo_green.hpp"
#include "meshioplusplus/operations/merge_partitions.hpp"
#include "meshioplusplus/providers.hpp"
#include "meshioplusplus/operations/mmg.hpp"
#include "meshioplusplus/operations/remesh.hpp"
#include "meshioplusplus/operations/remesh_volume.hpp"
#include "meshioplusplus/operations/optimize_volume.hpp"
#include "meshioplusplus/operations/adapt_surface.hpp"
#include "meshioplusplus/operations/adapt_volume.hpp"
#include "meshioplusplus/read_options.hpp"
#include "meshioplusplus/registry.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/skin.hpp"
#include "meshioplusplus/types.hpp"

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

namespace {

double js_num(std::size_t Value) {
    return static_cast<double>(Value);
}

std::size_t js_size(const val& rValue) {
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

val float64_array_from(const double* pData, std::size_t n) {
    val arr = val::global("Float64Array").new_(js_num(n));
    arr.call<void>("set", val(emscripten::typed_memory_view(n, pData)));
    return arr;
}

val int32_array_from(const std::int32_t* pData, std::size_t n) {
    val arr = val::global("Int32Array").new_(js_num(n));
    arr.call<void>("set", val(emscripten::typed_memory_view(n, pData)));
    return arr;
}

std::size_t cols_of(const NDArray& rA) {
    return rA.Shape().size() >= 2 ? rA.Shape()[1] : 1;
}

// Any-dtype NDArray -> Float64Array (upcasts ints / lower-precision floats;
// every point/data array in the JS API is double-precision for simplicity).
val ndarray_to_float64_array(const NDArray& rA) {
    return meshioplusplus::detail::dispatch_dtype(rA.Dtype(), [&]<class T>() -> val {
        if constexpr (std::is_same_v<T, double>) {
            return float64_array_from(rA.As<double>(), rA.Size());
        } else {
            std::vector<double> tmp(rA.Size());
            const T* src = rA.As<T>();
            for (std::size_t i = 0; i < rA.Size(); ++i)
                tmp[i] = static_cast<double>(src[i]);
            return float64_array_from(tmp.data(), tmp.size());
        }
    });
}

// Integer-dtype NDArray (mesh connectivity, always Int64 in the C++ core) ->
// Int32Array. Node/point counts for any mesh a browser can reasonably handle
// fit comfortably in 32 bits; Int32Array is far more JS-ergonomic than
// BigInt64Array for typical mesh-processing consumer code. Throws by value
// (rather than silently wrapping) if a source element does not survive the
// narrowing round-trip -- the round-trip check (cast down, cast back up,
// compare) catches overflow for both signed and unsigned source dtypes
// without a dtype-specific range comparison.
val ndarray_to_int32_array(const NDArray& rA) {
    std::vector<std::int32_t> tmp(rA.Size());
    meshioplusplus::detail::dispatch_dtype(rA.Dtype(), [&]<class T>() {
        const T* src = rA.As<T>();
        for (std::size_t i = 0; i < rA.Size(); ++i) {
            tmp[i] = static_cast<std::int32_t>(src[i]);
            if constexpr (sizeof(T) > sizeof(std::int32_t)) {
                if (static_cast<T>(tmp[i]) != src[i])
                    throw meshioplusplus::WriteError(
                        "meshio++ (wasm): index value " + std::to_string(src[i]) +
                        " does not fit in a 32-bit integer (Int32Array)");
            }
        }
    });
    return int32_array_from(tmp.data(), tmp.size());
}

// dtype -> the JS typed-array constructor name it round-trips through
// unchanged. WASM_BIGINT (on by default since Emscripten's embind bridges
// int64_t/uint64_t to/from JS `bigint` natively) is what makes the Int64/
// UInt64 rows below possible; see doc/wasm.md's "Data arrays" section.
const char* js_typed_array_ctor(DType dt) {
    switch (dt) {
        case DType::Float32:
            return "Float32Array";
        case DType::Float64:
            return "Float64Array";
        case DType::Int8:
            return "Int8Array";
        case DType::Int16:
            return "Int16Array";
        case DType::Int32:
            return "Int32Array";
        case DType::Int64:
            return "BigInt64Array";
        case DType::UInt8:
            return "Uint8Array";
        case DType::UInt16:
            return "Uint16Array";
        case DType::UInt32:
            return "Uint32Array";
        case DType::UInt64:
            return "BigUint64Array";
    }
    return "Float64Array";  // unreachable
}

// Any-dtype NDArray -> the JS typed-array class matching its dtype exactly
// (see `js_typed_array_ctor`), used for point_data/cell_data/field_data:
// unlike `ndarray_to_float64_array`, the dtype crosses the boundary as-is
// rather than upcasting to double (roadmap §1 "WASM parity": dtype carry).
val ndarray_to_typed_array(const NDArray& rA) {
    return meshioplusplus::detail::dispatch_dtype(rA.Dtype(), [&]<class T>() -> val {
        val arr = val::global(js_typed_array_ctor(rA.Dtype())).new_(js_num(rA.Size()));
        arr.call<void>("set", val(emscripten::typed_memory_view(rA.Size(), rA.As<T>())));
        return arr;
    });
}

// Per-input-block index maps (`std::vector<NDArray>`, one entry per block,
// each Int64 shape `(num_cells_in_block,)`) -> a JS array of Int32Array, for
// the `returnMaps` option every op below that prunes/renumbers cells offers.
val cell_maps_to_val(const std::vector<NDArray>& rMaps) {
    val out = val::array();
    for (const NDArray& m : rMaps)
        out.call<void>("push", ndarray_to_int32_array(m));
    return out;
}

// One PropertyValue as `{key, values, text, isTable, components?}` -- the
// shape `mesh.propertySets` and the MDPA side channel share (index.d.ts).
val property_value_to_val(const meshioplusplus::PropertyValue& rValue) {
    val jv = val::object();
    jv.set("key", rValue.mKey);
    jv.set("values", ndarray_to_float64_array(rValue.mValues));
    jv.set("text", rValue.mText);
    jv.set("isTable", rValue.mIsTable);
    if (cols_of(rValue.mValues) > 1)
        jv.set("components", static_cast<double>(cols_of(rValue.mValues)));
    return jv;
}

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
val mesh_to_val(const Mesh& rMesh) {
    val out = val::object();
    const NDArray& points = rMesh.Points();
    out.set("points", ndarray_to_float64_array(points));
    out.set("dim", static_cast<int>(cols_of(points)));

    val cells = val::array();
    for (const auto cb : rMesh.CellRange()) {
        val block = val::object();
        block.set("type", cb.Type());
        if (cb.IsPolyhedron()) {
            // 2-level ragged (cell -> faces -> node ids), flattened to three
            // CSR arrays: `data` is every face's node ids concatenated,
            // `faceOffsets` is each face's start index into `data` (length
            // totalFaces + 1), and `cellOffsets` is each cell's start index
            // into the face list (length numCells + 1). This shape crosses
            // the embind boundary as three flat typed arrays rather than a
            // nested JS array of arrays, which embind has no efficient
            // representation for.
            std::vector<std::int32_t> data;
            std::vector<std::int32_t> face_offsets = {0};
            std::vector<std::int32_t> cell_offsets = {0};
            for (std::size_t c = 0; c < cb.NumCells(); ++c) {
                for (std::size_t f = 0; f < cb.NumFaces(c); ++f) {
                    const auto face = cb.Face(c, f);
                    for (std::size_t k = 0; k < face.second; ++k)
                        data.push_back(static_cast<std::int32_t>(face.first[k]));
                    face_offsets.push_back(static_cast<std::int32_t>(data.size()));
                }
                cell_offsets.push_back(static_cast<std::int32_t>(face_offsets.size() - 1));
            }
            block.set("data", int32_array_from(data.data(), data.size()));
            block.set("faceOffsets", int32_array_from(face_offsets.data(), face_offsets.size()));
            block.set("cellOffsets", int32_array_from(cell_offsets.data(), cell_offsets.size()));
        } else if (cb.IsRagged()) {
            // 1-level ragged (jagged polygon rows), as two CSR arrays: `data`
            // is every row's node ids concatenated, `rowOffsets` is each
            // cell's start index into `data` (length numCells + 1).
            std::vector<std::int32_t> data;
            std::vector<std::int32_t> row_offsets = {0};
            for (std::size_t c = 0; c < cb.NumCells(); ++c) {
                const std::int64_t* row = cb.Row(c);
                const std::size_t row_size = cb.RowSize(c);
                for (std::size_t k = 0; k < row_size; ++k)
                    data.push_back(static_cast<std::int32_t>(row[k]));
                row_offsets.push_back(static_cast<std::int32_t>(data.size()));
            }
            block.set("data", int32_array_from(data.data(), data.size()));
            block.set("rowOffsets", int32_array_from(row_offsets.data(), row_offsets.size()));
        } else {
            const NDArray& conn = cb.Conn();
            block.set("data", ndarray_to_int32_array(conn));
            block.set("nodesPerCell", static_cast<int>(cols_of(conn)));
        }
        cells.call<void>("push", block);
    }
    out.set("cells", cells);

    // Data arrays cross as flat Float64Arrays, with the per-array component
    // count carried alongside in a sibling `*_components` object -- a flat
    // typed array has no shape of its own, exactly the rationale
    // `xdmfSeriesWriteDataArrays`' own `components` argument already states.
    // An entry is written ONLY for a genuinely multi-component array, so a
    // scalar-only mesh emits the same three empty objects it always did and
    // no existing consumer sees a new key. `val_to_mesh` reads them back.
    val point_data = val::object();
    val point_data_components = val::object();
    for (const auto& name : rMesh.PointDataNames()) {
        const NDArray& a = rMesh.PointData(name);
        point_data.set(name, ndarray_to_typed_array(a));
        if (cols_of(a) > 1)
            point_data_components.set(name, static_cast<double>(cols_of(a)));
    }
    out.set("point_data", point_data);
    out.set("point_data_components", point_data_components);

    val cell_data = val::object();
    val cell_data_components = val::object();
    for (const auto& name : rMesh.CellDataNames()) {
        val blocks = val::array();
        for (std::size_t b = 0; b < rMesh.CellDataNumBlocks(name); ++b)
            blocks.call<void>("push", ndarray_to_typed_array(rMesh.CellData(name, b)));
        cell_data.set(name, blocks);
        // The component count is a property of the ARRAY, not of one block:
        // the uniform mesh API guarantees every block of a named cell_data
        // array agrees on its trailing dimensions, so block 0 speaks for all.
        if (rMesh.CellDataNumBlocks(name) > 0 && cols_of(rMesh.CellData(name, 0)) > 1)
            cell_data_components.set(name, static_cast<double>(cols_of(rMesh.CellData(name, 0))));
    }
    out.set("cell_data", cell_data);
    out.set("cell_data_components", cell_data_components);

    val field_data = val::object();
    val field_data_components = val::object();
    for (const auto& name : rMesh.FieldDataNames()) {
        const NDArray& a = rMesh.FieldData(name);
        field_data.set(name, ndarray_to_typed_array(a));
        if (cols_of(a) > 1)
            field_data_components.set(name, static_cast<double>(cols_of(a)));
    }
    out.set("field_data", field_data);
    out.set("field_data_components", field_data_components);

    // Named regions (doc/regions.md) ride on the mesh object itself rather than
    // through a function of their own, so `readMesh` / `writeMesh` / `convert`
    // carry them with no extra call. `entries` is flat: `n` indices for
    // point/cell, `n` (cell, facet) pairs for side.
    val regions = val::array();
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const meshioplusplus::Region& r = rMesh.Region(i);
        val jr = val::object();
        jr.set("name", r.mName);
        jr.set("kind", std::string(meshioplusplus::region_kind_name(r.mKind)));
        jr.set("dim", r.mDim);
        jr.set("tag", static_cast<double>(r.mTag));
        jr.set("entries", ndarray_to_int32_array(r.mEntries));
        regions.call<void>("push", jr);
    }
    out.set("regions", regions);

    // Property sets (`Begin Properties` blocks -- Kratos material data, and
    // whatever other formats grow an equivalent): carried on the mesh, not a
    // per-format side struct, since a side struct is unreachable through the
    // registry (see mesh_api.hpp's "Property sets" section). Currently only
    // MDPA populates them. `values[k].values` is always Float64 (the
    // uniform API's own contract for PropertyValue), with a table's row
    // count recovered from its declared `components` -- the same
    // *_components device point_data/cell_data/field_data already use.
    val property_sets = val::array();
    for (std::size_t i = 0; i < rMesh.NumPropertySets(); ++i) {
        const meshioplusplus::PropertySet& ps = rMesh.GetPropertySet(i);
        val jps = val::object();
        jps.set("id", static_cast<double>(ps.mId));
        val values = val::array();
        for (const meshioplusplus::PropertyValue& v : ps.mValues)
            values.call<void>("push", property_value_to_val(v));
        jps.set("values", values);
        property_sets.call<void>("push", jps);
    }
    out.set("propertySets", property_sets);

    return out;
}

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
bool js_is_typed_array(const val& rV) {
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

/// A JS array-like of numbers as a vector of int64.
std::vector<std::int64_t> js_int64_vector(const val& rJsArr) {
    std::vector<std::int64_t> out(js_size(rJsArr["length"]));
    js_fill_from(rJsArr, out.data(), out.size());
    return out;
}

// A JS array-like of numbers -> an owning Float64/Int64 NDArray of `shape`.
NDArray float64_ndarray_from_val(const val& rJsArr, std::vector<std::size_t> shape) {
    NDArray out = NDArray::Uninit(DType::Float64, std::move(shape));
    js_fill_from(rJsArr, out.As<double>(), out.Size());
    return out;
}

NDArray int64_ndarray_from_val(const val& rJsArr, std::vector<std::size_t> shape) {
    NDArray out = NDArray::Uninit(DType::Int64, std::move(shape));
    js_fill_from(rJsArr, out.As<std::int64_t>(), out.Size());
    return out;
}

// The dtype a JS data array (point_data/cell_data/field_data) declares, from
// its typed-array class name -- the inverse of `js_typed_array_ctor`. A plain
// JS `Array` has no dtype of its own and is treated as Float64, matching the
// behaviour every caller had before this array-class carried a dtype.
DType dtype_of_js_array(const val& rArr, const std::string& rName) {
    const std::string ctor = rArr["constructor"]["name"].as<std::string>();
    if (ctor == "Array" || ctor == "Float64Array")
        return DType::Float64;
    if (ctor == "Float32Array")
        return DType::Float32;
    if (ctor == "Int8Array")
        return DType::Int8;
    if (ctor == "Int16Array")
        return DType::Int16;
    if (ctor == "Int32Array")
        return DType::Int32;
    if (ctor == "BigInt64Array")
        return DType::Int64;
    if (ctor == "Uint8Array" || ctor == "Uint8ClampedArray")
        return DType::UInt8;
    if (ctor == "Uint16Array")
        return DType::UInt16;
    if (ctor == "Uint32Array")
        return DType::UInt32;
    if (ctor == "BigUint64Array")
        return DType::UInt64;
    throw meshioplusplus::WriteError("meshio++ (wasm): data array '" + rName +
                                     "' has unsupported JS type '" + ctor + "'");
}

// A JS typed array (or plain Array, treated as Float64) -> an owning NDArray
// of `dtype`/`shape`. The dtype-generic sibling of `float64_ndarray_from_val`/
// `int64_ndarray_from_val`, used for point_data/cell_data/field_data now that
// those carry their source dtype instead of always widening to Float64.
NDArray ndarray_from_js_array(const val& rJsArr, DType dtype, std::vector<std::size_t> shape) {
    return meshioplusplus::detail::dispatch_dtype(dtype, [&]<class T>() -> NDArray {
        NDArray out = NDArray::Uninit(dtype, std::move(shape));
        js_fill_from(rJsArr, out.As<T>(), out.Size());
        return out;
    });
}

std::vector<std::string> js_object_keys(const val& rObj) {
    val keys = val::global("Object").call<val>("keys", rObj);
    return emscripten::vecFromJSArray<std::string>(keys);
}

/**
 * @brief The declared component count for data array `rName`, or 1.
 *
 * A missing/null/undefined container, or a name absent from it, means "one
 * component" -- so a caller who never heard of `*_components` keeps exactly
 * the pre-v9.9.0 1-D behaviour. Same null-tolerant lookup idiom as
 * `xdmf_series_write_data_arrays_js`, which has carried an explicit
 * `components` argument since the time-series binding landed.
 */
std::size_t js_components_of(const val& rComponents, const std::string& rName) {
    if (rComponents.isNull() || rComponents.isUndefined())
        return 1;
    const val k = rComponents[rName];
    if (k.isUndefined() || k.isNull())
        return 1;
    const double v = k.as<double>();
    if (!(v >= 1.0) || v != std::floor(v))
        throw meshioplusplus::WriteError(
            "meshio++ (wasm): data array '" + rName +
            "' declares a non-integer or non-positive component count");
    return static_cast<std::size_t>(v);
}

/**
 * @brief The `(rows, k)` shape for a flat JS data array of `rLen` values.
 *
 * `k == 1` yields a 1-D `{rLen}` shape rather than `{rLen, 1}`: the two are
 * indistinguishable to `detail::cols()` (which reports 1 for both) but the
 * 1-D form is what every pre-v9.9.0 caller produced, so keeping it makes the
 * scalar path byte-identical rather than merely equivalent.
 */
std::vector<std::size_t> js_data_shape(std::size_t rLen, std::size_t k, const std::string& rName) {
    if (k <= 1)
        return {rLen};
    if (rLen % k != 0)
        throw meshioplusplus::WriteError(
            "meshio++ (wasm): data array '" + rName + "' has length " + std::to_string(rLen) +
            ", which is not a multiple of its declared " + std::to_string(k) + " components");
    return {rLen / k, k};
}

// The inverse of `property_value_to_val`. A value with no `values` array (or
// an empty one) is text-only (`PropertyValue::IsText()`).
meshioplusplus::PropertyValue val_to_property_value(const val& rJv) {
    meshioplusplus::PropertyValue pv;
    pv.mKey = rJv["key"].as<std::string>();
    pv.mIsTable = rJv.hasOwnProperty("isTable") && rJv["isTable"].as<bool>();
    pv.mText = rJv.hasOwnProperty("text") ? rJv["text"].as<std::string>() : std::string();
    val arr = rJv["values"];
    std::size_t len = 0;
    if (!arr.isUndefined() && !arr.isNull())
        len = js_size(arr["length"]);
    if (len > 0) {
        const std::size_t cols = js_components_of(
            rJv.hasOwnProperty("components") ? rJv["components"] : val::undefined(), pv.mKey);
        pv.mValues = float64_ndarray_from_val(arr, js_data_shape(len, cols, pv.mKey));
    }
    return pv;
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
Mesh val_to_mesh(const val& rObj) {
    Mesh mesh;
    val points_val = rObj["points"];
    auto dim = js_size(rObj["dim"]);
    auto npts_len = js_size(points_val["length"]);
    if (dim == 0 || npts_len % dim != 0)
        throw meshioplusplus::WriteError("meshio++ (wasm): points length is not a multiple of dim");
    mesh.AssignPoints(float64_ndarray_from_val(points_val, {npts_len / dim, dim}));

    val cells = rObj["cells"];
    auto ncells = cells["length"].as<unsigned>();
    for (unsigned i = 0; i < ncells; ++i) {
        val block = cells[i];
        std::string type = block["type"].as<std::string>();
        val data_val = block["data"];
        if (block.hasOwnProperty("cellOffsets")) {
            // Polyhedron: three flat CSR arrays (see mesh_to_val), which is
            // the form every mesh backend stores -- moved straight in when
            // they are well-formed, compacted first otherwise (JS callers may
            // hand ranges that skip parts of the node array).
            std::vector<std::int64_t> flat = js_int64_vector(data_val);
            std::vector<std::int64_t> face_offsets = js_int64_vector(block["faceOffsets"]);
            std::vector<std::int64_t> cell_offsets = js_int64_vector(block["cellOffsets"]);
            if (cell_offsets.empty())
                throw meshioplusplus::WriteError("meshio++ (wasm): cell block '" + type +
                                                 "' has an empty cellOffsets");
            std::vector<std::int64_t> nodes, rows{0}, cellsx{0};
            for (std::size_t c = 0; c + 1 < cell_offsets.size(); ++c) {
                for (std::int64_t f = cell_offsets[c]; f < cell_offsets[c + 1]; ++f) {
                    if (f < 0 || static_cast<std::size_t>(f) + 1 >= face_offsets.size())
                        throw meshioplusplus::WriteError("meshio++ (wasm): cell block '" + type +
                                                         "' cellOffsets out of range");
                    // faceOffsets is checked here rather than assumed: a
                    // non-monotonic or over-long entry would otherwise build
                    // an out-of-range iterator pair straight into flat. The
                    // polygon branch below has always checked this.
                    const std::int64_t start = face_offsets[static_cast<std::size_t>(f)];
                    const std::int64_t end = face_offsets[static_cast<std::size_t>(f) + 1];
                    if (start < 0 || end < start || static_cast<std::size_t>(end) > flat.size())
                        throw meshioplusplus::WriteError("meshio++ (wasm): cell block '" + type +
                                                         "' faceOffsets out of range");
                    nodes.insert(nodes.end(), flat.begin() + start, flat.begin() + end);
                    rows.push_back(static_cast<std::int64_t>(nodes.size()));
                }
                cellsx.push_back(static_cast<std::int64_t>(rows.size() - 1));
            }
            mesh.AddPolyhedronBlock(type, std::move(nodes), std::move(rows), std::move(cellsx));
        } else if (block.hasOwnProperty("rowOffsets")) {
            // Polygon: two flat CSR arrays, compacted into the stored CSR.
            std::vector<std::int64_t> flat = js_int64_vector(data_val);
            std::vector<std::int64_t> row_offsets = js_int64_vector(block["rowOffsets"]);
            if (row_offsets.empty())
                throw meshioplusplus::WriteError("meshio++ (wasm): cell block '" + type +
                                                 "' has an empty rowOffsets");
            std::vector<std::int64_t> nodes, rows{0};
            for (std::size_t c = 0; c + 1 < row_offsets.size(); ++c) {
                const std::int64_t start = row_offsets[c], end = row_offsets[c + 1];
                if (start < 0 || end < start || static_cast<std::size_t>(end) > flat.size())
                    throw meshioplusplus::WriteError("meshio++ (wasm): cell block '" + type +
                                                     "' rowOffsets out of range");
                nodes.insert(nodes.end(), flat.begin() + start, flat.begin() + end);
                rows.push_back(static_cast<std::int64_t>(nodes.size()));
            }
            mesh.AddPolygonBlock(type, std::move(nodes), std::move(rows));
        } else {
            auto nodes_per_cell = js_size(block["nodesPerCell"]);
            auto data_len = js_size(data_val["length"]);
            if (nodes_per_cell == 0 || data_len % nodes_per_cell != 0)
                throw meshioplusplus::WriteError("meshio++ (wasm): cell block '" + type +
                                                 "' data length is not a multiple of nodesPerCell");
            mesh.AddCellBlock(type, int64_ndarray_from_val(
                                        data_val, {data_len / nodes_per_cell, nodes_per_cell}));
        }
    }

    // Data arrays, with their component counts taken from the optional
    // sibling `*_components` objects (see `mesh_to_val`, which emits them).
    // Absent => 1 component, i.e. exactly the pre-v9.9.0 flat-1-D behaviour,
    // which is what keeps every existing caller working unchanged.
    if (rObj.hasOwnProperty("point_data")) {
        val pd = rObj["point_data"];
        val comps = rObj.hasOwnProperty("point_data_components") ? rObj["point_data_components"]
                                                                 : val::undefined();
        for (const std::string& name : js_object_keys(pd)) {
            val arr = pd[name];
            const std::size_t len = js_size(arr["length"]);
            mesh.AddPointData(name, ndarray_from_js_array(
                                        arr, dtype_of_js_array(arr, name),
                                        js_data_shape(len, js_components_of(comps, name), name)));
        }
    }
    if (rObj.hasOwnProperty("cell_data")) {
        val cd = rObj["cell_data"];
        val comps = rObj.hasOwnProperty("cell_data_components") ? rObj["cell_data_components"]
                                                                : val::undefined();
        for (const std::string& name : js_object_keys(cd)) {
            val blocks_val = cd[name];
            auto nb = blocks_val["length"].as<unsigned>();
            // One component count per ARRAY, applied to every block -- the
            // uniform mesh API requires the blocks of one named cell_data
            // array to agree on their trailing dimensions.
            const std::size_t k = js_components_of(comps, name);
            std::vector<NDArray> blocks;
            blocks.reserve(nb);
            // Every block of one named cell_data array must share a dtype: a
            // mix (e.g. block 0 an Int32Array, block 1 a Float64Array) has no
            // single NDArray dtype to store it as, so fail by name rather than
            // silently picking the first block's dtype for the rest.
            DType dtype = nb > 0 ? dtype_of_js_array(blocks_val[0], name) : DType::Float64;
            for (unsigned b = 0; b < nb; ++b) {
                val arr = blocks_val[b];
                const DType block_dtype = dtype_of_js_array(arr, name);
                if (block_dtype != dtype)
                    throw meshioplusplus::WriteError(
                        "meshio++ (wasm): cell_data array '" + name +
                        "' has blocks of different JS typed-array classes");
                const std::size_t len = js_size(arr["length"]);
                blocks.push_back(ndarray_from_js_array(arr, dtype, js_data_shape(len, k, name)));
            }
            mesh.AddCellData(name, std::move(blocks));
        }
    }
    if (rObj.hasOwnProperty("field_data")) {
        val fd = rObj["field_data"];
        val comps = rObj.hasOwnProperty("field_data_components") ? rObj["field_data_components"]
                                                                 : val::undefined();
        for (const std::string& name : js_object_keys(fd)) {
            val arr = fd[name];
            const std::size_t len = js_size(arr["length"]);
            mesh.AddFieldData(name, ndarray_from_js_array(
                                        arr, dtype_of_js_array(arr, name),
                                        js_data_shape(len, js_components_of(comps, name), name)));
        }
    }
    // Named regions (see `mesh_to_val`). `dim`/`tag` default to -1, meaning
    // "unspecified", so a caller building a plain group need not supply them.
    if (rObj.hasOwnProperty("regions")) {
        val regions = rObj["regions"];
        const auto nregions = regions["length"].as<unsigned>();
        for (unsigned i = 0; i < nregions; ++i) {
            val jr = regions[i];
            meshioplusplus::Region region;
            region.mName = jr["name"].as<std::string>();
            region.mKind = meshioplusplus::region_kind_from_name(jr["kind"].as<std::string>());
            region.mDim = jr.hasOwnProperty("dim") ? jr["dim"].as<int>() : -1;
            region.mTag =
                jr.hasOwnProperty("tag") ? static_cast<std::int64_t>(jr["tag"].as<double>()) : -1;
            val ent = jr["entries"];
            const auto n = js_size(ent["length"]);
            std::vector<std::size_t> shape;
            if (region.mKind == meshioplusplus::RegionKind::Side)
                shape = {n / 2, 2};
            else
                shape = {n};
            region.mEntries = int64_ndarray_from_val(ent, std::move(shape));
            mesh.AddRegion(std::move(region));
        }
    }
    // Property sets (see `mesh_to_val`). A value with no `values` array (or
    // an empty one) is text-only (`PropertyValue::IsText()`), matching what
    // `mesh_to_val` emits for one: an empty Float64Array plus `text` set.
    if (rObj.hasOwnProperty("propertySets")) {
        val property_sets = rObj["propertySets"];
        const auto n_sets = property_sets["length"].as<unsigned>();
        for (unsigned i = 0; i < n_sets; ++i) {
            val jps = property_sets[i];
            meshioplusplus::PropertySet ps;
            ps.mId = static_cast<std::int64_t>(jps["id"].as<double>());
            val values = jps["values"];
            const auto n_values = values["length"].as<unsigned>();
            for (unsigned k = 0; k < n_values; ++k)
                ps.mValues.push_back(val_to_property_value(values[k]));
            mesh.AddPropertySet(std::move(ps));
        }
    }
    return mesh;
}

// Whether `rFormat` is a CAD format whose reader needs the OpenCASCADE kernel
// this artifact lacks. The registry keeps `step`/`iges` readers in every build
// (they throw Unsupported naming the CMake flag, which the native surfaces
// want), so in WASM the lean artifact filters them out of its own reader set
// and points at the full artifact instead.
bool wasm_cad_reader_absent(const std::string& rFormat) {
    return (rFormat == "step" || rFormat == "iges") && !meshioplusplus::cad_read_has_occt();
}

// " (this build has no HDF5 support)" for extensions like `.med` whose format
// the registry knows but this build compiled out; "" otherwise.
std::string compiled_out_hint(const std::string& rFormat) {
    if (wasm_cad_reader_absent(rFormat))
        return " (this artifact has no OpenCASCADE; the full one reads it: "
               "loadMeshioPlusPlus({}, {full: true}))";
    const char* dep = meshioplusplus::registry_compiled_out(rFormat);
    return dep ? " (this build has no " + std::string(dep) + " support)" : "";
}

// Whether this artifact reads `rFormat`: the registry's reader set, without
// the CAD readers a lean artifact cannot run.
bool wasm_reads(const std::string& rFormat) {
    return meshioplusplus::registry_readers().count(rFormat) != 0 &&
           !wasm_cad_reader_absent(rFormat);
}

// ---------------------------------------------------------------------
// Format-specific side-channel "info" -- metadata a generic Mesh cannot
// represent (OpenFOAM patch names/types, MED field units, MDPA entity
// names, Ansys/UNV point/cell sets, Gmsh bounding entities, Exodus info
// records). None of this reaches `registry_readers()`/`registry_writers()`
// (their stored lambdas are `Mesh(path)`/`void(path, mesh)`, with no room for
// an Info out/in parameter), so this is a WASM-only dispatch table calling
// each format's own Info-bearing reader/writer directly -- the same
// per-format special-casing Python's `_core.cpp` already does (there is no
// generic `registry_read_info` hook in the core; adding one, reaching every
// flat binding, is a roadmap remainder, see doc/wasm.md). Property sets
// (MDPA `Begin Properties`) are NOT part of this: they are Mesh-API-level
// (`mesh.propertySets`, handled in `mesh_to_val`/`val_to_mesh` above), not a
// per-format struct, precisely so they ARE reachable through the registry.
// ---------------------------------------------------------------------

namespace {

/// The format keys with a side-channel `info` object, read or write.
bool format_supports_info(const std::string& rFormat) {
    return rFormat == "openfoam" || rFormat == "med" || rFormat == "mdpa" ||
           rFormat == "ansysinp" || rFormat == "unv" || rFormat == "gmsh" || rFormat == "exodus" ||
           rFormat == "mfem" || rFormat == "cad_json";
}

/// The format keys whose reader returns an `info` object: the above, and the
/// CAD formats where OpenCASCADE is linked (the full artifact), whose B-rep
/// comes back in CAD JSON's shape (`format: 'cad_json'`). Their info is
/// read-only: the STEP writer writes faceted solids, and IGES has no writer.
bool format_reads_info(const std::string& rFormat) {
    if (rFormat == "step" || rFormat == "iges")
        return meshioplusplus::cad_read_has_occt();
    return format_supports_info(rFormat);
}

val string_vec_to_val(const std::vector<std::string>& rStrings) {
    val out = val::array();
    for (const std::string& s : rStrings)
        out.call<void>("push", s);
    return out;
}

std::vector<std::string> val_to_string_vec(const val& rArr) {
    if (rArr.isUndefined() || rArr.isNull())
        return {};
    return emscripten::vecFromJSArray<std::string>(rArr);
}

val string_vec_map_to_val(const std::map<std::int64_t, std::vector<std::string>>& rMap) {
    val out = val::object();
    for (const auto& [id, names] : rMap)
        out.set(std::to_string(id), string_vec_to_val(names));
    return out;
}

std::map<std::int64_t, std::vector<std::string>> val_to_string_vec_map(const val& rObj) {
    std::map<std::int64_t, std::vector<std::string>> out;
    if (rObj.isUndefined() || rObj.isNull())
        return out;
    for (const std::string& key : js_object_keys(rObj))
        out.emplace(std::stoll(key), val_to_string_vec(rObj[key]));
    return out;
}

val string_map_to_val(const std::map<std::int64_t, std::string>& rMap) {
    val out = val::object();
    for (const auto& [id, s] : rMap)
        out.set(std::to_string(id), s);
    return out;
}

std::map<std::int64_t, std::string> val_to_string_map(const val& rObj) {
    std::map<std::int64_t, std::string> out;
    if (rObj.isUndefined() || rObj.isNull())
        return out;
    for (const std::string& key : js_object_keys(rObj))
        out.emplace(std::stoll(key), rObj[key].as<std::string>());
    return out;
}

std::string js_optional_string(const val& rObj, const char* pKey, const std::string& rFallback) {
    val v = rObj[pKey];
    return (v.isUndefined() || v.isNull()) ? rFallback : v.as<std::string>();
}

// --- OpenFOAM ----------------------------------------------------------

val openfoam_info_to_val(const meshioplusplus::OpenFoamInfo& rInfo) {
    val out = val::object();
    out.set("format", std::string("openfoam"));
    std::set<std::int64_t> ids;
    for (const auto& kv : rInfo.mCellTags)
        ids.insert(kv.first);
    for (const auto& kv : rInfo.mPatchTypes)
        ids.insert(kv.first);
    val patches = val::array();
    for (std::int64_t id : ids) {
        val jp = val::object();
        jp.set("familyId", static_cast<double>(id));
        auto cit = rInfo.mCellTags.find(id);
        jp.set("names", string_vec_to_val(cit == rInfo.mCellTags.end() ? std::vector<std::string>{}
                                                                       : cit->second));
        auto tit = rInfo.mPatchTypes.find(id);
        if (tit != rInfo.mPatchTypes.end())
            jp.set("type", tit->second);
        patches.call<void>("push", jp);
    }
    out.set("patches", patches);
    return out;
}

meshioplusplus::OpenFoamInfo val_to_openfoam_info(const val& rInfo) {
    meshioplusplus::OpenFoamInfo info;
    val patches = rInfo["patches"];
    if (!patches.isUndefined() && !patches.isNull()) {
        const auto n = patches["length"].as<unsigned>();
        for (unsigned i = 0; i < n; ++i) {
            val jp = patches[i];
            const auto id = static_cast<std::int64_t>(jp["familyId"].as<double>());
            info.mCellTags[id] = val_to_string_vec(jp["names"]);
            val type_v = jp["type"];
            if (!type_v.isUndefined() && !type_v.isNull())
                info.mPatchTypes[id] = type_v.as<std::string>();
        }
    }
    return info;
}

// --- MED -----------------------------------------------------------------
#ifdef MESHIOPLUSPLUS_HAS_HDF5

val med_info_to_val(const meshioplusplus::MedInfo& rInfo) {
    val out = val::object();
    out.set("format", std::string("med"));
    out.set("pointTags", string_vec_map_to_val(rInfo.mPointTags));
    out.set("cellTags", string_vec_map_to_val(rInfo.mCellTags));
    out.set("meshName", rInfo.mMeshName);
    out.set("description", rInfo.mDescription);
    out.set("unitTime", rInfo.mUnitTime);
    out.set("unitCoords", rInfo.mUnitCoords);
    out.set("pointTagGroups", string_map_to_val(rInfo.mPointTagGroups));
    out.set("cellTagGroups", string_map_to_val(rInfo.mCellTagGroups));
    out.set("skippedConstructs", string_vec_to_val(rInfo.mSkippedConstructs));
    val field_units = val::object();
    for (const auto& [field, unit_pair] : rInfo.mFieldUnits) {
        val u = val::array();
        u.call<void>("push", unit_pair.first);
        u.call<void>("push", unit_pair.second);
        field_units.set(field, u);
    }
    out.set("fieldUnits", field_units);
    val step_meta = val::object();
    for (const auto& [field, meta] : rInfo.mStepMeta) {
        val m = val::object();
        m.set("ndt", static_cast<double>(std::get<0>(meta)));
        m.set("nor", static_cast<double>(std::get<1>(meta)));
        m.set("pdt", std::get<2>(meta));
        step_meta.set(field, m);
    }
    out.set("stepMeta", step_meta);
    val field_time_values = val::object();
    for (const auto& [field, times] : rInfo.mFieldTimeValues) {
        val arr = val::array();
        for (double t : times)
            arr.call<void>("push", t);
        field_time_values.set(field, arr);
    }
    out.set("fieldTimeValues", field_time_values);
    return out;
}

meshioplusplus::MedInfo val_to_med_info(const val& rInfo) {
    meshioplusplus::MedInfo info;
    info.mPointTags = val_to_string_vec_map(rInfo["pointTags"]);
    info.mCellTags = val_to_string_vec_map(rInfo["cellTags"]);
    info.mMeshName = js_optional_string(rInfo, "meshName", info.mMeshName);
    info.mDescription = js_optional_string(rInfo, "description", info.mDescription);
    info.mUnitTime = js_optional_string(rInfo, "unitTime", info.mUnitTime);
    info.mUnitCoords = js_optional_string(rInfo, "unitCoords", info.mUnitCoords);
    info.mPointTagGroups = val_to_string_map(rInfo["pointTagGroups"]);
    info.mCellTagGroups = val_to_string_map(rInfo["cellTagGroups"]);
    // mMedNom/mSkippedConstructs/mFieldUnits/mStepMeta/mFieldTimeValues are
    // read-side-only outputs (component names come from the mesh's own
    // field_data["med:nom"]; the rest are diagnostics) -- not accepted back.
    return info;
}

#endif  // MESHIOPLUSPLUS_HAS_HDF5

// --- MDPA ------------------------------------------------------------------

val property_values_to_val(const std::vector<meshioplusplus::PropertyValue>& rValues) {
    val out = val::array();
    for (const meshioplusplus::PropertyValue& v : rValues)
        out.call<void>("push", property_value_to_val(v));
    return out;
}

std::vector<meshioplusplus::PropertyValue> val_to_property_values(const val& rArr) {
    std::vector<meshioplusplus::PropertyValue> out;
    if (rArr.isUndefined() || rArr.isNull())
        return out;
    const auto n = rArr["length"].as<unsigned>();
    for (unsigned i = 0; i < n; ++i)
        out.push_back(val_to_property_value(rArr[i]));
    return out;
}

val int64_ids_to_val(const std::vector<std::int64_t>& rIds) {
    val arr = val::array();
    for (std::int64_t id : rIds)
        arr.call<void>("push", static_cast<double>(id));
    return arr;
}

std::vector<std::int64_t> val_to_int64_ids(const val& rArr) {
    std::vector<std::int64_t> out;
    if (rArr.isUndefined() || rArr.isNull())
        return out;
    const auto n = rArr["length"].as<unsigned>();
    out.reserve(n);
    for (unsigned i = 0; i < n; ++i)
        out.push_back(static_cast<std::int64_t>(rArr[i].as<double>()));
    return out;
}

val mdpa_info_to_val(const meshioplusplus::MdpaInfo& rInfo) {
    val out = val::object();
    out.set("format", std::string("mdpa"));
    val entity_names = val::array();
    for (const meshioplusplus::MdpaEntityName& en : rInfo.mEntityNames) {
        val e = val::object();
        e.set("name", en.mName);
        e.set("isCondition", en.mIsCondition);
        entity_names.call<void>("push", e);
    }
    out.set("entityNames", entity_names);
    out.set("skippedConstructs", string_vec_to_val(rInfo.mSkippedConstructs));
    // The blocks the Mesh cannot hold (v16.27.0). Point references (geometry
    // connectivity, Mesh-block nodes) are 0-based rows, like every index in
    // this API; entity and table ids are the file's own.
    out.set("modelPartData", property_values_to_val(rInfo.mModelPartData));
    out.set("tables", property_values_to_val(rInfo.mTables));
    val geometries = val::array();
    for (const meshioplusplus::MdpaGeometryBlock& g : rInfo.mGeometries) {
        val jg = val::object();
        jg.set("name", g.mName);
        jg.set("type", g.mType);
        jg.set("conn", ndarray_to_float64_array(g.mConn));
        jg.set("ids", int64_ids_to_val(g.mIds));
        geometries.call<void>("push", jg);
    }
    out.set("geometries", geometries);
    val meshes = val::array();
    for (const meshioplusplus::MdpaMeshBlock& mb : rInfo.mMeshBlocks) {
        val jm = val::object();
        jm.set("id", static_cast<double>(mb.mId));
        jm.set("data", property_values_to_val(mb.mData));
        jm.set("nodes", int64_ids_to_val(mb.mNodes));
        jm.set("elementIds", int64_ids_to_val(mb.mElementIds));
        jm.set("conditionIds", int64_ids_to_val(mb.mConditionIds));
        meshes.call<void>("push", jm);
    }
    out.set("meshBlocks", meshes);
    val smps = val::array();
    for (const meshioplusplus::MdpaSubModelPart& smp : rInfo.mSubModelParts) {
        val js = val::object();
        js.set("name", smp.mName);
        js.set("data", property_values_to_val(smp.mData));
        js.set("tables", int64_ids_to_val(smp.mTables));
        js.set("geometryIds", int64_ids_to_val(smp.mGeometryIds));
        js.set("constraintIds", int64_ids_to_val(smp.mConstraintIds));
        smps.call<void>("push", js);
    }
    out.set("subModelParts", smps);
    val raws = val::array();
    for (const meshioplusplus::MdpaRawBlock& r : rInfo.mRawBlocks) {
        val jr = val::object();
        jr.set("header", r.mHeader);
        jr.set("body", r.mBody);
        jr.set("end", r.mEnd);
        raws.call<void>("push", jr);
    }
    out.set("rawBlocks", raws);
    return out;
}

meshioplusplus::MdpaInfo val_to_mdpa_info(const val& rInfo) {
    meshioplusplus::MdpaInfo info;
    val entity_names = rInfo["entityNames"];
    if (!entity_names.isUndefined() && !entity_names.isNull()) {
        const auto n = entity_names["length"].as<unsigned>();
        info.mEntityNames.reserve(n);
        for (unsigned i = 0; i < n; ++i) {
            val je = entity_names[i];
            meshioplusplus::MdpaEntityName en;
            en.mName = js_optional_string(je, "name", "");
            val cond_v = je["isCondition"];
            en.mIsCondition = !cond_v.isUndefined() && !cond_v.isNull() && cond_v.as<bool>();
            info.mEntityNames.push_back(std::move(en));
        }
    }
    // mProperties deliberately left empty: write_mdpa() falls back to the
    // mesh's own property sets (mesh.propertySets, via AddPropertySet) when
    // this is empty, which is always what a WASM caller means -- properties
    // ride on the mesh object itself here (see the section banner above).
    info.mModelPartData = val_to_property_values(rInfo["modelPartData"]);
    info.mTables = val_to_property_values(rInfo["tables"]);
    for (meshioplusplus::PropertyValue& r_t : info.mTables)
        r_t.mIsTable = true;
    val geometries = rInfo["geometries"];
    if (!geometries.isUndefined() && !geometries.isNull()) {
        const auto n = geometries["length"].as<unsigned>();
        for (unsigned i = 0; i < n; ++i) {
            val jg = geometries[i];
            meshioplusplus::MdpaGeometryBlock g;
            g.mName = js_optional_string(jg, "name", "");
            g.mType = jg["type"].as<std::string>();
            const int k =
                meshioplusplus::cell_type_num_nodes(meshioplusplus::cell_type_from_name(g.mType));
            if (k <= 0)
                throw std::invalid_argument("meshio++: MDPA geometry of unknown type '" + g.mType +
                                            "'");
            const std::vector<std::int64_t> flat = val_to_int64_ids(jg["conn"]);
            const std::size_t rows = flat.size() / static_cast<std::size_t>(k);
            g.mConn = NDArray(meshioplusplus::DType::Int64, {rows, static_cast<std::size_t>(k)});
            std::copy(flat.begin(), flat.begin() + static_cast<std::ptrdiff_t>(rows * k),
                      g.mConn.As<std::int64_t>());
            g.mIds = val_to_int64_ids(jg["ids"]);
            info.mGeometries.push_back(std::move(g));
        }
    }
    val meshes = rInfo["meshBlocks"];
    if (!meshes.isUndefined() && !meshes.isNull()) {
        const auto n = meshes["length"].as<unsigned>();
        for (unsigned i = 0; i < n; ++i) {
            val jm = meshes[i];
            meshioplusplus::MdpaMeshBlock mb;
            mb.mId = static_cast<std::int64_t>(jm["id"].as<double>());
            mb.mData = val_to_property_values(jm["data"]);
            mb.mNodes = val_to_int64_ids(jm["nodes"]);
            mb.mElementIds = val_to_int64_ids(jm["elementIds"]);
            mb.mConditionIds = val_to_int64_ids(jm["conditionIds"]);
            info.mMeshBlocks.push_back(std::move(mb));
        }
    }
    val smps = rInfo["subModelParts"];
    if (!smps.isUndefined() && !smps.isNull()) {
        const auto n = smps["length"].as<unsigned>();
        for (unsigned i = 0; i < n; ++i) {
            val js = smps[i];
            info.mSubModelParts.push_back(meshioplusplus::MdpaSubModelPart{
                js["name"].as<std::string>(), val_to_property_values(js["data"]),
                val_to_int64_ids(js["tables"]), val_to_int64_ids(js["geometryIds"]),
                val_to_int64_ids(js["constraintIds"])});
        }
    }
    val raws = rInfo["rawBlocks"];
    if (!raws.isUndefined() && !raws.isNull()) {
        const auto n = raws["length"].as<unsigned>();
        for (unsigned i = 0; i < n; ++i) {
            val jr = raws[i];
            info.mRawBlocks.push_back(meshioplusplus::MdpaRawBlock{jr["header"].as<std::string>(),
                                                                   jr["body"].as<std::string>(),
                                                                   jr["end"].as<std::string>()});
        }
    }
    return info;
}

// --- Ansys (.cdb/.inp) / UNV: identical {pointSets, cellSets} shape --------

template <class InfoT>
val point_cell_sets_info_to_val(const std::string& rFormat, const InfoT& rInfo) {
    val out = val::object();
    out.set("format", rFormat);
    val point_sets = val::object();
    for (const auto& [name, ids] : rInfo.mPointSets) {
        val arr = val::array();
        for (std::int64_t id : ids)
            arr.call<void>("push", static_cast<double>(id));
        point_sets.set(name, arr);
    }
    out.set("pointSets", point_sets);
    val cell_sets = val::object();
    for (const auto& [name, blocks] : rInfo.mCellSets) {
        val block_arr = val::array();
        for (const std::vector<std::int64_t>& block_ids : blocks) {
            val arr = val::array();
            for (std::int64_t id : block_ids)
                arr.call<void>("push", static_cast<double>(id));
            block_arr.call<void>("push", arr);
        }
        cell_sets.set(name, block_arr);
    }
    out.set("cellSets", cell_sets);
    return out;
}

template <class InfoT>
InfoT val_to_point_cell_sets_info(const val& rInfo) {
    InfoT info;
    val point_sets = rInfo["pointSets"];
    if (!point_sets.isUndefined() && !point_sets.isNull()) {
        for (const std::string& name : js_object_keys(point_sets))
            info.mPointSets[name] = emscripten::vecFromJSArray<std::int64_t>(point_sets[name]);
    }
    val cell_sets = rInfo["cellSets"];
    if (!cell_sets.isUndefined() && !cell_sets.isNull()) {
        for (const std::string& name : js_object_keys(cell_sets)) {
            val blocks = cell_sets[name];
            const auto nb = blocks["length"].as<unsigned>();
            std::vector<std::vector<std::int64_t>> per_block;
            per_block.reserve(nb);
            for (unsigned b = 0; b < nb; ++b)
                per_block.push_back(emscripten::vecFromJSArray<std::int64_t>(blocks[b]));
            info.mCellSets[name] = std::move(per_block);
        }
    }
    return info;
}

// --- Gmsh ------------------------------------------------------------------

val gmsh_info_to_val(const meshioplusplus::GmshInfo& rInfo) {
    val out = val::object();
    out.set("format", std::string("gmsh"));
    val bounding = val::array();
    for (const std::vector<std::int32_t>& block : rInfo.mBoundingEntities) {
        val arr = val::array();
        for (std::int32_t tag : block)
            arr.call<void>("push", static_cast<double>(tag));
        bounding.call<void>("push", arr);
    }
    out.set("boundingEntities", bounding);
    val periodic = val::array();
    for (const auto& link : rInfo.mPeriodic) {
        val item = val::object();
        item.set("entity", val::array(std::vector<std::int32_t>(link.mEntityTags.begin(),
                                                                link.mEntityTags.end())));
        item.set("affine", val::array(link.mAffine));
        item.set("nodePairs", ndarray_to_typed_array(link.mNodePairs));
        periodic.call<void>("push", item);
    }
    out.set("periodic", periodic);
    return out;
}

std::int64_t gmsh_js_integer(const val& rValue, double minimum, double maximum) {
    const auto type = rValue.typeOf().as<std::string>();
    if (type != "number" && type != "bigint")
        throw meshioplusplus::WriteError("Gmsh periodic tags/indices must be integers");
    const double value = val::global("Number")(rValue).as<double>();
    if (!std::isfinite(value) || std::floor(value) != value || value < minimum || value > maximum)
        throw meshioplusplus::WriteError("Gmsh periodic tag/index outside integer range");
    return static_cast<std::int64_t>(value);
}

meshioplusplus::GmshInfo val_to_gmsh_info(const val& rInfo) {
    meshioplusplus::GmshInfo info;
    val bounding = rInfo["boundingEntities"];
    if (!bounding.isUndefined() && !bounding.isNull()) {
        const auto n = bounding["length"].as<unsigned>();
        info.mBoundingEntities.reserve(n);
        for (unsigned i = 0; i < n; ++i)
            info.mBoundingEntities.push_back(emscripten::vecFromJSArray<std::int32_t>(bounding[i]));
    }
    val periodic = rInfo["periodic"];
    if (!periodic.isUndefined() && !periodic.isNull()) {
        const auto n = periodic["length"].as<unsigned>();
        for (unsigned i = 0; i < n; ++i) {
            meshioplusplus::GmshPeriodicLink link;
            const val tags = periodic[i]["entity"];
            if (tags["length"].as<unsigned>() != 3)
                throw meshioplusplus::WriteError("Gmsh periodic entity must have three entries");
            for (unsigned j = 0; j < 3; ++j)
                link.mEntityTags[j] =
                    static_cast<std::int32_t>(gmsh_js_integer(tags[j], INT32_MIN, INT32_MAX));
            link.mAffine = emscripten::vecFromJSArray<double>(periodic[i]["affine"]);
            const val pairs = periodic[i]["nodePairs"];
            const auto len = pairs["length"].as<unsigned>();
            if (len % 2)
                throw meshioplusplus::WriteError("Gmsh periodic nodePairs length must be even");
            link.mNodePairs = NDArray::Uninit(DType::Int64, {len / 2, 2});
            for (unsigned j = 0; j < len; ++j)
                link.mNodePairs.As<std::int64_t>()[j] =
                    gmsh_js_integer(pairs[j], 0, 9007199254740991.0);
            info.mPeriodic.push_back(std::move(link));
        }
    }
    return info;
}

// --- MFEM NURBS (NurbsInfo, v16.40.0) ---------------------------------
// `{format: 'mfem', patches: [{degrees, knots, spaceDim, controlPoints,
// weights, fields}], fieldNames, fieldComponents, topology | null, cellPatch,
// cellSpan, boundaryCellPatch}`: flat typed arrays whose widths ride beside
// them (index.d.ts `MfemInfo`), every index 0-based like the other side
// channels. A mesh that is not NURBS has no patches.

val nurbs_info_to_val(const meshioplusplus::NurbsInfo& rInfo) {
    val out = val::object();
    out.set("format", std::string("mfem"));
    val patches = val::array();
    for (const meshioplusplus::NurbsPatch& p : rInfo.mPatches) {
        val item = val::object();
        item.set("degrees", val::array(p.mDegrees));
        val knots = val::array();
        for (const std::vector<double>& k : p.mKnots)
            knots.call<void>("push", val::array(k));
        item.set("knots", knots);
        item.set("spaceDim", static_cast<double>(cols_of(p.mControlPoints)));
        item.set("controlPoints", ndarray_to_typed_array(p.mControlPoints));
        item.set("weights", ndarray_to_typed_array(p.mWeights));
        val fields = val::array();
        for (const NDArray& f : p.mFields)
            fields.call<void>("push", ndarray_to_typed_array(f));
        item.set("fields", fields);
        patches.call<void>("push", item);
    }
    out.set("patches", patches);
    out.set("fieldNames", string_vec_to_val(rInfo.mFieldNames));
    val components = val::array();
    for (std::size_t k = 0; k < rInfo.mFieldNames.size(); ++k)
        components.call<void>("push",
                              rInfo.mPatches.empty()
                                  ? 0.0
                                  : static_cast<double>(cols_of(rInfo.mPatches[0].mFields[k])));
    out.set("fieldComponents", components);
    const meshioplusplus::NurbsTopology& t = rInfo.mTopology;
    if (t.mDimension == 0) {
        out.set("topology", val::null());
    } else {
        val topo = val::object();
        topo.set("dimension", t.mDimension);
        topo.set("numVertices", static_cast<double>(t.mNumVertices));
        topo.set("patchVertices", ndarray_to_typed_array(t.mPatchVertices));
        topo.set("patchAttributes", ndarray_to_typed_array(t.mPatchAttributes));
        topo.set("boundaryVertices", ndarray_to_typed_array(t.mBoundaryVertices));
        topo.set("boundaryAttributes", ndarray_to_typed_array(t.mBoundaryAttributes));
        topo.set("edges", ndarray_to_typed_array(t.mEdges));
        out.set("topology", topo);
    }
    out.set("cellPatch", ndarray_to_typed_array(rInfo.mCellPatch));
    out.set("cellSpan", ndarray_to_typed_array(rInfo.mCellSpan));
    out.set("boundaryCellPatch", ndarray_to_typed_array(rInfo.mBoundaryCellPatch));
    return out;
}

// A JS array or typed array (Number or BigInt elements) as `rows x Cols` doubles.
NDArray nurbs_js_doubles(const val& rArr, std::size_t Cols, const char* pWhat) {
    if (rArr.isUndefined() || rArr.isNull())
        throw meshioplusplus::WriteError(std::string("MFEM NURBS info: '") + pWhat +
                                         "' is missing");
    const auto n = js_size(rArr["length"]);
    if (Cols == 0 || n % Cols)
        throw meshioplusplus::WriteError(std::string("MFEM NURBS info: '") + pWhat +
                                         "' does not hold whole rows");
    NDArray out = Cols == 1 ? NDArray::Uninit(DType::Float64, {n})
                            : NDArray::Uninit(DType::Float64, {n / Cols, Cols});
    const val number = val::global("Number");
    for (std::size_t i = 0; i < n; ++i)
        out.As<double>()[i] = number(rArr[js_num(i)]).as<double>();
    return out;
}

// The same as Int64, every entry an integer.
NDArray nurbs_js_ints(const val& rArr, std::size_t Cols, const char* pWhat) {
    if (rArr.isUndefined() || rArr.isNull())
        throw meshioplusplus::WriteError(std::string("MFEM NURBS info: '") + pWhat +
                                         "' is missing");
    const auto n = js_size(rArr["length"]);
    if (Cols == 0 || n % Cols)
        throw meshioplusplus::WriteError(std::string("MFEM NURBS info: '") + pWhat +
                                         "' does not hold whole rows");
    NDArray out = Cols == 1 ? NDArray::Uninit(DType::Int64, {n})
                            : NDArray::Uninit(DType::Int64, {n / Cols, Cols});
    const val number = val::global("Number");
    for (std::size_t i = 0; i < n; ++i) {
        const auto type = rArr[js_num(i)].typeOf().as<std::string>();
        const double v = number(rArr[js_num(i)]).as<double>();
        if ((type != "number" && type != "bigint") || !std::isfinite(v) || std::floor(v) != v ||
            std::abs(v) > 9007199254740991.0)
            throw meshioplusplus::WriteError(std::string("MFEM NURBS info: '") + pWhat +
                                             "' must hold integers");
        out.As<std::int64_t>()[i] = static_cast<std::int64_t>(v);
    }
    return out;
}

meshioplusplus::NurbsInfo val_to_nurbs_info(const val& rInfo) {
    meshioplusplus::NurbsInfo info;
    const val patches = rInfo["patches"];
    if (patches.isUndefined() || patches.isNull())
        throw meshioplusplus::WriteError("MFEM NURBS info: 'patches' is missing");
    info.mFieldNames = emscripten::vecFromJSArray<std::string>(rInfo["fieldNames"]);
    const std::vector<double> components =
        emscripten::vecFromJSArray<double>(rInfo["fieldComponents"]);
    if (components.size() != info.mFieldNames.size())
        throw meshioplusplus::WriteError("MFEM NURBS info: one fieldComponents entry per field");
    const auto np = patches["length"].as<unsigned>();
    for (unsigned i = 0; i < np; ++i) {
        const val p = patches[i];
        meshioplusplus::NurbsPatch patch;
        for (double d : emscripten::vecFromJSArray<double>(p["degrees"]))
            patch.mDegrees.push_back(static_cast<std::int32_t>(d));
        const val knots = p["knots"];
        for (unsigned d = 0; d < knots["length"].as<unsigned>(); ++d)
            patch.mKnots.push_back(emscripten::vecFromJSArray<double>(knots[d]));
        const auto sdim = static_cast<std::size_t>(p["spaceDim"].as<double>());
        patch.mControlPoints = nurbs_js_doubles(p["controlPoints"], sdim, "controlPoints");
        if (patch.mControlPoints.Shape().size() == 1)
            patch.mControlPoints.Reshape({patch.mControlPoints.Size(), 1});
        patch.mWeights = nurbs_js_doubles(p["weights"], 1, "weights");
        const val fields = p["fields"];
        for (std::size_t k = 0; k < info.mFieldNames.size(); ++k) {
            NDArray f = nurbs_js_doubles(fields[static_cast<unsigned>(k)],
                                         static_cast<std::size_t>(components[k]), "fields");
            if (f.Shape().size() == 1)
                f.Reshape({f.Size(), 1});
            patch.mFields.push_back(std::move(f));
        }
        info.mPatches.push_back(std::move(patch));
    }
    const val topo = rInfo["topology"];
    if (!topo.isUndefined() && !topo.isNull()) {
        meshioplusplus::NurbsTopology& t = info.mTopology;
        t.mDimension = topo["dimension"].as<std::int32_t>();
        if (t.mDimension < 1 || t.mDimension > 3)
            throw meshioplusplus::WriteError("MFEM NURBS info: topology dimension 1, 2 or 3");
        t.mNumVertices = static_cast<std::int64_t>(topo["numVertices"].as<double>());
        const std::size_t pc = std::size_t{1} << t.mDimension;
        t.mPatchVertices = nurbs_js_ints(topo["patchVertices"], pc, "patchVertices");
        if (t.mPatchVertices.Shape().size() == 1)
            t.mPatchVertices.Reshape({t.mPatchVertices.Size(), pc});
        t.mPatchAttributes = nurbs_js_ints(topo["patchAttributes"], 1, "patchAttributes");
        const std::size_t bc = std::size_t{1} << (t.mDimension - 1);
        t.mBoundaryVertices = nurbs_js_ints(topo["boundaryVertices"], bc, "boundaryVertices");
        if (t.mBoundaryVertices.Shape().size() == 1)
            t.mBoundaryVertices.Reshape({t.mBoundaryVertices.Size(), bc});
        t.mBoundaryAttributes = nurbs_js_ints(topo["boundaryAttributes"], 1, "boundaryAttributes");
        t.mEdges = nurbs_js_ints(topo["edges"], 3, "edges");
    }
    info.mCellPatch = nurbs_js_ints(rInfo["cellPatch"], 1, "cellPatch");
    info.mCellSpan = nurbs_js_ints(rInfo["cellSpan"], 3, "cellSpan");
    info.mBoundaryCellPatch = nurbs_js_ints(rInfo["boundaryCellPatch"], 1, "boundaryCellPatch");
    return info;
}

// --- Kratos CAD JSON: the B-rep side channel --------------------------
// `{format: 'cad_json', patches, breps, faces, edges, vertices, extra}`, the
// layout of the Python `mesh.info["brep"]` in camelCase (index.d.ts
// `CadJsonInfo`): control nets flat (points, 3), every index 0-based, ids -1
// where an entity is named instead, `extra` members as compact JSON text.

val brep_doubles_to_val(const std::vector<double>& rV) {
    return val::array(rV);
}

val brep_curve_to_val(const meshioplusplus::BrepCurve& rC) {
    val c = val::object();
    c.set("degree", rC.mDegree);
    c.set("knots", brep_doubles_to_val(rC.mKnots));
    c.set("reducedKnots", rC.mReducedKnots);
    c.set("rational", rC.mRational);
    c.set("controlPoints", ndarray_to_typed_array(rC.mControlPoints));
    c.set("weights", ndarray_to_typed_array(rC.mWeights));
    c.set("ids", ndarray_to_typed_array(rC.mIds));
    c.set("activeRange", brep_doubles_to_val(rC.mActiveRange));
    c.set("extra", rC.mExtra);
    return c;
}

val brep_trims_to_val(const std::vector<meshioplusplus::BrepTrim>& rTrims) {
    val out = val::array();
    for (const auto& t : rTrims) {
        val v = val::object();
        v.set("trimIndex", static_cast<double>(t.mTrimIndex));
        v.set("direction", t.mDirection);
        v.set("curve", brep_curve_to_val(t.mCurve));
        v.set("extra", t.mExtra);
        out.call<void>("push", v);
    }
    return out;
}

val brep_refs_to_val(const std::vector<meshioplusplus::BrepRef>& rRefs) {
    val out = val::array();
    for (const auto& r : rRefs) {
        val v = val::object();
        v.set("id", static_cast<double>(r.mId));
        v.set("name", r.mName);
        v.set("trimIndex", static_cast<double>(r.mTrimIndex));
        v.set("relativeDirection", r.mRelativeDirection);
        v.set("localCoordinates", brep_doubles_to_val(r.mLocalCoordinates));
        v.set("extra", r.mExtra);
        out.call<void>("push", v);
    }
    return out;
}

val brep_info_to_val(const meshioplusplus::BrepInfo& rInfo) {
    val out = val::object();
    out.set("format", std::string("cad_json"));
    val patches = val::array();
    for (const auto& p : rInfo.mPatches) {
        val item = val::object();
        item.set("degrees", val::array(p.mDegrees));
        val knots = val::array();
        for (const std::vector<double>& k : p.mKnots)
            knots.call<void>("push", val::array(k));
        item.set("knots", knots);
        item.set("controlPoints", ndarray_to_typed_array(p.mControlPoints));
        item.set("weights", ndarray_to_typed_array(p.mWeights));
        patches.call<void>("push", item);
    }
    out.set("patches", patches);
    val breps = val::array();
    for (const auto& b : rInfo.mBreps) {
        val item = val::object();
        item.set("id", static_cast<double>(b.mId));
        item.set("name", b.mName);
        const std::vector<double> faces(b.mFaces.begin(), b.mFaces.end());
        const std::vector<double> edges(b.mEdges.begin(), b.mEdges.end());
        const std::vector<double> vertices(b.mVertices.begin(), b.mVertices.end());
        item.set("faces", val::array(faces));
        item.set("edges", val::array(edges));
        item.set("vertices", val::array(vertices));
        item.set("extra", b.mExtra);
        breps.call<void>("push", item);
    }
    out.set("breps", breps);
    val faces = val::array();
    for (const auto& f : rInfo.mFaces) {
        val item = val::object();
        item.set("id", static_cast<double>(f.mId));
        item.set("name", f.mName);
        item.set("patch", static_cast<double>(f.mPatch));
        item.set("swappedNormal", f.mSwappedNormal);
        item.set("trimmed", f.mTrimmed);
        item.set("rational", f.mRational);
        item.set("reducedKnots", f.mReducedKnots);
        item.set("controlPointIds", ndarray_to_typed_array(f.mControlPointIds));
        val loops = val::array();
        for (const auto& l : f.mLoops) {
            val lv = val::object();
            lv.set("type", l.mType);
            lv.set("trims", brep_trims_to_val(l.mTrims));
            lv.set("extra", l.mExtra);
            loops.call<void>("push", lv);
        }
        item.set("loops", loops);
        item.set("embeddedEdges", brep_trims_to_val(f.mEmbeddedEdges));
        item.set("surfaceExtra", f.mSurfaceExtra);
        item.set("extra", f.mExtra);
        faces.call<void>("push", item);
    }
    out.set("faces", faces);
    val edges = val::array();
    for (const auto& e : rInfo.mEdges) {
        val item = val::object();
        item.set("id", static_cast<double>(e.mId));
        item.set("name", e.mName);
        item.set("curve", e.mHasCurve ? brep_curve_to_val(e.mCurve) : val::null());
        item.set("topology", brep_refs_to_val(e.mTopology));
        item.set("extra", e.mExtra);
        edges.call<void>("push", item);
    }
    out.set("edges", edges);
    val vertices = val::array();
    for (const auto& v : rInfo.mVertices) {
        val item = val::object();
        item.set("id", static_cast<double>(v.mId));
        item.set("name", v.mName);
        item.set("topology", brep_refs_to_val(v.mTopology));
        item.set("extra", v.mExtra);
        vertices.call<void>("push", item);
    }
    out.set("vertices", vertices);
    out.set("extra", rInfo.mExtra);
    return out;
}

// A JS value that must be present.
val brep_js_get(const val& rObj, const char* pKey) {
    const val v = rObj[pKey];
    if (v.isUndefined())
        throw meshioplusplus::WriteError(std::string("CAD JSON info: '") + pKey + "' is missing");
    return v;
}

std::string brep_js_string(const val& rObj, const char* pKey) {
    const val v = rObj[pKey];
    return v.isUndefined() || v.isNull() ? std::string() : v.as<std::string>();
}

std::int64_t brep_js_int(const val& rObj, const char* pKey) {
    const double v = val::global("Number")(brep_js_get(rObj, pKey)).as<double>();
    if (!std::isfinite(v) || std::floor(v) != v || std::abs(v) > 9007199254740991.0)
        throw meshioplusplus::WriteError(std::string("CAD JSON info: '") + pKey +
                                         "' must be an integer");
    return static_cast<std::int64_t>(v);
}

std::vector<std::int64_t> brep_js_index_list(const val& rObj, const char* pKey) {
    const NDArray a = nurbs_js_ints(brep_js_get(rObj, pKey), 1, pKey);
    return std::vector<std::int64_t>(a.As<std::int64_t>(), a.As<std::int64_t>() + a.Size());
}

meshioplusplus::BrepCurve val_to_brep_curve(const val& rC) {
    meshioplusplus::BrepCurve c;
    c.mDegree = static_cast<std::int32_t>(brep_js_int(rC, "degree"));
    c.mKnots = emscripten::vecFromJSArray<double>(brep_js_get(rC, "knots"));
    c.mReducedKnots = brep_js_get(rC, "reducedKnots").as<bool>();
    c.mRational = brep_js_get(rC, "rational").as<bool>();
    c.mControlPoints = nurbs_js_doubles(brep_js_get(rC, "controlPoints"), 3, "controlPoints");
    c.mWeights = nurbs_js_doubles(brep_js_get(rC, "weights"), 1, "weights");
    c.mIds = nurbs_js_ints(brep_js_get(rC, "ids"), 1, "ids");
    c.mActiveRange = emscripten::vecFromJSArray<double>(brep_js_get(rC, "activeRange"));
    c.mExtra = brep_js_string(rC, "extra");
    return c;
}

std::vector<meshioplusplus::BrepTrim> val_to_brep_trims(const val& rArr) {
    std::vector<meshioplusplus::BrepTrim> out;
    for (unsigned i = 0; i < rArr["length"].as<unsigned>(); ++i) {
        const val t = rArr[i];
        meshioplusplus::BrepTrim trim;
        trim.mTrimIndex = brep_js_int(t, "trimIndex");
        trim.mDirection = brep_js_get(t, "direction").as<bool>();
        trim.mCurve = val_to_brep_curve(brep_js_get(t, "curve"));
        trim.mExtra = brep_js_string(t, "extra");
        out.push_back(std::move(trim));
    }
    return out;
}

std::vector<meshioplusplus::BrepRef> val_to_brep_refs(const val& rArr) {
    std::vector<meshioplusplus::BrepRef> out;
    for (unsigned i = 0; i < rArr["length"].as<unsigned>(); ++i) {
        const val r = rArr[i];
        meshioplusplus::BrepRef ref;
        ref.mId = brep_js_int(r, "id");
        ref.mName = brep_js_string(r, "name");
        ref.mTrimIndex = brep_js_int(r, "trimIndex");
        ref.mRelativeDirection = static_cast<std::int32_t>(brep_js_int(r, "relativeDirection"));
        ref.mLocalCoordinates =
            emscripten::vecFromJSArray<double>(brep_js_get(r, "localCoordinates"));
        ref.mExtra = brep_js_string(r, "extra");
        out.push_back(std::move(ref));
    }
    return out;
}

meshioplusplus::BrepInfo val_to_brep_info(const val& rInfo) {
    meshioplusplus::BrepInfo info;
    const val patches = brep_js_get(rInfo, "patches");
    for (unsigned i = 0; i < patches["length"].as<unsigned>(); ++i) {
        const val p = patches[i];
        meshioplusplus::NurbsPatch patch;
        for (double d : emscripten::vecFromJSArray<double>(brep_js_get(p, "degrees")))
            patch.mDegrees.push_back(static_cast<std::int32_t>(d));
        const val knots = brep_js_get(p, "knots");
        for (unsigned d = 0; d < knots["length"].as<unsigned>(); ++d)
            patch.mKnots.push_back(emscripten::vecFromJSArray<double>(knots[d]));
        patch.mControlPoints =
            nurbs_js_doubles(brep_js_get(p, "controlPoints"), 3, "controlPoints");
        patch.mWeights = nurbs_js_doubles(brep_js_get(p, "weights"), 1, "weights");
        info.mPatches.push_back(std::move(patch));
    }
    const val breps = brep_js_get(rInfo, "breps");
    for (unsigned i = 0; i < breps["length"].as<unsigned>(); ++i) {
        const val b = breps[i];
        meshioplusplus::Brep brep;
        brep.mId = brep_js_int(b, "id");
        brep.mName = brep_js_string(b, "name");
        brep.mFaces = brep_js_index_list(b, "faces");
        brep.mEdges = brep_js_index_list(b, "edges");
        brep.mVertices = brep_js_index_list(b, "vertices");
        brep.mExtra = brep_js_string(b, "extra");
        info.mBreps.push_back(std::move(brep));
    }
    const val faces = brep_js_get(rInfo, "faces");
    for (unsigned i = 0; i < faces["length"].as<unsigned>(); ++i) {
        const val f = faces[i];
        meshioplusplus::BrepFace face;
        face.mId = brep_js_int(f, "id");
        face.mName = brep_js_string(f, "name");
        face.mPatch = brep_js_int(f, "patch");
        face.mSwappedNormal = brep_js_get(f, "swappedNormal").as<bool>();
        face.mTrimmed = brep_js_get(f, "trimmed").as<bool>();
        face.mRational = brep_js_get(f, "rational").as<bool>();
        face.mReducedKnots = brep_js_get(f, "reducedKnots").as<bool>();
        face.mControlPointIds =
            nurbs_js_ints(brep_js_get(f, "controlPointIds"), 1, "controlPointIds");
        const val loops = brep_js_get(f, "loops");
        for (unsigned l = 0; l < loops["length"].as<unsigned>(); ++l) {
            meshioplusplus::BrepLoop loop;
            loop.mType = brep_js_string(loops[l], "type");
            loop.mTrims = val_to_brep_trims(brep_js_get(loops[l], "trims"));
            loop.mExtra = brep_js_string(loops[l], "extra");
            face.mLoops.push_back(std::move(loop));
        }
        face.mEmbeddedEdges = val_to_brep_trims(brep_js_get(f, "embeddedEdges"));
        face.mSurfaceExtra = brep_js_string(f, "surfaceExtra");
        face.mExtra = brep_js_string(f, "extra");
        info.mFaces.push_back(std::move(face));
    }
    const val edges = brep_js_get(rInfo, "edges");
    for (unsigned i = 0; i < edges["length"].as<unsigned>(); ++i) {
        const val e = edges[i];
        meshioplusplus::BrepEdge edge;
        edge.mId = brep_js_int(e, "id");
        edge.mName = brep_js_string(e, "name");
        const val curve = e["curve"];
        edge.mHasCurve = !curve.isUndefined() && !curve.isNull();
        if (edge.mHasCurve)
            edge.mCurve = val_to_brep_curve(curve);
        edge.mTopology = val_to_brep_refs(brep_js_get(e, "topology"));
        edge.mExtra = brep_js_string(e, "extra");
        info.mEdges.push_back(std::move(edge));
    }
    const val vertices = brep_js_get(rInfo, "vertices");
    for (unsigned i = 0; i < vertices["length"].as<unsigned>(); ++i) {
        const val v = vertices[i];
        meshioplusplus::BrepVertex vertex;
        vertex.mId = brep_js_int(v, "id");
        vertex.mName = brep_js_string(v, "name");
        vertex.mTopology = val_to_brep_refs(brep_js_get(v, "topology"));
        vertex.mExtra = brep_js_string(v, "extra");
        info.mVertices.push_back(std::move(vertex));
    }
    info.mExtra = brep_js_string(rInfo, "extra");
    return info;
}

// --- Exodus --------------------------------------------------------------
#ifdef MESHIOPLUSPLUS_HAS_NETCDF

val exodus_info_to_val(const meshioplusplus::ExodusInfo& rInfo) {
    val out = val::object();
    out.set("format", std::string("exodus"));
    out.set("infoRecords", string_vec_to_val(rInfo.mInfoRecords));
    val qa = val::array();
    for (std::size_t k = 0; k < rInfo.mQaRecords.size(); ++k)
        qa.set(js_num(k),
               string_vec_to_val({rInfo.mQaRecords[k].begin(), rInfo.mQaRecords[k].end()}));
    out.set("qaRecords", qa);
    val assemblies = val::array();
    for (const auto& r_assembly : rInfo.mAssemblies) {
        val a = val::object();
        a.set("name", r_assembly.mName);
        a.set("id", static_cast<double>(r_assembly.mId));
        a.set("type", r_assembly.mType);
        a.set("members", string_vec_to_val(r_assembly.mMembers));
        assemblies.call<void>("push", a);
    }
    out.set("assemblies", assemblies);
    return out;
}

meshioplusplus::ExodusInfo val_to_exodus_info(const val& rInfo) {
    meshioplusplus::ExodusInfo info;
    info.mInfoRecords = val_to_string_vec(rInfo["infoRecords"]);
    const val qa = rInfo["qaRecords"];
    const std::size_t num_qa = qa.isUndefined() || qa.isNull() ? 0 : js_size(qa["length"]);
    for (std::size_t k = 0; k < num_qa; ++k) {
        const std::vector<std::string> parts = val_to_string_vec(qa[js_num(k)]);
        std::array<std::string, 4> record;
        std::copy_n(parts.begin(), std::min(parts.size(), record.size()), record.begin());
        info.mQaRecords.push_back(std::move(record));
    }
    const val assemblies = rInfo["assemblies"];
    const std::size_t num_assemblies =
        assemblies.isUndefined() || assemblies.isNull() ? 0 : js_size(assemblies["length"]);
    for (std::size_t k = 0; k < num_assemblies; ++k) {
        const val a = assemblies[js_num(k)];
        meshioplusplus::ExodusAssembly assembly;
        assembly.mName = a["name"].as<std::string>();
        assembly.mId = static_cast<std::int64_t>(a["id"].as<double>());
        assembly.mType = a["type"].as<int>();
        assembly.mMembers = val_to_string_vec(a["members"]);
        info.mAssemblies.push_back(std::move(assembly));
    }
    return info;
}

#endif  // MESHIOPLUSPLUS_HAS_NETCDF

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
                    const meshioplusplus::CadReadOptions& rCad = {}) {
    if (rFormat == "openfoam") {
        meshioplusplus::OpenFoamInfo info;
        Mesh mesh = meshioplusplus::read_openfoam(rPath, rOptions, info);
        rInfoOut = openfoam_info_to_val(info);
        return mesh;
    }
    if (rFormat == "mdpa") {
        meshioplusplus::MdpaInfo info;
        Mesh mesh = meshioplusplus::read_mdpa(rPath, info, rOptions);
        rInfoOut = mdpa_info_to_val(info);
        return mesh;
    }
    if (rFormat == "ansysinp") {
        meshioplusplus::AnsysInfo info;
        Mesh mesh = meshioplusplus::read_ansysinp(rPath, info);
        rInfoOut = point_cell_sets_info_to_val("ansysinp", info);
        return mesh;
    }
    if (rFormat == "unv") {
        meshioplusplus::UnvInfo info;
        Mesh mesh = meshioplusplus::read_unv(rPath, info, rOptions);
        rInfoOut = point_cell_sets_info_to_val("unv", info);
        return mesh;
    }
    if (rFormat == "gmsh") {
        meshioplusplus::GmshInfo info;
        Mesh mesh = meshioplusplus::read_gmsh(rPath, info, rOptions);
        rInfoOut = gmsh_info_to_val(info);
        return mesh;
    }
    if (rFormat == "mfem") {
        meshioplusplus::NurbsInfo info;
        Mesh mesh = meshioplusplus::read_mfem(rPath, {}, rOptions, info);
        rInfoOut = nurbs_info_to_val(info);
        return mesh;
    }
    if (rFormat == "cad_json") {
        meshioplusplus::BrepInfo info;
        Mesh mesh = meshioplusplus::read_cad_json(rPath, info);
        rInfoOut = brep_info_to_val(info);
        return mesh;
    }
#ifdef MESHIOPLUSPLUS_HAS_OCCT
    if (rFormat == "step" || rFormat == "iges" || rFormat == "openscad") {
        meshioplusplus::BrepInfo info;
        meshioplusplus::OpenScadReadOptions scad_opts;
        scad_opts.mCad = rCad;
        Mesh mesh = rFormat == "step"   ? meshioplusplus::read_step(rPath, info, rCad)
                    : rFormat == "iges" ? meshioplusplus::read_iges(rPath, info, rCad)
                                        : meshioplusplus::read_openscad(rPath, info, scad_opts);
        rInfoOut = brep_info_to_val(info);
        return mesh;
    }
#endif
#ifdef MESHIOPLUSPLUS_HAS_HDF5
    if (rFormat == "med") {
        meshioplusplus::MedInfo info;
        Mesh mesh = meshioplusplus::read_med(rPath, info, rOptions);
        rInfoOut = med_info_to_val(info);
        return mesh;
    }
#endif
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
    if (rFormat == "exodus") {
        meshioplusplus::ExodusInfo info;
        Mesh mesh = meshioplusplus::read_exodus(rPath, info, rOptions);
        rInfoOut = exodus_info_to_val(info);
        return mesh;
    }
#endif
    throw meshioplusplus::ReadError("meshio++ (wasm): '" + rFormat +
                                    "' has no side-channel info in this build" +
                                    compiled_out_hint(rFormat));
}

/**
 * @brief Write `rMesh` to `rPath` as `rFormat`, honouring `rInfo` (a JS
 * object matching `read_with_info`'s own shape) through that format's own
 * Info-bearing writer.
 * @param rEncoding write_mesh's own `{encoding}` option; only gmsh's binary
 *   flag is Info-write-aware today (`write_gmsh41`'s `binary` parameter).
 * @throws meshioplusplus::WriteError if `rFormat` has no Info-bearing writer.
 */
void write_with_info(const std::string& rPath, const Mesh& rMesh, const std::string& rFormat,
                     const val& rInfo, meshioplusplus::WriteEncoding rEncoding) {
    if (rFormat == "openfoam") {
        meshioplusplus::write_openfoam(rPath, rMesh, val_to_openfoam_info(rInfo));
        return;
    }
    if (rFormat == "mfem") {
        meshioplusplus::write_mfem(rPath, rMesh, false, val_to_nurbs_info(rInfo));
        return;
    }
    if (rFormat == "cad_json") {
        meshioplusplus::write_cad_json(rPath, rMesh, val_to_brep_info(rInfo));
        return;
    }
    if (rFormat == "mdpa") {
        meshioplusplus::write_mdpa(rPath, rMesh, val_to_mdpa_info(rInfo));
        return;
    }
    if (rFormat == "ansysinp") {
        meshioplusplus::write_ansysinp(
            rPath, rMesh, val_to_point_cell_sets_info<meshioplusplus::AnsysInfo>(rInfo));
        return;
    }
    if (rFormat == "unv") {
        meshioplusplus::write_unv(rPath, rMesh,
                                  val_to_point_cell_sets_info<meshioplusplus::UnvInfo>(rInfo));
        return;
    }
    if (rFormat == "gmsh" || rFormat == "gmsh22") {
        const auto info = val_to_gmsh_info(rInfo);
        const bool binary = rEncoding == meshioplusplus::WriteEncoding::Binary;
        if (rFormat == "gmsh22")
            meshioplusplus::write_gmsh22(rPath, rMesh, binary, info);
        else
            meshioplusplus::write_gmsh41(rPath, rMesh, binary, info);
        return;
    }
#ifdef MESHIOPLUSPLUS_HAS_HDF5
    if (rFormat == "med") {
        meshioplusplus::write_med(rPath, rMesh, val_to_med_info(rInfo));
        return;
    }
#endif
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
    if (rFormat == "exodus") {
        meshioplusplus::write_exodus(rPath, rMesh, val_to_exodus_info(rInfo));
        return;
    }
#endif
    throw meshioplusplus::WriteError(
        "meshio++ (wasm): '" + rFormat + "' has no side-channel info writer in this build" +
        compiled_out_hint(rFormat) +
        " (writable info formats: openfoam, mdpa, ansysinp, unv, gmsh, med, mfem, cad_json, exodus)");
}

}  // namespace

// ---------------------------------------------------------------------
// Format dispatch goes through the shared registry (registry.hpp), the
// JS-side analogue of Python's extension_to_filetypes in _helpers.py --
// bindings/_core.cpp exposes one function per format and leaves dispatch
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
                         std::initializer_list<const char*> rAllowed) {
    val keys = val::global("Object").call<val>("keys", rObject);
    const unsigned n = keys["length"].as<unsigned>();
    for (unsigned i = 0; i < n; ++i) {
        const std::string key = keys[i].as<std::string>();
        const bool known =
            std::any_of(rAllowed.begin(), rAllowed.end(), [&](const char* k) { return key == k; });
        if (!known)
            throw meshioplusplus::ReadError("meshio++ (wasm): unknown key '" + key + "' in " +
                                            pWhere);
    }
}

std::string settings_string(const val& rObject, const char* pKey, const char* pWhere,
                            bool required = false) {
    val v = rObject[pKey];
    if (v.isUndefined() || v.isNull()) {
        if (required)
            throw meshioplusplus::ReadError(std::string("meshio++ (wasm): ") + pWhere + "." + pKey +
                                            " is required");
        return "";
    }
    return v.as<std::string>();
}

// Throw a genuine, message-carrying JS `Error` from C++. Emscripten's
// -fwasm-exceptions support lets a C++ exception unwind out of an exported
// function without aborting the module, but the resulting JS-side value is a
// bare, message-less `WebAssembly.Exception` -- not useful to a JS caller.
// EM_ASM executes an inline JS snippet synchronously; throwing inside it is a
// plain JS throw at that call site, which propagates normally to the caller
// of the exported function (the standard documented technique for surfacing
// a readable message across the boundary).
[[noreturn]] void throw_js_error(const std::string& rMsg) {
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
        throw_js_error(e.what());
    } catch (...) {
        throw_js_error("meshio++ (wasm): unknown error");
    }
}

// ---------------------------------------------------------------------
// The JS-facing API (see wasm/src/index.mjs for the ergonomic wrapper that
// defaults `format` to "" and awaits module instantiation).
// ---------------------------------------------------------------------

/**
 * @brief Read a mesh file from the Emscripten virtual filesystem.
 * @param rPath virtual FS path (write the bytes there first via `Module.FS`).
 * @param rFormat explicit format key (see `registry_extension_defaults()`), or "" to
 *   infer from `rPath`'s extension.
 * @return a plain JS mesh object (see `mesh_to_val`).
 * @throws meshioplusplus::ReadError on an unknown/unsupported format or a
 *   malformed file.
 */
/// @return a JS array of `rItems`. Built with the no-arg `val::array()` plus
/// per-index `set`, matching every other array construction in this file --
/// embind's container-taking overloads vary across Emscripten versions and this
/// form is unambiguously available.
template <class T>
val js_array_of(const std::vector<T>& rItems) {
    val out = val::array();
    for (std::size_t i = 0; i < rItems.size(); ++i)
        out.set(js_num(i), rItems[i]);
    return out;
}

/// Resolve a read format, falling back to a content sniff (read paths only).
std::string js_resolve_read_format(const std::string& rPath, const std::string& rFormat) {
    try {
        return resolve_format(rPath, rFormat);
    } catch (const meshioplusplus::ReadError&) {
        std::string sniffed = meshioplusplus::sniff_format(rPath);
        if (sniffed.empty())
            throw;
        return sniffed;
    }
}

val read_mesh(const std::string& rPath, const std::string& rFormat) {
    return with_js_errors([&]() -> val {
        const std::string fmt = js_resolve_read_format(rPath, rFormat);
        auto it = registry_readers().find(fmt);
        if (it == registry_readers().end() || !wasm_reads(fmt))
            throw meshioplusplus::ReadError("meshio++ (wasm): unknown or unsupported format '" +
                                            fmt + "'" + compiled_out_hint(fmt));
        return mesh_to_val(it->second(rPath));
    });
}

val med_mesh_names_js(const std::string& rPath) {
    return with_js_errors([&]() -> val {
#ifdef MESHIOPLUSPLUS_HAS_HDF5
        return js_array_of(meshioplusplus::med_mesh_names(rPath));
#else
        throw meshioplusplus::ReadError("MED requires HDF5");
#endif
    });
}

val med_read_named_js(const std::string& rPath, const std::string& rName, int time_step,
                      bool lenient) {
    return with_js_errors([&]() -> val {
#ifdef MESHIOPLUSPLUS_HAS_HDF5
        meshioplusplus::ReadOptions opts;
        opts.mTimeStep = time_step;
        opts.mLenient = lenient;
        meshioplusplus::MedInfo info;
        val out = mesh_to_val(meshioplusplus::read_med_named(rPath, rName, info, opts));
        out.set("info", med_info_to_val(info));
        return out;
#else
        throw meshioplusplus::ReadError("MED requires HDF5");
#endif
    });
}

val openfoam_read_cloud_js(const std::string& rPath, const std::string& rCloud, int time_step,
                           bool lenient) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ReadOptions opts;
        opts.mTimeStep = time_step;
        opts.mLenient = lenient;
        return mesh_to_val(meshioplusplus::read_openfoam_cloud(rPath, rCloud, opts));
    });
}

void med_write_multi_js(const std::string& rPath, const val& rMeshes, const val& rNames,
                        const std::string& rVersion) {
    with_js_errors([&]() {
#ifdef MESHIOPLUSPLUS_HAS_HDF5
        const auto names = emscripten::vecFromJSArray<std::string>(rNames);
        const auto count = js_size(rMeshes["length"]);
        if (count != names.size())
            throw std::invalid_argument("MED: one name per mesh required");
        std::vector<Mesh> meshes;
        std::vector<meshioplusplus::MedInfo> infos;
        meshes.reserve(count);
        for (std::size_t i = 0; i < count; ++i) {
            val input = rMeshes[js_num(i)];
            meshes.push_back(val_to_mesh(input));
            val side = input["info"];
            infos.push_back(side.isNull() || side.isUndefined() ? meshioplusplus::MedInfo{}
                                                                : val_to_med_info(side));
            infos.back().mMeshName = names[i];
        }
        std::vector<const Mesh*> inputs;
        for (const auto& mesh : meshes)
            inputs.push_back(&mesh);
        meshioplusplus::write_med_multi(rPath, inputs, infos, rVersion);
#else
        throw meshioplusplus::WriteError("MED requires HDF5");
#endif
    });
}

/**
 * @brief Selective read: geometry only, or only the named data arrays.
 * @param rPath virtual FS path to read.
 * @param rFormat explicit format key, or "" to infer from the extension.
 * @param points_only skip every data array.
 * @param rArrays JS array of names to keep; `null`/`undefined` keeps every
 *   array, an empty array keeps none. That distinction is deliberate.
 * @param time_step which step of a multi-step file to materialize: 0 (the
 *   default) is the first, negative counts from the end. Out of range throws
 *   naming the available count. Honoured by formats carrying a time series
 *   (currently exodus); ignored by the rest.
 * @param lenient downgrade "this reader cannot represent construct X" errors to
 *   a warning plus a skip (currently mdpa's Table/Geometries/Mesh/Constraints
 *   blocks, and VTKHDF's poly-vertex/poly-line/strip cells). Not "ignore all
 *   errors": a malformed file still throws.
 * @param rPiece keep only this piece of a partitioned file (VTKHDF partitions or
 *   composite blocks): a number, 0 the first, negative counting from the end.
 *   `null`/`undefined` merges every piece into one mesh with one cell region per
 *   piece. Out of range throws naming the piece count.
 * @param drop_ghosts when true, remove the ghost cells (halo) of a partitioned
 *   `.pvtu`/`.pvtp`/`.pvd` (every cell with a `vtkGhostType` bit set, and the
 *   points only they used); every other reader ignores it.
 * @param info when true and the format has a side channel (`format_supports_info`:
 *   openfoam/med/mdpa/ansysinp/unv/gmsh/exodus), attach it to the result as
 *   `.info` (`{format, ...}`, shape per format -- see doc/wasm.md); ignored
 *   for any other format, rather than throwing, so a caller can always pass
 *   `info: true` and check `mesh.info` itself. `pointsOnly`/`arrays` are only
 *   honoured for the formats whose Info-bearing reader takes a `ReadOptions`
 *   (med, mdpa, gmsh, exodus, unv); openfoam/ansysinp have no selective-read
 *   path with or without info, exactly as they have none without `info`.
 *
 * @param rCadRead STEP and IGES (the full artifact, with OpenCASCADE):
 *   `{deflection, angularDeflection, heal, sewTolerance}`, each optional --
 *   `CadReadOptions`; the heal report is the `heal` member of the B-rep's
 *   file-level JSON in `.info`.
 *
 * Formats without a native selective path are read whole and filtered, so the
 * result is the same either way -- only the cost differs.
 */
val read_mesh_selective(const std::string& rPath, const std::string& rFormat, bool points_only,
                        const val& rArrays, int time_step, bool lenient, const val& rPiece,
                        bool drop_ghosts, bool info, const val& rCadRead) {
    return with_js_errors([&]() -> val {
        const std::string fmt = js_resolve_read_format(rPath, rFormat);
        meshioplusplus::ReadOptions opts;
        opts.mPointsOnly = points_only;
        opts.mTimeStep = time_step;
        opts.mLenient = lenient;
        if (drop_ghosts)
            opts.mGhosts = meshioplusplus::GhostPolicy::Drop;
        if (!rPiece.isNull() && !rPiece.isUndefined()) {
            opts.mPiece = static_cast<std::int64_t>(rPiece.as<double>());
            opts.mPieceSet = true;
        }
        if (!rArrays.isNull() && !rArrays.isUndefined())
            opts.mDataArrays = emscripten::vecFromJSArray<std::string>(rArrays);
        if (!wasm_reads(fmt))
            throw meshioplusplus::ReadError("meshio++ (wasm): unknown or unsupported format '" +
                                            fmt + "'" + compiled_out_hint(fmt));
        // `cadRead` (STEP and IGES): `{deflection, angularDeflection, heal,
        // sewTolerance}`, each optional.
        meshioplusplus::CadReadOptions cad;
        if (!rCadRead.isNull() && !rCadRead.isUndefined()) {
            const auto num = [&](const char* pKey, double& rOut) {
                const val v = rCadRead[pKey];
                if (!v.isNull() && !v.isUndefined())
                    rOut = v.as<double>();
            };
            num("deflection", cad.mDeflection);
            num("angularDeflection", cad.mAngularDeflection);
            num("sewTolerance", cad.mSewTolerance);
            const val heal = rCadRead["heal"];
            cad.mHeal = !heal.isNull() && !heal.isUndefined() && heal.as<bool>();
        }
        if ((cad.mHeal || cad.mSewTolerance != 0.0 || cad.mDeflection != 0.0 ||
             cad.mAngularDeflection != 0.5) &&
            (fmt == "step" || fmt == "iges") && !info) {
            // The CAD options reach the info-bearing reader only.
            val info_val;
            return mesh_to_val(read_with_info(rPath, fmt, opts, info_val, cad));
        }
        if (info && format_reads_info(fmt)) {
            val info_val;
            Mesh mesh = read_with_info(rPath, fmt, opts, info_val, cad);
            val out = mesh_to_val(mesh);
            out.set("info", info_val);
            return out;
        }
        return mesh_to_val(meshioplusplus::registry_read(rPath, fmt, opts));
    });
}

/**
 * @brief Summarize a file without loading its heavy arrays.
 * @return `{numPoints, pointDim, numCells, cellBlocks: [{type, numCells,
 *   nodesPerCell, ragged}], pointDataNames, cellDataNames, fieldDataNames,
 *   format, fellBackToFullRead, bboxMin?, bboxMax?}`.
 *
 * `bboxMin`/`bboxMax` are present only when a box was computed -- omitted
 * rather than null, so "not computed" cannot read as a box at the origin.
 * `fellBackToFullRead` says whether the summary was actually cheap.
 */
val read_metadata_js(const std::string& rPath, const std::string& rFormat) {
    return with_js_errors([&]() -> val {
        const std::string fmt = js_resolve_read_format(rPath, rFormat);
        const meshioplusplus::MeshMetadata meta =
            meshioplusplus::registry_read_metadata(rPath, fmt, meshioplusplus::ReadOptions{});

        val blocks = val::array();
        for (std::size_t i = 0; i < meta.mCellBlocks.size(); ++i) {
            val entry = val::object();
            entry.set("type", meta.mCellBlocks[i].mType);
            entry.set("numCells", static_cast<double>(meta.mCellBlocks[i].mNumCells));
            entry.set("nodesPerCell", static_cast<double>(meta.mCellBlocks[i].mNodesPerCell));
            entry.set("ragged", meta.mCellBlocks[i].mRagged);
            blocks.set(js_num(i), entry);
        }

        val out = val::object();
        out.set("numPoints", static_cast<double>(meta.mNumPoints));
        out.set("pointDim", static_cast<double>(meta.mPointDim));
        out.set("numCells", static_cast<double>(meta.NumCells()));
        out.set("cellBlocks", blocks);
        out.set("pointDataNames", js_array_of(meta.mPointDataNames));
        out.set("cellDataNames", js_array_of(meta.mCellDataNames));
        out.set("fieldDataNames", js_array_of(meta.mFieldDataNames));
        out.set("format", meta.mFormat);
        out.set("fellBackToFullRead", meta.mFellBackToFullRead);
        // Always present (empty for a format with no time concept), so a caller
        // can read `.timeValues.length` without first testing for the key. This
        // is the count `readMeshSelective`'s `timeStep` may name.
        out.set("timeValues", js_array_of(meta.mTimeValues));
        // Always present too (empty on a native metadata path, or for a format
        // with no regions), so a caller can iterate without testing the key.
        val regions = val::array();
        for (std::size_t i = 0; i < meta.mRegions.size(); ++i) {
            const meshioplusplus::RegionSummary& r = meta.mRegions[i];
            val entry = val::object();
            entry.set("name", r.mName);
            entry.set("kind", std::string(meshioplusplus::region_kind_name(r.mKind)));
            entry.set("dim", r.mDim);
            entry.set("tag", static_cast<double>(r.mTag));
            entry.set("numEntries", static_cast<double>(r.mNumEntries));
            regions.set(js_num(i), entry);
        }
        out.set("regions", regions);
        if (meta.mHasBBox) {
            out.set("bboxMin", js_array_of(std::vector<double>{meta.mBBoxMin[0], meta.mBBoxMin[1],
                                                               meta.mBBoxMin[2]}));
            out.set("bboxMax", js_array_of(std::vector<double>{meta.mBBoxMax[0], meta.mBBoxMax[1],
                                                               meta.mBBoxMax[2]}));
        }
        return out;
    });
}

/// @return whether `rFormat` has a native selective-read path.
bool reader_supports_options_js(const std::string& rFormat) {
    return meshioplusplus::registry_reader_supports_options(rFormat);
}

// ---------------------------------------------------------------------
// Write options (encoding/codec/floatFormat) and "written paths": a MEMFS
// snapshot diff around a write, since registry_write_ex()/the per-format
// writers have no core-level notion of "every path this touched" (a follow-up
// core change returning that directly, reaching every flat binding, is a
// roadmap remainder -- see doc/wasm.md). Exact for any present or future
// sibling writer with zero core change, at the cost of a directory walk.
// ---------------------------------------------------------------------

namespace {

using FileFingerprint = std::pair<std::uintmax_t, std::filesystem::file_time_type>;
using DirSnapshot = std::map<std::string, FileFingerprint>;

// The directory a virtual-FS path's writer(s) touch. Root-level paths (no
// parent component) snapshot "." rather than "" (which std::filesystem
// treats as non-existent).
std::filesystem::path memfs_dir_of(const std::string& rPath) {
    std::filesystem::path parent = std::filesystem::path(rPath).parent_path();
    return parent.empty() ? std::filesystem::path(".") : parent;
}

DirSnapshot snapshot_dir(const std::filesystem::path& rDir) {
    DirSnapshot out;
    std::error_code ec;
    if (!std::filesystem::exists(rDir, ec) || ec)
        return out;
    std::filesystem::recursive_directory_iterator it(rDir, ec), end;
    for (; !ec && it != end; it.increment(ec)) {
        const std::filesystem::directory_entry& entry = *it;
        std::error_code type_ec;
        if (!entry.is_regular_file(type_ec) || type_ec)
            continue;
        std::error_code size_ec, time_ec;
        const std::uintmax_t size = entry.file_size(size_ec);
        const std::filesystem::file_time_type mtime = entry.last_write_time(time_ec);
        if (size_ec || time_ec)
            continue;
        out.emplace(entry.path().string(), FileFingerprint{size, mtime});
    }
    return out;
}

// MEMFS mtimes have millisecond resolution, so a file rewritten with
// identical size within the same millisecond as its previous write is
// indistinguishable from an untouched one by (size, mtime) alone. If any
// entry already on disk sits in the current millisecond, spin (there is
// nothing to yield to in this synchronous call path) until the clock visibly
// advances -- capped at 2ms, comfortably above one MEMFS tick -- so every
// write that happens after this point is guaranteed a fresh mtime. A no-op,
// and therefore free, whenever nothing on disk is that recent.
void ensure_new_write_tick(const DirSnapshot& rBefore) {
    using Clock = std::filesystem::file_time_type::clock;
    const auto now_ms = std::chrono::time_point_cast<std::chrono::milliseconds>(Clock::now());
    const bool tied = std::any_of(rBefore.begin(), rBefore.end(), [&](const auto& rEntry) {
        return std::chrono::time_point_cast<std::chrono::milliseconds>(rEntry.second.second) ==
               now_ms;
    });
    if (!tied)
        return;
    const auto deadline = Clock::now() + std::chrono::milliseconds(2);
    while (std::chrono::time_point_cast<std::chrono::milliseconds>(Clock::now()) == now_ms) {
        if (Clock::now() > deadline)
            break;
    }
}

// Every path new or changed (by size or mtime) since `rBefore`, sorted.
std::vector<std::string> written_paths_since(const std::filesystem::path& rDir,
                                             const DirSnapshot& rBefore) {
    DirSnapshot after = snapshot_dir(rDir);
    std::vector<std::string> changed;
    for (const auto& [path, fp] : after) {
        auto found = rBefore.find(path);
        if (found == rBefore.end() || found->second != fp)
            changed.push_back(path);
    }
    std::sort(changed.begin(), changed.end());
    return changed;
}

val string_array_from(const std::vector<std::string>& rPaths) {
    val out = val::array();
    for (const std::string& p : rPaths)
        out.call<void>("push", p);
    return out;
}

/**
 * @brief Parses `{encoding, codec, floatFormat, shareFaces}` (write_mesh/convert's third
 * options bag) into a `WriteOptions`. Unset/empty fields keep
 * `registry_write_ex`'s all-defaults fast path (byte-identical to the plain
 * registry writer). There is deliberately no gzip level or VTK 4.2/5.1
 * selector -- `WriteOptions` has neither (gzip level 4 is a fixed registry
 * default; `vtk42`/`vtk51` are separate format keys, not a `vtk` option).
 * `info` (see `write_mesh`) is accepted as a key here too, so a caller who
 * passes it does not trip the "unknown key" check -- it is read separately
 * by `write_mesh`, not part of `WriteOptions`.
 * @throws meshioplusplus::ReadError on an unknown key, or an unknown
 *         `encoding`/`codec` name.
 */
meshioplusplus::WriteOptions write_options_from_val(const val& rOptions) {
    meshioplusplus::WriteOptions opts;
    if (rOptions.isUndefined() || rOptions.isNull())
        return opts;
    check_settings_keys(rOptions, "the write options",
                        {"encoding", "codec", "floatFormat", "shareFaces", "info"});
    opts.mEncoding = meshioplusplus::pipeline_encoding_from_name(
        settings_string(rOptions, "encoding", "options"));
    const std::string codec = settings_string(rOptions, "codec", "options");
    if (!codec.empty()) {
        opts.mCodec = meshioplusplus::pipeline_codec_from_name(codec);
        opts.mCodecSet = true;
    }
    opts.mFloatFormat = settings_string(rOptions, "floatFormat", "options");
    const val share_faces = rOptions["shareFaces"];
    opts.mShareFaces =
        !share_faces.isUndefined() && !share_faces.isNull() && share_faces.as<bool>();
    return opts;
}

/**
 * @brief The `info` object to write, if any: `rOptions.info` when given,
 * else `rMeshObj.info` when its own `format` field matches `rFormat` (a read
 * with `info: true` round-tripping transparently back through a write with
 * no extra plumbing). `val::undefined()` when neither applies.
 */
val effective_write_info(const val& rMeshObj, const val& rOptions, const std::string& rFormat) {
    if (!rOptions.isUndefined() && !rOptions.isNull()) {
        val opt_info = rOptions["info"];
        if (!opt_info.isUndefined() && !opt_info.isNull())
            return opt_info;
    }
    val mesh_info = rMeshObj["info"];
    if (mesh_info.isUndefined() || mesh_info.isNull())
        return val::undefined();
    val mesh_format = mesh_info["format"];
    if (mesh_format.isUndefined() || mesh_format.isNull())
        return val::undefined();
    const auto format = mesh_format.as<std::string>();
    if (format != rFormat && !(format == "gmsh" && rFormat == "gmsh22"))
        return val::undefined();
    return mesh_info;
}

}  // namespace

/**
 * @brief Write a mesh object to the Emscripten virtual filesystem.
 * @param rPath virtual FS path to write (read the bytes back out via
 *   `Module.FS` afterward).
 * @param rMeshObj a plain JS mesh object (see `mesh_to_val`'s shape).
 * @param rFormat explicit format key, or "" to infer from `rPath`'s extension.
 * @param rOptions optional `{encoding, codec, floatFormat, info}` (see
 *   `write_options_from_val`); omitted/empty reproduces the pre-A6 write
 *   exactly. `info` (or, failing that, a `mesh.info` whose own `format`
 *   matches) routes the write through that format's side-channel writer
 *   instead of the plain registry one -- see `write_with_info`.
 * @return every virtual-FS path this write touched (new or changed), sorted --
 *   more than one for a multi-file writer (`.xdmf` + its `.h5` companion, an
 *   OpenFOAM `polyMesh` directory's files, ...).
 * @throws meshioplusplus::WriteError on an unknown/write-unsupported format,
 *   an option the format cannot honour, `info` given for a format with no
 *   Info-bearing writer, or malformed input.
 */
val write_gltf_mesh(const std::string& rPath, const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::GltfWriteOptions opts;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "glTF options",
                                {"colorBy", "cmap", "component", "vmin", "vmax", "splitAngle",
                                 "upAxis", "scale", "container", "normalWeight", "normals",
                                 "fields", "recenter", "byRegion", "unlit", "nanColor"});
            const auto present = [&](const char* pKey) {
                return !rOptions[pKey].isUndefined() && !rOptions[pKey].isNull();
            };
            if (present("colorBy"))
                opts.mColorBy = settings_string(rOptions, "colorBy", "glTF options");
            if (present("cmap"))
                opts.mCmap = settings_string(rOptions, "cmap", "glTF options");
            if (present("nanColor"))
                opts.mNanColor = settings_string(rOptions, "nanColor", "glTF options");
            if (present("upAxis"))
                opts.mUpAxis = meshioplusplus::gltf_up_axis_from_name(
                    settings_string(rOptions, "upAxis", "glTF options"));
            if (present("container"))
                opts.mContainer = meshioplusplus::gltf_container_from_name(
                    settings_string(rOptions, "container", "glTF options"));
            if (present("normalWeight"))
                opts.mNormalWeight = meshioplusplus::sdf_weight_from_name(
                    settings_string(rOptions, "normalWeight", "glTF options"));
            if (present("component"))
                opts.mComponent = rOptions["component"].as<int>();
            if (present("vmin"))
                opts.mVMin = rOptions["vmin"].as<double>();
            if (present("vmax"))
                opts.mVMax = rOptions["vmax"].as<double>();
            if (present("splitAngle"))
                opts.mSplitAngle = rOptions["splitAngle"].as<double>();
            if (present("scale"))
                opts.mScale = rOptions["scale"].as<double>();
            if (present("normals"))
                opts.mNormals = rOptions["normals"].as<bool>();
            if (present("fields"))
                opts.mFields = rOptions["fields"].as<bool>();
            if (present("recenter"))
                opts.mRecenter = rOptions["recenter"].as<bool>();
            if (present("byRegion"))
                opts.mByRegion = rOptions["byRegion"].as<bool>();
            if (present("unlit"))
                opts.mUnlit = rOptions["unlit"].as<bool>();
        }
        const auto dir = memfs_dir_of(rPath);
        const DirSnapshot before = snapshot_dir(dir);
        ensure_new_write_tick(before);
        meshioplusplus::detail::provenance_begin_write();
        meshioplusplus::write_gltf(rPath, val_to_mesh(rMeshObj), opts);
        return string_array_from(written_paths_since(dir, before));
    });
}

val write_mesh(const std::string& rPath, const val& rMeshObj, const std::string& rFormat,
               const val& rOptions) {
    return with_js_errors([&]() -> val {
        std::string fmt = resolve_write_format(rPath, rFormat);
        // Kept ahead of registry_write_ex() purely so the "unknown format"
        // error text is unchanged from before A6 (registry_write_ex's own
        // message for the same case differs slightly).
        if (registry_writers().find(fmt) == registry_writers().end())
            throw meshioplusplus::WriteError(
                "meshio++ (wasm): unknown, read-only, or unsupported format '" + fmt + "'" +
                compiled_out_hint(fmt));
        const val info = effective_write_info(rMeshObj, rOptions, fmt);
        const meshioplusplus::WriteOptions opts = write_options_from_val(rOptions);
        const std::filesystem::path dir = memfs_dir_of(rPath);
        const DirSnapshot before = snapshot_dir(dir);
        ensure_new_write_tick(before);
        if (info.isUndefined()) {
            // registry_write_ex() itself calls provenance_begin_write(), so
            // there is no separate call here (unlike before A6, which called
            // the registry writer directly).
            meshioplusplus::registry_write_ex(rPath, val_to_mesh(rMeshObj), fmt, opts);
        } else {
            if (!format_supports_info(fmt) && fmt != "gmsh22")
                throw meshioplusplus::WriteError(
                    "meshio++ (wasm): format '" + fmt +
                    "' has no side-channel 'info' writer, but info was given for it");
            meshioplusplus::detail::provenance_begin_write();  // write_with_info bypasses
                                                               // registry_write_ex
            write_with_info(rPath, val_to_mesh(rMeshObj), fmt, info, opts.mEncoding);
        }
        return string_array_from(written_paths_since(dir, before));
    });
}

/**
 * @brief Read `inPath` and immediately write it to `outPath` (both on the
 * virtual FS), without round-tripping through a JS object. Mirrors the CLI's
 * `convert` subcommand.
 * @param rOptions optional `{inFormat, outFormat, encoding, codec,
 *   floatFormat}` is handled by the JS wrapper; this binding takes the two
 *   resolved format strings plus the parsed write options directly.
 * @return every virtual-FS path the write touched (new or changed), sorted.
 */
val convert(const std::string& rInPath, const std::string& rInFormat, const std::string& rOutPath,
            const std::string& rOutFormat, const val& rOptions) {
    return with_js_errors([&]() -> val {
        std::string rfmt = resolve_format(rInPath, rInFormat);
        std::string wfmt = resolve_write_format(rOutPath, rOutFormat);
        auto rit = registry_readers().find(rfmt);
        if (rit == registry_readers().end() || !wasm_reads(rfmt))
            throw meshioplusplus::ReadError(
                "meshio++ (wasm): unknown or unsupported input format '" + rfmt + "'" +
                compiled_out_hint(rfmt));
        if (registry_writers().find(wfmt) == registry_writers().end())
            throw meshioplusplus::WriteError(
                "meshio++ (wasm): unknown, read-only, or unsupported output format '" + wfmt + "'" +
                compiled_out_hint(wfmt));
        Mesh mesh = rit->second(rInPath);
        const meshioplusplus::WriteOptions opts = write_options_from_val(rOptions);
        const std::filesystem::path dir = memfs_dir_of(rOutPath);
        const DirSnapshot before = snapshot_dir(dir);
        ensure_new_write_tick(before);
        meshioplusplus::registry_write_ex(rOutPath, std::move(mesh), wfmt, opts);
        return string_array_from(written_paths_since(dir, before));
    });
}

/**
 * @brief Read `rInPath` and write a *renderable surface* of it to `rOutPath`,
 * without round-tripping through a JS object.
 *
 * The one operation a browser viewer cannot express with the existing
 * bindings. `readMesh` -> `extractSkin` -> `writeMesh` would do the same
 * thing, but the JS mesh representation is flat and drops multi-component
 * (vector/tensor) data, so every such array would be lost on the way to the
 * renderer. Staying inside C++ keeps them.
 *
 * A mesh with skinnable 3D cells becomes its boundary; anything else (a
 * surface, a curve, a point cloud) passes through. Either way the result is
 * linearized, because the target is a triangle/polygon renderer with no
 * concept of a mid-side node -- drawing `triangle6` connectivity verbatim
 * produces visible garbage rather than a curved triangle.
 */
void convert_surface(const std::string& rInPath, const std::string& rInFormat,
                     const std::string& rOutPath, const std::string& rOutFormat) {
    with_js_errors([&]() {
        std::string rfmt = resolve_format(rInPath, rInFormat);
        std::string wfmt = resolve_write_format(rOutPath, rOutFormat);
        auto rit = registry_readers().find(rfmt);
        auto wit = registry_writers().find(wfmt);
        if (rit == registry_readers().end() || !wasm_reads(rfmt))
            throw meshioplusplus::ReadError(
                "meshio++ (wasm): unknown or unsupported input format '" + rfmt + "'" +
                compiled_out_hint(rfmt));
        if (wit == registry_writers().end())
            throw meshioplusplus::WriteError(
                "meshio++ (wasm): unknown, read-only, or unsupported output format '" + wfmt + "'" +
                compiled_out_hint(wfmt));

        Mesh mesh = rit->second(rInPath);
        meshioplusplus::ConvertCellsOptions linearize;
        linearize.mMode = meshioplusplus::ConvertCellsMode::Linearize;

        if (meshioplusplus::has_skinnable_cells(mesh)) {
            // record_parent_ids, then gather: extract_surface drops cell data,
            // and colouring a solid by its per-cell tag is the common case.
            Mesh surface = meshioplusplus::extract_surface(mesh, /*recordParentIds=*/true);
            gather_cell_data_onto_surface(mesh, surface);
            // Linearize after gathering; convert_cells carries cell data 1:1.
            surface = meshioplusplus::convert_cells(surface, linearize).mMesh;
            // The parent ids are plumbing, not something to colour by.
            surface = meshioplusplus::data_drop(surface, meshioplusplus::DataLocation::Cell,
                                                {"surface:parent_cell"},
                                                /*ignore_missing=*/true);
            // See write_mesh()'s comment: bound scope-less notes to this
            // write, called after the ops above so any notes THEY raised are
            // dropped rather than misattributed here, matching every other
            // scope-less write entry point.
            meshioplusplus::detail::provenance_begin_write();
            wit->second(rOutPath, surface);
            return;
        }
        Mesh linearized = meshioplusplus::convert_cells(mesh, linearize).mMesh;
        meshioplusplus::detail::provenance_begin_write();
        wit->second(rOutPath, std::move(linearized));
    });
}

namespace {

/**
 * The step dispatch itself lives in the core (`operations/pipeline.hpp`,
 * `apply_pipeline_step`) since v9.11.0 -- this file only converts between the
 * viewer's camelCase `{op, ...params}` objects and the core's PascalCase
 * `PipelineStep` vocabulary. The two casings differ by exactly the first
 * character, so the mapping is mechanical in both directions and the old
 * `apply_one_op` op table cannot drift from the settings.json one: they are
 * the same table.
 */

/// camelCase -> PascalCase (`removeOrphans` -> `RemoveOrphans`).
std::string pascal_case_key(std::string key) {
    if (!key.empty())
        key[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(key[0])));
    return key;
}

/// PascalCase -> camelCase (`PointsWelded` -> `pointsWelded`) for the step
/// report, whose key names predate the PascalCase vocabulary and are a
/// browser-viewer contract (`protocol.ts` `OpStepReport`).
std::string camel_case_key(std::string key) {
    if (!key.empty())
        key[0] = static_cast<char>(std::tolower(static_cast<unsigned char>(key[0])));
    return key;
}

/// One step-parameter value out of a JS value. Arrays must be homogeneous
/// numbers or strings -- the same closed set the JSON front-end accepts.
meshioplusplus::PipelineValue val_to_pipeline_value(const val& rValue, const std::string& rKey) {
    const std::string type = rValue.typeOf().as<std::string>();
    if (type == "boolean")
        return rValue.as<bool>();
    if (type == "number")
        return rValue.as<double>();
    if (type == "string")
        return rValue.as<std::string>();
    if (rValue.isArray()) {
        const unsigned n = rValue["length"].as<unsigned>();
        if (n == 0)
            return std::vector<std::string>{};
        if (rValue[0].typeOf().as<std::string>() == "string") {
            std::vector<std::string> out;
            out.reserve(n);
            for (unsigned i = 0; i < n; ++i)
                out.push_back(rValue[i].as<std::string>());
            return out;
        }
        std::vector<double> out;
        out.reserve(n);
        for (unsigned i = 0; i < n; ++i)
            out.push_back(rValue[i].as<double>());
        return out;
    }
    throw meshioplusplus::ReadError("meshio++ (wasm): op parameter '" + rKey +
                                    "' has an unsupported value type");
}

/// A `{op, ...params}` spec -> the core `PipelineStep`. `null`/`undefined`
/// values mean "use the default", exactly as the old per-key readers did.
meshioplusplus::PipelineStep val_to_step(const val& rSpec) {
    meshioplusplus::PipelineStep step;
    step.mOp = pascal_case_key(rSpec["op"].as<std::string>());
    val keys = val::global("Object").call<val>("keys", rSpec);
    const unsigned n = keys["length"].as<unsigned>();
    for (unsigned i = 0; i < n; ++i) {
        const std::string key = keys[i].as<std::string>();
        if (key == "op")
            continue;
        val v = rSpec[key];
        if (v.isUndefined() || v.isNull())
            continue;
        step.mParams.emplace(pascal_case_key(key), val_to_pipeline_value(v, key));
    }
    return step;
}

/**
 * @brief Apply one operation, appending its counters to `rSteps`.
 *
 * Every operation runs on the **full-dimensional** mesh, before any boundary
 * extraction -- smoothing a solid's skin and smoothing a solid are different
 * things, and the second is what the user asked for.
 */
Mesh apply_one_op(Mesh mesh, const val& rSpec, val& rSteps, val& rWarnings) {
    // Echo the caller's own op spelling in the report; counters go back in
    // camelCase. Both are the pre-v9.11.0 contract, unchanged.
    const std::string op = rSpec["op"].as<std::string>();
    meshioplusplus::PipelineStep step = val_to_step(rSpec);
    {
        // The unknown-op error is a contract too: it must carry the CALLER'S
        // spelling ("teleport"), not the PascalCase one the converter made.
        bool known = false;
        for (const auto& entry : meshioplusplus::pipeline_op_table())
            known = known || entry.first == step.mOp;
        if (!known)
            throw meshioplusplus::ReadError("meshio++ (wasm): unknown operation '" + op + "'");
    }
    meshioplusplus::PipelineReport report;
    mesh = meshioplusplus::apply_pipeline_step(std::move(mesh), std::move(step), report);
    for (const auto& entry : report.mSteps) {
        val step = val::object();
        step.set("op", op);
        for (const auto& counter : entry.mCounters)
            step.set(camel_case_key(counter.first), counter.second);
        rSteps.call<void>("push", step);
    }
    for (const auto& warning : report.mWarnings)
        rWarnings.call<void>("push", warning);
    return mesh;
}

}  // namespace

namespace {

/**
 * @brief Read `rInPath`, apply an operation pipeline, and return the renderable
 * surface -- the shared front half of `convertSurfaceOps` and
 * `surfaceBuffersOps`.
 *
 * Volume cells are skinned (with `surface:parent_cell`, dropped unless
 * `keepProvenance`), their cell data gathered onto the facets, and the result
 * linearized; a mesh with nothing to skin is only linearized.
 */
Mesh display_surface(const std::string& rInPath, const std::string& rInFormat, const val& rOps,
                     bool keepProvenance, val& rSteps, val& rWarnings) {
    const std::string rfmt = resolve_format(rInPath, rInFormat);
    auto rit = registry_readers().find(rfmt);
    if (rit == registry_readers().end() || !wasm_reads(rfmt))
        throw meshioplusplus::ReadError("meshio++ (wasm): unknown or unsupported input format '" +
                                        rfmt + "'" + compiled_out_hint(rfmt));

    Mesh mesh = rit->second(rInPath);
    const unsigned n = rOps["length"].as<unsigned>();
    for (unsigned i = 0; i < n; ++i)
        mesh = apply_one_op(std::move(mesh), rOps[i], rSteps, rWarnings);

    // From here on this is `convert_surface`'s tail, unchanged.
    meshioplusplus::ConvertCellsOptions linearize;
    linearize.mMode = meshioplusplus::ConvertCellsMode::Linearize;

    if (!meshioplusplus::has_skinnable_cells(mesh))
        return meshioplusplus::convert_cells(mesh, linearize).mMesh;
    Mesh surface = meshioplusplus::extract_surface(mesh, /*recordParentIds=*/true);
    gather_cell_data_onto_surface(mesh, surface);
    surface = meshioplusplus::convert_cells(surface, linearize).mMesh;
    if (!keepProvenance)
        surface = meshioplusplus::data_drop(surface, meshioplusplus::DataLocation::Cell,
                                            {"surface:parent_cell"},
                                            /*ignore_missing=*/true);
    return surface;
}

// PolyData section of a block, in VTK's canonical cell order. The same
// classification as the VTP writer's (`formats/vtp.cpp`), so a surface handed
// over as buffers numbers its cells exactly as the VTP file of it does; the
// smoke test compares the two.
int display_section_of(const Mesh::CellView& rCb) {
    const std::string& type = rCb.Type();
    if (rCb.IsPolyhedron())
        throw meshioplusplus::WriteError(
            "meshio++ (wasm): a display surface cannot hold polyhedron cells");
    if (type == "vertex")
        return 0;
    if (type == "line")
        return 1;
    if (type == "triangle" || type == "quad" || type == "polygon")
        return 2;
    throw meshioplusplus::WriteError("meshio++ (wasm): a display surface cannot hold '" + type +
                                     "' cells");
}

// One or more same-dtype arrays, concatenated, as the typed array vtk.js's own
// VTP reader would have made of them: the dtype unchanged, except that Int64
// and UInt64 (which vtk.js narrows to their low 32 bits) become Int32Array or
// Uint32Array when every value fits, and Float64Array when one does not, so
// nothing is truncated.
val display_typed_array(const std::vector<const NDArray*>& rParts) {
    std::size_t total = 0;
    for (const NDArray* p_part : rParts)
        total += p_part->Size();
    const DType dt = rParts.empty() ? DType::Float64 : rParts.front()->Dtype();
    return meshioplusplus::detail::dispatch_dtype(dt, [&]<class T>() -> val {
        if constexpr (sizeof(T) == 8 && std::is_integral_v<T>) {
            using Narrow = std::conditional_t<std::is_signed_v<T>, std::int32_t, std::uint32_t>;
            bool fits = true;
            for (const NDArray* p_part : rParts) {
                const T* src = p_part->As<T>();
                for (std::size_t i = 0; fits && i < p_part->Size(); ++i)
                    fits = static_cast<T>(static_cast<Narrow>(src[i])) == src[i];
            }
            if (fits) {
                std::vector<Narrow> tmp;
                tmp.reserve(total);
                for (const NDArray* p_part : rParts) {
                    const T* src = p_part->As<T>();
                    for (std::size_t i = 0; i < p_part->Size(); ++i)
                        tmp.push_back(static_cast<Narrow>(src[i]));
                }
                val arr = val::global(std::is_signed_v<T> ? "Int32Array" : "Uint32Array")
                              .new_(js_num(total));
                arr.call<void>("set", val(emscripten::typed_memory_view(tmp.size(), tmp.data())));
                return arr;
            }
            std::vector<double> tmp;
            tmp.reserve(total);
            for (const NDArray* p_part : rParts) {
                const T* src = p_part->As<T>();
                for (std::size_t i = 0; i < p_part->Size(); ++i)
                    tmp.push_back(static_cast<double>(src[i]));
            }
            return float64_array_from(tmp.data(), tmp.size());
        } else {
            val arr = val::global(js_typed_array_ctor(dt)).new_(js_num(total));
            std::size_t offset = 0;
            for (const NDArray* p_part : rParts) {
                arr.call<void>("set",
                               val(emscripten::typed_memory_view(p_part->Size(), p_part->As<T>())),
                               js_num(offset));
                offset += p_part->Size();
            }
            return arr;
        }
    });
}

// Components of one tuple: the product of the trailing dimensions (a 3x3
// tensor per row is nine), one for a flat array.
std::size_t display_components(const NDArray& rA) {
    std::size_t k = 1;
    for (std::size_t d = 1; d < rA.Shape().size(); ++d)
        k *= rA.Shape()[d];
    return k;
}

val display_data_entry(const std::string& rName, val values, std::size_t Components) {
    val entry = val::object();
    entry.set("name", rName);
    entry.set("values", values);
    entry.set("components", static_cast<double>(Components));
    return entry;
}

/**
 * @brief A surface as the arrays a `vtkPolyData` is built from.
 *
 * Points are three components (2-D padded with zero z), Float32Array when the
 * mesh's are float32 and Float64Array otherwise. Cells are three Uint32Arrays in
 * VTK's legacy layout (a count, then the ids) for the Verts, Lines and Polys
 * sections, filled in the VTP writer's stable partition of the block order;
 * cell data follows that order. Arrays are listed by sorted name, as the VTP
 * file lists them.
 */
val surface_to_buffers(const Mesh& rSurface) {
    const std::size_t nblocks = rSurface.NumCellBlocks();
    std::vector<int> section(nblocks);
    for (std::size_t bi = 0; bi < nblocks; ++bi)
        section[bi] = display_section_of(rSurface.Cells(bi));

    std::vector<std::size_t> block_order;
    block_order.reserve(nblocks);
    std::vector<std::uint32_t> cells[3];
    const auto narrow = [](std::int64_t Id) {
        if (Id < 0 || Id > std::numeric_limits<std::uint32_t>::max())
            throw meshioplusplus::WriteError("meshio++ (wasm): point index " + std::to_string(Id) +
                                             " does not fit in a 32-bit cell array");
        return static_cast<std::uint32_t>(Id);
    };
    for (int want = 0; want < 3; ++want)
        for (std::size_t bi = 0; bi < nblocks; ++bi) {
            if (section[bi] != want)
                continue;
            block_order.push_back(bi);
            const Mesh::CellView cb = rSurface.Cells(bi);
            std::vector<std::uint32_t>& out = cells[want];
            if (cb.IsRagged()) {
                for (std::size_t r = 0; r < cb.NumCells(); ++r) {
                    const std::size_t sz = cb.RowSize(r);
                    const std::int64_t* row = cb.Row(r);
                    out.push_back(static_cast<std::uint32_t>(sz));
                    for (std::size_t j = 0; j < sz; ++j)
                        out.push_back(narrow(row[j]));
                }
                continue;
            }
            const NDArray& conn_array = cb.Conn();
            const std::size_t k = cols_of(conn_array);
            if (want == 0 && k != 1)
                throw meshioplusplus::WriteError(
                    "meshio++ (wasm): vertex cells must have exactly one node");
            out.reserve(out.size() + cb.NumCells() * (k + 1));
            meshioplusplus::detail::dispatch_dtype(conn_array.Dtype(), [&]<class T>() {
                const T* conn = conn_array.As<T>();
                for (std::size_t r = 0; r < cb.NumCells(); ++r) {
                    out.push_back(static_cast<std::uint32_t>(k));
                    for (std::size_t j = 0; j < k; ++j)
                        out.push_back(narrow(static_cast<std::int64_t>(conn[r * k + j])));
                }
            });
        }

    // Points: three components, the dtype kept where vtk.js keeps it.
    const NDArray& points = rSurface.Points();
    const std::size_t num_points = rSurface.NumPoints();
    const std::size_t dim = rSurface.PointDim();
    val js_points = meshioplusplus::detail::dispatch_dtype(points.Dtype(), [&]<class T>() -> val {
        using Out = std::conditional_t<std::is_same_v<T, float>, float, double>;
        std::vector<Out> xyz(num_points * 3, Out(0));
        const T* src = points.As<T>();
        for (std::size_t r = 0; r < num_points; ++r)
            for (std::size_t c = 0; c < dim && c < 3; ++c)
                xyz[r * 3 + c] = static_cast<Out>(src[r * dim + c]);
        val arr = val::global(std::is_same_v<Out, float> ? "Float32Array" : "Float64Array")
                      .new_(js_num(xyz.size()));
        arr.call<void>("set", val(emscripten::typed_memory_view(xyz.size(), xyz.data())));
        return arr;
    });

    val point_data = val::array();
    for (const auto& name : rSurface.PointDataNames()) {
        NDArray scratch;
        const NDArray& d =
            meshioplusplus::detail::vtu_disk_array(name, rSurface.PointData(name), scratch);
        point_data.call<void>(
            "push", display_data_entry(name, display_typed_array({&d}), display_components(d)));
    }

    val cell_data = val::array();
    for (const auto& name : rSurface.CellDataNames()) {
        const std::size_t ndblocks = rSurface.CellDataNumBlocks(name);
        if (ndblocks == 0)
            continue;
        std::vector<NDArray> scratch(nblocks);
        std::vector<const NDArray*> parts;
        parts.reserve(block_order.size());
        for (std::size_t bi : block_order)
            if (bi < ndblocks)
                parts.push_back(&meshioplusplus::detail::vtu_disk_array(
                    name, rSurface.CellData(name, bi), scratch[bi]));
        if (parts.empty())
            continue;
        cell_data.call<void>("push", display_data_entry(name, display_typed_array(parts),
                                                        display_components(*parts.front())));
    }

    const auto uint32_cells = [&](int Section) {
        const std::vector<std::uint32_t>& rCells = cells[Section];
        val arr = val::global("Uint32Array").new_(js_num(rCells.size()));
        arr.call<void>("set", val(emscripten::typed_memory_view(rCells.size(), rCells.data())));
        return arr;
    };
    val out = val::object();
    out.set("points", js_points);
    out.set("verts", uint32_cells(0));
    out.set("lines", uint32_cells(1));
    out.set("polys", uint32_cells(2));
    out.set("pointData", point_data);
    out.set("cellData", cell_data);
    return out;
}

}  // namespace

/**
 * @brief Read `rInPath`, apply an operation pipeline, and write a renderable
 * surface to `rOutPath` -- all inside C++.
 *
 * Operations run in C++ on the mesh as read, so the pipeline needs no mesh to
 * cross the JS boundary between steps, and multi-component arrays reach the
 * output as they are.
 *
 * An **empty** pipeline is exactly `convertSurface`, which is deliberate: a
 * viewer can call this for both the plain display and the post-operation
 * display, so the two cannot drift apart. It is also what makes undo exact --
 * replaying a shortened pipeline from the original file needs no inverse
 * operations and no snapshots. `surfaceBuffersOps` is the same pipeline with
 * the surface returned as typed arrays instead of written.
 *
 * @param rOps JS array of `{op, ...params}`; see the `OpSpec` union in
 *   `wasm/index.d.ts`.
 * @param keepProvenance keep `surface:parent_cell` in the output (the picker
 *   needs it; the colour-by menu must filter it out).
 * @param compressVtp `false` writes a `.vtp` output as uncompressed base64
 *   (`registry_write_ex` with the `None` codec) instead of the registry's zlib
 *   default. Other output formats ignore it. The file has a 4-byte header
 *   unless an array could pass 4 GiB, which vtk.js (the browser viewer's
 *   reader) cannot read for 8-byte types.
 * @return `{steps: [{op, ...counters}], warnings: [string]}`.
 */
val convert_surface_ops(const std::string& rInPath, const std::string& rInFormat,
                        const std::string& rOutPath, const std::string& rOutFormat, const val& rOps,
                        bool keepProvenance, bool compressVtp) {
    return with_js_errors([&]() -> val {
        // An unknown input is reported before an unknown output, as it always
        // was; `display_surface` resolves the reader again when it reads.
        const std::string rfmt = resolve_format(rInPath, rInFormat);
        if (!wasm_reads(rfmt))
            throw meshioplusplus::ReadError(
                "meshio++ (wasm): unknown or unsupported input format '" + rfmt + "'" +
                compiled_out_hint(rfmt));
        std::string wfmt = resolve_write_format(rOutPath, rOutFormat);
        auto wit = registry_writers().find(wfmt);
        if (wit == registry_writers().end())
            throw meshioplusplus::WriteError(
                "meshio++ (wasm): unknown, read-only, or unsupported output format '" + wfmt + "'" +
                compiled_out_hint(wfmt));

        val steps = val::array();
        val warnings = val::array();
        const Mesh out_mesh =
            display_surface(rInPath, rInFormat, rOps, keepProvenance, steps, warnings);

        // See write_mesh()'s comment: bound scope-less notes to this write,
        // called after the pipeline steps and surface ops above so any notes
        // THEY raised are dropped rather than misattributed here, matching
        // every other scope-less write entry point. `registry_write_ex` bounds
        // them itself.
        if (!compressVtp && wfmt == "vtp") {
            // Binary must be explicit: with the default encoding an explicit
            // codec selects ASCII, which is larger and slower to parse.
            meshioplusplus::WriteOptions opts;
            opts.mEncoding = meshioplusplus::WriteEncoding::Binary;
            opts.mCodec = meshioplusplus::detail::VtkCodec::None;
            opts.mCodecSet = true;
            meshioplusplus::registry_write_ex(rOutPath, out_mesh, wfmt, opts);
        } else {
            meshioplusplus::detail::provenance_begin_write();
            wit->second(rOutPath, out_mesh);
        }

        val out = val::object();
        out.set("steps", steps);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief `convertSurfaceOps` without the file: the renderable surface comes
 * back as typed arrays laid out for a `vtkPolyData` (see `surface_to_buffers`).
 *
 * The browser viewer's render path. Writing, base64-encoding and compressing a
 * VTP that vtk.js then parses back on the main thread bought nothing the
 * arrays do not carry: multi-component data crosses as `components`.
 *
 * @return `{surface: {points, verts, lines, polys, pointData, cellData},
 *   steps, warnings}`.
 */
val surface_buffers_ops(const std::string& rInPath, const std::string& rInFormat, const val& rOps,
                        bool keepProvenance) {
    return with_js_errors([&]() -> val {
        val steps = val::array();
        val warnings = val::array();
        const Mesh surface =
            display_surface(rInPath, rInFormat, rOps, keepProvenance, steps, warnings);
        val out = val::object();
        out.set("surface", surface_to_buffers(surface));
        out.set("steps", steps);
        out.set("warnings", warnings);
        return out;
    });
}

namespace {

/// A list of strings from a JS array (or a single string), for the settings
/// converter and the sequence entry points.
std::vector<std::string> val_to_string_list(const val& rValue) {
    std::vector<std::string> out;
    if (rValue.isUndefined() || rValue.isNull())
        return out;
    if (rValue.isString()) {
        out.push_back(rValue.as<std::string>());
        return out;
    }
    const unsigned n = rValue["length"].as<unsigned>();
    out.reserve(n);
    for (unsigned i = 0; i < n; ++i)
        out.push_back(rValue[i].as<std::string>());
    return out;
}

/// `{format, times, timeFrom, sort}` (all optional) + a source -> a
/// `SequenceInput`. `rSource` is a glob pattern string or an array of MEMFS
/// paths; a string containing `*`/`?` is a pattern, anything else a single
/// path -- the same rule the CLIs use.
meshioplusplus::SequenceInput val_to_sequence_input(const val& rSource, const val& rOptions) {
    meshioplusplus::SequenceInput in;
    if (rSource.isString()) {
        const std::string text = rSource.as<std::string>();
        if (text.find('*') != std::string::npos || text.find('?') != std::string::npos)
            in.mPattern = text;
        else
            in.mPaths.push_back(text);
    } else {
        in.mPaths = val_to_string_list(rSource);
        if (in.mPaths.empty())
            throw meshioplusplus::ReadError(
                "meshio++ (wasm): the sequence input must be a pattern string or a "
                "non-empty array of paths");
    }
    if (rOptions.isUndefined() || rOptions.isNull())
        return in;
    check_settings_keys(rOptions, "the sequence options", {"format", "times", "timeFrom", "sort"});
    in.mFormat = settings_string(rOptions, "format", "the sequence options");
    val times = rOptions["times"];
    if (!times.isUndefined() && !times.isNull()) {
        const unsigned n = times["length"].as<unsigned>();
        for (unsigned i = 0; i < n; ++i)
            in.mTimes.push_back(times[i].as<double>());
    }
    in.mTimeFrom = meshioplusplus::sequence_time_from_name(
        settings_string(rOptions, "timeFrom", "the sequence options"));
    val sort = rOptions["sort"];
    if (!sort.isUndefined() && !sort.isNull())
        in.mSortExplicit = sort.as<bool>();
    return in;
}

/// A parsed settings object, plus whether it used any sequence-only key.
struct SettingsDocument {
    meshioplusplus::SequencePipeline mSeq;
    bool mSequenceKeys = false;
};

/// A PascalCase settings object (the parsed form of a settings.json) -> the
/// core `SequencePipeline`. The wasm build carries no JSON parser --
/// `JSON.parse` is free on this platform, so the wrapper in
/// `src/wasm/src/index.mjs` parses text and this converter only walks the
/// already-parsed object.
///
/// ONE converter for both document shapes, exactly as the C++ JSON front-end
/// does: `run_pipeline_js` projects it down to the single-mesh `Pipeline` when
/// no sequence key was used, so a plain document takes the physically
/// unchanged path and a transient one is routed to the sequence driver.
/// The `Resample` settings object (or `resampleSequence`'s options):
/// `{Times: [...] | {Start, Stop, Step}, TimesFrom, Method, Extrapolate,
/// BlendPoints}` -- the same keys and rules as the core settings parser.
meshioplusplus::SequenceResample val_to_resample(const val& rObject, const char* pWhere) {
    check_settings_keys(rObject, pWhere,
                        {"Times", "TimesFrom", "Method", "Extrapolate", "BlendPoints"});
    meshioplusplus::SequenceResample rs;
    val times = rObject["Times"];
    if (!times.isUndefined() && !times.isNull()) {
        if (val::global("Array").call<bool>("isArray", times) ||
            val::global("ArrayBuffer").call<bool>("isView", times)) {
            const unsigned n = times["length"].as<unsigned>();
            for (unsigned i = 0; i < n; ++i)
                rs.mTimes.push_back(times[i].as<double>());
        } else {
            check_settings_keys(times, "Resample.Times", {"Start", "Stop", "Step"});
            rs.mTimes = meshioplusplus::resample_times_range(times["Start"].as<double>(),
                                                             times["Stop"].as<double>(),
                                                             times["Step"].as<double>());
        }
    }
    rs.mTimesFrom = settings_string(rObject, "TimesFrom", pWhere);
    if (rs.mTimes.empty() == rs.mTimesFrom.empty())
        throw meshioplusplus::ReadError(std::string("meshio++ (wasm): ") + pWhere +
                                        " needs exactly one of Times and TimesFrom");
    const std::string method = settings_string(rObject, "Method", pWhere);
    if (!method.empty())
        rs.mMethod = meshioplusplus::resample_method_from_name(method);
    const std::string extrap = settings_string(rObject, "Extrapolate", pWhere);
    if (extrap == "clamp")
        rs.mExtrapolate = meshioplusplus::ResampleExtrapolate::Clamp;
    else if (!extrap.empty() && extrap != "error")
        throw meshioplusplus::ReadError(std::string("meshio++ (wasm): ") + pWhere +
                                        ".Extrapolate must be \"error\" or \"clamp\"");
    val blend = rObject["BlendPoints"];
    if (!blend.isUndefined() && !blend.isNull())
        rs.mBlendPoints = blend.as<bool>();
    return rs;
}

SettingsDocument val_to_settings(const val& rSettings) {
    check_settings_keys(rSettings, "the settings object",
                        {"Version", "Input", "Operations", "Output", "Mode", "Parallel", "Prefetch",
                         "Workers", "Resample"});
    SettingsDocument parsed;
    meshioplusplus::SequencePipeline& pipeline = parsed.mSeq;
    val version = rSettings["Version"];
    if (!version.isUndefined() && !version.isNull())
        pipeline.mVersion = static_cast<int>(version.as<double>());

    val mode = rSettings["Mode"];
    if (!mode.isUndefined() && !mode.isNull()) {
        parsed.mSequenceKeys = true;
        pipeline.mMode = meshioplusplus::sequence_mode_from_name(mode.as<std::string>());
    }
    val parallel = rSettings["Parallel"];
    if (!parallel.isUndefined() && !parallel.isNull()) {
        parsed.mSequenceKeys = true;
        pipeline.mParallel = parallel.as<bool>();
    }
    val prefetch = rSettings["Prefetch"];
    if (!prefetch.isUndefined() && !prefetch.isNull()) {
        parsed.mSequenceKeys = true;
        pipeline.mPrefetch = prefetch.as<bool>();
    }
    val workers = rSettings["Workers"];
    if (!workers.isUndefined() && !workers.isNull()) {
        parsed.mSequenceKeys = true;
        pipeline.mWorkers = static_cast<int>(workers.as<double>());
    }

    val resample = rSettings["Resample"];
    if (!resample.isUndefined() && !resample.isNull()) {
        parsed.mSequenceKeys = true;
        pipeline.mResample = val_to_resample(resample, "Resample");
    }

    val input = rSettings["Input"];
    if (input.isUndefined() || input.isNull())
        throw meshioplusplus::ReadError("meshio++ (wasm): the settings object needs 'Input'");
    check_settings_keys(input, "Input",
                        {"Path", "Format", "Options", "Pattern", "Paths", "Times", "TimeFrom"});
    val path = input["Path"];
    val pattern = input["Pattern"];
    val paths = input["Paths"];
    const int given = (path.isUndefined() || path.isNull() ? 0 : 1) +
                      (pattern.isUndefined() || pattern.isNull() ? 0 : 1) +
                      (paths.isUndefined() || paths.isNull() ? 0 : 1);
    if (given == 0)
        throw meshioplusplus::ReadError(
            "meshio++ (wasm): Input.Path is required (or Input.Pattern / Input.Paths)");
    if (given > 1)
        throw meshioplusplus::ReadError(
            "meshio++ (wasm): Input names more than one source; set exactly one of Path, "
            "Pattern or Paths");
    if (given == 1 && !(path.isUndefined() || path.isNull())) {
        pipeline.mInput.mPaths.push_back(settings_string(input, "Path", "Input", true));
    } else if (!(pattern.isUndefined() || pattern.isNull())) {
        parsed.mSequenceKeys = true;
        pipeline.mInput.mPattern = settings_string(input, "Pattern", "Input", true);
    } else {
        parsed.mSequenceKeys = true;
        pipeline.mInput.mPaths = val_to_string_list(paths);
        if (pipeline.mInput.mPaths.empty())
            throw meshioplusplus::ReadError(
                "meshio++ (wasm): Input.Paths must be a non-empty array of strings");
    }
    val times = input["Times"];
    if (!times.isUndefined() && !times.isNull()) {
        parsed.mSequenceKeys = true;
        const unsigned n = times["length"].as<unsigned>();
        for (unsigned i = 0; i < n; ++i)
            pipeline.mInput.mTimes.push_back(times[i].as<double>());
    }
    val time_from = input["TimeFrom"];
    if (!time_from.isUndefined() && !time_from.isNull()) {
        parsed.mSequenceKeys = true;
        pipeline.mInput.mTimeFrom =
            meshioplusplus::sequence_time_from_name(time_from.as<std::string>());
    }
    pipeline.mInput.mFormat = settings_string(input, "Format", "Input");
    val opts = input["Options"];
    if (!opts.isUndefined() && !opts.isNull()) {
        check_settings_keys(opts, "Input.Options",
                            {"PointsOnly", "DataArrays", "TimeStep", "Lenient", "Mmap"});
        val points_only = opts["PointsOnly"];
        if (!points_only.isUndefined() && !points_only.isNull())
            pipeline.mInput.mOptions.mPointsOnly = points_only.as<bool>();
        val lenient = opts["Lenient"];
        if (!lenient.isUndefined() && !lenient.isNull())
            pipeline.mInput.mOptions.mLenient = lenient.as<bool>();
        val time_step = opts["TimeStep"];
        if (!time_step.isUndefined() && !time_step.isNull())
            pipeline.mInput.mOptions.mTimeStep = static_cast<int>(time_step.as<double>());
        val arrays = opts["DataArrays"];
        if (!arrays.isUndefined() && !arrays.isNull()) {
            std::vector<std::string> names;
            const unsigned n = arrays["length"].as<unsigned>();
            names.reserve(n);
            for (unsigned i = 0; i < n; ++i)
                names.push_back(arrays[i].as<std::string>());
            pipeline.mInput.mOptions.mDataArrays = std::move(names);
        }
        pipeline.mInput.mOptions.mMmap =
            meshioplusplus::pipeline_mmap_from_name(settings_string(opts, "Mmap", "Input.Options"));
    }

    val output = rSettings["Output"];
    if (output.isUndefined() || output.isNull())
        throw meshioplusplus::ReadError("meshio++ (wasm): the settings object needs 'Output'");
    // Version 2's spatial fan-out names its template `Pattern` (mutually
    // exclusive with `Path`), exactly as the JSON front-end and Python do.
    const bool v2 = pipeline.mVersion == 2;
    const val out_pattern = output["Pattern"];
    const bool has_pattern = v2 && !out_pattern.isUndefined() && !out_pattern.isNull();
    if (v2)
        check_settings_keys(output, "Output",
                            {"Path", "Pattern", "Format", "Encoding", "Codec", "FloatFormat"});
    else
        check_settings_keys(output, "Output",
                            {"Path", "Format", "Encoding", "Codec", "FloatFormat"});
    const val out_path = output["Path"];
    if (has_pattern && !out_path.isUndefined() && !out_path.isNull())
        throw meshioplusplus::ReadError(
            "meshio++ (wasm): Output.Path and Output.Pattern are mutually exclusive");
    pipeline.mOutput.mPath = settings_string(output, has_pattern ? "Pattern" : "Path", "Output",
                                             /*required=*/true);
    if (has_pattern && pipeline.mOutput.mPath.find("{key}") == std::string::npos &&
        pipeline.mOutput.mPath.find("{part}") == std::string::npos)
        throw meshioplusplus::ReadError("meshio++ (wasm): Output.Pattern requires {key} or {part}");
    pipeline.mOutput.mFormat = settings_string(output, "Format", "Output");
    pipeline.mOutput.mOptions.mEncoding =
        meshioplusplus::pipeline_encoding_from_name(settings_string(output, "Encoding", "Output"));
    const std::string codec = settings_string(output, "Codec", "Output");
    if (!codec.empty()) {
        pipeline.mOutput.mOptions.mCodec = meshioplusplus::pipeline_codec_from_name(codec);
        pipeline.mOutput.mOptions.mCodecSet = true;
    }
    pipeline.mOutput.mOptions.mFloatFormat = settings_string(output, "FloatFormat", "Output");

    val ops = rSettings["Operations"];
    if (!ops.isUndefined() && !ops.isNull()) {
        const unsigned n = ops["length"].as<unsigned>();
        for (unsigned i = 0; i < n; ++i) {
            val spec = ops[i];
            val op_name = spec["Op"];
            if (op_name.isUndefined() || op_name.isNull())
                throw meshioplusplus::ReadError("meshio++ (wasm): Operations[" + std::to_string(i) +
                                                "] needs 'Op'");
            meshioplusplus::PipelineStep step;
            step.mOp = op_name.as<std::string>();
            val keys = val::global("Object").call<val>("keys", spec);
            const unsigned nk = keys["length"].as<unsigned>();
            for (unsigned k = 0; k < nk; ++k) {
                const std::string key = keys[k].as<std::string>();
                if (key == "Op")
                    continue;
                val v = spec[key];
                if (v.isUndefined() || v.isNull())
                    continue;
                step.mParams.emplace(key, val_to_pipeline_value(v, key));
            }
            // Version 2's own vocabulary (`Inputs`-backed multi-mesh steps and
            // terminal fan-out) is validated by `run_pipeline`; validating it
            // as v1 here would reject `Merge` before it could run.
            if (pipeline.mVersion != 2)
                meshioplusplus::validate_pipeline_step(step);
            pipeline.mSteps.push_back(std::move(step));
        }
    }
    return parsed;
}

/// Project a parsed document down to the single-mesh model. Only called when
/// no sequence key was used, so nothing can be lost here.
meshioplusplus::Pipeline settings_to_pipeline(const SettingsDocument& rParsed) {
    meshioplusplus::Pipeline out;
    out.mVersion = rParsed.mSeq.mVersion;
    out.mInput.mPath = rParsed.mSeq.mInput.mPaths.empty() ? "" : rParsed.mSeq.mInput.mPaths[0];
    out.mInput.mFormat = rParsed.mSeq.mInput.mFormat;
    out.mInput.mOptions = rParsed.mSeq.mInput.mOptions;
    out.mSteps = rParsed.mSeq.mSteps;
    out.mOutput.mPath = rParsed.mSeq.mOutput.mPath;
    out.mOutput.mFormat = rParsed.mSeq.mOutput.mFormat;
    out.mOutput.mOptions = rParsed.mSeq.mOutput.mOptions;
    return out;
}

/// The shared `{steps, warnings}` report shape.
val report_to_val(const meshioplusplus::PipelineReport& rReport) {
    val steps = val::array();
    for (const auto& entry : rReport.mSteps) {
        val step = val::object();
        step.set("op", entry.mOp);
        for (const auto& counter : entry.mCounters)
            step.set(counter.first, counter.second);
        steps.call<void>("push", step);
    }
    val warnings = val::array();
    for (const auto& warning : rReport.mWarnings)
        warnings.call<void>("push", warning);
    val out = val::object();
    out.set("steps", steps);
    out.set("warnings", warnings);
    return out;
}

}  // namespace

/**
 * @brief Run a whole settings pipeline (PascalCase settings object; see
 * `doc/pipeline.md`) against MEMFS paths.
 *
 * The wrapper accepts an object, a JSON string, or a MEMFS `.json` path --
 * string forms are `JSON.parse`d in `src/wasm/src/index.mjs`, so this build
 * needs no nlohmann and `wasm.yml` needs no submodule.
 *
 * @return `{steps: [{op, ...counters}], warnings: [string]}` -- `op` and the
 * counter keys are the canonical PascalCase vocabulary here, unlike
 * `convertSurfaceOps`' pre-existing camelCase report.
 */
val run_pipeline_js(const val& rSettings) {
    return with_js_errors([&]() -> val {
        const SettingsDocument parsed = val_to_settings(rSettings);
        // A document using no sequence key and naming a plain output IS a
        // single-mesh run and takes the unchanged path; anything else is
        // routed to the sequence driver, so nobody has to know which kind of
        // document they hold (the same rule both CLIs and Python follow).
        // Version 2 is spatial: it materializes ONE state (default first step,
        // like an auxiliary `Inputs` path), never an implicit time/branch
        // cross-product -- so it never reaches the sequence driver.
        if (parsed.mSeq.mVersion == 2)
            return report_to_val(meshioplusplus::run_pipeline(settings_to_pipeline(parsed)));
        if (!parsed.mSequenceKeys &&
            !meshioplusplus::sequence_input_needs_driver(parsed.mSeq.mInput, parsed.mSeq.mOutput))
            return report_to_val(meshioplusplus::run_pipeline(settings_to_pipeline(parsed)));
        return report_to_val(meshioplusplus::run_sequence_pipeline(parsed.mSeq));
    });
}

/**
 * @brief The ordered plan for a sequence: which MEMFS files, which step inside
 * each, and each step's time value.
 *
 * Reads no heavy data. `source` is a glob pattern (`*` and `?` only; the
 * directory part is literal) or an array of paths; `options` is
 * `{format, times, timeFrom, sort}`.
 *
 * @return `[{path, step, time, timeSource}]` in natural-numeric order, so
 * `out_9.vtu` precedes `out_10.vtu`. `timeSource` is `"explicit"`, `"file"`,
 * `"filename"` or `"index"` -- reported rather than left to be guessed.
 */
val sequence_entries_js(const val& rSource, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const std::vector<meshioplusplus::SequenceEntry> entries =
            meshioplusplus::sequence_expand(val_to_sequence_input(rSource, rOptions));
        val out = val::array();
        for (const meshioplusplus::SequenceEntry& e : entries) {
            val entry = val::object();
            entry.set("path", e.mPath);
            entry.set("step", static_cast<double>(e.mStep));
            entry.set("time", e.mTime);
            entry.set("timeSource",
                      std::string(meshioplusplus::sequence_time_source_name(e.mTimeSource)));
            out.call<void>("push", entry);
        }
        return out;
    });
}

/**
 * @brief Fan-in: every step of `source` into one multi-step file at `outPath`.
 *
 * Streams -- one mesh alive at a time, whatever the step count. A format that
 * cannot hold a series throws naming itself and pointing at `{step}`, never a
 * silent truncation to the first step.
 *
 * @return the number of steps written.
 */
double sequence_to_timeseries_js(const val& rSource, const std::string& rOutPath,
                                 const std::string& rOutFormat, const val& rOptions) {
    return with_js_errors([&]() -> double {
        meshioplusplus::SequenceInput in = val_to_sequence_input(rSource, rOptions);
        meshioplusplus::SequenceOutput out;
        out.mPath = rOutPath;
        out.mFormat = rOutFormat;
        const std::size_t n = meshioplusplus::sequence_expand(in).size();
        meshioplusplus::sequence_to_timeseries(in, out);
        return static_cast<double>(n);
    });
}

/**
 * @brief Resample `source` onto new times and write it to `outPath`: one file
 * per target time when it carries `{step}`/`{index}`, else one series file.
 * `resample` is the `Resample` settings object (`{Times, TimesFrom, Method,
 * Extrapolate, BlendPoints}`); `options` the sequence options. At most two
 * source meshes are alive at once. See doc/sequences.md.
 *
 * @return the number of target times written.
 */
double resample_sequence_js(const val& rSource, const std::string& rOutPath, const val& rResample,
                            const std::string& rOutFormat, const val& rOptions) {
    return with_js_errors([&]() -> double {
        meshioplusplus::SequencePipeline p;
        p.mInput = val_to_sequence_input(rSource, rOptions);
        p.mOutput.mPath = rOutPath;
        p.mOutput.mFormat = rOutFormat;
        p.mResample = val_to_resample(rResample, "the resample options");
        meshioplusplus::run_sequence_pipeline(p);
        if (!p.mResample->mTimes.empty())
            return static_cast<double>(p.mResample->mTimes.size());
        meshioplusplus::SequenceInput other;
        other.mPattern = p.mResample->mTimesFrom;
        return static_cast<double>(meshioplusplus::sequence_expand(other).size());
    });
}

/**
 * @brief `a` with every floating-point data array blended to `(1 - w) a + w b`
 * (integer data from the nearer step); the steps must share a topology.
 * See operations/blend.hpp.
 */
val blend_steps_js(const val& rA, const val& rB, double w, bool blendPoints) {
    return with_js_errors([&]() -> val {
        meshioplusplus::BlendOptions opts;
        opts.mBlendPoints = blendPoints;
        return mesh_to_val(meshioplusplus::blend_steps(val_to_mesh(rA), val_to_mesh(rB), w, opts));
    });
}

/**
 * @brief Fan-out: each step of the multi-step file `inPath` to `outPattern`,
 * which must contain `{step}` or `{index}`. Streams likewise.
 *
 * @return the MEMFS paths written, so the caller can read them straight back.
 */
val timeseries_to_sequence_js(const std::string& rInPath, const std::string& rInFormat,
                              const std::string& rOutPattern, const std::string& rOutFormat) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SequenceOutput out;
        out.mPath = rOutPattern;
        out.mFormat = rOutFormat;
        meshioplusplus::ReadOptions opts;
        meshioplusplus::timeseries_to_sequence(rInPath, rInFormat, opts, out);
        // Recover the written names the same way the driver produced them.
        meshioplusplus::SequenceInput in;
        in.mPaths = {rInPath};
        in.mFormat = rInFormat;
        const std::size_t n = meshioplusplus::sequence_expand(in).size();
        val paths = val::array();
        for (std::size_t i = 0; i < n; ++i)
            paths.call<void>("push", meshioplusplus::sequence_expand_pattern(rOutPattern, i, n));
        return paths;
    });
}

/** @brief The shared `num_nodes_per_cell` metadata table, as a plain JS object. */
val num_nodes_per_cell_js() {
    val out = val::object();
    for (const auto& kv : meshioplusplus::num_nodes_per_cell())
        out.set(kv.first, kv.second);
    return out;
}

/** @brief The shared `topological_dimension` metadata table, as a plain JS object. */
val topological_dimension_js() {
    val out = val::object();
    for (const auto& kv : meshioplusplus::topological_dimension())
        out.set(kv.first, kv.second);
    return out;
}

/** @brief The compile-time mesh backend ("native" for the shipped wasm build). */
std::string mesh_backend_js() {
    return meshioplusplus::mesh_backend_name();
}

/**
 * @brief The compile-time parallel backend ("seq" for the sequential wasm
 * artifact, "openmp" for the threaded meshioplusplus_wasm_mt one). Lets a
 * consumer -- and the smoke test -- confirm which of the two artifacts loaded.
 */
std::string parallel_backend_js() {
    return meshioplusplus::parallel_backend_name();
}

/**
 * @brief Whether the optional cgnslib (CGNS MLL) backend is linked in.
 *
 * CGNS itself works either way -- meshio++ reads and writes it over raw HDF5,
 * polyhedral `NGON_n`/`NFACE_n` sections included. What this reports is whether
 * **ADF-backed containers** (which are not HDF5 at all) and the **CGNS 3.x**
 * section layout are reachable. Exposed so the smoke test can *assert* the
 * artifact was linked against it: without a probe, a build that silently
 * dropped the dependency reads identically for every file we produce ourselves,
 * and the regression would surface only on a user's ADF file.
 */
bool has_cgnslib_js() {
#ifdef MESHIOPLUSPLUS_HAS_HDF5
    return meshioplusplus::cgns_has_cgnslib();
#else
    return false;
#endif
}

/**
 * @brief Whether OpenCASCADE is linked in: STEP and IGES read, `fitCad` runs.
 * True only in the full artifact (`meshioplusplus_wasm_full[_mt]`).
 */
bool has_occt_js() {
    return meshioplusplus::cad_read_has_occt();
}

/**
 * @brief Whether the KaHIP kaffpa partitioner is linked in: `partition` with
 * `method: 'kahip'`. True only in the full artifact
 * (`meshioplusplus_wasm_full[_mt]`).
 */
bool has_kahip_js() {
    return meshioplusplus::partition_has_kahip();
}

/// Whether the VTK XML zstd block codec is linked in (the full artifact).
bool has_zstd_js() {
    return meshioplusplus::detail::vtk_codec_available(meshioplusplus::detail::VtkCodec::ZSTD);
}

/// Whether the VTK XML lz4 block codec is linked in (the full artifact).
bool has_lz4_js() {
    return meshioplusplus::detail::vtk_codec_available(meshioplusplus::detail::VtkCodec::LZ4);
}

/// Whether bzip2 is linked in: libMesh `.xda.bz2`/`.xdr.bz2` (the full artifact).
bool has_bzip2_js() {
#ifdef MESHIOPLUSPLUS_HAS_BZIP2
    return true;
#else
    return false;
#endif
}

/**
 * @brief Which artifact this is: "lean" (`meshioplusplus_wasm[_mt]`, MIT) or
 * "full" (`meshioplusplus_wasm_full[_mt]`, with OpenCASCADE and the codecs).
 * The loader checks it, so a `locateFile` that hands it the other artifact's
 * binary fails at load rather than at the first CAD call.
 */
std::string build_flavour_js() {
#ifdef MESHIOPLUSPLUS_WASM_FULL
    return "full";
#else
    return "lean";
#endif
}

/**
 * @brief The format names this build can actually read and write.
 *
 * `{readers: [...], writers: [...]}`, both sorted (the registry tables are
 * `std::map`). This is what a caller needs to build a file-picker filter or a
 * "convert to" menu without hardcoding a table that silently drifts from the
 * build -- the HDF5/netCDF-backed formats are absent from the wasm build, and
 * a few formats are read-only or write-only. `step` and `iges` are readers only
 * where OpenCASCADE is linked (the full artifact); `step` is a writer in both.
 */
val available_formats_js() {
    val readers = val::array();
    val writers = val::array();
    unsigned i = 0;
    for (const auto& kv : registry_readers())
        if (wasm_reads(kv.first))
            readers.set(i++, kv.first);
    i = 0;
    for (const auto& kv : registry_writers())
        writers.set(i++, kv.first);
    val out = val::object();
    out.set("readers", readers);
    out.set("writers", writers);
    return out;
}

// ---------------------------------------------------------------------
// Mesh operations (computations on a mesh, not file formats).
// ---------------------------------------------------------------------

/** @brief Extract the boundary (volume -> faces, surface -> edges). */
val extract_surface_js(const val& rMeshObj, bool recordParentIds) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::extract_surface(val_to_mesh(rMeshObj), recordParentIds));
    });
}

/** @brief Extract the boundary skin of a volume mesh. */
val extract_skin_js(const val& rMeshObj, bool linearize) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::extract_skin(val_to_mesh(rMeshObj), linearize));
    });
}

/** @brief Attach per-cell quality metrics as cell_data. */
val attach_quality_js(const val& rMeshObj) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::attach_quality(val_to_mesh(rMeshObj)));
    });
}

/** @brief Guess a mesh file's format from its contents ("" if undetermined). */
std::string sniff_format_js(const std::string& rPath) {
    return with_js_errors([&]() -> std::string { return meshioplusplus::sniff_format(rPath); });
}

/** @brief A ranked detection report: `[{format, confidence, reason}]` (roadmap 2.4.9). */
emscripten::val detect_js(const std::string& rPath) {
    return with_js_errors([&]() -> emscripten::val {
        emscripten::val out = emscripten::val::array();
        for (const auto& c : meshioplusplus::detect_format(rPath)) {
            emscripten::val entry = emscripten::val::object();
            entry.set("format", c.mFormat);
            entry.set("confidence", c.mConfidence);
            entry.set("reason", c.mReason);
            out.call<void>("push", entry);
        }
        return out;
    });
}

/**
 * @brief Renumber a mesh (method: "rcm", "morton", or "hilbert"). Returns an
 * object `{mesh, nodePermutation, cellPermutations}` (permutations old->new).
 */
val reorder_js(const val& rMeshObj, const std::string& rMethod) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ReorderResult res = meshioplusplus::reorder(
            val_to_mesh(rMeshObj), meshioplusplus::reorder_method_from_name(rMethod));
        val out = val::object();
        out.set("mesh", mesh_to_val(res.mMesh));
        out.set("nodePermutation", ndarray_to_int32_array(res.mNodePermutation));
        val cell_perms = val::array();
        for (const NDArray& a : res.mCellPermutations)
            cell_perms.call<void>("push", ndarray_to_int32_array(a));
        out.set("cellPermutations", cell_perms);
        return out;
    });
}

/**
 * @brief Merge a JS array of mesh objects into one (concatenate, optional
 * welding). `dataPolicy` is "intersection" (default) or "fill". Returns a
 * plain JS mesh object (point_sets/cell_sets are not carried, as elsewhere in
 * JS), or `{mesh, pointMaps, cellMaps}` when `returnMaps` is set -- one array
 * per input mesh, in input order (`merge`'s maps are per-INPUT, unlike every
 * other op's per-input-BLOCK `cellMaps`).
 */
val merge_js(const val& rMeshes, bool weld, double atol, bool sourceTag,
             const std::string& rDataPolicy, bool dropDuplicateCells, bool returnMaps) {
    return with_js_errors([&]() -> val {
        const unsigned n = rMeshes["length"].as<unsigned>();
        std::vector<Mesh> owned;
        owned.reserve(n);
        for (unsigned i = 0; i < n; ++i)
            owned.push_back(val_to_mesh(rMeshes[i]));
        std::vector<const Mesh*> ptrs;
        ptrs.reserve(owned.size());
        for (const Mesh& mm : owned)
            ptrs.push_back(&mm);
        meshioplusplus::MergeOptions opts;
        opts.weld = weld;
        opts.atol = atol;
        opts.source_tag = sourceTag;
        opts.drop_duplicate_cells = dropDuplicateCells;
        opts.data_policy = (rDataPolicy == "fill") ? meshioplusplus::MergeDataPolicy::Fill
                                                   : meshioplusplus::MergeDataPolicy::Intersection;
        meshioplusplus::MergeResult r = meshioplusplus::merge(ptrs, opts);
        if (!returnMaps)
            return mesh_to_val(r.mMesh);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("pointMaps", cell_maps_to_val(r.mPointMaps));
        out.set("cellMaps", cell_maps_to_val(r.mCellMaps));
        return out;
    });
}

/**
 * @brief Merge the pieces of a decomposition back into one mesh (roadmap
 * 10.4): each piece's halo is dropped unless `dropGhosts` is false, and the
 * owned cells are merged by global ids. Returns `{mesh, numPieces,
 * numGhostCells}`.
 */
val merge_partitions_js(const val& rPieces, bool dropGhosts) {
    return with_js_errors([&]() -> val {
        const unsigned n = rPieces["length"].as<unsigned>();
        std::vector<Mesh> owned;
        owned.reserve(n);
        for (unsigned i = 0; i < n; ++i)
            owned.push_back(val_to_mesh(rPieces[i]));
        std::vector<const Mesh*> ptrs;
        ptrs.reserve(owned.size());
        for (const Mesh& mm : owned)
            ptrs.push_back(&mm);
        meshioplusplus::MergePartitionsOptions opts;
        opts.mDropGhosts = dropGhosts;
        meshioplusplus::MergePartitionsResult r = meshioplusplus::merge_partitions(ptrs, opts);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numPieces", static_cast<double>(r.mNumPieces));
        out.set("numGhostCells", static_cast<double>(r.mNumGhostCells));
        return out;
    });
}

/**
 * @brief Apply an affine transform to a mesh's point coordinates. `matrix` is a
 * JS array of 16 numbers (row-major 4x4). Returns the transformed mesh object.
 */
val transform_js(const val& rMeshObj, const val& rMatrix, bool rotateVectorData) {
    return with_js_errors([&]() -> val {
        const unsigned n = rMatrix["length"].as<unsigned>();
        if (n != 16)
            throw meshioplusplus::WriteError("transform: matrix must have 16 elements (4x4)");
        double m[16];
        for (unsigned i = 0; i < 16; ++i)
            m[i] = rMatrix[i].as<double>();
        meshioplusplus::AffineTransform xf = meshioplusplus::transform_from_matrix(m);
        return mesh_to_val(meshioplusplus::transform(val_to_mesh(rMeshObj), xf, rotateVectorData));
    });
}

/**
 * @brief Clean a mesh (weld / prune / de-dup). Returns an object
 * `{mesh, pointsWelded, pointsRemovedOrphan, cellsDroppedDegenerate,
 * cellsDroppedDuplicate}`, plus `pointMap`/`cellMaps` when `returnMaps` is
 * set (named point/cell sets are still not carried, as elsewhere in JS).
 */
val clean_js(const val& rMeshObj, bool weld, double atol, bool removeOrphans, bool dropDegenerate,
             bool dropDuplicateCells, bool returnMaps, double rtol, double degenerateArea,
             const std::string& rPointDataMerge) {
    return with_js_errors([&]() -> val {
        meshioplusplus::CleanOptions opts;
        opts.weld = weld;
        opts.atol = atol;
        opts.remove_orphans = removeOrphans;
        opts.drop_degenerate = dropDegenerate;
        opts.drop_duplicate_cells = dropDuplicateCells;
        opts.rtol = rtol;
        opts.degenerate_area = degenerateArea;
        opts.point_data_merge = rPointDataMerge;
        meshioplusplus::CleanResult r = meshioplusplus::clean(val_to_mesh(rMeshObj), opts);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("pointsWelded", static_cast<double>(r.mPointsWelded));
        out.set("pointsRemovedOrphan", static_cast<double>(r.mPointsRemovedOrphan));
        out.set("cellsDroppedDegenerate", static_cast<double>(r.mCellsDroppedDegenerate));
        out.set("cellsDroppedDuplicate", static_cast<double>(r.mCellsDroppedDuplicate));
        out.set("weldTolerance", r.mWeldTolerance);
        if (returnMaps) {
            out.set("pointMap", ndarray_to_int32_array(r.mPointMap));
            out.set("cellMaps", cell_maps_to_val(r.mCellMaps));
        }
        return out;
    });
}

/**
 * @brief Builds a per-point pin mask from a JS array of 0-based point ids, or
 * an empty mask if `rIds` is null/undefined (the "no extra pins" case every
 * `mFrozen`-accepting operation's options struct treats as unset).
 * Mirrors bindings/python/_core.cpp's identical id-list -> mask conversion
 * (e.g. its `decimate` binding, ~line 967).
 * @throws meshioplusplus::WriteError naming `rOp` and the offending id if an
 *         id is out of `[0, numPoints)`.
 */
std::vector<std::uint8_t> frozen_mask_from_val(const val& rIds, std::size_t numPoints,
                                               const char* pOp) {
    std::vector<std::uint8_t> mask;
    if (rIds.isNull() || rIds.isUndefined())
        return mask;
    std::vector<std::int64_t> ids = emscripten::vecFromJSArray<std::int64_t>(rIds);
    mask.assign(numPoints, 0);
    for (std::int64_t id : ids) {
        if (id < 0 || static_cast<std::size_t>(id) >= numPoints)
            throw meshioplusplus::WriteError("meshio++ (wasm): " + std::string(pOp) +
                                             ": frozen node id " + std::to_string(id) +
                                             " is out of range");
        mask[static_cast<std::size_t>(id)] = 1;
    }
    return mask;
}

/**
 * @brief Smooth a mesh's point coordinates (`"laplacian"` / `"taubin"`),
 * leaving connectivity and every data array untouched. A negative `lambda`
 * means "this method's own default" (0.5 Laplacian, 0.33 Taubin) and is passed
 * through unchanged. `frozen` is an optional array of 0-based point ids to
 * pin outright (unioned with any boundary/feature pins). Returns an object
 * `{mesh, numNodesMoved, maxDisplacement, numSkippedInversion}`.
 */
val smooth_js(const val& rMeshObj, const std::string& rMethod, int iterations, double lambda,
              double mu, bool fixBoundary, bool preserveFeatures, double featureAngle,
              bool guardInversion, const val& rFrozen) {
    return with_js_errors([&]() -> val {
        Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::SmoothOptions options;
        options.mMethod = meshioplusplus::smooth_method_from_name(rMethod);
        options.mIterations = iterations;
        options.mLambda = lambda;
        options.mMu = mu;
        options.mFixBoundary = fixBoundary;
        options.mPreserveFeatures = preserveFeatures;
        options.mFeatureAngleDeg = featureAngle;
        options.mGuardInversion = guardInversion;
        options.mFrozen = frozen_mask_from_val(rFrozen, mesh.NumPoints(), "smooth");
        meshioplusplus::SmoothResult r = meshioplusplus::smooth(std::move(mesh), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numNodesMoved", static_cast<double>(r.mNumNodesMoved));
        out.set("maxDisplacement", r.mMaxDisplacement);
        out.set("numSkippedInversion", static_cast<double>(r.mNumSkippedInversion));
        return out;
    });
}

// Every crop_*_js below shares this result shape: the bare mesh, or
// `{mesh, pointMap, cellMaps}` when `returnMaps` is set.
val crop_result_to_val(meshioplusplus::CropResult&& rResult, bool returnMaps) {
    if (!returnMaps)
        return mesh_to_val(rResult.mMesh);
    val out = val::object();
    out.set("mesh", mesh_to_val(rResult.mMesh));
    out.set("pointMap", ndarray_to_int32_array(rResult.mPointMap));
    out.set("cellMaps", cell_maps_to_val(rResult.mCellMaps));
    return out;
}

/**
 * @brief Crop a mesh to a bounding box (`lo`/`hi` are 3-element JS arrays).
 * `mode` is "all" (default) or "any". Returns the pruned mesh, or
 * `{mesh, pointMap, cellMaps}` when `returnMaps` is set.
 */
val crop_bbox_js(const val& rMeshObj, const val& rLo, const val& rHi, const std::string& rMode,
                 bool recordIds, bool returnMaps) {
    return with_js_errors([&]() -> val {
        double lo[3], hi[3];
        for (unsigned i = 0; i < 3; ++i) {
            lo[i] = rLo[i].as<double>();
            hi[i] = rHi[i].as<double>();
        }
        meshioplusplus::CropMode m =
            (rMode == "any") ? meshioplusplus::CropMode::Any : meshioplusplus::CropMode::All;
        return crop_result_to_val(
            meshioplusplus::crop_bbox(val_to_mesh(rMeshObj), lo, hi, m, recordIds), returnMaps);
    });
}

/**
 * @brief Crop to the cells whose scalar `cell_data` value satisfies a comparison.
 *
 * There is deliberately no `mode`: `cropBbox`/`cropPlane` test points and then
 * need an all/any rule, whereas a `cell_data` predicate is already one value per
 * cell and has nothing to reduce. Returns the pruned mesh, or
 * `{mesh, pointMap, cellMaps}` when `returnMaps` is set.
 */
val crop_predicate_js(const val& rMeshObj, const std::string& rArray, const std::string& rCompare,
                      double value, bool recordIds, bool returnMaps) {
    return with_js_errors([&]() -> val {
        return crop_result_to_val(
            meshioplusplus::crop_predicate(val_to_mesh(rMeshObj), rArray,
                                           meshioplusplus::refine_compare_from_name(rCompare),
                                           value, recordIds),
            returnMaps);
    });
}

/**
 * @brief Crop a mesh to the half-space (p - point) . normal >= 0 (`point`/
 * `normal` are 3-element JS arrays). Returns the pruned mesh, or
 * `{mesh, pointMap, cellMaps}` when `returnMaps` is set.
 */
val crop_plane_js(const val& rMeshObj, const val& rPoint, const val& rNormal,
                  const std::string& rMode, bool recordIds, bool returnMaps) {
    return with_js_errors([&]() -> val {
        double point[3], normal[3];
        for (unsigned i = 0; i < 3; ++i) {
            point[i] = rPoint[i].as<double>();
            normal[i] = rNormal[i].as<double>();
        }
        meshioplusplus::CropMode m =
            (rMode == "any") ? meshioplusplus::CropMode::Any : meshioplusplus::CropMode::All;
        return crop_result_to_val(
            meshioplusplus::crop_halfspace(val_to_mesh(rMeshObj), point, normal, m, recordIds),
            returnMaps);
    });
}

/**
 * @brief Planar cross-section of a mesh (marching tetrahedra on a simplexified
 * input). Returns a new mesh one dimension below the cut cells: a triangle/quad
 * surface for a volume mesh, a line mesh for a 2D surface mesh.
 */
val slice_js(const val& rMeshObj, const val& rOrigin, const val& rNormal, bool recordParentIds,
             bool Chain, double MinLength) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SliceOptions options;
        for (unsigned i = 0; i < 3; ++i) {
            options.mOrigin[i] = rOrigin[i].as<double>();
            options.mNormal[i] = rNormal[i].as<double>();
        }
        options.mRecordParentIds = recordParentIds;
        options.mChain = Chain;
        options.mMinLength = MinLength;
        return mesh_to_val(meshioplusplus::slice(val_to_mesh(rMeshObj), options));
    });
}

// Defined with the parametric generators below; clip and silhouette read their
// plane normals the same way.
std::array<double, 3> prim_js_vec3(const val& rV, const std::array<double, 3>& rDefault,
                                   bool PadZero);

/// Cut by a plane, keep a side, cap it (roadmap 7.8.3). @p rOptions is
/// `{keepBelow, cap}`.
val clip_js(const val& rMeshObj, const val& rOrigin, const val& rNormal, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ClipOptions o;
        o.mOrigin = prim_js_vec3(rOrigin, {{0.0, 0.0, 0.0}}, false);
        o.mNormal = prim_js_vec3(rNormal, {{0.0, 0.0, 1.0}}, false);
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the clip options", {"keepBelow", "cap"});
            if (rOptions.hasOwnProperty("keepBelow"))
                o.mKeepBelow = rOptions["keepBelow"].as<bool>();
            if (rOptions.hasOwnProperty("cap"))
                o.mCap = rOptions["cap"].as<bool>();
        }
        meshioplusplus::ClipResult r = meshioplusplus::clip(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numKept", static_cast<double>(r.mNumKept));
        out.set("numSplit", static_cast<double>(r.mNumSplit));
        out.set("numCapTriangles", static_cast<double>(r.mNumCapTriangles));
        out.set("numLoops", static_cast<double>(r.mNumLoops));
        out.set("numOpenChains", static_cast<double>(r.mNumOpenChains));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// Roadmap 7.7.4: `rFeatures` in text form; `rOptions` `{stepPath, scan,
/// provider, deflection}`.
val profile_solid_js(const val& rSketch, const std::string& rFeatures, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ProfileSolidOptions o;
        o.mFeatures = meshioplusplus::profile_features_from_text(rFeatures);
        std::string step;
        meshioplusplus::Mesh scan;
        bool has_scan = false;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the profile options",
                                {"stepPath", "scan", "provider", "deflection"});
            if (rOptions.hasOwnProperty("stepPath"))
                step = rOptions["stepPath"].as<std::string>();
            if (rOptions.hasOwnProperty("provider"))
                o.mProvider = rOptions["provider"].as<std::string>();
            if (rOptions.hasOwnProperty("deflection"))
                o.mDeflection = rOptions["deflection"].as<double>();
            if (rOptions.hasOwnProperty("scan") && !rOptions["scan"].isNull()) {
                scan = val_to_mesh(rOptions["scan"]);
                has_scan = true;
            }
        }
        meshioplusplus::ProfileSolidResult r = meshioplusplus::profile_solid(
            val_to_mesh(rSketch), step, o, has_scan ? &scan : nullptr);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("volume", r.mVolume);
        out.set("area", r.mArea);
        out.set("numFaces", static_cast<double>(r.mNumFaces));
        out.set("valid", r.mValid);
        out.set("provider", r.mProvider);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// Roadmap 7.7.3: `{faceTolerance, angleTolerance, distanceTolerance,
/// minFraction, force, forbid}`, the relations `[[a, b, 'coaxial'], ...]`.
val constrain_primitives_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ConstrainPrimitivesOptions o;
        const auto relations = [](const val& rList) {
            std::vector<meshioplusplus::PrimitiveRelation> out;
            const auto n = rList["length"].as<unsigned>();
            for (unsigned i = 0; i < n; ++i) {
                const val item = rList[i];
                out.push_back(
                    {static_cast<std::int64_t>(item[0].as<double>()),
                     static_cast<std::int64_t>(item[1].as<double>()),
                     meshioplusplus::primitive_relation_from_name(item[2].as<std::string>())});
            }
            return out;
        };
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the constrain options",
                                {"faceTolerance", "angleTolerance", "distanceTolerance",
                                 "minFraction", "force", "forbid"});
            if (rOptions.hasOwnProperty("faceTolerance"))
                o.mFaceTolerance = rOptions["faceTolerance"].as<double>();
            if (rOptions.hasOwnProperty("angleTolerance"))
                o.mAngleToleranceDeg = rOptions["angleTolerance"].as<double>();
            if (rOptions.hasOwnProperty("distanceTolerance"))
                o.mDistanceTolerance = rOptions["distanceTolerance"].as<double>();
            if (rOptions.hasOwnProperty("minFraction"))
                o.mMinFraction = rOptions["minFraction"].as<double>();
            if (rOptions.hasOwnProperty("force"))
                o.mForce = relations(rOptions["force"]);
            if (rOptions.hasOwnProperty("forbid"))
                o.mForbid = relations(rOptions["forbid"]);
        }
        meshioplusplus::ConstrainPrimitivesResult r =
            meshioplusplus::constrain_primitives(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numConstrained", static_cast<double>(r.mNumConstrained));
        out.set("numGroups", static_cast<double>(r.mNumGroups));
        out.set("faceTolerance", r.mFaceTolerance);
        val rel = val::array();
        for (const auto& r_rec : r.mRelations) {
            val d = val::object();
            d.set("patchA", static_cast<double>(r_rec.mPatchA));
            d.set("patchB", static_cast<double>(r_rec.mPatchB));
            d.set("relation", std::string(meshioplusplus::primitive_relation_name(r_rec.mKind)));
            d.set("angleDeg", r_rec.mAngleDeg);
            d.set("distance", r_rec.mDistance);
            d.set("forced", r_rec.mForced);
            rel.call<void>("push", d);
        }
        out.set("relations", rel);
        val unmet = val::array();
        for (const auto& r_rel : r.mUnmet) {
            val t = val::array();
            t.call<void>("push", static_cast<double>(r_rel.mPatchA));
            t.call<void>("push", static_cast<double>(r_rel.mPatchB));
            t.call<void>("push", std::string(meshioplusplus::primitive_relation_name(r_rel.mKind)));
            unmet.call<void>("push", t);
        }
        out.set("unmet", unmet);
        return out;
    });
}

/// A JS array of the numbers in `rList`.
template <class TList>
val numbers_to_js(const TList& rList) {
    val out = val::array();
    for (const auto v : rList)
        out.call<void>("push", static_cast<double>(v));
    return out;
}

/// Roadmap 17.5: `{solid, tolerance, angleTolerance, units}`.
val recognize_holes_js(const val& rSkin, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RecognizeHolesOptions o;
        val solid = val::null();
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the hole options",
                                {"solid", "tolerance", "angleTolerance", "units"});
            if (rOptions.hasOwnProperty("solid"))
                solid = rOptions["solid"];
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("angleTolerance"))
                o.mAngleToleranceDeg = rOptions["angleTolerance"].as<double>();
            if (rOptions.hasOwnProperty("units"))
                o.mUnits = rOptions["units"].as<std::string>();
        }
        const bool alone = solid.isUndefined() || solid.isNull();
        const meshioplusplus::RecognizeHolesResult r =
            alone ? meshioplusplus::recognize_holes(val_to_mesh(rSkin), o)
                  : meshioplusplus::recognize_holes(val_to_mesh(rSkin), val_to_mesh(solid), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        val holes = val::array();
        for (const meshioplusplus::RecognizedHole& r_hole : r.mHoles) {
            val d = val::object();
            d.set("kind", std::string(hole_kind_name(r_hole.mKind)));
            d.set("reason", std::string(hole_reason_name(r_hole.mReason)));
            d.set("through", r_hole.mThrough);
            d.set("axis", numbers_to_js(r_hole.mAxis));
            d.set("centre", numbers_to_js(r_hole.mCentre));
            d.set("diameter", r_hole.mDiameter);
            d.set("depth", r_hole.mDepth);
            val steps = val::array();
            for (const meshioplusplus::HoleStep& r_step : r_hole.mSteps) {
                val s = val::object();
                s.set("diameter", r_step.mDiameter);
                s.set("depth", r_step.mDepth);
                steps.call<void>("push", s);
            }
            d.set("steps", steps);
            d.set("residual", r_hole.mResidual);
            d.set("support", std::string(hole_support_name(r_hole.mSupport)));
            d.set("pattern", static_cast<double>(r_hole.mPattern));
            d.set("patches", numbers_to_js(r_hole.mPatches));
            d.set("faces", numbers_to_js(r_hole.mFaces));
            holes.call<void>("push", d);
        }
        out.set("holes", holes);
        val patterns = val::array();
        for (const meshioplusplus::HolePattern& r_pat : r.mPatterns) {
            val d = val::object();
            d.set("model", std::string(hole_pattern_model_name(r_pat.mModel)));
            d.set("axis", numbers_to_js(r_pat.mAxis));
            d.set("diameter", r_pat.mDiameter);
            d.set("depth", r_pat.mDepth);
            d.set("residual", r_pat.mResidual);
            d.set("members", numbers_to_js(r_pat.mMembers));
            val missing = val::array();
            for (const auto& r_site : r_pat.mMissing)
                missing.call<void>("push", numbers_to_js(r_site));
            d.set("missing", missing);
            val outliers = val::array();
            for (const meshioplusplus::HoleOutlier& r_out : r_pat.mOutliers) {
                val q = val::object();
                q.set("hole", static_cast<double>(r_out.mHole));
                q.set("distance", r_out.mDistance);
                q.set("site", numbers_to_js(r_out.mSite));
                outliers.call<void>("push", q);
            }
            d.set("outliers", outliers);
            d.set("grid", val::null());
            if (r_pat.mModel != meshioplusplus::HolePatternModel::Circle) {
                val g = val::object();
                g.set("count", numbers_to_js(r_pat.mGridCount));
                g.set("pitch", numbers_to_js(r_pat.mGridPitch));
                g.set("origin", numbers_to_js(r_pat.mGridOrigin));
                g.set("direction", numbers_to_js(r_pat.mGridDirection));
                d.set("grid", g);
            }
            d.set("circle", val::null());
            if (r_pat.mModel != meshioplusplus::HolePatternModel::Grid) {
                val c = val::object();
                c.set("count", static_cast<double>(r_pat.mCircleCount));
                c.set("radius", r_pat.mCircleRadius);
                c.set("centre", numbers_to_js(r_pat.mCircleCentre));
                c.set("start", numbers_to_js(r_pat.mCircleStart));
                d.set("circle", c);
            }
            patterns.call<void>("push", d);
        }
        out.set("patterns", patterns);
        out.set("numClassified", static_cast<double>(r.mNumClassified));
        out.set("numBosses", static_cast<double>(r.mNumBosses));
        out.set("tolerance", r.mTolerance);
        out.set("units", r.mUnits);
        return out;
    });
}

/// Roadmap 7.7.1: `{tolerance, measuredShare, inferredShare, holeData}`.
val face_support_js(const val& rSolid, const val& rScan, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FaceSupportOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the face support options",
                                {"tolerance", "measuredShare", "inferredShare", "holeData"});
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("measuredShare"))
                o.mMeasuredShare = rOptions["measuredShare"].as<double>();
            if (rOptions.hasOwnProperty("inferredShare"))
                o.mInferredShare = rOptions["inferredShare"].as<double>();
            if (rOptions.hasOwnProperty("holeData"))
                o.mHoleData = rOptions["holeData"].as<std::string>();
        }
        meshioplusplus::FaceSupportResult r =
            meshioplusplus::face_support(val_to_mesh(rSolid), val_to_mesh(rScan), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numMeasured", static_cast<double>(r.mNumMeasured));
        out.set("numPartial", static_cast<double>(r.mNumPartial));
        out.set("numInferred", static_cast<double>(r.mNumInferred));
        out.set("shareWithin", r.mShareWithin);
        out.set("tolerance", r.mTolerance);
        val share = val::array();
        for (const double v : r.mFaceShare)
            share.call<void>("push", v);
        out.set("faceShare", share);
        return out;
    });
}

/// Roadmap 7.7.2: `{stepPath, partClass, targetWithin, targetExplained,
/// segmentTolerance, fitTolerance, maxRounds, worstFaces, refineFactor,
/// backend}`.
val fit_cad_iterate_js(const val& rScan, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FitCadIterateOptions o;
        std::string step;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the iterate options",
                {"stepPath", "partClass", "targetWithin", "targetExplained", "segmentTolerance",
                 "fitTolerance", "maxRounds", "worstFaces", "refineFactor", "backend"});
            if (rOptions.hasOwnProperty("stepPath"))
                step = rOptions["stepPath"].as<std::string>();
            if (rOptions.hasOwnProperty("partClass"))
                o.mPartClass = meshioplusplus::fit_cad_part_class_from_name(
                    rOptions["partClass"].as<std::string>());
            if (rOptions.hasOwnProperty("targetWithin"))
                o.mTargetWithin = rOptions["targetWithin"].as<double>();
            if (rOptions.hasOwnProperty("targetExplained"))
                o.mTargetExplained = rOptions["targetExplained"].as<double>();
            if (rOptions.hasOwnProperty("segmentTolerance"))
                o.mSegmentTolerance = rOptions["segmentTolerance"].as<double>();
            if (rOptions.hasOwnProperty("fitTolerance"))
                o.mFitTolerance = rOptions["fitTolerance"].as<double>();
            if (rOptions.hasOwnProperty("maxRounds"))
                o.mMaxRounds = static_cast<std::int64_t>(rOptions["maxRounds"].as<double>());
            if (rOptions.hasOwnProperty("worstFaces"))
                o.mWorstFaces = static_cast<std::int64_t>(rOptions["worstFaces"].as<double>());
            if (rOptions.hasOwnProperty("refineFactor"))
                o.mRefineFactor = rOptions["refineFactor"].as<double>();
            if (rOptions.hasOwnProperty("backend")) {
                const std::string b = rOptions["backend"].as<std::string>();
                if (b == "native")
                    o.mFitCad.mBackend = meshioplusplus::FitCadBackend::Native;
                else if (b == "occt")
                    o.mFitCad.mBackend = meshioplusplus::FitCadBackend::Occt;
                else if (b != "auto")
                    throw std::invalid_argument("fitCadIterate: backend is auto, occt or native");
            }
        }
        meshioplusplus::FitCadIterateResult r =
            meshioplusplus::fit_cad_iterate(val_to_mesh(rScan), step, o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mSupport.mMesh));
        val rounds = val::array();
        for (const auto& r_r : r.mRounds) {
            val d = val::object();
            d.set("shareWithin", r_r.mShareWithin);
            d.set("explained", r_r.mExplained);
            d.set("hausdorffMax", r_r.mHausdorffMax);
            d.set("numFaces", static_cast<double>(r_r.mNumFaces));
            d.set("numPatches", static_cast<double>(r_r.mNumPatches));
            rounds.call<void>("push", d);
        }
        out.set("rounds", rounds);
        out.set("bestRound", static_cast<double>(r.mBestRound));
        out.set("targetWithin", r.mTargetWithin);
        out.set("targetMet", r.mTargetMet);
        out.set("stopReason", r.mStopReason);
        out.set("numMeasured", static_cast<double>(r.mSupport.mNumMeasured));
        out.set("numInferred", static_cast<double>(r.mSupport.mNumInferred));
        return out;
    });
}

/// Offset, thicken or hollow a surface (roadmap 7.8.4): @p rKind is
/// "offset", "thicken" or "hollow", @p Amount the distance, thickness or
/// wall, @p rOptions `{side, smoothIterations}`.
val offset_surface_js(const val& rMeshObj, const std::string& rKind, double Amount,
                      const val& rOptions) {
    return with_js_errors([&]() -> val {
        std::string side = "inward";
        int smooth = 0;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the offset options", {"side", "smoothIterations"});
            if (rOptions.hasOwnProperty("side"))
                side = rOptions["side"].as<std::string>();
            if (rOptions.hasOwnProperty("smoothIterations"))
                smooth = rOptions["smoothIterations"].as<int>();
        }
        const meshioplusplus::Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::OffsetSurfaceResult r;
        if (rKind == "offset") {
            r = meshioplusplus::offset_surface(mesh, {Amount, smooth});
        } else if (rKind == "thicken") {
            meshioplusplus::ThickenOptions o;
            o.mThickness = Amount;
            o.mSide = meshioplusplus::thicken_side_from_name(side);
            o.mSmoothIterations = smooth;
            r = meshioplusplus::thicken(mesh, o);
        } else if (rKind == "hollow") {
            r = meshioplusplus::hollow(mesh, Amount, smooth);
        } else {
            throw std::invalid_argument(
                "meshio++: offsetSurface: kind is offset, thicken or hollow");
        }
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numNotVisible", static_cast<double>(r.mNumNotVisible));
        out.set("numClamped", static_cast<double>(r.mNumClamped));
        out.set("numFolded", static_cast<double>(r.mNumFolded));
        out.set("numRimQuads", static_cast<double>(r.mNumRimQuads));
        out.set("maxMove", r.mMaxMove);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// Reverse the winding of cells (roadmap 7.8.2): `{mesh, numFlipped}`.
val flip_normals_js(const val& rMeshObj, const std::string& rRegion) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FlipNormalsResult r =
            meshioplusplus::flip_normals(val_to_mesh(rMeshObj), rRegion);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numFlipped", static_cast<double>(r.mNumFlipped));
        return out;
    });
}

/**
 * @brief Remove a scan's crumbs (roadmap 7.8.1). @p rOptions is
 * `{connectivity, minDiagonal, minArea, minCells, relative, dryRun}`.
 */
val remove_islands_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RemoveIslandsOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the removeIslands options",
                {"connectivity", "minDiagonal", "minArea", "minCells", "relative", "dryRun"});
            if (rOptions.hasOwnProperty("connectivity"))
                o.mConnectivity = meshioplusplus::island_connectivity_from_name(
                    rOptions["connectivity"].as<std::string>());
            if (rOptions.hasOwnProperty("minDiagonal"))
                o.mMinDiagonal = rOptions["minDiagonal"].as<double>();
            if (rOptions.hasOwnProperty("minArea"))
                o.mMinArea = rOptions["minArea"].as<double>();
            if (rOptions.hasOwnProperty("minCells"))
                o.mMinCells = static_cast<std::int64_t>(rOptions["minCells"].as<double>());
            if (rOptions.hasOwnProperty("relative"))
                o.mRelative = rOptions["relative"].as<bool>();
            if (rOptions.hasOwnProperty("dryRun"))
                o.mDryRun = rOptions["dryRun"].as<bool>();
        }
        meshioplusplus::RemoveIslandsResult r =
            meshioplusplus::remove_islands(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numComponents", static_cast<double>(r.mNumComponents));
        out.set("numRemoved", static_cast<double>(r.mNumRemoved));
        out.set("numCellsRemoved", static_cast<double>(r.mNumCellsRemoved));
        out.set("numPointsRemoved", static_cast<double>(r.mNumPointsRemoved));
        return out;
    });
}

/**
 * @brief Elements, dimensions and GD&T (roadmap 7.2) by a JSON spec (text).
 * Returns `{mesh, report, numFail, warnings}`, `report` the JSON text.
 */
val measure_js(const val& rMeshObj, const std::string& rSpec) {
    return with_js_errors([&]() -> val {
        meshioplusplus::MeasureResult r = meshioplusplus::measure(val_to_mesh(rMeshObj), rSpec);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("report", r.mReportJson);
        out.set("numFail", static_cast<double>(r.mNumFail));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// The 3-2-1 datum alignment (roadmap 7.3.4): `{mesh, matrix}` (row-major 16).
val align_datums_js(const val& rMeshObj, const std::string& rPrimary, const std::string& rSecondary,
                    const std::string& rOrigin) {
    return with_js_errors([&]() -> val {
        meshioplusplus::AlignDatumsResult r =
            meshioplusplus::align_datums(val_to_mesh(rMeshObj), rPrimary, rSecondary, rOrigin);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("matrix", float64_array_from(r.mMatrix.data(), 16));
        return out;
    });
}

/// A measured element as a fitted primitive (roadmap 7.4.2): `{type, params}`.
val measure_element_primitive_js(const val& rMeshObj, const std::string& rName) {
    return with_js_errors([&]() -> val {
        const auto [type, params] = meshioplusplus::measure_element_primitive(
            meshioplusplus::measure_element(val_to_mesh(rMeshObj), rName));
        val out = val::object();
        out.set("type", static_cast<double>(type));
        out.set("params", float64_array_from(params.data(), 10));
        return out;
    });
}

/**
 * @brief Fitted primitives as STEP elements (roadmap 7.6.5), written to
 * @p rPath in the virtual file system. @p rOptions is `{patches, segments}`.
 */
val write_step_elements_js(const std::string& rPath, const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::StepElementsOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the writeStepElements options", {"patches", "segments"});
            if (rOptions.hasOwnProperty("patches")) {
                for (const double v : emscripten::vecFromJSArray<double>(rOptions["patches"]))
                    o.mPatches.push_back(static_cast<std::int64_t>(v));
            }
            if (rOptions.hasOwnProperty("segments"))
                o.mSegments = static_cast<std::int64_t>(rOptions["segments"].as<double>());
        }
        const meshioplusplus::StepElementsResult r =
            meshioplusplus::write_step_elements(rPath, val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("numPlanes", static_cast<double>(r.mNumPlanes));
        out.set("numSpheres", static_cast<double>(r.mNumSpheres));
        out.set("numCylinders", static_cast<double>(r.mNumCylinders));
        out.set("numCones", static_cast<double>(r.mNumCones));
        out.set("numTori", static_cast<double>(r.mNumTori));
        out.set("numSkipped", static_cast<double>(r.mNumSkipped));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief A surface as OGC 3D Tiles (roadmap 4.22), returned as its files rather
 * than written. @p rOptions is `{maxTriangles, maxDepth, featureAngle, scale,
 * upAxis, fields, normals, arrays}`.
 */
val tile_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::TileOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the tile options",
                                {"maxTriangles", "maxDepth", "featureAngle", "scale", "upAxis",
                                 "fields", "normals", "arrays"});
            if (rOptions.hasOwnProperty("maxTriangles"))
                o.mMaxTriangles = static_cast<std::int64_t>(rOptions["maxTriangles"].as<double>());
            if (rOptions.hasOwnProperty("maxDepth"))
                o.mMaxDepth = static_cast<std::int64_t>(rOptions["maxDepth"].as<double>());
            if (rOptions.hasOwnProperty("featureAngle"))
                o.mFeatureAngle = rOptions["featureAngle"].as<double>();
            if (rOptions.hasOwnProperty("scale"))
                o.mScale = rOptions["scale"].as<double>();
            if (rOptions.hasOwnProperty("upAxis"))
                o.mUpAxis =
                    meshioplusplus::tile_up_axis_from_name(rOptions["upAxis"].as<std::string>());
            if (rOptions.hasOwnProperty("fields"))
                o.mFields = rOptions["fields"].as<bool>();
            if (rOptions.hasOwnProperty("normals"))
                o.mNormals = rOptions["normals"].as<bool>();
            if (rOptions.hasOwnProperty("arrays"))
                o.mArrays = emscripten::vecFromJSArray<std::string>(rOptions["arrays"]);
        }
        const meshioplusplus::TileFiles r = meshioplusplus::tile_files(val_to_mesh(rMeshObj), o);
        val files = val::array();
        for (const meshioplusplus::TileFile& f : r.mFiles) {
            val entry = val::object();
            entry.set("path", f.mPath);
            entry.set("bytes", val(emscripten::typed_memory_view(
                                       f.mBytes.size(),
                                       reinterpret_cast<const std::uint8_t*>(f.mBytes.data())))
                                   .call<val>("slice"));
            files.call<void>("push", entry);
        }
        val out = val::object();
        out.set("files", files);
        out.set("numTiles", static_cast<double>(r.mReport.mNumTiles));
        out.set("numLeaves", static_cast<double>(r.mReport.mNumLeaves));
        out.set("numLevels", static_cast<double>(r.mReport.mNumLevels));
        out.set("numTriangles", static_cast<double>(r.mReport.mNumTriangles));
        out.set("numTileTriangles", static_cast<double>(r.mReport.mNumTileTriangles));
        out.set("numRootTriangles", static_cast<double>(r.mReport.mNumRootTriangles));
        out.set("numOversized", static_cast<double>(r.mReport.mNumOversized));
        out.set("numBytes", static_cast<double>(r.mReport.mNumBytes));
        out.set("rootError", r.mReport.mRootError);
        val warnings = val::array();
        for (const std::string& w : r.mReport.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief The outline of a part along a direction (roadmap 7.6.3). @p rOptions
 * is `{normal, clearance, roundAngle, arcSegments, extrude, region,
 * mergeTolerance}`.
 */
val silhouette_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SilhouetteOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the silhouette options",
                                {"normal", "clearance", "roundAngle", "arcSegments", "extrude",
                                 "region", "mergeTolerance"});
            if (rOptions.hasOwnProperty("normal"))
                o.mNormal = prim_js_vec3(rOptions["normal"], {{0.0, 0.0, 1.0}}, false);
            if (rOptions.hasOwnProperty("clearance"))
                o.mClearance = rOptions["clearance"].as<double>();
            if (rOptions.hasOwnProperty("roundAngle"))
                o.mRoundAngleDeg = rOptions["roundAngle"].as<double>();
            if (rOptions.hasOwnProperty("arcSegments"))
                o.mArcSegments = static_cast<std::int64_t>(rOptions["arcSegments"].as<double>());
            if (rOptions.hasOwnProperty("extrude"))
                o.mExtrude = rOptions["extrude"].as<bool>();
            if (rOptions.hasOwnProperty("region"))
                o.mRegion = rOptions["region"].as<std::string>();
            if (rOptions.hasOwnProperty("mergeTolerance"))
                o.mMergeTolerance = rOptions["mergeTolerance"].as<double>();
        }
        meshioplusplus::SilhouetteResult r = meshioplusplus::silhouette(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numLoops", static_cast<double>(r.mNumLoops));
        out.set("numOuter", static_cast<double>(r.mNumOuter));
        out.set("numHoles", static_cast<double>(r.mNumHoles));
        out.set("numTriangles", static_cast<double>(r.mNumTriangles));
        out.set("area", r.mArea);
        out.set("perimeter", r.mPerimeter);
        out.set("minHeight", r.mMinHeight);
        out.set("maxHeight", r.mMaxHeight);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief Lines, arcs and circles from chained sections (roadmap 7.6.2).
 * @p rOptions is `{tolerance, snapAngle, normal, minArcPoints, minArcSweep}`.
 */
val fit_curves_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FitCurvesOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the fitCurves options",
                {"tolerance", "snapAngle", "normal", "minArcPoints", "minArcSweep"});
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("snapAngle"))
                o.mSnapAngleDeg = rOptions["snapAngle"].as<double>();
            if (rOptions.hasOwnProperty("normal"))
                o.mNormal = prim_js_vec3(rOptions["normal"], {{0.0, 0.0, 0.0}}, false);
            if (rOptions.hasOwnProperty("minArcPoints"))
                o.mMinArcPoints = static_cast<std::int64_t>(rOptions["minArcPoints"].as<double>());
            if (rOptions.hasOwnProperty("minArcSweep"))
                o.mMinArcSweepDeg = rOptions["minArcSweep"].as<double>();
        }
        meshioplusplus::FitCurvesResult r = meshioplusplus::fit_curves(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        val pieces = val::array();
        for (const meshioplusplus::SketchPiece& p : r.mPieces) {
            val d = val::object();
            d.set("type", std::string(meshioplusplus::sketch_piece_type_name(p.mType)));
            val st = val::array(), en = val::array(), ce = val::array();
            for (std::size_t k = 0; k < 2; ++k) {
                st.call<void>("push", p.mStart[k]);
                en.call<void>("push", p.mEnd[k]);
                ce.call<void>("push", p.mCentre[k]);
            }
            d.set("start", st);
            d.set("end", en);
            d.set("centre", ce);
            d.set("radius", p.mRadius);
            d.set("sweep", p.mSweepDeg);
            d.set("residual", p.mResidual);
            d.set("numPoints", static_cast<double>(p.mNumPoints));
            d.set("chain", static_cast<double>(p.mChain));
            d.set("frame", static_cast<double>(p.mFrame));
            pieces.call<void>("push", d);
        }
        out.set("pieces", pieces);
        val frames = val::array();
        for (const auto& f : r.mFrames)
            frames.call<void>("push", float64_array_from(f.data(), 16));
        out.set("frames", frames);
        out.set("numLines", static_cast<double>(r.mNumLines));
        out.set("numArcs", static_cast<double>(r.mNumArcs));
        out.set("numCircles", static_cast<double>(r.mNumCircles));
        out.set("maxResidual", r.mMaxResidual);
        out.set("tolerance", r.mTolerance);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief Chained sections at parallel planes (roadmap 7.6.1): `direction`,
 * `offsets`, `minLength`, `recordParentIds`.
 */
val sections_js(const val& rMeshObj, const val& rDirection, const val& rOffsets, double MinLength,
                bool recordParentIds) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SectionsOptions o;
        for (unsigned i = 0; i < 3; ++i)
            o.mDirection[i] = rDirection[i].as<double>();
        o.mOffsets = emscripten::vecFromJSArray<double>(rOffsets);
        o.mMinLength = MinLength;
        o.mRecordParentIds = recordParentIds;
        return mesh_to_val(meshioplusplus::sections(val_to_mesh(rMeshObj), o));
    });
}

/**
 * @brief Isosurfaces / contours: the level set of a scalar point_data field,
 * cut with the same marching tetrahedra as slice. `component` is negative for
 * the row magnitude. Returns one mesh holding every contour, tagged per cell
 * with `iso:value` (Float64) and `iso:index` (Int64).
 */
/**
 * @brief A regular hexahedron lattice from nothing -- the only binding here
 * that takes no input mesh. Points run x fastest, then y, then z.
 */
val grid_js(const val& rDims, const val& rOrigin, const val& rSpacing, double maxCells) {
    return with_js_errors([&]() -> val {
        std::array<std::int64_t, 3> dims{{0, 0, 0}};
        std::array<double, 3> origin{{0.0, 0.0, 0.0}};
        std::array<double, 3> spacing{{1.0, 1.0, 1.0}};
        for (unsigned i = 0; i < 3; ++i) {
            dims[i] = static_cast<std::int64_t>(rDims[i].as<double>());
            if (!rOrigin.isUndefined() && !rOrigin.isNull())
                origin[i] = rOrigin[i].as<double>();
            if (!rSpacing.isUndefined() && !rSpacing.isNull())
                spacing[i] = rSpacing[i].as<double>();
        }
        return mesh_to_val(
            meshioplusplus::grid(dims, origin, spacing, static_cast<std::int64_t>(maxCells)));
    });
}

// The parametric generators (operations/primitives.hpp): `grid`'s siblings, and
// like it bindings that take no input mesh. An absent (undefined / null) array
// takes the C++ default.
std::array<double, 3> prim_js_vec3(const val& rV, const std::array<double, 3>& rDefault,
                                   bool PadZero) {
    if (rV.isUndefined() || rV.isNull())
        return rDefault;
    const unsigned n = rV["length"].as<unsigned>();
    if (n == 2 && PadZero)
        return {{rV[0].as<double>(), rV[1].as<double>(), 0.0}};
    if (n != 3)
        throw std::invalid_argument("meshio++: expected an array of three numbers");
    return {{rV[0].as<double>(), rV[1].as<double>(), rV[2].as<double>()}};
}

std::vector<std::int64_t> prim_js_counts(const val& rV, std::size_t N, std::int64_t Default) {
    std::vector<std::int64_t> out(N, Default);
    if (rV.isUndefined() || rV.isNull())
        return out;
    if (rV["length"].as<unsigned>() != N)
        throw std::invalid_argument("meshio++: expected an array of " + std::to_string(N) +
                                    " counts");
    for (unsigned i = 0; i < N; ++i)
        out[i] = static_cast<std::int64_t>(rV[i].as<double>());
    return out;
}

std::array<std::int64_t, 3> prim_js_dims3(const val& rV) {
    const auto d = prim_js_counts(rV, 3, 1);
    return {{d[0], d[1], d[2]}};
}

val rectangle_js(const val& rDims, const val& rSize, const val& rOrigin,
                 const std::string& rCellType, const std::string& rSplit, int order,
                 double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        const auto d = prim_js_counts(rDims, 2, 1);
        std::array<double, 2> size{{1.0, 1.0}};
        if (!rSize.isUndefined() && !rSize.isNull()) {
            if (rSize["length"].as<unsigned>() != 2)
                throw std::invalid_argument("meshio++: size expects two numbers");
            size = {{rSize[0].as<double>(), rSize[1].as<double>()}};
        }
        return mesh_to_val(meshioplusplus::rectangle(
            {{d[0], d[1]}}, size, prim_js_vec3(rOrigin, {{0.0, 0.0, 0.0}}, true), rCellType, rSplit,
            order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val box_js(const val& rDims, const val& rSize, const val& rOrigin, const std::string& rCellType,
           int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        const auto d = prim_js_counts(rDims, 3, 1);
        return mesh_to_val(
            meshioplusplus::box({{d[0], d[1], d[2]}}, prim_js_vec3(rSize, {{1.0, 1.0, 1.0}}, false),
                                prim_js_vec3(rOrigin, {{0.0, 0.0, 0.0}}, false), rCellType, order,
                                static_cast<std::int64_t>(maxCells), complete));
    });
}

val disk_js(double radius, double n, const val& rCenter, const std::string& rCellType, int order,
            double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::disk(
            radius, static_cast<std::int64_t>(n), prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            rCellType, order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val uv_sphere_js(double radius, double nu, double nv, const val& rCenter,
                 const std::string& rCellType, int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::uv_sphere(
            radius, static_cast<std::int64_t>(nu), static_cast<std::int64_t>(nv),
            prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), rCellType, order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val icosa_sphere_js(double radius, double subdivisions, const val& rCenter, int order,
                    double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(
            meshioplusplus::icosa_sphere(radius, static_cast<std::int64_t>(subdivisions),
                                         prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), order,
                                         static_cast<std::int64_t>(maxCells), complete));
    });
}

val cylinder_js(double radius, double height, double nxy, double nz, const val& rCenter,
                const std::string& rCellType, int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::cylinder(
            radius, height, static_cast<std::int64_t>(nxy), static_cast<std::int64_t>(nz),
            prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), rCellType, order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val reference_triangle_js(double n, const val& rSize, const val& rOrigin, int order,
                          double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        std::array<double, 2> size{{1.0, 1.0}};
        if (!rSize.isUndefined() && !rSize.isNull()) {
            if (rSize["length"].as<unsigned>() != 2)
                throw std::invalid_argument("meshio++: size expects two numbers");
            size = {{rSize[0].as<double>(), rSize[1].as<double>()}};
        }
        return mesh_to_val(meshioplusplus::reference_triangle(
            static_cast<std::int64_t>(n), size, prim_js_vec3(rOrigin, {{0.0, 0.0, 0.0}}, true),
            order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val ngon_js(double sides, double radius, double rings, const val& rCenter, int order,
            double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::ngon(
            static_cast<std::int64_t>(sides), radius, static_cast<std::int64_t>(rings),
            prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val annulus_js(double innerRadius, double outerRadius, double ntheta, double nr, double angle,
               const val& rCenter, const std::string& rCellType, int order, double maxCells,
               bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::annulus(
            innerRadius, outerRadius, static_cast<std::int64_t>(ntheta),
            static_cast<std::int64_t>(nr), angle, prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            rCellType, order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val lshape_js(double n, double size, const val& rCenter, const std::string& rCellType, int order,
              double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::lshape(
            static_cast<std::int64_t>(n), size, prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            rCellType, order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val plate_with_hole_js(double radius, double size, double nt, double nr, const val& rCenter,
                       const std::string& rCellType, int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::plate_with_hole(
            radius, size, static_cast<std::int64_t>(nt), static_cast<std::int64_t>(nr),
            prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), rCellType, order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val honeycomb_js(const val& rDims, double edge, const val& rOrigin, double maxCells) {
    return with_js_errors([&]() -> val {
        const auto d = prim_js_counts(rDims, 2, 4);
        return mesh_to_val(meshioplusplus::honeycomb({{d[0], d[1]}}, edge,
                                                     prim_js_vec3(rOrigin, {{0.0, 0.0, 0.0}}, true),
                                                     static_cast<std::int64_t>(maxCells)));
    });
}

val line_js(double n, const val& rStart, const val& rEnd, int order, double maxCells,
            bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::line(static_cast<std::int64_t>(n),
                                                prim_js_vec3(rStart, {{0.0, 0.0, 0.0}}, false),
                                                prim_js_vec3(rEnd, {{1.0, 0.0, 0.0}}, false), order,
                                                static_cast<std::int64_t>(maxCells), complete));
    });
}

val circle_js(double radius, double n, const val& rCenter, int order, double maxCells,
              bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::circle(
            radius, static_cast<std::int64_t>(n), prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val helix_js(double radius, double pitch, double turns, double n, const val& rCenter, int order,
             double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::helix(radius, pitch, turns, static_cast<std::int64_t>(n),
                                                 prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
                                                 order, static_cast<std::int64_t>(maxCells),
                                                 complete));
    });
}

val sphere_points_js(double n, double radius, const val& rCenter, double maxCells) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::sphere_points(
            static_cast<std::int64_t>(n), radius, prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            static_cast<std::int64_t>(maxCells)));
    });
}

val box_points_js(double n, const val& rSize, const val& rOrigin, double seed, double maxCells) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::box_points(
            static_cast<std::int64_t>(n), prim_js_vec3(rSize, {{1.0, 1.0, 1.0}}, false),
            prim_js_vec3(rOrigin, {{0.0, 0.0, 0.0}}, false), static_cast<std::uint64_t>(seed),
            static_cast<std::int64_t>(maxCells)));
    });
}

val tetra_sphere_js(double radius, double subdivisions, const val& rCenter, int order,
                    double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(
            meshioplusplus::tetra_sphere(radius, static_cast<std::int64_t>(subdivisions),
                                         prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), order,
                                         static_cast<std::int64_t>(maxCells), complete));
    });
}

val octa_sphere_js(double radius, double subdivisions, const val& rCenter, int order,
                   double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(
            meshioplusplus::octa_sphere(radius, static_cast<std::int64_t>(subdivisions),
                                        prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), order,
                                        static_cast<std::int64_t>(maxCells), complete));
    });
}

val cube_sphere_js(double radius, double n, const val& rCenter, const std::string& cellType,
                   int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::cube_sphere(
            radius, static_cast<std::int64_t>(n), prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            cellType, order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val geo_sphere_js(double radius, double n, const val& rCenter, int order, double maxCells,
                  bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::geo_sphere(
            radius, static_cast<std::int64_t>(n), prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val torus_js(double majorRadius, double minorRadius, double nu, double nv, const val& rCenter,
             const std::string& cellType, int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::torus(
            majorRadius, minorRadius, static_cast<std::int64_t>(nu), static_cast<std::int64_t>(nv),
            prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), cellType, order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val moebius_js(double radius, double width, double nu, double nv, double numTwists,
               const val& rCenter, const std::string& cellType, int order, double maxCells,
               bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::moebius(
            radius, width, static_cast<std::int64_t>(nu), static_cast<std::int64_t>(nv),
            static_cast<std::int64_t>(numTwists), prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            cellType, order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val tube_js(double radius, double height, double ntheta, double nz, const val& rCenter,
            const std::string& cellType, int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::tube(
            radius, height, static_cast<std::int64_t>(ntheta), static_cast<std::int64_t>(nz),
            prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), cellType, order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val cone_js(double radius, double height, double ntheta, double nz, const val& rCenter,
            const std::string& cellType, int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::cone(
            radius, height, static_cast<std::int64_t>(ntheta), static_cast<std::int64_t>(nz),
            prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), cellType, order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val capsule_js(double radius, double height, double ntheta, double nz, double ncap,
               const val& rCenter, const std::string& cellType, int order, double maxCells,
               bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::capsule(
            radius, height, static_cast<std::int64_t>(ntheta), static_cast<std::int64_t>(nz),
            static_cast<std::int64_t>(ncap), prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            cellType, order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val box_surface_js(const val& rDims, const val& rSize, const val& rOrigin,
                   const std::string& cellType, int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::box_surface(
            prim_js_dims3(rDims), prim_js_vec3(rSize, {{1.0, 1.0, 1.0}}, false),
            prim_js_vec3(rOrigin, {{0.0, 0.0, 0.0}}, false), cellType, order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val platonic_js(const std::string& name, double radius, const val& rCenter, double maxCells) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::platonic(name, radius,
                                                    prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
                                                    static_cast<std::int64_t>(maxCells)));
    });
}

val ball_js(double radius, double n, const val& rCenter, const std::string& cellType, int order,
            double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::ball(
            radius, static_cast<std::int64_t>(n), prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            cellType, order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val spherical_shell_js(double innerRadius, double outerRadius, double n, double nr, double ratio,
                       const val& rCenter, int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::spherical_shell(
            innerRadius, outerRadius, static_cast<std::int64_t>(n), static_cast<std::int64_t>(nr),
            ratio, prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val pipe_js(double innerRadius, double outerRadius, double height, double ntheta, double nr,
            double nz, double ratio, const val& rCenter, int order, double maxCells,
            bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::pipe(
            innerRadius, outerRadius, height, static_cast<std::int64_t>(ntheta),
            static_cast<std::int64_t>(nr), static_cast<std::int64_t>(nz), ratio,
            prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val fichera_js(double n, double size, const val& rCenter, const std::string& cellType, int order,
               double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::fichera(
            static_cast<std::int64_t>(n), size, prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            cellType, order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val solid_torus_js(double majorRadius, double minorRadius, double n, double nu, const val& rCenter,
                   int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::solid_torus(
            majorRadius, minorRadius, static_cast<std::int64_t>(n), static_cast<std::int64_t>(nu),
            prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val reference_cells_js(const val& rTypes, bool pairs) {
    return with_js_errors([&]() -> val {
        std::vector<std::string> types;
        if (!rTypes.isUndefined() && !rTypes.isNull())
            for (unsigned i = 0, n = rTypes["length"].as<unsigned>(); i < n; ++i)
                types.push_back(rTypes[i].as<std::string>());
        return mesh_to_val(meshioplusplus::reference_cells(types, pairs));
    });
}

/**
 * @brief Build a regular grid around a mesh. Returns
 * `{mesh, dims, origin, spacing, numOccupied}`. Exactly one of `resolution` and
 * `cellSize` must be given -- pass an empty array / 0 for the other.
 */
val voxelize_js(const val& rMeshObj, const val& rResolution, double cellSize, const val& rBounds,
                double padding, double paddingRelative, const std::string& rFill,
                const std::string& rSign, bool attachOccupancy, double maxCells,
                const std::string& rWatertightCheck, const std::string& rPlane) {
    return with_js_errors([&]() -> val {
        meshioplusplus::VoxelOptions options;
        options.mPlane = meshioplusplus::detail::planar_plane_from_name(rPlane);
        if (!rResolution.isUndefined() && !rResolution.isNull() &&
            rResolution["length"].as<unsigned>() == 3)
            options.mResolution = std::array<std::int64_t, 3>{
                {static_cast<std::int64_t>(rResolution[0].as<double>()),
                 static_cast<std::int64_t>(rResolution[1].as<double>()),
                 static_cast<std::int64_t>(rResolution[2].as<double>())}};
        if (cellSize > 0.0)
            options.mCellSize = cellSize;
        if (!rBounds.isUndefined() && !rBounds.isNull() && rBounds["length"].as<unsigned>() == 6) {
            std::array<double, 6> b{};
            for (unsigned i = 0; i < 6; ++i)
                b[i] = rBounds[i].as<double>();
            options.mBounds = b;
        }
        options.mPadding = padding;
        options.mPaddingRelative = paddingRelative;
        options.mFill = meshioplusplus::voxel_fill_from_name(rFill);
        options.mAttachOccupancy = attachOccupancy;
        options.mMaxCells = static_cast<std::int64_t>(maxCells);
        options.mDistance.mSign = meshioplusplus::sdf_sign_from_name(rSign);
        options.mDistance.mWatertightCheck =
            meshioplusplus::sdf_watertight_check_from_name(rWatertightCheck);

        meshioplusplus::VoxelResult r = meshioplusplus::voxelize(val_to_mesh(rMeshObj), options);
        const auto vec3i = [](const std::array<std::int64_t, 3>& a) {
            val out = val::array();
            for (int i = 0; i < 3; ++i)
                out.call<void>("push", static_cast<double>(a[static_cast<std::size_t>(i)]));
            return out;
        };
        const auto vec3d = [](const std::array<double, 3>& a) {
            val out = val::array();
            for (int i = 0; i < 3; ++i)
                out.call<void>("push", a[static_cast<std::size_t>(i)]);
            return out;
        };
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("dims", vec3i(r.mDims));
        out.set("origin", vec3d(r.mOrigin));
        out.set("spacing", vec3d(r.mSpacing));
        out.set("numOccupied", static_cast<double>(r.mNumOccupied));
        return out;
    });
}

/**
 * @brief Build an octree (quadtree for a planar `line` skin) around a mesh.
 * Returns `{mesh, dimension, numLeaves, numHanging, finestLevel, origin, rootSize}`.
 * Pass an empty array for `rootCells`/`bounds` to take the defaults.
 */
val octree_js(const val& rMeshObj, const val& rRootCells, double minLevel, double maxLevel,
              const val& rBounds, double padding, double paddingRelative, double dimension,
              double sampleDistance, const std::string& rBalance, const std::string& rFill,
              const std::string& rSign, bool attachDistance, bool evenOdd, double maxCells,
              const std::string& rWatertightCheck, const std::string& rTransition, bool snap,
              double surfaceLevel, double curvatureThreshold, double featureAngle,
              const std::string& rSizeArray, const std::string& rPlane) {
    return with_js_errors([&]() -> val {
        meshioplusplus::OctreeOptions options;
        options.mTransition = meshioplusplus::octree_transition_from_name(rTransition);
        options.mSnap = snap;
        options.mSurfaceLevel = static_cast<std::int64_t>(surfaceLevel);
        options.mCurvatureThreshold = curvatureThreshold;
        options.mFeatureAngle = featureAngle;
        options.mSizeArray = rSizeArray;
        options.mPlane = meshioplusplus::detail::planar_plane_from_name(rPlane);
        if (!rRootCells.isUndefined() && !rRootCells.isNull() &&
            rRootCells["length"].as<unsigned>() == 3)
            options.mRootCells = std::array<std::int64_t, 3>{
                {static_cast<std::int64_t>(rRootCells[0].as<double>()),
                 static_cast<std::int64_t>(rRootCells[1].as<double>()),
                 static_cast<std::int64_t>(rRootCells[2].as<double>())}};
        options.mMinLevel = static_cast<std::int64_t>(minLevel);
        options.mMaxLevel = static_cast<std::int64_t>(maxLevel);
        if (!rBounds.isUndefined() && !rBounds.isNull() && rBounds["length"].as<unsigned>() == 6) {
            std::array<double, 6> b{};
            for (unsigned i = 0; i < 6; ++i)
                b[i] = rBounds[i].as<double>();
            options.mBounds = b;
        }
        options.mPadding = padding;
        options.mPaddingRelative = paddingRelative;
        options.mDimension = static_cast<std::int64_t>(dimension);
        options.mSampleDistance = sampleDistance;
        options.mBalance = meshioplusplus::octree_balance_from_name(rBalance);
        options.mFill = meshioplusplus::voxel_fill_from_name(rFill);
        options.mDistance.mSign = meshioplusplus::sdf_sign_from_name(rSign);
        options.mAttachDistance = attachDistance;
        options.mEvenOdd = evenOdd;
        options.mMaxCells = static_cast<std::int64_t>(maxCells);
        options.mDistance.mWatertightCheck =
            meshioplusplus::sdf_watertight_check_from_name(rWatertightCheck);

        meshioplusplus::OctreeResult r = meshioplusplus::octree(val_to_mesh(rMeshObj), options);
        val origin = val::array();
        for (int i = 0; i < 3; ++i)
            origin.call<void>("push", r.mOrigin[static_cast<std::size_t>(i)]);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("dimension", static_cast<double>(r.mDimension));
        out.set("numLeaves", static_cast<double>(r.mNumLeaves));
        out.set("numHanging", static_cast<double>(r.mNumHanging));
        out.set("finestLevel", static_cast<double>(r.mFinestLevel));
        out.set("origin", origin);
        out.set("rootSize", r.mRootSize);
        out.set("numSnapped", static_cast<double>(r.mNumSnapped));
        out.set("numRefused", static_cast<double>(r.mNumRefused));
        return out;
    });
}

/**
 * @brief Mesh the inside of a skin on a balanced octree: `octree_mesh`. See
 * operations/octree_mesh.hpp and doc/octree_mesh.md.
 *
 * @param rOptions `{output, minSize, maxSize, maxLevel, bounds, padding,
 *   paddingRelative, curvatureAngle, featureAngle, cornerAngle, featureSize,
 *   gapCells, gapOutside, sizeArray, surfaceRegion, gradingLayers,
 *   skinGrading, surfaceSize, windingThreshold, windingBeta, conformity,
 *   alphaLong, alphaShort, preserveFeatures, fitIterations,
 *   dihedralFloorGuard, fill, keepOutside, attachDistance, attachQuality,
 *   pillow, hexGrading, untangleIterations, maxCells, maxTets, volumeFix, zeroVolumeFactor,
 *   capFlatness, crossingMargin, crossingGap, hexRetries, hexBalance}`, every key optional
 *   (an unknown key is an error) and defaulting to `OctreeMeshOptions`;
 *   `output` is `'tet'`, `'castellated'` or `'hex'`, `skinGrading`
 *   `'graded'` or `'uniform'`, `conformity` `'stuffing'` or `'cleaving'`,
 *   `fill` `'inside'`, `'all'` or `'cover'`, `hexGrading` `'uniform'` or
 *   `'graded'`, `bounds` six numbers.
 * @return `mesh` and every scalar `OctreeMeshResult` field in camelCase, plus
 *   `rootCells`, `leavesPerLevel`, `origin`, `timings` (`[stage, seconds]`
 *   pairs) and `warnings` as arrays.
 */
val octree_mesh_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::OctreeMeshOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the octreeMesh options",
                                {"output",
                                 "minSize",
                                 "maxSize",
                                 "maxLevel",
                                 "bounds",
                                 "padding",
                                 "paddingRelative",
                                 "curvatureAngle",
                                 "featureAngle",
                                 "cornerAngle",
                                 "featureSize",
                                 "gapCells",
                                 "gapOutside",
                                 "sizeArray",
                                 "surfaceRegion",
                                 "gradingLayers",
                                 "skinGrading",
                                 "surfaceSize",
                                 "windingThreshold",
                                 "windingBeta",
                                 "conformity",
                                 "alphaLong",
                                 "alphaShort",
                                 "preserveFeatures",
                                 "fitIterations",
                                 "dihedralFloorGuard",
                                 "fill",
                                 "keepOutside",
                                 "attachDistance",
                                 "attachQuality",
                                 "pillow",
                                 "hexGrading",
                                 "untangleIterations",
                                 "maxCells",
                                 "maxTets",
                                 "volumeFix",
                                 "zeroVolumeFactor",
                                 "capFlatness",
                                 "crossingMargin",
                                 "crossingGap",
                                 "hexRetries",
                                 "hexBalance"});
            const auto has = [&](const char* pKey) {
                return rOptions.hasOwnProperty(pKey) && !rOptions[pKey].isUndefined() &&
                       !rOptions[pKey].isNull();
            };
            const auto number = [&](const char* pKey) { return rOptions[pKey].as<double>(); };
            const auto integer = [&](const char* pKey) {
                return static_cast<std::int64_t>(rOptions[pKey].as<double>());
            };
            const auto flag = [&](const char* pKey) { return rOptions[pKey].as<bool>(); };
            const auto text = [&](const char* pKey) { return rOptions[pKey].as<std::string>(); };
            if (has("output"))
                options.mOutput = meshioplusplus::octree_mesh_output_from_name(text("output"));
            if (has("minSize"))
                options.mMinSize = number("minSize");
            if (has("maxSize"))
                options.mMaxSize = number("maxSize");
            if (has("maxLevel"))
                options.mMaxLevel = integer("maxLevel");
            if (has("bounds")) {
                const val bounds = rOptions["bounds"];
                if (bounds["length"].as<unsigned>() != 6)
                    throw std::invalid_argument(
                        "meshio++: octree_mesh: bounds must be six numbers "
                        "[xmin, ymin, zmin, xmax, ymax, zmax]");
                std::array<double, 6> b{};
                for (unsigned i = 0; i < 6; ++i)
                    b[i] = bounds[i].as<double>();
                options.mBounds = b;
            }
            if (has("padding"))
                options.mPadding = number("padding");
            if (has("paddingRelative"))
                options.mPaddingRelative = number("paddingRelative");
            if (has("curvatureAngle"))
                options.mCurvatureAngle = number("curvatureAngle");
            if (has("featureAngle"))
                options.mFeatureAngle = number("featureAngle");
            if (has("cornerAngle"))
                options.mCornerAngle = number("cornerAngle");
            if (has("featureSize"))
                options.mFeatureSize = number("featureSize");
            if (has("gapCells"))
                options.mGapCells = number("gapCells");
            if (has("gapOutside"))
                options.mGapOutside = flag("gapOutside");
            if (has("sizeArray"))
                options.mSizeArray = text("sizeArray");
            if (has("surfaceRegion"))
                options.mSurfaceRegion = text("surfaceRegion");
            if (has("gradingLayers"))
                options.mGradingLayers = integer("gradingLayers");
            if (has("skinGrading"))
                options.mSkinGrading =
                    meshioplusplus::octree_mesh_skin_grading_from_name(text("skinGrading"));
            if (has("surfaceSize"))
                options.mSurfaceSize = number("surfaceSize");
            if (has("windingThreshold"))
                options.mWindingThreshold = number("windingThreshold");
            if (has("windingBeta"))
                options.mWindingBeta = number("windingBeta");
            if (has("conformity"))
                options.mConformity =
                    meshioplusplus::octree_mesh_conformity_from_name(text("conformity"));
            if (has("alphaLong"))
                options.mAlphaLong = number("alphaLong");
            if (has("alphaShort"))
                options.mAlphaShort = number("alphaShort");
            if (has("preserveFeatures"))
                options.mPreserveFeatures = flag("preserveFeatures");
            if (has("fitIterations"))
                options.mFitIterations = integer("fitIterations");
            if (has("dihedralFloorGuard"))
                options.mDihedralFloorGuard = flag("dihedralFloorGuard");
            if (has("fill"))
                options.mFill = meshioplusplus::octree_mesh_fill_from_name(text("fill"));
            if (has("keepOutside"))
                options.mKeepOutside = flag("keepOutside");
            if (has("attachDistance"))
                options.mAttachDistance = flag("attachDistance");
            if (has("attachQuality"))
                options.mAttachQuality = flag("attachQuality");
            if (has("pillow"))
                options.mPillow = flag("pillow");
            if (has("hexGrading"))
                options.mHexGrading =
                    meshioplusplus::octree_mesh_hex_grading_from_name(text("hexGrading"));
            if (has("untangleIterations"))
                options.mUntangleIterations = integer("untangleIterations");
            if (has("maxCells"))
                options.mMaxCells = integer("maxCells");
            if (has("maxTets"))
                options.mMaxTets = integer("maxTets");
            if (has("volumeFix"))
                options.mVolumeFix = flag("volumeFix");
            if (has("zeroVolumeFactor"))
                options.mZeroVolumeFactor = number("zeroVolumeFactor");
            if (has("capFlatness"))
                options.mCapFlatness = number("capFlatness");
            if (has("crossingMargin"))
                options.mCrossingMargin = number("crossingMargin");
            if (has("crossingGap"))
                options.mCrossingGap = number("crossingGap");
            if (has("hexRetries"))
                options.mHexRetries = integer("hexRetries");
            if (has("hexBalance"))
                options.mHexBalance =
                    meshioplusplus::octree_mesh_hex_balance_from_name(text("hexBalance"));
        }

        meshioplusplus::OctreeMeshResult r =
            meshioplusplus::octree_mesh(val_to_mesh(rMeshObj), options);
        val origin = val::array();
        for (int i = 0; i < 3; ++i)
            origin.call<void>("push", r.mOrigin[static_cast<std::size_t>(i)]);
        val root_cells = val::array();
        for (int i = 0; i < 3; ++i)
            root_cells.call<void>("push",
                                  static_cast<double>(r.mRootCells[static_cast<std::size_t>(i)]));
        val leaves_per_level = val::array();
        for (const std::int64_t n : r.mLeavesPerLevel)
            leaves_per_level.call<void>("push", static_cast<double>(n));
        val timings = val::array();
        for (const auto& [stage, seconds] : r.mTimings) {
            val pair = val::array();
            pair.call<void>("push", stage);
            pair.call<void>("push", seconds);
            timings.call<void>("push", pair);
        }
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);

        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("output", std::string(meshioplusplus::octree_mesh_output_name(r.mOutput)));
        out.set("origin", origin);
        out.set("rootSize", r.mRootSize);
        out.set("rootCells", root_cells);
        out.set("leavesPerLevel", leaves_per_level);
        const std::pair<const char*, std::int64_t> counters[] = {
            {"maxLevel", r.mMaxLevel},
            {"finestLevel", r.mFinestLevel},
            {"surfaceLevel", r.mSurfaceLevel},
            {"numLeaves", r.mNumLeaves},
            {"numPoints", r.mNumPoints},
            {"numCells", r.mNumCells},
            {"numHexahedra", r.mNumHexahedra},
            {"numTetrahedra", r.mNumTetrahedra},
            {"numInside", r.mNumInside},
            {"numBoundaryCells", r.mNumBoundaryCells},
            {"numSurrogateFaces", r.mNumSurrogateFaces},
            {"numHanging", r.mNumHanging},
            {"numCutPoints", r.mNumCutPoints},
            {"numWarped", r.mNumWarped},
            {"numWarpRefused", r.mNumWarpRefused},
            {"numInverted", r.mNumInverted},
            {"numBoundaryEdgesOpen", r.mNumBoundaryEdgesOpen},
            {"numNonManifoldBoundaryEdges", r.mNumNonManifoldBoundaryEdges},
            {"numCorners", r.mNumCorners},
            {"numCornersSnapped", r.mNumCornersSnapped},
            {"numFeatureChains", r.mNumFeatureChains},
            {"numFeatureChainsMissed", r.mNumFeatureChainsMissed},
            {"numFeatureMoves", r.mNumFeatureMoves},
            {"numOptimizedMoves", r.mNumOptimizedMoves},
            {"numFlips", r.mNumFlips},
            {"numWindingRechecks", r.mNumWindingRechecks},
            {"numWindingSkipped", r.mNumWindingSkipped},
            {"numGapsFilled", r.mNumGapsFilled},
            {"numGapsSkipped", r.mNumGapsSkipped},
            {"numCollapsed", r.mNumCollapsed},
            {"numReordered", r.mNumReordered},
            {"numOverlaps", r.mNumOverlaps},
            {"numCapsRemoved", r.mNumCapsRemoved},
            {"numSplit", r.mNumSplit},
            {"numSlivers", r.mNumSlivers},
            {"numUntangled", r.mNumUntangled},
            {"numHexRetries", r.mNumHexRetries},
        };
        for (const auto& [name, value] : counters)
            out.set(name, static_cast<double>(value));
        out.set("minSize", r.mMinSize);
        out.set("maxSize", r.mMaxSize);
        out.set("minDihedral", r.mMinDihedral);
        out.set("maxDihedral", r.mMaxDihedral);
        out.set("minScaledJacobian", r.mMinScaledJacobian);
        out.set("hausdorffToSkin", r.mHausdorffToSkin);
        out.set("guaranteeApplies", r.mGuaranteeApplies);
        out.set("timings", timings);
        out.set("warnings", warnings);
        return out;
    });
}

/// @brief What is wrong with a surface, in numbers.
val surface_watertight_check_js(const val& rMeshObj) {
    return with_js_errors([&]() -> val {
        const meshioplusplus::SurfaceQuality q =
            meshioplusplus::surface_watertight_check(val_to_mesh(rMeshObj));
        val out = val::object();
        out.set("boundaryEdges", static_cast<double>(q.mBoundaryEdges));
        out.set("nonManifoldEdges", static_cast<double>(q.mNonManifoldEdges));
        out.set("inconsistentPairs", static_cast<double>(q.mInconsistentPairs));
        out.set("degenerateTriangles", static_cast<double>(q.mDegenerateTriangles));
        out.set("watertight", q.mWatertight);
        return out;
    });
}

namespace {

meshioplusplus::SurfaceDistanceOptions sdf_options_js(const std::string& rSign,
                                                      const std::string& rLocation, double band,
                                                      bool recordInside,
                                                      const std::string& rWatertightCheck) {
    meshioplusplus::SurfaceDistanceOptions options;
    options.mSign = meshioplusplus::sdf_sign_from_name(rSign);
    options.mLocation = meshioplusplus::sdf_location_from_name(rLocation);
    options.mBand = band;
    options.mRecordInside = recordInside;
    options.mWatertightCheck = meshioplusplus::sdf_watertight_check_from_name(rWatertightCheck);
    return options;
}

}  // namespace

/**
 * @brief Signed distances from a flat `[x0,y0,z0, x1,y1,z1, ...]` array to a
 * surface. Returns a `Float64Array`; negative is inside.
 */
val sample_distance_js(const val& rSurfaceObj, const val& rPoints, const std::string& rSign,
                       double band, const std::string& rWatertightCheck) {
    return with_js_errors([&]() -> val {
        const unsigned n = rPoints["length"].as<unsigned>();
        if (n % 3 != 0)
            throw meshioplusplus::ReadError(
                "sample_distance: points must be a flat array of x, y, z triples");
        std::vector<double> flat(n);
        for (unsigned i = 0; i < n; ++i)
            flat[i] = rPoints[i].as<double>();
        const NDArray query = NDArray::MakeView(meshioplusplus::DType::Float64,
                                                {static_cast<std::size_t>(n / 3), std::size_t{3}},
                                                reinterpret_cast<std::byte*>(flat.data()));
        return ndarray_to_float64_array(meshioplusplus::sample_distance(
            val_to_mesh(rSurfaceObj), query,
            sdf_options_js(rSign, "corner", band, false, rWatertightCheck)));
    });
}

/**
 * @brief Attach the signed distance from a query mesh to a surface. Returns
 * `{mesh, numBanded, quality}`.
 */
val distance_to_surface_js(const val& rQueryObj, const val& rSurfaceObj, const std::string& rSign,
                           const std::string& rLocation, double band, bool recordInside,
                           const std::string& rWatertightCheck) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SurfaceDistanceResult r = meshioplusplus::distance_to_surface(
            val_to_mesh(rQueryObj), val_to_mesh(rSurfaceObj),
            sdf_options_js(rSign, rLocation, band, recordInside, rWatertightCheck));
        val quality = val::object();
        quality.set("boundaryEdges", static_cast<double>(r.mQuality.mBoundaryEdges));
        quality.set("nonManifoldEdges", static_cast<double>(r.mQuality.mNonManifoldEdges));
        quality.set("inconsistentPairs", static_cast<double>(r.mQuality.mInconsistentPairs));
        quality.set("degenerateTriangles", static_cast<double>(r.mQuality.mDegenerateTriangles));
        quality.set("watertight", r.mQuality.mWatertight);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numBanded", static_cast<double>(r.mNumBanded));
        out.set("quality", quality);
        return out;
    });
}

/**
 * @brief Generate a grid over a surface and fill it with signed distances.
 *
 * Returns `{mesh, dims, origin, spacing, maxDepth, numBanded, quality}`, where
 * `dims` are the ROOT cell counts and `spacing` the FINEST cell size.
 *
 * `structure` is `"voxel"` or `"octree"`; `resolution`/`cellSize` size a voxel
 * grid and are an error with `"octree"`, whose finest cell is
 * `rootResolution / 2^maxDepth` and is therefore already determined.
 */
val compute_sdf_js(const val& rSurfaceObj, const std::string& rStructure, const val& rResolution,
                   double cellSize, const val& rBounds, double padding, double paddingRelative,
                   double rootResolution, double maxDepth, double bandCells, bool recordLevels,
                   double maxCells, const std::string& rSign, const std::string& rLocation,
                   double band, const std::string& rWatertightCheck) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SdfOptions options;
        options.mStructure = meshioplusplus::sdf_structure_from_name(rStructure);
        if (!rResolution.isUndefined() && !rResolution.isNull() &&
            rResolution["length"].as<unsigned>() == 3)
            options.mResolution = std::array<std::int64_t, 3>{
                {static_cast<std::int64_t>(rResolution[0].as<double>()),
                 static_cast<std::int64_t>(rResolution[1].as<double>()),
                 static_cast<std::int64_t>(rResolution[2].as<double>())}};
        if (cellSize > 0.0)
            options.mCellSize = cellSize;
        if (!rBounds.isUndefined() && !rBounds.isNull() && rBounds["length"].as<unsigned>() == 6) {
            std::array<double, 6> b{};
            for (unsigned i = 0; i < 6; ++i)
                b[i] = rBounds[i].as<double>();
            options.mBounds = b;
        }
        options.mPadding = padding;
        options.mPaddingRelative = paddingRelative;
        options.mRootResolution = static_cast<std::int64_t>(rootResolution);
        options.mMaxDepth = static_cast<std::int64_t>(maxDepth);
        options.mBandCells = bandCells;
        options.mRecordLevels = recordLevels;
        options.mMaxCells = static_cast<std::int64_t>(maxCells);
        options.mDistance =
            sdf_options_js(rSign, rLocation, band, /*recordInside=*/false, rWatertightCheck);

        meshioplusplus::SdfResult r =
            meshioplusplus::compute_sdf(val_to_mesh(rSurfaceObj), options);
        const auto vec3i = [](const std::array<std::int64_t, 3>& a) {
            val out = val::array();
            for (int i = 0; i < 3; ++i)
                out.call<void>("push", static_cast<double>(a[static_cast<std::size_t>(i)]));
            return out;
        };
        const auto vec3d = [](const std::array<double, 3>& a) {
            val out = val::array();
            for (int i = 0; i < 3; ++i)
                out.call<void>("push", a[static_cast<std::size_t>(i)]);
            return out;
        };
        val quality = val::object();
        quality.set("boundaryEdges", static_cast<double>(r.mQuality.mBoundaryEdges));
        quality.set("nonManifoldEdges", static_cast<double>(r.mQuality.mNonManifoldEdges));
        quality.set("inconsistentPairs", static_cast<double>(r.mQuality.mInconsistentPairs));
        quality.set("degenerateTriangles", static_cast<double>(r.mQuality.mDegenerateTriangles));
        quality.set("watertight", r.mQuality.mWatertight);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("dims", vec3i(r.mDims));
        out.set("origin", vec3d(r.mOrigin));
        out.set("spacing", vec3d(r.mSpacing));
        out.set("maxDepth", static_cast<double>(r.mMaxDepth));
        out.set("numBanded", static_cast<double>(r.mNumBanded));
        out.set("quality", quality);
        return out;
    });
}

val isosurface_js(const val& rMeshObj, const std::string& rArray, const val& rIsovalues,
                  int component, bool recordParentIds, const std::string& rMethod,
                  const std::string& rGradient) {
    return with_js_errors([&]() -> val {
        meshioplusplus::IsosurfaceOptions options;
        options.mArrayName = rArray;
        const unsigned n = rIsovalues["length"].as<unsigned>();
        options.mIsovalues.reserve(n);
        for (unsigned i = 0; i < n; ++i)
            options.mIsovalues.push_back(rIsovalues[i].as<double>());
        if (component >= 0)
            options.mComponent = component;
        options.mRecordParentIds = recordParentIds;
        return mesh_to_val(meshioplusplus::isosurface(
            val_to_mesh(rMeshObj), options, meshioplusplus::isosurface_method_from_name(rMethod),
            rGradient));
    });
}

/**
 * @brief Gradient / divergence / curl of a point_data field.
 *
 * `component` is negative for EVERY component -- deliberately the opposite of
 * `isosurface_js`, where negative means the row magnitude. An empty `output`
 * selects `<array>:<operator>`.
 *
 * The result rides the mesh boundary as an (n, 3) or (n, 9) array, so its width
 * travels in the `point_data_components`/`cell_data_components` sibling maps
 * `mesh_to_val` emits -- without those a gradient would come back flattened to
 * (3n, 1), which is exactly the class of bug v9.9.0 fixed.
 */
val gradient_js(const val& rMeshObj, const std::string& rArray, const std::string& rOperator,
                const std::string& rMethod, const std::string& rLocation,
                const std::string& rOutput, int component, bool overwrite) {
    return with_js_errors([&]() -> val {
        meshioplusplus::GradientOptions options;
        options.mArrayName = rArray;
        options.mOperator = meshioplusplus::gradient_operator_from_name(rOperator);
        options.mMethod = meshioplusplus::gradient_method_from_name(rMethod);
        options.mLocation =
            meshioplusplus::data_location_from_name(rLocation.empty() ? "cell" : rLocation);
        options.mOutputName = rOutput;
        if (component >= 0)
            options.mComponent = component;
        options.mOverwrite = overwrite;
        meshioplusplus::GradientResult r = meshioplusplus::gradient(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numSkipped", static_cast<double>(r.mNumSkipped));
        out.set("numFallback", static_cast<double>(r.mNumFallback));
        return out;
    });
}

/**
 * @brief The Hessian (second derivative) of a scalar point_data field --
 * gradient_js's companion one order further, for curvature-based adaptive
 * refinement.
 *
 * A composition of TWO gradient() calls, not a new numerical kernel: the
 * field is differentiated once (Point location), then that (n,3) gradient
 * is differentiated again with the default "gradient" operator, producing
 * (n,9) -- the flattened row-major 3x3 Hessian. `method` is forwarded to
 * BOTH internal passes. An empty `output` selects `<array>:hessian`.
 *
 * A field that is at most LINEAR has an exactly zero Hessian everywhere --
 * the one mesh-shape-independent guarantee. For a genuinely quadratic field
 * the composition is exact on a structured/symmetric mesh away from its own
 * boundary and a good, standard, but genuinely approximate curvature
 * estimate on an irregular mesh (see doc/hessian.md). Input must have
 * exactly one component.
 *
 * Like gradient_js, the result's (n,9) width travels in the
 * point_data_components/cell_data_components sibling maps mesh_to_val
 * emits.
 */
val hessian_js(const val& rMeshObj, const std::string& rArray, const std::string& rMethod,
               const std::string& rLocation, const std::string& rOutput, bool overwrite) {
    return with_js_errors([&]() -> val {
        meshioplusplus::HessianOptions options;
        options.mArrayName = rArray;
        options.mMethod = meshioplusplus::gradient_method_from_name(rMethod);
        options.mLocation =
            meshioplusplus::data_location_from_name(rLocation.empty() ? "cell" : rLocation);
        options.mOutputName = rOutput;
        options.mOverwrite = overwrite;
        meshioplusplus::HessianResult r = meshioplusplus::hessian(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numSkipped", static_cast<double>(r.mNumSkipped));
        out.set("numFallback", static_cast<double>(r.mNumFallback));
        return out;
    });
}

/**
 * @brief The ZZ recovery-based error indicator plus marking.
 *
 * A composition of `gradient_js` with the measure-weighted point<->cell
 * averaging round trip; see operations/error.hpp for the indicator/marking
 * contract. `marking` "none" (default) attaches only the Float64 `error:zz`
 * indicator; any other policy also attaches an Int64 0/1 `error:marked`
 * array, so `refine`'s own `--where` selector needs no change at all.
 */
val estimate_error_js(const val& rMeshObj, const std::string& rArray, const std::string& rMethod,
                      const std::string& rMarking, double markingValue, const std::string& rOutput,
                      const std::string& rMarked, bool overwrite) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ErrorOptions options;
        options.mArrayName = rArray;
        options.mMethod = meshioplusplus::error_method_from_name(rMethod);
        options.mMarking = meshioplusplus::error_marking_from_name(rMarking);
        options.mMarkingValue = markingValue;
        options.mOutputName = rOutput;
        options.mMarkedName = rMarked;
        options.mOverwrite = overwrite;
        meshioplusplus::ErrorResult r =
            meshioplusplus::estimate_error(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("globalError", r.mGlobalError);
        out.set("numSkipped", static_cast<double>(r.mNumSkipped));
        out.set("numMarked", static_cast<double>(r.mNumMarked));
        return out;
    });
}

// error_size (roadmap 6.10.2): a per-point size field from a per-cell error
// indicator (Zienkiewicz and Zhu 1987); options {targetError (required),
// errorArray, order, minSize, maxSize, output, overwrite}.
val error_size_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        if (rOptions.isUndefined() || rOptions.isNull() || !rOptions.hasOwnProperty("targetError"))
            throw std::invalid_argument("meshio++: error_size: the options need 'targetError'");
        check_settings_keys(
            rOptions, "the errorSize options",
            {"targetError", "errorArray", "order", "minSize", "maxSize", "output", "overwrite"});
        meshioplusplus::ErrorSizeOptions o;
        o.mTargetError = rOptions["targetError"].as<double>();
        if (rOptions.hasOwnProperty("errorArray"))
            o.mErrorArray = rOptions["errorArray"].as<std::string>();
        if (rOptions.hasOwnProperty("order"))
            o.mOrder = rOptions["order"].as<double>();
        if (rOptions.hasOwnProperty("minSize"))
            o.mMinSize = rOptions["minSize"].as<double>();
        if (rOptions.hasOwnProperty("maxSize"))
            o.mMaxSize = rOptions["maxSize"].as<double>();
        if (rOptions.hasOwnProperty("output"))
            o.mOutputName = rOptions["output"].as<std::string>();
        if (rOptions.hasOwnProperty("overwrite"))
            o.mOverwrite = rOptions["overwrite"].as<bool>();
        meshioplusplus::ErrorSizeResult r = meshioplusplus::error_size(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numCells", static_cast<double>(r.mNumCells));
        out.set("numSkipped", static_cast<double>(r.mNumSkipped));
        out.set("numClamped", static_cast<double>(r.mNumClamped));
        out.set("minSize", r.mMinSize);
        out.set("maxSize", r.mMaxSize);
        return out;
    });
}

// check_conformity (roadmap 3.2.1): hanging nodes, T-junctions, partly
// overlapping and unwelded facets; options {tolerance, attachFlags}.
val check_conformity_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ConformityOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the checkConformity options",
                                {"tolerance", "attachFlags"});
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("attachFlags"))
                o.mAttachFlags = rOptions["attachFlags"].as<bool>();
        }
        meshioplusplus::ConformityResult r =
            meshioplusplus::check_conformity(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("dimension", static_cast<double>(r.mDimension));
        out.set("numHangingNodes", static_cast<double>(r.mNumHangingNodes));
        out.set("numTJunctions", static_cast<double>(r.mNumTJunctions));
        out.set("numPartialOverlaps", static_cast<double>(r.mNumPartialOverlaps));
        out.set("numUnweldedFacets", static_cast<double>(r.mNumUnweldedFacets));
        out.set("numBoundaryFacets", static_cast<double>(r.mNumBoundaryFacets));
        out.set("numNonManifoldFacets", static_cast<double>(r.mNumNonManifoldFacets));
        out.set("conforming", r.mConforming);
        out.set("interfaceMode", r.mInterfaceMode);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

// check_tetrahedra: inverted, degenerate and overlapping tetrahedra; options
// {zeroVolumeFactor}. The mesh is not changed.
val check_tetrahedra_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::TetrahedraCheckOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the checkTetrahedra options", {"zeroVolumeFactor"});
            if (rOptions.hasOwnProperty("zeroVolumeFactor"))
                o.mZeroVolumeFactor = rOptions["zeroVolumeFactor"].as<double>();
        }
        const meshioplusplus::TetrahedraCheckResult r =
            meshioplusplus::check_tetrahedra(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("numTetrahedra", static_cast<double>(r.mNumTetrahedra));
        out.set("numInverted", static_cast<double>(r.mNumInverted));
        out.set("numDegenerate", static_cast<double>(r.mNumDegenerate));
        out.set("numOverlaps", static_cast<double>(r.mNumOverlaps));
        out.set("minVolume", r.mMinVolume);
        out.set("maxVolume", r.mMaxVolume);
        out.set("valid", r.mValid);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// The outcome of a repair operation: `{ mesh, report }`, the report the object of the
/// JSON every binding returns.
val repair_result_to_val(const Mesh& rMesh, const std::string& rJson) {
    val out = val::object();
    out.set("mesh", mesh_to_val(rMesh));
    out.set("report", val::global("JSON").call<val>("parse", rJson));
    return out;
}

// split_non_manifold: see doc/split_non_manifold.md.
val split_non_manifold_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SplitNonManifoldOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the splitNonManifold options",
                                {"vertices", "edges", "recordParentIds"});
            if (rOptions.hasOwnProperty("vertices"))
                o.mVertices = rOptions["vertices"].as<bool>();
            if (rOptions.hasOwnProperty("edges"))
                o.mEdges = rOptions["edges"].as<bool>();
            if (rOptions.hasOwnProperty("recordParentIds"))
                o.mRecordParentIds = rOptions["recordParentIds"].as<bool>();
        }
        const meshioplusplus::RepairStepResult r =
            meshioplusplus::split_non_manifold(val_to_mesh(rMeshObj), o);
        return repair_result_to_val(r.mMesh, meshioplusplus::repair_step_report_json(r, 0));
    });
}

// fill_holes: see doc/fill_holes.md.
val fill_holes_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FillHolesOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the fillHoles options",
                {"maxHoleEdges", "maxHoleSize", "relative", "fillStyle", "refine", "density",
                 "keepBoundaries", "fillValue", "regionForNewCells", "recordParentIds"});
            if (rOptions.hasOwnProperty("maxHoleEdges"))
                o.mMaxHoleEdges = static_cast<std::int64_t>(rOptions["maxHoleEdges"].as<double>());
            if (rOptions.hasOwnProperty("maxHoleSize"))
                o.mMaxHoleSize = rOptions["maxHoleSize"].as<double>();
            if (rOptions.hasOwnProperty("relative"))
                o.mRelative = rOptions["relative"].as<bool>();
            if (rOptions.hasOwnProperty("fillStyle"))
                o.mFillStyle = meshioplusplus::repair_fill_style_from_name(
                    rOptions["fillStyle"].as<std::string>());
            if (rOptions.hasOwnProperty("refine"))
                o.mRefine = rOptions["refine"].as<bool>();
            if (rOptions.hasOwnProperty("density"))
                o.mDensity = rOptions["density"].as<double>();
            if (rOptions.hasOwnProperty("keepBoundaries"))
                o.mKeepBoundaries =
                    emscripten::vecFromJSArray<std::string>(rOptions["keepBoundaries"]);
            if (rOptions.hasOwnProperty("fillValue"))
                o.mFillValue = rOptions["fillValue"].as<double>();
            if (rOptions.hasOwnProperty("regionForNewCells"))
                o.mRegionForNewCells = rOptions["regionForNewCells"].as<std::string>();
            if (rOptions.hasOwnProperty("recordParentIds"))
                o.mRecordParentIds = rOptions["recordParentIds"].as<bool>();
        }
        const meshioplusplus::RepairStepResult r =
            meshioplusplus::fill_holes(val_to_mesh(rMeshObj), o);
        return repair_result_to_val(r.mMesh, meshioplusplus::repair_step_report_json(r, 0));
    });
}

// fix_cell_orientation: see doc/fix_cell_orientation.md.
val fix_cell_orientation_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FixCellOrientationOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the fixCellOrientation options", {"types"});
            if (rOptions.hasOwnProperty("types"))
                o.mTypes = emscripten::vecFromJSArray<std::string>(rOptions["types"]);
        }
        const meshioplusplus::RepairStepResult r =
            meshioplusplus::fix_cell_orientation(val_to_mesh(rMeshObj), o);
        return repair_result_to_val(r.mMesh, meshioplusplus::repair_step_report_json(r, 0));
    });
}

// stitch: see doc/stitch.md.
val stitch_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::StitchOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the stitch options",
                {"tolerance", "relative", "tJunctions", "onlyWithinComponent", "recordParentIds"});
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("relative"))
                o.mRelative = rOptions["relative"].as<bool>();
            if (rOptions.hasOwnProperty("tJunctions"))
                o.mTJunctions = rOptions["tJunctions"].as<bool>();
            if (rOptions.hasOwnProperty("onlyWithinComponent"))
                o.mOnlyWithinComponent = rOptions["onlyWithinComponent"].as<bool>();
            if (rOptions.hasOwnProperty("recordParentIds"))
                o.mRecordParentIds = rOptions["recordParentIds"].as<bool>();
        }
        const meshioplusplus::RepairStepResult r = meshioplusplus::stitch(val_to_mesh(rMeshObj), o);
        return repair_result_to_val(r.mMesh, meshioplusplus::repair_step_report_json(r, 0));
    });
}

// remove_degenerate_faces: see doc/remove_degenerate_faces.md.
val remove_degenerate_faces_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RemoveDegenerateFacesOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the removeDegenerateFaces options",
                                {"needleRatio", "capAngle", "maxIterations", "preserveBoundary",
                                 "preserveFeatures", "featureAngle", "recordParentIds"});
            if (rOptions.hasOwnProperty("needleRatio"))
                o.mNeedleRatio = rOptions["needleRatio"].as<double>();
            if (rOptions.hasOwnProperty("capAngle"))
                o.mCapAngle = rOptions["capAngle"].as<double>();
            if (rOptions.hasOwnProperty("maxIterations"))
                o.mMaxIterations = static_cast<int>(rOptions["maxIterations"].as<double>());
            if (rOptions.hasOwnProperty("preserveBoundary"))
                o.mPreserveBoundary = rOptions["preserveBoundary"].as<bool>();
            if (rOptions.hasOwnProperty("preserveFeatures"))
                o.mPreserveFeatures = rOptions["preserveFeatures"].as<bool>();
            if (rOptions.hasOwnProperty("featureAngle"))
                o.mFeatureAngle = rOptions["featureAngle"].as<double>();
            if (rOptions.hasOwnProperty("recordParentIds"))
                o.mRecordParentIds = rOptions["recordParentIds"].as<bool>();
        }
        const meshioplusplus::RepairStepResult r =
            meshioplusplus::remove_degenerate_faces(val_to_mesh(rMeshObj), o);
        return repair_result_to_val(r.mMesh, meshioplusplus::repair_step_report_json(r, 0));
    });
}

// resolve_self_intersections: see doc/resolve_self_intersections.md.
val resolve_self_intersections_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ResolveSelfIntersectionsOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the resolveSelfIntersections options",
                                {"ring", "maxIterations", "maxHoleEdges", "fillValue",
                                 "regionForNewCells", "recordParentIds"});
            if (rOptions.hasOwnProperty("ring"))
                o.mRing = static_cast<int>(rOptions["ring"].as<double>());
            if (rOptions.hasOwnProperty("maxIterations"))
                o.mMaxIterations = static_cast<int>(rOptions["maxIterations"].as<double>());
            if (rOptions.hasOwnProperty("maxHoleEdges"))
                o.mMaxHoleEdges = static_cast<std::int64_t>(rOptions["maxHoleEdges"].as<double>());
            if (rOptions.hasOwnProperty("fillValue"))
                o.mFillValue = rOptions["fillValue"].as<double>();
            if (rOptions.hasOwnProperty("regionForNewCells"))
                o.mRegionForNewCells = rOptions["regionForNewCells"].as<std::string>();
            if (rOptions.hasOwnProperty("recordParentIds"))
                o.mRecordParentIds = rOptions["recordParentIds"].as<bool>();
        }
        const meshioplusplus::RepairStepResult r =
            meshioplusplus::resolve_self_intersections(val_to_mesh(rMeshObj), o);
        return repair_result_to_val(r.mMesh, meshioplusplus::repair_step_report_json(r, 0));
    });
}

// wrap: see doc/wrap.md.
val wrap_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::WrapOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the wrap options",
                {"cellSize", "offset", "relative", "isovalue", "project", "maxCells", "sharpEdges",
                 "featureAngle", "closeGaps", "transferData", "local", "rings", "maxHoleSize",
                 "keepBoundaries"});
            if (rOptions.hasOwnProperty("cellSize"))
                o.mCellSize = rOptions["cellSize"].as<double>();
            if (rOptions.hasOwnProperty("offset"))
                o.mOffset = rOptions["offset"].as<double>();
            if (rOptions.hasOwnProperty("relative"))
                o.mRelative = rOptions["relative"].as<bool>();
            if (rOptions.hasOwnProperty("isovalue"))
                o.mIsovalue = rOptions["isovalue"].as<double>();
            if (rOptions.hasOwnProperty("project"))
                o.mProject = rOptions["project"].as<bool>();
            if (rOptions.hasOwnProperty("maxCells"))
                o.mMaxCells = static_cast<std::int64_t>(rOptions["maxCells"].as<double>());
            if (rOptions.hasOwnProperty("sharpEdges"))
                o.mSharpEdges = rOptions["sharpEdges"].as<bool>();
            if (rOptions.hasOwnProperty("featureAngle"))
                o.mFeatureAngle = rOptions["featureAngle"].as<double>();
            if (rOptions.hasOwnProperty("closeGaps"))
                o.mCloseGaps = rOptions["closeGaps"].as<double>();
            if (rOptions.hasOwnProperty("transferData"))
                o.mTransferData = rOptions["transferData"].as<bool>();
            if (rOptions.hasOwnProperty("local"))
                o.mLocal = rOptions["local"].as<bool>();
            if (rOptions.hasOwnProperty("rings"))
                o.mRings = static_cast<int>(rOptions["rings"].as<double>());
            if (rOptions.hasOwnProperty("maxHoleSize"))
                o.mMaxHoleSize = rOptions["maxHoleSize"].as<double>();
            if (rOptions.hasOwnProperty("keepBoundaries"))
                o.mKeepBoundaries =
                    emscripten::vecFromJSArray<std::string>(rOptions["keepBoundaries"]);
        }
        const meshioplusplus::WrapResult r = meshioplusplus::wrap(val_to_mesh(rMeshObj), o);
        return repair_result_to_val(r.mMesh, meshioplusplus::repair_step_report_json(r, 0));
    });
}

// repair_ladder: see doc/repair.md.
val repair_ladder_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RepairLadderOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the repairLadder options",
                                {"steps",
                                 "maxRounds",
                                 "weldTolerance",
                                 "relative",
                                 "checkIntersections",
                                 "resolveSelfIntersections",
                                 "removeIslands",
                                 "stitchTolerance",
                                 "maxHoleEdges",
                                 "maxHoleSize",
                                 "fillStyle",
                                 "keepBoundaries",
                                 "needleRatio",
                                 "capAngle",
                                 "featureAngle",
                                 "ring",
                                 "minIslandDiagonal",
                                 "fillValue",
                                 "regionForNewCells",
                                 "recordParentIds",
                                 "fallback",
                                 "fallbackCellSize",
                                 "fallbackSharpEdges"});
            if (rOptions.hasOwnProperty("steps"))
                o.mSteps = emscripten::vecFromJSArray<std::string>(rOptions["steps"]);
            if (rOptions.hasOwnProperty("maxRounds"))
                o.mMaxRounds = static_cast<int>(rOptions["maxRounds"].as<double>());
            if (rOptions.hasOwnProperty("weldTolerance"))
                o.mWeldTolerance = rOptions["weldTolerance"].as<double>();
            if (rOptions.hasOwnProperty("relative"))
                o.mRelative = rOptions["relative"].as<bool>();
            if (rOptions.hasOwnProperty("checkIntersections"))
                o.mCheckIntersections = rOptions["checkIntersections"].as<bool>();
            if (rOptions.hasOwnProperty("resolveSelfIntersections"))
                o.mResolveSelfIntersections = rOptions["resolveSelfIntersections"].as<bool>();
            if (rOptions.hasOwnProperty("removeIslands"))
                o.mRemoveIslands = rOptions["removeIslands"].as<bool>();
            if (rOptions.hasOwnProperty("stitchTolerance"))
                o.mStitch.mTolerance = rOptions["stitchTolerance"].as<double>();
            if (rOptions.hasOwnProperty("maxHoleEdges"))
                o.mFillHoles.mMaxHoleEdges =
                    static_cast<std::int64_t>(rOptions["maxHoleEdges"].as<double>());
            if (rOptions.hasOwnProperty("maxHoleSize"))
                o.mFillHoles.mMaxHoleSize = rOptions["maxHoleSize"].as<double>();
            if (rOptions.hasOwnProperty("fillStyle"))
                o.mFillHoles.mFillStyle = meshioplusplus::repair_fill_style_from_name(
                    rOptions["fillStyle"].as<std::string>());
            if (rOptions.hasOwnProperty("keepBoundaries"))
                o.mFillHoles.mKeepBoundaries =
                    emscripten::vecFromJSArray<std::string>(rOptions["keepBoundaries"]);
            if (rOptions.hasOwnProperty("needleRatio"))
                o.mDegenerate.mNeedleRatio = rOptions["needleRatio"].as<double>();
            if (rOptions.hasOwnProperty("capAngle"))
                o.mDegenerate.mCapAngle = rOptions["capAngle"].as<double>();
            if (rOptions.hasOwnProperty("featureAngle"))
                o.mDegenerate.mFeatureAngle = rOptions["featureAngle"].as<double>();
            if (rOptions.hasOwnProperty("ring"))
                o.mIntersections.mRing = static_cast<int>(rOptions["ring"].as<double>());
            if (rOptions.hasOwnProperty("minIslandDiagonal"))
                o.mIslands.mMinDiagonal = rOptions["minIslandDiagonal"].as<double>();
            if (rOptions.hasOwnProperty("fillValue"))
                o.mFillHoles.mFillValue = rOptions["fillValue"].as<double>();
            if (rOptions.hasOwnProperty("regionForNewCells"))
                o.mFillHoles.mRegionForNewCells = rOptions["regionForNewCells"].as<std::string>();
            if (rOptions.hasOwnProperty("recordParentIds"))
                o.mRecordParentIds = rOptions["recordParentIds"].as<bool>();
            if (rOptions.hasOwnProperty("fallback"))
                o.mFallback = meshioplusplus::repair_fallback_from_name(
                    rOptions["fallback"].as<std::string>());
            if (rOptions.hasOwnProperty("fallbackCellSize"))
                o.mWrap.mCellSize = rOptions["fallbackCellSize"].as<double>();
            if (rOptions.hasOwnProperty("fallbackSharpEdges"))
                o.mWrap.mSharpEdges = rOptions["fallbackSharpEdges"].as<bool>();
        }
        meshioplusplus::RepairLadderResult r =
            meshioplusplus::repair_ladder(val_to_mesh(rMeshObj), o);
        return repair_result_to_val(r.mMesh, meshioplusplus::repair_ladder_report_json(r, 0));
    });
}

// diagnose: every defect of a mesh, as the report object of the JSON every
// binding returns. The mesh is not changed. See doc/diagnose.md.
val diagnose_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DiagnoseOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the diagnose options",
                                {"tolerance", "relative", "checkIntersections", "quality",
                                 "needleRatio", "capAngle", "maxListed"});
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("relative"))
                o.mRelative = rOptions["relative"].as<bool>();
            if (rOptions.hasOwnProperty("checkIntersections"))
                o.mCheckIntersections = rOptions["checkIntersections"].as<bool>();
            if (rOptions.hasOwnProperty("quality"))
                o.mQuality = rOptions["quality"].as<bool>();
            if (rOptions.hasOwnProperty("needleRatio"))
                o.mNeedleRatio = rOptions["needleRatio"].as<double>();
            if (rOptions.hasOwnProperty("capAngle"))
                o.mCapAngle = rOptions["capAngle"].as<double>();
            if (rOptions.hasOwnProperty("maxListed"))
                o.mMaxListed = static_cast<std::int64_t>(rOptions["maxListed"].as<double>());
        }
        const meshioplusplus::DiagnoseReport r = meshioplusplus::diagnose(val_to_mesh(rMeshObj), o);
        return val::global("JSON").call<val>("parse", meshioplusplus::diagnose_report_json(r, 0));
    });
}

/**
 * Remesh a surface by approximated centroidal Voronoi diagram (ACVD)
 * clustering: replace its triangulation with a new, near-uniformly-sized,
 * well-shaped one at `numClusters` vertices. Unlike every other
 * resolution-changing operation the output has NEW points and NEW
 * connectivity with no correspondence to the input -- point/cell data and
 * named regions are dropped, field data is carried. See doc/remesh.md.
 */
val remesh_js(const val& rMeshObj, std::int64_t numClusters, int subdivide, double subsampleRatio,
              int maxSubdivide, int maxIterations, int maxRepairPasses, const std::string& rMetric,
              double gradation, bool preserveBoundary, double maxAnisotropy) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RemeshOptions options;
        options.mNumClusters = numClusters;
        options.mSubdivide = subdivide;
        options.mSubsampleRatio = subsampleRatio;
        options.mMaxSubdivide = maxSubdivide;
        options.mMaxIterations = maxIterations;
        options.mMaxRepairPasses = maxRepairPasses;
        options.mMetric = meshioplusplus::remesh_metric_from_name(rMetric);
        options.mGradation = gradation;
        options.mPreserveBoundary = preserveBoundary;
        options.mMaxAnisotropy = maxAnisotropy;
        meshioplusplus::RemeshResult r = meshioplusplus::remesh(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numClusters", static_cast<double>(r.mNumClusters));
        out.set("numIterations", static_cast<double>(r.mNumIterations));
        out.set("subdivideApplied", static_cast<double>(r.mSubdivideApplied));
        out.set("numIsolatedClusters", static_cast<double>(r.mNumIsolatedClusters));
        out.set("numNonManifoldVertices", static_cast<double>(r.mNumNonManifoldVertices));
        return out;
    });
}

/**
 * Retetrahedralize a volume mesh (or a closed surface) at a caller-chosen
 * resolution by isosurface stuffing -- remesh's volumetric sibling. Same
 * no-correspondence output contract (new points, new connectivity;
 * point/cell data and named regions are dropped, field data is carried).
 * `resolution`/`cellSize`/`bounds` share `voxelize_js`'s own convention:
 * `resolution` is a length-3 array or undefined/null, `cellSize <= 0` means
 * unset, `bounds` is a length-6 array or undefined/null. See
 * doc/remesh_volume.md.
 */
val remesh_volume_js(const val& rMeshObj, const val& rResolution, double cellSize,
                     const val& rBounds, double padding, double paddingRelative, double maxCells,
                     double maxTets, double warpFraction, const std::string& rSign,
                     const std::string& rWatertightCheck, const std::string& rMethod) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RemeshVolumeOptions options;
        if (!rResolution.isUndefined() && !rResolution.isNull() &&
            rResolution["length"].as<unsigned>() == 3)
            options.mResolution = std::array<std::int64_t, 3>{
                {static_cast<std::int64_t>(rResolution[0].as<double>()),
                 static_cast<std::int64_t>(rResolution[1].as<double>()),
                 static_cast<std::int64_t>(rResolution[2].as<double>())}};
        if (cellSize > 0.0)
            options.mCellSize = cellSize;
        if (!rBounds.isUndefined() && !rBounds.isNull() && rBounds["length"].as<unsigned>() == 6) {
            std::array<double, 6> b{};
            for (unsigned i = 0; i < 6; ++i)
                b[i] = rBounds[i].as<double>();
            options.mBounds = b;
        }
        options.mPadding = padding;
        options.mPaddingRelative = paddingRelative;
        options.mMaxCells = static_cast<std::int64_t>(maxCells);
        options.mMaxTets = static_cast<std::int64_t>(maxTets);
        options.mWarpFraction = warpFraction;
        options.mDistance.mSign = meshioplusplus::sdf_sign_from_name(rSign);
        options.mDistance.mWatertightCheck =
            meshioplusplus::sdf_watertight_check_from_name(rWatertightCheck);
        meshioplusplus::RemeshVolumeResult r =
            meshioplusplus::remesh_volume(val_to_mesh(rMeshObj), options,
                                          meshioplusplus::remesh_volume_method_from_name(rMethod));
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numTets", static_cast<double>(r.mNumTets));
        out.set("numVerticesWarped", static_cast<double>(r.mNumVerticesWarped));
        out.set("numTetsRejected", static_cast<double>(r.mNumTetsRejected));
        out.set("numNonManifoldEdges", static_cast<double>(r.mNumNonManifoldEdges));
        out.set("numWarpRefused", static_cast<double>(r.mNumWarpRefused));
        out.set("minDihedral", r.mMinDihedral);
        out.set("maxDihedral", r.mMaxDihedral);
        return out;
    });
}

/**
 * @brief ODT-remesh a tetrahedral mesh: relocate vertices AND flip connectivity
 * (2-3/3-2, predicate-free). The point set is invariant, so point_data/
 * field_data and Point regions carry; cell_data + Cell/Side regions are
 * dropped. See operations/optimize_volume.hpp and doc/optimize_volume.md.
 */
/**
 * @brief Per-vertex mean and Gaussian curvature of a surface -- K by the
 * angle defect, H by the cotangent Laplace-Beltrami operator. The result
 * carries `totalAngleDefect` (2*pi*chi for a closed surface, 4*pi for a
 * sphere) as the Gauss-Bonnet oracle, and the input's `quality` since H's
 * sign is orientation-dependent.
 */
val compute_curvature_js(const val& rMeshObj, bool mean, bool gaussian,
                         const std::string& rDualArea, bool includeBoundary, bool recordArea,
                         bool recordPrincipal, const std::string& rRegion) {
    return with_js_errors([&]() -> val {
        meshioplusplus::CurvatureOptions options;
        options.mMean = mean;
        options.mGaussian = gaussian;
        options.mDualArea = meshioplusplus::curvature_dual_area_from_name(rDualArea);
        options.mIncludeBoundary = includeBoundary;
        options.mRecordArea = recordArea;
        options.mRecordPrincipal = recordPrincipal;
        options.mRegion = rRegion;
        meshioplusplus::CurvatureResult r =
            meshioplusplus::compute_curvature(val_to_mesh(rMeshObj), options);
        val quality = val::object();
        quality.set("boundaryEdges", static_cast<double>(r.mQuality.mBoundaryEdges));
        quality.set("nonManifoldEdges", static_cast<double>(r.mQuality.mNonManifoldEdges));
        quality.set("inconsistentPairs", static_cast<double>(r.mQuality.mInconsistentPairs));
        quality.set("degenerateTriangles", static_cast<double>(r.mQuality.mDegenerateTriangles));
        quality.set("watertight", r.mQuality.mWatertight);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numBoundary", static_cast<double>(r.mNumBoundary));
        out.set("numIsolated", static_cast<double>(r.mNumIsolated));
        out.set("numDegenerate", static_cast<double>(r.mNumDegenerate));
        out.set("totalAngleDefect", r.mTotalAngleDefect);
        out.set("quality", quality);
        return out;
    });
}

/// A SurfaceQuality as a plain JS object (the four counts plus the verdict).
val quality_to_val(const meshioplusplus::SurfaceQuality& rQuality) {
    val quality = val::object();
    quality.set("boundaryEdges", static_cast<double>(rQuality.mBoundaryEdges));
    quality.set("nonManifoldEdges", static_cast<double>(rQuality.mNonManifoldEdges));
    quality.set("inconsistentPairs", static_cast<double>(rQuality.mInconsistentPairs));
    quality.set("degenerateTriangles", static_cast<double>(rQuality.mDegenerateTriangles));
    quality.set("watertight", rQuality.mWatertight);
    return quality;
}

/**
 * @brief Point and cell normals of a surface, optionally splitting vertices at
 * creases. A negative `splitAngle` means "no split"; otherwise it is the
 * largest dihedral angle in degrees still treated as smooth. The copies a split
 * makes are appended after the original points. See operations/normals.hpp.
 */
val compute_normals_js(const val& rMeshObj, bool pointNormals, bool cellNormals,
                       const std::string& rWeight, double splitAngle, bool recordParentIds,
                       const std::string& rRegion) {
    return with_js_errors([&]() -> val {
        meshioplusplus::NormalsOptions options;
        options.mPointNormals = pointNormals;
        options.mCellNormals = cellNormals;
        options.mWeight = meshioplusplus::sdf_weight_from_name(rWeight);
        options.mSplit = splitAngle >= 0.0;
        options.mSplitAngle = options.mSplit ? splitAngle : 30.0;
        options.mRecordParentIds = recordParentIds;
        options.mRegion = rRegion;
        meshioplusplus::NormalsResult r =
            meshioplusplus::compute_normals(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numIsolated", static_cast<double>(r.mNumIsolated));
        out.set("numUndefined", static_cast<double>(r.mNumUndefined));
        out.set("numDegenerate", static_cast<double>(r.mNumDegenerate));
        out.set("numSplitPoints", static_cast<double>(r.mNumSplitPoints));
        out.set("numAddedPoints", static_cast<double>(r.mNumAddedPoints));
        out.set("quality", quality_to_val(r.mQuality));
        return out;
    });
}

/**
 * @brief Quality gate: thresholds (the specification text) and inverted /
 * degenerate count limits over compute_quality's per-cell metrics. See
 * operations/quality_gate.hpp.
 */
val check_quality_js(const val& rMeshObj, const std::string& rRequire, double maxInverted,
                     double maxDegenerate) {
    return with_js_errors([&]() -> val {
        meshioplusplus::QualityGateOptions options;
        options.mThresholds = meshioplusplus::parse_quality_thresholds(rRequire);
        options.mMaxInverted = static_cast<std::int64_t>(maxInverted);
        options.mMaxDegenerate = static_cast<std::int64_t>(maxDegenerate);
        const meshioplusplus::QualityGateResult r =
            meshioplusplus::check_quality(val_to_mesh(rMeshObj), options);
        val checks = val::array();
        for (const meshioplusplus::QualityCheck& c : r.mChecks) {
            val o = val::object();
            o.set("name", c.mName);
            o.set("metric", c.mMetric);
            o.set("min", c.mMin);
            o.set("max", c.mMax);
            o.set("maxFraction", c.mMaxFraction);
            o.set("evaluated", static_cast<double>(c.mEvaluated));
            o.set("violations", static_cast<double>(c.mViolations));
            o.set("fraction", c.mFraction);
            o.set("worst", c.mWorst);
            o.set("worstCell", static_cast<double>(c.mWorstCell));
            o.set("passed", c.mPassed);
            checks.call<void>("push", o);
        }
        val out = val::object();
        out.set("passed", r.mPassed);
        out.set("numCells", static_cast<double>(r.mReport.mNumCells));
        out.set("numInverted", static_cast<double>(r.mReport.mNumInverted));
        out.set("numDegenerate", static_cast<double>(r.mReport.mNumDegenerate));
        out.set("checks", checks);
        out.set("summary", meshioplusplus::quality_gate_summary(r));
        return out;
    });
}

/**
 * @brief Sharp, open, non-manifold and inconsistently wound edges as a line
 * mesh. See operations/feature_edges.hpp.
 */
val feature_edges_js(const val& rMeshObj, double featureAngle, bool feature, bool boundary,
                     bool nonManifold, bool inconsistent, const std::string& rRegion) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FeatureEdgeOptions options;
        options.mFeatureAngleDeg = featureAngle;
        options.mFeature = feature;
        options.mBoundary = boundary;
        options.mNonManifold = nonManifold;
        options.mInconsistent = inconsistent;
        options.mRegion = rRegion;
        meshioplusplus::FeatureEdgeResult r =
            meshioplusplus::feature_edges(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numFeature", static_cast<double>(r.mNumFeature));
        out.set("numBoundary", static_cast<double>(r.mNumBoundary));
        out.set("numNonManifold", static_cast<double>(r.mNumNonManifold));
        out.set("numInconsistent", static_cast<double>(r.mNumInconsistent));
        return out;
    });
}

/**
 * @brief Smooth patches by region growing. See operations/segment.hpp.
 */
val segment_js(const val& rMeshObj, double featureAngle, double normalTolerance,
               double curvatureTolerance, double minPatchCells, const std::string& rRegion,
               const std::string& rPrefix, const std::string& rMethod, double tolerance) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SegmentOptions options;
        if (rMethod == "primitive")
            options.mMethod = meshioplusplus::SegmentMethod::Primitive;
        else if (rMethod != "angle")
            throw std::invalid_argument(
                "meshio++: segment: the method must be 'angle' or 'primitive'");
        options.mTolerance = tolerance;
        options.mFeatureAngleDeg = featureAngle;
        options.mNormalToleranceDeg = normalTolerance;
        options.mCurvatureTolerance = curvatureTolerance;
        options.mMinPatchCells = static_cast<std::int64_t>(minPatchCells);
        options.mRegion = rRegion;
        options.mPrefix = rPrefix;
        meshioplusplus::SegmentResult r = meshioplusplus::segment(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numPatches", static_cast<double>(r.mNumPatches));
        out.set("numMerged", static_cast<double>(r.mNumMerged));
        out.set("numFeatureEdges", static_cast<double>(r.mNumFeatureEdges));
        out.set("numBoundaryEdges", static_cast<double>(r.mNumBoundaryEdges));
        out.set("numNonManifoldEdges", static_cast<double>(r.mNumNonManifoldEdges));
        return out;
    });
}

/**
 * @brief Plane/sphere/cylinder/cone/torus fits per patch. See
 * operations/fit_primitives.hpp. `types` is an array of type names.
 */
val fit_primitives_js(const val& rMeshObj, const std::string& rPatchData, double tolerance,
                      bool relative, double minInlierFraction, const val& rTypes,
                      double maxIterations, const val& rExtra) {
    return with_js_errors([&]() -> val {
        static const char* const kNames[] = {"plane", "sphere", "cylinder", "cone", "torus"};
        meshioplusplus::FitPrimitivesOptions options;
        options.mPatchData = rPatchData;
        options.mTolerance = tolerance;
        options.mRelative = relative;
        options.mMinInlierFraction = minInlierFraction;
        options.mMaxIterations = static_cast<std::int64_t>(maxIterations);
        options.mTypes = 0;
        const unsigned n = rTypes["length"].as<unsigned>();
        for (unsigned i = 0; i < n; ++i) {
            const std::string name = rTypes[i].as<std::string>();
            bool found = false;
            for (int t = 0; t < 5; ++t)
                if (name == kNames[t]) {
                    options.mTypes |= 1u << (t + 1);
                    found = true;
                }
            if (!found)
                throw std::invalid_argument("meshio++: fit_primitives: unknown primitive type '" +
                                            name + "'");
        }
        // Roadmap 7.1: {region, seeds: [[x, y, z], ...], featureAngle,
        // rimAngle, outputRegion, usedPoints, criterion}.
        if (!rExtra.isUndefined() && !rExtra.isNull()) {
            check_settings_keys(rExtra, "the fitPrimitives options",
                                {"region", "seeds", "featureAngle", "rimAngle", "outputRegion",
                                 "usedPoints", "criterion"});
            if (rExtra.hasOwnProperty("criterion"))
                options.mCriterion =
                    meshioplusplus::fit_criterion_from_name(rExtra["criterion"].as<std::string>());
            if (rExtra.hasOwnProperty("region"))
                options.mRegion = rExtra["region"].as<std::string>();
            if (rExtra.hasOwnProperty("seeds")) {
                const val seeds = rExtra["seeds"];
                const unsigned ns = seeds["length"].as<unsigned>();
                for (unsigned k = 0; k < ns; ++k) {
                    const val p = seeds[k];
                    if (p["length"].as<unsigned>() != 3)
                        throw std::invalid_argument(
                            "meshio++: fit_primitives: a seed is [x, y, z]");
                    options.mSeeds.push_back(
                        {p[0].as<double>(), p[1].as<double>(), p[2].as<double>()});
                }
            }
            if (rExtra.hasOwnProperty("featureAngle"))
                options.mFeatureAngleDeg = rExtra["featureAngle"].as<double>();
            if (rExtra.hasOwnProperty("rimAngle"))
                options.mRimAngleDeg = rExtra["rimAngle"].as<double>();
            if (rExtra.hasOwnProperty("outputRegion"))
                options.mOutputRegion = rExtra["outputRegion"].as<std::string>();
            if (rExtra.hasOwnProperty("usedPoints")) {
                const std::string u = rExtra["usedPoints"].as<std::string>();
                using meshioplusplus::FitUsedPoints;
                if (u == "auto")
                    options.mUsedPoints = FitUsedPoints::Auto;
                else if (u == "all")
                    options.mUsedPoints = FitUsedPoints::All;
                else if (u == "3sigma")
                    options.mUsedPoints = FitUsedPoints::Sigma3;
                else if (u == "2sigma")
                    options.mUsedPoints = FitUsedPoints::Sigma2;
                else if (u == "1sigma")
                    options.mUsedPoints = FitUsedPoints::Sigma1;
                else
                    throw std::invalid_argument(
                        "meshio++: fit_primitives: usedPoints must be auto, all, 3sigma, "
                        "2sigma or 1sigma");
            }
        }
        meshioplusplus::FitPrimitivesResult r =
            meshioplusplus::fit_primitives(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numPatches", static_cast<double>(r.mNumPatches));
        out.set("numPlane", static_cast<double>(r.mNumPlane));
        out.set("numSphere", static_cast<double>(r.mNumSphere));
        out.set("numCylinder", static_cast<double>(r.mNumCylinder));
        out.set("numCone", static_cast<double>(r.mNumCone));
        out.set("numTorus", static_cast<double>(r.mNumTorus));
        out.set("numUnfitted", static_cast<double>(r.mNumUnfitted));
        out.set("numFeatureCells", static_cast<double>(r.mNumFeatureCells));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// The `1 << FitPrimitiveType` mask of a JS array of primitive names.
std::uint32_t js_fit_types(const val& rTypes, const char* pOp) {
    static const char* const kNames[] = {"plane", "sphere", "cylinder", "cone", "torus"};
    std::uint32_t mask = 0;
    const unsigned n = rTypes["length"].as<unsigned>();
    for (unsigned i = 0; i < n; ++i) {
        const std::string name = rTypes[i].as<std::string>();
        bool found = false;
        for (int t = 0; t < 5; ++t)
            if (name == kNames[t]) {
                mask |= 1u << (t + 1);
                found = true;
            }
        if (!found)
            throw std::invalid_argument(std::string("meshio++: ") + pOp +
                                        ": unknown primitive type '" + name + "'");
    }
    return mask;
}

/// A `ransacSeed`: a JS number holds an integer exactly only up to 2^53.
std::uint64_t js_ransac_seed(const val& rSeed, const char* pOp) {
    const double v = rSeed.as<double>();
    if (!(v >= 0.0 && v <= 9007199254740992.0) || v != std::floor(v))
        throw std::invalid_argument(std::string("meshio++: ") + pOp +
                                    ": ransacSeed must be an integer in [0, 2^53]");
    return static_cast<std::uint64_t>(v);
}

/// Why refinement stopped, as the reports name it.
const char* js_refine_stop_name(meshioplusplus::RefineStop Stop) {
    switch (Stop) {
        case meshioplusplus::RefineStop::Unchanged:
            return "unchanged";
        case meshioplusplus::RefineStop::SmallGain:
            return "small_gain";
        case meshioplusplus::RefineStop::IterationCap:
            return "iteration_cap";
        case meshioplusplus::RefineStop::EnergyRose:
            return "energy_rose";
    }
    return "unchanged";
}

/**
 * @brief Refine the `segment:patch` labels of a surface by variational shape
 * approximation: `refine_patches`. See operations/refine_patches.hpp. Needs
 * no OpenCASCADE, so both artifacts carry it.
 *
 * @param rOptions `{tolerance, relative, normalWeight, epsilon, featureAngle,
 *   maxIterations, minPatchCells, ransacSeed, types, allowSplit, allowMerge,
 *   prefix}`, every key optional; `ransacSeed` an integer in [0, 2^53].
 * @return `mesh` and every `RefinePatchesResult` counter in camelCase, `stop`
 *   one of `'unchanged'`, `'small_gain'`, `'iteration_cap'`, `'energy_rose'`.
 */
val refine_patches_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RefinePatchesOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the refinePatches options",
                                {"tolerance", "relative", "normalWeight", "epsilon", "featureAngle",
                                 "maxIterations", "minPatchCells", "ransacSeed", "types",
                                 "allowSplit", "allowMerge", "prefix"});
            const auto has = [&](const char* pKey) {
                return rOptions.hasOwnProperty(pKey) && !rOptions[pKey].isUndefined();
            };
            if (has("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
            if (has("relative"))
                options.mRelative = rOptions["relative"].as<bool>();
            if (has("normalWeight"))
                options.mNormalWeight = rOptions["normalWeight"].as<double>();
            if (has("epsilon"))
                options.mEpsilon = rOptions["epsilon"].as<double>();
            if (has("featureAngle"))
                options.mFeatureAngleDeg = rOptions["featureAngle"].as<double>();
            if (has("maxIterations"))
                options.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxIterations"].as<double>());
            if (has("minPatchCells"))
                options.mMinPatchCells =
                    static_cast<std::int64_t>(rOptions["minPatchCells"].as<double>());
            if (has("ransacSeed"))
                options.mRansacSeed = js_ransac_seed(rOptions["ransacSeed"], "refine_patches");
            if (has("types"))
                options.mTypes = js_fit_types(rOptions["types"], "refine_patches");
            if (has("allowSplit"))
                options.mAllowSplit = rOptions["allowSplit"].as<bool>();
            if (has("allowMerge"))
                options.mAllowMerge = rOptions["allowMerge"].as<bool>();
            if (has("prefix"))
                options.mPrefix = rOptions["prefix"].as<std::string>();
        }
        const meshioplusplus::RefinePatchesResult r =
            meshioplusplus::refine_patches(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        const std::pair<const char*, std::int64_t> counters[] = {
            {"numPatches", r.mNumPatches},   {"numIterations", r.mNumIterations},
            {"numSplits", r.mNumSplits},     {"numMerges", r.mNumMerges},
            {"numAbsorbed", r.mNumAbsorbed}, {"numPrimitive", r.mNumPrimitive},
            {"numFreeform", r.mNumFreeform}, {"numFacets", r.mNumFacets},
        };
        for (const auto& [name, value] : counters)
            out.set(name, static_cast<double>(value));
        out.set("tolerance", r.mTolerance);
        out.set("explainedAreaFraction", r.mExplainedAreaFraction);
        out.set("initialExplainedAreaFraction", r.mInitialExplainedAreaFraction);
        out.set("hausdorffMax", r.mHausdorffMax);
        out.set("hausdorffRms", r.mHausdorffRms);
        out.set("initialEnergy", r.mInitialEnergy);
        out.set("energy", r.mEnergy);
        out.set("stop", std::string(js_refine_stop_name(r.mStop)));
        return out;
    });
}

/**
 * @brief A CAD solid from the fitted patches of a closed skin: `fit_cad`. See
 * operations/fit_cad.hpp and doc/fit_cad.md. The full artifact links
 * OpenCASCADE; the lean one runs the kernel-free native backend (v17.9.0),
 * and `backend: 'occt'` throws there by name.
 *
 * @param rOptions `{stepPath, tolerance, exactEdges, types, meshDeflection,
 *   maxDemotionRounds, freeform, freeformDegree, freeformMaxControl,
 *   freeformSplit, fillets, threads, mergeFaces, backend, refineSegmentation,
 *   maxRefineIterations, refineEpsilon, normalWeight, allowMerge, allowSplit,
 *   ransacSeed, refineTolerance, relativeTolerance, freeformGeneral,
 *   freeformTolerance, freeformSmoothing, maxFreeformPoles,
 *   maxFreeformIterations, maxFreeformSplits, sewTolerance, extendSurfaces,
 *   snapJunctions, faceDeviation, the freeform-mode keys,
 *   constrainPrimitives, validationReport, validationAcceptance,
 *   freeformFitSchedule ('legacy' | 'continuation'), freeformObjective
 *   ('default' | 'pdm' | 'tdm' | 'sdm'), kinematicSurfaces and
 *   freeformG1Solve ('sweeps' | 'coupled')}`, every key optional;
 *   `types` is an array of `'plane'`, `'sphere'`, `'cylinder'`, `'cone'`,
 *   `'torus'`, `backend` one of `'auto'`, `'occt'`, `'native'`; the
 *   `refine*` keys, `normalWeight`, `allow*` and `ransacSeed` set
 *   `FitCadOptions::mRefine`, used when `refineSegmentation` is true; the
 *   rest set the `FitCadOptions` members of the same name (v17.11.0).
 * @return every `FitCadResult` counter in camelCase, `mesh` (the solid
 *   re-meshed, with the `fit_cad:*` cell data, and with `faceDeviation` the
 *   `fit_cad:face_hausdorff` and `fit_cad:face_rms` field data) and `info`
 *   (its B-rep, in CAD JSON's shape, for `writeMesh(path, mesh, 'cad_json',
 *   {info})`).
 */
val fit_cad_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FitCadOptions options;
        std::string step_path;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the fitCad options",
                                {"stepPath",
                                 "tolerance",
                                 "exactEdges",
                                 "types",
                                 "meshDeflection",
                                 "maxDemotionRounds",
                                 "freeform",
                                 "freeformDegree",
                                 "freeformMaxControl",
                                 "freeformSplit",
                                 "fillets",
                                 "threads",
                                 "mergeFaces",
                                 "backend",
                                 "refineSegmentation",
                                 "maxRefineIterations",
                                 "refineEpsilon",
                                 "normalWeight",
                                 "allowMerge",
                                 "allowSplit",
                                 "ransacSeed",
                                 "refineTolerance",
                                 "relativeTolerance",
                                 "freeformGeneral",
                                 "freeformTolerance",
                                 "freeformSmoothing",
                                 "maxFreeformPoles",
                                 "maxFreeformIterations",
                                 "maxFreeformSplits",
                                 "sewTolerance",
                                 "extendSurfaces",
                                 "snapJunctions",
                                 "faceDeviation",
                                 "freeformMode",
                                 "freeformParameterization",
                                 "extraordinaryVertex",
                                 "localRefine",
                                 "freeformG1ToleranceDeg",
                                 "freeformMaxControlPoints",
                                 "layoutTargetPatchSize",
                                 "layoutMaxValenceDeviation",
                                 "resegmentRounds",
                                 "layoutSnapToFeatures",
                                 "validateBySurfaceSampling",
                                 "constrainPrimitives",
                                 "validationReport",
                                 "validationAcceptance",
                                 "freeformFitSchedule",
                                 "freeformObjective",
                                 "kinematicSurfaces",
                                 "freeformG1Solve"});
            const auto has = [&](const char* pKey) {
                return rOptions.hasOwnProperty(pKey) && !rOptions[pKey].isUndefined();
            };
            if (has("stepPath"))
                step_path = rOptions["stepPath"].as<std::string>();
            if (has("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
            if (has("exactEdges"))
                options.mExactEdges = rOptions["exactEdges"].as<bool>();
            if (has("meshDeflection"))
                options.mMeshDeflection = rOptions["meshDeflection"].as<double>();
            if (has("maxDemotionRounds"))
                options.mMaxDemotionRounds =
                    static_cast<std::int64_t>(rOptions["maxDemotionRounds"].as<double>());
            if (has("freeform"))
                options.mFreeform = rOptions["freeform"].as<bool>();
            if (has("freeformDegree"))
                options.mFreeformDegree =
                    static_cast<std::int32_t>(rOptions["freeformDegree"].as<double>());
            if (has("freeformMaxControl"))
                options.mFreeformMaxControl =
                    static_cast<std::int64_t>(rOptions["freeformMaxControl"].as<double>());
            if (has("freeformSplit"))
                options.mFreeformSplit = rOptions["freeformSplit"].as<bool>();
            if (has("fillets"))
                options.mFillets = rOptions["fillets"].as<bool>();
            if (has("threads"))
                options.mThreads = rOptions["threads"].as<bool>();
            if (has("mergeFaces"))
                options.mMergeFaces = rOptions["mergeFaces"].as<bool>();
            if (has("backend")) {
                const std::string backend = rOptions["backend"].as<std::string>();
                if (backend == "auto")
                    options.mBackend = meshioplusplus::FitCadBackend::Auto;
                else if (backend == "occt")
                    options.mBackend = meshioplusplus::FitCadBackend::Occt;
                else if (backend == "native")
                    options.mBackend = meshioplusplus::FitCadBackend::Native;
                else
                    throw std::invalid_argument(
                        "meshio++: fit_cad: backend must be 'auto', 'occt' or 'native'");
            }
            if (has("types"))
                options.mTypes = js_fit_types(rOptions["types"], "fit_cad");
            if (has("refineSegmentation"))
                options.mRefineSegmentation = rOptions["refineSegmentation"].as<bool>();
            if (has("maxRefineIterations"))
                options.mRefine.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxRefineIterations"].as<double>());
            if (has("refineEpsilon"))
                options.mRefine.mEpsilon = rOptions["refineEpsilon"].as<double>();
            if (has("normalWeight"))
                options.mRefine.mNormalWeight = rOptions["normalWeight"].as<double>();
            if (has("allowMerge"))
                options.mRefine.mAllowMerge = rOptions["allowMerge"].as<bool>();
            if (has("allowSplit"))
                options.mRefine.mAllowSplit = rOptions["allowSplit"].as<bool>();
            if (has("ransacSeed"))
                options.mRefine.mRansacSeed = js_ransac_seed(rOptions["ransacSeed"], "fit_cad");
            if (has("refineTolerance"))
                options.mRefine.mTolerance = rOptions["refineTolerance"].as<double>();
            if (has("relativeTolerance"))
                options.mRefine.mRelative = rOptions["relativeTolerance"].as<bool>();
            if (has("freeformGeneral"))
                options.mFreeformGeneral = rOptions["freeformGeneral"].as<bool>();
            if (has("freeformTolerance"))
                options.mFreeformTolerance = rOptions["freeformTolerance"].as<double>();
            if (has("freeformSmoothing"))
                options.mFreeformSmoothing = rOptions["freeformSmoothing"].as<double>();
            if (has("maxFreeformPoles"))
                options.mMaxFreeformPoles =
                    static_cast<std::int64_t>(rOptions["maxFreeformPoles"].as<double>());
            if (has("maxFreeformIterations"))
                options.mMaxFreeformIterations =
                    static_cast<std::int64_t>(rOptions["maxFreeformIterations"].as<double>());
            if (has("maxFreeformSplits"))
                options.mMaxFreeformSplits =
                    static_cast<std::int64_t>(rOptions["maxFreeformSplits"].as<double>());
            if (has("sewTolerance"))
                options.mSewTolerance = rOptions["sewTolerance"].as<double>();
            if (has("extendSurfaces"))
                options.mExtendSurfaces = rOptions["extendSurfaces"].as<bool>();
            if (has("snapJunctions"))
                options.mSnapJunctions = rOptions["snapJunctions"].as<bool>();
            if (has("faceDeviation"))
                options.mFaceDeviation = rOptions["faceDeviation"].as<bool>();
            // The freeform modes (v17.12.0): keywords by position.
            const auto keyword = [&](const char* pKey, std::initializer_list<const char*> Words) {
                const std::string v = rOptions[pKey].as<std::string>();
                std::int32_t i = 0;
                std::string list;
                for (const char* w : Words) {
                    if (v == w)
                        return i;
                    list += (i ? ", '" : "'") + std::string(w) + "'";
                    ++i;
                }
                throw std::invalid_argument(std::string("meshio++: fit_cad: ") + pKey +
                                            " must be one of " + list);
            };
            if (has("freeformMode"))
                options.mFreeformMode = static_cast<meshioplusplus::FitCadFreeformMode>(
                    keyword("freeformMode", {"legacy", "adaptive", "network", "auto"}));
            if (has("freeformParameterization"))
                options.mFreeformParameterization =
                    static_cast<meshioplusplus::FitCadParameterization>(keyword(
                        "freeformParameterization", {"auto", "projection", "lscm", "harmonic"}));
            if (has("extraordinaryVertex"))
                options.mExtraordinaryVertex =
                    static_cast<meshioplusplus::FitCadExtraordinaryVertex>(
                        keyword("extraordinaryVertex", {"g0", "g1", "g1x", "g1xx"}));
            if (has("localRefine"))
                options.mLocalRefine = static_cast<meshioplusplus::FitCadLocalRefine>(
                    keyword("localRefine", {"knots", "thb"}));
            if (has("freeformFitSchedule"))
                options.mFreeformFitSchedule =
                    static_cast<meshioplusplus::FitCadFreeformFitSchedule>(
                        keyword("freeformFitSchedule", {"legacy", "continuation"}));
            if (has("freeformObjective"))
                options.mFreeformObjective = static_cast<meshioplusplus::FitCadFreeformObjective>(
                    keyword("freeformObjective", {"default", "pdm", "tdm", "sdm"}));
            if (has("freeformG1Solve"))
                options.mFreeformG1Solve = static_cast<meshioplusplus::FitCadNetworkG1Solve>(
                    keyword("freeformG1Solve", {"sweeps", "coupled"}));
            if (has("freeformG1ToleranceDeg"))
                options.mFreeformG1ToleranceDeg = rOptions["freeformG1ToleranceDeg"].as<double>();
            if (has("freeformMaxControlPoints"))
                options.mFreeformMaxControlPoints =
                    static_cast<std::int64_t>(rOptions["freeformMaxControlPoints"].as<double>());
            if (has("layoutTargetPatchSize"))
                options.mLayoutTargetPatchSize = rOptions["layoutTargetPatchSize"].as<double>();
            if (has("layoutMaxValenceDeviation"))
                options.mLayoutMaxValenceDeviation =
                    static_cast<std::int64_t>(rOptions["layoutMaxValenceDeviation"].as<double>());
            if (has("resegmentRounds"))
                options.mResegmentRounds =
                    static_cast<std::int64_t>(rOptions["resegmentRounds"].as<double>());
            if (has("layoutSnapToFeatures"))
                options.mLayoutSnapToFeatures = rOptions["layoutSnapToFeatures"].as<bool>();
            if (has("validateBySurfaceSampling"))
                options.mValidateBySurfaceSampling =
                    rOptions["validateBySurfaceSampling"].as<bool>();
            if (has("constrainPrimitives"))
                options.mConstrainPrimitives = rOptions["constrainPrimitives"].as<bool>();
            if (has("validationReport"))
                options.mValidationReport = rOptions["validationReport"].as<bool>();
            if (has("validationAcceptance"))
                options.mValidationAcceptance = rOptions["validationAcceptance"].as<bool>();
            if (has("kinematicSurfaces"))
                options.mKinematicSurfaces = rOptions["kinematicSurfaces"].as<bool>();
        }
        if (options.mBackend == meshioplusplus::FitCadBackend::Occt &&
            !meshioplusplus::fit_cad_has_occt())
            throw meshioplusplus::Unsupported(
                "meshio++: fitCad's OpenCASCADE backend needs the full artifact: "
                "loadMeshioPlusPlus({}, {full: true})");
        const meshioplusplus::FitCadResult r =
            meshioplusplus::fit_cad(val_to_mesh(rMeshObj), step_path, options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("valid", r.mValid);
        out.set("tolerance", r.mTolerance);
        out.set("volume", r.mVolume);
        out.set("skinVolume", r.mSkinVolume);
        out.set("volumeRatio", r.mVolumeRatio);
        out.set("maxDeviation", r.mMaxDeviation);
        const std::pair<const char*, std::int64_t> counters[] = {
            {"numFaces", r.mCounts.mNumFaces},
            {"numPlane", r.mCounts.mNumPlane},
            {"numSphere", r.mCounts.mNumSphere},
            {"numCylinder", r.mCounts.mNumCylinder},
            {"numCone", r.mCounts.mNumCone},
            {"numTorus", r.mCounts.mNumTorus},
            {"numFacetedFaces", r.mCounts.mNumFacetedFaces},
            {"numPatches", r.mCounts.mNumPatches},
            {"numDemoted", r.mCounts.mNumDemoted},
            {"numExactEdges", r.mNumExactEdges},
            {"numApproxEdges", r.mNumApproxEdges},
            {"numSolids", r.mNumSolids},
            {"numBspline", r.mNumBspline},
            {"numSplitPatches", r.mNumSplitPatches},
            {"numFillet", r.mNumFillet},
            {"numHelical", r.mNumHelical},
            {"numVariableFillet", r.mNumVariableFillet},
            {"numBlend", r.mNumBlend},
            {"numRoundedThread", r.mNumRoundedThread},
            {"numVertexBlend", r.mNumVertexBlend},
            {"numChamfer", r.mNumChamfer},
            {"numConicBlend", r.mNumConicBlend},
            {"numTaperedThread", r.mNumTaperedThread},
            {"numVariablePitchThread", r.mNumVariablePitchThread},
            {"refineIterations", r.mRefineIterations},
            {"numRefineSplits", r.mNumRefineSplits},
            {"numRefineMerges", r.mNumRefineMerges},
            {"numFreeformGeneral", r.mNumFreeformGeneral},
            {"numFreeformRefinements", r.mNumFreeformRefinements},
            {"numExtendedEdges", r.mNumExtendedEdges},
            {"numSnappedJunctions", r.mNumSnappedJunctions},
            {"numFreeformAdaptive", r.mNumFreeformAdaptive},
            {"numNetworkPatches", r.mNumNetworkPatches},
            {"numNetworkEdges", r.mNumNetworkEdges},
            {"numExtraordinaryVertices", r.mNumExtraordinaryVertices},
            {"numResegmented", r.mNumResegmented},
            {"numEscalations", r.mNumEscalations},
            {"numConstrainedPrimitives", r.mNumConstrainedPrimitives},
            {"numConstraintGroups", r.mNumConstraintGroups},
            {"totalFreeformControlPoints", r.mTotalFreeformControlPoints},
            {"numExtrusion", r.mNumExtrusion},
            {"numRevolution", r.mNumRevolution},
            {"numKinematicHelical", r.mNumKinematicHelical},
            {"numCoupledRegions", r.mNumCoupledRegions},
        };
        for (const auto& [name, value] : counters)
            out.set(name, static_cast<double>(value));
        // The refinement's report: false and zeros when it did not run.
        out.set("refined", r.mRefined);
        out.set("refinementKept", r.mRefinementKept);
        out.set("initialExplainedAreaFraction", r.mInitialExplainedAreaFraction);
        out.set("explainedAreaFraction", r.mExplainedAreaFraction);
        // The Phase 3 report (v17.11.0): zeros when an option is off, and the
        // Hausdorff distances NaN unless `faceDeviation` measured them.
        out.set("avgFreeformPoles", r.mAvgFreeformPoles);
        out.set("hausdorffMax", r.mHausdorffMax);
        out.set("hausdorffRms", r.mHausdorffRms);
        out.set("closed", r.mClosed);
        // The freeform-mode report (v17.12.0); `faces` outside the legacy mode.
        static const char* const kModes[] = {"legacy", "adaptive", "network", "auto"};
        static const char* const kParams[] = {"none", "plane",     "cylinder",
                                              "lscm", "meanValue", "square"};
        static const char* const kReasons[] = {"none",
                                               "paramNotInjective",
                                               "hausdorffExceeded",
                                               "trimFailed",
                                               "sewFailed",
                                               "brepCheckFailed",
                                               "tooSmall",
                                               "nonDisc",
                                               "kernelMeshCoarse",
                                               "budgetExceeded",
                                               "other"};
        out.set("brepChecked", r.mBrepChecked);
        out.set("freeformMode", std::string(kModes[static_cast<int>(r.mFreeformMode) & 3]));
        out.set("facetAreaFraction", r.mFacetAreaFraction);
        out.set("maxG1AngleDeg", r.mMaxG1AngleDeg);
        out.set("maxG1AngleAwayDeg", r.mMaxG1AngleAwayDeg);
        out.set("maxG1AngleAtEvDeg", r.mMaxG1AngleAtEvDeg);
        out.set("maxFreeformDistance", r.mMaxFreeformDistance);
        out.set("rmsFreeformDistance", r.mRmsFreeformDistance);
        // The validation report (unreleased): NaN and false unless
        // `validationReport` measured it.
        out.set("validationReported", r.mValidationReported);
        out.set("cadToMeshMax", r.mCadToMeshMax);
        out.set("cadToMeshP95", r.mCadToMeshP95);
        out.set("cadToMeshP99", r.mCadToMeshP99);
        out.set("meshToCadMax", r.mMeshToCadMax);
        out.set("meshToCadP95", r.mMeshToCadP95);
        out.set("meshToCadP99", r.mMeshToCadP99);
        out.set("normalDeviationMaxDeg", r.mNormalDeviationMaxDeg);
        out.set("normalDeviationP95Deg", r.mNormalDeviationP95Deg);
        out.set("stepRoundTripChecked", r.mStepRoundTripChecked);
        out.set("stepRoundTripValid", r.mStepRoundTripValid);
        out.set("stepRoundTripVolumeRatio", r.mStepRoundTripVolumeRatio);
        if (r.mFreeformMode != meshioplusplus::FitCadFreeformMode::Legacy) {
            val faces = val::array();
            for (std::size_t i = 0; i < r.mFaces.size(); ++i) {
                const meshioplusplus::FitCadFaceRecord& f = r.mFaces[i];
                val o = val::object();
                o.set("patch", static_cast<double>(f.mPatch));
                o.set("face", static_cast<double>(f.mFace));
                o.set("kind", static_cast<double>(f.mKind));
                o.set("paramMethod", std::string(kParams[static_cast<int>(f.mParamMethod)]));
                o.set("numCtrl", static_cast<double>(f.mNumControl));
                o.set("iterations", static_cast<double>(f.mIterations));
                o.set("refinements", static_cast<double>(f.mRefinements));
                o.set("maxDist", f.mMaxDist);
                o.set("rmsDist", f.mRmsDist);
                o.set("reverseMaxDist", f.mReverseMaxDist);
                o.set("maxG1AngleDeg", f.mMaxG1AngleDeg);
                o.set("escalationSteps", static_cast<double>(f.mEscalationSteps));
                o.set("demotionReason", std::string(kReasons[static_cast<int>(f.mDemotionReason)]));
                faces.set(static_cast<unsigned>(i), o);
            }
            out.set("faces", faces);
        }
        out.set("info", brep_info_to_val(r.mBrep));
        out.set(
            "backend",
            std::string(r.mBackend == meshioplusplus::FitCadBackend::Native ? "native" : "occt"));
        return out;
    });
}

// ---------------------------------------------------------------------
// The isogeometric layer (v16.43.0): `igaRefine`, `igaSample` and
// `igaEvaluate` act on the side-channel object `readMeshSelective(path,
// {info: true}).info` of an MFEM NURBS mesh (`format: 'mfem'`) or a B-rep
// (`format: 'cad_json'`). See operations/iga.hpp and doc/iga.md.
// ---------------------------------------------------------------------

std::int32_t iga_js_int(const val& rOptions, const char* pKey, std::int32_t Default) {
    if (rOptions.isUndefined() || rOptions.isNull() || !rOptions.hasOwnProperty(pKey))
        return Default;
    const double v = rOptions[pKey].as<double>();
    if (!std::isfinite(v) || v != std::floor(v) || std::fabs(v) > 1e9)
        throw std::invalid_argument(std::string("meshio++: iga: '") + pKey +
                                    "' must be an integer");
    return static_cast<std::int32_t>(v);
}

bool iga_js_bool(const val& rOptions, const char* pKey, bool Default) {
    if (rOptions.isUndefined() || rOptions.isNull() || !rOptions.hasOwnProperty(pKey))
        return Default;
    return rOptions[pKey].as<bool>();
}

// `{subdivisions, elevate}`: a number or an array of up to three numbers each.
std::array<std::int32_t, 3> iga_js_triple(const val& rOptions, const char* pKey,
                                          std::int32_t Default) {
    std::array<std::int32_t, 3> out{Default, Default, Default};
    if (rOptions.isUndefined() || rOptions.isNull() || !rOptions.hasOwnProperty(pKey))
        return out;
    const val v = rOptions[pKey];
    if (v.typeOf().as<std::string>() == "number") {
        out.fill(iga_js_int(rOptions, pKey, Default));
        return out;
    }
    const auto n = js_size(v["length"]);
    if (n < 1 || n > 3)
        throw std::invalid_argument(std::string("meshio++: iga: '") + pKey +
                                    "' must be a number or one to three numbers");
    for (std::size_t d = 0; d < 3; ++d)
        out[d] =
            static_cast<std::int32_t>(v[static_cast<unsigned>(std::min(d, n - 1))].as<double>());
    return out;
}

meshioplusplus::IgaSampleOptions iga_js_sample_options(const val& rOptions) {
    meshioplusplus::IgaSampleOptions so;
    so.mSubdivisions = iga_js_int(rOptions, "sampleSubdivisions", 0);
    so.mTrimSamples = iga_js_int(rOptions, "trimSamples", 16);
    so.mEdges = iga_js_bool(rOptions, "edges", true);
    so.mTrim = iga_js_bool(rOptions, "trim", true);
    return so;
}

std::string iga_js_format(const val& rInfo) {
    if (rInfo.isUndefined() || rInfo.isNull() || !rInfo.hasOwnProperty("format"))
        throw std::invalid_argument("meshio++: iga: the info object has no 'format'");
    const std::string f = rInfo["format"].as<std::string>();
    if (f != "mfem" && f != "cad_json")
        throw std::invalid_argument("meshio++: iga: a '" + f +
                                    "' side channel is not a NURBS model (mfem or cad_json)");
    return f;
}

val iga_refine_js(const val& rInfo, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const std::string fmt = iga_js_format(rInfo);
        meshioplusplus::IgaRefineOptions ro;
        ro.mSubdivisions = iga_js_triple(rOptions, "subdivisions", 1);
        ro.mElevate = iga_js_triple(rOptions, "elevate", 0);
        const meshioplusplus::IgaSampleOptions so = iga_js_sample_options(rOptions);
        val out = val::object();
        if (fmt == "mfem") {
            const meshioplusplus::NurbsInfo refined =
                meshioplusplus::iga_refine(val_to_nurbs_info(rInfo), ro);
            meshioplusplus::NurbsInfo mapped;
            out.set("mesh", mesh_to_val(meshioplusplus::iga_sample(refined, so, &mapped)));
            out.set("info", nurbs_info_to_val(mapped));
        } else {
            const meshioplusplus::BrepInfo refined =
                meshioplusplus::iga_refine(val_to_brep_info(rInfo), ro);
            out.set("mesh", mesh_to_val(meshioplusplus::iga_sample(refined, so)));
            out.set("info", brep_info_to_val(refined));
        }
        return out;
    });
}

val iga_sample_js(const val& rInfo, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const std::string fmt = iga_js_format(rInfo);
        const meshioplusplus::IgaSampleOptions so = iga_js_sample_options(rOptions);
        val out = val::object();
        if (fmt == "mfem") {
            meshioplusplus::NurbsInfo mapped;
            out.set("mesh",
                    mesh_to_val(meshioplusplus::iga_sample(val_to_nurbs_info(rInfo), so, &mapped)));
            out.set("info", nurbs_info_to_val(mapped));
        } else {
            const meshioplusplus::BrepInfo brep = val_to_brep_info(rInfo);
            out.set("mesh", mesh_to_val(meshioplusplus::iga_sample(brep, so)));
            out.set("info", brep_info_to_val(brep));
        }
        return out;
    });
}

// `igaClosestPoint(info, patch, points)`: the closest point of one patch (0-based)
// of an MFEM NURBS model to each query point (`points` flat, `spaceDim` numbers each).
val iga_closest_point_js(const val& rInfo, double patch, const val& rPoints) {
    return with_js_errors([&]() -> val {
        if (iga_js_format(rInfo) != "mfem")
            throw std::invalid_argument(
                "meshio++: iga: the closest point takes a NURBS model, not a B-rep");
        if (!std::isfinite(patch) || patch != std::floor(patch) || patch < 0)
            throw std::invalid_argument("meshio++: iga: patch must be a non-negative integer");
        const auto index = static_cast<std::size_t>(patch);
        const meshioplusplus::NurbsInfo nurbs = val_to_nurbs_info(rInfo);
        if (index >= nurbs.mPatches.size())
            throw std::invalid_argument("meshio++: iga: patch out of range");
        const std::size_t sdim = nurbs.mPatches[index].mControlPoints.Shape()[1];
        const NDArray points = nurbs_js_doubles(rPoints, sdim, "points");
        const meshioplusplus::IgaClosestPoint r =
            meshioplusplus::iga_closest_point(nurbs, index, points);
        val out = val::object();
        out.set("paramDim", static_cast<double>(cols_of(r.mParams)));
        out.set("spaceDim", static_cast<double>(sdim));
        out.set("params", ndarray_to_typed_array(r.mParams));
        out.set("points", ndarray_to_typed_array(r.mPoints));
        out.set("distances", ndarray_to_typed_array(r.mDistances));
        return out;
    });
}

// `igaRemoveKnots(info, options)`: knot removal on one patch (0-based) of an
// MFEM NURBS model; `options` is `{direction, knots, tolerance, patch,
// sampleSubdivisions}`. Returns `{mesh, info, report}`.
val iga_remove_knots_js(const val& rInfo, const val& rOptions) {
    return with_js_errors([&]() -> val {
        if (iga_js_format(rInfo) != "mfem")
            throw std::invalid_argument(
                "meshio++: iga: knot removal takes a NURBS model, not a B-rep");
        const std::int32_t direction = iga_js_int(rOptions, "direction", 0);
        const std::int32_t patch = iga_js_int(rOptions, "patch", 0);
        if (patch < 0)
            throw std::invalid_argument("meshio++: iga: the patch index is negative");
        double tolerance = 0.0;
        if (!rOptions.isUndefined() && !rOptions.isNull() && rOptions.hasOwnProperty("tolerance"))
            tolerance = rOptions["tolerance"].as<double>();
        std::vector<double> knots;
        if (!rOptions.isUndefined() && !rOptions.isNull() && rOptions.hasOwnProperty("knots")) {
            const val k = rOptions["knots"];
            const auto n = js_size(k["length"]);
            for (std::size_t i = 0; i < n; ++i)
                knots.push_back(k[static_cast<unsigned>(i)].as<double>());
        }
        const meshioplusplus::IgaSampleOptions so = iga_js_sample_options(rOptions);
        meshioplusplus::IgaRemoveKnotsReport report;
        const meshioplusplus::NurbsInfo reduced = meshioplusplus::iga_remove_knots(
            val_to_nurbs_info(rInfo), static_cast<std::size_t>(patch), direction, knots, tolerance,
            &report);
        meshioplusplus::NurbsInfo mapped;
        val out = val::object();
        out.set("mesh", mesh_to_val(meshioplusplus::iga_sample(reduced, so, &mapped)));
        out.set("info", nurbs_info_to_val(mapped));
        val rep = val::object();
        val rk = val::array(), rq = val::array(), rr = val::array();
        for (std::size_t i = 0; i < report.mKnots.size(); ++i) {
            rk.call<void>("push", report.mKnots[i]);
            rq.call<void>("push", static_cast<int>(report.mRequested[i]));
            rr.call<void>("push", static_cast<int>(report.mRemoved[i]));
        }
        rep.set("knots", rk);
        rep.set("requested", rq);
        rep.set("removed", rr);
        rep.set("numRemoved", static_cast<int>(report.mNumRemoved));
        out.set("report", rep);
        return out;
    });
}

// `igaBezierExtract(info, patch)`: one patch (0-based) of an MFEM NURBS model as
// VTK Bezier cells (operations/iga.hpp `iga_bezier_extract`).
val iga_bezier_extract_js(const val& rInfo, int Patch) {
    return with_js_errors([&]() -> val {
        if (iga_js_format(rInfo) != "mfem")
            throw std::invalid_argument(
                "meshio++: iga: Bezier extraction takes a NURBS model, not a B-rep");
        if (Patch < 0)
            throw std::invalid_argument("meshio++: iga: the patch index is negative");
        return mesh_to_val(meshioplusplus::iga_bezier_extract(val_to_nurbs_info(rInfo),
                                                              static_cast<std::size_t>(Patch)));
    });
}

// Mesh generation from CAD (v17.13.0): `meshCadSurface` triangulates the faces
// of the B-rep side-channel object `readMeshSelective(path, {info: true}).info`
// of a Kratos CAD JSON file (or STEP/IGES in the full build). See
// operations/mesh_cad.hpp and doc/mesh_cad.md.
val mesh_cad_surface_js(const val& rInfo, const val& rOptions) {
    return with_js_errors([&]() -> val {
        if (rInfo.isUndefined() || rInfo.isNull() || !rInfo.hasOwnProperty("faces"))
            throw std::invalid_argument(
                "meshio++: mesh_cad_surface: the info object is not a B-rep (no 'faces')");
        if (rOptions.isUndefined() || rOptions.isNull())
            throw std::invalid_argument(
                "meshio++: mesh_cad_surface: the options need 'targetSize'");
        check_settings_keys(rOptions, "the meshCadSurface options",
                            {"targetSize",
                             "maxChordalDeviation",
                             "minPointsPerEdge",
                             "tolerance",
                             "recordFaceIds",
                             "edges",
                             "matchUnreferencedTrims",
                             "strict",
                             "maxPoints",
                             "minAngle",
                             "smoothIterations",
                             "smoothMethod",
                             "order",
                             "grading",
                             "curvatureDeviation",
                             "cellsAcrossGaps",
                             "poleRings",
                             "faceSizes",
                             "edgeSizes",
                             "background",
                             "backgroundArray",
                             "metric",
                             "virtualEdges",
                             "reparamConditionNumber",
                             "modelTolerances",
                             "virtualFaces",
                             "lopCorners",
                             "metricBackground",
                             "metricArray",
                             "metricError",
                             "untangle",
                             "quads",
                             "quadPairs"});
        const auto has = [&](const char* pKey) {
            return rOptions.hasOwnProperty(pKey) && !rOptions[pKey].isUndefined() &&
                   !rOptions[pKey].isNull();
        };
        meshioplusplus::MeshCadSurfaceOptions o;
        if (has("targetSize"))
            o.mTargetSize = rOptions["targetSize"].as<double>();
        if (has("maxChordalDeviation"))
            o.mMaxChordalDeviation = rOptions["maxChordalDeviation"].as<double>();
        if (has("minPointsPerEdge"))
            o.mMinPointsPerEdge =
                static_cast<std::int64_t>(rOptions["minPointsPerEdge"].as<double>());
        if (has("tolerance"))
            o.mGeometricTolerance = rOptions["tolerance"].as<double>();
        if (has("recordFaceIds"))
            o.mRecordFaceIds = rOptions["recordFaceIds"].as<bool>();
        if (has("edges"))
            o.mEdges = rOptions["edges"].as<bool>();
        if (has("matchUnreferencedTrims"))
            o.mMatchUnreferencedTrims = rOptions["matchUnreferencedTrims"].as<bool>();
        if (has("strict"))
            o.mStrict = rOptions["strict"].as<bool>();
        if (has("maxPoints"))
            o.mMaxPoints = static_cast<std::int64_t>(rOptions["maxPoints"].as<double>());
        if (has("minAngle"))
            o.mMinAngleDeg = rOptions["minAngle"].as<double>();
        if (has("smoothIterations"))
            o.mSmoothIterations =
                static_cast<std::int64_t>(rOptions["smoothIterations"].as<double>());
        if (has("smoothMethod")) {
            const std::string m = rOptions["smoothMethod"].as<std::string>();
            if (m == "laplacian")
                o.mSmoothMethod = meshioplusplus::MeshCadSmoothing::Laplacian;
            else if (m == "odt")
                o.mSmoothMethod = meshioplusplus::MeshCadSmoothing::Odt;
            else
                throw std::invalid_argument(
                    "meshio++: mesh_cad_surface: smoothMethod must be 'laplacian' or 'odt'");
        }
        if (has("order")) {
            const double order = rOptions["order"].as<double>();
            if (order != 1.0 && order != 2.0 && order != 3.0)
                throw std::invalid_argument("meshio++: mesh_cad_surface: order must be 1, 2 or 3");
            o.mOrder = static_cast<std::int32_t>(order);
        }
        if (has("grading"))
            o.mGrading = rOptions["grading"].as<double>();
        if (has("curvatureDeviation"))
            o.mCurvatureDeviation = rOptions["curvatureDeviation"].as<double>();
        if (has("cellsAcrossGaps"))
            o.mCellsAcrossGaps = rOptions["cellsAcrossGaps"].as<double>();
        if (has("poleRings"))
            o.mPoleRings = static_cast<std::int32_t>(rOptions["poleRings"].as<double>());
        if (has("metric")) {
            const std::string m = rOptions["metric"].as<std::string>();
            if (m == "mean")
                o.mMetric = meshioplusplus::MeshCadMetric::Mean;
            else if (m == "varying")
                o.mMetric = meshioplusplus::MeshCadMetric::Varying;
            else
                throw std::invalid_argument(
                    "meshio++: mesh_cad_surface: metric must be 'mean' or 'varying'");
        }
        // Given sizes (v17.19.0): an object {index: size} (0-based indices).
        meshioplusplus::MeshCadSizeSources sources;
        const auto pairs = [&](const char* pKey) {
            std::vector<std::pair<std::int64_t, double>> v;
            if (!has(pKey))
                return v;
            const val keys = val::global("Object").call<val>("keys", rOptions[pKey]);
            const unsigned n = keys["length"].as<unsigned>();
            for (unsigned i = 0; i < n; ++i) {
                const std::string k = keys[i].as<std::string>();
                v.emplace_back(std::stoll(k), rOptions[pKey][k].as<double>());
            }
            return v;
        };
        sources.mFaceSizes = pairs("faceSizes");
        sources.mEdgeSizes = pairs("edgeSizes");
        if (has("virtualEdges"))
            sources.mVirtualEdges = rOptions["virtualEdges"].as<bool>();
        meshioplusplus::Mesh background;
        if (has("background")) {
            background = val_to_mesh(rOptions["background"]);
            sources.pBackground = &background;
            sources.mBackgroundArray =
                has("backgroundArray") ? rOptions["backgroundArray"].as<std::string>() : "size";
        }
        // A metric from a field's Hessian (roadmap 6.10.2).
        meshioplusplus::Mesh metric_background;
        if (has("metricBackground")) {
            metric_background = val_to_mesh(rOptions["metricBackground"]);
            sources.pMetricBackground = &metric_background;
        }
        if (has("metricArray"))
            sources.mMetricArray = rOptions["metricArray"].as<std::string>();
        if (has("metricError"))
            sources.mMetricError = rOptions["metricError"].as<double>();
        // v17.20.0: the reparametrisation, model tolerances and virtual faces.
        if (has("reparamConditionNumber"))
            o.mReparamConditionNumber = rOptions["reparamConditionNumber"].as<double>();
        meshioplusplus::MeshCadSurfaceExtras extras;
        if (has("modelTolerances"))
            extras.mModelTolerances = rOptions["modelTolerances"].as<bool>();
        if (has("virtualFaces"))
            extras.mVirtualFaces = rOptions["virtualFaces"].as<bool>();
        if (has("lopCorners"))
            extras.mLopCorners = rOptions["lopCorners"].as<bool>();
        // Roadmap 6.6.3 and 6.8.
        if (has("untangle"))
            extras.mUntangle = rOptions["untangle"].as<bool>();
        if (has("quads")) {
            const std::string q = rOptions["quads"].as<std::string>();
            if (q == "none")
                extras.mQuads = meshioplusplus::MeshCadQuads::None;
            else if (q == "dominant")
                extras.mQuads = meshioplusplus::MeshCadQuads::Dominant;
            else if (q == "all")
                extras.mQuads = meshioplusplus::MeshCadQuads::All;
            else
                throw std::invalid_argument(
                    "meshio++: mesh_cad_surface: quads must be 'none', 'dominant' or 'all'");
        }
        // Roadmap 6.8.1.
        if (has("quadPairs")) {
            const std::string q = rOptions["quadPairs"].as<std::string>();
            if (q == "matching")
                extras.mQuadPairs = meshioplusplus::MeshCadQuadPairs::Matching;
            else if (q == "greedy")
                extras.mQuadPairs = meshioplusplus::MeshCadQuadPairs::Greedy;
            else
                throw std::invalid_argument(
                    "meshio++: mesh_cad_surface: quadPairs must be 'matching' or 'greedy'");
        }
        meshioplusplus::MeshCadSizeReport size_report;
        meshioplusplus::MeshCadSurfaceExtrasReport extras_report;
        meshioplusplus::MeshCadSurfaceResult r = meshioplusplus::mesh_cad_surface(
            val_to_brep_info(rInfo), o, sources, extras, &size_report, &extras_report);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numPoints", static_cast<double>(r.mNumPoints));
        out.set("numTriangles", static_cast<double>(r.mNumTriangles));
        out.set("numEdgeSegments", static_cast<double>(r.mNumEdgeSegments));
        out.set("numFaces", static_cast<double>(r.mNumFaces));
        out.set("numFailed", static_cast<double>(r.mNumFailed));
        out.set("numEdges", static_cast<double>(r.mNumEdges));
        out.set("numOpenEdges", static_cast<double>(r.mNumOpenEdges));
        out.set("numNonManifoldEdges", static_cast<double>(r.mNumNonManifoldEdges));
        out.set("numMisorientedEdges", static_cast<double>(r.mNumMisorientedEdges));
        out.set("numDegenerateDropped", static_cast<double>(r.mNumDegenerateDropped));
        out.set("tolerance", r.mTolerance);
        out.set("minAngleDeg", r.mMinAngleDeg);
        out.set("maxAngleDeg", r.mMaxAngleDeg);
        out.set("minEdge", r.mMinEdge);
        out.set("maxEdge", r.mMaxEdge);
        out.set("maxEdgeGap", r.mMaxEdgeGap);
        val faces = val::array();
        for (std::size_t i = 0; i < r.mFaces.size(); ++i) {
            const meshioplusplus::MeshCadFaceRecord& f = r.mFaces[i];
            val d = val::object();
            d.set("face", static_cast<double>(f.mFace));
            d.set("id", static_cast<double>(f.mId));
            d.set("status", std::string(meshioplusplus::mesh_cad_face_status_name(f.mStatus)));
            d.set("reason", f.mReason);
            d.set("numTriangles", static_cast<double>(f.mNumTriangles));
            d.set("numInteriorPoints", static_cast<double>(f.mNumInteriorPoints));
            d.set("numDegenerateDropped", static_cast<double>(f.mNumDegenerateDropped));
            d.set("minAngleDeg", f.mMinAngleDeg);
            d.set("maxAngleDeg", f.mMaxAngleDeg);
            d.set("minEdge", f.mMinEdge);
            d.set("maxEdge", f.mMaxEdge);
            d.set("numRefinementPoints", static_cast<double>(f.mNumRefinementPoints));
            d.set("numSmoothed", static_cast<double>(f.mNumSmoothed));
            d.set("minInputAngleDeg", f.mMinInputAngleDeg);
            d.set("belowBound", f.mBelowBound);
            d.set("boundDeg", f.mBoundDeg);
            val corners = val::array();
            for (std::size_t k = 0; k < f.mSmallAngleCorners.size(); ++k) {
                const meshioplusplus::MeshCadCorner& c = f.mSmallAngleCorners[k];
                val cv = val::object();
                cv.set("face", static_cast<double>(c.mFace));
                cv.set("point", static_cast<double>(c.mPoint));
                cv.set("u", c.mU);
                cv.set("v", c.mV);
                val x = val::array();
                for (unsigned j = 0; j < 3; ++j)
                    x.set(j, c.mX[j]);
                cv.set("x", x);
                cv.set("angleDeg", c.mAngleDeg);
                cv.set("minForcedDeg", c.mMinForcedDeg);
                cv.set("reach", c.mReach);
                cv.set("pole", c.mPole);
                corners.set(static_cast<unsigned>(k), cv);
            }
            d.set("corners", corners);
            val limits = val::array();
            if (i < size_report.mLimitedByEdges.size())
                for (std::size_t k = 0; k < size_report.mLimitedByEdges[i].size(); ++k)
                    limits.set(static_cast<unsigned>(k),
                               static_cast<double>(size_report.mLimitedByEdges[i][k]));
            d.set("limitedByEdges", limits);
            faces.set(static_cast<unsigned>(i), d);
        }
        out.set("faces", faces);
        out.set("numRefinementPoints", static_cast<double>(r.mNumRefinementPoints));
        out.set("numFacesBelowBound", static_cast<double>(r.mNumFacesBelowBound));
        out.set("numSmoothed", static_cast<double>(r.mNumSmoothed));
        out.set("numCurvedStraightened", static_cast<double>(r.mNumCurvedStraightened));
        val histogram = val::array();
        for (std::size_t b = 0; b < r.mAngleHistogram.size(); ++b)
            histogram.set(static_cast<unsigned>(b), static_cast<double>(r.mAngleHistogram[b]));
        out.set("angleHistogram", histogram);
        val warnings = val::array();
        for (std::size_t i = 0; i < r.mWarnings.size(); ++i)
            warnings.set(static_cast<unsigned>(i), r.mWarnings[i]);
        out.set("warnings", warnings);
        val virtual_edges = val::array();
        for (std::size_t i = 0; i < size_report.mVirtualEdges.size(); ++i) {
            val chain = val::array();
            for (std::size_t k = 0; k < size_report.mVirtualEdges[i].size(); ++k)
                chain.set(static_cast<unsigned>(k),
                          static_cast<double>(size_report.mVirtualEdges[i][k]));
            virtual_edges.set(static_cast<unsigned>(i), chain);
        }
        out.set("virtualEdges", virtual_edges);
        val reparametrised = val::array();
        for (std::size_t i = 0; i < extras_report.mReparametrised.size(); ++i) {
            const auto& r_f = extras_report.mReparametrised[i];
            val d = val::object();
            d.set("face", static_cast<double>(r_f.mFace));
            d.set("conditionNumber", r_f.mConditionNumber);
            d.set("conditionNumberDisc", r_f.mConditionNumberDisc);
            d.set("taken", r_f.mTaken);
            d.set("method", std::string(r_f.mMethod == 1   ? "conformal"
                                        : r_f.mMethod == 2 ? "mean_value"
                                        : r_f.mMethod == 3 ? "annulus"
                                                           : "none"));
            d.set("reason", r_f.mReason);
            reparametrised.set(static_cast<unsigned>(i), d);
        }
        out.set("reparametrised", reparametrised);
        val merged = val::array();
        for (std::size_t i = 0; i < extras_report.mMergedFaces.size(); ++i) {
            const auto& r_m = extras_report.mMergedFaces[i];
            val d = val::object();
            d.set("sliver", static_cast<double>(r_m.mSliver));
            d.set("host", static_cast<double>(r_m.mHost));
            d.set("width", r_m.mWidth);
            val shared = val::array();
            for (std::size_t k = 0; k < r_m.mEdges.size(); ++k)
                shared.set(static_cast<unsigned>(k), static_cast<double>(r_m.mEdges[k]));
            d.set("edges", shared);
            d.set("merged", r_m.mMerged);
            d.set("reason", r_m.mReason);
            merged.set(static_cast<unsigned>(i), d);
        }
        out.set("mergedFaces", merged);
        val tolerance_uses = val::array();
        for (std::size_t i = 0; i < extras_report.mToleranceUses.size(); ++i) {
            const auto& r_t = extras_report.mToleranceUses[i];
            val d = val::object();
            d.set("edge", static_cast<double>(r_t.mEdge));
            d.set("declared", r_t.mDeclared);
            d.set("gap", r_t.mGap);
            d.set("where", r_t.mWhere);
            tolerance_uses.set(static_cast<unsigned>(i), d);
        }
        out.set("toleranceUses", tolerance_uses);
        val lopped = val::array();
        for (std::size_t i = 0; i < extras_report.mLoppedCorners.size(); ++i) {
            const auto& r_c = extras_report.mLoppedCorners[i];
            val d = val::object();
            d.set("face", static_cast<double>(r_c.mFace));
            d.set("point", static_cast<double>(r_c.mPoint));
            d.set("angleDeg", r_c.mAngleDeg);
            d.set("lfs0", r_c.mLfs0);
            d.set("lopRadius", r_c.mLopRadius);
            d.set("turningDeg", r_c.mTurningDeg);
            d.set("statedBoundDeg", r_c.mStatedBoundDeg);
            d.set("numForced", static_cast<double>(r_c.mNumForced));
            d.set("minForcedDeg", r_c.mMinForcedDeg);
            d.set("withinTwoRadii", r_c.mWithinTwoRadii);
            d.set("guaranteed", r_c.mGuaranteed);
            d.set("reason", r_c.mReason);
            lopped.set(static_cast<unsigned>(i), d);
        }
        out.set("loppedCorners", lopped);
        out.set("numUntangled", static_cast<double>(extras_report.mNumUntangled));
        out.set("numQuads", static_cast<double>(extras_report.mNumQuads));
        out.set("numLeftoverTriangles", static_cast<double>(extras_report.mNumLeftoverTriangles));
        out.set("minQuadScaledJacobian", extras_report.mMinQuadScaledJacobian);
        out.set("minMetricAngle", extras_report.mMinMetricAngleDeg);
        return out;
    });
}

val iga_evaluate_js(const val& rInfo, double patch, const val& rParams, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const std::string fmt = iga_js_format(rInfo);
        if (!std::isfinite(patch) || patch != std::floor(patch) || patch < 0)
            throw std::invalid_argument("meshio++: iga: patch must be a non-negative integer");
        const std::int32_t derivatives = iga_js_int(rOptions, "derivatives", 0);
        const std::int32_t trim_samples = iga_js_int(rOptions, "trimSamples", 16);
        const auto index = static_cast<std::size_t>(patch);
        // `params`: a flat array/typed array, `d` numbers per point.
        const std::size_t dim =
            fmt == "mfem" ? 0 : 2;  // an mfem patch's own dimension is read below
        meshioplusplus::NurbsInfo nurbs;
        meshioplusplus::BrepInfo brep;
        std::size_t d = dim;
        if (fmt == "mfem") {
            nurbs = val_to_nurbs_info(rInfo);
            if (index >= nurbs.mPatches.size())
                throw std::invalid_argument("meshio++: iga: patch out of range");
            d = nurbs.mPatches[index].mDegrees.size();
        } else {
            brep = val_to_brep_info(rInfo);
        }
        const NDArray params = nurbs_js_doubles(rParams, d, "params");
        meshioplusplus::IgaEvaluation e =
            fmt == "mfem"
                ? meshioplusplus::iga_evaluate(nurbs, index, params, derivatives)
                : meshioplusplus::iga_evaluate(brep, index, params, derivatives, trim_samples);
        val out = val::object();
        out.set("spaceDim", static_cast<double>(cols_of(e.mPoints)));
        out.set("points", ndarray_to_typed_array(e.mPoints));
        val fields = val::array();
        val comps = val::array();
        for (const NDArray& f : e.mFields) {
            fields.call<void>("push", ndarray_to_typed_array(f));
            comps.call<void>("push", static_cast<double>(cols_of(f)));
        }
        out.set("fields", fields);
        out.set("fieldComponents", comps);
        if (e.mDerivatives.Size())
            out.set("derivatives", ndarray_to_typed_array(e.mDerivatives));
        if (e.mNormals.Size())
            out.set("normals", ndarray_to_typed_array(e.mNormals));
        if (e.mSecondDerivatives.Size())
            out.set("secondDerivatives", ndarray_to_typed_array(e.mSecondDerivatives));
        if (fmt == "cad_json")
            out.set("inside", ndarray_to_typed_array(e.mInside));
        return out;
    });
}

/**
 * @brief Isoparametric tessellation of curved (quadratic) cells. See
 * operations/tessellate.hpp.
 */
val tessellate_js(const val& rMeshObj, double levels, bool curved, bool fields,
                  bool recordStencil) {
    return with_js_errors([&]() -> val {
        // A non-integer count would truncate silently, and a NaN, infinite or
        // huge one is undefined behaviour in the cast below; the core range
        // check (0..20) handles the rest.
        if (!std::isfinite(levels) || levels != std::floor(levels) ||
            std::fabs(levels) > 9007199254740992.0)
            throw std::invalid_argument("meshio++: tessellate: levels must be an integer");
        meshioplusplus::TessellateOptions options;
        options.mLevels = static_cast<std::int64_t>(levels);
        options.mCurved = curved;
        options.mFields = fields;
        options.mRecordStencil = recordStencil;
        meshioplusplus::TessellateResult r =
            meshioplusplus::tessellate(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numSourcePoints", static_cast<double>(r.mNumSourcePoints));
        out.set("numSourceCells", static_cast<double>(r.mNumSourceCells));
        out.set("numCurvedSourceCells", static_cast<double>(r.mNumCurvedSourceCells));
        out.set("numPassThroughSourceCells", static_cast<double>(r.mNumPassThroughSourceCells));
        out.set("numPoints", static_cast<double>(r.mNumPoints));
        out.set("numCells", static_cast<double>(r.mNumCells));
        out.set("numBoundaryFacets", static_cast<double>(r.mNumBoundaryFacets));
        out.set("numInteriorFacets", static_cast<double>(r.mNumInteriorFacets));
        out.set("numFacetsWithBadCount", static_cast<double>(r.mNumFacetsWithBadCount));
        return out;
    });
}

// ---------------------------------------------------------------------
// Software rendering (v16.33.0, field rendering v16.34.0): a deterministic
// rasterizer that needs no WebGL (a server-side preview, a Node script). The
// options travel as one JS object with the camelCase names of the TypeScript
// `RenderOptions`; an unknown key is an error naming the ones that exist, so a
// typo never silently does nothing. The graphics-protocol encodings and the
// terminal loop are CLI features and are not exported here.
// ---------------------------------------------------------------------

meshioplusplus::RenderColor js_render_color(const val& rV, const std::string& rKey) {
    auto channel = [&](double c) {
        if (!(c >= 0.0 && c <= 255.0))
            throw std::invalid_argument("meshio++: render: '" + rKey +
                                        "' channels must lie in 0-255");
        return static_cast<std::uint8_t>(c);
    };
    if (rV.typeOf().as<std::string>() == "number") {
        const double v = rV.as<double>();
        if (!(v >= 0.0 && v <= 4294967295.0))
            throw std::invalid_argument("meshio++: render: '" + rKey +
                                        "' must lie in [0, 2^32 - 1]");
        const std::uint32_t u = static_cast<std::uint32_t>(v);
        return {static_cast<std::uint8_t>(u >> 24), static_cast<std::uint8_t>(u >> 16),
                static_cast<std::uint8_t>(u >> 8), static_cast<std::uint8_t>(u)};
    }
    const unsigned n = rV["length"].as<unsigned>();
    if (n != 3 && n != 4)
        throw std::invalid_argument("meshio++: render: '" + rKey +
                                    "' must be 0xRRGGBBAA or [r, g, b, a?]");
    meshioplusplus::RenderColor c = {0, 0, 0, 255};
    for (unsigned k = 0; k < n; ++k)
        c[k] = channel(rV[k].as<double>());
    return c;
}

std::vector<double> js_number_list(const val& rV) {
    std::vector<double> out;
    const unsigned n = rV["length"].as<unsigned>();
    for (unsigned k = 0; k < n; ++k)
        out.push_back(rV[k].as<double>());
    return out;
}

meshioplusplus::RenderOptions js_render_options(const val& rOpts) {
    static const char* const kKnown[] = {
        "width",        "height",        "pixelAspect",  "supersample",    "azimuth",
        "elevation",    "roll",          "view",         "projection",     "fov",
        "zoom",         "pan",           "shading",      "twoSided",       "ambient",
        "lightDir",     "splitAngle",    "edges",        "featureAngle",   "edgeColor",
        "fillColor",    "lineColor",     "background",   "pointRadius",    "colorBy",
        "component",    "cmap",          "vmin",         "vmax",           "nanColor",
        "colorbar",     "axes",          "scaleBar",     "reduce",         "expr",
        "clip",         "symmetric",     "scale",        "scaleThreshold", "categorical",
        "colorRegions", "categoryEdges", "isolines",     "isoLevels",      "isoColor",
        "vectors",      "vectorCount",   "vectorLength", "vectorColor",    "warp",
        "warpScale",    "warpOutline",   "outlineColor", "diagnostic",     "qualityMetric",
        "cutaway",      "cutawayTint",   "streamlines",  "streamSeeds",    "streamLength",
        "streamColor"};
    meshioplusplus::RenderOptions o;
    if (rOpts.isUndefined() || rOpts.isNull())
        return o;
    const val keys = val::global("Object").call<val>("keys", rOpts);
    const unsigned num_keys = keys["length"].as<unsigned>();
    for (unsigned i = 0; i < num_keys; ++i) {
        const std::string key = keys[i].as<std::string>();
        const val v = rOpts[key];
        if (v.isUndefined() || v.isNull())
            continue;
        bool known = false;
        for (const char* k : kKnown)
            known = known || key == k;
        if (!known) {
            std::string names;
            for (const char* k : kKnown)
                names += (names.empty() ? "" : ", ") + std::string(k);
            throw std::invalid_argument("meshio++: render: unknown option '" + key +
                                        "' (expected one of: " + names + ")");
        }
        auto str = [&]() { return v.as<std::string>(); };
        auto num = [&]() { return v.as<double>(); };
        auto flag = [&]() { return v.as<bool>(); };
        auto choice = [&](const std::vector<std::string>& rNames) {
            const std::string name = str();
            for (std::size_t k = 0; k < rNames.size(); ++k)
                if (rNames[k] == name)
                    return static_cast<int>(k);
            std::string all;
            for (const std::string& n : rNames)
                all += (all.empty() ? "" : ", ") + n;
            throw std::invalid_argument("meshio++: render: " + key + " must be one of " + all +
                                        ", not '" + name + "'");
        };
        if (key == "width")
            o.mWidth = static_cast<int>(num());
        else if (key == "height")
            o.mHeight = static_cast<int>(num());
        else if (key == "pixelAspect")
            o.mPixelAspect = num();
        else if (key == "supersample")
            o.mSupersample = static_cast<int>(num());
        else if (key == "azimuth")
            o.mAzimuth = num();
        else if (key == "elevation")
            o.mElevation = num();
        else if (key == "roll")
            o.mRoll = num();
        else if (key == "view")
            o.mView = str();
        else if (key == "projection")
            o.mProjection = choice({"orthographic", "perspective"}) == 1
                                ? meshioplusplus::RenderProjection::Perspective
                                : meshioplusplus::RenderProjection::Orthographic;
        else if (key == "fov")
            o.mFovDeg = num();
        else if (key == "zoom")
            o.mZoom = num();
        else if (key == "pan") {
            const std::vector<double> pan = js_number_list(v);
            if (pan.size() != 2)
                throw std::invalid_argument("meshio++: render: pan must be [x, y]");
            o.mPanX = pan[0];
            o.mPanY = pan[1];
        } else if (key == "shading")
            o.mShading =
                static_cast<meshioplusplus::RenderShading>(choice({"none", "flat", "smooth"}));
        else if (key == "twoSided")
            o.mTwoSided = flag();
        else if (key == "ambient")
            o.mAmbient = num();
        else if (key == "lightDir") {
            const std::vector<double> d = js_number_list(v);
            if (d.size() != 3)
                throw std::invalid_argument("meshio++: render: lightDir must be [x, y, z]");
            o.mLightDir = {d[0], d[1], d[2]};
        } else if (key == "splitAngle")
            o.mSplitAngle = num();
        else if (key == "edges")
            o.mEdges = static_cast<meshioplusplus::RenderEdges>(choice({"none", "all", "feature"}));
        else if (key == "featureAngle")
            o.mFeatureAngle = num();
        else if (key == "edgeColor")
            o.mEdgeColor = js_render_color(v, key);
        else if (key == "fillColor")
            o.mFillColor = js_render_color(v, key);
        else if (key == "lineColor")
            o.mLineColor = js_render_color(v, key);
        else if (key == "background")
            o.mBackground = js_render_color(v, key);
        else if (key == "pointRadius")
            o.mPointRadius = num();
        else if (key == "colorBy")
            o.mColorBy = str();
        else if (key == "component")
            o.mComponent = static_cast<int>(num());
        else if (key == "cmap")
            o.mCmap = str();
        else if (key == "vmin")
            o.mVMin = num();
        else if (key == "vmax")
            o.mVMax = num();
        else if (key == "nanColor")
            o.mNanColor = js_render_color(v, key);
        else if (key == "colorbar")
            o.mColorbar = flag();
        else if (key == "axes")
            o.mAxes = flag();
        else if (key == "scaleBar")
            o.mScaleBar = flag();
        else if (key == "reduce")
            o.mReduce = str();
        else if (key == "expr")
            o.mExpr = str();
        else if (key == "clip") {
            if (v["length"].as<unsigned>() != 2)
                throw std::invalid_argument(
                    "meshio++: render: clip must be [low, high] percentiles; "
                    "null for either end");
            if (!v[0].isNull() && !v[0].isUndefined())
                o.mClipLow = v[0].as<double>();
            if (!v[1].isNull() && !v[1].isUndefined())
                o.mClipHigh = v[1].as<double>();
        } else if (key == "symmetric")
            o.mSymmetric = flag();
        else if (key == "scale")
            o.mScale =
                static_cast<meshioplusplus::RenderScale>(choice({"linear", "log", "symlog"}));
        else if (key == "scaleThreshold")
            o.mScaleThreshold = num();
        else if (key == "categorical")
            o.mCategorical = flag();
        else if (key == "colorRegions")
            o.mColorRegions = flag();
        else if (key == "categoryEdges")
            o.mCategoryEdges = flag();
        else if (key == "isolines")
            o.mIsolines = static_cast<std::int32_t>(num());
        else if (key == "isoLevels")
            o.mIsoLevels = js_number_list(v);
        else if (key == "isoColor")
            o.mIsoColor = js_render_color(v, key);
        else if (key == "vectors")
            o.mVectors = str();
        else if (key == "vectorCount")
            o.mVectorCount = static_cast<std::int32_t>(num());
        else if (key == "vectorLength")
            o.mVectorLength = num();
        else if (key == "vectorColor")
            o.mVectorColor = js_render_color(v, key);
        else if (key == "warp")
            o.mWarp = str();
        else if (key == "warpScale")
            o.mWarpScale = num();
        else if (key == "warpOutline")
            o.mWarpOutline = flag();
        else if (key == "outlineColor")
            o.mOutlineColor = js_render_color(v, key);
        else if (key == "diagnostic")
            o.mDiagnostic = static_cast<meshioplusplus::RenderDiagnostic>(
                choice({"none", "quality", "inverted", "degenerate", "orientation", "free_edges",
                        "edge_length"}));
        else if (key == "qualityMetric")
            o.mQualityMetric = str();
        else if (key == "cutaway") {
            // One plane as six numbers, or an array of up to two such arrays.
            std::vector<std::vector<double>> planes;
            if (v["length"].as<unsigned>() > 0 && v[0].typeOf().as<std::string>() == "number")
                planes.push_back(js_number_list(v));
            else
                for (unsigned p = 0; p < v["length"].as<unsigned>(); ++p)
                    planes.push_back(js_number_list(v[p]));
            for (const std::vector<double>& six : planes) {
                if (six.size() != 6)
                    throw std::invalid_argument(
                        "meshio++: render: each cutaway is six numbers: a point, then the normal "
                        "of the side kept");
                meshioplusplus::RenderCutaway plane;
                plane.mPoint = {six[0], six[1], six[2]};
                plane.mNormal = {six[3], six[4], six[5]};
                o.mCutaways.push_back(plane);
            }
        } else if (key == "cutawayTint")
            o.mCutawayTint = js_render_color(v, key);
        else if (key == "streamlines")
            o.mStreamlines = str();
        else if (key == "streamSeeds")
            o.mStreamSeeds = static_cast<std::int32_t>(num());
        else if (key == "streamLength")
            o.mStreamLength = num();
        else if (key == "streamColor")
            o.mStreamColor = js_render_color(v, key);
    }
    return o;
}

meshioplusplus::TextOptions js_text_options(const val& rText) {
    meshioplusplus::TextOptions t;
    if (rText.isUndefined() || rText.isNull())
        return t;
    static const char* const kKnown[] = {"encoding", "colorDepth", "format", "cols",
                                         "rows",     "cellAspect", "notes"};
    const val keys = val::global("Object").call<val>("keys", rText);
    const unsigned n = keys["length"].as<unsigned>();
    for (unsigned i = 0; i < n; ++i) {
        const std::string key = keys[i].as<std::string>();
        const val v = rText[key];
        if (v.isUndefined() || v.isNull())
            continue;
        auto choice = [&](const std::vector<std::string>& rNames) {
            const std::string name = v.as<std::string>();
            for (std::size_t k = 0; k < rNames.size(); ++k)
                if (rNames[k] == name)
                    return static_cast<int>(k);
            std::string all;
            for (const std::string& s : rNames)
                all += (all.empty() ? "" : ", ") + s;
            throw std::invalid_argument("meshio++: render: " + key + " must be one of " + all +
                                        ", not '" + name + "'");
        };
        if (key == "encoding")
            t.mEncoding = static_cast<meshioplusplus::TextEncoding>(
                choice({"halfblock", "quadrant", "sextant", "braille", "ascii"}));
        else if (key == "colorDepth")
            t.mDepth =
                static_cast<meshioplusplus::ColorDepth>(choice({"truecolor", "256", "16", "mono"}));
        else if (key == "format")
            t.mFormat = static_cast<meshioplusplus::TextFormat>(choice({"ansi", "plain", "html"}));
        else if (key == "cols")
            t.mCols = v.as<int>();
        else if (key == "rows")
            t.mRows = v.as<int>();
        else if (key == "cellAspect")
            t.mCellAspect = v.as<double>();
        else if (key == "notes")
            t.mNotes = v.as<bool>();
        else {
            std::string names;
            for (const char* k : kKnown)
                names += (names.empty() ? "" : ", ") + std::string(k);
            throw std::invalid_argument("meshio++: render: unknown text option '" + key +
                                        "' (expected one of: " + names + ")");
        }
    }
    return t;
}

/**
 * @brief Render a mesh into an RGBA frame: `{width, height, rgba, cellIds,
 * range, notes}`, where `rgba` is a `Uint8ClampedArray` an `ImageData` takes
 * directly. See operations/render.hpp.
 */
val render_js(const val& rMeshObj, const val& rOpts) {
    return with_js_errors([&]() -> val {
        const meshioplusplus::RenderOptions options = js_render_options(rOpts);
        const meshioplusplus::Frame f = meshioplusplus::render(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("width", f.mWidth);
        out.set("height", f.mHeight);
        val rgba = val::global("Uint8ClampedArray").new_(js_num(f.mRgba.size()));
        rgba.call<void>("set", val(emscripten::typed_memory_view(f.mRgba.size(), f.mRgba.data())));
        out.set("rgba", rgba);
        std::vector<double> ids(f.mCellIds.begin(), f.mCellIds.end());
        out.set("cellIds", float64_array_from(ids.data(), ids.size()));
        if (f.mColored) {
            val range = val::array();
            range.call<void>("push", f.mVMin);
            range.call<void>("push", f.mVMax);
            out.set("range", range);
        } else {
            out.set("range", val::null());
        }
        val notes = val::array();
        for (const std::string& n : f.mNotes)
            notes.call<void>("push", val(n));
        out.set("notes", notes);
        return out;
    });
}

/** @brief Render a mesh as terminal-cell text sized `cols` x `rows`. */
std::string render_text_js(const val& rMeshObj, const val& rOpts, const val& rText) {
    return with_js_errors([&]() -> std::string {
        return meshioplusplus::render_text(val_to_mesh(rMeshObj), js_render_options(rOpts),
                                           js_text_options(rText));
    });
}

/** @brief Render a mesh and encode it as an RGBA PNG (`Uint8Array`). */
val render_png_js(const val& rMeshObj, const val& rOpts, int compress) {
    return with_js_errors([&]() -> val {
        const meshioplusplus::Frame f =
            meshioplusplus::render(val_to_mesh(rMeshObj), js_render_options(rOpts));
        const std::string png = meshioplusplus::encode_png(f, compress);
        val arr = val::global("Uint8Array").new_(js_num(png.size()));
        arr.call<void>("set", val(emscripten::typed_memory_view(
                                  png.size(), reinterpret_cast<const std::uint8_t*>(png.data()))));
        return arr;
    });
}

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

/// A flat JS number array (`Float64Array` or plain array) as doubles.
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

val deform_ffd_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FfdOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("gridDims")) {
                val arr = rOptions["gridDims"];
                for (std::size_t k = 0; k < 3; ++k)
                    options.mGridDims[k] = static_cast<std::int64_t>(arr[js_num(k)].as<double>());
            }
            if (rOptions.hasOwnProperty("degrees")) {
                val arr = rOptions["degrees"];
                for (std::size_t k = 0; k < 3; ++k)
                    options.mDegrees[k] = static_cast<std::int64_t>(arr[js_num(k)].as<double>());
            }
            if (rOptions.hasOwnProperty("displacements")) {
                val arr = rOptions["displacements"];
                const std::size_t n = js_size(arr["length"]);
                options.mDisplacements.resize(n);
                for (std::size_t i = 0; i < n; ++i)
                    options.mDisplacements[i] = arr[js_num(i)].as<double>();
            }
            if (rOptions.hasOwnProperty("region"))
                options.mRegion = rOptions["region"].as<std::string>();
        }
        auto r = meshioplusplus::deform_ffd(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numInverted", static_cast<double>(r.mNumInverted));
        out.set("maxDisplacement", r.mMaxDisplacement);
        return out;
    });
}

val deform_rbf_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RbfOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("controlPoints")) {
                val arr = rOptions["controlPoints"];
                const std::size_t n = js_size(arr["length"]);
                options.mControlPoints.resize(n);
                for (std::size_t i = 0; i < n; ++i)
                    options.mControlPoints[i] = arr[js_num(i)].as<double>();
            }
            if (rOptions.hasOwnProperty("displacements")) {
                val arr = rOptions["displacements"];
                const std::size_t n = js_size(arr["length"]);
                options.mDisplacements.resize(n);
                for (std::size_t i = 0; i < n; ++i)
                    options.mDisplacements[i] = arr[js_num(i)].as<double>();
            }
            if (rOptions.hasOwnProperty("kernel"))
                options.mKernel =
                    meshioplusplus::rbf_kernel_from_name(rOptions["kernel"].as<std::string>());
            if (rOptions.hasOwnProperty("polynomial"))
                options.mPolynomial = rOptions["polynomial"].as<bool>();
            if (rOptions.hasOwnProperty("radius"))
                options.mRadius = rOptions["radius"].as<double>();
            if (rOptions.hasOwnProperty("regularization"))
                options.mRegularization = rOptions["regularization"].as<double>();
            if (rOptions.hasOwnProperty("region"))
                options.mRegion = rOptions["region"].as<std::string>();
        }
        auto r = meshioplusplus::deform_rbf(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numInverted", static_cast<double>(r.mNumInverted));
        out.set("maxDisplacement", r.mMaxDisplacement);
        return out;
    });
}

val change_basis_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ChangeBasisOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("target"))
                options.mTarget =
                    meshioplusplus::basis_target_from_name(rOptions["target"].as<std::string>());
            if (rOptions.hasOwnProperty("transformFields"))
                options.mTransformFields = rOptions["transformFields"].as<bool>();
        }
        auto r = meshioplusplus::change_basis(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numConverted", static_cast<double>(r.mNumConverted));
        return out;
    });
}

val critical_points_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::CriticalPointsOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("array"))
                options.mArray = rOptions["array"].as<std::string>();
            if (rOptions.hasOwnProperty("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("maxIterations"))
                options.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxIterations"].as<double>());
            if (rOptions.hasOwnProperty("mergeTolerance"))
                options.mMergeTolerance = rOptions["mergeTolerance"].as<double>();
            if (rOptions.hasOwnProperty("seedSubdivisions"))
                options.mSeedSubdivisions =
                    static_cast<std::int64_t>(rOptions["seedSubdivisions"].as<double>());
        }
        auto r = meshioplusplus::critical_points(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numMinima", static_cast<double>(r.mNumMinima));
        out.set("numMaxima", static_cast<double>(r.mNumMaxima));
        out.set("numSaddles", static_cast<double>(r.mNumSaddles));
        return out;
    });
}

/**
 * @brief Rigid registration by iterative closest points. @p rOptions is
 * `{method, maxIterations, tolerance, maxDistance, initial}`, every key
 * optional (`initial` 16 numbers, row-major). See operations/registration.hpp.
 */
val register_rigid_js(const val& rSource, const val& rTarget, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RegistrationOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("method"))
                options.mMethod = meshioplusplus::registration_method_from_name(
                    rOptions["method"].as<std::string>());
            if (rOptions.hasOwnProperty("maxIterations"))
                options.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxIterations"].as<double>());
            if (rOptions.hasOwnProperty("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("maxDistance"))
                options.mMaxDistance = rOptions["maxDistance"].as<double>();
            if (rOptions.hasOwnProperty("initial")) {
                if (rOptions["initial"].isString()) {
                    options.mInitialMode = meshioplusplus::registration_initial_from_name(
                        rOptions["initial"].as<std::string>());
                } else {
                    const std::vector<double> m =
                        emscripten::vecFromJSArray<double>(rOptions["initial"]);
                    if (m.size() != 16)
                        throw std::invalid_argument("registerRigid: initial takes 16 numbers");
                    std::copy(m.begin(), m.end(), options.mInitial.begin());
                }
            }
            if (rOptions.hasOwnProperty("symmetricCheck"))
                options.mSymmetricCheck = rOptions["symmetricCheck"].as<bool>();
            if (rOptions.hasOwnProperty("symmetricTolerance"))
                options.mSymmetricTolerance = rOptions["symmetricTolerance"].as<double>();
            if (rOptions.hasOwnProperty("sourceRegion"))
                options.mSourceRegion = rOptions["sourceRegion"].as<std::string>();
            if (rOptions.hasOwnProperty("targetRegion"))
                options.mTargetRegion = rOptions["targetRegion"].as<std::string>();
            if (rOptions.hasOwnProperty("adaptiveTrim"))
                options.mAdaptiveTrim = rOptions["adaptiveTrim"].as<double>();
        }
        const meshioplusplus::RegistrationResult r =
            meshioplusplus::register_rigid(val_to_mesh(rSource), val_to_mesh(rTarget), options);
        val matrix = val::array();
        for (std::size_t k = 0; k < 16; ++k)
            matrix.call<void>("push", r.mMatrix[k]);
        val out = val::object();
        out.set("matrix", matrix);
        out.set("initialRms", r.mInitialRms);
        out.set("rms", r.mRms);
        out.set("iterations", static_cast<double>(r.mIterations));
        out.set("numPairs", static_cast<double>(r.mNumPairs));
        out.set("converged", r.mConverged);
        out.set("numRejected", static_cast<double>(r.mNumRejected));
        out.set("candidateRms", float64_array_from(r.mCandidateRms.data(), r.mCandidateRms.size()));
        out.set("chosenCandidate", static_cast<double>(r.mChosenCandidate));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

namespace {

val js_reg_matrix(const std::array<double, 16>& rM) {
    val matrix = val::array();
    for (std::size_t k = 0; k < 16; ++k)
        matrix.call<void>("push", rM[k]);
    return matrix;
}

std::vector<std::array<double, 3>> js_reg_points(const val& rPts, const char* pWhat) {
    const std::vector<double> flat = emscripten::vecFromJSArray<double>(rPts);
    if (flat.size() % 3 != 0)
        throw std::invalid_argument(std::string("meshio++: registerLandmarks: ") + pWhat +
                                    " must be flat xyz triples");
    std::vector<std::array<double, 3>> out(flat.size() / 3);
    for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = {flat[3 * i], flat[3 * i + 1], flat[3 * i + 2]};
    return out;
}

}  // namespace

/**
 * @brief Landmark registration (roadmap 7.3.2): flat xyz arrays of picked
 * source and target points, optional `weights`. Returns
 * `{matrix, residuals, rms}`.
 */
val register_landmarks_js(const val& rSource, const val& rTarget, const val& rWeights) {
    return with_js_errors([&]() -> val {
        std::vector<double> w;
        if (!rWeights.isUndefined() && !rWeights.isNull())
            w = emscripten::vecFromJSArray<double>(rWeights);
        const meshioplusplus::LandmarkResult r = meshioplusplus::register_landmarks(
            js_reg_points(rSource, "source"), js_reg_points(rTarget, "target"), w);
        val out = val::object();
        out.set("matrix", js_reg_matrix(r.mMatrix));
        out.set("residuals", float64_array_from(r.mResiduals.data(), r.mResiduals.size()));
        out.set("rms", r.mRms);
        return out;
    });
}

/**
 * @brief The symmetry plane (roadmap 7.3.6). @p rOptions is
 * `{seedOrigin, seedNormal, tolerance, minShare, maxSamples, maxIterations}`.
 */
val find_symmetry_plane_js(const val& rMesh, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SymmetryPlaneOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the findSymmetryPlane options",
                                {"seedOrigin", "seedNormal", "tolerance", "minShare", "maxSamples",
                                 "maxIterations"});
            if (rOptions.hasOwnProperty("seedOrigin"))
                o.mSeedOrigin = prim_js_vec3(rOptions["seedOrigin"], {{0.0, 0.0, 0.0}}, false);
            if (rOptions.hasOwnProperty("seedNormal"))
                o.mSeedNormal = prim_js_vec3(rOptions["seedNormal"], {{0.0, 0.0, 0.0}}, false);
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("minShare"))
                o.mMinShare = rOptions["minShare"].as<double>();
            if (rOptions.hasOwnProperty("maxSamples"))
                o.mMaxSamples = static_cast<std::int64_t>(rOptions["maxSamples"].as<double>());
            if (rOptions.hasOwnProperty("maxIterations"))
                o.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxIterations"].as<double>());
        }
        const meshioplusplus::SymmetryPlaneResult r =
            meshioplusplus::find_symmetry_plane(val_to_mesh(rMesh), o);
        val out = val::object();
        val origin = val::array(), normal = val::array();
        for (std::size_t k = 0; k < 3; ++k) {
            origin.call<void>("push", r.mOrigin[k]);
            normal.call<void>("push", r.mNormal[k]);
        }
        out.set("origin", origin);
        out.set("normal", normal);
        out.set("rms", r.mRms);
        out.set("share", r.mShare);
        out.set("tolerance", r.mTolerance);
        out.set("candidateRms", float64_array_from(r.mCandidateRms.data(), r.mCandidateRms.size()));
        out.set("chosenCandidate", static_cast<double>(r.mChosenCandidate));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief Auto-align from the scan alone (roadmap 7.3.5). @p rOptions is
 * `{angleTolerance, subdivisions, region, rotateVectorData}`.
 */
val auto_align_js(const val& rMesh, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::AutoAlignOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the autoAlign options",
                                {"angleTolerance", "subdivisions", "region", "rotateVectorData"});
            if (rOptions.hasOwnProperty("angleTolerance"))
                o.mAngleToleranceDeg = rOptions["angleTolerance"].as<double>();
            if (rOptions.hasOwnProperty("subdivisions"))
                o.mSubdivisions = static_cast<std::int64_t>(rOptions["subdivisions"].as<double>());
            if (rOptions.hasOwnProperty("region"))
                o.mRegion = rOptions["region"].as<std::string>();
            if (rOptions.hasOwnProperty("rotateVectorData"))
                o.mRotateVectorData = rOptions["rotateVectorData"].as<bool>();
        }
        meshioplusplus::AutoAlignResult r = meshioplusplus::auto_align(val_to_mesh(rMesh), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("matrix", js_reg_matrix(r.mMatrix));
        out.set("mode", r.mMode);
        val pr = val::array(), se = val::array();
        for (std::size_t k = 0; k < 3; ++k) {
            pr.call<void>("push", r.mPrimary[k]);
            se.call<void>("push", r.mSecondary[k]);
        }
        out.set("primary", pr);
        out.set("secondary", se);
        out.set("share", r.mShare);
        out.set("faceShare", r.mFaceShare);
        out.set("axisShare", r.mAxisShare);
        out.set("openingArea", r.mOpeningArea);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief Normals of a point cloud by local plane fits. @p rOptions is
 * `{k, orientation, viewpoint, recordVariation}`, every key optional. See
 * operations/point_normals.hpp.
 */
val estimate_normals_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::PointNormalsOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("k"))
                options.mK = static_cast<std::int64_t>(rOptions["k"].as<double>());
            if (rOptions.hasOwnProperty("orientation"))
                options.mOrientation = meshioplusplus::normal_orientation_from_name(
                    rOptions["orientation"].as<std::string>());
            if (rOptions.hasOwnProperty("viewpoint")) {
                const std::vector<double> v =
                    emscripten::vecFromJSArray<double>(rOptions["viewpoint"]);
                if (v.size() != 3)
                    throw std::invalid_argument("estimateNormals: viewpoint takes three numbers");
                options.mViewpoint = {v[0], v[1], v[2]};
            }
            if (rOptions.hasOwnProperty("recordVariation"))
                options.mRecordVariation = rOptions["recordVariation"].as<bool>();
        }
        meshioplusplus::PointNormalsResult r =
            meshioplusplus::estimate_normals(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numDegenerate", static_cast<double>(r.mNumDegenerate));
        out.set("numComponents", static_cast<double>(r.mNumComponents));
        return out;
    });
}

/**
 * @brief Outlier removal and thinning of a point cloud. @p rOptions is
 * `{statisticalK, stdRatio, radius, minNeighbors, voxelSize, minDistance}`,
 * every key optional (a step is off at 0). Returns `{mesh, pointMap,
 * numRemoved, warnings}`: `pointMap` is an `Int32Array` of each output point's
 * 0-based input point. See operations/filter_points.hpp.
 */
val filter_points_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::PointFilterOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "filterPoints options",
                                {"statisticalK", "stdRatio", "radius", "minNeighbors", "voxelSize",
                                 "minDistance", "voxelMode"});
            if (rOptions.hasOwnProperty("statisticalK"))
                options.mStatisticalK =
                    static_cast<std::int64_t>(rOptions["statisticalK"].as<double>());
            if (rOptions.hasOwnProperty("stdRatio"))
                options.mStdRatio = rOptions["stdRatio"].as<double>();
            if (rOptions.hasOwnProperty("radius"))
                options.mRadius = rOptions["radius"].as<double>();
            if (rOptions.hasOwnProperty("minNeighbors"))
                options.mMinNeighbors =
                    static_cast<std::int64_t>(rOptions["minNeighbors"].as<double>());
            if (rOptions.hasOwnProperty("voxelSize"))
                options.mVoxelSize = rOptions["voxelSize"].as<double>();
            if (rOptions.hasOwnProperty("minDistance"))
                options.mMinDistance = rOptions["minDistance"].as<double>();
            if (rOptions.hasOwnProperty("voxelMode")) {
                const std::string vm = rOptions["voxelMode"].as<std::string>();
                if (vm == "nearest")
                    options.mVoxelMode = meshioplusplus::VoxelMode::Nearest;
                else if (vm == "average")
                    options.mVoxelMode = meshioplusplus::VoxelMode::Average;
                else
                    throw std::invalid_argument(
                        "meshio++: filterPoints: voxelMode must be 'nearest' or 'average'");
            }
        }
        meshioplusplus::PointFilterResult r =
            meshioplusplus::filter_points(val_to_mesh(rMeshObj), options);
        std::vector<std::int32_t> map(r.mPointMap.begin(), r.mPointMap.end());
        val removed = val::object();
        removed.set("statistical", static_cast<double>(r.mNumRemovedStatistical));
        removed.set("radius", static_cast<double>(r.mNumRemovedRadius));
        removed.set("voxel", static_cast<double>(r.mNumRemovedVoxel));
        removed.set("poisson", static_cast<double>(r.mNumRemovedPoisson));
        val warnings = val::array();
        for (std::size_t i = 0; i < r.mWarnings.size(); ++i)
            warnings.set(static_cast<unsigned>(i), r.mWarnings[i]);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("pointMap", int32_array_from(map.data(), map.size()));
        out.set("numRemoved", removed);
        out.set("warnings", warnings);
        return out;
    });
}

val subsample_points_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SubsamplePointsOptions options;
        if (rOptions.isUndefined() || rOptions.isNull())
            throw std::invalid_argument("meshio++: subsamplePoints: options with count required");
        check_settings_keys(
            rOptions, "subsamplePoints options",
            {"count", "method", "seed", "start", "bounds", "maxCells", "recordIds"});
        if (!rOptions.hasOwnProperty("count"))
            throw std::invalid_argument("meshio++: subsamplePoints: count is required");
        options.mCount = static_cast<std::int64_t>(rOptions["count"].as<double>());
        if (rOptions.hasOwnProperty("method")) {
            const std::string m = rOptions["method"].as<std::string>();
            if (m == "farthest")
                options.mMethod = meshioplusplus::SubsampleMethod::Farthest;
            else if (m == "grid")
                options.mMethod = meshioplusplus::SubsampleMethod::Grid;
            else if (m == "random")
                options.mMethod = meshioplusplus::SubsampleMethod::Random;
            else
                throw std::invalid_argument(
                    "meshio++: subsamplePoints: method must be 'farthest', 'grid' or 'random'");
        }
        if (rOptions.hasOwnProperty("seed"))
            options.mSeed = static_cast<std::int64_t>(rOptions["seed"].as<double>());
        if (rOptions.hasOwnProperty("start"))
            options.mStart = static_cast<std::int64_t>(rOptions["start"].as<double>());
        if (rOptions.hasOwnProperty("bounds") && !rOptions["bounds"].isNull() &&
            !rOptions["bounds"].isUndefined()) {
            const std::vector<double> b = js_flat_doubles(rOptions["bounds"]);
            if (b.size() != 6)
                throw std::invalid_argument("meshio++: subsamplePoints: bounds must have 6 values");
            options.mHasBounds = true;
            for (std::size_t k = 0; k < 6; ++k)
                options.mBounds[k] = b[k];
        }
        if (rOptions.hasOwnProperty("maxCells"))
            options.mMaxCells = static_cast<std::int64_t>(rOptions["maxCells"].as<double>());
        if (rOptions.hasOwnProperty("recordIds"))
            options.mRecordIds = rOptions["recordIds"].as<bool>();
        meshioplusplus::SubsamplePointsResult r =
            meshioplusplus::subsample_points(val_to_mesh(rMeshObj), options);
        std::vector<std::int32_t> map(r.mPointMap.begin(), r.mPointMap.end());
        val warnings = val::array();
        for (std::size_t i = 0; i < r.mWarnings.size(); ++i)
            warnings.set(static_cast<unsigned>(i), r.mWarnings[i]);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("pointMap", int32_array_from(map.data(), map.size()));
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief A triangle surface through an oriented point cloud. @p rOptions is
 * `{normals, k, cellSize, resolution, maxDistance, estimateNormals, normalsK,
 * maxCells, method, depth, pointWeight, samplesPerNode, radii}`, every key
 * optional. See operations/reconstruct_surface.hpp.
 */
val reconstruct_surface_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ReconstructSurfaceOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            const auto integer = [&](const char* pKey, std::int64_t& rOut) {
                if (rOptions.hasOwnProperty(pKey))
                    rOut = static_cast<std::int64_t>(rOptions[pKey].as<double>());
            };
            const auto number = [&](const char* pKey, double& rOut) {
                if (rOptions.hasOwnProperty(pKey))
                    rOut = rOptions[pKey].as<double>();
            };
            if (rOptions.hasOwnProperty("normals"))
                options.mNormalsName = rOptions["normals"].as<std::string>();
            integer("k", options.mK);
            number("cellSize", options.mCellSize);
            integer("resolution", options.mResolution);
            number("maxDistance", options.mMaxDistance);
            if (rOptions.hasOwnProperty("estimateNormals"))
                options.mEstimateNormals = rOptions["estimateNormals"].as<bool>();
            integer("normalsK", options.mNormalsK);
            integer("maxCells", options.mMaxCells);
            if (rOptions.hasOwnProperty("method"))
                options.mMethod = meshioplusplus::reconstruct_method_from_name(
                    rOptions["method"].as<std::string>());
            integer("depth", options.mDepth);
            number("pointWeight", options.mPointWeight);
            number("samplesPerNode", options.mSamplesPerNode);
            if (rOptions.hasOwnProperty("radii"))
                options.mRadii = js_flat_doubles(rOptions["radii"]);
        }
        meshioplusplus::ReconstructSurfaceResult r =
            meshioplusplus::reconstruct_surface(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numSamples", static_cast<double>(r.mNumSamples));
        out.set("spacing", r.mSpacing);
        out.set("cellSize", r.mCellSize);
        out.set("maxDistance", r.mMaxDistance);
        out.set("numLatticePoints", static_cast<double>(r.mNumLatticePoints));
        out.set("numUndefined", static_cast<double>(r.mNumUndefined));
        out.set("numTriangles", static_cast<double>(r.mNumTriangles));
        out.set("numComponents", static_cast<double>(r.mNumComponents));
        out.set("estimatedNormals", r.mEstimatedNormals);
        out.set("depth", static_cast<double>(r.mDepth));
        out.set("numLeaves", static_cast<double>(r.mNumLeaves));
        out.set("isoValue", r.mIsoValue);
        out.set("radii", float64_array_from(r.mRadii.data(), r.mRadii.size()));
        out.set("numUnused", static_cast<double>(r.mNumUnused));
        return out;
    });
}

/**
 * @brief Field-aligned quad remeshing (roadmap 7.7.3). @p rOptions is
 * `{targetFaces, backend, sharp, boundary, adaptive, dominant, seed, maxCells}`,
 * every key optional. The remeshers are installed programs run as separate
 * processes, which WebAssembly has none of: the call is refused naming them.
 * See operations/remesh_quads.hpp.
 */
val remesh_quads_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RemeshQuadsOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the remeshQuads options",
                                {"targetFaces", "backend", "sharp", "boundary", "adaptive",
                                 "dominant", "seed", "maxCells"});
            const auto flag = [&](const char* pKey, bool& rOut) {
                if (rOptions.hasOwnProperty(pKey))
                    rOut = rOptions[pKey].as<bool>();
            };
            if (rOptions.hasOwnProperty("targetFaces"))
                options.mTargetFaces =
                    static_cast<std::int64_t>(rOptions["targetFaces"].as<double>());
            if (rOptions.hasOwnProperty("backend"))
                options.mBackend = rOptions["backend"].as<std::string>();
            flag("sharp", options.mSharp);
            flag("boundary", options.mBoundary);
            flag("adaptive", options.mAdaptive);
            flag("dominant", options.mDominant);
            if (rOptions.hasOwnProperty("seed"))
                options.mSeed = static_cast<std::int32_t>(rOptions["seed"].as<double>());
            if (rOptions.hasOwnProperty("maxCells"))
                options.mMaxCells = static_cast<std::int64_t>(rOptions["maxCells"].as<double>());
        }
        meshioplusplus::RemeshQuadsResult r =
            meshioplusplus::remesh_quads(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numQuads", static_cast<double>(r.mNumQuads));
        out.set("numTriangles", static_cast<double>(r.mNumTriangles));
        out.set("numPoints", static_cast<double>(r.mNumPoints));
        out.set("minScaledJacobian", r.mMinScaledJacobian);
        out.set("meanScaledJacobian", r.mMeanScaledJacobian);
        out.set("hausdorffToSurface", r.mHausdorffToSurface);
        out.set("backend", r.mBackend);
        return out;
    });
}

/**
 * @brief The level-set cut options of cutLevelSet and cutQuadrature (doc/cut.md):
 * {levelSets, planes (flat, six per plane), selection, includeUncut, backend,
 * degree, triangulate, order, recordParentIds}.
 */
meshioplusplus::CutOptions cut_options_js(const val& rOptions, const char* pWhere) {
    meshioplusplus::CutOptions o;
    if (rOptions.isUndefined() || rOptions.isNull())
        return o;
    check_settings_keys(rOptions, pWhere,
                        {"levelSets", "planes", "selection", "includeUncut", "backend", "degree",
                         "triangulate", "order", "recordParentIds"});
    if (rOptions.hasOwnProperty("levelSets"))
        o.mLevelSets = emscripten::vecFromJSArray<std::string>(rOptions["levelSets"]);
    if (rOptions.hasOwnProperty("planes")) {
        const std::vector<double> flat = emscripten::vecFromJSArray<double>(rOptions["planes"]);
        if (flat.size() % 6 != 0)
            throw std::invalid_argument(
                "meshio++: cut: planes must hold six numbers per plane (origin, then normal)");
        for (std::size_t i = 0; i < flat.size(); i += 6) {
            meshioplusplus::CutPlane pl;
            pl.mOrigin = {flat[i], flat[i + 1], flat[i + 2]};
            pl.mNormal = {flat[i + 3], flat[i + 4], flat[i + 5]};
            o.mPlanes.push_back(pl);
        }
    }
    if (rOptions.hasOwnProperty("selection"))
        o.mSelection = rOptions["selection"].as<std::string>();
    if (rOptions.hasOwnProperty("includeUncut"))
        o.mIncludeUncut = rOptions["includeUncut"].as<bool>();
    if (rOptions.hasOwnProperty("backend"))
        o.mBackend = rOptions["backend"].as<std::string>();
    if (rOptions.hasOwnProperty("degree"))
        o.mDegree = static_cast<std::int32_t>(rOptions["degree"].as<double>());
    if (rOptions.hasOwnProperty("triangulate"))
        o.mTriangulate = rOptions["triangulate"].as<bool>();
    if (rOptions.hasOwnProperty("order"))
        o.mOrder = static_cast<std::int32_t>(rOptions["order"].as<double>());
    if (rOptions.hasOwnProperty("recordParentIds"))
        o.mRecordParentIds = rOptions["recordParentIds"].as<bool>();
    return o;
}

/**
 * @brief The part of a mesh that level sets select, through CutCells. Neither
 * WebAssembly artifact links CutCells yet, so this throws naming it there.
 * See operations/cut.hpp.
 */
val cut_level_set_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const meshioplusplus::CutOptions o = cut_options_js(rOptions, "the cutLevelSet options");
        meshioplusplus::CutLevelSetResult r =
            meshioplusplus::cut_level_set(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numCells", static_cast<double>(r.mNumCells));
        out.set("numCutCells", static_cast<double>(r.mNumCutCells));
        out.set("numUncutCells", static_cast<double>(r.mNumUncutCells));
        out.set("numPieces", static_cast<double>(r.mNumPieces));
        out.set("dimension", r.mDimension);
        out.set("measure", r.mMeasure);
        out.set("selection", r.mSelection);
        out.set("backend", r.mBackend);
        return out;
    });
}

/** @brief Quadrature rules on that part. See operations/cut.hpp. */
val cut_quadrature_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const meshioplusplus::CutOptions o = cut_options_js(rOptions, "the cutQuadrature options");
        meshioplusplus::CutQuadratureResult r =
            meshioplusplus::cut_quadrature(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numRules", static_cast<double>(r.mNumRules));
        out.set("numPoints", static_cast<double>(r.mNumPoints));
        out.set("sumWeights", r.mSumWeights);
        out.set("dimension", r.mDimension);
        out.set("selection", r.mSelection);
        out.set("backend", r.mBackend);
        return out;
    });
}

bool has_cutcells_js() {
    return meshioplusplus::cut_has_cutcells();
}

/**
 * @brief The convex hull of a mesh's points. @p rOptions is `{dimension}`
 * (optional: 2, 3, or 0 to decide). See operations/hull.hpp.
 */
val convex_hull_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ConvexHullOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull() && rOptions.hasOwnProperty("dimension"))
            options.mDimension = rOptions["dimension"].as<int>();
        meshioplusplus::ConvexHullResult r =
            meshioplusplus::convex_hull(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("dimension", r.mDimension);
        out.set("numVertices", static_cast<double>(r.mNumVertices));
        out.set("numFacets", static_cast<double>(r.mNumFacets));
        out.set("area", r.mArea);
        out.set("volume", r.mVolume);
        out.set("perimeter", r.mPerimeter);
        return out;
    });
}

/// The Delaunay triangulation of a mesh's points in the x, y plane.
val delaunay_2d_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::Delaunay2dOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the delaunay2d options",
                                {"maxSize", "minAngle", "alpha", "constraints", "maxPoints"});
            if (rOptions.hasOwnProperty("maxSize"))
                o.mMaxSize = rOptions["maxSize"].as<double>();
            if (rOptions.hasOwnProperty("minAngle"))
                o.mMinAngle = rOptions["minAngle"].as<double>();
            if (rOptions.hasOwnProperty("alpha"))
                o.mAlpha = rOptions["alpha"].as<double>();
            if (rOptions.hasOwnProperty("constraints"))
                o.mConstraints = rOptions["constraints"].as<bool>();
            if (rOptions.hasOwnProperty("maxPoints"))
                o.mMaxPoints = static_cast<std::int64_t>(rOptions["maxPoints"].as<double>());
        }
        meshioplusplus::Delaunay2dOptionsResult r =
            meshioplusplus::delaunay_2d(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numTriangles", static_cast<double>(r.mNumTriangles));
        out.set("numDuplicates", static_cast<double>(r.mNumDuplicates));
        out.set("numBoundary", static_cast<double>(r.mNumBoundary));
        out.set("numTrimmed", static_cast<double>(r.mNumTrimmed));
        out.set("numUnused", static_cast<double>(r.mNumUnused));
        out.set("numConstraintEdges", static_cast<double>(r.mNumConstraintEdges));
        out.set("numAdded", static_cast<double>(r.mNumAdded));
        out.set("numForced", static_cast<double>(r.mNumForced));
        out.set("numUnresolved", static_cast<double>(r.mNumUnresolved));
        out.set("leastAngle", r.mLeastAngle);
        out.set("longestEdge", r.mLongestEdge);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/** @brief Delaunay tetrahedra of a mesh's points (`delaunay3d`). See doc/hull.md. */
val delaunay_3d_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::Delaunay3dOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the delaunay3d options", {"alpha"});
            if (rOptions.hasOwnProperty("alpha"))
                o.mAlpha = rOptions["alpha"].as<double>();
        }
        meshioplusplus::Delaunay3dResult r = meshioplusplus::delaunay_3d(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numTetrahedra", static_cast<double>(r.mNumTetrahedra));
        out.set("numDuplicates", static_cast<double>(r.mNumDuplicates));
        out.set("numTrimmed", static_cast<double>(r.mNumTrimmed));
        out.set("numUnused", static_cast<double>(r.mNumUnused));
        out.set("numHullFacets", static_cast<double>(r.mNumHullFacets));
        out.set("numBoundaryFacets", static_cast<double>(r.mNumBoundaryFacets));
        out.set("numOpenEdges", static_cast<double>(r.mNumOpenEdges));
        out.set("numNonManifoldEdges", static_cast<double>(r.mNumNonManifoldEdges));
        out.set("volume", r.mVolume);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief Cylindrical / spherical components about an axis. @p rOptions is
 * `{system, axis, origin, reference, arrays, inverse, recordCoordinates}`,
 * every key optional. See operations/coordinates.hpp.
 */
val convert_coordinates_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::CoordinateOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("system"))
                options.mSystem = meshioplusplus::coordinate_system_from_name(
                    rOptions["system"].as<std::string>());
            const auto vec3 = [&](const char* pKey, std::array<double, 3>& rOut) {
                if (!rOptions.hasOwnProperty(pKey))
                    return;
                const std::vector<double> v = emscripten::vecFromJSArray<double>(rOptions[pKey]);
                if (v.size() != 3)
                    throw std::invalid_argument(std::string("convertCoordinates: ") + pKey +
                                                " takes three numbers");
                rOut = {v[0], v[1], v[2]};
            };
            vec3("axis", options.mAxis);
            vec3("origin", options.mOrigin);
            vec3("reference", options.mReference);
            if (rOptions.hasOwnProperty("arrays"))
                options.mArrays = emscripten::vecFromJSArray<std::string>(rOptions["arrays"]);
            if (rOptions.hasOwnProperty("inverse"))
                options.mInverse = rOptions["inverse"].as<bool>();
            if (rOptions.hasOwnProperty("recordCoordinates"))
                options.mRecordCoordinates = rOptions["recordCoordinates"].as<bool>();
            if (rOptions.hasOwnProperty("targetCrs"))
                options.mTargetCrs = rOptions["targetCrs"].as<std::string>();
        }
        meshioplusplus::CoordinateResult r =
            meshioplusplus::convert_coordinates(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numArrays", static_cast<double>(r.mNumArrays));
        out.set("numSingular", static_cast<double>(r.mNumSingular));
        return out;
    });
}

/**
 * @brief Geodesic distance by the heat method. @p rOptions is `{sourceRegion,
 * timeFactor, tolerance, maxIterations}`, every key optional. See
 * operations/geodesic.hpp.
 */
val geodesic_distance_js(const val& rMeshObj, const val& rSources, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::GeodesicOptions options;
        for (const double id : emscripten::vecFromJSArray<double>(rSources))
            options.mSources.push_back(static_cast<std::int64_t>(id));
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("sourceRegion"))
                options.mSourceRegion = rOptions["sourceRegion"].as<std::string>();
            if (rOptions.hasOwnProperty("timeFactor"))
                options.mTimeFactor = rOptions["timeFactor"].as<double>();
            if (rOptions.hasOwnProperty("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("maxIterations"))
                options.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxIterations"].as<double>());
            if (rOptions.hasOwnProperty("intrinsicDelaunay"))
                options.mIntrinsicDelaunay = rOptions["intrinsicDelaunay"].as<bool>();
        }
        meshioplusplus::GeodesicResult r =
            meshioplusplus::geodesic_distance(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numSources", static_cast<double>(r.mNumSources));
        out.set("numUnreached", static_cast<double>(r.mNumUnreached));
        out.set("numDegenerate", static_cast<double>(r.mNumDegenerate));
        out.set("maxDistance", r.mMaxDistance);
        out.set("timeStep", r.mTimeStep);
        out.set("heatIterations", static_cast<double>(r.mHeatIterations));
        out.set("poissonIterations", static_cast<double>(r.mPoissonIterations));
        out.set("converged", r.mConverged);
        return out;
    });
}

/**
 * @brief A UV atlas of a triangle surface. @p rOptions is `{padding, maxDepth,
 * maxStretch, method, slimIterations, packMethod}`, every key optional. See
 * operations/parameterize.hpp.
 */
val parameterize_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ParameterizeOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("padding"))
                options.mPadding = rOptions["padding"].as<double>();
            if (rOptions.hasOwnProperty("maxDepth"))
                options.mMaxDepth = static_cast<std::int64_t>(rOptions["maxDepth"].as<double>());
            if (rOptions.hasOwnProperty("maxStretch"))
                options.mMaxStretch = rOptions["maxStretch"].as<double>();
            if (rOptions.hasOwnProperty("method"))
                options.mMethod = meshioplusplus::parameterize_method_from_name(
                    rOptions["method"].as<std::string>());
            if (rOptions.hasOwnProperty("slimIterations"))
                options.mSlimIterations =
                    static_cast<std::int64_t>(rOptions["slimIterations"].as<double>());
            if (rOptions.hasOwnProperty("packMethod"))
                options.mPackMethod =
                    meshioplusplus::pack_method_from_name(rOptions["packMethod"].as<std::string>());
        }
        meshioplusplus::ParameterizeResult r =
            meshioplusplus::parameterize(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numCharts", static_cast<double>(r.mNumCharts));
        out.set("numFlipped", static_cast<double>(r.mNumFlipped));
        out.set("stretch", r.mStretch);
        out.set("packingEfficiency", r.mPackingEfficiency);
        out.set("numSeamPoints", static_cast<double>(r.mNumSeamPoints));
        out.set("distortion", r.mDistortion);
        return out;
    });
}

/**
 * @brief As-rigid-as-possible deformation. @p rOptions is `{handlePoints,
 * handlePositions, handleArray, fixedRegion, fixedPoints, maxIterations,
 * tolerance, spokesAndRims}`. See operations/deform_arap.hpp.
 */
val deform_arap_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ArapOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            if (rOptions.hasOwnProperty("handlePoints"))
                options.mHandlePoints = val_to_int64_ids(rOptions["handlePoints"]);
            if (rOptions.hasOwnProperty("handlePositions"))
                options.mHandlePositions = js_flat_doubles(rOptions["handlePositions"]);
            if (rOptions.hasOwnProperty("handleArray"))
                options.mHandleArray = rOptions["handleArray"].as<std::string>();
            if (rOptions.hasOwnProperty("fixedRegion"))
                options.mFixedRegion = rOptions["fixedRegion"].as<std::string>();
            if (rOptions.hasOwnProperty("fixedPoints"))
                options.mFixedPoints = val_to_int64_ids(rOptions["fixedPoints"]);
            if (rOptions.hasOwnProperty("maxIterations"))
                options.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxIterations"].as<double>());
            if (rOptions.hasOwnProperty("tolerance"))
                options.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("spokesAndRims"))
                options.mSpokesAndRims = rOptions["spokesAndRims"].as<bool>();
        }
        const meshioplusplus::ArapResult r =
            meshioplusplus::deform_arap(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numNodesMoved", static_cast<double>(r.mNumNodesMoved));
        out.set("maxDisplacement", r.mMaxDisplacement);
        out.set("numInverted", static_cast<double>(r.mNumInverted));
        out.set("numHandles", static_cast<double>(r.mNumHandles));
        out.set("numFixed", static_cast<double>(r.mNumFixed));
        out.set("numFree", static_cast<double>(r.mNumFree));
        out.set("iterations", static_cast<double>(r.mIterations));
        out.set("converged", r.mConverged);
        out.set("energy", r.mEnergy);
        return out;
    });
}

/**
 * @brief A mesh carried along from a cage to its deformed twin. @p rOptions is
 * `{coordinates}`. See operations/deform_cage.hpp.
 */
val deform_cage_js(const val& rMeshObj, const val& rCage, const val& rCageDeformed,
                   const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::CageOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull() && rOptions.hasOwnProperty("coordinates"))
            options.mCoordinates = meshioplusplus::cage_coordinates_from_name(
                rOptions["coordinates"].as<std::string>());
        const meshioplusplus::CageResult r = meshioplusplus::deform_cage(
            val_to_mesh(rMeshObj), val_to_mesh(rCage), val_to_mesh(rCageDeformed), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numNodesMoved", static_cast<double>(r.mNumNodesMoved));
        out.set("maxDisplacement", r.mMaxDisplacement);
        out.set("numInverted", static_cast<double>(r.mNumInverted));
        out.set("numOutside", static_cast<double>(r.mNumOutside));
        return out;
    });
}

val optimize_volume_js(const val& rMeshObj, double maxIterations, bool relocate, bool flip,
                       bool preserveBoundary, double minImprovement, const std::string& rObjective,
                       double maxRingSize, bool insertVertices, bool reconnect,
                       double improveBelow) {
    return with_js_errors([&]() -> val {
        meshioplusplus::OptimizeVolumeOptions options;
        options.mObjective = meshioplusplus::optimize_volume_objective_from_name(rObjective);
        options.mMaxRingSize = static_cast<std::int32_t>(maxRingSize);
        options.mMaxIterations = static_cast<int>(maxIterations);
        options.mRelocate = relocate;
        options.mFlip = flip;
        options.mPreserveBoundary = preserveBoundary;
        options.mMinImprovement = minImprovement;
        options.mInsertVertices = insertVertices;
        options.mReconnect = reconnect;
        options.mImproveBelow = improveBelow;
        meshioplusplus::OptimizeVolumeResult r =
            meshioplusplus::optimize_volume(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numFlips", static_cast<double>(r.mNumFlips));
        out.set("num23Flips", static_cast<double>(r.mNum23Flips));
        out.set("num32Flips", static_cast<double>(r.mNum32Flips));
        out.set("numVerticesMoved", static_cast<double>(r.mNumVerticesMoved));
        out.set("numTets", static_cast<double>(r.mNumTets));
        out.set("minQualityBefore", r.mMinQualityBefore);
        out.set("minQualityAfter", r.mMinQualityAfter);
        out.set("numEdgeRemovals", static_cast<double>(r.mNumEdgeRemovals));
        out.set("numMultiFaceRemovals", static_cast<double>(r.mNumMultiFaceRemovals));
        out.set("numWorstSmoothed", static_cast<double>(r.mNumWorstSmoothed));
        out.set("minDihedralBefore", r.mMinDihedralBefore);
        out.set("minDihedralAfter", r.mMinDihedralAfter);
        out.set("numInserted", static_cast<double>(r.mNumInserted));
        out.set("numReconnected", static_cast<double>(r.mNumReconnected));
        return out;
    });
}

/**
 * @brief Size-field tetrahedral remeshing (`adaptVolume`): collapse, split,
 * swap and smooth to a graded isotropic size field under a boundary Hausdorff
 * bound. Every option is optional, camelCase. See doc/adapt_volume.md.
 */
val adapt_volume_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::AdaptVolumeOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            const auto number = [&](const char* pKey, double& rOut) {
                if (rOptions.hasOwnProperty(pKey))
                    rOut = rOptions[pKey].as<double>();
            };
            const auto flag = [&](const char* pKey, bool& rOut) {
                if (rOptions.hasOwnProperty(pKey))
                    rOut = rOptions[pKey].as<bool>();
            };
            number("hmin", options.mHmin);
            number("hmax", options.mHmax);
            number("hgrad", options.mHgrad);
            number("hausd", options.mHausd);
            flag("hausdRelative", options.mHausdRelative);
            if (rOptions.hasOwnProperty("sizeArray"))
                options.mSizeArray = rOptions["sizeArray"].as<std::string>();
            flag("curvatureSizing", options.mCurvatureSizing);
            number("featureAngle", options.mFeatureAngle);
            number("cornerAngle", options.mCornerAngle);
            number("maxNormalDeviation", options.mMaxNormalDeviation);
            flag("preserveBoundary", options.mPreserveBoundary);
            flag("preserveFeatures", options.mPreserveFeatures);
            if (rOptions.hasOwnProperty("qualityMetric"))
                options.mQualityMetric = meshioplusplus::adapt_volume_quality_from_name(
                    rOptions["qualityMetric"].as<std::string>());
            number("qualityMin", options.mQualityMin);
            if (rOptions.hasOwnProperty("maxIterations"))
                options.mMaxIterations = static_cast<int>(rOptions["maxIterations"].as<double>());
            number("targetMinDihedral", options.mTargetMinDihedral);
            flag("collapse", options.mEnableCollapse);
            flag("split", options.mEnableSplit);
            flag("swap", options.mEnableSwap);
            flag("smooth", options.mEnableSmooth);
            flag("insertVertices", options.mInsertVertices);
            flag("reconnect", options.mReconnect);
            number("improveBelow", options.mImproveBelow);
            if (rOptions.hasOwnProperty("boundarySizing"))
                options.mBoundarySizing = meshioplusplus::adapt_volume_boundary_sizing_from_name(
                    rOptions["boundarySizing"].as<std::string>());
        }
        meshioplusplus::AdaptVolumeResult r =
            meshioplusplus::adapt_volume(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numTetsBefore", static_cast<double>(r.mNumTetsBefore));
        out.set("numTetsAfter", static_cast<double>(r.mNumTetsAfter));
        out.set("numPointsBefore", static_cast<double>(r.mNumPointsBefore));
        out.set("numPointsAfter", static_cast<double>(r.mNumPointsAfter));
        out.set("numCollapsed", static_cast<double>(r.mNumCollapsed));
        out.set("numSplit", static_cast<double>(r.mNumSplit));
        out.set("numSwapped", static_cast<double>(r.mNumSwapped));
        out.set("numSmoothed", static_cast<double>(r.mNumSmoothed));
        out.set("numRejectedByLink", static_cast<double>(r.mNumRejectedByLink));
        out.set("numRejectedByInversion", static_cast<double>(r.mNumRejectedByInversion));
        out.set("numRejectedByQuality", static_cast<double>(r.mNumRejectedByQuality));
        out.set("numRejectedByLength", static_cast<double>(r.mNumRejectedByLength));
        out.set("numRejectedByClass", static_cast<double>(r.mNumRejectedByClass));
        out.set("numRejectedByHausdorff", static_cast<double>(r.mNumRejectedByHausdorff));
        out.set("numRejectedByNormal", static_cast<double>(r.mNumRejectedByNormal));
        out.set("minDihedralBefore", r.mMinDihedralBefore);
        out.set("minDihedralAfter", r.mMinDihedralAfter);
        out.set("maxDihedralBefore", r.mMaxDihedralBefore);
        out.set("maxDihedralAfter", r.mMaxDihedralAfter);
        out.set("meanQualityBefore", r.mMeanQualityBefore);
        out.set("meanQualityAfter", r.mMeanQualityAfter);
        out.set("maxBoundaryDeviation", r.mMaxBoundaryDeviation);
        out.set("hmin", r.mHmin);
        out.set("hmax", r.mHmax);
        out.set("hausd", r.mHausd);
        out.set("volumeBefore", r.mVolumeBefore);
        out.set("volumeAfter", r.mVolumeAfter);
        out.set("numCorners", static_cast<double>(r.mNumCorners));
        out.set("numRidgeVertices", static_cast<double>(r.mNumRidgeVertices));
        out.set("numChains", static_cast<double>(r.mNumChains));
        out.set("numPatches", static_cast<double>(r.mNumPatches));
        out.set("iterations", static_cast<double>(r.mIterations));
        out.set("numInserted", static_cast<double>(r.mNumInserted));
        out.set("numReconnected", static_cast<double>(r.mNumReconnected));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief Surface remeshing to a graded size field within a distance
 * (`adaptSurface`). Every option is optional, camelCase; an unknown key is an
 * error. See doc/adapt_surface.md.
 */
val adapt_surface_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::AdaptSurfaceOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the adaptSurface options",
                {"hmin", "hmax", "hgrad", "hausd", "hausdRelative", "sizeArray", "sizing",
                 "minAngle", "featureAngle", "cornerAngle", "maxNormalDeviation",
                 "preserveBoundary", "preserveFeatures", "maxIterations", "collapse", "split",
                 "swap", "smooth", "avoidIntersections"});
            const auto has = [&](const char* pKey) { return rOptions.hasOwnProperty(pKey); };
            if (has("hmin"))
                o.mHmin = rOptions["hmin"].as<double>();
            if (has("hmax"))
                o.mHmax = rOptions["hmax"].as<double>();
            if (has("hgrad"))
                o.mHgrad = rOptions["hgrad"].as<double>();
            if (has("hausd"))
                o.mHausd = rOptions["hausd"].as<double>();
            if (has("hausdRelative"))
                o.mHausdRelative = rOptions["hausdRelative"].as<bool>();
            if (has("sizeArray"))
                o.mSizeArray = rOptions["sizeArray"].as<std::string>();
            if (has("sizing"))
                o.mSizing = meshioplusplus::adapt_surface_sizing_from_name(
                    rOptions["sizing"].as<std::string>());
            if (has("minAngle"))
                o.mMinAngle = rOptions["minAngle"].as<double>();
            if (has("featureAngle"))
                o.mFeatureAngle = rOptions["featureAngle"].as<double>();
            if (has("cornerAngle"))
                o.mCornerAngle = rOptions["cornerAngle"].as<double>();
            if (has("maxNormalDeviation"))
                o.mMaxNormalDeviation = rOptions["maxNormalDeviation"].as<double>();
            if (has("preserveBoundary"))
                o.mPreserveBoundary = rOptions["preserveBoundary"].as<bool>();
            if (has("preserveFeatures"))
                o.mPreserveFeatures = rOptions["preserveFeatures"].as<bool>();
            if (has("maxIterations"))
                o.mMaxIterations = static_cast<int>(rOptions["maxIterations"].as<double>());
            if (has("collapse"))
                o.mEnableCollapse = rOptions["collapse"].as<bool>();
            if (has("split"))
                o.mEnableSplit = rOptions["split"].as<bool>();
            if (has("swap"))
                o.mEnableSwap = rOptions["swap"].as<bool>();
            if (has("smooth"))
                o.mEnableSmooth = rOptions["smooth"].as<bool>();
            if (has("avoidIntersections"))
                o.mAvoidIntersections = rOptions["avoidIntersections"].as<bool>();
        }
        meshioplusplus::AdaptSurfaceResult r =
            meshioplusplus::adapt_surface(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numTrianglesBefore", static_cast<double>(r.mNumTrianglesBefore));
        out.set("numTrianglesAfter", static_cast<double>(r.mNumTrianglesAfter));
        out.set("numPointsBefore", static_cast<double>(r.mNumPointsBefore));
        out.set("numPointsAfter", static_cast<double>(r.mNumPointsAfter));
        out.set("numCollapsed", static_cast<double>(r.mNumCollapsed));
        out.set("numSplit", static_cast<double>(r.mNumSplit));
        out.set("numSwapped", static_cast<double>(r.mNumSwapped));
        out.set("numSmoothed", static_cast<double>(r.mNumSmoothed));
        out.set("numRejectedByLink", static_cast<double>(r.mNumRejectedByLink));
        out.set("numRejectedByInversion", static_cast<double>(r.mNumRejectedByInversion));
        out.set("numRejectedByQuality", static_cast<double>(r.mNumRejectedByQuality));
        out.set("numRejectedByLength", static_cast<double>(r.mNumRejectedByLength));
        out.set("numRejectedByClass", static_cast<double>(r.mNumRejectedByClass));
        out.set("numRejectedByHausdorff", static_cast<double>(r.mNumRejectedByHausdorff));
        out.set("numRejectedByNormal", static_cast<double>(r.mNumRejectedByNormal));
        out.set("numRejectedByIntersection", static_cast<double>(r.mNumRejectedByIntersection));
        out.set("minAngleBefore", r.mMinAngleBefore);
        out.set("minAngleAfter", r.mMinAngleAfter);
        out.set("maxAngleBefore", r.mMaxAngleBefore);
        out.set("maxAngleAfter", r.mMaxAngleAfter);
        out.set("meanMinAngleBefore", r.mMeanMinAngleBefore);
        out.set("meanMinAngleAfter", r.mMeanMinAngleAfter);
        out.set("numBelowMinAngle", static_cast<double>(r.mNumBelowMinAngle));
        out.set("numBelowAtSharpCorners", static_cast<double>(r.mNumBelowAtSharpCorners));
        out.set("maxDeviation", r.mMaxDeviation);
        out.set("hmin", r.mHmin);
        out.set("hmax", r.mHmax);
        out.set("hausd", r.mHausd);
        out.set("areaBefore", r.mAreaBefore);
        out.set("areaAfter", r.mAreaAfter);
        out.set("numCorners", static_cast<double>(r.mNumCorners));
        out.set("numRidgeVertices", static_cast<double>(r.mNumRidgeVertices));
        out.set("numChains", static_cast<double>(r.mNumChains));
        out.set("numPatches", static_cast<double>(r.mNumPatches));
        out.set("iterations", static_cast<double>(r.mIterations));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/**
 * @brief Split a mesh into pieces (by "type" / "component" / "region"|"tag").
 * Returns a JS array of `{key, mesh}` objects, plus `pointMap`/`cellMaps` per
 * piece when `returnMaps` is set. `tagName` selects the integer cell_data for
 * the tag criterion (empty = auto-detect).
 */
val split_js(const val& rMeshObj, const std::string& rBy, const std::string& rTagName,
             bool returnMaps) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SplitResult r = meshioplusplus::split(
            val_to_mesh(rMeshObj), meshioplusplus::split_by_from_name(rBy), rTagName);
        val out = val::array();
        for (meshioplusplus::SplitPiece& p : r.mPieces) {
            val piece = val::object();
            piece.set("key", p.mKey);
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

/**
 * @brief Polyhedrally refine a mesh: one polyhedral child per face of every
 * eligible 3D cell, connected to a new interior point. Needs no per-type
 * template table -- tabulated types (reduced to corners for a quadratic
 * variant) and existing polyhedron blocks are handled uniformly.
 * Automatically conforming, unlike `refine`. Returns the subdivided mesh (use
 * `recordParentIds` for the `subdivide:parent_cell` cell_data instead), or
 * `{mesh, cellMaps}` when `returnMaps` is set -- there is no point map at
 * all, unlike `convertCells`, since subdivide never prunes or renumbers an
 * original point.
 */
val subdivide_js(const val& rMeshObj, bool recordParentIds, bool returnMaps) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SubdivideOptions options;
        options.mRecordParentIds = recordParentIds;
        meshioplusplus::SubdivideResult r =
            meshioplusplus::subdivide(val_to_mesh(rMeshObj), options);
        if (!returnMaps)
            return mesh_to_val(r.mMesh);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("cellMaps", cell_maps_to_val(r.mCellMaps));
        return out;
    });
}

/**
 * @brief Polyhedrally coarsen a mesh: merge groups of cells into single
 * larger polyhedral cells via greedy seed-and-grow over the shared-face
 * dual. Non-volume blocks pass through unchanged; points are never pruned or
 * renumbered (`clean(mesh, ..., true)` is the follow-up for a minimal point
 * set). Returns the coarsened mesh, or `{mesh, cellMap}` when `returnMaps` is
 * set -- `cellMap` is a single **flat** array (global input cell index ->
 * global output cell index), unlike the other ops' per-block `cellMaps`,
 * since an output cell's index depends on which group it joined, not which
 * input block it came from, plus `numFacesMerged` and `numRejected`.
 * `options` is an optional `{mergeCoplanarFaces, coplanarAngle,
 * minSphericity}` (see doc/agglomerate.md).
 */
val agglomerate_js(const val& rMeshObj, int targetGroupSize, bool returnMaps, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::AgglomerateOptions options;
        options.mTargetGroupSize = static_cast<std::size_t>(targetGroupSize);
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the agglomerate options",
                                {"mergeCoplanarFaces", "coplanarAngle", "minSphericity"});
            if (!rOptions["mergeCoplanarFaces"].isUndefined())
                options.mMergeCoplanarFaces = rOptions["mergeCoplanarFaces"].as<bool>();
            if (!rOptions["coplanarAngle"].isUndefined())
                options.mCoplanarAngleDeg = rOptions["coplanarAngle"].as<double>();
            if (!rOptions["minSphericity"].isUndefined())
                options.mMinSphericity = rOptions["minSphericity"].as<double>();
        }
        meshioplusplus::AgglomerateResult r =
            meshioplusplus::agglomerate(val_to_mesh(rMeshObj), options);
        if (!returnMaps)
            return mesh_to_val(r.mMesh);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("cellMap", ndarray_to_int32_array(r.mCellMap));
        out.set("numFacesMerged", static_cast<double>(r.mNumFacesMerged));
        out.set("numRejected", static_cast<double>(r.mNumRejected));
        return out;
    });
}

/**
 * @brief Convert a tetrahedral mesh into its polyhedral (median) dual: one
 * polyhedron per vertex (see doc/tet_poly.md). `options` is an optional
 * `{featureAngle, pointDataToCellData, recordVertexIds, dual, collapseEdges}`.
 * Returns the dual mesh, or `{mesh, vertexMap, numNewPoints, numBoundaryFaces,
 * numSplitVertices, numParts, numNonConvex, numCollapsedEdges, maxTiltDeg}` when `returnMaps` is
 * set -- `vertexMap` is a single flat array, output global cell -> input vertex (0-based).
 */
val tet_to_poly_js(const val& rMeshObj, const val& rOptions, bool returnMaps) {
    return with_js_errors([&]() -> val {
        meshioplusplus::TetToPolyOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the tetToPoly options",
                                {"featureAngle", "pointDataToCellData", "recordVertexIds", "dual",
                                 "collapseEdges"});
            if (!rOptions["featureAngle"].isUndefined())
                options.mFeatureAngleDeg = rOptions["featureAngle"].as<double>();
            if (!rOptions["pointDataToCellData"].isUndefined())
                options.mPointDataToCellData = rOptions["pointDataToCellData"].as<bool>();
            if (!rOptions["recordVertexIds"].isUndefined())
                options.mRecordVertexIds = rOptions["recordVertexIds"].as<bool>();
            if (!rOptions["dual"].isUndefined())
                options.mDual =
                    meshioplusplus::tet_to_poly_dual_from_name(rOptions["dual"].as<std::string>());
            if (!rOptions["collapseEdges"].isUndefined())
                options.mCollapseEdges = rOptions["collapseEdges"].as<double>();
        }
        meshioplusplus::TetToPolyResult r =
            meshioplusplus::tet_to_poly(val_to_mesh(rMeshObj), options);
        if (!returnMaps)
            return mesh_to_val(r.mMesh);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("vertexMap", ndarray_to_int32_array(r.mVertexMap));
        out.set("numNewPoints", static_cast<double>(r.mNumNewPoints));
        out.set("numBoundaryFaces", static_cast<double>(r.mNumBoundaryFaces));
        out.set("numSplitVertices", static_cast<double>(r.mNumSplitVertices));
        out.set("numParts", static_cast<double>(r.mNumParts));
        out.set("numNonConvex", static_cast<double>(r.mNumNonConvex));
        out.set("numCollapsedEdges", static_cast<double>(r.mNumCollapsedEdges));
        out.set("maxTiltDeg", r.mMaxTiltDeg);
        return out;
    });
}

/**
 * @brief Decompose a polyhedral (or mixed) mesh into tetrahedra:
 * `convertCells(mesh, "simplexify")`, except that a polyhedron that already is
 * a tetrahedron becomes that one tetra. Returns the mesh, or `{mesh,
 * pointMap, cellMaps, numExactTets, numFannedCells}` when `returnMaps` is set.
 */
val poly_to_tet_js(const val& rMeshObj, bool recordParentIds, bool returnMaps) {
    return with_js_errors([&]() -> val {
        meshioplusplus::PolyToTetOptions options;
        options.mRecordParentIds = recordParentIds;
        meshioplusplus::PolyToTetResult r =
            meshioplusplus::poly_to_tet(val_to_mesh(rMeshObj), options);
        if (!returnMaps)
            return mesh_to_val(r.mMesh);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("pointMap", ndarray_to_int32_array(r.mPointMap));
        out.set("cellMaps", cell_maps_to_val(r.mCellMaps));
        out.set("numExactTets", static_cast<double>(r.mNumExactTets));
        out.set("numFannedCells", static_cast<double>(r.mNumFannedCells));
        return out;
    });
}

/**
 * @brief Refine a mesh, subdividing cells into same-type children (line -> 2,
 * triangle -> 4, quad -> 4, tetra -> 8, wedge -> 8, hexahedron -> 8). Returns
 * the refined mesh (use `recordParentIds` for the `refine:parent_cell`
 * cell_data instead), or `{mesh, pointMap, cellMaps}` when `returnMaps` is
 * set.
 *
 * `options` is an optional object selecting a SUBSET of the cells to refine —
 * `{cells, region, array/op/value, closure, recordLevels, recordHierarchy}`,
 * at most one selector — in which case the hanging nodes that leaves are
 * resolved by the closure and the output is still conforming. Omit it to
 * refine every cell.
 *
 * `recordHierarchy` attaches the `refine:cell_id`/`refine:parent_id`
 * cell_data arrays -- the persistent parent/child hierarchy a multigrid
 * caller resolves across the sequence of meshes it keeps. Also forces
 * `refine:entity` to be attached even when the closure leaves no hanging
 * node, since it already records the coarse corners each new fine node is
 * the mean of -- the multigrid prolongation weights.
 */
val refine_js(const val& rMeshObj, int levels, bool recordParentIds, const val& rOptions,
              bool returnMaps) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RefineOptions options;
        options.mLevels = levels;
        options.mRecordParentIds = recordParentIds;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            const auto text = [&rOptions](const char* key, const char* fallback) {
                val v = rOptions[key];
                return v.isUndefined() || v.isNull() ? std::string(fallback) : v.as<std::string>();
            };
            val cells = rOptions["cells"];
            if (!cells.isUndefined() && !cells.isNull()) {
                const unsigned n = cells["length"].as<unsigned>();
                options.mCells.reserve(n);
                for (unsigned i = 0; i < n; ++i)
                    options.mCells.push_back(static_cast<std::int64_t>(cells[i].as<double>()));
            }
            options.mRegion = text("region", "");
            options.mPredicateArray = text("array", "");
            if (!options.mPredicateArray.empty()) {
                options.mPredicateOp =
                    meshioplusplus::refine_compare_from_name(text("compare", "<"));
                val value = rOptions["value"];
                options.mPredicateValue =
                    value.isUndefined() || value.isNull() ? 0.0 : value.as<double>();
            }
            options.mClosure = meshioplusplus::refine_closure_from_name(text("closure", ""));
            val levels_flag = rOptions["recordLevels"];
            options.mRecordLevels =
                !levels_flag.isUndefined() && !levels_flag.isNull() && levels_flag.as<bool>();
            val hierarchy_flag = rOptions["recordHierarchy"];
            options.mRecordHierarchy = !hierarchy_flag.isUndefined() && !hierarchy_flag.isNull() &&
                                       hierarchy_flag.as<bool>();
            val undo_flag = rOptions["undoGreenFirst"];
            options.mUndoGreenFirst =
                !undo_flag.isUndefined() && !undo_flag.isNull() && undo_flag.as<bool>();
        }
        meshioplusplus::RefineResult r = meshioplusplus::refine(val_to_mesh(rMeshObj), options);
        if (!returnMaps)
            return mesh_to_val(r.mMesh);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("pointMap", ndarray_to_int32_array(r.mPointMap));
        out.set("cellMaps", cell_maps_to_val(r.mCellMaps));
        return out;
    });
}

/**
 * @brief Decimate a SURFACE mesh by quadric-error-metric edge collapse — the
 * resolution-reducing inverse of `refine`. Exactly one of `ratio` (fraction of
 * faces to keep, in (0, 1]), `targetFaces` and `maxError` must be non-negative.
 * `frozen` is an optional array of 0-based point ids to pin outright. Returns
 * an object `{mesh, facesRemoved, pointsRemoved, collapsesRejected,
 * maxErrorApplied}`, plus `pointMap`/`cellMaps` when `returnMaps` is set.
 * `rBounded` is `{maxDeviation, coverage, maxFaces}` (roadmap 7.8.5), adding
 * `deviation`, `deviationMet` and `rounds` when either bound is set.
 */
val decimate_js(const val& rMeshObj, double ratio, double targetFaces, double maxError,
                const std::string& rPlacement, bool preserveBoundary, bool preserveFeatures,
                double featureAngle, const val& rFrozen, bool returnMaps, const val& rBounded) {
    return with_js_errors([&]() -> val {
        Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::DecimateOptions options;
        // Roadmap 7.8.5: `{maxDeviation, coverage, maxFaces}`.
        if (!rBounded.isUndefined() && !rBounded.isNull()) {
            check_settings_keys(rBounded, "the decimate bounds",
                                {"maxDeviation", "coverage", "maxFaces"});
            if (rBounded.hasOwnProperty("maxDeviation"))
                options.mMaxDeviation = rBounded["maxDeviation"].as<double>();
            if (rBounded.hasOwnProperty("coverage"))
                options.mCoverage = rBounded["coverage"].as<double>();
            if (rBounded.hasOwnProperty("maxFaces"))
                options.mMaxFaces = static_cast<std::int64_t>(rBounded["maxFaces"].as<double>());
        }
        options.mTargetRatio = ratio;
        options.mTargetFaces = targetFaces < 0.0 ? static_cast<std::int64_t>(-1)
                                                 : static_cast<std::int64_t>(targetFaces);
        options.mMaxError = maxError;
        options.mPlacement = meshioplusplus::decimate_placement_from_name(rPlacement);
        options.mPreserveBoundary = preserveBoundary;
        options.mPreserveFeatures = preserveFeatures;
        options.mFeatureAngleDeg = featureAngle;
        options.mFrozen = frozen_mask_from_val(rFrozen, mesh.NumPoints(), "decimate");
        meshioplusplus::DecimateResult r = meshioplusplus::decimate(std::move(mesh), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("facesRemoved", static_cast<double>(r.mFacesRemoved));
        out.set("pointsRemoved", static_cast<double>(r.mPointsRemoved));
        out.set("collapsesRejected", static_cast<double>(r.mCollapsesRejected));
        out.set("maxErrorApplied", r.mMaxErrorApplied);
        if (options.mMaxDeviation >= 0.0 || options.mMaxFaces >= 0) {
            out.set("deviation", r.mDeviation);
            out.set("deviationMet", r.mDeviationMet);
            out.set("rounds", static_cast<double>(r.mRounds));
        }
        if (returnMaps) {
            out.set("pointMap", ndarray_to_int32_array(r.mPointMap));
            out.set("cellMaps", cell_maps_to_val(r.mCellMaps));
        }
        return out;
    });
}

/**
 * @brief Decimate a tetrahedral VOLUME mesh by quadric-error-metric tet-edge
 * collapse. Exactly one of `ratio`, `targetCells` and `maxError` must be
 * non-negative. `frozen` is an optional array of 0-based point ids to pin
 * outright. Returns an object `{mesh, tetsRemoved, pointsRemoved,
 * collapsesRejected, maxErrorApplied}`, plus `pointMap`/`cellMaps` when
 * `returnMaps` is set.
 */
val decimate_volume_js(const val& rMeshObj, double ratio, double targetCells, double maxError,
                       const std::string& rPlacement, bool preserveBoundary, bool preserveFeatures,
                       double featureAngle, const val& rFrozen, bool returnMaps) {
    return with_js_errors([&]() -> val {
        Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::DecimateVolumeOptions options;
        options.mTargetRatio = ratio;
        options.mTargetCells = targetCells < 0.0 ? static_cast<std::int64_t>(-1)
                                                 : static_cast<std::int64_t>(targetCells);
        options.mMaxError = maxError;
        options.mPlacement = meshioplusplus::decimate_placement_from_name(rPlacement);
        options.mPreserveBoundary = preserveBoundary;
        options.mPreserveFeatures = preserveFeatures;
        options.mFeatureAngleDeg = featureAngle;
        options.mFrozen = frozen_mask_from_val(rFrozen, mesh.NumPoints(), "decimateVolume");
        meshioplusplus::DecimateVolumeResult r =
            meshioplusplus::decimate_volume(std::move(mesh), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("tetsRemoved", static_cast<double>(r.mTetsRemoved));
        out.set("pointsRemoved", static_cast<double>(r.mPointsRemoved));
        out.set("collapsesRejected", static_cast<double>(r.mCollapsesRejected));
        out.set("maxErrorApplied", r.mMaxErrorApplied);
        if (returnMaps) {
            out.set("pointMap", ndarray_to_int32_array(r.mPointMap));
            out.set("cellMaps", cell_maps_to_val(r.mCellMaps));
        }
        return out;
    });
}

namespace {

meshioplusplus::PartitionOptions partition_options_js(int nparts, const std::string& rMethod,
                                                      double imbalance, const std::string& rMode,
                                                      int seed, bool recordIds, int ghostLayers,
                                                      const std::string& rWeightsKey) {
    meshioplusplus::PartitionOptions options;
    options.mNParts = nparts;
    // By name, as Python does: a registered graph partitioner resolves too.
    options.mMethodName = rMethod.empty() ? std::string("auto") : rMethod;
    options.mImbalance = imbalance;
    options.mMode = meshioplusplus::partition_mode_from_name(rMode);
    options.mSeed = seed;
    options.mRecordIds = recordIds;
    options.mGhostLayers = ghostLayers;
    options.mWeightsKey = rWeightsKey;
    return options;
}

}  // namespace

/**
 * @brief The per-cell part assignment only: a JS array with one Int32Array-like
 * array per cell block (block-aligned, like a cell_data entry), values in
 * `[0, nparts)`.
 */
val partition_labels_js(const val& rMeshObj, int nparts, const std::string& rMethod,
                        double imbalance, const std::string& rMode, int seed,
                        const std::string& rWeightsKey) {
    return with_js_errors([&]() -> val {
        std::vector<NDArray> labels = meshioplusplus::partition_labels(
            val_to_mesh(rMeshObj),
            partition_options_js(nparts, rMethod, imbalance, rMode, seed,
                                 /*recordIds=*/false, /*ghostLayers=*/0, rWeightsKey));
        val out = val::array();
        for (const NDArray& a : labels)
            out.call<void>("push", ndarray_to_int32_array(a));
        return out;
    });
}

/**
 * @brief Geometric statistics of a mesh (read-only). Returns an object with
 * `numPoints`, `numCells`, `bboxMin`/`bboxMax`/`extent`/`centroid` (3-arrays),
 * `cellTypeCounts` (object), `totalArea`, `signedVolume`, `unsignedVolume`,
 * `numInverted`.
 */
val stats_js(const val& rMeshObj) {
    return with_js_errors([&]() -> val {
        meshioplusplus::StatsReport r = meshioplusplus::compute_stats(val_to_mesh(rMeshObj));
        auto vec3 = [](const double* p) {
            val a = val::array();
            for (int i = 0; i < 3; ++i)
                a.call<void>("push", p[i]);
            return a;
        };
        val out = val::object();
        out.set("numPoints", static_cast<double>(r.mNumPoints));
        out.set("numCells", static_cast<double>(r.mNumCells));
        out.set("bboxMin", vec3(r.mBBoxMin));
        out.set("bboxMax", vec3(r.mBBoxMax));
        out.set("extent", vec3(r.mExtent));
        out.set("centroid", vec3(r.mCentroid));
        val counts = val::object();
        for (const auto& kv : r.mCellTypeCounts)
            counts.set(kv.first, static_cast<double>(kv.second));
        out.set("cellTypeCounts", counts);
        out.set("totalArea", r.mTotalArea);
        out.set("signedVolume", r.mSignedVolume);
        out.set("unsignedVolume", r.mUnsignedVolume);
        out.set("numInverted", static_cast<double>(r.mNumInverted));
        return out;
    });
}

/** @brief Connectivity bandwidth (max |i - j| over node pairs sharing a cell). */
int compute_bandwidth_js(const val& rMeshObj) {
    return with_js_errors([&]() -> int {
        return static_cast<int>(meshioplusplus::compute_bandwidth(val_to_mesh(rMeshObj)));
    });
}

// Convert an ArrayDiff to a JS object.
val array_diff_to_val(const meshioplusplus::ArrayDiff& rAd) {
    val d = val::object();
    d.set("name", rAd.mName);
    d.set("shapeMismatch", rAd.mShapeMismatch);
    d.set("sizeA", static_cast<double>(rAd.mSizeA));
    d.set("sizeB", static_cast<double>(rAd.mSizeB));
    d.set("maxAbsError", rAd.mMaxAbsError);
    d.set("maxRelError", rAd.mMaxRelError);
    d.set("worstIndex", static_cast<double>(rAd.mWorstIndex));
    d.set("numExceeding", static_cast<double>(rAd.mNumExceeding));
    d.set("exact", rAd.mExact);
    return d;
}

val data_diff_to_val(const meshioplusplus::DataDiff& rDd) {
    val d = val::object();
    val only_a = val::array(), only_b = val::array(), shared = val::array();
    for (const std::string& s : rDd.mOnlyInA)
        only_a.call<void>("push", s);
    for (const std::string& s : rDd.mOnlyInB)
        only_b.call<void>("push", s);
    for (const meshioplusplus::ArrayDiff& ad : rDd.mShared)
        shared.call<void>("push", array_diff_to_val(ad));
    d.set("onlyInA", only_a);
    d.set("onlyInB", only_b);
    d.set("shared", shared);
    return d;
}

/**
 * @brief Compare two meshes. Returns a report object with `verdict`
 * ("identical" / "equal within tolerance" / "different"), `points`, `blocks`,
 * `pointData`/`cellData`/`fieldData`, and `messages`. Named point/cell sets are
 * not compared (not visible to the core).
 */
val diff_js(const val& rMeshA, const val& rMeshB, double atol, double rtol, bool unordered) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DiffOptions opts;
        opts.atol = atol;
        opts.rtol = rtol;
        opts.unordered = unordered;
        meshioplusplus::DiffReport rep =
            meshioplusplus::diff(val_to_mesh(rMeshA), val_to_mesh(rMeshB), opts);
        val out = val::object();
        out.set("verdict", meshioplusplus::diff_verdict_name(rep.mVerdict));
        out.set("unordered", rep.mUnordered);
        out.set("correspondenceFailed", rep.mCorrespondenceFailed);
        out.set("pointCountMismatch", rep.mPointCountMismatch);
        out.set("points", array_diff_to_val(rep.mPoints));
        out.set("blockCountMismatch", rep.mBlockCountMismatch);
        val blocks = val::array();
        for (const meshioplusplus::BlockDiff& bd : rep.mBlocks) {
            val d = val::object();
            d.set("block", static_cast<double>(bd.mBlock));
            d.set("typeA", bd.mTypeA);
            d.set("typeB", bd.mTypeB);
            d.set("countA", static_cast<double>(bd.mCountA));
            d.set("countB", static_cast<double>(bd.mCountB));
            d.set("typeMismatch", bd.mTypeMismatch);
            d.set("countMismatch", bd.mCountMismatch);
            d.set("connMismatchCount", static_cast<double>(bd.mConnMismatchCount));
            blocks.call<void>("push", d);
        }
        out.set("blocks", blocks);
        out.set("pointData", data_diff_to_val(rep.mPointData));
        out.set("cellData", data_diff_to_val(rep.mCellData));
        out.set("fieldData", data_diff_to_val(rep.mFieldData));
        val messages = val::array();
        for (const std::string& s : rep.mMessages)
            messages.call<void>("push", s);
        out.set("messages", messages);
        return out;
    });
}

/** @brief Are two meshes equal within tolerance? (verdict != "different") */
bool meshes_equal_js(const val& rMeshA, const val& rMeshB, double atol, double rtol,
                     bool unordered) {
    return with_js_errors([&]() -> bool {
        meshioplusplus::DiffOptions opts;
        opts.atol = atol;
        opts.rtol = rtol;
        opts.unordered = unordered;
        return meshioplusplus::diff(val_to_mesh(rMeshA), val_to_mesh(rMeshB), opts).mVerdict !=
               meshioplusplus::DiffVerdict::Different;
    });
}

// --- data operations -------------------------------------------------------
// These act on a mesh's point/cell/field data arrays; the geometry is never
// modified. Enumerations cross as strings (as `split`'s `by` already does),
// parsed by the same helpers the CLIs use.

/// A JS array of strings -> std::vector. This file deliberately avoids
/// `register_vector`, so the decode is manual.
std::vector<std::string> val_to_string_vector(const val& rArray) {
    std::vector<std::string> out;
    if (rArray.isUndefined() || rArray.isNull())
        return out;
    const unsigned n = rArray["length"].as<unsigned>();
    out.reserve(n);
    for (unsigned i = 0; i < n; ++i)
        out.push_back(rArray[i].as<std::string>());
    return out;
}

/** @brief Drop the named data arrays at `location` ("point"/"cell"/"field"). */
val data_drop_js(const val& rMeshObj, const std::string& rLocation, const val& rNames,
                 bool ignoreMissing) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::data_drop(
            val_to_mesh(rMeshObj), meshioplusplus::data_location_from_name(rLocation),
            val_to_string_vector(rNames), ignoreMissing));
    });
}

/** @brief Keep only the named data arrays at `location`, dropping the rest
 *  there. The other locations are untouched. */
val data_keep_js(const val& rMeshObj, const std::string& rLocation, const val& rNames,
                 bool ignoreMissing) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::data_keep(
            val_to_mesh(rMeshObj), meshioplusplus::data_location_from_name(rLocation),
            val_to_string_vector(rNames), ignoreMissing));
    });
}

/** @brief Rename one data array, preserving values, dtype and shape. */
val data_rename_js(const val& rMeshObj, const std::string& rLocation, const std::string& rFrom,
                   const std::string& rTo) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::data_rename(
            val_to_mesh(rMeshObj), meshioplusplus::data_location_from_name(rLocation), rFrom, rTo));
    });
}

val sets_to_data_js(const val& rMeshObj, const std::string& rLocation, const val& rName,
                    const std::string& rJoin, const val& rOrder) {
    return with_js_errors([&]() -> val {
        std::optional<std::string> name;
        if (!rName.isNull() && !rName.isUndefined())
            name = rName.as<std::string>();
        return mesh_to_val(meshioplusplus::sets_to_data(
            val_to_mesh(rMeshObj), meshioplusplus::data_location_from_name(rLocation), name, rJoin,
            val_to_string_vector(rOrder)));
    });
}

val data_to_sets_js(const val& rMeshObj, const std::string& rLocation, const std::string& rKey) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::data_to_sets(
            val_to_mesh(rMeshObj), meshioplusplus::data_location_from_name(rLocation), rKey));
    });
}

/** @brief Average point_data onto the cells (mean over each cell's nodes).
 *  An empty `names` converts every point_data array. Output is Float64. */
val data_point_to_cell_js(const val& rMeshObj, const val& rNames, const std::string& rSuffix) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DataAverageOptions opts;
        opts.names = val_to_string_vector(rNames);
        opts.suffix = rSuffix;
        return mesh_to_val(meshioplusplus::point_data_to_cell_data(val_to_mesh(rMeshObj), opts));
    });
}

/** @brief Average cell_data onto the points. `weight` is "uniform" or
 *  "measure". Points touched by no cell get NaN. Output is Float64. */
val data_cell_to_point_js(const val& rMeshObj, const val& rNames, const std::string& rWeight,
                          const std::string& rSuffix) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DataAverageOptions opts;
        opts.names = val_to_string_vector(rNames);
        opts.weight = meshioplusplus::cell_point_weight_from_name(rWeight);
        opts.suffix = rSuffix;
        return mesh_to_val(meshioplusplus::cell_data_to_point_data(val_to_mesh(rMeshObj), opts));
    });
}

/** @brief Evaluate an elementwise expression into a new array. The grammar
 *  accepts + - * /, unary minus, parentheses, numbers, array names and the
 *  functions abs/sqrt/min/max/norm -- nothing else is evaluated. */
val data_calc_js(const val& rMeshObj, const std::string& rExpression, const std::string& rLocation,
                 const std::string& rOutputName, bool overwrite) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DataCalcOptions opts;
        opts.location = meshioplusplus::data_location_from_name(rLocation);
        opts.output = rOutputName;
        opts.overwrite = overwrite;
        return mesh_to_val(meshioplusplus::data_calc(val_to_mesh(rMeshObj), rExpression, opts));
    });
}

/** @brief Condition values: `mode` is "clamp"/"normalize"/"standardize",
 *  `scope` is "component"/"magnitude", `nanPolicy` is
 *  "ignore"/"replace"/"fail". */
val data_condition_js(const val& rMeshObj, const std::string& rLocation, const val& rNames,
                      const std::string& rMode, double lo, double hi, const std::string& rScope,
                      const std::string& rNanPolicy, double nanReplacement,
                      const std::string& rSuffix) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DataConditionOptions opts;
        opts.location = meshioplusplus::data_location_from_name(rLocation);
        opts.names = val_to_string_vector(rNames);
        opts.mode = meshioplusplus::condition_mode_from_name(rMode);
        opts.scope = meshioplusplus::condition_scope_from_name(rScope);
        opts.lo = lo;
        opts.hi = hi;
        opts.nan_policy = meshioplusplus::nan_policy_from_name(rNanPolicy);
        opts.nan_replacement = nanReplacement;
        opts.suffix = rSuffix;
        return mesh_to_val(meshioplusplus::data_condition(val_to_mesh(rMeshObj), opts));
    });
}

/** @brief von Mises / principal / hydrostatic / deviatoric fields of a
 *  symmetric (6-component) or general 3x3 (9-component) tensor array.
 *  `outputs` is a JS array of any of "mises"/"principal"/"hydrostatic"/
 *  "deviatoric"; empty means all four. `mises`/`principal` use the symmetric
 *  part of a 9-component input. */
val tensor_invariants_js(const val& rMeshObj, const std::string& rLocation, const val& rNames,
                         const val& rOutputs, const std::string& rPrefix,
                         const std::string& rSuffix, bool overwrite) {
    return with_js_errors([&]() -> val {
        meshioplusplus::TensorInvariantsOptions opts;
        opts.location = meshioplusplus::data_location_from_name(rLocation);
        opts.names = val_to_string_vector(rNames);
        const std::vector<std::string> outputs = val_to_string_vector(rOutputs);
        if (outputs.empty()) {
            opts.outputs = meshioplusplus::TensorInvariant::All;
        } else {
            std::string joined;
            for (std::size_t i = 0; i < outputs.size(); ++i) {
                if (i)
                    joined += ",";
                joined += outputs[i];
            }
            opts.outputs = meshioplusplus::tensor_invariant_from_name(joined);
        }
        opts.prefix = rPrefix;
        opts.suffix = rSuffix;
        opts.overwrite = overwrite;
        return mesh_to_val(meshioplusplus::tensor_invariants(val_to_mesh(rMeshObj), opts));
    });
}

/** @brief Read-only per-array data summary. Returns a JS array of objects with
 *  `location`, `name`, `dtype`, `shape`, `numBlocks`, `numEntries`,
 *  `numComponents`, `numValues`, `min`, `max`, `mean`, the three
 *  `*PerComponent` arrays, `numNan`, `numInf`, `numFinite` and
 *  `inconsistentBlocks`. */
val data_info_js(const val& rMeshObj) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DataInfoReport r = meshioplusplus::data_info(val_to_mesh(rMeshObj));
        auto to_array = [](const std::vector<double>& rValues) {
            val a = val::array();
            for (double v : rValues)
                a.call<void>("push", v);
            return a;
        };
        val out = val::array();
        for (const meshioplusplus::DataArrayInfo& a : r.mArrays) {
            val o = val::object();
            o.set("location", std::string(meshioplusplus::data_location_name(a.mLocation)));
            o.set("name", a.mName);
            o.set("dtype", std::string(meshioplusplus::dtype_numpy_str(a.mDtype)));
            val shape = val::array();
            for (std::size_t d : a.mShape)
                shape.call<void>("push", static_cast<double>(d));
            o.set("shape", shape);
            o.set("numBlocks", static_cast<double>(a.mNumBlocks));
            o.set("numEntries", static_cast<double>(a.mNumEntries));
            o.set("numComponents", static_cast<double>(a.mNumComponents));
            o.set("numValues", static_cast<double>(a.mNumValues));
            o.set("min", a.mMin);
            o.set("max", a.mMax);
            o.set("mean", a.mMean);
            o.set("minPerComponent", to_array(a.mMinPerComponent));
            o.set("maxPerComponent", to_array(a.mMaxPerComponent));
            o.set("meanPerComponent", to_array(a.mMeanPerComponent));
            o.set("numNan", static_cast<double>(a.mNumNan));
            o.set("numInf", static_cast<double>(a.mNumInf));
            o.set("numFinite", static_cast<double>(a.mNumFinite));
            o.set("inconsistentBlocks", a.mInconsistentBlocks);
            out.call<void>("push", o);
        }
        return out;
    });
}

/** @brief Cell-measure-weighted total/mean of one or more cell_data arrays --
 *  gradient's integration counterpart (gradient differentiates a field, this
 *  integrates one). `arrays` is a JS array of names (undefined/null/empty =
 *  every cell_data array). Every sum is weighted by the cell's own
 *  length/area/volume, excluding both a cell with unmeasurable geometry and
 *  a component with a non-finite value from that component's numerator and
 *  denominator. Returns a JS array of objects with `name`, `numComponents`,
 *  `domain` (`numCells`, `numSkipped`, `totalPerComponent`,
 *  `meanPerComponent`, `domainMeasurePerComponent`, `numNanPerComponent`)
 *  and `regions` (the same shape plus `name`, one per named Cell region
 *  present -- a cell in two regions contributes fully to both, one in none
 *  contributes to neither). A point_data-only name throws naming
 *  pointDataToCellData as the fix. */
val data_integrate_js(const val& rMeshObj, const val& rArrays) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DataIntegrateOptions opts;
        opts.mArrayNames = val_to_string_vector(rArrays);
        meshioplusplus::DataIntegrateReport r =
            meshioplusplus::data_integrate(val_to_mesh(rMeshObj), opts);
        auto to_array_d = [](const std::vector<double>& rValues) {
            val a = val::array();
            for (double v : rValues)
                a.call<void>("push", v);
            return a;
        };
        auto to_array_i = [](const std::vector<std::int64_t>& rValues) {
            val a = val::array();
            for (std::int64_t v : rValues)
                a.call<void>("push", static_cast<double>(v));
            return a;
        };
        auto region_to_val = [&](const meshioplusplus::FieldIntegralRegion& rRegion) {
            val o = val::object();
            o.set("numCells", static_cast<double>(rRegion.mNumCells));
            o.set("numSkipped", static_cast<double>(rRegion.mNumSkipped));
            o.set("totalPerComponent", to_array_d(rRegion.mTotalPerComponent));
            o.set("meanPerComponent", to_array_d(rRegion.mMeanPerComponent));
            o.set("domainMeasurePerComponent", to_array_d(rRegion.mDomainMeasurePerComponent));
            o.set("numNanPerComponent", to_array_i(rRegion.mNumNanPerComponent));
            return o;
        };
        val out = val::array();
        for (const meshioplusplus::FieldIntegralArray& a : r.mArrays) {
            val o = val::object();
            o.set("name", a.mName);
            o.set("numComponents", static_cast<double>(a.mNumComponents));
            o.set("domain", region_to_val(a.mDomain));
            val regions = val::array();
            for (const meshioplusplus::FieldIntegralRegion& rr : a.mRegions) {
                val ro = region_to_val(rr);
                ro.set("name", rr.mName);
                regions.call<void>("push", ro);
            }
            o.set("regions", regions);
            out.call<void>("push", o);
        }
        return out;
    });
}

/**
 * @brief Cross-mesh field transfer: sample the source's data arrays onto the
 * target (source point_data at the target's points, source cell_data by
 * nearest source-cell centroid regardless of the method). `method` is
 * "nearest" or "barycentric"; `arrays` is a JS array of source names
 * (undefined/null/empty = every source point_data array; cell_data only when
 * named); `onConflict` is "error", "overwrite" or "suffix" (name + "_interp").
 * Returns the target copy as a plain mesh object.
 */
val interpolate_js(const val& rSourceObj, const val& rTargetObj, const std::string& rMethod,
                   const val& rArrays, bool extrapolate, double defaultValue,
                   const std::string& rOnConflict) {
    return with_js_errors([&]() -> val {
        meshioplusplus::InterpolateOptions options;
        options.mMethod = meshioplusplus::interpolate_method_from_name(rMethod);
        options.mArrays = val_to_string_vector(rArrays);
        options.mExtrapolate = extrapolate;
        options.mDefaultValue = defaultValue;
        options.mOnConflict = meshioplusplus::interpolate_conflict_from_name(rOnConflict);
        return mesh_to_val(
            meshioplusplus::interpolate(val_to_mesh(rSourceObj), val_to_mesh(rTargetObj), options));
    });
}

/**
 * @brief Mass-preserving cross-mesh field transfer: an exact overlap-measure
 * weighted remap, so sum(target value * target measure) equals sum(source
 * value * source measure) over the shared region -- the property
 * `interpolate`'s "barycentric" mode does not have. Both meshes are
 * simplexified (accepting ragged/polyhedron blocks for free). Unlike
 * `interpolate`, `arrays` undefined/null/empty means every source
 * point_data AND cell_data array (one algorithm regardless of location).
 * `onConflict` is "error", "overwrite" or "suffix" (name + "_interp").
 * Returns the target copy as a plain mesh object (always Float64 arrays).
 */
val conservative_interpolate_js(const val& rSourceObj, const val& rTargetObj, const val& rArrays,
                                double defaultValue, const std::string& rOnConflict) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ConservativeInterpolateOptions options;
        options.mArrays = val_to_string_vector(rArrays);
        options.mDefaultValue = defaultValue;
        options.mOnConflict =
            meshioplusplus::conservative_interpolate_conflict_from_name(rOnConflict);
        return mesh_to_val(meshioplusplus::conservative_interpolate(
            val_to_mesh(rSourceObj), val_to_mesh(rTargetObj), options));
    });
}

/**
 * @brief Green-element undo: restore `fine`'s transitional (closure-only)
 * cells back to their original parent, read verbatim from `coarse` -- a
 * lookup, not a reconstruction, since `refine` never renumbers or prunes
 * points. `fine` must carry `refine:cell_id`/`refine:parent_id`/
 * `refine:level` (i.e. must come from `refine(coarse, {recordHierarchy:
 * true, recordLevels: true})`); `coarse` must be the mesh that call was run
 * on. Returns `{ mesh, numGroupsUndone, numCellsRemoved }`.
 */
// boundary_layer (roadmap 6.9): prisms grown from a surface; options
// {firstHeight (required), numLayers, growth, reverse, collisionFraction,
// smoothIterations, maxShrink, collapse ("points" | "layers"),
// normalSmoothIterations, frontCheck}.
val boundary_layer_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        if (rOptions.isUndefined() || rOptions.isNull() || !rOptions.hasOwnProperty("firstHeight"))
            throw std::invalid_argument("meshio++: boundary_layer: the options need 'firstHeight'");
        check_settings_keys(
            rOptions, "the boundaryLayer options",
            {"firstHeight", "numLayers", "growth", "reverse", "collisionFraction",
             "smoothIterations", "maxShrink", "collapse", "normalSmoothIterations", "frontCheck"});
        meshioplusplus::BoundaryLayerOptions o;
        o.mFirstHeight = rOptions["firstHeight"].as<double>();
        if (rOptions.hasOwnProperty("numLayers"))
            o.mNumLayers = rOptions["numLayers"].as<int>();
        if (rOptions.hasOwnProperty("growth"))
            o.mGrowth = rOptions["growth"].as<double>();
        if (rOptions.hasOwnProperty("reverse"))
            o.mReverse = rOptions["reverse"].as<bool>();
        if (rOptions.hasOwnProperty("collisionFraction"))
            o.mCollisionFraction = rOptions["collisionFraction"].as<double>();
        if (rOptions.hasOwnProperty("smoothIterations"))
            o.mSmoothIterations = rOptions["smoothIterations"].as<int>();
        if (rOptions.hasOwnProperty("maxShrink"))
            o.mMaxShrink = rOptions["maxShrink"].as<int>();
        if (rOptions.hasOwnProperty("collapse")) {
            const std::string c = rOptions["collapse"].as<std::string>();
            if (c == "points")
                o.mCollapse = meshioplusplus::BoundaryLayerCollapse::Points;
            else if (c == "layers")
                o.mCollapse = meshioplusplus::BoundaryLayerCollapse::Layers;
            else
                throw std::invalid_argument(
                    "meshio++: boundary_layer: collapse must be 'points' or 'layers', not '" + c +
                    "'");
        }
        if (rOptions.hasOwnProperty("normalSmoothIterations"))
            o.mNormalSmoothIterations = rOptions["normalSmoothIterations"].as<int>();
        if (rOptions.hasOwnProperty("frontCheck"))
            o.mFrontCheck = rOptions["frontCheck"].as<bool>();
        meshioplusplus::BoundaryLayerResult r =
            meshioplusplus::boundary_layer(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numCells", static_cast<double>(r.mNumCells));
        out.set("numWedges", static_cast<double>(r.mNumWedges));
        out.set("numHexahedra", static_cast<double>(r.mNumHexahedra));
        out.set("numPyramids", static_cast<double>(r.mNumPyramids));
        out.set("numTetrahedra", static_cast<double>(r.mNumTetrahedra));
        out.set("numShrunk", static_cast<double>(r.mNumShrunk));
        out.set("numCollapsed", static_cast<double>(r.mNumCollapsed));
        out.set("numNotVisible", static_cast<double>(r.mNumNotVisible));
        out.set("numFewerLayers", static_cast<double>(r.mNumFewerLayers));
        out.set("numFrontCrossings", static_cast<double>(r.mNumFrontCrossings));
        out.set("minScaledJacobian", r.mMinScaledJacobian);
        out.set("minThickness", r.mMinThickness);
        out.set("maxThickness", r.mMaxThickness);
        out.set("capClosed", r.mCapClosed);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

// A JS array of three numbers, for the sweep and mirror options.
std::array<double, 3> js_vec3(const val& rV, const char* pWhat) {
    if (rV["length"].as<unsigned>() != 3)
        throw std::invalid_argument(std::string("meshio++: ") + pWhat + " must have 3 entries");
    return {rV[0].as<double>(), rV[1].as<double>(), rV[2].as<double>()};
}

val sweep_result_js(meshioplusplus::SweepResult& rR, bool Revolve) {
    val out = val::object();
    out.set("mesh", mesh_to_val(rR.mMesh));
    out.set("numCells", static_cast<double>(rR.mNumCells));
    out.set("numHexahedra", static_cast<double>(rR.mNumHexahedra));
    out.set("numWedges", static_cast<double>(rR.mNumWedges));
    out.set("numPyramids", static_cast<double>(rR.mNumPyramids));
    out.set("numTetrahedra", static_cast<double>(rR.mNumTetrahedra));
    out.set("numQuads", static_cast<double>(rR.mNumQuads));
    out.set("numTriangles", static_cast<double>(rR.mNumTriangles));
    out.set("numFlipped", static_cast<double>(rR.mNumFlipped));
    if (Revolve) {
        out.set("numOnAxis", static_cast<double>(rR.mNumOnAxis));
        out.set("full", rR.mFull);
    }
    out.set("minScaledJacobian", rR.mMinScaledJacobian);
    val warnings = val::array();
    for (const std::string& w : rR.mWarnings)
        warnings.call<void>("push", w);
    out.set("warnings", warnings);
    return out;
}

/// Prove that curved cells are valid everywhere. See doc/untangle_curved.md.
val check_curved_jacobian_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::CheckCurvedJacobianOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the checkCurvedJacobian options",
                                {"attach", "tighten", "maxParts"});
            if (rOptions.hasOwnProperty("attach"))
                o.mAttach = rOptions["attach"].as<bool>();
            if (rOptions.hasOwnProperty("tighten"))
                o.mTighten = rOptions["tighten"].as<bool>();
            if (rOptions.hasOwnProperty("maxParts"))
                o.mMaxParts = static_cast<std::int64_t>(rOptions["maxParts"].as<double>());
        }
        const meshioplusplus::CheckCurvedJacobianResult r =
            meshioplusplus::check_curved_jacobian(mesh, o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numChecked", static_cast<double>(r.mNumChecked));
        out.set("numValid", static_cast<double>(r.mNumValid));
        out.set("numInvalid", static_cast<double>(r.mNumInvalid));
        out.set("numUndecided", static_cast<double>(r.mNumUndecided));
        out.set("numSkipped", static_cast<double>(r.mNumSkipped));
        out.set("worstCell", static_cast<double>(r.mWorstCell));
        out.set("minBound", r.mMinBound);
        out.set("minSampled", r.mMinSampled);
        out.set("minScaled", r.mMinScaled);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// Untangle curved cells until they are proved valid. See doc/untangle_curved.md.
val untangle_curved_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::UntangleCurvedOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the untangleCurved options",
                {"fixBoundary", "frozen", "moveCorners", "target", "maxIterations", "rings"});
            if (rOptions.hasOwnProperty("fixBoundary"))
                o.mFixBoundary = rOptions["fixBoundary"].as<bool>();
            if (rOptions.hasOwnProperty("frozen"))
                o.mFrozen =
                    frozen_mask_from_val(rOptions["frozen"], mesh.NumPoints(), "untangleCurved");
            if (rOptions.hasOwnProperty("moveCorners"))
                o.mMoveCorners = rOptions["moveCorners"].as<bool>();
            if (rOptions.hasOwnProperty("target"))
                o.mTarget = rOptions["target"].as<double>();
            if (rOptions.hasOwnProperty("maxIterations"))
                o.mMaxIterations =
                    static_cast<std::int64_t>(rOptions["maxIterations"].as<double>());
            if (rOptions.hasOwnProperty("rings"))
                o.mRings = static_cast<std::int64_t>(rOptions["rings"].as<double>());
        }
        const meshioplusplus::UntangleCurvedResult r = meshioplusplus::untangle_curved(mesh, o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numChecked", static_cast<double>(r.mNumChecked));
        out.set("numSkipped", static_cast<double>(r.mNumSkipped));
        out.set("numInvalidBefore", static_cast<double>(r.mNumInvalidBefore));
        out.set("numInvalidAfter", static_cast<double>(r.mNumInvalidAfter));
        out.set("numMoved", static_cast<double>(r.mNumMoved));
        out.set("iterations", static_cast<double>(r.mIterations));
        out.set("minScaledBefore", r.mMinScaledBefore);
        out.set("minScaledAfter", r.mMinScaledAfter);
        out.set("maxDisplacement", r.mMaxDisplacement);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// Sweep a surface or a curve along a curved rail. See doc/sweep_path.md.
val sweep_path_js(const val& rMeshObj, const val& rRail, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::SweepPathOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the sweepPath options",
                {"smoothRail", "subdivisions", "scaleStart", "scaleEnd", "twist", "closed",
                 "capEnds", "up", "inPlace", "allowFolded", "recordLayers", "maxCells"});
            if (rOptions.hasOwnProperty("smoothRail"))
                o.mSmoothRailBspline = rOptions["smoothRail"].as<bool>();
            if (rOptions.hasOwnProperty("subdivisions"))
                o.mSubdivisions = rOptions["subdivisions"].as<int>();
            if (rOptions.hasOwnProperty("scaleStart"))
                o.mScaleStart = rOptions["scaleStart"].as<double>();
            if (rOptions.hasOwnProperty("scaleEnd"))
                o.mScaleEnd = rOptions["scaleEnd"].as<double>();
            if (rOptions.hasOwnProperty("twist"))
                o.mTwistDeg = rOptions["twist"].as<double>();
            if (rOptions.hasOwnProperty("closed"))
                o.mClosed = rOptions["closed"].as<bool>();
            if (rOptions.hasOwnProperty("capEnds"))
                o.mCapEnds = rOptions["capEnds"].as<bool>();
            if (rOptions.hasOwnProperty("up"))
                o.mUp = js_vec3(rOptions["up"], "sweepPath: up");
            if (rOptions.hasOwnProperty("inPlace"))
                o.mInPlace = rOptions["inPlace"].as<bool>();
            if (rOptions.hasOwnProperty("allowFolded"))
                o.mAllowFolded = rOptions["allowFolded"].as<bool>();
            if (rOptions.hasOwnProperty("recordLayers"))
                o.mRecordLayers = rOptions["recordLayers"].as<bool>();
            if (rOptions.hasOwnProperty("maxCells"))
                o.mMaxCells = static_cast<std::int64_t>(rOptions["maxCells"].as<double>());
        }
        // An array of points, or a mesh.
        const bool points = rRail["length"].isNumber();
        if (points)
            for (std::size_t i = 0; i < js_size(rRail["length"]); ++i)
                o.mRailPoints.push_back(js_vec3(rRail[js_num(i)], "sweepPath: rail"));
        const meshioplusplus::SweepPathResult r =
            points ? meshioplusplus::sweep_path(mesh, o)
                   : meshioplusplus::sweep_path(mesh, val_to_mesh(rRail), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mSweep.mMesh));
        out.set("numLayers", static_cast<double>(r.mNumLayers));
        out.set("numCells", static_cast<double>(r.mSweep.mNumCells));
        out.set("numHexahedra", static_cast<double>(r.mSweep.mNumHexahedra));
        out.set("numWedges", static_cast<double>(r.mSweep.mNumWedges));
        out.set("numQuads", static_cast<double>(r.mSweep.mNumQuads));
        out.set("numCapTriangles", static_cast<double>(r.mNumCapTriangles));
        out.set("numFlipped", static_cast<double>(r.mSweep.mNumFlipped));
        out.set("numFolded", static_cast<double>(r.mNumFolded));
        out.set("length", r.mLength);
        out.set("holonomy", r.mHolonomyDeg);
        out.set("minScaledJacobian", r.mSweep.mMinScaledJacobian);
        val warnings = val::array();
        for (const std::string& w : r.mSweep.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// Join matching sections into a volume. See doc/sweep_path.md.
val loft_js(const val& rSections, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::LoftOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the loft options",
                                {"subdivisionsPerSpan", "interpolation", "closed", "capEnds",
                                 "allowFolded", "recordLayers", "maxCells"});
            if (rOptions.hasOwnProperty("subdivisionsPerSpan"))
                o.mSubdivisionsPerSpan = rOptions["subdivisionsPerSpan"].as<int>();
            if (rOptions.hasOwnProperty("interpolation"))
                o.mInterpolation = meshioplusplus::loft_interpolation_from_name(
                    rOptions["interpolation"].as<std::string>());
            if (rOptions.hasOwnProperty("closed"))
                o.mClosed = rOptions["closed"].as<bool>();
            if (rOptions.hasOwnProperty("capEnds"))
                o.mCapEnds = rOptions["capEnds"].as<bool>();
            if (rOptions.hasOwnProperty("allowFolded"))
                o.mAllowFolded = rOptions["allowFolded"].as<bool>();
            if (rOptions.hasOwnProperty("recordLayers"))
                o.mRecordLayers = rOptions["recordLayers"].as<bool>();
            if (rOptions.hasOwnProperty("maxCells"))
                o.mMaxCells = static_cast<std::int64_t>(rOptions["maxCells"].as<double>());
        }
        const std::size_t n = js_size(rSections["length"]);
        std::vector<Mesh> meshes;
        for (std::size_t i = 0; i < n; ++i)
            meshes.push_back(val_to_mesh(rSections[js_num(i)]));
        std::vector<const Mesh*> sections;
        for (const Mesh& r_mesh : meshes)
            sections.push_back(&r_mesh);
        const meshioplusplus::SweepPathResult r = meshioplusplus::loft(sections, o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mSweep.mMesh));
        out.set("numLayers", static_cast<double>(r.mNumLayers));
        out.set("numCells", static_cast<double>(r.mSweep.mNumCells));
        out.set("numHexahedra", static_cast<double>(r.mSweep.mNumHexahedra));
        out.set("numWedges", static_cast<double>(r.mSweep.mNumWedges));
        out.set("numQuads", static_cast<double>(r.mSweep.mNumQuads));
        out.set("numCapTriangles", static_cast<double>(r.mNumCapTriangles));
        out.set("numFlipped", static_cast<double>(r.mSweep.mNumFlipped));
        out.set("numFolded", static_cast<double>(r.mNumFolded));
        out.set("length", r.mLength);
        out.set("minScaledJacobian", r.mSweep.mMinScaledJacobian);
        val warnings = val::array();
        for (const std::string& w : r.mSweep.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// Fill a sweepable solid with hexahedra and wedges. See doc/sweep_hex.md.
val sweep_hex_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::SweepHexOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the sweepHex options",
                {"source", "target", "wall", "copyTarget", "untangle", "recordLayers", "maxCells"});
            if (rOptions.hasOwnProperty("source"))
                o.mSourceRegion = rOptions["source"].as<std::string>();
            if (rOptions.hasOwnProperty("target"))
                o.mTargetRegion = rOptions["target"].as<std::string>();
            if (rOptions.hasOwnProperty("wall"))
                o.mWallRegion = rOptions["wall"].as<std::string>();
            if (rOptions.hasOwnProperty("copyTarget"))
                o.mCopyTarget = rOptions["copyTarget"].as<bool>();
            if (rOptions.hasOwnProperty("untangle"))
                o.mUntangle = rOptions["untangle"].as<bool>();
            if (rOptions.hasOwnProperty("recordLayers"))
                o.mRecordLayers = rOptions["recordLayers"].as<bool>();
            if (rOptions.hasOwnProperty("maxCells"))
                o.mMaxCells = static_cast<std::int64_t>(rOptions["maxCells"].as<double>());
        }
        const meshioplusplus::SweepHexResult r = meshioplusplus::sweep_hex(mesh, o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numLayers", static_cast<double>(r.mNumLayers));
        out.set("numLoops", static_cast<double>(r.mNumLoops));
        out.set("numHexahedra", static_cast<double>(r.mNumHexahedra));
        out.set("numWedges", static_cast<double>(r.mNumWedges));
        out.set("numNewPoints", static_cast<double>(r.mNumNewPoints));
        out.set("numInvertedPlaced", static_cast<double>(r.mNumInvertedPlaced));
        out.set("numInverted", static_cast<double>(r.mNumInverted));
        out.set("minScaledJacobian", r.mMinScaledJacobian);
        out.set("targetCopied", r.mTargetCopied);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// Mend the connectivity of a quad surface. See doc/clean_quads.md.
val clean_quads_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::CleanQuadsOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the cleanQuads options",
                                {"doublets", "flatCorners", "valence", "featureAngle",
                                 "flatCornerAngle", "minQuality", "maxIterations"});
            if (rOptions.hasOwnProperty("doublets"))
                o.mDoublets = rOptions["doublets"].as<bool>();
            if (rOptions.hasOwnProperty("flatCorners"))
                o.mFlatCorners = rOptions["flatCorners"].as<bool>();
            if (rOptions.hasOwnProperty("valence"))
                o.mValence = rOptions["valence"].as<bool>();
            if (rOptions.hasOwnProperty("featureAngle"))
                o.mFeatureAngleDeg = rOptions["featureAngle"].as<double>();
            if (rOptions.hasOwnProperty("flatCornerAngle"))
                o.mFlatCornerDeg = rOptions["flatCornerAngle"].as<double>();
            if (rOptions.hasOwnProperty("minQuality"))
                o.mMinQuality = rOptions["minQuality"].as<double>();
            if (rOptions.hasOwnProperty("maxIterations"))
                o.mMaxIterations = rOptions["maxIterations"].as<int>();
        }
        const meshioplusplus::CleanQuadsResult r = meshioplusplus::clean_quads(mesh, o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numDoublets", static_cast<double>(r.mNumDoublets));
        out.set("numFlatCorners", static_cast<double>(r.mNumFlatCorners));
        out.set("numCollapsed", static_cast<double>(r.mNumCollapsed));
        out.set("numOpened", static_cast<double>(r.mNumOpened));
        out.set("numSwapped", static_cast<double>(r.mNumSwapped));
        out.set("numDoubletsLeft", static_cast<double>(r.mNumDoubletsLeft));
        out.set("numIrregularBefore", static_cast<double>(r.mNumIrregularBefore));
        out.set("numIrregularAfter", static_cast<double>(r.mNumIrregularAfter));
        out.set("defectBefore", static_cast<double>(r.mDefectBefore));
        out.set("defectAfter", static_cast<double>(r.mDefectAfter));
        out.set("iterations", static_cast<double>(r.mIterations));
        out.set("minQualityBefore", r.mMinQualityBefore);
        out.set("minQualityAfter", r.mMinQualityAfter);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// Insert a sheet of hexahedra under a skin. See doc/pillow_hex.md.
val pillow_hex_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        const Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::PillowHexOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the pillowHex options",
                {"region", "thickness", "iterations", "rings", "holdInterfaces", "recordLayer"});
            if (rOptions.hasOwnProperty("region"))
                o.mRegion = rOptions["region"].as<std::string>();
            if (rOptions.hasOwnProperty("thickness"))
                o.mThickness = rOptions["thickness"].as<double>();
            if (rOptions.hasOwnProperty("iterations"))
                o.mIterations = rOptions["iterations"].as<int>();
            if (rOptions.hasOwnProperty("rings"))
                o.mRings = rOptions["rings"].as<int>();
            if (rOptions.hasOwnProperty("holdInterfaces"))
                o.mHoldInterfaces = rOptions["holdInterfaces"].as<bool>();
            if (rOptions.hasOwnProperty("recordLayer"))
                o.mRecordLayer = rOptions["recordLayer"].as<bool>();
        }
        const meshioplusplus::PillowHexResult r = meshioplusplus::pillow_hex(mesh, o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numPillows", static_cast<double>(r.mNumPillows));
        out.set("numNewPoints", static_cast<double>(r.mNumNewPoints));
        out.set("numAdded", static_cast<double>(r.mNumAdded));
        out.set("numMultiFaceBefore", static_cast<double>(r.mNumMultiFaceBefore));
        out.set("numMultiFaceAfter", static_cast<double>(r.mNumMultiFaceAfter));
        out.set("minScaledJacobianBefore", r.mMinScaledJacobianBefore);
        out.set("minScaledJacobianAfter", r.mMinScaledJacobianAfter);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

// extrude (roadmap 3.1.2): a surface swept into a volume (a curve into a
// surface) along a vector; options {direction, numLayers, ratio, offsets,
// recordLayers, maxCells}, all optional.
val extrude_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ExtrudeOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the extrude options",
                {"direction", "numLayers", "ratio", "offsets", "recordLayers", "maxCells"});
            if (rOptions.hasOwnProperty("direction"))
                o.mDirection = js_vec3(rOptions["direction"], "extrude: direction");
            if (rOptions.hasOwnProperty("numLayers"))
                o.mNumLayers = rOptions["numLayers"].as<int>();
            if (rOptions.hasOwnProperty("ratio"))
                o.mRatio = rOptions["ratio"].as<double>();
            if (rOptions.hasOwnProperty("offsets")) {
                const val offs = rOptions["offsets"];
                const unsigned n = offs["length"].as<unsigned>();
                for (unsigned i = 0; i < n; ++i)
                    o.mOffsets.push_back(offs[i].as<double>());
            }
            if (rOptions.hasOwnProperty("recordLayers"))
                o.mRecordLayers = rOptions["recordLayers"].as<bool>();
            if (rOptions.hasOwnProperty("maxCells"))
                o.mMaxCells = static_cast<std::int64_t>(rOptions["maxCells"].as<double>());
        }
        meshioplusplus::SweepResult r = meshioplusplus::extrude(val_to_mesh(rMeshObj), o);
        return sweep_result_js(r, false);
    });
}

// revolve (roadmap 3.1.3): the same around an axis; options {axis, axisPoint,
// angle (degrees), numLayers, tolerance, recordLayers, maxCells}.
val revolve_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RevolveOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the revolve options",
                                {"axis", "axisPoint", "angle", "numLayers", "tolerance",
                                 "recordLayers", "maxCells"});
            if (rOptions.hasOwnProperty("axis"))
                o.mAxis = js_vec3(rOptions["axis"], "revolve: axis");
            if (rOptions.hasOwnProperty("axisPoint"))
                o.mAxisPoint = js_vec3(rOptions["axisPoint"], "revolve: axisPoint");
            if (rOptions.hasOwnProperty("angle"))
                o.mAngle = rOptions["angle"].as<double>();
            if (rOptions.hasOwnProperty("numLayers"))
                o.mNumLayers = rOptions["numLayers"].as<int>();
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("recordLayers"))
                o.mRecordLayers = rOptions["recordLayers"].as<bool>();
            if (rOptions.hasOwnProperty("maxCells"))
                o.mMaxCells = static_cast<std::int64_t>(rOptions["maxCells"].as<double>());
        }
        meshioplusplus::SweepResult r = meshioplusplus::revolve(val_to_mesh(rMeshObj), o);
        return sweep_result_js(r, true);
    });
}

// mirror (roadmap 3.2.5): reflect across a plane, every cell right side out;
// options {origin, normal, keepOriginal, weld, tolerance, reflectVectorData}.
val mirror_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::MirrorOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the mirror options",
                {"origin", "normal", "keepOriginal", "weld", "tolerance", "reflectVectorData"});
            if (rOptions.hasOwnProperty("origin"))
                o.mOrigin = js_vec3(rOptions["origin"], "mirror: origin");
            if (rOptions.hasOwnProperty("normal"))
                o.mNormal = js_vec3(rOptions["normal"], "mirror: normal");
            if (rOptions.hasOwnProperty("keepOriginal"))
                o.mKeepOriginal = rOptions["keepOriginal"].as<bool>();
            if (rOptions.hasOwnProperty("weld"))
                o.mWeld = rOptions["weld"].as<bool>();
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("reflectVectorData"))
                o.mReflectVectorData = rOptions["reflectVectorData"].as<bool>();
        }
        meshioplusplus::MirrorResult r = meshioplusplus::mirror(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numFlippedCells", static_cast<double>(r.mNumFlippedCells));
        out.set("numPointsOnPlane", static_cast<double>(r.mNumPointsOnPlane));
        out.set("numDroppedCells", static_cast<double>(r.mNumDroppedCells));
        out.set("numDroppedSides", static_cast<double>(r.mNumDroppedSides));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

// select_region: one named region chosen by geometry, data, quality,
// component or a grown patch; see operations/select.hpp. Options {kind, tag,
// mode, boundaryOnly, box: [6], plane: [6], sphere: [4], where: [name, op,
// value], quality: [metric, op, value], component, seed: [3], featureAngle,
// normalTolerance}, all optional; at least one criterion is required.
val select_region_js(const val& rMeshObj, const std::string& rName, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SelectOptions o;
        o.mName = rName;
        const auto numbers = [&](const char* pKey, std::size_t N) {
            const std::vector<double> v = emscripten::vecFromJSArray<double>(rOptions[pKey]);
            if (v.size() != N)
                throw std::invalid_argument(std::string("meshio++: selectRegion: ") + pKey +
                                            " must hold " + std::to_string(N) + " numbers");
            return v;
        };
        const auto comparison = [&](const char* pKey, std::string& rArray,
                                    meshioplusplus::RefineCompare& rOp, double& rValue) {
            const val t = rOptions[pKey];
            if (t["length"].as<int>() != 3)
                throw std::invalid_argument(std::string("meshio++: selectRegion: ") + pKey +
                                            " must be [name, op, value]");
            rArray = t[0].as<std::string>();
            rOp = meshioplusplus::refine_compare_from_name(t[1].as<std::string>());
            rValue = t[2].as<double>();
        };
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the selectRegion options",
                {"kind", "tag", "mode", "boundaryOnly", "box", "plane", "sphere", "where",
                 "quality", "component", "seed", "featureAngle", "normalTolerance"});
            const auto has = [&](const char* pKey) {
                return rOptions.hasOwnProperty(pKey) && !rOptions[pKey].isUndefined() &&
                       !rOptions[pKey].isNull();
            };
            if (has("kind"))
                o.mKind = meshioplusplus::region_kind_from_name(rOptions["kind"].as<std::string>());
            if (has("tag"))
                o.mTag = static_cast<std::int64_t>(rOptions["tag"].as<double>());
            if (has("mode"))
                o.mMode = meshioplusplus::select_mode_from_name(rOptions["mode"].as<std::string>());
            if (has("boundaryOnly"))
                o.mBoundaryOnly = rOptions["boundaryOnly"].as<bool>();
            if (has("box")) {
                const auto v = numbers("box", 6);
                o.mBox = true;
                o.mBoxLo = {v[0], v[1], v[2]};
                o.mBoxHi = {v[3], v[4], v[5]};
            }
            if (has("plane")) {
                const auto v = numbers("plane", 6);
                o.mPlane = true;
                o.mPlanePoint = {v[0], v[1], v[2]};
                o.mPlaneNormal = {v[3], v[4], v[5]};
            }
            if (has("sphere")) {
                const auto v = numbers("sphere", 4);
                o.mSphere = true;
                o.mSphereCenter = {v[0], v[1], v[2]};
                o.mSphereRadius = v[3];
            }
            if (has("where"))
                comparison("where", o.mWhereArray, o.mWhereOp, o.mWhereValue);
            if (has("quality"))
                comparison("quality", o.mQualityMetric, o.mQualityOp, o.mQualityValue);
            if (has("component"))
                o.mComponent = static_cast<std::int64_t>(rOptions["component"].as<double>());
            if (has("seed")) {
                const auto v = numbers("seed", 3);
                o.mSeed = true;
                o.mSeedPoint = {v[0], v[1], v[2]};
            }
            if (has("featureAngle"))
                o.mFeatureAngleDeg = rOptions["featureAngle"].as<double>();
            if (has("normalTolerance"))
                o.mNormalToleranceDeg = rOptions["normalTolerance"].as<double>();
        }
        meshioplusplus::SelectResult r = meshioplusplus::select_region(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numCandidates", static_cast<double>(r.mNumCandidates));
        out.set("numSelected", static_cast<double>(r.mNumSelected));
        out.set("numGrown", static_cast<double>(r.mNumGrown));
        out.set("numComponents", static_cast<double>(r.mNumComponents));
        return out;
    });
}

// find_intersections (roadmap 3.1.2): where a surface intersects itself, or
// (options.other) where two surfaces meet; options {other, region,
// regionOther, segments, maxPairs}, all optional. `pairs` is an Int32Array of
// (cell of mesh, cell of other) global cell ids, two per pair.
val find_intersections_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FindIntersectionsOptions o;
        val other = val::undefined();
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the findIntersections options",
                                {"other", "region", "regionOther", "segments", "maxPairs"});
            if (rOptions.hasOwnProperty("other"))
                other = rOptions["other"];
            if (rOptions.hasOwnProperty("region"))
                o.mRegion = rOptions["region"].as<std::string>();
            if (rOptions.hasOwnProperty("regionOther"))
                o.mRegionB = rOptions["regionOther"].as<std::string>();
            if (rOptions.hasOwnProperty("segments"))
                o.mSegments = rOptions["segments"].as<bool>();
            if (rOptions.hasOwnProperty("maxPairs"))
                o.mMaxPairs = static_cast<std::int64_t>(rOptions["maxPairs"].as<double>());
        }
        const bool two = !other.isUndefined() && !other.isNull();
        const meshioplusplus::Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::FindIntersectionsResult r =
            two ? meshioplusplus::find_intersections(mesh, val_to_mesh(other), o)
                : meshioplusplus::find_intersections(mesh, o);
        std::vector<std::int32_t> pairs;
        pairs.reserve(2 * r.mPairs.size());
        for (const auto& r_pair : r.mPairs)
            for (std::int64_t c : r_pair) {
                if (c > std::numeric_limits<std::int32_t>::max())
                    throw std::runtime_error(
                        "meshio++: findIntersections: a cell id does not fit in an Int32Array");
                pairs.push_back(static_cast<std::int32_t>(c));
            }
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("other", two ? mesh_to_val(r.mMeshB) : val::null());
        out.set("segments", o.mSegments ? mesh_to_val(r.mSegments) : val::null());
        out.set("pairs", int32_array_from(pairs.data(), pairs.size()));
        out.set("numPairs", static_cast<double>(r.mNumPairs));
        out.set("numTrianglePairs", static_cast<double>(r.mNumTrianglePairs));
        out.set("numCoplanar", static_cast<double>(r.mNumCoplanar));
        out.set("numSegments", static_cast<double>(r.mNumSegments));
        out.set("numCellsA", static_cast<double>(r.mNumCellsA));
        out.set("numCellsB", static_cast<double>(r.mNumCellsB));
        out.set("truncated", r.mTruncated);
        out.set("clean", r.mClean);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

// deviation (roadmap 7.4): the signed deviation of every scan point from a
// reference surface ({reference}) or a fitted primitive ({primitive: {type,
// params}}); options {tolerance, bins, range: [lo, hi], maxNormalAngle,
// referenceRegion}, all optional but one of reference and primitive.
val deviation_js(const val& rScanObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DeviationOptions o;
        val reference = val::undefined();
        val primitive = val::undefined();
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the deviation options",
                                {"reference", "primitive", "tolerance", "bins", "range",
                                 "maxNormalAngle", "referenceRegion", "register"});
            if (rOptions.hasOwnProperty("reference"))
                reference = rOptions["reference"];
            if (rOptions.hasOwnProperty("primitive"))
                primitive = rOptions["primitive"];
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("bins"))
                o.mBins = static_cast<std::int64_t>(rOptions["bins"].as<double>());
            if (rOptions.hasOwnProperty("range")) {
                const val rng = rOptions["range"];
                if (rng["length"].as<int>() != 2)
                    throw std::invalid_argument("meshio++: deviation: range is [lo, hi]");
                o.mRangeMin = rng[0].as<double>();
                o.mRangeMax = rng[1].as<double>();
            }
            if (rOptions.hasOwnProperty("maxNormalAngle"))
                o.mMaxNormalAngleDeg = rOptions["maxNormalAngle"].as<double>();
            if (rOptions.hasOwnProperty("referenceRegion"))
                o.mReferenceRegion = rOptions["referenceRegion"].as<std::string>();
            if (rOptions.hasOwnProperty("register"))
                o.mRegister = rOptions["register"].as<bool>();
        }
        const meshioplusplus::Mesh scan = val_to_mesh(rScanObj);
        meshioplusplus::DeviationResult r;
        if (!primitive.isUndefined() && !primitive.isNull()) {
            static const char* const kTypes[] = {"plane", "sphere", "cylinder", "cone", "torus"};
            const std::string t = primitive["type"].as<std::string>();
            std::int64_t type = 0;
            for (std::int64_t k = 0; k < 5; ++k)
                if (t == kTypes[k])
                    type = k + 1;
            if (type == 0)
                throw std::invalid_argument("meshio++: deviation: unknown primitive type '" + t +
                                            "'");
            const val p = primitive["params"];
            if (p["length"].as<int>() != 10)
                throw std::invalid_argument("meshio++: deviation: a primitive takes ten params");
            std::array<double, 10> params{};
            for (int k = 0; k < 10; ++k)
                params[static_cast<std::size_t>(k)] = p[k].as<double>();
            r = meshioplusplus::deviation_to_primitive(scan, type, params, o);
        } else {
            if (reference.isUndefined() || reference.isNull())
                throw std::invalid_argument(
                    "meshio++: deviation: give a reference mesh or a primitive");
            r = meshioplusplus::deviation(scan, val_to_mesh(reference), o);
        }
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numPoints", static_cast<double>(r.mNumPoints));
        out.set("numMeasured", static_cast<double>(r.mNumMeasured));
        out.set("min", r.mMin);
        out.set("max", r.mMax);
        out.set("mean", r.mMean);
        out.set("rms", r.mRms);
        out.set("sigma", r.mSigma);
        val pct = val::object();
        const char* const levels[5] = {"p1", "p5", "p50", "p95", "p99"};
        for (std::size_t k = 0; k < 5; ++k)
            pct.set(levels[k], r.mPercentiles[k]);
        out.set("percentiles", pct);
        out.set("histogramEdges",
                float64_array_from(r.mHistogramEdges.data(), r.mHistogramEdges.size()));
        std::vector<double> counts(r.mHistogramCounts.begin(), r.mHistogramCounts.end());
        out.set("histogramCounts", float64_array_from(counts.data(), counts.size()));
        out.set("numOutsideRange", static_cast<double>(r.mNumOutsideRange));
        out.set("shareWithin", r.mShareWithin);
        out.set("suggestedRange", r.mSuggestedRange);
        out.set("numWithoutNormal", static_cast<double>(r.mNumWithoutNormal));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        out.set("registered", r.mRegistered);
        out.set("matrix", js_reg_matrix(r.mMatrix));
        out.set("registrationRms", r.mRegistrationRms);
        return out;
    });
}

// deviationRegions (roadmap 7.4.3): the connected regions beyond +-tolerance
// of a measured surface; options {tolerance (required), field, prefix,
// minArea}.
val deviation_regions_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DeviationRegionsOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the deviationRegions options",
                                {"tolerance", "field", "prefix", "minArea"});
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("field"))
                o.mField = rOptions["field"].as<std::string>();
            if (rOptions.hasOwnProperty("prefix"))
                o.mPrefix = rOptions["prefix"].as<std::string>();
            if (rOptions.hasOwnProperty("minArea"))
                o.mMinArea = rOptions["minArea"].as<double>();
        }
        meshioplusplus::DeviationRegionsResult r =
            meshioplusplus::deviation_regions(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        val regions = val::array();
        for (const meshioplusplus::DeviationRegionRecord& g : r.mRegions) {
            val e = val::object();
            e.set("name", g.mName);
            e.set("sign", static_cast<double>(g.mSign));
            e.set("numCells", static_cast<double>(g.mNumCells));
            e.set("area", g.mArea);
            e.set("extreme", g.mExtreme);
            e.set("mean", g.mMean);
            e.set("volume", g.mVolume);
            e.set("centroid", float64_array_from(g.mCentroid.data(), 3));
            e.set("bounds", float64_array_from(g.mBounds.data(), 6));
            regions.call<void>("push", e);
        }
        out.set("regions", regions);
        out.set("numExcess", static_cast<double>(r.mNumExcess));
        out.set("numMissing", static_cast<double>(r.mNumMissing));
        out.set("numDropped", static_cast<double>(r.mNumDropped));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

// exaggerate (roadmap 7.4.4): {field, scale, clamp, smoothFraction}.
val exaggerate_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ExaggerateOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the exaggerate options",
                                {"field", "scale", "clamp", "smoothFraction"});
            if (rOptions.hasOwnProperty("field"))
                o.mField = rOptions["field"].as<std::string>();
            if (rOptions.hasOwnProperty("scale"))
                o.mScale = rOptions["scale"].as<double>();
            if (rOptions.hasOwnProperty("clamp"))
                o.mClamp = rOptions["clamp"].as<double>();
            if (rOptions.hasOwnProperty("smoothFraction"))
                o.mSmoothFraction = rOptions["smoothFraction"].as<double>();
        }
        meshioplusplus::ExaggerateResult r = meshioplusplus::exaggerate(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("clamp", r.mClamp);
        out.set("radius", r.mRadius);
        out.set("numMoved", static_cast<double>(r.mNumMoved));
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

// colorize (roadmap 7.4.4): {field (required), cmap, vmin, vmax, symmetric,
// steps, nanColor, component}.
val colorize_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ColorizeOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the colorize options",
                {"field", "cmap", "vmin", "vmax", "symmetric", "steps", "nanColor", "component"});
            if (rOptions.hasOwnProperty("field"))
                o.mField = rOptions["field"].as<std::string>();
            if (rOptions.hasOwnProperty("cmap"))
                o.mCmap = rOptions["cmap"].as<std::string>();
            if (rOptions.hasOwnProperty("vmin"))
                o.mVMin = rOptions["vmin"].as<double>();
            if (rOptions.hasOwnProperty("vmax"))
                o.mVMax = rOptions["vmax"].as<double>();
            if (rOptions.hasOwnProperty("symmetric"))
                o.mSymmetric = rOptions["symmetric"].as<bool>();
            if (rOptions.hasOwnProperty("steps"))
                o.mSteps = static_cast<std::int64_t>(rOptions["steps"].as<double>());
            if (rOptions.hasOwnProperty("nanColor"))
                o.mNanColor = rOptions["nanColor"].as<std::string>();
            if (rOptions.hasOwnProperty("component"))
                o.mComponent = static_cast<std::int64_t>(rOptions["component"].as<double>());
        }
        meshioplusplus::ColorizeResult r = meshioplusplus::colorize(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("vmin", r.mVMin);
        out.set("vmax", r.mVMax);
        out.set("location", r.mLocation);
        return out;
    });
}

val bake_texture_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::BakeTextureOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the bakeTexture options",
                                {"array", "width", "height", "cmap", "vmin", "vmax", "component"});
            if (rOptions.hasOwnProperty("array"))
                o.mArray = rOptions["array"].as<std::string>();
            if (rOptions.hasOwnProperty("width"))
                o.mWidth = static_cast<std::int64_t>(rOptions["width"].as<double>());
            if (rOptions.hasOwnProperty("height"))
                o.mHeight = static_cast<std::int64_t>(rOptions["height"].as<double>());
            if (rOptions.hasOwnProperty("cmap"))
                o.mCmap = rOptions["cmap"].as<std::string>();
            if (rOptions.hasOwnProperty("vmin"))
                o.mVMin = rOptions["vmin"].as<double>();
            if (rOptions.hasOwnProperty("vmax"))
                o.mVMax = rOptions["vmax"].as<double>();
            if (rOptions.hasOwnProperty("component"))
                o.mComponent = static_cast<std::int64_t>(rOptions["component"].as<double>());
        }
        meshioplusplus::BakeTextureResult r =
            meshioplusplus::bake_texture(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        val img = val::global("Uint8ClampedArray").new_(js_num(r.mImage.Size()));
        if (r.mImage.Size() > 0) {
            img.call<void>("set", val(emscripten::typed_memory_view(r.mImage.Size(),
                                                                    r.mImage.As<std::uint8_t>())));
        }
        out.set("image", img);
        out.set("width", static_cast<double>(o.mWidth));
        out.set("height", static_cast<double>(o.mHeight));
        out.set("vmin", r.mVMin);
        out.set("vmax", r.mVMax);
        out.set("coveredPixels", static_cast<double>(r.mCoveredPixels));
        val warns = val::array();
        for (const std::string& w : r.mWarnings)
            warns.call<void>("push", w);
        out.set("warnings", warns);
        return out;
    });
}

// thickness (roadmap 3.1.4): wall thickness or clearance per facet by a ray
// along its normal; options {other, direction ("auto" | "inward" |
// "outward"), maxDistance, threshold, region, regionOther}, all optional.
val thickness_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ThicknessOptions o;
        val other = val::undefined();
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the thickness options",
                {"other", "direction", "maxDistance", "threshold", "region", "regionOther",
                 "method", "coneAngle", "coneRays", "twoSided", "maxNormalDeviation"});
            if (rOptions.hasOwnProperty("other"))
                other = rOptions["other"];
            if (rOptions.hasOwnProperty("direction")) {
                const std::string d = rOptions["direction"].as<std::string>();
                if (d == "inward")
                    o.mDirection = meshioplusplus::ThicknessDirection::Inward;
                else if (d == "outward")
                    o.mDirection = meshioplusplus::ThicknessDirection::Outward;
                else if (d != "auto")
                    throw std::invalid_argument(
                        "meshio++: thickness: direction must be 'auto', 'inward' or 'outward'");
            }
            if (rOptions.hasOwnProperty("maxDistance"))
                o.mMaxDistance = rOptions["maxDistance"].as<double>();
            if (rOptions.hasOwnProperty("threshold"))
                o.mThreshold = rOptions["threshold"].as<double>();
            if (rOptions.hasOwnProperty("region"))
                o.mRegion = rOptions["region"].as<std::string>();
            if (rOptions.hasOwnProperty("regionOther"))
                o.mRegionTarget = rOptions["regionOther"].as<std::string>();
            if (rOptions.hasOwnProperty("method"))
                o.mMethod = meshioplusplus::thickness_method_from_name(
                    rOptions["method"].as<std::string>());
            if (rOptions.hasOwnProperty("coneAngle"))
                o.mConeAngleDeg = rOptions["coneAngle"].as<double>();
            if (rOptions.hasOwnProperty("coneRays"))
                o.mConeRays = static_cast<std::int64_t>(rOptions["coneRays"].as<double>());
            if (rOptions.hasOwnProperty("twoSided"))
                o.mTwoSided = rOptions["twoSided"].as<bool>();
            if (rOptions.hasOwnProperty("maxNormalDeviation"))
                o.mMaxNormalDeviationDeg = rOptions["maxNormalDeviation"].as<double>();
        }
        const bool two = !other.isUndefined() && !other.isNull();
        const meshioplusplus::Mesh mesh = val_to_mesh(rMeshObj);
        meshioplusplus::ThicknessResult r =
            two ? meshioplusplus::thickness(mesh, val_to_mesh(other), o)
                : meshioplusplus::thickness(mesh, o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("direction", std::string(r.mDirection == meshioplusplus::ThicknessDirection::Outward
                                             ? "outward"
                                             : "inward"));
        out.set("numCells", static_cast<double>(r.mNumCells));
        out.set("numHit", static_cast<double>(r.mNumHit));
        out.set("numMissed", static_cast<double>(r.mNumMissed));
        out.set("numBelow", static_cast<double>(r.mNumBelow));
        out.set("min", r.mMin);
        out.set("max", r.mMax);
        out.set("mean", r.mMean);
        out.set("minCell", static_cast<double>(r.mMinCell));
        out.set("minPoint", float64_array_from(r.mMinPoint.data(), 3));
        out.set("maxDistance", r.mMaxDistance);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        out.set("method",
                std::string(r.mMethod == meshioplusplus::ThicknessMethod::Sphere ? "sphere"
                            : r.mMethod == meshioplusplus::ThicknessMethod::Cone ? "cone"
                                                                                 : "ray"));
        out.set("p2", r.mP2);
        out.set("p95", r.mP95);
        return out;
    });
}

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

}  // namespace

// ---------------------------------------------------------------------
// Stateful sequence reader -- the second (and only other) stateful binding
// in this file, the same opaque-integer-handle-plus-free-functions shape as
// the XDMF writer above, for the same three reasons (see that block's
// comment). Mirrors the C API's mio_sequence_* handle exactly, except
// sequenceRead takes its read options per call (pointsOnly/arrays/lenient)
// rather than once at open time -- sequence_read_step() already takes a
// ReadOptions per call, so nothing forces the C API's baked-in choice here.
// ---------------------------------------------------------------------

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

}  // namespace

// --- Provenance (see doc/provenance.md) -----------------------------------
//
// Binds the C++ core directly (this package's pattern) rather than the flat C
// ABI. Exposed as begin/end plus setters; `index.mjs` wraps them in a
// `withProvenance(mode, fn)` callback so a throw inside the body cannot strand
// the scope. A thread-local stack of owned scopes gives the two calls a
// lifetime, exactly as the Python bridge and the C ABI already do -- the scope
// object itself never crosses into JS.
namespace {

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

EMSCRIPTEN_BINDINGS(meshioplusplus_wasm) {
    emscripten::function("readMesh", &read_mesh);
    emscripten::function("medMeshNames", &med_mesh_names_js);
    emscripten::function("readMedNamed", &med_read_named_js);
    emscripten::function("readOpenfoamCloud", &openfoam_read_cloud_js);
    emscripten::function("writeMedMulti", &med_write_multi_js);
    emscripten::function("readMeshSelective", &read_mesh_selective);
    emscripten::function("readMetadata", &read_metadata_js);
    emscripten::function("readerSupportsOptions", &reader_supports_options_js);
    emscripten::function("writeMesh", &write_mesh);
    emscripten::function("writeGltf", &write_gltf_mesh);
    emscripten::function("convert", &convert);
    emscripten::function("convertSurface", &convert_surface);
    emscripten::function("convertSurfaceOps", &convert_surface_ops);
    emscripten::function("surfaceBuffersOps", &surface_buffers_ops);
    emscripten::function("runPipeline", &run_pipeline_js);
    // Sequences (multi-file / transient datasets) over MEMFS paths -- the same
    // surface `convert`/`runPipeline` already work on. See doc/sequences.md.
    emscripten::function("sequenceEntries", &sequence_entries_js);
    emscripten::function("sequenceToTimeseries", &sequence_to_timeseries_js);
    emscripten::function("timeseriesToSequence", &timeseries_to_sequence_js);
    emscripten::function("resampleSequence", &resample_sequence_js);
    emscripten::function("blendSteps", &blend_steps_js);
    emscripten::function("numNodesPerCell", &num_nodes_per_cell_js);
    emscripten::function("topologicalDimension", &topological_dimension_js);
    emscripten::function("meshBackend", &mesh_backend_js);
    emscripten::function("parallelBackend", &parallel_backend_js);
    emscripten::function("hasCgnslib", &has_cgnslib_js);
    emscripten::function("hasOcct", &has_occt_js);
    emscripten::function("hasKahip", &has_kahip_js);
    emscripten::function("hasZstd", &has_zstd_js);
    emscripten::function("hasLz4", &has_lz4_js);
    emscripten::function("hasBzip2", &has_bzip2_js);
    emscripten::function("buildFlavour", &build_flavour_js);
    emscripten::function("availableFormats", &available_formats_js);
    emscripten::function("extractSurface", &extract_surface_js);
    emscripten::function("extractSkin", &extract_skin_js);
    emscripten::function("attachQuality", &attach_quality_js);
    emscripten::function("sniffFormat", &sniff_format_js);
    emscripten::function("detect", &detect_js);
    emscripten::function("reorder", &reorder_js);
    emscripten::function("computeBandwidth", &compute_bandwidth_js);
    emscripten::function("diff", &diff_js);
    emscripten::function("meshesEqual", &meshes_equal_js);
    emscripten::function("merge", &merge_js);
    emscripten::function("mergePartitions", &merge_partitions_js);
    emscripten::function("transform", &transform_js);
    emscripten::function("clean", &clean_js);
    emscripten::function("smooth", &smooth_js);
    emscripten::function("interpolate", &interpolate_js);
    emscripten::function("conservativeInterpolate", &conservative_interpolate_js);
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
    emscripten::function("slice", &slice_js);
    emscripten::function("sections", &sections_js);
    emscripten::function("fitCurves", &fit_curves_js);
    emscripten::function("silhouette", &silhouette_js);
    emscripten::function("writeStepElements", &write_step_elements_js);
    emscripten::function("tile", &tile_js);
    emscripten::function("measure", &measure_js);
    emscripten::function("removeIslands", &remove_islands_js);
    emscripten::function("flipNormals", &flip_normals_js);
    emscripten::function("clip", &clip_js);
    emscripten::function("offsetSurface", &offset_surface_js);
    emscripten::function("profileSolid", &profile_solid_js);
    emscripten::function("constrainPrimitives", &constrain_primitives_js);
    emscripten::function("recognizeHoles", &recognize_holes_js);
    emscripten::function("faceSupport", &face_support_js);
    emscripten::function("fitCadIterate", &fit_cad_iterate_js);
    emscripten::function("alignDatums", &align_datums_js);
    emscripten::function("measureElementPrimitive", &measure_element_primitive_js);
    emscripten::function("isosurface", &isosurface_js);
    emscripten::function("grid", &grid_js);
    emscripten::function("rectangle", &rectangle_js);
    emscripten::function("box", &box_js);
    emscripten::function("disk", &disk_js);
    emscripten::function("uvSphere", &uv_sphere_js);
    emscripten::function("icosaSphere", &icosa_sphere_js);
    emscripten::function("cylinder", &cylinder_js);
    emscripten::function("referenceTriangle", &reference_triangle_js);
    emscripten::function("ngon", &ngon_js);
    emscripten::function("annulus", &annulus_js);
    emscripten::function("lshape", &lshape_js);
    emscripten::function("plateWithHole", &plate_with_hole_js);
    emscripten::function("honeycomb", &honeycomb_js);
    emscripten::function("referenceCells", &reference_cells_js);
    emscripten::function("line", &line_js);
    emscripten::function("circle", &circle_js);
    emscripten::function("helix", &helix_js);
    emscripten::function("spherePoints", &sphere_points_js);
    emscripten::function("boxPoints", &box_points_js);
    emscripten::function("tetraSphere", &tetra_sphere_js);
    emscripten::function("octaSphere", &octa_sphere_js);
    emscripten::function("cubeSphere", &cube_sphere_js);
    emscripten::function("geoSphere", &geo_sphere_js);
    emscripten::function("torus", &torus_js);
    emscripten::function("moebius", &moebius_js);
    emscripten::function("tube", &tube_js);
    emscripten::function("cone", &cone_js);
    emscripten::function("capsule", &capsule_js);
    emscripten::function("boxSurface", &box_surface_js);
    emscripten::function("platonic", &platonic_js);
    emscripten::function("ball", &ball_js);
    emscripten::function("sphericalShell", &spherical_shell_js);
    emscripten::function("pipe", &pipe_js);
    emscripten::function("fichera", &fichera_js);
    emscripten::function("solidTorus", &solid_torus_js);
    emscripten::function("voxelize", &voxelize_js);
    emscripten::function("octree", &octree_js);
    emscripten::function("octreeMesh", &octree_mesh_js);
    emscripten::function("surfaceWatertightCheck", &surface_watertight_check_js);
    emscripten::function("sampleDistance", &sample_distance_js);
    emscripten::function("distanceToSurface", &distance_to_surface_js);
    emscripten::function("computeSdf", &compute_sdf_js);
    emscripten::function("gradient", &gradient_js);
    emscripten::function("hessian", &hessian_js);
    emscripten::function("estimateError", &estimate_error_js);
    emscripten::function("errorSize", &error_size_js);
    emscripten::function("checkConformity", &check_conformity_js);
    emscripten::function("checkTetrahedra", &check_tetrahedra_js);
    emscripten::function("splitNonManifold", &split_non_manifold_js);
    emscripten::function("fillHoles", &fill_holes_js);
    emscripten::function("fixCellOrientation", &fix_cell_orientation_js);
    emscripten::function("stitch", &stitch_js);
    emscripten::function("removeDegenerateFaces", &remove_degenerate_faces_js);
    emscripten::function("resolveSelfIntersections", &resolve_self_intersections_js);
    emscripten::function("wrap", &wrap_js);
    emscripten::function("repairLadder", &repair_ladder_js);
    emscripten::function("diagnose", &diagnose_js);
    emscripten::function("remesh", &remesh_js);
    emscripten::function("remeshVolume", &remesh_volume_js);
    emscripten::function("optimizeVolume", &optimize_volume_js);
    emscripten::function("adaptVolume", &adapt_volume_js);
    emscripten::function("adaptSurface", &adapt_surface_js);
    emscripten::function("computeCurvature", &compute_curvature_js);
    emscripten::function("computeNormals", &compute_normals_js);
    emscripten::function("featureEdges", &feature_edges_js);
    emscripten::function("segment", &segment_js);
    emscripten::function("selectRegion", &select_region_js);
    emscripten::function("fitPrimitives", &fit_primitives_js);
    emscripten::function("fitCad", &fit_cad_js);
    emscripten::function("refinePatches", &refine_patches_js);
    emscripten::function("tessellate", &tessellate_js);
    emscripten::function("igaRefine", &iga_refine_js);
    emscripten::function("igaSample", &iga_sample_js);
    emscripten::function("meshCadSurface", &mesh_cad_surface_js);
    emscripten::function("projectToCad", &project_to_cad_js);
    emscripten::function("boundaryLayer", &boundary_layer_js);
    emscripten::function("extrude", &extrude_js);
    emscripten::function("revolve", &revolve_js);
    emscripten::function("mirror", &mirror_js);
    emscripten::function("findIntersections", &find_intersections_js);
    emscripten::function("thickness", &thickness_js);
    emscripten::function("deviation", &deviation_js);
    emscripten::function("deviationRegions", &deviation_regions_js);
    emscripten::function("exaggerate", &exaggerate_js);
    emscripten::function("colorize", &colorize_js);
    emscripten::function("bakeTexture", &bake_texture_js);
    emscripten::function("tetrahedralize", &tetrahedralize_js);
    emscripten::function("hasNetgen", &has_netgen_js);
    emscripten::function("hasMmg", &has_mmg_js);
    emscripten::function("hasMmgElas", &has_mmg_elas_js);
    emscripten::function("adapt", &adapt_js);
    emscripten::function("discretizeLevelset", &discretize_levelset_js);
    emscripten::function("meshDomain", &mesh_domain_js);
    emscripten::function("move", &move_js);
    emscripten::function("metricFromHessian", &metric_from_hessian_js);
    emscripten::function("igaEvaluate", &iga_evaluate_js);
    emscripten::function("igaBezierExtract", &iga_bezier_extract_js);
    emscripten::function("igaRemoveKnots", &iga_remove_knots_js);
    emscripten::function("igaClosestPoint", &iga_closest_point_js);
    emscripten::function("render", &render_js);
    emscripten::function("renderText", &render_text_js);
    emscripten::function("renderPng", &render_png_js);
    emscripten::function("checkQuality", &check_quality_js);
    emscripten::function("hausdorffDistance", &hausdorff_distance_js);
    emscripten::function("massProperties", &mass_properties_js);
    emscripten::function("castRays", &cast_rays_js);
    emscripten::function("surfaceQueryCreate", &surface_query_create_js);
    emscripten::function("surfaceQueryNumTriangles", &surface_query_num_triangles_js);
    emscripten::function("surfaceQueryCastRays", &surface_query_cast_rays_js);
    emscripten::function("surfaceQueryClosestPoints", &surface_query_closest_points_js);
    emscripten::function("surfaceQueryFree", &surface_query_free_js);
    emscripten::function("filterPoints", &filter_points_js);
    emscripten::function("subsamplePoints", &subsample_points_js);
    emscripten::function("locatePoints", &locate_points_js);
    emscripten::function("editRegions", &edit_regions_js);
    emscripten::function("regionAdjacency", &region_adjacency_js);
    emscripten::function("findInterface", &find_interface_js);
    emscripten::function("contactPairs", &contact_pairs_js);
    emscripten::function("splitInterface", &split_interface_js);
    emscripten::function("matchPeriodicNodes", &match_periodic_nodes_js);
    emscripten::function("adjacency", &adjacency_js);
    emscripten::function("writeGraph", &write_graph_js);
    emscripten::function("repair", &repair_js);
    emscripten::function("shrinkwrap", &shrinkwrap_js);
    emscripten::function("sobolevDeform", &sobolev_deform_js);
    emscripten::function("geodesicDistance", &geodesic_distance_js);
    emscripten::function("parameterize", &parameterize_js);
    emscripten::function("convertCoordinates", &convert_coordinates_js);
    emscripten::function("prepareMetric", &prepare_metric_js);
    emscripten::function("errorMetric", &error_metric_js);
    emscripten::function("checkCurvedJacobian", &check_curved_jacobian_js);
    emscripten::function("untangleCurved", &untangle_curved_js);
    emscripten::function("sweepPath", &sweep_path_js);
    emscripten::function("loft", &loft_js);
    emscripten::function("sweepHex", &sweep_hex_js);
    emscripten::function("cleanQuads", &clean_quads_js);
    emscripten::function("pillowHex", &pillow_hex_js);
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
    emscripten::function("deformFfd", &deform_ffd_js);
    emscripten::function("deformRbf", &deform_rbf_js);
    emscripten::function("deformArap", &deform_arap_js);
    emscripten::function("deformCage", &deform_cage_js);
    emscripten::function("changeBasis", &change_basis_js);
    emscripten::function("criticalPoints", &critical_points_js);
    emscripten::function("registerRigid", &register_rigid_js);
    emscripten::function("registerLandmarks", &register_landmarks_js);
    emscripten::function("findSymmetryPlane", &find_symmetry_plane_js);
    emscripten::function("autoAlign", &auto_align_js);
    emscripten::function("estimateNormals", &estimate_normals_js);
    emscripten::function("reconstructSurface", &reconstruct_surface_js);
    emscripten::function("remeshQuads", &remesh_quads_js);
    emscripten::function("cutLevelSet", &cut_level_set_js);
    emscripten::function("cutQuadrature", &cut_quadrature_js);
    emscripten::function("hasCutcells", &has_cutcells_js);
    emscripten::function("convexHull", &convex_hull_js);
    emscripten::function("delaunay2d", &delaunay_2d_js);
    emscripten::function("delaunay3d", &delaunay_3d_js);
    emscripten::function("cropBbox", &crop_bbox_js);
    emscripten::function("cropPlane", &crop_plane_js);
    emscripten::function("cropPredicate", &crop_predicate_js);
    emscripten::function("split", &split_js);
    emscripten::function("convertCells", &convert_cells_ex_js);
    emscripten::function("subdivide", &subdivide_js);
    emscripten::function("agglomerate", &agglomerate_js);
    emscripten::function("tetToPoly", &tet_to_poly_js);
    emscripten::function("polyToTet", &poly_to_tet_js);
    emscripten::function("refine", &refine_js);
    emscripten::function("decimate", &decimate_js);
    emscripten::function("decimateVolume", &decimate_volume_js);
    emscripten::function("partition", &partition_ex_js);
    emscripten::function("partitionLabels", &partition_labels_js);
    emscripten::function("stats", &stats_js);
    emscripten::function("provenanceBegin", &provenance_begin_js);
    emscripten::function("provenanceEnd", &provenance_end_js);
    emscripten::function("provenanceNote", &provenance_note_js);
    emscripten::function("provenanceSetSource", &provenance_set_source_js);
    emscripten::function("provenanceSetTarget", &provenance_set_target_js);
    emscripten::function("readProvenance", &read_provenance_js);
    emscripten::function("dataDrop", &data_drop_js);
    emscripten::function("dataKeep", &data_keep_js);
    emscripten::function("dataRename", &data_rename_js);
    emscripten::function("setsToData", &sets_to_data_js);
    emscripten::function("dataToSets", &data_to_sets_js);
    emscripten::function("dataPointToCell", &data_point_to_cell_js);
    emscripten::function("dataCellToPoint", &data_cell_to_point_js);
    emscripten::function("dataCalc", &data_calc_js);
    emscripten::function("dataCondition", &data_condition_js);
    emscripten::function("tensorInvariants", &tensor_invariants_js);
    emscripten::function("dataInfo", &data_info_js);
    emscripten::function("dataIntegrate", &data_integrate_js);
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
