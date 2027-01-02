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

// The conversions between JS values and meshes, and the per-format metadata that travels with a
// mesh. System includes
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

// External includes
#include <emscripten/bind.h>
#include <emscripten/val.h>

// Project includes
#include "meshioplusplus/brep.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/cad_json.hpp"
#include "meshioplusplus/formats/ansysinp.hpp"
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
#include "meshioplusplus/formats/exodus.hpp"
#include "meshioplusplus/properties.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/write_options.hpp"
#include "meshioplusplus/read_options.hpp"
#include "js_bindings_internal.hpp"

namespace meshioplusplus_js {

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

val cell_maps_to_val(const std::vector<NDArray>& rMaps) {
    val out = val::array();
    for (const NDArray& m : rMaps)
        out.call<void>("push", ndarray_to_int32_array(m));
    return out;
}

namespace {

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

}  // namespace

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

namespace {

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

}  // namespace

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

namespace {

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

}  // namespace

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
#endif

#ifdef MESHIOPLUSPLUS_HAS_HDF5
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
#endif

namespace {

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

}  // namespace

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

namespace {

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

}  // namespace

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

namespace {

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

}  // namespace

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

namespace {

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

}  // namespace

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

namespace {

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

}  // namespace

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

namespace {

#ifdef MESHIOPLUSPLUS_HAS_NETCDF
// --- Exodus --------------------------------------------------------------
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
#endif

#ifdef MESHIOPLUSPLUS_HAS_NETCDF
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
#endif

}  // namespace

Mesh read_with_info(const std::string& rPath, const std::string& rFormat,
                    const meshioplusplus::ReadOptions& rOptions, val& rInfoOut,
                    [[maybe_unused]] const meshioplusplus::CadReadOptions& rCad) {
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
    // STEP in every artifact: the triangles an AP242 file stores need no kernel.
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
    throw meshioplusplus::WriteError("meshio++ (wasm): '" + rFormat +
                                     "' has no side-channel info writer in this build" +
                                     compiled_out_hint(rFormat) +
                                     " (writable info formats: openfoam, mdpa, ansysinp, unv, "
                                     "gmsh, med, mfem, cad_json, exodus)");
}

}  // namespace meshioplusplus_js
