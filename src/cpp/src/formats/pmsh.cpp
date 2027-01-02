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
//
// PhysicsNeMo's `.pmsh`, a tensordict memory map written by hand; see
// doc/formats/pmsh.md. Python twin: src/python/meshioplusplus/pmsh/_pmsh.py.

// System includes
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <set>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/pmsh.hpp"
#include "meshioplusplus/detail/byteswap.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/zarr.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "../detail/json_value.hpp"
#include "../detail/open_source.hpp"
#include "../detail/simplex_store.hpp"

namespace meshioplusplus {

namespace {

namespace fs = std::filesystem;
using detail::JsonValue;

constexpr const char* kPmshMeshType = "<class 'physicsnemo.mesh.mesh.Mesh'>";
constexpr const char* kPmshDictType = "<class 'tensordict._td.TensorDict'>";

/// A dtype's `str(torch.dtype)`.
struct PmshDtype {
    DType mDtype;
    const char* mName;
};
constexpr std::array<PmshDtype, 7> kPmshDtypes = {{{DType::Float32, "torch.float32"},
                                                   {DType::Float64, "torch.float64"},
                                                   {DType::Int8, "torch.int8"},
                                                   {DType::Int16, "torch.int16"},
                                                   {DType::Int32, "torch.int32"},
                                                   {DType::Int64, "torch.int64"},
                                                   {DType::UInt8, "torch.uint8"}}};

[[noreturn]] void pmsh_fail(const std::string& rWhat) {
    throw ReadError("meshio++: pmsh: " + rWhat);
}

/// Bytes between the blob's little-endian order and this machine's.
void pmsh_order(std::byte* pData, std::size_t Count, std::size_t ItemSize) {
    if constexpr (std::endian::native == std::endian::big)
        for (std::size_t i = 0; i < Count; ++i)
            detail::bswap_inplace(reinterpret_cast<char*>(pData) + i * ItemSize,
                                  static_cast<int>(ItemSize));
}

/// One array of a store, from its entry in the `meta.json` of @p rDir.
NDArray pmsh_read_leaf(const fs::path& rDir, const std::string& rName, const JsonValue& rEntry,
                       std::set<std::string>& rBools, std::set<std::string>& rHalves) {
    if (!detail::store_is_name(rName))
        pmsh_fail("'" + rName + "' cannot be the name of an array");
    const std::vector<std::size_t> shape = detail::store_shape(rEntry.Find("shape"), "pmsh", rName);
    const JsonValue* p_type = rEntry.Find("dtype");
    const std::string torch = p_type && p_type->IsString() ? p_type->mString : "";
    const bool half = torch == "torch.float16";
    DType dtype = half ? DType::Float32 : DType::UInt8;
    if (half) {
        rHalves.insert(rName);
    } else if (torch == "torch.bool") {
        rBools.insert(rName);
    } else {
        const PmshDtype* p_found = nullptr;
        for (const PmshDtype& r_known : kPmshDtypes)
            if (torch == r_known.mName)
                p_found = &r_known;
        if (!p_found)
            pmsh_fail("unknown dtype '" + torch + "' for '" + rName + "'");
        dtype = p_found->mDtype;
    }
    const std::size_t stored = half ? 2 : dtype_size(dtype);
    const std::size_t nbytes = detail::store_nbytes(shape, stored, "pmsh");

    const fs::path path = rDir / (rName + ".memmap");
    std::error_code error;
    if (!fs::is_regular_file(path, error)) {
        // tensordict stores no blob for an empty tensor; any other absence is a loss.
        if (nbytes != 0)
            pmsh_fail("'" + path.string() + "' is missing but its meta declares a non-empty shape");
        return NDArray::Uninit(dtype, shape);
    }
    const detail::FileSource source =
        detail::open_source(path.string(), "meshio++: pmsh: cannot open '" + path.string() + "'");
    if (source.View().size() < nbytes)
        pmsh_fail("'" + path.string() + "' has " + std::to_string(source.View().size()) +
                  " bytes where its meta declares " + std::to_string(nbytes));
    NDArray out = NDArray::Uninit(dtype, shape);
    if (half) {
        detail::store_half_to_float(reinterpret_cast<const unsigned char*>(source.View().data()),
                                    out.Size(), out.As<float>());
    } else if (nbytes != 0) {
        std::memcpy(out.Data(), source.View().data(), nbytes);
        pmsh_order(out.Data(), out.Size(), stored);
    }
    return out;
}

JsonValue pmsh_meta(const fs::path& rDir) {
    std::error_code error;
    if (!fs::is_regular_file(rDir / "meta.json", error))
        pmsh_fail("'" + rDir.string() + "' has no meta.json");
    JsonValue meta = detail::store_read_json(rDir / "meta.json", "pmsh");
    if (!meta.IsObject())
        pmsh_fail("'" + rDir.string() + "' has a meta.json that is no object");
    return meta;
}

/// An array's entry in a `meta.json`, as tensordict writes it.
JsonValue pmsh_leaf_entry(const NDArray& rValues, const std::string& rName, bool IsBool = false) {
    const char* p_torch = nullptr;
    for (const PmshDtype& r_known : kPmshDtypes)
        if (rValues.Dtype() == r_known.mDtype)
            p_torch = r_known.mName;
    if (!p_torch)
        throw WriteError("meshio++: pmsh: the dtype of '" + rName +
                         "' has no torch counterpart (an unsigned integer wider than 8 bits)");
    if (IsBool)
        p_torch = "torch.bool";
    JsonValue shape = JsonValue::Array();
    for (const std::size_t n : rValues.Shape())
        shape.Push(JsonValue::Integer(static_cast<std::int64_t>(n)));
    JsonValue entry = JsonValue::Object();
    entry.Add("device", JsonValue::String("cpu"));
    entry.Add("shape", std::move(shape));
    entry.Add("dtype", JsonValue::String(p_torch));
    entry.Add("is_nested", JsonValue::Boolean(false));
    return entry;
}

void pmsh_write_blob(const fs::path& rDir, const std::string& rName, NDArray& rValues) {
    if (rValues.Size() == 0)
        return;
    pmsh_order(rValues.Data(), rValues.Size(), dtype_size(rValues.Dtype()));
    detail::store_write_file(
        rDir / (rName + ".memmap"),
        std::string_view(reinterpret_cast<const char*>(rValues.Data()), rValues.Nbytes()), "pmsh");
}

void pmsh_write_meta(const fs::path& rDir, const JsonValue& rMeta) {
    detail::store_write_file(rDir / "meta.json", detail::write_json(rMeta, 0), "pmsh");
}

}  // namespace

Mesh read_pmsh(const std::string& rPath, StoreReport* pReport) {
    const fs::path root(rPath);
    std::error_code error;
    if (!fs::is_directory(root, error))
        pmsh_fail("'" + rPath +
                  "' is not a directory; a .pmsh store is a directory of memory-mapped arrays, "
                  "not a single file");
    // The name says what the directory is for, its contents which codec it uses.
    if (fs::is_regular_file(root / "zarr.json", error))
        return read_zarr(rPath, pReport);

    const JsonValue declared = pmsh_meta(root);
    const JsonValue* p_type = declared.Find("_type");
    if (!p_type || p_type->mString != kPmshMeshType)
        pmsh_fail("'" + rPath + "' declares _type '" + (p_type ? p_type->mString : "") +
                  "'; only \"" + kPmshMeshType + "\" is supported (a .pdmsh DomainMesh is not)");

    const fs::path inner = root / "_tensordict";
    const JsonValue meta = pmsh_meta(inner);
    const JsonValue* p_points = meta.Find("points");
    if (!p_points)
        pmsh_fail("'" + rPath + "' declares no points array");

    StoreReport report;
    detail::SimplexPayload payload;
    std::set<std::string> halves;
    std::set<std::string> bools;
    payload.mPoints = pmsh_read_leaf(inner, "points", *p_points, bools, halves);
    if (const JsonValue* p_cells = meta.Find("cells")) {
        payload.mCells = pmsh_read_leaf(inner, "cells", *p_cells, bools, halves);
        if (payload.mCells.Dtype() != DType::Int64)
            pmsh_fail("cells is not an int64 array");
    }
    for (std::size_t g = 0; g < 3; ++g) {
        const fs::path dir = inner / detail::kStoreGroups[g];
        if (!fs::is_regular_file(dir / "meta.json", error))
            continue;
        const JsonValue group = pmsh_meta(dir);
        halves.clear();
        for (const auto& [name, entry] : group.mMembers) {
            if (!entry.IsObject())
                continue;  // the group's own shape, device and type
            if (!entry.Find("shape") || !entry.Find("dtype")) {
                report.mNotes.push_back(std::string("'") + detail::kStoreGroups[g] + "/" + name +
                                        "' is a nested group; meshio++ data dictionaries are "
                                        "flat, so it was dropped");
                continue;
            }
            payload.mGroups[g].emplace_back(
                name, pmsh_read_leaf(dir, name, entry, payload.mBools[g], halves));
        }
        for (const std::string& r_name : halves)
            report.mRetyped.push_back({detail::kStoreGroups[g], r_name, "float16"});
    }
    Mesh mesh = detail::simplex_payload_mesh(payload, "pmsh");
    detail::store_tell(report.mNotes, pReport ? &pReport->mNotes : nullptr, "pmsh");
    if (pReport)
        pReport->mRetyped = std::move(report.mRetyped);
    return mesh;
}

void write_pmsh(const std::string& rPath, const Mesh& rMesh, const PmshWriteOptions& rOptions,
                std::vector<std::string>* pNotes) {
    detail::SimplexPayload payload =
        detail::simplex_payload(rMesh, rOptions.mManifoldDim, rOptions.mFloat32);
    detail::store_safe_names(payload, {"shape", "device", "_type"});

    // Every entry first: an array that cannot be written must not cost an earlier store.
    JsonValue meta = JsonValue::Object();
    meta.Add("points", pmsh_leaf_entry(payload.mPoints, "points"));
    meta.Add("cells", pmsh_leaf_entry(payload.mCells, "cells"));
    const std::size_t rows[] = {payload.mPoints.Shape()[0], payload.mCells.Shape()[0]};
    std::vector<JsonValue> groups;
    for (std::size_t g = 0; g < 3; ++g) {
        JsonValue group_entry = JsonValue::Object();
        group_entry.Add("type", JsonValue::String("TensorDict"));
        meta.Add(detail::kStoreGroups[g], std::move(group_entry));
        JsonValue group = JsonValue::Object();
        for (const auto& [name, values] : payload.mGroups[g])
            group.Add(name, pmsh_leaf_entry(values, name, payload.mBools[g].contains(name)));
        JsonValue batch = JsonValue::Array();
        if (g < 2)
            batch.Push(JsonValue::Integer(static_cast<std::int64_t>(rows[g])));
        group.Add("shape", std::move(batch));
        group.Add("device", JsonValue::String("cpu"));
        group.Add("_type", JsonValue::String(kPmshDictType));
        groups.push_back(std::move(group));
    }
    meta.Add("shape", JsonValue::Array());
    meta.Add("device", JsonValue::String("cpu"));
    meta.Add("_type", JsonValue::String(kPmshDictType));

    const fs::path root(rPath);
    detail::store_prepare(root, "meta.json", "pmsh");
    JsonValue type = JsonValue::Object();
    type.Add("_type", JsonValue::String(kPmshMeshType));
    pmsh_write_meta(root, type);
    const fs::path inner = root / "_tensordict";
    pmsh_write_meta(inner, meta);
    pmsh_write_blob(inner, "points", payload.mPoints);
    pmsh_write_blob(inner, "cells", payload.mCells);
    for (std::size_t g = 0; g < 3; ++g) {
        const fs::path dir = inner / detail::kStoreGroups[g];
        pmsh_write_meta(dir, groups[g]);
        for (auto& [name, values] : payload.mGroups[g])
            pmsh_write_blob(dir, name, values);
    }
    detail::store_tell(payload.mNotes, pNotes, "pmsh");
}

}  // namespace meshioplusplus
