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
#include <algorithm>
#include <bit>
#include <cstring>
#include <limits>
#include <map>
#include <set>
#include <system_error>

// Project includes
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/types.hpp"
#include "open_source.hpp"
#include "simplex_store.hpp"
#include "string_field.hpp"
#include "typed_view.hpp"

namespace meshioplusplus::detail {

namespace {

/// How the markers of arrays of truth values (`string_field.hpp`) call each group.
constexpr const char* kStoreBoolPlaces[] = {"point", "cell", "field"};

constexpr const char* kSimplexOfDim[] = {"vertex", "line", "triangle", "tetra"};

int sstore_dim(const std::string& rType) {
    const auto& r_dims = topological_dimension();
    const auto it = r_dims.find(rType.starts_with("polygon") ? std::string("polygon") : rType);
    if (it != r_dims.end())
        return it->second;
    return rType.starts_with("polyhedron") ? 3 : -1;
}

NDArray sstore_copy(const NDArray& rA) {
    NDArray out = NDArray::Uninit(rA.Dtype(), rA.Shape());
    if (rA.Nbytes() != 0)
        std::memcpy(out.Data(), rA.Data(), rA.Nbytes());
    return out;
}

/// The rows of several arrays one after another; they agree in type and row shape.
NDArray sstore_concat(const std::vector<const NDArray*>& rParts, const std::string& rName) {
    std::vector<std::size_t> shape = rParts.front()->Shape();
    for (std::size_t i = 1; i < rParts.size(); ++i) {
        const std::vector<std::size_t>& r_other = rParts[i]->Shape();
        if (rParts[i]->Dtype() != rParts.front()->Dtype() || r_other.size() != shape.size() ||
            !std::equal(r_other.begin() + 1, r_other.end(), shape.begin() + 1))
            throw Unsupported("cell_data '" + rName + "' differs between blocks in type or width");
        shape[0] += r_other[0];
    }
    NDArray out = NDArray::Uninit(rParts.front()->Dtype(), shape);
    std::byte* p_to = out.Data();
    for (const NDArray* p_part : rParts) {
        if (p_part->Nbytes() != 0)
            std::memcpy(p_to, p_part->Data(), p_part->Nbytes());
        p_to += p_part->Nbytes();
    }
    return out;
}

/// Truth values as one byte each.
NDArray sstore_bytes(const NDArray& rValues) {
    NDArray out = NDArray::Uninit(DType::UInt8, rValues.Shape());
    for (std::size_t i = 0; i < out.Size(); ++i)
        out.As<std::uint8_t>()[i] = read_int(rValues, i) != 0 ? 1 : 0;
    return out;
}

/// The point and cell blocks of @p rMesh with only simplices at @p Dim, when they are not.
Mesh sstore_simplices(const Mesh& rMesh) {
    ConvertCellsOptions options;
    options.mMode = ConvertCellsMode::Linearize;
    const ConvertCellsResult linear = convert_cells(rMesh, options);
    options.mMode = ConvertCellsMode::Simplexify;
    return convert_cells(linear.mMesh, options).mMesh;
}

void sstore_collect(const Mesh& rMesh, int Target, bool Float32, SimplexPayload& rOut) {
    const std::string simplex = kSimplexOfDim[Target];
    std::vector<std::size_t> kept;
    std::string dropped;
    std::size_t rows = 0;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cells = rMesh.Cells(b);
        if (cells.Type() == simplex) {
            kept.push_back(b);
            rows += cells.NumCells();
            continue;
        }
        dropped += (dropped.empty() ? "" : ", ") + std::string(cells.Type()) + " x " +
                   std::to_string(cells.NumCells());
    }
    if (!dropped.empty())
        rOut.mNotes.emplace_back("physicsnemo.mesh.Mesh is single-manifold-dim; dropped " + dropped +
                                 " -- export each dimension as its own Mesh");
    if (kept.empty() && rMesh.NumCellBlocks() != 0)
        rOut.mNotes.emplace_back("no cells at the selected dimension survive; points only");

    const std::size_t width = kept.empty() ? 1 : static_cast<std::size_t>(Target) + 1;
    rOut.mCells = NDArray::Uninit(DType::Int64, {rows, width});
    std::int64_t* p_cell = rOut.mCells.As<std::int64_t>();
    for (const std::size_t b : kept) {
        const auto cells = rMesh.Cells(b);
        const Int64View view(cells.Conn());
        p_cell = std::copy_n(view.Data(), cells.Conn().Size(), p_cell);
    }

    const auto add = [&](std::size_t Group, const std::string& rName, NDArray Values) {
        if (is_bool_array(rMesh, kStoreBoolPlaces[Group], rName)) {
            rOut.mBools[Group].insert(rName);
            if (Values.Dtype() != DType::UInt8)  // a backend that widens integers
                Values = sstore_bytes(Values);
        }
        rOut.mGroups[Group].emplace_back(rName, std::move(Values));
    };
    for (const std::string& r_name : rMesh.PointDataNames())
        add(0, r_name, sstore_copy(rMesh.PointData(r_name)));
    if (!kept.empty())
        for (const std::string& r_name : rMesh.CellDataNames()) {
            std::vector<const NDArray*> parts;
            parts.reserve(kept.size());
            for (const std::size_t b : kept)
                parts.push_back(&rMesh.CellData(r_name, b));
            add(1, r_name, sstore_concat(parts, r_name));
        }
    for (const std::string& r_name : rMesh.FieldDataNames()) {
        if (is_string_or_bool_meta_key(rMesh, r_name))
            continue;
        if (rMesh.HasFieldData(string_offsets_key(r_name)))
            rOut.mNotes.push_back("field_data '" + r_name + "' is non-numeric and was dropped");
        else
            add(2, r_name, sstore_copy(rMesh.FieldData(r_name)));
    }

    std::set<std::string> regions;
    for (std::size_t r = 0; r < rMesh.NumRegions(); ++r)
        regions.insert(rMesh.Region(r).mName);
    if (!regions.empty()) {
        std::string names;
        for (const std::string& r_name : regions)
            names += (names.empty() ? "'" : ", '") + r_name + "'";
        rOut.mNotes.push_back("regions [" + names +
                              "] have no physicsnemo.mesh slot and were dropped -- encode "
                              "membership as features via graph_sample's one-hots");
    }

    const NDArray& r_points = rMesh.Points();
    const DoubleView points(r_points);
    rOut.mPoints = NDArray::Uninit(Float32 ? DType::Float32 : DType::Float64, r_points.Shape());
    if (Float32)
        std::transform(points.Data(), points.Data() + r_points.Size(), rOut.mPoints.As<float>(),
                       [](double v) { return static_cast<float>(v); });
    else
        std::copy_n(points.Data(), r_points.Size(), rOut.mPoints.As<double>());
}

}  // namespace

SimplexPayload simplex_payload(const Mesh& rMesh, std::int32_t ManifoldDim, bool Float32) {
    std::set<int> dims;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const std::string type(rMesh.Cells(b).Type());
        const int dim = sstore_dim(type);
        if (dim < 0)
            throw Unsupported("the dimension of cell type '" + type + "' is unknown");
        dims.insert(dim);
    }
    int target = dims.empty() ? 0 : *dims.rbegin();
    if (ManifoldDim != -1) {
        if (ManifoldDim < 0 || ManifoldDim > 3)
            throw WriteError("meshio++: to_physicsnemo: manifold_dim must be 'auto' or 0..3, not " +
                             std::to_string(ManifoldDim));
        target = ManifoldDim;
        if (!dims.empty() && !dims.contains(target))
            throw WriteError("meshio++: to_physicsnemo: the mesh has no dimension-" +
                             std::to_string(target) + " cells");
    }
    if (target > static_cast<int>(rMesh.PointDim()))
        throw WriteError("meshio++: to_physicsnemo: manifold dimension " + std::to_string(target) +
                         " exceeds the spatial dimension " + std::to_string(rMesh.PointDim()) +
                         " -- a tetra Mesh needs 3-D points (physicsnemo.mesh.Mesh's own "
                         "constraint)");

    SimplexPayload out;
    const std::string simplex = kSimplexOfDim[target];
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const std::string type(rMesh.Cells(b).Type());
        if (sstore_dim(type) != target || type == simplex)
            continue;
        out.mNotes.push_back("non-" + simplex + " dimension-" + std::to_string(target) +
                             " cells were tessellated (linearize + simplexify); cell_data rows "
                             "replicated to children");
        sstore_collect(sstore_simplices(rMesh), target, Float32, out);
        return out;
    }
    sstore_collect(rMesh, target, Float32, out);
    return out;
}

Mesh simplex_payload_mesh(SimplexPayload& rPayload, const char* pFormat) {
    const std::string format = std::string("meshio++: ") + pFormat + ": ";
    if (rPayload.mPoints.Ndim() != 2)
        throw ReadError(format + "points is not a table of coordinates");
    Mesh mesh;
    const std::size_t num_points = rPayload.mPoints.Shape()[0];
    mesh.AssignPoints(std::move(rPayload.mPoints));
    std::size_t num_cells = 0;
    if (rPayload.mCells.Size() != 0) {
        const std::vector<std::size_t>& r_shape = rPayload.mCells.Shape();
        const std::size_t width = r_shape.size() == 2 ? r_shape[1] : 0;
        if (width < 1 || width > 4)
            throw ReadError(format + "cells with " + std::to_string(width) +
                            " nodes per row map to no simplex (vertex/line/triangle/tetra)");
        num_cells = r_shape[0];
        const std::int64_t* p_node = rPayload.mCells.As<std::int64_t>();
        if (!std::all_of(p_node, p_node + rPayload.mCells.Size(), [&](std::int64_t n) {
                return n >= 0 && static_cast<std::uint64_t>(n) < num_points;
            }))
            throw ReadError(format + "a cell names a point that is not there");
        mesh.AddCellBlock(kSimplexOfDim[width - 1], std::move(rPayload.mCells));
    }
    const std::size_t rows[] = {num_points, num_cells};
    for (std::size_t g = 0; g < 2; ++g)
        for (const auto& [name, values] : rPayload.mGroups[g])
            if (values.Ndim() == 0 || values.Shape()[0] != rows[g])
                throw ReadError(format + kStoreGroups[g] + " '" + name + "' has not " +
                                std::to_string(rows[g]) + " rows");
    for (auto& [name, values] : rPayload.mGroups[0])
        mesh.AddPointData(name, std::move(values));
    if (num_cells != 0)
        for (auto& [name, values] : rPayload.mGroups[1]) {
            std::vector<NDArray> blocks;
            blocks.push_back(std::move(values));
            mesh.AddCellData(name, std::move(blocks));
        }
    for (auto& [name, values] : rPayload.mGroups[2])
        mesh.AddFieldData(name, std::move(values));
    for (std::size_t g = 0; g < 3; ++g)
        if (g != 1 || num_cells != 0)
            for (const std::string& r_name : rPayload.mBools[g])
                set_bool_marker(mesh, kStoreBoolPlaces[g], r_name);
    return mesh;
}

bool store_is_name(std::string_view Name) {
    return !Name.empty() && Name != "." && Name != ".." &&
           Name.find_first_of(std::string_view("/\\\0", 3)) == std::string_view::npos;
}

void store_safe_names(SimplexPayload& rPayload, const std::vector<std::string>& rReserved) {
#ifdef _WIN32
    constexpr std::string_view kForbidden = "/\\<>:\"|?*";
#else
    constexpr std::string_view kForbidden = "/\\";
#endif
    for (std::size_t g = 0; g < 3; ++g) {
        std::set<std::string> taken(rReserved.begin(), rReserved.end());
        std::set<std::string> bools;
        for (auto& [name, values] : rPayload.mGroups[g]) {
            std::string safe = name;
            for (char& r_c : safe)
                if (static_cast<unsigned char>(r_c) < 0x20 ||
                    kForbidden.find(r_c) != std::string_view::npos)
                    r_c = '_';
            while (safe.empty() || safe == "." || safe == ".." || taken.contains(safe))
                safe += '_';
            taken.insert(safe);
            if (rPayload.mBools[g].contains(name))
                bools.insert(safe);
            if (safe == name)
                continue;
            rPayload.mNotes.push_back(std::string(kStoreGroups[g]) + " '" + name +
                                      "' is stored as '" + safe +
                                      "': the names of a store are file names");
            name = safe;
        }
        rPayload.mBools[g] = std::move(bools);
    }
}

void store_prepare(const std::filesystem::path& rRoot, const char* pMarker, const char* pFormat) {
    std::error_code error;
    if (std::filesystem::exists(rRoot, error)) {
        if (!std::filesystem::is_directory(rRoot, error) ||
            !std::filesystem::is_regular_file(rRoot / pMarker, error))
            throw WriteError(std::string("meshio++: ") + pFormat + ": '" + rRoot.string() +
                             "' exists and is not a " + pFormat + " store (no " + pMarker +
                             "); refusing to remove it");
        std::filesystem::remove_all(rRoot, error);
    }
    if (!error)
        std::filesystem::create_directories(rRoot, error);
    if (error)
        throw WriteError(std::string("meshio++: ") + pFormat + ": cannot create '" +
                         rRoot.string() + "': " + error.message());
}

JsonValue store_read_json(const std::filesystem::path& rPath, const char* pFormat) {
    const FileSource source =
        open_source(rPath.string(),
                    std::string("meshio++: ") + pFormat + ": cannot open '" + rPath.string() + "'");
    return parse_json(source.View(), pFormat);
}

void store_write_file(const std::filesystem::path& rPath, std::string_view Bytes,
                      const char* pFormat) {
    std::error_code error;
    std::filesystem::create_directories(rPath.parent_path(), error);
    auto out = make_classic_ofstream(rPath, std::ios::binary);
    out.write(Bytes.data(), static_cast<std::streamsize>(Bytes.size()));
    out.close();
    if (!out)
        throw WriteError(std::string("meshio++: ") + pFormat + ": cannot write '" + rPath.string() +
                         "'");
}

void store_tell(std::vector<std::string>& rNotes, std::vector<std::string>* pNotes,
                const char* pFormat) {
    if (pNotes) {
        pNotes->insert(pNotes->end(), rNotes.begin(), rNotes.end());
        return;
    }
    for (const std::string& r_note : rNotes)
        log::warn("{}: {}", pFormat, r_note);
}

void store_half_to_float(const unsigned char* pSrc, std::size_t Count, float* pDst) {
    for (std::size_t i = 0; i < Count; ++i) {
        const auto half = static_cast<std::uint32_t>(pSrc[2 * i] | (pSrc[2 * i + 1] << 8));
        const std::uint32_t sign = (half & 0x8000U) << 16;
        const std::uint32_t exponent = (half >> 10) & 0x1FU;
        const std::uint32_t mantissa = half & 0x3FFU;
        if (exponent == 0) {
            // Zero and the subnormals: mantissa * 2^-24, exact in a float.
            const float value = static_cast<float>(mantissa) / 16777216.0F;
            pDst[i] = sign ? -value : value;
            continue;
        }
        const std::uint32_t wide = exponent == 31 ? 255U : exponent + 112U;
        pDst[i] = std::bit_cast<float>(sign | (wide << 23) | (mantissa << 13));
    }
}

std::size_t store_nbytes(const std::vector<std::size_t>& rShape, std::size_t ItemSize,
                         const char* pFormat) {
    std::size_t out = ItemSize;
    for (const std::size_t n : rShape) {
        if (n != 0 && out > std::numeric_limits<std::ptrdiff_t>::max() / n)
            throw ReadError(std::string("meshio++: ") + pFormat + ": an array is too large");
        out *= n;
    }
    return out;
}

std::vector<std::size_t> store_shape(const JsonValue* pShape, const char* pFormat,
                                     const std::string& rName) {
    std::vector<std::size_t> out;
    bool ok = pShape && pShape->IsArray() && pShape->mItems.size() <= 32;
    if (ok)
        for (const JsonValue& r_extent : pShape->mItems) {
            ok = ok && r_extent.IsNumber() && r_extent.mIsInteger && r_extent.mInteger >= 0;
            out.push_back(ok ? static_cast<std::size_t>(r_extent.mInteger) : 0);
        }
    if (!ok)
        throw ReadError(std::string("meshio++: ") + pFormat + ": '" + rName + "' has no shape");
    return out;
}

}  // namespace meshioplusplus::detail
