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

// The content of a tile: its data arrays, their metadata, and its .glb. See
// operations/tile_content.hpp.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "tile_content.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/surface_distance.hpp"
#include "meshioplusplus/detail/surface_normals.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "../detail/hash_utils.hpp"
#include "../detail/little_endian.hpp"
#include "../detail/typed_view.hpp"
#include "../formats/gltf_meshopt.hpp"

namespace meshioplusplus::detail {
namespace {

constexpr int kTileUInt16 = 5123;
constexpr int kTileUInt32 = 5125;
constexpr int kTileFloat32 = 5126;
constexpr int kTileArrayBuffer = 34962;
constexpr int kTileElementBuffer = 34963;
constexpr double kTileHalfSqrt2 = 0.70710678118654757;
/// A `float32` feature ID is exact up to here.
constexpr std::size_t kTileMaxFeatures = std::size_t{1} << 24;

bool tile_dtype_integer(DType Type) {
    return Type != DType::Float32 && Type != DType::Float64;
}

// A property id: `[A-Za-z_][A-Za-z0-9_]*`, with a suffix when it is taken.
std::string tile_property_id(const std::string& rName, std::vector<std::string>& rTaken) {
    std::string base;
    for (const char c : rName) {
        const bool ok =
            (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') || c == '_';
        base += ok ? c : '_';
    }
    if (base.empty() || (base[0] >= '0' && base[0] <= '9'))
        base.insert(base.begin(), '_');
    std::string id = base;
    for (int suffix = 2; std::find(rTaken.begin(), rTaken.end(), id) != rTaken.end(); ++suffix)
        id = base + "_" + std::to_string(suffix);
    rTaken.push_back(id);
    return id;
}

const char* tile_component_name(TileCellColumn::Type Type) {
    switch (Type) {
        case TileCellColumn::Type::Int32:
            return "INT32";
        case TileCellColumn::Type::Int64:
            return "INT64";
        case TileCellColumn::Type::Float32:
            return "FLOAT32";
        default:
            return "FLOAT64";
    }
}

// `SCALAR` or `VECn` of a property; more components than four are an array.
JsonValue tile_property(const std::string& rName, std::size_t NumComp, const char* pComponent) {
    JsonValue p = JsonValue::Object();
    p.Add("name", JsonValue::String(rName));
    const bool vec = NumComp >= 2 && NumComp <= 4;
    p.Add("type", JsonValue::String(vec ? "VEC" + std::to_string(NumComp) : "SCALAR"));
    p.Add("componentType", JsonValue::String(pComponent));
    if (NumComp > 4) {
        p.Add("array", JsonValue::Boolean(true));
        p.Add("count", JsonValue::Integer(static_cast<std::int64_t>(NumComp)));
    }
    p.Add("required", JsonValue::Boolean(true));
    return p;
}

JsonValue tile_numbers(const std::vector<double>& rValues) {
    if (rValues.size() == 1)
        return JsonValue::Number(rValues[0]);
    JsonValue a = JsonValue::Array();
    for (const double v : rValues)
        a.Push(JsonValue::Number(v));
    return a;
}

JsonValue tile_range_json(const TileRange& rRange) {
    JsonValue o = JsonValue::Object();
    if (!rRange.mSeen)
        return o;
    o.Add("min", tile_numbers(rRange.mMin));
    o.Add("max", tile_numbers(rRange.mMax));
    if (rRange.mMin.size() > 1) {
        JsonValue extras = JsonValue::Object();
        JsonValue magnitude = JsonValue::Array();
        magnitude.Push(JsonValue::Number(rRange.mMagnitudeMin));
        magnitude.Push(JsonValue::Number(rRange.mMagnitudeMax));
        extras.Add("magnitude", std::move(magnitude));
        o.Add("extras", std::move(extras));
    }
    return o;
}

// One element of a column in its stored type.
void tile_put_cell(std::string& rOut, const NDArray& rArray, std::size_t At,
                   TileCellColumn::Type Type) {
    switch (Type) {
        case TileCellColumn::Type::Int32:
            detail::append_le(rOut, static_cast<std::int32_t>(read_int(rArray, At)));
            return;
        case TileCellColumn::Type::Int64:
            detail::append_le(rOut, read_int(rArray, At));
            return;
        case TileCellColumn::Type::Float32:
            detail::append_le(rOut, static_cast<float>(read_double(rArray, At)));
            return;
        default:
            detail::append_le(rOut, read_double(rArray, At));
    }
}

std::size_t tile_component_size(TileCellColumn::Type Type) {
    return Type == TileCellColumn::Type::Int32 || Type == TileCellColumn::Type::Float32 ? 4 : 8;
}

bool tile_wanted(const TileOptions& rOptions, const std::string& rName) {
    return rOptions.mArrays.empty() || std::find(rOptions.mArrays.begin(), rOptions.mArrays.end(),
                                                 rName) != rOptions.mArrays.end();
}

void tile_point_fields(const Mesh& rMesh, const GltfSurface& rSurface, const TileOptions& rOptions,
                       TileSchema& rOut, std::vector<std::string>& rWarnings) {
    const std::size_t n = rMesh.NumPoints();
    std::vector<std::uint8_t> used(n, 0);
    for (const auto& tri : rSurface.mTriVertices)
        for (const std::int64_t v : tri)
            used[static_cast<std::size_t>(v)] = 1;
    std::vector<std::string> attrs{"_FEATURE_ID_0"};
    std::vector<std::string> ids;
    for (const std::string& name : rMesh.PointDataNames()) {
        if (!tile_wanted(rOptions, name) || name == "normals")
            continue;
        const NDArray& arr = rMesh.PointData(name);
        const std::vector<std::size_t>& shape = arr.Shape();
        std::size_t ncomp = 0;
        if (n > 0 && !shape.empty() && shape[0] == n)
            ncomp = arr.Size() / n;
        if (ncomp < 1 || ncomp > 4) {
            rWarnings.push_back("point_data '" + name +
                                "' has no vertex attribute type (1 to 4 components per point) and "
                                "was left out");
            continue;
        }
        TilePointField f;
        f.mName = name;
        f.mNumComp = ncomp;
        f.mInteger = tile_dtype_integer(arr.Dtype());
        bool finite = true;
        const DoubleView values(arr);
        std::array<double, 4> row{};
        for (std::size_t p = 0; p < n && finite; ++p) {
            if (!used[p])
                continue;
            for (std::size_t c = 0; c < ncomp; ++c) {
                row[c] = values[p * ncomp + c];
                finite = finite && std::isfinite(static_cast<float>(row[c]));
            }
            f.mRange.Add(row.data(), ncomp);
        }
        if (!finite) {
            rWarnings.push_back("point_data '" + name +
                                "' has values glTF cannot hold (not finite as float32) and was "
                                "left out");
            continue;
        }
        f.mAttr = gltf_attr_name(name, attrs);
        f.mId = tile_property_id(name, ids);
        rOut.mPoint.push_back(std::move(f));
    }
}

void tile_cell_columns(const Mesh& rMesh, const GltfSurface& rSurface, const TileOptions& rOptions,
                       TileSchema& rOut, std::vector<std::string>& rWarnings) {
    const std::size_t blocks = rMesh.NumCellBlocks();
    std::vector<std::string> ids{"region"};
    // The cells that own a triangle, each once.
    std::vector<std::uint8_t> used(static_cast<std::size_t>(total_cells(rOut.mBases)), 0);
    for (const std::int64_t c : rSurface.mTriCell)
        used[static_cast<std::size_t>(c)] = 1;
    std::vector<std::uint8_t> block_used(blocks, 0);
    for (std::size_t b = 0; b < blocks; ++b) {
        const std::size_t base = static_cast<std::size_t>(rOut.mBases[b]);
        for (std::size_t c = 0; c < rMesh.Cells(b).NumCells() && !block_used[b]; ++c)
            block_used[b] = used[base + c];
    }
    for (const std::string& name : rMesh.CellDataNames()) {
        if (!tile_wanted(rOptions, name))
            continue;
        TileCellColumn col;
        col.mName = name;
        col.mNumComp = 0;
        bool consistent = rMesh.CellDataNumBlocks(name) == blocks;
        bool integer = true;
        bool single = true;
        for (std::size_t b = 0; b < blocks && consistent; ++b) {
            if (!block_used[b])
                continue;
            const NDArray& arr = rMesh.CellData(name, b);
            const std::size_t nc = rMesh.Cells(b).NumCells();
            const std::size_t ncomp = nc > 0 ? arr.Size() / nc : 0;
            consistent = ncomp > 0 && arr.Size() == nc * ncomp &&
                         (col.mNumComp == 0 || col.mNumComp == ncomp);
            col.mNumComp = ncomp;
            integer = integer && tile_dtype_integer(arr.Dtype());
            single = single && arr.Dtype() == DType::Float32;
        }
        if (!consistent || col.mNumComp == 0) {
            rWarnings.push_back("cell_data '" + name +
                                "' does not hold the same number of values for every cell and was "
                                "left out");
            continue;
        }
        bool small = true;
        std::vector<double> row(col.mNumComp);
        for (std::size_t b = 0; b < blocks; ++b) {
            if (!block_used[b])
                continue;
            const NDArray& arr = rMesh.CellData(name, b);
            const std::size_t base = static_cast<std::size_t>(rOut.mBases[b]);
            for (std::size_t c = 0; c < rMesh.Cells(b).NumCells(); ++c) {
                if (!used[base + c])
                    continue;
                for (std::size_t k = 0; k < col.mNumComp; ++k) {
                    row[k] = read_double(arr, c * col.mNumComp + k);
                    if (integer) {
                        const std::int64_t v = read_int(arr, c * col.mNumComp + k);
                        small = small && v >= std::numeric_limits<std::int32_t>::min() &&
                                v <= std::numeric_limits<std::int32_t>::max();
                    }
                }
                col.mRange.Add(row.data(), col.mNumComp);
            }
        }
        if (integer)
            col.mType = small ? TileCellColumn::Type::Int32 : TileCellColumn::Type::Int64;
        else
            col.mType = single ? TileCellColumn::Type::Float32 : TileCellColumn::Type::Float64;
        col.mId = tile_property_id(name, ids);
        rOut.mCell.push_back(std::move(col));
    }
}

void tile_regions(const Mesh& rMesh, const GltfSurface& rSurface, TileSchema& rOut) {
    const std::size_t cells = static_cast<std::size_t>(total_cells(rOut.mBases));
    GltfNodes nodes = gltf_assign_nodes(rMesh, cells, true);
    bool any = false;
    for (std::size_t r = 0; r < rMesh.NumRegions(); ++r)
        any =
            any || (rMesh.Region(r).mKind == RegionKind::Cell && rMesh.Region(r).NumEntries() > 0);
    if (!any)
        return;
    rOut.mCellRegion = std::move(nodes.mCellNode);
    // "unassigned" is appended even when a region has that name; enum values
    // need distinct ones.
    for (std::string& r_name : nodes.mNames) {
        std::string name = r_name;
        for (int suffix = 2;
             std::find(rOut.mRegions.begin(), rOut.mRegions.end(), name) != rOut.mRegions.end();
             ++suffix)
            name = r_name + "_" + std::to_string(suffix);
        rOut.mRegions.push_back(std::move(name));
    }
    rOut.mRegionCount.assign(rOut.mRegions.size(), 0);
    for (const std::int64_t c : rSurface.mTriCell)
        ++rOut.mRegionCount[static_cast<std::size_t>(
            rOut.mCellRegion[static_cast<std::size_t>(c)])];
}

JsonValue tile_schema_json(const TileSchema& rSchema) {
    JsonValue classes = JsonValue::Object();
    if (!rSchema.mPoint.empty()) {
        JsonValue props = JsonValue::Object();
        for (const TilePointField& r_f : rSchema.mPoint)
            props.Add(r_f.mId, tile_property(r_f.mName, r_f.mNumComp, "FLOAT32"));
        JsonValue cls = JsonValue::Object();
        cls.Add("name", JsonValue::String("point"));
        cls.Add("properties", std::move(props));
        classes.Add("point", std::move(cls));
    }
    JsonValue schema = JsonValue::Object();
    schema.Add("id", JsonValue::String("meshioplusplus"));
    if (rSchema.HasCells()) {
        JsonValue props = JsonValue::Object();
        if (!rSchema.mRegions.empty()) {
            JsonValue p = JsonValue::Object();
            p.Add("name", JsonValue::String("region"));
            p.Add("type", JsonValue::String("ENUM"));
            p.Add("enumType", JsonValue::String("region"));
            p.Add("required", JsonValue::Boolean(true));
            props.Add("region", std::move(p));
        }
        for (const TileCellColumn& r_c : rSchema.mCell)
            props.Add(r_c.mId,
                      tile_property(r_c.mName, r_c.mNumComp, tile_component_name(r_c.mType)));
        JsonValue cls = JsonValue::Object();
        cls.Add("name", JsonValue::String("cell"));
        cls.Add("properties", std::move(props));
        classes.Add("cell", std::move(cls));
    }
    schema.Add("classes", std::move(classes));
    if (!rSchema.mRegions.empty()) {
        JsonValue values = JsonValue::Array();
        for (std::size_t r = 0; r < rSchema.mRegions.size(); ++r) {
            JsonValue v = JsonValue::Object();
            v.Add("name", JsonValue::String(rSchema.mRegions[r]));
            v.Add("value", JsonValue::Integer(static_cast<std::int64_t>(r)));
            values.Push(std::move(v));
        }
        JsonValue e = JsonValue::Object();
        e.Add("name", JsonValue::String("region"));
        e.Add("valueType", JsonValue::String("UINT32"));
        e.Add("values", std::move(values));
        JsonValue enums = JsonValue::Object();
        enums.Add("region", std::move(e));
        schema.Add("enums", std::move(enums));
    }
    return schema;
}

// A vertex of a tile: a point, a smooth fan and a property table row.
using TileVertexKey = std::array<std::int64_t, 3>;

// The BIN chunk with its buffer views and accessors.
class TileBuffers {
public:
    // Every view starts on 8 bytes, which the property tables require.
    std::int64_t View(const std::string& rBytes, int Target) {
        mBin.append((8 - mBin.size() % 8) % 8, '\0');
        JsonValue v = JsonValue::Object();
        v.Add("buffer", JsonValue::Integer(0));
        v.Add("byteOffset", JsonValue::Integer(static_cast<std::int64_t>(mBin.size())));
        v.Add("byteLength", JsonValue::Integer(static_cast<std::int64_t>(rBytes.size())));
        if (Target != 0)
            v.Add("target", JsonValue::Integer(Target));
        mBin += rBytes;
        mViews.Push(std::move(v));
        return static_cast<std::int64_t>(mViews.mItems.size()) - 1;
    }

    std::int64_t Accessor(const std::string& rBytes, int Component, std::size_t Count,
                          std::size_t NumComp, int Target, const std::string& rName) {
        JsonValue a = JsonValue::Object();
        a.Add("bufferView", JsonValue::Integer(View(rBytes, Target)));
        a.Add("componentType", JsonValue::Integer(Component));
        a.Add("count", JsonValue::Integer(static_cast<std::int64_t>(Count)));
        a.Add("type", JsonValue::String(NumComp == 1 ? "SCALAR" : "VEC" + std::to_string(NumComp)));
        if (!rName.empty())
            a.Add("name", JsonValue::String(rName));
        mAccessors.Push(std::move(a));
        return static_cast<std::int64_t>(mAccessors.mItems.size()) - 1;
    }

    std::int64_t Floats(const std::vector<float>& rData, std::size_t NumComp,
                        const std::string& rName) {
        std::string bytes;
        bytes.reserve(rData.size() * 4);
        for (const float f : rData)
            detail::append_le(bytes, f);
        return Accessor(bytes, kTileFloat32, rData.size() / NumComp, NumComp, kTileArrayBuffer,
                        rName);
    }

    std::string mBin;
    JsonValue mViews = JsonValue::Array();
    JsonValue mAccessors = JsonValue::Array();
};

// The property table: per triangle its row, and the columns' bytes.
struct TileTable {
    std::vector<std::int32_t> mRowOfTriangle;
    std::size_t mNumRows = 0;
    std::string mRegion;
    std::vector<std::string> mColumns;
};

TileTable tile_table(const Mesh& rSource, const TileSchema& rSchema, const TileMesh& rTile) {
    TileTable out;
    out.mRowOfTriangle.assign(rTile.mTriangles.size(), 0);
    if (!rSchema.HasCells())
        return out;
    out.mColumns.resize(rSchema.mCell.size());
    std::unordered_map<std::int64_t, std::int32_t> row_of_cell;
    std::unordered_map<std::string, std::int32_t> row_of_key;
    std::string key;
    for (std::size_t t = 0; t < rTile.mTriangles.size(); ++t) {
        const std::int64_t cell = rTile.mCell[t];
        const auto [cell_it, new_cell] = row_of_cell.emplace(cell, 0);
        if (new_cell) {
            const auto [block, local] = global_to_block_row(rSchema.mBases, cell);
            const std::int32_t region =
                rSchema.mRegions.empty() ? 0 : rSchema.mCellRegion[static_cast<std::size_t>(cell)];
            key.clear();
            detail::append_le(key, static_cast<std::uint32_t>(region));
            for (const TileCellColumn& r_c : rSchema.mCell)
                for (std::size_t k = 0; k < r_c.mNumComp; ++k)
                    tile_put_cell(key, rSource.CellData(r_c.mName, block),
                                  static_cast<std::size_t>(local) * r_c.mNumComp + k, r_c.mType);
            const auto [row_it, new_row] =
                row_of_key.emplace(key, static_cast<std::int32_t>(out.mNumRows));
            if (new_row) {
                ++out.mNumRows;
                std::size_t at = 4;
                if (!rSchema.mRegions.empty())
                    out.mRegion.append(key, 0, 4);
                for (std::size_t c = 0; c < rSchema.mCell.size(); ++c) {
                    const std::size_t bytes =
                        rSchema.mCell[c].mNumComp * tile_component_size(rSchema.mCell[c].mType);
                    out.mColumns[c].append(key, at, bytes);
                    at += bytes;
                }
            }
            cell_it->second = row_it->second;
        }
        out.mRowOfTriangle[t] = cell_it->second;
    }
    if (out.mNumRows > kTileMaxFeatures)
        throw WriteError(
            "meshio++: tile: a tile has more distinct cells than a feature ID can count");
    return out;
}

// The unit normal of every (point, fan), the border's own where it is locked.
std::vector<Vec3> tile_fan_normals(const TileMesh& rTile, const std::vector<std::uint8_t>& rLocked,
                                   const TileBorderNormals& rBorder,
                                   const VertexNormalGroups& rGroups) {
    std::vector<Vec3> out = rGroups.mGroupNormal;
    for (std::size_t g = 0; g < out.size(); ++g) {
        const std::size_t p = static_cast<std::size_t>(rGroups.mGroupPoint[g]);
        if (rLocked[p]) {
            const std::int32_t row = rBorder.mRow[static_cast<std::size_t>(rTile.mSource[p])];
            double best = -std::numeric_limits<double>::infinity();
            Vec3 pick = out[g];
            for (std::size_t i = rBorder.mBegin[static_cast<std::size_t>(row)];
                 i < rBorder.mBegin[static_cast<std::size_t>(row) + 1]; ++i) {
                const double d = vec3_dot(rBorder.mNormal[i], out[g]);
                if (d > best) {
                    best = d;
                    pick = rBorder.mNormal[i];
                }
            }
            out[g] = pick;
        }
        if (out[g][0] == 0.0 && out[g][1] == 0.0 && out[g][2] == 0.0)
            out[g] = {0.0, 0.0, 1.0};
    }
    return out;
}

}  // namespace

VertexNormalGroups tile_normal_groups(const TileMesh& rTile, double SplitAngle) {
    TriangleSoup soup;
    soup.mPoints = rTile.mPoints;
    soup.mSourceCell = rTile.mFacet;
    soup.mVertices.reserve(rTile.mTriangles.size());
    soup.mCorners.reserve(3 * rTile.mTriangles.size());
    for (const auto& tri : rTile.mTriangles) {
        soup.mVertices.push_back({tri[0], tri[1], tri[2]});
        for (const std::int32_t v : tri)
            soup.mCorners.push_back(rTile.mPoints[static_cast<std::size_t>(v)]);
    }
    return vertex_normal_groups(soup, SdfPseudonormalWeight::Angle, SplitAngle);
}

void TileRange::Add(const double* pRow, std::size_t NumComp) {
    double sum = 0.0;
    for (std::size_t c = 0; c < NumComp; ++c) {
        if (!std::isfinite(pRow[c]))
            return;
        sum += pRow[c] * pRow[c];
    }
    const double magnitude = std::sqrt(sum);
    if (!mSeen) {
        mMin.assign(pRow, pRow + NumComp);
        mMax = mMin;
        mMagnitudeMin = mMagnitudeMax = magnitude;
        mSeen = true;
        return;
    }
    for (std::size_t c = 0; c < NumComp; ++c) {
        mMin[c] = std::min(mMin[c], pRow[c]);
        mMax[c] = std::max(mMax[c], pRow[c]);
    }
    mMagnitudeMin = std::min(mMagnitudeMin, magnitude);
    mMagnitudeMax = std::max(mMagnitudeMax, magnitude);
}

TileSchema tile_schema(const Mesh& rMesh, const GltfSurface& rSurface,
                       const std::vector<std::int64_t>& rBases, const TileOptions& rOptions,
                       std::vector<std::string>& rWarnings) {
    TileSchema out;
    out.mBases = rBases;
    out.mNumTriangles = static_cast<std::int64_t>(rSurface.mTriVertices.size());
    if (!rOptions.mFields)
        return out;
    tile_point_fields(rMesh, rSurface, rOptions, out, rWarnings);
    tile_cell_columns(rMesh, rSurface, rOptions, out, rWarnings);
    tile_regions(rMesh, rSurface, out);
    if (out.HasAny())
        out.mSchema = tile_schema_json(out);
    return out;
}

JsonValue TileSchema::Statistics() const {
    JsonValue classes = JsonValue::Object();
    if (!mPoint.empty()) {
        JsonValue props = JsonValue::Object();
        for (const TilePointField& r_f : mPoint)
            props.Add(r_f.mId, tile_range_json(r_f.mRange));
        JsonValue cls = JsonValue::Object();
        cls.Add("properties", std::move(props));
        classes.Add("point", std::move(cls));
    }
    if (HasCells()) {
        JsonValue props = JsonValue::Object();
        if (!mRegions.empty()) {
            JsonValue counts = JsonValue::Object();
            for (std::size_t r = 0; r < mRegions.size(); ++r)
                counts.Add(mRegions[r], JsonValue::Integer(mRegionCount[r]));
            JsonValue p = JsonValue::Object();
            p.Add("occurrences", std::move(counts));
            props.Add("region", std::move(p));
        }
        for (const TileCellColumn& r_c : mCell)
            props.Add(r_c.mId, tile_range_json(r_c.mRange));
        JsonValue cls = JsonValue::Object();
        cls.Add("properties", std::move(props));
        classes.Add("cell", std::move(cls));
    }
    JsonValue out = JsonValue::Object();
    out.Add("classes", std::move(classes));
    return out;
}

std::string tile_glb(const Mesh& rSource, const TileSchema& rSchema, const TileMesh& rTile,
                     const std::vector<std::uint8_t>& rLocked, const TileBorderNormals& rBorder,
                     const Vec3& rCentre, const TileOptions& rOptions) {
    const std::size_t nt = rTile.mTriangles.size();
    const TileTable table = tile_table(rSource, rSchema, rTile);
    VertexNormalGroups groups;
    std::vector<Vec3> normals;
    if (rOptions.mNormals) {
        groups = tile_normal_groups(rTile, rOptions.mFeatureAngle);
        normals = tile_fan_normals(rTile, rLocked, rBorder, groups);
    }

    // Vertices numbered by first use, so the output does not depend on hashing.
    std::unordered_map<TileVertexKey, std::uint32_t, ArrayHash<3>> lookup;
    lookup.reserve(rTile.mPoints.size() * 2);
    std::vector<TileVertexKey> vertices;
    std::vector<std::uint32_t> indices(nt * 3);
    for (std::size_t t = 0; t < nt; ++t)
        for (std::size_t k = 0; k < 3; ++k) {
            const TileVertexKey key{rTile.mTriangles[t][k],
                                    rOptions.mNormals ? groups.mCornerGroup[3 * t + k] : -1,
                                    table.mRowOfTriangle[t]};
            const auto [it, inserted] =
                lookup.emplace(key, static_cast<std::uint32_t>(vertices.size()));
            if (inserted)
                vertices.push_back(key);
            indices[3 * t + k] = it->second;
        }
    const std::size_t nv = vertices.size();

    TileBuffers buffers;
    JsonValue primitive = JsonValue::Object();
    JsonValue attributes = JsonValue::Object();

    // 65535 restarts a primitive, so it is not an index.
    const bool narrow = nv <= 65535;
    std::string index_bytes;
    index_bytes.reserve(indices.size() * (narrow ? 2 : 4));
    for (const std::uint32_t i : indices)
        if (narrow)
            detail::append_le(index_bytes, static_cast<std::uint16_t>(i));
        else
            detail::append_le(index_bytes, i);
    const std::int64_t index_accessor = buffers.Accessor(
        index_bytes, narrow ? kTileUInt16 : kTileUInt32, indices.size(), 1, kTileElementBuffer, "");

    std::vector<float> data(nv * 3);
    std::array<float, 3> lo{};
    std::array<float, 3> hi{};
    for (std::size_t v = 0; v < nv; ++v) {
        const Vec3& p = rTile.mPoints[static_cast<std::size_t>(vertices[v][0])];
        for (std::size_t k = 0; k < 3; ++k) {
            const float x = static_cast<float>(p[k] - rCentre[k]);
            data[v * 3 + k] = x;
            lo[k] = v == 0 ? x : std::min(lo[k], x);
            hi[k] = v == 0 ? x : std::max(hi[k], x);
        }
    }
    const std::int64_t position = buffers.Floats(data, 3, "");
    JsonValue min = JsonValue::Array();
    JsonValue max = JsonValue::Array();
    for (std::size_t k = 0; k < 3; ++k) {
        min.Push(JsonValue::Number(static_cast<double>(lo[k])));
        max.Push(JsonValue::Number(static_cast<double>(hi[k])));
    }
    buffers.mAccessors.mItems.back().Add("min", std::move(min));
    buffers.mAccessors.mItems.back().Add("max", std::move(max));
    attributes.Add("POSITION", JsonValue::Integer(position));

    if (rOptions.mNormals) {
        for (std::size_t v = 0; v < nv; ++v)
            for (std::size_t k = 0; k < 3; ++k)
                data[v * 3 + k] =
                    static_cast<float>(normals[static_cast<std::size_t>(vertices[v][1])][k]);
        attributes.Add("NORMAL", JsonValue::Integer(buffers.Floats(data, 3, "")));
    }
    if (rSchema.HasCells()) {
        data.resize(nv);
        for (std::size_t v = 0; v < nv; ++v)
            data[v] = static_cast<float>(vertices[v][2]);
        attributes.Add("_FEATURE_ID_0", JsonValue::Integer(buffers.Floats(data, 1, "")));
    }
    for (std::size_t f = 0; f < rSchema.mPoint.size(); ++f) {
        const std::size_t ncomp = rSchema.mPoint[f].mNumComp;
        data.resize(nv * ncomp);
        for (std::size_t v = 0; v < nv; ++v)
            for (std::size_t c = 0; c < ncomp; ++c)
                data[v * ncomp + c] = static_cast<float>(
                    rTile.mFields[f][static_cast<std::size_t>(vertices[v][0]) * ncomp + c]);
        attributes.Add(rSchema.mPoint[f].mAttr,
                       JsonValue::Integer(buffers.Floats(data, ncomp, rSchema.mPoint[f].mName)));
    }

    // --- the metadata ---
    JsonValue primitive_extensions = JsonValue::Object();
    JsonValue metadata = JsonValue::Object();
    if (rSchema.HasAny())
        metadata.Add("schema", rSchema.mSchema);
    if (rSchema.HasCells()) {
        JsonValue columns = JsonValue::Object();
        const auto add_column = [&](const std::string& rId, const std::string& rBytes) {
            JsonValue p = JsonValue::Object();
            p.Add("values", JsonValue::Integer(buffers.View(rBytes, 0)));
            columns.Add(rId, std::move(p));
        };
        if (!rSchema.mRegions.empty())
            add_column("region", table.mRegion);
        for (std::size_t c = 0; c < rSchema.mCell.size(); ++c)
            add_column(rSchema.mCell[c].mId, table.mColumns[c]);
        JsonValue t = JsonValue::Object();
        t.Add("name", JsonValue::String("cell"));
        t.Add("class", JsonValue::String("cell"));
        t.Add("count", JsonValue::Integer(static_cast<std::int64_t>(table.mNumRows)));
        t.Add("properties", std::move(columns));
        JsonValue tables = JsonValue::Array();
        tables.Push(std::move(t));
        metadata.Add("propertyTables", std::move(tables));

        JsonValue id = JsonValue::Object();
        id.Add("featureCount", JsonValue::Integer(static_cast<std::int64_t>(table.mNumRows)));
        id.Add("attribute", JsonValue::Integer(0));
        id.Add("label", JsonValue::String("cell"));
        id.Add("propertyTable", JsonValue::Integer(0));
        JsonValue feature_ids = JsonValue::Array();
        feature_ids.Push(std::move(id));
        JsonValue features = JsonValue::Object();
        features.Add("featureIds", std::move(feature_ids));
        primitive_extensions.Add("EXT_mesh_features", std::move(features));
    }
    if (!rSchema.mPoint.empty()) {
        JsonValue props = JsonValue::Object();
        for (const TilePointField& r_f : rSchema.mPoint) {
            JsonValue p = JsonValue::Object();
            p.Add("attribute", JsonValue::String(r_f.mAttr));
            props.Add(r_f.mId, std::move(p));
        }
        JsonValue a = JsonValue::Object();
        a.Add("class", JsonValue::String("point"));
        a.Add("properties", std::move(props));
        JsonValue list = JsonValue::Array();
        list.Push(std::move(a));
        metadata.Add("propertyAttributes", std::move(list));

        JsonValue used = JsonValue::Array();
        used.Push(JsonValue::Integer(0));
        JsonValue p = JsonValue::Object();
        p.Add("propertyAttributes", std::move(used));
        primitive_extensions.Add("EXT_structural_metadata", std::move(p));
    }

    // --- the document ---
    primitive.Add("attributes", std::move(attributes));
    primitive.Add("indices", JsonValue::Integer(index_accessor));
    primitive.Add("material", JsonValue::Integer(0));
    primitive.Add("mode", JsonValue::Integer(4));
    if (!primitive_extensions.mMembers.empty())
        primitive.Add("extensions", std::move(primitive_extensions));

    const auto one = [](JsonValue Item) {
        JsonValue a = JsonValue::Array();
        a.Push(std::move(Item));
        return a;
    };
    JsonValue root = JsonValue::Object();
    JsonValue asset = JsonValue::Object();
    asset.Add("generator", JsonValue::String(kProvenanceTag));
    asset.Add("version", JsonValue::String("2.0"));
    root.Add("asset", std::move(asset));
    if (rSchema.HasAny()) {
        JsonValue used = JsonValue::Array();
        if (rSchema.HasCells())
            used.Push(JsonValue::String("EXT_mesh_features"));
        used.Push(JsonValue::String("EXT_structural_metadata"));
        root.Add("extensionsUsed", std::move(used));
        JsonValue extensions = JsonValue::Object();
        extensions.Add("EXT_structural_metadata", std::move(metadata));
        root.Add("extensions", std::move(extensions));
    }
    root.Add("scene", JsonValue::Integer(0));
    JsonValue scene = JsonValue::Object();
    scene.Add("nodes", one(JsonValue::Integer(0)));
    root.Add("scenes", one(std::move(scene)));
    // glTF is y-up, 3D Tiles z-up: a client turns glTF content by +90 degrees
    // about x, so -90 degrees here leaves a tile in the source's own axes.
    JsonValue rotation = JsonValue::Array();
    for (const double q : {-kTileHalfSqrt2, 0.0, 0.0, kTileHalfSqrt2})
        rotation.Push(JsonValue::Number(q));
    JsonValue node = JsonValue::Object();
    node.Add("name", JsonValue::String("meshio++"));
    node.Add("children", one(JsonValue::Integer(1)));
    node.Add("rotation", std::move(rotation));
    JsonValue child = JsonValue::Object();
    child.Add("name", JsonValue::String("mesh"));
    child.Add("mesh", JsonValue::Integer(0));
    JsonValue nodes = one(std::move(node));
    nodes.Push(std::move(child));
    root.Add("nodes", std::move(nodes));
    JsonValue mesh = JsonValue::Object();
    mesh.Add("primitives", one(std::move(primitive)));
    root.Add("meshes", one(std::move(mesh)));
    JsonValue grey = JsonValue::Array();
    for (const double c : {0.8, 0.8, 0.8, 1.0})
        grey.Push(JsonValue::Number(c));
    JsonValue pbr = JsonValue::Object();
    pbr.Add("baseColorFactor", std::move(grey));
    pbr.Add("metallicFactor", JsonValue::Integer(0));
    pbr.Add("roughnessFactor", JsonValue::Number(0.5));
    JsonValue material = JsonValue::Object();
    material.Add("pbrMetallicRoughness", std::move(pbr));
    material.Add("doubleSided", JsonValue::Boolean(true));
    root.Add("materials", one(std::move(material)));
    root.Add("accessors", std::move(buffers.mAccessors));
    root.Add("bufferViews", std::move(buffers.mViews));
    JsonValue buffer = JsonValue::Object();
    buffer.Add("byteLength", JsonValue::Integer(static_cast<std::int64_t>(buffers.mBin.size())));
    root.Add("buffers", one(std::move(buffer)));
    std::string json = write_json(root, 0);
    if (rOptions.mCompression == GltfCompression::Meshopt)
        gltf_compress_meshopt(json, buffers.mBin);
    return glb_container(json, buffers.mBin);
}

}  // namespace meshioplusplus::detail
