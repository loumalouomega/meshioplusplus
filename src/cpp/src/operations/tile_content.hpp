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

#pragma once

/**
 * @file operations/tile_content.hpp
 * @brief What `tile` stores in a tile: the data arrays it exports, their
 * `EXT_structural_metadata` schema and ranges, and the bytes of one `.glb`.
 *
 * A **core-private** header: no installed header names it.
 */

// System includes
#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/surface_normals.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/tile.hpp"
#include "../detail/json_value.hpp"
#include "../formats/gltf_common.hpp"

namespace meshioplusplus::detail {

/// The range of an exported array over the source surface.
struct TileRange {
    std::vector<double> mMin;  ///< Per component; empty when nothing is finite.
    std::vector<double> mMax;
    double mMagnitudeMin = 0.0;  ///< Of the Euclidean norm, for 2+ components.
    double mMagnitudeMax = 0.0;
    bool mSeen = false;

    void Add(const double* pRow, std::size_t NumComp);
};

/// A `point_data` array, stored as a `float32` vertex attribute.
struct TilePointField {
    std::string mName;
    std::string mId;    ///< Its property id in the schema.
    std::string mAttr;  ///< `_NAME`.
    std::size_t mNumComp = 1;
    bool mInteger = false;  ///< Not blended by decimation.
    TileRange mRange;
};

/// A `cell_data` array, stored as a property table column.
struct TileCellColumn {
    enum class Type : std::uint8_t { Int32, Int64, Float32, Float64 };
    std::string mName;
    std::string mId;
    std::size_t mNumComp = 1;
    Type mType = Type::Float64;
    TileRange mRange;
};

/// The arrays of a tileset and how a tile's triangle finds its row in them.
struct TileSchema {
    std::vector<TilePointField> mPoint;
    std::vector<TileCellColumn> mCell;
    /// Names of the regions (glTF nodes); empty when the mesh has none.
    std::vector<std::string> mRegions;
    std::vector<std::int32_t> mCellRegion;    ///< Per global cell.
    std::vector<std::int64_t> mRegionCount;   ///< Source triangles per region.
    std::vector<std::int64_t> mBases;         ///< `block_bases` of the source.
    JsonValue mSchema = JsonValue::Object();  ///< The `schema` object.
    std::int64_t mNumTriangles = 0;

    bool HasCells() const { return !mCell.empty() || !mRegions.empty(); }
    bool HasAny() const { return HasCells() || !mPoint.empty(); }
    /// The `statistics` object of `tileset.json`.
    JsonValue Statistics() const;
};

/// The arrays @p rOptions selects, with their ranges over @p rSurface.
TileSchema tile_schema(const Mesh& rMesh, const GltfSurface& rSurface,
                       const std::vector<std::int64_t>& rBases, const TileOptions& rOptions,
                       std::vector<std::string>& rWarnings);

/// One tile's triangles on their own points.
struct TileMesh {
    std::vector<Vec3> mPoints;
    std::vector<std::int64_t> mSource;  ///< Per point, a source point.
    std::vector<std::array<std::int32_t, 3>> mTriangles;
    std::vector<std::int64_t> mCell;           ///< Per triangle, its source cell.
    std::vector<std::int64_t> mFacet;          ///< Per triangle, the facet it was fanned from.
    std::vector<std::vector<double>> mFields;  ///< Per `TileSchema::mPoint` entry.
};

/// Unit normals fixed from outside: the smooth fans around a point of the
/// source, for the points tiles share.
struct TileBorderNormals {
    /// Per source point, its row in `mBegin`, or -1.
    std::vector<std::int32_t> mRow;
    std::vector<std::size_t> mBegin;
    std::vector<Vec3> mNormal;
};

/// The smooth fans of @p rTile's corners, over its own points.
VertexNormalGroups tile_normal_groups(const TileMesh& rTile, double SplitAngle);

/// The `.glb` of a tile. Points whose @p rLocked is set take the fan of
/// @p rBorder nearest to their own normal, so both sides of a border agree.
std::string tile_glb(const Mesh& rSource, const TileSchema& rSchema, const TileMesh& rTile,
                     const std::vector<std::uint8_t>& rLocked, const TileBorderNormals& rBorder,
                     const Vec3& rCentre, const TileOptions& rOptions);

}  // namespace meshioplusplus::detail
