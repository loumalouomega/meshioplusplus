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
 * @file operations/tile.hpp
 * @brief A surface as OGC 3D Tiles 1.1: a level-of-detail pyramid of `.glb`
 * tiles and the `tileset.json` that describes it, for viewers that stream.
 *
 * The triangles are sorted into an octree by their centroids until no leaf
 * holds more than `mMaxTriangles`; none is cut. A leaf holds the source
 * triangles as they are, in the source's order. A parent holds its children merged and decimated to
 * a quarter of their triangles (`decimate`), at most `mMaxTriangles`.
 *
 * ### No cracks
 *
 * A vertex a tile shares with a tile outside its own subtree never moves, so
 * the border between two tiles is the source's own polyline at every level, and
 * every tile stores its positions about one centre, so the two sides of a
 * border hold the same `float32` bits. Any mixture of levels meets exactly.
 *
 * ### Geometric error
 *
 * A leaf's is 0. A parent's is the largest of its children's plus its sampled
 * Hausdorff distance to them merged, which bounds its distance to the source by
 * the triangle inequality (up to the sampling). Where the tiles carry data it
 * is at least half the tile's mean edge length: a flat surface is reproduced by
 * two triangles, its field is not.
 *
 * ### Data
 *
 * Point data of one to four components is stored raw as `_NAME` vertex
 * attributes. The cells' data and region are the rows of an
 * `EXT_structural_metadata` property table, one per distinct combination in the
 * tile, which an `EXT_mesh_features` feature ID per vertex points into; vertices
 * are split where it changes. `tileset.json` holds the schema and the range of
 * every array over the whole surface.
 *
 * Deterministic: the same bytes on every backend and thread count.
 *
 * @see doc/tile.md, doc/viewer_3d_tiles_plan.md
 */

// System includes
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/formats/gltf.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {

/// Which source axis points up in the world of the tileset (whose own is z).
enum class TileUpAxis : std::uint8_t { Z = 0, Y = 1, X = 2 };

/// Parse an up-axis name: `x`, `y`, `z`.
MESHIOPLUSPLUS_API TileUpAxis tile_up_axis_from_name(const std::string& rName);

/// Options for `tile`.
struct TileOptions {
    /// No tile holds more triangles than this, where decimation can reach it
    /// and `mMaxDepth` allows; 4 to 2^24.
    std::int64_t mMaxTriangles = 65536;
    /// The octree is not split beyond this level (1 to 21).
    std::int64_t mMaxDepth = 20;
    /// The dihedral angle, in degrees, above which an edge is a crease: kept by
    /// the decimation while it reaches its target without it, and split in the
    /// normals. `[0, 180]`.
    double mFeatureAngle = 30.0;
    /// Source unit -> metres, carried by the root transform.
    double mScale = 1.0;
    /// Which source axis points up.
    TileUpAxis mUpAxis = TileUpAxis::Z;
    /// Export the point and cell data and the regions.
    bool mFields = true;
    /// Write vertex normals.
    bool mNormals = true;
    /// Replace the tiles an earlier run left in the directory.
    bool mOverwrite = false;
    /// The point and cell data arrays to export; empty exports all.
    std::vector<std::string> mArrays;
    /// How each tile's vertex and index data is stored.
    GltfCompression mCompression = GltfCompression::None;
};

/// What `tile` wrote.
struct TileReport {
    std::int64_t mNumTiles = 0;          ///< Tiles written.
    std::int64_t mNumLeaves = 0;         ///< Those without children.
    std::int64_t mNumLevels = 0;         ///< Tiles on the longest path from the root.
    std::int64_t mNumTriangles = 0;      ///< Triangles of the source surface.
    std::int64_t mNumTileTriangles = 0;  ///< Triangles of all tiles together.
    std::int64_t mNumRootTriangles = 0;  ///< Triangles of the root tile.
    std::int64_t mNumOversized = 0;      ///< Tiles above `mMaxTriangles`.
    std::int64_t mNumBytes = 0;          ///< Bytes of all files.
    double mRootError = 0.0;             ///< The root's geometric error, in source units.
    std::vector<std::string> mWarnings;  ///< What was left out or fell short.
};

/// One file of a tileset: its path relative to the directory, and its bytes.
struct TileFile {
    std::string mPath;
    std::string mBytes;
};

/// The files of a tileset, `tileset.json` first, then the tiles by path.
struct TileFiles {
    std::vector<TileFile> mFiles;
    TileReport mReport;
};

/**
 * @brief Write the surface of @p rMesh as a 3D Tiles 1.1 tileset.
 *
 * A volume mesh is tiled by its skin, higher-order cells by their corners, as
 * `write_gltf` exports them; `line` and `vertex` cells are left out with a
 * warning. Writes `<rDirectory>/tileset.json` (last, so a directory without one
 * is an unfinished run) and `<rDirectory>/tiles/<level>/<x>_<y>_<z>.glb`.
 *
 * @throws std::invalid_argument on a bad option, a mesh with no surface, or a
 *         directory that is not empty (without `mOverwrite`, which removes the
 *         files of an earlier tileset and nothing else).
 * @throws WriteError on a non-finite coordinate or a file that cannot be written.
 * @throws Unsupported for `GltfCompression::Meshopt` in a build without meshoptimizer.
 */
MESHIOPLUSPLUS_API TileReport tile(const Mesh& rMesh, const std::string& rDirectory,
                                   const TileOptions& rOptions = {});

/// The same tileset, returned instead of written (`mOverwrite` is ignored).
MESHIOPLUSPLUS_API TileFiles tile_files(const Mesh& rMesh, const TileOptions& rOptions = {});

}  // namespace meshioplusplus
