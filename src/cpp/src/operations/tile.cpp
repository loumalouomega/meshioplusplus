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

// A surface as OGC 3D Tiles 1.1: the octree, the level-of-detail pyramid and
// the tileset.json. The content of a tile is operations/tile_content.cpp. See
// operations/tile.hpp.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/operations/tile.hpp"
#include "tile_content.hpp"
#include "../formats/gltf_meshopt.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/operations/decimate.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/progress.hpp"
#include "../detail/decimate_shared.hpp"
#include "../detail/hausdorff_samples.hpp"
#include "../detail/json_value.hpp"
#include "../detail/ndarray_utils.hpp"
#include "../detail/typed_view.hpp"
#include "../formats/gltf_common.hpp"

namespace meshioplusplus {
namespace {

namespace fs = std::filesystem;
using detail::GltfSurface;
using detail::JsonValue;
using detail::TileMesh;
using detail::TileSchema;
using detail::Vec3;

constexpr const char* kTilePrefix = "meshio++: tile: ";
constexpr const char* kTileSourceName = "tile:source";
constexpr const char* kTileCellName = "tile:cell";
constexpr const char* kTileFieldName = "tile:field:";
/// Bits per axis of a triangle's position in the octree.
constexpr int kTileBits = 21;

struct TileBox {
    Vec3 mLo{std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity(),
             std::numeric_limits<double>::infinity()};
    Vec3 mHi{-std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity(),
             -std::numeric_limits<double>::infinity()};

    void Add(const Vec3& rPoint) {
        for (std::size_t k = 0; k < 3; ++k) {
            mLo[k] = std::min(mLo[k], rPoint[k]);
            mHi[k] = std::max(mHi[k], rPoint[k]);
        }
    }
};

// A tile. Nodes are numbered breadth first, so a parent precedes its children,
// which are consecutive.
struct TileNode {
    int mDepth = 0;
    std::array<std::uint32_t, 3> mCoords{};
    std::int32_t mParent = -1;
    std::int32_t mFirstChild = 0;
    std::int32_t mNumChildren = 0;
    std::int32_t mLevel = 0;  // tiles above it
    std::size_t mBegin = 0;   // into the octree's order
    std::size_t mEnd = 0;
    double mError = 0.0;
    TileBox mBox;  // relative to the centre
    std::int64_t mNumTriangles = 0;
    std::int64_t mNumBytes = 0;

    bool IsLeaf() const { return mNumChildren == 0; }
    std::string Path() const {
        return "tiles/" + std::to_string(mDepth) + "/" + std::to_string(mCoords[0]) + "_" +
               std::to_string(mCoords[1]) + "_" + std::to_string(mCoords[2]) + ".glb";
    }
};

struct TileTree {
    std::vector<TileNode> mNodes;
    std::vector<std::int64_t> mOrder;  // triangles, a leaf's in source order
    std::int32_t mNumLevels = 0;
};

// The source as every stage reads it.
struct TileSource {
    const Mesh& mMesh;
    const TileOptions& mOptions;
    GltfSurface mSurface;
    std::vector<Vec3> mPoints;
    Vec3 mCentre{};
    TileSchema mSchema;
    TileTree mTree;
    /// Per point, the deepest tile that holds every triangle around it; -1 for
    /// a point no triangle uses.
    std::vector<std::int32_t> mTop;
    detail::TileBorderNormals mBorder;
};

using TileSink = std::function<void(const TileNode&, const std::string&)>;

// Spread the low 21 bits of @p Value to every third bit.
std::uint64_t tile_spread(std::uint64_t Value) {
    Value &= 0x1fffffULL;
    Value = (Value | (Value << 32)) & 0x1f00000000ffffULL;
    Value = (Value | (Value << 16)) & 0x1f0000ff0000ffULL;
    Value = (Value | (Value << 8)) & 0x100f00f00f00f00fULL;
    Value = (Value | (Value << 4)) & 0x10c30c30c30c30c3ULL;
    return (Value | (Value << 2)) & 0x1249249249249249ULL;
}

// Per triangle, the octants its centroid falls in from the root down, three
// bits each (x, y, z from the lowest), in the cube around the used points.
std::vector<std::uint64_t> tile_codes(const TileSource& rSource, const TileBox& rBox) {
    double size = 0.0;
    for (std::size_t k = 0; k < 3; ++k)
        size = std::max(size, rBox.mHi[k] - rBox.mLo[k]);
    const auto& tris = rSource.mSurface.mTriVertices;
    std::vector<std::uint64_t> codes(tris.size(), 0);
    if (!(size > 0.0))
        return codes;
    const double cells = static_cast<double>(std::int64_t{1} << kTileBits);
    parallel_for(tris.size(), [&](std::size_t t) {
        std::uint64_t code = 0;
        for (std::size_t k = 0; k < 3; ++k) {
            double c = 0.0;
            for (const std::int64_t v : tris[t])
                c += rSource.mPoints[static_cast<std::size_t>(v)][k];
            const double at = ((c / 3.0 - rSource.mCentre[k]) / size + 0.5) * cells;
            code |= tile_spread(static_cast<std::uint64_t>(std::clamp(at, 0.0, cells - 1.0))) << k;
        }
        codes[t] = code;
    });
    return codes;
}

unsigned tile_octant(std::uint64_t Code, int Depth) {
    return static_cast<unsigned>((Code >> (3 * (kTileBits - 1 - Depth))) & 7U);
}

TileTree tile_tree(const std::vector<std::uint64_t>& rCodes, const TileOptions& rOptions) {
    TileTree tree;
    tree.mOrder.resize(rCodes.size());
    std::iota(tree.mOrder.begin(), tree.mOrder.end(), std::int64_t{0});
    std::vector<std::int64_t> scratch;
    TileNode root;
    root.mEnd = rCodes.size();
    tree.mNodes.push_back(root);
    const auto cap = static_cast<std::size_t>(rOptions.mMaxTriangles);
    for (std::size_t n = 0; n < tree.mNodes.size(); ++n) {
        const TileNode node = tree.mNodes[n];
        tree.mNumLevels = std::max(tree.mNumLevels, node.mLevel + 1);
        int depth = node.mDepth;
        std::array<std::uint32_t, 3> coords = node.mCoords;
        std::array<std::size_t, 8> count{};
        // While all of it falls in one octant there is nothing to refine.
        while (node.mEnd - node.mBegin > cap && depth < rOptions.mMaxDepth) {
            count.fill(0);
            for (std::size_t i = node.mBegin; i < node.mEnd; ++i)
                ++count[tile_octant(rCodes[static_cast<std::size_t>(tree.mOrder[i])], depth)];
            const auto occupied =
                std::count_if(count.begin(), count.end(), [](std::size_t c) { return c > 0; });
            if (occupied > 1)
                break;
            const unsigned only =
                tile_octant(rCodes[static_cast<std::size_t>(tree.mOrder[node.mBegin])], depth);
            for (std::size_t k = 0; k < 3; ++k)
                coords[k] = 2 * coords[k] + ((only >> k) & 1U);
            ++depth;
        }
        if (node.mEnd - node.mBegin <= cap || depth >= rOptions.mMaxDepth)
            continue;
        scratch.assign(tree.mOrder.begin() + static_cast<std::ptrdiff_t>(node.mBegin),
                       tree.mOrder.begin() + static_cast<std::ptrdiff_t>(node.mEnd));
        std::array<std::size_t, 8> at{};
        std::size_t next = node.mBegin;
        tree.mNodes[n].mFirstChild = static_cast<std::int32_t>(tree.mNodes.size());
        for (unsigned o = 0; o < 8; ++o) {
            at[o] = next;
            if (count[o] == 0)
                continue;
            TileNode child;
            child.mDepth = depth + 1;
            for (std::size_t k = 0; k < 3; ++k)
                child.mCoords[k] = 2 * coords[k] + ((o >> k) & 1U);
            child.mParent = static_cast<std::int32_t>(n);
            child.mLevel = node.mLevel + 1;
            child.mBegin = next;
            next += count[o];
            child.mEnd = next;
            tree.mNodes.push_back(child);
            ++tree.mNodes[n].mNumChildren;
        }
        for (const std::int64_t t : scratch)
            tree.mOrder[at[tile_octant(rCodes[static_cast<std::size_t>(t)], depth)]++] = t;
    }
    return tree;
}

std::vector<std::int32_t> tile_tops(const TileSource& rSource) {
    const std::vector<TileNode>& nodes = rSource.mTree.mNodes;
    std::vector<std::int32_t> top(rSource.mPoints.size(), -1);
    for (std::size_t n = 0; n < nodes.size(); ++n) {
        if (!nodes[n].IsLeaf())
            continue;
        const auto leaf = static_cast<std::int32_t>(n);
        for (std::size_t i = nodes[n].mBegin; i < nodes[n].mEnd; ++i)
            for (const std::int64_t v :
                 rSource.mSurface.mTriVertices[static_cast<std::size_t>(rSource.mTree.mOrder[i])]) {
                std::int32_t& r_top = top[static_cast<std::size_t>(v)];
                if (r_top < 0)
                    r_top = leaf;
                // The deepest common ancestor: a parent's number is the smaller.
                for (std::int32_t other = leaf; r_top != other;) {
                    std::int32_t& r_larger = r_top > other ? r_top : other;
                    r_larger = nodes[static_cast<std::size_t>(r_larger)].mParent;
                }
            }
    }
    return top;
}

// Triangles @p rTriangles of the source on their own points, numbered by first use.
TileMesh tile_gather(const TileSource& rSource, const std::vector<std::int64_t>& rTriangles,
                     bool Fields) {
    TileMesh out;
    std::unordered_map<std::int64_t, std::int32_t> local;
    local.reserve(rTriangles.size());
    out.mTriangles.reserve(rTriangles.size());
    out.mCell.reserve(rTriangles.size());
    out.mFacet.reserve(rTriangles.size());
    for (const std::int64_t t : rTriangles) {
        const auto ti = static_cast<std::size_t>(t);
        std::array<std::int32_t, 3> tri{};
        for (std::size_t k = 0; k < 3; ++k) {
            const std::int64_t v = rSource.mSurface.mTriVertices[ti][k];
            const auto [it, inserted] =
                local.emplace(v, static_cast<std::int32_t>(out.mSource.size()));
            if (inserted) {
                out.mSource.push_back(v);
                out.mPoints.push_back(rSource.mPoints[static_cast<std::size_t>(v)]);
            }
            tri[k] = it->second;
        }
        out.mTriangles.push_back(tri);
        out.mCell.push_back(rSource.mSurface.mTriCell[ti]);
        out.mFacet.push_back(rSource.mSurface.mTriFacet[ti]);
    }
    if (!Fields)
        return out;
    for (const detail::TilePointField& r_f : rSource.mSchema.mPoint) {
        const NDArray& arr = rSource.mMesh.PointData(r_f.mName);
        std::vector<double> values(out.mSource.size() * r_f.mNumComp);
        for (std::size_t p = 0; p < out.mSource.size(); ++p)
            for (std::size_t c = 0; c < r_f.mNumComp; ++c)
                values[p * r_f.mNumComp + c] = detail::read_double(
                    arr, static_cast<std::size_t>(out.mSource[p]) * r_f.mNumComp + c);
        out.mFields.push_back(std::move(values));
    }
    return out;
}

TileMesh tile_leaf(const TileSource& rSource, const TileNode& rNode) {
    const auto at = rSource.mTree.mOrder.begin();
    return tile_gather(rSource,
                       {at + static_cast<std::ptrdiff_t>(rNode.mBegin),
                        at + static_cast<std::ptrdiff_t>(rNode.mEnd)},
                       true);
}

// The points of @p rTile a tile outside the subtree of node @p Node uses too.
std::vector<std::uint8_t> tile_locked(const TileSource& rSource, const TileMesh& rTile,
                                      std::int32_t Node) {
    std::vector<std::uint8_t> locked(rTile.mSource.size());
    for (std::size_t p = 0; p < locked.size(); ++p)
        locked[p] = rSource.mTop[static_cast<std::size_t>(rTile.mSource[p])] < Node ? 1 : 0;
    return locked;
}

// The normals of the smooth fans around every point several tiles use, from all
// of the source's triangles there.
detail::TileBorderNormals tile_border_normals(const TileSource& rSource) {
    detail::TileBorderNormals out;
    const std::vector<TileNode>& nodes = rSource.mTree.mNodes;
    if (!rSource.mOptions.mNormals || nodes.size() == 1)
        return out;
    const auto shared = [&](std::int64_t Point) {
        return !nodes[static_cast<std::size_t>(rSource.mTop[static_cast<std::size_t>(Point)])]
                    .IsLeaf();
    };
    std::vector<std::int64_t> around;
    for (std::size_t t = 0; t < rSource.mSurface.mTriVertices.size(); ++t) {
        const auto& tri = rSource.mSurface.mTriVertices[t];
        if (shared(tri[0]) || shared(tri[1]) || shared(tri[2]))
            around.push_back(static_cast<std::int64_t>(t));
    }
    const TileMesh part = tile_gather(rSource, around, false);
    const detail::VertexNormalGroups groups =
        detail::tile_normal_groups(part, rSource.mOptions.mFeatureAngle);
    std::vector<std::int32_t> row(part.mSource.size(), -1);
    std::int32_t rows = 0;
    for (std::size_t p = 0; p < row.size(); ++p)
        if (shared(part.mSource[p]))
            row[p] = rows++;
    out.mBegin.assign(static_cast<std::size_t>(rows) + 1, 0);
    for (const std::int64_t p : groups.mGroupPoint)
        if (row[static_cast<std::size_t>(p)] >= 0)
            ++out.mBegin[static_cast<std::size_t>(row[static_cast<std::size_t>(p)]) + 1];
    for (std::size_t r = 1; r < out.mBegin.size(); ++r)
        out.mBegin[r] += out.mBegin[r - 1];
    out.mNormal.resize(out.mBegin.back());
    std::vector<std::size_t> at(out.mBegin.begin(), out.mBegin.end() - 1);
    for (std::size_t g = 0; g < groups.NumGroups(); ++g) {
        const std::int32_t r = row[static_cast<std::size_t>(groups.mGroupPoint[g])];
        if (r >= 0)
            out.mNormal[at[static_cast<std::size_t>(r)]++] = groups.mGroupNormal[g];
    }
    out.mRow.assign(rSource.mPoints.size(), -1);
    for (std::size_t p = 0; p < row.size(); ++p)
        out.mRow[static_cast<std::size_t>(part.mSource[p])] = row[p];
    return out;
}

void tile_append_row(std::vector<double>& rTo, const std::vector<double>& rFrom, std::size_t Row,
                     std::size_t NumComp) {
    const auto at = rFrom.begin() + static_cast<std::ptrdiff_t>(Row * NumComp);
    rTo.insert(rTo.end(), at, at + static_cast<std::ptrdiff_t>(NumComp));
}

// The children as one mesh: they meet at their locked points, which are welded.
TileMesh tile_merge(const TileSource& rSource, std::vector<TileMesh>& rChildren,
                    std::int32_t FirstChild) {
    TileMesh out;
    out.mFields.resize(rSource.mSchema.mPoint.size());
    std::unordered_map<std::int64_t, std::int32_t> welded;
    std::vector<std::int32_t> map;
    for (std::size_t c = 0; c < rChildren.size(); ++c) {
        TileMesh child = std::move(rChildren[c]);
        const std::vector<std::uint8_t> locked =
            tile_locked(rSource, child, FirstChild + static_cast<std::int32_t>(c));
        map.assign(child.mSource.size(), 0);
        for (std::size_t p = 0; p < map.size(); ++p) {
            map[p] = static_cast<std::int32_t>(out.mSource.size());
            if (locked[p]) {
                const auto [it, inserted] = welded.emplace(child.mSource[p], map[p]);
                map[p] = it->second;
                if (!inserted)
                    continue;
            }
            out.mSource.push_back(child.mSource[p]);
            out.mPoints.push_back(child.mPoints[p]);
            for (std::size_t f = 0; f < out.mFields.size(); ++f)
                tile_append_row(out.mFields[f], child.mFields[f], p,
                                rSource.mSchema.mPoint[f].mNumComp);
        }
        for (const auto& tri : child.mTriangles)
            out.mTriangles.push_back({map[static_cast<std::size_t>(tri[0])],
                                      map[static_cast<std::size_t>(tri[1])],
                                      map[static_cast<std::size_t>(tri[2])]});
        out.mCell.insert(out.mCell.end(), child.mCell.begin(), child.mCell.end());
    }
    out.mFacet.resize(out.mTriangles.size());
    std::iota(out.mFacet.begin(), out.mFacet.end(), std::int64_t{0});
    return out;
}

// @p rTile as the operations take it; what has to survive decimation travels as
// integer data, which is never blended.
Mesh tile_to_mesh(const TileSource& rSource, const TileMesh& rTile, bool Data) {
    Mesh out;
    NDArray points = NDArray::Uninit(DType::Float64, {rTile.mPoints.size(), 3});
    for (std::size_t p = 0; p < rTile.mPoints.size(); ++p)
        std::copy(rTile.mPoints[p].begin(), rTile.mPoints[p].end(), points.As<double>() + 3 * p);
    out.AssignPoints(std::move(points));
    NDArray conn = NDArray::Uninit(DType::Int64, {rTile.mTriangles.size(), 3});
    for (std::size_t t = 0; t < rTile.mTriangles.size(); ++t)
        std::copy(rTile.mTriangles[t].begin(), rTile.mTriangles[t].end(),
                  conn.As<std::int64_t>() + 3 * t);
    out.AddCellBlock("triangle", std::move(conn));
    if (!Data)
        return out;
    out.AddPointData(kTileSourceName, detail::NDArrayUtils::Int64Vector(rTile.mSource));
    out.AddCellData(kTileCellName, {detail::NDArrayUtils::Int64Vector(rTile.mCell)});
    for (std::size_t f = 0; f < rTile.mFields.size(); ++f) {
        const detail::TilePointField& r_field = rSource.mSchema.mPoint[f];
        const std::vector<double>& r_values = rTile.mFields[f];
        NDArray arr = NDArray::Uninit(r_field.mInteger ? DType::Int64 : DType::Float64,
                                      {rTile.mPoints.size(), r_field.mNumComp});
        for (std::size_t i = 0; i < r_values.size(); ++i)
            if (r_field.mInteger)
                arr.As<std::int64_t>()[i] = static_cast<std::int64_t>(r_values[i]);
            else
                arr.As<double>()[i] = r_values[i];
        out.AddPointData(kTileFieldName + std::to_string(f), std::move(arr));
    }
    return out;
}

TileMesh tile_from_mesh(const TileSource& rSource, const Mesh& rMesh) {
    TileMesh out;
    const std::size_t n = rMesh.NumPoints();
    const detail::DoubleView points(rMesh.Points());
    out.mPoints.resize(n);
    for (std::size_t p = 0; p < n; ++p)
        out.mPoints[p] = {points[3 * p], points[3 * p + 1], points[3 * p + 2]};
    const detail::Int64View source(rMesh.PointData(kTileSourceName));
    out.mSource.resize(n);
    for (std::size_t p = 0; p < n; ++p)
        out.mSource[p] = source[p];
    for (std::size_t f = 0; f < rSource.mSchema.mPoint.size(); ++f) {
        const detail::DoubleView values(rMesh.PointData(kTileFieldName + std::to_string(f)));
        const std::size_t count = n * rSource.mSchema.mPoint[f].mNumComp;
        out.mFields.emplace_back(values.Data(), values.Data() + count);
    }
    const detail::Int64View conn(rMesh.Cells(0).Conn());
    const detail::Int64View cell(rMesh.CellData(kTileCellName, 0));
    const std::size_t nt = rMesh.Cells(0).NumCells();
    out.mTriangles.resize(nt);
    out.mCell.resize(nt);
    out.mFacet.resize(nt);
    for (std::size_t t = 0; t < nt; ++t) {
        for (std::size_t k = 0; k < 3; ++k)
            out.mTriangles[t][k] = static_cast<std::int32_t>(conn[3 * t + k]);
        out.mCell[t] = cell[t];
        out.mFacet[t] = static_cast<std::int64_t>(t);
    }
    return out;
}

// @p rMerged with a quarter of its triangles, at most the cap; the locked points
// stay. Creases are kept while that reaches the target.
TileMesh tile_simplify(const TileSource& rSource, const TileMesh& rMerged, const Mesh& rMesh,
                       std::int32_t Node) {
    const auto count = static_cast<std::int64_t>(rMerged.mTriangles.size());
    DecimateOptions options;
    options.mTargetFaces =
        std::max<std::int64_t>(1, std::min(rSource.mOptions.mMaxTriangles, count / 4));
    options.mFeatureAngleDeg = rSource.mOptions.mFeatureAngle;
    options.mFrozen = tile_locked(rSource, rMerged, Node);
    TileMesh out = tile_from_mesh(rSource, detail::decimate_quiet(rMesh, options).mMesh);
    if (static_cast<std::int64_t>(out.mTriangles.size()) > options.mTargetFaces * 3 / 2) {
        options.mPreserveFeatures = false;
        options.mFrozen = tile_locked(rSource, out, Node);
        const Mesh coarse = tile_to_mesh(rSource, out, true);
        out = tile_from_mesh(rSource, detail::decimate_quiet(coarse, options).mMesh);
    }
    return out;
}

double tile_mean_edge(const TileMesh& rTile) {
    double sum = 0.0;
    for (const auto& tri : rTile.mTriangles)
        for (std::size_t k = 0; k < 3; ++k)
            sum += detail::vec3_norm(
                detail::vec3_sub(rTile.mPoints[static_cast<std::size_t>(tri[(k + 1) % 3])],
                                 rTile.mPoints[static_cast<std::size_t>(tri[k])]));
    return rTile.mTriangles.empty() ? 0.0
                                    : sum / (3.0 * static_cast<double>(rTile.mTriangles.size()));
}

void tile_emit(const TileSource& rSource, const TileMesh& rTile, std::int32_t Index,
               TileNode& rNode, const TileSink& rSink) {
    const std::string bytes =
        detail::tile_glb(rSource.mMesh, rSource.mSchema, rTile, tile_locked(rSource, rTile, Index),
                         rSource.mBorder, rSource.mCentre, rSource.mOptions);
    rNode.mNumTriangles = static_cast<std::int64_t>(rTile.mTriangles.size());
    rNode.mNumBytes = static_cast<std::int64_t>(bytes.size());
    // As the vertices are stored, so that the box holds them.
    for (const Vec3& r_p : rTile.mPoints)
        rNode.mBox.Add({static_cast<double>(static_cast<float>(r_p[0] - rSource.mCentre[0])),
                        static_cast<double>(static_cast<float>(r_p[1] - rSource.mCentre[1])),
                        static_cast<double>(static_cast<float>(r_p[2] - rSource.mCentre[2]))});
    rSink(rNode, bytes);
}

// One parent tile, after its children; the leaves among those are built here,
// so only the simplified tiles of one level are held at a time.
TileMesh tile_parent(const TileSource& rSource, std::vector<TileNode>& rNodes, std::int32_t Index,
                     std::vector<TileMesh>& rTiles, const TileSink& rSink) {
    TileNode& r_node = rNodes[static_cast<std::size_t>(Index)];
    std::vector<TileMesh> children(static_cast<std::size_t>(r_node.mNumChildren));
    for (std::size_t c = 0; c < children.size(); ++c) {
        const std::int32_t index = r_node.mFirstChild + static_cast<std::int32_t>(c);
        TileNode& r_child = rNodes[static_cast<std::size_t>(index)];
        if (r_child.IsLeaf()) {
            children[c] = tile_leaf(rSource, r_child);
            tile_emit(rSource, children[c], index, r_child, rSink);
        } else {
            children[c] = std::move(rTiles[static_cast<std::size_t>(index)]);
        }
        r_node.mError = std::max(r_node.mError, r_child.mError);
        r_node.mBox.Add(r_child.mBox.mLo);
        r_node.mBox.Add(r_child.mBox.mHi);
    }
    TileMesh merged = tile_merge(rSource, children, r_node.mFirstChild);
    TileMesh out;
    {
        const Mesh mesh = tile_to_mesh(rSource, merged, true);
        out = tile_simplify(rSource, merged, mesh, Index);
        if (out.mTriangles.empty())
            out = std::move(merged);
        else
            r_node.mError +=
                detail::hausdorff_max_distance(tile_to_mesh(rSource, out, false), mesh, 1);
    }
    if (rSource.mSchema.HasAny())
        r_node.mError = std::max(r_node.mError, 0.5 * tile_mean_edge(out));
    tile_emit(rSource, out, Index, r_node, rSink);
    return out;
}

void tile_pyramid(TileSource& rSource, const TileSink& rSink) {
    std::vector<TileNode>& nodes = rSource.mTree.mNodes;
    if (nodes.size() == 1) {
        tile_emit(rSource, tile_leaf(rSource, nodes[0]), 0, nodes[0], rSink);
        return;
    }
    std::vector<TileMesh> tiles(nodes.size());
    std::vector<std::int32_t> parents;
    // The operations a tile runs are parallel themselves; every backend but
    // Kokkos lets them be.
    const bool nested = std::string_view(parallel_backend_name()) != "kokkos";
    const std::int32_t levels = rSource.mTree.mNumLevels;
    for (std::int32_t level = levels - 2; level >= 0; --level) {
        progress_checkpoint(static_cast<double>(levels - 2 - level) / (levels - 1), "tile");
        parents.clear();
        for (std::size_t n = 0; n < nodes.size(); ++n)
            if (nodes[n].mLevel == level && !nodes[n].IsLeaf())
                parents.push_back(static_cast<std::int32_t>(n));
        const auto build = [&](std::size_t i) {
            tiles[static_cast<std::size_t>(parents[i])] =
                tile_parent(rSource, nodes, parents[i], tiles, rSink);
        };
        if (nested) {
            parallel_for(parents.size(), build, 1);
        } else {
            for (std::size_t i = 0; i < parents.size(); ++i)
                build(i);
        }
    }
    progress_checkpoint(1.0, "tile");
}

JsonValue tile_node_json(const std::vector<TileNode>& rNodes, std::size_t Index) {
    const TileNode& r_node = rNodes[Index];
    JsonValue box = JsonValue::Array();
    for (std::size_t k = 0; k < 3; ++k)
        box.Push(JsonValue::Number(0.5 * (r_node.mBox.mLo[k] + r_node.mBox.mHi[k])));
    for (std::size_t axis = 0; axis < 3; ++axis)
        for (std::size_t k = 0; k < 3; ++k)
            box.Push(JsonValue::Number(k == axis ? 0.5 * (r_node.mBox.mHi[k] - r_node.mBox.mLo[k])
                                                 : 0.0));
    JsonValue volume = JsonValue::Object();
    volume.Add("box", std::move(box));
    JsonValue content = JsonValue::Object();
    content.Add("uri", JsonValue::String(r_node.Path()));
    JsonValue out = JsonValue::Object();
    out.Add("boundingVolume", std::move(volume));
    out.Add("geometricError", JsonValue::Number(r_node.mError));
    if (Index == 0)
        out.Add("refine", JsonValue::String("REPLACE"));
    out.Add("content", std::move(content));
    if (!r_node.IsLeaf()) {
        JsonValue children = JsonValue::Array();
        for (std::int32_t c = 0; c < r_node.mNumChildren; ++c)
            children.Push(tile_node_json(rNodes, static_cast<std::size_t>(r_node.mFirstChild + c)));
        out.Add("children", std::move(children));
    }
    return out;
}

// Column-major: up axis to z, scaled, about the source's own origin.
JsonValue tile_transform(const Vec3& rCentre, const TileOptions& rOptions) {
    // Per world axis, the source axis and its sign.
    std::array<std::pair<std::size_t, double>, 3> axes{{{0, 1.0}, {1, 1.0}, {2, 1.0}}};
    if (rOptions.mUpAxis == TileUpAxis::Y)
        axes = {{{0, 1.0}, {2, -1.0}, {1, 1.0}}};
    else if (rOptions.mUpAxis == TileUpAxis::X)
        axes = {{{1, -1.0}, {2, -1.0}, {0, 1.0}}};
    std::array<double, 16> m{};
    for (std::size_t row = 0; row < 3; ++row) {
        const auto [source, sign] = axes[row];
        m[4 * source + row] = sign * rOptions.mScale;
        m[12 + row] = sign * rOptions.mScale * rCentre[source];
    }
    m[15] = 1.0;
    JsonValue out = JsonValue::Array();
    for (const double v : m)
        out.Push(JsonValue::Number(v + 0.0));
    return out;
}

const char* tile_up_name(TileUpAxis Axis) {
    if (Axis == TileUpAxis::Y)
        return "y";
    return Axis == TileUpAxis::X ? "x" : "z";
}

std::string tile_tileset_json(const TileSource& rSource, const TileReport& rReport) {
    const TileNode& r_root = rSource.mTree.mNodes[0];
    JsonValue root = JsonValue::Object();
    JsonValue asset = JsonValue::Object();
    asset.Add("version", JsonValue::String("1.1"));
    JsonValue extras = JsonValue::Object();
    JsonValue generator = JsonValue::Array();
    for (const std::string& line : detail::provenance_lines(detail::SlotTier::Block))
        generator.Push(JsonValue::String(line));
    extras.Add("generator", std::move(generator));
    asset.Add("extras", std::move(extras));
    root.Add("asset", std::move(asset));
    if (rSource.mSchema.HasAny()) {
        root.Add("schema", rSource.mSchema.mSchema);
        root.Add("statistics", rSource.mSchema.Statistics());
    }
    // The error of showing nothing at all.
    const double diagonal = detail::vec3_norm(detail::vec3_sub(r_root.mBox.mHi, r_root.mBox.mLo));
    root.Add("geometricError",
             JsonValue::Number(std::max(diagonal, r_root.mError) * rSource.mOptions.mScale));
    JsonValue tile = tile_node_json(rSource.mTree.mNodes, 0);
    tile.Add("transform", tile_transform(rSource.mCentre, rSource.mOptions));
    root.Add("root", std::move(tile));
    JsonValue about = JsonValue::Object();
    about.Add("triangles", JsonValue::Integer(rReport.mNumTriangles));
    about.Add("tiles", JsonValue::Integer(rReport.mNumTiles));
    about.Add("levels", JsonValue::Integer(rReport.mNumLevels));
    about.Add("upAxis", JsonValue::String(tile_up_name(rSource.mOptions.mUpAxis)));
    about.Add("scale", JsonValue::Number(rSource.mOptions.mScale));
    JsonValue top = JsonValue::Object();
    top.Add("meshioplusplus", std::move(about));
    root.Add("extras", std::move(top));
    return detail::write_json(root, 0) + "\n";
}

void tile_check_options(const Mesh& rMesh, const TileOptions& rOptions) {
    if (rOptions.mMaxTriangles < 4 || rOptions.mMaxTriangles > (std::int64_t{1} << 24))
        throw std::invalid_argument(std::string(kTilePrefix) +
                                    "max_triangles must be between 4 and 16777216");
    if (rOptions.mMaxDepth < 1 || rOptions.mMaxDepth > kTileBits)
        throw std::invalid_argument(std::string(kTilePrefix) +
                                    "max_depth must be between 1 and 21");
    if (!(rOptions.mFeatureAngle >= 0.0 && rOptions.mFeatureAngle <= 180.0))
        throw std::invalid_argument(std::string(kTilePrefix) +
                                    "feature_angle must be between 0 and 180 degrees");
    if (!(std::isfinite(rOptions.mScale) && rOptions.mScale > 0.0))
        throw std::invalid_argument(std::string(kTilePrefix) + "scale must be positive and finite");
    if (rOptions.mCompression == GltfCompression::Meshopt && !detail::has_meshopt())
        throw Unsupported(std::string(kTilePrefix) +
                          "meshopt compression needs a build with meshoptimizer "
                          "(MESHIOPLUSPLUS_WITH_MESHOPT)");
    const std::vector<std::string> point_names = rMesh.PointDataNames();
    const std::vector<std::string> cell_names = rMesh.CellDataNames();
    for (const std::string& r_name : rOptions.mArrays)
        if (std::find(point_names.begin(), point_names.end(), r_name) == point_names.end() &&
            std::find(cell_names.begin(), cell_names.end(), r_name) == cell_names.end())
            throw std::invalid_argument(std::string(kTilePrefix) +
                                        "no point_data or cell_data array is named '" + r_name +
                                        "'");
}

// The points as 3-vectors; the box of those the triangles use.
TileBox tile_load_points(TileSource& rSource) {
    const std::size_t n = rSource.mMesh.NumPoints();
    const std::size_t dim = n > 0 ? rSource.mMesh.Points().Size() / n : 3;
    const detail::DoubleView values(rSource.mMesh.Points());
    rSource.mPoints.resize(n);
    parallel_for_bw(n, [&](std::size_t p) {
        Vec3 at{0.0, 0.0, 0.0};
        for (std::size_t k = 0; k < std::min<std::size_t>(dim, 3); ++k)
            at[k] = values[p * dim + k];
        rSource.mPoints[p] = at;
    });
    TileBox box;
    for (const auto& tri : rSource.mSurface.mTriVertices)
        for (const std::int64_t v : tri) {
            if (v < 0 || static_cast<std::size_t>(v) >= n)
                throw std::invalid_argument(std::string(kTilePrefix) +
                                            "a cell refers to a point that does not exist");
            const Vec3& r_p = rSource.mPoints[static_cast<std::size_t>(v)];
            if (!(std::isfinite(r_p[0]) && std::isfinite(r_p[1]) && std::isfinite(r_p[2])))
                throw WriteError(std::string(kTilePrefix) + "point " + std::to_string(v) +
                                 " has a non-finite coordinate, which glTF cannot hold");
            box.Add(r_p);
        }
    return box;
}

// The tileset without its tileset.json, which @p rSink never sees.
TileReport tile_run(const Mesh& rMesh, const TileOptions& rOptions, const TileSink& rSink,
                    const std::function<void(const TileTree&)>& rPrepare, std::string& rTileset) {
    tile_check_options(rMesh, rOptions);
    TileReport report;
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    TileSource source{rMesh, rOptions, detail::gltf_collect(rMesh, bases), {}, {}, {}, {}, {}, {}};
    if (source.mSurface.mTriVertices.empty())
        throw std::invalid_argument(std::string(kTilePrefix) +
                                    "the mesh has no surface to tile (2-D cells, or volume cells "
                                    "whose skin can be extracted)");
    const std::size_t dropped =
        source.mSurface.mLineCell.size() + source.mSurface.mVertexCell.size();
    if (dropped > 0)
        report.mWarnings.push_back(std::to_string(dropped) +
                                   " line and vertex cells are not part of the tileset");
    const TileBox box = tile_load_points(source);
    for (std::size_t k = 0; k < 3; ++k)
        source.mCentre[k] = 0.5 * (box.mLo[k] + box.mHi[k]);
    source.mSchema = detail::tile_schema(rMesh, source.mSurface, bases, rOptions, report.mWarnings);
    source.mTree = tile_tree(tile_codes(source, box), rOptions);
    source.mTop = tile_tops(source);
    source.mBorder = tile_border_normals(source);
    rPrepare(source.mTree);
    tile_pyramid(source, rSink);

    report.mNumTriangles = static_cast<std::int64_t>(source.mSurface.mTriVertices.size());
    report.mNumTiles = static_cast<std::int64_t>(source.mTree.mNodes.size());
    report.mNumLevels = source.mTree.mNumLevels;
    report.mNumRootTriangles = source.mTree.mNodes[0].mNumTriangles;
    report.mRootError = source.mTree.mNodes[0].mError;
    std::int64_t full_leaves = 0;
    for (const TileNode& r_node : source.mTree.mNodes) {
        report.mNumLeaves += r_node.IsLeaf() ? 1 : 0;
        report.mNumTileTriangles += r_node.mNumTriangles;
        report.mNumBytes += r_node.mNumBytes;
        if (r_node.mNumTriangles > rOptions.mMaxTriangles) {
            ++report.mNumOversized;
            full_leaves += r_node.IsLeaf() ? 1 : 0;
        }
    }
    if (full_leaves > 0)
        report.mWarnings.push_back(std::to_string(full_leaves) +
                                   " leaf tiles hold more than max_triangles because the octree "
                                   "reached max_depth");
    if (report.mNumOversized > full_leaves)
        report.mWarnings.push_back(
            std::to_string(report.mNumOversized - full_leaves) +
            " simplified tiles hold more than max_triangles: open or non-manifold edges cannot be "
            "simplified away (points that coincide but are not merged make every edge open; "
            "`clean` merges them)");
    for (const std::string& r_warning : report.mWarnings)
        log::warn("tile: {}.", r_warning);
    rTileset = tile_tileset_json(source, report);
    report.mNumBytes += static_cast<std::int64_t>(rTileset.size());
    return report;
}

void tile_write_file(const fs::path& rPath, const std::string& rBytes) {
    auto out = detail::make_classic_ofstream(rPath, std::ios::binary);
    out.write(rBytes.data(), static_cast<std::streamsize>(rBytes.size()));
    out.close();
    if (!out)
        throw WriteError(std::string(kTilePrefix) + "cannot write " + rPath.string());
}

// Whether @p rName is digits `Count` times, joined by '_'.
bool tile_is_numbers(const std::string& rName, int Count) {
    int numbers = 1;
    bool digit = false;
    for (const char c : rName) {
        if (c == '_') {
            if (!digit)
                return false;
            ++numbers;
            digit = false;
        } else if (c >= '0' && c <= '9') {
            digit = true;
        } else {
            return false;
        }
    }
    return digit && numbers == Count;
}

// Remove the files a tileset of ours consists of, and the directories that
// leaves empty. Anything else, and anything behind a link, stays.
void tile_clear(const fs::path& rDirectory) {
    fs::remove(rDirectory / "tileset.json");
    const fs::path tiles = rDirectory / "tiles";
    if (fs::symlink_status(tiles).type() != fs::file_type::directory)
        return;
    std::vector<fs::path> levels;
    for (const fs::directory_entry& r_entry : fs::directory_iterator(tiles))
        if (r_entry.symlink_status().type() == fs::file_type::directory &&
            tile_is_numbers(r_entry.path().filename().string(), 1))
            levels.push_back(r_entry.path());
    for (const fs::path& r_level : levels) {
        std::vector<fs::path> files;
        for (const fs::directory_entry& r_entry : fs::directory_iterator(r_level))
            if (r_entry.symlink_status().type() == fs::file_type::regular &&
                r_entry.path().extension() == ".glb" &&
                tile_is_numbers(r_entry.path().stem().string(), 3))
                files.push_back(r_entry.path());
        for (const fs::path& r_file : files)
            fs::remove(r_file);
        if (fs::is_empty(r_level))
            fs::remove(r_level);
    }
    if (fs::is_empty(tiles))
        fs::remove(tiles);
}

void tile_prepare_directory(const fs::path& rDirectory, const TileTree& rTree, bool Overwrite) {
    if (fs::exists(rDirectory)) {
        if (!fs::is_directory(rDirectory))
            throw std::invalid_argument(std::string(kTilePrefix) + rDirectory.string() +
                                        " is not a directory");
        if (!fs::is_empty(rDirectory)) {
            if (!Overwrite)
                throw std::invalid_argument(std::string(kTilePrefix) + rDirectory.string() +
                                            " is not empty (pass overwrite to replace the tileset "
                                            "in it)");
            tile_clear(rDirectory);
        }
    }
    int last = -1;
    for (const TileNode& r_node : rTree.mNodes)
        if (r_node.mDepth != last) {
            last = r_node.mDepth;
            fs::create_directories(rDirectory / "tiles" / std::to_string(last));
        }
}

}  // namespace

TileUpAxis tile_up_axis_from_name(const std::string& rName) {
    if (rName == "z")
        return TileUpAxis::Z;
    if (rName == "y")
        return TileUpAxis::Y;
    if (rName == "x")
        return TileUpAxis::X;
    throw std::invalid_argument(std::string(kTilePrefix) + "unknown up axis '" + rName +
                                "' (expected x, y or z)");
}

TileReport tile(const Mesh& rMesh, const std::string& rDirectory, const TileOptions& rOptions) {
    if (rDirectory.empty())
        throw std::invalid_argument(std::string(kTilePrefix) + "the output directory has no name");
    const fs::path directory(rDirectory);
    std::string tileset;
    TileReport report;
    try {
        report = tile_run(
            rMesh, rOptions,
            [&](const TileNode& rNode, const std::string& rBytes) {
                tile_write_file(directory / fs::path(rNode.Path()), rBytes);
            },
            [&](const TileTree& rTree) {
                tile_prepare_directory(directory, rTree, rOptions.mOverwrite);
            },
            tileset);
    } catch (const fs::filesystem_error& r_error) {
        throw WriteError(std::string(kTilePrefix) + r_error.what());
    }
    tile_write_file(directory / "tileset.json", tileset);
    return report;
}

TileFiles tile_files(const Mesh& rMesh, const TileOptions& rOptions) {
    TileFiles out;
    std::string tileset;
    std::vector<TileFile> tiles;
    const TileNode* p_first = nullptr;
    out.mReport = tile_run(
        rMesh, rOptions,
        [&](const TileNode& rNode, const std::string& rBytes) {
            tiles[static_cast<std::size_t>(&rNode - p_first)] = {rNode.Path(), rBytes};
        },
        [&](const TileTree& rTree) {
            p_first = rTree.mNodes.data();
            tiles.resize(rTree.mNodes.size());
        },
        tileset);
    std::sort(tiles.begin(), tiles.end(),
              [](const TileFile& rA, const TileFile& rB) { return rA.mPath < rB.mPath; });
    out.mFiles.reserve(tiles.size() + 1);
    out.mFiles.push_back({"tileset.json", std::move(tileset)});
    for (TileFile& r_file : tiles)
        out.mFiles.push_back(std::move(r_file));
    return out;
}

}  // namespace meshioplusplus
