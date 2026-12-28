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
 * @file formats/gltf_common.hpp
 * @brief What the glTF writer shares with `tile`, whose content is glTF too:
 * the surface a mesh is exported as, the region each cell goes to, the custom
 * attribute names and the binary container.
 *
 * A **core-private** header: no installed header names it.
 */

// System includes
#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus::detail {

// What the writer exports, before any grouping or numbering: triangles with the
// facet they were fanned from (the unit a smooth fan may not cross) and the
// input cell that owns them (regions and cell-data colours), line segments, and
// vertex cells. Every id is an input point id.
struct GltfSurface {
    std::vector<std::array<std::int64_t, 3>> mTriVertices;
    std::vector<std::int64_t> mTriFacet;
    std::vector<std::int64_t> mTriCell;
    std::vector<std::array<std::int64_t, 2>> mLineVertices;
    std::vector<std::int64_t> mLineCell;
    std::vector<std::int64_t> mVertexPoint;
    std::vector<std::int64_t> mVertexCell;
};

/// The surface of @p rMesh: the skin of its volume blocks, its 2-D cells, its
/// lines and its vertex cells. A 2-D cell that coincides with a skin facet wins,
/// so a boundary patch keeps its own cells instead of z-fighting with the skin.
/// @p rBases is `block_bases(rMesh)`.
GltfSurface gltf_collect(const Mesh& rMesh, const std::vector<std::int64_t>& rBases);

/// The glTF node (the region) of every cell.
struct GltfNodes {
    std::vector<std::string> mNames;
    std::vector<std::int32_t> mCellNode;  // per global cell
};

/// Each cell goes to the smallest cell region that contains it (ties: the first
/// in the canonical (kind, name, dim, tag) order), regions of one name share a
/// node, and a cell in no region goes to "unassigned". One node named "mesh"
/// without regions or @p ByRegion.
GltfNodes gltf_assign_nodes(const Mesh& rMesh, std::size_t TotalCells, bool ByRegion);

/// `temperature` -> `_TEMPERATURE`: upper-cased ASCII, anything else `_`, and a
/// numeric suffix when two names collapse onto one (@p rTaken holds the names
/// given so far, and gains the result).
std::string gltf_attr_name(const std::string& rName, std::vector<std::string>& rTaken);

/// A GLB file: the header, the JSON chunk padded with spaces and the BIN chunk
/// (left out when empty) padded with zeros. Throws `WriteError` beyond 4 GiB.
std::string glb_container(const std::string& rJson, const std::string& rBin);

}  // namespace meshioplusplus::detail
