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
 * @file formats/xdmf_grid.hpp
 * @brief What an XDMF `<Grid>` holds, as a mesh: its `<DataItem>`s, `<Topology>`,
 * `<Geometry>` and `<Attribute>`s.
 *
 * A **core-private** header (the `xdmf_doc.hpp` precedent, and for its reason: it
 * names `pugi::xml_node` by value). The Python twin is `xdmf/_grid.py`.
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// External includes
#include "pugixml.hpp"

// Project includes
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/read_options.hpp"

namespace meshioplusplus::xdmfdetail {

/// What a `<DataItem>` needs besides itself: where its files lie, the entities the
/// document declares (`<!ENTITY HeavyData "run.h5">`), and the document's size.
struct XdmfSource {
    std::filesystem::path mBaseDir;
    std::unordered_map<std::string, std::string> mEntities;
    std::size_t mDocumentBytes = 0;
};

/// Loads the document and what its items need. Throws `ReadError`.
XdmfSource xdmf_load(const std::string& rPath, pugi::xml_document& rDoc);

/// The node a `Reference` attribute leads to (`Reference="XML"` with the XPath as
/// text, or the XPath itself), or the node itself. The target has the same name.
pugi::xml_node xdmf_follow_reference(pugi::xml_node Node);

/// Whether @p rNode is a `<DataItem>`, or a `<DataStructure>` as older files say.
bool xdmf_is_item(const pugi::xml_node& rNode);

/// The `<DataItem>` children of @p rNode.
std::vector<pugi::xml_node> xdmf_items(const pugi::xml_node& rNode);

/// The `Dimensions` of the item @p rItem leads to.
std::vector<std::size_t> xdmf_item_dims(const pugi::xml_node& rItem);

/// Reads one `<DataItem>`, `HyperSlab` ones included.
NDArray xdmf_read_item(const pugi::xml_node& rItem, const XdmfSource& rSource);

/// The `Type` of an element, by either of its names, in upper case.
std::string xdmf_type_of(const pugi::xml_node& rNode, const char* pLongName);

/// A topology type in upper case as meshio++ names it (`TRI_6` is `triangle6`); empty
/// when it is not a fixed type.
std::string xdmf_cell_type(const std::string& rUpper);

/// One grid to read: the node its data comes from, more nodes that only add
/// attributes, and the grid that has the mesh when a time step has none.
struct XdmfLeaf {
    std::vector<pugi::xml_node> mGrids;
    pugi::xml_node mFallback;
    std::string mName;

    /// The leaf's own child @p pTag, or the fallback's, `Reference`s followed.
    pugi::xml_node Child(const char* pTag) const;
};

/// Whether attribute lookups alone describe @p rLeaf: one block of a fixed type and
/// one list of points, each with a row per cell or point.
bool xdmf_leaf_is_plain(const XdmfLeaf& rLeaf);

/// Reads a grid's points, cells and the arrays that @p rOpts wants.
Mesh xdmf_read_leaf(const XdmfLeaf& rLeaf, const XdmfSource& rSource, const ReadOptions& rOpts);

}  // namespace meshioplusplus::xdmfdetail
