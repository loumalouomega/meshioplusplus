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
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <sstream>
#include <optional>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

// External includes
#include "pugixml.hpp"

// Project includes (private, not installed)
#include "pindex_common.hpp"
#include "xdmf_doc.hpp"
#include "xdmf_grid.hpp"
#include "xdmf_sets.hpp"

// Project includes
#include "../detail/block_sink.hpp"
#include "../detail/library_lock.hpp"
#include "meshioplusplus/formats/xdmf.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/xdmf_common.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/region.hpp"

#include "../detail/structured_grid.hpp"
#include "../detail/text_cursor.hpp"
#include "../detail/xdmf_mixed.hpp"
#include "../detail/typed_view.hpp"

#ifdef MESHIOPLUSPLUS_HAS_HDF5
#include "meshioplusplus/detail/hdf5_util.hpp"
#include "../detail/hdf5_row_stream.hpp"
#endif

namespace fs = std::filesystem;

namespace meshioplusplus {

// The document's structure is resolved in the private `formats/xdmf_doc.hpp`, so the
// transient writer's append path resolves it exactly the way this reader does, and a
// grid is read in `formats/xdmf_grid.cpp`.
using xdmfdetail::xdmf_cell_type;
using xdmfdetail::xdmf_follow_reference;
using xdmfdetail::xdmf_item_dims;
using xdmfdetail::xdmf_items;
using xdmfdetail::xdmf_leaf_is_plain;
using xdmfdetail::xdmf_load;
using xdmfdetail::xdmf_read_item;
using xdmfdetail::xdmf_read_leaf;
using xdmfdetail::xdmf_resolve;
using xdmfdetail::xdmf_type_of;
using xdmfdetail::XdmfDoc;
using xdmfdetail::XdmfLeaf;
using xdmfdetail::XdmfSource;

namespace {

// ---- type maps (shared with HMF via detail/xdmf_common.hpp) ----

using xdmfcommon::attribute_type;
using xdmfcommon::concat_cell_data;
using xdmfcommon::dims_string;
using xdmfcommon::meshio_to_xdmf;
using xdmfcommon::numpy_to_xdmf_dtype;
using xdmfcommon::pack_mixed_topology;

/// How deep grids may nest before the reader refuses them.
constexpr int kXdmfMaxDepth = 64;

// ---------------------------------------------------------------------------
// <Set> <-> regions (v16.27.0)
//
// SetType Node -> a Point region, Cell -> a Cell region, Face/Edge -> a Side
// region: the first DataItem holds the cell indices and the second the
// cell-local face or edge indices (the XDMF model's own layout), numbered as
// meshio++ numbers facets (`cell_faces`/`cell_edges`, doc/regions.md). The
// region's dim and tag ride in `<Information Name="meshio++:dim|tag">`.
// ---------------------------------------------------------------------------

std::vector<std::int64_t> xdmf_int_values(const NDArray& rArr) {
    std::vector<std::int64_t> out(rArr.Size());
    // One dtype switch for the array, and no converted copy beside `out`.
    detail::dispatch_dtype(rArr.Dtype(), [&]<class T>() {
        const T* src = rArr.As<T>();
        for (std::size_t i = 0; i < out.size(); ++i)
            out[i] = detail::typed_view_int<T>(src[i]);
    });
    return out;
}

/// The `<Set>`'s region kind, or false for a SetType this reader skips.
bool xdmf_set_kind(const std::string& rSetType, RegionKind& rKind) {
    if (rSetType == "Node")
        rKind = RegionKind::Point;
    else if (rSetType == "Cell")
        rKind = RegionKind::Cell;
    else if (rSetType == "Face" || rSetType == "Edge")
        rKind = RegionKind::Side;
    else
        return false;
    return true;
}

void xdmf_set_dim_tag(const pugi::xml_node& rSet, int& rDim, std::int64_t& rTag) {
    for (pugi::xml_node info : rSet.children("Information")) {
        const std::string name = info.attribute("Name").value();
        if (name == "meshio++:dim")
            rDim = info.attribute("Value").as_int(-1);
        else if (name == "meshio++:tag")
            rTag = info.attribute("Value").as_llong(-1);
    }
}

/// An empty `<DataItem>` (`Dimensions="0"`) has no payload to read.
bool xdmf_empty_item(const pugi::xml_node& rDi) {
    return std::string(rDi.attribute("Dimensions").value()) == "0";
}

/// Read one `<Set>` into @p rRegions, merging a name already met (a Side
/// region written as a Face and an Edge set is one region).
void xdmf_read_set(const pugi::xml_node& rSet, const XdmfSource& rSource,
                   std::vector<Region>& rRegions) {
    const std::string name = rSet.attribute("Name").value();
    const std::string set_type = rSet.attribute("SetType").value();
    RegionKind kind{};
    if (!xdmf_set_kind(set_type, kind)) {
        log::warn("xdmf: skipping set '{}' of SetType '{}'", name, set_type);
        return;
    }
    int dim = -1;
    std::int64_t tag = -1;
    xdmf_set_dim_tag(rSet, dim, tag);
    const std::vector<pugi::xml_node> items = xdmf_items(rSet);
    if (rSet.child("Attribute"))
        log::warn("xdmf: set '{}' carries attributes, which are not read", name);
    const std::size_t need = kind == RegionKind::Side ? 2 : 1;
    if (items.size() < need)
        throw ReadError("XDMF: set '" + name + "' of SetType '" + set_type + "' needs " +
                        std::to_string(need) + " DataItem(s)");
    std::vector<std::int64_t> flat;
    if (!xdmf_empty_item(items[0])) {
        const std::vector<std::int64_t> ids = xdmf_int_values(xdmf_read_item(items[0], rSource));
        if (kind != RegionKind::Side) {
            flat = ids;
        } else {
            const std::vector<std::int64_t> local =
                xdmf_int_values(xdmf_read_item(items[1], rSource));
            if (local.size() != ids.size())
                throw ReadError("XDMF: set '" + name + "' has " + std::to_string(ids.size()) +
                                " cells but " + std::to_string(local.size()) +
                                " local face/edge indices");
            for (std::size_t i = 0; i < ids.size(); ++i) {
                flat.push_back(ids[i]);
                flat.push_back(local[i]);
            }
        }
    }
    for (Region& r_region : rRegions)
        if (r_region.mName == name && r_region.mKind == kind) {
            std::vector<std::int64_t> merged = xdmf_int_values(r_region.mEntries);
            merged.insert(merged.end(), flat.begin(), flat.end());
            flat = std::move(merged);
            r_region = Region(name, kind, r_region.mDim, r_region.mTag, NDArray());
            break;
        }
    const std::size_t stride = kind == RegionKind::Side ? 2 : 1;
    NDArray entries = stride == 1 ? NDArray(DType::Int64, {flat.size()})
                                  : NDArray(DType::Int64, {flat.size() / 2, 2});
    std::copy(flat.begin(), flat.end(), entries.As<std::int64_t>());
    for (Region& r_region : rRegions)
        if (r_region.mName == name && r_region.mKind == kind) {
            r_region.mEntries = std::move(entries);
            return;
        }
    rRegions.emplace_back(name, kind, dim, tag, std::move(entries));
}

void xdmf_attach_regions(Mesh& rMesh, std::vector<Region>& rRegions) {
    for (Region& r_region : rRegions)
        rMesh.AddRegion(std::move(r_region));
}

/// `<Information>` with the `<map key dim>` entries of this library's writers; what
/// other producers put there is theirs, and left alone.
void xdmf_read_information(const pugi::xml_node& rNode, Mesh& rMesh, const ReadOptions& rOpts) {
    const std::string_view payload = rNode.text().get();
    const std::size_t first = payload.find_first_not_of(" \t\r\n");
    if (first == std::string_view::npos || payload[first] != '<')
        return;
    pugi::xml_document info;
    if (!info.load_string(rNode.text().get()))
        throw ReadError("XDMF: malformed Information payload");
    for (pugi::xml_node entry : info.document_element().children()) {
        if (!entry.attribute("key") || !entry.attribute("dim"))
            throw ReadError("XDMF: Information entry needs key and dim");
        if (!rOpts.WantsArray(entry.attribute("key").value()))
            continue;
        std::int64_t tag = 0, dim = 0;
        detail::TextStream tag_stream(entry.text().get());
        detail::TextStream dim_stream(entry.attribute("dim").value());
        if (!(tag_stream >> tag) || !(dim_stream >> dim))
            throw ReadError("XDMF: invalid Information tag or dimension");
        std::string extra;
        if ((tag_stream >> extra) || (dim_stream >> extra))
            throw ReadError("XDMF: invalid Information tag or dimension");
        NDArray data(DType::Int64, {2});
        data.As<std::int64_t>()[0] = tag;
        data.As<std::int64_t>()[1] = dim;
        rMesh.AddFieldData(entry.attribute("key").value(), std::move(data));
    }
}
/// The first temporal collection at or below @p rGrid, in document order.
pugi::xml_node xdmf_find_collection(const pugi::xml_node& rGrid, int Depth) {
    if (std::string_view(rGrid.attribute("GridType").value()) == "Collection" &&
        std::string_view(rGrid.attribute("CollectionType").value()) == "Temporal")
        return rGrid;
    if (Depth > kXdmfMaxDepth)
        throw ReadError("XDMF: grids are nested too deep");
    for (const pugi::xml_node& r_child : rGrid.children("Grid"))
        if (const pugi::xml_node found = xdmf_find_collection(r_child, Depth + 1))
            return found;
    return {};
}

/// The times of a temporal collection: its own list of them, or each step's.
std::vector<double> xdmf_step_times(const pugi::xml_node& rCollection, const XdmfSource& rSource) {
    std::size_t steps = 0;
    for ([[maybe_unused]] const pugi::xml_node& r_step : rCollection.children("Grid"))
        ++steps;
    const pugi::xml_node own = rCollection.child("Time");
    const std::string type = own.attribute("TimeType").value();
    const std::vector<pugi::xml_node> items = xdmf_items(own);
    if (items.size() == 1 && (type == "HyperSlab" || type == "List")) {
        const NDArray values = xdmf_read_item(items[0], rSource);
        std::vector<double> times;
        if (type == "List" && values.Size() == steps) {
            for (std::size_t i = 0; i < steps; ++i)
                times.push_back(detail::read_double(values, i));
            return times;
        }
        if (type == "HyperSlab" && values.Size() == 3) {
            for (std::size_t i = 0; i < steps; ++i)
                times.push_back(detail::read_double(values, 0) +
                                static_cast<double>(i) * detail::read_double(values, 1));
            return times;
        }
    }
    std::vector<double> times;
    for (const pugi::xml_node& r_step : rCollection.children("Grid"))
        times.push_back(r_step.child("Time").attribute("Value").as_double(0.0));
    return times;
}

/// Adds the grids without grids of their own at or below @p rGrid, named by their
/// path; a temporal collection stands for its step @p Step, or its last one.
void xdmf_collect_leaves(const pugi::xml_node& rGrid, const pugi::xml_node& rFallback,
                         const std::string& rPrefix, std::size_t Step, int Depth,
                         std::vector<XdmfLeaf>& rOut) {
    if (Depth > kXdmfMaxDepth)
        throw ReadError("XDMF: grids are nested too deep");
    const std::string type = rGrid.attribute("GridType").value();
    std::vector<pugi::xml_node> children;
    for (const pugi::xml_node& r_child : rGrid.children("Grid"))
        children.push_back(r_child);
    if (type == "Collection" &&
        std::string_view(rGrid.attribute("CollectionType").value()) == "Temporal") {
        if (!children.empty())
            xdmf_collect_leaves(children[std::min(Step, children.size() - 1)], rFallback, rPrefix,
                                Step, Depth + 1, rOut);
        return;
    }
    const std::string name = rGrid.attribute("Name").value();
    if (children.empty()) {
        if (type == "Collection" || type == "Tree")
            return;
        if (!type.empty() && type != "Uniform")
            throw ReadError("XDMF: a grid of GridType " + type + " is not supported");
        rOut.push_back({{rGrid}, rFallback, rPrefix + name});
        return;
    }
    const std::string prefix = name.empty() || Depth == 0 ? rPrefix : rPrefix + name + "/";
    for (const pugi::xml_node& r_child : children)
        xdmf_collect_leaves(r_child, rFallback, prefix, Step, Depth + 1, rOut);
}

/// Every grid to read at a step, each with a name of its own.
std::vector<XdmfLeaf> xdmf_leaves(const XdmfDoc& rDoc, std::size_t Step) {
    std::vector<XdmfLeaf> leaves;
    if (!rDoc.mCollection) {
        const int depth = rDoc.mGrids.size() == 1 ? 0 : 1;
        for (const pugi::xml_node& r_grid : rDoc.mGrids)
            xdmf_collect_leaves(r_grid, {}, "", Step, depth, leaves);
    }
    for (const pugi::xml_node& r_grid : rDoc.mGrids) {
        if (!rDoc.mCollection || xdmf_find_collection(r_grid, 0) != r_grid)
            continue;
        std::vector<XdmfLeaf> more;
        xdmf_collect_leaves(r_grid, rDoc.mMeshGrid, "", Step, 0, more);
        const bool only_data = more.size() == 1 && !more[0].mGrids[0].child("Topology") &&
                               !more[0].mGrids[0].child("Geometry");
        if (only_data && leaves.size() == 1)
            // Another field of the same mesh: some writers give each its own series.
            leaves[0].mGrids.push_back(more[0].mGrids[0]);
        else
            leaves.insert(leaves.end(), more.begin(), more.end());
    }
    std::unordered_map<std::string, std::size_t> seen;
    for (std::size_t i = 0; i < leaves.size(); ++i) {
        const auto has = [&](const char* pTag) {
            return leaves[i].mGrids[0].child(pTag) || leaves[i].mFallback.child(pTag);
        };
        if (!has("Topology") && !has("Geometry"))
            throw ReadError("XDMF: grid '" + leaves[i].mName +
                            "' has neither a Topology nor a Geometry");
        std::string& r_name = leaves[i].mName;
        if (r_name.empty() || r_name.back() == '/')
            r_name += "grid_" + std::to_string(i);
        if (const std::size_t n = seen[r_name]++; n > 0)
            r_name += "_" + std::to_string(n);
    }
    if (leaves.empty())
        throw ReadError("XDMF: the document has no grid with a mesh");
    return leaves;
}

/// Refuses a child of a lone grid that this reader has no meaning for.
void xdmf_check_sections(const pugi::xml_node& rGrid) {
    for (const pugi::xml_node& r_child : rGrid.children()) {
        const std::string tag = r_child.name();
        if (r_child.type() == pugi::node_element && tag.find(':') == std::string::npos &&
            tag != "Topology" && tag != "Geometry" && tag != "Attribute" && tag != "Set" &&
            tag != "Information" && tag != "Time")
            throw ReadError("XDMF: unknown section " + tag);
    }
}

/// A leaf with its sets and, outside a time series, its `<Information>`.
Mesh xdmf_read_grid(const XdmfLeaf& rLeaf, const XdmfSource& rSource, const ReadOptions& rOpts) {
    Mesh mesh = xdmf_read_leaf(rLeaf, rSource, rOpts);
    pugi::xml_node owner = rLeaf.mGrids.front();
    if (!owner.child("Set"))
        owner = rLeaf.mFallback ? rLeaf.mFallback : owner;
    std::vector<Region> regions;
    for (const pugi::xml_node& r_set : owner.children("Set"))
        xdmf_read_set(r_set, rSource, regions);
    xdmf_attach_regions(mesh, regions);
    if (rOpts.WantsAnyData() && !rLeaf.mFallback)
        for (const pugi::xml_node& r_info : rLeaf.mGrids.front().children("Information"))
            xdmf_read_information(r_info, mesh, rOpts);
    return mesh;
}
}  // namespace

Mesh read_xdmf(const std::string& rPath, const ReadOptions& rOpts) {
    pugi::xml_document doc;
    const XdmfSource source = xdmf_load(rPath, doc);
    const XdmfDoc parsed = xdmf_resolve(doc);

    // A temporal collection stands for the step asked for. Its steps may carry
    // their own mesh, or leave it to a grid beside the collection.
    std::size_t step = 0;
    for (const pugi::xml_node& r_grid : parsed.mGrids) {
        const pugi::xml_node collection = xdmf_find_collection(r_grid, 0);
        if (!collection)
            continue;
        std::size_t steps = 0;
        for ([[maybe_unused]] const pugi::xml_node& r_step : collection.children("Grid"))
            ++steps;
        step = rOpts.ResolveTimeStep(steps);
        break;
    }
    const std::vector<XdmfLeaf> leaves = xdmf_leaves(parsed, step);
    if (leaves.size() == 1) {
        if (!parsed.mCollection)
            xdmf_check_sections(leaves[0].mGrids.front());
        return xdmf_read_grid(leaves[0], source, rOpts);
    }

    // Several grids: one mesh of them all, with a cell region per grid, as the
    // blocks of a `.vtm` are read.
    std::vector<Mesh> pieces;
    pieces.reserve(leaves.size());
    std::size_t dim = 0;
    for (const XdmfLeaf& r_leaf : leaves) {
        pieces.push_back(xdmf_read_grid(r_leaf, source, rOpts));
        dim = std::max(dim, pieces.back().PointDim());
    }
    for (Mesh& r_piece : pieces) {
        detail::strip_structured_annotations(r_piece);
        if (r_piece.PointDim() == dim)
            continue;
        const std::size_t own = r_piece.PointDim();
        const std::size_t n = r_piece.NumPoints();
        NDArray points(DType::Float64, {n, dim});
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t c = 0; c < own; ++c)
                points.As<double>()[i * dim + c] =
                    detail::read_double(r_piece.Points(), i * own + c);
        r_piece.AssignPoints(std::move(points));
    }
    std::vector<std::string> names;
    for (const XdmfLeaf& r_leaf : leaves)
        names.push_back(r_leaf.mName);
    return pidx::merge_pieces(std::move(pieces), names);
}

MeshMetadata read_xdmf_metadata(const std::string& rPath, const ReadOptions& rOpts) {
    pugi::xml_document doc;
    const XdmfSource source = xdmf_load(rPath, doc);
    const XdmfDoc parsed = xdmf_resolve(doc);

    // XDMF is the best case for a summary: every <DataItem> declares its shape
    // in a `Dimensions` attribute, so counts are exact without reading any
    // payload -- and for the HDF path, without opening the .h5 file at all.
    MeshMetadata meta;
    std::vector<double> times;
    for (const pugi::xml_node& r_grid : parsed.mGrids)
        if (const pugi::xml_node collection = xdmf_find_collection(r_grid, 0)) {
            times = xdmf_step_times(collection, source);
            break;
        }
    // Array names come from the first step: every step of a series carries
    // the same attributes, and reporting names that only exist at some other
    // step would be a worse answer than reporting the file's own shape.
    const std::vector<XdmfLeaf> leaves = xdmf_leaves(parsed, 0);
    if (leaves.size() != 1 || !xdmf_leaf_is_plain(leaves[0])) {
        // Several grids, a lattice, or a topology whose cells only its values tell.
        ReadOptions all = rOpts;
        all.mTimeStep = 0;
        meta = metadata_from_mesh(read_xdmf(rPath, all));
        meta.mTimeValues = std::move(times);
        meta.mFellBackToFullRead = true;
        return meta;
    }
    meta.mTimeValues = std::move(times);
    const XdmfLeaf& r_leaf = leaves[0];
    if (!parsed.mCollection)
        xdmf_check_sections(r_leaf.mGrids.front());

    const pugi::xml_node topology = r_leaf.Child("Topology");
    const std::vector<std::size_t> cells = xdmf_item_dims(xdmf_items(topology)[0]);
    CellBlockInfo info;
    info.mType = xdmf_cell_type(xdmf_type_of(topology, "TopologyType"));
    info.mNumCells = cells[0];
    info.mNodesPerCell = cells[1];
    meta.mCellBlocks.push_back(std::move(info));
    const std::vector<std::size_t> points = xdmf_item_dims(xdmf_items(r_leaf.Child("Geometry"))[0]);
    meta.mNumPoints = points[0];
    meta.mPointDim = points[1];

    for (const pugi::xml_node& r_grid : r_leaf.mGrids)
        for (const pugi::xml_node& r_child : r_grid.children("Attribute")) {
            const pugi::xml_node node = xdmf_follow_reference(r_child);
            const std::string name = node.attribute("Name").value();
            const std::string center = node.attribute("Center").value();
            std::vector<std::string>* p_names = nullptr;
            if (center.empty() || center == "Node")
                p_names = &meta.mPointDataNames;
            else if (center == "Cell")
                p_names = &meta.mCellDataNames;
            else if (center == "Grid")
                p_names = &meta.mFieldDataNames;
            else if (center != "Face" && center != "Edge")
                throw ReadError("XDMF: unknown attribute center " + center);
            if (p_names && std::find(p_names->begin(), p_names->end(), name) == p_names->end())
                p_names->push_back(name);
        }

    pugi::xml_node owner = r_leaf.mGrids.front();
    if (!owner.child("Set") && r_leaf.mFallback)
        owner = r_leaf.mFallback;
    for (const pugi::xml_node& r_set : owner.children("Set")) {
        // Counted from the first DataItem's declared Dimensions; a Side
        // region written as a Face and an Edge set is one region.
        RegionKind kind{};
        const std::vector<pugi::xml_node> items = xdmf_items(r_set);
        if (items.empty() || !xdmf_set_kind(r_set.attribute("SetType").value(), kind))
            continue;
        RegionSummary rs;
        rs.mName = r_set.attribute("Name").value();
        rs.mKind = kind;
        xdmf_set_dim_tag(r_set, rs.mDim, rs.mTag);
        const std::vector<std::size_t> dims = xdmf_item_dims(items[0]);
        rs.mNumEntries = dims.empty() ? 0 : dims[0];
        bool merged = false;
        for (RegionSummary& r_prev : meta.mRegions)
            if (r_prev.mName == rs.mName && r_prev.mKind == rs.mKind) {
                r_prev.mNumEntries += rs.mNumEntries;
                merged = true;
            }
        if (!merged)
            meta.mRegions.push_back(std::move(rs));
    }
    if (!r_leaf.mFallback)
        for (const pugi::xml_node& r_info : r_leaf.mGrids.front().children("Information")) {
            Mesh fields;
            xdmf_read_information(r_info, fields, {});
            for (const std::string& name : fields.FieldDataNames())
                meta.mFieldDataNames.push_back(name);
        }
    // Match the uniform API's sorted-name guarantee.
    std::sort(meta.mPointDataNames.begin(), meta.mPointDataNames.end());
    std::sort(meta.mCellDataNames.begin(), meta.mCellDataNames.end());
    std::sort(meta.mFieldDataNames.begin(), meta.mFieldDataNames.end());

    meta.mHasBBox = false;  // would require reading the Geometry payload
    return meta;
}

namespace {

// Append a <DataItem> under `parent` carrying `rArr`, storing the heavy data
// through `rStore`. The element side lives here (pugixml is build-only and no
// installed header may name it); the payload side is shared with the transient
// writer via xdmfcommon::DataItemStore.
template <class Store>
void xdmf_add_data_item(pugi::xml_node parent, Store& rStore, const NDArray& rArr) {
    auto [dtype_s, prec] = numpy_to_xdmf_dtype(rArr.Dtype());
    const std::string dims = dims_string(rArr);
    pugi::xml_node di = parent.append_child("DataItem");
    di.append_attribute("DataType") = dtype_s;
    di.append_attribute("Dimensions") = dims.c_str();
    di.append_attribute("Format") = rStore.DataFormat().c_str();
    di.append_attribute("Precision") = prec;
    // Without it a reader takes its own machine's order, which is nearly always little.
    if (std::endian::native == std::endian::big && rStore.DataFormat() == "Binary")
        di.append_attribute("Endian") = "Big";
    di.text().set(rStore.Store(rArr).c_str());
}

/// One Int64 `<DataItem>`, or an empty one (`Dimensions="0"`) with no payload.
template <class Store>
void xdmf_add_ids(pugi::xml_node parent, Store& rStore, const std::vector<std::int64_t>& rIds) {
    if (rIds.empty()) {
        pugi::xml_node di = parent.append_child("DataItem");
        di.append_attribute("DataType") = "Int";
        di.append_attribute("Dimensions") = "0";
        di.append_attribute("Format") = "XML";
        di.append_attribute("Precision") = "8";
        return;
    }
    NDArray a(DType::Int64, {rIds.size()});
    std::copy(rIds.begin(), rIds.end(), a.As<std::int64_t>());
    xdmf_add_data_item(parent, rStore, a);
}

template <class Store>
void xdmf_write_set(pugi::xml_node grid, Store& rStore, const Region& rRegion, const char* pSetType,
                    const std::vector<std::int64_t>& rIds,
                    const std::vector<std::int64_t>* pLocal) {
    pugi::xml_node set = grid.append_child("Set");
    set.append_attribute("Name") = rRegion.mName.c_str();
    set.append_attribute("SetType") = pSetType;
    if (rRegion.mDim != -1) {
        pugi::xml_node info = set.append_child("Information");
        info.append_attribute("Name") = "meshio++:dim";
        info.append_attribute("Value") = std::to_string(rRegion.mDim).c_str();
    }
    if (rRegion.mTag != -1) {
        pugi::xml_node info = set.append_child("Information");
        info.append_attribute("Name") = "meshio++:tag";
        info.append_attribute("Value") = std::to_string(rRegion.mTag).c_str();
    }
    xdmf_add_ids(set, rStore, rIds);
    if (pLocal)
        xdmf_add_ids(set, rStore, *pLocal);
}

template <class M, class Store>
void xdmf_write_region_sets(pugi::xml_node grid, Store& rStore, const M& rMesh) {
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const Region& r_region = rMesh.Region(i);
        const std::int64_t* e = r_region.Entries();
        const std::size_t n = r_region.NumEntries();
        if (r_region.mKind != RegionKind::Side) {
            xdmf_write_set(grid, rStore, r_region,
                           r_region.mKind == RegionKind::Point ? "Node" : "Cell",
                           std::vector<std::int64_t>(e, e + n), nullptr);
            continue;
        }
        // A facet of a 3-D cell is a face, of a 2-D one an edge: split by the
        // owning cell's dimension, one set each (the reader merges them).
        std::vector<std::int64_t> face_cells, face_local, edge_cells, edge_local;
        for (std::size_t k = 0; k < n; ++k) {
            const auto [b, row] = detail::global_to_block_row(bases, e[2 * k]);
            (void)row;
            int dim = 3;
            if (b != static_cast<std::size_t>(-1)) {
                const auto cb = rMesh.Cells(b);
                dim = cb.IsPolyhedron()
                          ? 3
                          : cell_type_dimension(cell_type_from_name(std::string(cb.Type())));
            }
            (dim == 2 ? edge_cells : face_cells).push_back(e[2 * k]);
            (dim == 2 ? edge_local : face_local).push_back(e[2 * k + 1]);
        }
        if (!face_cells.empty() || edge_cells.empty())
            xdmf_write_set(grid, rStore, r_region, "Face", face_cells, &face_local);
        if (!edge_cells.empty())
            xdmf_write_set(grid, rStore, r_region, "Edge", edge_cells, &edge_local);
    }
}

}  // namespace

namespace xdmfdetail {

void xdmf_write_sets(pugi::xml_node grid, xdmfcommon::DataItemStore& rStore, const Mesh& rMesh) {
    xdmf_write_region_sets(grid, rStore, rMesh);
}

}  // namespace xdmfdetail

namespace {

NDArray xdmf_mixed_topology(const Mesh& rMesh, std::size_t& rTotalCells) {
    return pack_mixed_topology(rMesh, rTotalCells);
}

NDArray xdmf_mixed_topology(const detail::BlockShell& rShell, std::size_t& rTotalCells) {
    std::size_t items = 0;
    rTotalCells = 0;
    for (const auto cb : rShell.CellRange()) {
        (void)xdmfcommon::meshio_to_xdmf_index(cb.Type());  // throws for a type that cannot mix
        rTotalCells += cb.NumCells();
        items += cb.NumCells() * xdmfcommon::mixed_row_items(cb.Type(), cb.NodesPerCell());
    }
    return detail::declared_array(DType::Int64, {items});
}

NDArray xdmf_cell_rows(const Mesh& rMesh, const std::string& rName) {
    return concat_cell_data(rMesh, rName);
}

NDArray xdmf_cell_rows(const detail::BlockShell& rShell, const std::string& rName) {
    std::vector<std::size_t> shape = rShell.CellData(rName, 0).Shape();
    shape[0] = static_cast<std::size_t>(detail::block_bases(rShell).back());
    return detail::declared_array(rShell.CellData(rName, 0).Dtype(), std::move(shape));
}

/// Whether a field array is the integer pair of a gmsh-style group.
bool xdmf_is_tag_dim(const NDArray& rData) {
    return rData.Dtype() != DType::Float32 && rData.Dtype() != DType::Float64 &&
           rData.Shape() == std::vector<std::size_t>{2};
}

/// The light data of a mesh, or of the shell of one (`detail/block_sink.hpp`),
/// its arrays handed to `rStore` in document order.
template <class M, class Store>
void xdmf_fill_document(pugi::xml_document& rDoc, const M& rMesh, Store& rStore) {
    pugi::xml_node xdmf = rDoc.append_child("Xdmf");
    xdmf.append_attribute("Version") = "3.0";
    pugi::xml_node domain = xdmf.append_child("Domain");
    pugi::xml_node grid = domain.append_child("Grid");
    grid.append_attribute("Name") = "Grid";

    // field_data: the [tag, dim] pairs of gmsh-style groups, as one Information
    // element holding `<main><map key=".." dim="..">tag</map></main>` (what the
    // readers take back). Any other array is an attribute of the grid, below.
    {
        pugi::xml_document info;
        pugi::xml_node main_node = info.append_child("main");
        std::size_t entries = 0;
        for (const std::string& name : rMesh.FieldDataNames()) {
            const NDArray& data = rMesh.FieldData(name);
            if (!xdmf_is_tag_dim(data))
                continue;
            pugi::xml_node entry = main_node.append_child("map");
            entry.append_attribute("key") = name.c_str();
            entry.append_attribute("dim") = std::to_string(detail::read_int(data, 1)).c_str();
            entry.append_child(pugi::node_pcdata)
                .set_value(std::to_string(detail::read_int(data, 0)).c_str());
            ++entries;
        }
        if (entries > 0) {
            auto payload = detail::make_classic_ostringstream();
            info.save(payload, "", pugi::format_raw | pugi::format_no_declaration);
            pugi::xml_node node = grid.append_child("Information");
            node.append_attribute("Name") = "Information";
            node.append_attribute("Value") = std::to_string(entries).c_str();
            node.append_child(pugi::node_pcdata).set_value(payload.str().c_str());
        }
    }

    // Geometry
    const NDArray& points = rMesh.Points();
    const std::size_t pdim = points.Shape().size() >= 2 ? points.Shape()[1] : 3;
    if (pdim > 3)
        throw WriteError("XDMF: can only write points up to dimension 3");
    const char* geo_type = (pdim == 1) ? "X" : (pdim == 2) ? "XY" : "XYZ";
    pugi::xml_node geo = grid.append_child("Geometry");
    geo.append_attribute("GeometryType") = geo_type;
    xdmf_add_data_item(geo, rStore, points);

    // Topology
    if (rMesh.NumCellBlocks() == 1) {
        const auto cb = rMesh.Cells(0);
        const NDArray& conn = cb.Conn();
        pugi::xml_node topo = grid.append_child("Topology");
        topo.append_attribute("TopologyType") = meshio_to_xdmf(cb.Type());
        topo.append_attribute("NumberOfElements") = std::to_string(cb.NumCells()).c_str();
        topo.append_attribute("NodesPerElement") = std::to_string(detail::cols(conn)).c_str();
        xdmf_add_data_item(topo, rStore, conn);
    } else if (rMesh.NumCellBlocks() > 1) {
        std::size_t total_cells = 0;
        NDArray cd = xdmf_mixed_topology(rMesh, total_cells);
        pugi::xml_node topo = grid.append_child("Topology");
        topo.append_attribute("TopologyType") = "Mixed";
        topo.append_attribute("NumberOfElements") = std::to_string(total_cells).c_str();
        xdmf_add_data_item(topo, rStore, cd);
    }

    // Point data (sorted key order for deterministic output)
    for (const auto& name : rMesh.PointDataNames()) {
        const NDArray& d = rMesh.PointData(name);
        pugi::xml_node att = grid.append_child("Attribute");
        att.append_attribute("Name") = name.c_str();
        att.append_attribute("AttributeType") = attribute_type(d.Shape()).c_str();
        att.append_attribute("Center") = "Node";
        xdmf_add_data_item(att, rStore, d);
    }

    // Cell data (concatenated across blocks: raw_from_cell_data)
    for (const auto& name : rMesh.CellDataNames()) {
        if (rMesh.CellDataNumBlocks(name) == 0)
            continue;
        NDArray raw = xdmf_cell_rows(rMesh, name);
        pugi::xml_node att = grid.append_child("Attribute");
        att.append_attribute("Name") = name.c_str();
        att.append_attribute("AttributeType") = attribute_type(raw.Shape()).c_str();
        att.append_attribute("Center") = "Cell";
        xdmf_add_data_item(att, rStore, raw);
    }

    for (const std::string& name : rMesh.FieldDataNames()) {
        const NDArray& d = rMesh.FieldData(name);
        if (xdmf_is_tag_dim(d))
            continue;
        if (d.Size() == 0) {
            log::warn("XDMF: field_data '{}' is empty; not written", name);
            continue;
        }
        NDArray row = d;
        if (d.Shape().empty()) {
            row = NDArray(d.Dtype(), {1});
            std::memcpy(row.Data(), d.Data(), d.Nbytes());
        }
        pugi::xml_node att = grid.append_child("Attribute");
        att.append_attribute("Name") = name.c_str();
        att.append_attribute("AttributeType") = attribute_type(row.Shape()).c_str();
        att.append_attribute("Center") = "Grid";
        xdmf_add_data_item(att, rStore, row);
    }

    // Regions as <Set>s (see "<Set> <-> regions" above).
    xdmf_write_region_sets(grid, rStore, rMesh);
}

std::string xdmf_heavy_base(const std::string& rPath) {
    return rPath.substr(0, rPath.find_last_of('.'));
}

/// `BlockWriter`'s stand-in for `DataItemStore`: gives every array the name the
/// store would, and keeps the ones that have values (the sets) for the end.
class XdmfPlanStore {
public:
    XdmfPlanStore(std::string DataFormat, std::string Base)
        : mFormat(std::move(DataFormat)), mBase(std::move(Base)) {}
    const std::string& DataFormat() const { return mFormat; }
    std::string BinPath(std::size_t Item) const { return mBase + std::to_string(Item) + ".bin"; }
    std::string H5Path() const { return mBase + ".h5"; }
    std::string Store(const NDArray& rArr) {
        const std::size_t item = mItems.size();
        mItems.push_back(rArr);  // a view stays a view: nothing is copied of a declared array
        if (mFormat == "Binary")
            return BinPath(item);
        const std::string h5 = H5Path();
        const std::size_t slash = h5.find_last_of("/\\");
        return (slash == std::string::npos ? h5 : h5.substr(slash + 1)) + ":/data" +
               std::to_string(item);
    }
    std::vector<NDArray> mItems;

private:
    std::string mFormat, mBase;
};

/// `BlockWriter`'s XDMF: the document is known from the header and saved at the
/// end; the arrays go to their datasets or `.bin` files as they come.
class XdmfBlockSink final : public detail::BlockSink {
public:
    using Kind = detail::BlockSlot::Kind;

    XdmfBlockSink(std::string Path, const detail::BlockShell& rShell,
                  const std::string& rDataFormat, int Gzip)
        : mPath(std::move(Path)),
          mrShell(rShell),
          mStore(rDataFormat, xdmf_heavy_base(mPath)),
          mHdf(rDataFormat == "HDF"),
          mGzip(Gzip) {
#ifdef MESHIOPLUSPLUS_HAS_HDF5
        const bool known = mHdf || rDataFormat == "Binary";
#else
        const bool known = rDataFormat == "Binary";
#endif
        if (!known)
            throw WriteError("XDMF: cannot write data format " + rDataFormat + " in slices");
        if (Gzip >= 0 && !mHdf)
            throw WriteError("XDMF: only the HDF data format has a gzip level");
        xdmf_fill_document(mDoc, rShell, mStore);
#ifdef MESHIOPLUSPLUS_HAS_HDF5
        if (mHdf) {
            const detail::LibraryLock lock;
            mFile = h5::create_file(mStore.H5Path());
        }
#endif
    }

    void Begin(const detail::BlockSlot& rSlot) override {
        if (rSlot.mBlock == 0)
            BeginItem();
    }

    void Write(const detail::BlockSlot& rSlot, const NDArray& rRows) override {
        if (rSlot.mKind != Kind::Cells || mrShell.NumCellBlocks() == 1) {
            Put(rRows.Data(), rRows.Shape()[0], rRows.Nbytes());
            return;
        }
        const std::string& type = mrShell.Header().mBlocks[rSlot.mBlock].mType;
        std::vector<std::int64_t> mixed(rRows.Shape()[0] *
                                        xdmfcommon::mixed_row_items(type, rRows.Shape()[1]));
        xdmfcommon::pack_mixed_rows(type, rRows, mixed.data());
        Put(mixed.data(), mixed.size(), mixed.size() * sizeof(std::int64_t));
    }

    void End(const detail::BlockSlot& rSlot) override {
        const bool blocks = rSlot.mKind == Kind::Cells || rSlot.mKind == Kind::CellData;
        if (!blocks || rSlot.mBlock + 1 == mrShell.NumCellBlocks())
            EndItem();
    }

    void Finish() override {
        while (mItem < mStore.mItems.size()) {  // the sets
            const NDArray& array = mStore.mItems[mItem];
            BeginItem();
            Put(array.Data(), array.Shape()[0], array.Nbytes());
            EndItem();
        }
#ifdef MESHIOPLUSPLUS_HAS_HDF5
        if (mHdf) {
            const detail::LibraryLock lock;
            h5::flush_file(mFile);
            mFile.Reset();
        }
#endif
        if (!mDoc.save_file(mPath.c_str(), "  "))
            throw WriteError("XDMF: could not write " + mPath);
    }

    void Abandon() noexcept override {
        std::error_code ignored;
#ifdef MESHIOPLUSPLUS_HAS_HDF5
        if (mHdf) {
            const detail::LibraryLock lock;
            mStream = h5::RowStream();
            mFile.Reset();
            fs::remove(mStore.H5Path(), ignored);
        }
#endif
        if (mBin)
            mBin->close();
        if (!mHdf)
            for (std::size_t i = 0; i < std::min(mItem + 1, mStore.mItems.size()); ++i)
                fs::remove(mStore.BinPath(i), ignored);
        fs::remove(mPath, ignored);
    }

private:
    void BeginItem() {
#ifdef MESHIOPLUSPLUS_HAS_HDF5
        if (mHdf) {
            const detail::LibraryLock lock;
            const NDArray& item = mStore.mItems[mItem];
            mStream = h5::RowStream(mFile, "data" + std::to_string(mItem), item.Dtype(),
                                    item.Shape(), mGzip);
            return;
        }
#endif
        mBin = std::make_unique<std::ofstream>(
            detail::make_classic_ofstream(mStore.BinPath(mItem), std::ios::binary));
        if (!*mBin)
            throw WriteError("XDMF: could not write " + mStore.BinPath(mItem));
    }

    void Put(const void* pData, [[maybe_unused]] std::size_t NumRows, std::size_t Bytes) {
#ifdef MESHIOPLUSPLUS_HAS_HDF5
        if (mHdf) {
            const detail::LibraryLock lock;
            mStream.Append(pData, NumRows);
            return;
        }
#endif
        mBin->write(static_cast<const char*>(pData), static_cast<std::streamsize>(Bytes));
    }

    void EndItem() {
#ifdef MESHIOPLUSPLUS_HAS_HDF5
        if (mHdf) {
            const detail::LibraryLock lock;
            mStream.Finish();
        }
#endif
        if (!mHdf) {
            mBin->close();
            if (!*mBin)
                throw WriteError("XDMF: could not write " + mStore.BinPath(mItem));
        }
        ++mItem;
    }

    std::string mPath;
    const detail::BlockShell& mrShell;
    XdmfPlanStore mStore;
    bool mHdf;
    [[maybe_unused]] int mGzip;  ///< read only when built with HDF5
    pugi::xml_document mDoc;
    std::size_t mItem = 0;                ///< the array being written, into the plan
    std::unique_ptr<std::ofstream> mBin;  ///< the open `.bin` file
#ifdef MESHIOPLUSPLUS_HAS_HDF5
    h5::Hid mFile;
    h5::RowStream mStream;
#endif
};

}  // namespace

std::unique_ptr<detail::BlockSink> detail::make_xdmf_block_sink(const std::string& rPath,
                                                                const BlockShell& rShell,
                                                                const std::string& rDataFormat,
                                                                int GzipLevel) {
    return std::make_unique<XdmfBlockSink>(rPath, rShell, rDataFormat, GzipLevel);
}

void write_xdmf(const std::string& rPath, const Mesh& rMesh, const std::string& rDataFormat,
                int gzip_level) {
    // Only the HDF flavour reaches HDF5; XML and Binary writes need no lock.
    std::optional<detail::LibraryLock> lock;
    if (rDataFormat == "HDF")
        lock.emplace();
#ifdef MESHIOPLUSPLUS_HAS_HDF5
    const bool hdf_ok = true;
#else
    const bool hdf_ok = false;
#endif
    if (rDataFormat != "XML" && rDataFormat != "Binary" && !(rDataFormat == "HDF" && hdf_ok))
        throw WriteError("XDMF C++ core cannot write data format " + rDataFormat);

    xdmfcommon::DataItemStore store(rDataFormat, xdmf_heavy_base(rPath), gzip_level);

    pugi::xml_document doc;
    xdmf_fill_document(doc, rMesh, store);

    if (!doc.save_file(rPath.c_str(), "  "))
        throw WriteError("XDMF: could not write " + rPath);
}

}  // namespace meshioplusplus
