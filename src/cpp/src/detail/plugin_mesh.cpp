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
// Meshes and errors across the plugin boundary. See detail/plugin_mesh.hpp.

// System includes
#include <cstring>
#include <limits>
#include <new>
#include <stdexcept>
#include <type_traits>
#include <utility>

// Project includes
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/region.hpp"

// Project includes (private, not installed)
#include "plugin_mesh.hpp"

namespace meshioplusplus::detail {

namespace {

[[noreturn]] void plugin_mesh_bad(const std::string& rWhat) {
    throw std::runtime_error("the plugin returned a mesh with " + rWhat);
}

/// The product of @p First and @p Second as a size.
std::size_t plugin_count(std::int64_t First, std::int64_t Second, const char* pWhat) {
    if (First < 0 || Second < 0 ||
        (Second > 0 && First > std::numeric_limits<std::int64_t>::max() / 8 / Second))
        plugin_mesh_bad(std::string("a bad number of ") + pWhat);
    return static_cast<std::size_t>(First) * static_cast<std::size_t>(Second);
}

/// Reports a count without its array.
void plugin_need(const void* pArray, std::size_t Count, const char* pWhat) {
    if (Count > 0 && !pArray)
        plugin_mesh_bad(std::string("no ") + pWhat);
}

/// MIO_PLUGIN_AT for C++: the header's macro is written with C casts.
template <class T>
T* plugin_at(T* pFirst, std::int64_t Index) {
    using Byte = std::conditional_t<std::is_const_v<T>, const char, char>;
    return reinterpret_cast<T*>(reinterpret_cast<Byte*>(pFirst) +
                                static_cast<std::size_t>(Index) * pFirst->struct_size);
}

/// Element @p Index of an array of structs whose size is the plugin's.
template <class T>
const T& plugin_item(const T* pFirst, std::int64_t Index) {
    if (pFirst->struct_size < sizeof(T) || pFirst->struct_size % alignof(T) != 0)
        plugin_mesh_bad("a struct without its struct_size");
    return *plugin_at(pFirst, Index);
}

std::string plugin_text(const char* pText) {
    return pText ? std::string(pText) : std::string();
}

/// An owned array of @p rShape filled from @p pData.
NDArray plugin_array(DType Type, std::vector<std::size_t> Shape, const void* pData) {
    NDArray out(Type, std::move(Shape));
    if (out.Nbytes() > 0)
        std::memcpy(out.Data(), pData, out.Nbytes());
    return out;
}

NDArray plugin_data_array(const mio_plugin_array& rArray, std::size_t Rows, bool HasRows) {
    const std::string name = plugin_text(rArray.name);
    const auto bad = [&](const char* pWhat) {
        plugin_mesh_bad("a data array '" + name + "' " + pWhat);
    };
    if (rArray.dtype < MIO_PLUGIN_FLOAT32 || rArray.dtype > MIO_PLUGIN_UINT64)
        bad("of an unknown type");
    if (rArray.num_dims < 0 || rArray.num_dims > 32 || (rArray.num_dims > 0 && !rArray.shape))
        bad("without a shape");
    std::vector<std::size_t> shape;
    std::int64_t total = 1;
    for (std::int64_t d = 0; d < rArray.num_dims; ++d) {
        total = static_cast<std::int64_t>(plugin_count(total, rArray.shape[d], "values"));
        shape.push_back(static_cast<std::size_t>(rArray.shape[d]));
    }
    if (HasRows && (shape.empty() || shape[0] != Rows))
        bad("of the wrong length");
    if (total > 0 && !rArray.data)
        bad("without its values");
    return plugin_array(static_cast<DType>(rArray.dtype), std::move(shape), rArray.data);
}

}  // namespace

// --- a mesh as the contract's structs -------------------------------------------------

PluginMeshView::PluginMeshView(const Mesh& rMesh) {
    mMesh.struct_size = sizeof(mMesh);
    const NDArray& r_points = rMesh.Points();
    mMesh.num_points = static_cast<std::int64_t>(rMesh.NumPoints());
    mMesh.dim = static_cast<std::int64_t>(rMesh.PointDim());
    if (r_points.Dtype() == DType::Float64) {
        mMesh.points = const_cast<double*>(r_points.As<double>());
    } else {
        mPoints.resize(r_points.Size());
        for (std::size_t i = 0; i < mPoints.size(); ++i)
            mPoints[i] = read_double(r_points, i);
        mMesh.points = mPoints.data();
    }
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cells = rMesh.Cells(b);
        if (cells.IsRagged())
            throw Unsupported(
                "a provider plugin takes no polyhedra and no polygons of several "
                "sizes (convert_cells first)");
        mio_plugin_cell_block block{};
        block.struct_size = sizeof(block);
        block.type = mStrings.emplace_back(cells.Type()).c_str();
        block.num_cells = static_cast<std::int64_t>(cells.NumCells());
        block.nodes_per_cell = static_cast<std::int64_t>(cells.NodesPerCell());
        const NDArray& r_conn = cells.Conn();
        if (r_conn.Dtype() == DType::Int64) {
            block.connectivity = const_cast<std::int64_t*>(r_conn.As<std::int64_t>());
        } else {
            std::vector<std::int64_t>& r_copy = mIndices.emplace_back(r_conn.Size());
            for (std::size_t i = 0; i < r_copy.size(); ++i)
                r_copy[i] = read_int(r_conn, i);
            block.connectivity = r_copy.data();
        }
        mBlocks.push_back(block);
    }
    for (const std::string& r_name : rMesh.PointDataNames())
        AddArray(r_name, MIO_PLUGIN_POINT_DATA, 0, rMesh.PointData(r_name));
    for (const std::string& r_name : rMesh.CellDataNames())
        for (std::size_t b = 0; b < rMesh.CellDataNumBlocks(r_name); ++b)
            AddArray(r_name, MIO_PLUGIN_CELL_DATA, b, rMesh.CellData(r_name, b));
    for (const std::string& r_name : rMesh.FieldDataNames())
        AddArray(r_name, MIO_PLUGIN_FIELD_DATA, 0, rMesh.FieldData(r_name));
    for (std::size_t r = 0; r < rMesh.NumRegions(); ++r) {
        const Region& r_region = rMesh.Region(r);
        mio_plugin_region region{};
        region.struct_size = sizeof(region);
        region.name = r_region.mName.c_str();
        region.kind = static_cast<std::int32_t>(r_region.mKind);
        region.dim = r_region.mDim;
        region.tag = r_region.mTag;
        region.num_entries = static_cast<std::int64_t>(r_region.NumEntries());
        region.entries = const_cast<std::int64_t*>(r_region.Entries());
        mRegions.push_back(region);
    }
    mMesh.num_blocks = static_cast<std::int64_t>(mBlocks.size());
    mMesh.blocks = mBlocks.data();
    mMesh.num_arrays = static_cast<std::int64_t>(mArrays.size());
    mMesh.arrays = mArrays.data();
    mMesh.num_regions = static_cast<std::int64_t>(mRegions.size());
    mMesh.regions = mRegions.data();
}

void PluginMeshView::AddArray(const std::string& rName, std::int32_t Location, std::size_t Block,
                              const NDArray& rArray) {
    std::vector<std::int64_t>& r_shape = mIndices.emplace_back();
    for (const std::size_t extent : rArray.Shape())
        r_shape.push_back(static_cast<std::int64_t>(extent));
    mio_plugin_array array{};
    array.struct_size = sizeof(array);
    array.name = mStrings.emplace_back(rName).c_str();
    array.location = Location;
    array.dtype = static_cast<std::int32_t>(rArray.Dtype());
    array.block = static_cast<std::int64_t>(Block);
    array.num_dims = static_cast<std::int64_t>(r_shape.size());
    array.shape = r_shape.data();
    array.data = const_cast<void*>(static_cast<const void*>(rArray.Data()));
    mArrays.push_back(array);
}

// --- a mesh from the contract's structs ------------------------------------------------

Mesh mesh_from_plugin(const mio_plugin_mesh& rMesh) {
    if (rMesh.dim < 1 || rMesh.dim > 3)
        plugin_mesh_bad("points of " + std::to_string(rMesh.dim) + " coordinates");
    const std::size_t coordinates = plugin_count(rMesh.num_points, rMesh.dim, "points");
    plugin_need(rMesh.points, coordinates, "points");
    const auto num_points = static_cast<std::size_t>(rMesh.num_points);
    Mesh out;
    out.AssignPoints(plugin_array(DType::Float64, {num_points, static_cast<std::size_t>(rMesh.dim)},
                                  rMesh.points));

    plugin_need(rMesh.blocks, plugin_count(rMesh.num_blocks, 1, "cell blocks"), "cell blocks");
    std::vector<std::size_t> block_sizes;
    std::int64_t num_cells = 0;
    for (std::int64_t b = 0; b < rMesh.num_blocks; ++b) {
        const mio_plugin_cell_block& r_block = plugin_item(rMesh.blocks, b);
        const std::size_t size = plugin_count(r_block.num_cells, r_block.nodes_per_cell, "nodes");
        plugin_need(r_block.type, 1, "a cell block's type");
        plugin_need(r_block.connectivity, size, "a cell block's connectivity");
        for (std::size_t i = 0; i < size; ++i)
            if (r_block.connectivity[i] < 0 || r_block.connectivity[i] >= rMesh.num_points)
                plugin_mesh_bad("a cell that names a point it does not have");
        const auto cells = static_cast<std::size_t>(r_block.num_cells);
        out.AddCellBlock(
            r_block.type,
            plugin_array(DType::Int64, {cells, static_cast<std::size_t>(r_block.nodes_per_cell)},
                         r_block.connectivity));
        block_sizes.push_back(cells);
        num_cells += r_block.num_cells;
    }

    plugin_need(rMesh.arrays, plugin_count(rMesh.num_arrays, 1, "data arrays"), "data arrays");
    // A cell array arrives block by block, in any order.
    std::vector<std::pair<std::string, std::vector<NDArray>>> cell_data;
    for (std::int64_t a = 0; a < rMesh.num_arrays; ++a) {
        const mio_plugin_array& r_array = plugin_item(rMesh.arrays, a);
        const std::string name = plugin_text(r_array.name);
        if (r_array.location == MIO_PLUGIN_POINT_DATA) {
            out.AddPointData(name, plugin_data_array(r_array, num_points, true));
        } else if (r_array.location == MIO_PLUGIN_FIELD_DATA) {
            out.AddFieldData(name, plugin_data_array(r_array, 0, false));
        } else if (r_array.location == MIO_PLUGIN_CELL_DATA) {
            if (r_array.block < 0 || r_array.block >= rMesh.num_blocks)
                plugin_mesh_bad("a data array '" + name + "' of a block it does not have");
            const auto block = static_cast<std::size_t>(r_array.block);
            std::size_t at = 0;
            while (at < cell_data.size() && cell_data[at].first != name)
                ++at;
            if (at == cell_data.size())
                cell_data.emplace_back(name, std::vector<NDArray>(block_sizes.size()));
            cell_data[at].second[block] = plugin_data_array(r_array, block_sizes[block], true);
        } else {
            plugin_mesh_bad("a data array '" + name + "' at an unknown location");
        }
    }
    for (auto& [r_name, r_blocks] : cell_data) {
        for (const NDArray& r_block : r_blocks)
            if (r_block.Shape().empty())
                plugin_mesh_bad("a data array '" + r_name + "' that misses a cell block");
        out.AddCellData(r_name, std::move(r_blocks));
    }

    plugin_need(rMesh.regions, plugin_count(rMesh.num_regions, 1, "regions"), "regions");
    for (std::int64_t r = 0; r < rMesh.num_regions; ++r) {
        const mio_plugin_region& r_region = plugin_item(rMesh.regions, r);
        const std::string name = plugin_text(r_region.name);
        if (r_region.kind < MIO_PLUGIN_REGION_POINT || r_region.kind > MIO_PLUGIN_REGION_SIDE)
            plugin_mesh_bad("a region '" + name + "' of an unknown kind");
        const auto kind = static_cast<RegionKind>(r_region.kind);
        const std::size_t stride = kind == RegionKind::Side ? 2 : 1;
        const std::size_t size =
            plugin_count(r_region.num_entries, static_cast<std::int64_t>(stride), "region entries");
        plugin_need(r_region.entries, size, "a region's entries");
        const std::int64_t limit = kind == RegionKind::Point ? rMesh.num_points : num_cells;
        for (std::size_t i = 0; i < size; i += stride)
            if (r_region.entries[i] < 0 || r_region.entries[i] >= limit ||
                (stride == 2 && r_region.entries[i + 1] < 0))
                plugin_mesh_bad("a region '" + name + "' that names what it does not have");
        std::vector<std::size_t> shape{size / stride};
        if (stride == 2)
            shape.push_back(2);
        out.AddRegion(Region(name, kind, r_region.dim, r_region.tag,
                             plugin_array(DType::Int64, std::move(shape), r_region.entries)));
    }
    return out;
}

// --- a result, allocated by the host ------------------------------------------------------

template <class T>
T* plugin_copy(const T* pValues, std::size_t Count, PluginAllocFn pAlloc) {
    if (Count == 0)
        return nullptr;
    if (Count > std::numeric_limits<std::size_t>::max() / sizeof(T))
        throw std::bad_alloc();
    void* const p_out = pAlloc(Count * sizeof(T));
    if (!p_out)
        throw std::bad_alloc();
    std::memcpy(p_out, pValues, Count * sizeof(T));
    return static_cast<T*>(p_out);
}
template double* plugin_copy(const double*, std::size_t, PluginAllocFn);
template std::int64_t* plugin_copy(const std::int64_t*, std::size_t, PluginAllocFn);

char* plugin_copy(const std::string& rText, PluginAllocFn pAlloc) {
    return plugin_copy<char>(rText.c_str(), rText.size() + 1, pAlloc);
}

namespace {

/// Zeroed room for @p Count structs, so a result is freed right at any moment.
template <class T>
T* plugin_structs(std::int64_t Count, PluginAllocFn pAlloc) {
    const std::vector<T> zero(static_cast<std::size_t>(Count));
    return plugin_copy(zero.data(), zero.size(), pAlloc);
}

}  // namespace

void mesh_to_plugin(const Mesh& rMesh, PluginAllocFn pAlloc, mio_plugin_mesh& rOut) {
    const PluginMeshView view(rMesh);
    const mio_plugin_mesh& r_in = *view.Get();
    const auto count = [](std::int64_t First, std::int64_t Second) {
        return static_cast<std::size_t>(First) * static_cast<std::size_t>(Second);
    };
    rOut.points = plugin_copy(r_in.points, count(r_in.num_points, r_in.dim), pAlloc);
    rOut.num_points = r_in.num_points;
    rOut.dim = r_in.dim;
    // A count goes in with its array of zeroed structs, and each struct is filled in place.
    rOut.blocks = plugin_structs<mio_plugin_cell_block>(r_in.num_blocks, pAlloc);
    rOut.num_blocks = r_in.num_blocks;
    for (std::int64_t b = 0; b < r_in.num_blocks; ++b)
        rOut.blocks[b].struct_size = sizeof(mio_plugin_cell_block);
    for (std::int64_t b = 0; b < r_in.num_blocks; ++b) {
        const mio_plugin_cell_block& r_from = r_in.blocks[b];
        mio_plugin_cell_block& r_to = rOut.blocks[b];
        r_to.type = plugin_copy(r_from.type, pAlloc);
        r_to.connectivity = plugin_copy(r_from.connectivity,
                                        count(r_from.num_cells, r_from.nodes_per_cell), pAlloc);
        r_to.num_cells = r_from.num_cells;
        r_to.nodes_per_cell = r_from.nodes_per_cell;
    }
    rOut.arrays = plugin_structs<mio_plugin_array>(r_in.num_arrays, pAlloc);
    rOut.num_arrays = r_in.num_arrays;
    for (std::int64_t a = 0; a < r_in.num_arrays; ++a)
        rOut.arrays[a].struct_size = sizeof(mio_plugin_array);
    for (std::int64_t a = 0; a < r_in.num_arrays; ++a) {
        const mio_plugin_array& r_from = r_in.arrays[a];
        mio_plugin_array& r_to = rOut.arrays[a];
        std::size_t bytes = dtype_size(static_cast<DType>(r_from.dtype));
        for (std::int64_t d = 0; d < r_from.num_dims; ++d)
            bytes *= static_cast<std::size_t>(r_from.shape[d]);
        r_to.name = plugin_copy(r_from.name, pAlloc);
        r_to.shape = plugin_copy(r_from.shape, count(r_from.num_dims, 1), pAlloc);
        r_to.data = plugin_copy<char>(static_cast<const char*>(r_from.data), bytes, pAlloc);
        r_to.location = r_from.location;
        r_to.dtype = r_from.dtype;
        r_to.block = r_from.block;
        r_to.num_dims = r_from.num_dims;
    }
    rOut.regions = plugin_structs<mio_plugin_region>(r_in.num_regions, pAlloc);
    rOut.num_regions = r_in.num_regions;
    for (std::int64_t r = 0; r < r_in.num_regions; ++r)
        rOut.regions[r].struct_size = sizeof(mio_plugin_region);
    for (std::int64_t r = 0; r < r_in.num_regions; ++r) {
        const mio_plugin_region& r_from = r_in.regions[r];
        mio_plugin_region& r_to = rOut.regions[r];
        const std::int64_t stride = r_from.kind == MIO_PLUGIN_REGION_SIDE ? 2 : 1;
        r_to.name = plugin_copy(r_from.name, pAlloc);
        r_to.entries = plugin_copy(r_from.entries, count(r_from.num_entries, stride), pAlloc);
        r_to.kind = r_from.kind;
        r_to.dim = r_from.dim;
        r_to.tag = r_from.tag;
        r_to.num_entries = r_from.num_entries;
    }
}

void free_plugin_mesh(mio_plugin_mesh& rMesh, PluginFreeFn pFree) noexcept {
    const auto release = [pFree](const void* pPointer) { pFree(const_cast<void*>(pPointer)); };
    release(rMesh.points);
    // struct_size is the plugin's; without one there is no way to step.
    const auto each = [](auto* pFirst, std::int64_t Count, auto&& rFree) {
        using T = std::remove_pointer_t<decltype(pFirst)>;
        if (!pFirst || pFirst->struct_size < sizeof(T))
            return;
        for (std::int64_t i = 0; i < Count; ++i)
            rFree(*plugin_at(pFirst, i));
    };
    each(rMesh.blocks, rMesh.num_blocks, [&](const mio_plugin_cell_block& rBlock) {
        release(rBlock.type);
        release(rBlock.connectivity);
    });
    each(rMesh.arrays, rMesh.num_arrays, [&](const mio_plugin_array& rArray) {
        release(rArray.name);
        release(rArray.shape);
        release(rArray.data);
    });
    each(rMesh.regions, rMesh.num_regions, [&](const mio_plugin_region& rRegion) {
        release(rRegion.name);
        release(rRegion.entries);
    });
    release(rMesh.blocks);
    release(rMesh.arrays);
    release(rMesh.regions);
    rMesh = mio_plugin_mesh{};
}

// --- errors ---------------------------------------------------------------------------------

std::int32_t plugin_call(char* pError, std::size_t ErrorSize,
                         const std::function<void()>& rCall) noexcept {
    const auto fail = [&](std::int32_t Status, const char* pWhat) {
        return mio_plugin_set_error(pError, ErrorSize, Status, pWhat);
    };
    try {
        rCall();
        return MIO_PLUGIN_OK;
    } catch (const ReadError& error) {
        return fail(MIO_PLUGIN_ERR_READ, error.what());
    } catch (const WriteError& error) {
        return fail(MIO_PLUGIN_ERR_WRITE, error.what());
    } catch (const Unsupported& error) {
        return fail(MIO_PLUGIN_ERR_UNSUPPORTED, error.what());
    } catch (const std::invalid_argument& error) {
        return fail(MIO_PLUGIN_ERR_INVALID_ARG, error.what());
    } catch (const std::bad_alloc&) {
        return fail(MIO_PLUGIN_ERR_INTERNAL, "out of memory");
    } catch (const std::exception& error) {
        return fail(MIO_PLUGIN_ERR_INTERNAL, error.what());
    } catch (...) {
        return fail(MIO_PLUGIN_ERR_INTERNAL, "an unknown error");
    }
}

void throw_plugin_status(std::int32_t Status, const std::string& rMessage) {
    switch (Status) {
        case MIO_PLUGIN_OK:
            return;
        case MIO_PLUGIN_ERR_READ:
            throw ReadError(rMessage);
        case MIO_PLUGIN_ERR_WRITE:
            throw WriteError(rMessage);
        case MIO_PLUGIN_ERR_INVALID_ARG:
            throw std::invalid_argument(rMessage);
        case MIO_PLUGIN_ERR_UNSUPPORTED:
            throw Unsupported(rMessage);
        default:
            throw std::runtime_error(rMessage);
    }
}

}  // namespace meshioplusplus::detail
