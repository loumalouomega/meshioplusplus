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
#ifdef MESHIOPLUSPLUS_HAS_HDF5

// System includes
#include <ctime>
#include <cstdint>
#include <algorithm>
#include <cstring>
#include <limits>
#include <map>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

// Project includes
#include "../detail/library_lock.hpp"
#include "meshioplusplus/formats/h5m.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/hdf5_util.hpp"
#include "meshioplusplus/detail/node_order.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

// An element group of a MOAB file: MOAB names it after its entity type and node
// count (`WriteHDF5`'s "%s%d"), and tags it with the type's enum value.
struct H5mType {
    const char* mGroup;
    const char* mMeshio;
    int mEnum;
};
// Twin of `_TYPES` in h5m/_h5m.py.
constexpr H5mType kH5mTypes[] = {
    {"Edge2", "line", 1},         {"Edge3", "line3", 1},        {"Tri3", "triangle", 2},
    {"Tri6", "triangle6", 2},     {"Tri7", "triangle7", 2},     {"Quad4", "quad", 3},
    {"Quad8", "quad8", 3},        {"Quad9", "quad9", 3},        {"Tet4", "tetra", 5},
    {"Tet10", "tetra10", 5},      {"Pyramid5", "pyramid", 6},   {"Pyramid13", "pyramid13", 6},
    {"Prism6", "wedge", 7},       {"Prism15", "wedge15", 7},    {"Hex8", "hexahedron", 9},
    {"Hex20", "hexahedron20", 9}, {"Hex27", "hexahedron27", 9},
};

const H5mType* h5m_type_of_group(const std::string& rGroup) {
    for (const H5mType& t : kH5mTypes)
        if (rGroup == t.mGroup)
            return &t;
    return nullptr;
}

const H5mType* h5m_type_of_meshio(std::string_view Type) {
    for (const H5mType& t : kH5mTypes)
        if (Type == t.mMeshio)
            return &t;
    return nullptr;
}

/// `rConn` (any integer dtype) shifted by @p Shift and gathered through @p pOrder
/// (`nullptr`: unchanged), in the same dtype.
NDArray h5m_shift_conn(const NDArray& rConn, std::int64_t Shift, const std::vector<int>* pOrder,
                       bool Reading) {
    NDArray out(rConn.Dtype(), rConn.Shape());
    const std::size_t k = rConn.Ndim() >= 2 ? rConn.Shape()[1] : 1;
    const std::size_t n = k ? rConn.Size() / k : 0;
    const auto run = [&]<class T>() {
        const T* src = rConn.As<T>();
        T* dst = out.As<T>();
        for (std::size_t r = 0; r < n; ++r)
            for (std::size_t c = 0; c < k; ++c) {
                const std::size_t from = pOrder ? static_cast<std::size_t>((*pOrder)[c]) : c;
                dst[(r * k) + c] =
                    static_cast<T>(static_cast<std::int64_t>(src[(r * k) + from]) + Shift);
            }
    };
    if (rConn.Size() == 0)
        return out;
    switch (rConn.Dtype()) {
        case DType::Int32:
            run.template operator()<std::int32_t>();
            break;
        case DType::Int64:
            run.template operator()<std::int64_t>();
            break;
        case DType::UInt32:
            run.template operator()<std::uint32_t>();
            break;
        case DType::UInt64:
            run.template operator()<std::uint64_t>();
            break;
        default:
            if (Reading)
                throw ReadError("H5M: unexpected connectivity dtype");
            throw WriteError("H5M: unexpected connectivity dtype");
    }
    return out;
}

/// The registry entry `tstt/tags/<name>` of a dense tag: its committed datatype and
/// `class = 2` (mhdf_DENSE_TYPE). A tag written on nodes and elements has one entry.
void h5m_register_tag(hid_t TsttTags, const std::string& rName, const NDArray& rArr) {
    if (h5::exists(TsttTags, rName))
        return;
    h5::Hid g = h5::create_group(TsttTags, rName);
    h5::Hid t = [&]() -> h5::Hid {
        if (rArr.Ndim() >= 2) {
            hsize_t k = rArr.Shape()[1];
            return h5::Hid(H5Tarray_create2(h5::file_type(rArr.Dtype()), 1, &k), H5Tclose);
        }
        return h5::Hid(H5Tcopy(h5::file_type(rArr.Dtype())), H5Tclose);
    }();
    H5Tcommit2(g, "type", t, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    h5::write_attr_int(g, "class", 2);
}

/// A zero-filled array of @p Rows rows of @p Dt, each row shaped as @p Shape's
/// trailing dimensions.
NDArray h5m_zero_rows(DType Dt, std::vector<std::size_t> Shape, std::size_t Rows) {
    if (Shape.empty())
        Shape.push_back(Rows);
    else
        Shape[0] = Rows;
    NDArray out(Dt, Shape);
    if (out.Size() > 0)
        std::memset(out.Data(), 0, out.Nbytes());
    return out;
}

// The MOAB element-type enum (h5py's special_dtype(enum=...)).
h5::Hid make_elem_enum() {
    h5::Hid t(H5Tenum_create(H5T_NATIVE_INT), H5Tclose);
    const std::pair<const char*, int> members[] = {
        {"Edge", 1},    {"Tri", 2},   {"Quad", 3},  {"Polygon", 4}, {"Tet", 5},
        {"Pyramid", 6}, {"Prism", 7}, {"Knife", 8}, {"Hex", 9},     {"Polyhedron", 10}};
    for (const auto& mv : members) {
        int v = mv.second;
        H5Tenum_insert(t, mv.first, &v);
    }
    return t;
}

// Fixed-length byte-string dataset (h5py's data=[b"...", ...]).
void write_history(hid_t loc, int gzip_level) {
    std::time_t now = std::time(nullptr);
    // localtime_r/_s, not std::localtime: its shared static buffer races with
    // any other thread formatting a time (the Python bindings release the GIL).
    std::tm tm_local{};
#if defined(_WIN32)
    localtime_s(&tm_local, &now);
#else
    localtime_r(&now, &tm_local);
#endif
    char stamp[64];
    std::strftime(stamp, sizeof(stamp), "%Y-%m-%d %H:%M:%S", &tm_local);
    std::vector<std::string> items = {"meshioplusplus.h5m", "cpp-core", stamp};

    std::size_t maxlen = 1;
    for (const auto& s : items)
        maxlen = std::max(maxlen, s.size());
    h5::Hid st(H5Tcopy(H5T_C_S1), H5Tclose);
    H5Tset_size(st, maxlen);
    H5Tset_strpad(st, H5T_STR_NULLPAD);

    hsize_t dims[1] = {items.size()};
    h5::Hid space(H5Screate_simple(1, dims, nullptr), H5Sclose);
    h5::Hid dcpl(H5Pcreate(H5P_DATASET_CREATE), H5Pclose);
    if (gzip_level >= 0) {
        H5Pset_chunk(dcpl, 1, dims);
        H5Pset_deflate(dcpl, static_cast<unsigned>(gzip_level));
    }
    h5::Hid d(H5Dcreate2(loc, "history", st, space, H5P_DEFAULT, dcpl, H5P_DEFAULT), H5Dclose);
    std::vector<char> buf(items.size() * maxlen, '\0');
    for (std::size_t i = 0; i < items.size(); ++i)
        std::memcpy(buf.data() + i * maxlen, items[i].data(), items[i].size());
    H5Dwrite(d, st, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data());
}

// Write a point-data tag: 1-D directly, 2-D as (n,) of k-tuples (array dtype).
void write_tag_dataset(hid_t loc, const std::string& rName, const NDArray& rArr, int gzip_level) {
    if (rArr.Ndim() <= 1) {
        h5::write_dataset(loc, rName, rArr, gzip_level);
        return;
    }
    hsize_t n = rArr.Shape()[0];
    hsize_t k = rArr.Shape()[1];
    h5::Hid ft(H5Tarray_create2(h5::file_type(rArr.Dtype()), 1, &k), H5Tclose);
    h5::Hid mt(H5Tarray_create2(h5::native_type(rArr.Dtype()), 1, &k), H5Tclose);
    h5::Hid space(H5Screate_simple(1, &n, nullptr), H5Sclose);
    h5::Hid dcpl(H5Pcreate(H5P_DATASET_CREATE), H5Pclose);
    if (gzip_level >= 0 && n > 0) {
        H5Pset_chunk(dcpl, 1, &n);
        H5Pset_deflate(dcpl, static_cast<unsigned>(gzip_level));
    }
    h5::Hid d(H5Dcreate2(loc, rName.c_str(), ft, space, H5P_DEFAULT, dcpl, H5P_DEFAULT), H5Dclose);
    if (n > 0)
        H5Dwrite(d, mt, H5S_ALL, H5S_ALL, H5P_DEFAULT, rArr.Data());
}

}  // namespace

Mesh read_h5m(const std::string& rPath) {
    detail::LibraryLock lock;
    h5::SilenceErrors silence;
    h5::Hid f = h5::open_file_read(rPath);
    h5::Hid tstt = h5::open_group(f, "tstt");

    Mesh mesh;
    h5::Hid nodes = h5::open_group(tstt, "nodes");
    mesh.AssignPoints(h5::read_dataset(nodes, "coordinates"));

    if (h5::exists(nodes, "tags")) {
        h5::Hid tags = h5::open_group(nodes, "tags");
        for (const std::string& name : h5::group_links(tags))
            mesh.AddPointData(name, h5::read_dataset(tags, name));
    }

    if (h5::exists(tstt, "elements")) {
        h5::Hid elements = h5::open_group(tstt, "elements");
        // Dense element tags, per block in block order: a tag one block lacks is
        // zero there (MOAB's default value is not read).
        std::vector<std::map<std::string, NDArray>> block_tags;
        std::vector<std::size_t> block_rows;
        std::map<std::string, std::pair<DType, std::vector<std::size_t>>> first_of;
        // Blocks in MOAB's handle order (each connectivity's start_id), which is the
        // order a writer gave them; a group without one comes last, by name.
        std::vector<std::pair<std::int64_t, std::string>> groups;
        for (const std::string& group : h5::group_links(elements)) {
            std::int64_t start = std::numeric_limits<std::int64_t>::max();
            h5::Hid g = h5::open_group(elements, group);
            if (h5::exists(g, "connectivity")) {
                h5::Hid d(H5Dopen2(g, "connectivity", H5P_DEFAULT), H5Dclose);
                if (h5::has_attr(d, "start_id"))
                    start = h5::read_attr_int(d, "start_id");
            }
            groups.emplace_back(start, group);
        }
        std::stable_sort(groups.begin(), groups.end(),
                         [](const auto& rA, const auto& rB) { return rA.first < rB.first; });
        for (const auto& [start, group] : groups) {
            const H5mType* type = h5m_type_of_group(group);
            if (!type)
                throw ReadError("H5M: unknown element type " + group);
            h5::Hid g = h5::open_group(elements, group);
            const NDArray raw = h5::read_dataset(g, "connectivity");
            const detail::NodeOrder* order = detail::node_order("h5m", type->mMeshio);
            if (raw.Ndim() != 2 || raw.Shape()[1] != static_cast<std::size_t>(cell_type_num_nodes(
                                                         cell_type_from_name(type->mMeshio))))
                throw ReadError("H5M: " + group + "/connectivity has the wrong shape");
            // h5m indices are 1-based.
            mesh.AddCellBlock(type->mMeshio,
                              h5m_shift_conn(raw, -1, order ? &order->mToMeshio : nullptr, true));
            block_rows.push_back(raw.Shape()[0]);
            block_tags.emplace_back();
            if (h5::exists(g, "tags")) {
                h5::Hid tags = h5::open_group(g, "tags");
                for (const std::string& name : h5::group_links(tags)) {
                    NDArray arr = h5::read_dataset(tags, name);
                    if (arr.Ndim() == 0 || arr.Shape()[0] != raw.Shape()[0])
                        throw ReadError("H5M: element tag " + name + " of " + group +
                                        " does not have a value per element");
                    block_tags.back().emplace(name, std::move(arr));
                }
            }
        }
        for (const auto& tags : block_tags)
            for (const auto& [name, arr] : tags)
                first_of.emplace(name, std::make_pair(arr.Dtype(), arr.Shape()));
        for (const auto& [name, like] : first_of) {
            std::vector<NDArray> per_block;
            for (std::size_t b = 0; b < block_tags.size(); ++b) {
                auto it = block_tags[b].find(name);
                if (it == block_tags[b].end()) {
                    per_block.push_back(h5m_zero_rows(like.first, like.second, block_rows[b]));
                } else {
                    if (it->second.Dtype() != like.first)
                        throw ReadError("H5M: element tag " + name +
                                        " has different types in different element groups");
                    per_block.push_back(std::move(it->second));
                }
            }
            mesh.AddCellData(name, std::move(per_block));
        }
    }
    // Sets (tstt/sets) are not read.

    return mesh;
}

void write_h5m(const std::string& rPath, const Mesh& rMesh, bool add_global_ids, int gzip_level) {
    detail::LibraryLock lock;
    h5::SilenceErrors silence;
    h5::Hid f = h5::create_file(rPath);
    h5::Hid tstt = h5::create_group(f, "tstt");

    std::int64_t global_id = 1;  // h5m base index

    // nodes
    h5::Hid nodes = h5::create_group(tstt, "nodes");
    h5::write_dataset(nodes, "coordinates", rMesh.Points(), gzip_level);
    {
        h5::Hid d(H5Dopen2(nodes, "coordinates", H5P_DEFAULT), H5Dclose);
        h5::write_attr_int(d, "start_id", global_id);
    }
    global_id += static_cast<std::int64_t>(rMesh.NumPoints());

    h5::Hid tstt_tags = h5::create_group(tstt, "tags");

    // point data (+ auto GLOBAL_ID)
    std::vector<std::pair<std::string, const NDArray*>> pd;
    for (const auto& name : rMesh.PointDataNames())
        pd.emplace_back(name, &rMesh.PointData(name));
    NDArray gids;
    if (add_global_ids && !rMesh.HasPointData("GLOBAL_ID")) {
        gids = NDArray(DType::Int64, {rMesh.NumPoints()});
        for (std::size_t i = 0; i < rMesh.NumPoints(); ++i)
            gids.As<std::int64_t>()[i] = static_cast<std::int64_t>(i) + 1;
        pd.emplace_back("GLOBAL_ID", &gids);
    }

    if (!pd.empty()) {
        h5::Hid tags = h5::create_group(nodes, "tags");
        for (const auto& kv : pd) {
            write_tag_dataset(tags, kv.first, *kv.second, gzip_level);
            h5m_register_tag(tstt_tags, kv.first, *kv.second);
        }
    }

    // elements
    h5::Hid elements = h5::create_group(tstt, "elements");
    h5::Hid elem_dt = make_elem_enum();
    H5Tcommit2(tstt, "elemtypes", elem_dt, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

    write_history(tstt, gzip_level);

    const std::vector<std::string> cell_names = rMesh.CellDataNames();
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cb = rMesh.Cells(b);
        const H5mType* type = h5m_type_of_meshio(cb.Type());
        if (!type) {
            log::warn("Unsupported H5M element type '{}'. Skipping.", std::string(cb.Type()));
            continue;
        }
        if (h5::exists(elements, type->mGroup))
            throw WriteError(std::string("H5M: two cell blocks of type ") + type->mMeshio +
                             "; merge them first, a file has one element group per type");
        h5::Hid g = h5::create_group(elements, type->mGroup);
        {
            h5::Hid space(H5Screate(H5S_SCALAR), H5Sclose);
            h5::Hid a(H5Acreate2(g, "element_type", elem_dt, space, H5P_DEFAULT, H5P_DEFAULT),
                      H5Aclose);
            int v = type->mEnum;
            H5Awrite(a, elem_dt, &v);
        }
        // 1-based connectivity in MOAB's node order, preserving the integer dtype.
        const detail::NodeOrder* order = detail::node_order("h5m", type->mMeshio);
        h5::write_dataset(
            g, "connectivity",
            h5m_shift_conn(cb.Conn(), 1, order ? &order->mFromMeshio : nullptr, false), gzip_level);
        {
            h5::Hid d(H5Dopen2(g, "connectivity", H5P_DEFAULT), H5Dclose);
            h5::write_attr_int(d, "start_id", global_id);
        }
        global_id += static_cast<std::int64_t>(cb.NumCells());
        // Cell data as dense element tags of this group.
        bool any = false;
        for (const std::string& name : cell_names)
            any = any || b < rMesh.CellDataNumBlocks(name);
        if (!any)
            continue;
        h5::Hid tags = h5::create_group(g, "tags");
        for (const std::string& name : cell_names) {
            if (b >= rMesh.CellDataNumBlocks(name))
                continue;
            const NDArray& arr = rMesh.CellData(name, b);
            write_tag_dataset(tags, name, arr, gzip_level);
            h5m_register_tag(tstt_tags, name, arr);
        }
    }

    // empty set group -- MOAB wants this
    h5::Hid sets = h5::create_group(tstt, "sets");
    h5::create_group(sets, "tags");

    h5::write_attr_int(tstt, "max_id", global_id, H5T_STD_U64LE);
}

}  // namespace meshioplusplus

#endif  // MESHIOPLUSPLUS_HAS_HDF5
