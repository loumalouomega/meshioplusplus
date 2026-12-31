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
#include <charconv>
#include <cstring>
#include <cctype>
#include <optional>
#include <span>
#include <set>
#include <functional>
#include <array>
#include <limits>
#include <map>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

// Project includes
#include "../detail/library_lock.hpp"
#include "../detail/region_tree.hpp"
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

/// Field data of a DAGMC model: a row `(surface id, forward volume id, reverse
/// volume id)` per surface (`GEOM_SENSE_2`; -1 for no volume), and a row `(group
/// id, dimension, id)` per geometry set a group names.
constexpr const char* kH5mSenseKey = "dagmc:surface_sense";
constexpr const char* kH5mMembersKey = "dagmc:group_members";
/// The whole name of a set whose name does not fit MOAB's 32-byte `NAME`.
constexpr const char* kH5mFullName = "MESHIO_NAME";

/// The registry entry `tstt/tags/<name>` of a dense tag: its committed datatype and
/// `class = 2` (mhdf_DENSE_TYPE). A tag written on nodes and elements has one entry.
void h5m_register_tag(hid_t TsttTags, const std::string& rName, const NDArray& rArr) {
    if (h5::exists(TsttTags, rName))
        return;
    h5::Hid g = h5::create_group(TsttTags, rName);
    h5::Hid t = [&]() -> h5::Hid {
        if (rArr.Ndim() >= 2) {
            hsize_t k = rArr.Shape()[1];
            return {H5Tarray_create2(h5::file_type(rArr.Dtype()), 1, &k), H5Tclose};
        }
        return {H5Tcopy(h5::file_type(rArr.Dtype())), H5Tclose};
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

// --- sets as regions ------------------------------------------------------------

/// One element group's handles: the first, how many, and the global cell index
/// of its first cell in the mesh read.
struct H5mBlockRange {
    std::int64_t mFirst;
    std::int64_t mCount;
    std::int64_t mOffset;
};

std::vector<std::int64_t> h5m_ints(hid_t Loc, const std::string& rName) {
    std::vector<std::int64_t> out;
    if (!h5::exists(Loc, rName))
        return out;
    const NDArray a = h5::read_dataset(Loc, rName);
    const detail::Int64View v(a);
    out.resize(a.Size());
    for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = v[i];
    return out;
}

/// The values of a tag dataset, one text per row: a string for an opaque or
/// fixed-string type (cut at its first NUL), else the row's first number, printed
/// and, with @p pInts, kept. Empty when there is not a row per handle.
std::vector<std::string> h5m_tag_values(hid_t Loc, const std::string& rName, std::size_t Rows,
                                        std::vector<std::int64_t>* pInts) {
    std::vector<std::string> out;
    h5::Hid d(H5Dopen2(Loc, rName.c_str(), H5P_DEFAULT), H5Dclose);
    h5::Hid type(H5Dget_type(d), H5Tclose);
    const H5T_class_t cls = H5Tget_class(type);
    if (cls == H5T_OPAQUE || cls == H5T_STRING) {
        const std::size_t width = H5Tget_size(type);
        h5::Hid space(H5Dget_space(d), H5Sclose);
        const auto n = static_cast<std::size_t>(H5Sget_simple_extent_npoints(space));
        if (width == 0 || n != Rows || H5Tis_variable_str(type) > 0)
            return out;
        std::vector<char> buf(n * width);
        if (H5Dread(d, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data()) < 0)
            throw ReadError("H5M: cannot read the values of tag " + rName);
        for (std::size_t i = 0; i < n; ++i) {
            const char* at = buf.data() + (i * width);
            out.emplace_back(at, strnlen(at, width));
        }
        return out;
    }
    const std::vector<std::int64_t> values = h5m_ints(Loc, rName);
    if (values.size() < Rows || Rows == 0)
        return out;
    const std::size_t per = values.size() / Rows;
    for (std::size_t i = 0; i < Rows; ++i) {
        out.push_back(std::to_string(values[i * per]));
        if (pInts)
            pInts->push_back(values[i * per]);
    }
    return out;
}

/// A tag of the sets as handle -> value: the sparse rows (`tstt/tags/<name>/id_list`
/// and `values`), and the dense column (`tstt/sets/tags/<name>`, a row per set, as
/// Cubit's exporter writes them), whose blanks and -1 are sets without the tag.
/// Twin of `_set_tag`.
std::map<std::int64_t, std::string> h5m_set_tag(hid_t Tstt, const std::string& rName,
                                                std::int64_t SetStart, std::size_t NumSets,
                                                std::map<std::int64_t, std::int64_t>* pInts) {
    std::map<std::int64_t, std::string> out;
    const auto keep = [&](std::int64_t Handle, std::size_t I, std::vector<std::string>& rText,
                          const std::vector<std::int64_t>& rInts) {
        out[Handle] = std::move(rText[I]);
        if (pInts && I < rInts.size())
            (*pInts)[Handle] = rInts[I];
    };
    if (h5::exists(Tstt, "sets/tags/" + rName)) {
        h5::Hid g = h5::open_group(Tstt, "sets/tags");
        std::vector<std::int64_t> ints;
        std::vector<std::string> text = h5m_tag_values(g, rName, NumSets, &ints);
        for (std::size_t i = 0; i < text.size(); ++i)
            if (!text[i].empty() && text[i] != "-1")
                keep(SetStart + static_cast<std::int64_t>(i), i, text, ints);
    }
    if (h5::exists(Tstt, "tags/" + rName + "/id_list") &&
        h5::exists(Tstt, "tags/" + rName + "/values")) {
        h5::Hid g = h5::open_group(Tstt, "tags/" + rName);
        const std::vector<std::int64_t> ids = h5m_ints(g, "id_list");
        std::vector<std::int64_t> ints;
        std::vector<std::string> text = h5m_tag_values(g, "values", ids.size(), &ints);
        for (std::size_t i = 0; i < text.size(); ++i)
            keep(ids[i], i, text, ints);
    }
    return out;
}

/// The `tstt/sets` of a MOAB file as regions: a DAGMC geometry set by its
/// `CATEGORY` (`dagmc:<category>:<GLOBAL_ID>`; a volume holds its child surfaces'
/// cells), a group by its `NAME` (the cells of its member sets), and a set
/// tagged `MATERIAL_SET`, `NEUMANN_SET` or `DIRICHLET_SET` as
/// `<tag lowercase>:<value>`. A surface's `GEOM_SENSE_2` and a group's members
/// have no place in a region: they become the field data `kH5mSenseKey` and
/// `kH5mMembersKey`. Twin of `_set_regions` in `h5m/_h5m.py`.
std::vector<Region> h5m_set_regions(hid_t Tstt, std::int64_t NodeStart, std::int64_t NumPoints,
                                    const std::vector<H5mBlockRange>& rBlocks, Mesh& rMesh) {
    std::vector<Region> regions;
    if (!h5::exists(Tstt, "sets") || !h5::exists(Tstt, "sets/list"))
        return regions;
    h5::Hid sets = h5::open_group(Tstt, "sets");
    const std::vector<std::int64_t> table = h5m_ints(sets, "list");
    const std::size_t nsets = table.size() / 4;
    if (nsets == 0)
        return regions;
    std::int64_t set_start = 0;
    {
        h5::Hid list(H5Dopen2(sets, "list", H5P_DEFAULT), H5Dclose);
        if (h5::has_attr(list, "start_id"))
            set_start = h5::read_attr_int(list, "start_id");
    }
    const std::vector<std::int64_t> contents = h5m_ints(sets, "contents");
    const std::vector<std::int64_t> children = h5m_ints(sets, "children");
    const auto span = [&](std::size_t Column, std::size_t K) {
        const std::int64_t lo = K ? table[((K - 1) * 4) + Column] + 1 : 0;
        return std::make_pair(lo, table[(K * 4) + Column] + 1);
    };
    struct Direct {
        std::vector<std::int64_t> mPoints, mCells, mSets;
    };
    std::vector<Direct> direct(nsets);
    for (std::size_t k = 0; k < nsets; ++k) {
        const auto [lo, hi] = span(0, k);
        if (lo > hi || hi > static_cast<std::int64_t>(contents.size()) || lo < 0)
            throw ReadError("H5M: set " + std::to_string(set_start + static_cast<std::int64_t>(k)) +
                            " names contents outside the file");
        std::vector<std::int64_t> hs;
        if (table[(k * 4) + 3] & 0x8) {  // mhdf_SET_RANGE_BIT: (start, count) pairs
            for (std::int64_t i = lo; i + 1 < hi; i += 2) {
                const std::int64_t first = contents[static_cast<std::size_t>(i)];
                const std::int64_t count = contents[static_cast<std::size_t>(i + 1)];
                if (count < 0 || count > (std::int64_t{1} << 40))
                    throw ReadError("H5M: a set's range is implausible");
                for (std::int64_t h = first; h < first + count; ++h)
                    hs.push_back(h);
            }
        } else {
            hs.assign(contents.begin() + lo, contents.begin() + hi);
        }
        Direct& d = direct[k];
        for (const std::int64_t h : hs) {
            if (h >= NodeStart && h < NodeStart + NumPoints) {
                d.mPoints.push_back(h - NodeStart);
            } else if (h >= set_start && h < set_start + static_cast<std::int64_t>(nsets)) {
                d.mSets.push_back(h - set_start);
            } else {
                for (const H5mBlockRange& b : rBlocks)
                    if (h >= b.mFirst && h < b.mFirst + b.mCount)
                        d.mCells.push_back(h - b.mFirst + b.mOffset);
            }
        }
    }
    std::map<std::int64_t, std::string> category, name;
    std::array<std::map<std::int64_t, std::int64_t>, 3> cubit;
    static constexpr const char* cubit_names[3][2] = {{"MATERIAL_SET", "material_set"},
                                                      {"NEUMANN_SET", "neumann_set"},
                                                      {"DIRICHLET_SET", "dirichlet_set"}};
    std::vector<std::int64_t> gid(nsets, -1);
    if (h5::exists(Tstt, "tags")) {
        const auto tag = [&](const char* pName, std::map<std::int64_t, std::int64_t>* pInts) {
            return h5m_set_tag(Tstt, pName, set_start, nsets, pInts);
        };
        category = tag("CATEGORY", nullptr);
        name = tag("NAME", nullptr);
        for (auto& [handle, full] : tag(kH5mFullName, nullptr))
            name[handle] = std::move(full);
        // A mesher that writes no CATEGORY still gives the dimension; 4 is a group.
        static constexpr const char* of_dimension[5] = {"Vertex", "Curve", "Surface", "Volume",
                                                        "Group"};
        std::map<std::int64_t, std::int64_t> dimension, ids;
        tag("GEOM_DIMENSION", &dimension);
        for (const auto& [handle, dim] : dimension)
            if (dim >= 0 && dim < 5)
                category.emplace(handle, of_dimension[dim]);
        for (std::size_t c = 0; c < 3; ++c)
            tag(cubit_names[c][0], &cubit[c]);
        tag("GLOBAL_ID", &ids);
        for (const auto& [handle, id] : ids)
            if (handle >= set_start && handle < set_start + static_cast<std::int64_t>(nsets))
                gid[static_cast<std::size_t>(handle - set_start)] = id;
    }
    const auto category_of = [&](std::size_t K) -> std::string {
        const auto it = category.find(set_start + static_cast<std::int64_t>(K));
        return it == category.end() ? std::string() : it->second;
    };
    std::function<void(std::size_t, std::set<std::size_t>&, std::set<std::int64_t>&)> cells_of =
        [&](std::size_t K, std::set<std::size_t>& rSeen, std::set<std::int64_t>& rOut) {
            if (!rSeen.insert(K).second)
                return;
            rOut.insert(direct[K].mCells.begin(), direct[K].mCells.end());
            std::vector<std::int64_t> subs = direct[K].mSets;
            if (category_of(K) == "Volume") {
                const auto [lo, hi] = span(1, K);
                for (std::int64_t i = std::max<std::int64_t>(lo, 0);
                     i < hi && i < static_cast<std::int64_t>(children.size()); ++i) {
                    const std::int64_t c = children[static_cast<std::size_t>(i)] - set_start;
                    if (c >= 0 && c < static_cast<std::int64_t>(nsets))
                        subs.push_back(c);
                }
            }
            for (const std::int64_t c : subs)
                cells_of(static_cast<std::size_t>(c), rSeen, rOut);
        };
    const auto make = [](const std::string& rName, RegionKind Kind, int Dim, std::int64_t Tag,
                         const std::set<std::int64_t>& rEntries) {
        NDArray a(DType::Int64, {rEntries.size()});
        std::copy(rEntries.begin(), rEntries.end(), a.As<std::int64_t>());
        return Region(rName, Kind, Dim, Tag, std::move(a));
    };
    const auto points_of = [&](std::size_t K) {
        std::set<std::int64_t> out(direct[K].mPoints.begin(), direct[K].mPoints.end());
        for (const std::int64_t c : direct[K].mSets)
            out.insert(direct[static_cast<std::size_t>(c)].mPoints.begin(),
                       direct[static_cast<std::size_t>(c)].mPoints.end());
        return out;
    };
    static const std::map<std::string, int> geom_dim = {
        {"Vertex", 0}, {"Curve", 1}, {"Surface", 2}, {"Volume", 3}};
    std::vector<std::array<std::int64_t, 3>> members;
    for (std::size_t k = 0; k < nsets; ++k) {
        const std::int64_t handle = set_start + static_cast<std::int64_t>(k);
        const std::string cat = category_of(k);
        const auto geom = geom_dim.find(cat);
        std::string lower = cat;
        for (char& ch : lower)
            ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
        if (geom != geom_dim.end()) {
            const std::string label = "dagmc:" + lower + ":" + std::to_string(gid[k]);
            if (geom->second == 0) {
                regions.push_back(make(label, RegionKind::Point, 0, gid[k], points_of(k)));
            } else {
                std::set<std::size_t> seen;
                std::set<std::int64_t> cells;
                cells_of(k, seen, cells);
                regions.push_back(make(label, RegionKind::Cell, geom->second, gid[k], cells));
            }
        } else if (cat == "Group" || (cat.empty() && name.count(handle))) {
            const auto it = name.find(handle);
            const std::string label =
                it != name.end() ? it->second : "group:" + std::to_string(gid[k]);
            std::set<std::size_t> seen;
            std::set<std::int64_t> cells;
            cells_of(k, seen, cells);
            // A plain named set of vertices alone is a point set.
            if (cat.empty() && cells.empty() && !direct[k].mPoints.empty())
                regions.push_back(make(label, RegionKind::Point, -1, gid[k], points_of(k)));
            else
                regions.push_back(make(label, RegionKind::Cell, -1, gid[k], cells));
            for (const std::int64_t c : direct[k].mSets) {
                const auto member = geom_dim.find(category_of(static_cast<std::size_t>(c)));
                if (cat == "Group" && member != geom_dim.end())
                    members.push_back({gid[k], member->second, gid[static_cast<std::size_t>(c)]});
            }
        }
        for (std::size_t c = 0; c < 3; ++c) {
            const auto it = cubit[c].find(handle);
            if (it == cubit[c].end())
                continue;
            const std::string label =
                std::string(cubit_names[c][1]) + ":" + std::to_string(it->second);
            if (c == 2) {
                regions.push_back(make(label, RegionKind::Point, -1, it->second, points_of(k)));
            } else {
                std::set<std::size_t> seen;
                std::set<std::int64_t> cells;
                cells_of(k, seen, cells);
                regions.push_back(make(label, RegionKind::Cell, -1, it->second, cells));
            }
        }
    }
    std::vector<std::array<std::int64_t, 3>> senses;
    if (h5::exists(Tstt, "tags/GEOM_SENSE_2/id_list") &&
        h5::exists(Tstt, "tags/GEOM_SENSE_2/values")) {
        h5::Hid tag = h5::open_group(Tstt, "tags/GEOM_SENSE_2");
        const std::vector<std::int64_t> ids = h5m_ints(tag, "id_list");
        const std::vector<std::int64_t> volumes = h5m_ints(tag, "values");
        const auto id_of = [&](std::int64_t Handle) -> std::int64_t {
            const std::int64_t k = Handle - set_start;
            return k >= 0 && k < static_cast<std::int64_t>(nsets) ? gid[static_cast<std::size_t>(k)]
                                                                  : -1;
        };
        for (std::size_t i = 0; i < ids.size() && (2 * i) + 1 < volumes.size(); ++i)
            senses.push_back({id_of(ids[i]), id_of(volumes[2 * i]), id_of(volumes[(2 * i) + 1])});
    }
    const auto keep = [&](const char* pKey, std::vector<std::array<std::int64_t, 3>>& rRows) {
        if (rRows.empty())
            return;
        std::sort(rRows.begin(), rRows.end());
        NDArray a(DType::Int64, {rRows.size(), 3});
        std::memcpy(a.Data(), rRows.data(), a.Nbytes());
        rMesh.AddFieldData(pKey, std::move(a));
    };
    keep(kH5mSenseKey, senses);
    keep(kH5mMembersKey, members);
    return regions;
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

// The writer's name, version and time, as variable-length strings: MOAB's own
// readers that ask for the history (DAGMC does) cannot read fixed-length ones.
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
    const std::array<const char*, 3> items = {"meshioplusplus.h5m", "cpp-core", stamp};

    h5::Hid st(H5Tcopy(H5T_C_S1), H5Tclose);
    H5Tset_size(st, H5T_VARIABLE);
    const hsize_t count = items.size();
    h5::Hid space(H5Screate_simple(1, &count, nullptr), H5Sclose);
    h5::Hid dcpl(H5Pcreate(H5P_DATASET_CREATE), H5Pclose);
    if (gzip_level >= 0) {
        H5Pset_chunk(dcpl, 1, &count);
        H5Pset_deflate(dcpl, static_cast<unsigned>(gzip_level));
    }
    h5::Hid d(H5Dcreate2(loc, "history", st, space, H5P_DEFAULT, dcpl, H5P_DEFAULT), H5Dclose);
    H5Dwrite(d, st, H5S_ALL, H5S_ALL, H5P_DEFAULT, items.data());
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

// --- regions as sets ------------------------------------------------------------

/// A mesh set to write: its contents (handles), its links and its tags.
struct H5mSet {
    std::vector<std::int64_t> mContents;
    std::vector<std::int64_t> mChildren;
    std::vector<std::int64_t> mParents;
    std::string mCategory;
    std::string mName;
    int mDim = -1;
    std::int64_t mId = -1;
    int mCubit = -1;                   ///< 0 MATERIAL_SET, 1 NEUMANN_SET, 2 DIRICHLET_SET
    const Region* mpRegion = nullptr;  ///< Borrowed from the mesh.
};

/// The integer after @p Prefix when it is all that follows it, as in
/// `dagmc:surface:12`.
std::optional<std::int64_t> h5m_suffix_id(std::string_view Name, std::string_view Prefix) {
    if (Name.substr(0, Prefix.size()) != Prefix)
        return std::nullopt;
    Name.remove_prefix(Prefix.size());
    std::int64_t value = 0;
    const auto [end, ec] = std::from_chars(Name.data(), Name.data() + Name.size(), value);
    if (Name.empty() || ec != std::errc() || end != Name.data() + Name.size())
        return std::nullopt;
    return value;
}

/// An `(N, 3)` integer field, or no rows; another shape is warned about.
std::vector<std::array<std::int64_t, 3>> h5m_rows3(const Mesh& rMesh, const char* pKey) {
    std::vector<std::array<std::int64_t, 3>> rows;
    if (!rMesh.HasFieldData(pKey))
        return rows;
    const NDArray& a = rMesh.FieldData(pKey);
    if (a.Ndim() != 2 || a.Shape()[1] != 3) {
        log::warn("H5M: the field data '{}' is not an (N, 3) array; ignored", std::string(pKey));
        return rows;
    }
    const detail::Int64View v(a);
    for (std::size_t i = 0; i < a.Shape()[0]; ++i)
        rows.push_back({v[3 * i], v[(3 * i) + 1], v[(3 * i) + 2]});
    return rows;
}

/// Edges of an element: sorted pairs of node indices.
using H5mEdge = std::pair<std::int64_t, std::int64_t>;

/// The edges of the cells @p Entries (global indices) whose type has dimension
/// @p Dim: a line is its own edge, a triangle or quadrilateral has those between
/// its corners.
std::vector<H5mEdge> h5m_edges(const Mesh& rMesh, std::span<const std::int64_t> Entries, int Dim,
                               const std::vector<std::int64_t>& rBlockStart) {
    std::vector<H5mEdge> out;
    std::int64_t first = 0;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto block = rMesh.Cells(b);
        const auto count = static_cast<std::int64_t>(block.NumCells());
        const auto lo = std::lower_bound(Entries.begin(), Entries.end(), first);
        const auto hi = std::lower_bound(lo, Entries.end(), first + count);
        const CellType type = cell_type_from_name(std::string(block.Type()));
        if (lo != hi && rBlockStart[b] != 0 && cell_type_dimension(type) == Dim) {
            const detail::Int64View conn(block.Conn());
            const std::size_t width = block.NodesPerCell();
            std::size_t corners = 2;
            if (Dim == 2)
                corners = block.Type().substr(0, 8) == "triangle" ? 3 : 4;
            for (auto it = lo; it != hi; ++it) {
                const std::size_t row = static_cast<std::size_t>(*it - first) * width;
                for (std::size_t i = 0; i < (Dim == 1 ? 1 : corners); ++i) {
                    const std::int64_t p = conn[row + i], q = conn[row + ((i + 1) % corners)];
                    out.emplace_back(std::min(p, q), std::max(p, q));
                }
            }
        }
        first += count;
    }
    return out;
}

/// The regions of @p rMesh as MOAB mesh sets, handles counted from @p SetStart.
/// `dagmc:<category>:<id>` regions are geometry sets, their parent and child
/// links worked out from what bounds what; a group's members are the rows of
/// `kH5mMembersKey`, or the volumes (else surfaces) that make up its cells; the
/// other regions are plain named sets. Twin of `_region_sets` in `h5m/_h5m.py`.
std::vector<H5mSet> h5m_region_sets(const Mesh& rMesh, std::int64_t NodeStart,
                                    std::int64_t SetStart,
                                    const std::vector<std::int64_t>& rBlockStart) {
    static constexpr const char* categories[4] = {"Vertex", "Curve", "Surface", "Volume"};
    static constexpr const char* geometry[4] = {
        "dagmc:vertex:", "dagmc:curve:", "dagmc:surface:", "dagmc:volume:"};
    static constexpr const char* cubit[3] = {"material_set:", "neumann_set:", "dirichlet_set:"};
    // Global cell -> handle, 0 for a cell of a block the format cannot hold.
    std::vector<std::int64_t> cell_handle;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b)
        for (std::size_t c = 0; c < rMesh.Cells(b).NumCells(); ++c)
            cell_handle.push_back(rBlockStart[b] ? rBlockStart[b] + static_cast<std::int64_t>(c)
                                                 : 0);
    std::vector<H5mSet> sets;
    std::array<std::vector<std::size_t>, 4> of_dim;
    std::array<std::map<std::int64_t, std::size_t>, 4> by_id;
    std::map<std::string, std::size_t> named;
    for (std::size_t r = 0; r < rMesh.NumRegions(); ++r) {
        const Region& region = rMesh.Region(r);
        if (region.mKind == RegionKind::Side) {
            log::warn("H5M: side region '{}' dropped: a MOAB set holds whole elements",
                      region.mName);
            continue;
        }
        const bool is_point = region.mKind == RegionKind::Point;
        H5mSet set;
        set.mId = region.mTag;
        set.mpRegion = &region;
        for (int d = 0; d < 4 && set.mDim < 0; ++d)
            if (is_point == (d == 0))
                if (const auto id = h5m_suffix_id(region.mName, geometry[d])) {
                    set.mCategory = categories[d];
                    set.mDim = d;
                    set.mId = *id;
                }
        for (int c = 0; c < 3 && set.mDim < 0; ++c)
            if (is_point == (c == 2))
                if (const auto id = h5m_suffix_id(region.mName, cubit[c])) {
                    set.mCubit = c;
                    set.mId = *id;
                }
        if (set.mDim < 0 && set.mCubit < 0)
            set.mName = region.mName;
        sets.push_back(std::move(set));
    }
    // Geometry first, by dimension, then the rest, both by id: DAGMC numbers the
    // surfaces and volumes, and looks through the groups, in this order.
    std::stable_sort(sets.begin(), sets.end(), [](const H5mSet& rA, const H5mSet& rB) {
        const auto key = [](const H5mSet& rSet) {
            return std::tuple(rSet.mDim < 0, rSet.mDim, rSet.mId);
        };
        return key(rA) < key(rB);
    });
    for (std::size_t k = 0; k < sets.size(); ++k) {
        const H5mSet& set = sets[k];
        if (set.mDim >= 0) {
            of_dim[static_cast<std::size_t>(set.mDim)].push_back(k);
            by_id[static_cast<std::size_t>(set.mDim)].emplace(set.mId, k);
        } else if (!set.mName.empty()) {
            named.emplace(set.mName, k);
        }
    }
    const auto handle_of = [&](std::size_t K) { return SetStart + static_cast<std::int64_t>(K); };
    const auto link = [&](std::size_t Parent, std::size_t Child) {
        std::vector<std::int64_t>& kids = sets[Parent].mChildren;
        if (std::find(kids.begin(), kids.end(), handle_of(Child)) != kids.end())
            return;
        kids.push_back(handle_of(Child));
        sets[Child].mParents.push_back(handle_of(Parent));
    };
    const auto entries_of = [&](std::size_t K) {
        const Region& r = *sets[K].mpRegion;
        return std::span<const std::int64_t>(r.Entries(), r.NumEntries());
    };
    // `rOwners[item]` lists the candidate sets holding an item; those whose every
    // item is among @p rItems.
    const auto within = [&](const auto& rItems, const auto& rOwners,
                            const std::vector<std::size_t>& rSize) {
        std::map<std::size_t, std::size_t> hits;
        for (const auto& item : rItems) {
            const auto it = rOwners.find(item);
            if (it != rOwners.end())
                for (const std::size_t k : it->second)
                    ++hits[k];
        }
        std::vector<std::size_t> out;
        for (const auto& [k, n] : hits)
            if (n == rSize[k])
                out.push_back(k);
        return out;
    };
    std::vector<std::size_t> size(sets.size(), 0);
    std::array<std::unordered_map<std::int64_t, std::vector<std::size_t>>, 4> holders;
    for (std::size_t d = 0; d < 4; ++d)
        for (const std::size_t k : of_dim[d]) {
            size[k] = sets[k].mpRegion->NumEntries();
            for (const std::int64_t e : entries_of(k))
                holders[d][e].push_back(k);
        }
    // A volume's surfaces: those the sense names, and those made of its cells.
    const std::vector<std::array<std::int64_t, 3>> senses = h5m_rows3(rMesh, kH5mSenseKey);
    for (const auto& [surface, forward, reverse] : senses)
        for (const std::int64_t volume : {forward, reverse}) {
            const auto s = by_id[2].find(surface);
            const auto v = by_id[3].find(volume);
            if (s != by_id[2].end() && v != by_id[3].end())
                link(v->second, s->second);
        }
    for (const std::size_t v : of_dim[3])
        for (const std::size_t s : within(entries_of(v), holders[2], size))
            link(v, s);
    // A surface's curves: those whose every segment is an edge of its cells; a
    // curve's vertices: those on it.
    std::map<H5mEdge, std::vector<std::size_t>> curves_at;
    std::vector<std::size_t> segments(sets.size(), 0);
    for (const std::size_t c : of_dim[1]) {
        const std::vector<H5mEdge> along = h5m_edges(rMesh, entries_of(c), 1, rBlockStart);
        segments[c] = along.size();
        std::set<std::int64_t> nodes;
        for (const H5mEdge& edge : along) {
            curves_at[edge].push_back(c);
            nodes.insert(edge.first);
            nodes.insert(edge.second);
        }
        for (const std::size_t v : within(nodes, holders[0], size))
            link(c, v);
    }
    if (!curves_at.empty())
        for (const std::size_t s : of_dim[2]) {
            const std::vector<H5mEdge> around = h5m_edges(rMesh, entries_of(s), 2, rBlockStart);
            for (const std::size_t c :
                 within(std::set<H5mEdge>(around.begin(), around.end()), curves_at, segments))
                link(s, c);
        }
    // Groups.
    std::map<std::int64_t, std::vector<std::size_t>> members;
    for (const auto& [group, dim, id] : h5m_rows3(rMesh, kH5mMembersKey)) {
        if (dim < 0 || dim > 3)
            continue;
        const auto it = by_id[static_cast<std::size_t>(dim)].find(id);
        if (it != by_id[static_cast<std::size_t>(dim)].end())
            members[group].push_back(it->second);
    }
    for (std::size_t k = 0; k < sets.size(); ++k) {
        H5mSet& set = sets[k];
        if (set.mName.empty() || sets[k].mpRegion->mKind != RegionKind::Cell)
            continue;
        const auto entries = entries_of(k);
        const std::unordered_set<std::int64_t> cells(entries.begin(), entries.end());
        const auto made_of = [&](const std::vector<std::size_t>& rMembers) {
            std::unordered_set<std::int64_t> together;
            for (const std::size_t m : rMembers)
                if (sets[m].mDim > 0)
                    together.insert(entries_of(m).begin(), entries_of(m).end());
            return together == cells;
        };
        std::vector<std::size_t> chosen;
        const auto given = members.find(set.mId);
        if (given != members.end() && made_of(given->second)) {
            chosen = given->second;
        } else {
            for (std::size_t d = 3; d >= 2 && chosen.empty() && !cells.empty(); --d) {
                chosen = within(entries, holders[d], size);
                if (!made_of(chosen)) {
                    chosen.clear();
                    continue;
                }
                // What a volume encloses shares its surfaces, so a volume inside
                // another's boundary is not evidence of membership.
                std::vector<std::size_t> kept;
                for (const std::size_t m : chosen) {
                    const auto inner = entries_of(m);
                    const bool enclosed = std::any_of(chosen.begin(), chosen.end(), [&](auto O) {
                        const auto outer = entries_of(O);
                        return outer.size() > inner.size() &&
                               std::includes(outer.begin(), outer.end(), inner.begin(),
                                             inner.end());
                    });
                    if (!enclosed)
                        kept.push_back(m);
                }
                if (kept.size() != chosen.size())
                    log::warn(
                        "H5M: group '{}' is written without the volumes its other volumes "
                        "enclose; name its members in the field data 'dagmc:group_members'",
                        set.mName);
                chosen = std::move(kept);
            }
        }
        if (chosen.empty())
            continue;
        set.mCategory = "Group";
        std::sort(chosen.begin(), chosen.end());
        for (const std::size_t m : chosen)
            set.mContents.push_back(handle_of(m));
    }
    // The `/` of a name nests it under the closest region above.
    for (const auto& [name, k] : named)
        for (std::string up = detail::parent_region_path(name); !up.empty();
             up = detail::parent_region_path(up)) {
            const auto it = named.find(up);
            if (it == named.end() || it->second == k)
                continue;
            link(it->second, k);
            break;
        }
    // Contents: a geometry set holds what its children do not.
    for (std::size_t k = 0; k < sets.size(); ++k) {
        H5mSet& set = sets[k];
        if (set.mCategory == "Group")
            continue;
        std::unordered_set<std::int64_t> below;
        if (set.mDim == 3)
            for (const std::int64_t c : set.mChildren) {
                const auto part = entries_of(static_cast<std::size_t>(c - SetStart));
                below.insert(part.begin(), part.end());
            }
        for (const std::int64_t e : entries_of(k)) {
            if (sets[k].mpRegion->mKind == RegionKind::Point)
                set.mContents.push_back(NodeStart + e);
            else if (!below.count(e) && cell_handle[static_cast<std::size_t>(e)] != 0)
                set.mContents.push_back(cell_handle[static_cast<std::size_t>(e)]);
        }
    }
    if (!of_dim[3].empty() && senses.empty())
        log::warn(
            "H5M: the volumes are written without surface senses, which DAGMC needs; give them "
            "as the field data 'dagmc:surface_sense'");
    return sets;
}

NDArray h5m_array(const std::vector<std::int64_t>& rValues, DType Dt) {
    NDArray out(Dt, {rValues.size()});
    for (std::size_t i = 0; i < rValues.size(); ++i) {
        if (Dt == DType::Int32)
            out.As<std::int32_t>()[i] = static_cast<std::int32_t>(rValues[i]);
        else
            out.As<std::int64_t>()[i] = rValues[i];
    }
    return out;
}

/// `tstt/tags/<name>` of a sparse tag: its committed type, `class = 1`
/// (mhdf_SPARSE_TYPE), and one value of @p Type per handle of @p rIds.
void h5m_sparse_out(hid_t TsttTags, const char* pName, const std::vector<std::int64_t>& rIds,
                    h5::Hid Type, const void* pValues, bool IsHandle) {
    if (rIds.empty())
        return;
    if (h5::exists(TsttTags, pName)) {
        log::warn("H5M: the set tag '{}' is not written: point or cell data has its name",
                  std::string(pName));
        return;
    }
    h5::Hid g = h5::create_group(TsttTags, pName);
    H5Tcommit2(g, "type", Type, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    h5::write_attr_int(g, "class", 1);
    if (IsHandle)
        h5::write_attr_int(g, "is_handle", 1);
    h5::write_dataset(g, "id_list", h5m_array(rIds, DType::Int64), -1);
    const hsize_t n = rIds.size();
    h5::Hid space(H5Screate_simple(1, &n, nullptr), H5Sclose);
    h5::Hid d(H5Dcreate2(g, "values", Type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT),
              H5Dclose);
    if (H5Dwrite(d, Type, H5S_ALL, H5S_ALL, H5P_DEFAULT, pValues) < 0)
        throw WriteError(std::string("H5M: cannot write the set tag ") + pName);
}

/// An opaque sparse tag of @p Width bytes per value, NUL-padded.
void h5m_text_out(hid_t TsttTags, const char* pName, const std::vector<std::int64_t>& rIds,
                  const std::vector<std::string>& rValues, std::size_t Width) {
    std::vector<char> buf(rIds.size() * Width, '\0');
    for (std::size_t i = 0; i < rValues.size(); ++i) {
        std::size_t n = std::min(rValues[i].size(), Width - 1);
        while (n < rValues[i].size() && n > 0 &&
               (static_cast<unsigned char>(rValues[i][n]) & 0xC0) == 0x80)
            --n;  // never half a UTF-8 character
        std::memcpy(buf.data() + (i * Width), rValues[i].data(), n);
    }
    h5m_sparse_out(TsttTags, pName, rIds, h5::Hid(H5Tcreate(H5T_OPAQUE, Width), H5Tclose),
                   buf.data(), false);
}

/// `tstt/sets` and the tags of the sets. Twin of `_write_sets` in `h5m/_h5m.py`.
void h5m_write_sets(hid_t Tstt, hid_t TsttTags, const Mesh& rMesh, const std::vector<H5mSet>& rSets,
                    std::int64_t SetStart, int GzipLevel) {
    h5::Hid group = h5::create_group(Tstt, "sets");
    h5::Hid set_tags = h5::create_group(group, "tags");
    if (rSets.empty())
        return;
    const std::size_t n = rSets.size();
    NDArray list(DType::Int64, {n, 4});
    std::vector<std::int64_t> contents, children, parents, ids;
    for (std::size_t k = 0; k < n; ++k) {
        const H5mSet& set = rSets[k];
        std::vector<std::int64_t> ranges;
        for (const std::int64_t h : set.mContents) {
            if (!ranges.empty() && ranges[ranges.size() - 2] + ranges.back() == h)
                ++ranges.back();
            else
                ranges.insert(ranges.end(), {h, 1});
        }
        const bool compact = !ranges.empty() && ranges.size() < set.mContents.size();
        const std::vector<std::int64_t>& stored = compact ? ranges : set.mContents;
        contents.insert(contents.end(), stored.begin(), stored.end());
        children.insert(children.end(), set.mChildren.begin(), set.mChildren.end());
        parents.insert(parents.end(), set.mParents.begin(), set.mParents.end());
        std::int64_t* row = list.As<std::int64_t>() + (4 * k);
        row[0] = static_cast<std::int64_t>(contents.size()) - 1;
        row[1] = static_cast<std::int64_t>(children.size()) - 1;
        row[2] = static_cast<std::int64_t>(parents.size()) - 1;
        row[3] = 0x2 | (compact ? 0x8 : 0);  // MESHSET_SET, mhdf_SET_RANGE_BIT
        ids.push_back(set.mId);
    }
    h5::write_dataset(group, "list", list, GzipLevel);
    {
        h5::Hid d(H5Dopen2(group, "list", H5P_DEFAULT), H5Dclose);
        h5::write_attr_int(d, "start_id", SetStart);
    }
    if (!contents.empty())
        h5::write_dataset(group, "contents", h5m_array(contents, DType::Int64), GzipLevel);
    if (!children.empty())
        h5::write_dataset(group, "children", h5m_array(children, DType::Int64), GzipLevel);
    if (!parents.empty())
        h5::write_dataset(group, "parents", h5m_array(parents, DType::Int64), GzipLevel);
    const NDArray gids = h5m_array(ids, DType::Int32);
    h5::write_dataset(set_tags, "GLOBAL_ID", gids, GzipLevel);
    h5m_register_tag(TsttTags, "GLOBAL_ID", gids);

    const auto handle_of = [&](std::size_t K) { return SetStart + static_cast<std::int64_t>(K); };
    std::vector<std::int64_t> categorized, dimensioned, called, full;
    std::vector<std::string> category, name, full_name;
    std::vector<std::int32_t> dimension;
    std::array<std::vector<std::int64_t>, 3> cubit;
    std::array<std::vector<std::int32_t>, 3> cubit_value;
    std::map<std::int64_t, std::int64_t> surfaces, volumes;
    std::size_t width = 0;
    for (std::size_t k = 0; k < n; ++k) {
        const H5mSet& set = rSets[k];
        if (!set.mCategory.empty()) {
            categorized.push_back(handle_of(k));
            category.push_back(set.mCategory);
        }
        if (set.mDim >= 0) {
            dimensioned.push_back(handle_of(k));
            dimension.push_back(set.mDim);
            if (set.mDim >= 2)
                (set.mDim == 2 ? surfaces : volumes).emplace(set.mId, handle_of(k));
        }
        if (!set.mName.empty()) {
            called.push_back(handle_of(k));
            name.push_back(set.mName);
            if (set.mName.size() > 31) {
                full.push_back(handle_of(k));
                full_name.push_back(set.mName);
                width = std::max(width, set.mName.size() + 1);
            }
        }
        if (set.mCubit >= 0) {
            cubit[static_cast<std::size_t>(set.mCubit)].push_back(handle_of(k));
            cubit_value[static_cast<std::size_t>(set.mCubit)].push_back(
                static_cast<std::int32_t>(set.mId));
        }
    }
    const auto int_type = [] { return h5::Hid(H5Tcopy(H5T_NATIVE_INT32), H5Tclose); };
    h5m_text_out(TsttTags, "CATEGORY", categorized, category, 32);
    h5m_text_out(TsttTags, "NAME", called, name, 32);
    h5m_text_out(TsttTags, kH5mFullName, full, full_name, width);
    h5m_sparse_out(TsttTags, "GEOM_DIMENSION", dimensioned, int_type(), dimension.data(), false);
    static constexpr const char* cubit_tags[3] = {"MATERIAL_SET", "NEUMANN_SET", "DIRICHLET_SET"};
    for (std::size_t c = 0; c < 3; ++c)
        h5m_sparse_out(TsttTags, cubit_tags[c], cubit[c], int_type(), cubit_value[c].data(), false);
    std::vector<std::int64_t> sensed;
    std::vector<std::uint64_t> sides;
    for (const auto& [surface, forward, reverse] : h5m_rows3(rMesh, kH5mSenseKey)) {
        const auto it = surfaces.find(surface);
        if (it == surfaces.end())
            continue;
        sensed.push_back(it->second);
        for (const std::int64_t volume : {forward, reverse}) {
            const auto v = volumes.find(volume);
            sides.push_back(v == volumes.end() ? 0 : static_cast<std::uint64_t>(v->second));
        }
    }
    const hsize_t two = 2;
    h5m_sparse_out(TsttTags, "GEOM_SENSE_2", sensed,
                   h5::Hid(H5Tarray_create2(H5T_NATIVE_UINT64, 1, &two), H5Tclose), sides.data(),
                   true);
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

    std::vector<H5mBlockRange> block_ranges;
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
            if (start != std::numeric_limits<std::int64_t>::max()) {
                std::int64_t offset = 0;
                for (std::size_t b = 0; b < mesh.NumCellBlocks(); ++b)
                    offset += static_cast<std::int64_t>(mesh.Cells(b).NumCells());
                block_ranges.push_back({start, static_cast<std::int64_t>(raw.Shape()[0]), offset});
            }
            mesh.AddCellBlock(type->mMeshio,
                              h5m_shift_conn(raw, -1, order ? &order->mToMeshio : nullptr, true));
            block_rows.push_back(raw.Shape()[0]);
            block_tags.emplace_back();
            if (h5::exists(g, "tags")) {
                h5::Hid tags = h5::open_group(g, "tags");
                for (const std::string& name : h5::group_links(tags)) {
                    NDArray arr = h5::read_dataset(tags, name);
                    if (arr.Ndim() == 0 || arr.Shape()[0] != raw.Shape()[0])
                        throw ReadError(std::string("H5M: element tag ")
                                            .append(name)
                                            .append(" of ")
                                            .append(group)
                                            .append(" does not have a value per element"));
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
    {
        h5::Hid coords(H5Dopen2(nodes, "coordinates", H5P_DEFAULT), H5Dclose);
        const std::int64_t node_start =
            h5::has_attr(coords, "start_id") ? h5::read_attr_int(coords, "start_id") : 1;
        for (Region& region : h5m_set_regions(
                 tstt, node_start, static_cast<std::int64_t>(mesh.NumPoints()), block_ranges, mesh))
            mesh.AddRegion(std::move(region));
    }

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
    std::vector<std::int64_t> block_start(rMesh.NumCellBlocks(), 0);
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
        block_start[b] = global_id;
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

    // sets: the regions (MOAB wants the group even when it is empty)
    const std::vector<H5mSet> sets = h5m_region_sets(rMesh, 1, global_id, block_start);
    h5m_write_sets(tstt, tstt_tags, rMesh, sets, global_id, gzip_level);
    global_id += static_cast<std::int64_t>(sets.size());

    h5::write_attr_int(tstt, "max_id", global_id - 1, H5T_STD_U64LE);
}

}  // namespace meshioplusplus

#endif  // MESHIOPLUSPLUS_HAS_HDF5
